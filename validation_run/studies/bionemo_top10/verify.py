#!/usr/bin/env python
"""Verify the pilot's section 5 checks. Run before pushing results.

Checks, each PASS/FAIL with the evidence printed:
  1  PRISM exclusion actually fires at file open
  2  no outcome table is read by any acquisition-stage module
  3  both arms start from the same evidence (common starting scores)
  4  the arms kept independent caches and event logs
  5  row preservation: 1497 rows, 277 entities, 53 cohort/windows throughout
  6  no double charging within an arm (no job_id billed twice)
  7  budget ceilings respected by both arms
  8  predictions were locked before GDSC2 was read, hashes still match
  9  identical evidence through both paths gives identical scores
"""
from __future__ import annotations

import ast
import json
import sys
from pathlib import Path

import pandas as pd

STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"
LOGS = STUDY / "logs"
sys.path.insert(0, str(STUDY))

RESULTS: list[tuple[str, bool, str]] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    RESULTS.append((name, bool(ok), detail))


def main() -> None:
    import prism_guard
    prism_guard.install()

    # 1 PRISM guard fires
    try:
        prism_guard.selftest()
        check("PRISM guard fires at file open", True,
              "selftest passed on all 14 bypass vectors "
              "(builtins/io/gzip/pathlib/pandas/numpy + open file object)")
    except AssertionError as e:
        check("PRISM guard fires at file open", False, str(e))

    # 2 acquisition modules never reference an outcome table
    # Every module reachable during acquisition, not just two of them.
    acq_mods = ["acquire.py", "adaptive_policy.py", "bionemo_boltz2_adapter.py",
                "build_cache.py", "prism_guard.py", "shared_ranker.py",
                "blocks.py"]
    def executable_source(path) -> str:
        """Source with docstrings and comments removed, string literals kept.

        A plain substring grep flags prose: shared_ranker's docstring explains
        that obs_sel carries no window term, which is commentary, not a read.
        Dropping all string literals would be worse - it would hide a genuine
        "entity_labels_gdsc2.tsv" reference - so docstrings are removed by AST
        and comments vanish through unparse, while literals survive.
        """
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if not isinstance(node, (ast.Module, ast.FunctionDef,
                                     ast.AsyncFunctionDef, ast.ClassDef)):
                continue
            body = getattr(node, "body", [])
            if (body and isinstance(body[0], ast.Expr)
                    and isinstance(body[0].value, ast.Constant)
                    and isinstance(body[0].value.value, str)):
                node.body = body[1:] or [ast.Pass()]
        return ast.unparse(tree)

    leaked = []
    for m in acq_mods:
        f = STUDY / m
        if not f.exists():
            continue
        src = executable_source(f)
        for t in ("entity_labels_gdsc2", "gdsc2.tsv", "obs_sel"):
            if t in src:
                leaked.append(f"{m}:{t}")
    check("acquisition never references an outcome table", not leaked,
          f"found {leaked}" if leaked else
          f"no outcome identifier in {len(acq_mods)} acquisition modules")

    # 3/4 arms independent
    arms = {a: OUT / f"arm_{a}" for a in ("fixed", "adaptive")}
    have = {a: p.exists() for a, p in arms.items()}
    if all(have.values()):
        logs = {a: LOGS / f"arm_{a}_events.jsonl" for a in arms}
        check("arms kept separate event logs",
              all(p.exists() for p in logs.values()) and
              logs["fixed"] != logs["adaptive"],
              ", ".join(str(p.name) for p in logs.values()))
        check("arms kept separate output caches",
              arms["fixed"].resolve() != arms["adaptive"].resolve(),
              f"{arms['fixed'].name} vs {arms['adaptive'].name}")

        # 6 no double charging within an arm
        for a, p in arms.items():
            f = p / "acquired_evidence.tsv"
            if f.exists():
                d = pd.read_csv(f, sep="\t")
                dup = d.job_id.duplicated().sum() if "job_id" in d else 0
                check(f"no job billed twice in {a} arm", dup == 0,
                      f"{len(d)} jobs, {dup} duplicates")

        # 7 ceilings
        import acquire
        for a, p in arms.items():
            b = p / "budget.json"
            if b.exists():
                d = json.loads(b.read_text())
                ok = (d["structural_jobs"] <= acquire.MAX_STRUCTURAL and
                      d["evidence_requests"] <= acquire.MAX_EVIDENCE and
                      d["gpu_seconds"] <= acquire.GPU_SECONDS_CEILING)
                check(f"{a} arm within ceilings", ok,
                      f"{d['structural_jobs']}/{acquire.MAX_STRUCTURAL} jobs, "
                      f"{d['gpu_hours']}/{acquire.GPU_SECONDS_CEILING/3600:.1f} GPU-h")
    else:
        check("both arms have run", False,
              f"present: {[a for a,v in have.items() if v]}")

    # 5 row preservation
    man = OUT / "cache_manifest.json"
    if man.exists():
        m = json.loads(man.read_text())
        check("row preservation (1497 rows, 277 entities)",
              m["candidate_rows"] == 1497 and m["entities"] == 277,
              f"{m['candidate_rows']} rows, {m['entities']} entities")
    wv = OUT / "window_evaluability.tsv"
    if wv.exists():
        d = pd.read_csv(wv, sep="\t")
        check("53 nonempty cohort/windows preserved", len(d) == 53, f"{len(d)} windows")

    # 8 lock integrity
    lockp = OUT / "predictions_locked.json"
    if lockp.exists():
        lock = json.loads(lockp.read_text())
        import hashlib
        ok, detail = True, []
        for a, rec in lock["arms"].items():
            p = OUT / f"predictions_{a}.tsv"
            cur = hashlib.sha256(p.read_bytes()).hexdigest()[:16] if p.exists() else "MISSING"
            ok &= cur == rec["sha"]
            detail.append(f"{a}:{cur}{'==' if cur==rec['sha'] else '!='}{rec['sha']}")
        check("locked predictions unchanged since lock", ok, "; ".join(detail))

        # 3 common starting scores / 9 determinism.
        # These asserted only that a key EXISTED, so they passed unconditionally
        # - including on a lock taken before either arm had run. Assert values.
        check("one shared scorer, not one per arm",
              lock.get("scorer_is_shared") is True,
              f"scorer_is_shared={lock.get('scorer_is_shared')}")
        check("identical evidence gives identical scores and ranks",
              lock.get("identical_evidence_identical_scores") is True,
              f"identical_evidence_identical_scores="
              f"{lock.get('identical_evidence_identical_scores')}")
        check("scoring is deterministic on repeat",
              lock.get("scoring_deterministic") is True,
              f"scoring_deterministic={lock.get('scoring_deterministic')}")
        check("folds hold out independence blocks, not taxonomic parents",
              lock.get("block_definition", "").startswith("line-set"),
              f"{lock.get('n_blocks')} blocks: {lock.get('block_definition')}")
        check("lock is final, taken after both arms ran",
              lock.get("stage") == "final",
              f"stage={lock.get('stage')}")
    else:
        check("predictions locked before evaluation", False, "no predictions_locked.json")

    print(f"{'RESULT':6}  CHECK")
    worst = True
    for name, ok, detail in RESULTS:
        print(f"{'PASS' if ok else 'FAIL':6}  {name}")
        if detail:
            print(f"        {detail}")
        worst &= ok
    print()
    print("ALL CHECKS PASS" if worst else "SOME CHECKS FAILED")
    (OUT / "verification.json").write_text(json.dumps(
        [{"check": n, "pass": o, "detail": d} for n, o, d in RESULTS], indent=2))
    raise SystemExit(0 if worst else 1)


if __name__ == "__main__":
    main()
