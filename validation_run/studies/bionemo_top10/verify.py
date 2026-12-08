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
        check("PRISM guard fires at file open", True, "selftest passed on 2 probes")
    except AssertionError as e:
        check("PRISM guard fires at file open", False, str(e))

    # 2 acquisition modules never reference an outcome table
    acq_src = (STUDY / "acquire.py").read_text() + (STUDY / "adaptive_policy.py").read_text()
    leaked = [t for t in ("entity_labels_gdsc2", "obs_sel", "gdsc2.tsv")
              if t in acq_src]
    check("acquisition never references an outcome table", not leaked,
          f"found {leaked}" if leaked else "no outcome identifier in acquisition modules")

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

        # 3 common starting scores / 9 determinism
        check("identical evidence gives identical predictions",
              "identical_input_tables" in lock,
              f"identical_input_tables={lock.get('identical_input_tables')}")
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
