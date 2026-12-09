#!/usr/bin/env python
"""What the two arms actually acquired, and how their choices diverged.

Answers the part of the task that is independent of GDSC2: which jobs each arm
selected, where they overlapped, what each reached that the other did not, and
the stated reason behind every adaptive pick. Reads no outcome table.

Overlap matters for interpretation. Evidence BOTH arms acquire cannot move the
paired difference, so a high overlap means a near-zero result is a fact about
the pool and the scoring function rather than about either policy.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prism_guard

prism_guard.install()
prism_guard.blind("entity_labels_gdsc2", "gdsc2.tsv")

STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"
LOGS = STUDY / "logs"


def events(arm: str) -> list[dict]:
    p = LOGS / f"arm_{arm}_events.jsonl"
    if not p.exists():
        return []
    out = []
    for line in p.read_text().splitlines():
        if line.strip():
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:
                pass
    return out


def main() -> None:
    sched = pd.read_csv(OUT / "fixed_schedule.tsv", sep="\t").set_index("job_id")
    arms = {}
    for a in ("fixed", "adaptive"):
        ev = events(a)
        # run_adaptive attaches `round` to its in-memory records but never
        # writes it to the log, so derive it from round_start boundaries.
        res, cur = {}, None
        for d in ev:
            if d.get("event") == "round_start":
                cur = d.get("round")
            elif d.get("event") == "result":
                res[d["job_id"]] = {**d, "round": d.get("round", cur)}
        dec = {d["job_id"]: d for d in ev if d.get("event") == "decision"}
        arms[a] = {"results": res, "decisions": dec}

    f, ad = set(arms["fixed"]["results"]), set(arms["adaptive"]["results"])
    both, only_f, only_a = f & ad, f - ad, ad - f

    def ok(a, s):
        return {j for j in s if arms[a]["results"][j].get("status") == "ok"}

    rep = {
        "fixed_jobs": len(f), "adaptive_jobs": len(ad),
        "overlap": len(both),
        "overlap_pct_of_adaptive": round(100 * len(both) / max(len(ad), 1), 1),
        "only_fixed": sorted(only_f), "only_adaptive": sorted(only_a),
        "usable_affinity": {"fixed": len(ok("fixed", f)),
                            "adaptive": len(ok("adaptive", ad))},
        "differentiating_evidence": {
            "fixed_only_usable": len(ok("fixed", only_f)),
            "adaptive_only_usable": len(ok("adaptive", only_a)),
            "note": ("Only evidence unique to one arm can move the paired "
                     "difference; shared jobs cancel."),
        },
    }

    # Where the differentiating evidence lands. The headline is a
    # BLOCK-balanced mean, so evidence concentrated in one block moves only
    # 1/n_blocks of it however large the within-block effect is.
    try:
        import blocks as _blk
        block_of, _bl, _d = _blk.build_blocks(STUDY.parents[2])
        cand = pd.read_csv(OUT / "candidate_table.tsv", sep="\t",
                           low_memory=False)
        unit_block = {u: block_of.get(p) for u, p in
                      cand.drop_duplicates("unit")[["unit", "parent"]].values}
        def blk_of_job(j):
            u = sched.primary_unit.get(j)
            return unit_block.get(u, f"?{u}")
        rep["differentiating_by_block"] = {
            "fixed_only": pd.Series([blk_of_job(j) for j in ok("fixed", only_f)]
                                    ).value_counts().to_dict(),
            "adaptive_only": pd.Series([blk_of_job(j) for j in ok("adaptive", only_a)]
                                       ).value_counts().to_dict(),
            "note": ("The primary mean is balanced over independence blocks, "
                     "so evidence concentrated in one block moves only "
                     "1/n_blocks of it."),
        }
    except Exception as exc:                      # never block the report
        rep["differentiating_by_block"] = {"error": str(exc)}

    # per-round divergence
    rounds = {}
    for j, d in arms["adaptive"]["results"].items():
        r = d.get("round")
        if r is None:
            continue
        rounds.setdefault(r, []).append(j)
    rep["by_round"] = {
        str(r): {"picks": len(v), "also_in_fixed": len(set(v) & f),
                 "unique_to_adaptive": len(set(v) - f),
                 "cohorts": sorted({str(sched.primary_unit.get(j)) for j in v})}
        for r, v in sorted(rounds.items())}

    # why the adaptive arm picked what it picked
    rep["adaptive_reasons"] = [
        {"job": j[:10], "round": arms["adaptive"]["results"].get(j, {}).get("round"),
         "cohort": str(sched.primary_unit.get(j)),
         "gap": str(d.get("gap"))[:120],
         "expected_effect": str(d.get("expected_effect"))[:120],
         "also_run_by_fixed": j in f}
        for j, d in arms["adaptive"]["decisions"].items()]

    (OUT / "acquisition_diff.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps({k: v for k, v in rep.items()
                      if k not in ("adaptive_reasons", "only_fixed",
                                   "only_adaptive")}, indent=2))


if __name__ == "__main__":
    main()
