#!/usr/bin/env python
"""Retry environmental acquisition failures once, solo. Identical for both arms.

Running two predictions on one GPU intermittently starves the structure stage:
it writes nothing, and the affinity stage then dies on a missing
pre_affinity_*.npz. That signature is NOT self-diagnosing - a job large enough
to exhaust the card alone fails exactly the same way - so the solo retry IS the
discriminating test:

  succeeds alone -> concurrency starved it; environmental, original attempt
                    released from the structural budget, retry counted
  fails alone    -> a real capacity limit; stands as a genuine failure

GPU seconds for both attempts stay charged either way: the hardware was busy.
The arm's decisions are NOT re-run - they were made on the evidence available
at the time, and replaying them would rewrite the experiment.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prism_guard

prism_guard.install()
prism_guard.blind("entity_labels_gdsc2", "gdsc2.tsv")

import acquire  # noqa: E402

# The fixed arm's first failures were logged when errors were truncated at 400
# characters, so "pre_affinity" was cut off; the adaptive arm's were logged
# after capture widened to 60 lines. Matching only the full string would give
# the adaptive arm three retries and the fixed arm none, for a difference in
# logging rather than in what happened. The dataloader frame survives both
# truncations and marks the same condition: the structure stage produced no
# output and the affinity stage could not load it.
SIGNATURES = ("pre_affinity", "_utils/fetch.py")


def is_environmental(err: str) -> bool:
    """Candidate for a solo retry. The retry itself decides the verdict."""
    return any(sig in (err or "") for sig in SIGNATURES)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", choices=["fixed", "adaptive"], required=True)
    ap.add_argument("--device", default="1")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    log_path = acquire.LOGS / f"arm_{a.arm}_events.jsonl"
    latest: dict[str, dict] = {}
    retried: set[str] = set()
    for line in log_path.read_text().splitlines():
        if not line.strip():
            continue
        d = json.loads(line)
        if d.get("event") == "result":
            latest[d["job_id"]] = d
        elif d.get("event") == "retry":
            retried.add(d.get("job_id"))

    targets = [j for j, d in latest.items()
               if d.get("status") != "ok"
               and is_environmental(d.get("error") or "")
               and j not in retried]          # one retry per job, never a loop

    print(f"{a.arm}: {sum(1 for d in latest.values() if d.get('status') != 'ok')} "
          f"failures, {len(targets)} eligible for a solo retry "
          f"({len(retried)} already retried)")
    for j in targets:
        print(f"  {j[:10]}  {round(latest[j].get('seconds') or 0)}s")
    if a.dry_run or not targets:
        return

    cand, jobs, link = acquire.load_state()
    log = acquire.EventLog(log_path)
    arm_out = acquire.OUT / f"arm_{a.arm}"

    for j in targets:
        prior, budget = acquire.resume_state(a.arm)
        budget.structural -= 1          # release the slot the failure consumed
        budget.failures -= 1
        budget.retries += 1
        log.write(event="retry", job_id=j,
                  reason="structure_stage_produced_no_output_under_concurrency",
                  note="solo retry; original attempt released from budget")
        r = acquire.run_job(j, jobs, arm_out, a.device, budget, log,
                            "solo retry of an environmental failure",
                            "same job, no concurrent GPU tenant")
        print(f"  -> {j[:10]} {r.get('status')} "
              f"{round(r.get('seconds') or 0)}s "
              f"{'CONCURRENCY (succeeded alone)' if r.get('status') == 'ok' else 'GENUINE (failed alone too)'}")

    # rebuild the arm's evidence table and budget from the log
    res, budget = acquire.resume_state(a.arm)
    secs = sum(json.loads(l).get("seconds") or 0
               for l in log_path.read_text().splitlines() if l.strip()
               and json.loads(l).get("event") == "result")
    budget.gpu_seconds = secs           # every attempt charged, superseded too
    import pandas as pd
    pd.DataFrame(res).to_csv(arm_out / "acquired_evidence.tsv", sep="\t",
                             index=False)
    (arm_out / "budget.json").write_text(json.dumps(budget.asdict(), indent=2))
    print(json.dumps(budget.asdict(), indent=2))


if __name__ == "__main__":
    main()
