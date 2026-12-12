#!/usr/bin/env python
"""Run one acquisition arm under the pinned budget (pilot section 3).

  python acquire.py --arm fixed     [--device 1]
  python acquire.py --arm adaptive  [--device 1]
  python acquire.py --arm fixed --plan-only     # write the schedule, run nothing

Each arm keeps its own event log and its own output cache. Neither arm can see
any GDSC2 response value or measurement-availability flag: this module never
opens an outcome table, and the PRISM guard is active.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort_targets as targets  # noqa: E402
import prism_guard  # noqa: E402

prism_guard.install()
prism_guard.selftest()

import bionemo_boltz2_adapter as ad  # noqa: E402

STUDY = Path(__file__).resolve().parent
PILOT = STUDY / "outputs"
OUT = targets.working_output(PILOT)
LOGS = STUDY / "logs" if OUT == PILOT else OUT / "logs"
SEED = 20261208

MAX_STRUCTURAL = 24
MAX_EVIDENCE = 48
GPU_SECONDS_CEILING = 24 * 600  # 4.0 GPU-hours, from measured timings
JOB_TIMEOUT = 7200
ADAPTIVE_ROUNDS, ADAPTIVE_PER_ROUND = 4, 6
MIN_FREE_GIB = 3.0  # stop rather than wedge a volume already at 100%


class Budget:
    """Identical ceilings for both arms; first binding ceiling stops the arm.

    Thread-safe: with concurrency > 1 several workers charge the same budget.
    Concurrency never changes what a job costs - each job is still charged its
    own measured seconds - it only overlaps wall-clock.
    """

    def __init__(self, arm: str):
        self.arm = arm
        self.structural = 0
        self.evidence = 0
        self.gpu_seconds = 0.0
        self.failures = 0
        self.retries = 0
        self._lock = threading.Lock()

    def reserve_structural(self) -> tuple[bool, str]:
        """Claim a slot before launching, so concurrent workers cannot both
        pass a ceiling check and then overrun it together."""
        with self._lock:
            if self.structural >= MAX_STRUCTURAL:
                return False, "structural_job_ceiling"
            if self.gpu_seconds >= GPU_SECONDS_CEILING:
                return False, "gpu_second_ceiling"
            free = free_gib()
            if free < MIN_FREE_GIB:
                return False, f"disk_floor({free:.1f}GiB)"
            self.structural += 1
            return True, ""

    def charge(self, seconds: float, ok: bool) -> None:
        with self._lock:
            self.gpu_seconds += seconds
            if not ok:
                self.failures += 1

    def asdict(self) -> dict:
        return {"arm": self.arm, "structural_jobs": self.structural,
                "evidence_requests": self.evidence,
                "gpu_seconds": round(self.gpu_seconds, 1),
                "gpu_hours": round(self.gpu_seconds / 3600, 3),
                "failures": self.failures, "retries": self.retries,
                "structural_ceiling": MAX_STRUCTURAL,
                "evidence_ceiling": MAX_EVIDENCE,
                "gpu_second_ceiling": GPU_SECONDS_CEILING}


def free_gib() -> float:
    import shutil
    return shutil.disk_usage(str(STUDY)).free / 1024 ** 3


class EventLog:
    """Append-only, thread-safe: workers run concurrently on one GPU."""

    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()

    def write(self, **ev) -> None:
        ev["t"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        with self._lock, open(self.path, "a") as f:
            f.write(json.dumps(ev, default=float) + "\n")


# --------------------------------------------------------------------------
# candidate ordering shared by both arms' bookkeeping (not their policies)
# --------------------------------------------------------------------------

def load_state():
    if OUT != PILOT and not (OUT / "candidate_table.tsv").exists():
        targets.materialize(PILOT, OUT)
    cand, registry = targets.current_inputs(OUT)
    jobs = registry[registry.job_id.isin(cand.loc[
        cand.structure_status == "acquirable", "lead_job_id"])].set_index("job_id")
    # which cohort/windows does each acquirable job serve?
    link = (cand.dropna(subset=["lead_job_id"])
                .groupby("lead_job_id")
                .agg(units=("unit", lambda s: sorted(set(s))),
                     windows=("window", lambda s: sorted(set(s))),
                     best_rank=("gene_rank", "min"),
                     n_rows=("unit", "size")))
    return cand, jobs, link


def rank_group(rank: float) -> int:
    """(a) adjacent to the 10/11 boundary, (b) other top ten, (c) the rest."""
    if pd.isna(rank):
        return 2
    if 9 <= rank <= 12:
        return 0
    if rank <= 10:
        return 1
    return 2


def fixed_schedule(cand: pd.DataFrame, jobs: pd.DataFrame,
                   link: pd.DataFrame) -> pd.DataFrame:
    """Deterministic, committed before any result is seen."""
    rng = np.random.default_rng(SEED)
    rows = []
    for jid, r in link.iterrows():
        if jid not in jobs.index:
            continue
        rows.append({"job_id": jid, "group": rank_group(r.best_rank),
                     "best_rank": r.best_rank, "n_rows": r.n_rows,
                     "units": "|".join(r.units), "windows": "|".join(r.windows),
                     "primary_unit": r.units[0],
                     "residues": jobs.loc[jid, "total_residues"]})
    s = pd.DataFrame(rows)
    if s.empty:
        return s
    s["shuffle"] = rng.permutation(len(s))
    # round-robin over cohorts, cycling group (a) -> (b) -> (c)
    s = s.sort_values(["group", "shuffle"]).reset_index(drop=True)
    order, seen = [], {}
    for g in (0, 1, 2):
        block = s[s.group == g]
        for u, d in block.groupby("primary_unit", sort=True):
            seen.setdefault(u, []).extend(d.job_id.tolist())
    cycle = True
    while cycle:
        cycle = False
        for u in sorted(seen):
            if seen[u]:
                order.append(seen[u].pop(0))
                cycle = True
    s = s.set_index("job_id").loc[order].reset_index()
    s["position"] = range(1, len(s) + 1)
    return s


def run_batch(specs: list[dict], jobs: pd.DataFrame, arm_out: Path, device: str,
              budget: Budget, log: EventLog, concurrency: int) -> list[dict]:
    """Run up to `concurrency` jobs at once on one GPU.

    Two 20.4 GiB jobs fit in the 49 GiB card. Identical concurrency is used for
    both arms, so neither is advantaged; it changes wall-clock only.
    """
    out: list[dict] = []
    for i in range(0, len(specs), concurrency):
        chunk = specs[i:i + concurrency]
        with ThreadPoolExecutor(max_workers=len(chunk)) as ex:
            futs = {ex.submit(run_job, s["job_id"], jobs, arm_out, device,
                              budget, log, s["gap"], s["expected_effect"]): s
                    for s in chunk}
            for f in as_completed(futs):
                out.append(f.result())
        if any(r.get("status") == "skipped" for r in out):
            break
    return out


def run_job(jid: str, jobs: pd.DataFrame, arm_out: Path, device: str,
            budget: Budget, log: EventLog, why: str, expect: str) -> dict:
    """Execute one structural job through the pinned BioNeMo skill adapter."""
    ok_to_run, reason = budget.reserve_structural()
    if not ok_to_run:
        log.write(event="ceiling_reached", reason=reason, job_id=jid)
        return {"status": "skipped", "reason": reason}

    j = jobs.loc[jid]
    seqs = {g: v.sequence for g, v in targets.sequences().items()}
    chains = [c for c in str(j["chains"]).split("+") if c]
    missing = [c for c in chains if not seqs.get(c)]
    if missing or not isinstance(j["ligand_smiles"], str) or not j["ligand_smiles"]:
        log.write(event="quarantine", job_id=jid, reason="missing_sequence_or_smiles",
                  missing=missing)
        with budget._lock:
            budget.structural -= 1   # never launched: release the reserved slot
        return {"status": "quarantined", "reason": "missing_sequence_or_smiles"}

    req = {"polymers": [{"id": chr(ord("A") + i), "molecule_type": "protein",
                         "sequence": seqs[c]} for i, c in enumerate(chains)],
           "ligands": [{"id": chr(ord("A") + len(chains)),
                        "smiles": j["ligand_smiles"], "predict_affinity": True}]}

    log.write(event="decision", job_id=jid, target=j.get("target_unit_id"),
              entity=j.get("chemical_entity_id"), drug=j.get("cmap_name"),
              gap=why, expected_effect=expect, residues=int(j["total_residues"]),
              budget=budget.asdict())

    resp = ad.predict(req, arm_out, device=device, timeout=JOB_TIMEOUT)
    budget.charge(resp.get("seconds", 0.0), resp.get("status") == "ok")

    aff = resp.get("affinities", {})
    key = next(iter(aff), None)
    rec = {"job_id": jid, "status": resp.get("status"),
           "seconds": resp.get("seconds"),
           "affinity_pred_value": aff.get(key, {}).get("affinity_pred_value", [None])[0] if key else None,
           "affinity_probability_binary": aff.get(key, {}).get("affinity_probability_binary", [None])[0] if key else None,
           "affinity_pic50": aff.get(key, {}).get("affinity_pic50", [None])[0] if key else None,
           "confidence_score": (resp.get("confidence_scores") or [None])[0],
           "ligand_iptm": (resp.get("structures") or [{}])[0].get("ligand_iptm"),
           "iptm": (resp.get("structures") or [{}])[0].get("iptm"),
           "ptm": (resp.get("structures") or [{}])[0].get("ptm")}
    # Full tail retained: a 400-char truncation hid the root cause of two
    # size-threshold failures and made OOM indistinguishable from a crash.
    log.write(event="result", **rec, residues=int(j["total_residues"]),
              error=resp.get("error_tail", ""))
    return rec


def resume_state(arm: str) -> tuple[list[dict], Budget]:
    """Recover a part-finished arm from its append-only event log.

    A session ending mid-arm leaves results in the log but no
    acquired_evidence.tsv or budget.json. Restarting from zero would re-spend
    GPU seconds already charged and would silently give that arm a larger
    effective budget than the other, so completed jobs are replayed into the
    budget and never re-run.
    """
    b = Budget(arm)
    done: list[dict] = []
    p = LOGS / f"arm_{arm}_events.jsonl"
    if not p.exists():
        return done, b
    # LAST result per job wins, so a successful retry supersedes the failed
    # attempt it replaced. Keeping the first would have recorded a job that
    # succeeded on retry as a permanent failure.
    latest: dict[str, dict] = {}
    retries = 0
    for line in p.read_text().splitlines():
        if not line.strip():
            continue
        try:
            d = json.loads(line)
        except json.JSONDecodeError:
            continue
        if d.get("event") == "retry":
            retries += 1
            continue
        if d.get("event") != "result":
            continue
        latest[d["job_id"]] = d
    b.retries = retries
    for jid, d in latest.items():
        b.structural += 1
        # Every attempt's GPU time is charged, superseded ones included: the
        # hardware was occupied either way.
        b.gpu_seconds += d.get("seconds") or 0.0
        if d.get("status") != "ok":
            b.failures += 1
        done.append({k: d.get(k) for k in
                     ("job_id", "status", "seconds", "affinity_pred_value",
                      "affinity_probability_binary", "affinity_pic50",
                      "confidence_score", "ligand_iptm", "iptm", "ptm", "round")})
    return done, b


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", choices=["fixed", "adaptive"], required=True)
    ap.add_argument("--device", default="1")
    ap.add_argument("--plan-only", action="store_true")
    ap.add_argument("--max-jobs", type=int, default=MAX_STRUCTURAL)
    ap.add_argument("--concurrency", type=int, default=2,
                    help="jobs in flight on one GPU; identical for both arms")
    ap.add_argument("--resume", action="store_true",
                    help="continue a part-finished arm from its event log")
    a = ap.parse_args()

    cand, jobs, link = load_state()
    sched = fixed_schedule(cand, jobs, link)
    # Never overwrite a schedule an arm has already run against: it is the
    # artifact proving both arms drew from the same queue.
    sp = OUT / "fixed_schedule.tsv"
    if not sp.exists():
        sched.to_csv(sp, sep="\t", index=False)
    else:
        prior = pd.read_csv(sp, sep="\t")
        if not prior.job_id.tolist() == sched.job_id.tolist():
            raise SystemExit("fixed_schedule.tsv on disk differs from the "
                             "regenerated schedule; refusing to overwrite")
        sched = prior
    print(f"schedule: {len(sched)} acquirable jobs serving "
          f"{sched.primary_unit.nunique()} cohorts")
    if a.plan_only:
        print(sched.head(24).to_string(index=False))
        return

    arm_out = OUT / f"arm_{a.arm}"
    arm_out.mkdir(parents=True, exist_ok=True)
    log = EventLog(LOGS / f"arm_{a.arm}_events.jsonl")
    prior_results, budget = (resume_state(a.arm) if a.resume
                             else ([], Budget(a.arm)))
    if a.resume:
        print(f"resuming {a.arm}: {budget.structural} jobs already charged "
              f"({budget.gpu_hours if hasattr(budget,'gpu_hours') else round(budget.gpu_seconds/3600,2)} GPU-h), "
              f"{budget.failures} failures")
    done_ids = {r["job_id"] for r in prior_results}
    log.write(event="arm_start", arm=a.arm, device=a.device, resumed=bool(a.resume),
              prior_jobs=len(prior_results),
              concurrency=a.concurrency,
              skill_commit=ad.SKILL_COMMIT, budget=budget.asdict(),
              free_gib=round(free_gib(), 1))

    results = []
    if a.arm == "fixed":
        specs = [{"job_id": r.job_id,
                  "gap": (f"preregistered queue position {r.position} "
                          f"(group {int(r.group)}, cohort {r.primary_unit})"),
                  "expected_effect": "fixed schedule; no result-dependent expectation"}
                 for _, r in sched.head(a.max_jobs).iterrows()
                 if r.job_id not in done_ids]
        results = prior_results + [
            r for r in run_batch(specs, jobs, arm_out, a.device, budget,
                                 log, a.concurrency)
            if r.get("status") != "skipped"]
    else:
        results = prior_results + run_adaptive(
            sched, jobs, arm_out, a.device, budget, log,
            a.max_jobs - len(prior_results), a.concurrency, done_ids)

    pd.DataFrame(results).to_csv(arm_out / "acquired_evidence.tsv",
                                 sep="\t", index=False)
    (arm_out / "budget.json").write_text(json.dumps(budget.asdict(), indent=2))
    log.write(event="arm_end", **budget.asdict())
    print(json.dumps(budget.asdict(), indent=2))


def run_adaptive(sched, jobs, arm_out, device, budget, log, max_jobs,
                 concurrency, done_ids=None):
    """Batched-adaptive policy driven by the pinned skill's own guidance.

    Rounds of ADAPTIVE_PER_ROUND. Between rounds the policy sees every result
    so far and re-plans. The ranking signals it acts on come from the skill's
    references/validation.md: affinity is a triage signal only, and low
    confidence must be called out rather than hidden - so a low-confidence or
    low-probability result makes the policy prefer a different construct or a
    different candidate rather than spend again on the same one.
    """
    from adaptive_policy import choose_next  # separate module, hashed in manifest

    done, results = set(done_ids or ()), []
    for rnd in range(ADAPTIVE_ROUNDS):
        remaining = max_jobs - len(done)
        if remaining <= 0:
            break
        k = min(ADAPTIVE_PER_ROUND, remaining)
        picks = choose_next(sched, jobs, results, done, k)
        log.write(event="round_start", round=rnd + 1, k=k,
                  picked=[p["job_id"] for p in picks],
                  evidence_seen=len(results))
        if not picks:
            log.write(event="agent_stop", round=rnd + 1, reason="no_candidate_worth_budget")
            break
        recs = run_batch(picks, jobs, arm_out, device, budget, log, concurrency)
        if any(r.get("status") == "skipped" for r in recs):
            results.extend({**r, "round": rnd + 1} for r in recs
                           if r.get("status") != "skipped")
            return results
        for p in picks:
            done.add(p["job_id"])
        results.extend({**r, "round": rnd + 1} for r in recs)
    return results


if __name__ == "__main__":
    main()
