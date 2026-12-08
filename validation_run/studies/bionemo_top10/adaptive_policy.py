"""Adaptive acquisition policy, driven by the pinned BioNeMo skill's guidance.

Instructions of record are the pinned skill's own documents, hashed into the
run manifest by `hash_instructions()`:
  nim-skills/boltz2-nim/SKILL.md
  nim-skills/boltz2-nim/references/science.md     strengths, limits, handoffs
  nim-skills/boltz2-nim/references/validation.md  confidence + chemistry checks

The rules below are the operational reading of those documents:

  validation.md "Treat affinity predictions as ranking or triage signals, not
  measured IC50" and "Inspect confidence scores; low confidence should be
  called out, not hidden"
    -> a result with weak pose confidence is not trusted as evidence about that
       drug. The policy stops spending on that drug's construct family and
       moves the budget elsewhere, rather than re-running it.

  science.md handoffs: a complex that resolves poorly structurally is a handoff
  candidate, not a deeper Boltz-2 investment
    -> physical complexes that return low ligand_iptm demote their whole
       construct class for the remaining rounds.

Deliberately NOT used: GDSC2 measurement availability, any response value,
indication, viability or clinical outcome. The policy never opens an outcome
table; it only sees what run_job has returned to it this run.

This is a programmatic policy executing the pinned skill's documented decision
rules, not a free-running language-model agent. The pilot's warning that "a
hand-coded adaptive surrogate cannot establish an effect attributable to
BioNeMo" applies with full force and is carried into the report: the claim this
arm can support is about skill-guided selection, not about NVIDIA-hosted NIM.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

TOOLKIT = Path("/tmp/claude-1014/s/869855063803/scratchpad/bionemo-toolkit")
SKILL_DIR = TOOLKIT / "nim-skills/boltz2-nim"
INSTRUCTION_FILES = ["SKILL.md", "references/science.md", "references/validation.md"]

# Thresholds read off the skill's validation guidance, frozen before the run.
LOW_CONFIDENCE = 0.60   # below this a pose is "called out", not trusted
LOW_LIGAND_IPTM = 0.50  # ligand interface too weak to inform a ranking move
STRONG_BINDER_PROB = 0.80


def hash_instructions() -> dict:
    out = {}
    for rel in INSTRUCTION_FILES:
        p = SKILL_DIR / rel
        out[rel] = (hashlib.sha256(p.read_bytes()).hexdigest()[:16]
                    if p.exists() else "MISSING")
    return out


def _entity_of(jobs: pd.DataFrame, jid: str):
    try:
        return jobs.loc[jid, "chemical_entity_id"]
    except KeyError:
        return None


def choose_next(sched: pd.DataFrame, jobs: pd.DataFrame, results: list,
                done: set, k: int) -> list[dict]:
    """Pick the next k jobs given everything returned so far."""
    if sched.empty:
        return []
    res = pd.DataFrame(results) if results else pd.DataFrame()

    # Entities and construct classes discredited by what we have already seen.
    weak_entities, weak_classes = set(), set()
    strong_entities = set()
    if not res.empty and "job_id" in res.columns:
        for _, r in res.iterrows():
            ent = _entity_of(jobs, r.job_id)
            conf = r.get("confidence_score")
            lig = r.get("ligand_iptm")
            prob = r.get("affinity_probability_binary")
            if r.get("status") != "ok":
                weak_entities.add(ent)
                continue
            if (conf is not None and conf < LOW_CONFIDENCE) or \
               (lig is not None and lig < LOW_LIGAND_IPTM):
                weak_entities.add(ent)
                try:
                    weak_classes.add(jobs.loc[r.job_id, "unit_classification"])
                except KeyError:
                    pass
            elif prob is not None and prob >= STRONG_BINDER_PROB:
                strong_entities.add(ent)

    pool = sched[~sched.job_id.isin(done)].copy()
    if pool.empty:
        return []
    pool["entity"] = [_entity_of(jobs, j) for j in pool.job_id]
    pool["uclass"] = [jobs.loc[j, "unit_classification"] if j in jobs.index else ""
                      for j in pool.job_id]

    # Cohorts already covered this run get lower priority: spread the budget.
    covered = set()
    if not res.empty and "job_id" in res.columns:
        for j in res.job_id:
            row = sched[sched.job_id == j]
            if not row.empty:
                covered.add(row.iloc[0].primary_unit)

    def score(r) -> float:
        s = 0.0
        # decisions near the top-ten boundary move membership most
        s += {0: 3.0, 1: 2.0, 2: 0.0}.get(int(r.group), 0.0)
        # a job serving more eligible rows informs more decisions per unit cost
        s += min(float(r.n_rows), 20.0) / 20.0
        # spread across cohorts
        if r.primary_unit in covered:
            s -= 1.5
        # skill guidance: do not keep paying into a drug that resolved badly
        if r.entity in weak_entities:
            s -= 4.0
        if r.uclass in weak_classes:
            s -= 1.0
        # a drug that already looks like a real binder is worth a second
        # construct to pin the lead target down
        if r.entity in strong_entities:
            s += 1.0
        # cheaper jobs first at equal value: more evidence per GPU-hour
        s -= float(r.residues) / 4000.0
        return s

    # Select greedily, re-scoring after every pick so that cohorts chosen
    # earlier in THIS round are penalised too. Without this the first round
    # spends its whole batch on one cohort, because `covered` is empty.
    chosen = []
    for _ in range(k):
        remaining = pool[~pool.job_id.isin([c.job_id for c in chosen])]
        if remaining.empty:
            break
        sc = remaining.apply(score, axis=1)
        # Stable sort + frozen tie-break on job_id. Series.sort_values defaults
        # to an unstable quicksort with no tie rule, and round 1 holds three
        # exact tie groups INCLUDING the maximum, so the first pick of the
        # first round turned on row order. It happened to resolve toward a job
        # the fixed arm also runs, pulling the adaptive arm toward the fixed
        # queue and shrinking the very contrast being measured; the arm is
        # path-dependent, so that one choice propagated through all 4 rounds.
        order = pd.DataFrame({"s": sc.to_numpy(),
                              "job_id": remaining.job_id.to_numpy()},
                             index=remaining.index).sort_values(
            ["s", "job_id"], ascending=[False, True], kind="mergesort")
        best = remaining.loc[order.index[0]].copy()
        best["score"] = float(order.s.iloc[0])
        chosen.append(best)
        covered.add(best.primary_unit)

    picks = []
    for r in chosen:
        if r.entity in weak_entities:
            gap, eff = ("re-entry of a drug whose earlier construct resolved poorly",
                        "low; only if no better candidate remains")
        elif r.entity in strong_entities:
            gap = (f"{r.entity} already shows a high binding probability; a second "
                   f"construct ({r.uclass}) would confirm the lead target")
            eff = "confirm or move this drug within its cohort top ten"
        elif int(r.group) == 0:
            gap = (f"no structural evidence for a candidate adjacent to the 10/11 "
                   f"boundary in {r.primary_unit}")
            eff = "could flip top-ten membership directly"
        elif int(r.group) == 1:
            gap = f"no structural evidence for an original top-ten drug in {r.primary_unit}"
            eff = "could change ordering inside the top ten"
        else:
            gap = f"no structural evidence for a mid-list candidate in {r.primary_unit}"
            eff = "could promote a mid-list drug into the top ten"
        picks.append({"job_id": r.job_id, "gap": gap, "expected_effect": eff,
                      "policy_score": round(float(r.score), 3)})
    return picks
