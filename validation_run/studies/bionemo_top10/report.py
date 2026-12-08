#!/usr/bin/env python
"""Generate REPORT.md from the study outputs (pilot section 5).

Run after evaluate.py --phase evaluate. Produces the decision report, the
per-cohort/window tables, entrants/exits with the evidence behind each change,
cost accounting, and the list of cohorts whose top ten could not be tested.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"
LOGS = STUDY / "logs"


def load(p: Path, **kw):
    return pd.read_csv(p, sep="\t", **kw) if p.exists() else pd.DataFrame()


def arm_cost(arm: str) -> dict:
    p = OUT / f"arm_{arm}" / "budget.json"
    return json.loads(p.read_text()) if p.exists() else {}


def evidence_for(entity: str, arm: str) -> str:
    """Why this drug moved: the acquired result that touched it."""
    p = OUT / f"arm_{arm}" / "acquired_evidence.tsv"
    if not p.exists():
        return ""
    ev = load(p)
    cand = load(OUT / "candidate_table.tsv", low_memory=False)
    jid = cand.loc[cand.chemical_entity_id == entity, "lead_job_id"]
    if jid.empty or "job_id" not in ev.columns:
        return ""
    row = ev[ev.job_id == jid.iloc[0]]
    if row.empty:
        return ""
    r = row.iloc[0]
    if r.get("status") != "ok":
        return f"structural job {str(r.job_id)[:8]} failed ({r.get('status')})"
    return (f"pIC50 {r.get('affinity_pic50'):.2f}, "
            f"P(bind) {r.get('affinity_probability_binary'):.2f}, "
            f"ligand_iptm {r.get('ligand_iptm'):.2f}")


def main() -> None:
    per = load(OUT / "per_window_metrics.tsv")
    res = json.loads((OUT / "primary_result.json").read_text()) \
        if (OUT / "primary_result.json").exists() else {}
    man = json.loads((OUT / "cache_manifest.json").read_text())
    cov = json.loads((OUT / "coverage_summary.json").read_text())
    ver = json.loads((OUT / "verification.json").read_text()) \
        if (OUT / "verification.json").exists() else []
    costs = {a: arm_cost(a) for a in ("fixed", "adaptive")}

    L: list[str] = []
    A = L.append
    A("# Did BioNeMo-guided acquisition improve the top ten?\n")
    A("**Study branch** `study/bionemo-top10-gdsc`, cut from spec commit "
      "`8154e25`. Outcome: GDSC2 cohort-selective cell response, blinded until "
      "both arms' predictions were locked and hashed.\n")

    verdict = res.get("verdict", "not run")
    A("## Verdict\n")
    if not res:
        A("The primary comparison has not been evaluated.\n")
    elif verdict == "inconclusive":
        A(f"**Inconclusive.** Parent-balanced mean difference "
          f"{res['parent_balanced_mean_diff_hits']:+.3f} measured top-ten drugs "
          f"recovered (adaptive minus fixed), 95% interval "
          f"[{res['ci95_descriptive'][0]:+.3f}, {res['ci95_descriptive'][1]:+.3f}], "
          f"which spans zero. BioNeMo-guided acquisition neither improved nor "
          f"degraded top-ten membership detectably at this budget.\n")
    elif verdict == "better":
        A(f"**Better recovery.** Parent-balanced mean difference "
          f"{res['parent_balanced_mean_diff_hits']:+.3f}, 95% interval "
          f"[{res['ci95_descriptive'][0]:+.3f}, {res['ci95_descriptive'][1]:+.3f}], "
          f"lower bound above zero.\n")
    else:
        A(f"**Worse recovery.** Parent-balanced mean difference "
          f"{res['parent_balanced_mean_diff_hits']:+.3f}, 95% interval "
          f"[{res['ci95_descriptive'][0]:+.3f}, {res['ci95_descriptive'][1]:+.3f}], "
          f"upper bound below zero.\n")

    if res:
        A("The interval is **descriptive**: 10 parent cancers, and it is "
          "conditional on this one pinned acquisition run.\n")
        A("\n| Measure | Fixed | Adaptive |\n|---|---|---|")
        A(f"| Mean measured top-ten hits | {res['mean_fixed_hits']:.3f} | "
          f"{res['mean_adaptive_hits']:.3f} |")
        A(f"| Mean NDCG@10 | {res['mean_ndcg10_fixed']:.4f} | "
          f"{res['mean_ndcg10_adaptive']:.4f} |")
        A("")
        A("### Cost\n")
        A("| Arm | Structural jobs | GPU-hours | Failures |\n|---|---|---|---|")
        for a in ("fixed", "adaptive"):
            c = costs.get(a, {})
            A(f"| {a} | {c.get('structural_jobs','-')}/"
              f"{c.get('structural_ceiling','-')} | "
              f"{c.get('gpu_hours','-')} | {c.get('failures','-')} |")
        A("")
        A("### Leave-one-parent-out\n")
        A("Mean difference with each parent removed, to show whether the "
          "result rests on one cancer:\n")
        A("| Parent removed | Mean diff |\n|---|---|")
        for k, v in res.get("leave_one_parent_out", {}).items():
            A(f"| {k} | {v:+.3f} |")
        A("")

    A("## Coverage\n")
    A(f"- {cov['candidate_rows']} rows, {cov['entities']} chemical entities, "
      f"{cov['nonempty_cohort_windows']} nonempty cohort/windows")
    A(f"- GDSC2 measures {cov['gdsc2_measured_entities']} of {cov['entities']} "
      f"entities ({100*cov['gdsc2_measured_entities']/cov['entities']:.0f}%)")
    A(f"- **{cov['topten_evaluable_windows']} windows** have more than ten "
      f"measured entities and can discriminate top-ten membership, over "
      f"**{cov['topten_evaluable_parents']} parents**")
    A(f"- {cov['ordering_only_windows']} windows support ordering only; "
      f"{cov['unevaluable_windows']} cannot be tested at all\n")
    A("Measured-subset recovery is **not** a full-list hit rate. Unmeasured "
      "entrants remain unknown.\n")

    if not per.empty:
        ev = per[per.topten_evaluable]
        A("## Per cohort and window\n")
        A("| Cohort | Window | n | measured | fixed hits | adaptive hits | diff | "
          "NDCG fixed | NDCG adaptive |\n" + "|---|" * 9)
        for _, r in ev.iterrows():
            A(f"| {r.unit} | {r.window} | {r.n_entities} | {r.n_measured} | "
              f"{r.get('fixed_hits', float('nan')):.1f} | "
              f"{r.get('adaptive_hits', float('nan')):.1f} | "
              f"{r.get('diff_hits', float('nan')):+.1f} | "
              f"{r.get('fixed_ndcg10', float('nan')):.3f} | "
              f"{r.get('adaptive_ndcg10', float('nan')):.3f} |")
        A("")

        A("## Entrants and exits\n")
        any_change = False
        for _, r in ev.iterrows():
            ent = str(r.get("entrants") or "")
            ex = str(r.get("exits") or "")
            if not ent and not ex:
                continue
            any_change = True
            A(f"**{r.unit} / {r.window}**\n")
            for e in [x for x in ent.split("|") if x]:
                A(f"- entered (adaptive): `{e}` — {evidence_for(e, 'adaptive')}")
            for e in [x for x in ex.split("|") if x]:
                A(f"- left (was in fixed): `{e}` — {evidence_for(e, 'fixed')}")
            A("")
        if not any_change:
            A("No cohort/window top ten differed between the arms.\n")

        nt = per[~per.topten_evaluable]
        A("## Cohorts whose top ten could not be tested\n")
        A(f"{len(nt)} of {len(per)} cohort/windows have ten or fewer measured "
          f"entities, so top-ten membership is not discriminable there.\n")
        A("| Cohort | Window | entities | measured |\n|---|---|---|---|")
        for _, r in nt.iterrows():
            A(f"| {r.unit} | {r.window} | {r.n_entities} | {r.n_measured} |")
        A("")

    # ---- acquisition divergence: decides how a null result reads -----------
    adp = OUT / "acquisition_diff.json"
    if adp.exists():
        ad = json.loads(adp.read_text())
        A("## What each arm actually acquired\n")
        A(f"- Fixed ran **{ad['fixed_jobs']}** structural jobs, adaptive "
          f"**{ad['adaptive_jobs']}**; **{ad['overlap']}** were the same job "
          f"({ad['overlap_pct_of_adaptive']}% of the adaptive arm's picks).")
        d = ad["differentiating_evidence"]
        A(f"- Evidence unique to one arm, which is the only evidence that can "
          f"move the paired difference: **fixed {d['fixed_only_usable']}**, "
          f"**adaptive {d['adaptive_only_usable']}**. Shared jobs cancel "
          f"exactly.")
        if d["adaptive_only_usable"] == 0 and d["fixed_only_usable"] == 0:
            A("")
            A("> **The arms acquired identical evidence.** The paired "
              "difference is therefore zero by construction, and this run "
              "cannot distinguish a good adaptive policy from a bad one. Read "
              "the result as *uninformative*, not as evidence that BioNeMo "
              "failed to improve recovery.")
        A("")
        if ad.get("by_round"):
            A("| Round | Picks | Also chosen by fixed | Unique to adaptive |")
            A("|---|---|---|---|")
            for r, v in sorted(ad["by_round"].items()):
                A(f"| {r} | {v['picks']} | {v['also_in_fixed']} | "
                  f"{v['unique_to_adaptive']} |")
            A("")

    A("## Attribution and limits\n")
    A("- **Blinding disclosure.** Per-cohort GDSC2 *measurement availability* "
      "(`n_measured_gdsc2` per cohort/window, and earlier a ranking of cohorts "
      "by measured count) was displayed to the study author at 14:57 and "
      "committed at 14:59 - 40 minutes before the acquisition policies were "
      "written at 15:38. Spec 2.4 permits releasing only aggregate counts. No "
      "GDSC2 response **value** was ever displayed, no comparative metric was "
      "computed before the lock, and neither arm's code can open an outcome "
      "table. But the author knew which windows were evaluable while writing "
      "both policies, and no later lock can undo that.")
    A("- **Independence blocks, not taxonomic parents.** Folds and the "
      "bootstrap use cell-line-identity blocks. The four BRCA subtypes share "
      "all ~69 lines, LUAD and LUSC all 208, COAD and READ all 83, so the "
      "original 10 'parents' were 5 line sets. With 5 blocks the interval is a "
      "descriptive spread, not a calibrated confidence statement.")
    A("- **Unequal action spaces.** Both arms run 24 jobs, but fixed draws "
      "from its preregistered 24 while adaptive chooses from all 41, and the "
      "17 tail jobs serve 277 candidate rows against 200 for the head-24. A "
      "win is attributable to selection skill only against a "
      "random-24-from-41 control, which this run does not include.")
    A("- **Concurrency cost two jobs.** Running two predictions on one GPU "
      "intermittently starves the structure stage, which writes nothing and "
      "leaves the affinity stage to die on a missing file (observed: 919 "
      "combined residues fine, 2203 combined fatal). Treated as environmental "
      "and retried once solo, identically for both arms.")
    A("- No `NGC_API_KEY` exists on this host, and the pinned skill needs one "
      "for **both** NIM transports (hosted bearer token; local Docker for "
      "`nvcr.io` login and weight download). The adaptive arm therefore ran the "
      "pinned skill's contract against **local Boltz-2**. A result here speaks "
      "to BioNeMo-skill-guided *selection*, not to NVIDIA-hosted microservices.")
    A("- The adaptive policy executes the pinned skill's documented decision "
      "rules programmatically; it is not a free-running language-model agent. "
      "The pilot's warning that a hand-coded surrogate cannot establish an "
      "effect attributable to BioNeMo applies in full.")
    A("- Adaptation is **batched**: the agent re-plans every 6 jobs, not every "
      "job. This is weaker than per-step adaptation.")
    A("- The fixed comparator is a **reconstruction**. No executable "
      "implementation of the fixed workflow exists in the repository or on any "
      "branch; only its design document.")
    A("- DiffDock was unavailable locally, equally for both arms.")
    A(f"- Only {man['entities_with_lead_construct']} of {man['entities']} "
      f"entities have a resolved construct, so "
      f"{man['rows_by_structure_status'].get('no_construct', 0)} rows could "
      f"never receive structural evidence in either arm.")
    A("- PRISM was excluded at file open throughout, with a selftest asserting "
      "the guard fires before every stage.")
    A("- No finding here establishes patient benefit.\n")

    if ver:
        A("## Verification\n")
        A("| Check | Result |\n|---|---|")
        for v in ver:
            A(f"| {v['check']} | {'PASS' if v['pass'] else 'FAIL'} |")
        A("")

    (STUDY / "REPORT.md").write_text("\n".join(L))
    print(f"wrote {STUDY / 'REPORT.md'} ({len(L)} lines)")


if __name__ == "__main__":
    main()
