# BioNeMo top-ten pilot — preregistration

**Committed before any GDSC2 response value is read.** Study branch
`study/bionemo-top10-gdsc`, cut from spec commit `8154e25`.

## Freeze

| Item | Value |
|---|---|
| Spec commit (branch point) | `8154e2507e0df2aee2790d239450af2f056f9ad1` |
| Frozen-input commit named in pilot §1 | `b26d3f08271bd4617540382474f40e5da3589b00` |
| `ranked_rows_with_admet.tsv` blob | `397dbf60492b9b09d34ca220aca9b0a4754e109f` |

The candidate table is **byte-identical** at `b26d3f08`, at `8154e25` and in the
worktree, so branching from the spec commit preserves the §1 freeze exactly. No
deviation. Row counts match §1: 1,497 rows, 615 early / 882 late, 277 entities,
36 units, 53 nonempty cohort/windows.

## PRISM exclusion

Enforced at file open by `prism_guard.py`, which patches `builtins.open`,
`gzip.open` and the pandas readers to raise on any path matching `prism`,
`drugcell`, `deepcdr`, `chemcpa`. `prism_guard.selftest()` runs at the top of
every stage and asserts the guard actually fires on two probe paths; a stage
cannot proceed if it does not. `prism_pri.tsv.gz` and `prism_sec.tsv.gz` sit in
the same directory as the GDSC matrices, so this is a live risk, not a formality.

GDSC1 is the only fitting/tuning source. GDSC2 is reserved for the blinded
primary evaluation. DrugCell and other cell-response predictors are excluded
from acquisition tools, ranker features and labels.

## Outcome definition (pilot §2)

`obs_sel` per (unit, chemical entity) = weighted mean, over the unit's in-key
screened lines with renormalized Celligner weights, of the drug's sensitivity
z-scored against a reference set of screened lines **excluding every evaluation
line of that unit's parent cancer** (leave-one-parent-out reference moments,
§2.3). Coverage rule, matching `scripts/79k`: `MIN_LINES = 2` measured in-key
lines and `MIN_WCOV = 0.25` of the unit's in-key weight, else unknown.
Zero-variance reference data yields unknown. Entities, not `pert_id`s, are the
unit of evaluation; duplicate `pert_id`s of one entity are collapsed by a
coverage-weighted mean (278 `pert_id`s → 277 entities).

## Frozen evaluability counts

Built by `build_outcomes.py`; frozen here before unblinding.

| Quantity | Count |
|---|---|
| Nonempty cohort/windows | 53 |
| Entities measured in GDSC2 | 46 of 277 (17%) |
| Entities measured in GDSC1 | 53 of 277 (19%) |
| **Top-ten evaluable windows** (>10 measured) | **20** |
| Independent parent cancers among those | **10** |
| Ordering-only windows (3–10 measured) | 10 |
| Unevaluable windows (<3 measured) | 23 |

Evaluable parents: BRCA-Basal, BRCA-Her2, BRCA-LumA, BRCA-LumB, TCGA-COAD,
TCGA-LUAD, TCGA-LUSC, TCGA-PRAD, TCGA-READ, TCGA-SKCM.

### The "prior audit's 16" — closed, not reconciled

**No reconciliation was performed; the user directed on 2026-12-08 that the
prior 16-window audit be ignored.** It could not be located in any case: no file
in this repository states 16 evaluable cohort/windows. Searched: all markdown
under `docs/` and `validation_run/`,
`docs/validation/lab_gpu_handoff/cohort_window_coverage.tsv` (which reports 53
`available` / 57 `no_ranked_output`, a different quantity — presence of ranked
output, not GDSC2 measurement), and `results/lincs/sensitivity_validation/`
(`overlap.tsv`, `t1_per_unit.tsv`, 68 gdsc2 unit rows). The nearest "16" in the
corpus is `docs/AUDIT_SPEC_Perturbation_Mechanistic_Incremental_Value.md:68`, a
units/drugs/median table unrelated to window evaluability.

**20 is the frozen count**, derived under the stricter rule the user specified:
exact chemical identity at entity level, duplicate entities collapsed, ≥2
measured in-tissue lines, ≥25% of cohort weight, and a verified outside-parent
reference set of ≥20 screened lines per unit. Applying the coverage rule changed
individual window counts versus a naive `pert_id` overlap (e.g. BRCA-Basal early
14 → 13, BRCA-Her2 late 24 → 23) but did not change how many windows clear ten.

### Correction to parent structure

An initial pass grouped `BRCA-Basal/Her2/LumA/LumB` under one `BRCA` parent by
name prefix. That is wrong: in `drug_reversal_split_v2_tf.tsv` these are four
separate parent **groups**, not strata. The COAD strata (`COAD-CIN-like`,
`COAD-MSI-like`) *do* roll up to parent `TCGA-COAD`, and their lines overlap
`TCGA-COAD`'s, so §4's rule — average evaluable window differences within a
parent, then weight parents equally — is what keeps the four COAD windows from
counting as four independent observations. Parent count is **10**, not 7.

## Arms

Per user direction (2026-12-08), both arms run on all 53 nonempty cohort/windows
and rank every eligible drug. GDSC2 measurement availability is hidden from the
acquisition agent.

| Arm | Status |
|---|---|
| Fixed rescoring | **Reconstruction.** No executable implementation of the fixed workflow exists anywhere in the repository or on any branch — only `docs/validation/Cohort_Drug_Rescoring_Design.md` and its lab prompt. Rebuilt from the design per §3 and labelled a reconstruction throughout. |
| BioNeMo adaptive | Pinned `NVIDIA-BioNeMo/bionemo-agent-toolkit` commit, Boltz-2 skill driving the existing local runner (`validation_run/scripts/s6_run_boltz.py`). No `NGC_API_KEY` on this host, so hosted NIM endpoints are unavailable; §3's local-tool fallback applies and is demonstrated in the trace. |

Reported as **BioNeMo-guided evidence collection with local Boltz-2 versus fixed
rescoring** — not as a test of NVIDIA-hosted NIM microservices. DiffDock
availability is recorded for both arms.

## Decision rule (pilot §4)

Better top-ten recovery requires a positive parent-balanced paired mean
difference with a 95% lower bound above zero and compliance with matched
ceilings. Upper bound below zero supports worse recovery. An interval spanning
zero is inconclusive. Bootstrap: 10,000 parent-block resamples paired across
arms, seed `20261208`, over the **10 parent cancers** confirmed by the user on
2026-12-08 (BRCA-Basal, BRCA-Her2, BRCA-LumA, BRCA-LumB, TCGA-COAD, TCGA-LUAD,
TCGA-LUSC, TCGA-PRAD, TCGA-READ, TCGA-SKCM). The four COAD windows
(`COAD-CIN-like`, `COAD-MSI-like`, `TCGA-COAD`) average within parent
`TCGA-COAD` before weighting, since their lines overlap and they are not
independent observations. With 10 parents the interval is reported as
**descriptive**, per §4's sparse-interval clause. Leave-one-parent-out
sensitivity and a Murcko-scaffold sensitivity analysis accompany it.
