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

---

## Amendment 2 — 2026-12-08, after an independent audit

Four reviews of the committed code found defects that changed what the study
measures. All were fixed before the adaptive arm ran and before GDSC2 was
opened. This amendment records what changed and why, so the superseded design
stays legible.

### A. Independence blocks replace taxonomic parents (supersedes Amendment 1)

Amendment 1 set 10 parents from the group/stratum taxonomy. That was wrong,
and the error was mine: I verified the taxonomy rather than the cell lines,
even though this document had already collapsed the COAD strata on the grounds
that their lines overlap. Measured against the Celligner weights:

| pair | shared lines | fraction of smaller |
|---|---|---|
| every BRCA subtype pair | 68–69 | **1.00** |
| TCGA-COAD / TCGA-READ | 83 | **1.00** |
| TCGA-LUAD / TCGA-LUSC | 208 | **1.00** |

Not correlated cohorts — the same cells under different names. Every merged
pair is 1.00, so the collapse does not depend on the 0.50 threshold.

Consequences of the superseded design: for 8 of 10 parents the training fold
retained a sibling built from the same lines, so the fold measured
interpolation within a shared line set rather than generalisation to a
held-out cancer (measured leakage r = 0.73 READ→COAD, 0.56 LUSC→LUAD, 0.49
LumA→Basal, against r = 0.18 for an unrelated control); and the bootstrap
resampled 10 blocks that are really 5, giving an interval too narrow for a
rule that keys off its lower bound.

**Now:** blocks are connected components of the line-overlap graph
(`blocks.py`), with the disjointness assertion §2.3 required and the original
implementation never made. Evaluable: 10 parents → **5 blocks**. The bootstrap
resamples blocks. With 5 blocks the interval is reported as a descriptive
spread, not a calibrated confidence statement.

### B. Fold-specific reference moments

GDSC1 labels were z-scored against a reference that excluded only each unit's
own parent lines, so a fold's training labels were centred using the held-out
block's cells. Labels are now rebuilt per fold with the held-out block's lines
struck from the reference (`build_fold_labels.py`, 14 fold label sets).

### C. One shared scorer, fitted arm-neutrally

The fit sat inside the per-arm loop on that arm's own table, so acquiring
evidence for a training row moved mu, sd and beta and changed scores for rows
neither arm touched (audit: 231 of 251 rows changed rank under the real
budget). Each block's model is now fitted once on the frozen pre-acquisition
candidate table and applied unchanged to both arms, per §3.

### D. Training weights

Pairs were balanced per cohort-window, giving a cohort with two timepoints
twice the influence of one with a single timepoint — a fact about LINCS
coverage, not biology. And obs_sel is defined per (unit, entity) with no
window term, so a drug measured in both windows contributed the same outcome
twice: **402 labelled rows but 271 distinct responses, 131 duplicated, 0 of
which disagree on the label**. Pairs are now built per cohort and each row is
downweighted by its multiplicity; early and late predictions stay separate.

### E. Enforced blinding, and an honest disclosure

The lock phase now calls `prism_guard.blind()`, so opening the GDSC2 outcome
table raises for the rest of the process. The PRISM guard itself was
bypassable — an audit read real PRISM rows through
`pd.read_csv(Path(...).open("rb"))` — and now covers 14 vectors.

**Disclosure, which no lock can repair:** per-cohort GDSC2 *measurement
availability* (`n_measured_gdsc2` per cohort/window, and earlier a ranking of
cohorts by measured count) was displayed to the study author at 14:57 and
committed at 14:59, 40 minutes before the acquisition policies were authored
at 15:38. §2.4 permits releasing only aggregate counts. No GDSC2 **response
value** was ever displayed, no comparative metric was ever computed before the
lock, and neither arm's code can open an outcome table (asserted across 7
modules, and the check is verified to catch an injected read). But the author
knew which windows were evaluable while writing both policies, and that cannot
be undone. Weak evidence against influence: neither policy references
measurement counts, and the fixed queue spends budget on CESC-AD, PCPG-PGL and
TCGA-OV, which are *not* evaluable.

### F. Acquisition failures and the retry rule

Two jobs fail reproducibly on this hardware at 1620 and 2221 residues (peak
~47 GiB of 49 GiB); these stand as genuine failures for both arms.

Separately, 2-way concurrency on one GPU causes an intermittent failure when
the concurrent pair is large: the structure stage finds no room, writes
nothing, and the affinity stage then dies on a missing `pre_affinity_*.npz`,
surfacing as a misleading `FileNotFoundError`. Observed: 526+393 = 919
combined residues, both fine; 993+1210 = 2203 combined, the 993 died at 115 s.
This is a consequence of the concurrency decision, not of any job.

**Rule, applied identically to both arms:** a `FileNotFoundError` of this form
is environmental and is retried once, solo, with the original attempt released
from the structural budget and the retry counted; its GPU seconds stay
charged. Both arms ran under identical conditions (concurrency 2); conditions
were not changed mid-experiment.

### G. Adaptive tie-break

`choose_next` used an unstable sort with no tie rule. Round 1 holds three
exact tie groups including the maximum, and the tie resolved toward the fixed
arm's queue position 2 — leaking the preregistered ordering into the adaptive
arm and shrinking the contrast. Now a stable sort with a frozen `job_id`
tie-break, verified order-invariant.

### H. Action space, stated rather than equalised

Both arms run 24 structural jobs — identical ceilings. Fixed draws its 24 from
its preregistered queue positions 1–24; adaptive chooses 24 from all 41. That
asymmetry is **not** corrected, because capping adaptive's pool at the same 24
would force it to run all 24, producing identical evidence and a paired
difference of exactly zero by construction.

The confound is therefore reported, not removed: the 17 tail jobs adaptive can
reach serve 277 candidate rows against 200 for the head-24, and the adaptive
score rewards `n_rows`. A win is attributable to selection skill **only**
against a random-24-from-41 control, which is not part of this run.

The known-impossible 2221-residue job is left in the pool rather than
quarantined, since removing it after the fixed arm already spent a slot on it
would favour the adaptive arm.
