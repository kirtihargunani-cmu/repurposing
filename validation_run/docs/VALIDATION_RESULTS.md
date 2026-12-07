# Repurposing validation run — results

Spec: `docs/validation/Repurposing_Validation_Spec.md` @ `6cdc8a48c9f9d5a7cdd59278ae03898852fffd76`
Branch: `codex/repurposing-validation-handoff`
Lab checkout: `/home/kirti/projects/repurposing-validation`
Run date: 2026-12-07

Three questions were asked and are answered separately below, because the evidence behind them is
of very different strength:

1. Do ADMET-AI, MiniMol and Deep-PK differ measurably against measured properties?
2. Does BAPULM reproduce measured binding affinities on the five pilot pairs?
3. Do the Boltz-2 pilot poses reproduce experimental structures?

Large artifacts stay on the lab machine. `validation_run/outputs/run_manifest.tsv` lists every one
with size and sha256, and marks which are committed.

---

## 0. Reproduction of the prior run

Checked before anything new was computed, since every comparison below is layered on it.

| quantity | prior run | this run | status |
|---|---|---|---|
| entities | 277 | 277 | exact |
| MiniMol entity×endpoint predictions | 6,094 | 6,094 | exact |
| joined ranked rows | 1,497 | 1,497 | exact |
| measured subset | 176 pairs / 93 entities | 176 / 93 | exact |
| TDC benchmark rows | 81,809 | 81,809 | exact |

The production ranking `validation_run/outputs/ranked_rows_with_admet.tsv` still has its original
**1,497 rows in their original order** — verified by hashing the ordered `pert_id|cmap_name|unit|
window` key and comparing against the committed copy at `HEAD`; the fingerprints match.

Two discrepancies were investigated rather than absorbed:

- **solubility 1997 vs 1995.** Two molecules (`3-methyl-n-oxidepyridine`, `n-oxidenicotinic acid`)
  carry chemically invalid SMILES (`[NH+2]`, `[CH-]`) that RDKit rejects. They are dropped, not
  silently recounted.
- **apparent row-count mismatches elsewhere** are duplicate InChIKeys, not losses — e.g. `ppbr_az`
  has 559 rows over 343 distinct structures. Molecules whose duplicate rows carry *contradictory*
  labels are dropped and counted in `validation_run/outputs/s15_notes.json` (140 for `ppbr_az`).

---

## 1. ADMET-AI vs MiniMol vs Deep-PK

### 1.1 What was frozen before scoring

`validation_run/outputs/endpoint_crosswalk.tsv` fixes, per endpoint, the unit, the positive class,
the metric and the Deep-PK field, **before** any metric was computed. Status counts: 17
`comparable`, 3 `convertible`, 2 `separate_task`.

Two deliberate separations, both required by the spec:

- **Clearance.** Deep-PK's `[Excretion/Clearance]` is *total systemic* clearance. TDC's
  `clearance_hepatocyte_az` and `clearance_microsome_az` are *intrinsic* clearance in different
  units. These are not the same quantity, so they are marked `separate_task` and Deep-PK is not
  scored against them. This is a definitional decision, not missing data.
- **Half-life.** Deep-PK returns only a ≥3 h class, never hours. Error in hours is therefore
  reported only for MiniMol and ADMET-AI; all three are compared on the derived ≥3 h binary task.

### 1.2 Deep-PK API: two schema findings

- The **live** response schema is `[Category/Endpoint] Predictions|Probability|Interpretation`,
  not the documented `Predictions_<cat>_<model>`. Anything written against the published docs
  silently parses nothing.
- `Probability` is **P(one fixed class per endpoint)**, and the `Predictions` label is simply that
  probability thresholded at 0.5. It is *not* P(the label named in that row). Verified exhaustively
  at final coverage: across all 3,666 scored molecules the half-life field gives `< 3hs` whenever
  p<0.5 (3,352/3,352) and `>= 3hs` whenever p>0.5 (422/422), with **zero** exceptions and no ties.
  Across all 275,502 parsed predictions the only apparent violations anywhere are 48 exact p=0.5
  ties, where the threshold itself is ambiguous.

The adapter (`s11_deeppk_api.py`) persists the job ID before polling, never auto-resubmits an
ambiguous acknowledgement, submits only structures, and sends no contact address.

### 1.3 Training-overlap audit — the result that reframes everything else

Provenance was treated as a hypothesis and tested (`s19_overlap_audit.py`).

**The probe.** A model fit on labelled molecules reproduces those labels better than it predicts
unseen ones. Each model is scored separately on TDC `train_val` and TDC `test` molecules; the gap
is the exposure signal. This works without re-running anything because molecules that are *test*
for one endpoint are *train_val* for another.

**The positive control.** MiniMol heads refit here on `train_val` from the frozen embeddings, where
exposure is certain by construction, then scored in-sample and out-of-sample.

| model | exposure | median AUROC gap (train_val − test) | endpoints |
|---|---|---|---|
| MiniMol control refit | **certain** | **+0.125** (max +0.473) | 13 |
| ADMET-AI | documented: trained on the TDC ADMET group | **−0.010** (max +0.045) | 13 |
| Deep-PK | measured: median 80.9% of each TDC test set is in its training data (§9.4) | **−0.031** (max +0.101) | 10 |

**Reading.** The probe is clearly sensitive: certain exposure shows up as a large positive gap.
ADMET-AI's gap is approximately zero and if anything slightly favours *test*. So **ADMET-AI's
TDC-test numbers carry no detectable memorisation of the train_val labels**, and the common
assumption that its benchmark wins are inflated is not supported by this evidence. Deep-PK behaves
the same way.

**The limitation that survives — and how it was closed.** The probe cannot detect a model trained
on the *whole* dataset, test split included: such a model is equally exposed to both partitions and
shows no gap either. Deep-PK's near-zero gap was therefore uninformative, not exculpatory. That
hole has since been closed directly by measurement rather than by argument: Deep-PK publishes its
per-endpoint splits, and **a median 80.9% of each TDC test set is inside them** (§9.4). Deep-PK's
−0.031 row above should be read as the predicted signature of full-dataset training, not as
evidence of clean held-out performance. ADMET-AI's row is unaffected: its gap is near zero *and*
its training set is the TDC `train_val` split by construction, so there is no third partition for
it to have absorbed.

### 1.4 Endpoint-by-endpoint result

Full table: `validation_run/outputs/admet_endpoint_decisions.tsv` (one row per endpoint, with the
metric values, the n, the verdict, the reason and the exposure of each arm). Supporting tables:
`admet_three_way_metrics.tsv` (69 rows), `admet_paired_bootstrap.tsv` (paired scaffold-cluster
bootstrap, 2,000 resamples, seed 20261207).

A comparison counts as **resolved** only if the paired bootstrap 95% interval for the difference
excludes zero *and* at least 10 compounds are in the three-way intersection.

**Tally over 23 endpoint rows (final coverage): 5 support Deep-PK, 1 supports ADMET-AI, 1 supports
MiniMol, and 16 are unresolved.**

Resolved in favour of **Deep-PK**: `ames` (n=1,450), `pgp_broccatelli` (245),
`cyp2c9_substrate_carbonmangels` (135), `cyp3a4_substrate_carbonmangels` (134), `ld50_zhu` (133).
In favour of **ADMET-AI**: `cyp2d6_substrate_carbonmangels` (133). In favour of **MiniMol**:
`half_life_obach` in hours, where Deep-PK cannot compete at all since it returns no hours.

Two endpoints moved as coverage grew, and both movements are reported rather than the earlier
verdict being quietly kept:

- `pgp_broccatelli` was resolved for Deep-PK at low coverage, became **unresolved** at intermediate
  coverage, and is **resolved for Deep-PK again** at the final n=245. A verdict that flips twice on
  roughly 200 compounds is a weak verdict regardless of which side it lands on, and it should be
  read as "Deep-PK is probably ahead here" rather than as a settled result.
- `ppbr_az` supported ADMET-AI on mean absolute error but is now **unresolved**: ADMET-AI has the
  lower MAE while MiniMol has the lower *median* absolute error, so ADMET-AI's win is being carried
  by a small number of large errors in the other arms rather than by typical-case accuracy. The
  mean/median robustness check (§1.4a) downgrades it for that reason. `lipophilicity_astrazeneca`
  is downgraded the same way, there because of Deep-PK's numeric blow-ups.

The dominant reason for "unresolved" is sample size, not similarity of the models: outside Ames the
three-way overlap is 23–216 compounds, where differences of a few AUROC points cannot be separated
from sampling noise. This is a power limitation, and it is reported as such rather than being
presented as "the models are equivalent".

### 1.4a Deep-PK emits numerically invalid values

Found while checking why Deep-PK's lipophilicity MAE was an order of magnitude above the other two
models'. It is not an accuracy difference. `validation_run/outputs/deeppk_output_sanity.tsv`, at
final coverage:

- **273 numeric blow-ups** (|value| > 1e6) across **15 of 24** regression fields, with log D values
  observed down to **−5.2 × 10²⁶**.
- **346 of 3,774 plasma-protein-binding predictions (9.17%) fall outside the physically possible
  0–100% range**, reaching +121%.

On lipophilicity (n=149), Deep-PK's **median** absolute error is **0.140 — the best of the three
models** (ADMET-AI 0.219, MiniMol 0.450), with Spearman 0.869, while its *mean* absolute error is
13.1 and its RMSE is 155. A handful of broken outputs, not poor prediction, drives the mean.

Two consequences, both applied:

1. Every regression verdict is now cross-checked against median absolute error. Where the mean and
   the median disagree, the endpoint is **downgraded to unresolved** and flagged
   (`robust_check` column) rather than being decided on the mean. This affects `ppbr_az`,
   `lipophilicity_astrazeneca`, both clearance endpoints and `caco2_wang`.
2. Invalid values are counted and kept visible, never silently dropped, since they are a real
   property of the predictor.

**Any use of Deep-PK's regression outputs must range-check them first.**

### 1.5 Ames — given particular attention

Ames is the one endpoint with real statistical power (n=1,451 on the archived TDC test split) and
was singled out because the two pre-existing models agreed only weakly there.
(`validation_run/outputs/ames_focus.tsv`)

| | AUROC | accuracy | sensitivity | precision | calls positive |
|---|---|---|---|---|---|
| MiniMol | 0.837 | 0.758 | 0.780 | 0.807 | 0.576 |
| ADMET-AI | 0.930 | 0.855 | 0.910 | 0.855 | 0.634 |
| Deep-PK | 0.977 | 0.950 | 0.969 | 0.948 | 0.609 |

Measured prevalence 0.596. All three pairwise AUROC differences are resolved by the paired
bootstrap (MiniMol−ADMET-AI −0.092 [−0.116, −0.069]; MiniMol−Deep-PK −0.140 [−0.166, −0.113];
ADMET-AI−Deep-PK −0.048 [−0.064, −0.032]).

Rank agreement between the model scores:

| pair | Spearman | binary agreement |
|---|---|---|
| MiniMol vs ADMET-AI | +0.787 | 0.821 |
| MiniMol vs Deep-PK | +0.615 | 0.773 |
| ADMET-AI vs Deep-PK | +0.828 | 0.870 |

**The weak agreement was MiniMol being wrong, not the endpoint being ambiguous.** MiniMol is the
odd arm out (lowest agreement with both others) *and* the least accurate; the two models that agree
best with each other are the two most accurate. A frozen-embedding linear head is simply a weak
Ames predictor.

**Caveat on the Deep-PK number, which should not be taken at face value.** Two independent reasons.

*First, the number exceeds what the assay supports.* 0.950 accuracy against a fixed label set is
above the Ames assay's own reproducibility: the Ames II collaborative study reports 84.2% overall
agreement (16/19 compounds) with standard Ames results, and a European 19-laboratory study found
only 60–80% of results within a half- to two-fold band. If the labels carry that much irreducible
disagreement, a model that genuinely generalises to unseen compounds cannot reach 95% accuracy
against them — unless it has already seen those specific labels.

*Second, there is a concrete mechanism for overlap.* Per the Deep-PK paper (Nucleic Acids Research
2024, 52:W469), its training data was assembled from four existing tools — **ADMETlab 2.0,
Interpretable-ADMET, toxCSM and pkCSM** — and split **randomly** 8:1:1. Those sources are themselves
compiled from the public Ames compilations that TDC's `ames` endpoint also draws on, and a *random*
split provides no structural barrier between a molecule in Deep-PK's training set and the same
molecule in TDC's test split. So overlap is not merely unexcluded; it is the expected case.

The gap probe of §1.3 cannot settle this, because training on the full dataset produces no
train/test gap.

**This was left as an open hypothesis in the first pass. It has since been measured, and it was
correct** — see §9.4. Deep-PK's own published splits contain **89.3% of the TDC `ames` test set**,
and on the 154 molecules it did not train on its AUROC falls **0.9777 → 0.9087**, behind ADMET-AI's
0.9397. The conclusion stands and hardens: **Deep-PK's Ames advantage is an artefact of training
overlap, and must not justify replacing the current ADMET arm.**

Its other wins separate rather than share that fate, which is the value of having measured
per-endpoint rather than reasoned globally:

- `cyp2c9_substrate_carbonmangels` (77.9% overlap) and `ld50_zhu` (84.3%) behave like Ames — the
  lead passes to ADMET-AI on the clean subset.
- `cyp3a4_substrate_carbonmangels` (82.0%) keeps its lead on the 25 clean molecules, but 25 is thin
  support.
- **`pgp_broccatelli` is the exception and the one to keep.** Only 15.5% of that test set is in
  Deep-PK's training data, and the win barely moves on the 221 clean molecules (0.9887 → 0.9880).
  This margin is real.

Note also that a random rather than scaffold split makes Deep-PK's *own* published accuracy figures
optimistic relative to scaffold-split evaluation; §8.6 puts a number on that premium (+0.14 AUROC
on `dili` for a ridge head, which is a lower bound for a higher-capacity network).

### 1.6 Half-life: a reportable defect in Deep-PK

On the derived ≥3 h task Deep-PK scores **AUROC 0.319 (n=130 three-way)** — below chance, i.e. the
classifier ranks *inversely* to measured terminal half-life. MiniMol reaches 0.788 and ADMET-AI
0.721 on the same compounds. The inversion held at every coverage level reached during this run
(0.329 at n=118, 0.319 at n=130), so it is not an artefact of which compounds happened to score.

This was checked for a parsing error on our side and is not one. On an independent
Deep-PK-vs-measured overlap (n=79, computed directly from the raw payload) the AUROC is 0.334. The
model calls only 5 of 56 drugs with measured half-life ≥3 h as ≥3 h, and assigns its single highest
P(≥3 h) in that set (0.827) to a drug whose measured half-life is 1.69 h. The direction of the
`Probability` field was verified exhaustively against the label (§1.2), so the inversion is in the
model, not the mapping.

**Deep-PK's half-life endpoint should not be used.** Whether this reflects a different half-life
definition or a defective model cannot be determined from outside, but either way its output is not
usable as a ≥3 h call here.

### 1.7 Coverage: the Deep-PK batch failures, and their actual cause

Deep-PK was rejecting whole batches with `{"status": "ERROR while running!"}`. The first diagnosis
was wrong, and is recorded here because it shaped several intermediate numbers: bisection showed
the failures were content-dependent rather than size-dependent (10 molecules succeeded, 100 failed,
yet 277- and 1,451-molecule batches both succeeded), and that was reported as the cause. It was not
a cause, only a symptom — "some molecule in there" is not an explanation.

**The real cause, established by controlled test rather than inferred.** A single SMILES containing
a disconnected fragment — a `.`, i.e. a salt, hydrate or co-crystal — makes the service reject the
*entire* submission and return nothing for any molecule in it. A 4-molecule batch whose only
multi-fragment member was `…C2.[Br-]` failed; the identical batch with that one counterion stripped
returned all 4 predictions. Batch size is irrelevant.

This explains the pattern exactly. Of the ~275 molecules that had never scored, only **12** were
actually salts; the other ~263 were bystanders in a poisoned batch. All 7 salt-free recovery
batches submitted after the diagnosis succeeded (`rec_00`…`rec_06`, all exit 0).

`s11_deeppk_api.py` now refuses at submission any batch containing a `.` SMILES, naming the
offender, rather than discovering it as a whole-batch failure. It refuses rather than silently
desalting: stripping a counterion changes the chemical entity, and downstream identity
reconciliation requires an exact InChIKey match against the source record, so that is the caller's
decision to make.

**Final coverage: 3,666 of 3,678 distinct submitted molecules scored, 275,502 parsed predictions,
54 complete batches**, up from 1,728 at the start of this run. The 12 unscored molecules are
precisely the 12 multi-fragment structures, and they are genuinely unscorable by this service in
their submitted form, not a transient failure. 48 polarity flags were raised and all 48 are exact
p=0.5 ties. The submitted-vs-returned structure check passes on every row, but note what that
proves: Deep-PK echoes the submitted SMILES verbatim, so the check verifies positional alignment,
not the service's structure parsing (see §5.1).

Molecules that never score are kept visible as unscored rather than dropped, so every `n` in the
tables is the number actually scored.

An adapter defect was found and fixed during this: a bare `{"status": ...}` that was not
`"running"` was being cached as a *result*, which would have silently turned a rejected batch into
an empty but "complete" one. It now raises and records `service_error` instead. Three batches
cached under the defective behaviour were deleted and resubmitted.

---

## 2. BAPULM affinity on the five pilot pairs

### 2.1 Two defects found in the shipped tool

Both are in AgentD pinned at `2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b`, both verified in source,
and both are reported because they affect how any BAPULM number should be read.

**Non-determinism.** `agentD/tools/BAPULM.py:102-103` passes `deterministic_eval=True` to the
MoLFormer *tokenizer*, where it is an ignored keyword, and passes nothing to the *model*, which
therefore keeps `config.json`'s `"deterministic_eval": false`. MoLFormer's linear attention then
redraws its random Fourier features on every forward pass, because the guard tests
`not self.deterministic or self.training` and `model.eval()` does not clear the first term. The
checkpoint's own feature-map weights are present and simply overwritten. **The shipped tool returns
a different pKd on every call.** Both values are reported below: the deterministic one (the
checkpoint's intended answer) and the as-shipped distribution over 20 repeats.

**SMILES-form sensitivity.** The same molecule, same InChIKey, written as two different but valid
SMILES strings, gives predictions differing by 0.257 pKd. Any BAPULM number is therefore conditional
on the exact input string, which is recorded alongside each prediction.

### 2.2 Predicted values

| pair | coverage | pKd (deterministic) | pKd (as shipped, mean ± sd, n=20) | range |
|---|---|---|---|---|
| acyclovir–PNP | complete | 6.646 | 6.342 ± 0.634 | — |
| dabrafenib–BRAF | complete | 7.655 | 7.520 ± 0.180 | — |
| palbociclib–CDK4/CCND1 | **subunit only (CDK4)** | 7.613 | 7.651 ± 0.155 | — |
| digoxin–ATP1A1/ATP1B1 | **subunit only (ATP1A1)** | 8.007 | 8.031 ± 0.237 | — |
| nicardipine–CACNA1C | complete | 4.916 | 4.766 ± 0.105 | — |

BAPULM accepts one protein sequence. For the two complexes a single named subunit was used and the
row is labelled `subunit_only`; chains were never concatenated. Nicardipine–CACNA1C is carried here
independently of its Boltz-2 GPU failure, as required.

### 2.3 Against measured binding data

Every measurement was curated from ChEMBL, BindingDB and the primary papers with chemical identity,
species, construct, mutation status, assay type, units, conditions, assay ID and citation preserved,
and inequality qualifiers kept verbatim rather than collapsed. Full table:
`validation_run/outputs/bapulm_affinity_comparison.tsv`.

Measurements are grouped by **stratum** (direct binding Kd, enzyme IC50, cellular response,
radioligand displacement, functional electrophysiology) and **never mixed across strata**, because
a Kd from a lysate competition pulldown and an IC50 from intact cells are not the same quantity.

Per-pair, against the most directly comparable stratum:

| pair | stratum | measured | BAPULM pKd | signed error | note |
|---|---|---|---|---|---|
| dabrafenib–BRAF | direct binding Kd | 7.658 (22 nM, Klaeger 2017 kinobeads) | 7.655 | **−0.003** | the *only* Kd that exists for this pair; see ranking below |
| dabrafenib–BRAF | enzyme IC50 | 8.01–9.40 | 7.655 | −0.36 to −1.74 | under-predicts the enzymatic potency |
| palbociclib–CDK4 | Ki | 8.52, 9.10 | 7.613 | −0.91, −1.48 | **subunit only**; measured on CDK4/cyclin D1 |
| palbociclib–CDK4 | direct binding Kd | 6.243 (572 nM) | 7.613 | **+1.37** | **subunit only**; only Kd on CDK4, disagrees ~50× with enzyme IC50 |
| digoxin–ATP1A1/B1 | direct binding Kd | 7.060 (87 nM, human α1β1) | 8.028 | **+0.97** | **subunit only**; 7 further human Kd span 6.96–7.60 |
| digoxin–ATP1A1/B1 | direct binding Kd | 8.553 (2.8 nM, pig) | 8.028 | −0.53 | species *and* method mismatch; not averaged in |
| acyclovir–PNP | Ki | 4.041 (91 µM, Tuttle & Krenitsky 1984) | 6.646 | **+2.61** | no Kd and no enzyme IC50 exists for this pair |
| nicardipine–CACNA1C | radioligand Ki | 9.076 (0.84 nM, rat cortex) | 4.916 | **−4.16** | no direct Kd exists in any species |
| nicardipine–CACNA1C | functional IC50 | 4.62–5.02 (9.6–24 µM, human Cav1.2) | 4.916 | ≈ −0.30 | matches the functional, not the binding, scale |

Two curation points that materially affect these numbers:

- **A ChEMBL record for acyclovir–PNP of Ki = 100 nM is a ~1000× curation error** and was quarantined
  before scoring. The same ChEMBL assay holds acyclovir *diphosphate* at 8.7 nM, which is the real
  source of that value. An earlier pass of this analysis consumed it; the final numbers do not. The
  accepted 91 µM is independently corroborated at 90 µM by the 1PWY paper (PMID 12914786).
- **The dabrafenib "Kd 0.9 / 3.6 nM" figures in PLoS One 2013;8:e67583 belong to the TAMRA-labelled
  tracer, not to dabrafenib**, and are excluded.

Direct Kd simply does not exist for two of the five pairs (acyclovir–PNP, nicardipine–CACNA1C), and
exists as a single lysate-competition measurement for two more. Only digoxin has a real
equilibrium-binding series. That is a property of the literature, not a gap in the search.

**The two subunit-only pairs are assessed against a compatible assay, as required — and they are
not equally defensible.**

*No isolated-subunit assay exists for either.* CDK4 is catalytically inert without a D-type cyclin,
so every kinase-activity value — including those ChEMBL files under the single-protein target
CHEMBL331 — must have used the complex; ChEMBL's single-protein label does **not** imply an
isolated-subunit assay. Every Na,K-ATPase measurement likewise uses α/β, α/β/FXYD or native
membranes.

*But the structural situation differs.* The cardiotonic-steroid pocket lies entirely within the α
subunit, so scoring an α-only prediction against α1β1 values is defensible, and the comparison is
limited to that pocket. For CDK4 it is not: cyclin D binding reorganises the kinase, so a CDK4-only
sequence is missing something the measurement depends on. **The palbociclib row should therefore be
read as the weaker of the two subunit-only comparisons**, and its one available Kd (572 nM) itself
disagrees ~50× with the CDK4/cyclin D1 enzyme IC50 of 11–13 nM. Both rows are labelled
`subunit_only` in the output table.

**Nicardipine shows why a single "measured affinity" is not well defined here.** Its measured values
span five log units — 0.84 nM by radioligand displacement on depolarised rat cortical membranes,
versus 9.6–24 µM by patch clamp on human Cav1.2. Dihydropyridine affinity is strongly
state-dependent, and isolated membranes sit at ~0 mV, i.e. the high-affinity inactivated state.
BAPULM's 4.92 is a 4.2-log error against the binding Ki and a ~0.3-log match against the functional
IC50. Which is "correct" depends entirely on which assay you compare to, so **this pair is reported
as assay-dependent rather than as a hit or a miss.**

### 2.4 Within-target ranking — the test five pairs can actually support

Five unrelated targets do not form a panel, and aggregate error across them would be meaningless.
The answerable question is whether BAPULM ranks ligands correctly *within* one target, using control
ligands measured in the same assay. Full table:
`validation_run/outputs/bapulm_within_target_ranking.tsv`.

| target | stratum | distinct ligands | Spearman | median abs error |
|---|---|---|---|---|
| PNP | Ki | **12** | **−0.276** | 2.562 |
| BRAF | direct binding Kd | 7 | +0.179 | 1.772 |
| BRAF | enzyme IC50 | 3 | +0.350 | 0.918 |
| BRAF | cellular response | 3 | +0.224 | 0.656 |
| CDK4 | direct binding Kd | 7 | **−0.203** | 0.974 |
| CDK4 | enzyme IC50 | 6 | +0.616 | 0.506 |
| ATP1A1/B1 | direct binding Kd | 8 | +0.059 | 0.488 |
| ATP1A1/B1 | Ki | 6 | +0.491 | 0.998 |
| CACNA1C | radioligand displacement | 11 | **−0.251** | 3.857 |
| CACNA1C | functional electrophysiology | 7 | +0.120 | 1.544 |

**Across 10 target/assay groups covering all five targets and 3–12 control ligands each, the median
within-target Spearman is +0.149, and 3 of 10 are negative.** On the two largest series — 12 PNP
ligands and 11 CACNA1C ligands — the correlation is *negative*. On the cleanest series, seven BRAF
ligands with Kd from a single assay spanning 3.6 log units, it is +0.18.

**BAPULM does not rank ligands within a target.**

The mechanism is visible in the raw numbers: BAPULM's predictions are **compressed toward its
training mean of 6.51**. Measured BRAF Kd spans 4.52–8.16 while predictions span only 6.62–8.02.
Sorafenib, a measured non-binder at this target (Kd > 30 µM, p 4.52), is predicted at 7.42 — a
~2.9-log over-prediction, and *above* several genuinely potent binders. Rebastinib (p 4.59) is
predicted 6.99.

**Consequence for the pipeline.** The near-exact dabrafenib–BRAF Kd match in §2.3 is not evidence
that BAPULM works; it is one point landing where a compressed predictor's output happens to sit.
BAPULM should not be used to discriminate strong from weak binders at a target, which is what drug
repurposing triage requires of it.

---

## 3. Boltz-2 pose validation

Full table: `validation_run/outputs/boltz_pose_validation.tsv` (12 rows = 4 pairs × 3 samples).
References were selected and documented **before** model errors were examined; each row records the
PDB ID, chain mapping, ligand-name mapping, sequence identity and every reference mismatch.

Ligand heavy-atom RMSD is pocket-aligned and symmetry-aware (DockQ small-molecule mode, after
trimming both chains to a 1:1 aligned residue correspondence via BLOSUM62 global alignment).
Contacts use the spec's 4 Å rule. Top-confidence pose first; all three samples shown.

| drug / target | sample | top? | ligand ipTM | RMSD (Å) | precision | recall | F1 | ref |
|---|---|---|---|---|---|---|---|---|
| acyclovir / PNP | 0 | **yes** | 0.988 | **0.922** | 0.857 | 1.000 | 0.923 | 1PWY |
| | 1 | no | 0.983 | 0.945 | 0.923 | 1.000 | 0.960 | |
| | 2 | no | 0.985 | 0.929 | 0.857 | 1.000 | 0.923 | |
| dabrafenib / BRAF | 0 | **yes** | 0.981 | **0.467** | 1.000 | 0.842 | 0.914 | 5CSW |
| | 1 | no | 0.983 | 0.397 | 0.900 | 0.947 | 0.923 | |
| | 2 | no | 0.976 | 0.424 | 0.842 | 0.842 | 0.842 | |
| digoxin / ATP1A1+ATP1B1 | 0 | **yes** | 0.838 | **1.741** | 0.750 | 0.857 | 0.800 | 7DDH |
| | 1 | no | 0.787 | 1.975 | 0.813 | 0.929 | 0.867 | |
| | 2 | no | 0.808 | 2.106 | 0.813 | 0.929 | 0.867 | |
| palbociclib / CDK4+CCND1 | 0,1,2 | — | 0.985–0.988 | **unknown** | — | — | — | none |

All three scored pairs are sub-2.1 Å on every sample, and under the conventional 2 Å success
criterion the top-confidence pose succeeds in all three. Confidence ordering is not informative
here: for dabrafenib and digoxin the top-confidence sample is not the most accurate one, though the
spread is small.

**Reference caveats, each of which limits the claim:**

- **acyclovir / 1PWY** — the only human PNP entry containing acyclovir. 2.80 Å, R-free 0.301,
  2004-era refinement, 5 intermolecular clashes flagged on the ligand. The deposited asymmetric unit
  holds one chain while the biological unit is a homotrimer, so a neighbouring subunit's Phe159*
  is absent from the second shell. A sulfate occupies the catalytic phosphate subsite 4.0 Å from
  acyclovir O1′; the model has no such ion.
- **dabrafenib / 5CSW** — 2.66 Å, wild-type at V600, chosen over 4XV2 (2.50 Å, better density) which
  carries V600E that the modelled canonical sequence does not. 5CSW's 15 engineered solubilising
  mutations all lie outside the dabrafenib contact shell (I463–F595).
- **digoxin / 7DDH** — **species mismatch: pig, not human.** No human ATP1A1–digoxin structure
  exists; all 17 P05023 entries were enumerated and the cardiac-glycoside ones carry ouabain. Human
  and pig α1 are 98.33% identical and all 20 residues within 4.5 Å of digoxin are identical, so the
  claim is limited to a conserved pocket. 7DDH also carries an FXYD2 subunit absent from the model.
  Numbering: 7DDH auth number + 7 = human P05023 number.
- **palbociclib — pose accuracy is UNKNOWN.** All six experimental entries containing palbociclib
  (LQQ) are either a different protein (2EUF, 5L2I CDK6; 7N7O PI5P4K2A; 9PDE/9PDF/9PDG HIV-1 TAR
  RNA). All 15 CDK4 and all 11 cyclin D1 entries were enumerated; none contains LQQ. Scoring against
  the nearest alternatives would change either the ligand (atirmociclib in 9CSK, abemaciclib in
  7SJ3) or the protein (CDK6, 70.7% identical). Neither supports a claim about this pose, so none
  was used. The search is recorded in the table's `selection_criterion` field.

**nicardipine–CACNA1C** is carried as **zero recovered poses**, with the documented CUDA
out-of-memory failure (2,221 residues; the exception is swallowed at `boltz2.py:1128` and
`writer.py:60` then writes nothing, so the process exits 0 having produced no structure). The failed
configuration was not repeated.

---

## 4. Evidence still missing

Stated explicitly, because several conclusions above are bounded by these gaps rather than by the
models.

**Statistical power.** 16 of 23 endpoint rows are unresolved. Outside Ames (n=1,450) the three-way
overlap is 23–216 compounds, which cannot separate differences of a few AUROC points or a few
percent MAE. Resolving them needs more measured compounds, not better analysis.

**Deep-PK provenance — CLOSED (was the largest gap in this run).** This section previously read
"all five Deep-PK wins are unverified… settling this needs Deep-PK's actual training molecule
lists, which are downloadable from its data page but were not retrieved in this run." They were
retrieved, and they settle it (§9.4). Median overlap with the TDC test sets is **80.9%**; four of
the five wins are explained wholly or partly by that overlap, and `pgp_broccatelli` survives it.
No longer a limitation — it is a result.

**Deep-PK batch rejections — resolved, and no longer a coverage gap.** This was listed here as
~275 unscorable molecules. The cause was found (a single disconnected-fragment SMILES rejects the
whole batch, §1.7) and the bystanders were recovered. **12** molecules remain unscored, all of them
genuine multi-fragment salts that the service will not accept in their submitted form. They are
reported as unscored rather than dropped or silently desalted, and are recoverable from the
per-batch `input_order.tsv` files listed in the run manifest.

**BAPULM aggregate accuracy.** Not estimable from five pairs, and deliberately not reported. The
within-target ranking test *is* answerable, and BAPULM fails it on 10 groups spanning all five
targets with 3–12 control ligands each. This is now a reasonably firm null result rather than a
suggestive one.

**Direct Kd does not exist for two of the five pairs.** Acyclovir–PNP has no Kd and no enzyme IC50
anywhere, only Ki; nicardipine–CACNA1C has no [³H]nicardipine saturation study in any species, which
is expected since Cav1.2 is never purified for affinity work. No amount of further searching fixes
this — it needs new experiments.

**BindingDB was unreachable for digoxin** (P05023/P05026 endpoints returned 404 throughout), so all
digoxin `bindingdb_id` fields are null. That is a retrieval failure, not evidence of absence.
BindingDB was queried successfully for BRAF, CDK4, CDK6, PNP and CACNA1C.

**Four ChEMBL documents would not serve** (repeated HTTP 500): CHEMBL1154741, CHEMBL4325925,
CHEMBL4368864, CHEMBL5579849. Two carry citations recovered by exact value-match in BindingDB and
are labelled `INFERRED ... treat as probable, not confirmed`.

**Nicardipine's "true" affinity is not a single number.** Measured values span five log units
depending on channel state and assay format. Any error figure for this pair is a statement about
which assay was chosen, and is reported that way.

**Palbociclib pose accuracy is unknown and cannot currently be fixed.** No experimental structure
pairs palbociclib with CDK4; all six LQQ entries are other proteins. This needs a new structure, not
more searching — the search was exhaustive over all 15 CDK4 and 11 cyclin D1 entries.

**Nicardipine has no Boltz-2 pose and no Boltz-2 affinity.** The 2,221-residue job exceeds the 49 GB
card. It would need either a smaller construct or a larger card; the failed configuration was
deliberately not repeated.

**No experimental digoxin structure with human ATP1A1 exists.** The pose claim rests on a pig
construct whose digoxin-contacting residues are all identical to human, which bounds the claim to a
conserved pocket rather than establishing it for the human protein.

**Deep-PK clearance and half-life-in-hours are definitionally absent**, not missing data: it reports
total systemic clearance and only a ≥3 h half-life class. Those comparisons are two-model by
construction.

---

## 5. Audit of the external model calls and data preparation

Every number above rests on four assumptions that fail silently rather than loudly: that the
prediction at row *i* belongs to the molecule submitted at row *i* (**alignment**), that the
molecule scored is the one intended (**identity**), that predictions and measurements share a scale
(**units**), and that "higher" means the same thing for both (**polarity**). Each was checked
against evidence. Script: `s23_call_audit.py`; outputs: `call_audit_*.tsv`, `s23_call_audit.json`.

### 5.1 Alignment and identity

| check | result |
|---|---|
| Deep-PK batches: every submitted index returned exactly once | **54/54 scored batches clean**, 0 missing, 0 extra, 0 misaligned (80 batch directories audited; the other 26 produced no payload and are reported unscored, not dropped) |
| Deep-PK: returned SMILES matches submitted, at every index | **3,774/3,774 exact** |
| ADMET-AI: output row order matches input row order | **13,786/13,786 exact** |
| ADMET-AI: `inchikey` column agrees with RDKit on the same row's SMILES | 0 mismatches in 400 sampled |
| ADMET-AI: TDC endpoint → output column resolution | **22/22 resolved**, none missing |
| BAPULM/Boltz-2: all 7 protein sequences vs recorded sha256 | **7/7 match**, 0 non-standard residues |
| BAPULM: protein or ligand truncation | **none** — longest sequence 2,221 aa vs 3,200 limit; max 99 ligand tokens vs 278 |
| Boltz-2: YAML chain composition and ligand identity | all 5 jobs correct |

**A limitation worth stating rather than glossing.** Deep-PK echoes the submitted SMILES back
verbatim, so comparing submitted to returned verifies *positional alignment* — a dropped molecule
would shift every later index and be caught — but it does **not** confirm how the service parsed the
structure. The earlier description of this as "0 identity mismatches" overstated what it proves.

### 5.2 Units and polarity

66 model×endpoint combinations were probed distributionally: a unit mismatch shows up as a median
offset large relative to the measured spread, or an interquartile ratio far from 1; an inverted sign
shows up as negative rank correlation against measurement.

**65 of 66 clean. One flag, and it is a known design mismatch rather than a prep bug:** Deep-PK
returns a *class probability* for half-life while TDC measures *hours*. These are not comparable at
any scale, which is exactly why the crosswalk marks the endpoint `convertible` and why `s15` scores
Deep-PK there as `insufficient_overlap` (n=0), using the derived ≥3 h binary task instead. **No
probability-vs-continuous comparison reached any reported metric** — verified by enumerating every
case where a Deep-PK classification field maps to a TDC regression endpoint; `half_life_obach` is
the only one. Incidentally the probe corroborates §1.6 independently: ρ = −0.325 over 344 compounds.

### 5.3 Two real defects found, both small and both quantified

**Cross-model SMILES strings are not always identical.** The three models are joined on InChIKey,
which correctly identifies the chemical entity — but a model consumes a *string*, and tautomers and
resonance forms collapse under standard InChI. Different strings were supplied for 16/3,479
molecules (0.46%) between Deep-PK and ADMET-AI, 37/3,556 (1.04%) Deep-PK vs MiniMol, 37/13,786
(0.27%) ADMET-AI vs MiniMol — e.g. allopurinol as two tautomers, verapamil with and without
nitrogen stereo annotation. This arose because Deep-PK's panel batch drew SMILES from the drug panel
while the TDC batches drew from the benchmark table.

Since BAPULM was shown to be SMILES-form sensitive, the effect was measured rather than assumed. On
the 16 affected molecules the median inter-model |Δp| is **0.123, versus 0.140 for the 3,463
identical-SMILES molecules** — no elevated disagreement, and if anything slightly less. **Real, disclosed, and with no detectable
effect on any result.**

**TDC's own splits contain 3 cross-split molecules.** One molecule appears in both `train_val` and
`test` for `ames`, `bbb_martins` and `herg` — each a resonance or tautomer pair collapsing to one
standard InChIKey (rhodamine B; a triazole tautomer; prazosin). This is a property of the TDC splits,
and it affects MiniMol (heads fit here on train_val) and ADMET-AI (trained on the same splits).

Of the three, the `ames` case carries **contradictory labels** (1.0 vs 0.0) and was already removed
by the conflicting-duplicate-label filter, so it never reached a metric. The other two reach a
metric and represent 0.254% and 0.794% of their test sets respectively — both on endpoints that are
unresolved anyway. Negligible, but it is a genuine leak and is recorded rather than smoothed over.

### 5.4 What this audit does not establish

It does not verify that any external model parsed a structure the way we intended, only that the
right structure was sent and the right prediction came back. It does not itself revisit Deep-PK's
training composition — that was the dominant unverified assumption in §1.5 when this audit was
written, and it has since been measured separately in §9.4. And the
unit probe is distributional: it would not detect a unit error that happens to preserve both centre
and spread, such as a consistent sign-preserving rescaling.

---

## 6. Applicability domain: do these accuracies apply to our own compounds?

Everything above measures accuracy on TDC test molecules. The production ranking scores a different
set — **278 chemical entities across 36 disease units**, covering all 1,497 ranked rows. An accuracy
figure transfers only to compounds inside the chemical space it was measured on; this is the standard
applicability-domain argument (Sheridan et al., *J Chem Inf Model* 2004; Tetko et al. 2008).

Script: `s24_applicability_domain.py`. Outputs: `applicability_domain.tsv` (per production ADMET
column), `applicability_domain_compounds.tsv` (3,614 compound × endpoint rows),
`s24_applicability_domain.json`.

Two things are measured per production column: how many of our 278 compounds have a **measured**
value in that endpoint's TDC test split, and how close the rest sit to it (maximum ECFP4 Tanimoto,
with 0.4 as the in-domain cutoff — a conventional choice, not one derived from these data, which is
why the full distribution is written out).

**Result: the median production endpoint has only 22% of our compounds inside the domain its
accuracy was measured on**, and direct measured coverage ranges from 3 to 17 compounds out of 278.
Worst: `PPBR_AZ` 4.7% and `hERG` 5.8% in domain. Best: `Solubility_AqSolDB` 32.4% and
`CYP3A4_Veith` 31.3%.

Three consequences, stated rather than smoothed over:

1. The endpoint verdicts in §1.4 are **evidence about the models, not warranties on our specific
   predictions**. They remain the right basis for choosing an ADMET arm; they are not a per-compound
   error bar.
2. **`ClinTox` feeds the production ranking and was never validated at all** — it has no counterpart
   in the TDC ADMET Benchmark Group, so none of the 22 endpoints scored here covers it. It is
   currently carrying weight on no measured evidence from this run. This is the most actionable gap
   the applicability analysis found.
3. Between 8 and 63 of our 278 compounds appear in each endpoint's `train_val` split. Those were
   seen in training by MiniMol (heads fit here) and ADMET-AI (authors trained on these splits), so
   for those compounds a good prediction is not evidence of generalisation. They are identified
   per compound in `applicability_domain_compounds.tsv`.

The in-domain fractions are low partly because TDC test splits are scaffold splits and deliberately
chemically distant from train, and partly because an approved-drug panel is more diverse than any
single assay's chemical series. That explains the number; it does not change what it implies.

---

## 7. HTML report

`s25_validation_html.py` renders `validation_run/outputs/html/validation_report.html`, a single-page
summary of everything above with the highlights, the takeaways and a prioritised list of standard
published analyses worth running next. Every figure on that page is read from the output tables at
render time rather than typed into the template, so the page cannot drift from the artifacts.

---

## 8. Tier 1 follow-up analyses

Six standard published methods, run on data already on disk. None overturned a headline verdict;
two produced actions rather than confirmations. Full renderings in
`validation_run/outputs/html/validation_report.html` §10.

### 8.1 Domain-conditioned accuracy (`s26_domain_conditioned.py`)

Sheridan, *JCIM* 2004; Tetko et al. 2008. Each model's metric recomputed using only the TDC test
molecules within ECFP4 Tanimoto 0.40 of our 278 production entities (0.30 run as a sensitivity
check). The benchmark is re-weighted toward our chemistry; nothing is added.

Median 19.3% of each test split is in domain. **10 of 22 endpoints are too thin in domain to read.**
Of the 10 that are powered, **9 keep the same winner**; the one change is `hia_hou`, already
unresolved, where both models reach 1.000 in domain. Deep-PK's Ames lead survives at 0.964 (n=56 of
1,449), and its lipophilicity mean absolute error falls from 13.1 to 0.707 once restricted — the
numeric blow-ups of §1.4a sit outside our neighbourhood.

The script honours the call audit's `NOT_COMPARABLE` list, so Deep-PK's half-life class probability
is never differenced against measured hours. That exclusion was added after the first run scored it
and produced a meaningless "MAE" of 10.18 h.

### 8.2 The liability gate at its own thresholds (`s27_decision_metrics.py`)

Chicco & Jurman, *BMC Genomics* 2020; Vickers & Elkin, *Med Decis Making* 2006. The ranking flags a
candidate when `DILI > 0.9`, `AMES > 0.8`, `ClinTox > 0.7` or `hERG > 0.9` (from `s7_analyze_admet.py`).
AUROC never sees a threshold; these do. Scored on the common three-way subset.

**ADMET-AI, the model actually in the ranking, has sensitivity 0.375 on DILI, 0.573 on hERG and
0.707 on Ames at those cut points.** Specificity and precision are 0.94–1.00, so when it fires it is
almost always right — it simply rarely fires. On the measured subset alone it lets 30 DILI, 38 hERG
and 253 Ames liabilities through. Because a flag *demotes* a candidate, every miss is a liability
carried into the top of the shortlist.

Net benefit is positive at every cut point, so the gate does useful work rather than harm. But the
Matthews-optimal thresholds on measured data are **0.60 for DILI** (MCC 0.752 vs 0.448 at 0.9),
**0.65 for hERG** and **0.50 for Ames**. Applied to our candidates that roughly doubles the flag
count: DILI 65 → 129 compounds, hERG 65 → 136, Ames 13 → 66.

That is a real trade, not a free improvement — a tighter gate removes candidates from a shortlist
whose purpose is discovery. What this establishes is the size of the trade, and that the current
setting was not chosen from measured evidence.

Also worth recording: on the same compounds and the same Ames cut point Deep-PK catches 0.901 and
misses 86 where ADMET-AI misses 253 — but that is the win whose provenance cannot be verified, so it
argues for settling Deep-PK's training composition, not for swapping the arm. In the other direction
Deep-PK is the worst of the three on DILI, catching 0.042 and missing 46 of 48.

**`ClinTox` is one of the four gates and has no measured counterpart**, so nothing here scores it. It
is carried only through the candidate-impact table.

### 8.3 Calibration (`s28_calibration.py`)

Guo et al., ICML 2017; Niculescu-Mizil & Caruana, ICML 2005. Expected and maximum calibration error
with reliability bins, then Platt and isotonic recalibration fit and scored **out of fold** (5-fold
inside the TDC test split), so the improvement is not the calibrator grading its own work.

ADMET-AI is best calibrated (median ECE 0.044), Deep-PK next (0.060), MiniMol worst (0.085).
Recalibration helps 33 of 39 endpoint × model pairs, median ECE 0.085 → 0.036.

At the gate thresholds specifically the probabilities mean roughly what they say: among measured
compounds ADMET-AI scores above 0.9 for DILI, 94.9% genuinely carry the liability; above 0.9 for
hERG, 97.3%. **The gate is conservative because the cut point is high, not because the model is
miscalibrated.** Recalibration is worth adopting for the layered score, where probabilities are
combined; it will not fix the gate's sensitivity.

### 8.4 Concordance index for BAPULM (`s29_bapulm_ci.py`)

Gönen & Heller 2005; Pahikkala et al., *Brief Bioinform* 2015; Öztürk et al., DeepDTA 2018. The
field-standard drug–target-affinity metric, so the null result is comparable to published numbers
rather than only internally interpretable.

**Pooled CI 0.510** over 8,007 comparable pairs — 0.5 is a coin flip. Within target the median is
0.546 across 11 powered groups, range 0.397–0.680, and **no group reaches 0.70**. Censored
measurements are dropped from any pair whose ordering they cannot settle rather than treated as
exact. This corroborates the Spearman result of §2.4 on an independent metric.

Two caveats pull in opposite directions. The usual pooled-over-within inflation does not appear
here — pooled is no higher than the within-target median — because these five targets' affinities
overlap heavily in range, so there is no target-level prior to exploit; the pooled figure is
therefore not flattering the model. Against that, this is five targets with curated control series,
not a Davis/KIBA-style benchmark of hundreds, so published CI values are context rather than a
like-for-like baseline.

### 8.5 PoseBusters validity (`s30_posebusters.py`)

Buttenschoen, Ferla, Deane et al., *Chem Sci* 2024. A sub-2 Å RMSD with broken chemistry is a known
deep-docking failure mode, which is why the field pairs RMSD with a validity battery.

**All 12 recovered poses pass all 22 checks** — chemical validity, bond lengths, angles, planarity,
internal energy ratio, no internal clash, minimum distance to protein, no volume overlap. And
digoxin, the hard case, has **all 21 stereocentres matching the reference** in every sampled pose.
With the sub-2 Å RMSDs of §3, Boltz-2 is producing physically sound poses here.

PoseBusters' `redock` config is deliberately not used: its RMSD check assumes a shared coordinate
frame, which a Boltz-2 prediction does not have, and pose accuracy is already measured properly in
`s16_pose_validation.py` with pocket superposition and symmetry correction.

Two defects were found in **our own preparation** and fixed rather than reported as model failures.
Boltz writes heavy atoms only; read back naively every missing hydrogen became an unpaired electron
and all 12 poses failed `no_radicals`. And the first identity guard compared isomeric SMILES, so
digoxin's stereocentres made it reject valid poses before they were tested. The guard now checks
constitution only, and stereochemistry is reported as its own result.

### 8.6 What a random split is worth (`s31_split_sensitivity.py`)

The main reason Deep-PK's published figures cannot be set beside ADMET-AI's is that its paper
describes a random 8:1:1 split. MiniMol is the only arm we can retrain, so it is the only one that
can price that difference: frozen embeddings and the same ridge head, refit on the official split
and on random repartitions of exactly the same molecules at exactly the same sizes, 5 seeds.

The official split is **confirmed scaffold-based empirically** rather than assumed: median Murcko
scaffold leakage from train into test is 0.000, against 0.467 under randomisation.

**The premium is up to +0.14 AUROC, and it is largest on the endpoints that matter here**: `dili`
+0.140 (0.673 → 0.813), `herg` +0.071, `ames` +0.038, `cyp3a4_veith` +0.025. On regression a random
split removes a median 11.5% of the error (`vdss_lombardo` −25%, `ld50_zhu` −23%, `half_life_obach`
−19%). Median AUROC inflation across all 13 classification endpoints is +0.005, so the effect is
concentrated rather than uniform.

Since a higher-capacity model has more to gain from analogue leakage than a ridge head does, this is
a **lower bound** on what Deep-PK's split buys its published numbers.

---

## 9. Tier 2 analyses: is the ranking itself carrying signal?

Sections 1–8 ask whether the *inputs* are trustworthy — whether the ADMET predictions are accurate,
whether the affinities rank, whether the poses are physically valid. Tier 2 asks the different and
harder question: does the production ranking know anything about these diseases that a shuffled
version of itself would not?

The honest summary is that **the ranking's disease–drug pairing carries signal, its known-use
recovery does not, and its headline ADMET comparison needed to be re-litigated.** Each in turn.

### 9.1 Permutation nulls for the ranking (`s32_ranking_permutation_null.py`)

Four nulls over 2,450 scored rows, 10,000 permutations each, against the production `rev_gene`
score (D211 Stage 2).

**Null 1 — does the eligibility filter select?** Comparing eligible rows against the filter applied
to shuffled labels: **9 of 29 powered units significant**, median difference +0.0297. The filter
helps, modestly, on about a third of units.

**Null 2 — are top-ranked drugs disease-specific or just promiscuous reversers?** Of 158 judgeable
top-5 pairs, **67 disease-specific, 48 weakly specific, 43 promiscuous** (median specificity
percentile 84.6). So roughly **27% of top-5 picks are drugs that reverse many disease signatures**,
not this one in particular. Those are exactly the pairs a reader should discount, and they are
individually identified in `ranking_null_specificity.tsv`.

**Null 3 — does a unit's top-5 beat a randomly paired top-5?** This is the central question, and
the first version of this arm was **confounded** and is kept only as a cautionary row: it compared
each unit's top-5 to the *pooled* cross-unit score distribution, and because per-unit offsets are
real (between-unit spread of medians 0.076 against a within-unit sd of 0.200) it reported a
misleadingly weak 6 of 29. The offset-free version pairs each unit's drugs against *other units'*
diseases and asks whether the true pairing scores higher. **25 of 29 powered units beat random
pairing**, median top-5 specificity percentile 85.1.

**That 25/29 is the strongest positive result in this report.** The ranking is not simply reporting
"generically active compound" — it is matching particular drugs to particular diseases.

**Null 4 — do the two scoring axes agree more than chance?** Median Spearman +0.081, 5 of 29
significant. Weak. The axes are close to independent, which argues against collapsing them.

**Limitation.** These nulls test the *selection*, not the *construction* of `rev_gene`. They re-use
scores computed once rather than recomputing them for counterfactual pairings, so a score
mis-specified identically for every pair would pass all four.

### 9.2 Known-use enrichment (`s33_known_use_enrichment.py`)

Does the ranking put a disease's already-approved drugs near the top? 19 scorable cells, 185
positives, scored with AUROC, enrichment factor at 1/5/10% and BEDROC (α=20), against **two** nulls.

| arm | AUROC | p (uniform) | p (degree-matched) | EF1 | p (uniform) | p (degree-matched) |
|---|---|---|---|---|---|---|
| `rev_gene` | 0.5620 | 0.0070 | **0.2979** | 2.6284 | 0.0020 | **0.3218** |
| `layered_pct` | 0.5919 | 0.0015 | **0.0005** | 0.9781 | 0.4923 | 0.9735 |

**The uniform null is the wrong null, and this is the clearest demonstration of it in the run.**
Under it, `rev_gene` looks enriched (EF1 2.63, p=0.002). Under a degree-preserving bipartite swap
null — which holds each drug's number of indications and each disease's number of approved drugs
fixed, and only reshuffles which pairs exist — the same number is unremarkable (p=0.32, null mean
EF1 2.43). **The apparent enrichment was drug popularity:** widely-indicated drugs are easy to hit
by chance, and a uniform null does not know that.

Only `layered_pct` survives the degree-matched null on AUROC (p=0.0005), and it has no
top-of-list enrichment at all (EF1 0.98). It separates known uses globally without concentrating
them in the head of the list.

**This is reported, not weighted.** Known use is weak validation here by design — the objective is
drugs *not* already used for the disease, so strong known-use recovery would indicate the pipeline
is rediscovering rather than discovering. Read §9.2 as a check that the ranking is not inverted,
and §9.1's 25/29 as the actual evidence of disease specificity.

### 9.3 Network proximity (`s34_network_proximity.py`)

An orthogonal, non-transcriptional test (Guney et al., *Nat Commun* 2016): the mean shortest-path
distance in the OmniPath interactome (8,723-node largest connected component, 83,875 edges) from a
drug's targets to the disease module, z-scored against degree-matched random target sets.

**1,281 of 1,497 ranked rows scored** (43 have no mapped target, 173 no module). Median z −0.218;
**146 pairs (11.4%) proximal** at Guney's z < −1.645 threshold.

**The important result is a null one.** Proximity is essentially uncorrelated with the
transcriptional ranking: median within-unit Spearman of rank against z is **−0.001**, top-5 pairs
sit only 0.023 closer than the rest, and only 10 of 25 units have more proximal top-5s.

That is good news, not bad. It means network proximity is **genuinely independent corroboration**
rather than a restatement of the same signal — a pair that is both top-ranked and proximal has two
unrelated lines of evidence behind it. The 146 proximal pairs are the natural shortlist.

**Limitation.** OmniPath is signalling-curated and smaller than Guney's interactome, so distances
are inflated and differences compressed. The disease module is the pipeline's own dysregulated-TF
set (|NES| ≥ 2), not a literature disease-gene list, so this measures proximity to *our* definition
of the disease.

### 9.4 Deep-PK's training overlap — the caveat that ran through this whole report

Every Deep-PK result above was qualified with "training composition unpublished; the gap probe
cannot clear or convict it". **That qualification was wrong on its premise: the composition is
published.** `biosig.lab.uq.edu.au/deeppk/data` serves per-endpoint train/val/test CSVs. 19 of them
map onto TDC endpoints (Deep-PK's clearance is deliberately *not* mapped — it is total systemic
clearance, TDC's is hepatocyte).

Matching on InChIKey:

- **Median 80.9%** of each TDC test set is in Deep-PK's training data; max **89.3%** (`ames`).
- **14 of 19** endpoints above 50% overlap. **None at zero.**
- **4,867 of the 7,274** scored TDC test molecules were in its training set.

So §1.3's near-zero Deep-PK gap was never evidence of clean performance — it is the expected
signature of a model trained on both partitions, exactly as that section's stated limitation
predicted.

**Rescoring on the molecules Deep-PK did not train on**, with a 2,000-resample bootstrap on each
clean-subset gap so that small subsets cannot masquerade as results:

| endpoint | overlap | Deep-PK full → clean | n clean | outcome |
|---|---|---|---|---|
| `ames` | 89.3% | 0.9777 → **0.9087** | 154 | lead passes to ADMET-AI (0.9397); gap itself unresolved (CI −0.005…+0.073) |
| `cyp2c9_substrate` | 77.9% | 0.9143 → **0.6104** | 29 | lead passes to ADMET-AI |
| `ld50_zhu` | 84.3% | 0.2537 → 0.3105 MAE | 22 | lead passes to ADMET-AI |
| `solubility_aqsoldb` | 84.3% | 0.4976 → 0.7411 MAE | 28 | lead passes to ADMET-AI, **bootstrap-resolved** |
| `vdss_lombardo` | 59.9% | 1.8319 → 4.1375 MAE | 84 | lead passes to MiniMol, **bootstrap-resolved** |
| `cyp3a4_substrate` | 82.0% | 0.9332 → 0.8100 | 25 | **holds**, but 25 molecules is thin support |
| `pgp_broccatelli` | **15.5%** | 0.9887 → **0.9880** | 221 | **holds on real evidence** |

**7 of 16 rescored endpoints change winner; 2 of those changes are resolved by bootstrap.** The
rest move against Deep-PK on subsets too small to settle individually, which is itself the point:
once the memorised molecules are removed there is often not enough left to make a claim with.

**What to conclude, stated precisely.** The defensible claim is *not* "ADMET-AI is better at Ames"
— that margin is unresolved on clean data. It is that **Deep-PK's Ames lead is not real**, and
that four of its five wins should not inform any decision. The exception is
**`pgp_broccatelli`**, which is the one endpoint with low overlap and the one whose margin barely
moves when the overlap is removed. That win is credible and is the single Deep-PK result worth
carrying forward.

**Limitation.** The published splits are assumed to be those the deployed service was trained on.
If the live model was retrained on more data, these overlaps are underestimates, which would
strengthen rather than weaken the conclusion.

### 9.5 Worklist for expanding the affinity and pose reference sets (`s36_reference_set_worklist.py`)

**Complete: 106 of 106 targets, 0 failed queries, `survey_complete: true`.** (This survey was
blocked partway through by a ChEMBL API outage and finished on a later run from its cache — see
"Service outage" below, which is kept because it is the reason the script is built the way it is.)

The two weakest results in this report are weak for the same reason — too few references. BAPULM's
null result rests on ~11 within-target groups; Boltz-2's pose success rests on 3 structures, which
is why no success *rate* is reported anywhere. This step does not re-curate anything: it reuses the
106 targets s4 already resolved to reviewed human UniProt entries, and asks how much reference data
each has, so the expansion can be scoped before it is run.

**The headline: 81 of 106 targets have both a usable assay series and a ligand-bound structure, and
77 of those are in neither current reference set.** Against 5 affinity groups and 4 pose structures
today, the reference sets are not near any ceiling — they are at roughly 5% of what is already
available for targets we have resolved.

| priority | targets | meaning |
|---|---|---|
| **both** | **81** | ≥8 distinct ligands in one assay type *and* ≥1 holo structure |
| affinity only | 9 | series exists, no ligand-bound structure |
| pose only | 10 | structure exists, no usable series |
| neither | 6 | |

Depth among the 81, top of the list by distinct ligands:

| target | type | distinct ligands | measurements | holo entries | binding jobs |
|---|---|---|---|---|---|
| `PRKCI` | IC50 | ≥200 | 564 | 10 | 1 |
| `HCK` | IC50 | ≥199 | 508 | 29 | 2 |
| `OPRM1` | Ki | ≥197 | 6,787 | 35 | 1 |
| `MET` | Ki | ≥195 | 642 | 113 | 2 |
| `TYK2` | Ki | ≥193 | 1,605 | 51 | 1 |
| `ALK` | Ki | ≥192 | 404 | 66 | 1 |

Median 181 distinct ligands among the 81, minimum 24 — **against the 12 distinct ligands in the
largest pilot group.** 3,618 holo entries are available across them; the structure-rich targets are
`ESR1` (495), `PPARG` (363), `EGFR` (360), `JAK2` (167), `MET` (113).

**What this makes possible, stated as scope rather than as a result.** Going from 3 structures to
even 30 converts "3 of 3 poses passed every PoseBusters check" into a success rate with a usable
confidence interval. Going from ~11 within-target affinity groups to ~80, each an order of
magnitude deeper, would make BAPULM's null result either conclusive or overturned — at present it
is only suggestive, and §2.4 says so.

**The 16 targets that are not ready are not ready for an explainable reason.** The `pose only` list
is almost entirely Na⁺/K⁺-ATPase and guanylate cyclase subunits (`ATP1A1`, `ATP1B1`, `ATP1A3`,
`GUCY1A1`, `GUCY1B1`, `FXYD2` …) — obligate complex subunits that do not have assay series of their
own, exactly the units s4 classified as `physical_complex`. The `affinity only` list is mostly
minor kinases and HDAC isoforms (`PRKD3`, `BLK`, `FRK`, `HDAC10`, `HDAC11`, `SRMS`) that have been
screened but never crystallised with a ligand. Neither gap is a data-collection failure.

**Method notes that matter for reading the table.** Assay types are counted *separately and never
pooled*: s22 found that pooling types across a target is exactly what manufactures a spurious
within-target correlation, because the types have different dynamic ranges. The usable series is
therefore the largest *single* type, not the sum. Ligand counts past one 200-record page are
reported as lower bounds (`ligand_count_is_lower_bound`, true for 72 of the 81) — any target above
the page is already far above the 8-ligand floor, so its exact count cannot change its priority.

**Two upper bounds, stated plainly.** A non-polymer entity is not necessarily the ligand of
interest — it may be a buffer component, an ion or a cryoprotectant — so the holo count is an upper
bound and every shortlisted structure still needs the by-hand check the three pilot structures got.
The ligand counts are an upper bound too: they do not apply the assay-confidence and duplicate
filters s14 applies when a series is actually curated, so a target near the 8-ligand floor may fall
below it on curation. The 81 figure should be read as "worth curating", not as "81 usable groups".

**Service outage, and why the script is built this way.** The ChEMBL REST API returned HTTP 500s
and timeouts partway through the first attempt and stayed down, leaving 103 of 106 targets
unqueried. This was diagnosed rather than assumed: `www.ebi.ac.uk` was healthy throughout (UniProt
API 0.7 s, the ChEMBL *website* 1.2 s), RCSB had 0 failures in 106 queries, and the ChEMBL API
failed even on a single molecule-by-primary-key lookup — hanging 25 s rather than refusing fast. A
hanging backend on the cheapest possible query is a server-side fault, not rate-limiting and not
query cost; our own rate was ~2 requests/second. The script therefore caches per target *and* per
service, and trips a circuit breaker after 4 consecutive failures instead of spending ~30 s of
retry backoff per target rediscovering the same outage. When the API recovered, finishing cost one
re-run of the 103 missing halves with 0 failures; the 106 cached structure queries were not
repeated. A target never successfully queried is recorded as `unknown`, never as `no` — without
that distinction a dead API reads as "this target has no assay series" when the truth is "we never
asked".

**Boundary.** This survey deliberately does not download assay series or structures. Pulling ~80
series and ~80 structures is a different size of job and should be chosen deliberately, not
triggered as a side effect of a survey.
