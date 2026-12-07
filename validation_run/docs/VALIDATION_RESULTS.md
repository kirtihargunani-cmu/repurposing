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
  probability thresholded at 0.5. It is *not* P(the label named in that row). Verified exhaustively:
  across 277 molecules the half-life field gives `< 3hs` whenever p<0.5 (270/270) and `>= 3hs`
  whenever p≥0.5 (7/7), with no exceptions. Across all 126,144 parsed predictions the only
  apparent violations are 21 exact p=0.5 ties.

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
| Deep-PK | unpublished | **−0.031** (max +0.101) | 10 |

**Reading.** The probe is clearly sensitive: certain exposure shows up as a large positive gap.
ADMET-AI's gap is approximately zero and if anything slightly favours *test*. So **ADMET-AI's
TDC-test numbers carry no detectable memorisation of the train_val labels**, and the common
assumption that its benchmark wins are inflated is not supported by this evidence. Deep-PK behaves
the same way.

**The limitation that survives.** The probe cannot detect a model trained on the *whole* dataset,
test split included: such a model is equally exposed to both partitions and shows no gap either.
That case has to be argued from absolute level — see the Ames caveat in §1.5.

### 1.4 Endpoint-by-endpoint result

Full table: `validation_run/outputs/admet_endpoint_decisions.tsv` (one row per endpoint, with the
metric values, the n, the verdict, the reason and the exposure of each arm). Supporting tables:
`admet_three_way_metrics.tsv` (69 rows), `admet_paired_bootstrap.tsv` (paired scaffold-cluster
bootstrap, 2,000 resamples, seed 20261207).

A comparison counts as **resolved** only if the paired bootstrap 95% interval for the difference
excludes zero *and* at least 10 compounds are in the three-way intersection.

**Tally over 23 endpoint rows: 4 support Deep-PK, 2 support ADMET-AI, 1 supports MiniMol, and 16
are unresolved.**

Resolved in favour of **Deep-PK**: `ames` (n=1,450), `cyp2c9_substrate_carbonmangels` (116),
`cyp3a4_substrate_carbonmangels` (122), `ld50_zhu` (125). In favour of **ADMET-AI**:
`cyp2d6_substrate_carbonmangels` (116), `ppbr_az` (174). In favour of **MiniMol**: `half_life_obach`
in hours, where Deep-PK cannot compete at all since it returns no hours.

`pgp_broccatelli` was resolved for Deep-PK at lower coverage and became **unresolved** once more
compounds landed: ADMET-AI and Deep-PK are now indistinguishable on it. That direction of movement
is the expected one, and it is reported rather than quietly kept at the earlier verdict.

The dominant reason for "unresolved" is sample size, not similarity of the models: outside Ames the
three-way overlap is 21–222 compounds, where differences of a few AUROC points cannot be separated
from sampling noise. This is a power limitation, and it is reported as such rather than being
presented as "the models are equivalent".

### 1.4a Deep-PK emits numerically invalid values

Found while checking why Deep-PK's lipophilicity MAE was 16.7 when the other two models were near
0.3. It is not an accuracy difference. `validation_run/outputs/deeppk_output_sanity.tsv`:

- **259 numeric blow-ups** (|value| > 1e6) across **15 of 24** regression fields, with log D values
  observed down to **−5.2 × 10²⁶**.
- **325 of 3,518 plasma-protein-binding predictions (9.24%) fall outside the physically possible
  0–100% range**, from −29% to +121%.

On lipophilicity, Deep-PK's **median** absolute error is **0.135 — the best of the three models**
(ADMET-AI 0.232, MiniMol 0.437, Spearman 0.850), while its *mean* absolute error is 16.7 and its
RMSE is 176. A handful of broken outputs, not poor prediction, drives the mean.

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
train/test gap. **Deep-PK's Ames advantage is therefore reported as unverified, and should not on
its own justify replacing the current ADMET arm.** The same caution applies to its other
classification wins (`cyp2c9_substrate_carbonmangels`, `cyp3a4_substrate_carbonmangels`,
`ld50_zhu`), which rest on
the same unpublished provenance. Note also that a random rather than scaffold split makes Deep-PK's
*own* published accuracy figures optimistic relative to scaffold-split evaluation.

### 1.6 Half-life: a reportable defect in Deep-PK

On the derived ≥3 h task Deep-PK scores **AUROC 0.329 (n=118 three-way)** — below chance, i.e. the
classifier ranks *inversely* to measured terminal half-life. MiniMol reaches 0.781 and ADMET-AI
0.698 on the same compounds.

This was checked for a parsing error on our side and is not one. On an independent
Deep-PK-vs-measured overlap (n=79, computed directly from the raw payload) the AUROC is 0.334. The
model calls only 5 of 56 drugs with measured half-life ≥3 h as ≥3 h, and assigns its single highest
P(≥3 h) in that set (0.827) to a drug whose measured half-life is 1.69 h. The direction of the
`Probability` field was verified exhaustively against the label (§1.2), so the inversion is in the
model, not the mapping.

**Deep-PK's half-life endpoint should not be used.** Whether this reflects a different half-life
definition or a defective model cannot be determined from outside, but either way its output is not
usable as a ≥3 h call here.

### 1.7 Coverage still outstanding

Deep-PK rejects some batches with `{"status": "ERROR while running!"}`. Bisection showed this is
content-dependent, not purely size-dependent (10 molecules succeed, 100 fail; but 277- and
1,451-molecule batches both succeeded). The remaining TDC-test molecules were submitted in 42
chunks of 50: **31 succeeded, 11 were rejected**. Those 11 were retried as 22 batches of 25, of
which **11 succeeded and 11 were again rejected** — the same content-dependent failure, now
isolated to roughly 275 molecules that the service will not score at any batch size tried.

Final coverage: **3,412 distinct molecules, 256,814 parsed predictions, 0 identity mismatches**,
up from 1,728 molecules at the start of this run. 46 polarity flags were raised and all 46 are
exact p=0.5 ties.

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
overlap is 21–222 compounds, which cannot separate differences of a few AUROC points or a few
percent MAE. Resolving them needs more measured compounds, not better analysis.

**Deep-PK provenance.** Its per-endpoint training composition is unpublished, and its sources
(ADMETlab 2.0, Interpretable-ADMET, toxCSM, pkCSM) plus a random 8:1:1 split make overlap with TDC
the expected case. The train/test gap probe cannot detect full-dataset training. So all four
Deep-PK wins — `ames`, `cyp2c9_substrate_carbonmangels`, `cyp3a4_substrate_carbonmangels` and
`ld50_zhu` — are **unverified**. Settling this needs Deep-PK's actual training molecule lists, which are downloadable
from its data page but were not retrieved in this run.

**Deep-PK batch rejections.** Roughly 275 molecules are never scored by Deep-PK: they were rejected
at 50 per batch and again at 25 per batch, so the failure is content-dependent and not worked around
by resizing. They are reported as unscored, not dropped, and the specific molecules are recoverable
from the per-batch `input_order.tsv` files listed in the run manifest.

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
