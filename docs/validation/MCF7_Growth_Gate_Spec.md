# Does an MCF7 growth-inhibition gate improve gene-reversal ranking?

**Retrospective validation specification · December 19, 2026**

**Scoring decision.** Keep the dependency, alteration and overactivity disease gate and rank eligible drugs by gene-level reversal within each LINCS time window. Report the tested MCF7 dose, predicted GI50 and applicability flag as supporting evidence when available. The predicted gate recovered an additional 0.75 of the ten strongest measured responders in NCI and 0.50 in PRISM. Shuffling potencies among drugs produced similar results, and the gate excluded several measured responders. These findings support retaining candidates that fall below predicted GI50 or have unknown potency.

## Population and gate

Use the published target-evidence gate (`layered_T >= 50`) and `gene_rank` from the frozen [repurposing snapshot](https://github.com/kirtihargunani-cmu/repurposing/tree/66f20f8719bc2e67988d987cd30dfa64a26a86dd). The broad screen contained 298 eligible LINCS perturbagen IDs tested in parental MCF7, representing 297 distinct structures. All 297 model responses were verified against the submitted stereochemical parent.

For the ranking comparison, require MCF7 (`ACH-000019`) in the cohort’s matched cell-line set, an existing gene rank, and an active MCF7 signature for that drug and window. Use high-quality signatures (`is_hiq = 1`) with positive doses in µM and TAS ≥0.25 at 6 h or ≥0.40 at other retained times. The early window was ≤6 h and the late window was ≥24 h. This produced 110 structures (111 perturbagen IDs) and 433 drug–cohort–window rows across basal, HER2, luminal A and luminal B breast cancer. MCF7 alone supported 322 of these reversal ranks. For the other 111, the published rank also used other matched lines.

| Quantity | Rule used in this run |
|---|---|
| LINCS dose | Use the lowest active MCF7 dose for the drug in the cohort and window. This asks whether the lowest dose that contributed to reversal reaches predicted potency. Retain the other active doses for sensitivity analysis. |
| Predicted potency | Use parental MCF7 pGI50 from BC CLC-Pred. Convert to micromolar as `GI50_uM = 10 ** (6 - pGI50)`. This predicts the concentration associated with 50% growth inhibition. It does not estimate a continuous response at a particular exposure time. |
| Experimental gate | A drug passes when its tested dose is ≥ predicted GI50 and the verified prediction is in domain. A lower dose fails. A missing estimate or out-of-domain prediction is unknown. Keep the original gene-reversal order among passing drugs. |
| Applicability | Of 110 ranked structures, 73 had an in-domain GI50, 25 had an out-of-domain estimate and 12 had no quantitative GI50. Across 433 rows, 187 passed, 115 failed and 131 were unknown. |

## Experimental reference and comparison

NCI HTS384 was the primary reference because it measures growth relative to time zero and vehicle. Percent growth ≤50 meets the response threshold, and negative growth indicates net cell loss. PRISM 20Q2 supplied a second endpoint, five-day viability relative to vehicle. A PRISM responder retained ≤50% viability, calculated as `100 × 2 ** log2_fold_change`. Both comparisons align cell line and concentration. The response assays have different exposure durations from the LINCS expression experiments. [NCI HTS384 data](https://wiki.nci.nih.gov/spaces/NCIDTPdata/pages/998965250/HTS384+Growth+Inhibition+Data) · [PRISM 20Q2 data](https://doi.org/10.6084/m9.figshare.20564034.v1)

1. Match NCI compounds by stereochemistry-preserving parent structure. For PRISM, use the curated Broad compound ID or an unambiguous exact parent structure, excluding conflicting identities. Prefer a measured concentration within 1% of the LINCS dose. Otherwise interpolate between adjacent concentrations within the same experimental curve on a log-dose axis. Use NCI percent growth or PRISM log2 response for interpolation. Take the median across matching curves. Leave concentrations outside the measured range unscored.
2. For each screen, cohort and window, fix the set of drugs with an in-domain prediction and an evaluable response **before** applying the gate. The ten lowest measured response values define the reference top ten. Compare overlap with the first ten by gene rank and the first ten passing drugs by the same rank. Unfilled slots count as misses. Average the overlap equally across lists with more than ten evaluable drugs.
3. Shuffle predicted GI50 values among the evaluable drugs within each screen 5,000 times (seed 1126). Keep the dose, reversal rank and measured response fixed. Carry each drug’s shuffled potency across all its cohorts and windows. The one-sided permutation probability is the fraction of shuffles that recovered at least as many responders as the actual gate, with a plus-one correction. It tests the contribution of assigning each potency to its specific drug.

## Results

Means are counts out of ten. Each screen contributed eight cohort–window lists to the primary comparison. The lists share a single experimental cell line and many of the same drugs.

| MCF7 screen | Distinct drugs with dose-matched response | Also in domain | Reversal alone | After gate | Mean after shuffling potency | Permutation p |
|---|---:|---:|---:|---:|---:|---:|
| NCI HTS384 growth | 48 | 37 | 6.375 | 7.125 | 6.856 | 0.290 |
| PRISM viability | 62 | 45 | 5.000 | 5.500 | 5.503 | 0.595 |

| Sensitivity analysis | Change in NCI top-ten recovery | Change in PRISM top-ten recovery |
|---|---:|---:|
| Directly measured doses only | +0.125 (8 lists) | −0.143 (7 lists) |
| Highest active LINCS dose | +0.125 | +0.125 |
| Exclude compounds matching MCF7 GI50 training chemistry by connectivity | −0.125 | +0.875 |
| Use only reversal ranks supported by MCF7 alone | −1.125 | +0.750 |

The primary dose had direct NCI measurements for 133 ranking rows and interpolated responses for 80. PRISM had 134 direct and 129 interpolated rows. The training check identified 22 of the 110 ranked structures in the published MCF7 GI50 set by connectivity, including 14 exact stereochemical parent matches. One training record could not be parsed. [BC CLC-Pred publication](https://pubmed.ncbi.nlm.nih.gov/38112004/) · [Endpoint training sets](https://way2drug.com/bc/sar/Datasets.zip)

**What a hard gate would discard.** Counting each measured, in-domain drug–dose pair once, the gate retained 21 of 28 NCI responders and 23 of 29 PRISM responders. For example, pacritinib at 1 µM fell below its predicted GI50 of 1.69 µM, but NCI directly measured 30.3% growth. On this evidence, the dose relative to predicted GI50 is useful context for reviewing a candidate. Validation in an independently measured cell line would be needed to justify applying an exclusion rule across cohorts.

## Reproduction

The frozen [gene ranks](../../results/lincs/gene_ranking_v2_tf.tsv), [drug identities](../../validation_run/inputs/admet_resolved.csv) and [cell-line weights](../../results/celligner/) identify the pipeline inputs. The study used [LINCS signature metadata](https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/siginfo_beta.txt) and the [BC CLC-Pred service](https://way2drug.com/bc/).

The separately archived study bundle, `MCF7_gate_benchmark.zip` (SHA-256 `1b6b6eee069237267a986229c430070bb646df49c3accd1f88011c322e45301e`), contains the model responses, structure checks, matched response curves, all scored drug–dose rows and source checksums. From the extracted bundle, run the following commands to reproduce the ranking comparison and verify the results offline.

```sh
python analysis/evaluate.py
python analysis/quality.py
```

Compare `outputs/dose_control.tsv` with the primary table above. The per-list counts are in `outputs/rank_metrics.tsv` and the individual drug decisions are in `outputs/ranking_evaluation.tsv`.
