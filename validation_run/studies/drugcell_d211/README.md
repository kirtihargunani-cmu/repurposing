# Do the D211 drug lists hold up against DrugCell?

Frozen DrugCell supports part of the late colon-cancer shortlist. The comparison gives little evidence for the top-ten order across cancers as a whole. It tests agreement between a mutation-based response predictor and the expression-based D211 pipeline. It contains no observed patient drug-response outcomes.

## Results

The run scored 6,008 of 6,886 distinct patients in the ranked cohort memberships and 276 of 277 distinct candidate chemical entities. It produced predictions for **1,496 of 1,497 D211 rows**, in **36 cohorts and 53 cohort/windows**. Ipratropium (one early melanoma row) was carried as missing because its verified structure disagrees with its source stereochemistry. Of the scored compounds, 63 exactly matched the released DrugCell compound catalog and 213 used a newly computed fingerprint. An exact-identity catalog check can miss a differently represented form of a previously encountered compound.

Only 29 lists (13 early and 16 late) had more than ten scoreable drugs, so only those lists can test top-ten membership. Results are per-list averages. “Chance” uses 20,000 common permutations of drug identity across all lists; the one-sided p-value is for at least as much overlap. Shuffling identities together preserves the reuse of drugs and the correlation of predictions across related cohorts.

| DrugCell ranking used for comparison | Cohort/windows | Shared drugs per top ten | Chance | Permutation p |
|---|---:|---:|---:|---:|
| Absolute predicted sensitivity, both windows | 29 | 2.55 | 2.37 | 0.303 |
| Cohort-specific sensitivity, both windows | 29 | 2.90 | 2.37 | 0.0168 |
| Absolute sensitivity, early / late | 13 / 16 | 2.54 / 2.56 | 2.57 / 2.21 | 0.546 / 0.208 |
| Cohort-specific sensitivity, early / late | 13 / 16 | 3.08 / 2.75 | 2.56 / 2.21 | 0.0926 / 0.0458 |
| Cohort-specific sensitivity after excluding the colon parent and both colon subgroups, post hoc | 23 | 2.22 | 2.34 | 0.724 |

Across the 29 lists the median full-order Spearman correlation was 0.115 for absolute sensitivity and 0.057 for cohort specificity. The unadjusted global p-values above describe different prespecified score definitions and windows; the leave-colon-out analysis was added after inspecting the cohort results. Per-list results also include an exact hypergeometric test with multiple-testing corrections.

**Late colon adenocarcinoma.** Six of D211's ten candidates were also in the genotype-specific DrugCell top ten for TCGA-COAD (6 vs 1.96 expected from 51 candidates) and its CIN-like subgroup (6 vs 1.89 expected from 53). Five were shared across both analyses: erlotinib, afatinib, trametinib, PD-0325901 and dabrafenib. The sixth was MEK-162 for the parent cohort and lapatinib for the subgroup. The full-list correlations were 0.55 and 0.48. The parent cohort included 269 matched patients and the subgroup 180 drawn from that parent. The two enrichment tests each gave q = 0.026 within the 29 cohort-specific tests and q = 0.051 across both score definitions. They describe related cases, with a common drug-mechanism theme. The leave-colon-out result gives no basis for broadly promoting or removing the other cohorts’ drugs.

**Candidate eligibility is a different question.** The ranking test above compares drugs *within* D211's eligible set. As a descriptive cross-check among the same 29 windows, the median probability that an eligible drug outranked a compound from the remaining panel was 0.595 by absolute sensitivity and 0.541 by specificity (0.5 = chance ordering). This comparison uses the 276 scored project drugs as its universe. It has no matched negative clinical outcomes and no class adjustment.

## How we used cohort genotypes

- Used exact expression-sample memberships from Step 1 and Step 10 v2. For TCGA, matched the tumor sample-type barcode to the public MC3 MAF and required evidence of a PASS variant to establish observability. For TARGET-NBL, matched 103 expression cases to public whole-exome somatic MAFs in GDC. Kept targeted-panel data outside the analysis. The mutation matrix indicates nonsynonymous coding or canonical splice calls in the 3,008 genes, in the released order. Samples with usable profiling evidence and no qualifying call in these genes can have an all-zero vector. We retained 99 such samples. Genotype coverage varies markedly; ovarian cancer contributes only 19 of 422 listed patients under these matching and filter rules.
- Used the official v1.0 pretrained weights. Matched compounds with verified full InChIKeys and reproduced the published radius-2, 2,048-bit achiral Morgan fingerprints for **all 684/684** entries, bit for bit. Computed separate genotype and drug embeddings with the official forward pass, then applied the checkpoint's final layers. The worst absolute difference against direct patient–drug forward inference on 32 seeded pairs was 5.4 × 10⁻⁷. Each patient–drug prediction is reused for early and late D211 comparisons.
- For absolute sensitivity, rank each drug by its cohort median predicted viability AUC (lower implies more sensitivity). For genotype specificity, subtract that cohort median from the drug's median AUC in patients outside the entire parent cancer and divide by the outside-parent interquartile range. Higher values imply greater relative sensitivity. Cohort summaries give each patient equal weight. Early and late refer exclusively to D211. DrugCell has no treatment-time input.
- Cohort comparisons preserve original eligible lists, use identical scoreable drugs and retain short lists in the tables. DrugCell's GDSC/CTRP cell-line training, extrapolation to tumor genotypes and compounds outside its exact catalog, and lack of tissue expression, exposure, dose schedule and ADMET limit the interpretation. Discordance alone cannot establish that a candidate fails.

## Files and reproduction

[Candidate scores and ranks](outputs/candidate_ranks.tsv) · [Each cohort/window and its ranked-list tests](outputs/cohort_agreement.tsv) · [Global permutation tests](outputs/global_overlap_null.tsv) · [Eligibility vs other candidates](outputs/eligible_panel.tsv) · [Genotype coverage](outputs/cohort_coverage.tsv) · [Chemical identity coverage](outputs/compound_coverage.tsv)

Run these commands from a work directory with space for raw data, using the paths to the three scripts in this study. The preparation script downloads the release-specific inputs, verifies the checkpoint and MC3 hashes, and verifies the checksums of the pinned NBL files. Compact outputs are under `outputs/`. The reusable per-specimen score matrix stays in the run directory. No patient-level score matrix or model weights are committed.

```bash
python /path/to/study/prepare_inputs.py
python /path/to/study/run_drugcell.py
python /path/to/study/assess_lists.py
```

The run used Python 3.12, CPU PyTorch 2.5.1, RDKit 2026.09.3, NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0, with Git, gzip and cut. Upstream code and released data are pinned at [DrugCell c507e1d](https://github.com/idekerlab/DrugCell/tree/c507e1d821fac0201e42f831a1d772e7ef42b00e). Repurposing inputs are pinned at [ab1219b](https://github.com/kirtihargunani-cmu/repurposing/tree/ab1219b1a507c84afae4d0b2fddbdd545b065bd9). The authors' release predicts normalized viability AUC from mutation vectors and ligand fingerprints. [DrugCell paper](https://doi.org/10.1016/j.ccell.2020.09.014) · [Checkpoint](https://drugcell.ucsd.edu/downloads/)
