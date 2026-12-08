# Automated rescoring of cancer repurposing candidates

## Decision and deliverable

For every D211-eligible drug in a cohort and LINCS time window, produce a new score and rank automatically. The primary score estimates the ordering of drugs by **cohort-selective cell response**. Report human exposure and liability separately, with an optional explicit rule for using them to change the experimental priority. Clinical benefit would require a different outcome dataset.

The current ranked table contains 1,497 rows, 277 chemical entities, 36 represented cohorts and 1,153 distinct chemical entity–cohort combinations. There are 615 early rows and 882 late rows. These counts precede linkage to outcomes. The effective training set will be smaller.

## What a drug row contains

| Source and unit | Features | Joining rule |
|---|---|---|
| D211, cohort × drug × window | Gene-level reversal, dependency, alteration, overactivity, orientation, line and condition counts | Preserve the eligibility gate, time window and original rank. Use original rank for comparison. |
| Structure and potency, entity × construct | Boltz binder probability, predicted log IC50, ligand interface confidence and variation across samples. Optionally add measured potency, labeled by assay type and units. | Match the chemical form, target, variant and required subunits to the cohort annotation. For multiple alternatives, use the target with the strongest pre-existing cohort evidence as the lead, determined before reading affinity. Keep other target-level records linked; summarize their coverage. An obligate complex is one construct. |
| ADMET and PK, entity | Preselected permeability/efflux and solubility features, measured exposure if available, and indicator of observed versus predicted source. Carry predicted hERG, liver-injury and Ames liabilities plus validation status. | Attach chemical properties once per exact entity. Apply tissue-specific features only where relevant, such as CNS penetration for a brain indication. Use drug- and assay-specific unbound conventions before comparing exposure and potency. |
| Coverage | Assayed lines, acquisition reason, construct coverage, model disagreement and applicability | A failed structural run or incompatible construct has unknown values. Coverage determines when a feature block can contribute and supports diagnostics. It is never assigned zero affinity. |

Boltz reference RMSD requires a known experimental pose. Use it to benchmark the structure method. Its availability would otherwise reward previously characterized ligands. Use confidence and sample consistency for prospective rows. Keep BAPULM as an exploratory feature block given the project's pooled concordance of 0.510. The published model DrugCell can serve as a frozen response comparator or an optional input where matched cell genotypes and drug structures exist. Audit overlap with its GDSC and CTRP training data.

## What the model learns

1. **Build development labels.** Reuse the per-drug selective response calculation in `scripts/79k_sensitivity_validation.py`. In the PRISM secondary screen, orient the dose–response area so higher values indicate stronger growth inhibition. Within each drug, standardize against its screened cancer lines, then use the existing Celligner weights to average over lines matching the cohort. Respect the script's screened-line and covered-weight requirements. Retain dataset, line identities and weighted coverage. Summarize the overlap with the 1,153 distinct entity–cohort combinations before fitting. Verify that high relative selectivity also corresponds to appreciable absolute activity when interpreting a top candidate.
2. **Form comparisons.** Within each cohort and window, compare drugs with measured, distinguishable responses from the same assay dataset. Fit to their ordering. Give cohorts balanced influence. The two window rows share a viability label when only one duration was measured. Keep them in one split and weight a repeated drug–cohort outcome once in aggregate. Keep separate window predictions and avoid interpreting these as time-specific viability measurements.
3. **Fit a small model.** Use a regularized linear pairwise ranker as the baseline and a shallow CatBoost pairwise ranker as the nonlinear candidate. Share weights across cohorts. Candidate interactions include target dependency with matched potency, exposure with potency, and reversal strength with the number of supporting lines. Avoid using drug identifiers or raw cohort ranks as shortcuts. Train preprocessing on the training folds. A response assay can teach whether ADMET features predict cell response. A human toxicity penalty needs separate evidence and an explicit priority rule.
4. **Score all eligible rows.** Fit a base model on broadly available features. Evaluate a structural adjustment on top of out-of-fold base scores for rows with compatible constructs. Activate the adjustment only after it adds held-out value over the same base predictions on the same rows. The base model supplies scores for candidates without compatible structures. If the structural rows are concentrated in the original rank extremes, include a rank-stratified sample from the middle and across target families before generalizing the adjustment.
5. **Return one ordered list per cohort and window.** Output the model score, its within-list percentile, new rank, D211 rank and change, uncertainty or resampling spread, matched target, and feature blocks used. Attach the leading reasons for movement to every row automatically. For an exposure- or safety-adjusted priority, keep the fitted response score available and version the decision rule independently. One explicit option is to subtract a declared number of percentile points for a validated liability flag. Report which candidates change positions across the chosen penalty range, review benchmark coverage and flag missing human exposure separately. No clinical trade-off has been fitted in this design.

## Test before using the new rank

Compare D211 alone, a learner with D211 features, that learner plus ADMET/PK, and the further addition of construct-matched affinity and pose. Compare both on the full eligible set with fallbacks and on identical rows with all features. Include drug-only and structural-coverage-only baselines to reveal generic potency or selection shortcuts. For rare features, report uncertainty and the number of distinct drugs and target families that support each comparison.

Use separate holdout exercises for unseen chemical scaffolds and unseen parent cancer groups. Keep sibling subgroups, aliases, duplicates and repeated windows together as required by each split. Track shared cell lines and prevent their responses from crossing a claimed independent cohort test. Compute any response normalization against a permissible reference set for each split. Use nested tuning within development data. The project has used PRISM previously. Reserve genuinely unused response measurements or a new blinded panel for final confirmation, with training exposure audited for all pretrained baselines.

Evaluate per-cohort NDCG@10 on ordered response grades and within-cohort pairwise concordance. Use the same evaluable drugs for all model comparisons, show counts for short lists, report macro-averages and cluster uncertainty over independent drug scaffolds and parent cancers. An improvement that vanishes when the same compounds or target families are held out does not support deployment to new chemistry. Confirm that the full model improves top-of-list performance beyond D211 and the simpler fitted model before changing the production default.

## Source files

- [D211 candidates with ADMET](https://github.com/kirtihargunani-cmu/repurposing/blob/main/validation_run/outputs/ranked_rows_with_admet.tsv)
- [Cohort-selective response calculation](https://github.com/kirtihargunani-cmu/repurposing/blob/main/scripts/79k_sensitivity_validation.py)
- [Previous use of sensitivity data](https://github.com/kirtihargunani-cmu/repurposing/blob/main/docs/DRUG_SIDE_PLAIN_LANGUAGE.md)
- [Project validation of ADMET, affinity and pose](https://github.com/kirtihargunani-cmu/repurposing/blob/main/validation_run/docs/VALIDATION_RESULTS.md)
- [Rank-extremes sampling design](https://github.com/kirtihargunani-cmu/repurposing/blob/codex/boltz-top-bottom-10/validation_run/rank_extremes/LAB_RUN.md)
- [CatBoost ranking objectives](https://catboost.ai/docs/en/concepts/loss-functions-ranking)
- [DrugCell model and training sources](https://github.com/idekerlab/DrugCell)
