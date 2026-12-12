# Cohort-specific Boltz-2 target assignments

The original 152 mismatched rows require **40 additional Boltz-2 predictions** for complete family coverage. One more job covers four palbociclib rows where the original overlap test matched only the shared cyclin. There are no completed, input-matched results for those 41 predictions in the pilot tables.

## Results from the frozen pilot

[The 152 changed rows](repairs_152.tsv) span 16 chemical entities, 20 cohorts and 92 distinct entity–cohort pairs. The [run list](boltz_jobs.tsv) counts each chemical entity and protein construct once across cohorts, early and late windows, screening identifiers and study arms. The [full map](cohort_map.tsv) also includes rows outside the repair set.

| Coverage | Jobs | Explanation |
|---|---:|---|
| Single-gene rows | 34 | 141 rows nominate one gene. |
| One eligible construct per row | 35 total | Four sunitinib family rows can reuse the FLT1 job. Seven vandetanib family rows need one additional job. |
| Every listed target in the 152 rows | 40 total | Add sunitinib with FLT4 and KDR, plus vandetanib with the other three ERBB family members. |
| All of the above plus the complex correction | 41 total | Add palbociclib with CDK6 and CCND1 together for both windows in TCGA-LUSC and TCGA-PAAD. |

Of the 40 requested inputs, 12 already had job definitions and 28 needed new definitions. All 40 require a prediction. A run here is one input with the existing runner's three structure samples and affinity settings. Hardware failures, retries and work kept only on a lab machine can change the number of actual launches.

## How the mapping works

The previous build selected one lead per chemical entity. The replacement filters to the exact entity and each row's nominated target set before applying the original priority rule of highest top-five support, then lowest job ID. It does not use affinity scores or cell response to select targets. In this snapshot the deterministic representatives are FLT1 and ERBB2 for the two affected families. Those choices serve the single-input ranker and carry no biological priority. The five other family jobs are recorded separately for comparison. Each family member has its own model. The code never merges family members into a synthetic complex.

Reviewed multi-chain assemblies must match a full approved chain set from the [target review](../../../outputs/target_unit_review.tsv). This keeps the allowed sodium pump subunit combinations together and prevents CDK4–cyclin D1 evidence from being reused for CDK6–cyclin D1. Unsupported mechanisms and unidentified chemical entities receive no score. New jobs use parent ligands and full-length reference proteins. The nominations are hypotheses. Cofactors, covalent mechanisms, functional states and tumour variants still need individual scientific review.

The audit uses the [locked pilot](https://github.com/kirtihargunani-cmu/repurposing/tree/3f8d2a9e66da0936278051bf6114422fb9c4381f/validation_run/studies/bionemo_top10) with 50 cached jobs and 32 other unique successful jobs. For inventory only, it pools exact inputs with finite scores across arms. The original no-overlap count is 43 fixed plus 151 adaptive minus 42 shared. The resulting 152 rows expand to 181 row–target links. Sunitinib–FLT1 appears under two perturbation IDs with identical isomeric SMILES and protein sequence, so it needs one run.

In the full map, `old_fixed` and `old_adaptive` record previous evidence availability. The `matched_*` flags check each arm independently against the corrected lead ID. The 152 original rows and four complex rows lose the unrelated scores. All 446 other previously scored rows retain their original job. The map also repairs 29 unscored assignments. Those rows do not enter the 40-job calculation. The original 807 rows without registered constructs remain unscored.

## Reproduce or stage the batch

From `validation_run/studies/bionemo_top10`, run the following commands. They generate tables, check the frozen baseline and stage inputs locally. They do not start GPU work.

```bash
python build_cache.py
python reconcile_targets.py --stage full
python -m unittest -v test_cohort_targets
```

The checked-in study stays under `outputs/`. The corrected candidate table, registry and fresh acquisition schedules use `target_repair/rebuilt/`. The cache builder reuses the frozen pre-acquisition evidence. Both arms use the same target lookup. The archived ranks, budgets and GDSC2 comparisons remain historical and have not been re-estimated. A fresh budgeted acquisition schedule and this targeted repair list answer different questions.

The staging option selects one batch. Choose `full` for the requested 40 or `all` for 41 including the complex. Alternatively, `minimum` stages 35, `family` stages only the additional five and `complex` stages only the palbociclib correction. Avoid running overlapping sets. Inputs go to `validation_run/inputs/boltz/cohort_repair_<mode>/` with a matching size manifest. The existing runner accepts the corresponding set name. For example, on an allocated lab GPU with `GPU_ID` set to its device number, the full batch command from the same study directory is

```bash
python ../../scripts/s6_run_boltz.py --set cohort_repair_full --device "$GPU_ID" --skip-done
```

The run list is a snapshot of committed pilot evidence. Compare the input SHA-256 values with any additional lab-only artifacts before submitting. The runner's skip option only consults the log for that set. Check completed output files before using results. For subsequent analysis join each returned job ID to `lead_job_id` for primary scoring or to the individual IDs in `matched_job_ids` for family comparisons. Missing values stay missing until exact results are available. Treat this as post-pilot analysis.

## Input records

[Additional reference sequences](extra_targets.tsv) retain accessions, source URLs, lengths and sequence hashes. Seven came from UniProtKB and four are human RefSeq isoform-1 records with UniProt cross-references via KEGG. The latter include EPHA2, MAP2K2, PTK6 and MST1R. MST1R applies only to previously unscored rows. The three RefSeq proteins in the 40-job list have not been independently compared residue by residue to a fresh UniProt download. Raw YAML hashes use the repository's original serializer. The full-length inputs represent the listed sequences, with no tissue adjustment.
