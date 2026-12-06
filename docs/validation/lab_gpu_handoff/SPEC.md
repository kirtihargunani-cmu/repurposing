# ADMET-AI and Boltz-2 validation of D211 repurposing outputs

Prepared December 5, 2026 (America/New_York). Status: handoff specification and audited input manifests; **no model predictions have been generated**.

## Goal and authorized scope

Run ADMET-AI on **all ranked drugs across all available cohorts**, retaining predictions and flagging uncertainty and missing evidence. Do not filter ADMET inputs to the top five, positive reversal, FDA cancer approvals, or an invented confidence threshold. Run Boltz-2 on the **top five ranked drugs per early/late window across all available cohorts** and the target units selected by D211. Keep these new outputs as validation annotations; do not modify production D211 scores or rankings.

User's final uncertainty choice: “Run all ranked drugs; flag ADMET uncertainty and missing evidence.” There is no requested numerical certainty cutoff. D211 rank, `gene_pct`, `layered_T`, model agreement, and a raw classifier output are not interchangeable with a calibrated probability of therapeutic success.

## Frozen inputs and verified counts

Repository: https://github.com/kirtihargunani-cmu/repurposing

Snapshot: `db45df29d124f517305dde1e1c1d55b0e9b21afb`.

Primary input: `results/lincs/gene_ranking_v2_tf.tsv`.

The source build manifest records November 23, 2026, revision `5d9f33c`, and a dirty working tree. Preserve this limitation: the snapshot captures the published output, but it does not establish a clean reproducible build at `5d9f33c`. Record the SHA-256 hashes in `input_audit.json`. Do not silently replace this dataset with newly generated lab outputs; report differences and version any additional run separately.

| Scope | Verified count |
|---|---:|
| All rows in primary production table | 8,595 |
| Cohort/subgroup units in primary table | 55 |
| Rows with a nonmissing production `gene_rank` | 1,497 |
| Early ranked rows / units | 615 / 20 |
| Late ranked rows / units | 882 / 33 |
| Unique LINCS compounds among ranked rows | 278 |
| Distinct source InChIKeys among ranked compounds | 277 |
| Units with any ranked rows | 36 |
| Rows with production `gene_rank <= 5` | 200 |
| Unique compounds in top-five subset | 79 |
| Unique compound × selected target-unit sets | 94 |
| Target-component rows requiring review | 179 |
| Ranked compounds missing a ChEMBL ID | 78 |

The 179 component rows are **not 179 automatically valid docking jobs**. Some sets describe paralogs, some protein complexes, and others require mechanistic context. The final binding-job count follows target review. Some unit/window combinations contain fewer than five ranked rows. Preserve existing rank ties and gaps, including cases where the production rank rule produces fewer than five rows. Never pad with another cohort, another window, or ineligible drugs.

“All ranked” means `gene_rank` is nonmissing in the primary D211 table. Ineligible/unranked rows and the separately ranked `gene_ranking_chemo_v2_tf.tsv` branch are not included in this agreed run. The complete primary table and coverage manifest are included to make exclusions visible. Do not label the 36 available units as coverage of all 55 units.

## Handoff files

- `all_ranked_rows.tsv`: 1,497 production rows, unchanged columns.
- `admet_compounds.tsv`: 278 compounds with original names, identifiers and cohort memberships.
- `boltz_top5_rows.tsv`: 200 production rows, unchanged columns.
- `boltz_target_units.tsv`: 94 compound/selected-target-set records.
- `boltz_target_components_for_review.tsv`: candidate components with review-required status.
- `cohort_window_coverage.tsv`: all 55 units × two windows, including unavailable combinations.
- `all_pipeline_rows.tsv`: complete primary production table.
- `source_snapshot/`: source annotations, ranking table, build manifest, run metadata and ranking script.
- `input_audit.json`: counts, source hashes and provenance.
- `build_handoff.py`: standard-library-only exporter; uses `git show` and does not alter the checkout.

Regenerate with:

```bash
python build_handoff.py --repo /path/to/repurposing --out /path/to/new-input-export
```

## 1. Resolve exact chemical identities

1. Resolve structures using the source full InChIKey and, where present, ChEMBL ID. Retrieve isomeric SMILES from authoritative ChEMBL/PubChem records, storing original responses, URLs, retrieval dates and checksums.
2. Cross-check the returned structure against the source full InChIKey using RDKit. Preserve stereochemistry; explicitly record unspecified stereochemistry, mixtures, protonation differences and missing structures. A matching drug name or connectivity block alone does not establish exact identity.
3. Preserve the actual LINCS compound rather than substituting its FDA ingredient. Examples requiring care include hydrocortisone acetate versus hydrocortisone, clomiphene isomer/mixture identity, salt forms, and prodrugs such as fostamatinib or mycophenolate mofetil.
4. Where model preprocessing requires salt removal or charge normalization, retain both original and model-input structures, transformation rules and the resulting identifiers. Do not remove covalent acetate/phosphate groups as though they were counterions. Avoid undocumented tautomer changes.
5. Predict each verified exact chemical entity once and map back to all source compounds/cohorts/windows. Two of the 278 records share a source InChIKey; verify equivalence before deduplicating. The final number of unique model inputs can differ after documented standardization.
6. If a drug's active metabolite is needed to test its target mechanism, add it as an explicitly labeled supplemental entity. Preserve the requested parent-drug result; do not present metabolite affinity or ADMET as a parent-drug prediction.

Write `chemical_identity.tsv` with original `pert_id`, source identifiers, resolved identifiers, original/model SMILES, parent/metabolite relationship, transformation log, identity status, evidence URL and exception reason. Unresolved identities remain in coverage reports with no fabricated predictions.

## 2. Run ADMET-AI on all resolved ranked compounds

Use a separate reproducible environment. PyPI versions checked during preparation: `admet-ai==2.0.1` (Python >=3.11) and `boltz==2.2.1` (Python >=3.10,<3.13). Use Python 3.11 for compatibility, but isolate the environments because dependencies differ. ADMET-AI 2.0.1 requires Torch >=2.8; select a build compatible with the lab GPU/driver. Package versions are not substitutes for model/checkpoint hashes. Record the exact endpoint inventory of the installed release rather than assuming it matches an older paper.

Official installation/inference documentation: https://github.com/swansonk14/admet_ai

After validating the installed CLI:

```bash
admet_predict \
  --data_path inputs/admet_resolved.csv \
  --save_path outputs/admet_raw.csv \
  --smiles_column smiles
```

Run all supported endpoints and preserve the raw output. Record package lock, model/checkpoint hashes, endpoint definitions, class polarity, units, transformations and reference-population definitions. Do not infer units from names alone or confuse a DrugBank reference percentile with confidence. Align outputs to chemical entity IDs explicitly; verify row order, duplicate handling and invalid-SMILES behavior.

Produce one row per molecule × endpoint in `admet_predictions_long.tsv` with:

`chemical_entity_id, endpoint, task_type, prediction, units, transformation, positive_class_definition, calibrated_probability, interval_lower, interval_upper, interval_level, uncertainty_method, applicability_status, measured_value, measured_units, measurement_source, evidence_status, model_version, checkpoint_hash, run_id`.

Leave unavailable quantities empty with an explicit reason. Classification scores should be labeled model scores/probabilities as documented; do not call them calibrated unless calibration has actually been evaluated. A toxicity score is not a patient-specific adverse-event probability.

### Uncertainty and evidence requirements

- If member predictions are available, retain ensemble mean and spread. Spread measures model disagreement; it is not a calibrated confidence interval and does not capture all error.
- If member outputs are unavailable, report `uncertainty_not_available`. Do not fabricate uncertainty from percentile ranks or model score distance from 0.5.
- If accessible, assess applicability using training/reference chemical similarity and relevant assay context. Name the reference set. Similarity to a marketed-drug reference is not proof of training-domain coverage.
- If independent calibration data are available, evaluate calibration by endpoint using compound/scaffold separation and training-overlap checks. Report regression interval coverage/width, classification reliability/Brier scores, and subgroup sample sizes. Do not claim a coverage guarantee for out-of-domain molecules.
- All predictions remain in the raw result even when uncertainty is high or unknown. Distinguish “predicted favorable,” “predicted unfavorable,” “uncertain,” and “unavailable”; select any decision thresholds from endpoint validation, documenting them explicitly.
- Retain measured pharmacokinetic and safety evidence separately when sourced. FDA labels and compatible human measurements take precedence for factual statements about existing drugs. Do not present agreement among predictors as experimental validation.

Map drug-level ADMET results back to **all 1,497 ranked rows**. ADMET predictions are generally molecule-level, so do not rerun an identical molecule per cohort/window or imply cohort-specific ADMET without a context-specific model. Preserve the cohort's source rank, reversal, target evidence and coverage fields.

## 3. Resolve Boltz-2 targets before building jobs

Use `layered_genes` from each top-five row, preserving its exact target-unit membership and `layered_orient`. D211 selected targets are prioritization evidence; a binding prediction will not demonstrate inhibition/activation direction or prove that the selected target mediates reversal.

For each selected unit:

1. Resolve reviewed human UniProt entries and confirm the **primary HGNC gene**, sequence, accession, isoform and sequence hash. Search results can match aliases: in a preparation probe, a PNP query returned both PPY (PNP synonym) and actual PNP. Never choose the first search result blindly.
2. Classify the unit as an alternative-target family, a physical complex, or unresolved. Split alternative targets into explicit candidate jobs; build required complexes with appropriate subunits/stoichiometry. Do not model an eight-gene ATPase annotation as one arbitrary concatenated chain or infer binding to every regulatory subunit.
3. Record the binding-relevant construct and justification. Kinase/receptor domains may be appropriate, but domain boundaries must come from structural/sequence evidence. Include omitted regions and residue-number mapping. Do not truncate solely to make a job fit while claiming full-length equivalence.
4. Review cofactors, metals, nucleic acids, oligomeric state, membrane context and covalent mechanisms. Flag unsupported cases. For example, TOP2 poisons involve a DNA cleavage complex; fluorouracil's TYMS mechanism involves an active metabolite and cofactors. A generic parent-drug/isolated-protein pose is an inadequate mechanism test.
5. Use wild-type human sequences unless a specific variant is supported by cohort/sample evidence. Activity matrices or a cohort alteration score do not specify a mutant sequence. Add mutation-specific jobs separately when justified.

Write `target_mapping.tsv`, `target_unit_review.tsv`, and `binding_jobs.tsv`. Link every job back to its target unit and every source top-five row. Each of the 200 source rows must resolve to jobs or an explicit blocked/not-applicable status.

## 4. Execute Boltz-2 on the lab GPU

Official documentation: https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md

Use the Boltz-2 model and affinity head, not a hosted newer model with the same report label. Pin `boltz==2.2.1`, checkpoints and dependencies; verify options in the installed release. Record GPU model/VRAM, CUDA/driver, seeds, MSA sources/hashes, templates, constructs and all effective settings. Generate inputs from verified structures/sequences, not display names.

Example input schema (replace placeholders; do not submit them):

```yaml
version: 1
sequences:
  - protein:
      id: A
      sequence: VERIFIED_HUMAN_SEQUENCE
  - ligand:
      id: B
      smiles: VERIFIED_ISOMERIC_SMILES
properties:
  - affinity:
      binder: B
```

Suggested initial command, subject to installed CLI verification:

```bash
boltz predict inputs/boltz/ \
  --model boltz2 \
  --out_dir outputs/boltz/ \
  --cache /path/to/lab/model-cache \
  --accelerator gpu --devices 1 \
  --use_msa_server --use_potentials \
  --recycling_steps 3 --sampling_steps 200 \
  --diffusion_samples 3 --max_parallel_samples 1 \
  --sampling_steps_affinity 200 --diffusion_samples_affinity 5
```

Pilot several reviewed jobs spanning small soluble proteins, kinase domains, and larger/complex systems. Measure time and peak VRAM, then schedule the deduplicated batch. Use normal-quality settings; do not silently reduce them after OOM. Record retries and changes. Use reusable verified MSAs; if the service is unavailable, use a lab MSA workflow or report the blocker. Do not silently fall back to single-sequence mode. Expand difficult poses with additional documented seeds/samples when instability warrants it.

Store complete structures and raw confidence/affinity JSON. Preserve `affinity_probability_binary` separately from `affinity_pred_value`. In this release the latter is documented as `log10(IC50 in micromolar)`; lower is stronger, and `10**value` is its predicted micromolar IC50. It is **not a measured Kd**, and the affinity head is intended for comparing binders rather than indiscriminate ranking of all inactive/active pairs. Binding probability is also not a calibrated probability of clinical success.

Assess ligand validity, clashes, placement in the mechanistically relevant pocket, confidence and agreement across samples. Similar poses do not prove binding. For reference complexes, optionally use DockQ v2's small-molecule pocket-aligned, symmetry-aware ligand RMSD. Standard protein–protein DockQ thresholds do not apply. Without a matching reference complex, reference RMSD is unavailable; comparison of two predictions is only consistency.

Record experimental affinity/functional assays separately, with species, construct, mutation, assay type and units. Do not merge Kd, Ki and IC50 as equivalent labels. Where useful controls exist, benchmark known binders and measured weak/nonbinders for the same target family; missing activity annotations are not negatives. Label model training overlap when known.

## 5. Reports and acceptance checks

Deliver:

1. Machine-readable identity, target review, job, prediction, uncertainty and evidence tables.
2. A complete cohort/window coverage table, including unavailable data and every failed job.
3. An HTML index and separate cohort HTML reports with all ranked drugs' ADMET annotations and top-five binding results. Separate early and late ranks, but identify repeated drug-level predictions as shared.
4. A compact comparison view: production rank/reversal, exact tested chemical entity, selected target, affinity/binding score, structural caveats, ADMET risk flags, uncertainty status, measured evidence and model/evidence conflicts. Avoid a new combined score without separately validating it.
5. Versioned scripts/configs, environment locks, checkpoint hashes, logs, checksums and a README with reproduction commands.

Acceptance:

- Source hashes and exported counts match `input_audit.json`; exporter can regenerate manifests independently.
- Every ranked source compound has an identity resolution/prediction status; all 1,497 ranked rows retain traceable joins without duplication.
- All 200 top-five source rows have binding coverage or an explicit explanation; component candidates are not falsely counted as completed jobs.
- Predictions are finite where expected; invalid structures and model failures remain explicit. Classification outputs respect documented ranges. Units/class polarity are verified.
- Molecule predictions are not presented as cohort-specific measurements. Positive D211 reversal, ADMET favorability and binding are kept as different claims.
- No invented confidence intervals, clinical probabilities, measured values or approvals. Unknown evidence stays unknown.
- HTML tables agree with machine-readable outputs and are inspected after generation.
- The final report clearly distinguishes completed runs, blocked jobs and supplemental metabolite/variant/control analyses.

## Current execution state

Only source inspection, input export, public documentation/identifier probes and partial environment setup were performed on Cloud. The ADMET dependency installation was interrupted when the user requested this handoff. No ADMET or Boltz inference was run. The Cloud machine has five CPU cores and no detected GPU; execution is intended for the lab GPU agent.
