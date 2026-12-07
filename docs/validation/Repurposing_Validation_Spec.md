# Validating ADMET, binding affinity, and binding poses for repurposing candidates

**Implementation specification · December 7, 2026**  
**Decision to support:** Which model, if any, predicts each property accurately enough for its intended use? For each nominated drug–target pair, what evidence supports its predicted affinity and pose?

Use the existing drug structures, target sequences, and cohort ranks. AgentD supplies callable prediction tools. Our own evaluation supplies the measured references, controls, and decision rules. The first implementation should reproduce the comparison below, add Deep-PK, then validate affinity and poses starting with the existing Boltz-2 pilot.

## 1. Starting data and comparison already completed

The frozen repurposing snapshot is `5b8aa150a74baf59b15a31ebd32321d6bc3754aa` on `codex/repurposing-validation-handoff`. It has 277 chemical entities, 278 LINCS perturbagen IDs and 1,497 ranked cohort/window rows. ADMET predictions repeat across the rows carrying the same entity. Binding work starts with the five pilot jobs drawn from 153 prepared jobs. On implementation, fetch the latest branch and incorporate any lab pilot results added after this snapshot. [Repurposing snapshot](https://github.com/kirtihargunani-cmu/repurposing/tree/5b8aa150a74baf59b15a31ebd32321d6bc3754aa)

**Direct comparison using existing predictions.** Join ADMET-AI 2.0.1 to the frozen MiniMol endpoint heads on full chemical entity ID and endpoint. Each of the 22 correspondingly named endpoints has 277 paired predictions. The rank correlations below describe which compounds the two models score similarly. Accuracy uses measured labels and a separate denominator.

| Endpoint | Spearman correlation of the two prediction sets, n = 277 | Metric on matched test labels | Measured n | ADMET-AI | MiniMol |
|---|---:|---|---:|---:|---:|
| Drug-induced liver injury (DILI) | 0.861 | AUROC, higher is better | 17 (12 positive) | 0.917 | 0.950 |
| hERG inhibition | 0.870 | AUROC, higher is better | 6 (3 positive) | 1.000 | 1.000 |
| Aqueous solubility | 0.736 | MAE, log10 mol/L | 12 | 0.554 | 1.055 |
| Elimination half-life | 0.598 | MAE, hours | 11 | 18.90 | 11.67 |
| Ames mutagenicity | 0.289 | No estimate in this summary | — | — | — |

The measured subset comprises 176 entity–endpoint pairs across 93 entities after the filters below. These small endpoint samples serve as a reproducibility and plausibility check. Overlap with ADMET-AI training and MiniMol pretraining remains unresolved. The previously reported 21/22 wins used Morgan fingerprints as the comparator. In the five physical-range checks, ADMET-AI returned 200 violations affecting 140 entities, and MiniMol returned zero. MiniMol constrains these outputs during model fitting. The half-life and solubility errors above show why physical validity and predictive accuracy merit independent checks.

**Reproduction steps** (paths relative to the snapshot)

1. Read `validation_run/outputs/admet_predictions_long.tsv` and `docs/validation/minimol_evaluation/results/drug_endpoint_predictions.tsv`. Keep MiniMol rows with `model == minimol_frozen`. Lowercase endpoint identifiers for this two-model join. Assert one row per entity/endpoint in each input after filtering and 6,094 joined rows. Calculate Spearman across chemical entities per endpoint.
2. Read `docs/validation/minimol_evaluation/results/experimental_label_matches.tsv`. Keep `match_type == exact_full_inchikey`. For the preliminary measured subset, require an archived `test` row, no MiniMol head-training connectivity match for that endpoint, and one distinct numeric label across *all* exact matches for that entity/endpoint. Collapse identical labels, then count each entity once per endpoint. The classifier metrics use positive-class scores. Apply the absolute-error calculation on the archived endpoint scale.
3. Check negative half-life, volume of distribution, and hepatocyte and microsome clearance. Flag plasma protein binding percentages outside [0,100]. Count both invalid predictions and affected entities. Preserve the raw values. [Existing MiniMol report and benchmark design](https://github.com/kirtihargunani-cmu/repurposing/blob/5b8aa150a74baf59b15a31ebd32321d6bc3754aa/docs/validation/minimol_evaluation/REPORT.md)

## 2. Call AgentD for existing candidates

Pin the authors’ `hoon-ock/AgentD` release branch at `2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b`. The repository carries an MIT license. Its full CLI/MCP pipeline also retrieves compounds, generates analogs, and filters its output. Use its individual tools for this fixed-candidate experiment. The prediction functions themselves do not require an LLM reasoning step. Install compatible pinned dependencies and verify model and encoder downloads in the lab environment. AgentD’s license applies to its code; model and hosted-service availability have their own terms. [License](https://github.com/hoon-ock/AgentD/blob/2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b/License) · [Prediction functions](https://github.com/hoon-ock/AgentD/blob/2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b/agentD/tools/prediction.py)

| Component | Invocation for this project | Preflight that must succeed |
|---|---|---|
| BAPULM | Call AgentD’s `predict_affinity_batch` with one verified protein sequence and an absolute path to a CSV with a `SMILES` column. Group eligible compounds by sequence. | Load the bundled affinity checkpoint and the ProtT5 and MoLFormer encoders. Record revisions, hashes, tokenizer lengths, returned structure identities and finite numeric outputs. |
| Deep-PK | Call AgentD’s `get_admet_predictions` or use the provider’s REST API. Both call the same service. Store a single Deep-PK prediction per entity/endpoint/version. | Submit a small public-structure batch, capture the response and job ID, resume polling, verify returned structures and endpoint fields. |
| Boltz-2 | Use our existing version-pinned pilot inputs, raw artifacts and runner. AgentD can also launch Boltz as a subprocess. | Confirm hashes and artifact-level coverage before scheduling more inference. Our same-input Boltz output counts once across the two invocation routes. |

Illustrative calls from an installed AgentD environment, with writable output directory, absolute CSV path and one verified FASTA sequence supplied by the caller:

```python
import json
from agentD.tools.prediction import get_admet_predictions, predict_affinity_batch

affinity_receipt = predict_affinity_batch.invoke({
    "data": json.dumps({"sequence": target_sequence, "smiles_path": smiles_csv})
})
admet_receipt = get_admet_predictions.invoke({"csv_file_path": smiles_csv})
```

These signatures were inspected in source. Verify with a real smoke test. Run each target/batch in a separate output directory with a unique input filename. The pinned AgentD wrappers can return error strings or per-compound error cells, and their private workers can return process code zero without checking the output. Validate the resulting files and rows. For an auditable or interrupted Deep-PK batch, prefer the direct API adapter because the successful wrapper output exposes a CSV path and can discard the job ID or raw response. [AgentD workers](https://github.com/hoon-ock/AgentD/blob/2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b/mcp_agent.py) · [Deep-PK API](https://biosig.lab.uq.edu.au/deeppk/api_docs)

## 3. Three-way ADMET benchmark

**Identity and coverage.** Reuse `validation_run/outputs/chemical_identity.tsv`. Keep the original and submitted SMILES, full InChIKey, salt/parent relationship, stereochemistry warnings, and input hashes. Across the archive, 168 of the 277 entities have at least one exact label match covering 847 entity–endpoint combinations. Another 72 have connectivity-only matches. Use exact identity for the primary accuracy analysis. Examine the 93 partially specified stereochemistry cases separately. Keep pert_id and cohort relationships in a mapping table and join predictions to it only after scoring.

**Endpoint crosswalk.** Populate one row for each of the 22 MiniMol heads and each candidate ADMET-AI/Deep-PK output. Record predictor field, quantity, species, matrix, assay, threshold and class polarity, units, transformation, source citation, and status (comparable, convertible, separate task, or unavailable). ADMET-AI’s 19 additional modeled endpoints can still be reported with their own coverage. Verify Deep-PK response keys, labels, and numeric scores against the live schema before freezing the crosswalk.

| Property group | Comparison rule |
|---|---|
| Solubility and lipophilicity | Compare aqueous logS in log10 mol/L under compatible conditions. Match logD at pH 7.4 to the corresponding experimental endpoint. Record salt, temperature and pH when available. LogP is a distinct quantity. |
| Liver injury, hERG and Ames | Match DILI evidence definitions, hERG assay/inhibition cutoffs and Ames positive-class semantics. Deep-PK lists distinct liver-toxicity fields. Lock the selected field before examining test performance. |
| CYP2C9, CYP2D6, CYP3A4 | Match each isoform and distinguish inhibition from substrate status. Audit assay thresholds and the orientation of returned class scores. |
| BBB, P-gp, intestinal absorption, oral bioavailability and Caco-2 | Check categorical versus continuous outputs, threshold, transporter action, permeability direction, units and any log offset. Compare bioavailability only at compatible cutoffs. Keep different biological questions in separate rows. |
| Half-life | Score ADMET-AI and MiniMol against continuous hours. Deep-PK documents a terminal half-life class of ≥3 hours. For a three-method binary discrimination test, derive the same class from compatible measured hours and use continuous model predictions as ranking scores. Evaluate hour-based MAE only for models returning hours. |
| Hepatocyte and microsome clearance | Preserve each in-vitro system and its units. Deep-PK documents total systemic clearance in mL/min/kg. Benchmark that field against measured total clearance as a separate endpoint. |
| Plasma protein binding and volume of distribution | Convert fraction unbound to percent bound only after confirming the unit, human plasma matrix, and compatible conditions. Match steady-state volume definition and L/kg, including log transforms. |
| Acute toxicity (LD50) | Match species, route, exposure duration and molar/mass scale. An unmatched or categorical output receives its own entry. |

AgentD’s public BCL-2 example already contains separate columns for Log S, direct plasma protein binding, fraction unbound, Liver Injury I (DILI), Liver Injury II and a half-life class probability. Use this archived CSV as a parser fixture. Prefer the direct percent-bound field if its scale and definition match. Check whether each probability refers to the named positive class or the predicted class before computing an AUROC. [AgentD example results](https://github.com/hoon-ock/AgentD/blob/2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b/runs/BCL2_pipeline/iter_01/property/admet_before.csv)

Deep-PK publishes its endpoint definitions and datasets. Differences between field names in documentation or responses require explicit mapping. [Provider definitions](https://biosig.lab.uq.edu.au/deeppk/theory) · [Provider datasets](https://biosig.lab.uq.edu.au/deeppk/data)

**Run order**

1. Freeze the crosswalk, label protocol, model versions and primary metrics. Download the [versioned TDC archive](https://zenodo.org/records/20180944) used by the existing MiniMol script and verify SHA-256 `8ac217bd8c316d04d15ab2ef5173ef6e9a084e156dfcd16c0ac21e2ed6e4590b`. Preserve its test split and saved heads. Reuse existing predictions for the 277 molecules. Run ADMET-AI on the full shared test structures, reusing any exact cached inputs. Fetch Deep-PK only for distinct structures needed by the common benchmark and candidate panel. Score labels at the molecule/assay level.
2. For Deep-PK use multipart `POST /deeppk/api/predict` with `smiles_file` and `pred_type=admet`. Persist the job ID before polling with `GET` and multipart `job_id`. Cache input hash, date, provider metadata/version if exposed, and raw output. Honor service limits. On timeout, resume the same job with backoff. If submission acknowledgement is ambiguous, record that state before any resubmission. Reconcile returned structures using exact chemical identity. Keep rejected, transformed, ambiguous and missing rows visible. Only structure data are needed by this service. [API documentation](https://biosig.lab.uq.edu.au/deeppk/api_docs)
3. Build a per-entity, per-endpoint exposure manifest for MiniMol head training, ADMET-AI supervised training, and Deep-PK train/validation files. Record exact keys, connectivity and scaffold overlap, and unknown pretraining exposure. Evaluate the archived TDC comparison as a reproducible diagnostic. For model selection, curate a separate external or temporal assay set with compatible endpoints and documented collection/release dates. Deduplicate by source measurement, keep calibration molecules/scaffolds separate from test, and stratify seen, unseen and unknown exposure. If independent coverage is insufficient, report the deficit and defer selection.
4. For classification report average precision, AUROC, prevalence, class counts, Brier score and a reliability plot where a correctly oriented probability exists. Use average precision as primary for imbalanced CYP tasks and AUROC by default for other binary tasks. For regression report MAE in the assay unit as primary for absolute prediction, plus median error, bias, RMSE, R², Spearman and range violations. Include prevalence and training-median baselines as applicable. Calibrate on the separate calibration set only. Report coverage and interval width for any regression uncertainty model.
5. Compare models on exactly the same labeled entities for a given endpoint. Report the three-model intersection, larger pairwise intersections, and coverage of every model. Use paired scaffold-cluster bootstrap intervals for metric differences (proposed 2,000 resamples, fixed seed). Report how many replicates have both classes. Present tiny or single-class samples descriptively. Specify multiple-comparison handling before confirmatory superiority claims. Analyze sensitivity to uncertain identity, overlapping scaffolds and conflicting measurements.
6. Issue an **endpoint-specific decision**. Predefine acceptable error or false-negative cost for the use case before opening external results. Deep-PK can replace an endpoint if its mapped output meets that tolerance, shows adequate calibration and coverage, and has favorable paired evidence against the current choice. A tie with wide intervals stays unresolved. If availability is the reason for switching, document it as an operational choice. Measured exposure, route, dose, tissue and free fraction are needed before making a candidate-specific exposure claim.

## 4. BAPULM affinity and Boltz-2 pose validation

**Test units.** Start with acyclovir–PNP, dabrafenib–BRAF, palbociclib–CDK4/cyclin D1, digoxin–ATP1A1/ATP1B1 and nicardipine–CACNA1C. Read `binding_jobs.tsv`, `target_mapping.tsv`, `target_unit_review.tsv`, and `s5_inputs_pilot.json`. Record exact entity, sequence accession/hash, wild type or variant, construct, subunits and required cofactors. BAPULM accepts one sequence. Any CDK4-only or ATP1A1-only result requires an explicit subunit hypothesis and a matching assay; retain the complex as its own test unit. Never concatenate chains for this head. Audit the pinned implementation’s 278-token molecular and 3,200-token protein truncation limits. Flag substitutions and any truncated input. [BAPULM adapter](https://github.com/hoon-ock/AgentD/blob/2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b/agentD/tools/BAPULM.py)

**Affinity reference set.** Query ChEMBL, BindingDB and primary publications for the exact chemical entity and target construct. Store assay and publication ID, species, variant, cofactors, endpoint, value, unit, relation (=, <, >), method, assay conditions and source URL. Deduplicate the same measurement across databases. Preserve censored values as bounds and stratify incompatible assays. Compare the AgentD output labeled predicted pKd with matched direct Kd converted as −log10(Kd in M). Audit the checkpoint’s training-label provenance. Compare Boltz’s predicted log10(IC50 in µM) with compatible IC50 measurements of the same construct/mechanism. Keep Ki and cellular-response measurements in separate strata. Retain the Boltz binary binder score as a separate classifier output. [BAPULM authors](https://github.com/radh55sh/BAPULM) · [Boltz output definitions](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md)

For the five pilot pairs, report the predicted and measured values side by side with absolute log error where defined. One drug per target is insufficient for within-target ranking or selectivity. For a larger validation, add measured reference ligands spanning strong and weak activity on each tractable target, including measured inactive examples for binary discrimination. Check train/test exposure by pair, sequence homology, scaffold and structure release date. Report per-target errors, within-target Spearman where supported, and macro-averages across targets. For selectivity, require the same compound measured against the intended target and prespecified off-targets under comparable assay conditions. Compare predicted and measured on/off margins within the same endpoint family. Missing measurements remain unknown.

**Pose references.** Import the lab agent’s recovered affinity JSON, per-pose confidence JSON and structures before launching new runs. The snapshot records four successful exits; nicardipine’s last exception was a missing pre-affinity intermediate. Track status of structures and affinity independently for all five. A partial structure can undergo reference comparison even when affinity is missing. Preserve the original input and attempt ID for any retry.

Search the PDB for experimental complexes with the same ligand, compatible target, binding-site residues, state, variant and subunits. Record PDB ID, release date, method, resolution where reported, occupancy/alternate location, assembly, chain mapping, ligand identity, cofactors and any template/training overlap. Select the primary reference by prespecified structural criteria before viewing model errors. Label analogs, homologs, mutant mismatches and absent references. For homology or mismatched ligands, limit the claim to what the reference actually supports.

For each comparable structure, use the existing `docs/validation/lab_gpu_handoff/scripts/evaluate_poses.py` adapter for pocket-aligned, symmetry-aware ligand heavy-atom RMSD in Å. Add contact recovery using the mapped set of protein residues with any heavy atom within 4.0 Å of a ligand heavy atom in each structure; report precision, recall, F1 and reference contact count. Treat empty denominators as undefined. Keep ligand ipTM and whole-complex confidence alongside these measured errors. Report the model selected by its own confidence first, all samples separately, and best-of-samples only as a sampling diagnostic. Missing comparable reference means accuracy is unknown. [DockQ small-molecule output](https://github.com/wallnerlab/DockQ#scoring-small-molecule-docking-poses)

## 5. Outputs and acceptance checks

| Deliverable | Required content |
|---|---|
| Endpoint dictionary and independent-label manifest | Field mapping, class polarity, units, transformations, assay source, provenance, fit/calibration/test membership and overlap status. |
| ADMET predictions and benchmark tables | One record per entity × endpoint × model version. Include job/input provenance, status, raw score, units, paired metrics with denominators and intervals, and one model-selection decision per property. |
| Binding and pose tables | One affinity record per model × entity × construct × attempt and one pose record per sampled model. Link to the assay or PDB, raw artifacts, missing-evidence reasons, and checksums. |
| Candidate summary and run manifest | Link the drug/cohort/window rank to the shared molecule record, selected target, predicted and measured evidence, uncertainty, and applicable exposure limitations. Include commands, environment, hashes and retry receipts. |

Acceptance checks: reproduce the 277 × 22 two-model join and the preliminary measured counts above; preserve all 1,497 ranked rows and their original ordering when annotating; include every pilot pair and disposition; test class polarity, half-life task mismatch, log-unit conversion, exact versus connectivity-only joins, multichain mapping, and a missing assay/PDB; rerun a completed batch from cache without duplicate submissions; verify sample tables against raw JSON and source assay records. Report the independent benchmark, binding validation and pose validation as completed only for the rows with supporting evidence.
