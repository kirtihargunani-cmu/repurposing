# AlphaFold 3 pose prediction and evaluation scripts

These scripts prepare and run **local AlphaFold 3**, extract confidence for the requested drug–protein interface, and evaluate poses with DockQ v2. They do not predict affinity and do not include AF3 weights, databases or a license grant. Use the lab's authorized installation and record its commit, checkpoint identity, database versions and GPU environment.

## Scope and input review

Use the same reviewed chemical entities, target constructs, cofactors and complexes as the Boltz-2 jobs so comparisons are interpretable. The candidate pool is the 200 top-five source rows / 94 unique selected target units in the main spec. ADMET/structural triage can reduce the executed pose subset, but every omitted source row must retain a status and reason. At this handoff there is no approved numerical ADMET or Boltz probability threshold; preserve `pass`, `fail`, `review`, and `unknown` rather than inventing a “high-confidence” percentage.

The lab agent must first resolve the supplied chemical and target manifests. `config/reviewed_jobs.example.jsonl` is an intentionally invalid, blocked template, not a runnable drug example. Fill one reviewed complex per line. `af3.sequences` uses the official AF3 local input schema; include verified protein chains and ligand SMILES or CCD codes. Record primary ligand and receptor IDs outside `af3` for confidence collection. Protein sequences, constructs and chemical identity must be verified before setting `identity_verified=true` and `target_review_status=ready`.

Use one explicit chain ID per chain. Cofactors/ions can use separate CCD ligand chains; include DNA/RNA where required by the mechanism. The preparation script passes `bondedAtomPairs` and user CCD through, but the official AF3 parser is the final schema validator. Covalent ligand bonds require named CCD atoms; SMILES ligands cannot directly specify these bonds. Review covalent systems individually. A successful parse is not chemical or mechanistic validation.

Schema version 3 is emitted for compatibility with the documented MSA/user-CCD path fields. The fetched current docs also describe version 4 descriptions; do not add version-4-only fields without updating and validating the adapter. Resolve any external MSA/template/userCCD paths to absolute lab paths; retain their hashes. Omitting MSAs requests AF3's data pipeline; explicit empty MSA fields suppress that search and must not be inserted as a fallback.

## Execution

Prepare inputs in a Python environment with RDKit. Only the pose evaluator needs DockQ (tested here with `DockQ==2.1.3`). The AF3 inference interpreter is a separate existing lab environment.

```bash
python scripts/prepare_af3.py \
  --jobs reviewed_jobs.jsonl --out inputs/af3 --seeds 11 22 33

python scripts/run_af3.py \
  --manifest inputs/af3/manifest.json \
  --af3-root /path/to/alphafold3 \
  --python /path/to/af3-env/bin/python \
  --model-dir /path/to/af3-weights \
  --db-dir /path/to/af3-databases \
  --out outputs/af3 --samples 5 --gpu-device 0 --plan-only
```

Inspect the resulting commands, then rerun without `--plan-only`. Three fixed seeds × five samples yield 15 sampled poses per complex. This is an initial sampling plan, not a guarantee of accuracy. The wrapper runs jobs sequentially on one selected GPU, writes per-job logs/status and supports skipping identical completed inputs. Use a new output directory for changed settings or incomplete retries; it refuses to overwrite an existing incompatible status. It does not install AF3 or download its databases.

AF3's genetic search and model inference have substantial RAM, disk and GPU requirements. Verify the lab installation using Google's documented smoke test before the scientific batch. The official current guide recommends at least 64 GB RAM for searches and describes up to approximately 1 TB of full databases. Use validated platform settings; do not infer compatibility from the mere presence of a GPU. Containers can be used, but the wrapper as supplied expects execution within the environment where the AF3 Python interpreter and database paths are directly accessible.

Collect outputs:

```bash
python scripts/collect_af3.py \
  --manifest inputs/af3/manifest.json \
  --af3-out outputs/af3 --out outputs/af3_pose_confidence.tsv
```

The collector retains whole-complex confidence, ligand atom pLDDT, receptor–ligand directional mean PAE, and per-receptor pair ipTM/minimum PAE. It uses reported chain IDs, falling back to token-chain order for older outputs; it rejects missing requested interfaces. It does not assume the first pair or alphabetic chain order is the drug interface. Missing confidence stays missing.

The root top-ranked model is a copy of one sampled pose. Rows are labeled `top_ranked` versus `sample`; never count the copied pose as independent evidence. The official ranking score is for model selection within a job, not drug affinity ranking across jobs. Confidence, pocket agreement and model agreement must not be reported as experimentally validated binding. AF3 and Boltz may share training data, so their agreement is not independent experimental validation.

## Evaluate reference pose agreement

Fill the TSV header in `config/pose_comparisons.template.tsv`. Include `method=af3` or `boltz2`; the same evaluator handles either. Use one receptor-chain/primary-ligand interface per comparison. Preserve a prepared evaluation copy and an explicit chain mapping. In mmCIF, DockQ small-molecule mode uses `label_asym_id`, which can differ from author chain IDs. Each ligand needs its own chain.

The DockQ CLI adapter deliberately accepts only single-character mapped IDs. For multi-character IDs, prepare verified renamed evaluation copies with atom/residue mapping and checksums. For a ligand binding at a multichain interface, evaluate explicitly named interfaces separately and label that limitation; this adapter does not compute a combined multichain pocket RMSD. Do not average such results into an unexplained score.

Set `reference_kind=experimental` only for an experimentally resolved complex containing the same verified ligand. A homolog, different construct, alternate chemical state or different crystal conformation needs explicit scientific review; record it in the evidence manifest. A chemically different co-crystal ligand is not an exact-ligand RMSD reference. Where no valid reference exists, leave `reference_path` blank. For comparisons to another prediction, set `reference_kind=prediction_consistency`.

```bash
python scripts/evaluate_poses.py \
  --comparisons pose_comparisons.tsv \
  --out-dir outputs/pose_evaluation \
  --dockq /path/to/pose-env/bin/DockQ
```

Outputs include raw DockQ JSON, logs, coordinate-file hashes and `pose_comparisons.tsv`. The reported small-molecule metric is pocket-aligned, symmetry-aware ligand RMSD in Å; lower means closer to the reference. The script does not expose DockQ's internal aggregate as a small-molecule DockQ quality class. An RMSD around/below 2 Å is a common descriptive benchmark, not a binding probability or universal pass threshold; consider reference uncertainty, ligand flexibility and the intended mechanism.

Also inspect ligand geometry/chirality, relevant interactions, local clashes and pocket placement. AF3's global `has_clash` can miss a local ligand problem. The supplied scripts do not implement a complete geometry validator or automatically choose biologically valid reference structures; those are explicit lab-agent review steps. DockQ compares poses and cannot establish whether a molecule binds or inhibits/activates the target.

## Verification and limitations

Run `python -m unittest discover -s scripts -p 'test_pose_tools.py' -v`. Tests cover unreviewed identity rejection, invalid SMILES, duplicate chains, input/seed preservation, nonalphabetic interface indexing and missing confidence handling. Synthetic fixtures are not scientific prediction results. The handoff also includes the separately documented DockQ smoke-test results in `VERIFICATION.md`.

AF3 inference has **not** been executed here. The runner requires a real AF3 integration smoke test on the lab GPU. No scripts or test fixtures should be described as completed drug predictions.

Sources checked December 5, 2026:

- https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md
- https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md
- https://github.com/google-deepmind/alphafold3/blob/main/docs/installation.md
- https://github.com/wallnerlab/DockQ
