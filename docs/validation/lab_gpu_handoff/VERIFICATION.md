# Verification performed for this handoff

No ADMET-AI, Boltz-2, AlphaFold 3 or free-energy inference/calculation was performed on the repurposing drugs.

## Completed

- Exported inputs directly from frozen Git objects without changing the checkout. Verified ranking bytes against the production build manifest, rank eligibility/window invariants, annotation uniqueness, row join keys and expected scope counts. Stored SHA-256 hashes in `input_audit.json`.
- Compiled the exporter and all supplied Python scripts successfully.
- Ran seven unit tests successfully: unreviewed identity rejection, unchanged input/seed handling, invalid SMILES rejection, duplicate chain rejection, nonalphabetical interface indexing, missing interface rejection and missing-confidence preservation.
- Exercised `prepare_af3.py` with a clearly synthetic fixture and `collect_af3.py` with synthetic confidence arrays, including an intentionally reversed chain order. This checks I/O and interface indexing only; it is not an AF3 integration run.
- Installed and ran **DockQ 2.1.3** against its public hemoglobin/heme example structures using the supplied pose-evaluation adapter. The self-comparison ligand RMSD was **0.000000582 Å** (numerically zero). The 1HHO versus 2HHB HEM comparison (`AD:AE`) was **0.583311 Å**. A missing-reference request correctly produced `no_reference` without a numeric score. These are public software fixtures, not repurposing results.
- Recorded the pose-test environment in `pose-test-environment.txt`. The first DockQ install failed because the Python runtime requested an absent clang compiler; retrying with the available GCC built successfully. No package source was modified.

Fixture sources:

- https://github.com/wallnerlab/DockQ/blob/master/examples/1HHO_hem.cif
- https://github.com/wallnerlab/DockQ/blob/master/examples/2HHB_hem.cif

## Still required on the lab environment

- Resolve and verify actual drug structures, target sequences, target-family/complex semantics, constructs and cofactors.
- Check the installed AF3 release against the input adapter and runner flags. Run an official AF3 smoke test and then a reviewed real-pair pilot on the lab GPU.
- Run ADMET-AI and Boltz-2 with recorded checkpoints/settings, evaluate coverage and preserve uncertainty/missing evidence.
- Perform chemical/structural validation beyond confidence extraction; choose and verify experimental reference complexes where available.
- Validate downstream triage thresholds and pilot free-energy sampling before scaling. The free-energy branch is a specification, not an executable implementation in this package.
