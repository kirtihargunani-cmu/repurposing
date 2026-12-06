# Free-energy calculations for a prioritized subset

## Recommended method

Use **OpenFE with its OpenMM-based AbsoluteBindingProtocol** for chemically diverse repurposing hits, and OpenFE's relative binding free-energy protocol for suitable related ligands binding the same target/site. OpenFE documents both methods. Absolute binding free energy (ABFE) estimates a ligand's standard binding free energy; relative binding free energy (RBFE) estimates the difference between two ligands. Neither is an experimental binding measurement.

Other available implementations include BAT.py (ABFE/RBFE with OpenMM or AMBER) and AToM-OpenMM (alchemical transfer methods). OpenMM is the simulation engine, not a complete automatically validated affinity workflow. MM/GBSA and MM/PBSA can provide inexpensive exploratory rescoring, but should not be presented as equivalent to converged alchemical free-energy calculations. FELIS is another published ABFE toolkit, but its current repository describes noncommercial source-available terms; do not assume unrestricted open-source licensing from an older abstract.

Use OpenFE as the primary workflow for reproducibility and documented setup/analysis. Verify and pin the installed release and protocol; do not write speculative commands against an uninstalled API. This handoff specifies the experiment, not an already implemented or executed OpenFE batch.

## Selection funnel

1. **ADMET for all 278 ranked compound records / 277 source InChIKeys.** Resolve identity, compute supported endpoints, join to every ranked cohort/window and retain uncertainty and measured evidence. No upstream ADMET coverage restriction.
2. **ADMET/exposure review.** Apply route-, endpoint- and intended-dose-specific criteria to prioritize downstream computation. Use `pass`, `fail`, `review` and `unknown`. An uncalibrated toxicity score is not a patient-risk probability. A drug's known clinical liabilities may still be compatible with a particular oncology use, so a blanket “zero toxicity” filter is inappropriate.
3. **Boltz-2 binding assessment.** Current agreed candidate pool is the top five per available cohort/window: 200 source rows, 79 compounds, 94 selected target units. Assess chemical entity, target mechanism, predicted binding likelihood, affinity score, applicability and known binding evidence. This is model-based support, not confirmation of binding.
4. **Pose assessment.** Use the supplied AF3 scripts on reviewed downstream candidates; compare with Boltz-2 and, where available, experimental complexes. Prefer a suitable experimental pose when justified. Inspect stereochemistry, local geometry, pocket contacts, protonation and cofactors. Agreement between AF3/Boltz predictions is consistency, not independent proof.
5. **Physics-based shortlist.** Start with approximately 5–10 tractable drug–target pairs, plus matched known-affinity controls, before scaling. Select diverse useful cases with favorable evidence and adequately specified physical systems. Keep supplemental controls independent of the top-five filter. If model rankings conflict with credible experimental binding, retain the discrepancy rather than deleting the control.
6. **ABFE/RBFE and convergence review.** Only interpret successful, adequately sampled calculations. Retain failures, unresolved alternative states and uncertainty as outcomes.

The user has not specified numerical ADMET or binding thresholds. Therefore `config/triage_policy.json` deliberately has no numerical gates. The lab agent should define validated endpoint/target-specific thresholds after reviewing applicability and known controls, document them before inspecting final free-energy rankings, and report sensitivity to reasonable alternatives. Do not silently impose Boltz probability >0.8, ipTM >0.8, or ADMET percentile cutoffs and call the survivors “95% certain.”

If broader binding coverage is later desired for all ADMET-favorable ranked compounds, treat that as an expansion beyond the presently selected top-five Boltz batch and report new counts and GPU budget. Do not conflate all-drug ADMET coverage with all-drug binding coverage.

## Physical-system preparation

- Use the exact verified ligand, stereoisomer, protonation/tautomer state, target sequence/construct and intended binding site. Preserve atom mapping, formal charge and chemical bond orders in SDF/OpenFF-compatible representations.
- Prepare protein protonation, missing residues/side chains, disulfides, termini, retained waters, cofactors, metals, ions, oligomeric assembly and membrane where required. Record pH, temperature, ionic strength and all assumptions.
- Parameterize using supported protein, water, ion and small-molecule force fields; record versions, partial-charge procedure and charge files. Parameterization success alone does not establish force-field accuracy.
- Review charged-ligand electrostatics and finite-size/charge corrections according to the pinned protocol. Use supported validated settings, not an uncorrected neutral-system recipe applied to charged drugs.
- Covalent inhibitors, metal coordination, DNA cleavage complexes, prodrugs with active metabolites, and membrane proteins may require specialized preparation or methods. Exclude them from the initial generic pilot with explicit reasons rather than forcing a standard soluble-protein workflow.
- Alternative plausible starting poses, protein conformations and chemical states need separate sampling or a documented population treatment. A short restrained simulation will not reliably discover a different binding mode.

## Calculations and quality criteria

**ABFE:** include ligand decoupling in complex and solvent, a valid restraint scheme, standard-state corrections, and the complete thermodynamic cycle. Document restraint anchors and stability; verify the default automatic selection rather than accepting pathological geometries. Persist every phase, alchemical state and replicate.

**RBFE:** restrict edges to transformations with defensible atom maps and common binding context; inspect maps and alignments. Build a connected target-specific network with appropriate cycles and known-affinity anchors if absolute interpretation is intended. Large scaffold/binding-mode/protein-state changes require special review, even if the mapper technically accepts them.

Start with at least three independent repeats per pilot calculation, using independently initialized trajectories. Choose simulation length from pilot convergence behavior and the pinned validated protocol, not a universal arbitrary trajectory duration. Preserve effective sample sizes, equilibration analysis, neighboring-state overlap, replica mixing where applicable, block/time stability, per-repeat agreement, and RBFE cycle closure where available. Internal estimator uncertainty does not include all systematic force-field or starting-state errors.

Benchmark against suitable experimental Kd/Ki measurements, with temperature, construct, mutation and assay context retained. Do not automatically equate IC50 with Kd. In particular, Boltz-2's predicted log10(IC50 in micromolar) is not a direct thermodynamic ΔG label. Compare target-specific rankings and controls with uncertainty; avoid a universal affinity ranking across unrelated targets.

Compute the GPU-hour budget from measured pilot throughput × states × repeats × independent systems. CPU preparation and disk/trajectory storage are also material. Do not promise a fixed wall-clock time without measuring on the lab hardware.

## Output and interpretation

Write `free_energy_results.tsv` with pair/entity/target IDs, starting-pose provenance, method, protocol/force fields, physical state, temperature, ΔG or ΔΔG in kcal/mol, statistical uncertainty definition, per-repeat results, convergence status, omitted-system limitations, measured comparator and sources. Provide diagnostic plots and a decision summary that preserves unknown/failed outcomes.

For ABFE under a consistent standard state:

\[\Delta G^\circ_{bind}=RT\ln(K_d/C^\circ),\qquad C^\circ=1\,\mathrm{M}.\]

More negative values imply tighter predicted binding. At approximately 298 K, 1 µM corresponds to roughly −8.2 kcal/mol and 10 nM to −10.9 kcal/mol. These conversions do not make predicted affinities measured values; errors of order 1 kcal/mol already imply several-fold uncertainty in Kd. Report converted values only with the underlying uncertainty and model assumptions.

A favorable result supports the plausibility of binding in the simulated system. It does not establish cell entry, effective tumor exposure, target modulation direction, disease-signature reversal or therapeutic efficacy. Those remain separate evidence columns in the validation report.

## Primary references

- OpenFE ABFE protocol: https://docs.openfe.org/en/stable/guide/protocols/absolutebinding.html
- OpenFE ABFE tutorial: https://docs.openfe.org/en/stable/tutorials/abfe_tutorial.html
- OpenFE RBFE tutorial: https://docs.openfe.org/en/stable/tutorials/rbfe_python_tutorial.html
- OpenFE input preparation: https://docs.openfe.org/en/latest/guide/setup/input_preparation.html
- OpenFE code: https://github.com/OpenFreeEnergy/openfe
- BAT.py: https://github.com/GHeinzelmann/BAT.py
- AToM-OpenMM: https://www.compmolbiophysbc.org/software
- FELIS license/source: https://github.com/ByteDance-Seed/felis
