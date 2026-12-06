# Lab GPU handoff: repurposing validation

Start with `SPEC.md`: the frozen D211 source, all-drug ADMET scope, selected-target binding scope, provenance and acceptance criteria.

- `AF3_README.md`: executable local AlphaFold 3 preparation/run/collection and DockQ pose-evaluation scripts.
- `FREE_ENERGY_SPEC.md`: proposed OpenFE ABFE/RBFE stage after ADMET, binding and pose review.
- `RUNTIME_ESTIMATES.md`: planning ranges and the pilot measurements needed to refine them.
- `input_audit.json`: verified counts and source hashes.
- `VERIFICATION.md`: what was checked locally versus what still needs lab execution.
- `config/triage_policy.json`: all predictions retained, uncertainty flags, and explicitly unset downstream numerical thresholds.

**Requested execution:** ADMET-AI for all 278 ranked compound records (277 source full InChIKeys) across all available cohorts, with uncertainty and missing evidence flagged. Boltz-2 candidate pool: the top five per early/late window across all available cohorts (200 source rows, 79 compounds, 94 selected target units). Resolve structures and target units before execution. Do not silently replace parent compounds with active metabolites or model a target-family annotation as one protein complex.

**No drug model inference has been run in this handoff.** Scripts have local software checks documented separately. AF3 requires the lab's existing authorized installation, weights and databases. Free-energy calculations are specified but not implemented or executed here.

The primary pipeline table contains 55 units, but only 36 have ranked output in at least one window. Preserve unavailable units and conditions in the coverage report. Do not label 36-unit prediction coverage as full 55-unit coverage.

Suggested agent instruction:

> Implement and run the attached specification using the lab GPU. Verify the frozen inputs and exact chemical/target mappings first. Run ADMET-AI on all ranked drugs, retain uncertainty and missing evidence, evaluate the reviewed top-five target candidate pool with Boltz-2, and use the supplied AF3/pose scripts on the downstream selected subset. Record model versions/checkpoint hashes, failures and coverage. Define defensible downstream gates using endpoint/target validation; do not invent certainty percentages. Plan and pilot OpenFE on a small tractable shortlist with known-affinity controls and convergence diagnostics before scaling. Keep production D211 ranks unchanged. Return per-cohort HTML reports, machine-readable results, scripts/configuration, provenance and a clear completed/blocked summary.
