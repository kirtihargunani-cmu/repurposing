# Lab-agent research runs

Use the research checklist for each analysis you launch, including exploratory work, reruns, and reviews of saved outputs. Treat one invocation of an end-to-end pipeline or batch as one run. Its stages already have their own provenance in `scripts/runlog.sh`. Read the previous related review before choosing the next comparison.

1. **Before the run**, use `python scripts/research_run.py prepare RUN_DIR` with a fresh directory under `docs/research_runs/`. Fill in `plan.json`. State the decision, comparison and unit, versioned inputs, weakest assumption, cheapest way to challenge it, and what result would lead you to adopt, keep or defer. Link the previous run or explain why this is the first. For exploratory work, identify the observation that would merit a separate test. Reference an existing registered spec if it answers a field.
2. **Launch the command through** `python scripts/research_run.py run RUN_DIR -- COMMAND ARG ...` from the repository root. Keep the study's existing runner and compute settings. For a scheduled job, invoke this wrapper around the actual payload on the worker, or wrap an orchestrator that waits for the job's final state. A submission receipt alone cannot close an analysis.
3. **After the command exits**, fill in `review.json`, even on failure. Cite the result file and row, figure or section. Give the eligible and compared counts, exclusions, effect and uncertainty where estimable, one counterexample, the decision the evidence supports, and one next action. Distinguish missing measurements from negatives. Call out any changed rules, missing independent outcomes, or shared data between comparisons. On failure, begin the verdict with “Failed” and describe the diagnostic evidence.
4. **Before reporting completion**, run `python scripts/research_run.py close RUN_DIR` and link the closed review in the handoff. Closeout checks completeness and preserves the review's digest. The agent is responsible for reading the cited evidence and checking its scientific meaning. Commit the small run record with the study output or its durable reference.

Use a new entry linked to the old one for a retry or revised analysis. A `started.json` without an `execution.json` identifies a launch with no recorded exit. Inspect the scheduler or build log before retrying. An exit record without a `closed.json` means scientific review is still due. Keep the existing decision log for changes to production scoring.

## KEGG mechanism visualizations

Start with the drug, cohort, time window and gene-reversal rank exported by D211. Keep that rank attached to the displayed condition. Use KEGG to show where tumor RNA and drug-response RNA move in opposite directions, which genes recur across pathways and which phosphosites were measured. In the run review, check the cohort, cell model, dose, time, measured versus inferred status and the denominator behind each display. Treat any missing assay as a gap in the annotation. A growth or viability readout, if available, is separate experimental context.

The Luminal A coverage run proposed a pathway-to-drug scoring experiment. That proposal is superseded. The current task for KEGG runs is to verify the evidence on each map. D211 supplies the drug order.

[Worked Luminal A KEGG review](docs/research_runs/2026-12-19-luma-kegg/README.md)
