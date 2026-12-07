# Boltz-2 comparison of the top and bottom drugs per cohort and time window

## Prompt for the lab agent

Run this comparison through collection, verification and a results commit. Start from the latest `codex/boltz-top-bottom-10` branch in `kirtihargunani-cmu/repurposing`. Verify the frozen validation input commit `6cdc8a48c9f9d5a7cdd59278ae03898852fffd76` is an ancestor. Reuse the existing lab data at `/home/kirti/projects/repurposing-validation/validation_run` if available. Preserve other worktrees and lab members’ GPU allocations.

1. Reproduce the selection and reconcile reusable jobs on disk. Report how many are already scored, ready, require target review, or lack structures/sequences. The lab report mentions a separate 47-job clean set. Several entries may be outside these tails or may use different constructs. Verify each before counting it. For any extra set, check version, checkpoint, construct, MSA, templates and inference settings against the pilot. Do not infer equivalence from a drug or job name.
2. Complete the new target-unit reviews for both tails. Obtain the verified ligand and reviewed human sequence. Check the actual drug mechanism, necessary subunits, variant, metabolite, covalent chemistry, membrane state, cofactors and accessions. Accept an existing matching construct when appropriate. Record alternative-target families as separate jobs and physical complexes with their actual subunits. Reference the source and note omitted cofactors. Mark unsupported mechanisms explicitly. Per-window original rank and drug–target annotations are already supplied.
3. Stage only outstanding inputs, then run the original pilot-quality Boltz-2 settings using the lab scheduler or an allocated idle GPU. Set the actual device flag. Use fresh attempt names, keep stdout and stderr, and respect available scratch/disk capacity and other jobs. Record exact environment, checkpoint hashes, input hashes, settings, MSA/template provenance, attempt, runtime and observed peak memory. Estimate runtime and storage from the first representative completions, including large complexes. Persist and resume the run. Skip the previously reproduced full-length nicardipine–CACNA1C memory failure on equivalent hardware. If a larger allocated device can support it, use the exact original YAML in an isolated attempt. Record any different construct as a separate scientific test.
4. Collect the three requested outputs for every successful pair: predicted IC50 in µM, binary binder score, and ligand ipTM for the pose with highest overall confidence plus the range across samples. Keep affinity at job level and retain all pose-level confidence files. Verify structure IDs, input identity, score units and the expected three structures against the raw output. Carry failed, unsupported and unavailable results into both arm denominators with specific reasons.
5. Push compact manifests, result tables, raw JSONs/checksums, a failure ledger, and a short report on the run branch. Keep large CIF/NPZ files on the lab filesystem with paths and hashes. Return a commit link, coverage and a per-cohort/window results table, including partially covered windows. State where evidence supports or cannot resolve a top-versus-bottom difference. The bottom group contains biologically eligible low-reversal candidates and can contain strong binders.

## Selection and denominators

Use D211 `gene_rank` within each `unit × window`. With 20 or more ranked drugs, select ten from each end. With 1–19 ranked drugs, select five from each end or all available if there are fewer than five. Reverse competition rank computed on the original ranks gives the bottom restriction, preserving ties at the cutoff. When fewer than ten drugs are available, some drugs belong to both arms. Retain them as `both` and count them once in the selected union. The dataset has no ties or duplicate exact chemical identities within the same unit/window. Unranked rows and the separate chemotherapy ranking have their own denominators.

| Frozen coverage | Count |
|---|---:|
| Cohort/subgroup units with ranked drugs / total in coverage manifest | 36 / 55 |
| Ranked cohort/windows / total early and late slots | 53 / 110 |
| Ranked windows with two complete, disjoint groups of ten | 27 (12 early, 15 late) |
| Ranked windows using five per tail | 26 (2 full disjoint 5-vs-5, 24 with fewer than 10 drugs) |
| Drug rows in top / bottom including overlap | 335 / 335 |
| Top only / bottom only / both | 283 / 283 / 52 |
| Unique selected rows / LINCS perturbagens / chemical entities | 618 / 191 / 190 |
| Source perturbagen × target-set units | 241 |
| Reviewed and modelable / mechanism blocked / additional review | 92 / 5 / 144 |
| Reviewed distinct Boltz inputs before lab inventory | 152 (4 scored, 1 memory-blocked, 147 pending) |

One molecule can reverse a signature in one cohort and reinforce another, while its predicted binding to the same construct stays fixed. Each distinct model input gets one result, linked back to every applicable row. No measurements from one cohort are needed to predict the pose in another. An unranked window has zero eligible output for this comparison.

## Running and collecting

Commands are relative to the repository root. Use the lab Boltz environment for inference. Python plus pandas suffices for preparation and collection of existing results. A worktree containing your own generated results and a separate checkout containing raw historic results can both be used.

```bash
python validation_run/rank_extremes/prepare.py --help
python validation_run/rank_extremes/prepare.py
```

The output directory is `validation_run/outputs/rank_extremes/`. Start a working copy of `new_reviews.tsv` in a separate location. For each new unit, fill `decision` with `model` or `unsupported`, add the rationale and source, and for modeled entries fill `chain_sets`. Example: `CDK4+CCND1` means one multichain construct; `JAK1;JAK2` means two separate target candidates. The suggested chain sets are starting points only. Leave unresolved cases clearly labeled when reporting coverage. The built-in YAML writer handles full-length reviewed protein chains plus the identified parent ligand. Keep separately specified chemical states, alternate constructs or essential cofactors outside this default input format and label their status.

First inspect the local clean run and complete other historical runs. Supply comparable sets explicitly. This example assumes the reported clean run exists on the lab host. Omit that option if the log is absent and inspect the actual local run inventory.

```bash
python validation_run/rank_extremes/prepare.py \
  --lab-run /home/kirti/projects/repurposing-validation/validation_run --reuse-set clean
```

After reviewing the new units, use the following command, substituting the actual review path. `--resolve-sequences` reuses the project's human UniProt resolver. Reuse the emitted `resolved_sequences.tsv` with `--sequence-map` on subsequent collection to avoid repeated lookups. Document inaccessible sequences. Check that `jobs.tsv` has the expected queue before launch.

```bash
python validation_run/rank_extremes/prepare.py \
  --lab-run /home/kirti/projects/repurposing-validation/validation_run --reuse-set clean \
  --reviews /path/to/completed_reviews.tsv --resolve-sequences --stage rank_tails_a1
python validation_run/scripts/s6_run_boltz.py --set rank_tails_a1 --device "$ALLOCATED_GPU_INDEX"
```

Set `ALLOCATED_GPU_INDEX` according to the lab allocation and check that the runner uses the intended physical GPU under that scheduler. The existing runner passes `--override`. Only launch a fresh set in a fresh output directory. For interrupted runs, collect verified completions first and assign a new attempt name to any remaining queue. For failed inputs, inspect logs and scheduler accounting before retrying. The collector labels recognized failures or incomplete artifacts and omits them from the next default queue. After diagnosing an individual failure, use an explicit `--retry-job JOB_ID` to stage it again. Keep a disposition for repeated/final failures. If sharding, partition unique YAMLs into disjoint named input sets, give each worker its own output/log, and record set membership. Never run two workers on the same set. Preserve the original job/pose artifacts.

Collect all attempts by passing the same review/sequence inputs used to build the queue. `--reuse-log` accepts additional run logs in other checkouts or named shards. The collector reads the corresponding original YAML and raw files. It requires the original settings, three nonempty CIFs and valid affinity/confidence values. Check the CIF contents and checksum the raw outputs; investigate any job omitted during collection. It uses a byte-identical input hash, so differently serialized but scientifically equivalent inputs require explicit inspection before reuse. The first compatible source wins; the archived pilot has precedence for its four recovered jobs.

```bash
python validation_run/rank_extremes/prepare.py \
  --lab-run /home/kirti/projects/repurposing-validation/validation_run --reuse-set clean \
  --reuse-log "$PWD/validation_run/outputs/boltz_runs_rank_tails_a1.jsonl" \
  --reviews /path/to/completed_reviews.tsv \
  --sequence-map validation_run/outputs/rank_extremes/resolved_sequences.tsv
```

Omit `--sequence-map` when no additional sequences were needed. Preserve completed review/sequence inputs alongside the final tables. For additional validated sets, repeat `--reuse-set` or `--reuse-log`. The portable tables contain the four recovered pilot jobs; the clean set is available only on the lab system.

## Reading the outputs

| File under `validation_run/outputs/rank_extremes/` | Use |
|---|---|
| `selected_rows.tsv` | Original rank, reverse rank, reversal, molecule, target unit, arm, construct coverage and completed-unit scores for each of 618 rows. |
| `cohort_coverage.tsv` | All 110 slots, numbers selected, overlap and completed-row denominators per arm. Primary median differences populate when both disjoint arms contain their full five or ten scored rows. |
| `new_reviews.tsv` | Additional target units to review, with previously seen target-set templates where available. |
| `construct_links.tsv` | Many-to-many link from a ranked target unit to actual modeled inputs, with caveats. |
| `jobs.tsv` | One row per unique model input, with readiness, canonical job ID, results and source attempt. |

For complete multi-construct target units, the default summary takes the median log10(IC50), median binder score and median ligand ipTM over all candidate constructs, then computes the median within each rank arm. These are descriptive summaries. Inspect individual subunits/families and repeat the comparison on single-construct units. Lower top-minus-bottom log10(IC50) means stronger predicted potency in the top arm; a higher binder or ligand ipTM difference favors higher scores in that arm. Label incomplete-case analyses separately and show missingness by arm, class and target. Do not count overlapping drugs twice in an independent contrast. Report class- and target-matched comparisons when supported. Repeated drugs, shared constructs and nested cohorts limit pooled inference. Concentration estimates across unrelated targets are exploratory. Compare measured affinities and experimental poses separately when matched records exist.
