# Boltz-2 pilot: recovered results and the nicardipine–CACNA1C failure

Five drug–target pairs, one Boltz-2 job each. Four completed and are recovered here; the
nicardipine–CACNA1C job failed and is diagnosed below. All numbers are **model predictions**,
not measurements.

These five targets were chosen to span a range of system sizes and complex types. They are
**not a selectivity panel**: each drug was run against one target, so nothing here says
anything about a drug's preference for one target over another.

Package: `boltz` **2.2.1** (`/home/kirti/miniforge3/envs/boltz2`). GPU: NVIDIA RTX 6000 Ada
Generation, 49,140 MiB.

## Tables

| File | Contents |
| --- | --- |
| `validation_run/outputs/boltz_pilot_affinity.tsv` | one row per pilot job (5), including the failed one |
| `validation_run/outputs/boltz_pilot_pose_confidence.tsv` | one row per recovered structure (12) |
| `validation_run/outputs/boltz_pilot_artifact_checksums.tsv` | sha256 + lab path of every `.cif`/`.npz` left on the machine |
| `validation_run/outputs/boltz_pilot_src_json/<job_id>/` | the compact source affinity/confidence JSONs the tables were read from |
| `validation_run/outputs/s8_extract.json` | extraction summary, attempt history, and the gap list |

Regenerate with:

```bash
cd validation_run && python scripts/s8_extract_boltz_pilot.py
```

### Units

Verified against the installed release's own `METADATA` (boltz 2.2.1), which states
`affinity_pred_value` is `log10(IC50)` from an `IC50` in `μM`. So
`predicted_IC50_uM = 10 ** affinity_pred_value`. The extraction script asserts the installed
version and refuses to run if that wording is gone, so the conversion cannot be applied
silently to a release that changed convention.

`affinity_pred_value` and `affinity_probability_binary` come from differently supervised heads:
the binary probability is the binder/decoy discriminator, the pred_value is the affinity
estimate. They are not redundant and can disagree (digoxin below is the clear case). The
ensemble members (`*_value1/2`, `*_probability_binary1/2`) are retained in the table.

## Summary

Affinity is job level; the pose columns describe the highest-`confidence_score` sample.

| Drug | Target | Status | IC50 (µM) | P(binder) | Poses | Top pose | ligand ipTM (top) | ligand ipTM range |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| dabrafenib | BRAF | ok | 0.0048 | 0.916 | 3/3 | model_0 | 0.981 | 0.976–0.983 |
| digoxin | ATP1A1+ATP1B1 | ok | 0.0312 | 0.406 | 3/3 | model_0 | 0.838 | 0.787–0.838 |
| palbociclib | CDK4+CCND1 | ok | 0.614 | 0.627 | 3/3 | model_0 | 0.985 | 0.985–0.988 |
| acyclovir | PNP | ok | 24.45 | 0.762 | 3/3 | model_0 | 0.988 | 0.983–0.988 |
| nicardipine | CACNA1C | **failed** | — | — | **0/3** | — | — | — |

Expected 3 diffusion samples per job (`--diffusion_samples 3`). Recovered 3/3 for each of the
four completed jobs and 0/3 for nicardipine. All samples are retained, not just the top one.

### Chain indices and the asymmetric ipTM matrix

`pair_chains_iptm` is **not symmetric**, and the two directions differ a lot. For digoxin
model_0, `[2][0] = 0.838` but `[0][2] = 0.427`. The reported `ligand_iptm` matches the ligand
**row**, i.e. `pair_chains_iptm[ligand_idx][protein_idx]`, so the table reports that direction
as `lig_to_<GENE>_iptm` and keeps the transpose beside it as `<GENE>_to_lig_iptm` rather than
averaging them. Chain index → chain name is read from each job's
`processed/records/<job_id>.json`, and the ligand index from that record's `affinity.chain_id`,
never assumed from YAML order. The mapping is carried in the table's `chain_index_map` and
`ligand_chain_index` columns.

For the two multi-protein complexes the ligand-to-each-protein values are:

| Job | lig→protein A | lig→protein B |
| --- | --- | --- |
| digoxin model_0 | ATP1A1 0.838 | ATP1B1 0.799 |
| palbociclib model_0 | CDK4 0.985 | CCND1 0.958 |

`protein_iptm` is `0.0` for the two single-protein jobs. That is a real value emitted by Boltz
(there is no protein–protein interface to score), not a missing value filled with zero. Genuinely
missing values are written `NA` throughout.

## Attempt history

The pilot set was launched three times. Artifacts exist only from the third.

| Attempt | Log | Outcome |
| --- | --- | --- |
| `pilot_a1_gpu0` | `boltz_runs_pilot.failed_gpu0.jsonl` | all 5 failed, CUDA OOM at ~1.9 GiB peak — GPU 0 was another tenant's and nearly full. No artifacts. |
| `pilot_a2_nokernel` | `boltz_runs_pilot.failed_nokernel.jsonl` | 3 jobs failed, `ModuleNotFoundError: cuequivariance_torch`. No artifacts. |
| `pilot_a3` | `boltz_runs_pilot.jsonl` | 4 ok, nicardipine failed. **Supplied every recovered result here.** |
| `pilot_retry1` | `boltz_runs_pilot_retry1.jsonl` | nicardipine only, this work. Failed identically. |

The three attempts are visible on disk as `lightning_logs/version_0,1,2` in each job directory;
only `version_2` has a populated `hparams.yaml`.

Separately, digoxin `a3be42d274e51241` was also run as part of the later 47-job `clean` set
(`outputs/boltz/clean/a3be42d274e51241`, peak 41,504 MiB vs 41,623 MiB in the pilot). That is an
independent repeat of the same pair in a different job set, kept in its own directory. The tables
here report the **pilot** attempt only, named in the `attempt` column.

## Nicardipine–CACNA1C: diagnosis

**Confirmed cause: the structure stage ran out of GPU memory, Boltz swallowed the error, and the
affinity stage then died on the file the structure stage never wrote.**

The logged exception — `FileNotFoundError: ... pre_affinity_0122ddfa3cc1b68a.npz` — is the last
link in that chain, not the fault. The chain, traced in the installed source:

1. `boltz/model/models/boltz2.py:1123` catches `RuntimeError` in the structure `predict_step`,
   and when the message contains `out of memory` it prints
   `| WARNING: ran out of memory, skipping batch`, empties the cache and returns
   `{"exception": True}` (line 1128).
2. `boltz/data/write/writer.py:60` sees `prediction["exception"]`, increments a counter and
   **returns without writing anything** — no `.cif`, no `confidence_*.json`, and in particular no
   `pre_affinity_<id>.npz` (written at line 179). The structure stage then exits 0.
3. The affinity stage's dataloader (`boltz/data/module/inferencev2.py:63`) opens that missing
   `.npz` and raises the `FileNotFoundError` that was recorded.

Line 1128 is the **only** site in `boltz2.py` that sets `exception: True`, so an empty
predictions directory followed by a missing `pre_affinity` npz has no other origin in this
release.

Corroborating evidence:

- **The retry reproduced it with the warning in the log.** `logs/boltz_nicardipine_retry1.log`
  contains the literal `| WARNING: ran out of memory, skipping batch` followed by
  `Number of failed examples: 1`. The original run's full stdout was not kept — `s6_run_boltz.py`
  records only a 25-line tail, which held the traceback and had already scrolled past this line.
  That is why the original evidence stopped at the symptom.
- **Memory.** Original attempt peaked at 48,282 MiB of 49,140; the retry, on a GPU with no other
  process on it, peaked at 47,069 MiB. Both are at the card's ceiling.
- **Size.** CACNA1C here is the full-length 2,221-residue construct. The largest job that has ever
  succeeded in this project is 1,333 residues at ~41.5 GiB. Pair-representation memory grows
  faster than linearly in residue count, so a 1.67× larger system does not fit in the ~7 GiB of
  headroom that remained.
- **Not disk.** The root filesystem is at 99% (25 GiB free), but a failed write would raise
  `OSError` from `np.savez_compressed`, which is *not* caught by the `RuntimeError` handler and
  would have propagated as a disk error. It did not. The `pre_affinity` files are 61–272 KiB.
- **Not the MSA or the processed inputs.** Both exist and are intact for this job
  (`processed/structures/0122ddfa3cc1b68a.npz`, `processed/msa/`, `processed/records/`), and the
  retry re-read them without complaint.

### What was tried on retry

No valid intermediate exists to resume from: the predictions directory is empty, so there is no
partial structure and no `pre_affinity` npz, and Boltz 2.2.1 offers no supported path into the
affinity stage without one. The processed inputs and MSA *were* reused, which is all the resume
that is available.

The retry therefore re-ran the original YAML (md5 `6e87e252bd37a2c7f2343b31fb5c6081`, byte
identical to the pilot's) in a fresh attempt directory, preserving the original attempt untouched.
Unchanged: the full-length 2,221-residue construct, the ligand SMILES, checkpoints, MSA handling,
and every quality setting imported directly from `s6_run_boltz.py` rather than retyped. Changed,
deliberately: an isolated input directory and output set (the runner passes `--override`), an
idle GPU instead of a shared one, and full stdout/stderr capture.

```bash
# effective command (recorded at the head of logs/boltz_nicardipine_retry1.log)
CUDA_VISIBLE_DEVICES=1 /home/kirti/miniforge3/envs/boltz2/bin/boltz predict \
  validation_run/inputs/boltz/pilot_retry1/0122ddfa3cc1b68a.yaml \
  --out_dir validation_run/outputs/boltz/pilot_retry1/0122ddfa3cc1b68a \
  --cache /home/kirti/.boltz --accelerator gpu --devices 1 --model boltz2 \
  --recycling_steps 3 --sampling_steps 200 --diffusion_samples 3 --max_parallel_samples 1 \
  --sampling_steps_affinity 200 --diffusion_samples_affinity 5 \
  --use_msa_server --use_potentials --override
```

Result: failed after 134.3 s (original: 133.8 s), peak 47,069 MiB, return code 1, predictions
directory empty. Per the runner's standing policy, quality settings were **not** reduced to force
it through — the limit is recorded rather than hidden behind a quietly cheaper run.

### Unresolved

- **No affinity and no pose for nicardipine–CACNA1C.** The full-length job does not fit on a
  49 GiB card at the pilot's settings. Nothing partial was salvageable. Getting it would need a
  larger card, or a change the pilot's settings forbid: fewer diffusion samples, or a construct
  trimmed to the transmembrane/dihydropyridine-site domains instead of all 2,221 residues. A
  trimmed construct would no longer be the same job and should be recorded as a new one.
- **The runner's OOM flag still misses this case.** The record says `"oom": false` because the
  original code only scanned the last 25 lines for an OOM string. The current working-tree version
  of `s6_run_boltz.py` adds a `peak_vram >= 47500` heuristic — but the retry peaked at 47,069,
  *below* that threshold, so it would have been missed again. The reliable tell is the swallowed
  warning in stdout plus an empty predictions directory, not the peak. `s6_run_boltz.py` is
  unchanged by this work; that fix belongs with whoever owns the pending edit.
- **Device is not recorded** in the run log, so which GPU each pilot job used has to be inferred
  from peak-memory readings. Worth adding.
- **Peak VRAM is whole-card**, read from `nvidia-smi` for the device, so it includes any other
  tenant's usage rather than the job's alone.
