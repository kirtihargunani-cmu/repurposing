# Acquisition policies — pinned before either arm runs

Both arms draw from the same frozen snapshot (`outputs/cache_manifest.json`),
use the same tools, and are scored by the same frozen fold models. Budgets are
identical and are enforced by the same counter in `acquire.py`.

## Budget (pilot §3, "Budget and isolation")

| Resource | Ceiling per arm |
|---|---|
| New structural jobs | 24 |
| Structured evidence requests | 48 |
| GPU-hour ceiling | 4.0 GPU-h (24 × 600 s, set from measured timings) |
| Wall-clock ceiling per job | 7200 s |

Measured from the 47 cached clean runs: median 293 s, mean 372 s, max 1108 s,
median peak 20.4 GiB VRAM. The per-arm GPU ceiling is set at 24 × 600 s = 4.0
GPU-hours, comfortably above the median and above the observed max. Both arms
stop at the first binding ceiling. Failed calls, retries and wall time are
counted against the arm that requested them. A job both arms independently
select is charged to each at its measured cost; the artifact is physically
reused only after that arm has requested it. Separate event logs and caches.

DiffDock is not installed locally and no NGC credential exists, so the DiffDock
interface is unavailable **to both arms equally**; this is recorded rather than
worked around.

## Fixed policy — a reconstruction

No executable implementation of the fixed workflow exists in the repository or
on any branch; only `docs/validation/Cohort_Drug_Rescoring_Design.md` and its
lab prompt. The comparator is therefore a **reconstruction** of that design,
labelled as such in every output.

The queue is committed, with its seed, before either arm runs:

1. Verify identities and retrieve the structured records already present
   (entity-level ADMET/PK from the frozen table). No new call is needed.
2. Order the acquirable structural jobs deterministically:
   - round-robin over cohort/windows, so no cohort is starved;
   - within a cohort/window, alternate candidate groups in fixed order:
     (a) candidates adjacent to the original 10/11 rank boundary,
     (b) other original top-ten candidates,
     (c) remaining ranks in seeded shuffled order (seed 20261208);
   - for short lists, use whichever groups exist.
3. Deduplicate jobs by `job_id`, run in order, check pose validity after each
   result, and continue until a ceiling binds or the queue empties.

The schedule is written to `outputs/fixed_schedule.tsv` before execution. The
fixed arm never consults a result when choosing its next action.

## Adaptive policy — BioNeMo-skill-guided

Pinned toolkit `NVIDIA-BioNeMo/bionemo-agent-toolkit` @
`f53daaafc9e6292a15a1c521f46f9bf76dc082ca` (2026-12-04), skill
`nim-skills/boltz2-nim`, executed through `bionemo_boltz2_adapter.py` against
local Boltz-2 because no `NGC_API_KEY` exists for either NIM transport.

**Adaptation granularity — disclosed.** The agent does not re-plan after every
single job. It runs in **4 rounds of 6 jobs**: it sees all evidence returned by
previous rounds, then commits the next 6. This is batched adaptivity, chosen so
the arm completes in bounded wall-clock; it is weaker than per-job adaptation
and is reported as such. Round boundaries are logged.

What the agent sees each round: cohort, window, original rank, gene reversal,
target evidence, permitted property evidence, the results of its own earlier
jobs, and remaining budget. What it never sees: GDSC2 measurement availability,
any response value, indications, cell viability, clinical outcomes.

Permitted actions: request a missing structured PK/biochemical record, resolve
a construct, run a compatible structural job, re-check an uncertain pose, or
stop early. Every step logs the named gap, the candidate/construct, the action,
the expected effect on a top-ten decision, the cost, and the resulting evidence.

**Attribution limit.** Because the NIM endpoints are unreachable, a positive
result supports "BioNeMo-skill-guided selection driving local Boltz-2 beat a
fixed schedule", not "NVIDIA-hosted BioNeMo microservices improved recovery".
The decision policy is driven by the pinned skill's own guidance documents
(`references/science.md` strengths/limitations/handoffs and
`references/validation.md` confidence and chemistry checks), which are the
instructions of record and are hashed into the run manifest.

## Scoring, identical for both

One frozen fold model per outer leave-one-parent-out fold, fitted on GDSC1 only
from an arm-neutral feature snapshot. Both arms' evidence tables pass through
the same `shared_ranker.score`. A verification step asserts that an identical
evidence table yields bit-identical scores and ranks through both paths.
