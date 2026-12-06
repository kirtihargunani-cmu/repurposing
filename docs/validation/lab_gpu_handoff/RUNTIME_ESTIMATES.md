# Planning estimates for lab execution

Estimated December 6, 2026. These are unmeasured planning ranges, not benchmarks of this batch. Assume one dedicated A100-class GPU, an installed model/database stack and mostly manageable protein constructs. Queue delays, unresolved chemistry, large complexes and convergence extensions can exceed these ranges.

| Stage | Scope | Planning estimate |
|---|---|---|
| Chemical and target preparation | 278 compound records; 94 selected target units | 1–3 days, depending on review exceptions |
| ADMET-AI inference | All resolved ranked compounds | Minutes to an hour after preparation |
| Boltz-2 structure and affinity | Reviewed jobs derived from the 94 selected target units | 1–5 GPU-days |
| AlphaFold 3 | Illustrative shortlist of 10–30 complexes, 15 sampled poses per complex | Half a day to 3 days, including searches and compilation |
| Pose comparisons and reporting | Completed predictions | Several hours |
| OpenFE ABFE | 5–10 shortlisted pairs, independent repeats, plus controls | Approximately 4–12+ weeks on one GPU |

An initial ADMET/binding/pose report may be feasible in roughly 3–7 days with overlapping preparation and execution. This is not the sum of every upper bound; a sequential run or difficult systems can take longer. The AF3 subset size is illustrative and has not been selected.

OpenFE's documented ABFE defaults use 3 repeats, 30 complex windows and 14 solvent windows, with 10 ns production per window: 3 × (30 + 14) × 10 = 1,320 ns per pair. Equilibration, setup and convergence extensions add to that total. Complex and solvent phases have different throughput. Simulation length alone does not determine elapsed time.

Before scheduling the full batch, benchmark three representative Boltz/AF3 systems and one ABFE system on the actual lab hardware. Record GPU model/VRAM, CPU/RAM, database I/O, system size, settings, peak memory and observed throughput. Recalculate the budget with the reviewed job count. Parallel GPUs can reduce elapsed time across independent jobs; preparation and analysis do not scale proportionally.

References:

- https://github.com/google-deepmind/alphafold3/blob/main/docs/performance.md
- https://docs.openfe.org/en/stable/tutorials/abfe_tutorial.html
