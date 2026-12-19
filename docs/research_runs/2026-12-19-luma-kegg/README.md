# Luminal A KEGG audit

**Purpose.** Display the biological context for a drug already ranked by D211. In the frozen early Luminal A ranking, palbociclib is #22 by gene-level reversal after the target-evidence gate. The atlas takes that rank as input and places the 6 h MCF7 RNA response alongside the tumor contrast on KEGG maps. Where available, a separate layer identifies measured phosphosites.

## What the checklist caught

Palbociclib was tested in MCF7 at 0.5 µM. The atlas compares 6 h drug RNA with the tumor-versus-GTEx expression contrast (559 Luminal A tumors and 79 breast references). Of 950 paired landmarks, 129 met the opposite-sign and magnitude screen (|tumor Z| ≥ 1.96, |drug MODZ| ≥ 1). In the cell-cycle display, 31 genes had opposite signs. Sixteen passed both magnitude filters.

| Pathway | Screened reversals / paired landmarks | Within-condition BH q (177 tests) | Atlas-wide BH q (5,841 tests) |
|---|---:|---:|---:|
| Cell cycle | 16/44 | 0.0070 | 0.0583 |
| DNA replication | 7/10 | 0.0070 | 0.0583 |
| Homologous recombination | 9/18 | 0.0118 | 0.1294 |

All three qualify under the condition-specific analysis. None passes the atlas-wide 0.05 cutoff. The three maps have 32 reversed-gene memberships across 25 distinct genes. MCM3 appears in all three. CDK1, CHEK1, LIG1, PCNA and RPA3 each appear twice. Six recurring genes explain some of the apparent agreement, while 19 genes occur on just one of the three maps.

CDK4 (tumor Z +9.63, drug MODZ −1.98) and RB1 (+9.25, −1.69) both pass the RNA screen. Neither has a measured palbociclib P100 site in this export. At 3 h, the assay has sites on 17 proteins. The same-dose companion RNA shares the underlying LPROT experiment. These readouts leave RB phosphorylation and functional pathway inhibition unresolved.

At 0.5 µM, palbociclib had **67.26% growth** in NCI (directly measured dose) and **97.02% viability** in PRISM (interpolated dose). Both values exceed the benchmark's respective ≤50% response cutoff. This illustrates why a reversal at 6 h cannot stand in for later growth or viability. The two assays measure different endpoints in the same cell line.

## Selection and independent outcome coverage

All eight atlas RNA conditions match the frozen benchmark by Broad ID, LumA cohort, window, hours, and dose, with matching D211 gene ranks. Five early and two late drugs are represented (six distinct chemicals across both windows). Vorinostat RNA at 24 and 48 h shares one late drug–dose outcome. Each denominator below counts a chemical once per window.

| Window | MCF7-matched ranked chemicals | Chemicals in atlas | NCI direct + interpolated | PRISM direct + interpolated |
|---|---:|---:|---:|---:|
| Early | 45 | 5 | 2 + 2 = 4 | 0 + 3 = 3 |
| Late | 59 | 2 | 1 + 0 = 1 | 1 + 1 = 2 |

Assay coverage describes which map annotations can be supported. A missing growth measurement or phosphosite leaves that annotation open. Drug eligibility and order come from D211.

## Current handoff

For the next drug–subtype map, trace the displayed D211 rank to its source row and verify one gene from tumor contrast through drug response to phosphosite coverage. Label sign-only matches, reversals that meet the effect filters, and independent experimental evidence separately. Report which genes recur when pathways overlap.

The [second run](../2026-12-19-luma-rna-coverage/coverage.json) counted dose-matched MCF7 growth and viability measurements. Its archived review proposed a KEGG ranking benchmark. That suggestion was outside the purpose of the visualization and is superseded by this handoff. Both audits used existing ranks.

## Reproduce the review

The [plan](plan.json) preceded this audit of existing outputs. The [results](audit.json) include checksums of all three inputs, gene IDs traced to symbols, pathway overlaps, and every included drug–dose response or reason for missingness. The [review](review.json) records the counterexample, limits and next decision. The code and plan were published at `6c168a7985bc0712d45b567c8720a3774b88ad26`. The original audit ran from exported source files, so the recorded Git HEAD is null.

Put the three named files in `data/kegg_audit/` and verify the checksums against `audit.json`. The HTML exports are the archived interactive reports. The benchmark archive is documented in the [MCF7 gate spec](../../validation/MCF7_Growth_Gate_Spec.md). To repeat, use a fresh run directory, copy the plan with a link to this review, and invoke the command in [started.json](started.json) with the new output path. The audit verifies the embedded BH corrections, traced hits and row joins. Its inputs are published analysis outputs, so it does not rebuild raw GEO, LINCS, KEGG or growth data.
