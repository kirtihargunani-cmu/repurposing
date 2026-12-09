# Did BioNeMo-guided acquisition improve the top ten?

**Study branch** `study/bionemo-top10-gdsc`, cut from spec commit `8154e25`. Outcome: GDSC2 cohort-selective cell response, blinded until both arms' predictions were locked and hashed.

## Verdict

**Inconclusive.** Parent-balanced mean difference +0.200 measured top-ten drugs recovered (adaptive minus fixed), 95% interval [+0.000, +0.500], which spans zero. BioNeMo-guided acquisition neither improved nor degraded top-ten membership detectably at this budget.

The interval is **descriptive**: 10 parent cancers, and it is conditional on this one pinned acquisition run.


| Measure | Fixed | Adaptive |
|---|---|---|
| Mean measured top-ten hits | 6.200 | 6.450 |
| Mean NDCG@10 | 0.6565 | 0.6737 |

### Cost

| Arm | Structural jobs | GPU-hours | Failures |
|---|---|---|---|
| fixed | 24/24 | 2.667 | 1 |
| adaptive | 24/24 | 2.976 | 1 |

### Leave-one-parent-out

Mean difference with each parent removed, to show whether the result rests on one cancer:

| Parent removed | Mean diff |
|---|---|
| BRCA-Basal+BRCA-Her2+BRCA-LumA+BRCA-LumB | +0.188 |
| TCGA-COAD+TCGA-READ | +0.250 |
| TCGA-LUAD+TCGA-LUSC | +0.062 |
| TCGA-PRAD | +0.250 |
| TCGA-SKCM | +0.250 |

## Coverage

- 1497 rows, 277 chemical entities, 53 nonempty cohort/windows
- GDSC2 measures 46 of 277 entities (17%)
- **20 windows** have more than ten measured entities and can discriminate top-ten membership, over **10 parents**
- 10 windows support ordering only; 23 cannot be tested at all

Measured-subset recovery is **not** a full-list hit rate. Unmeasured entrants remain unknown.

## Per cohort and window

| Cohort | Window | n | measured | fixed hits | adaptive hits | diff | NDCG fixed | NDCG adaptive |
|---||---||---||---||---||---||---||---||---|
| BRCA-Basal | early | 42 | 13 | 8.0 | 8.0 | +0.0 | 0.629 | 0.687 |
| BRCA-Basal | late | 62 | 16 | 4.0 | 4.0 | +0.0 | 0.516 | 0.527 |
| BRCA-Her2 | early | 56 | 19 | 5.0 | 6.0 | +1.0 | 0.575 | 0.634 |
| BRCA-Her2 | late | 77 | 23 | 4.0 | 5.0 | +1.0 | 0.505 | 0.562 |
| BRCA-LumA | early | 47 | 16 | 6.0 | 6.0 | +0.0 | 0.759 | 0.761 |
| BRCA-LumA | late | 67 | 17 | 5.0 | 5.0 | +0.0 | 0.679 | 0.682 |
| BRCA-LumB | early | 55 | 21 | 5.0 | 5.0 | +0.0 | 0.747 | 0.747 |
| BRCA-LumB | late | 69 | 22 | 4.0 | 4.0 | +0.0 | 0.575 | 0.576 |
| COAD-CIN-like | late | 53 | 13 | 8.0 | 8.0 | +0.0 | 0.756 | 0.726 |
| COAD-MSI-like | early | 33 | 11 | 9.0 | 9.0 | +0.0 | 0.786 | 0.789 |
| COAD-MSI-like | late | 45 | 13 | 8.0 | 8.0 | +0.0 | 0.696 | 0.690 |
| TCGA-COAD | late | 51 | 12 | 9.0 | 9.0 | +0.0 | 0.764 | 0.756 |
| TCGA-LUAD | early | 72 | 16 | 5.0 | 7.0 | +2.0 | 0.672 | 0.784 |
| TCGA-LUAD | late | 66 | 16 | 5.0 | 5.0 | +0.0 | 0.509 | 0.515 |
| TCGA-LUSC | early | 73 | 16 | 6.0 | 7.0 | +1.0 | 0.692 | 0.793 |
| TCGA-LUSC | late | 73 | 17 | 5.0 | 5.0 | +0.0 | 0.525 | 0.517 |
| TCGA-PRAD | late | 67 | 15 | 8.0 | 8.0 | +0.0 | 0.655 | 0.643 |
| TCGA-READ | late | 50 | 12 | 8.0 | 8.0 | +0.0 | 0.734 | 0.713 |
| TCGA-SKCM | early | 36 | 13 | 8.0 | 8.0 | +0.0 | 0.786 | 0.792 |
| TCGA-SKCM | late | 57 | 18 | 4.0 | 4.0 | +0.0 | 0.572 | 0.581 |

## Entrants and exits

**BRCA-Basal / early**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- left (was in fixed): `ZBNZXTGUTAYRHI-UHFFFAOYSA-N` — pIC50 8.90, P(bind) 0.97, ligand_iptm 0.98

**BRCA-Basal / late**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- left (was in fixed): `DUYJMQONPNNFPI-UHFFFAOYSA-N` — pIC50 8.13, P(bind) 0.92, ligand_iptm 0.96

**BRCA-Her2 / early**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- left (was in fixed): `AHJRHEGDXFFMBM-UHFFFAOYSA-N` — 

**BRCA-Her2 / late**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- left (was in fixed): `AHJRHEGDXFFMBM-UHFFFAOYSA-N` — 

**BRCA-LumA / early**

- entered (adaptive): `nan` — 
- left (was in fixed): `nan` — 

**BRCA-LumA / late**

- entered (adaptive): `nan` — 
- left (was in fixed): `nan` — 

**BRCA-LumB / early**

- entered (adaptive): `nan` — 
- left (was in fixed): `nan` — 

**BRCA-LumB / late**

- entered (adaptive): `nan` — 
- left (was in fixed): `nan` — 

**COAD-CIN-like / late**

- entered (adaptive): `ULXXDDBFHOBEHA-CWDCEQMOSA-N` — pIC50 7.72, P(bind) 0.76, ligand_iptm 0.95
- left (was in fixed): `LIRYPHYGHXZJBZ-UHFFFAOYSA-N` — pIC50 7.47, P(bind) 0.73, ligand_iptm 0.99

**COAD-MSI-like / early**

- entered (adaptive): `nan` — 
- left (was in fixed): `nan` — 

**COAD-MSI-like / late**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- entered (adaptive): `ULXXDDBFHOBEHA-CWDCEQMOSA-N` — pIC50 7.72, P(bind) 0.76, ligand_iptm 0.95
- left (was in fixed): `AAKJLRGGTJKAMG-UHFFFAOYSA-N` — 
- left (was in fixed): `LIRYPHYGHXZJBZ-UHFFFAOYSA-N` — pIC50 7.47, P(bind) 0.73, ligand_iptm 0.99

**TCGA-COAD / late**

- entered (adaptive): `ULXXDDBFHOBEHA-CWDCEQMOSA-N` — pIC50 7.72, P(bind) 0.76, ligand_iptm 0.95
- left (was in fixed): `LIRYPHYGHXZJBZ-UHFFFAOYSA-N` — pIC50 7.47, P(bind) 0.73, ligand_iptm 0.99

**TCGA-LUAD / early**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- entered (adaptive): `ULXXDDBFHOBEHA-CWDCEQMOSA-N` — pIC50 7.72, P(bind) 0.76, ligand_iptm 0.95
- left (was in fixed): `MLDQJTXFUGDVEO-UHFFFAOYSA-N` — 
- left (was in fixed): `ZBNZXTGUTAYRHI-UHFFFAOYSA-N` — pIC50 8.90, P(bind) 0.97, ligand_iptm 0.98

**TCGA-LUAD / late**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- left (was in fixed): `UBPYILGKFZZVDX-UHFFFAOYSA-N` — 

**TCGA-LUSC / early**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- entered (adaptive): `ULXXDDBFHOBEHA-CWDCEQMOSA-N` — pIC50 7.72, P(bind) 0.76, ligand_iptm 0.95
- left (was in fixed): `FDLYAMZZIXQODN-UHFFFAOYSA-N` — pIC50 8.44, P(bind) 0.99, ligand_iptm 0.98
- left (was in fixed): `QFJCIRLUMZQUOT-XWBLMERNSA-N` — 

**TCGA-LUSC / late**

- entered (adaptive): `BCFGMOOMADDAQU-UHFFFAOYSA-N` — pIC50 7.58, P(bind) 0.73, ligand_iptm 0.95
- left (was in fixed): `DUYJMQONPNNFPI-UHFFFAOYSA-N` — pIC50 8.13, P(bind) 0.92, ligand_iptm 0.96

**TCGA-PRAD / late**

- entered (adaptive): `nan` — 
- left (was in fixed): `nan` — 

**TCGA-READ / late**

- entered (adaptive): `ULXXDDBFHOBEHA-CWDCEQMOSA-N` — pIC50 7.72, P(bind) 0.76, ligand_iptm 0.95
- left (was in fixed): `LIRYPHYGHXZJBZ-UHFFFAOYSA-N` — pIC50 7.47, P(bind) 0.73, ligand_iptm 0.99

**TCGA-SKCM / early**

- entered (adaptive): `nan` — 
- left (was in fixed): `nan` — 

**TCGA-SKCM / late**

- entered (adaptive): `nan` — 
- left (was in fixed): `nan` — 

## Cohorts whose top ten could not be tested

33 of 53 cohort/windows have ten or fewer measured entities, so top-ten membership is not discriminable there.

| Cohort | Window | entities | measured |
|---|---|---|---|
| CESC-AD | early | 6 | 0 |
| CESC-AD | late | 36 | 9 |
| CESC-SCC | early | 5 | 0 |
| CESC-SCC | late | 36 | 8 |
| ESCA-AD | early | 4 | 1 |
| ESCA-SCC | early | 4 | 1 |
| LGG-IDHmut-codel | late | 1 | 1 |
| LGG-IDHmut-noncodel | late | 1 | 1 |
| LGG-noncodel-LGr2 | late | 1 | 1 |
| LGG-noncodel-LGr3 | late | 1 | 1 |
| LGG-IDHwt | late | 1 | 1 |
| PCPG-PGL | late | 2 | 1 |
| PCPG-PHEO | late | 2 | 1 |
| PHEO-kinase-signaling | late | 2 | 1 |
| PHEO-pseudohypoxia-Wnt | late | 2 | 1 |
| TARGET-NBL | late | 3 | 1 |
| BLCA-basal-squamous-like | late | 1 | 1 |
| TCGA-BLCA | late | 1 | 1 |
| COAD-CIN-like | early | 35 | 9 |
| TCGA-COAD | early | 34 | 9 |
| TCGA-GBM | late | 1 | 1 |
| TCGA-LIHC | early | 18 | 7 |
| TCGA-LIHC | late | 15 | 6 |
| TCGA-OV | early | 3 | 1 |
| TCGA-OV | late | 2 | 2 |
| TCGA-PAAD | early | 4 | 3 |
| TCGA-PAAD | late | 33 | 8 |
| TCGA-PRAD | early | 49 | 8 |
| TCGA-READ | early | 32 | 9 |
| TCGA-STAD | early | 7 | 2 |
| TCGA-UCS | late | 1 | 1 |
| UCEC-EEC | late | 1 | 1 |
| UCEC-SER | late | 2 | 2 |

## What each arm actually acquired

- Fixed ran **24** structural jobs, adaptive **24**; **15** were the same job (62.5% of the adaptive arm's picks).
- Evidence unique to one arm, which is the only evidence that can move the paired difference: **fixed 9**, **adaptive 9**. Shared jobs cancel exactly.

| Round | Picks | Also chosen by fixed | Unique to adaptive |
|---|---|---|---|
| 1 | 5 | 5 | 0 |
| 2 | 5 | 5 | 0 |
| 3 | 5 | 0 | 5 |
| 4 | 9 | 5 | 4 |

## Attribution and limits

- **Blinding disclosure.** Per-cohort GDSC2 *measurement availability* (`n_measured_gdsc2` per cohort/window, and earlier a ranking of cohorts by measured count) was displayed to the study author at 14:57 and committed at 14:59 - 40 minutes before the acquisition policies were written at 15:38. Spec 2.4 permits releasing only aggregate counts. No GDSC2 response **value** was ever displayed, no comparative metric was computed before the lock, and neither arm's code can open an outcome table. But the author knew which windows were evaluable while writing both policies, and no later lock can undo that.
- **Independence blocks, not taxonomic parents.** Folds and the bootstrap use cell-line-identity blocks. The four BRCA subtypes share all ~69 lines, LUAD and LUSC all 208, COAD and READ all 83, so the original 10 'parents' were 5 line sets. With 5 blocks the interval is a descriptive spread, not a calibrated confidence statement.
- **Unequal action spaces.** Both arms run 24 jobs, but fixed draws from its preregistered 24 while adaptive chooses from all 41, and the 17 tail jobs serve 277 candidate rows against 200 for the head-24. A win is attributable to selection skill only against a random-24-from-41 control, which this run does not include.
- **Concurrency cost two jobs.** Running two predictions on one GPU intermittently starves the structure stage, which writes nothing and leaves the affinity stage to die on a missing file (observed: 919 combined residues fine, 2203 combined fatal). Treated as environmental and retried once solo, identically for both arms.
- No `NGC_API_KEY` exists on this host, and the pinned skill needs one for **both** NIM transports (hosted bearer token; local Docker for `nvcr.io` login and weight download). The adaptive arm therefore ran the pinned skill's contract against **local Boltz-2**. A result here speaks to BioNeMo-skill-guided *selection*, not to NVIDIA-hosted microservices.
- The adaptive policy executes the pinned skill's documented decision rules programmatically; it is not a free-running language-model agent. The pilot's warning that a hand-coded surrogate cannot establish an effect attributable to BioNeMo applies in full.
- Adaptation is **batched**: the agent re-plans every 6 jobs, not every job. This is weaker than per-step adaptation.
- The fixed comparator is a **reconstruction**. No executable implementation of the fixed workflow exists in the repository or on any branch; only its design document.
- DiffDock was unavailable locally, equally for both arms.
- Only 73 of 277 entities have a resolved construct, so 807 rows could never receive structural evidence in either arm.
- PRISM was excluded at file open throughout, with a selftest asserting the guard fires before every stage.
- No finding here establishes patient benefit.

## Verification

| Check | Result |
|---|---|
| PRISM guard fires at file open | PASS |
| acquisition never references an outcome table | PASS |
| arms kept separate event logs | PASS |
| arms kept separate output caches | PASS |
| no job billed twice in fixed arm | PASS |
| no job billed twice in adaptive arm | PASS |
| fixed arm within ceilings | PASS |
| adaptive arm within ceilings | PASS |
| row preservation (1497 rows, 277 entities) | PASS |
| 53 nonempty cohort/windows preserved | PASS |
| locked predictions unchanged since lock | PASS |
| one shared scorer, not one per arm | PASS |
| identical evidence gives identical scores and ranks | PASS |
| scoring is deterministic on repeat | PASS |
| folds hold out independence blocks, not taxonomic parents | PASS |
| lock is final, taken after both arms ran | PASS |
