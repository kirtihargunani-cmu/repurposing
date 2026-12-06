"""Create a standalone evaluation report and a scientific comparison figure."""
from pathlib import Path
import os,json,hashlib,zipfile
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'results'
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'cache/matplotlib'))
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

s=json.loads((P/'evaluation_summary.json').read_text());c=pd.read_csv(P/'comparison.tsv',sep='\t');m=pd.read_csv(P/'head_metrics.tsv',sep='\t')
run=json.loads((P/'head_run.json').read_text())
labels={'ames':'AMES mutagenicity','bbb_martins':'Blood–brain barrier','bioavailability_ma':'Oral bioavailability','caco2_wang':'Caco-2 permeability','clearance_hepatocyte_az':'Hepatocyte clearance','clearance_microsome_az':'Microsome clearance','dili':'Drug-induced liver injury','half_life_obach':'Half-life','herg':'hERG inhibition','hia_hou':'Intestinal absorption','ld50_zhu':'Acute toxicity (LD50)','lipophilicity_astrazeneca':'Lipophilicity','pgp_broccatelli':'P-gp inhibition','ppbr_az':'Plasma protein binding','solubility_aqsoldb':'Solubility','vdss_lombardo':'Volume of distribution'}
def label(ep):return labels.get(ep,ep.replace('_substrate_carbonmangels',' substrate').replace('_veith',' inhibition').upper())
fig,axes=plt.subplots(1,2,figsize=(13,8),gridspec_kw={'width_ratios':[1.35,1]})
for ax,metric in zip(axes,['auroc','spearman']):
    a=m[(m.model=='minimol_frozen')&m[metric].notna()].sort_values('endpoint');b=m[m.model=='morgan_chiral'].set_index('endpoint').loc[a.endpoint]
    y=np.arange(len(a));ax.hlines(y,a[metric],b[metric],color='#c5cbd3',linewidth=2)
    ax.scatter(b[metric],y,label='Chiral Morgan + linear head',color='#7b8795',s=45)
    ax.scatter(a[metric],y,label='MiniMol + linear head',color='#176b87',s=45)
    ax.set_yticks(y,[label(x) for x in a.endpoint]);ax.invert_yaxis();ax.grid(axis='x',alpha=.18)
    ax.set_xlabel('AUROC — higher is better' if metric=='auroc' else 'Spearman correlation — higher is better');ax.set_title('Classification' if metric=='auroc' else 'Regression')
    ax.spines[['top','right']].set_visible(False)
axes[0].legend(loc='lower left',bbox_to_anchor=(0,-.17),frameon=False,fontsize=9)
fig.suptitle('MiniMol feasibility pilot: one held-out split per endpoint',fontsize=16)
fig.text(.5,.015,'Point estimates only • endpoint-specific primary metrics and bootstrap intervals are in the report • no ADMET-AI head-to-head test',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.06,1,.95));fig.savefig(ROOT/'comparison.png',dpi=160);plt.close(fig)
table='| Endpoint | Metric | MiniMol | Morgan | Difference favoring MiniMol (95% interval) | Test n |\n|---|---|---:|---:|---:|---:|\n'
for r in c.itertuples():
    table+=f'| {label(r.endpoint)} | {r.metric.upper()} | {r.minimol:.3f} | {r.morgan:.3f} | {r.difference_favoring_minimol:+.3f} [{r.bootstrap_low:+.3f}, {r.bootstrap_high:+.3f}] | {r.n_test} |\n'
reg=m[(m.model=='minimol_frozen')&m.mae.notna()]
weak=', '.join(label(x) for x in reg[reg.r2<0].endpoint)
pk='| Endpoint | MiniMol MAE | Morgan MAE | Constant MAE | MiniMol R² |\n|---|---:|---:|---:|---:|\n'
for ep in ['half_life_obach','vdss_lombardo','clearance_hepatocyte_az','clearance_microsome_az','ppbr_az']:
    g=m[m.endpoint==ep].set_index('model');a=g.loc['minimol_frozen'];b=g.loc['morgan_chiral'];n=g.loc['constant_training_baseline']
    pk+=f'| {label(ep)} | {a.mae:.3f} | {b.mae:.3f} | {n.mae:.3f} | {a.r2:.3f} |\n'
text=f'''# MiniMol for the repurposing project: evaluation and AgentD alternatives

Evaluated 6 December 2026. Status: exploratory research outputs; existing ranking and production ADMET results were not changed.

## Decision

MiniMol is usable as a molecular representation for separately trained ADMET predictors. It is not a ready-made, validated replacement panel for ADMET-AI. This run generated embeddings for every one of our 277 chemical entities and fitted 22 endpoint predictors, with matching fingerprint baselines. MiniMol had the better primary-metric point estimate on **{s['test_point_estimate_wins']}/22 endpoints**. Paired scaffold-bootstrap intervals favored MiniMol on **{s['scaffold_bootstrap_95_interval_excludes_zero_for_minimol']}**, favored Morgan on **{s['scaffold_bootstrap_95_interval_excludes_zero_for_morgan']}**, and overlapped zero on the remainder. These intervals are descriptive and are not adjusted for 22 comparisons.

Recommendation: retain these predictions as a parallel evaluation layer, alongside measured evidence and ADMET-AI. Do not use them as an automatic pass/fail gate yet. Valid numeric ranges do not establish accurate predictions. This experiment did not compare MiniMol against ADMET-AI on an identical held-out dataset, so it cannot establish superiority over ADMET-AI.

## What was actually run

- All 277 unique chemical entities embedded into 512 dimensions; 277 finite outputs, zero inference failures. The inference loop took 6.0 seconds on CPU, excluding model loading and environment installation.
- All 46,200 valid benchmark SMILES embedded in 279.2 seconds on CPU. Two invalid structures, both from solubility data, were excluded.
- 22 endpoint models per representation, 44 fitted heads total. Head evaluation took {run['elapsed_seconds']:.1f} seconds. These are simple regularized linear heads, not the released MiniMol authors' full neural-head protocol.
- 6,094 MiniMol entity–endpoint predictions and 6,094 Morgan predictions. MiniMol predictions were joined to all 1,497 ranked rows, covering 1,164 distinct cohort-unit/drug pairs, 36 units and 53 unit/window combinations. A strict join check confirmed every original column and rank was preserved.
- Repeated embedding tests were identical. Canonical SMILES reordering differed by at most 0.00000173 in the tested eight compounds. A controlled enantiomer pair produced identical embeddings: do not treat this representation as a reliable discriminator of tetrahedral stereochemistry.

## How drug predictions connect to drug–disease pairs

The model is `z_d = MiniMol(SMILES_d)`, followed by `prediction(d, endpoint) = trained_head_endpoint(z_d)`. The disease, cohort and early/late window are not inputs. A drug receives the same ADMET predictions in every cohort; copying predictions into each row does not create independent evidence.

Pair-level suitability requires a separate context assessment: intended route and dose, achievable unbound exposure, tumor-site penetration, organ impairment, relevant co-medications and the exposure required for the proposed target effect. The disease activity matrices and repurposing ranks do not supply those quantities. For example, BBB penetration may matter for a brain tumor, while the same number has a different practical role in prostate cancer. Early/late perturbation windows are not human pharmacokinetic time points.

## Experimental evidence and chemical identity

168/277 entities have at least one exact full-InChIKey label match in the archived datasets. This covers 847 entity–endpoint combinations, not 168 complete ADMET profiles. Another 72 entities have connectivity-only matches; these are not promoted to exact chemical matches. Across exact matches, 47 entity–endpoint groups contain multiple distinct values. The raw values and source split are retained; differences may reflect assay conditions, measurement noise or conflicting annotations and need review rather than automatic averaging.

93 entities contain at least one unspecified tetrahedral stereocentre. Full InChIKey matching is agreement between the supplied records, not proof that a partially specified structure is the clinical drug. Our earlier calcitriol and etoposide identity concerns therefore remain relevant. The controlled enantiomer test reinforces the need to preserve the existing chemical-identity warnings.

## Test design and limits

The dataset is the versioned TDC archive dated 2026-03-24, containing 81,809 records across 22 endpoints. Its dataset sizes are not necessarily the same as those behind published leaderboard numbers. Each endpoint used its archived official test set once. Training-side connectivity matches to that test set were removed before fitting; an internal scaffold-group split selected regularization. Both representations used the same split and linear model family, although different feature dimensions and representations can interact differently with that model family.

Classification used standardized features and logistic regression with C in {{0.01, 0.1, 1}}. Regression used standardized features and ridge regression with alpha in {{1, 10, 100}}. Internal validation selected AUROC, except Veith CYP endpoints used average precision; regressions selected MAE on the archived target scale. Reported primary metrics follow the endpoint table below, including average precision for two substrate endpoints and Spearman for four PK endpoints. They are not all the tuning metrics. This was one fixed split and seed, not a multi-seed tuning study.

Half-life, volume of distribution and the two clearance endpoints were trained in log10 space and inverted, ensuring positive predictions. Protein binding was trained after a logit transform of percentage/100 (boundary labels clipped to 0.00001 and 0.99999 for fitting) and inverted into 0–100%. This removes impossible values by model design, not by clipping final predictions, but does not solve poor estimation. Other endpoint targets retain the archive's scale, including quantities already on a logarithmic scale.

The 95% intervals below resample held-out scaffold groups jointly for both models, using 200 bootstrap replicates. They describe test-population sampling variability, not training randomness, calibration error or pretraining leakage. MiniMol's pretraining exposure to individual benchmark compounds or related labels has not been resolved here. Head-level separation does not establish independent pretraining. Its LINCS-related pretraining also means it should not be presented as an independent confirmation of our perturbation-based disease-reversal evidence.

## All endpoint results

AUROC, average precision (AUPRC here), and Spearman are higher-is-better. MAE is lower-is-better; each MAE remains on that endpoint's archived scale. The difference column is oriented so positive always favors MiniMol. Do not compare MAE magnitudes between different endpoints.

{table}
## Do the problematic PK endpoints become trustworthy?

The transformed heads avoid negative half-life, clearance and volume predictions and out-of-range protein binding. Check error and baseline performance separately:

{pk}
Negative R² occurred for: **{weak or 'none of the evaluated MiniMol regression endpoints'}**. A negative R² means squared error exceeded the test-mean reference; the separately reported constant baseline is fitted using the training median. A good rank correlation can coexist with poor absolute-value predictions.

## Uncertainty and a practical adoption path

Every exported prediction is explicitly marked exploratory and uncalibrated. The package flags exact and connectivity overlap with head-training data, exact benchmark-test matches, unresolved pretraining exposure and missing uncertainty calibration. Chemical-applicability tables report nearest chiral-Morgan similarity to training compounds, both including and excluding exact identity. These similarities are diagnostics, not probabilities of correctness. The two models' disagreement is also not a calibrated interval.

Before using an endpoint to eliminate candidates: (1) verify assay definition, units and label direction; (2) use matching measured data where available, preserving conditions and conflicts; (3) validate on an independent temporal or external dataset with compound/scaffold overlap audited; (4) compare ADMET-AI, MiniMol and Morgan on those same examples; (5) fit calibration or conformal intervals using separate calibration data; and (6) predefine endpoint-specific thresholds tied to route, exposure and acceptable false-negative cost. Retain missing or unsupported endpoints as unknown. These additional validation steps have not been executed in this pilot.

## AgentD models that can apply here

| Model or component | Actual role in AgentD | Application to this project |
|---|---|---|
| Deep-PK | ADMET prediction via a hosted API | A second endpoint-specific ADMET comparator; audit availability, definitions, coverage and calibration before adoption. It was not run in this evaluation. |
| BAPULM | Protein-sequence plus molecule affinity predictor, returning predicted pKd | Screen nominated drug–target pairs before structural calculations; validate target identity and affinity accuracy. It was not run here. |
| ProtT5 | Protein encoder inside BAPULM | Reusable target-sequence features; embeddings alone do not predict affinity. |
| MoLFormer | Molecular encoder inside BAPULM | Another representation to compare with MiniMol; needs an ADMET head trained and validated for each endpoint. |
| Boltz-2 | Protein–ligand complex prediction and affinity estimation | Already part of our planned binding workflow; evaluate pose confidence and affinity separately. |
| REINVENT / Mol2Mol | Generate or optimize new molecules | Useful only if we expand into analog design; new structures need their own efficacy and ADMET evidence. |

BAPULM is the most directly relevant additional model for our current target-binding questions; Deep-PK is the directly relevant additional ADMET service. The checked BAPULM code uses a 1,024-dimensional ProtT5 protein representation and a 768-dimensional MoLFormer molecule representation with a trained fused predictor. MiniMol's 512-dimensional vector cannot be substituted into that trained head without redesign/retraining. The implementation also truncates molecule token sequences at 278 tokens, which needs an input-length audit before applying it to our complete list. Predicted pKd is not a measured Kd or proof of binding.

UniProt, ChEMBL and literature retrieval in AgentD are evidence sources rather than predictive models. The orchestration LLM does not replace the scientific predictors. MiniMol is not listed in the main AgentD stack inspected here.

## Provenance and outputs

This Git directory includes the report, comparison figure, endpoint metrics and test predictions, drug predictions with overlap flags, measured-label matches, chemical-applicability diagnostics, the 277-by-512 drug embedding array, 44 fitted heads, scripts and environment lock. Inputs are the existing repository validation_run files. The public dataset archive is fetched with checksum verification; large benchmark embeddings and installed dependencies are regenerated. See REPRODUCE.md and manifest.json. The original standalone download remains available on the linked workspace Page.

MiniMol checkpoint SHA256: `a3061e1cdbbd5e544168fbf8c1e01836c8c19ac030891d495a2ae9f29cfe97a7`. Dataset archive SHA256: `8ac217bd8c316d04d15ab2ef5173ef6e9a084e156dfcd16c0ac21e2ed6e4590b`. Repository head inspected for the repurposing project: `4bee7e0bd79e99ed09140b9eef415da2c5650520`. This evaluation did not modify production ranking or ADMET outputs.

Sources: [MiniMol code](https://github.com/graphcore-research/minimol/tree/41642328affbb35e4950b7b7a9020aa95919b503), [versioned benchmark archive](https://zenodo.org/records/20180944), [AgentD paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933718/), [AgentD BAPULM implementation](https://github.com/hoon-ock/AgentD/blob/2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b/agentD/tools/BAPULM.py), [AgentD prediction tools](https://github.com/hoon-ock/AgentD/blob/2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b/agentD/tools/prediction.py).
'''
(ROOT/'REPORT.md').write_text(text)
(ROOT/'page_blocks.json').write_text(json.dumps(text.split('\n\n')))
print('Report created:',len(text),'characters;',len(text.split('\n\n')),'blocks')
