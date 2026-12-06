# MiniMol ADMET evaluation

Research-only comparison of frozen MiniMol embeddings and chiral Morgan fingerprints across 22 ADMET endpoints, applied to all 277 chemical entities and 1,497 ranked rows in this repository. No production ranking or ADMET gate is changed.

- [Full evaluation and AgentD model assessment](REPORT.md)
- [Reproduction instructions](REPRODUCE.md)
- [Endpoint comparison and bootstrap intervals](results/comparison.tsv)
- [All drug predictions and training-overlap flags](results/drug_endpoint_predictions.tsv)
- [Ranked rows with MiniMol predictions](results/ranked_rows_with_minimol.tsv)
- [Experimental label matches](results/experimental_label_matches.tsv)
- [Chemical applicability diagnostics](results/chemical_applicability.tsv)
- [Interactive workspace report and downloadable original bundle](https://chatgpt.com/space/page_aeba98999ea48191b6f472ae013ebacb)

![Held-out endpoint comparison](comparison.png)

MiniMol had the better primary-metric point estimate on 21/22 endpoints against these fingerprint baselines. This is one split with simple linear heads, unresolved pretraining exposure, and uncalibrated drug predictions. It is not a direct comparison with ADMET-AI. Half-life absolute error was worse than the training-median baseline despite improved rank correlation.

Scripts, small drug embeddings, all 44 fitted heads, result tables and checksums are tracked. Dependencies, the upstream checkpoint, the public benchmark archive and the 91 MiB benchmark embedding array are regenerated. Existing `validation_run/` inputs are used directly; their hashes were verified against the original evaluation inputs.
