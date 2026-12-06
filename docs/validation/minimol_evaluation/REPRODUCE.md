# MiniMol evaluation — reproducibility

This is a frozen-representation pilot using simple endpoint heads, not the authors' full five-seed neural-head leaderboard protocol. Predictions are exploratory, uncalibrated, and must not act as a production ADMET gate.

Run commands below from the repository root. Scripts read the existing `validation_run/inputs/admet_resolved.csv` and `validation_run/outputs/ranked_rows_with_admet.tsv`. Their SHA256 hashes and all tracked evaluation files are recorded in `manifest.json`. Dataset-file hashes are in `results/input_audit.json`; feature and head run records are in `results/*run.json`. Exact installed versions are in `environment-lock.txt`. The original standalone bundle on the linked Page uses a different sibling-directory layout; these instructions describe the Git version.

Environment used: Linux x86_64, Python 3.11.18, PyTorch 2.3.1+cpu, matching torchvision 0.18.1+cpu and PyG 2.3.1 CPU extension wheels, MiniMol 1.3.5, Graphium 2.4.7, NumPy 1.x, SciPy 1.11.4, scikit-learn 1.4.2. CPU wheels require the PyTorch CPU index and PyG wheel index, not just default PyPI. Newer SciPy rejects Graphium's float16 sparse operation; mismatched torchvision wheels fail during import. The pinned environment resolves both issues without changing MiniMol source.

Example environment setup (use the lock as the authoritative complete version record):

```bash
uv venv docs/validation/minimol_evaluation/env --python 3.11
uv pip install --python docs/validation/minimol_evaluation/env/bin/python torch==2.3.1 torchvision==0.18.1 --index-url https://download.pytorch.org/whl/cpu
uv pip install --python docs/validation/minimol_evaluation/env/bin/python torch-scatter torch-sparse torch-cluster --find-links https://data.pyg.org/whl/torch-2.3.1+cpu.html
uv pip install --python docs/validation/minimol_evaluation/env/bin/python minimol==1.3.5 graphium==2.4.7 torch-geometric==2.5.3 'numpy<2' scipy==1.11.4 scikit-learn==1.4.2 lightning==2.3.3 pytorch-lightning==2.3.3 'setuptools<81'
docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/prepare_data.py
docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/audit_inputs.py
docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/embed.py --input docs/validation/minimol_evaluation/results/entity_audit.tsv --prefix docs/validation/minimol_evaluation/results/drug_embeddings --batch-size 32
docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/embed.py --input docs/validation/minimol_evaluation/results/benchmark_smiles.csv --prefix docs/validation/minimol_evaluation/results/benchmark_embeddings --batch-size 64
docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/check_embeddings.py
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/evaluate_heads.py
docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/applicability.py
docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/summarize.py
docs/validation/minimol_evaluation/env/bin/python docs/validation/minimol_evaluation/scripts/report.py
```

Git includes the small drug embedding array and all 44 fitted linear heads. It excludes the installed environment, upstream checkpoint, public dataset archive, upstream repositories, and the 46,200-row benchmark embedding array. The commands above fetch the checksum-pinned dataset and regenerate benchmark features. MiniMol's installed checkpoint SHA256 must be `a3061e1cdbbd5e544168fbf8c1e01836c8c19ac030891d495a2ae9f29cfe97a7`.

Classification predictions are uncalibrated probabilities for each dataset's positive label; consult endpoint definitions before interpreting direction. A high BBB/HIA score is not equivalent to a high toxicity score. Positive PK heads return `10**raw_prediction`; PPBR returns `100*sigmoid(raw_prediction)`. Other targets preserve the archive's numeric scale, including targets already expressed on logarithmic scales. Do not exponentiate or reinterpret these without the endpoint definition.

`drug_endpoint_predictions.tsv` preserves head-training and benchmark-test overlap flags; `experimental_label_matches.tsv` retains raw measurements and distinguishes full InChIKey from connectivity-only matches. `chemical_applicability.tsv` provides chiral Morgan similarities to training compounds, including a nonidentical nearest neighbor. Similarity is not a confidence probability. `ranked_rows_with_minimol.tsv` joins MiniMol predictions to all existing ranked rows without changing original columns or ranks.

Sources: https://github.com/graphcore-research/minimol (41642328affbb35e4950b7b7a9020aa95919b503); https://zenodo.org/records/20180944 (TDC archive dated 2026-03-24); https://github.com/hoon-ock/AgentD (2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b). The dataset archive SHA256 is `8ac217bd8c316d04d15ab2ef5173ef6e9a084e156dfcd16c0ac21e2ed6e4590b`. Dataset and upstream-code terms remain applicable; see the linked sources.
