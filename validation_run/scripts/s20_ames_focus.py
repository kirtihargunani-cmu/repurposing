#!/usr/bin/env python
"""SPEC step 3.7: focused Ames analysis.

Ames gets its own script because the two pre-existing models agreed only weakly there, and a
third independent model is exactly what decides whether that disagreement was a genuinely hard
endpoint or one arm simply being wrong.

Reported here, on the archived TDC test split (the largest three-way overlap in the whole study):
  - pairwise rank agreement between the three models' scores,
  - pairwise agreement of their binary calls at 0.5,
  - each model's accuracy, sensitivity, precision and positive-call rate against measured labels.

Reading: if the odd model out is also the least accurate, the weak agreement was that model's
error, not endpoint ambiguity.
"""
import csv
import json
from pathlib import Path

import numpy as np

RUN = Path(__file__).resolve().parents[1]
REPO = RUN.parent
OUT = RUN / "outputs"
SCRATCH = Path("/tmp/claude-1014/s/097404743524/scratchpad")
EP = "ames"
DEEPPK_FIELD = "[Toxicity/AMES Mutagenesis]"


def spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    return float(np.corrcoef(ra, rb)[0, 1])


def auroc(y, p):
    pos, neg = p[y == 1], p[y == 0]
    return float((np.sum(pos[:, None] > neg[None, :])
                  + 0.5 * np.sum(pos[:, None] == neg[None, :])) / (len(pos) * len(neg)))


def main():
    mm, truth = {}, {}
    f = REPO / "docs/validation/minimol_evaluation/results/head_test_predictions.tsv"
    for r in csv.DictReader(f.open(), delimiter="\t"):
        if r["endpoint"] == EP and r["model"] == "minimol_frozen":
            mm[r["full_key"]] = float(r["prediction"])
            truth[r["full_key"]] = float(r["y_true"])

    aai, blank = {}, 0
    rd = csv.DictReader((SCRATCH / "admetai" / "tdc_test_admetai.csv").open())
    col = {c.lower(): c for c in rd.fieldnames}[EP]
    for r in rd:
        v = r[col]
        if v in ("", "NA"):
            blank += 1
            continue
        aai[r["inchikey"]] = float(v)

    dpk = {}
    for r in csv.DictReader((OUT / "deeppk_predictions_long.tsv").open(), delimiter="\t"):
        if (r["deeppk_field"] == DEEPPK_FIELD and r["identity_status"] == "identity_ok"
                and r["probability"] not in ("NA", "")):
            dpk[r["submitted_inchikey"]] = float(r["probability"])

    keys = sorted(set(truth) & set(mm) & set(aai) & set(dpk))
    y = np.array([truth[k] for k in keys])
    P = {"minimol": np.array([mm[k] for k in keys]),
         "admet_ai": np.array([aai[k] for k in keys]),
         "deeppk": np.array([dpk[k] for k in keys])}
    names = list(P)

    rows = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            rows.append(dict(kind="pair", a=a, b=b, n=len(keys),
                             spearman=f"{spearman(P[a], P[b]):+.4f}",
                             binary_agreement=f"{np.mean((P[a] >= .5) == (P[b] >= .5)):.4f}",
                             AUROC="NA", accuracy="NA", sensitivity="NA", precision="NA",
                             calls_positive="NA"))
    for n in names:
        c = P[n] >= .5
        tp = int(np.sum(c & (y == 1)))
        fp = int(np.sum(c & (y == 0)))
        fn = int(np.sum(~c & (y == 1)))
        rows.append(dict(kind="model", a=n, b="measured", n=len(keys),
                         spearman="NA", binary_agreement="NA",
                         AUROC=f"{auroc(y, P[n]):.4f}",
                         accuracy=f"{np.mean(c == (y == 1)):.4f}",
                         sensitivity=f"{tp / (tp + fn):.4f}",
                         precision=f"{tp / max(tp + fp, 1):.4f}",
                         calls_positive=f"{np.mean(c):.4f}"))

    out = OUT / "ames_focus.tsv"
    cols = ["kind", "a", "b", "n", "spearman", "binary_agreement", "AUROC",
            "accuracy", "sensitivity", "precision", "calls_positive"]
    with out.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    (OUT / "s20_ames_focus.json").write_text(json.dumps({
        "n_three_way": len(keys), "prevalence": round(float(np.mean(y == 1)), 4),
        "admet_ai_blank_predictions_skipped": blank,
        "split": "archived official TDC test"}, indent=2) + "\n")
    print(f"wrote {out} (n={len(keys)}, prevalence {np.mean(y == 1):.3f})")
    for r in rows:
        print("  ", {k: v for k, v in r.items() if v != "NA"})


if __name__ == "__main__":
    main()
