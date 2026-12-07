#!/usr/bin/env python
"""SPEC step 3.4-3.5: three-way ADMET benchmark on the archived TDC test splits.

Scores MiniMol (frozen heads), ADMET-AI 2.0.1 and Deep-PK on EXACTLY the same labelled molecules
per endpoint, with paired scaffold-cluster bootstrap intervals for metric differences.

Unit of analysis is the distinct molecule (InChIKey). TDC ships repeated measurements of the same
compound (e.g. ppbr_az has 559 test rows over 343 distinct InChIKeys); those are collapsed to one
label per molecule and a molecule with conflicting labels is dropped and counted, never averaged
into a fractional class.

READ THIS BEFORE USING THE NUMBERS. This is a CONTAMINATED diagnostic, not a model-selection
benchmark. ADMET-AI 2.0.1 is trained on the TDC ADMET group - these very datasets - so its test
rows are in-distribution and may be in-training. Deep-PK's training corpora are the same public
sources. Only MiniMol's heads were demonstrably fit on the TDC *train* split with this *test*
split held out. The exposure column records this per model; a difference favouring a model whose
exposure is `trained_on_this_benchmark` is not evidence of generalisation.

Usage:
  python s15_three_way_eval.py
"""
import argparse
import csv
import json
import math
import random
import statistics
from collections import defaultdict
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
NA = "NA"
SEED, NBOOT = 20261207, 2000

EXPOSURE = {
    "minimol": "heads_fit_on_tdc_train_split; this test split held out; pretraining exposure unknown",
    "admet_ai": "trained_on_this_benchmark (ADMET-AI 2.0.1 is trained on the TDC ADMET group)",
    "deeppk": "unknown_overlap (provider trains on overlapping public ADMET sources)",
}


# ---------- metrics ----------
def _rank(xs):
    o = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and xs[o[j + 1]] == xs[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(x, y):
    if len(x) < 3:
        return None
    rx, ry = _rank(x), _rank(y)
    n = len(x)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else None


def auroc(y, s):
    pos = [i for i, v in enumerate(y) if v == 1]
    neg = [i for i, v in enumerate(y) if v == 0]
    if not pos or not neg:
        return None
    r = _rank(s)
    return (sum(r[i] for i in pos) - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def average_precision(y, s):
    if sum(y) == 0:
        return None
    order = sorted(range(len(y)), key=lambda i: -s[i])
    tp = 0
    total = sum(y)
    ap = 0.0
    for k, i in enumerate(order, 1):
        if y[i] == 1:
            tp += 1
            ap += tp / k
    return ap / total


def brier(y, p):
    return sum((pi - yi) ** 2 for yi, pi in zip(y, p)) / len(y)


def reliability(y, p, bins=10):
    out = []
    for b in range(bins):
        lo, hi = b / bins, (b + 1) / bins
        idx = [i for i, v in enumerate(p) if (v >= lo and (v < hi or (b == bins - 1 and v <= hi)))]
        if idx:
            out.append({"bin": f"{lo:.1f}-{hi:.1f}", "n": len(idx),
                        "mean_pred": round(sum(p[i] for i in idx) / len(idx), 4),
                        "obs_rate": round(sum(y[i] for i in idx) / len(idx), 4)})
    return out


def reg_metrics(y, p):
    e = [pi - yi for yi, pi in zip(y, p)]
    ae = [abs(v) for v in e]
    my = sum(y) / len(y)
    sst = sum((v - my) ** 2 for v in y)
    sse = sum(v * v for v in e)
    return {"MAE": sum(ae) / len(ae), "median_AE": statistics.median(ae),
            "bias": sum(e) / len(e), "RMSE": math.sqrt(sse / len(e)),
            "R2": (1 - sse / sst) if sst > 0 else None, "spearman": spearman(y, p)}


# ---------- paired scaffold bootstrap ----------
def paired_bootstrap(groups, fn_a, fn_b, nboot=NBOOT, seed=SEED):
    """groups: list of lists of indices (one per scaffold cluster). Resamples clusters."""
    rng = random.Random(seed)
    k = len(groups)
    diffs, usable = [], 0
    for _ in range(nboot):
        pick = [groups[rng.randrange(k)] for _ in range(k)]
        idx = [i for g in pick for i in g]
        a, b = fn_a(idx), fn_b(idx)
        if a is None or b is None:
            continue
        usable += 1
        diffs.append(a - b)
    if len(diffs) < 50:
        return None, None, usable
    diffs.sort()
    lo = diffs[int(0.025 * len(diffs))]
    hi = diffs[min(len(diffs) - 1, int(0.975 * len(diffs)))]
    return lo, hi, usable


# ---------- loaders ----------
def load_truth():
    """distinct-molecule labels per endpoint from the archived TDC test split."""
    truth, conflicts = defaultdict(dict), defaultdict(int)
    vals = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        if r["split"] != "test":
            continue
        vals[r["endpoint"]][r["rdkit_inchikey"]].append(float(r["y"]))
    for ep, d in vals.items():
        for k, vs in d.items():
            if len(set(vs)) == 1:
                truth[ep][k] = vs[0]
            else:
                conflicts[ep] += 1
    return truth, conflicts


def load_scaffolds():
    sc = {}
    for r in csv.DictReader(
            (RUN.parent / "docs/validation/minimol_evaluation/results/head_test_predictions.tsv").open(),
            delimiter="\t"):
        sc[(r["endpoint"], r["full_key"])] = r["scaffold"]
    return sc


def load_minimol():
    p = defaultdict(dict)
    for r in csv.DictReader(
            (RUN.parent / "docs/validation/minimol_evaluation/results/head_test_predictions.tsv").open(),
            delimiter="\t"):
        if r["model"] == "minimol_frozen":
            p[r["endpoint"]][r["full_key"]] = float(r["prediction"])
    return p


def load_admet_ai(path, colmap):
    p = defaultdict(dict)
    rows = list(csv.DictReader(path.open()))
    for r in rows:
        k = r["inchikey"]
        for ep, col in colmap.items():
            v = r.get(col)
            if v not in (None, ""):
                try:
                    p[ep][k] = float(v)
                except ValueError:
                    pass
    return p


def load_deeppk(cross):
    """Deep-PK long table -> endpoint -> inchikey -> score (prob for classification)."""
    field2ep = {r["deeppk_field"]: r["tdc_endpoint"] for r in
                csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t")
                if r["deeppk_status"] in ("comparable", "convertible")}
    p = defaultdict(dict)
    f = OUT / "deeppk_predictions_long.tsv"
    if not f.exists():
        return p
    for r in csv.DictReader(f.open(), delimiter="\t"):
        ep = field2ep.get(r["deeppk_field"])
        if not ep or r["identity_status"] != "identity_ok":
            continue
        key = r["submitted_inchikey"]
        if r["task"] == "classification":
            if r["probability"] not in ("NA", ""):
                p[ep][key] = float(r["probability"])
        else:
            try:
                p[ep][key] = float(r["prediction"])
            except ValueError:
                pass
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--admet-ai-csv", type=Path,
                    default=Path("/tmp/claude-1014/s/097404743524/scratchpad/admetai/tdc_test_admetai.csv"))
    a = ap.parse_args()

    cross = list(csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t"))
    truth, conflicts = load_truth()
    scaff = load_scaffolds()
    mm = load_minimol()
    dpk = load_deeppk(cross)

    # ADMET-AI wide columns are named after the TDC endpoints; resolve case-insensitively.
    hdr = next(csv.reader(a.admet_ai_csv.open()))
    low = {c.lower(): c for c in hdr}
    colmap = {r["tdc_endpoint"]: low[r["tdc_endpoint"].lower()]
              for r in cross if r["tdc_endpoint"].lower() in low}
    missing_cols = [r["tdc_endpoint"] for r in cross if r["tdc_endpoint"].lower() not in low]
    aai = load_admet_ai(a.admet_ai_csv, colmap)

    rows, notes = [], []
    if missing_cols:
        notes.append(f"ADMET-AI output has no column for: {','.join(missing_cols)}")
    for ep, n in conflicts.items():
        notes.append(f"{ep}: {n} molecules dropped for conflicting duplicate TDC labels")

    for c in cross:
        ep = c["tdc_endpoint"]
        task = c["task"]
        status = c["deeppk_status"]
        y = truth.get(ep, {})
        preds = {"minimol": mm.get(ep, {}), "admet_ai": aai.get(ep, {}),
                 "deeppk": dpk.get(ep, {}) if status in ("comparable", "convertible") else {}}
        # half_life: Deep-PK gives only the >=3h class -> handled as a separate binary row below
        if ep == "half_life_obach":
            preds["deeppk"] = {}

        inter = set(y)
        for m in ("minimol", "admet_ai"):
            inter &= set(preds[m])
        tri = inter & set(preds["deeppk"]) if preds["deeppk"] else set()

        for model in ("minimol", "admet_ai", "deeppk"):
            keys = sorted((tri if tri else inter) & set(preds[model]))
            row = dict(endpoint=ep, task=task, model=model, deeppk_status=status,
                       exposure=EXPOSURE[model], n_scored=len(keys),
                       n_three_way_intersection=len(tri),
                       n_pairwise_minimol_admetai=len(inter),
                       coverage_of_truth=f"{len(set(preds[model]) & set(y))}/{len(y)}" if y else NA)
            if len(keys) < 2:
                row.update(status="insufficient_overlap")
                rows.append(row)
                continue
            yy = [y[k] for k in keys]
            pp = [preds[model][k] for k in keys]
            if task == "classification":
                npos = int(sum(yy))
                row.update(n_positive=npos, n_negative=len(yy) - npos,
                           prevalence=f"{npos/len(yy):.4f}")
                if npos == 0 or npos == len(yy):
                    row.update(status="single_class_descriptive_only")
                else:
                    au, apr = auroc(yy, pp), average_precision(yy, pp)
                    row.update(status="scored", AUROC=f"{au:.4f}" if au else NA,
                               average_precision=f"{apr:.4f}" if apr else NA,
                               baseline_prevalence_AP=f"{npos/len(yy):.4f}")
                    if min(pp) >= 0 and max(pp) <= 1:
                        row.update(brier=f"{brier(yy,pp):.4f}",
                                   reliability=json.dumps(reliability(yy, pp)))
                    else:
                        row.update(brier=NA, reliability="not_a_probability")
            else:
                m_ = reg_metrics(yy, pp)
                row.update(status="scored",
                           MAE=f"{m_['MAE']:.4f}", median_AE=f"{m_['median_AE']:.4f}",
                           bias=f"{m_['bias']:.4f}", RMSE=f"{m_['RMSE']:.4f}",
                           R2=f"{m_['R2']:.4f}" if m_["R2"] is not None else NA,
                           spearman=f"{m_['spearman']:.4f}" if m_["spearman"] is not None else NA,
                           baseline_train_median_MAE=NA)
            rows.append(row)

    # ---- half-life: derived >=3h binary task, the only three-way-comparable form ----
    # Deep-PK returns ONLY a terminal-half-life class (>=3h), never hours. The measured hours are
    # thresholded at 3h and the two continuous models' hour predictions are used as ranking
    # scores against Deep-PK's P(>=3h). Hour-scale MAE stays in the rows above, for the two
    # models that actually return hours.
    yh = truth.get("half_life_obach", {})
    dpk_hl = dpk.get("half_life_obach", {})
    inter3 = set(yh) & set(mm.get("half_life_obach", {})) & set(aai.get("half_life_obach", {}))
    if dpk_hl:
        inter3 &= set(dpk_hl)
    for model, src in (("minimol", mm.get("half_life_obach", {})),
                       ("admet_ai", aai.get("half_life_obach", {})),
                       ("deeppk", dpk_hl)):
        keys = sorted(inter3 & set(src))
        row = dict(endpoint="half_life_obach__ge3h_binary", task="classification", model=model,
                   deeppk_status="convertible", exposure=EXPOSURE[model], n_scored=len(keys),
                   n_three_way_intersection=len(inter3))
        if len(keys) < 2:
            row["status"] = "insufficient_overlap"
        else:
            yy = [1.0 if yh[k] >= 3.0 else 0.0 for k in keys]
            pp = [src[k] for k in keys]
            npos = int(sum(yy))
            au, apr = auroc(yy, pp), average_precision(yy, pp)
            row.update(status="scored", n_positive=npos, n_negative=len(yy) - npos,
                       prevalence=f"{npos/len(yy):.4f}",
                       AUROC=f"{au:.4f}" if au else NA,
                       average_precision=f"{apr:.4f}" if apr else NA,
                       baseline_prevalence_AP=f"{npos/len(yy):.4f}",
                       note="measured hours thresholded at 3h; continuous models' hour "
                            "predictions used as ranking scores")
        rows.append(row)

    # ---- paired scaffold-cluster bootstrap on the primary metric ----
    pair_rows = []
    for c in cross + [{"tdc_endpoint": "half_life_obach__ge3h_binary", "task": "classification"}]:
        ep = c["tdc_endpoint"]
        base = ep.replace("__ge3h_binary", "")
        y = truth.get(base, {})
        if not y:
            continue
        src = {"minimol": mm.get(base, {}), "admet_ai": aai.get(base, {}),
               "deeppk": dpk.get(base, {})}
        if base == "half_life_obach" and ep == "half_life_obach":
            src["deeppk"] = {}
        keys = sorted(set(y) & set(src["minimol"]) & set(src["admet_ai"]))
        if src["deeppk"]:
            keys = sorted(set(keys) & set(src["deeppk"]))
        if len(keys) < 10:
            continue
        binary = ep.endswith("__ge3h_binary")
        yy = [(1.0 if y[k] >= 3.0 else 0.0) if binary else y[k] for k in keys]
        clusters = defaultdict(list)
        for i, k in enumerate(keys):
            clusters[scaff.get((base, k), k)].append(i)
        groups = list(clusters.values())
        task = "classification" if (c["task"] == "classification" or binary) else "regression"
        for m1, m2 in (("minimol", "admet_ai"), ("minimol", "deeppk"), ("admet_ai", "deeppk")):
            if not src[m1] or not src[m2]:
                continue
            p1 = [src[m1][k] for k in keys]
            p2 = [src[m2][k] for k in keys]
            if task == "classification":
                f = lambda idx, p: auroc([yy[i] for i in idx], [p[i] for i in idx])
                metric = "AUROC"
            else:
                f = lambda idx, p: -reg_metrics([yy[i] for i in idx], [p[i] for i in idx])["MAE"]
                metric = "negMAE"
            obs = f(range(len(keys)), p1), f(range(len(keys)), p2)
            lo, hi, usable = paired_bootstrap(groups, lambda i: f(i, p1), lambda i: f(i, p2))
            pair_rows.append(dict(
                endpoint=ep, metric=metric, model_a=m1, model_b=m2, n=len(keys),
                n_scaffold_clusters=len(groups),
                obs_a=f"{obs[0]:.4f}" if obs[0] is not None else NA,
                obs_b=f"{obs[1]:.4f}" if obs[1] is not None else NA,
                diff_a_minus_b=f"{obs[0]-obs[1]:.4f}" if None not in obs else NA,
                ci95_low=f"{lo:.4f}" if lo is not None else NA,
                ci95_high=f"{hi:.4f}" if hi is not None else NA,
                usable_replicates=usable, n_bootstrap=NBOOT, seed=SEED,
                resolved=("yes" if (lo is not None and (lo > 0 or hi < 0)) else "no_interval_spans_zero")))
    if pair_rows:
        pc = list(pair_rows[0])
        with (OUT / "admet_paired_bootstrap.tsv").open("w") as f:
            f.write("\t".join(pc) + "\n")
            for r in pair_rows:
                f.write("\t".join(str(r.get(k, NA)) for k in pc) + "\n")
        print(f"wrote admet_paired_bootstrap.tsv: {len(pair_rows)} comparisons")

    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with (OUT / "admet_three_way_metrics.tsv").open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, NA)).replace("\t", " ") for c in cols) + "\n")
    (OUT / "s15_notes.json").write_text(json.dumps({"notes": notes, "seed": SEED,
                                                    "n_bootstrap": NBOOT}, indent=2) + "\n")
    print(f"wrote admet_three_way_metrics.tsv: {len(rows)} rows")
    for n in notes:
        print("  note:", n)


if __name__ == "__main__":
    main()
