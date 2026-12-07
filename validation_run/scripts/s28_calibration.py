#!/usr/bin/env python
"""TIER 1 (c): are these probabilities actually probabilities?

The layered score and the liability gate both treat these model outputs as probabilities - a gate
at 0.9 asserts "at least 90% likely". That is only true if the model is calibrated, and ranking
quality says nothing about calibration: a model can order compounds perfectly and still be
systematically over- or under-confident about every one of them.

Three things are measured per endpoint x model (Guo et al., ICML 2017; Niculescu-Mizil & Caruana,
ICML 2005):

1. EXPECTED CALIBRATION ERROR, with the reliability table it comes from. Ten equal-width bins; ECE
   is the n-weighted mean gap between mean predicted probability and observed frequency in a bin.
   Maximum calibration error is reported beside it because a single badly-wrong bin can matter more
   than a good average, and the production gate lives entirely in the top bin.

2. WHETHER RECALIBRATION HELPS, measured OUT OF FOLD. Platt scaling and isotonic regression are fit
   under 5-fold cross-validation inside the TDC test split and scored on the held-out fold, so the
   improvement is not the calibrator fitting its own evaluation data. Fitting on test and scoring
   on the same test would make any calibrator look good.

3. WHAT 0.9 ACTUALLY MEANS. The calibrator is then refit on the whole test split and applied to the
   production gate thresholds, converting each raw cut point into the observed liability frequency
   it corresponds to. This is the number the gate is implicitly claiming.

LIMITS. The calibrators are fit on TDC test molecules, which s24/s26 show are largely outside our
compounds' neighbourhood; a calibration map learned there transfers no better than the accuracy
does. Isotonic regression in particular needs a few hundred points to be stable, so endpoints below
that are flagged. And nothing here can calibrate ClinTox, which has no measured counterpart.

Outputs: calibration_metrics.tsv, reliability_bins.tsv, calibrated_gate_meaning.tsv,
s28_calibration.json
"""
import csv
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from sklearn.calibration import IsotonicRegression
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss
from sklearn.model_selection import StratifiedKFold

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
MODELS = ["minimol", "admet_ai", "deeppk"]
N_BINS = 10
MIN_N = 40
ISOTONIC_MIN_N = 200
PRODUCTION_GATE = {"DILI": ("dili", 0.9), "AMES": ("ames", 0.8),
                   "ClinTox": (None, 0.7), "hERG": ("herg", 0.9)}

_spec = importlib.util.spec_from_file_location("s23", Path(__file__).with_name("s23_call_audit.py"))
s23 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s23)


def reliability(y, p, bins=N_BINS):
    """Equal-width bins. Returns (rows, ECE, MCE)."""
    y, p = np.asarray(y, float), np.asarray(p, float)
    edges = np.linspace(0.0, 1.0, bins + 1)
    rows, ece, mce, n = [], 0.0, 0.0, len(y)
    for i in range(bins):
        lo, hi = edges[i], edges[i + 1]
        m = (p >= lo) & (p < hi) if i < bins - 1 else (p >= lo) & (p <= hi)
        k = int(m.sum())
        if not k:
            rows.append(dict(bin_lo=f"{lo:.1f}", bin_hi=f"{hi:.1f}", n=0, mean_predicted="NA",
                             observed_frequency="NA", gap="NA"))
            continue
        mp, of = float(p[m].mean()), float(y[m].mean())
        gap = abs(mp - of)
        ece += k / n * gap
        mce = max(mce, gap)
        rows.append(dict(bin_lo=f"{lo:.1f}", bin_hi=f"{hi:.1f}", n=k,
                         mean_predicted=f"{mp:.4f}", observed_frequency=f"{of:.4f}",
                         gap=f"{mp - of:+.4f}"))
    return rows, ece, mce


def platt_fit(p, y):
    x = np.clip(np.asarray(p, float), 1e-6, 1 - 1e-6).reshape(-1, 1)
    lr = LogisticRegression(solver="lbfgs")
    lr.fit(np.log(x / (1 - x)), y)
    return lambda q: lr.predict_proba(
        np.log(np.clip(np.asarray(q, float), 1e-6, 1 - 1e-6).reshape(-1, 1)
               / (1 - np.clip(np.asarray(q, float), 1e-6, 1 - 1e-6)).reshape(-1, 1)))[:, 1]


def iso_fit(p, y):
    ir = IsotonicRegression(out_of_bounds="clip", y_min=0.0, y_max=1.0)
    ir.fit(np.asarray(p, float), np.asarray(y, float))
    return lambda q: ir.predict(np.asarray(q, float))


def oof(p, y, fit, seed=20261207):
    """Out-of-fold recalibrated probabilities; None if a fold cannot be stratified."""
    p, y = np.asarray(p, float), np.asarray(y, int)
    if min(np.bincount(y, minlength=2)) < 5:
        return None
    out = np.zeros_like(p)
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=seed).split(p.reshape(-1, 1), y):
        try:
            out[te] = fit(p[tr], y[tr])(p[te])
        except Exception:
            return None
    return out


def main():
    cross = list(csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t"))
    tasks = {r["tdc_endpoint"]: r["task"] for r in cross}
    truth = s23.load_truth()
    preds = {"minimol": s23.load_minimol(),
             "admet_ai": s23.load_admet_ai(tasks)[0],
             "deeppk": s23.load_deeppk(cross)}
    excluded = {(r["endpoint"], r["model"]) for r in
                csv.DictReader((OUT / "call_audit_units_polarity.tsv").open(), delimiter="\t")
                if r["verdict"].startswith("NOT_COMPARABLE")}

    metrics, bins_out, gate_rows = [], [], []
    fitted = {}
    for ep, task in sorted(tasks.items()):
        if task != "classification":
            continue
        y_all = truth.get(ep, {})
        for m in MODELS:
            if (ep, m) in excluded:
                continue
            src = preds[m].get(ep, {})
            keys = sorted(set(y_all) & set(src))
            if len(keys) < MIN_N:
                continue
            y = [int(y_all[k]) for k in keys]
            p = [src[k] for k in keys]
            if min(p) < -1e-9 or max(p) > 1 + 1e-9 or len(set(y)) < 2:
                continue

            rows, ece, mce = reliability(y, p)
            for r in rows:
                bins_out.append(dict(endpoint=ep, model=m, **r))
            raw_brier = brier_score_loss(y, p)

            res = dict(endpoint=ep, model=m, n=len(keys), prevalence=f"{sum(y) / len(y):.4f}",
                       mean_predicted=f"{sum(p) / len(p):.4f}", brier=f"{raw_brier:.4f}",
                       ECE=f"{ece:.4f}", MCE=f"{mce:.4f}")
            direction = ("overconfident" if sum(p) / len(p) > sum(y) / len(y) + 0.02 else
                         "underconfident" if sum(p) / len(p) < sum(y) / len(y) - 0.02 else
                         "centred")
            res["bias_direction"] = direction

            for name, fit in (("platt", platt_fit), ("isotonic", iso_fit)):
                if name == "isotonic" and len(keys) < ISOTONIC_MIN_N:
                    res[f"{name}_brier_oof"] = res[f"{name}_ECE_oof"] = "too_few_for_isotonic"
                    continue
                q = oof(p, y, fit)
                if q is None:
                    res[f"{name}_brier_oof"] = res[f"{name}_ECE_oof"] = "NA"
                    continue
                _, e2, _ = reliability(y, q)
                res[f"{name}_brier_oof"] = f"{brier_score_loss(y, q):.4f}"
                res[f"{name}_ECE_oof"] = f"{e2:.4f}"

            best, bece = "none", ece
            for name in ("platt", "isotonic"):
                v = res.get(f"{name}_ECE_oof")
                try:
                    if float(v) < bece - 1e-6:
                        best, bece = name, float(v)
                except (TypeError, ValueError):
                    pass
            res["best_recalibration"] = best
            res["ECE_after_best"] = f"{bece:.4f}"
            res["verdict"] = ("already well calibrated (ECE < 0.05)" if ece < 0.05 and best == "none"
                              else f"recalibration helps: ECE {ece:.3f} -> {bece:.3f} via {best}"
                              if best != "none"
                              else f"miscalibrated (ECE {ece:.3f}) and recalibration did not help")
            metrics.append(res)

            # map the production cut point through a calibrator fit on the whole test split
            fitted[(ep, m)] = (p, y, best)

    for gate, (ep, thr) in PRODUCTION_GATE.items():
        if ep is None:
            gate_rows.append(dict(gate=gate, tdc_endpoint="NONE", model="ALL",
                                  raw_threshold=thr, observed_frequency_at_threshold="NA",
                                  n_above_threshold="NA", calibrator="NA",
                                  calibrated_value_of_threshold="NA",
                                  note="never validated; no measured data to calibrate against"))
            continue
        for m in MODELS:
            if (ep, m) not in fitted:
                continue
            p, y, best = fitted[(ep, m)]
            p, y = np.asarray(p, float), np.asarray(y, int)
            above = p > thr
            obs = float(y[above].mean()) if above.sum() else float("nan")
            if best == "platt":
                cal = platt_fit(p, y)
            elif best == "isotonic":
                cal = iso_fit(p, y)
            else:
                cal = None
            calv = float(cal([thr])[0]) if cal is not None else float("nan")
            gate_rows.append(dict(
                gate=gate, tdc_endpoint=ep, model=m, raw_threshold=thr,
                observed_frequency_at_threshold=("NA" if math.isnan(obs) else f"{obs:.4f}"),
                n_above_threshold=int(above.sum()),
                calibrator=best,
                calibrated_value_of_threshold=("NA" if math.isnan(calv) else f"{calv:.4f}"),
                note=("the gate claims >%.2f; among measured compounds above it, %s actually "
                      "carry the liability" % (thr, "NA" if math.isnan(obs) else f"{obs:.1%}"))))

    def write(path, data, cols):
        with path.open("w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in data:
                fh.write("\t".join(str(r.get(c, "NA")) for c in cols) + "\n")
        print(f"wrote {path} ({len(data)} rows)")

    write(OUT / "calibration_metrics.tsv", metrics,
          ["endpoint", "model", "n", "prevalence", "mean_predicted", "bias_direction", "brier",
           "ECE", "MCE", "platt_brier_oof", "platt_ECE_oof", "isotonic_brier_oof",
           "isotonic_ECE_oof", "best_recalibration", "ECE_after_best", "verdict"])
    write(OUT / "reliability_bins.tsv", bins_out,
          ["endpoint", "model", "bin_lo", "bin_hi", "n", "mean_predicted",
           "observed_frequency", "gap"])
    write(OUT / "calibrated_gate_meaning.tsv", gate_rows,
          ["gate", "tdc_endpoint", "model", "raw_threshold", "n_above_threshold",
           "observed_frequency_at_threshold", "calibrator", "calibrated_value_of_threshold",
           "note"])

    helped = [r for r in metrics if r["best_recalibration"] != "none"]
    summary = dict(
        n_endpoint_model_pairs=len(metrics),
        n_well_calibrated_raw=sum(1 for r in metrics if float(r["ECE"]) < 0.05),
        n_recalibration_helps=len(helped),
        median_ECE_by_model={m: round(float(np.median([float(r["ECE"]) for r in metrics
                                                       if r["model"] == m])), 4)
                             for m in MODELS if any(r["model"] == m for r in metrics)},
        median_ECE_after_best=round(float(np.median([float(r["ECE_after_best"])
                                                     for r in metrics])), 4),
        bias_directions={d: sum(1 for r in metrics if r["bias_direction"] == d)
                         for d in ("overconfident", "underconfident", "centred")},
        note=("Out-of-fold means the calibrator never scored the data it was fit on. The gate "
              "mapping in calibrated_gate_meaning.tsv does use a calibrator fit on the whole test "
              "split, which is appropriate for applying it forward but not for claiming it as an "
              "improvement."),
    )
    (OUT / "s28_calibration.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
