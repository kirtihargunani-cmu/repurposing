#!/usr/bin/env python
"""TIER 1 (b): decision-level metrics at the thresholds the ranking actually applies.

AUROC never sees a threshold. The production ranking does: `s7_analyze_admet.py` raises a liability
flag when DILI > 0.9, AMES > 0.8, ClinTox > 0.7 or hERG > 0.9. Those four cut points, not the
ranking quality, are what decides which candidates get demoted, so they are what should be
measured.

Three things are computed.

1. CONFUSION-MATRIX METRICS AT THE PRODUCTION CUT POINT, on the TDC test molecules. Matthews
   correlation coefficient is the headline rather than accuracy: three of these four endpoints are
   imbalanced, and accuracy on an imbalanced endpoint rewards a model for never firing (Chicco &
   Jurman, BMC Genomics 2020).

2. NET BENEFIT (Vickers & Elkin, Med Decis Making 2006):
       NB = TP/n - (FP/n) * (p_t / (1 - p_t))
   The threshold IS the cost ratio made explicit: a gate at 0.9 asserts that wrongly discarding a
   good candidate costs 9x as much as correctly discarding a liability. Net benefit is compared
   against the two trivial strategies, flag-nothing (NB = 0) and flag-everything. A gate that
   cannot beat flag-nothing at its own threshold is doing no work.

3. WHAT THE GATE DOES TO OUR OWN CANDIDATES. The same cut points are applied to the 278 production
   entities, and the three models are compared on how many they flag and how far they disagree.
   This is the part that transfers directly: it is our compounds, not TDC's.

A decision curve (net benefit across thresholds) is also written so the chosen cut points can be
read against the alternatives rather than taken on faith.

LIMIT. ClinTox is one of the four production gates and has no counterpart in the TDC ADMET
Benchmark Group, so nothing here measures it. It is carried through part 3 (what it flags among our
compounds) and reported as unmeasured in parts 1 and 2 rather than quietly dropped.

Outputs: decision_metrics_at_threshold.tsv, decision_curve.tsv, gate_impact_on_candidates.tsv,
s27_decision_metrics.json
"""
import csv
import importlib.util
import json
import math
from collections import defaultdict
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
MODELS = ["minimol", "admet_ai", "deeppk"]

# The production gate, copied from s7_analyze_admet.py FLAGS. Kept here as data so a drift between
# the two is visible rather than silent.
PRODUCTION_GATE = {"DILI": 0.9, "AMES": 0.8, "ClinTox": 0.7, "hERG": 0.9}
GATE_TO_TDC = {"DILI": "dili", "AMES": "ames", "ClinTox": None, "hERG": "herg"}

_spec = importlib.util.spec_from_file_location("s23", Path(__file__).with_name("s23_call_audit.py"))
s23 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s23)


def confusion(y, p, thr):
    tp = sum(1 for a, b in zip(y, p) if b > thr and a == 1)
    fp = sum(1 for a, b in zip(y, p) if b > thr and a == 0)
    fn = sum(1 for a, b in zip(y, p) if b <= thr and a == 1)
    tn = sum(1 for a, b in zip(y, p) if b <= thr and a == 0)
    return tp, fp, fn, tn


def mcc(tp, fp, fn, tn):
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return ((tp * tn - fp * fn) / den) if den else float("nan")


def net_benefit(tp, fp, n, thr):
    return tp / n - (fp / n) * (thr / (1 - thr)) if n and thr < 1 else float("nan")


def f(v, nd=4):
    return "NA" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:.{nd}f}"


def main():
    cross = list(csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t"))
    tasks = {r["tdc_endpoint"]: r["task"] for r in cross}
    truth = s23.load_truth()
    preds = {"minimol": s23.load_minimol(),
             "admet_ai": s23.load_admet_ai(tasks)[0],
             "deeppk": s23.load_deeppk(cross)}

    # ---- 1 + 2: at the production cut point, on measured data -----------------------------
    rows, curve = [], []
    for gate, thr in PRODUCTION_GATE.items():
        ep = GATE_TO_TDC[gate]
        if ep is None:
            rows.append(dict(gate=gate, threshold=thr, tdc_endpoint="NONE", model="ALL",
                             basis="NA", n="NA",
                             prevalence="NA", tp="NA", fp="NA", fn="NA", tn="NA",
                             sensitivity="NA", specificity="NA", precision="NA",
                             balanced_accuracy="NA", mcc="NA", net_benefit="NA",
                             nb_flag_everything="NA", beats_flag_nothing="NA",
                             verdict="UNMEASURED: no TDC ADMET Benchmark Group counterpart"))
            continue
        y = truth.get(ep, {})
        common = set(y)
        for m in MODELS:
            common &= set(preds[m].get(ep, {}))
        for m, basis in [(m, b) for b in ("model_coverage", "three_way_common") for m in MODELS]:
            src = preds[m].get(ep, {})
            keys = sorted((set(y) & set(src)) if basis == "model_coverage" else common)
            if len(keys) < 20:
                rows.append(dict(gate=gate, threshold=thr, tdc_endpoint=ep, model=m, basis=basis,
                                 n=len(keys), prevalence="NA", tp="NA", fp="NA", fn="NA", tn="NA",
                                 sensitivity="NA", specificity="NA", precision="NA",
                                 balanced_accuracy="NA", mcc="NA", net_benefit="NA",
                                 nb_flag_everything="NA", beats_flag_nothing="NA",
                                 verdict="too few overlapping compounds"))
                continue
            yy = [y[k] for k in keys]
            pp = [src[k] for k in keys]
            n = len(keys)
            prev = sum(yy) / n
            tp, fp, fn, tn = confusion(yy, pp, thr)
            sens = tp / (tp + fn) if tp + fn else float("nan")
            spec = tn / (tn + fp) if tn + fp else float("nan")
            prec = tp / (tp + fp) if tp + fp else float("nan")
            nb = net_benefit(tp, fp, n, thr)
            nb_all = prev - (1 - prev) * (thr / (1 - thr))
            if tp + fp == 0:
                verdict = "GATE NEVER FIRES at this threshold"
            elif nb <= 0:
                verdict = "NO NET BENEFIT: worse than flagging nothing at its own cost ratio"
            elif nb <= nb_all:
                verdict = "no better than flagging everything"
            else:
                verdict = "gate does useful work"
            rows.append(dict(gate=gate, threshold=thr, tdc_endpoint=ep, model=m, basis=basis,
                             n=n, prevalence=f(prev, 3), tp=tp, fp=fp, fn=fn, tn=tn,
                             sensitivity=f(sens), specificity=f(spec), precision=f(prec),
                             balanced_accuracy=f((sens + spec) / 2),
                             mcc=f(mcc(tp, fp, fn, tn)), net_benefit=f(nb),
                             nb_flag_everything=f(nb_all),
                             beats_flag_nothing="yes" if nb > 0 else "no", verdict=verdict))

            for t in ([i / 100 for i in range(5, 100, 5)] if basis == "model_coverage" else []):
                a, b, c, d = confusion(yy, pp, t)
                curve.append(dict(gate=gate, tdc_endpoint=ep, model=m, threshold=f"{t:.2f}",
                                  n=n, n_flagged=a + b, mcc=f(mcc(a, b, c, d)),
                                  net_benefit=f(net_benefit(a, b, n, t)),
                                  nb_flag_everything=f(prev - (1 - prev) * (t / (1 - t))),
                                  is_production_threshold="yes" if abs(t - thr) < 1e-9 else "no"))

    # ---- 3: what the gate does to our own candidates --------------------------------------
    ranked = list(csv.DictReader((OUT / "ranked_rows_with_admet.tsv").open(), delimiter="\t"))
    by_pert = {}
    for r in ranked:
        by_pert.setdefault(r["pert_id"], r)
    impact = []
    flagged_sets = {}
    for gate, thr in PRODUCTION_GATE.items():
        col = f"admet_{gate}"
        vals = {}
        for pid, r in by_pert.items():
            try:
                vals[pid] = float(r[col])
            except (KeyError, ValueError, TypeError):
                pass
        fl = {pid for pid, v in vals.items() if v > thr}
        flagged_sets[gate] = fl
        rows_hit = sum(1 for r in ranked
                       if r["pert_id"] in fl)
        impact.append(dict(gate=gate, threshold=thr, model_in_production="admet_ai",
                           n_compounds_scored=len(vals), n_compounds_flagged=len(fl),
                           pct_compounds_flagged=f(len(fl) / len(vals) * 100, 1) if vals else "NA",
                           n_ranked_rows_hit=rows_hit,
                           pct_ranked_rows_hit=f(rows_hit / len(ranked) * 100, 1),
                           measured_evidence=("none - endpoint never validated"
                                              if GATE_TO_TDC[gate] is None
                                              else f"validated as {GATE_TO_TDC[gate]}")))
    # The same gates re-run at the threshold that maximises Matthews correlation on measured data,
    # using the production model (ADMET-AI). This is not a recommendation to adopt those cut points
    # untested - it is the size of the gap between the gate as configured and the gate at its best.
    best_thr = {}
    for c in curve:
        if c["model"] != "admet_ai" or c["mcc"] == "NA":
            continue
        g = c["gate"]
        if g not in best_thr or float(c["mcc"]) > float(best_thr[g]["mcc"]):
            best_thr[g] = c
    for gate, c in best_thr.items():
        thr = float(c["threshold"])
        col = f"admet_{gate}"
        vals = {}
        for pid, r in by_pert.items():
            try:
                vals[pid] = float(r[col])
            except (KeyError, ValueError, TypeError):
                pass
        fl = {pid for pid, v in vals.items() if v > thr}
        rows_hit = sum(1 for r in ranked if r["pert_id"] in fl)
        impact.append(dict(gate=f"{gate}@best_MCC", threshold=thr, model_in_production="admet_ai",
                           n_compounds_scored=len(vals), n_compounds_flagged=len(fl),
                           pct_compounds_flagged=f(len(fl) / len(vals) * 100, 1) if vals else "NA",
                           n_ranked_rows_hit=rows_hit,
                           pct_ranked_rows_hit=f(rows_hit / len(ranked) * 100, 1),
                           measured_evidence=(f"MCC {c['mcc']} at {thr} vs "
                                              f"{PRODUCTION_GATE[gate]} in production")))

    any_flag = set().union(*flagged_sets.values()) if flagged_sets else set()
    impact.append(dict(gate="ANY_OF_THE_FOUR", threshold="-", model_in_production="admet_ai",
                       n_compounds_scored=len(by_pert), n_compounds_flagged=len(any_flag),
                       pct_compounds_flagged=f(len(any_flag) / len(by_pert) * 100, 1),
                       n_ranked_rows_hit=sum(1 for r in ranked if r["pert_id"] in any_flag),
                       pct_ranked_rows_hit=f(sum(1 for r in ranked if r["pert_id"] in any_flag)
                                             / len(ranked) * 100, 1),
                       measured_evidence="3 of 4 gates validated; ClinTox is not"))

    def write(path, data, cols):
        with path.open("w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in data:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"wrote {path} ({len(data)} rows)")

    write(OUT / "decision_metrics_at_threshold.tsv", rows,
          ["gate", "threshold", "tdc_endpoint", "model", "basis", "n", "prevalence", "tp", "fp", "fn", "tn",
           "sensitivity", "specificity", "precision", "balanced_accuracy", "mcc", "net_benefit",
           "nb_flag_everything", "beats_flag_nothing", "verdict"])
    write(OUT / "decision_curve.tsv", curve,
          ["gate", "tdc_endpoint", "model", "threshold", "n", "n_flagged", "mcc", "net_benefit",
           "nb_flag_everything", "is_production_threshold"])
    write(OUT / "gate_impact_on_candidates.tsv", impact,
          ["gate", "threshold", "model_in_production", "n_compounds_scored", "n_compounds_flagged",
           "pct_compounds_flagged", "n_ranked_rows_hit", "pct_ranked_rows_hit",
           "measured_evidence"])

    # best achievable MCC per gate x model, and where it sits
    best = defaultdict(dict)
    for c in curve:
        v = c["mcc"]
        if v == "NA":
            continue
        k = (c["gate"], c["model"])
        if k not in best or float(v) > float(best[k]["mcc"]):
            best[k] = c
    scored = [r for r in rows if r["mcc"] != "NA"]
    summary = dict(
        production_gate=PRODUCTION_GATE,
        gates_with_measured_evidence=[g for g, e in GATE_TO_TDC.items() if e],
        gates_without_measured_evidence=[g for g, e in GATE_TO_TDC.items() if not e],
        n_model_gate_combinations_scored=len(scored),
        n_that_never_fire=sum(1 for r in scored if r["verdict"].startswith("GATE NEVER")),
        n_with_no_net_benefit=sum(1 for r in scored if r["beats_flag_nothing"] == "no"),
        n_doing_useful_work=sum(1 for r in scored if r["verdict"] == "gate does useful work"),
        mcc_at_production_threshold={f"{r['gate']}:{r['model']}": r["mcc"] for r in scored},
        best_mcc_threshold={f"{g}:{m}": dict(threshold=c["threshold"], mcc=c["mcc"])
                            for (g, m), c in best.items()},
        candidates_flagged_by_any_gate=len(any_flag),
        candidates_total=len(by_pert),
    )
    (OUT / "s27_decision_metrics.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
