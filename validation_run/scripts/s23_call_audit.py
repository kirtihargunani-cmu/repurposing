#!/usr/bin/env python
"""SPEC step 7: audit of how each external model was called and how its data was prepared.

Every number in this run rests on four assumptions that are easy to get wrong silently:

  ALIGNMENT   the prediction at row i belongs to the molecule submitted at row i
  IDENTITY    the molecule scored is the molecule intended
  UNITS       predictions and measurements are on the same scale
  POLARITY    "higher" means the same thing for both

A wrong unit or a flipped sign does not raise an error; it produces a plausible-looking metric.
So each is checked here against evidence rather than assumed from documentation.

The unit/polarity probe is distributional. For a regression endpoint, a model predicting the same
quantity in the same unit as the measurement must have a comparable centre and spread; an offset
of orders of magnitude means a unit mismatch, and a strongly negative rank correlation against
measurement means an inverted sign. Both are reported per model per endpoint, so a defect is
attributable to one model rather than to the comparison.

Deliberately NOT asserted here: that a model's own structure parsing is correct. Deep-PK echoes
the submitted SMILES verbatim in its response, so comparing submitted to returned verifies
POSITIONAL ALIGNMENT - the real failure mode, since a dropped molecule would shift every later
index - but it cannot confirm how the service interpreted the structure. That limit is stated
rather than papered over.
"""
import csv
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
SCRATCH = Path("/tmp/claude-1014/s/097404743524/scratchpad")


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                r[order[k]] = (i + j) / 2.0 + 1
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    n = len(xs)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return num / den if den else float("nan")


def load_truth():
    acc = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        try:
            acc[r["endpoint"]][r["rdkit_inchikey"]].append(float(r["y"]))
        except ValueError:
            pass
    return {ep: {k: v[0] for k, v in d.items() if len(set(v)) == 1} for ep, d in acc.items()}


def load_minimol():
    p = RUN.parent / "docs/validation/minimol_evaluation/results/head_test_predictions.tsv"
    out = defaultdict(dict)
    for r in csv.DictReader(p.open(), delimiter="\t"):
        if r["model"] == "minimol_frozen":
            try:
                out[r["endpoint"]][r["full_key"]] = float(r["prediction"])
            except ValueError:
                pass
    return out


def load_admet_ai(eps):
    f = SCRATCH / "admetai" / "tdc_test_admetai.csv"
    rd = csv.DictReader(f.open())
    low = {c.lower(): c for c in rd.fieldnames}
    cols = {ep: low[ep.lower()] for ep in eps if ep.lower() in low}
    out = defaultdict(dict)
    for r in rd:
        for ep, c in cols.items():
            try:
                out[ep][r["inchikey"]] = float(r[c])
            except (ValueError, KeyError):
                pass
    return out, cols


def load_deeppk(cross):
    f2e = {r["deeppk_field"]: r["tdc_endpoint"] for r in cross
           if r["deeppk_status"] in ("comparable", "convertible")}
    out = defaultdict(dict)
    p = OUT / "deeppk_predictions_long.tsv"
    if not p.exists():
        return out
    for r in csv.DictReader(p.open(), delimiter="\t"):
        ep = f2e.get(r["deeppk_field"])
        if not ep or r["identity_status"] != "identity_ok":
            continue
        v = r["probability"] if r["task"] == "classification" else r["prediction"]
        try:
            out[ep][r["submitted_inchikey"]] = float(v)
        except (ValueError, TypeError):
            pass
    return out


def audit_deeppk_alignment():
    """Per batch: every submitted index returned exactly once, with a verbatim SMILES echo."""
    rows = []
    for d in sorted((OUT / "deeppk").glob("*/")):
        st, raw, io = d / "state.json", d / "result.raw.json", d / "input_order.tsv"
        if not (st.exists() and io.exists()):
            continue
        s = json.loads(st.read_text())
        sub = list(csv.DictReader(io.open(), delimiter="\t"))
        if s.get("status") != "complete" or not raw.exists():
            rows.append(dict(batch=d.name, status=s.get("status"), n_submitted=len(sub),
                             n_returned=0, missing_indices="NA", extra_indices="NA",
                             echo_mismatches="NA",
                             verdict="not scored; molecules reported unscored, not dropped"))
            continue
        try:
            r = json.loads(raw.read_text())
        except Exception:
            r = {}
        if not isinstance(r, dict):
            r = {}
        keys = {int(k) for k in r}
        missing = sorted(set(range(len(sub))) - keys)
        extra = sorted(keys - set(range(len(sub))))
        mism = [i for i in sorted(keys & set(range(len(sub))))
                if r[str(i)].get("SMILES") != sub[i]["smiles"]]
        rows.append(dict(batch=d.name, status=s.get("status"), n_submitted=len(sub),
                         n_returned=len(r), missing_indices=len(missing),
                         extra_indices=len(extra), echo_mismatches=len(mism),
                         verdict="aligned" if not (missing or extra or mism) else "MISALIGNED"))
    return rows


def main():
    cross = list(csv.DictReader((OUT / "endpoint_crosswalk.tsv").open(), delimiter="\t"))
    tasks = {r["tdc_endpoint"]: r["task"] for r in cross}
    units = {r["tdc_endpoint"]: r["tdc_unit"] for r in cross}
    truth = load_truth()
    mm = load_minimol()
    aai, aai_cols = load_admet_ai(tasks)
    dpk = load_deeppk(cross)

    # ---- 1. alignment -------------------------------------------------------------------
    align = audit_deeppk_alignment()
    bad_align = [r for r in align if r["verdict"] == "MISALIGNED"]

    # ---- 2. unit / polarity per model per endpoint --------------------------------------
    rows = []
    for ep, task in sorted(tasks.items()):
        y = truth.get(ep, {})
        if not y:
            continue
        for model, src in (("minimol", mm.get(ep, {})),
                           ("admet_ai", aai.get(ep, {})),
                           ("deeppk", dpk.get(ep, {}))):
            keys = sorted(set(y) & set(src))
            if len(keys) < 8:
                rows.append(dict(endpoint=ep, task=task, unit=units.get(ep, "-"), model=model,
                                 n=len(keys), measured_median="NA", predicted_median="NA",
                                 median_offset="NA", measured_iqr="NA", predicted_iqr="NA",
                                 spread_ratio="NA", spearman="NA", range_check="NA",
                                 verdict="too_few_overlapping_compounds"))
                continue
            yy = [y[k] for k in keys]
            pp = [src[k] for k in keys]
            rho = spearman(yy, pp)
            if task == "classification":
                lo, hi = min(pp), max(pp)
                inrange = (lo >= -1e-9) and (hi <= 1 + 1e-9)
                verdict = ("ok" if (rho > 0 and inrange) else
                           "POLARITY_INVERTED" if rho < 0 and inrange else
                           "SCORE_NOT_A_PROBABILITY" if not inrange else "ok")
                rows.append(dict(endpoint=ep, task=task, unit="-", model=model, n=len(keys),
                                 measured_median=f"{statistics.median(yy):.4g}",
                                 predicted_median=f"{statistics.median(pp):.4g}",
                                 median_offset="NA", measured_iqr="NA", predicted_iqr="NA",
                                 spread_ratio="NA", spearman=f"{rho:+.3f}",
                                 range_check=f"[{lo:.3g},{hi:.3g}]", verdict=verdict))
            else:
                # robust centre/spread: medians and IQRs, immune to the blow-ups Deep-PK emits
                def iqr(v):
                    s = sorted(v)
                    n = len(s)
                    return s[int(0.75 * (n - 1))] - s[int(0.25 * (n - 1))]
                my_, mp = statistics.median(yy), statistics.median(pp)
                iy, ip = iqr(yy), iqr(pp)
                off = mp - my_
                ratio = (ip / iy) if iy else float("nan")
                # a unit mismatch shows up as a large median offset relative to the measured
                # spread, or a spread ratio far from 1
                scale_bad = (iy > 0 and abs(off) > 3 * iy) or (iy > 0 and (ratio > 5 or ratio < 0.2))
                # A model that returns a CLASS PROBABILITY for an endpoint measured as a
                # continuous quantity is not on a wrong scale - it is answering a different
                # question, and the two are not comparable at all. Saying "unit suspect" there
                # would misattribute a design mismatch to a data-prep bug.
                prob_scale = all(-1e-9 <= v <= 1 + 1e-9 for v in pp) and iy > 1
                if prob_scale:
                    verdict = ("NOT_COMPARABLE_probability_vs_continuous"
                               "__excluded_from_scoring")
                else:
                    verdict = ("POLARITY_INVERTED" if rho < -0.2 else
                               "UNIT_OR_SCALE_SUSPECT" if scale_bad else "ok")
                rows.append(dict(endpoint=ep, task=task, unit=units.get(ep, "-"), model=model,
                                 n=len(keys), measured_median=f"{my_:.4g}",
                                 predicted_median=f"{mp:.4g}", median_offset=f"{off:+.4g}",
                                 measured_iqr=f"{iy:.4g}", predicted_iqr=f"{ip:.4g}",
                                 spread_ratio=f"{ratio:.3g}", spearman=f"{rho:+.3f}",
                                 range_check="NA", verdict=verdict))

    # ---- 3. was the SAME structure string given to every model? -------------------------
    # The three models are joined on InChIKey, which is the right key: it identifies the
    # chemical entity. But a model consumes a SMILES STRING, and two strings with one InChIKey
    # can be different graphs - tautomers and resonance forms collapse under standard InChI.
    # Since BAPULM was shown to be SMILES-form sensitive, this is checked rather than assumed.
    dpk_smi, aai_smi, mm_smi = {}, {}, {}
    for r in csv.DictReader((OUT / "deeppk_predictions_long.tsv").open(), delimiter="\t"):
        dpk_smi.setdefault(r["submitted_inchikey"], r["submitted_smiles"])
    for r in csv.DictReader((SCRATCH / "admetai" / "tdc_test_admetai.csv").open()):
        aai_smi.setdefault(r["inchikey"], r["smiles"])
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        mm_smi.setdefault(r["rdkit_inchikey"], r["canonical_smiles"])
    pairs = [("deeppk", dpk_smi, "admet_ai", aai_smi), ("deeppk", dpk_smi, "minimol", mm_smi),
             ("admet_ai", aai_smi, "minimol", mm_smi)]
    smi_rows = []
    for na, a, nb, b in pairs:
        shared = set(a) & set(b)
        diff = [k for k in shared if a[k] != b[k]]
        smi_rows.append(dict(model_a=na, model_b=nb, n_shared_molecules=len(shared),
                             n_different_smiles_string=len(diff),
                             pct=f"{100 * len(diff) / max(len(shared), 1):.2f}",
                             example=diff[0] if diff else ""))

    # ---- 4. TDC's own splits: does a molecule appear in both train_val and test? ---------
    # This matters for MiniMol, whose heads were fit here on train_val, and for ADMET-AI,
    # whose authors trained on the same splits. A molecule on both sides is seen-in-training.
    per = defaultdict(lambda: defaultdict(set))
    lab = defaultdict(lambda: defaultdict(set))
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        per[r["endpoint"]][r["split"]].add(r["rdkit_inchikey"])
        try:
            lab[r["endpoint"]][r["rdkit_inchikey"]].add(float(r["y"]))
        except ValueError:
            pass
    leak_rows = []
    for ep in sorted(per):
        tv, te = per[ep].get("train_val", set()), per[ep].get("test", set())
        ov = tv & te
        if not ov:
            continue
        for k in sorted(ov):
            contradictory = len(lab[ep].get(k, set())) > 1
            leak_rows.append(dict(
                endpoint=ep, inchikey=k, n_train_val=len(tv), n_test=len(te),
                pct_of_test=f"{100 / max(len(te), 1):.3f}",
                labels_contradictory="yes" if contradictory else "no",
                handled=("dropped by the conflicting-duplicate-label filter, so it never "
                         "reached a metric" if contradictory else
                         "retained; this molecule WAS seen in training by minimol")))

    out3 = OUT / "call_audit_smiles_consistency.tsv"
    with out3.open("w") as f:
        c3 = list(smi_rows[0])
        f.write("\t".join(c3) + "\n")
        for r in smi_rows:
            f.write("\t".join(str(r[c]) for c in c3) + "\n")

    out4 = OUT / "call_audit_split_leakage.tsv"
    with out4.open("w") as f:
        c4 = (list(leak_rows[0]) if leak_rows else
              ["endpoint", "inchikey", "n_train_val", "n_test", "pct_of_test",
               "labels_contradictory", "handled"])
        f.write("\t".join(c4) + "\n")
        for r in leak_rows:
            f.write("\t".join(str(r[c]) for c in c4) + "\n")

    out1 = OUT / "call_audit_units_polarity.tsv"
    c1 = list(rows[0])
    with out1.open("w") as f:
        f.write("\t".join(c1) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in c1) + "\n")

    out2 = OUT / "call_audit_deeppk_alignment.tsv"
    c2 = list(align[0])
    with out2.open("w") as f:
        f.write("\t".join(c2) + "\n")
        for r in align:
            f.write("\t".join(str(r[c]) for c in c2) + "\n")

    flagged = [r for r in rows if r["verdict"] not in ("ok", "too_few_overlapping_compounds")]
    summary = {
        "deeppk_batches_audited": len(align),
        "deeppk_batches_misaligned": len(bad_align),
        "deeppk_alignment_check_limitation":
            "Deep-PK echoes the submitted SMILES verbatim, so this verifies positional alignment "
            "(a dropped molecule would shift later indices and be caught) but NOT how the service "
            "parsed the structure.",
        "admet_ai_columns_resolved": len(aai_cols),
        "admet_ai_endpoints_without_column": sorted(set(tasks) - set(aai_cols)),
        "unit_polarity_rows": len(rows),
        "unit_polarity_flagged": len(flagged),
        "flagged": [f"{r['model']}:{r['endpoint']}={r['verdict']}" for r in flagged],
        "cross_model_smiles_string_differences": {
            f"{r['model_a']}_vs_{r['model_b']}":
                f"{r['n_different_smiles_string']}/{r['n_shared_molecules']} ({r['pct']}%)"
            for r in smi_rows},
        "tdc_split_leaks": len(leak_rows),
        "tdc_split_leaks_reaching_a_metric":
            sum(1 for r in leak_rows if r["labels_contradictory"] == "no"),
    }
    (OUT / "s23_call_audit.json").write_text(json.dumps(summary, indent=2) + "\n")

    print(f"wrote {out1} ({len(rows)} rows)")
    print(f"wrote {out2} ({len(align)} batches)")
    print(f"\nDeep-PK alignment: {len(align) - len(bad_align)}/{len(align)} batches clean, "
          f"{len(bad_align)} misaligned")
    print(f"ADMET-AI columns resolved: {len(aai_cols)}/{len(tasks)}"
          f"{'  MISSING: ' + ', '.join(summary['admet_ai_endpoints_without_column']) if summary['admet_ai_endpoints_without_column'] else ''}")
    print("\ncross-model SMILES string consistency (join is by InChIKey):")
    for r in smi_rows:
        print(f"  {r['model_a']:9s} vs {r['model_b']:9s}: "
              f"{r['n_different_smiles_string']}/{r['n_shared_molecules']} differ ({r['pct']}%)")

    reaching = summary["tdc_split_leaks_reaching_a_metric"]
    print(f"\nTDC train/test molecule leaks: {len(leak_rows)} "
          f"({reaching} reach a metric, {len(leak_rows) - reaching} dropped as contradictory)")
    for r in leak_rows:
        print(f"  {r['endpoint']:14s} {r['inchikey']}  contradictory={r['labels_contradictory']}"
              f"  ({r['pct_of_test']}% of that test set)")

    print(f"\nunit/polarity flags: {len(flagged)}")
    for r in flagged:
        print(f"  {r['model']:9s} {r['endpoint']:30s} {r['verdict']:24s} "
              f"n={r['n']:>5} rho={r['spearman']:>7} off={r['median_offset']:>10} "
              f"spread={r['spread_ratio']:>7}")


if __name__ == "__main__":
    main()
