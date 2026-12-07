#!/usr/bin/env python
"""SPEC step 3.6: one decision row per endpoint.

Reads the frozen crosswalk, the three-way metric table and the paired scaffold-cluster bootstrap,
and emits exactly one row per TDC endpoint (plus the derived half-life >=3h binary task) stating
which model the evidence supports, on how many compounds, and why.

Two separate verdicts are emitted, because they are not the same question:

  best_by_metric    - who scores highest on the primary metric, ignoring provenance.
  evidence_supports - who the evidence supports as a *predictor of unseen compounds*.

They differ because the three models stand in different relationships to the evaluation data:

  minimol   frozen Graphium/MiniMol embeddings, heads fit by us on the TDC train_val split only;
            the TDC test split is genuinely held out.
  admet_ai  Chemprop-RDKit trained BY ITS AUTHORS on the TDC ADMET Benchmark Group.
  deeppk    training composition not published per endpoint; overlap with TDC is unknown.

Provenance was treated as a hypothesis and tested, not assumed - see s19_overlap_audit.py. That
audit scores each model separately on TDC train_val and TDC test molecules and reports the gap,
calibrated against a positive control (MiniMol heads refit on train_val, where exposure is
certain). The control gap is large, so the probe is sensitive; ADMET-AI's gap is approximately
zero, so its TDC-test numbers carry no detectable memorisation of train_val.

Accordingly this table does NOT discount ADMET-AI's wins as memorisation. It records the exposure
of each arm, and the audit's measured gap, so the reader can weigh provenance against evidence.
The one caveat the audit cannot retire is a model trained on the full dataset including test:
that shows no gap either, and is argued from absolute level in the report.

A comparison counts as resolved only if the paired bootstrap 95% interval for the difference
excludes zero. Everything else is reported as unresolved, with the reason.
"""
import csv
import json
from collections import defaultdict
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
MODELS = ("minimol", "admet_ai", "deeppk")
EXPOSURE_SHORT = {
    "minimol": "heads fit here on TDC train_val only; test held out",
    "admet_ai": "authors trained on TDC ADMET group; audited train/test gap ~0",
    "deeppk": "trained on data overlapping TDC test sets; per-endpoint overlap measured in s35",
}
# Lower n than this cannot support a claim about an endpoint even if an interval excludes zero.
MIN_N = 10


def load(path):
    return list(csv.DictReader(path.open(), delimiter="\t"))


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _load_overlap():
    """s35's measured overlap, so the provenance text states a number instead of a disclaimer."""
    ov, clean = {}, {}
    f = OUT / "deeppk_training_overlap.tsv"
    if f.exists():
        for r in csv.DictReader(f.open(), delimiter="\t"):
            try:
                ov[r["tdc_endpoint"]] = float(r["pct_overlap_loose"])
            except (ValueError, KeyError):
                pass
    f = OUT / "deeppk_clean_subset_metrics.tsv"
    if f.exists():
        clean = {r["tdc_endpoint"]: r for r in csv.DictReader(f.open(), delimiter="\t")}
    return ov, clean


HIGH_OVERLAP = 40.0  # above this, a reported margin is materially a memory test
OVERLAP, CLEAN = {}, {}


def main():
    global OVERLAP, CLEAN
    OVERLAP, CLEAN = _load_overlap()
    cross = {r["tdc_endpoint"]: r for r in load(OUT / "endpoint_crosswalk.tsv")}
    metrics = load(OUT / "admet_three_way_metrics.tsv")
    boots = load(OUT / "admet_paired_bootstrap.tsv")

    by_ep = defaultdict(dict)
    for r in metrics:
        by_ep[r["endpoint"]][r["model"]] = r

    boot_by_ep = defaultdict(list)
    for b in boots:
        boot_by_ep[b["endpoint"]].append(b)

    rows = []
    for ep, per_model in by_ep.items():
        base = ep.replace("__ge3h_binary", "")
        cw = cross.get(base, {})
        task = per_model[MODELS[0]]["task"]
        binary = task == "classification"
        metric_name = "AUROC" if binary else "MAE"

        scored = {m: r for m, r in per_model.items() if r["status"] == "scored"}
        ns = {m: int(r["n_scored"]) for m, r in per_model.items()}
        n_common = max(int(r["n_three_way_intersection"]) for r in per_model.values())

        # primary metric, oriented so that higher is always better
        val = {}
        for m, r in scored.items():
            v = fnum(r["AUROC"]) if binary else fnum(r["MAE"])
            if v is not None:
                val[m] = v if binary else -v

        # Robustness cross-check for regression. Deep-PK emits occasional numerically invalid
        # values (see s21_deeppk_output_sanity.py); a single one of them can dominate a mean
        # absolute error and reverse the ranking. Where the MAE ranking and the median-absolute-
        # error ranking disagree, the endpoint is flagged rather than decided on the mean alone.
        robust = {}
        if not binary:
            for m, r in scored.items():
                v = fnum(r["median_AE"])
                if v is not None:
                    robust[m] = -v
        best_robust = max(robust, key=robust.get) if robust else None

        missing = [m for m in MODELS if m not in scored]
        best = max(val, key=val.get) if val else None

        # resolved pairwise wins from the paired bootstrap
        beats = defaultdict(set)
        resolved_pairs, unresolved_pairs = [], []
        for b in boot_by_ep.get(ep, []):
            a, c = b["model_a"], b["model_b"]
            if b["resolved"] == "yes":
                d = fnum(b["diff_a_minus_b"])
                (beats[a] if d > 0 else beats[c]).add(c if d > 0 else a)
                resolved_pairs.append(f"{a}>{c}" if d > 0 else f"{c}>{a}")
            else:
                unresolved_pairs.append(f"{a}~{c}")

        others = set(scored) - {best} if best else set()
        swept = bool(best) and others and others <= beats.get(best, set())

        # verdict
        if not val:
            verdict, support, why = "none_scored", "none", "no model produced scores for this endpoint"
        elif len(scored) < 3:
            verdict = "incomplete_three_way"
            support = best if swept else "unresolved"
            why = (f"only {len(scored)}/3 models scored ("
                   f"missing: {', '.join(missing)}); "
                   f"{cw.get('note','')[:80]}")
        elif n_common < MIN_N:
            verdict, support = "underpowered", "unresolved"
            why = (f"only {n_common} compounds in the three-way intersection; "
                   f"below the {MIN_N}-compound floor, no margin is interpretable")
        elif swept:
            verdict = "resolved"
            support = best
            why = (f"{best} beats both others with bootstrap intervals excluding zero "
                   f"({'; '.join(resolved_pairs)})")
            if best == "admet_ai":
                why += ("; trained on this benchmark by its authors, but the overlap audit finds "
                        "no train/test gap, so no memorisation of train_val is detectable")
            elif best == "deeppk":
                ov = OVERLAP.get(ep)
                if ov is None:
                    why += "; training overlap with TDC not measurable for this endpoint"
                elif ov >= HIGH_OVERLAP:
                    why += (f"; but s35 measures {ov:.1f}% of this test set inside Deep-PK's own "
                            f"published training data, so the margin is partly a memory test")
                else:
                    why += (f"; and only {ov:.1f}% of this test set is in Deep-PK's published "
                            f"training data, so the margin is not explained by exposure")
        elif resolved_pairs:
            verdict, support = "partially_resolved", "unresolved"
            why = (f"some margins resolved ({'; '.join(resolved_pairs)}) but no model beats both "
                   f"others; unresolved: {', '.join(unresolved_pairs)}")
        else:
            verdict, support = "unresolved", "unresolved"
            why = (f"every paired interval spans zero at n={n_common}; "
                   f"differences are within sampling noise")

        # A mean-driven verdict that the median contradicts is downgraded, not reported as fact.
        robust_flag = ""
        if not binary and best_robust and best and best_robust != best:
            robust_flag = (f"MEAN/MEDIAN DISAGREE: lowest MAE is {best} but lowest median "
                           f"absolute error is {best_robust}; the mean is being driven by a few "
                           f"extreme errors, see deeppk_output_sanity.tsv")
            if support not in ("unresolved", "none"):
                verdict += "_but_not_robust"
                support = "unresolved"
                why += f"; downgraded: {robust_flag}"

        # provenance reading, qualified by what the overlap audit actually measured
        if support == "admet_ai":
            clean_note = ("trained on this benchmark; audited train/test gap ~0 against a control "
                          "gap of +0.12 AUROC, so the win is not explained by train_val exposure")
        elif support == "deeppk":
            ov, cl = OVERLAP.get(ep), CLEAN.get(ep)
            if ov is None:
                clean_note = "overlap with Deep-PK's training data not measurable for this endpoint"
            elif cl and cl.get("best_clean") == "deeppk":
                # The clean-subset CI is only computed when the winner changes, so a surviving win
                # carries no interval; qualify it by how many molecules are left instead.
                n = int(cl["n_clean"])
                clean_note = (f"{ov:.1f}% of this test set is in Deep-PK's training data, but the "
                              f"win survives on the {n} molecules it did not train on"
                              + ("" if n >= 50 else f" - though {n} molecules is thin support"))
            elif cl and cl.get("best_clean") not in (None, "", "NA", "deeppk"):
                clean_note = (f"{ov:.1f}% of this test set is in Deep-PK's training data; on the "
                              f"{cl['n_clean']} clean molecules the lead passes to "
                              f"{cl['best_clean']}, so do not act on this margin")
            else:
                clean_note = (f"{ov:.1f}% of this test set is in Deep-PK's training data; too few "
                              f"clean molecules remain to rescore, so the margin is unverifiable")
        elif support == "minimol":
            clean_note = "held-out arm wins outright; provenance is fully known for this result"
        else:
            clean_note = ""

        rows.append(dict(
            endpoint=ep,
            task=task,
            unit=cw.get("tdc_unit", "-"),
            deeppk_status=per_model[MODELS[0]]["deeppk_status"],
            metric=metric_name,
            n_compounds_three_way=n_common,
            n_minimol=ns.get("minimol", 0), n_admet_ai=ns.get("admet_ai", 0),
            n_deeppk=ns.get("deeppk", 0),
            minimol=per_model["minimol"].get("AUROC" if binary else "MAE", "NA"),
            admet_ai=per_model["admet_ai"].get("AUROC" if binary else "MAE", "NA"),
            deeppk=per_model["deeppk"].get("AUROC" if binary else "MAE", "NA"),
            best_by_metric=best or "NA",
            best_by_median_AE=best_robust or "NA",
            robust_check=robust_flag or ("consistent with median" if not binary else "NA"),
            verdict=verdict,
            evidence_supports=support,
            why=why,
            contamination_note=clean_note,
            exposure_minimol=EXPOSURE_SHORT["minimol"],
            exposure_admet_ai=EXPOSURE_SHORT["admet_ai"],
            exposure_deeppk=EXPOSURE_SHORT["deeppk"],
        ))

    order = [r["tdc_endpoint"] for r in load(OUT / "endpoint_crosswalk.tsv")]
    rows.sort(key=lambda r: (order.index(r["endpoint"].replace("__ge3h_binary", "")),
                             r["endpoint"].endswith("__ge3h_binary")))

    out = OUT / "admet_endpoint_decisions.tsv"
    cols = list(rows[0])
    with out.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")

    tally = defaultdict(int)
    for r in rows:
        tally[r["evidence_supports"]] += 1
    (OUT / "s17_decisions.json").write_text(json.dumps(
        {"n_endpoints": len(rows), "supports_tally": dict(tally), "min_n": MIN_N}, indent=2) + "\n")
    print(f"wrote {out} ({len(rows)} endpoint rows)")
    for k, v in sorted(tally.items()):
        print(f"  evidence_supports={k}: {v}")


if __name__ == "__main__":
    main()
