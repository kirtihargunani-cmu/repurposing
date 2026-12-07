#!/usr/bin/env python
"""SPEC step 3.8: sanity of Deep-PK's numeric outputs.

Written because a mean error can be destroyed by a single broken value, and Deep-PK emits some.
On the lipophilicity endpoint its MAE is 16.72 while its MEDIAN absolute error is 0.135 - the best
of the three models. The mean is not measuring accuracy there; it is measuring a few numerically
invalid outputs. Reporting only the mean would have said the opposite of the truth.

Two independent problems are counted per regression field:

  numeric blow-ups   |value| > 1e6, i.e. values that cannot be a physical prediction at all
                     (observed down to -5.2e26 for log D).
  range violations   values outside the physically possible range for that quantity, where such a
                     range exists - percent plasma protein binding below 0% or above 100%, a
                     probability outside [0,1].

Molecules with such outputs are NOT dropped from the evaluation: they are a real property of the
predictor, and hiding them would flatter it. They are counted here so that every mean-based number
in the comparison can be read next to how many invalid values fed it.
"""
import csv
import json
from collections import defaultdict
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
BLOWUP = 1e6

# field -> (low, high, what the bound means). Only physically necessary bounds are asserted.
PHYSICAL_RANGE = {
    "[Distribution/Plasma Protein Binding]": (0.0, 100.0, "percent bound"),
    "[Absorption/Human Oral Bioavailability 20%]": (0.0, 1.0, "probability"),
}


def main():
    f = OUT / "deeppk_predictions_long.tsv"
    vals = defaultdict(list)
    nonnumeric = defaultdict(int)
    for r in csv.DictReader(f.open(), delimiter="\t"):
        if r["task"] == "classification":
            continue
        try:
            vals[r["deeppk_field"]].append(float(r["prediction"]))
        except (ValueError, TypeError):
            nonnumeric[r["deeppk_field"]] += 1

    rows = []
    for field in sorted(vals):
        v = vals[field]
        blow = [x for x in v if abs(x) > BLOWUP]
        lo, hi, what = PHYSICAL_RANGE.get(field, (None, None, ""))
        if lo is None:
            viol = []
        else:
            viol = [x for x in v if x < lo or x > hi]
        rows.append(dict(
            deeppk_field=field, n_values=len(v), n_nonnumeric=nonnumeric.get(field, 0),
            n_blowups=len(blow), pct_blowups=f"{100 * len(blow) / max(len(v), 1):.3f}",
            most_extreme=f"{min(v + [0], key=abs) if not v else min(v, key=lambda x: -abs(x)):.6g}",
            physical_range=f"[{lo},{hi}] {what}" if lo is not None else "none asserted",
            n_range_violations=len(viol),
            pct_range_violations=f"{100 * len(viol) / max(len(v), 1):.3f}" if lo is not None else "NA",
        ))

    out = OUT / "deeppk_output_sanity.tsv"
    cols = list(rows[0])
    with out.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    tot_blow = sum(r["n_blowups"] for r in rows)
    affected = [r["deeppk_field"] for r in rows if r["n_blowups"]]
    (OUT / "s21_output_sanity.json").write_text(json.dumps({
        "blowup_threshold_abs": BLOWUP,
        "total_blowup_values": tot_blow,
        "regression_fields_affected": len(affected),
        "fields_affected": affected,
        "policy": "invalid values are counted, never silently dropped; mean-based metrics are "
                  "reported alongside median-based ones wherever they disagree",
    }, indent=2) + "\n")
    print(f"wrote {out} ({len(rows)} regression fields)")
    print(f"  numeric blow-ups: {tot_blow} values across {len(affected)} fields")
    for r in rows:
        if r["n_blowups"] or r["n_range_violations"]:
            print(f"  {r['deeppk_field']:48s} blowups={r['n_blowups']:3d} "
                  f"range_viol={r['n_range_violations']}")


if __name__ == "__main__":
    main()
