#!/usr/bin/env python
"""SPEC step 3.2: parse cached Deep-PK responses into long format, reconciling by exact identity.

Responses come back keyed by POSITIONAL index, so the submitted order recorded in
`input_order.tsv` is the only link back to our entity IDs. Position alone is not trusted: the
SMILES the service echoes is re-canonicalised with RDKit and its InChIKey compared with the
InChIKey of what we submitted. Any row whose identity does not reconcile is kept and marked
rather than dropped.

Also verifies the polarity rule the crosswalk depends on: for every classification field,
`Probability` must be P(named positive class), i.e. the returned label must flip exactly at 0.5.
Violations are reported, not silently accepted.

Needs RDKit; run with an env that has it (e.g. /home/kirti/miniforge3/envs/admetai/bin/python).

Usage:
  python s13_deeppk_parse.py --batch panel277 [--batch tdc_ames ...]
"""
import argparse
import csv
import json
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

RUN = Path(__file__).resolve().parents[1]
CACHE = RUN / "outputs" / "deeppk"

# label -> which side of 0.5 the probability must fall on, for the polarity check.
# Probability is asserted to be P(positive class); these are the NEGATIVE-class labels.
NEG_LABELS = {"safe", "non-inhibitor", "non-substrate", "non-penetrable", "non-bioavailable",
              "not bioavailable", "non-absorbed", "half-life < 3hs", "non-toxic", "non-blocker",
              "non-corrosive", "non-sensitiser", "non-carcinogen"}


def ikey(smi):
    m = Chem.MolFromSmiles(smi) if smi else None
    return Chem.MolToInchiKey(m) if m is not None else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", action="append", required=True)
    ap.add_argument("--out", type=Path, default=RUN / "outputs" / "deeppk_predictions_long.tsv")
    a = ap.parse_args()

    rows, polarity_issues, identity_issues = [], [], []
    for b in a.batch:
        d = CACHE / b
        res = json.loads((d / "result.raw.json").read_text())
        order = list(csv.DictReader((d / "input_order.tsv").open(), delimiter="\t"))
        state = json.loads((d / "state.json").read_text())
        for idx_s, mol in res.items():
            i = int(idx_s)
            submitted = order[i] if i < len(order) else None
            sub_smi = submitted["smiles"] if submitted else None
            ret_smi = mol.get("SMILES")
            sk, rk = ikey(sub_smi), ikey(ret_smi)
            if sk is None or rk is None:
                status = "unparseable_structure"
            elif sk == rk:
                status = "identity_ok"
            elif sk.split("-")[0] == rk.split("-")[0]:
                status = "connectivity_only"      # stereo/charge changed by the service
            else:
                status = "identity_mismatch"
            if status != "identity_ok":
                identity_issues.append((b, i, submitted["id"] if submitted else None,
                                        sub_smi, ret_smi, status))

            for k, v in mol.items():
                if not k.endswith("] Predictions"):
                    continue
                field = k[: -len(" Predictions")]
                prob = mol.get(field + " Probability")
                interp = mol.get(field + " Interpretation")
                task = "classification" if isinstance(v, str) else "regression"
                if task == "classification" and isinstance(prob, (int, float)):
                    lab = str(v).strip().lower()
                    neg = lab in NEG_LABELS
                    if neg and prob >= 0.5:
                        polarity_issues.append((b, i, field, v, prob, "neg label but p>=0.5"))
                    if (not neg) and prob < 0.5:
                        polarity_issues.append((b, i, field, v, prob, "pos label but p<0.5"))
                rows.append(dict(
                    batch=b, job_id=state.get("job_id"), submitted_index=i,
                    entity_id=submitted["id"] if submitted else "NA",
                    submitted_smiles=sub_smi or "NA", returned_smiles=ret_smi or "NA",
                    submitted_inchikey=sk or "NA", returned_inchikey=rk or "NA",
                    identity_status=status, deeppk_field=field, task=task,
                    prediction=v, probability=prob if prob is not None else "NA",
                    interpretation=interp if interp is not None else "NA"))

    cols = list(rows[0])
    with a.out.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]).replace("\t", " ").replace("\n", " ") for c in cols) + "\n")
    print(f"wrote {a.out.name}: {len(rows)} rows")
    print(f"identity: {len(identity_issues)} rows not exact-matching "
          f"({len({i[1] for i in identity_issues})} molecules)")
    for x in identity_issues[:10]:
        print("   ", x)
    print(f"polarity violations: {len(polarity_issues)}")
    for x in polarity_issues[:10]:
        print("   ", x)
    if not polarity_issues:
        print("   none - Probability is P(named positive class) in every classification field")

    summary = {"batches": a.batch, "rows": len(rows),
               "identity_issues": len(identity_issues),
               "identity_issue_examples": identity_issues[:50],
               "polarity_violations": len(polarity_issues),
               "polarity_examples": polarity_issues[:50]}
    (RUN / "outputs" / "deeppk_parse_audit.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
