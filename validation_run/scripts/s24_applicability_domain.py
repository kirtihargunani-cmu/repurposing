#!/usr/bin/env python
"""Applicability domain: do the validation accuracies in s15/s17 actually apply to OUR compounds?

The three-way comparison measures accuracy on TDC test molecules. The production ranking scores a
different set of 278 chemical entities. An accuracy figure transfers only to compounds that sit
inside the chemical space it was measured on - the standard "applicability domain" / "distance to
model" argument (Sheridan et al., J Chem Inf Model 2004; Tetko et al. 2008).

Two things are measured per production endpoint:

  1. DIRECT COVERAGE. How many of our 278 compounds are themselves in the TDC test split for that
     endpoint, i.e. have a measured value we scored the models against. This is the strongest
     statement available: not "a similar molecule was predicted well" but "this molecule was".
  2. NEAREST-NEIGHBOUR SIMILARITY. For the rest, max ECFP4 Tanimoto to the endpoint's test
     molecules. 0.4 is used as the in-domain cutoff, which is a conventional choice rather than a
     derived one and is reported as such; the full distribution is written out so another cutoff
     can be applied without rerunning.

Train_val membership is reported separately. A production compound in TDC train_val was seen in
training by MiniMol (heads fit here) and by ADMET-AI (authors trained on these splits), so a good
prediction for it is not evidence of generalisation.

Outputs: applicability_domain.tsv (per endpoint), applicability_domain_compounds.tsv (per
compound x endpoint), s24_applicability_domain.json.
"""
import csv
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")
RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
IN_DOMAIN_CUTOFF = 0.40

# production ADMET column -> TDC endpoint key used in the validation tables
PROD_TO_TDC = {
    "hERG": "herg",
    "DILI": "dili",
    "AMES": "ames",
    "BBB_Martins": "bbb_martins",
    "Bioavailability_Ma": "bioavailability_ma",
    "CYP3A4_Veith": "cyp3a4_veith",
    "Pgp_Broccatelli": "pgp_broccatelli",
    "ClinTox": None,  # not in the TDC ADMET Benchmark Group; never validated in this run
    "Half_Life_Obach": "half_life_obach",
    "Clearance_Hepatocyte_AZ": "clearance_hepatocyte_az",
    "Solubility_AqSolDB": "solubility_aqsoldb",
    "Lipophilicity_AstraZeneca": "lipophilicity_astrazeneca",
    "PPBR_AZ": "ppbr_az",
    "VDss_Lombardo": "vdss_lombardo",
}

GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fp(smiles):
    m = Chem.MolFromSmiles(smiles)
    return GEN.GetFingerprint(m) if m is not None else None


def main():
    # --- our compounds: the distinct chemical entities behind the 1,497 ranked rows ---
    ranked = list(csv.DictReader((OUT / "ranked_rows_with_admet.tsv").open(), delimiter="\t"))
    n_rows_for_pert = defaultdict(int)
    for r in ranked:
        n_rows_for_pert[r["pert_id"]] += 1

    ours = {}
    for r in csv.DictReader((OUT / "chemical_identity.tsv").open(), delimiter="\t"):
        smi = (r.get("model_smiles") or r.get("original_smiles") or "").strip()
        if not smi or r["pert_id"] not in n_rows_for_pert:
            continue
        f = fp(smi)
        if f is None:
            continue
        ours[r["pert_id"]] = dict(name=r["cmap_name"], smiles=smi, fp=f,
                                  ik=(r.get("rederived_inchi_key") or r.get("source_inchi_key") or "").strip(),
                                  n_ranked_rows=n_rows_for_pert[r["pert_id"]])
    print(f"production compounds with a usable structure: {len(ours)} "
          f"(covering {sum(v['n_ranked_rows'] for v in ours.values())} of {len(ranked)} ranked rows)")

    # --- TDC molecules by endpoint and split ---
    by_ep = defaultdict(lambda: defaultdict(dict))  # ep -> split -> inchikey -> smiles
    for r in csv.DictReader((OUT / "minimol" / "molecules_tdc.tsv").open(), delimiter="\t"):
        by_ep[r["endpoint"]][r["split"]][r["rdkit_inchikey"]] = r["canonical_smiles"]

    fp_cache = {}
    per_ep, per_cmpd = [], []
    for prod, ep in PROD_TO_TDC.items():
        if ep is None:
            per_ep.append(dict(production_column=prod, tdc_endpoint="NONE", n_test="NA",
                               n_ours=len(ours), n_ours_in_test="NA", n_ours_in_train_val="NA",
                               median_nn_tanimoto="NA", frac_in_domain="NA",
                               verdict="NOT VALIDATED: no counterpart in the TDC ADMET Benchmark "
                                       "Group, so this column has no measured accuracy from this run"))
            continue
        test = by_ep.get(ep, {}).get("test", {})
        trval = by_ep.get(ep, {}).get("train_val", {})
        if not test:
            per_ep.append(dict(production_column=prod, tdc_endpoint=ep, n_test=0, n_ours=len(ours),
                               n_ours_in_test="NA", n_ours_in_train_val="NA",
                               median_nn_tanimoto="NA", frac_in_domain="NA",
                               verdict="no TDC test molecules found"))
            continue
        ref_fps, ref_iks = [], []
        for ik, smi in test.items():
            if ik not in fp_cache:
                fp_cache[ik] = fp(smi)
            if fp_cache[ik] is not None:
                ref_fps.append(fp_cache[ik])
                ref_iks.append(ik)

        nns, n_in_test, n_in_trval = [], 0, 0
        for pid, c in ours.items():
            in_test = c["ik"] in test
            in_trval = c["ik"] in trval
            n_in_test += in_test
            n_in_trval += in_trval
            sims = DataStructs.BulkTanimotoSimilarity(c["fp"], ref_fps)
            best = max(range(len(sims)), key=lambda i: sims[i])
            nns.append(sims[best])
            per_cmpd.append(dict(
                pert_id=pid, compound=c["name"], n_ranked_rows=c["n_ranked_rows"],
                production_column=prod, tdc_endpoint=ep,
                in_tdc_test="yes" if in_test else "no",
                in_tdc_train_val="yes" if in_trval else "no",
                nn_tanimoto_to_tdc_test=f"{sims[best]:.3f}",
                nn_test_molecule=ref_iks[best],
                in_domain="yes" if sims[best] >= IN_DOMAIN_CUTOFF else "no"))

        frac_in = sum(1 for v in nns if v >= IN_DOMAIN_CUTOFF) / len(nns)
        per_ep.append(dict(
            production_column=prod, tdc_endpoint=ep, n_test=len(ref_fps), n_ours=len(ours),
            n_ours_in_test=n_in_test, n_ours_in_train_val=n_in_trval,
            median_nn_tanimoto=f"{st.median(nns):.3f}", frac_in_domain=f"{frac_in:.3f}",
            verdict=("measured directly on %d of our compounds" % n_in_test) if n_in_test
                    else "no direct measurement on our compounds; transfer rests on similarity"))

    def write(path, rows, cols):
        with path.open("w") as f:
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"wrote {path} ({len(rows)} rows)")

    write(OUT / "applicability_domain.tsv", per_ep,
          ["production_column", "tdc_endpoint", "n_test", "n_ours", "n_ours_in_test",
           "n_ours_in_train_val", "median_nn_tanimoto", "frac_in_domain", "verdict"])
    write(OUT / "applicability_domain_compounds.tsv", per_cmpd,
          ["pert_id", "compound", "n_ranked_rows", "production_column", "tdc_endpoint",
           "in_tdc_test", "in_tdc_train_val", "nn_tanimoto_to_tdc_test", "nn_test_molecule",
           "in_domain"])

    scored = [r for r in per_ep if r["frac_in_domain"] != "NA"]
    summary = dict(
        n_production_columns=len(PROD_TO_TDC),
        n_production_columns_validated=len(scored),
        n_production_columns_never_validated=len(PROD_TO_TDC) - len(scored),
        never_validated=[k for k, v in PROD_TO_TDC.items() if v is None],
        n_production_compounds=len(ours),
        in_domain_cutoff=IN_DOMAIN_CUTOFF,
        in_domain_cutoff_note="conventional ECFP4 Tanimoto cutoff, not derived from these data",
        median_frac_in_domain=round(st.median(float(r["frac_in_domain"]) for r in scored), 3),
        endpoints_with_zero_direct_measurement=[r["production_column"] for r in scored
                                                if r["n_ours_in_test"] == 0],
        max_direct_measurement=max((r["n_ours_in_test"], r["production_column"]) for r in scored),
    )
    (OUT / "s24_applicability_domain.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
