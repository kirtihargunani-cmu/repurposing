#!/usr/bin/env python
"""Featurise molecules with MiniMol (512-dim), for our ranked compounds and for TDC ADMET.

Why MiniMol at all: it is a FEATURISER, not a predictor - `Minimol()(smiles)` returns 512-dim
tensors and no task heads ship with it. That is the point. Training the heads ourselves is the
only way to obtain the three things ADMET-AI leaves empty in the spec schema:
calibrated_probability, interval_lower/upper, and - most important - a per-compound record of
whether the molecule was in that endpoint's TRAINING split.

That last one matters here specifically. Two independent audits report that MiniMol's published
TDC numbers involve overlap between its pretraining corpus and the TDC test sets, and 248 of our
277 compounds are Tanimoto-identical to a DrugBank reference molecule. So a headline leaderboard
number cannot be carried over to our compounds. We measure the overlap on OUR set instead.

Features are keyed by canonical SMILES and shared between our compounds and the TDC molecules,
so a molecule appearing in both is embedded exactly once and the memorisation check is exact.

Usage:
  python s9_minimol_features.py --what compounds
  python s9_minimol_features.py --what tdc --limit-datasets 3   # smoke test
  python s9_minimol_features.py --what both
"""
import argparse
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs" / "minimol"
TDC_DIR = RUN / "cache" / "tdc"

# The 22 TDC ADMET Benchmark Group tasks.
ADMET_TASKS = [
    "caco2_wang", "bioavailability_ma", "lipophilicity_astrazeneca", "solubility_aqsoldb",
    "hia_hou", "pgp_broccatelli", "bbb_martins", "ppbr_az", "vdss_lombardo",
    "cyp2c9_veith", "cyp2d6_veith", "cyp3a4_veith",
    "cyp2c9_substrate_carbonmangels", "cyp2d6_substrate_carbonmangels",
    "cyp3a4_substrate_carbonmangels",
    "half_life_obach", "clearance_hepatocyte_az", "clearance_microsome_az",
    "ld50_zhu", "herg", "ames", "dili",
]


def canon(smiles):
    """Canonical isomeric SMILES + InChIKey, or (None, None) if RDKit cannot parse it."""
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None, None
    return Chem.MolToSmiles(m), Chem.MolToInchiKey(m)


def collect_compounds():
    """Our ranked compounds, keyed by the InChIKey step 1 re-derived and verified."""
    c = pd.read_csv(RUN / "outputs/chemical_identity.tsv", sep="\t")
    c = c[c.model_smiles.notna()].copy()
    recs = []
    for _, r in c.iterrows():
        cs, ik = canon(r.model_smiles)
        if cs is None:
            continue
        recs.append({"source": "ranked_compound", "pert_id": r.pert_id,
                     "cmap_name": r.cmap_name, "chemical_entity_id": r.rederived_inchi_key,
                     "canonical_smiles": cs, "rdkit_inchikey": ik})
    return pd.DataFrame(recs)


def collect_tdc(limit=None):
    """Every molecule in every split of the TDC ADMET group, with its split label.

    get(name) returns train_val + test for the official benchmark split. We record which
    split each molecule sits in so a later step can state, per endpoint, whether one of our
    compounds was trained on - rather than inferring it from a similarity score.
    """
    from tdc.benchmark_group import admet_group
    TDC_DIR.mkdir(parents=True, exist_ok=True)
    g = admet_group(path=str(TDC_DIR))
    tasks = ADMET_TASKS[:limit] if limit else ADMET_TASKS
    recs = []
    for name in tasks:
        b = g.get(name)
        for split in ("train_val", "test"):
            df = b[split]
            for _, r in df.iterrows():
                cs, ik = canon(r["Drug"])
                if cs is None:
                    continue
                recs.append({"source": "tdc", "endpoint": name, "split": split,
                             "tdc_drug_id": r["Drug_ID"], "y": r["Y"],
                             "canonical_smiles": cs, "rdkit_inchikey": ik})
        print(f"  {name}: {len(b['train_val'])} train_val + {len(b['test'])} test", flush=True)
    return pd.DataFrame(recs)


def featurise(smiles_list, batch=256):
    from minimol import Minimol
    model = Minimol()
    feats, t0 = [], time.time()
    for i in range(0, len(smiles_list), batch):
        chunk = smiles_list[i:i + batch]
        feats.extend(model(chunk))
        el = time.time() - t0
        done = min(i + batch, len(smiles_list))
        print(f"  featurised {done}/{len(smiles_list)}  {el:.0f}s elapsed, "
              f"{el / done * len(smiles_list):.0f}s projected", flush=True)
    return np.stack([f.numpy() for f in feats]).astype(np.float32)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--what", default="both", choices=["compounds", "tdc", "both"])
    ap.add_argument("--limit-datasets", type=int, default=None)
    ap.add_argument("--batch", type=int, default=256)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    frames = []
    if a.what in ("compounds", "both"):
        print("collecting ranked compounds...", flush=True)
        cdf = collect_compounds()
        cdf.to_csv(OUT / "molecules_compounds.tsv", sep="\t", index=False)
        print(f"  {len(cdf)} compounds", flush=True)
        frames.append(cdf[["canonical_smiles"]])
    if a.what in ("tdc", "both"):
        print("collecting TDC ADMET group...", flush=True)
        tdf = collect_tdc(a.limit_datasets)
        tdf.to_csv(OUT / "molecules_tdc.tsv", sep="\t", index=False)
        print(f"  {len(tdf)} TDC rows, {tdf.canonical_smiles.nunique()} unique molecules",
              flush=True)
        frames.append(tdf[["canonical_smiles"]])

    # One shared embedding table: a molecule in both sets is embedded exactly once, so the
    # train-membership check later is an identity match, not a similarity threshold.
    uniq = pd.concat(frames).canonical_smiles.drop_duplicates().tolist()
    print(f"featurising {len(uniq)} unique molecules with MiniMol...", flush=True)
    X = featurise(uniq, a.batch)
    np.savez_compressed(OUT / "minimol_features.npz",
                        smiles=np.array(uniq, dtype=object), X=X)

    meta = {"step": "s9_minimol_features",
            "run_at": datetime.now(timezone.utc).isoformat(),
            "what": a.what, "n_unique_molecules": len(uniq),
            "feature_dim": int(X.shape[1]), "model": "minimol 1.3.5 (GINE, 512-dim)",
            "note": ("MiniMol ships no prediction heads; these are embeddings only. "
                     "Heads are trained in s10 on the official TDC benchmark splits so that "
                     "calibration, intervals and train-set membership can be reported.")}
    (OUT / "s9_features.json").write_text(json.dumps(meta, indent=2))
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
