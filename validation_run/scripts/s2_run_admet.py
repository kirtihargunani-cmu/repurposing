#!/usr/bin/env python
"""SPEC step 2: run ADMET-AI on every resolved ranked compound, keeping uncertainty honest.

One prediction per distinct chemical entity (not per cohort): ADMET-AI is a molecule-level
2D model, so a cohort-specific ADMET number would be a fiction. The drug-level result is
mapped back to all 1,497 ranked rows in step 3.

What this records, and what it refuses to record:
  * Ensemble spread. The installed release holds two 5-member Chemprop ensembles. The shipped
    API averages the members before returning; this script keeps the per-member stack so the
    standard deviation across members is reported. That spread is MODEL DISAGREEMENT. It is
    not a confidence interval and does not capture error, so interval_lower/upper/level stay
    empty and uncertainty_method names what was actually computed.
  * calibrated_probability stays EMPTY for every endpoint: no calibration was evaluated here,
    so a classifier score is reported as a model score and nothing more.
  * applicability. Tanimoto nearest-neighbour similarity is computed against the DrugBank
    approved reference set that ships with the package. That is a REFERENCE-set similarity,
    not the training set, so it cannot establish training-domain coverage, and the status
    column says so.
  * DrugBank percentiles are kept because the package computes them, labelled as a reference
    population percentile. A percentile is not a confidence and not a probability of success.
  * Physicochemical properties are RDKit descriptors, not model predictions, and are marked
    with their own task type and no uncertainty.

Outputs (validation_run/outputs/):
  admet_raw.csv                  the package's own wide output, preserved unchanged
  admet_predictions_long.tsv     one row per chemical entity x endpoint, spec columns
  s2_run.json                    environment, checkpoint hashes, counts, endpoint inventory
"""
import hashlib
import json
import platform
import sys
import uuid
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import torch

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
INP = RUN / "inputs"
OUT.mkdir(parents=True, exist_ok=True)
INP.mkdir(parents=True, exist_ok=True)

PKG = Path("/home/kirti/miniforge3/envs/admetai/lib/python3.11/site-packages/admet_ai")
MODELS = PKG / "resources/models"
ADMET_INFO = PKG / "resources/data/admet.csv"
RUN_ID = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid.uuid4().hex[:8]


def ensemble_hashes():
    """SHA-256 of every checkpoint, plus one combined hash per ensemble."""
    out = {}
    for d in sorted(MODELS.iterdir()):
        if not d.is_dir():
            continue
        members = {}
        h = hashlib.sha256()
        for f in sorted(d.glob("*.pt")):
            digest = hashlib.sha256(f.read_bytes()).hexdigest()
            members[f.name] = digest
            h.update(bytes.fromhex(digest))
        out[d.name] = {"members": members, "ensemble_sha256": h.hexdigest(), "n_members": len(members)}
    return out


def build_inputs():
    """One row per distinct chemical entity, carrying every source record that maps to it."""
    ident = pd.read_csv(OUT / "chemical_identity.tsv", sep="\t").fillna("")
    have = ident[ident.model_smiles != ""].copy()
    missing = ident[ident.model_smiles == ""]

    # Entity key: the re-derived InChIKey where it was obtained, else the source key, so the one
    # record whose stereochemistry could not be confirmed is still predicted and stays traceable.
    have["chemical_entity_id"] = np.where(
        have.rederived_inchi_key != "", have.rederived_inchi_key, have.source_inchi_key)

    # Collapse to distinct entities. Verify each group really is one structure before collapsing.
    groups = []
    for eid, g in have.groupby("chemical_entity_id"):
        smis = sorted(set(g.model_smiles))
        if len(smis) != 1:
            raise SystemExit(f"entity {eid} maps to {len(smis)} distinct SMILES: {smis}")
        groups.append({
            "chemical_entity_id": eid,
            "smiles": smis[0],
            "n_source_records": len(g),
            "pert_ids": "|".join(sorted(g.pert_id)),
            "cmap_names": "|".join(sorted(set(g.cmap_name))),
            "identity_status": "|".join(sorted(set(g.identity_status))),
        })
    ent = pd.DataFrame(groups).sort_values("chemical_entity_id").reset_index(drop=True)
    ent.to_csv(INP / "admet_resolved.csv", index=False)
    print(f"{len(ident)} source records -> {len(ent)} distinct chemical entities "
          f"({len(missing)} without a structure)", file=sys.stderr)
    return ent, missing


def predict_with_members(smiles):
    """ADMETModel.predict, with the per-member predictions captured before averaging."""
    from admet_ai import ADMETModel
    import admet_ai.admet_model as am

    captured = {}
    original = am.ADMETModel._make_ensemble_predictions

    def patched(self, data_loader):
        pl = am.pl  # the module's own Lightning handle (lightning.pytorch); chemprop's MPNN
                    # subclasses that LightningModule, and the pytorch_lightning fork rejects it
        task_to_preds = {}
        for tasks, models in zip(self.task_lists, self.model_lists):
            with torch.inference_mode():
                trainer = pl.Trainer(logger=False, enable_checkpointing=False,
                                     enable_progress_bar=False, accelerator=self.device, devices=1)
                stack = torch.stack([
                    torch.cat(trainer.predict(model=m, dataloaders=data_loader), dim=0) for m in models
                ])  # (n_members, n_molecules, n_tasks)
                members = stack.numpy()
                mean = stack.mean(dim=0).numpy()
            for i, task in enumerate(tasks):
                task_to_preds[task] = mean[:, i]
                captured[task] = members[:, :, i]  # (n_members, n_molecules)
        return task_to_preds

    am.ADMETModel._make_ensemble_predictions = patched
    try:
        model = ADMETModel(models_dir=MODELS, include_physchem=True)
        preds = model.predict(smiles=list(smiles))
    finally:
        am.ADMETModel._make_ensemble_predictions = original
    return preds, captured


def applicability(ent):
    """Nearest-neighbour Tanimoto to the shipped DrugBank approved REFERENCE set (not the training set)."""
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")

    db = pd.read_csv(PKG / "resources/data/drugbank_approved.csv")
    smi_col = next((c for c in db.columns if c.lower() == "smiles"), None)
    if smi_col is None:
        return {e: (np.nan, "reference_set_unavailable") for e in ent.chemical_entity_id}, 0

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    ref = []
    for s in db[smi_col].dropna():
        m = Chem.MolFromSmiles(s)
        if m is not None:
            ref.append(gen.GetFingerprint(m))
    out = {}
    for eid, s in zip(ent.chemical_entity_id, ent.smiles):
        m = Chem.MolFromSmiles(s)
        if m is None or not ref:
            out[eid] = (np.nan, "not_assessed")
            continue
        sims = DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(m), ref)
        out[eid] = (float(max(sims)), "reference_set_similarity_only")
    return out, len(ref)


def main():
    ent, missing = build_inputs()
    info = pd.read_csv(ADMET_INFO)
    meta = info.set_index("id").to_dict("index")
    hashes = ensemble_hashes()
    task_to_ens = {}
    for ens, d in hashes.items():
        import torch as _t
        cols = _t.load(MODELS / ens / "model_0.pt", map_location="cpu", weights_only=False)["output_columns"]
        for c in cols:
            task_to_ens[c] = ens

    print("running ADMET-AI ...", file=sys.stderr)
    preds, members = predict_with_members(ent.smiles)
    preds.index.name = "smiles"
    preds.reset_index().to_csv(OUT / "admet_raw.csv", index=False)

    # Row order must line up with the input order; verify rather than assume.
    if list(preds.index) != list(ent.smiles):
        raise SystemExit("ADMET-AI returned rows in a different order or dropped molecules; "
                         f"{len(preds)} returned for {len(ent)} submitted")

    app, n_ref = applicability(ent)
    print(f"applicability reference set: {n_ref} molecules", file=sys.stderr)

    import admet_ai, chemprop
    model_version = f"admet-ai=={admet_ai.__version__ if hasattr(admet_ai,'__version__') else '2.0.1'}; chemprop=={chemprop.__version__}; torch=={torch.__version__}"

    rows = []
    pct_cols = {c for c in preds.columns if c.endswith("_drugbank_approved_percentile")}
    for j, (eid, smi) in enumerate(zip(ent.chemical_entity_id, ent.smiles)):
        for endpoint in preds.columns:
            if endpoint in pct_cols:
                continue
            m = meta.get(endpoint, {})
            cat = m.get("category", "")
            is_phys = cat == "Physicochemical"
            task_type = m.get("task_type", "")
            mem = members.get(endpoint)
            if mem is not None:
                vals = mem[:, j]
                mean_v, sd_v, n_mem = float(vals.mean()), float(vals.std(ddof=1)), int(vals.shape[0])
                unc = f"ensemble_sd_over_{n_mem}_members (model disagreement, not a calibrated interval)"
            else:
                mean_v, sd_v, n_mem = np.nan, np.nan, 0
                unc = ("not_applicable: rdkit descriptor, not a model prediction" if is_phys
                       else "uncertainty_not_available")

            if is_phys:
                pos_def = ""
            elif task_type == "classification":
                pos_def = (f"TDC {endpoint} positive label; exact class definition not restated in the "
                           f"installed release - see {m.get('url','')}")
            else:
                pos_def = ""

            sim, app_status = app[eid]
            rows.append({
                "chemical_entity_id": eid,
                "endpoint": endpoint,
                "task_type": ("physicochemical_descriptor" if is_phys else task_type),
                "prediction": float(preds.iloc[j][endpoint]),
                "units": m.get("units", ""),
                "transformation": "none recorded in the installed release",
                "positive_class_definition": pos_def,
                "calibrated_probability": "",
                "interval_lower": "",
                "interval_upper": "",
                "interval_level": "",
                "uncertainty_method": unc,
                "applicability_status": app_status,
                "measured_value": "",
                "measured_units": "",
                "measurement_source": "",
                "evidence_status": "not_sourced",
                "model_version": model_version,
                "checkpoint_hash": hashes.get(task_to_ens.get(endpoint, ""), {}).get("ensemble_sha256", ""),
                "run_id": RUN_ID,
                # extra columns, deliberately named so nothing passes as a calibrated quantity
                "ensemble_mean": mean_v,
                "ensemble_sd": sd_v,
                "ensemble_n_members": n_mem,
                "drugbank_reference_percentile": (
                    float(preds.iloc[j][f"{endpoint}_drugbank_approved_percentile"])
                    if f"{endpoint}_drugbank_approved_percentile" in preds.columns else np.nan),
                "nn_tanimoto_to_drugbank_reference": sim,
                "endpoint_category": cat,
                "reported_AUROC": m.get("AUROC", ""),
                "reported_R2": m.get("R^2", ""),
                "reported_MAE": m.get("MAE", ""),
                "species": m.get("species", ""),
            })

    long = pd.DataFrame(rows)
    long.to_csv(OUT / "admet_predictions_long.tsv", sep="\t", index=False)

    n_model = int((long.task_type != "physicochemical_descriptor").sum())
    run = {
        "step": "s2_run_admet",
        "run_id": RUN_ID,
        "run_at": datetime.now(timezone.utc).isoformat(),
        "model_version": model_version,
        "python": platform.python_version(),
        "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu",
        "cuda_available": torch.cuda.is_available(),
        "checkpoints": hashes,
        "entities_submitted": len(ent),
        "entities_predicted": int(preds.shape[0]),
        "source_records_without_structure": int(len(missing)),
        "endpoints_total": int(preds.shape[1] - len(pct_cols)),
        "endpoints_model": len({e for e in long[long.task_type != 'physicochemical_descriptor'].endpoint}),
        "endpoints_physchem": len({e for e in long[long.task_type == 'physicochemical_descriptor'].endpoint}),
        "long_rows": len(long),
        "model_rows": n_model,
        "nonfinite_predictions": int((~np.isfinite(long.prediction)).sum()),
        "drugbank_reference_molecules": n_ref,
        "calibration_evaluated": False,
        "notes": [
            "ensemble_sd is disagreement among 5 members; it is not a calibrated interval",
            "calibrated_probability is empty for every endpoint: no calibration was evaluated",
            "applicability is nearest-neighbour similarity to the DrugBank approved reference set, "
            "which is not the training set and does not establish training-domain coverage",
            "predictions are molecule-level; no cohort-specific ADMET is implied",
        ],
    }
    (OUT / "s2_run.json").write_text(json.dumps(run, indent=2, default=str))
    print(json.dumps({k: v for k, v in run.items() if k != "checkpoints"}, indent=2, default=str))


if __name__ == "__main__":
    main()
