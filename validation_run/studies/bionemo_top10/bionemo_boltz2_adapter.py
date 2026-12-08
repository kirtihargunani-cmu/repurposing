#!/usr/bin/env python
"""BioNeMo boltz2-nim skill contract, served by the local Boltz-2 runner.

No NGC_API_KEY exists on this host. The pinned skill requires one for BOTH the
hosted endpoint (Authorization: Bearer) and the local Docker NIM (nvcr.io
registry login plus first-run weight download), so neither NIM path is
available. Pilot section 3 permits "a pinned BioNeMo skill driving the
equivalent local tool ... if demonstrated in the trace". This module is that
bridge: it accepts the skill's documented request schema, executes it with the
same local Boltz-2 binary and settings both arms already use, and returns the
skill's documented response schema.

Pinned skill
  repo    https://github.com/NVIDIA-BioNeMo/bionemo-agent-toolkit
  commit  f53daaafc9e6292a15a1c521f46f9bf76dc082ca  (2026-12-04)
  skill   nim-skills/boltz2-nim

Request -> local YAML
  polymers[{id, molecule_type:"protein", sequence}]  ->  sequences: - protein: {id, sequence}
  ligands[{id, smiles, predict_affinity:true}]       ->  sequences: - ligand:  {id, smiles}
                                                          properties: - affinity: {binder: id}
  sampling_steps_affinity    (skill default 200)     ->  --sampling_steps_affinity    (runner 200)
  diffusion_samples_affinity (skill default 5)       ->  --diffusion_samples_affinity (runner 5)
The skill's affinity defaults and the runner's s6 SETTINGS already coincide, so
no setting is changed to fit the adapter.

Response <- local outputs
  confidence_scores           <- confidence_model_N.json : confidence_score
  affinity_pred_value         <- affinity_*.json         : affinity_pred_value
  affinity_probability_binary <- affinity_*.json         : affinity_probability_binary
  affinity_pic50              <- 6 - affinity_pred_value   (derived; see units)

Units, verified against validation_run/outputs/boltz_pilot_affinity.tsv:
  affinity_pred_value = log10(IC50 / 1 uM); predicted_IC50_uM = 10**pred_value
  (max |10**pred - IC50_uM| = 1.2e-4 over the pilot rows), hence
  pIC50 = -log10(IC50 / 1 M) = 6 - affinity_pred_value.
The skill's references/validation.md requires affinity be treated as a ranking
or triage signal, not a measured IC50. It is used here only to rank.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any

RUN = Path(__file__).resolve().parents[2]
BOLTZ = "/home/kirti/miniforge3/envs/boltz2/bin/boltz"
CACHE = Path(os.environ.get("BOLTZ_CACHE", "/home/kirti/.boltz"))

SKILL_REPO = "https://github.com/NVIDIA-BioNeMo/bionemo-agent-toolkit"
SKILL_COMMIT = "f53daaafc9e6292a15a1c521f46f9bf76dc082ca"
SKILL_NAME = "nim-skills/boltz2-nim"

# Mirrors s6_run_boltz.py SETTINGS so both arms get identical compute.
SETTINGS = dict(model="boltz2", recycling_steps=3, sampling_steps=200, diffusion_samples=3,
                max_parallel_samples=1, sampling_steps_affinity=200,
                diffusion_samples_affinity=5, use_msa_server=True, use_potentials=True)


def nim_available() -> tuple[bool, str]:
    """The skill's own credential check: bool(os.getenv('NGC_API_KEY'))."""
    if os.getenv("NGC_API_KEY") or os.getenv("NVIDIA_API_KEY"):
        return True, "credential present"
    return False, "NGC_API_KEY/NVIDIA_API_KEY absent; hosted and local Docker NIM both unavailable"


def _yaml(req: dict[str, Any]) -> str:
    """Render the skill request as a Boltz-2 input YAML."""
    lines = ["version: 1", "sequences:"]
    for p in req.get("polymers", []):
        mt = p.get("molecule_type", "protein")
        lines += [f"  - {mt}:", f"      id: {p['id']}", f"      sequence: {p['sequence']}"]
    binders = []
    for l in req.get("ligands", []):
        lines.append("  - ligand:")
        lines.append(f"      id: {l['id']}")
        if l.get("smiles"):
            lines.append(f"      smiles: '{l['smiles']}'")
        elif l.get("ccd"):
            lines.append(f"      ccd: {l['ccd']}")
        else:
            raise ValueError(f"ligand {l['id']}: need smiles or ccd")
        if l.get("predict_affinity"):
            binders.append(l["id"])
    if len(binders) > 1:
        raise ValueError("skill allows at most one affinity ligand per request")
    if binders:
        lines += ["properties:", "  - affinity:", f"      binder: {binders[0]}"]
    return "\n".join(lines) + "\n"


def job_id(req: dict[str, Any]) -> str:
    return hashlib.sha256(_yaml(req).encode()).hexdigest()[:16]


def predict(req: dict[str, Any], out_root: Path, device: str = "0",
            timeout: int = 7200) -> dict[str, Any]:
    """Execute one skill request locally; return the skill's response schema."""
    jid = job_id(req)
    jd = Path(out_root) / jid
    # Clear any partial tree from an interrupted earlier attempt. --override
    # re-runs the structure stage but leaves a half-written results directory
    # in place, and the affinity stage then dies looking for a
    # pre_affinity_*.npz the killed run never wrote. One fixed-arm job failed
    # exactly this way after its session was killed mid-prediction.
    stale = jd / f"boltz_results_{jid}"
    if stale.exists():
        shutil.rmtree(stale, ignore_errors=True)
    jd.mkdir(parents=True, exist_ok=True)
    y = jd / f"{jid}.yaml"
    y.write_text(_yaml(req))

    cmd = [BOLTZ, "predict", str(y), "--out_dir", str(jd), "--cache", str(CACHE),
           "--accelerator", "gpu", "--devices", "1",
           "--model", SETTINGS["model"],
           "--recycling_steps", str(SETTINGS["recycling_steps"]),
           "--sampling_steps", str(SETTINGS["sampling_steps"]),
           "--diffusion_samples", str(SETTINGS["diffusion_samples"]),
           "--max_parallel_samples", str(SETTINGS["max_parallel_samples"]),
           "--sampling_steps_affinity", str(req.get("sampling_steps_affinity",
                                                    SETTINGS["sampling_steps_affinity"])),
           "--diffusion_samples_affinity", str(req.get("diffusion_samples_affinity",
                                                       SETTINGS["diffusion_samples_affinity"])),
           "--use_msa_server", "--use_potentials", "--override"]
    env = {**os.environ, "CUDA_VISIBLE_DEVICES": device}
    t0 = time.time()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=timeout)
        rc, err = p.returncode, (p.stderr or p.stdout or "")
    except subprocess.TimeoutExpired:
        rc, err = -1, f"timeout after {timeout}s"
    dt = round(time.time() - t0, 1)

    resp: dict[str, Any] = {
        "job_id": jid, "seconds": dt, "device": device,
        "skill": {"repo": SKILL_REPO, "commit": SKILL_COMMIT, "name": SKILL_NAME},
        "transport": "local-boltz2", "settings": SETTINGS,
        "structures": [], "confidence_scores": [], "affinities": {},
    }
    pred = list(jd.glob(f"boltz_results_{jid}/predictions/{jid}"))
    if rc != 0 or not pred:
        resp["status"] = "failed"
        resp["error_tail"] = "\n".join(err.strip().splitlines()[-60:])
        low = err.lower()
        resp["oom"] = ("out of memory" in low or "outofmemory" in low
                       or "cuda error" in low)
        return resp
    d = pred[0]

    for cf in sorted(d.glob("confidence_*_model_*.json")):
        c = json.loads(cf.read_text())
        resp["confidence_scores"].append(c.get("confidence_score"))
        resp["structures"].append({"name": cf.name.replace("confidence_", "").replace(".json", ""),
                                   "format": "mmcif",
                                   "ptm": c.get("ptm"), "iptm": c.get("iptm"),
                                   "ligand_iptm": c.get("ligand_iptm"),
                                   "complex_plddt": c.get("complex_plddt")})
    binder = next((l["id"] for l in req.get("ligands", []) if l.get("predict_affinity")), None)
    af = sorted(d.glob("affinity_*.json"))
    if binder and af:
        a = json.loads(af[0].read_text())
        pv = a.get("affinity_pred_value")
        pv_l = pv if isinstance(pv, list) else [pv]
        pb = a.get("affinity_probability_binary")
        resp["affinities"][binder] = {
            "affinity_pred_value": pv_l,
            "affinity_pic50": [None if v is None else 6.0 - float(v) for v in pv_l],
            "predicted_IC50_uM": [None if v is None else 10.0 ** float(v) for v in pv_l],
            "affinity_probability_binary": pb if isinstance(pb, list) else [pb],
        }
    resp["status"] = "ok" if resp["confidence_scores"] else "failed"
    return resp
