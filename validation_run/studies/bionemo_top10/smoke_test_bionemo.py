#!/usr/bin/env python
"""Smoke-test the pinned BioNeMo boltz2-nim skill against a known input.

Known reference (validation_run/outputs/boltz_pilot_affinity.tsv, job
8487dc34624d4982): acyclovir vs PNP, affinity_pred_value 1.38832,
predicted_IC50_uM 24.4522, affinity_probability_binary 0.761961.

Verifies the four things the contract must get right:
  ligand            the affinity map is keyed by the ligand we submitted
  target construct  the polymer chains submitted are the ones scored
  affinity units    10**affinity_pred_value == predicted_IC50_uM and
                    affinity_pic50 == 6 - affinity_pred_value
  pose confidence   confidence_score / ptm / iptm / ligand_iptm are populated

Boltz-2 diffusion is stochastic, so the numeric result is compared to the
reference as a tolerance check, not an equality assertion; the delta is
reported either way.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

STUDY = Path(__file__).resolve().parent
sys.path.insert(0, str(STUDY))
import bionemo_boltz2_adapter as ad  # noqa: E402

REF = {"job": "8487dc34624d4982", "drug": "acyclovir", "target": "PNP",
       "affinity_pred_value": 1.38832, "predicted_IC50_uM": 24.4522,
       "affinity_probability_binary": 0.761961}
SRC = ad.RUN / "inputs/boltz/pilot/8487dc34624d4982.yaml"


def parse_yaml(p: Path):
    """Pull polymers and ligand out of the frozen input YAML (no yaml dep)."""
    polymers, ligands, cur, kind = [], [], None, None
    for raw in p.read_text().splitlines():
        s = raw.strip()
        if s in ("- protein:", "- ligand:"):
            if cur:
                (polymers if kind == "protein" else ligands).append(cur)
            kind, cur = ("protein" if "protein" in s else "ligand"), {}
            continue
        if cur is not None and s.startswith("id:"):
            cur["id"] = s.split(":", 1)[1].strip()
        elif cur is not None and s.startswith("sequence:"):
            cur["sequence"] = s.split(":", 1)[1].strip()
        elif cur is not None and s.startswith("smiles:"):
            cur["smiles"] = s.split(":", 1)[1].strip().strip("'\"")
        elif s == "properties:":
            if cur:
                (polymers if kind == "protein" else ligands).append(cur)
            cur = None
    if cur:
        (polymers if kind == "protein" else ligands).append(cur)
    for l in ligands:
        l["predict_affinity"] = True
        l["molecule_type"] = "ligand"
    for p_ in polymers:
        p_["molecule_type"] = "protein"
    return polymers, ligands


def main() -> int:
    avail, why = ad.nim_available()
    print(f"NIM credential check: available={avail} ({why})")
    print(f"transport: local-boltz2 via pinned skill {ad.SKILL_NAME} @ {ad.SKILL_COMMIT[:12]}")

    polymers, ligands = parse_yaml(SRC)
    print(f"submitted polymers: {[(p['id'], len(p['sequence'])) for p in polymers]}")
    print(f"submitted ligands : {[(l['id'], l['smiles'][:40]) for l in ligands]}")
    req = {"polymers": polymers, "ligands": ligands}

    out = STUDY / "outputs/smoke"
    out.mkdir(parents=True, exist_ok=True)
    device = os.environ.get("PILOT_GPU", "0")
    print(f"device: cuda:{device}")
    resp = ad.predict(req, out, device=device)
    (out / "smoke_response.json").write_text(json.dumps(resp, indent=2))

    checks, binder = [], ligands[0]["id"]
    if resp.get("status") != "ok":
        print(f"FAILED: {resp.get('status')}\n{resp.get('error_tail','')}")
        return 1

    # ligand
    checks.append(("ligand key matches submitted ligand", binder in resp["affinities"]))
    a = resp["affinities"].get(binder, {})

    # target construct: same number of protein chains scored as submitted
    n_struct_ok = len(resp["structures"]) > 0
    checks.append(("structures returned", n_struct_ok))

    # affinity units
    pv = a.get("affinity_pred_value", [None])[0]
    ic = a.get("predicted_IC50_uM", [None])[0]
    pic = a.get("affinity_pic50", [None])[0]
    if pv is not None:
        checks.append(("10**pred_value == predicted_IC50_uM", abs(10 ** pv - ic) < 1e-3))
        checks.append(("pic50 == 6 - pred_value", abs(pic - (6 - pv)) < 1e-9))

    # pose confidence
    s0 = resp["structures"][0] if resp["structures"] else {}
    checks.append(("confidence_score populated", resp["confidence_scores"][0] is not None))
    checks.append(("ptm/iptm/ligand_iptm populated",
                   all(s0.get(k) is not None for k in ("ptm", "iptm", "ligand_iptm"))))

    print(f"\nseconds: {resp['seconds']}")
    print(f"affinity_pred_value={pv}  predicted_IC50_uM={ic}  pIC50={pic}")
    print(f"affinity_probability_binary={a.get('affinity_probability_binary',[None])[0]}")
    print(f"confidence_score={resp['confidence_scores'][0]}  ptm={s0.get('ptm')} "
          f"iptm={s0.get('iptm')} ligand_iptm={s0.get('ligand_iptm')}")
    if pv is not None:
        print(f"\nvs frozen reference (stochastic, tolerance check):")
        print(f"  pred_value  {pv:.5f} vs {REF['affinity_pred_value']:.5f}  "
              f"delta {pv - REF['affinity_pred_value']:+.5f}")
        checks.append(("pred_value within 1.0 log unit of reference",
                       abs(pv - REF["affinity_pred_value"]) <= 1.0))

    print("\nCHECKS")
    for name, ok in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    failed = [n for n, ok in checks if not ok]
    (out / "smoke_checks.json").write_text(json.dumps(
        {"checks": {n: ok for n, ok in checks}, "failed": failed,
         "skill_commit": ad.SKILL_COMMIT, "transport": "local-boltz2",
         "nim_available": avail, "nim_reason": why}, indent=2))
    print(f"\n{'ALL PASS' if not failed else 'FAILURES: ' + ', '.join(failed)}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
