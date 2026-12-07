#!/usr/bin/env python
"""TIER 1 (e): PoseBusters validity checks on the recovered Boltz-2 poses.

s16 reports how far each pose is from the experimental one. That is a necessary check and not a
sufficient one: a deep docking model can put a ligand in roughly the right place while giving it
impossible chemistry - broken valences, a distorted ring, atoms inside the protein. PoseBusters
(Buttenschoen, Ferla, Deane et al., Chem Sci 2024) is the standard battery for exactly that failure
mode, and it is the reason "sub-2 A RMSD" alone stopped being accepted as evidence in the docking
literature.

Checks run (config "dock"): chemical validity and consistency with the intended molecule, sane bond
lengths, angles and planarity, no internal steric clash, an internal energy ratio within tolerance
of a conformer ensemble, plus the protein-ligand checks - minimum distance to protein, organic
cofactors, inorganic cofactors, and no volume overlap.

WHY NOT "redock" MODE. PoseBusters' redock config adds an RMSD-to-crystal check that assumes the
pose and the crystal ligand are already in a common frame. Boltz-2 predicts in its own frame, so
that check would report a large RMSD for a correct pose. Pose accuracy is measured properly in s16
with pocket superposition and symmetry correction; this script deliberately does not duplicate it,
and reports only the validity battery.

Ligand bond orders are assigned from the drug's own SMILES rather than perceived from coordinates.
Perception from a predicted geometry can invent or miss a double bond, and PoseBusters would then
be testing our perception rather than the model's output.

Run with the venv that has posebusters + gemmi:
  /tmp/claude-1014/s/097404743524/scratchpad/pbenv/bin/python s30_posebusters.py

Outputs: posebusters_checks.tsv, s30_posebusters.json
"""
import csv
import json
from collections import defaultdict
from pathlib import Path

import gemmi
import pandas as pd
from posebusters import PoseBusters
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds

RDLogger.DisableLog("rdApp.*")
RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
PILOT = OUT / "boltz" / "pilot"
WORK = Path("/tmp/claude-1014/s/097404743524/scratchpad/posebusters_work")
LIG_RES = "LIG1"


def is_aa(r):
    i = gemmi.find_tabulated_residue(r.name)
    return bool(i and i.is_amino_acid())


def heavy(r):
    return [a for a in r if a.element.name != "H"]


def find_lig(st, name=LIG_RES):
    for ch in st[0]:
        for r in ch:
            if r.name == name:
                return r
    return None


def lig_mol(res, smiles):
    """RDKit mol with the pose's coordinates and bond orders taken from the reference SMILES."""
    atoms = heavy(res)
    rw = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    for i, a in enumerate(atoms):
        rw.AddAtom(Chem.Atom(a.element.name))
        conf.SetAtomPosition(i, (a.pos.x, a.pos.y, a.pos.z))
    m = rw.GetMol()
    m.AddConformer(conf)
    Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_NONE)
    rdDetermineBonds.DetermineConnectivity(m)
    tmpl = Chem.MolFromSmiles(smiles)
    if tmpl is None:
        return None, "template_smiles_unparseable"
    tmpl = Chem.RemoveHs(tmpl)
    try:
        out = AllChem.AssignBondOrdersFromTemplate(tmpl, m)
    except Exception as ex:
        return None, f"bond_order_assignment_failed:{type(ex).__name__}"
    # DetermineConnectivity leaves every atom with NoImplicit=True, so the hydrogens that were
    # never in the CIF (Boltz writes heavy atoms) are read back as unpaired electrons and every
    # pose fails PoseBusters' no_radicals check. That would be our preparation failing, not the
    # model. Clear the flag, let RDKit infer the implicit hydrogens from the now-correct bond
    # orders, then add them with coordinates for the geometry and energy checks.
    for a in out.GetAtoms():
        a.SetNoImplicit(False)
        a.SetNumRadicalElectrons(0)
    Chem.SanitizeMol(out)
    out = Chem.AddHs(out, addCoords=True)
    # The guard checks only the constitution - atoms and bonds - because stereochemistry is the
    # model's to get right or wrong, not the preparation's. A pose whose stereocentres disagree
    # with the reference must be REPORTED, not rejected here as a preparation failure.
    def flat(mol):
        c = Chem.Mol(mol)
        Chem.RemoveStereochemistry(c)
        return Chem.MolToSmiles(Chem.RemoveHs(c))
    if flat(out) != flat(tmpl):
        return None, "constitution_changed_during_preparation"
    # Independently: did the predicted 3D geometry reproduce the reference stereochemistry?
    stereo = Chem.Mol(out)
    Chem.AssignStereochemistryFrom3D(stereo)
    n_centres = len(Chem.FindMolChiralCenters(tmpl, includeUnassigned=True, useLegacyImplementation=False))
    match = (Chem.MolToSmiles(Chem.RemoveHs(stereo)) == Chem.MolToSmiles(tmpl))
    tag = ("no_stereocentres" if n_centres == 0 else
           f"stereo_matches_reference({n_centres}_centres)" if match else
           f"STEREO_DIFFERS_from_reference({n_centres}_centres)")
    return out, f"bond_orders_from_smiles;implicit_H_restored;H_added_with_coords;{tag}"


def write_protein(st, path):
    new = gemmi.Structure()
    new.spacegroup_hm = "P 1"
    nm = gemmi.Model("1")
    for ch in st[0]:
        res = [r for r in ch if is_aa(r)]
        if not res:
            continue
        c = gemmi.Chain(ch.name)
        for r in res:
            c.add_residue(r)
        nm.add_chain(c)
    new.add_model(nm)
    new.setup_entities()
    path.parent.mkdir(parents=True, exist_ok=True)
    new.write_pdb(str(path))
    return sum(1 for ch in new[0] for _ in ch)


def main():
    smiles = {}
    for r in csv.DictReader((OUT / "bapulm_affinity_comparison.tsv").open(), delimiter="\t"):
        if r["role"] == "main":
            smiles.setdefault(r["pair_id"].split("_")[0], r["smiles"])
    poses = list(csv.DictReader((OUT / "boltz_pose_validation.tsv").open(), delimiter="\t"))

    WORK.mkdir(parents=True, exist_ok=True)
    prepared, prep_notes = [], []
    for p in poses:
        job, mid, drug = p["job_id"], p["model_id"], p["drug"]
        cif = next((PILOT / job).rglob(f"{job}_model_{mid}.cif"), None)
        if cif is None:
            prep_notes.append(dict(drug=drug, job_id=job, model_id=mid,
                                   status="model_cif_not_found"))
            continue
        smi = smiles.get(drug)
        if not smi:
            prep_notes.append(dict(drug=drug, job_id=job, model_id=mid,
                                   status="no_reference_smiles"))
            continue
        st = gemmi.read_structure(str(cif))
        st.setup_entities()
        res = find_lig(st)
        if res is None:
            prep_notes.append(dict(drug=drug, job_id=job, model_id=mid,
                                   status=f"ligand_{LIG_RES}_absent"))
            continue
        mol, note = lig_mol(res, smi)
        if mol is None:
            prep_notes.append(dict(drug=drug, job_id=job, model_id=mid, status=note))
            continue
        d = WORK / f"{job}_m{mid}"
        d.mkdir(exist_ok=True)
        lp, pp = d / "ligand.sdf", d / "protein.pdb"
        w = Chem.SDWriter(str(lp))
        w.write(mol)
        w.close()
        nres = write_protein(st, pp)
        prepared.append(dict(drug=drug, target=p["target"], job_id=job, model_id=mid,
                             is_top_confidence_pose=p["is_top_confidence_pose"],
                             ligand=lp, protein=pp, n_protein_residues=nres,
                             n_ligand_heavy_atoms=mol.GetNumAtoms(), prep_note=note))
        prep_notes.append(dict(drug=drug, job_id=job, model_id=mid, status="prepared"))

    print(f"prepared {len(prepared)} of {len(poses)} poses")
    if not prepared:
        raise SystemExit("nothing to check")

    # One pose per call: this PoseBusters version takes a single mol_cond, not a list aligned with
    # mol_pred, and silently mis-pairs or raises if given lists for both.
    buster = PoseBusters(config="dock")
    frames = []
    for x in prepared:
        frames.append(buster.bust([x["ligand"]], None, x["protein"], full_report=False))
    df = pd.concat(frames).reset_index()

    checks = [c for c in df.columns if df[c].dtype == bool]
    rows = []
    for x, (_, res) in zip(prepared, df.iterrows()):
        failed = [c for c in checks if not bool(res[c])]
        rows.append(dict(
            drug=x["drug"], target=x["target"], job_id=x["job_id"], model_id=x["model_id"],
            is_top_confidence_pose=x["is_top_confidence_pose"],
            n_protein_residues=x["n_protein_residues"],
            n_ligand_heavy_atoms=x["n_ligand_heavy_atoms"],
            n_checks=len(checks), n_passed=len(checks) - len(failed),
            pb_valid="yes" if not failed else "no",
            failed_checks=";".join(failed) if failed else "none",
            stereochemistry=x["prep_note"].split(";")[-1],
            bond_order_source=";".join(x["prep_note"].split(";")[:-1])))

    cols = ["drug", "target", "job_id", "model_id", "is_top_confidence_pose", "n_protein_residues",
            "n_ligand_heavy_atoms", "n_checks", "n_passed", "pb_valid", "failed_checks",
            "stereochemistry", "bond_order_source"]
    pth = OUT / "posebusters_checks.tsv"
    with pth.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {pth} ({len(rows)} rows)")

    fail_counts = defaultdict(int)
    for r in rows:
        if r["failed_checks"] != "none":
            for c in r["failed_checks"].split(";"):
                fail_counts[c] += 1
    tops = [r for r in rows if r["is_top_confidence_pose"] == "yes"]
    summary = dict(
        config="dock",
        n_poses_checked=len(rows), n_poses_in_table=len(poses),
        n_prepared_failures=sum(1 for n in prep_notes if n["status"] != "prepared"),
        prep_failures=[n for n in prep_notes if n["status"] != "prepared"],
        n_checks_per_pose=len(checks), checks=checks,
        n_fully_valid=sum(1 for r in rows if r["pb_valid"] == "yes"),
        n_top_poses=len(tops),
        n_top_poses_fully_valid=sum(1 for r in tops if r["pb_valid"] == "yes"),
        failed_check_counts=dict(sorted(fail_counts.items(), key=lambda kv: -kv[1])),
        stereochemistry={s: sum(1 for r in rows if r["stereochemistry"] == s)
                         for s in sorted({r["stereochemistry"] for r in rows})},
        note=("RMSD to the experimental ligand is NOT checked here - PoseBusters' redock config "
              "assumes a shared coordinate frame, which a Boltz-2 prediction does not have. Pose "
              "accuracy is measured in s16_pose_validation.py with pocket superposition and "
              "symmetry correction."),
    )
    (OUT / "s30_posebusters.json").write_text(json.dumps(summary, indent=1, default=str) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "checks"}, indent=1, default=str))


if __name__ == "__main__":
    main()
