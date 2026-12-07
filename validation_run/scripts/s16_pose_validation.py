#!/usr/bin/env python
"""SPEC step 4: validate recovered Boltz-2 poses against experimental PDB references.

Produces, per sampled pose: pocket-aligned symmetry-corrected ligand heavy-atom RMSD (A) from the
DockQ small-molecule mode the repo's evaluate_poses.py adapter wraps, plus 4.0 A contact
precision / recall / F1 against the reference.

REFERENCE SELECTION WAS FROZEN BEFORE ANY ERROR WAS COMPUTED. The criterion applied to each pair
is recorded verbatim in the output table. A pair with no same-ligand experimental reference is
reported as unknown, never scored against an analog or a different protein.

Three preparation steps are needed before DockQ returns a meaningful number, each a place where a
silently wrong answer was possible:

1. LIGAND ATOM NAMING. DockQ pairs ligand atoms BY NAME. Boltz writes the ligand as `LIG1` with
   its own names (N22, C17, ...); the PDB component uses its own (C3', O3', ...). With no names in
   common DockQ crashes or returns inf. The model ligand is renamed onto the reference component's
   names via an RDKit graph match on connectivity perceived from coordinates. DockQ still applies
   its own symmetry correction on top.

2. POCKET CHAIN. Collapsing all protein chains into one pseudo-chain makes model and reference
   disagree in length and breaks DockQ's residue subsetting. The chain actually forming the pocket
   (most residues within 4.0 A of the ligand) is selected on each side, and recorded.

3. RESIDUE CORRESPONDENCE. Each copy is renumbered 1..N, and the reference is usually a construct
   while the model is full length, so raw residue numbers do NOT correspond. Reference contacts
   are mapped into model numbering by global sequence alignment before the contact sets are
   compared; without this nearly every contact would spuriously look like a miss.

Run with the venv that has gemmi + rdkit + DockQ:
  <dockqenv>/bin/python s16_pose_validation.py
"""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

import gemmi
from Bio import Align
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds

RDLogger.DisableLog("rdApp.*")

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
PILOT = OUT / "boltz" / "pilot"
REFDIR = Path("/tmp/claude-1014/s/097404743524/scratchpad/pdb_refs")
WORK = Path("/tmp/claude-1014/s/097404743524/scratchpad/pose_eval2")
NA = "NA"
LIG_RES = "LIG1"

REFERENCES = [
    dict(job_id="8487dc34624d4982", drug="acyclovir", target="PNP",
         pdb="1PWY", ref_lig="AC2", same_ligand=True,
         selection=("Only human PNP entry in the PDB containing acyclovir (AC2); wild-type P00491 "
                    "with no sequence differences. Chosen over the non-human AC2 entries (3IX2 "
                    "M. tuberculosis, 4DA7 B. subtilis, 5I3C E. coli) on species match."),
         mismatch=("2.80 A, Rfree 0.301 (2004-era refinement); 5 intermolecular clashes flagged "
                   "on the ligand. The deposited ASU holds one chain while the biological unit is "
                   "the homotrimer, so Phe159* of a neighbouring subunit sits in the 4.5-7 A "
                   "second shell and is absent here. A sulfate ion occupies the catalytic "
                   "phosphate subsite 4.0 A from acyclovir O1'; the model has no such ion.")),
    dict(job_id="5464206f1ac84232", drug="dabrafenib", target="BRAF",
         pdb="5CSW", ref_lig="P06", same_ligand=True,
         selection=("The modelled sequence is canonical wild-type P15056, so a V600 wild-type "
                    "reference was required. 5CSW is wild-type at V600 at 2.66 A. 6V2U is "
                    "mutation-free but only 3.78 A; 5HIE deletes the beta3-alphaC loop bordering "
                    "the pocket; 4XV2 (2.50 A, best density) was rejected as primary because it "
                    "carries V600E, which the modelled sequence does not."),
         mismatch=("5CSW carries 15 engineered solubilising mutations, none in the dabrafenib "
                   "contact shell (contacts span I463-F595). V600 lies 5 residues past the last "
                   "contact, so the V600E question is second-shell/conformational.")),
    dict(job_id="a3be42d274e51241", drug="digoxin", target="ATP1A1+ATP1B1",
         pdb="7DDH", ref_lig="DGX", same_ligand=True,
         selection=("No human ATP1A1 structure with digoxin exists: all 17 P05023 entries were "
                    "enumerated and the cardiac-glycoside ones carry ouabain, not digoxin. 7DDH "
                    "(Sus scrofa alpha1/beta1, 3.46 A) is the better of the two DGX Na,K-ATPase "
                    "entries; 4RET is 4.00 A with much higher ligand B-factors."),
         mismatch=("SPECIES MISMATCH: pig, not human. Human and pig alpha1 are 98.33% identical "
                   "and all 20 residues within 4.5 A of digoxin are identical between them, so "
                   "the pocket is conserved and the claim is limited to that. 7DDH also carries "
                   "an FXYD2 subunit absent from the modelled complex. Numbering: 7DDH auth "
                   "number + 7 = human P05023 number.")),
    dict(job_id="237dcb0035265cd7", drug="palbociclib", target="CDK4+CCND1",
         pdb=None, ref_lig="LQQ", same_ligand=False,
         selection=("NO SUITABLE REFERENCE EXISTS. All six experimental entries containing "
                    "palbociclib (LQQ) are 2EUF (CDK6 + viral cyclin), 5L2I (CDK6 monomer), 7N7O "
                    "(PI5P4K2A) and 9PDE/9PDF/9PDG (HIV-1 TAR RNA). All 15 CDK4 (P11802) entries "
                    "and all 11 cyclin D1 (P24385) entries were enumerated; none contains LQQ."),
         mismatch=("Pose accuracy is UNKNOWN for this pair. The nearest same-protein structures "
                   "carry analogs (9CSK atirmociclib on CDK4/cyclin D1; 7SJ3 abemaciclib on "
                   "CDK4/cyclin D3) and the nearest same-ligand structures are a different "
                   "protein (CDK6, 70.7% identical, 21 of 22 pocket residues shared). Scoring "
                   "against either would change the ligand or the protein, so neither supports a "
                   "claim about this pose.")),
]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def is_aa(r):
    i = gemmi.find_tabulated_residue(r.name)
    return bool(i and i.is_amino_acid())


def heavy(r):
    return [a for a in r if a.element.name != "H"]


def find_lig(st, name):
    for ch in st[0]:
        for r in ch:
            if r.name == name:
                return ch, r
    return None, None


def pocket_chain(st, lig_res, cutoff=4.0):
    lp = [a.pos for a in heavy(lig_res)]
    best, bestset = None, set()
    for ch in st[0]:
        s = set()
        for r in ch:
            if not is_aa(r):
                continue
            if any(any(a.pos.dist(p) <= cutoff for p in lp) for a in heavy(r)):
                s.add((r.seqid.num, r.name))
        if len(s) > len(bestset):
            best, bestset = ch.name, s
    return best, bestset


def mol_from_atoms(atoms):
    rw = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    for i, a in enumerate(atoms):
        rw.AddAtom(Chem.Atom(a.element.name))
        conf.SetAtomPosition(i, (a.pos.x, a.pos.y, a.pos.z))
    m = rw.GetMol()
    m.AddConformer(conf)
    Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_NONE)
    rdDetermineBonds.DetermineConnectivity(m)
    return m


def name_map(model_atoms, ref_atoms):
    mm, rm = mol_from_atoms(model_atoms), mol_from_atoms(ref_atoms)
    if mm.GetNumAtoms() != rm.GetNumAtoms():
        return None, f"atom_count_differs_model{mm.GetNumAtoms()}_ref{rm.GetNumAtoms()}"
    match = rm.GetSubstructMatch(mm)
    if match:
        return {i: ref_atoms[match[i]].name for i in range(len(model_atoms))}, "graph_match_ok"
    match = mm.GetSubstructMatch(rm)
    if match:
        inv = [0] * len(match)
        for ri, mi in enumerate(match):
            inv[mi] = ri
        return {i: ref_atoms[inv[i]].name for i in range(len(model_atoms))}, "graph_match_ok_rev"
    return None, "no_graph_match"


def chain_residues(st, prot_chain):
    return [r for ch in st[0] if ch.name == prot_chain for r in ch if is_aa(r)]


def aligned_pairs(ref_res, mod_res):
    """1:1 (ref_index, model_index) pairs from a global alignment of the two chains.

    DockQ's subset_atoms indexes the model and reference residue lists with the SAME integer,
    so the two chains handed to it must correspond position by position. Trimming both to their
    mutually aligned residues is what the adapter means by "prepare mapped evaluation copies".
    """
    rs = gemmi.one_letter_code([r.name for r in ref_res])
    ms = gemmi.one_letter_code([r.name for r in mod_res])
    al = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1,
                               substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
    aln = al.align(rs, ms)[0]
    pairs, same = [], 0
    for (a0, a1), (b0, _) in zip(aln.aligned[0], aln.aligned[1]):
        for k in range(a1 - a0):
            pairs.append((a0 + k, b0 + k))
            same += rs[a0 + k] == ms[b0 + k]
    return pairs, (100.0 * same / len(pairs) if pairs else 0.0)


def write_trimmed(path, residues, lig_res, lig_name, atom_names=None):
    """Write chain A = given residues renumbered 1..N, chain L = ligand heavy atoms."""
    new = gemmi.Structure()
    new.spacegroup_hm = "P 1"
    nm = gemmi.Model("1")
    pc, lc = gemmi.Chain("A"), gemmi.Chain("L")
    for i, r in enumerate(residues, 1):
        rr = gemmi.Residue()
        rr.name, rr.seqid = r.name, gemmi.SeqId(i, " ")
        for a in r:
            rr.add_atom(a)
        pc.add_residue(rr)
    rr = gemmi.Residue()
    rr.name, rr.seqid, rr.het_flag = lig_name, gemmi.SeqId(1, " "), "H"
    for i, a in enumerate(heavy(lig_res)):
        b = gemmi.Atom()
        b.name = atom_names[i] if atom_names else a.name
        b.element, b.pos, b.occ, b.b_iso = a.element, a.pos, a.occ, a.b_iso
        rr.add_atom(b)
    lc.add_residue(rr)
    nm.add_chain(pc)
    nm.add_chain(lc)
    new.add_model(nm)
    new.setup_entities()
    path.parent.mkdir(parents=True, exist_ok=True)
    new.write_pdb(str(path))


def write_copy(path, st, prot_chain, lig_res, lig_name, atom_names=None):
    new = gemmi.Structure()
    new.spacegroup_hm = "P 1"
    nm = gemmi.Model("1")
    pc, lc = gemmi.Chain("A"), gemmi.Chain("L")
    n = 0
    for ch in st[0]:
        if ch.name != prot_chain:
            continue
        for r in ch:
            if not is_aa(r):
                continue
            n += 1
            rr = gemmi.Residue()
            rr.name, rr.seqid = r.name, gemmi.SeqId(n, " ")
            for a in r:
                rr.add_atom(a)
            pc.add_residue(rr)
    rr = gemmi.Residue()
    rr.name, rr.seqid, rr.het_flag = lig_name, gemmi.SeqId(1, " "), "H"
    for i, a in enumerate(heavy(lig_res)):
        b = gemmi.Atom()
        b.name = atom_names[i] if atom_names else a.name
        b.element, b.pos, b.occ, b.b_iso = a.element, a.pos, a.occ, a.b_iso
        rr.add_atom(b)
    lc.add_residue(rr)
    nm.add_chain(pc)
    nm.add_chain(lc)
    new.add_model(nm)
    new.setup_entities()
    path.parent.mkdir(parents=True, exist_ok=True)
    new.write_pdb(str(path))
    return gemmi.one_letter_code([r.name for r in pc])


def align_map(ref_seq, model_seq):
    al = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1,
                               substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
    aln = al.align(ref_seq, model_seq)[0]
    mp, same, tot = {}, 0, 0
    for (rs, re_), (ms, _) in zip(aln.aligned[0], aln.aligned[1]):
        for k in range(re_ - rs):
            mp[rs + k + 1] = ms + k + 1
            tot += 1
            same += ref_seq[rs + k] == model_seq[ms + k]
    return mp, (100.0 * same / tot if tot else 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dockq",
                    default="/tmp/claude-1014/s/097404743524/scratchpad/dockqenv/bin/DockQ")
    a = ap.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    conf = {(r["job_id"], r["model_id"]): r for r in
            csv.DictReader((OUT / "boltz_pilot_pose_confidence.tsv").open(), delimiter="\t")}

    rows = []
    for ref in REFERENCES:
        jid = ref["job_id"]
        pdir = PILOT / jid / f"boltz_results_{jid}" / "predictions" / jid
        for mp in sorted(pdir.glob(f"{jid}_model_*.cif")):
            mid = mp.stem.split("_model_")[1]
            c = conf.get((jid, mid), {})
            row = dict(drug=ref["drug"], target=ref["target"], job_id=jid, model_id=mid,
                       is_top_confidence_pose="yes" if mid == "0" else "no",
                       confidence_score=c.get("confidence_score", NA),
                       ligand_iptm=c.get("ligand_iptm", NA),
                       pdb_id=ref["pdb"] or NA, reference_ligand_comp=ref["ref_lig"],
                       same_ligand_verified=str(ref["same_ligand"]).lower(),
                       model_sha256=sha(mp),
                       selection_criterion=" ".join(ref["selection"].split()),
                       reference_mismatch=" ".join(ref["mismatch"].split()))
            if not ref["pdb"]:
                row.update(status="no_reference_pose_accuracy_unknown",
                           ligand_rmsd_angstrom=NA, contact_precision=NA,
                           contact_recall=NA, contact_f1=NA)
                rows.append(row)
                continue

            mst = gemmi.read_structure(str(mp))
            mst.setup_entities()
            rst = gemmi.read_structure(str(REFDIR / f"{ref['pdb']}.cif"))
            rst.setup_entities()
            rst.remove_alternative_conformations()
            _, mlig = find_lig(mst, LIG_RES)
            _, rlig = find_lig(rst, ref["ref_lig"])
            mch, _ = pocket_chain(mst, mlig)
            rch, _ = pocket_chain(rst, rlig)
            nm_, nm_status = name_map(heavy(mlig), heavy(rlig))

            # Trim both chains to their mutually aligned residues so the two files correspond
            # position by position, which is what DockQ's subset_atoms requires.
            mres_all, rres_all = chain_residues(mst, mch), chain_residues(rst, rch)
            pairs, pid = aligned_pairs(rres_all, mres_all)
            mres = [mres_all[b] for _, b in pairs]
            rres = [rres_all[a] for a, _ in pairs]
            n_ref_dropped = len(rres_all) - len(rres)
            mcopy = WORK / f"{jid}_m{mid}_model.pdb"
            rcopy = WORK / f"{jid}_{ref['pdb']}_ref.pdb"
            write_trimmed(mcopy, mres, mlig, ref["ref_lig"], nm_)
            write_trimmed(rcopy, rres, rlig, ref["ref_lig"])

            outj = WORK / f"{jid}_m{mid}.dockq.json"
            if outj.exists():
                outj.unlink()
            p = subprocess.run([a.dockq, str(mcopy), str(rcopy), "--small_molecule",
                                "--mapping", "AL:AL", "--n_cpu", "1",
                                # the copies are already trimmed to a 1:1 residue correspondence,
                                # so DockQ must NOT re-align: its internal alignment produces
                                # indices past the end of these chains and raises IndexError.
                                "--no_align", "--json", str(outj)],
                               capture_output=True, text=True)
            rmsd, status = NA, "scored"
            if outj.exists():
                js = json.loads(outj.read_text())
                for v in (js.get("best_result") or {}).values():
                    if isinstance(v, dict) and "LRMSD" in v:
                        x = v["LRMSD"]
                        rmsd = f"{x:.3f}" if (x == x and x != float("inf")) else "inf"
            if rmsd in (NA, "inf"):
                status = f"dockq_no_rmsd_rc{p.returncode}"
                row["dockq_stderr"] = (p.stderr or p.stdout or "")[-200:].replace("\n", " ")

            # Residues now correspond 1:1 by position in both copies, so contacts compare
            # directly by residue number - no second mapping step is needed.
            mst2, rst2 = gemmi.read_structure(str(mcopy)), gemmi.read_structure(str(rcopy))
            _, ml2 = find_lig(mst2, ref["ref_lig"])
            _, rl2 = find_lig(rst2, ref["ref_lig"])
            _, mc = pocket_chain(mst2, ml2)
            _, rc = pocket_chain(rst2, rl2)
            mnum = {x[0] for x in mc}
            rmap = {x[0] for x in rc}
            inter = len(mnum & rmap)
            row.update(
                status=status, ligand_rmsd_angstrom=rmsd,
                contact_precision=f"{inter/len(mnum):.4f}" if mnum else "undefined_no_model_contacts",
                contact_recall=f"{inter/len(rmap):.4f}" if rmap else "undefined_no_ref_contacts",
                contact_f1=f"{2*inter/(len(mnum)+len(rmap)):.4f}" if (mnum and rmap) else "undefined",
                n_reference_contacts=len(rc), n_reference_residues_dropped_by_alignment=n_ref_dropped,
                n_model_contacts=len(mc), n_shared_contacts=inter,
                alignment_percent_identity=f"{pid:.1f}",
                ligand_atom_name_mapping=nm_status, n_ligand_heavy_atoms=len(heavy(mlig)),
                chain_mapping=f"model pocket chain {mch}->A, {LIG_RES}->L; ref {ref['pdb']} "
                              f"pocket chain {rch}->A, {ref['ref_lig']}->L",
                reference_sha256=sha(REFDIR / f"{ref['pdb']}.cif"))
            rows.append(row)
            print(f"{ref['drug']:12s} m{mid} rmsd={str(rmsd):>8s} "
                  f"P={row['contact_precision'][:6]} R={row['contact_recall'][:6]} "
                  f"F1={row['contact_f1'][:6]} id={pid:.0f}% {nm_status} ({status})")

    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with (OUT / "boltz_pose_validation.tsv").open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, NA)).replace("\t", " ") for c in cols) + "\n")
    print(f"\nwrote boltz_pose_validation.tsv: {len(rows)} rows")


if __name__ == "__main__":
    main()
