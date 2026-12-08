"""Run pretrained DrugCell on verified D211 compounds and individual matched tumor specimens."""
from collections import defaultdict
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
import torch

sys.path.insert(0, str(Path("upstream/code").resolve()))
IN, DATA, OUT = Path("inputs"), Path("upstream/data"), Path("outputs")
OUT.mkdir(exist_ok=True)
VARIANTS = {"Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Frame_Shift_Ins",
            "Frame_Shift_Del", "In_Frame_Ins", "In_Frame_Del", "Splice_Site", "Translation_Start_Site"}


def get_members(ranks):
    samples = pd.read_csv(IN / "sample_groups_toil.tsv", sep="\t").query("role == 'tumor'")
    groups = samples[["sample","patient","cohort","group_id"]].rename(columns={"group_id":"unit","cohort":"parent"})
    strata = pd.read_csv(IN / "stratum_patients.tsv", sep="\t").merge(samples, on=["sample","group_id"], validate="many_to_one")
    strata = strata[["sample","patient","cohort","stratum"]].rename(columns={"stratum":"unit","cohort":"parent"})
    return pd.concat([groups,strata]).drop_duplicates().query("unit in @ranks.unit").reset_index(drop=True)


def get_mutations(members, genes):
    wanted = set(members["sample"])
    hits, profiled = defaultdict(set), set()
    for d in pd.read_csv(IN / "mc3_compact.tsv", sep="\t", chunksize=250000, keep_default_na=False):
        d = d.loc[d.FILTER == "PASS"].copy()
        d = d.loc[d.Tumor_Sample_Barcode.str[:15].isin(wanted)]
        profiled.update(d.Tumor_Sample_Barcode)
        called = d[d.Variant_Classification.isin(VARIANTS) & d.Hugo_Symbol.isin(genes)]
        for aliquot, gene in zip(called.Tumor_Sample_Barcode, called.Hugo_Symbol):
            hits[aliquot].add(genes[gene])
    chosen = {}
    for aliquot in sorted(profiled):
        chosen.setdefault(aliquot[:15], hits[aliquot])
    nbl = pd.read_csv(IN / "nbl_manifest.tsv", sep="\t")
    for sample, subset in nbl.groupby("sample"):
        # Matched WXS files only. Resolve replicates deterministically.
        row = subset.sort_values("file_id").iloc[0]
        d = pd.read_csv(IN / "nbl" / (row.file_id + ".maf.gz"), sep="\t", comment="#", keep_default_na=False)
        assert all(d.Tumor_Sample_Barcode.str[:19].eq(sample))
        called = d[d.GDC_FILTER.isin(["", "PASS"]) & d.Mutation_Status.eq("Somatic") & d.Variant_Classification.isin(VARIANTS)]
        chosen[sample] = {genes[g] for g in called.Hugo_Symbol if g in genes}
    names = sorted(chosen)
    matrix = np.zeros((len(names),len(genes)), np.uint8)
    for i, name in enumerate(names):
        if chosen[name]:
            matrix[i,list(chosen[name])] = 1
    return names, matrix


def drug_features(ranks):
    RDLogger.DisableLog("rdApp.warning")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    catalogue = pd.read_csv(DATA / "drug2ind.txt", sep="\t", header=None, index_col=0)[1]
    released = np.loadtxt(DATA / "drug2fingerprint.txt", delimiter=",", dtype=np.uint8)
    known, validated, parsed = {}, 0, 0
    for i, smiles in catalogue.items():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        parsed += 1
        validated += int(np.array_equal(gen.GetFingerprintAsNumPy(mol), released[i]))
        known.setdefault(Chem.MolToInchiKey(mol), i)
    identity = pd.read_csv(IN / "chemical_identity.tsv", sep="\t").set_index("pert_id")
    fps, audit = {}, []
    for key, rows in ranks.groupby("chemical_entity_id"):
        compounds = identity.loc[rows.pert_id.unique()]
        valid = compounds[compounds.identity_status.eq("exact_match")]
        status, i = "identity_unresolved", known.get(key)
        if not valid.empty:
            mol = Chem.MolFromSmiles(valid.iloc[0].model_smiles)
            if mol is not None and Chem.MolToInchiKey(mol) == key:
                fps[key] = released[i] if i is not None else gen.GetFingerprintAsNumPy(mol)
                status = "released_fingerprint" if i is not None else "computed_fingerprint"
        audit.append([key, rows.cmap_name.iloc[0], status, i])
    audit = pd.DataFrame(audit, columns=["chemical_entity_id","drug","identity_and_fingerprint","catalog_index"])
    audit.to_csv(OUT / "compound_coverage.tsv", sep="\t", index=False)
    keys = sorted(fps)
    return keys, np.array([fps[k] for k in keys]), {"catalog_n": len(catalogue), "parsed": parsed, "bit_exact_reconstructed": validated}


@torch.inference_mode()
def predict(genotypes, fingerprints):
    # Only the official release identified by prepare_inputs.py is loaded.
    model = torch.load(IN / "drugcell_v1.pt", map_location="cpu", weights_only=False)
    model.eval()
    torch.set_num_threads(2)
    genes, drugs = torch.from_numpy(genotypes).float(), torch.from_numpy(fingerprints).float()
    # Extract embeddings using the upstream forward on each unique input, then apply its final layers.
    def embed(items, constant, term, is_gene):
        blocks = []
        for batch in items.split(96):
            fixed = constant[:1].expand(len(batch), -1)
            x = torch.cat([batch, fixed] if is_gene else [fixed, batch], dim=1)
            _, hidden = model(x)
            blocks.append(hidden[term].clone())
        return torch.cat(blocks)
    g = embed(genes, drugs, model.root, True)
    h = embed(drugs, genes, "drug_" + str(len(model.num_hiddens_drug)), False)
    parts = []
    for group in g.split(96):
        features = torch.cat([group[:,None,:].expand(-1,len(h),-1), h[None,:,:].expand(len(group),-1,-1)], dim=2).flatten(0,1)
        fused = model.final_batchnorm_layer(torch.tanh(model.final_linear_layer(features)))
        pred = model.final_linear_layer_output(torch.tanh(model.final_aux_linear_layer(fused)))
        parts.append(pred.reshape(len(group),len(h)))
    matrix = torch.cat(parts)
    rng = np.random.default_rng(749)
    gi = rng.integers(len(genes),size=32)
    di = rng.integers(len(drugs),size=32)
    expected = model(torch.cat([genes[gi], drugs[di]], dim=1))[0]["final"].flatten()
    err = float((expected - matrix[gi,di]).abs().max())
    assert err < 1e-5, err
    return matrix.numpy(), err


def main():
    ranks = pd.read_csv(IN / "ranked_rows_with_admet.tsv", sep="\t")
    members = get_members(ranks)
    assert members.groupby("unit").parent.nunique().max() == 1
    gene_idx = pd.read_csv(DATA / "gene2ind.txt", sep="\t", header=None).set_index(1)[0].to_dict()
    assert sorted(gene_idx.values()) == list(range(3008))
    names, genes = get_mutations(members, gene_idx)
    keys, fps, qa = drug_features(ranks)
    assert fps.shape[1] == 2048
    print("Scoring",len(names),"unique specimens and",len(keys),"verified compounds",flush=True)
    auc, qa["forward_max_error"] = predict(genes, fps)
    assert np.isfinite(auc).all()
    np.savez_compressed("specimen_scores.npz", auc=auc, samples=np.array(names), keys=np.array(keys))
    qa.update(n_specimens=len(names), n_entities=len(keys), n_zero_gene_calls=int((genes.sum(1)==0).sum()))
    (OUT / "model_checks.json").write_text(json.dumps(qa, indent=2)+"\n")
    print(qa,flush=True)


if __name__ == "__main__":
    main()
