"""Audit ranked structures against the versioned TDC archive. No model inference."""
from pathlib import Path
import hashlib, json
from functools import lru_cache
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT.parents[2] / 'validation_run'
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
RDLogger.DisableLog('rdApp.*')

@lru_cache(None)
def identify(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return ('', '', '', -1, -1)
    key = Chem.MolToInchiKey(m)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)
    return (key, key.split('-')[0], scaffold,
            sum(v == '?' for _, v in Chem.FindMolChiralCenters(m, includeUnassigned=True)), m.GetNumAtoms())

def main():
    entities = pd.read_csv(SRC / 'inputs/admet_resolved.csv')
    ranked = pd.read_csv(SRC / 'outputs/ranked_rows_with_admet.tsv', sep='\t')
    full = []
    manifest = []
    for epdir in sorted((ROOT / 'datasets/admet_group').iterdir()):
        if not epdir.is_dir():
            continue
        for split in ['train_val', 'test']:
            path = epdir / (split + '.csv')
            frame = pd.read_csv(path)
            frame['endpoint'] = epdir.name
            frame['split'] = split
            vals = [identify(s) for s in frame.Drug]
            frame[['full_key', 'connectivity_key', 'scaffold', 'undefined_centers', 'n_atoms']] = pd.DataFrame(vals, index=frame.index)
            full.append(frame)
            manifest.append({'path': str(path.relative_to(ROOT)), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'rows': len(frame)})
    data = pd.concat(full, ignore_index=True)
    data.to_csv(OUT / 'benchmark_records.tsv', sep='\t', index=False)
    data.loc[data.full_key.ne(''),['Drug']].drop_duplicates().rename(columns={'Drug':'smiles'}).to_csv(OUT/'benchmark_smiles.csv',index=False)
    entities[['full_key', 'connectivity_key', 'scaffold', 'undefined_centers', 'n_atoms']] = pd.DataFrame([identify(s) for s in entities.smiles])
    assert (entities.chemical_entity_id == entities.full_key).all()
    entities['ranked_rows'] = entities.chemical_entity_id.map(ranked.chemical_entity_id.value_counts())
    entities['top5'] = entities.chemical_entity_id.isin(ranked[ranked.gene_rank <= 5].chemical_entity_id)
    entities.to_csv(OUT / 'entity_audit.tsv', sep='\t', index=False)
    matches = entities[['chemical_entity_id', 'cmap_names', 'full_key', 'connectivity_key']].merge(data, on='connectivity_key', suffixes=('_query', '_dataset'))
    matches['match_type'] = np.where(matches.full_key_query == matches.full_key_dataset, 'exact_full_inchikey', 'connectivity_only_not_confirmed_same_entity')
    matches.to_csv(OUT / 'experimental_label_matches.tsv', sep='\t', index=False)
    rows = []
    for ep, group in data.groupby('endpoint'):
        mat = matches[matches.endpoint == ep]
        train = group[group.split == 'train_val']; test = group[group.split == 'test']
        exact = mat[mat.match_type == 'exact_full_inchikey']
        rows.append({'endpoint': ep, 'rows': len(group), 'train_val_rows': len(train), 'test_rows': len(test),
                     'query_entities_exact': exact.chemical_entity_id.nunique(), 'query_entities_connectivity_inclusive': mat.chemical_entity_id.nunique(),
                     'test_connectivity_seen_in_train': int(test.connectivity_key.isin(train.connectivity_key).sum()),
                     'invalid_smiles': int((group.full_key == '').sum()),
                     'y_min': group.Y.min(), 'y_max': group.Y.max()})
    pd.DataFrame(rows).to_csv(OUT / 'endpoint_data_audit.tsv', sep='\t', index=False)
    summary = {'entities': len(entities), 'ranked_rows': len(ranked), 'unique_unit_drug_pairs': len(ranked[['unit','pert_id']].drop_duplicates()),
               'units': ranked.unit.nunique(), 'unit_windows': len(ranked[['unit','window']].drop_duplicates()),
               'top5_entities': int(entities.top5.sum()), 'undefined_stereo_entities': int((entities.undefined_centers>0).sum()),
               'any_exact_label_entities': matches[matches.match_type == 'exact_full_inchikey'].chemical_entity_id.nunique(),
               'any_connectivity_label_entities': matches.chemical_entity_id.nunique(), 'benchmark_rows':len(data), 'unique_benchmark_smiles':data.Drug.nunique(),
               'manifest':manifest}
    (OUT / 'input_audit.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps({k:v for k,v in summary.items() if k!='manifest'}, indent=2))
    print(pd.DataFrame(rows).to_string(index=False))

if __name__ == '__main__':
    main()
