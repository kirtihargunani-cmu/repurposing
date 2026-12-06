#!/usr/bin/env python3
"""Collect AF3 confidence for the requested drug interface, without claiming affinity."""
import argparse
import csv
import json
import statistics
from pathlib import Path


def mean(values):
    return statistics.mean(values) if values else None


def metrics(summary, full, ligand, receptors):
    # Never assume alphabetical chain order or substitute an arbitrary interface.
    chains = summary.get('chain_ids')
    if not chains:
        chains = list(dict.fromkeys(full.get('token_chain_ids', [])))
    if not chains or ligand not in chains or any(c not in chains for c in receptors):
        raise ValueError('Cannot identify requested interface in AF3 confidence arrays')
    li = chains.index(ligand)
    pairs = {}
    for c in receptors:
        ri = chains.index(c)
        entry = {}
        for key in ['chain_pair_iptm', 'chain_pair_pae_min']:
            m = summary.get(key)
            if m is not None:
                if len(m) != len(chains) or any(len(row)!=len(chains) for row in m):
                    raise ValueError(f'Malformed {key}')
                entry[key+'_receptor_to_ligand'] = m[ri][li]
                entry[key+'_ligand_to_receptor'] = m[li][ri]
        pairs[c] = entry
    atoms, plddt = full.get('atom_chain_ids', []), full.get('atom_plddts', [])
    if len(atoms) != len(plddt):
        raise ValueError('Atom confidence length mismatch')
    ligand_plddt = [v for c,v in zip(atoms,plddt) if c == ligand]
    tokens, pae = full.get('token_chain_ids', []), full.get('pae')
    forward, reverse = [], []
    if pae is not None:
        if len(pae) != len(tokens) or any(len(row)!=len(tokens) for row in pae):
            raise ValueError('PAE shape mismatch')
        ls = [i for i,c in enumerate(tokens) if c == ligand]
        rs = [i for i,c in enumerate(tokens) if c in receptors]
        forward = [pae[i][k] for i in rs for k in ls]
        reverse = [pae[k][i] for i in rs for k in ls]
    return dict(ligand_mean_plddt=mean(ligand_plddt),
        ligand_min_plddt=min(ligand_plddt) if ligand_plddt else None,
        receptor_to_ligand_mean_pae=mean(forward), ligand_to_receptor_mean_pae=mean(reverse),
        interface_confidences_json=json.dumps(pairs, sort_keys=True),
        **{k:summary.get(k) for k in ['ptm','iptm','ranking_score','has_clash','fraction_disordered']})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', type=Path, required=True)
    p.add_argument('--af3-out', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    rows = []
    for j in json.loads(a.manifest.read_text()):
        root = a.af3_out / j['job_id']
        summaries = sorted(root.rglob('*_summary_confidences.json'))
        if not summaries:
            rows.append(dict(job_id=j['job_id'], status='missing_output'))
            continue
        for path in summaries:
            prefix = path.name.removesuffix('_summary_confidences.json')
            fullpath = path.with_name(prefix+'_confidences.json')
            modelpath = path.with_name(prefix+'_model.cif')
            row = dict(job_id=j['job_id'], chemical_entity_id=j['chemical_entity_id'],
                ligand_chain_id=j['ligand_chain_id'], receptor_chain_ids='|'.join(j['receptor_chain_ids']),
                selection='sample' if any(x.startswith('seed-') for x in path.parts) else 'top_ranked',
                sample_directory=str(path.parent), summary_file=str(path), model_path=str(modelpath),
                status='completed')
            try:
                if not modelpath.is_file():
                    raise ValueError('Missing model mmCIF')
                summary, full = json.loads(path.read_text()), json.loads(fullpath.read_text())
                row.update(metrics(summary, full, j['ligand_chain_id'], j['receptor_chain_ids']))
            except (ValueError, OSError, KeyError, TypeError, IndexError) as e:
                row.update(status='invalid_or_incomplete_output', error=str(e))
            rows.append(row)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fields = sorted(set().union(*(r.keys() for r in rows))) if rows else ['job_id','status']
    with a.out.open('w', newline='') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)
    print(f'Collected {len(rows)} records. Top-ranked outputs duplicate one sampled pose; do not count them twice.')
    if any(r['status'] != 'completed' for r in rows):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
