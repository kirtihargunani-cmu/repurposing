#!/usr/bin/env python3
"""Validate reviewed complexes and write local AlphaFold 3 inputs (no inference)."""
import argparse
import hashlib
import json
import re
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(job, seeds):
    jid = job['job_id']
    if not re.fullmatch(r'[a-z][a-z0-9_]{0,100}', jid):
        raise ValueError('job_id must be lowercase, filesystem-safe and start with a letter')
    if job.get('identity_verified') is not True or job.get('target_review_status') != 'ready':
        raise ValueError(f'{jid}: chemical identity and target review must be completed')
    for key in ['chemical_entity_id', 'source_target_unit_ids', 'sequence_evidence', 'construct_rationale']:
        if not job.get(key):
            raise ValueError(f'{jid}: missing provenance {key}')
    payload = dict(job['af3'])
    if set(payload) - {'sequences', 'bondedAtomPairs', 'userCCD', 'userCCDPath'}:
        raise ValueError(f'{jid}: unexpected af3 fields')
    entities = {}
    for seq in payload['sequences']:
        if len(seq) != 1:
            raise ValueError('Each sequence entry must contain one entity')
        kind, info = next(iter(seq.items()))
        if kind not in ('protein', 'ligand', 'dna', 'rna'):
            raise ValueError(f'Unsupported entity {kind}')
        cid = info['id']
        if not isinstance(cid, str) or not re.fullmatch('[A-Z]+', cid) or cid in entities:
            raise ValueError('Use unique explicit chain IDs; expand multiple copies into separate entries')
        entities[cid] = (kind, info)
        if kind == 'ligand':
            if bool(info.get('smiles')) == bool(info.get('ccdCodes')):
                raise ValueError('Ligand needs exactly one of smiles or ccdCodes')
            if info.get('smiles'):
                from rdkit import Chem
                if Chem.MolFromSmiles(info['smiles']) is None:
                    raise ValueError(f'{jid}/{cid}: invalid SMILES')
        else:
            if not re.fullmatch('[A-Z]+', info.get('sequence', '')):
                raise ValueError(f'{jid}/{cid}: missing or malformed sequence')
    ligand = job['ligand_chain_id']
    receptor = job['receptor_chain_ids']
    if ligand not in entities or entities[ligand][0] != 'ligand':
        raise ValueError('ligand_chain_id must identify the drug ligand')
    if not receptor or len(receptor) != len(set(receptor)):
        raise ValueError('List each receptor chain once')
    if any(c not in entities or entities[c][0] != 'protein' for c in receptor):
        raise ValueError('receptor_chain_ids must identify protein chains')
    if not seeds or len(seeds) != len(set(seeds)) or any(s < 0 for s in seeds):
        raise ValueError('Use distinct nonnegative integer seeds')
    payload.update(name=jid, modelSeeds=seeds, dialect='alphafold3', version=3)
    return payload


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs', required=True, type=Path)
    ap.add_argument('--out', required=True, type=Path)
    ap.add_argument('--seeds', nargs='+', type=int, default=[11, 22, 33])
    args = ap.parse_args()
    jobs = [json.loads(line) for line in args.jobs.read_text().splitlines() if line.strip()]
    if len({j['job_id'] for j in jobs}) != len(jobs):
        raise ValueError('Duplicate job IDs')
    # Validate the entire batch before writing any input.
    prepared = [(j, build(j, args.seeds)) for j in jobs]
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = []
    for job, payload in prepared:
        path = args.out / (job['job_id'] + '.json')
        body = json.dumps(payload, indent=2) + '\n'
        if path.exists() and path.read_text() != body:
            raise ValueError(f'Refusing to overwrite a different input: {path}')
        path.write_text(body)
        manifest.append({**{k:v for k,v in job.items() if k != 'af3'},
                         'input_file': path.name, 'input_sha256': sha(path),
                         'chain_ids': [next(iter(s.values()))['id'] for s in payload['sequences']],
                         'model_seeds': args.seeds})
    (args.out / 'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print(f'Prepared {len(manifest)} reviewed jobs; no inference run.')


if __name__ == '__main__':
    main()
