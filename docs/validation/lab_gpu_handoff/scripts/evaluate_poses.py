#!/usr/bin/env python3
"""Evaluate AF3/Boltz poses using DockQ v2 small-molecule LRMSD against explicit references."""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--comparisons', type=Path, required=True)
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--dockq', default='DockQ')
    a = p.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    with a.comparisons.open() as f:
        comparisons = list(csv.DictReader(f, delimiter='\t'))
    rows = []
    seen = set()
    for c in comparisons:
        cid = c['comparison_id']
        if not re.fullmatch('[a-zA-Z0-9_-]+', cid) or cid in seen:
            raise ValueError('comparison_id must be unique and filesystem-safe')
        seen.add(cid)
        row = {**c, 'status':'pending', 'ligand_rmsd_angstrom':'', 'interpretation':''}
        try:
            if not c.get('reference_path'):
                row.update(status='no_reference', interpretation='Pose accuracy cannot be measured without a reference.')
                rows.append(row); continue
            if c.get('same_ligand_verified','').lower() != 'true':
                raise ValueError('Reference must contain the verified same ligand, not an analog or metabolite')
            if c.get('reference_kind') not in ('experimental','prediction_consistency'):
                raise ValueError('reference_kind must be experimental or prediction_consistency')
            model, ref = Path(c['model_path']), Path(c['reference_path'])
            if not model.is_absolute(): model = a.comparisons.parent / model
            if not ref.is_absolute(): ref = a.comparisons.parent / ref
            row.update(model_sha256=sha(model), reference_sha256=sha(ref))
            keys = ['model_receptor_chain','model_ligand_chain','reference_receptor_chain','reference_ligand_chain']
            if any(len(c.get(k,'')) != 1 or not c[k].isalnum() for k in keys):
                raise ValueError('DockQ CLI requires single-character chain IDs; prepare mapped evaluation copies explicitly')
            mr,ml,rr,rl = [c[k] for k in keys]
            if mr == ml or rr == rl:
                raise ValueError('Ligand must have its own chain (mmCIF label_asym_id)')
            outfile = a.out_dir / (cid+'.dockq.json')
            if outfile.exists():
                raise ValueError('Result already exists; choose a fresh output directory')
            cmd = [a.dockq, str(model), str(ref), '--small_molecule', '--mapping',
                   f'{mr}{ml}:{rr}{rl}', '--n_cpu','1','--json',str(outfile)]
            with (a.out_dir/(cid+'.log')).open('w') as log:
                proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False)
            if proc.returncode:
                raise ValueError(f'DockQ returned {proc.returncode}; see {cid}.log')
            raw = json.loads(outfile.read_text())
            interfaces = raw['best_result']
            if len(interfaces) != 1:
                raise ValueError('Expected one explicitly mapped receptor–ligand interface')
            result = next(iter(interfaces.values()))
            value = float(result['LRMSD'])
            if not math.isfinite(value) or value < 0:
                raise ValueError('Invalid LRMSD')
            row.update(status='completed', ligand_rmsd_angstrom=value,
                interpretation='Reference pose agreement; not binding affinity.' if c['reference_kind']=='experimental'
                else 'Prediction consistency only; not independent pose validation.')
            # Never report DockQ's internal aggregate as a small-molecule quality class.
        except (ValueError, OSError, KeyError, TypeError) as e:
            row.update(status='blocked_or_failed', error=str(e))
        rows.append(row)
    fields = sorted(set().union(*(r.keys() for r in rows))) if rows else ['comparison_id','status']
    with (a.out_dir/'pose_comparisons.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    print(f'Evaluated {len(rows)} comparison requests; results in {a.out_dir}')
    if any(r['status']=='blocked_or_failed' for r in rows):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
