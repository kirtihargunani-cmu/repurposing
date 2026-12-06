#!/usr/bin/env python3
"""Run a reviewed manifest with an existing, licensed local AF3 installation."""
import argparse
import datetime
import hashlib
import json
import subprocess
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', type=Path, required=True)
    p.add_argument('--af3-root', type=Path, required=True)
    p.add_argument('--python', required=True, help='Python executable in the lab AF3 environment')
    p.add_argument('--model-dir', type=Path, required=True)
    p.add_argument('--db-dir', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--samples', type=int, default=5)
    p.add_argument('--gpu-device', type=int, default=0)
    p.add_argument('--plan-only', action='store_true')
    a = p.parse_args()
    script = a.af3_root.resolve() / 'run_alphafold.py'
    if not script.is_file() or not a.model_dir.is_dir() or not a.db_dir.is_dir():
        raise ValueError('Existing AF3 checkout, authorized model weights and databases are required')
    if a.samples < 1:
        raise ValueError('samples must be positive')
    a.out.mkdir(parents=True, exist_ok=True)
    jobs = json.loads(a.manifest.read_text())
    statuses = []
    for j in jobs:
        inp = (a.manifest.parent / j['input_file']).resolve()
        digest = hashlib.sha256(inp.read_bytes()).hexdigest()
        if digest != j['input_sha256']:
            raise ValueError(f'Input hash mismatch: {inp}')
        out = a.out.resolve() / j['job_id']
        log = a.out / (j['job_id']+'.log')
        status_file = a.out / (j['job_id']+'.status.json')
        cmd = [a.python, str(script), f'--json_path={inp}', f'--output_dir={out}',
               f'--model_dir={a.model_dir.resolve()}', f'--db_dir={a.db_dir.resolve()}',
               '--run_data_pipeline=true', '--run_inference=true',
               f'--num_diffusion_samples={a.samples}', f'--gpu_device={a.gpu_device}']
        if status_file.exists():
            previous = json.loads(status_file.read_text())
            models = list(out.rglob('*_model.cif'))
            if previous.get('status') == 'completed' and previous.get('command') == cmd and previous.get('input_sha256') == digest and models:
                statuses.append(previous)
                continue
            raise ValueError(f'Existing incomplete/different run: {status_file}; use a new output directory')
        status = dict(job_id=j['job_id'], input_sha256=digest, command=cmd,
                      started_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                      status='planned' if a.plan_only else 'running')
        if not a.plan_only:
            status_file.write_text(json.dumps(status, indent=2)+'\n')
            with log.open('w') as f:
                result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=False)
            status['returncode'] = result.returncode
            status['status'] = 'completed' if result.returncode == 0 and list(out.rglob('*_model.cif')) else 'failed'
            status['finished_at'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
            status_file.write_text(json.dumps(status, indent=2)+'\n')
        statuses.append(status)
    (a.out/'batch_status.json').write_text(json.dumps(statuses, indent=2)+'\n')
    print(json.dumps({s:sum(j['status']==s for j in statuses) for s in ('planned','completed','failed')}))
    if any(j['status']=='failed' for j in statuses):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
