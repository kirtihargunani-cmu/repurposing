#!/usr/bin/env python3
"""Export audited input manifests without changing the repurposing checkout."""
import argparse
import csv
import hashlib
import io
import json
import subprocess
from pathlib import Path

REV = 'db45df29d124f517305dde1e1c1d55b0e9b21afb'
RANK = 'results/lincs/gene_ranking_v2_tf.tsv'
ANN = 'results/lincs/drug_annotations.tsv'

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--repo', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    source = a.out / 'source_snapshot'
    source.mkdir(exist_ok=True)
    hashes = {}

    def read(path):
        b = subprocess.check_output(['git', '-C', str(a.repo), 'show', f'{REV}:{path}'])
        (source / Path(path).name).write_bytes(b)
        hashes[path] = {'sha256': hashlib.sha256(b).hexdigest(), 'bytes': len(b)}
        return b

    def table(path):
        return list(csv.DictReader(io.StringIO(read(path).decode()), delimiter='\t'))

    def write(name, rows, fields=None):
        fields = fields or list(rows[0])
        with (a.out / name).open('w', newline='') as f:
            w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
            w.writeheader()
            w.writerows(rows)

    ranks = table(RANK)
    annotations = table(ANN)
    build = json.loads(read(RANK + '.build_manifest.json'))
    # Preserve the pinned source hash in source_files. Distribute the scoring
    # implementation with a shorter description, without changing executable code.
    original = read('scripts/79ar_gene_ranking.py')
    begin = original.index(b'essential-gene / DNA-acting rows reported')
    end = original.index(b'\n\nSTAGE 1 - FILTER', begin)
    short = (original[:begin] +
             b'essential-gene / DNA-acting rows reported in a separate table. Subgroups get their own window runs.' +
             original[end:])
    (source / '79ar_gene_ranking.py').write_bytes(short)
    read('results/lincs/gene_ranking_run_v2_tf.json')
    assert hashes[RANK]['bytes'] == build['files'][Path(RANK).name]['bytes']
    ranked = [r for r in ranks if r['gene_rank'] not in ('', 'NA', 'nan')]
    assert all(r['eligible'].lower() == 'true' and r['window'] in ('early', 'late') for r in ranked)
    assert len({(r['unit'], r['fda_ingredient'], r['window']) for r in ranked}) == len(ranked)
    top = [r for r in ranked if float(r['gene_rank']) <= 5]
    write('all_ranked_rows.tsv', ranked)
    write('boltz_top5_rows.tsv', top)
    write('all_pipeline_rows.tsv', ranks)
    ann = {}
    for r in annotations:
        assert r['pert_id'] not in ann, f'Duplicate annotation: {r["pert_id"]}'
        ann[r['pert_id']] = r
    compounds = []
    for pid in sorted({r['pert_id'] for r in ranked}):
        rr = [r for r in ranked if r['pert_id'] == pid]
        assert pid in ann
        ar = ann[pid]
        compounds.append(dict(
            pert_id=pid, cmap_name=ar['cmap_name'], source_inchi_key=ar['inchi_key'],
            source_chembl_id=ar['chembl_id'],
            fda_ingredients='|'.join(sorted({r['fda_ingredient'] for r in rr})),
            n_ranked_rows=len(rr), cohorts='|'.join(sorted({r['unit'] for r in rr})),
            in_boltz_top5=any(r['pert_id'] == pid for r in top),
            identity_status='pending_exact_structure_resolution'))
    write('admet_compounds.tsv', compounds)
    units = []
    components = []
    for pid, genes in sorted({(r['pert_id'], r['layered_genes']) for r in top}):
        key = hashlib.sha256(f'{pid}\t{genes}'.encode()).hexdigest()[:16]
        components_list = genes.split('|') if genes else []
        rr = [r for r in top if r['pert_id'] == pid and r['layered_genes'] == genes]
        units.append(dict(target_unit_id=key, pert_id=pid, cmap_name=ann[pid]['cmap_name'],
            layered_genes=genes, n_components=len(components_list),
            n_top5_rows=len(rr), cohorts='|'.join(sorted({r['unit'] for r in rr})),
            target_unit_status='requires_complex_vs_family_review' if len(components_list)>1 else 'requires_sequence_and_mechanism_review'))
        for g in components_list:
            components.append(dict(target_unit_id=key, pert_id=pid, gene=g,
                status='review_candidate_not_automatically_a_binding_job'))
    write('boltz_target_units.tsv', units)
    write('boltz_target_components_for_review.tsv', components)
    coverage = []
    for unit in sorted({r['unit'] for r in ranks}):
        for window in ['early', 'late']:
            rr = [r for r in ranked if r['unit'] == unit and r['window'] == window]
            tt = [r for r in top if r['unit'] == unit and r['window'] == window]
            coverage.append(dict(unit=unit, window=window, ranked_rows=len(rr), top5_rows=len(tt),
                coverage_status='available' if rr else 'no_ranked_output'))
    write('cohort_window_coverage.tsv', coverage)
    stats = dict(snapshot_revision=REV, source_build_revision=build['git_sha'],
        source_build_git_state=build['git_state'], source_build_finished_at=build['finished_at'],
        source_files=hashes, pipeline_rows=len(ranks), pipeline_units=len({r['unit'] for r in ranks}),
        ranked_rows=len(ranked), ranked_compounds=len(compounds),
        ranked_exact_inchikeys=len({c['source_inchi_key'] for c in compounds}),
        ranked_units=len({r['unit'] for r in ranked}), top5_rows=len(top),
        top5_compounds=len({r['pert_id'] for r in top}), top5_units=len({r['unit'] for r in top}),
        top5_target_units=len(units), target_component_review_rows=len(components),
        missing_chembl_ids=sum(not c['source_chembl_id'] for c in compounds),
        admet_selection='all nonmissing production gene_rank; no top-k or positive-reversal exclusion',
        boltz_selection='production gene_rank <= 5 in each unit and window',
        execution_status='No ADMET or Boltz predictions have been run.')
    assert (stats['ranked_rows'],stats['ranked_compounds'],stats['top5_rows'],stats['top5_compounds'],stats['top5_target_units']) == (1497,278,200,79,94)
    stats['distributed_source_notes'] = {'source_snapshot/79ar_gene_ranking.py': {
        'sha256': hashlib.sha256(short).hexdigest(), 'bytes': len(short),
        'change': 'Docstring shortened. The original source hash and size above describe the pinned revision.'}}
    (a.out/'input_audit.json').write_text(json.dumps(stats, indent=2)+'\n')
    print(json.dumps({k:v for k,v in stats.items() if k!='source_files'}, indent=2))

if __name__ == '__main__':
    main()
