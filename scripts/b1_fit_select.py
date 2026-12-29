#!/usr/bin/env python3
"""Stage B1 fitting steps. fit: split the scored per-map sweep into frozen/shifted and run the verified surrogate (surrogate_core)
on each.  select: from the scored refinement designs choose, per class and map, the lowest chi-square against the real catalog on the
same training tiles (the criterion reported for the blended fit). Author: R. Taylor."""
import os, sys, json, subprocess
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.join(ROOT, '_scratch')
PY = sys.executable
METRICS = ['density_per_Gb', 'span_kb_mean', 'highB_pyrho_yri', 'highB_decode2019', 'sharing_LWK_MKK', 'inside_diversity_ratio', 'WE_double_ratio']
sys.path.insert(0, HERE)
import surrogate_core as sc
SD = np.array([sc.REAL_SD[m] for m in METRICS])
stage = sys.argv[1]
if stage == 'fit':
    S = json.load(open(f'{SCR}/b1_sweep_scored.json')); P = json.load(open(f'{SCR}/b1_sweep_params.json'))
    for tag in ('frozen', 'shifted'):
        pre = f'pm_{tag}_'
        sub = {'real_all_tiles': S['real_all_tiles'], 'designs': {d[len(pre):]: v for d, v in S['designs'].items() if d.startswith(pre)}}
        par = {'params': {d[len(pre):]: v for d, v in P['params'].items() if d.startswith(pre)}, 'tiles': P['tiles']}
        json.dump(sub, open(f'{SCR}/b1_sweep_scored_{tag}.json', 'w')); json.dump(par, open(f'{SCR}/b1_sweep_params_{tag}.json', 'w'))
        subprocess.run([PY, os.path.join(HERE, 'surrogate_core.py'), f'{SCR}/b1_sweep_scored_{tag}.json', f'{SCR}/b1_sweep_params_{tag}.json', f'{SCR}/b1_fit_{tag}.json'], check=True)
elif stage == 'select':
    S = json.load(open(f'{SCR}/b1_refine_scored.json')); meta = json.load(open(f'{SCR}/b1_refine_meta.json'))
    des = {d['design']: d for d in json.load(open(f'{SCR}/b1_design_refine.json'))}
    sel = {'frozen': {}, 'shifted': {}}; table = []
    for d, v in S['designs'].items():
        # real per-tile internal ratios are not stored, so the two internal ratios use the genome-wide real values (as in the surrogate target)
        real = dict(v['real_same_tiles']); real.setdefault('inside_diversity_ratio', S['real_all_tiles']['inside_diversity_ratio']); real.setdefault('WE_double_ratio', S['real_all_tiles']['WE_double_ratio'])
        z = np.array([(v[m] - real[m]) for m in METRICS]) / SD
        chi = float(np.sum(z ** 2)); m = meta[d]
        table.append({'design': d, 'map': m['map'], 'model': m['model'], 'kind': m['kind'], 'source_chi2': m['source_chi2'],
                      'chi2_vs_real_same_training_tiles': round(chi, 2), 'metrics': {k: v[k] for k in METRICS}})
        cur = sel[m['map']].get(m['model'])
        if cur is None or chi < cur['chi2']:
            sel[m['map']][m['model']] = {'design': d, 'chi2': round(chi, 2), 'params': des[d]['params']}
    json.dump(sel, open(f'{SCR}/b1_selected.json', 'w'), indent=1)
    json.dump(sorted(table, key=lambda r: (r['map'], r['model'], r['chi2_vs_real_same_training_tiles'])), open(f'{SCR}/b1_refine_table.json', 'w'), indent=1)
    for tag in sel:
        for mdl, s in sorted(sel[tag].items()): print(tag, mdl, s['design'], s['chi2'])
