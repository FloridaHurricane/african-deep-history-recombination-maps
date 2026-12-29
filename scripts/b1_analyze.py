#!/usr/bin/env python3
"""Stage B1 analysis: per-map refits, 3 replicates each on 255 held-out tiles. Writes results/b1_per_map_refit.json. Author: R. Taylor."""
import json, sys, os, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b_common as bc, designs_core as mk
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
SCR = os.path.join(ROOT, '_scratch'); OUT = os.path.join(ROOT, 'results', 'b1_per_map_refit.json')
S = json.load(open(f'{SCR}/b1_held_scored.json'))['designs']
sel = json.load(open(f'{SCR}/b1_selected.json')); ref = json.load(open(f'{SCR}/b1_refine_table.json'))
fitF = {t: json.load(open(f'{SCR}/b1_fit_{t}.json')) for t in ('frozen', 'shifted')}
LAB = {'C': 'ghost-population pulse (2020-style)', 'E': 'weakly structured stem (2023-style)', 'R': 'split-and-rejoin (2025-style)'}
res = {'design': {'classes': LAB, 'training_tiles': 18, 'sweep_draws_per_class': 24, 'refinement_candidates_per_class_and_map': 3,
       'held_out_tiles': 255, 'replicates': 3, 'seeds': 'seed = 1 + (rep*7919 + tile*104729 + 8400017) mod (2^31 - 300000); identical across classes (common random numbers)',
       'sweep_seed_offsets': {'frozen': 8100000, 'shifted': 8200000}, 'refine_seed_offset': 8300003,
       'blended_fit_budget_for_comparison': '36 training tiles, 17 refinement candidates'},
       'real_held_out': bc.REAL, 'scale_sd': bc.SD, 'maps': {}}
RHO = {'frozen': 1.0, 'shifted': 0.0}
for tag in ('frozen', 'shifted'):
    mp = {'per_class': {}, 'per_replicate_ranking': [], 'surrogate_cv_loo_r2': {m: fitF[tag]['models'][m]['surrogate_cv'] for m in 'CER'}}
    for m in 'CER':
        reps = [S[f'pm_{tag}_ho_{m}_rep{r}'] for r in range(3)]
        per = []
        for r, D in enumerate(reps):
            mm = bc.metrics(D); dist, z, nz = bc.distance(mm)
            per.append({'rep': r, 'distance': round(dist, 3), 'n_abs_z_gt2': nz, 'metrics': {k: round(v, 4) for k, v in mm.items()},
                        'z': {k: round(v, 2) for k, v in z.items()}, 'n_tracts': D['n_tracts']})
        pooled = bc.metrics(reps); pdist, pz, pnz = bc.distance(pooled)
        dv = np.array([p['distance'] for p in per])
        keys = list(mk.SHARED) + list(mk.SPEC[m]); rng = dict(mk.SHARED); rng.update(mk.SPEC[m]); P = sel[tag][m]['params']
        bounds = []
        for k in keys:
            kind, a, b = rng[k]; u = (P[k] - a) / (b - a) if kind == 'u' else (np.log(P[k]) - np.log(a)) / (np.log(b) - np.log(a))
            if u <= 0.01 or u >= 0.99: bounds.append(k)
        mp['per_class'][m] = {'label': LAB[m], 'selected_design': sel[tag][m]['design'], 'training_chi2_same_tiles': sel[tag][m]['chi2'],
            'params': P, 'params_at_bound': bounds, 'replicates': per,
            'distance_mean': round(float(dv.mean()), 3), 'distance_sd': round(float(dv.std(ddof=1)), 3), 'distance_min': round(float(dv.min()), 3), 'distance_max': round(float(dv.max()), 3),
            'metric_mean': {k: round(float(np.mean([p['metrics'][k] for p in per])), 4) for k in bc.M},
            'metric_sd': {k: round(float(np.std([p['metrics'][k] for p in per], ddof=1)), 4) for k in bc.M},
            'pooled_3rep': {'distance': round(pdist, 3), 'n_abs_z_gt2': pnz, 'metrics': {k: round(v, 4) for k, v in pooled.items()}}}
    for r in range(3):
        order = sorted('CER', key=lambda m: mp['per_class'][m]['replicates'][r]['distance'])
        mp['per_replicate_ranking'].append({'rep': r, 'order': order, 'distances': {m: mp['per_class'][m]['replicates'][r]['distance'] for m in 'CER'}})
    orders = [tuple(x['order']) for x in mp['per_replicate_ranking']]
    mp['rank1_counts'] = {m: sum(o[0] == m for o in orders) for m in 'CER'}
    mp['mean_order'] = sorted('CER', key=lambda m: mp['per_class'][m]['distance_mean'])
    mp['ranges_overlap_rank1_rank2'] = bool(mp['per_class'][mp['mean_order'][0]]['distance_max'] >= mp['per_class'][mp['mean_order'][1]]['distance_min'])
    # blended-map fits scored once on this map (verified earlier results) for context only
    mr = bc.FIT['held_out_results']['map_robustness'][f'rho={RHO[tag]}']['distance']
    mp['blended_fit_single_replicate_same_map'] = {k: round(v, 2) for k, v in mr.items()}
    res['maps'][tag] = mp
res['refine_table'] = ref
fz, sh = res['maps']['frozen']['mean_order'][0], res['maps']['shifted']['mean_order'][0]
res['summary'] = {'frozen_mean_order': res['maps']['frozen']['mean_order'], 'shifted_mean_order': res['maps']['shifted']['mean_order'],
                  'top_class_differs_between_maps': fz != sh,
                  'rank1_counts': {t: res['maps'][t]['rank1_counts'] for t in RHO}}
json.dump(res, open(OUT, 'w'), indent=1)
for t in RHO:
    print(t, {m: (res['maps'][t]['per_class'][m]['distance_mean'], res['maps'][t]['per_class'][m]['distance_sd'], [p['distance'] for p in res['maps'][t]['per_class'][m]['replicates']]) for m in 'CER'},
          res['maps'][t]['rank1_counts'], 'bounds', {m: res['maps'][t]['per_class'][m]['params_at_bound'] for m in 'CER'})
print(res['summary'])
