#!/usr/bin/env python3
"""Stage B1 designs: per-map refitting of model classes C, E, R on UNBLENDED maps (frozen rho=1, shifted rho=0).
sweep:  the identical 24 Latin-hypercube draws per class used in the verified blended-map fit (designs_core.draw_valid, seeds 311000+i),
        simulated on 18 of the 36 original training tiles (every second one; odd chromosomes only) under each unblended map.
refine: per class and map, the top 2 distinct surrogate optima + the best raw sweep design, re-simulated with fresh seeds on the same tiles.
held:   per class and map, the training-selected refit, 3 independent replicates on all 255 held-out even-chromosome tiles.
Usage: b1_make_designs.py sweep | refine | held      Author: R. Taylor. Local CPU only."""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import designs_core as mk
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
SCR = os.path.join(ROOT, '_scratch')
OPTS = {'missing': True, 'callability': True, 'gap_bp': 2000}
MAPS = {'frozen': 1.0, 'shifted': 0.0}
stage = sys.argv[1]
tiles36 = mk.subset(mk.TRAIN, 36, 1); tiles = tiles36[::2]
if stage == 'sweep':
    design = []; params = {}
    for mi, model in enumerate('CER'):
        P = mk.draw_valid(np.random.default_rng(311000 + mi), model, 24)
        for k, p in enumerate(P):
            for tag, rho in MAPS.items():
                did = f'pm_{tag}_sw_{model}_{k:02d}'; params[did] = p
                design.append(dict(design=did, model=model, rho=rho, rep=0, seed_off=8100000 if tag == 'frozen' else 8200000,
                                   tiles=tiles, params=p, opts=OPTS))
    json.dump(design, open(f'{SCR}/b1_design_sweep.json', 'w'))
    json.dump({'params': params, 'tiles': tiles, 'tiles36': tiles36}, open(f'{SCR}/b1_sweep_params.json', 'w'), indent=1)
    print('designs', len(design), 'jobs', len(design) * len(tiles))
elif stage == 'refine':
    design = []; meta = {}
    for tag, rho in MAPS.items():
        fit = json.load(open(f'{SCR}/b1_fit_{tag}.json'))
        for model in 'CER':
            M = fit['models'][model]
            cands = [('s%d' % k, c['params'], 'surrogate', c['surrogate_chi2']) for k, c in enumerate(M['surrogate_candidates'][:2])]
            r0 = M['best_raw_sweep'][0]; cands.append(('r0', r0['params'], 'raw_resim', r0['chi2']))
            for lab, p, kind, chi in cands:
                did = f'pm_{tag}_rf_{model}_{lab}'; p = dict(p); p.update(mk.FIXED)
                design.append(dict(design=did, model=model, rho=rho, rep=0, seed_off=8300003, tiles=tiles, params=p, opts=OPTS))
                meta[did] = {'kind': kind, 'source_chi2': chi, 'map': tag, 'model': model}
    json.dump(design, open(f'{SCR}/b1_design_refine.json', 'w')); json.dump(meta, open(f'{SCR}/b1_refine_meta.json', 'w'), indent=1)
    print('designs', len(design), 'jobs', len(design) * len(tiles))
elif stage == 'held':
    sel = json.load(open(f'{SCR}/b1_selected.json'))
    HELD = mk.HELD; assert len(HELD) == 255
    design = []
    for tag, rho in MAPS.items():
        for model in 'CER':
            p = sel[tag][model]['params']
            for rep in range(3):
                design.append(dict(design=f'pm_{tag}_ho_{model}_rep{rep}', model=model, rho=rho, rep=rep, seed_off=8400017,
                                   tiles=HELD, params=p, opts=OPTS))
    json.dump(design, open(f'{SCR}/b1_design_held.json', 'w'))
    print('designs', len(design), 'jobs', len(design) * len(HELD))
