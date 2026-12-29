#!/usr/bin/env python3
"""Fitted model replay, step 2: build simulation designs (parameter draws, tile subsets, map preservation).
Train chromosomes (odd: chr1,3,...,21) are used for the parameter sweep / surrogate fit; held-out chromosomes (even) are
used only for the final evaluation (validate on held-out chromosomes).
Usage: 02_make_designs.py <stage>   stage = sweep | pilotfix
Author: R. Taylor."""
import os, sys, json
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
sys.path.insert(0, os.path.join(INPUTS, 'simulation_library'))
import gatelib as g
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.join(ROOT, '_scratch')
TILES = g.build_tiles()
TRAIN = [t['tile_id'] for t in TILES if int(t['chrom'][3:]) % 2 == 1]
HELD = [t['tile_id'] for t in TILES if int(t['chrom'][3:]) % 2 == 0]

# parameter ranges (fit ranges; wider than the old priors so the fit is not boxed in by them)
SHARED = {'Ne_AFR': ('u', 9000, 34000), 'mu': ('u', 1.00e-8, 1.60e-8), 'east_ratio': ('u', 0.4, 1.2), 'T_we_ka': ('u', 10, 90),
          'm_we': ('lu', 1e-6, 1e-3), 'bf_frac': ('u', 0.0, 0.10), 'bf_gen': ('u', 80, 170),
          'f_bantu': ('u', 0.0, 0.70), 'bantu_gen': ('u', 40, 160)}
SPEC = {
    'C': {'T_split_Ma': ('u', 0.4, 2.2), 'T_event_ka': ('u', 30, 450), 'f_share': ('u', 0.02, 0.50), 'Ne_minor': ('lu', 2000, 40000)},
    'E': {'T_split_Ma': ('u', 0.4, 2.2), 'T_event_ka': ('u', 30, 450), 'f_share': ('u', 0.02, 0.50), 'Ne_minor': ('lu', 2000, 40000),
          'm_stem': ('lu', 1e-6, 5e-4)},
    'R': {'T_split_R_Ma': ('u', 0.8, 2.6), 'T_join_ka': ('u', 100, 650), 'gamma': ('u', 0.05, 0.50), 'Ne_B': ('lu', 3000, 40000),
          'Ne_bott': ('lu', 500, 15000), 'bott_dur_ka': ('u', 20, 400)},
}
FIXED = {'adm_frac': 0.17, 'adm_gen': 11.0}

def lhs(rng, ranges, n):
    keys = list(ranges); U = np.zeros((n, len(keys)))
    for j in range(len(keys)):
        U[:, j] = (rng.permutation(n) + rng.random(n)) / n
    out = []
    for i in range(n):
        p = {}
        for j, k in enumerate(keys):
            kind, a, b = ranges[k]
            p[k] = float(a + U[i, j] * (b - a)) if kind == 'u' else float(np.exp(np.log(a) + U[i, j] * (np.log(b) - np.log(a))))
        out.append(p)
    return out

def valid(p, model):
    """time ordering constraints"""
    t_we = p['T_we_ka']
    if model in ('C', 'E'):
        return p['T_event_ka'] > t_we + 5 and p['T_split_Ma'] * 1000 > p['T_event_ka'] + 50
    return p['T_join_ka'] > t_we + 5 and p['T_split_R_Ma'] * 1000 > p['T_join_ka'] + p['bott_dur_ka'] + 50

def draw_valid(rng, model, n):
    ranges = dict(SHARED); ranges.update(SPEC[model]); out = []
    while len(out) < n:
        for p in lhs(rng, ranges, n):
            if valid(p, model) and len(out) < n:
                p.update(FIXED); out.append(p)
    return out

def subset(tiles, n, seed):
    rng = np.random.default_rng(seed)
    idx = np.linspace(0, len(tiles) - 1, n).round().astype(int)  # spread across chromosomes
    return [tiles[i] for i in sorted(set(idx))]

def main():
    stage = sys.argv[1]
    if stage == 'sweep':
        n_par = int(sys.argv[2]); n_tiles = int(sys.argv[3]); rho = float(sys.argv[4])
        tiles = subset(TRAIN, n_tiles, 1)
        design = []; params = {}
        for mi, model in enumerate('CER'):
            rng = np.random.default_rng(311000 + mi)
            P = draw_valid(rng, model, n_par)
            for k, p in enumerate(P):
                did = f'sw_{model}_{k:02d}'
                params[did] = p
                design.append(dict(design=did, model=model, rho=rho, rep=0, tiles=tiles, params=p,
                                   opts={'missing': True, 'callability': True, 'gap_bp': 2000}))
        json.dump(design, open(os.path.join(SCR, 'design_sweep.json'), 'w'))
        json.dump({'params': params, 'tiles': tiles, 'train_tiles': len(TRAIN), 'held_tiles': len(HELD)}, open(os.path.join(SCR, 'sweep_params.json'), 'w'), indent=1)
        print('sweep designs', len(design), 'tiles', len(tiles), 'jobs', len(design) * len(tiles))

if __name__ == '__main__':
    main()
