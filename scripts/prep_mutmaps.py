#!/usr/bin/env python3
"""Exact-filter replay, step 0: real-accessibility mutation maps and real positional >=80 window flags per 5 Mb tile.
Reuses the Path 1 / joint-trap HGSVC3 tabix-index SNV-density proxy verbatim (exec of its loader section). Local only, 0 downloads.
Author: R. Taylor."""
import os, sys, pickle, time
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
ZD = os.path.join(INPUTS, 'simulation_library', 'zero_download_diagnostics') + '/'
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.join(ROOT, '_scratch'); os.makedirs(SCR, exist_ok=True)
src = open(ZD + 'joint_trap_b_stratified_check.py').read()
cut = src.index('# ---------------- arms')
ns = {'__file__': ZD + 'joint_trap_b_stratified_check.py', '__name__': 'jt_loader'}
exec(compile(src[:cut], 'jt_loader', 'exec'), ns)
tiles = ns['tiles']; raw_count = ns['raw_count']; CAL = ns['CAL']; pass_rule_interval = ns['pass_rule_interval']
BIN = 10_000; NB = 500; NW = 498; WIN = 30_000
out = {}
allraw = []
for t in tiles:
    c = t['chrom']; k = CAL[c]['k']
    a = t['s0'] + np.arange(NB) * BIN
    cnt = k * raw_count(c, a, a + BIN)  # expected scanner-filtered SNVs per 10 kb bin
    allraw.append(cnt)
    ws = t['s0'] + np.arange(NW) * BIN
    p80 = pass_rule_interval(c, ws, np.full(NW, WIN))
    out[t['tile_id']] = {'chrom': c, 's0': t['s0'], 'cnt10k': cnt, 'real_pos_pass': p80}
mean_cnt = float(np.mean(np.concatenate(allraw)))
caps = []
for tid, d in out.items():
    rel = d['cnt10k'] / mean_cnt
    # dip-preserving, peak-capped: keep local dips (accessibility / mappability / real low density), cap local peaks at the
    # +/-80 kb running mean so that a deep tract's own excess divergence is not written back into the simulated mutation rate.
    ker = np.ones(17) / 17.0
    pad = np.pad(rel, 8, mode='edge'); sm = np.convolve(pad, ker, mode='valid')
    d['rel_raw'] = rel; d['rel_cap'] = np.minimum(rel, sm); caps.append(d['rel_cap'])
mc = float(np.mean(np.concatenate(caps)))
for d in out.values():
    d['rel_cap'] = d['rel_cap'] / mc
allp = np.concatenate([d['real_pos_pass'] for d in out.values()])
z = np.concatenate([d['rel_cap'] for d in out.values()])
summ = {'n_tiles': len(out), 'mean_filtered_snvs_per_10kb': round(mean_cnt, 3), 'cap_renorm_factor': round(1 / mc, 4),
        'real_positional_window_pass_frac_in_tiles': round(float(allp.mean()), 4),
        'rel_cap_quantiles_1_5_25_50_75_95_99': [round(float(q), 3) for q in np.percentile(z, [1, 5, 25, 50, 75, 95, 99])],
        'frac_bins_rel_below_0.3': round(float((z < 0.3).mean()), 4)}
pickle.dump({'tiles': out, 'summary': summ}, open(os.path.join(SCR, 'mutmaps.pkl'), 'wb'))
print(summ)
