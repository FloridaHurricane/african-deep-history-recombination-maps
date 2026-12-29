#!/usr/bin/env python3
"""Summarise Test D raw output into test_d_results.json: genome-weighted rates and label-swap ratios (as in Test B) plus
Extended Data Table 1-style locus profiles (crown nesting, TAfr+Nea minus TAfr gap, African TMRCA percentile, TAfr+Den tail)."""
import os, sys, json, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
raw = json.load(open(sys.argv[1] if len(sys.argv) > 1 else HERE + '/_scratch/test_d_raw.json'))
SC = raw['scenarios']; CE = {c['name']: c for c in raw['cells']}
GEN = [c for c in CE.values() if c['weight'] > 0]; W = sum(c['weight'] for c in GEN)
REICH = dict(window_rate=1576 / 2.875e6, loci_per_Gb=141 / 2.875, share_lowest_B_quintile=94 / 141, fwd_over_swap=4.35,
             frac_nested=0.362, gap_median_ka=14.0, TAfr_pct_median=10.0, frac_TAfr_pct_le10=0.504, frac_TAfrDen_gt_1000ka=0.773, frac_TAfrDen_gt_1200ka=0.631)
ta = json.load(open(HERE + '/test_a_results.json'))
REICH['share_lowest_B_quintile'] = sum(c['reich_loci'] for c in ta['rB_grid']['cells'] if c['B_bin'] == 0) / 141
def wmed(x, w):
    x = np.asarray(x, float); w = np.asarray(w, float)
    if len(x) == 0 or w.sum() <= 0: return None
    o = np.argsort(x); c = np.cumsum(w[o]) / w.sum(); return float(x[o][np.searchsorted(c, 0.5)])
by = collections.defaultdict(list)
for r in raw['results']: by[r['sci']].append(r)
out = dict(reich_targets=REICH, scenarios={}, note='Loci are runs of hit grid points within 5 kb; locus node ages are means over the locus hit windows of true-tree TMRCAs (ka). Nested = rounded mean TAfr+Nea equals rounded mean TAfr (integer ka, as printed in Extended Data Table 1). Percentile = position of locus mean TAfr in the scenario genome-weighted distribution of TAfr over all grid points.')
for si, sc in enumerate(SC):
    R = by[si]; A = collections.defaultdict(collections.Counter); hist = collections.defaultdict(lambda: np.zeros(5000)); LS = collections.defaultdict(list)
    for r in R:
        a = A[r['cell']]; a['n_grid'] += r['n_grid']
        for k in ['A625', 'fwd', 'swap', 'fwd_mut', 'swap_mut', 'fwd_b15_mut', 'swap_b15_mut']: a[k + '_w'] += r[k]['windows']; a[k + '_l'] += r[k]['loci']
        hist[r['cell']][r['hist']] += r['histv']
        for k in ['fwd', 'fwd_b15_mut']:
            for L in r[k]['loci_stats']: LS[(k, r['cell'])].append(L)
    # genome-weighted TAfr distribution
    gh = sum(CE[c]['weight'] * hist[c] / A[c]['n_grid'] for c in hist if CE[c]['weight'] > 0) / W; gcdf = np.cumsum(gh) / gh.sum()
    S = dict(spec=sc)
    for k in ['A625', 'fwd', 'swap', 'fwd_mut', 'swap_mut', 'fwd_b15_mut', 'swap_b15_mut']:
        rate = {c: A[c][k + '_w'] / A[c]['n_grid'] for c in A}
        contrib = {c: CE[c]['weight'] * rate[c] for c in rate if CE[c]['weight'] > 0}; tot = sum(contrib.values())
        S[k] = dict(genome_window_rate=tot / W, genome_loci_per_Gb=sum(CE[c]['weight'] * A[c][k + '_l'] / (A[c]['n_grid'] / 1e6) for c in A if CE[c]['weight'] > 0) / W,
                    share_lowest_B_quintile=(sum(v for c, v in contrib.items() if c.startswith('g') and c.endswith('0')) / tot) if tot > 0 else None,
                    rate_reich_loci_frozen=rate.get('reich_loci_frozen'))
    def rt(f, s):
        a, b = S[f]['genome_window_rate'], S[s]['genome_window_rate']; return (a / b) if b > 0 else None
    S['fwd_over_swap'] = dict(raw=rt('fwd', 'swap'), mut=rt('fwd_mut', 'swap_mut'), blur15_mut=rt('fwd_b15_mut', 'swap_b15_mut'))
    prof = {}
    for k in ['fwd', 'fwd_b15_mut']:
        for wmode in ['genome', 'reich_strata', 'reich_cell_only']:
            rows = []; ws = []; cover = 0
            for c in CE:
                L = LS.get((k, c), [])
                if wmode == 'genome':
                    if CE[c]['weight'] <= 0 or not L: continue
                    w = CE[c]['weight'] / (A[c]['n_grid'] / 1e6)
                elif wmode == 'reich_strata':
                    if CE[c]['weight'] <= 0 or CE[c]['reich_loci'] == 0: continue
                    if not L: continue
                    cover += CE[c]['reich_loci']; w = CE[c]['reich_loci'] / len(L)
                else:
                    if c != 'reich_loci_frozen' or not L: continue
                    w = 1.0
                for Lr in L: rows.append(Lr); ws.append(w)
            if not rows: prof[f'{k}|{wmode}'] = dict(n_loci=0); continue
            M = np.array(rows, float); ws = np.array(ws); tA, tAN, tAD = M[:, 3], M[:, 4], M[:, 5]
            gap = np.round(tAN) - np.round(tA); pct = 100 * gcdf[np.clip(tA.astype(int), 0, 4999)]
            wm = lambda m: float(np.sum(ws * m) / ws.sum())
            d = dict(n_loci=int(len(rows)), frac_nested=wm(gap == 0), gap_median_ka=wmed(gap, ws), TAfr_median_ka=wmed(tA, ws), TAfr_pct_median=wmed(pct, ws),
                     frac_TAfr_pct_le10=wm(pct <= 10), frac_TAfrDen_gt_1000ka=wm(tAD > 1000), frac_TAfrDen_gt_1200ka=wm(tAD > 1200),
                     frac_window_nested_mean=wm(M[:, 7]), frac_TAfr_ge_600=wm(np.round(tA) >= 600))
            if wmode == 'reich_strata': d['reich_loci_covered'] = cover
            prof[f'{k}|{wmode}'] = d
    S['table_profile'] = prof
    out['scenarios'][sc['name']] = S
json.dump(out, open(HERE + '/test_d_results.json', 'w'), indent=1)
for nm, S in out['scenarios'].items():
    p = S['table_profile'].get('fwd_b15_mut|genome', {}); q = S['table_profile'].get('fwd|reich_strata', {})
    g = lambda x, k: (None if x.get(k) is None else round(x[k], 3))
    print(nm, 'loci/Gb', round(S['fwd']['genome_loci_per_Gb'], 1), 'b15mut loci/Gb', round(S['fwd_b15_mut']['genome_loci_per_Gb'], 1), 'lowB', g(S['fwd'], 'share_lowest_B_quintile'),
          'ratio', {k: (None if v is None else round(v, 2)) for k, v in S['fwd_over_swap'].items()},
          '| b15mut-genome n', p.get('n_loci'), 'nest', g(p, 'frac_nested'), 'gap', p.get('gap_median_ka'), 'pct', g(p, 'TAfr_pct_median'), 'Den1200', g(p, 'frac_TAfrDen_gt_1200ka'),
          '| fwd-reichstrata n', q.get('n_loci'), 'nest', g(q, 'frac_nested'), 'gap', q.get('gap_median_ka'), 'pct', g(q, 'TAfr_pct_median'), 'Den1200', g(q, 'frac_TAfrDen_gt_1200ka'))
