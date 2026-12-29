#!/usr/bin/env python3
"""Summarise Test B raw simulation output into test_b_results.json (genome-weighted rates, label-swap ratios, stratum enrichments)."""
import os, sys, json, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
raw = json.load(open(sys.argv[1] if len(sys.argv) > 1 else HERE + '/_scratch/test_b_raw.json'))
outp = sys.argv[2] if len(sys.argv) > 2 else HERE + '/test_b_results.json'
SC = raw['scenarios']; CE = {c['name']: c for c in raw['cells']}
KEYS = ['A625', 'fwd', 'swap', 'fwd2', 'swap2', 'fwd_b10', 'swap_b10', 'fwd_b15', 'swap_b15', 'fwd_mut', 'swap_mut', 'fwd_b15_mut', 'swap_b15_mut']
agg = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.Counter()))
for r in raw['results']:
    a = agg[r['sci']][r['cell']]; a['n_grid'] += r['n_grid']
    for k in KEYS: a[k + '_w'] += r[k]['windows']; a[k + '_l'] += r[k]['loci']; a[k + '_c'] += r[k]['clusters']
REICH = dict(window_rate=1576 / 2.875e6, loci_per_Gb=141 / 2.875, clusters_per_Gb=66 / 2.875, p_real_claim=0.77, loci_frac_in_cell_g00=69 / 141)
out = dict(reich_reference=REICH, note='Reich reference rates use 1,576 windows / 141 loci / 66 clusters over ~2.875 Gb of chromosomes 1-22 (approximate denominator).', scenarios={})
for si, sc in enumerate(SC):
    A = agg[si]; S = {}
    grid = [c for c in CE.values() if c['weight'] > 0]; W = sum(c['weight'] for c in grid)
    for k in KEYS:
        rate = {c: A[c][k + '_w'] / A[c]['n_grid'] for c in A}
        gw = sum(CE[c]['weight'] * rate[c] for c in rate if CE[c]['weight'] > 0) / W
        lw = sum(CE[c]['weight'] * A[c][k + '_l'] / (A[c]['n_grid'] / 1e6) for c in A if CE[c]['weight'] > 0) / W  # loci per Gb
        cw = sum(CE[c]['weight'] * A[c][k + '_c'] / (A[c]['n_grid'] / 1e6) for c in A if CE[c]['weight'] > 0) / W
        # share of expected genome-wide hits (windows) falling into each grid cell; hit-weighted medians of cell r and B
        contrib = {c: CE[c]['weight'] * rate[c] for c in rate if CE[c]['weight'] > 0}; tot = sum(contrib.values())
        d = dict(genome_window_rate=gw, genome_loci_per_Gb=lw, genome_clusters_per_Gb=cw, total_windows=int(sum(A[c][k + '_w'] for c in A)))
        if tot > 0:
            items = sorted(contrib.items(), key=lambda x: CE[x[0]]['B']); cum = np.cumsum([v for _, v in items]) / tot
            d['hit_weighted_median_B'] = CE[items[int(np.searchsorted(cum, 0.5))][0]]['B']
            items = sorted(contrib.items(), key=lambda x: CE[x[0]]['r']); cum = np.cumsum([v for _, v in items]) / tot
            d['hit_weighted_median_r'] = CE[items[int(np.searchsorted(cum, 0.5))][0]]['r']
            d['share_in_g00'] = contrib.get('g00', 0) / tot
            d['share_lowest_B_quintile'] = sum(v for c, v in contrib.items() if c.endswith('0') and c.startswith('g')) / tot
            d['share_lowest_r_quintile'] = sum(v for c, v in contrib.items() if c.startswith('g0')) / tot
        for nm in ['reich_loci_frozen', 'reich_loci_shifted', 'cluster_frozen', 'genome_median', 'g00', 'g44']:
            if nm in A: d['rate_' + nm] = rate[nm]; d['loci_per_Gb_' + nm] = A[nm][k + '_l'] / (A[nm]['n_grid'] / 1e6); d['windows_' + nm] = int(A[nm][k + '_w'])
        S[k] = d
    def ratio(f, s):
        a, b = S[f]['genome_window_rate'], S[s]['genome_window_rate']
        return dict(fwd_over_swap=(a / b) if b > 0 else None, implied_p_real=(1 - b / a) if a > 0 else None)
    S['label_swap'] = {tag: ratio(f, s) for tag, f, s in [('raw_4v2', 'fwd', 'swap'), ('raw_2v2', 'fwd2', 'swap2'), ('blur10', 'fwd_b10', 'swap_b10'),
        ('blur15', 'fwd_b15', 'swap_b15'), ('mut', 'fwd_mut', 'swap_mut'), ('blur15_mut', 'fwd_b15_mut', 'swap_b15_mut')]}
    def enr(k, a_, b_):
        x, y = S[k].get('rate_' + a_), S[k].get('rate_' + b_)
        return (x / y) if (x is not None and y) else None
    S['enrichment'] = {k: dict(cluster_vs_genome_median=enr(k, 'cluster_frozen', 'genome_median'), reich_frozen_vs_shifted=enr(k, 'reich_loci_frozen', 'reich_loci_shifted'),
                               reich_frozen_vs_genome_median=enr(k, 'reich_loci_frozen', 'genome_median')) for k in KEYS}
    S['simulated_Mb_per_cell'] = {c: A[c]['n_grid'] / 1000 for c in list(A)[:1]}
    out['scenarios'][sc['name']] = dict(spec=sc, **S)
json.dump(out, open(outp, 'w'), indent=1)
# compact print
for nm, S in out['scenarios'].items():
    f = S['fwd']; s = S['swap']
    print(nm, 'fwd %.2e loci/Gb %.1f cl/Gb %.1f | swap %.2e | ratio raw %s mut %s b15mut %s | medB %s medr %s g00 %s | A625 %.3f | fwd_mut %.2e loci %.1f | b15mut %.2e' % (
        f['genome_window_rate'], f['genome_loci_per_Gb'], f['genome_clusters_per_Gb'], s['genome_window_rate'],
        *[(None if S['label_swap'][t]['fwd_over_swap'] is None else round(S['label_swap'][t]['fwd_over_swap'], 2)) for t in ['raw_4v2', 'mut', 'blur15_mut']],
        f.get('hit_weighted_median_B'), f.get('hit_weighted_median_r'), None if 'share_in_g00' not in f else round(f['share_in_g00'], 3),
        S['A625']['genome_window_rate'], S['fwd_mut']['genome_window_rate'], S['fwd_mut']['genome_loci_per_Gb'], S['fwd_b15_mut']['genome_window_rate']))
