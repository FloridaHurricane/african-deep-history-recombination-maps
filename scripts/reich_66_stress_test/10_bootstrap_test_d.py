#!/usr/bin/env python3
"""Monte Carlo uncertainty for Test D: bootstrap over the 10 independent 20 Mb replicates within each cell (200 resamples).
Reports 95% intervals for the key metrics; writes test_d_bootstrap.json."""
import os, json, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
raw = json.load(open(HERE + '/_scratch/test_d_raw.json'))
SC = raw['scenarios']; CE = {c['name']: c for c in raw['cells']}; REPS = raw['reps']
G = [c for c in CE if CE[c]['weight'] > 0]; W = sum(CE[c]['weight'] for c in G)
rng = np.random.default_rng(20261229); NB = 200
def wmed(x, w):
    if len(x) == 0 or w.sum() <= 0: return np.nan
    o = np.argsort(x); c = np.cumsum(w[o]) / w.sum(); return float(x[o][np.searchsorted(c, 0.5)])
out = {}
for si, sc in enumerate(SC):
    U = {}
    for r in raw['results']:
        if r['sci'] != si: continue
        L1 = np.array([l[:8] for l in r['fwd']['loci_stats']], float).reshape(-1, 8); L2 = np.array([l[:8] for l in r['fwd_b15_mut']['loci_stats']], float).reshape(-1, 8)
        U[(r['cell'], r['rep'])] = dict(n=r['n_grid'], fl=r['fwd']['loci'], fw=r['fwd']['windows'], sw=r['swap']['windows'], fbw=r['fwd_b15_mut']['windows'], sbw=r['swap_b15_mut']['windows'], L1=L1, L2=L2)
    def metrics(mult):
        agg = {c: collections.Counter() for c in CE}; LL1 = collections.defaultdict(list); LL2 = collections.defaultdict(list)
        for (c, rp), u in U.items():
            m = mult[c][rp]
            if m == 0: continue
            for k in ['n', 'fl', 'fw', 'sw', 'fbw', 'sbw']: agg[c][k] += m * u[k]
            for _ in range(m): LL1[c].append(u['L1']); LL2[c].append(u['L2'])
        rate = lambda c, k: agg[c][k] / agg[c]['n']
        g = lambda k: sum(CE[c]['weight'] * rate(c, k) for c in G) / W
        lpg = sum(CE[c]['weight'] * agg[c]['fl'] / (agg[c]['n'] / 1e6) for c in G) / W
        tot = sum(CE[c]['weight'] * rate(c, 'fw') for c in G)
        lowB = (sum(CE[c]['weight'] * rate(c, 'fw') for c in G if c.endswith('0')) / tot) if tot > 0 else np.nan
        ratio = g('fbw') / g('sbw') if g('sbw') > 0 else np.nan
        res = dict(loci_per_Gb=lpg, share_lowest_B=lowB, fwd_over_swap_blur15_mut=ratio)
        for tag, LL, mode in [('truetree_reich_strata', LL1, 'reich'), ('blur15mut_genome', LL2, 'genome')]:
            X = []; Wt = []
            for c in G:
                if not LL[c]: continue
                M = np.vstack(LL[c]) if LL[c] else np.zeros((0, 8))
                if len(M) == 0: continue
                if mode == 'reich':
                    if CE[c]['reich_loci'] == 0: continue
                    w = CE[c]['reich_loci'] / len(M)
                else: w = CE[c]['weight'] / (agg[c]['n'] / 1e6)
                X.append(M); Wt.append(np.full(len(M), w))
            if not X: res[tag + '_nested'] = np.nan; res[tag + '_gap'] = np.nan; continue
            M = np.vstack(X); w = np.concatenate(Wt); gap = np.round(M[:, 4]) - np.round(M[:, 3])
            res[tag + '_nested'] = float(np.sum(w * (gap == 0)) / w.sum()); res[tag + '_gap'] = wmed(gap, w)
        return res
    base = metrics({c: [1] * REPS for c in CE})
    boots = []
    for b in range(NB):
        mult = {c: np.bincount(rng.integers(0, REPS, REPS), minlength=REPS).tolist() for c in CE}
        boots.append(metrics(mult))
    out[sc['name']] = {k: dict(point=base[k], lo95=float(np.nanpercentile([x[k] for x in boots], 2.5)), hi95=float(np.nanpercentile([x[k] for x in boots], 97.5))) for k in base}
    print(sc['name'], {k: (round(v['point'], 3), round(v['lo95'], 3), round(v['hi95'], 3)) for k, v in out[sc['name']].items()}, flush=True)
json.dump(dict(n_boot=NB, unit='20 Mb replicate within cell', scenarios=out), open(HERE + '/test_d_bootstrap.json', 'w'), indent=1)
