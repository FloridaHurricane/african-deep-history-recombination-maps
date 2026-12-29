#!/usr/bin/env python3
"""Blurred (15% log-normal node-age blur + two-mutation filter) nesting and gap measured INSIDE the cluster-locus stratum
(same reich_strata weighting as the true-tree cluster-stratum profile: each cell weighted by its count of the 141 loci).
Uses the preserved test_d_raw.json only (no new simulation). Bootstrap over the 10 x 20 Mb replicates within each cell,
200 resamples, with the same seed, scenario order and resampling draws as 10_bootstrap_test_d.py, so the true-tree
cluster-stratum intervals reproduce test_d_bootstrap.json exactly (consistency check). Writes test_d_blur_cluster_stratum.json."""
import os, json, collections, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
raw = json.load(open(HERE + '/test_d_raw.json'))
SC = raw['scenarios']; CE = {c['name']: c for c in raw['cells']}; REPS = raw['reps']
G = [c for c in CE if CE[c]['weight'] > 0]
U_ALL = collections.defaultdict(dict)
for r in raw['results']:
    U_ALL[r['sci']][(r['cell'], r['rep'])] = dict(L1=np.array([l[:8] for l in r['fwd']['loci_stats']], float).reshape(-1, 8),
                                                  L2=np.array([l[:8] for l in r['fwd_b15_mut']['loci_stats']], float).reshape(-1, 8))
CELL26 = [c for c in raw['cells'] if c['weight'] == 0]
GRID_LOCI = int(sum(c['reich_loci'] for c in raw['cells']))
del raw
rng = np.random.default_rng(20261229)
NB = 200
def wmed(x, w):
    if len(x) == 0 or w.sum() <= 0: return np.nan
    o = np.argsort(x); c = np.cumsum(w[o]) / w.sum(); return float(x[o][np.searchsorted(c, 0.5)])
def run(si):
    U = U_ALL[si]
    def metrics(mult):
        LL = {'truetree': collections.defaultdict(list), 'blur15mut': collections.defaultdict(list)}
        for (c, rp), u in U.items():
            m = mult[c][rp]
            for _ in range(m): LL['truetree'][c].append(u['L1']); LL['blur15mut'][c].append(u['L2'])
        res = {}
        for tag in ['truetree', 'blur15mut']:
            X = []; Wt = []; cov = 0
            for c in G:
                if CE[c]['reich_loci'] == 0 or not LL[tag][c]: continue
                M = np.vstack(LL[tag][c])
                if len(M) == 0: continue
                X.append(M); Wt.append(np.full(len(M), CE[c]['reich_loci'] / len(M))); cov += CE[c]['reich_loci']
            if not X: res[tag + '_cluster_stratum_nested'] = np.nan; res[tag + '_cluster_stratum_gap'] = np.nan; continue
            M = np.vstack(X); w = np.concatenate(Wt); gap = np.round(M[:, 4]) - np.round(M[:, 3])
            res[tag + '_cluster_stratum_nested'] = float(np.sum(w * (gap == 0)) / w.sum()); res[tag + '_cluster_stratum_gap'] = wmed(gap, w)
            res[tag + '_cluster_stratum_n_loci'] = int(len(M)); res[tag + '_cluster_stratum_loci_covered'] = int(cov)
        return res
    base = metrics({c: [1] * REPS for c in CE})
    boots = [metrics({c: np.bincount(rng.integers(0, REPS, REPS), minlength=REPS).tolist() for c in CE}) for _ in range(NB)]
    o = {}
    for k in base:
        if k.endswith('n_loci') or k.endswith('covered'): o[k] = base[k]; continue
        v = [x[k] for x in boots]
        o[k] = dict(point=base[k], lo95=float(np.nanpercentile(v, 2.5)), hi95=float(np.nanpercentile(v, 97.5)))
    return SC[si]['name'], o
if __name__ == '__main__':
    T0 = time.time()
    R = [run(si) for si in range(len(SC))]   # sequential: shares one RNG stream exactly as 10_bootstrap_test_d.py
    out = dict(n_boot=NB, unit='20 Mb replicate within cell', weighting='cluster-locus stratum: each of the 25 grid cells weighted by its count of the 141 cluster loci (reich_strata), identical to the true-tree cluster-stratum profile',
               blur='15% log-normal node-age blur (log-scale SD 0.15) plus two-mutation filter (fwd_b15_mut), as in the genome-wide blurred column',
               source='test_d_raw.json (preserved Test D output; no new simulation)', cluster_loci_in_grid=GRID_LOCI, cell26=CELL26, runtime_s=round(time.time() - T0, 1), scenarios=dict(R))
    json.dump(out, open(HERE + '/test_d_blur_cluster_stratum.json', 'w'), indent=1)
    for n, o in R:
        print(n, {k: (v if isinstance(v, int) else (round(v['point'], 3), round(v['lo95'], 3), round(v['hi95'], 3))) for k, v in o.items()})
    print('runtime', round(time.time() - T0, 1))
