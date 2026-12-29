#!/usr/bin/env python3
"""Test C (additional analysis): Extended Data Table 1 subset audits on the 141 Reich loci, reusing the exact Test A pipeline
(02_test_a_empirical.py is executed verbatim up to its output step; same seed, same 56,400 controls).
C1 neutral subset (multi-kb, intergenic / unconstrained); C2 high-confidence subset (P(real) >= 0.8, multi-kb) vs stratum-matched controls;
C3 heaping / discretisation audit of printed node ages; C4 recombination vs controls matched on the broad 2 Mb rate (not the frozen fine-scale rate).
Local files only, 0 downloads."""
import os, json, numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(HERE + '/02_test_a_empirical.py').read(); cut = src.index('res = dict(loeuf=')
ns = {'__file__': HERE + '/02_test_a_empirical.py', '__name__': 'test_a_reuse'}
exec(compile(src[:cut], '02_test_a_empirical.py', 'exec'), ns)
V, loci, IS_R, ctrlmask, STR, NL, loeuf, SEED = ns['V'], ns['loci'], ns['IS_R'], ns['ctrlmask'], ns['STR'], ns['NL'], ns['loeuf'], ns['SEED']
chrom, S38, E38, PY, rate, bq = ns['chrom'], ns['S38'], ns['E38'], ns['PY'], ns['rate'], ns['bq']
assert NL == 141 and IS_R[:NL].all() and not IS_R[NL:].any()
N = len(chrom)
span = np.array([x['span_kb_tbl'] for x in loci], float); pr = np.array([x['p_real'] for x in loci]); tafr = np.array([x['TAfr'] for x in loci], float)
tnea = np.array([x['TAfrNea'] for x in loci], float); tden = np.array([x['TAfrDen'] for x in loci], float); pct = np.array([x['TAfr_pct'] for x in loci], float)
clus = np.array([x['cluster'] for x in loci]); gene = V['gene'][:NL]; lo = loeuf[:NL]; gap = tnea - tafr

def perm(v, idx, strv, seed):
    pools = [np.where(ctrlmask & (strv == strv[j]) & ~np.isnan(v))[0] for j in idx]
    ok = [(j, p) for j, p in zip(idx, pools) if len(p) >= 30 and not np.isnan(v[j])]
    if len(ok) < 3: return dict(n=len(ok))
    obs = float(np.mean([v[j] for j, _ in ok])); g = np.random.default_rng(seed); sims = np.zeros(10000)
    for j, p in ok: sims += v[p[g.integers(0, len(p), 10000)]]
    sims /= len(ok)
    return dict(n=len(ok), obs_mean=obs, matched_null_mean=float(sims.mean()), perm_p_two_sided=float(min(1.0, 2 * min(np.mean(sims >= obs), np.mean(sims <= obs)) + 1e-4)))

def profile(m):
    m = np.asarray(m, bool)
    if m.sum() == 0: return dict(n_loci=0)
    return dict(n_loci=int(m.sum()), n_clusters=int(len(set(clus[m]))), frac_TAfrDen_gt_1000ka=float(np.mean(tden[m] > 1000)), frac_TAfrDen_gt_1200ka=float(np.mean(tden[m] > 1200)),
                p_real_median=float(np.median(pr[m])), frac_gap_zero=float(np.mean(gap[m] == 0)), gap_median_ka=float(np.median(gap[m])),
                TAfr_pct_median=float(np.median(pct[m])), frac_TAfr_pct_le10=float(np.mean(pct[m] <= 10)),
                ks_TAfr_pct_uniform_p=float(stats.kstest(pct[m] / 100.0, 'uniform').pvalue) if m.sum() >= 5 else None)
def contrast(m):
    m = np.asarray(m, bool); o = ~m
    if m.sum() < 3 or o.sum() < 3: return {}
    t = lambda a: float(stats.fisher_exact([[int(a[m].sum()), int((~a[m]).sum())], [int(a[o].sum()), int((~a[o]).sum())]])[1])
    return dict(fisher_p_TAfrDen_gt_1000=t(tden > 1000), fisher_p_gap_zero=t(gap == 0), mw_p_p_real=float(stats.mannwhitneyu(pr[m], pr[o]).pvalue))

res = dict(meta=dict(script='07_test_c_empirical.py', reuses='02_test_a_empirical.py (verbatim, same seed)', n_loci=NL, n_controls=int(ctrlmask.sum())))
# ---- C1 neutral subset ----
multi = span > 1; intergenic = gene <= 0; uncon = intergenic | (lo > 0.6)
res['C1_neutral_subset'] = dict(definition=dict(strict='span > 1 kb and no GENCODE gene overlap', relaxed='span > 1 kb and (no gene overlap or min LOEUF > 0.6)'),
    all_loci=profile(np.ones(NL, bool)), n_intergenic_any_span=int(intergenic.sum()), n_loeuf_gt_0_6=int(np.sum(lo > 0.6)), n_multi_kb=int(multi.sum()),
    strict=profile(multi & intergenic), strict_vs_rest=contrast(multi & intergenic), relaxed=profile(multi & uncon), relaxed_vs_rest=contrast(multi & uncon),
    single_gridpoint=profile(~multi), multi_kb=profile(multi), multi_vs_single=contrast(multi))
# ---- C2 high-confidence subsets vs matched controls ----
covs = dict(B=V['B'], exon=V['exon'], rec=V['rec'], phastcons=V['phastcons'], loeuf=loeuf)
C2 = {}
for nm, m in [('p_real_ge_0_8_and_multi_kb', (pr >= 0.8) & multi), ('p_real_ge_0_8', pr >= 0.8), ('p_real_lt_0_8', pr < 0.8), ('multi_kb', multi), ('single_gridpoint', ~multi)]:
    idx = np.where(m)[0]
    C2[nm] = dict(profile=profile(m), matched={k: perm(v, idx, STR, SEED + 100 + i) for i, (k, v) in enumerate(covs.items())})
res['C2_high_confidence'] = C2
# ---- C3 heaping / discretisation audit ----
H = {}
for nm, v in [('TAfr', tafr), ('TAfrNea', tnea), ('TAfrDen', tden)]:
    vals, cnts = np.unique(v, return_counts=True); top = np.argsort(-cnts)[:5]
    H[nm] = dict(n_distinct=int(len(vals)), max=float(v.max()), min=float(v.min()), top_values=[[float(vals[i]), int(cnts[i])] for i in top],
                 frac_multiple_of_100=float(np.mean(v % 100 == 0)), frac_multiple_of_50=float(np.mean(v % 50 == 0)))
z = gap == 0; heap = np.isin(tafr, [600, 613])
H['gap_zero_loci'] = dict(n=int(z.sum()), frac_at_600_or_613=float(np.mean(heap[z])), frac_at_600_or_613_nonzero_gap=float(np.mean(heap[~z])),
    fisher_p=float(stats.fisher_exact([[int((z & heap).sum()), int((z & ~heap).sum())], [int((~z & heap).sum()), int((~z & ~heap).sum())]])[1]),
    TAfr_median_gap_zero=float(np.median(tafr[z])), TAfr_median_gap_nonzero=float(np.median(tafr[~z])),
    p_real_median_gap_zero=float(np.median(pr[z])), p_real_median_gap_nonzero=float(np.median(pr[~z])), mw_p_real=float(stats.mannwhitneyu(pr[z], pr[~z]).pvalue))
res['C3_heaping_audit'] = H
# ---- C4 broad-rate-matched recombination control ----
broad = np.full(N, np.nan)
for c in set(chrom.tolist()):
    ix = np.where(chrom == c)[0]; mid = (S38[ix] + E38[ix]) // 2
    broad[ix] = rate(PY, c, np.maximum(mid - 1_000_000, 0), mid + 1_000_000)
bqq = np.nanpercentile(broad[ctrlmask], [25, 50, 75])
def st2(i): return (int(np.searchsorted(bqq, broad[i], side='right')), int(np.searchsorted(bq, V['B'][i], side='right')) if not np.isnan(V['B'][i]) else -1, int(V['gene'][i] >= 0.999))
STR2 = np.array([hash(st2(i)) for i in range(N)])
idx = np.arange(NL)
res['C4_broad_rate_matched'] = dict(definition='controls matched on broad 2 Mb Pyrho rate quartile x B tertile x fully-genic',
    broad_rate_median_loci=float(np.nanmedian(broad[:NL])), broad_rate_median_ctrl=float(np.nanmedian(broad[ctrlmask])),
    mw_p_broad=float(stats.mannwhitneyu(broad[:NL][~np.isnan(broad[:NL])], broad[ctrlmask][~np.isnan(broad[ctrlmask])]).pvalue),
    matched={k: perm(V[k], idx, STR2, SEED + 200 + i) for i, k in enumerate(['rec', 'rec_shift', 'rec_flank50', 'B'])},
    frozen_quartile_matched_reference={k: perm(V[k], idx, STR, SEED + 300 + i) for i, k in enumerate(['rec', 'rec_shift'])})
json.dump(res, open(HERE + '/test_c_results.json', 'w'), indent=1)
print(json.dumps(res, indent=0)[:6000])
