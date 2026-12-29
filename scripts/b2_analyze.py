#!/usr/bin/env python3
"""Stage B2 analysis. (1) Reproduction check: replicate 0 of the stored single-stem (S) and prior-draw split-and-rejoin (R) nulls
re-run with original seeds must reproduce the stored clean-locus and candidate counts. (2) Original (short-read parent-style) rule
under the refitted near-80/20 null (R-alt, 3 replicates). (3) DIRECT long-read rule applied identically to the real 4,257-interval
catalog and to every simulated null: Africa-only (no non-African haplotype in the scanner carrier group), >=5 derived
Denisovan-only alleles and > 2x the Neanderthal-only count among the interval's polarized diagnostic sites (caps 12 all / 8 TV);
mirror rule for Neanderthal-only. Author: R. Taylor. Local CPU only."""
import os, json, gzip, csv, pickle, collections
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
P9 = os.path.join(INPUTS, 'prior_analyses') + '/'
SCR = os.path.join(ROOT, '_scratch')
OUT = os.path.join(ROOT, 'results', 'b2_direct_denisovan_rule.json')
CLASSES = ['deep_allele_ancestral', 'shared_derived_presplit', 'denisovan_branch_derived', 'neanderthal_branch_derived', 'derived_in_no_archaic', 'partial_neanderthal_sharing']
DEN, NEA = 'denisovan_branch_derived', 'neanderthal_branch_derived'
STORED = json.load(open(P9 + 'selection_aware_archaic_null/selection_aware_archaic_null_results.json'))['simulation']

def pct(c, k):
    n = sum(c[x] for x in CLASSES); return 100 * c[k] / n if n else None

# ---------------- real catalog ----------------
T = list(csv.DictReader(gzip.open(P9 + 'four_archaic_branch_check/four_archaic_branch_per_tract.tsv.gz', 'rt'), delimiter='\t'))
CAR = {r['locus_id']: r for r in csv.DictReader(gzip.open(P9 + 'internal_tract_dating/per_tract_internal_diversity.tsv.gz', 'rt'), delimiter='\t')}
def real_rec(t):
    c = CAR[t['locus_id']]; nnon = int(c['n_carriers']) - int(c['n_west']) - int(c['n_east'])
    d = int(t['all_' + DEN]); n = int(t['all_' + NEA])
    tv = collections.Counter({k: int(t['tv_' + k]) for k in CLASSES}); al = collections.Counter({k: int(t['all_' + k]) for k in CLASSES})
    return dict(id=t['locus_id'], block=t['block5mb'], afr_only=nnon == 0, d=d, n=n, tv=tv, all=al, den20=t['denisovan_looking'] == '1',
                eligible=sum(al.values()) > 0)
RR = [real_rec(t) for t in T]

def sim_rec(x):
    al = collections.Counter(x.get('all_cls', [])); tv = collections.Counter(x.get('tv_cls', []))
    return dict(afr_only=x['n_carriers'] == x['n_afr_carriers'], afr_only_tag70=x.get('n_nonafr_carriers') == 0, d=al[DEN], n=al[NEA], tv=tv, all=al,
                eligible=sum(al[k] for k in CLASSES) > 0)

def direct(L, afr_key='afr_only'):
    el = [x for x in L if x[afr_key] and x['eligible']]
    ds = [x for x in el if x['d'] >= 5 and x['d'] > 2 * x['n']]; ns = [x for x in el if x['n'] >= 5 and x['n'] > 2 * x['d']]
    ctv = collections.Counter(); call = collections.Counter()
    for x in ds: ctv.update(x['tv']); call.update(x['all'])
    etv = collections.Counter()
    for x in el: etv.update(x['tv'])
    return {'n_loci': len(L), 'n_africa_only_eligible': len(el), 'n_denisovan_matching': len(ds), 'n_neanderthal_matching': len(ns),
            'den_matching_tv_usable': sum(ctv[k] for k in CLASSES), 'den_matching_tv_den_branch_pct': pct(ctv, DEN),
            'den_matching_all_den_branch_pct': pct(call, DEN), 'eligible_tv_den_branch_pct': pct(etv, DEN)}, ds

res = {'author': 'R. Taylor', 'rule': __doc__}
rd, rsel = direct(RR)
rd['overlap_with_20_short_read_defined'] = sum(x['den20'] for x in rsel)
rd['n_short_read_defined_20_in_catalog'] = sum(x['den20'] for x in RR)
# block bootstrap of the real direct-set share (5 Mb blocks over all intervals; rule re-applied within each resample)
by = collections.defaultdict(list)
for x in RR: by[x['block']].append(x)
blocks = list(by.values()); rg = np.random.default_rng(11); vals = []; nsel = []
for _ in range(2000):
    L = [x for i in rg.integers(0, len(blocks), len(blocks)) for x in blocks[i]]
    d, _ = direct(L); nsel.append(d['n_denisovan_matching'])
    if d['den_matching_tv_den_branch_pct'] is not None: vals.append(d['den_matching_tv_den_branch_pct'])
rd['den_matching_tv_den_branch_pct_ci95'] = [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if vals else None
rd['n_denisovan_matching_ci95'] = [float(np.percentile(nsel, 2.5)), float(np.percentile(nsel, 97.5))]
res['real_direct'] = rd

# ---------------- simulations ----------------
R = []
with open(os.path.join(SCR, 'b2_null.pkl'), 'rb') as F:
    while True:
        try: R.append(pickle.load(F))
        except EOFError: break
res['n_tile_jobs'] = dict(collections.Counter(r['label'] for r in R))

def parent_sel(x):
    p = x.get('parent', {}); d = p.get('der_den_only', 0); nn = p.get('der_nea_only', 0); a = x.get('n_nonafr_carriers') == 0
    return a and d >= 5 and d > 2 * nn, a and nn >= 5 and nn > 2 * d

repro = {}
for lab in ('S', 'R'):
    rr = [r for r in R if r['label'] == lab and r['rep'] == 0]
    L = [x for r in rr for x in r['loci']]
    ps = [parent_sel(x) for x in L]
    repro[lab] = {'n_tile_jobs': len(rr), 'clean_loci': len(L), 'stored_clean_loci': STORED[lab]['clean_loci_per_replicate']['0'],
                  'den_selected': sum(a for a, _ in ps), 'stored_den_selected': STORED[lab]['denisovan_selected_per_replicate']['0'],
                  'nea_selected': sum(b for _, b in ps), 'stored_nea_selected': STORED[lab]['neanderthal_selected_per_replicate']['0']}
    repro[lab]['exact'] = (repro[lab]['clean_loci'] == repro[lab]['stored_clean_loci'] and repro[lab]['den_selected'] == repro[lab]['stored_den_selected']
                           and repro[lab]['nea_selected'] == repro[lab]['stored_nea_selected'])
res['reproduction_check_rep0'] = repro

sims = {}
for lab in ('S', 'R', 'Ralt'):
    rr = [r for r in R if r['label'] == lab]
    reps = sorted(set(r['rep'] for r in rr)); out = {'replicates': reps}
    for rp in reps:
        L = [x for r in rr if r['rep'] == rp for x in r['loci']]
        ps = [parent_sel(x) for x in L]; ds = [x for x, (a, _) in zip(L, ps) if a]
        c = collections.Counter()
        for x in ds: c.update(x.get('tv_cls', []))
        S = [sim_rec(x) for x in L]
        dd, _ = direct(S); dd70, _ = direct(S, 'afr_only_tag70')
        out[str(rp)] = {'clean_loci': len(L), 'original_rule': {'den_selected': len(ds), 'nea_selected': sum(b for _, b in ps), 'den_tv_den_branch_pct': pct(c, DEN),
                        'den_tv_usable': sum(c[k] for k in CLASSES)}, 'direct_rule': dd, 'direct_rule_tag70_africa_only': dd70}
    # pooled original-rule share across replicates
    L = [x for r in rr for x in r['loci']]; c = collections.Counter(); n = 0
    for x in L:
        if parent_sel(x)[0]: c.update(x.get('tv_cls', [])); n += 1
    S = [sim_rec(x) for x in L]
    out['pooled'] = {'original_rule_den_selected': n, 'original_rule_den_tv_den_branch_pct': pct(c, DEN), 'direct_rule': direct(S)[0]}
    sims[lab] = out
res['simulations'] = sims
res['reference_values'] = {'observed_short_read_defined_20_tv_den_branch_pct': 32.58426966292135,
                           'stored_S_3rep_den_tv_pct': STORED['S']['denisovan_selected']['tv']['denisovan_branch_derived_pct_usable'],
                           'stored_R_3rep_den_tv_pct': STORED['R']['denisovan_selected']['tv']['denisovan_branch_derived_pct_usable']}
json.dump(res, open(OUT, 'w'), indent=1, default=float)
print(json.dumps({'repro': repro, 'real_direct': rd, 'pooled': {k: v['pooled'] for k, v in sims.items()}}, indent=1, default=float)[:6000])
