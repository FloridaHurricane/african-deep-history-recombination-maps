#!/usr/bin/env python3
"""Fitted model replay, step 3: score simulated designs against the real HGSVC3 4,257-tract catalog.
Metrics (same definitions as the exact-filter replay): density/Gb, mean kb span, high-B (B>=0.85) placement on Pyrho YRI and
deCODE 2019 (median tract rate / median of same-chromosome same-length background windows whose 30 kb windows all have >=80
simulated scanner SNVs), West-East sharing (LWK+MKK), inside-tract diversity ratio (deep/control age proxy), inside-tract
W-E/W-W double ratio; plus the positional-filter gap (share of mask-passing simulated loci failing the real positional >=80 rule).
Usage: 03_score.py <sim.jsonl> <design.json> <out.json> [nboot]
Author: R. Taylor."""
import os, sys, json, time, pickle, collections, resource
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
V2 = os.path.join(INPUTS, 'simulation_library'); ZD = V2 + '/zero_download_diagnostics/'
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.join(ROOT, '_scratch'); G = INPUTS + '/'
src = open(ZD + 'joint_trap_b_stratified_check.py').read()
ns = {'__file__': ZD + 'joint_trap_b_stratified_check.py', '__name__': 'jt_loader'}
exec(compile(src[:src.index('# ================================================================== main')], 'jt_loader', 'exec'), ns)
annotate = ns['annotate']; background = ns['background']; mask = ns['mask']; TID = ns['TID']; tile_by_chr = ns['tile_by_chr']
NT = ns['NT']; wmed = ns['wmed']; c3 = ns['c3']; tile_of = ns['tile_of']
MM = pickle.load(open(os.path.join(SCR, 'mutmaps.pkl'), 'rb'))['tiles']
NBOOT = int(sys.argv[4]) if len(sys.argv) > 4 else 300
RNG = np.random.default_rng(20261228)
WEIGHTS = RNG.multinomial(NT, np.ones(NT) / NT, size=NBOOT).astype(float)

def r4(x):
    if x is None: return None
    x = float(x); return None if not np.isfinite(x) else round(x, 4)
def ci(a):
    a = np.asarray([v for v in a if v is not None and np.isfinite(v)], float)
    return [r4(np.percentile(a, 2.5)), r4(np.percentile(a, 97.5))] if len(a) > 50 else None

# ---------------- real ----------------
pop = {}
for l in list(open(G + 'reference_annotations/hgsvc3_sample_populations.tsv'))[1:]:
    a, b, c = l.rstrip('\n').split('\t'); pop[a] = b
pop['NA21487'] = 'MKK'
REAL = []
for x in c3.real_raw('A'):
    c = x['chrom']; s = int(x['span_start']); e = int(x['span_end']); tid = tile_of(c, s, e)
    if tid is None: continue
    cg = x.get('carrier_groups', {})
    lwk = sum(1 for m in x['carrier_members'] if pop.get(m.split(':', 1)[1].split('.')[0]) == 'LWK')
    REAL.append(dict(chrom=c, s=s, e=e, tile=tid, span_kb=(e - s) / 1000, west=cg.get('west', 0), east=cg.get('east', 0), lwk=lwk))
assert len(REAL) == 4257
DT = json.load(open(G + 'prior_analyses/internal_tract_dating/internal_tract_dating_results.json'))
Areal_all = annotate([dict(chrom=x['chrom'], s=x['s'], e=x['e'], tile=x['tile'], reg='real', cat='real', west=x['west'], east=x['east']) for x in REAL])
BGreal_all = background(Areal_all, 777, require80=True)

def real_metrics(tileset):
    """real metrics restricted to a tile subset (None = all tiles)."""
    idx = np.array([i for i, x in enumerate(REAL) if tileset is None or x['tile'] in tileset])
    L = [REAL[i] for i in idx]
    tiles = sorted(TID) if tileset is None else sorted(tileset)  # all 519 callable tiles (matches the 1,640/Gb denominator)
    out = {'n_tracts': len(L), 'n_tiles': len(tiles), 'density_per_Gb': len(L) / (len(tiles) * 0.005),
           'span_kb_mean': float(np.mean([x['span_kb'] for x in L])),
           'sharing_LWK_MKK': float(np.mean([x['west'] >= 1 and x['east'] >= 1 for x in L]))}
    A = {k: v[idx] for k, v in Areal_all.items() if isinstance(v, np.ndarray)}
    bgm = np.isin(BGreal_all['tile'].astype(int), tiles) if tileset is not None else np.ones(BGreal_all['n'], bool)
    B = {k: v[bgm] for k, v in BGreal_all.items() if isinstance(v, np.ndarray)}
    for mapname, key in (('pyrho_yri', 'py'), ('decode2019', 'dc')):
        tm = np.isfinite(A['B']) & np.isfinite(A[key]) & A['p80'] & (A['B'] >= 0.85)
        bm = np.isfinite(B['B']) & np.isfinite(B[key]) & (B['B'] >= 0.85)
        out['highB_' + mapname] = float(np.median(A[key][tm]) / np.median(B[key][bm]))
    out['frac_fail_real_positional_rule'] = float(1 - A['p80'].mean())
    return out

# ---------------- placement for sims ----------------
def sim_background(L, okmaps, seed, K=5, tries_max=2000):
    rng = np.random.default_rng(seed); out = []
    for x in L:
        c = x['chrom']; Ln = x['e'] - x['s']; om = okmaps[x['design']]; ts = [t for t in tile_by_chr[c] if t['tile_id'] in om]; got = 0; tries = 0
        if not ts: continue
        while got < K and tries < tries_max:
            tries += 1; t = ts[rng.integers(len(ts))]
            a = int(rng.integers(t['s0'], t['s1'] - Ln)); b = a + Ln
            j0 = int(round((a - t['s0']) / 10000)); nw = max((Ln - 30000) // 10000 + 1, 1)
            if j0 < 0 or j0 + nw > 498: continue
            if not om[t['tile_id']][j0:j0 + nw].all(): continue
            if mask.masked(c, a, b) is not None: continue
            out.append(dict(chrom=c, s=a, e=b, tile=t['tile_id'], reg='bg', cat='bg', west=0, east=0)); got += 1
    return out

def placement(L, okmaps, Areal_sub, BGreal_sub):
    BGs = sim_background(L, okmaps, 777)
    As = annotate([dict(chrom=x['chrom'], s=x['s'], e=x['e'], tile=x['tile'], reg='s', cat='s', west=x['west'], east=x['east']) for x in L])
    Bs = annotate(BGs) if BGs else None
    out = {}
    for mapname, key in (('pyrho_yri', 'py'), ('decode2019', 'dc')):
        if Bs is None: out['highB_' + mapname] = None; continue
        tm = np.isfinite(As['B']) & np.isfinite(As[key]) & (As['B'] >= 0.85)
        bm = np.isfinite(Bs['B']) & np.isfinite(Bs[key]) & (Bs['B'] >= 0.85)
        out['highB_' + mapname] = float(np.median(As[key][tm]) / np.median(Bs[key][bm])) if tm.sum() > 5 and bm.sum() > 5 else None
        out['n_highB_' + mapname] = int(tm.sum())
    return out

def internal(L):
    a1 = a2 = b1 = b2 = 0.0; n = 0
    c1 = d1 = c2 = d2 = 0.0; nw = 0
    for x in L:
        c = x.get('core'); k = x.get('control')
        if c and k and c.get('pi_in') is not None and k.get('pi_in') is not None and c.get('d_xy_afr') and k.get('d_xy_afr'):
            a1 += c['pi_in']; b1 += c['d_xy_afr']; a2 += k['pi_in']; b2 += k['d_xy_afr']; n += 1
        if x['west'] >= 2 and x['east'] >= 1 and c and None not in (c.get('pi_WE'), c.get('pi_WW'), c.get('bg_WE'), c.get('bg_WW')) and c['pi_WW'] and c['bg_WW']:
            c1 += c['pi_WE']; d1 += c['pi_WW']; c2 += c['bg_WE']; d2 += c['bg_WW']; nw += 1
    age = (a1 / b1) / (a2 / b2) if n and b1 and a2 and b2 else None
    we = (c1 / d1) / (c2 / d2) if nw and d1 and c2 and d2 else None
    return age, we, n, nw

def score(rows, design_meta):
    by = collections.defaultdict(list)
    for r in rows: by[r['design']].append(r)
    out = {}
    for did, rr in by.items():
        L = []; okmaps = {}
        cover = collections.Counter()
        for r in rr:
            t = TID[r['tile_id']]; cover[r['tile_id']] += 1
            okmaps[r['tile_id']] = np.array(r['counts']) >= 80
            for x in r['loci']:
                if x['masked']: continue
                L.append(dict(chrom=t['chrom'], s=t['s0'] + x['sp_s'], e=t['s0'] + x['sp_e'], tile=r['tile_id'], span_kb=x['span_kb'], sp_cM=x['sp_cM'],
                              west=x['n_west'], east=x['n_east'], lwk=x['n_lwk'], fail_real_pos=x['fail_real_pos'], core=x.get('core'), control=x.get('control'), design=did))
        ntiles = sum(cover.values())
        design_tiles = set(design_meta[did]['tiles'])
        ok = np.concatenate([v for v in okmaps.values()])
        rp = np.concatenate([MM[k]['real_pos_pass'] for k in okmaps])
        age, we, n, nw = internal(L)
        tileset = design_tiles
        A_idx = np.array([i for i, x in enumerate(REAL) if x['tile'] in tileset])
        Areal_sub = {k: v[A_idx] for k, v in Areal_all.items() if isinstance(v, np.ndarray)}
        bgm = np.isin(BGreal_all['tile'].astype(int), list(tileset))
        BGreal_sub = {k: v[bgm] for k, v in BGreal_all.items() if isinstance(v, np.ndarray)}
        D = {'model': design_meta[did]['model'], 'rho': design_meta[did]['rho'], 'n_tiles': ntiles, 'n_tracts': len(L),
             'density_per_Gb': len(L) / (len(design_tiles) * 0.005) if design_tiles else None,
             'span_kb_mean': float(np.mean([x['span_kb'] for x in L])) if L else None,
             'span_kb_median': float(np.median([x['span_kb'] for x in L])) if L else None,
             'sharing_LWK_MKK': float(np.mean([x['west'] >= 1 and x['east'] >= 1 for x in L])) if L else None,
             'sharing_LWK_only': float(np.mean([x['west'] >= 1 and x['lwk'] >= 1 for x in L])) if L else None,
             'inside_diversity_ratio': age, 'WE_double_ratio': we, 'n_internal': n, 'n_we': nw,
             'window_ok_frac_sim': float(ok.mean()), 'window_ok_frac_real_positional': float(rp.mean()),
             'frac_fail_real_positional_rule': float(np.mean([x['fail_real_pos'] for x in L])) if L else None}
        if L:
            D.update(placement(L, {did: okmaps}, Areal_sub, BGreal_sub))
        D['real_same_tiles'] = real_metrics(tileset)
        # per-tile sufficient statistics for block bootstrap / pseudo-catalogs
        pt = {}
        for tid in cover:
            Lt = [x for x in L if x['tile'] == tid]
            a1 = a2 = b1 = b2 = 0.0; c1 = d1 = c2 = d2 = 0.0
            for x in Lt:
                c = x.get('core'); k = x.get('control')
                if c and k and c.get('pi_in') is not None and k.get('pi_in') is not None and c.get('d_xy_afr') and k.get('d_xy_afr'):
                    a1 += c['pi_in']; b1 += c['d_xy_afr']; a2 += k['pi_in']; b2 += k['d_xy_afr']
                if x['west'] >= 2 and x['east'] >= 1 and c and None not in (c.get('pi_WE'), c.get('pi_WW'), c.get('bg_WE'), c.get('bg_WW')):
                    c1 += c['pi_WE']; d1 += c['pi_WW']; c2 += c['bg_WE']; d2 += c['bg_WW']
            pt[tid] = [len(Lt), cover[tid], float(sum(x['span_kb'] for x in Lt)), int(sum(x['west'] >= 1 and x['east'] >= 1 for x in Lt)), a1, b1, a2, b2, c1, d1, c2, d2]
        D['per_tile'] = pt
        out[did] = D
    return out

def main():
    simf, desf, outf = sys.argv[1:4]
    rows = [json.loads(l) for l in open(simf)]
    design_meta = {d['design']: d for d in json.load(open(desf))}
    res = score(rows, design_meta)
    real_all = real_metrics(None)
    real_all['inside_diversity_ratio'] = DT['controls']['core60|all']['deep_over_control_age_ratio']
    real_all['inside_diversity_ci95'] = DT['controls']['core60|all']['deep_over_control_ci95']
    real_all['WE_double_ratio'] = DT['we_by_class_core60_all']['all_4257']['double']
    real_all['WE_double_ci95'] = DT['we_by_class_core60_all']['all_4257']['double_ci95']
    json.dump({'real_all_tiles': real_all, 'designs': res}, open(outf, 'w'), indent=1)
    print('scored', len(res), 'designs; peak RSS MB', round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024))

if __name__ == '__main__':
    main()
