#!/usr/bin/env python3
"""Test D (additional analysis): crown-nesting / gap / TMRCA-percentile diagnostics of Reich's Extended Data Table 1 profile
under zero-flow, direct-African-stem, inside-Africa 80/20, isolated sister-lineage (West-Asian stand-in; split 350-500 ka) and
West-Asia + 80% back-to-Africa models; plus a steeper background-selection tail (Ne ~ B^2) and a 690 ka split.
Same criterion, cells, parameters and blur/mutation filter as Test B (03_test_b_sims.py). True local trees, local CPU only, 0 downloads."""
import os, sys, json, time, resource
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np, msprime
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
GEN = 29.0; MU = 1.25e-8
KA = lambda x: x * 1000.0 / GEN
T625, T700 = KA(625), KA(700)
NE = dict(AFR=18000, ANC=18000, NEA=2500, DEN=3500, ARCH=4000, SA=10000, A=18000, B=10000, S=10000)
T_ND = KA(420)
SEG = int(os.environ.get('SEG_MB', '20')) * 1_000_000; REPS = int(os.environ.get('REPS', '10'))

def needs_afrs(sc):
    return bool(sc.get('pulse') and sc['pulse'][0] == 'S')

def demography(sc, B):
    m = sc['model']; d = msprime.Demography(); be = sc.get('bexp', 1.0); ne = lambda k: NE[k] * (B ** be)
    if m == '8020':
        d.add_population(name='AFR', initial_size=ne('AFR')); d.add_population(name='A', initial_size=ne('A')); d.add_population(name='B', initial_size=ne('B'))
    else:
        d.add_population(name='AFR', initial_size=ne('AFR'))
        if needs_afrs(sc): d.add_population(name='AFRS', initial_size=ne('AFR'))
    for k in ['NEA', 'DEN', 'ARCH', 'ANC']: d.add_population(name=k, initial_size=ne(k))
    d.add_population_split(time=T_ND, derived=['NEA', 'DEN'], ancestral='ARCH')
    THA = KA(sc['T_HA'])
    if m == '8020':
        d.add_population(name='ANC2', initial_size=ne('A'))
        d.add_admixture(time=KA(300), derived='AFR', ancestral=['A', 'B'], proportions=[0.8, 0.2])
        d.add_population_split(time=THA, derived=['A', 'ARCH'], ancestral='ANC2')
        d.add_population_split(time=KA(1000), derived=['ANC2', 'B'], ancestral='ANC')
    else:
        d.add_population_split(time=THA, derived=['AFR', 'ARCH'], ancestral='ANC')
    if sc.get('sa', 0) > 0:
        d.add_population(name='SA', initial_size=ne('SA'))
        d.add_population_split(time=KA(1200), derived=['SA'], ancestral='ANC')
        d.add_mass_migration(time=KA(300), source='DEN', dest='SA', proportion=sc['sa'])
    if sc.get('pulse'):
        src, tp, f = sc['pulse']
        if src == 'S':
            d.add_population(name='S', initial_size=ne('S'))
            d.add_population_split(time=KA(sc.get('sister_split', 400)), derived=['AFRS', 'S'], ancestral='AFR')
        d.add_mass_migration(time=KA(tp), source='NEA', dest=src, proportion=f)
    if sc.get('bta'):   # West-Asia + back-to-Africa: fraction of the African-ancestor lineages drawn from the sister lineage S
        frac, tb = sc['bta']; d.add_mass_migration(time=KA(tb), source='AFRS', dest='S', proportion=frac)
    d.sort_events()
    return d

def samples(sc):
    s = [msprime.SampleSet(16, population='AFRS' if needs_afrs(sc) else 'AFR', ploidy=1)]
    return s + [msprime.SampleSet(2, population='NEA', time=KA(120), ploidy=1), msprime.SampleSet(2, population='NEA', time=KA(50), ploidy=1),
                msprime.SampleSet(2, population='DEN', time=KA(70), ploidy=1)]

def merge_runs(pos, gap):
    runs = []
    for p in pos:
        if runs and p - runs[-1][1] <= gap: runs[-1][1] = p
        else: runs.append([p, p])
    return runs

KEYS = ['A625', 'fwd', 'swap', 'fwd_mut', 'swap_mut', 'fwd_b15_mut', 'swap_b15_mut']
def job(args):
    sci, sc, cell, rep, seed = args
    B = cell['B']; r = cell['r'] * 1e-8
    ts = msprime.sim_ancestry(samples=samples(sc), demography=demography(sc, B), sequence_length=SEG, recombination_rate=r,
                              random_seed=seed, record_provenance=False)
    S = ts.samples(); A = list(S[:16]); N4 = list(S[16:20]); D2 = list(S[20:22])
    rng = np.random.default_rng(seed + 1)
    grid = np.arange(500, SEG, 1000); ng = len(grid)
    hits = {k: [] for k in KEYS}; rec = {}   # pos -> (tA, tAN, tAD, tALL) in ka, for any fwd-type hit
    hist = np.zeros(5000, np.int64)
    def mrca_t(t, nodes):
        u = nodes[0]
        for v in nodes[1:]: u = t.mrca(u, v)
        return t.time(u)
    gi = 0; tree = ts.first()
    while gi < ng:
        L, R = tree.interval
        if grid[gi] >= R: tree.next(); continue
        j = gi
        while j < ng and grid[j] < R: j += 1
        k = j - gi; pts = grid[gi:j]; span = R - L
        tA = mrca_t(tree, A); tAN = mrca_t(tree, A + N4); tAD = mrca_t(tree, A + D2)
        tALL = tree.time(tree.root) if tree.num_roots == 1 else np.inf
        hist[min(int(tA * GEN / 1000.0), 4999)] += k
        one = np.ones(k, bool)
        def add(key, mask):
            if np.any(mask): hits[key].extend(pts[mask].tolist())
        f0 = (tAN <= T625) and (tALL >= T700); s0 = (tAD <= T625) and (tALL >= T700)
        add('A625', one * (tA <= T625)); add('fwd', one * f0); add('swap', one * s0)
        e = np.exp(rng.normal(0, 0.15, (4, k)))
        lam_f = MU * span * max(tALL - tAN, 0); lam_s = MU * span * max(tALL - tAD, 0)
        mf = rng.poisson(lam_f) >= 2; ms = rng.poisson(lam_s) >= 2
        add('fwd_mut', one * (f0 and mf)); add('swap_mut', one * (s0 and ms))
        fb = ((tAN * e[0] <= T625) & (tALL * e[1] >= T700)) & mf
        add('fwd_b15_mut', fb); add('swap_b15_mut', ((tAD * e[2] <= T625) & (tALL * e[3] >= T700)) & ms)
        if f0 or np.any(fb):
            v = (tA * GEN / 1000.0, tAN * GEN / 1000.0, tAD * GEN / 1000.0, (tALL * GEN / 1000.0) if np.isfinite(tALL) else 1e9)
            for p in pts: rec[int(p)] = v
        gi = j
    out = dict(sci=sci, cell=cell['name'], rep=rep, n_grid=int(ng), hist=np.nonzero(hist)[0].tolist(), histv=hist[np.nonzero(hist)[0]].tolist())
    for kk, v in hits.items():
        v = sorted(set(v)); loci = merge_runs(v, 5000)
        d = dict(windows=len(v), loci=len(loci))
        if kk in ('fwd', 'fwd_b15_mut'):
            vs = set(v); L = []
            for a, b in loci:
                P = [p for p in range(a, b + 1, 1000) if p in vs]
                M = np.array([rec[p] for p in P])
                L.append([a, b, len(P)] + [float(x) for x in M.mean(0)] + [float(np.mean(M[:, 1] - M[:, 0] < 1e-9))])
            d['loci_stats'] = L   # start, end, n_windows, mean tA, mean tAN, mean tAD, mean tALL (ka), frac of windows nested (tAN == tA)
        out[kk] = d
    return out

def scenarios():
    S = [dict(name='Z_single_T610', model='single', T_HA=610), dict(name='Z_single_T610_SA4', model='single', T_HA=610, sa=0.04),
         dict(name='Z_single_T610_steepB', model='single', T_HA=610, bexp=2.0)]
    for f in [0.02, 0.04, 0.08]: S.append(dict(name=f'P_single_T650_afr{int(f*100)}', model='single', T_HA=650, pulse=('AFR', 320, f)))
    S.append(dict(name='P_single_T650_afr4_steepB', model='single', T_HA=650, pulse=('AFR', 320, 0.04), bexp=2.0))
    S.append(dict(name='P_single_T690_afr4', model='single', T_HA=690, pulse=('AFR', 320, 0.04)))
    S.append(dict(name='P_8020_T650_A4', model='8020', T_HA=650, pulse=('A', 320, 0.04)))
    for ss in [350, 400, 450, 500]: S.append(dict(name=f'P_sister{ss}_T650_4', model='single', T_HA=650, pulse=('S', 320, 0.04), sister_split=ss))
    S.append(dict(name='P_sister400_T650_8', model='single', T_HA=650, pulse=('S', 320, 0.08), sister_split=400))
    S.append(dict(name='WA_BTA80_T650_4', model='single', T_HA=650, pulse=('S', 320, 0.04), sister_split=450, bta=(0.8, 280)))
    S.append(dict(name='WA_BTA80_T650_8', model='single', T_HA=650, pulse=('S', 320, 0.08), sister_split=450, bta=(0.8, 280)))
    return S

def cells():
    g = json.load(open(HERE + '/test_a_results.json'))['rB_grid']['cells']
    C = [dict(name=f"g{c['r_bin']}{c['B_bin']}", r=c['r_median'], B=c['B_median'], weight=c['weight'], reich_loci=c['reich_loci']) for c in g]
    C += [dict(name='reich_loci_frozen', r=0.08125, B=0.61, weight=0, reich_loci=0)]
    return C

if __name__ == '__main__':
    T0 = time.time()
    only = os.environ.get('ONLY'); SC = [s for s in scenarios() if (not only or s['name'] in only.split(','))]
    CE = cells(); tasks = []
    for si, sc in enumerate(SC):
        for ci, c in enumerate(CE):
            for rep in range(REPS):
                tasks.append((si, sc, c, rep, 7_000_003 * (si + 1) + 1013 * ci + rep + 555))
    tasks.sort(key=lambda t: -t[2]['B'] * 0 + (t[2]['r']))   # low-recombination (slow) cells first for load balance
    res = []
    with ProcessPoolExecutor(max_workers=int(os.environ.get('NPROC', '8'))) as ex:
        for k, r in enumerate(ex.map(job, tasks, chunksize=1)):
            res.append(r)
            if k % 100 == 0: print(k, len(tasks), round(time.time() - T0, 1), flush=True)
    outp = os.environ.get('OUTJSON', HERE + '/_scratch/test_d_raw.json')
    json.dump(dict(scenarios=SC, cells=CE, seg_bp=SEG, reps=REPS, params=dict(gen=GEN, mu=MU, NE=NE, T_ND_ka=420), runtime_s=round(time.time() - T0, 1),
        peak_rss_mb_main=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1), results=res), open(outp, 'w'))
    print('done', round(time.time() - T0, 1))
