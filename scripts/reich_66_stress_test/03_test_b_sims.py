#!/usr/bin/env python3
"""Test B: zero-ancient-Neanderthal-backflow msprime stress test of Reich's genealogical criterion (true local trees).
Criterion per 1 kb grid point (tree at the point): TMRCA(16 African + 4 Neanderthal) <= 625 ka AND TMRCA(all 22, incl. 2 Denisovan) >= 700 ka.
Label swap: TMRCA(16 African + 2 Denisovan) <= 625 ka AND TMRCA(all) >= 700 ka. Also 2-vs-2 (Vindija-only) forward/swap,
lognormal timing blur (sigma 0.10, 0.15) and a >=2-mutation support filter on the (Afr+X)-to-outgroup branch over the local tree span.
Background selection: all Ne multiplied by the cell's B. Recombination: uniform cell rate (frozen present-day Pyrho; plus a 'shifted' Reich-locus cell).
Local CPU only, 0 downloads."""
import os, sys, json, time, itertools, resource
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np, msprime
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
GEN = 29.0; MU = 1.25e-8
KA = lambda x: x * 1000.0 / GEN
T625, T700 = KA(625), KA(700)
NE = dict(AFR=18000, ANC=18000, NEA=2500, DEN=3500, ARCH=4000, SA=10000, A=18000, B=10000, S=10000, OOA=5000)
T_ND = KA(420)
SEG = int(os.environ.get('SEG_MB', '20')) * 1_000_000; REPS = int(os.environ.get('REPS', '2'))

def demography(sc, B):
    m = sc['model']; d = msprime.Demography(); ne = lambda k: NE[k] * B
    if m == 'web':
        d.add_population(name='AFR1', initial_size=ne('AFR') / 2); d.add_population(name='AFR2', initial_size=ne('AFR') / 2)
        d.add_population(name='AFR', initial_size=ne('AFR'))
        d.set_symmetric_migration_rate(['AFR1', 'AFR2'], 1e-4)
        d.add_population_split(time=KA(500), derived=['AFR1', 'AFR2'], ancestral='AFR')
    elif m == '8020':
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
            d.add_population(name='S', initial_size=ne('S')); d.add_population_split(time=KA(400), derived=['AFRS', 'S'], ancestral='AFR')
        d.add_mass_migration(time=KA(tp), source='NEA', dest=src, proportion=f)
    if sc.get('backflow'):
        d.add_population(name='OOA', initial_size=ne('OOA'))
        d.add_population_split(time=KA(70), derived=['AFRS', 'OOA'], ancestral='AFR')
        d.add_mass_migration(time=KA(55), source='OOA', dest='NEA', proportion=0.02)
        d.add_mass_migration(time=KA(20), source='AFRS', dest='OOA', proportion=sc['backflow'])
    d.sort_events()
    # guard: every sampled population must be active at time 0
    for ss in samples(sc):
        assert d[ss.population].initially_active is not False, (sc['name'], ss.population)
    return d

def needs_afrs(sc):
    # FIX: a population that is the ancestral side of a split is inactive before the split in msprime, so sampled Africans
    # must sit in a separate active deme (AFRS) whenever a lineage (sister S or OOA) branches off the African stem.
    return bool(sc.get('backflow')) or bool(sc.get('pulse') and sc['pulse'][0] == 'S')

def samples(sc):
    if needs_afrs(sc): s = [msprime.SampleSet(16, population='AFRS', ploidy=1)]
    elif sc['model'] == 'web': s = [msprime.SampleSet(8, population='AFR1', ploidy=1), msprime.SampleSet(8, population='AFR2', ploidy=1)]
    else: s = [msprime.SampleSet(16, population='AFR', ploidy=1)]
    return s + [msprime.SampleSet(2, population='NEA', time=KA(120), ploidy=1), msprime.SampleSet(2, population='NEA', time=KA(50), ploidy=1),
                msprime.SampleSet(2, population='DEN', time=KA(70), ploidy=1)]

def merge_runs(pos, gap):
    if len(pos) == 0: return []
    runs = [[pos[0], pos[0]]]
    for p in pos[1:]:
        if p - runs[-1][1] <= gap: runs[-1][1] = p
        else: runs.append([p, p])
    return runs

KEYS = ['A625', 'fwd', 'swap', 'fwd2', 'swap2', 'fwd_b10', 'swap_b10', 'fwd_b15', 'swap_b15', 'fwd_mut', 'swap_mut', 'fwd_b15_mut', 'swap_b15_mut']
def job(args):
    sci, sc, cell, rep, seed = args
    B = cell['B']; r = cell['r'] * 1e-8
    ts = msprime.sim_ancestry(samples=samples(sc), demography=demography(sc, B), sequence_length=SEG, recombination_rate=r,
                              random_seed=seed, record_provenance=False)
    S = ts.samples(); A = list(S[:16]); N4 = list(S[16:20]); V2 = list(S[18:20]); D2 = list(S[20:22])
    rng = np.random.default_rng(seed + 1)
    grid = np.arange(500, SEG, 1000)
    hits = {k: [] for k in KEYS}; tAN_l = []
    gi = 0; ng = len(grid)
    tree = ts.first()
    def mrca_t(t, nodes):
        u = nodes[0]
        for v in nodes[1:]:
            u = t.mrca(u, v)
        return t.time(u)
    while gi < ng:
        L, R = tree.interval
        if grid[gi] >= R: tree.next(); continue
        j = gi
        while j < ng and grid[j] < R: j += 1
        tA = mrca_t(tree, A)
        tAN = mrca_t(tree, A + N4) if True else None
        tAD = mrca_t(tree, A + D2); tAV = mrca_t(tree, A + V2)
        tALL = tree.time(tree.root) if tree.num_roots == 1 else np.inf
        tAVD = mrca_t(tree, A + V2 + D2)
        span = R - L; k = j - gi
        pts = grid[gi:j]
        def add(key, mask):
            if np.any(mask): hits[key].extend(pts[mask].tolist())
        one = np.ones(k, bool)
        add('A625', one * (tA <= T625))
        add('fwd', one * ((tAN <= T625) and (tALL >= T700))); add('swap', one * ((tAD <= T625) and (tALL >= T700)))
        add('fwd2', one * ((tAV <= T625) and (tAVD >= T700))); add('swap2', one * ((tAD <= T625) and (tAVD >= T700)))
        for sg, tag in [(0.10, 'b10'), (0.15, 'b15')]:
            e = np.exp(rng.normal(0, sg, (4, k)))
            add('fwd_' + tag, (tAN * e[0] <= T625) & (tALL * e[1] >= T700)); add('swap_' + tag, (tAD * e[2] <= T625) & (tALL * e[3] >= T700))
            if tag == 'b15': eb = e
        lam_f = MU * span * max(tALL - tAN, 0); lam_s = MU * span * max(tALL - tAD, 0)
        mf = rng.poisson(lam_f) >= 2; ms = rng.poisson(lam_s) >= 2   # one draw per local tree (shared by its grid points)
        add('fwd_mut', one * ((tAN <= T625) and (tALL >= T700) and mf)); add('swap_mut', one * ((tAD <= T625) and (tALL >= T700) and ms))
        add('fwd_b15_mut', ((tAN * eb[0] <= T625) & (tALL * eb[1] >= T700)) & mf); add('swap_b15_mut', ((tAD * eb[2] <= T625) & (tALL * eb[3] >= T700)) & ms)
        gi = j
    out = dict(sci=sci, cell=cell['name'], rep=rep, n_grid=int(ng), n_trees=int(ts.num_trees))
    for k_, v in hits.items():
        v = np.array(sorted(set(v)), np.int64)
        loci = merge_runs(v.tolist(), 5000); clus = merge_runs([a for a, b in loci], 100000) if loci else []
        # clusters must merge on locus extents: re-merge using (start,end)
        cl = []
        for a, b in loci:
            if cl and a - cl[-1][1] <= 100000: cl[-1][1] = b
            else: cl.append([a, b])
        out[k_] = dict(windows=int(len(v)), loci=len(loci), clusters=len(cl), windows_per_locus=float(len(v) / len(loci)) if loci else None)
    return out

def scenarios():
    S = []
    for T in [550, 580, 610, 650]: S.append(dict(name=f'Z_single_T{T}', model='single', T_HA=T))
    for T in [550, 580, 610]: S.append(dict(name=f'Z_single_T{T}_SA4', model='single', T_HA=T, sa=0.04))
    for T in [580, 610]: S.append(dict(name=f'Z_8020_T{T}', model='8020', T_HA=T)); S.append(dict(name=f'Z_web_T{T}', model='web', T_HA=T))
    S.append(dict(name='Z_single_T610_backflow3', model='single', T_HA=610, backflow=0.03))
    S.append(dict(name='Z_single_T650_backflow3', model='single', T_HA=650, backflow=0.03))
    S.append(dict(name='P_single_T650_afr4', model='single', T_HA=650, pulse=('AFR', 320, 0.04)))
    S.append(dict(name='P_single_T650_sister4', model='single', T_HA=650, pulse=('S', 320, 0.04)))
    S.append(dict(name='P_8020_T650_A4', model='8020', T_HA=650, pulse=('A', 320, 0.04)))
    S.append(dict(name='P_single_T650_afr4_SA4', model='single', T_HA=650, pulse=('AFR', 320, 0.04), sa=0.04))
    return S

def cells():
    g = json.load(open(HERE + '/test_a_results.json'))['rB_grid']['cells']
    C = [dict(name=f"g{c['r_bin']}{c['B_bin']}", r=c['r_median'], B=c['B_median'], weight=c['weight'], reich_loci=c['reich_loci']) for c in g]
    C += [dict(name='reich_loci_frozen', r=0.08125, B=0.61, weight=0, reich_loci=0), dict(name='reich_loci_shifted', r=0.2264, B=0.61, weight=0, reich_loci=0),
          dict(name='cluster_frozen', r=0.112, B=0.712, weight=0, reich_loci=0), dict(name='genome_median', r=0.533, B=0.837, weight=0, reich_loci=0)]
    return C

if __name__ == '__main__':
    T0 = time.time()
    only = os.environ.get('ONLY'); SC = [s for s in scenarios() if (not only or s['name'] in only.split(','))]
    CE = cells()
    if os.environ.get('CELLS'): CE = [c for c in CE if c['name'] in os.environ['CELLS'].split(',')]
    tasks = []
    for si, sc in enumerate(SC):
        for ci, c in enumerate(CE):
            for rep in range(REPS):
                tasks.append((si, sc, c, rep, 1_000_003 * (si + 1) + 1009 * ci + rep + int(os.environ.get('SEED_OFF', '0'))))
    res = []
    with ProcessPoolExecutor(max_workers=int(os.environ.get('NPROC', '8'))) as ex:
        for k, r in enumerate(ex.map(job, tasks, chunksize=1)):
            res.append(r)
            if k % 50 == 0: print(k, len(tasks), round(time.time() - T0, 1), flush=True)
    outp = os.environ.get('OUTJSON', HERE + '/test_b_raw.json')
    json.dump(dict(scenarios=SC, cells=CE, seg_bp=SEG, reps=REPS, params=dict(gen=GEN, mu=MU, NE=NE, T_ND_ka=420, T625_gen=T625, T700_gen=T700,
        sample_ages_ka=dict(altai=120, vindija=50, denisova=70)), runtime_s=round(time.time() - T0, 1),
        peak_rss_mb_main=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1), results=res), open(outp, 'w'))
    print('done', round(time.time() - T0, 1))
