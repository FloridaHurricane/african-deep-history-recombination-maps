#!/usr/bin/env python3
"""Fitted African-origin model replay, simulator.
Models C (ghost pulse), E (weakly structured stem), R (split-and-rejoin), extended with:
  (1) empirical callability / missingness masks applied to the simulated haplotypes BEFORE the exact discovery filter:
      - per-haplotype missing-genotype template transplanted from the local HGSVC3 chr22 calls (Track A 114-hap panel),
        real site filters re-applied (<=10% missing; 3 <= AC <= called-3), missing-aware pairwise distances and
        missing-aware private-site counting (as in the real scanner);
      - empirical callability: the chr22 kept/raw SNV retention per 10 kb (relative to its tile mean) multiplies the
        mutation-rate map, and real uncalled stretches (runs of raw chr22 sites with no panel-kept site) delete simulated sites.
  (2) Bantu-era West -> LWK pulse: EAST is split into LWK (6 diploids) and MKK (1 diploid) at 300 generations; at
      bantu_gen generations a fraction f_bantu of LWK lineages moves into WEST (MKK receives none).
  (3) recombination-map preservation rho: rate = rho * frozen Pyrho YRI + (1 - rho) * 10 Mb arm-wise shifted map
      (the shift moves only the fine-scale ratio and keeps the 2 Mb broad-scale component), rho in [0, 1].
Loci are always measured on the ORIGINAL Pyrho YRI map. Scanner = verbatim gatelib logic generalised to missing data
(reduces exactly to the previous exact-filter scanner when nothing is missing).
Usage: 01_fitted_replay_sim.py <design.json> <out.jsonl> [nproc]
Author: R. Taylor. Local CPU only, 0 downloads."""
import os, sys, json, time, pickle, collections, resource
os.environ['OPENBLAS_NUM_THREADS'] = '1'; os.environ['OMP_NUM_THREADS'] = '1'; os.environ['MKL_NUM_THREADS'] = '1'
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
V2 = os.path.join(INPUTS, 'simulation_library'); ZD = V2 + '/zero_download_diagnostics'
sys.path.insert(0, V2); sys.path.insert(0, ZD)
import numpy as np, msprime, multiprocessing as mp
import gatelib as g, sim3 as s3, check4_design_c_shift as c4
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.join(ROOT, '_scratch')
GEN = 29.0; GC = 5e-9; GC_TRACT = 300.0; SW = 0.002; W, STEP, MIN_SITES = g.W, g.STEP, g.MIN_SITES
NW = (g.SEG_LEN - W) // STEP + 1
T_LWK_MKK = 300.0  # generations; LWK/MKK split (well before the Bantu-era pulse)

# ------------------------------------------------------------------ demography
def demography(p, reg, opts=None):
    """p needs: Ne_AFR, east_ratio, m_we, T_we_ka, bf_frac, bf_gen, f_bantu, bantu_gen, plus model-specific keys."""
    d = msprime.Demography()
    d.add_population(name='WEST', initial_size=p['Ne_AFR'])
    d.add_population(name='LWK', initial_size=p['Ne_AFR'] * p['east_ratio'])
    d.add_population(name='MKK', initial_size=p['Ne_AFR'] * p['east_ratio'])
    d.add_population(name='EAST', initial_size=p['Ne_AFR'] * p['east_ratio'], initially_active=False)
    d.add_population(name='OOA', initial_size=10000)
    d.add_population(name='AFR', initial_size=p['Ne_AFR'], initially_active=False)
    if reg == 'R':
        d.add_population(name='MINOR', initial_size=p['Ne_B'])
    else:
        d.add_population(name='MINOR', initial_size=p['Ne_minor'])
    d.add_population(name='ANC', initial_size=20000, initially_active=False)
    # recent structure
    fb = float(p.get('f_bantu', 0.0))
    if fb > 0:
        d.add_mass_migration(time=p['bantu_gen'], source='LWK', dest='WEST', proportion=fb)
    d.set_symmetric_migration_rate(['WEST', 'LWK'], p['m_we'])
    d.set_symmetric_migration_rate(['WEST', 'MKK'], p['m_we'])
    d.set_symmetric_migration_rate(['LWK', 'MKK'], p.get('m_lwk_mkk', 1e-3))
    d.add_mass_migration(time=p['bf_gen'], source='LWK', dest='OOA', proportion=p['bf_frac'])
    d.add_mass_migration(time=p['bf_gen'], source='MKK', dest='OOA', proportion=p['bf_frac'])
    d.add_population_split(time=T_LWK_MKK, derived=['LWK', 'MKK'], ancestral='EAST')
    d.add_population_parameters_change(time=2100, initial_size=2000, population='OOA')
    t_we = p['T_we_ka'] * 1000 / GEN
    d.add_symmetric_migration_rate_change(time=t_we, populations=['WEST', 'EAST'], rate=0.0)
    d.add_population_split(time=t_we, derived=['WEST', 'EAST'], ancestral='AFR')
    d.add_population_split(time=2241, derived=['OOA'], ancestral='AFR')
    if reg in ('C', 'E'):
        tm = p['T_event_ka'] * 1000 / GEN; ts = p['T_split_Ma'] * 1e6 / GEN
        # Published-model option: a pulse more recent than the West-East split is applied to WEST only
        # (the verified simulator pulses from AFR, which is inactive after the West-East split, so such a pulse would be a no-op).
        src_pop = 'WEST' if ((opts or {}).get('west_only_pulse') and tm < t_we) else 'AFR'
        if p['f_share'] > 0:
            d.add_mass_migration(time=tm, source=src_pop, dest='MINOR', proportion=p['f_share'])
        if reg == 'E':
            d.add_symmetric_migration_rate_change(time=tm, populations=['AFR', 'MINOR'], rate=p['m_stem'])
            d.add_symmetric_migration_rate_change(time=ts, populations=['AFR', 'MINOR'], rate=0.0)
        d.add_population_split(time=ts, derived=['AFR', 'MINOR'], ancestral='ANC')
    else:
        tj = p['T_join_ka'] * 1000 / GEN; ts = p['T_split_R_Ma'] * 1e6 / GEN; tb = ts - p['bott_dur_ka'] * 1000 / GEN
        d.add_mass_migration(time=tj, source='AFR', dest='MINOR', proportion=p['gamma'])
        d.add_population_parameters_change(time=tb, initial_size=p['Ne_bott'], population='AFR')
        d.add_population_split(time=ts, derived=['AFR', 'MINOR'], ancestral='ANC')
    d.sort_events()
    return d

def samples():
    return [msprime.SampleSet(15, population='WEST'), msprime.SampleSet(6, population='LWK'),
            msprime.SampleSet(1, population='MKK'), msprime.SampleSet(35, population='OOA')]

# ------------------------------------------------------------------ missing-aware scanner (real-scanner rules)
def pdist_missing(M_win):
    X = M_win
    A1 = (X == 1).astype(np.float64); A0 = (X == 0).astype(np.float64)
    both0 = np.rint(A0.T @ A0); both1 = np.rint(A1.T @ A1)
    d01 = np.rint(A0.T @ A1); d10 = np.rint(A1.T @ A0)
    comp = both0 + both1 + d01 + d10; diff = d01 + d10
    with np.errstate(invalid='ignore', divide='ignore'):
        D = np.where(comp > 0, diff / np.where(comp > 0, comp, 1), 1.0)
    np.fill_diagonal(D, 0.0)
    return D

def score_cluster_missing(D, M_win, ci, afr_mask):
    n = len(afr_mask); k = len(ci)
    mask = np.ones(n, dtype=bool); mask[ci] = False; oi = np.where(mask)[0]
    within = D[np.ix_(ci, ci)]
    w_mean = float(within[np.triu_indices(k, 1)].mean()); b_mean = float(D[np.ix_(ci, oi)].mean())
    sep = b_mean - w_mean
    if sep < 0.20: return None
    sub = M_win[:, ci]; oth = M_win[:, oi]; priv = 0
    called = sub >= 0
    oth_called = np.maximum((oth >= 0).sum(1), 1)
    for a in (0, 1):
        allsame = ((sub == a) | ~called).all(axis=1) & ((sub == a).sum(axis=1) >= 0.8 * k)
        othfrac = (oth == a).sum(axis=1) / oth_called
        priv += int((allsame & (othfrac <= 0.05)).sum())
    if priv < 10: return None
    rest = D[np.ix_(oi, oi)]; r_mean = float(rest[np.triu_indices(len(oi), 1)].mean())
    ns = M_win.shape[0]
    return {'size': int(k), 'n_afr': int(afr_mask[ci].sum()), 'within': round(w_mean, 5), 'between': round(b_mean, 5), 'rest': round(r_mean, 5),
            'sep': round(sep, 5), 'ratio': round(b_mean / max(w_mean, 1e-4), 3), 'd_xy_per_kb': round(b_mean * ns / 30.0, 3),
            'within_per_kb': round(w_mean * ns / 30.0, 3), 'rest_per_kb': round(r_mean * ns / 30.0, 3),
            'd_vs_rest': round(b_mean / max(r_mean, 1e-4), 3), 'private_shared_sites': priv, 'ci': ci.tolist()}

def upgma_best_missing(D, M_win, afr_mask):
    afr_idx = np.where(afr_mask)[0]; n = len(afr_mask)
    D_afr = D[np.ix_(afr_idx, afr_idx)]
    nn3 = np.partition(D_afr, 3, axis=1)[:, 3]; mean_all = D[afr_idx].mean(axis=1)
    if float((mean_all - nn3).max()) < 0.14: return None
    Dm = D.astype(np.float64).copy(); np.fill_diagonal(Dm, np.inf)
    size = np.ones(n, dtype=np.int32); afr_cnt = afr_mask.astype(np.int32).copy()
    members = [[i] for i in range(n)]; best = None
    for _ in range(n - 1):
        f = int(np.argmin(Dm)); i, j = divmod(f, n); dmin = Dm[i, j]
        if not np.isfinite(dmin) or dmin > 0.25: break
        if i > j: i, j = j, i
        ni, nj = size[i], size[j]; new_sz = ni + nj; new_afr = afr_cnt[i] + afr_cnt[j]; new_mem = members[i] + members[j]
        newd = (ni * Dm[i] + nj * Dm[j]) / new_sz
        Dm[i] = newd; Dm[:, i] = newd; Dm[i, i] = np.inf; Dm[j, :] = np.inf; Dm[:, j] = np.inf
        size[i] = new_sz; afr_cnt[i] = new_afr; members[i] = new_mem
        if 4 <= new_sz <= 30 and new_afr >= 4 and (new_afr / new_sz) >= 0.75:
            ci = np.array(new_mem, dtype=np.int32)
            sc = score_cluster_missing(D, M_win, ci, afr_mask)
            if sc is not None and (best is None or (sc['d_xy_per_kb'] * sc['sep']) > (best['d_xy_per_kb'] * best['sep'])):
                best = sc
    return best

def scan_windows(M, spos, afr_mask, use_missing):
    hits = []; counts = np.zeros(NW, np.int32)
    for j, s in enumerate(range(0, g.SEG_LEN - W + 1, STEP)):
        e = s + W
        lo = int(np.searchsorted(spos, s, side='left')); hi = int(np.searchsorted(spos, e, side='left'))
        counts[j] = hi - lo
        if hi - lo < MIN_SITES: continue
        M_win = M[lo:hi]
        if use_missing:
            D = pdist_missing(M_win); best = upgma_best_missing(D, M_win, afr_mask)
        else:
            D = g.pdist_01(M_win); best = g.single_pass_upgma_best(D, M_win, afr_mask)
        if best is not None and best['sep'] >= 0.25 and best['private_shared_sites'] >= 18 and best['d_vs_rest'] >= 1.8 and best['d_xy_per_kb'] >= 1.8:
            hits.append({'j': j, 's': s, 'e': e, 'n_sites': hi - lo, 'best': best})
    return counts, hits

def build_loci(hits, M, spos, afr_mask, meas, hap_group):
    n = len(afr_mask); merged = []
    for h in hits:
        if merged and h['s'] <= merged[-1]['e'] + 20000:
            merged[-1]['e'] = max(merged[-1]['e'], h['e']); merged[-1]['wins'].append(h)
        else:
            merged.append({'s': h['s'], 'e': h['e'], 'wins': [h]})
    out = []
    for L in merged:
        peak_w = max(L['wins'], key=lambda w: w['best']['sep'])
        pk_s, pk_e = peak_w['s'], peak_w['e']; sp_s, sp_e = L['s'], L['e']; b = peak_w['best']
        ci = np.array(b['ci'], dtype=np.int32)
        mk = np.ones(n, dtype=bool); mk[ci] = False; oi = np.where(mk)[0]
        sub_bets = []
        for k in range(3):
            ss = pk_s + k * 10000; se = ss + 10000
            lo = int(np.searchsorted(spos, ss, side='left')); hi = int(np.searchsorted(spos, se, side='left'))
            if hi - lo >= 15:
                Mw = M[lo:hi]
                Ds = pdist_missing(Mw) if (Mw < 0).any() else g.pdist_01(Mw)
                sub_bets.append(float(Ds[np.ix_(ci, oi)].mean()))
        cv = float(np.std(sub_bets) / np.mean(sub_bets)) if len(sub_bets) == 3 and np.mean(sub_bets) > 0 else None
        quality = (b['private_shared_sites'] >= 22 and b['d_xy_per_kb'] >= 2.2 and b['d_vs_rest'] >= 2.0 and (cv is None or cv <= 0.35))
        rec = {'pk_s': pk_s, 'sp_s': sp_s, 'sp_e': sp_e, 'span_kb': round((sp_e - sp_s) / 1e3, 1),
               'd_xy_kb': round(b['d_xy_per_kb'], 4), 'priv': b['private_shared_sites'], 'n_carriers': b['size'],
               'quality': bool(quality), 'ci': ci.tolist()}
        a100, b100 = max(0, pk_s - 35000), pk_e + 35000
        mp_, mc = meas
        rec['sp_cM'] = round(float(np.interp(sp_e, mp_, mc) - np.interp(sp_s, mp_, mc)), 6)
        out.append(rec)
    return out

# ------------------------------------------------------------------ internal metrics with missing data
def pmat(X, Lkb):
    if X.shape[0] == 0 or Lkb <= 0: return np.zeros((X.shape[1], X.shape[1]), np.float32), 0
    if (X < 0).any():
        A1 = (X == 1).astype(np.float32); A0 = (X == 0).astype(np.float32)
        diff = A0.T @ A1 + A1.T @ A0; comp = diff + A0.T @ A0 + A1.T @ A1
        with np.errstate(invalid='ignore', divide='ignore'):
            frac = np.where(comp > 0, diff / np.where(comp > 0, comp, 1), 0.0)
        return (frac * X.shape[0] / Lkb).astype(np.float32), int(X.shape[0])
    Xf = X.astype(np.float32); Y = 1.0 - Xf
    return (Xf.T @ Y + Y.T @ Xf) / Lkb, int(X.shape[0])
def mpair(P, A):
    A = np.asarray(A)
    if len(A) < 2: return None
    iu = np.triu_indices(len(A), 1); return float(P[np.ix_(A, A)][iu].mean())
def mcross(P, A, B):
    if len(A) == 0 or len(B) == 0: return None
    return float(P[np.ix_(A, B)].mean())
def knn_cluster(P, pool, k, rng):
    pool = np.asarray(pool)
    if k > len(pool) or k < 2: return None
    seed = int(rng.choice(pool)); dd = P[seed, pool]
    return pool[np.argsort(dd + rng.random(len(pool)) * 1e-6)][:k]

# ------------------------------------------------------------------ masks / maps
ORIG = {}; SHIFT = {}; MUT = {}; MASK = None; TPL = None
def init_worker():
    global MASK
    MASK = g.FullSpanMask()

def load_globals():
    for t in g.build_tiles(): ORIG[t['tile_id']] = t
    MUT.update(pickle.load(open(os.path.join(SCR, 'mutmaps.pkl'), 'rb'))['tiles'])
    cen = c4.centromeres(); chroms = sorted({t['chrom'] for t in ORIG.values()}, key=lambda c: int(c[3:]))
    for ch in chroms:
        P, R, diag = c4.shifted_chrom(ch, 10_000_000, cen[ch])
        for t in ORIG.values():
            if t['chrom'] == ch:
                pos, rate = c4.cut_tile(P, R, t['s0'], t['s1']); SHIFT[t['tile_id']] = {'pos': pos, 'rate': rate}
    global TPL
    TPL = dict(np.load(os.path.join(SCR, 'miss_template.npz')))

def blend_map(tid, rho):
    to = ORIG[tid]
    if rho >= 0.999: return {'pos': to['pos'], 'rate': to['rate']}
    sh = SHIFT[tid]
    if rho <= 0.001: return {'pos': sh['pos'], 'rate': sh['rate']}
    P = np.unique(np.concatenate([to['pos'], sh['pos']]))
    def pw(pos, rate):
        i = np.clip(np.searchsorted(pos, P, side='right') - 1, 0, len(rate) - 1); return rate[i]
    r = rho * pw(to['pos'], to['rate']) + (1 - rho) * pw(sh['pos'], sh['rate'])
    return {'pos': P.astype(float), 'rate': r[:-1]}

def template_window(rng):
    """pick a 5 Mb stretch of the chr22 template (25 Mb long); returns index range."""
    tp = TPL['pos']; lo = tp[0]; hi = tp[-1]
    s = rng.uniform(lo, hi - g.SEG_LEN)
    a = int(np.searchsorted(tp, s)); b = int(np.searchsorted(tp, s + g.SEG_LEN))
    return a, b, s

def apply_masks(G2, sp, rng, opts):
    """Returns genotype matrix with missing (-1), positions, and per-10kb callability multiplier."""
    n = G2.shape[1]
    call_mult = np.ones(g.SEG_LEN // 10_000)
    if not (opts.get('missing') or opts.get('callability')):
        return G2, sp, call_mult, 0
    a, b, s = template_window(rng)
    tp = TPL['pos'][a:b] - s
    if opts.get('callability'):
        kept = TPL['kept'][a:b]
        raw_bin = np.histogram(tp, bins=np.arange(0, g.SEG_LEN + 1, 10_000))[0].astype(float)
        kept_bin = np.histogram(tp[kept], bins=np.arange(0, g.SEG_LEN + 1, 10_000))[0].astype(float)
        ret = np.where(raw_bin > 0, kept_bin / np.maximum(raw_bin, 1), 0.0)
        m = ret.mean()
        call_mult = ret / m if m > 0 else call_mult
        call_mult = np.clip(call_mult, 0.0, 3.0)
    if opts.get('missing'):
        tm = TPL['miss'][a:b]
        # nearest template site for every simulated site
        idx = np.clip(np.searchsorted(tp, sp), 1, len(tp) - 1)
        left = np.abs(sp - tp[idx - 1]) <= np.abs(tp[idx] - sp)
        idx = np.where(left, idx - 1, idx)
        mm = tm[idx]  # sites x haps
        G2 = G2.copy(); G2[mm] = -1
        nmiss = int(mm.sum())
    else:
        nmiss = 0
    if opts.get('callability'):
        # uncalled stretches: gaps between consecutive panel-kept template sites longer than GAP_BP delete simulated sites inside
        GAP = opts.get('gap_bp', 5000)
        kp = tp[TPL['kept'][a:b]]
        gaps = np.diff(kp); big = np.where(gaps > GAP)[0]
        drop = np.zeros(len(sp), bool)
        for i in big:
            drop |= (sp > kp[i]) & (sp < kp[i + 1])
        G2 = G2[~drop]; sp = sp[~drop]
    return G2, sp, call_mult, nmiss

def job(a):
    design_id, model, rho, rep, tid, seed, p, opts = a
    t0 = time.time(); to = ORIG[tid]; ch = to['chrom']; s0 = to['s0']
    rng_mask = np.random.default_rng(seed + 31337)
    rt = blend_map(tid, rho)
    dem = demography(p, model, opts)
    ts = msprime.sim_ancestry(samples=samples(), demography=dem, recombination_rate=msprime.RateMap(position=np.asarray(rt['pos'], float), rate=np.asarray(rt['rate'], float)),
                              random_seed=seed, gene_conversion_rate=GC, gene_conversion_tract_length=GC_TRACT)
    mm = MUT[tid]
    # callability multiplier is drawn first so the mutation map can include it
    G2_dummy = None
    rel = mm['rel_cap'].copy()
    a_, b_, s_ = template_window(rng_mask)
    call_mult = np.ones(g.SEG_LEN // 10_000)
    if opts.get('callability'):
        tp = TPL['pos'][a_:b_] - s_; kept = TPL['kept'][a_:b_]
        raw_bin = np.histogram(tp, bins=np.arange(0, g.SEG_LEN + 1, 10_000))[0].astype(float)
        kept_bin = np.histogram(tp[kept], bins=np.arange(0, g.SEG_LEN + 1, 10_000))[0].astype(float)
        ret = np.where(raw_bin > 0, kept_bin / np.maximum(raw_bin, 1), 0.0)
        m = ret.mean(); call_mult = np.clip(ret / m if m > 0 else call_mult, 0.0, 3.0)
    mrate = msprime.RateMap(position=np.arange(0, g.SEG_LEN + 1, 10_000, dtype=float), rate=p['mu'] * rel * call_mult)
    mts = msprime.sim_mutations(ts, rate=mrate, random_seed=seed + 100000)
    names = [q.metadata['name'] for q in mts.populations()]
    grp = np.array([{'WEST': 'west', 'LWK': 'east', 'MKK': 'east', 'OOA': 'nonAFR'}[names[mts.node(u).population]] for u in mts.samples()])
    afr = grp != 'nonAFR'
    Gm = mts.genotype_matrix(); sp = mts.tables.sites.position
    del mts, ts
    G2, nsw = g.add_switch_errors(Gm, SW, np.random.default_rng(seed + 999)); del Gm
    n = G2.shape[1]
    # missingness template + uncalled stretches (same template window as the callability multiplier)
    nmiss = 0
    if opts.get('missing'):
        tp = TPL['pos'][a_:b_] - s_; tm = TPL['miss'][a_:b_]
        idx = np.clip(np.searchsorted(tp, sp), 1, len(tp) - 1)
        left = np.abs(sp - tp[idx - 1]) <= np.abs(tp[idx] - sp)
        idx = np.where(left, idx - 1, idx)
        G2 = G2.copy(); msk = tm[idx]; G2[msk] = -1; nmiss = int(msk.sum())
    if opts.get('callability'):
        GAP = opts.get('gap_bp', 5000)
        tp = TPL['pos'][a_:b_] - s_; kp = tp[TPL['kept'][a_:b_]]
        big = np.where(np.diff(kp) > GAP)[0]
        drop = np.zeros(len(sp), bool)
        for i in big: drop |= (sp > kp[i]) & (sp < kp[i + 1])
        G2 = G2[~drop]; sp = sp[~drop]
    miss = G2 < 0
    nm = miss.sum(1); nalt = (G2 == 1).sum(1); n0 = (G2 == 0).sum(1)
    biall = (nalt + n0) > 0
    called = n - nm
    pa = (nalt >= 1) & (n0 >= 1)
    Mall = G2[pa].astype(np.int8); pall = sp[pa]
    keep = (nm <= 11) & (nalt >= 3) & (nalt <= called - 3)
    M = G2[keep].astype(np.int8); spos = sp[keep].astype(np.int32); del G2
    use_missing = bool((M < 0).any())
    meas = g.perturbed_measure_map(to['pos'], to['rate'], 0.0, 0)
    counts, hits = scan_windows(M, spos, afr, use_missing)
    rpp = MUT[tid]['real_pos_pass']
    L = build_loci(hits, M, spos, afr, meas, grp)
    AFR = np.where(afr)[0]; WEST = np.where(grp == 'west')[0]; EAST = np.where(grp == 'east')[0]
    annotate_loci(L, ch, s0, n, grp, afr, AFR, WEST, EAST, Mall, pall, meas, np.random.default_rng(seed + 4242))
    for x in L:
        j0 = x['sp_s'] // 10000; nw = (x['sp_e'] - x['sp_s'] - 30000) // 10000 + 1
        x['fail_real_pos'] = bool(not rpp[j0:j0 + nw].all())
    return dict(design=design_id, model=model, rho=rho, rep=rep, tile_id=tid, secs=round(time.time() - t0, 2),
                n_sites_scan=int(len(spos)), n_missing=nmiss, counts=counts.astype(np.int16).tolist(), loci=L,
                rss_mb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1))

def annotate_loci(L, ch, s0, n, grp, afr, AFR, WEST, EAST, Mall, pall, meas, rng):
    mp_, mc = meas
    det = [(x['sp_s'], x['sp_e']) for x in L]; used = []
    for x in L:
        s, e = x['sp_s'], x['sp_e']; Ln = e - s
        x['masked'] = MASK.masked(ch, s0 + s, s0 + e) is not None
        C = np.array(sorted(x['ci'])); Wc = C[grp[C] == 'west']; Ec = C[grp[C] == 'east']
        x['n_west'] = int(len(Wc)); x['n_east'] = int(len(Ec)); x['n_lwk'] = int(sum(1 for i in Ec if i not in (42, 43)))
        x.pop('ci', None)
        if x['masked']: continue
        cs_, ce_ = s + int(0.2 * Ln), e - int(0.2 * Ln); Lkb = (ce_ - cs_) / 1000.0
        sel = (pall >= cs_) & (pall < ce_)
        P, nsite = pmat(Mall[sel], Lkb)
        nonC = np.setdiff1d(np.arange(n), C); nonC_afr = np.intersect1d(nonC, AFR)
        nw_ = nonC_afr[grp[nonC_afr] == 'west']; ne_ = nonC_afr[grp[nonC_afr] == 'east']
        x['core'] = dict(pi_in=mpair(P, C), d_xy_afr=mcross(P, C, nonC_afr), pi_WW=mpair(P, Wc), pi_WE=mcross(P, Wc, Ec),
                         bg_WW=mpair(P, nw_), bg_WE=mcross(P, nw_, ne_))
        rate_t = (np.interp(e, mp_, mc) - np.interp(s, mp_, mc)) / (Ln / 1e6)
        starts = np.arange(0, g.SEG_LEN - Ln + 1, 10_000)
        rates = (np.interp(starts + Ln, mp_, mc) - np.interp(starts, mp_, mc)) / (Ln / 1e6)
        order = np.argsort((np.log1p(rates) - np.log1p(rate_t)) ** 2)
        ctrl = None
        for j in order[:400]:
            a_ = int(starts[j]); b_ = a_ + Ln
            if any(a_ < q and r < b_ for r, q in det) or any(a_ < q and r < b_ for r, q in used): continue
            if MASK.masked(ch, s0 + a_, s0 + b_) is not None: continue
            used.append((a_, b_)); ctrl = (a_, b_); break
        if ctrl:
            a_, b_ = ctrl; ca, cb = a_ + int(0.2 * Ln), b_ - int(0.2 * Ln)
            sel = (pall >= ca) & (pall < cb); P, nsite = pmat(Mall[sel], (cb - ca) / 1000.0)
            cl = knn_cluster(P, AFR, min(len(C), len(AFR) - 2), rng)
            dd = {}
            if cl is not None:
                rest = np.setdiff1d(AFR, cl); dd.update(pi_in=mpair(P, cl), d_xy_afr=mcross(P, cl, rest))
            x['control'] = dd
    for x in L:
        for k in ('core', 'control'):
            if k in x:
                x[k] = {kk: (None if vv is None else round(float(vv), 5)) for kk, vv in x[k].items()}

def main():
    design = json.load(open(sys.argv[1])); outf = sys.argv[2]; nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    load_globals()
    jobs = []
    for D in design:
        for tid in D['tiles']:
            seed = int(1 + (D['rep'] * 7919 + tid * 104729 + D.get('seed_off', 0)) % (2 ** 31 - 300000))
            jobs.append((D['design'], D['model'], D['rho'], D['rep'], tid, seed, D['params'], D['opts']))
    done = set()
    if os.path.exists(outf):
        for l in open(outf):
            r = json.loads(l); done.add((r['design'], r['tile_id']))
    todo = [j for j in jobs if (j[0], j[4]) not in done]
    print(f'{len(jobs)} jobs, {len(todo)} to do, {nproc} workers', flush=True)
    T = time.time(); ctx = mp.get_context('fork')
    with ctx.Pool(nproc, initializer=init_worker, maxtasksperchild=100) as pool, open(outf, 'a') as fo:
        for k, r in enumerate(pool.imap_unordered(job, todo, chunksize=1)):
            fo.write(json.dumps(r) + '\n'); fo.flush()
            if k % 200 == 0: print(k, len(todo), round(time.time() - T, 1), r['design'], r['secs'], r['rss_mb'], flush=True)
    print('ALL DONE', round(time.time() - T, 1), flush=True)

if __name__ == '__main__':
    main()
