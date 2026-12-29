#!/usr/bin/env python3
"""Test A: empirical covariate / overlap audit of Reich's 141 loci (66 clusters) vs random and stratum-matched control windows.
Local files only, 0 downloads. Coordinates: Reich hg19 (as printed) and exact GRCh38 liftover from reich_141_loci_hg19_hg38.tsv.
Pyrho YRI and GENCODE/phastCons/segdup/HGSVC SV/inversion tracks are GRCh38; Murphy B and IBDmix (1000G phase 3) are hg19."""
import os, sys, json, gzip, re, time, collections, resource
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
G = os.path.abspath(os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(HERE, '..', '..', 'inputs'))) + '/'
V2 = G + 'phase8_sbi_design/sim_upgrade_gate_v2'; ZD = V2 + '/zero_download_diagnostics'
sys.path.insert(0, V2); sys.path.insert(0, ZD)
import gatelib as g, check4_design_c_shift as c4

R66 = G + 'phase9_paper3_discovery/reich_66_overlap/'
SEED = 20261229; NCTRL = 400
AUT = [f'chr{i}' for i in range(1, 23)]
T0 = time.time(); rng = np.random.default_rng(SEED)

# ---------------- Reich loci ----------------
loci = []
for i, l in enumerate(open(R66 + 'reich_141_loci_hg19_hg38.tsv')):
    if i == 0: continue
    p = l.rstrip('\n').split('\t')
    loci.append(dict(locus=p[0], cluster=int(p[1]), chrom=p[2], s19=int(p[3]), e19=int(p[4]), s38=int(p[5]), e38=int(p[6]), genes=p[7]))
assert len(loci) == 141 and len({x['cluster'] for x in loci}) == 66
assert all((x['e19'] - x['s19']) == (x['e38'] - x['s38']) for x in loci)
parsed = json.load(open(R66 + 'reich_edt1_loci_parsed.json'))
rx = re.compile(r'^(?:(\d+) )?(\S+) (\d+) ([\d.]+) (\d+) \((\d+)-(\d+)\) (\d+) (\d+) \((\d+)-(\d+)\) ([\d.]+) (\d+) \((\d+)-(\d+)\)')
pmap = {}; nparse = 0
for d in parsed:
    m = rx.match(d['genes_raw'])
    if not m: continue
    nparse += 1
    pmap[(d['chrom'], d['start_hg19'])] = dict(p_real=float(m.group(4)), TAfr=int(m.group(5)), TAfr_pct=int(m.group(8)), TAfrNea=int(m.group(9)),
        P700=float(m.group(12)), TAfrDen=int(m.group(13)), span_kb_tbl=int(m.group(3)))
for x in loci:
    x.update(pmap.get((x['chrom'], x['s19']), {}))
n_with_stats = sum('TAfr' in x for x in loci)
assert all(x.get('p_real') is None or abs(x['p_real'] - [d for d in parsed if (d['chrom'], d['start_hg19']) == (x['chrom'], x['s19'])][0]['p_real']) < 1e-9 for x in loci)

# ---------------- chain hg38->hg19 (verbatim logic of joint-trap loader) ----------------
def load_chain(path):
    blocks = collections.defaultdict(list); cur = None
    with gzip.open(path, 'rt') as f:
        for ln in f:
            ln = ln.strip()
            if not ln: cur = None; continue
            if ln.startswith('chain'):
                p = ln.split(); cur = dict(t=p[2], tpos=int(p[5]), q=p[7], qstrand=p[9], qpos=int(p[10]), score=int(p[1])); continue
            if cur is None: continue
            p = ln.split(); size = int(p[0])
            blocks[cur['t']].append((cur['tpos'], cur['tpos'] + size, cur['qpos'], cur['qstrand'], 0, cur['q'], cur['score']))
            if len(p) == 3: cur['tpos'] += size + int(p[1]); cur['qpos'] += size + int(p[2])
    return blocks
def lift_vec(blocks, c, pos):
    bl = sorted([b for b in blocks.get(c, []) if b[5] == c and b[3] == '+'], key=lambda b: b[0])
    S = np.array([b[0] for b in bl], np.int64); E = np.array([b[1] for b in bl], np.int64)
    Q = np.array([b[2] for b in bl], np.int64); SC = np.array([b[6] for b in bl])
    pos = np.asarray(pos, np.int64); out = np.full(len(pos), -1, np.int64); best = np.full(len(pos), -1.0)
    order = np.argsort(pos); ps = pos[order]
    lo = np.searchsorted(ps, S, side='left'); hi = np.searchsorted(ps, E, side='left')
    for j in range(len(bl)):
        if hi[j] <= lo[j]: continue
        idx = order[lo[j]:hi[j]]; ii = idx[SC[j] > best[idx]]
        out[ii] = Q[j] + (pos[ii] - S[j]); best[ii] = SC[j]
    return out
CH = load_chain(G + 'african-deep-haplotypes-catalog/data/annotations/hg38ToHg19.over.chain.gz')
# lift check: Reich loci hg38 -> hg19 must reproduce printed hg19 starts
lift_ok = 0
for c in AUT:
    L = [x for x in loci if x['chrom'] == c]
    if not L: continue
    s = lift_vec(CH, c, [x['s38'] for x in L]); e = lift_vec(CH, c, [x['e38'] - 1 for x in L])
    lift_ok += int(sum((a == x['s19']) and (b == x['e19'] - 1) for a, b, x in zip(s, e, L)))

# ---------------- control windows (GRCh38, inside the 519 callable 5 Mb tiles) ----------------
tiles = g.build_tiles(); assert len(tiles) == 519
tS = np.array([t['s1'] - t['s0'] for t in tiles], float); tP = tS / tS.sum()
ctrl = []  # (locus index, chrom, s38, e38)
for li, x in enumerate(loci):
    L = x['e38'] - x['s38']
    ti = rng.choice(len(tiles), NCTRL, p=tP)
    for t in ti:
        T = tiles[t]; s = int(rng.integers(T['s0'], T['s1'] - L)); ctrl.append((li, T['chrom'], s, s + L))
W = [(li, x['chrom'], x['s38'], x['e38']) for li, x in enumerate(loci)]
ALL = W + ctrl; NL = len(W)
chrom = np.array([a[1] for a in ALL]); S38 = np.array([a[2] for a in ALL], np.int64); E38 = np.array([a[3] for a in ALL], np.int64)
LI = np.array([a[0] for a in ALL]); IS_R = np.arange(len(ALL)) < NL

# ---------------- covariates ----------------
def merge(iv):
    iv = sorted(iv); out = []
    for a, b in iv:
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out
def cov_frac_builder(ivd):
    pre = {}
    for c, iv in ivd.items():
        m = merge(iv)
        if not m: continue
        gs = np.array([a for a, b in m], np.int64); ge = np.array([b for a, b in m], np.int64)
        pre[c] = (gs, ge, np.concatenate([[0], np.cumsum(ge - gs)]))
    def f(c, s, e):
        if c not in pre: return np.zeros(len(s))
        gs, ge, cum = pre[c]
        def cv(x):
            i = np.searchsorted(gs, x, side='right') - 1; ic = np.clip(i, 0, len(gs) - 1)
            return np.where(i < 0, 0, cum[ic] + np.clip(x - gs[ic], 0, ge[ic] - gs[ic]))
        return (cv(e) - cv(s)) / np.maximum(e - s, 1)
    return f
genes = collections.defaultdict(list); exons = collections.defaultdict(list); gnamed = collections.defaultdict(list)
with gzip.open(G + 'ref_hg38/gencode.v47.annotation.gtf.gz', 'rt') as f:
    for l in f:
        if l[0] == '#': continue
        p = l.split('\t', 5)
        if p[0] not in AUT: continue
        if p[2] == 'gene':
            genes[p[0]].append((int(p[3]) - 1, int(p[4])))
            mname = re.search(r'gene_name "([^"]+)"', p[5] if len(p) > 5 else '')
            if mname is None: mname = re.search(r'gene_name "([^"]+)"', l)
            gnamed[p[0]].append((int(p[3]) - 1, int(p[4]), mname.group(1) if mname else ''))
        elif p[2] == 'exon': exons[p[0]].append((int(p[3]) - 1, int(p[4])))
gfrac = cov_frac_builder(genes); efrac = cov_frac_builder(exons)
pc = collections.defaultdict(list)
for l in gzip.open(G + 'phase9_paper3_discovery/sv_and_archaic_deserts/ref/phastConsElements30way.txt.gz', 'rt'):
    p = l.split('\t')
    if p[1] in AUT: pc[p[1]].append((int(p[2]), int(p[3])))
pcfrac = cov_frac_builder(pc)
sd = collections.defaultdict(list)
for l in gzip.open(G + 'african-deep-haplotypes-catalog/data/annotations/genomicSuperDups.txt.gz', 'rt'):
    p = l.split('\t')
    if p[1] in AUT: sd[p[1]].append((int(p[2]), int(p[3])))
sdfrac = cov_frac_builder(sd)
inv = collections.defaultdict(list)
for l in gzip.open(G + 'phase8_sbi_design/smart_gate_results/annotations/hgsvc3_inv.vcf.gz', 'rt'):
    if l[0] == '#': continue
    p = l.split('\t', 8); m = re.search(r'SVLEN=(-?\d+)', p[7])
    if p[0] in AUT and m: s = int(p[1]); inv[p[0]].append((s, s + abs(int(m.group(1)))))
invfrac = cov_frac_builder(inv)
svpos = collections.defaultdict(list)
for i, l in enumerate(gzip.open(G + 'phase8_sbi_design/data/path3_longread_svs/sv_insdel_annot.tsv.gz', 'rt')):
    if i == 0: continue
    p = l.split('\t', 4)
    if p[1] in AUT: svpos[p[1]].append(int(p[2]))
svpos = {c: np.sort(np.array(v, np.int64)) for c, v in svpos.items()}
tb = json.load(open(G + 'phase7/trackB_22chr_hunt/hgsvc3_22chr_candidates.json'))['loci']
tbd = collections.defaultdict(list)
for x in tb: tbd[x['chrom']].append((x['span_start'], x['span_end']))
tbfrac = cov_frac_builder(tbd)
cat = json.load(open(G + 'phase9_paper3_discovery/pan_african_ancient_projection/clean_4257_catalog.json'))
catd = collections.defaultdict(list)
for x in cat: catd[x['chrom']].append((x['span_start'], x['span_end']))
catfrac = cov_frac_builder(catd)
assert len(cat) == 4257

PY = {}
for c in AUT:
    ps, rates, cms = g.load_yri_map(c); PY[c] = (ps, cms)
cen = c4.centromeres(); SH = {}
for c in AUT:
    P, Rr, _ = c4.shifted_chrom(c, 10_000_000, cen[c])
    cum = np.concatenate([[0.0], np.cumsum(np.diff(P) * Rr[:-1] * 1e-6)]); SH[c] = (P, cum)
def rate(mp, c, s, e):
    ps, cm = mp[c]; return (np.interp(e, ps, cm) - np.interp(s, ps, cm)) / ((e - s) / 1e6)
DD = G + 'phase8_sbi_design/data/path1_deserts_bgs/'
def load_bmap(path):
    a = np.loadtxt(path); B = a[:, 0] / 1000.0; Lb = a[:, 1].astype(np.int64)
    ends = np.cumsum(Lb); starts = ends - Lb; cum = np.concatenate([[0.0], np.cumsum(Lb * B)])
    def integ(x):
        x = np.asarray(x, np.int64); i = np.searchsorted(starts, x, side='right') - 1; ic = np.clip(i, 0, len(starts) - 1)
        return cum[ic] + np.clip(x - starts[ic], 0, ends[ic] - starts[ic]) * B[ic]
    return integ
BM = {c: load_bmap(f'{DD}murphy_cadd/CADD_bestfit/{c}.bmap.txt') for c in AUT}

N = len(ALL)
V = {k: np.full(N, np.nan) for k in ['rec', 'rec_flank50', 'rec_shift', 'B', 'gene', 'exon', 'phastcons', 'segdup', 'inversion', 'sv_pm10kb', 'trackB', 'cat4257']}
S19 = np.full(N, -1, np.int64); E19 = np.full(N, -1, np.int64)
for c in AUT:
    ix = np.where(chrom == c)[0]
    if not len(ix): continue
    s, e = S38[ix], E38[ix]
    V['rec'][ix] = rate(PY, c, s, e); V['rec_flank50'][ix] = rate(PY, c, np.maximum(s - 50000, 0), e + 50000)
    V['rec_shift'][ix] = rate(SH, c, s, e)
    V['gene'][ix] = gfrac(c, s, e); V['exon'][ix] = efrac(c, s, e); V['phastcons'][ix] = pcfrac(c, s, e)
    V['segdup'][ix] = sdfrac(c, s, e); V['inversion'][ix] = invfrac(c, s, e)
    V['trackB'][ix] = tbfrac(c, s, e); V['cat4257'][ix] = catfrac(c, s, e)
    sp = svpos.get(c, np.zeros(0, np.int64)); V['sv_pm10kb'][ix] = np.searchsorted(sp, e + 10000) - np.searchsorted(sp, s - 10000)
    a = lift_vec(CH, c, s); b = lift_vec(CH, c, e - 1)
    ok = (a >= 0) & (b >= a) & ((b - a + 1) <= 2 * (e - s))
    S19[ix[ok]] = a[ok]; E19[ix[ok]] = b[ok] + 1
    # Reich loci: use the printed hg19 coordinates exactly
    for j in ix[IS_R[ix]]:
        S19[j] = loci[LI[j]]['s19']; E19[j] = loci[LI[j]]['e19']
    ok2 = S19[ix] >= 0
    V['B'][ix[ok2]] = (BM[c](E19[ix[ok2]]) - BM[c](S19[ix[ok2]])) / (E19[ix[ok2]] - S19[ix[ok2]])

# ---------------- IBDmix carriers (hg19), per archaic and population group ----------------
IBD = DD + 'IBDmix_calls_using_3_archaics/'
GROUPS = {'AFR_west': ['YRI', 'ESN', 'GWD', 'MSL'], 'AFR_east': ['LWK'], 'AFR_admixed': ['ASW', 'ACB'],
          'EUR': ['CEU', 'GBR', 'FIN', 'IBS', 'TSI'], 'EAS': ['CHB', 'CHS', 'JPT', 'KHV', 'CDX'], 'SAS': ['GIH', 'PJL', 'BEB', 'STU', 'ITU'], 'AMR': ['MXL', 'PUR', 'CLM', 'PEL']}
ARCH = ['Altai', 'Vindija', 'Chagyrskaya']
avail = {a: sorted(f.split('.')[0] for f in os.listdir(IBD + a)) for a in ARCH}
denom = collections.Counter(); seg = {}  # (arch, pop) -> chrom -> (s, e, id)
ids_by_pop = collections.defaultdict(set)
for a in ARCH:
    for pop in avail[a]:
        d = collections.defaultdict(list)
        with open(f'{IBD}{a}/{pop}.0.05cm.lod4.txt') as f:
            next(f)
            for l in f:
                p = l.split('\t'); ids_by_pop[pop].add(p[0]); d['chr' + p[1]].append((int(p[2]), int(p[3]), p[0]))
        seg[(a, pop)] = d
NIND = {p: len(v) for p, v in ids_by_pop.items()}
IBDF = {}  # key arch|group -> carrier fraction per window
for a in ARCH:
    for gname, pops in GROUPS.items():
        pops = [p for p in pops if (a, p) in seg]
        if not pops: continue
        cnt = np.zeros(N); den = sum(NIND[p] for p in pops)
        for p in pops:
            for c in AUT:
                ix = np.where((chrom == c) & (S19 >= 0))[0]
                if not len(ix) or not seg[(a, p)].get(c): continue
                arr = seg[(a, p)][c]; ss = np.array([t[0] for t in arr], np.int64); ee = np.array([t[1] for t in arr], np.int64)
                idn = np.array([hash(t[2]) for t in arr]); o = np.argsort(ss); ss, ee, idn = ss[o], ee[o], idn[o]
                maxlen = int((ee - ss).max())
                for j in ix:
                    lo = np.searchsorted(ss, S19[j] - maxlen); hi = np.searchsorted(ss, E19[j])
                    m = ee[lo:hi] > S19[j]
                    if m.any(): cnt[j] += len(set(idn[lo:hi][m].tolist()))
        IBDF[f'{a}|{gname}'] = cnt / den
for k, v in IBDF.items(): V['ibd_' + k] = v

# ---------------- statistics ----------------
ctrlmask = ~IS_R
def q(x, p): return float(np.nanpercentile(x, p))
summary = {}
rq = np.nanpercentile(V['rec'][ctrlmask], np.arange(10, 100, 10))
dec_R = np.searchsorted(rq, V['rec'][IS_R], side='right')
coldthr = q(V['rec'][ctrlmask], 10)
bq = np.nanpercentile(V['B'][ctrlmask], [100 / 3, 200 / 3])
def stratum(i):
    return (int(np.searchsorted(rq[[2, 5, 8]], V['rec'][i], side='right')), int(np.searchsorted(bq, V['B'][i], side='right')) if not np.isnan(V['B'][i]) else -1, int(V['gene'][i] >= 0.999))
STR = np.array([hash(stratum(i)) for i in range(N)])
for k, v in V.items():
    r = v[IS_R]; cc = v[ctrlmask]
    ok_r = ~np.isnan(r); ok_c = ~np.isnan(cc)
    try: mw = float(stats.mannwhitneyu(r[ok_r], cc[ok_c]).pvalue)
    except Exception: mw = None
    # stratum-matched expectation: mean over loci of control mean in the same rec4 x B3 x genic stratum (controls pooled genome-wide)
    mexp = []
    for j in range(NL):
        m = ctrlmask & (STR == STR[j]) & ~np.isnan(v)
        mexp.append(float(np.mean(v[m])) if m.sum() >= 30 else np.nan)
    mexp = np.array(mexp)
    d = dict(reich_median=float(np.nanmedian(r)), reich_mean=float(np.nanmean(r)), ctrl_median=float(np.nanmedian(cc)), ctrl_mean=float(np.nanmean(cc)),
             mannwhitney_p=mw, reich_frac_gt0=float(np.mean(r[ok_r] > 0)), ctrl_frac_gt0=float(np.mean(cc[ok_c] > 0)),
             matched_ctrl_mean=float(np.nanmean(mexp)), matched_loci_n=int(np.sum(~np.isnan(mexp))))
    # permutation p for mean vs matched: draw one matched control per locus, 10,000 times
    pools = [np.where(ctrlmask & (STR == STR[j]) & ~np.isnan(v))[0] for j in range(NL)]
    okj = [j for j in range(NL) if len(pools[j]) >= 30 and not np.isnan(v[j])]
    if okj:
        obs = float(np.mean([v[j] for j in okj])); prng = np.random.default_rng(SEED + 7)
        sims = np.zeros(10000)
        for j in okj: sims += v[pools[j][prng.integers(0, len(pools[j]), 10000)]]
        sims /= len(okj)
        d.update(matched_obs_mean=obs, matched_null_mean=float(sims.mean()), matched_perm_p_two_sided=float(min(1.0, 2 * min(np.mean(sims >= obs), np.mean(sims <= obs)) + 1 / 10000)))
    summary[k] = d

# cluster-level recombination / B (cluster span = min start..max end)
cl = collections.defaultdict(list)
for x in loci: cl[x['cluster']].append(x)
clrec = []; clB = []
for k, L in cl.items():
    c = L[0]['chrom']; s = min(x['s38'] for x in L); e = max(x['e38'] for x in L)
    s19 = min(x['s19'] for x in L); e19 = max(x['e19'] for x in L)
    clrec.append(float(rate(PY, c, np.array([s]), np.array([e]))[0])); clB.append(float((BM[c](np.array([e19])) - BM[c](np.array([s19])))[0] / (e19 - s19)))

# Reich per-locus statistics vs covariates
RS = {}
keys = ['p_real', 'TAfr', 'TAfr_pct', 'TAfrNea', 'P700', 'TAfrDen']
for kk in keys:
    vals = np.array([x.get(kk, np.nan) for x in loci], float)
    RS[kk] = dict(n=int(np.sum(~np.isnan(vals))), median=float(np.nanmedian(vals)), q10=q(vals, 10), q90=q(vals, 90))
    for cov in ['rec', 'rec_shift', 'B', 'phastcons', 'exon']:
        cv = V[cov][IS_R]; ok = ~np.isnan(vals) & ~np.isnan(cv)
        rho, p = stats.spearmanr(vals[ok], cv[ok]); RS[kk]['spearman_' + cov] = [float(rho), float(p)]
pct = np.array([x.get('TAfr_pct', np.nan) for x in loci], float); pct = pct[~np.isnan(pct)]
RS['TAfr_pct_distribution'] = dict(frac_le10=float(np.mean(pct <= 10)), frac_le25=float(np.mean(pct <= 25)), frac_ge75=float(np.mean(pct >= 75)),
    ks_uniform_p=float(stats.kstest(pct / 100.0, 'uniform').pvalue))
gap = np.array([x['TAfrNea'] - x['TAfr'] for x in loci if 'TAfr' in x], float)
RS['TAfrNea_minus_TAfr_ka'] = dict(median=float(np.median(gap)), frac_zero=float(np.mean(gap == 0)), frac_le50=float(np.mean(gap <= 50)))
pr = np.array([x.get('p_real', np.nan) for x in loci], float); rr = V['rec'][IS_R]
lowrec = rr <= np.nanmedian(rr)
RS['p_real_by_rec_half'] = dict(low_rec_median_p_real=float(np.nanmedian(pr[lowrec])), high_rec_median_p_real=float(np.nanmedian(pr[~lowrec])),
    mw_p=float(stats.mannwhitneyu(pr[lowrec & ~np.isnan(pr)], pr[~lowrec & ~np.isnan(pr)]).pvalue))

# IBDmix west vs east at Reich loci (paired) and frequency of loci with >=50% African carriers
ibd_extra = {}
for a in ARCH:
    w = V[f'ibd_{a}|AFR_west'][IS_R]; e = V[f'ibd_{a}|AFR_east'][IS_R]; eu = V[f'ibd_{a}|EUR'][IS_R]
    cw = V[f'ibd_{a}|AFR_west'][ctrlmask]; ce = V[f'ibd_{a}|AFR_east'][ctrlmask]
    ibd_extra[a] = dict(reich_loci_any_west_carrier=int(np.sum(w > 0)), reich_loci_any_east_carrier=int(np.sum(e > 0)), reich_loci_any_eur_carrier=int(np.sum(eu > 0)),
        reich_mean_east_minus_west=float(np.mean(e - w)), ctrl_mean_east_minus_west=float(np.mean(ce - cw)),
        reich_loci_ge50pct_west=int(np.sum(w >= 0.5)), reich_loci_ge10pct_west=int(np.sum(w >= 0.1)), ctrl_frac_ge10pct_west=float(np.mean(cw >= 0.1)),
        wilcoxon_east_vs_west_p=float(stats.wilcoxon(e, w).pvalue) if np.any(e != w) else None)


# ---------------- additional analyses ----------------
# (1) gnomAD v2.1.1 LOEUF: minimum oe_lof_upper over GENCODE genes overlapping each window (NaN if no scored gene)
LOE = {}
with gzip.open(G + 'phase9_paper3_discovery/sv_and_archaic_deserts/ref/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz', 'rt') as f:
    hdr = f.readline().rstrip('\n').split('\t'); ig = hdr.index('gene'); io = hdr.index('oe_lof_upper')
    for l in f:
        p = l.rstrip('\n').split('\t')
        try: v = float(p[io])
        except ValueError: continue
        LOE[p[ig]] = min(v, LOE.get(p[ig], 9e9))
loeuf = np.full(N, np.nan)
for c in AUT:
    arr = sorted(gnamed[c]); gs = np.array([a for a, b, n in arr], np.int64); ge = np.array([b for a, b, n in arr], np.int64); maxl = int((ge - gs).max())
    for j in np.where(chrom == c)[0]:
        lo = np.searchsorted(gs, S38[j] - maxl); hi = np.searchsorted(gs, E38[j])
        vals = [LOE[arr[k][2]] for k in range(lo, hi) if ge[k] > S38[j] and arr[k][2] in LOE]
        if vals: loeuf[j] = min(vals)
r_ = loeuf[IS_R]; c_ = loeuf[ctrlmask]
pools = [np.where(ctrlmask & (STR == STR[j]) & ~np.isnan(loeuf))[0] for j in range(NL)]
okj = [j for j in range(NL) if len(pools[j]) >= 30 and not np.isnan(loeuf[j])]
prng = np.random.default_rng(SEED + 9); sims = np.zeros(10000)
for j in okj: sims += loeuf[pools[j][prng.integers(0, len(pools[j]), 10000)]]
sims /= len(okj); obs = float(np.mean(loeuf[okj]))
loeuf_res = dict(reich_n_scored=int(np.sum(~np.isnan(r_))), reich_median=float(np.nanmedian(r_)), ctrl_median=float(np.nanmedian(c_)),
    reich_frac_loeuf_lt_0_35=float(np.nanmean(r_ < 0.35)), ctrl_frac_loeuf_lt_0_35=float(np.nanmean(c_ < 0.35)),
    matched_obs_mean=obs, matched_null_mean=float(sims.mean()), matched_perm_p_two_sided=float(min(1.0, 2 * min(np.mean(sims >= obs), np.mean(sims <= obs)) + 1e-4)))
# (2) Extended Data Table 1 forensic counts (super-archaic audit, run length)
tden = np.array([x['TAfrDen'] for x in loci], float); prl = np.array([x['p_real'] for x in loci], float); spn = np.array([x['span_kb_tbl'] for x in loci], float)
rho_d, p_d = stats.spearmanr(prl, tden); rho_s, p_s = stats.spearmanr(prl, spn); rho_sr, p_sr = stats.spearmanr(spn, V['rec'][IS_R])
forensic = dict(frac_TAfrDen_gt_1000ka=float(np.mean(tden > 1000)), frac_TAfrDen_gt_1200ka=float(np.mean(tden > 1200)), n_TAfrDen_lt_800ka=int(np.sum(tden < 800)),
    spearman_p_real_vs_TAfrDen=[float(rho_d), float(p_d)], spearman_p_real_vs_span=[float(rho_s), float(p_s)], spearman_span_vs_rec=[float(rho_sr), float(p_sr)],
    n_single_gridpoint_loci=int(np.sum(spn == 1)), span_kb_median=float(np.median(spn)), span_kb_sum=float(spn.sum()),
    printed_span_matches_lift_len=int(np.sum([(x['e19'] - x['s19']) // 1000 == x['span_kb_tbl'] for x in loci])))
# (3) joint (r, B) 5x5 quantile grid of callable control windows for simulation weighting
cr = V['rec'][ctrlmask]; cb = V['B'][ctrlmask]; okc = ~np.isnan(cr) & ~np.isnan(cb); cr, cb = cr[okc], cb[okc]
re_ = np.quantile(cr, [0.2, 0.4, 0.6, 0.8]); be_ = np.quantile(cb, [0.2, 0.4, 0.6, 0.8])
ri = np.searchsorted(re_, cr, side='right'); bi = np.searchsorted(be_, cb, side='right')
rr_ = V['rec'][IS_R]; bb_ = V['B'][IS_R]
rri = np.searchsorted(re_, rr_, side='right'); bbi = np.searchsorted(be_, bb_, side='right')
grid = []
for a_ in range(5):
    for b_ in range(5):
        m = (ri == a_) & (bi == b_)
        grid.append(dict(r_bin=a_, B_bin=b_, weight=float(m.mean()), r_median=float(np.median(cr[m])) if m.any() else None,
                         B_median=float(np.median(cb[m])) if m.any() else None, reich_loci=int(np.sum((rri == a_) & (bbi == b_)))))
rB_grid = dict(r_edges=re_.tolist(), B_edges=be_.tolist(), cells=grid, n_ctrl=int(okc.sum()))

res = dict(loeuf=loeuf_res, table_forensics=forensic, rB_grid=rB_grid, meta=dict(script='02_test_a_empirical.py', seed=SEED, n_loci=NL, n_clusters=len(cl), n_controls=int(ctrlmask.sum()), ctrl_per_locus=NCTRL,
    reich_stats_parsed=nparse, loci_with_reich_stats=n_with_stats, hg38_to_hg19_lift_exact_for_reich_loci=lift_ok,
    control_windows_lifted_to_hg19=int(np.sum(S19[ctrlmask] >= 0)), coldspot_threshold_cM_Mb_ctrl_p10=coldthr, rec_decile_edges=rq.tolist(), B_tertile_edges=bq.tolist(),
    ibdmix_individuals=NIND, ibdmix_groups=GROUPS, runtime_s=round(time.time() - T0, 1), peak_rss_mb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)),
    covariates=summary,
    rec_deciles_of_reich_loci=np.bincount(dec_R, minlength=10).tolist(),
    reich_loci_frac_in_coldspot=float(np.mean(V['rec'][IS_R] <= coldthr)), ctrl_frac_in_coldspot=float(np.mean(V['rec'][ctrlmask] <= coldthr)),
    reich_loci_shifted_rate_median=float(np.nanmedian(V['rec_shift'][IS_R])), reich_loci_frozen_rate_median=float(np.nanmedian(V['rec'][IS_R])),
    shift_over_frozen_ratio_median=float(np.nanmedian(V['rec_shift'][IS_R] / np.maximum(V['rec'][IS_R], 1e-6))),
    cluster_level=dict(rec_median=float(np.median(clrec)), B_median=float(np.median(clB)), n=len(clrec)),
    reich_table_stats=RS, ibdmix_extra=ibd_extra,
    per_locus=[dict(locus=x['locus'], cluster=x['cluster'], rec=float(V['rec'][i]), rec_shift=float(V['rec_shift'][i]), B=float(V['B'][i]), exon=float(V['exon'][i]),
        phastcons=float(V['phastcons'][i]), segdup=float(V['segdup'][i]), inversion=float(V['inversion'][i]), sv_pm10kb=int(V['sv_pm10kb'][i]),
        ibd_altai_west=float(V['ibd_Altai|AFR_west'][i]), ibd_altai_east=float(V['ibd_Altai|AFR_east'][i]), ibd_altai_eur=float(V['ibd_Altai|EUR'][i]),
        **{k: x.get(k) for k in keys}) for i, x in enumerate(loci)])
json.dump(res, open(HERE + '/test_a_results.json', 'w'), indent=1)
print(json.dumps(res['meta'])); print('done', round(time.time() - T0, 1))
