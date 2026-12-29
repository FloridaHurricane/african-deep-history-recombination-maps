#!/usr/bin/env python3
"""Fitted model replay, step 0: empirical callability / missingness template from the local HGSVC3 chr22 long-read SNV calls.
Panel = Track A (114 haplotypes: 30 West + 14 East + 70 non-African; ACB/ASW removed), same as the real Step 2 rescan.
Outputs (_scratch/miss_template.npz):
  * per-haplotype missing-genotype mask on the chr22 panel sites (1 kb bins -> used as a spatial template that is transplanted
    onto simulated tiles), with the chr22-specific NA19434 dropout replaced by another LWK haplotype's pattern;
  * site-level filter outcome (<=10% missing, 3 <= AC <= called-3) -> empirical site retention;
  * real kept-SNV counts per 10 kb bin on chr22 (exact, not the tabix proxy) for calibrating the callability mask.
Author: R. Taylor. Local only, 0 downloads."""
import os, gzip, json, collections
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
G = INPUTS + '/'
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.join(ROOT, '_scratch'); os.makedirs(SCR, exist_ok=True)
S = [x.split('\t') for x in list(open(G + 'reference_annotations/hgsvc3_sample_populations.tsv'))[1:]]
S = [(a, b, c.strip()) for a, b, c in S]
haps = []; grp = []
for i, (s, p, sp) in enumerate(S):
    for h in (0, 1):
        if sp == 'AFR' and p in ('ACB', 'ASW'): continue
        haps.append((i, s, p)); grp.append('nonAFR' if sp != 'AFR' else ('west' if p in ('YRI', 'GWD', 'MSL', 'ESN') else 'east'))
grp = np.array(grp); assert len(haps) == 114
pos = []; rows = []; chrom = []
for l in gzip.open(G + 'hgsvc3/chr22/hgsvc3_chr22.vcf.gz', 'rt'):
    p = l.rstrip('\n').split('\t')
    if p[0] != 'chr22' or len(p[3]) != 1 or len(p[4]) != 1 or p[3] not in 'ACGT' or p[4] not in 'ACGT': continue
    row = np.full(114, -1, np.int8)
    for k, (i, s, _) in enumerate(haps):
        gg = p[9 + i]
        if len(gg) >= 3 and gg[1] in '|/':
            c = gg[0] if haps[k][0] == i and k % 1 == 0 else None
    rows.append(p); pos.append(int(p[1]))
# parse properly (haplotype index within sample)
rows2 = []
for p in rows:
    row = np.full(114, -1, np.int8)
    for k, (i, s, _) in enumerate(haps):
        gg = p[9 + i]
        if len(gg) >= 3 and gg[1] in '|/':
            a = gg[0] if (k == 0 or haps[k - 1][0] != i) else gg[2]
            if a == '0': row[k] = 0
            elif a == '1': row[k] = 1
    rows2.append(row)
M = np.array(rows2, np.int8); pos = np.array(pos, np.int64)
n = 114; nm = (M < 0).sum(1); nalt = (M == 1).sum(1)
kept = (nm <= 11) & (nalt >= 3) & (nalt <= n - nm - 3)
names = [f'{s}.{1 if (k == 0 or haps[k-1][0] != i) else 2}' for k, (i, s, _) in enumerate(haps)]
per_hap = (M < 0).mean(0)
# NA19434 dropout on chr22 is chromosome-specific (it is a normal carrier genome-wide): replace with NA19384 (LWK) pattern
rep = {}
for k, nmn in enumerate(names):
    if nmn.startswith('NA19434'):
        donor = [j for j, q in enumerate(names) if q.startswith('NA19384') and q[-1] == nmn[-1]][0]
        rep[k] = donor
MM = M.copy()
for k, dnr in rep.items(): MM[:, k] = M[:, dnr]
miss = (MM < 0)
nm2 = miss.sum(1); nalt2 = (MM == 1).sum(1)
kept2 = (nm2 <= 11) & (nalt2 >= 3) & (nalt2 <= n - nm2 - 3)
# restrict template to the chr22 region covered by callable tiles (21.9-46.9 Mb) to avoid the acrocentric arm / centromere
lo, hi = 21_874_443, 46_874_443
sel = (pos >= lo) & (pos < hi)
summ = {'chr22_panel_snvs': int(len(pos)), 'frac_sites_dropped_missing_gt10pct': round(float((nm > 11).mean()), 4),
        'frac_sites_AC_lt3': round(float((nalt < 3).mean()), 4), 'missing_frac_panel_raw': round(float((M < 0).mean()), 4),
        'missing_frac_by_group_raw': {g_: round(float((M[:, grp == g_] < 0).mean()), 4) for g_ in ('west', 'east', 'nonAFR')},
        'NA19434_chr22_missing': {names[k]: round(float(per_hap[k]), 4) for k in rep},
        'missing_frac_template_after_NA19434_replacement': round(float(miss.mean()), 4),
        'missing_frac_by_group_template': {g_: round(float(miss[:, grp == g_].mean()), 4) for g_ in ('west', 'east', 'nonAFR')},
        'template_region': [lo, hi], 'template_sites': int(sel.sum()), 'template_kept_sites': int((sel & kept2).sum()),
        'missing_frac_among_kept_template_sites': round(float(miss[sel & kept2].mean()), 4)}
np.savez_compressed(os.path.join(SCR, 'miss_template.npz'), pos=pos[sel], miss=miss[sel], kept=kept2[sel], grp=grp, names=np.array(names))
json.dump(summ, open(os.path.join(SCR, 'miss_template_summary.json'), 'w'), indent=1)
print(json.dumps(summ, indent=1))
