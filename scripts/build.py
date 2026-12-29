#!/usr/bin/env python3
"""Build Paper 3.0 main PDF + supplement PDF from the template, numbers.json and on-disk JSON."""
import json, re, subprocess, os, sys, shutil, html as H
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3numbers as PN
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'; SC = ROOT + 'scripts/'
N = dict(PN.N); J = PN.J
D = ROOT + 'data/reich_66_stress_test/'
N['D_sis_lo'] = str(min(s['spec'].get('sister_split', 0) for k, s in J['test_d_results']['scenarios'].items() if 'sister' in k))
N['D_sis_hi'] = str(max(s['spec'].get('sister_split', 0) for k, s in J['test_d_results']['scenarios'].items() if 'sister' in k))
LAB = json.load(open(ROOT + 'figures/scenario_labels.json'))['labels']
def pf(p):
    if p < 1e-3:
        m, e = f'{p:.2e}'.split('e'); return f'{m}×10<sup>{int(e)}</sup>' if p < 1e-4 or True else ''
    return f'{p:.2g}' if p < 0.01 else f'{p:.3g}'
def pfm(p):  # permutation p floor (10,000 draws): report as <=1e-4
    return '≤1.0×10<sup>-4</sup>' if p <= 1.0001e-4 else pf(p)
CSS = """
@page { size: Letter; margin: 0.72in 0.75in 0.75in 0.75in; @bottom-center { content: counter(page); font: 8.5pt 'DejaVu Sans', sans-serif; color: #555; } }
body { font-family: 'Liberation Serif', 'Times New Roman', serif; font-size: 10.4pt; line-height: 1.36; color: #111; }
h1 { font-family: 'DejaVu Sans', sans-serif; font-size: 16.5pt; line-height: 1.22; margin: 0 0 6pt 0; color: #0d2b45; }
h2 { font-family: 'DejaVu Sans', sans-serif; font-size: 12pt; margin: 13pt 0 4pt; color: #0d2b45; break-after: avoid; }
h3 { font-family: 'DejaVu Sans', sans-serif; font-size: 10.3pt; margin: 10pt 0 3pt; color: #1b4f72; break-after: avoid; }
p { margin: 0 0 5.5pt 0; text-align: justify; hyphens: auto; }
.auth { font-size: 10.5pt; margin: 0 0 4pt; } .note { font-size: 8.8pt; color: #333; background: #f4f6f8; padding: 5pt 7pt; border-left: 3px solid #1b6ca8; }
.abstract { margin-top: 6pt; } .abstract p { font-size: 10pt; }
.box { border: 1px solid #b8c7d6; background: #f7fafc; padding: 6pt 9pt; margin: 8pt 0; font-size: 9.6pt; break-inside: avoid; }
.box ol { margin: 3pt 0 3pt 16pt; padding: 0; } .box li { margin-bottom: 2.5pt; } .small { font-size: 9pt; }
figure { margin: 8pt 0 10pt; break-inside: avoid; } figure img { width: 100%; display: block; }
figcaption { font-size: 8.9pt; line-height: 1.3; margin-top: 3pt; text-align: justify; }
table { border-collapse: collapse; width: 100%; font-size: 8.4pt; margin: 4pt 0 2pt; font-family: 'DejaVu Sans', sans-serif; }
th, td { white-space: nowrap; padding: 2.2pt 4pt; border-bottom: 0.5pt solid #ccd; text-align: right; vertical-align: top; }
th { background: #e9eff5; border-top: 1pt solid #556; border-bottom: 0.8pt solid #556; }
td:first-child, th:first-child { text-align: left; }
.tbl { break-inside: avoid; margin: 8pt 0 10pt; } .tbl.small table { font-size: 7.5pt; } td:first-child { white-space: normal; } .tcap { font-size: 8.9pt; margin-bottom: 2pt; } .tnote { font-size: 8pt; color: #333; margin-top: 2pt; }
.refs p { font-size: 8.5pt; text-align: left; padding-left: 14pt; text-indent: -14pt; margin-bottom: 2pt; line-height: 1.25; }
tr.grp td { background: #f3f3f3; font-style: italic; text-align: left; }
"""
def table(cap, head, rows, note='', cls=''):
    t = f'<div class="tbl {cls}"><div class="tcap">{cap}</div><table><tr>' + ''.join(f'<th>{h}</th>' for h in head) + '</tr>'
    for r in rows:
        if isinstance(r, str): t += f'<tr class="grp"><td colspan="{len(head)}">{r}</td></tr>'
        else: t += '<tr>' + ''.join(f'<td>{c}</td>' for c in r) + '</tr>'
    return t + '</table>' + (f'<div class="tnote">{note}</div>' if note else '') + '</div>'
TA, TC, TB, DM, BS, TD = J['test_a_results'], J['test_c_results'], J['test_b_results'], J['derived_metrics'], J['test_d_bootstrap']['scenarios'], J['test_d_results']
cv = TA['covariates']; c4 = TC['C4_broad_rate_matched']['matched']
def f3(x): return f'{x:.3g}' if abs(x) >= 0.001 or x == 0 else f'{x:.2e}'
# ---- Table 1 ----
t1 = [('Fine-scale rate, frozen map (cM/Mb)', cv['rec']), ('±50 kb rate, frozen map (cM/Mb)', cv['rec_flank50']), ('Fine-scale rate, shifted map (cM/Mb)', cv['rec_shift']),
      ('B value', cv['B']), ('Exon fraction', cv['exon']), ('phastCons fraction', cv['phastcons']), ('Segmental-duplication fraction', cv['segdup']),
      ('Inversion fraction', cv['inversion']), ('SVs within ±10 kb (count)', cv['sv_pm10kb']), ('Overlap with 4,257-interval catalog', cv['cat4257'])]
rows = [[n, f3(v['reich_median']), f3(v['ctrl_median']), f3(v['matched_obs_mean']), f3(v['matched_null_mean']), pfm(v['matched_perm_p_two_sided'])] for n, v in t1]
lo = TA['loeuf']; rows.insert(5, ['LOEUF (overlapping genes)', f3(lo['reich_median']), f3(lo['ctrl_median']), f3(lo['matched_obs_mean']), f3(lo['matched_null_mean']), pfm(lo['matched_perm_p_two_sided'])])
rows.append('Controls matched on 2 Mb broad-rate quartile (Test C)')
c4b = TC['C4_broad_rate_matched']; rows.append(['2 Mb broad-scale rate, frozen map (Mann–Whitney p)', f3(c4b['broad_rate_median_loci']), f3(c4b['broad_rate_median_ctrl']), '—', '—', pf(c4b['mw_p_broad'])])
rows.append(['Fine-scale rate, frozen map', '—', '—', f3(c4['rec']['obs_mean']), f3(c4['rec']['matched_null_mean']), pfm(c4['rec']['perm_p_two_sided'])])
rows.append(['Fine-scale rate, shifted map', '—', '—', f3(c4['rec_shift']['obs_mean']), f3(c4['rec_shift']['matched_null_mean']), pfm(c4['rec_shift']['perm_p_two_sided'])])
T1 = table(f'<b>Table 2. Genomic profile of the {N["A_nloci"]} cluster loci against controls (Tests A and C).</b>', ['Feature', 'Loci median', 'Control median', 'Loci mean', 'Matched mean', 'Matched p'], rows,
     f'Controls: {N["A_cpl"]} length-matched windows per locus ({N["A_nctrl"]} in total). Medians describe the loci and the full control pool; matched mean and p compare the loci with one control per locus drawn from the same stratum (frozen-map recombination quartile × B tertile × genic status, i.e. fully genic or not), 10,000 draws, two-sided, so they test residual differences within strata. The 141 loci fall in 66 clusters and are not independent, so p-values are approximate. Broad-rate rows use controls matched on 2 Mb rate quartile instead; the 2 Mb rate row compares full-pool medians with a Mann–Whitney test. For binary overlap features the unmatched control mean is the share of controls overlapping (e.g., 0.106 for the catalog). LOEUF scored for {N["A_lo_n"]} loci. Values printed as ≤1.0×10<sup>-4</sup> are at the 10,000-draw permutation floor. Residual significance of the frozen-map rate within recombination quartiles reflects the loci’s skew toward the coldest decile.')
# ---- Table 2 ----
fv = J['figure_values']['fig5']['refitted']; b1 = J['b1_per_map_refit']['maps']
nm = [('C', '2020-style ghost-population pulse'), ('R_alt', 'Near-80/20 split-and-rejoin'), ('R', 'Split-and-rejoin'), ('E', 'Structured stem'), ('E_alt', 'Alternative structured stem')]
rows = [[n] + [f'{x:.2f}' for x in fv[k]] for k, n in nm]
rows.append('Refitted separately on each map; mean of three replicates (range) on fully held-out chromosomes')
for c, n in [('C', '2020 ghost-pulse class'), ('E', '2023 structured-stem class'), ('R', '2025 split-and-rejoin class')]:
    cells = []
    for m in ['frozen', 'shifted']:
        pc = b1[m]['per_class'][c]; reps = [r['distance'] for r in pc['replicates']]
        cells.append(f"{pc['distance_mean']:.2f} ({min(reps):.2f}–{max(reps):.2f})")
    rows.append([n, '—', cells[0], cells[1]])
T2 = table('<b>Table 1. Held-out distances of African-origin models across recombination maps (lower is closer).</b>', ['Model', 'Blended map', 'Frozen map', 'Fully shifted map'], rows,
     'Upper block: fitted on the blended map (surrogate training on 36 odd-chromosome tiles) and scored on the 255 even-chromosome tiles, which are only partially held out because candidate generation drew on all tiles (one replicate on extreme maps). Distances are descriptive (root summed squared standardized errors), not likelihoods, and are compared within a map.')
# ---- Table 3 ----
def ci(d, sc=1, fmt='{:.2f}'): return f"{fmt.format(d['point']*sc)} [{fmt.format(d['lo95']*sc)}–{fmt.format(d['hi95']*sc)}]"
def nest(d): return ci(d, 100, '{:.1f}')
BCS = J['test_d_blur_cluster_stratum']['scenarios']
rows = []
for s in BS:
    v = BS[s]
    rows.append([LAB[s], ci(v['loci_per_Gb'], 1, '{:.0f}'), ci(v['fwd_over_swap_blur15_mut']), nest(v['truetree_reich_strata_nested']), ci(v['truetree_reich_strata_gap'], 1, '{:.0f}'), ci(BCS[s]['blur15mut_cluster_stratum_nested'], 100, '{:.1f}'), ci(BCS[s]['blur15mut_cluster_stratum_gap'], 1, '{:.0f}')])
rt = TD['reich_targets']
rows.append(['<b>Observed clusters</b>', f"{TB['reich_reference']['loci_per_Gb']:.0f}", f"{DM['reich_obs_fwd_over_swap']:.2f}", f"{100*rt['frac_nested']:.1f}", f"{rt['gap_median_ka']:.0f}", f"{100*rt['frac_nested']:.1f}", f"{rt['gap_median_ka']:.0f}"])
T3 = table('<b>Table 3. Replicated coalescent benchmarks (Test D; point estimate [95% bootstrap interval]).</b>', ['Scenario', 'Loci per Gb', 'Label ratio', 'Nesting, true (%)', 'Gap, true (ka)', 'Nesting, blur (%)', 'Gap, blur (ka)'], rows,
     f'{N["D_nsc"]} scenarios × 26 cells × 10 replicates of 20 Mb; {N["D_nboot"]} bootstrap resamples of replicates within cells. Label ratio counts 1 kb grid points (windows) and uses the 15% node-age blur and the two-mutation filter. All nesting and gap columns are in the cluster stratum (the 25 grid cells weighted by their counts of the 141 loci). "True": loci passing the exact criterion on true trees. "Blur": loci passing the criterion after an independent 15% lognormal blur of each grid point’s criterion ages plus the two-mutation filter; nesting and gap are then scored on the loci’s true mean ages, so blur here models ascertainment error, not error in the ages themselves. Gaps are weighted medians of integer-ka values, so sparse bootstrap samples can put an interval bound at the point estimate (e.g., 59 [59–187]). Observed values come from the inferred graph and are repeated under both column pairs. Pulses into Neanderthals at 320 ka. Zero-flow rows use a 610 ka modern–archaic split; gene-flow rows 650 ka unless stated.', 'small')
# ---- references ----
R = json.load(open(ROOT + 'data/previous/references_formatted.json'))['formatted']
keep = [0, 1, 4, 5, 8, 10, 11, 16, 17, 18, 20, 22, 23, 25, 26, 27, 28, 30, 32, 33, 37, 38, 39, 41, 42, 46, 47, 48, 49, 50, 51, 52, 53]
refs = [R[i] for i in keep]
refs += ['Hubisz MJ, Williams AL, Siepel A (2020). Mapping gene flow between ancient hominins through demography-aware inference of the ancestral recombination graph. PLoS Genetics. 16(8):e1008895.',
         'Petr M, Hajdinjak M, Fu Q, Essel E, Rougier H, Crevecoeur I, et al. (2020). The evolutionary history of Neanderthal and Denisovan Y chromosomes. Science. 369(6511):1653-1656.',
         'Posth C, Wißing C, Kitagawa K, Pagani L, van Holstein L, Racimo F, et al. (2017). Deeply divergent archaic mitochondrial genome provides lower time boundary for African gene flow into Neanderthals. Nature Communications. 8:16046.',
         'Speidel L, Forest M, Shi S, Myers SR (2019). A method for genome-wide genealogy estimation for thousands of samples. Nature Genetics. 51(9):1321-1329.']
def clean(s):
    s = re.sub(r'\s*doi:\S+', '', s); s = s.replace('1034-1050', '1034–50'); s = s.replace('*Zenodo*.', 'Open preprint release.').replace('*Zenodo*', 'Open preprint release')
    s = re.sub(r'\*([^*]+)\*', r'<i>\1</i>', s); s = re.sub(r'\s+', ' ', s).strip()
    s = s.replace('Taylor, R. (', 'Taylor R (')
    return s if s.endswith('.') else s + '.'
refs = sorted({clean(r) for r in refs}, key=lambda x: re.sub(r'[^A-Za-z]', '', x.replace('Prüfer', 'Prufer').replace('Bergström', 'Bergstrom')).lower())
REFS = ''.join(f'<p>{r}</p>' for r in refs)
# ---- fill main ----
tpl = open(SC + 'manuscript_template.html').read()
tpl = tpl.replace('IBDmix segments in 1000 Genomes populations.', 'published IBDmix calls for 1000 Genomes phase 3 populations (Chen et al. 2020). Population data also came from HGDP (Bergström et al. 2020), the AADR (Mallick et al. 2024), GENCODE (Mudge et al. 2025) and phastCons (Siepel et al. 2005).')
tpl = tpl.replace('are the preprint\'s per-locus statistics.', 'are the preprint\'s per-locus statistics (percentiles from Relate genealogies; Speidel et al. 2019).')
tpl = tpl.replace('Matched tests drew controls from the same recombination × B stratum and used two-sided permutation p-values (10,000 permutations).',
                  'Matched tests drew one control per locus from the same stratum (recombination quartile × B tertile × genic status), 10,000 times, and report two-sided permutation p-values.')
tpl = tpl.replace('(Table S6)', '(Table S5)').replace('(Supplementary Note S1)', '(Supplementary Note S1)').replace('Supplementary Methods S1', 'the Supplementary Methods')
out = tpl.replace('{{CSS}}', CSS).replace('{{TABLE1}}', T1).replace('{{TABLE2}}', T2).replace('{{TABLE3}}', T3).replace('{{REFS}}', REFS).replace('{{FIG}}', ROOT + 'figures/')
missing = sorted(set(re.findall(r'\{\{(\w+)\}\}', out)) - set(N))
assert not missing, missing
out = re.sub(r'\{\{(\w+)\}\}', lambda m: N[m.group(1)], out).replace('p = ≤', 'p ≤')
os.makedirs(ROOT + 'manuscript', exist_ok=True)
open(ROOT + 'manuscript/paper_3_0.html', 'w').write(out)

# ---------------- supplement ----------------
S = ['<!DOCTYPE html><html><head><meta charset="utf-8"><title>Supplementary Information: Recombination maps, linked selection and identifiability limits</title><meta name="author" content="R. Taylor"><style>' + CSS + '</style></head><body>',
     '<h1>Supplementary Information</h1><p class="auth"><b>Shifting recombination maps reopen deep African origins</b><br>R. Taylor · ORCID 0009-0008-3130-7327 · December 2026</p>']
fv2 = J['figure_values']['fig2']
S.append('<h2>Supplementary Note S1. Marking alleles across African populations</h2><p>Of the 4,257 intervals, 3,999 carry at least one diagnostic tag defined before projection. Relative to Yoruba and Mandenka, deep-allele frequency across 3,944 scorable intervals in gnomAD v4 HGDP and 1000 Genomes genomes was '
         f"{fv2['all_scorable']['BantuEast']:.3f} in Bantu-speaking Kenyans, {fv2['all_scorable']['BantuSouth']:.3f} in Bantu-speaking South Africans, {fv2['all_scorable']['CentralRHG']:.3f} in Mbuti and Biaka and {fv2['all_scorable']['San']:.3f} in San. "
         f"In 766 caliper-matched intervals, normalized retention relative to matched controls was {fv2['primary']['BantuEast']:.3f}, {fv2['primary']['BantuSouth']:.3f}, {fv2['primary']['CentralRHG']:.3f} and {fv2['primary']['San']:.3f}, but across all 2,788 paired intervals it was {fv2['all_paired']['BantuEast']:.3f}, {fv2['all_paired']['BantuSouth']:.3f}, {fv2['all_paired']['CentralRHG']:.3f} and {fv2['all_paired']['San']:.3f}, so no regional enrichment is claimed. "
         f"In 94 ancient sub-Saharan African genomes (58 damage-safe transversions in 23 intervals), the ancient-to-modern West African frequency ratio was {fv2['ancient']['all_ancient_sub_saharan_african']:.3f}; 91 of 94 individuals carry at least one deep allele. These are allele frequencies, not intact haplotypes. A prospective checklist of 4,380 diagnostic SNVs in 54 earlier-phase targets is retained for future ancient-DNA testing.</p>")
S.append('<h2>Supplementary Methods</h2>'
         '<p><b>Catalog construction.</b> 30 kb windows at 10 kb steps with ≥80 filtered SNVs; a window was a hit if a carrier group of at least four African haplotypes was separated from the rest by at least 0.25, shared at least 18 private sites, and had carrier–non-carrier d<sub>xy</sub> ≥1.8 differences per kb and a divergence ratio ≥1.8. Hits were stitched by position; intervals overlapping segmental duplications, HLA or catalogued inversions were removed; 519 callable 5 Mb tiles (2.595 Gb) were retained.</p>'
         '<p><b>Recombination maps.</b> Frozen: Pyrho YRI. Fully shifted: fine-scale component moved by 10 Mb within chromosome arms, 2 Mb broad-scale component kept. Blended: equal mixture. All simulated loci were measured on the original Pyrho YRI and deCODE 2019 maps.</p>'
         '<p><b>Ascertainment-aware null.</b> 30 West African, 14 East African and 70 non-African haplotypes plus one Denisovan and three Neanderthal genomes, zero archaic gene flow into Africa, single-stem and split-and-rejoin histories (split 1.3–1.7 Ma, rejoining 250–350 ka, about 80/20), three genome replicates of 519 tiles each; the real scanner, diagnostic-tag rule, four-archaic polarization and candidate rule (≥5 derived Denisovan-only sites and more than twice as many Denisovan-only as Neanderthal-only sites) were applied.</p>'
         '<p><b>Cluster loci.</b> The 141 loci (66 clusters) of the preprint\'s Extended Data Table 1 were parsed from the printed table; all 141 had per-locus statistics, and all were lifted exactly from hg19 to GRCh38 (identical lengths). B values and IBDmix calls are on hg19; all other tracks on GRCh38.</p>'
         '<p><b>Coalescent tests.</b> Parameters are listed in the main Methods. A cell\'s weight is its genomic share in a 5 × 5 grid of recombination quintile × B quintile; quintile edges come from the control windows. The 26th cell in Test D sits at the loci’s median frozen-map rate and B (0.081 cM/Mb, B 0.61) and has weight zero in genome averages; it gives criterion rates at the loci’s own coordinates. Cluster-stratum nesting and gap statistics instead reweight the 25 grid cells by their counts of the 141 loci (true trees: ' + N['D_tt_cov'] + ' of 141 loci in cells with simulated loci; blurred: 141 of 141). The generation time was 29 years. Label ratios exclude grid points with fewer than two mutations on the supporting branch and include a lognormal node-age blur (σ = 0.15). The calibrated genuine fraction is 1 − (zero-flow ratio / observed ratio).</p>')
rows = []
for k, v in cv.items():
    rows.append([H.escape(k), f3(v['reich_median']), f3(v['ctrl_median']), f"{v['reich_frac_gt0']:.3f}", f"{v['ctrl_frac_gt0']:.3f}", f3(v['matched_obs_mean']), f3(v['matched_null_mean']), pfm(v['matched_perm_p_two_sided'])])
S.append(table('<b>Table S1. All Test A covariates (141 loci versus 56,400 controls).</b>', ['Covariate', 'Loci median', 'Ctrl median', 'Loci >0', 'Ctrl >0', 'Loci mean', 'Matched mean', 'Matched p'], rows,
               'ibd_X|G: share of individuals in group G carrying an IBDmix segment matching archaic genome X. cat4257: overlap with the long-read catalog. trackB: overlap with the earlier short-read Denisovan-matching set.', 'small'))
rows = []
for k, v in TB['scenarios'].items():
    sp = v['spec']; desc = f"{sp['model']}, split {sp['T_HA']} ka" + (f", pulse {sp['pulse'][0]} {100*sp['pulse'][2]:.0f}% at {sp['pulse'][1]} ka" if sp.get('pulse') else '') + (f", super-archaic {100*sp['sa']:.0f}%" if sp.get('sa') else '') + (f", back-flow {100*sp['backflow']:.0f}%" if sp.get('backflow') else '')
    ls = v['label_swap']; r4 = ls['raw_4v2']['fwd_over_swap']; rb = ls['blur15_mut']['fwd_over_swap']
    rows.append([k, desc, f"{v['fwd']['genome_loci_per_Gb']:.1f}", '—' if r4 is None else f'{r4:.2f}', '—' if rb is None else f'{rb:.2f}', f"{DM['A625_reich_locus_stratum_over_genome_median'][k]:.2f}"])
S.append(table('<b>Table S2. Test B scenarios (single replicate per cell).</b>', ['Scenario', 'Specification', 'Loci per Gb', 'Ratio, raw', 'Ratio, blur + filter', 'Relaxed-criterion enrichment'], rows,
               f'Observed: {TB["reich_reference"]["loci_per_Gb"]:.0f} loci per Gb, ratio {DM["reich_obs_fwd_over_swap"]:.2f}. "—": no label-swap windows (ratio undefined). Enrichment: rate of all 16 Africans coalescing ≤625 ka in the cluster-locus stratum over the genome-median cell. Zero-flow ratio range used for calibration: {DM["zero_flow_label_swap_ratio_range_4v2"][0]:.3f}–{DM["zero_flow_label_swap_ratio_range_4v2"][1]:.3f} (2-versus-2 up to {DM["zero_flow_label_swap_ratio_range_incl_2v2"][1]:.3f}).', 'small'))
c1 = TC['C1_neutral_subset']; c2 = TC['C2_high_confidence']['p_real_ge_0_8']['profile']
rows = []
for nmx, pr in [('All loci', c1['all_loci']), ('Strict neutral', c1['strict']), ('Relaxed neutral', c1['relaxed']), ('High support, P(real) ≥ 0.8', c2)]:
    rows.append([nmx, pr['n_loci'], pr['n_clusters'], f"{pr['frac_TAfrDen_gt_1000ka']:.3f}", f"{pr['p_real_median']:.3f}", f"{pr['frac_gap_zero']:.3f}", f"{pr['gap_median_ka']:g}", f"{pr['TAfr_pct_median']:g}", pf(pr['ks_TAfr_pct_uniform_p'])])
S.append(table('<b>Table S3. Test C subset profiles.</b>', ['Subset', 'Loci', 'Clusters', 'TAfr+Den >1 Ma', 'Median P(real)', 'Gap zero', 'Median gap (ka)', 'Median TMRCA pct', 'KS p'], rows,
               'Statistics from the preprint\'s per-locus table. KS: African TMRCA percentiles against uniform.'))
m2 = TC['C2_high_confidence']['p_real_ge_0_8']['matched']
S.append(table('<b>Table S3b. High-support subset against matched controls.</b>', ['Feature', 'n', 'Loci mean', 'Matched mean', 'p'], [[k, v['n'], f3(v['obs_mean']), f3(v['matched_null_mean']), pfm(v['perm_p_two_sided'])] for k, v in m2.items()]))
ms = [('loci_per_Gb', 'Loci per Gb', 1, '{:.1f}'), ('fwd_over_swap_blur15_mut', 'Label ratio', 1, '{:.2f}'), ('truetree_reich_strata_nested', 'Nesting, true (%)', 100, '{:.1f}'),
      ('truetree_reich_strata_gap', 'Gap, true (ka)', 1, '{:.0f}'), ('blur15mut_genome_nested', 'Nesting, blur (%)', 100, '{:.1f}'), ('blur15mut_genome_gap', 'Gap, blur (ka)', 1, '{:.0f}'), ('share_lowest_B', 'Share lowest-B quintile', 1, '{:.2f}')]
rows = [[LAB[s]] + [ci(BS[s][m], sc, f) for m, _, sc, f in ms] for s in BS]
S.append(table('<b>Table S4. Test D bootstrap estimates for all scenarios (point [95% interval]).</b>', ['Scenario'] + [x[1] for x in ms], rows,
               f'Observed targets: {rt["loci_per_Gb"]:.1f} loci per Gb, ratio {rt["fwd_over_swap"]:.2f}, nesting {100*rt["frac_nested"]:.1f}%, gap {rt["gap_median_ka"]:.0f} ka, lowest-B share {rt["share_lowest_B_quintile"]:.3f}.', 'small'))
un = J['figure_values']['fig5']['unrefitted']
rows = [[n, f"{un[k+'_pub_shifted']:.2f}", f"{un[k+'_pub_frozen']:.2f}"] for k, n in [('R', '2025 split-and-rejoin translation'), ('E', '2023 structured-stem translation'), ('C', '2020 ghost-pulse translation')]]
S.append(table('<b>Table S5a. Simplified, unrefitted translations (255 held-out tiles; one replicate).</b>', ['Translation', 'Shifted map', 'Frozen map'], rows))
rows = []
for m in ['frozen', 'shifted']:
    for c, n in [('C', 'ghost pulse'), ('E', 'structured stem'), ('R', 'split-and-rejoin')]:
        pc = b1[m]['per_class'][c]
        rows.append([f'{m}: {n}'] + [f"{r['distance']:.2f}" for r in pc['replicates']] + [f"{pc['distance_mean']:.2f}"])
S.append(table('<b>Table S5b. Per-map refits: replicate distances on fully held-out chromosomes.</b>', ['Map: class', 'Rep. 1', 'Rep. 2', 'Rep. 3', 'Mean'], rows))
S.append('</body></html>')
open(ROOT + 'manuscript/supplement.html', 'w').write('\n'.join(S))
def render(src, dst):
    subprocess.run([os.environ.get('CHROME', shutil.which('google-chrome') or shutil.which('chromium') or shutil.which('chromium-browser') or 'google-chrome'), '--headless=new', '--no-sandbox', '--disable-gpu', '--no-pdf-header-footer', '--run-all-compositor-stages-before-draw',
                    f'--print-to-pdf={dst}', 'file://' + src], check=True, capture_output=True, timeout=180)
    info = subprocess.check_output(['pdfinfo', dst], text=True); pages = int(re.search(r'Pages:\s+(\d+)', info).group(1)); return pages
pm = render(ROOT + 'manuscript/paper_3_0.html', ROOT + 'Taylor_2026_African_History_Paper_3_0.pdf')
ps = render(ROOT + 'manuscript/supplement.html', ROOT + 'Taylor_2026_African_History_Paper_3_0_Supplement.pdf')
json.dump(N, open(SC + 'numbers_used.json', 'w'), indent=1, ensure_ascii=False)
print('main pages', pm, 'supplement pages', ps, 'refs', len(refs))
