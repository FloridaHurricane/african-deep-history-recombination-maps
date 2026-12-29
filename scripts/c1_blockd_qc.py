#!/usr/bin/env python3
"""Stage C1: chr10 Block D numeric QC metrics, extracted from verified on-disk files (no new data).
- Local recombination: Pyrho YRI and deCODE 2019 rates over the GRCh38 Block D interval, computed with the verified map loaders
  (joint_trap_b_stratified_check.py loader section, exec'd verbatim), plus the chr10 percentile among 34,260 bp windows (10 kb steps).
- Tajima's D (1000 Genomes Phase 3, hg19 chr10:66.30-66.60 Mb, Block D exact interval and 10 kb flank windows): earlier release result file.
- Read depth / mapping in NYGC 30x CRAM slices (8 homozygous-D vs 9 non-carrier YRI/LWK): earlier release result file.
- HGDP carrier depth-ratio bins and site QC: HGDP carrier site QC file.
- Local human-chimpanzee divergence (EPO): earlier release result file.
- Carrier breakdown: figure_values.json (verified manuscript Fig. 1C values).
Author: R. Taylor."""
import json, sys, os, pathlib
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent
INPUTS = pathlib.Path(os.environ.get('AFRICAN_HISTORY_INPUTS', ROOT / 'inputs'))
G = str(INPUTS) + '/'
REL = G + 'earlier_release/'
ZD = G + 'simulation_library/zero_download_diagnostics/'
src = open(ZD + 'joint_trap_b_stratified_check.py').read()
ns = {'__file__': ZD + 'joint_trap_b_stratified_check.py', '__name__': 'jt_loader'}
exec(compile(src[:src.index('# ---------------- >=80-SNV proxy')], 'jt_loader', 'exec'), ns)
S, E = 64664651, 64698911
out = {'blockD_grch38': [S, E], 'blockD_hg19': [66424408, 66458668], 'length_bp': E - S}
py = float(ns['rate_py_chr']('chr10', np.array([S]), np.array([E]))[0]); dc = float(ns['rate_dc_chr']('chr10', np.array([S]), np.array([E]))[0])
ps, _ = ns['PYC']['chr10']
starts = np.arange(int(ps[0]), int(ps[-1]) - (E - S), 10000)
pyw = ns['rate_py_chr']('chr10', starts, starts + (E - S)); dcw = ns['rate_dc_chr']('chr10', starts, starts + (E - S))
pyw = pyw[np.isfinite(pyw)]; dcw = dcw[np.isfinite(dcw)]
out['recombination'] = {'pyrho_yri_cM_per_Mb': round(py, 4), 'pyrho_chr10_window_percentile': round(100 * float((pyw < py).mean()), 1),
    'pyrho_chr10_median_window_cM_per_Mb': round(float(np.median(pyw)), 4),
    'decode2019_cM_per_Mb': round(dc, 4), 'decode2019_chr10_window_percentile': round(100 * float((dcw < dc).mean()), 1),
    'decode2019_chr10_median_window_cM_per_Mb': round(float(np.median(dcw)), 4), 'n_chr10_windows_pyrho': int(len(pyw)), 'n_chr10_windows_decode': int(len(dcw)),
    'hapmap2_cM_per_Mb_earlier_release': 0.332, 'hapmap2_source': 'earlier release manuscript text (manuscript/paper.md, Section 3.2)'}
T = json.load(open(REL + 'stages/catalog/followup/results/checkC_blockD_selection.json'))
bx = T['blockD_exact']
out['tajimas_d'] = {'source': 'checkC_blockD_selection.json', 'data': T['note'],
    'blockD_exact': {k: bx[k] for k in ['AFR_all', 'AFR_all_S', 'AFR_noncarriers', 'nonAFR_EUR_EAS_SAS', 'AFR_YRI', 'AFR_ESN', 'AFR_GWD', 'AFR_MSL', 'AFR_LWK']},
    'AFR_all_flank_mean': T['summary']['AFR_all']['flank_windows_mean'], 'AFR_all_flank_range': T['summary']['AFR_all']['flank_range'],
    'n_flank_windows': T['summary']['AFR_all']['n_flank'], 'n_flank_windows_below_block': T['summary']['AFR_all']['n_flank_windows_below_block_mean']}
D = json.load(open(REL + 'stages/followup/stageX/results/stageX_30x_depth.json'))
ra = D['depth']['ratio_all']; fd = D['depth']['mean_flank_depth_by_sample']
hom = [v for k, v in fd.items() if D['samples'][k] == 'homD']; non = [v for k, v in fd.items() if D['samples'][k] == 'noD']
out['read_depth_30x'] = {'source': 'stageX_30x_depth.json', 'n_homD': D['n']['homD'], 'n_noD': D['n']['noD'],
    'tract_over_flank_depth_homD_mean': round(ra['homD_mean'], 3), 'homD_sd': round(ra['homD_sd'], 3),
    'tract_over_flank_depth_noD_mean': round(ra['noD_mean'], 3), 'noD_sd': round(ra['noD_sd'], 3), 'mann_whitney_p': round(ra['MW_p'], 2),
    'mean_flank_depth_homD_x': round(float(np.mean(hom)), 1), 'mean_flank_depth_noD_x': round(float(np.mean(non)), 1),
    'mean_mapq_tract_homD': round(D['alignment']['mean_mapq']['tract']['homD_mean'], 2), 'mean_mapq_tract_noD': round(D['alignment']['mean_mapq']['tract']['noD_mean'], 2), 'mean_mapq_p': round(D['alignment']['mean_mapq']['tract']['MW_p'], 2)}
A = json.load(open(G + 'blockd_qc/hgdp_carrier_site_qc.json'))['34kb_afr10_ge50_chr10_66426000']
out['hgdp_carrier_site_qc'] = {'source': 'hgdp_carrier_site_qc.json', 'n_carriers_audited': 2, 'mean_GQ_carriers': round(A['mean_GQ_carriers'], 1),
    'pass_frac_sites': round(A['pass_frac_sites'], 3), 'missing_frac_carriers': round(A['missing_frac_carriers'], 3),
    'missing_frac_noncarriers': round(A['missing_frac_noncarriers'], 3), 'dp_ratio_bin_range': [round(A['min_DP_ratio_bin'], 3), round(A['max_DP_ratio_bin'], 3)],
    'segdup_frac': A['segdup_frac'], 'simple_repeat_frac': round(A['simpleRepeat_frac'], 4)}
M = json.load(open(REL + 'stages/catalog/followup2/results/mut_local_divergence.json'))
out['human_chimp_divergence'] = {'source': 'mut_local_divergence.json', 'blockD_d_HC': M['blockD']['d_HC'], 'blockD_aligned_bp': M['blockD']['n_HC'],
    'flanks_100kb_d_HC': M['flanks_100kb']['d_HC'], 'flanks_1Mb_d_HC': M['flanks_1Mb_all']['d_HC']}
fv = json.load(open(ROOT / 'figures/figure_values.json'))
out['carriers'] = {'rows': fv['fig1']['blockD_rows'], 'middle_eastern_hgdp': [11, 312]}
(ROOT / 'results').mkdir(exist_ok=True)
json.dump(out, open(ROOT / 'results/blockD_qc.json', 'w'), indent=1)
print(json.dumps({k: out[k] for k in ['recombination', 'tajimas_d', 'read_depth_30x', 'hgdp_carrier_site_qc', 'human_chimp_divergence']}, indent=1)[:4000])
