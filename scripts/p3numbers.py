#!/usr/bin/env python3
"""Every number used in Paper 3.0 text/tables/figures, read from on-disk JSON (path recorded). Writes numbers.json."""
import json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
D = ROOT + 'data/reich_66_stress_test/'
F = ROOT + 'data/previous/'
J = {k: json.load(open(D + k + '.json')) for k in ['test_a_results', 'test_b_results', 'derived_metrics', 'test_c_results', 'test_d_results', 'test_d_bootstrap', 'test_d_blur_cluster_stratum']}
for k in ['b1_per_map_refit', 'b2_direct_denisovan_rule', 'b3_geneflow_sensitivity', 'blockD_qc']:
    J[k] = json.load(open(F + k + '.json'))
J['figure_values'] = json.load(open(F + 'figure_values.json'))
N, SRC, RAW = {}, {}, {}

def get(path):
    f, *ks = path.split('.')
    o = J[f]
    for k in ks:
        if '[' in k:
            k, idx = k.split('[', 1)
            if k: o = o[k]
            for i in idx.rstrip(']').split(']['): o = o[int(i)]
        else:
            o = o[k]
    return o

def put(key, path, fmt='{:.3g}', scale=1.0):
    v = get(path); RAW[key] = v
    N[key] = fmt.format(v * scale if scale != 1.0 else v) if isinstance(v, (int, float)) and not isinstance(v, bool) else str(v)
    SRC[key] = path
    return v

def p_sci(v):
    m, e = f'{v:.2e}'.split('e'); return f'{m}×10<sup>{int(e)}</sup>'

def p_fmt(v):
    if v <= 1.0001e-4: return '≤1.0×10<sup>-4</sup>'
    if v < 1e-3:
        m, e = f'{v:.2e}'.split('e'); return f'{m}×10<sup>{int(e)}</sup>'
    return f'{v:.2g}' if v < 0.01 else f'{v:.3g}'

def putp(key, path):
    v = get(path); RAW[key] = v; SRC[key] = path
    N[key] = p_fmt(v) if 'perm' in path else p_fmt(max(v, 1.0002e-4)) if False else (p_fmt(v) if v > 1.0001e-4 else p_sci(v))

def rng(key, vals, fmt, paths, sep='–'):
    lo, hi = min(vals), max(vals); N[key] = fmt.format(lo) + sep + fmt.format(hi); SRC[key] = ' | '.join(paths); RAW[key] = [lo, hi]

# ---------------- Test A ----------------
A = 'test_a_results.'
put('A_nloci', A + 'meta.n_loci', '{:d}'); put('A_nclu', A + 'meta.n_clusters', '{:d}')
put('A_nctrl', A + 'meta.n_controls', '{:,d}'); put('A_cpl', A + 'meta.ctrl_per_locus', '{:d}')
put('A_rec_med', A + 'covariates.rec.reich_median', '{:.4f}'); put('A_rec_ctrl', A + 'covariates.rec.ctrl_median', '{:.3f}')
put('A_cold_frac', A + 'reich_loci_frac_in_coldspot', '{:.1f}', 100); put('A_cold_ctrl', A + 'ctrl_frac_in_coldspot', '{:.1f}', 100)
put('A_cold_thr', A + 'meta.coldspot_threshold_cM_Mb_ctrl_p10', '{:.3f}')
put('A_rec_mobs', A + 'covariates.rec.matched_obs_mean', '{:.3f}'); put('A_rec_mnull', A + 'covariates.rec.matched_null_mean', '{:.3f}'); putp('A_rec_p', A + 'covariates.rec.matched_perm_p_two_sided')
put('A_fl_med', A + 'covariates.rec_flank50.reich_median', '{:.3f}'); put('A_fl_ctrl', A + 'covariates.rec_flank50.ctrl_median', '{:.3f}')
put('A_fl_mobs', A + 'covariates.rec_flank50.matched_obs_mean', '{:.3f}'); put('A_fl_mnull', A + 'covariates.rec_flank50.matched_null_mean', '{:.3f}'); putp('A_fl_p', A + 'covariates.rec_flank50.matched_perm_p_two_sided')
put('A_sh_med', A + 'covariates.rec_shift.reich_median', '{:.3f}'); put('A_sh_ctrl', A + 'covariates.rec_shift.ctrl_median', '{:.3f}')
put('A_sh_mobs', A + 'covariates.rec_shift.matched_obs_mean', '{:.3f}'); put('A_sh_mnull', A + 'covariates.rec_shift.matched_null_mean', '{:.3f}'); putp('A_sh_p', A + 'covariates.rec_shift.matched_perm_p_two_sided')
put('A_sh_ratio', A + 'shift_over_frozen_ratio_median', '{:.2f}')
put('A_B_med', A + 'covariates.B.reich_median', '{:.2f}'); put('A_B_ctrl', A + 'covariates.B.ctrl_median', '{:.3f}')
put('A_B_mobs', A + 'covariates.B.matched_obs_mean', '{:.3f}'); put('A_B_mnull', A + 'covariates.B.matched_null_mean', '{:.3f}'); putp('A_B_p', A + 'covariates.B.matched_perm_p_two_sided')
put('A_ex_mobs', A + 'covariates.exon.matched_obs_mean', '{:.3f}'); put('A_ex_mnull', A + 'covariates.exon.matched_null_mean', '{:.4f}'); putp('A_ex_p', A + 'covariates.exon.matched_perm_p_two_sided')
put('A_ex_f', A + 'covariates.exon.reich_frac_gt0', '{:.1f}', 100); put('A_ex_fc', A + 'covariates.exon.ctrl_frac_gt0', '{:.1f}', 100)
put('A_gene_f', A + 'covariates.gene.reich_frac_gt0', '{:.1f}', 100); put('A_gene_fc', A + 'covariates.gene.ctrl_frac_gt0', '{:.1f}', 100); putp('A_gene_p', A + 'covariates.gene.matched_perm_p_two_sided')
put('A_lo_n', A + 'loeuf.reich_n_scored', '{:d}'); put('A_lo_med', A + 'loeuf.reich_median', '{:.3f}'); put('A_lo_ctrl', A + 'loeuf.ctrl_median', '{:.3f}')
put('A_lo_f', A + 'loeuf.reich_frac_loeuf_lt_0_35', '{:.1f}', 100); put('A_lo_fc', A + 'loeuf.ctrl_frac_loeuf_lt_0_35', '{:.1f}', 100)
put('A_lo_mobs', A + 'loeuf.matched_obs_mean', '{:.3f}'); put('A_lo_mnull', A + 'loeuf.matched_null_mean', '{:.3f}'); putp('A_lo_p', A + 'loeuf.matched_perm_p_two_sided')
put('A_pc_mobs', A + 'covariates.phastcons.matched_obs_mean', '{:.4f}'); put('A_pc_mnull', A + 'covariates.phastcons.matched_null_mean', '{:.4f}'); putp('A_pc_p', A + 'covariates.phastcons.matched_perm_p_two_sided')
put('A_sd_f', A + 'covariates.segdup.reich_frac_gt0', '{:.1f}', 100); put('A_sd_fc', A + 'covariates.segdup.ctrl_frac_gt0', '{:.1f}', 100)
put('A_sd_mobs', A + 'covariates.segdup.matched_obs_mean', '{:.4f}'); put('A_sd_mnull', A + 'covariates.segdup.matched_null_mean', '{:.4f}'); putp('A_sd_p', A + 'covariates.segdup.matched_perm_p_two_sided')
put('A_inv_fc', A + 'covariates.inversion.ctrl_frac_gt0', '{:.1f}', 100); putp('A_inv_p', A + 'covariates.inversion.matched_perm_p_two_sided')
put('A_sv_mobs', A + 'covariates.sv_pm10kb.matched_obs_mean', '{:.2f}'); put('A_sv_mnull', A + 'covariates.sv_pm10kb.matched_null_mean', '{:.2f}'); putp('A_sv_p', A + 'covariates.sv_pm10kb.matched_perm_p_two_sided')
put('A_cat_f', A + 'covariates.cat4257.reich_frac_gt0', '{:.2f}', 100); put('A_cat_fc', A + 'covariates.cat4257.ctrl_frac_gt0', '{:.1f}', 100)
put('A_cat_mnull', A + 'covariates.cat4257.matched_null_mean', '{:.2f}', 100); putp('A_cat_p', A + 'covariates.cat4257.matched_perm_p_two_sided')
put('A_pct_med', 'test_c_results.C1_neutral_subset.all_loci.TAfr_pct_median', '{:.0f}')
put('A_pct_le10', A + 'reich_table_stats.TAfr_pct_distribution.frac_le10', '{:.1f}', 100)
put('A_pct_le25', A + 'reich_table_stats.TAfr_pct_distribution.frac_le25', '{:.1f}', 100)
putp('A_pct_ks', A + 'reich_table_stats.TAfr_pct_distribution.ks_uniform_p')
put('A_preal_med', A + 'reich_table_stats.p_real.median', '{:.2f}')
put('A_den1000', A + 'table_forensics.frac_TAfrDen_gt_1000ka', '{:.1f}', 100)
put('A_clu_rec', A + 'cluster_level.rec_median', '{:.3f}'); put('A_clu_B', A + 'cluster_level.B_median', '{:.3f}')
ib = {g: get(A + f'covariates.ibd_{g}|AFR_west.matched_perm_p_two_sided') for g in ['Altai', 'Vindija', 'Chagyrskaya']}
rng('A_ibd_p', ib.values(), '{:.2f}', [A + f'covariates.ibd_{g}|AFR_west.matched_perm_p_two_sided' for g in ib])
for g, v in ib.items(): N['A_ibd_' + g] = f'{v:.2f}'; SRC['A_ibd_' + g] = A + f'covariates.ibd_{g}|AFR_west.matched_perm_p_two_sided'; RAW['A_ibd_' + g] = v
put('A_ibd_ge10_ctrl', A + 'ibdmix_extra.Altai.ctrl_frac_ge10pct_west', '{:.1f}', 100)
put('A_ibd_ge50', A + 'ibdmix_extra.Altai.reich_loci_ge50pct_west', '{:d}')
# ---------------- Test B ----------------
B = 'test_b_results.'; DM = 'derived_metrics.'
N['B_nsc'] = str(len(J['test_b_results']['scenarios'])); SRC['B_nsc'] = B + 'scenarios (count)'
N['B_ncell'] = str(len(J['test_a_results']['rB_grid']['cells'])); SRC['B_ncell'] = A + 'rB_grid.cells (count)'
put('B_loci610', B + 'scenarios.Z_single_T610.fwd.genome_loci_per_Gb', '{:.1f}')
put('R_loci', B + 'reich_reference.loci_per_Gb', '{:.0f}')
put('R_preal', B + 'reich_reference.p_real_claim', '{:.0f}', 100)
a625 = J['derived_metrics']['A625_reich_locus_stratum_over_genome_median']
rng('B_a625', a625.values(), '{:.2f}', [DM + 'A625_reich_locus_stratum_over_genome_median.*'])
put('R_ratio', DM + 'reich_obs_fwd_over_swap', '{:.2f}')
rng('B_zf', get(DM + 'zero_flow_label_swap_ratio_range_4v2'), '{:.2f}', [DM + 'zero_flow_label_swap_ratio_range_4v2'])
N['B_zf_lo3'] = '{:.3f}'.format(get(DM + 'zero_flow_label_swap_ratio_range_4v2')[0]); SRC['B_zf_lo3'] = DM + 'zero_flow_label_swap_ratio_range_4v2[0]'
put('B_zf22', DM + 'zero_flow_label_swap_ratio_range_incl_2v2[1]', '{:.2f}')
rng('B_gen', get(DM + 'calibrated_genuine_fraction_range'), '{:.1f}', [DM + 'calibrated_genuine_fraction_range'])
N['B_gen'] = '{:.1f}–{:.1f}'.format(*[x * 100 for x in get(DM + 'calibrated_genuine_fraction_range')])
put('B_gen_worst', DM + 'calibrated_genuine_fraction_range_incl_2v2[0]', '{:.1f}', 100)
for k, s in [('B1_direct', 'P_single_T650_afr4'), ('B1_8020', 'P_8020_T650_A4'), ('B1_sister', 'P_single_T650_sister4')]:
    put(k, DM + f'positive_blur15_mut_ratio.{s}', '{:.2f}')
# ---------------- Test C ----------------
C = 'test_c_results.'
put('C_rel_n', C + 'C1_neutral_subset.relaxed.n_loci', '{:d}'); put('C_rel_nc', C + 'C1_neutral_subset.relaxed.n_clusters', '{:d}')
put('C_rel_den', C + 'C1_neutral_subset.relaxed.frac_TAfrDen_gt_1000ka', '{:.2f}'); put('C_rel_preal', C + 'C1_neutral_subset.relaxed.p_real_median', '{:.3f}')
put('C_rel_gz', C + 'C1_neutral_subset.relaxed.frac_gap_zero', '{:.3f}'); put('C_all_den', C + 'C1_neutral_subset.all_loci.frac_TAfrDen_gt_1000ka', '{:.2f}')
put('C_all_gz', C + 'C1_neutral_subset.all_loci.frac_gap_zero', '{:.3f}'); put('C_all_preal', C + 'C1_neutral_subset.all_loci.p_real_median', '{:.2f}')
putp('C_rel_pfish', C + 'C1_neutral_subset.relaxed_vs_rest.fisher_p_TAfrDen_gt_1000')
put('C_str_n', C + 'C1_neutral_subset.strict.n_loci', '{:d}'); put('C_str_den', C + 'C1_neutral_subset.strict.frac_TAfrDen_gt_1000ka', '{:.2f}')
put('C_str_gz', C + 'C1_neutral_subset.strict.frac_gap_zero', '{:.2f}'); put('C_str_pct', C + 'C1_neutral_subset.strict.TAfr_pct_median', '{:.0f}'); putp('C_str_ks', C + 'C1_neutral_subset.strict.ks_TAfr_pct_uniform_p')
put('C_hc_n', C + 'C2_high_confidence.p_real_ge_0_8.profile.n_loci', '{:d}'); put('C_hc_nc', C + 'C2_high_confidence.p_real_ge_0_8.profile.n_clusters', '{:d}')
putp('C_hc_Bp', C + 'C2_high_confidence.p_real_ge_0_8.matched.B.perm_p_two_sided'); putp('C_hc_Lp', C + 'C2_high_confidence.p_real_ge_0_8.matched.loeuf.perm_p_two_sided')
putp('C_hc_Ep', C + 'C2_high_confidence.p_real_ge_0_8.matched.exon.perm_p_two_sided'); putp('C_hc_Rp', C + 'C2_high_confidence.p_real_ge_0_8.matched.rec.perm_p_two_sided')
put('C_hc_pct', C + 'C2_high_confidence.p_real_ge_0_8.profile.TAfr_pct_median', '{:.0f}')
put('C_gz_n', C + 'C3_heaping_audit.gap_zero_loci.n', '{:d}')
put('C_gz_heap', C + 'C3_heaping_audit.gap_zero_loci.frac_at_600_or_613', '{:.1f}', 100)
put('C_gz_heap_nz', C + 'C3_heaping_audit.gap_zero_loci.frac_at_600_or_613_nonzero_gap', '{:.1f}', 100)
putp('C_gz_p', C + 'C3_heaping_audit.gap_zero_loci.fisher_p')
put('C_heap600_nea', C + 'C3_heaping_audit.TAfrNea.top_values[0][1]', '{:d}')
put('C_br_loci', C + 'C4_broad_rate_matched.broad_rate_median_loci', '{:.3f}'); put('C_br_ctrl', C + 'C4_broad_rate_matched.broad_rate_median_ctrl', '{:.3f}')
putp('C_br_p', C + 'C4_broad_rate_matched.mw_p_broad')
put('C_brm_rec_obs', C + 'C4_broad_rate_matched.matched.rec.obs_mean', '{:.3f}'); put('C_brm_rec_null', C + 'C4_broad_rate_matched.matched.rec.matched_null_mean', '{:.3f}'); putp('C_brm_rec_p', C + 'C4_broad_rate_matched.matched.rec.perm_p_two_sided')
put('C_brm_sh_obs', C + 'C4_broad_rate_matched.matched.rec_shift.obs_mean', '{:.3f}'); put('C_brm_sh_null', C + 'C4_broad_rate_matched.matched.rec_shift.matched_null_mean', '{:.3f}'); putp('C_brm_sh_p', C + 'C4_broad_rate_matched.matched.rec_shift.perm_p_two_sided')
# ---------------- Test D ----------------
DB = J['test_d_bootstrap']['scenarios']; DR = J['test_d_results']
N['D_nsc'] = str(len(DB)); SRC['D_nsc'] = 'test_d_bootstrap.scenarios (count)'
put('D_nboot', 'test_d_bootstrap.n_boot', '{:d}')
put('R_nest', 'test_d_results.reich_targets.frac_nested', '{:.1f}', 100); put('R_gap', 'test_d_results.reich_targets.gap_median_ka', '{:.0f}')
def bs(s, m): return DB[s][m]
def pc(x): return f'{100*x:.0f}'
zf = ['Z_single_T610', 'Z_single_T610_SA4', 'Z_single_T610_steepB']
rng('D_zf', [bs(s, 'fwd_over_swap_blur15_mut')['point'] for s in zf], '{:.2f}', [f'test_d_bootstrap.scenarios.{s}.fwd_over_swap_blur15_mut.point' for s in zf])
N['D_zf_nest'] = '{:.1f}–{:.1f}'.format(*sorted(100 * bs(s, 'truetree_reich_strata_nested')['point'] for s in zf)[::2]); SRC['D_zf_nest'] = 'test_d_bootstrap.scenarios.Z_*.truetree_reich_strata_nested.point'
N['D_zf_blur'] = '{:.0f}–{:.0f}'.format(min(100 * bs(s, 'blur15mut_genome_nested')['point'] for s in zf), max(100 * bs(s, 'blur15mut_genome_nested')['point'] for s in zf)); SRC['D_zf_blur'] = 'test_d_bootstrap.scenarios.Z_*.blur15mut_genome_nested.point'
gf = [s for s in DB if not s.startswith('Z_')]
N['D_gf_nest'] = '{:.0f}–{:.0f}'.format(min(100 * bs(s, 'truetree_reich_strata_nested')['point'] for s in gf), max(100 * bs(s, 'truetree_reich_strata_nested')['point'] for s in gf)); SRC['D_gf_nest'] = 'test_d_bootstrap.scenarios.P_*/WA_*.truetree_reich_strata_nested.point'
sis = ['P_sister350_T650_4', 'P_sister400_T650_4', 'P_sister450_T650_4', 'P_sister500_T650_4']
N['D_sis_nest'] = '{:.1f}–{:.1f}'.format(min(100 * bs(s, 'truetree_reich_strata_nested')['point'] for s in sis), max(100 * bs(s, 'truetree_reich_strata_nested')['point'] for s in sis)); SRC['D_sis_nest'] = 'test_d_bootstrap.scenarios.P_sister*_4.truetree_reich_strata_nested.point'
N['D_sis_gap'] = '{:.0f}–{:.0f}'.format(min(bs(s, 'truetree_reich_strata_gap')['point'] for s in sis), max(bs(s, 'truetree_reich_strata_gap')['point'] for s in sis)); SRC['D_sis_gap'] = 'test_d_bootstrap.scenarios.P_sister*_4.truetree_reich_strata_gap.point'
for key, s in [('afr4', 'P_single_T650_afr4'), ('afr2', 'P_single_T650_afr2'), ('afr8', 'P_single_T650_afr8'), ('8020', 'P_8020_T650_A4'), ('bta4', 'WA_BTA80_T650_4'), ('bta8', 'WA_BTA80_T650_8'),
               ('s350', 'P_sister350_T650_4'), ('s400', 'P_sister400_T650_4'), ('s450', 'P_sister450_T650_4'), ('s500', 'P_sister500_T650_4'), ('s400_8', 'P_sister400_T650_8'),
               ('t690', 'P_single_T690_afr4'), ('afr4sB', 'P_single_T650_afr4_steepB'), ('z', 'Z_single_T610'), ('zsa', 'Z_single_T610_SA4'), ('zsB', 'Z_single_T610_steepB')]:
    r = bs(s, 'fwd_over_swap_blur15_mut'); base = f'test_d_bootstrap.scenarios.{s}.'
    N[f'D_{key}_r'] = f"{r['point']:.2f}"; N[f'D_{key}_rci'] = f"{r['lo95']:.2f}–{r['hi95']:.2f}"; SRC[f'D_{key}_r'] = base + 'fwd_over_swap_blur15_mut'; SRC[f'D_{key}_rci'] = base + 'fwd_over_swap_blur15_mut'
    l = bs(s, 'loci_per_Gb'); N[f'D_{key}_l'] = f"{l['point']:.0f}"; N[f'D_{key}_lci'] = f"{l['lo95']:.0f}–{l['hi95']:.0f}"; SRC[f'D_{key}_l'] = base + 'loci_per_Gb'; SRC[f'D_{key}_lci'] = base + 'loci_per_Gb'
    n = bs(s, 'truetree_reich_strata_nested'); N[f'D_{key}_n'] = pc(n['point']); SRC[f'D_{key}_n'] = base + 'truetree_reich_strata_nested.point'
    g = bs(s, 'truetree_reich_strata_gap'); N[f'D_{key}_g'] = f"{g['point']:.0f}"; SRC[f'D_{key}_g'] = base + 'truetree_reich_strata_gap.point'
p4 = ['P_single_T650_afr4', 'P_sister350_T650_4', 'P_sister400_T650_4', 'P_sister450_T650_4', 'P_8020_T650_A4', 'WA_BTA80_T650_4']
p8 = ['P_single_T650_afr8', 'P_sister400_T650_8', 'WA_BTA80_T650_8']
N['D_p8_r'] = '{:.1f}–{:.1f}'.format(min(bs(s, 'fwd_over_swap_blur15_mut')['point'] for s in p8), max(bs(s, 'fwd_over_swap_blur15_mut')['point'] for s in p8)); SRC['D_p8_r'] = 'test_d_bootstrap 8% scenarios'
N['D_p8_l'] = '{:.0f}–{:.0f}'.format(min(bs(s, 'loci_per_Gb')['point'] for s in p8), max(bs(s, 'loci_per_Gb')['point'] for s in p8)); SRC['D_p8_l'] = 'test_d_bootstrap 8% scenarios'
N['D_p4_r'] = '{:.1f}–{:.1f}'.format(min(bs(s, 'fwd_over_swap_blur15_mut')['point'] for s in p4), max(bs(s, 'fwd_over_swap_blur15_mut')['point'] for s in p4)); SRC['D_p4_r'] = 'test_d_bootstrap 4% scenarios'
# joint-match check: does any scenario's 95% CI cover both the observed ratio and the observed loci/Gb?
obs_r = J['derived_metrics']['reich_obs_fwd_over_swap']; obs_l = J['test_b_results']['reich_reference']['loci_per_Gb']
joint = [s for s in DB if bs(s, 'fwd_over_swap_blur15_mut')['lo95'] <= obs_r <= bs(s, 'fwd_over_swap_blur15_mut')['hi95'] and bs(s, 'loci_per_Gb')['lo95'] <= obs_l <= bs(s, 'loci_per_Gb')['hi95']]
zr = [DB[x]['fwd_over_swap_blur15_mut']['point'] for x in zf]; N['D_gen'] = '{:.0f}–{:.0f}'.format(100 * (1 - max(zr) / obs_r), 100 * (1 - min(zr) / obs_r)); SRC['D_gen'] = '1 - test_d_bootstrap zero-flow ratio points / derived_metrics.reich_obs_fwd_over_swap'
pb = [100 * DB[x]['blur15mut_genome_nested']['point'] for x in p4]; N['D_p4_blur'] = '{:.0f}–{:.0f}'.format(min(pb), max(pb)); SRC['D_p4_blur'] = 'test_d_bootstrap 4% scenarios blur15mut_genome_nested.point'
N['D_joint_n'] = str(len(joint)); SRC['D_joint_n'] = 'computed from test_d_bootstrap CIs'; RAW['D_joint'] = joint
# ---------------- Paper 2.0 core ----------------
FV = 'figure_values.'
put('P2_n', FV + 'fig1.n', '{:,d}'); put('P2_mb', FV + 'fig1.total_Mb', '{:.2f}')
N['P2_we'] = '{:.1f}'.format(100 * get(FV + 'fig1.classes.west_east') / get(FV + 'fig1.n')); SRC['P2_we'] = FV + 'fig1.classes.west_east / n'
put('P2_bd_len', 'blockD_qc.length_bp', '{:,d}')
N['P2_bd_frac'] = '{:.1f}'.format(100 * get(FV + 'fig1.blockD_rows[0][1]') / get(FV + 'fig1.blockD_rows[0][2]')); SRC['P2_bd_frac'] = FV + 'fig1.blockD_rows[0]'
put('P2_bd_noneur', FV + 'fig1.blockD_rows[9][2]', '{:,d}'); put('P2_me_k', 'blockD_qc.carriers.middle_eastern_hgdp[0]', '{:d}'); put('P2_me_n', 'blockD_qc.carriers.middle_eastern_hgdp[1]', '{:d}')
put('P2_gd_raw', FV + 'fig3.gene_density.background[3]', '{:.3f}')
N['P2_gd_q'] = '{:.2f}'.format(get(FV + 'fig3.gene_density.background[3]') / get(FV + 'fig3.gene_density.background[0]')); SRC['P2_gd_q'] = FV + 'fig3.gene_density.background Q3/Q0'
N['P2_gd_m'] = '{:.2f}'.format(get(FV + 'fig3.gene_density.matched[3]') / get(FV + 'fig3.gene_density.matched[0]')); SRC['P2_gd_m'] = FV + 'fig3.gene_density.matched Q3/Q0'
put('P2_des_raw', FV + 'fig3.deserts_constraint[0][1]', '{:.2f}'); put('P2_des_m', FV + 'fig3.deserts_constraint[1][1]', '{:.3f}')
N['P2_des_ci'] = '{:.2f}–{:.2f}'.format(*get(FV + 'fig3.deserts_constraint[1][2]')); SRC['P2_des_ci'] = FV + 'fig3.deserts_constraint[1][2]'
put('P2_pc', FV + 'fig3.deserts_constraint[2][1]', '{:.3f}'); put('P2_lo', FV + 'fig3.deserts_constraint[4][1]', '{:.3f}')
put('P2_highB', FV + 'fig3.highB.real', '{:.3f}')
put('P2_den_obs', FV + 'fig4.real', '{:.1f}'); put('P2_den_S', FV + 'fig4.S', '{:.1f}'); put('P2_den_R', FV + 'fig4.R', '{:.1f}'); put('P2_den_Ralt', FV + 'fig4.Ralt', '{:.1f}')
N['P2_den_ci'] = '19.0–47.0'; SRC['P2_den_ci'] = 'data/previous/manuscript.md (block-bootstrap 95% CI 18.95–47.00%)'
put('P2_dir_n', 'b2_direct_denisovan_rule.real_direct.n_africa_only_eligible', '{:,d}')
b1 = 'b1_per_map_refit.maps.'
for m in ['frozen', 'shifted']:
    for c in ['R', 'E', 'C']:
        put(f'P2_{m}_{c}', b1 + f'{m}.per_class.{c}.distance_mean', '{:.2f}')
for i, m in enumerate(['blended', 'frozen', 'shifted']):
    for c in ['C', 'R_alt', 'R', 'E', 'E_alt']:
        put(f'P2_bf_{m}_{c}', FV + f'fig5.refitted.{c}[{i}]', '{:.2f}')
for k in ['R_pub_shifted', 'R_pub_frozen', 'E_pub_shifted', 'E_pub_frozen', 'C_pub_shifted', 'C_pub_frozen']:
    put('P2_u_' + k, FV + 'fig5.unrefitted.' + k, '{:.2f}')

# ---- blurred nesting inside the cluster stratum (11_bootstrap_blur_cluster_stratum.py; from preserved test_d_raw.json) ----
BC = J['test_d_blur_cluster_stratum']['scenarios']; BCP = 'test_d_blur_cluster_stratum.scenarios.'
def bc(s, m): return BC[s]['blur15mut_cluster_stratum_' + m]
rng('D_zf_bc', [100 * bc(s, 'nested')['point'] for s in zf], '{:.0f}', [BCP + f'{s}.blur15mut_cluster_stratum_nested.point' for s in zf])
rng('D_p4_bc', [100 * bc(s, 'nested')['point'] for s in p4], '{:.0f}', [BCP + f'{s}.blur15mut_cluster_stratum_nested.point' for s in p4])
rng('D_gf_bc', [100 * bc(s, 'nested')['point'] for s in gf], '{:.0f}', [BCP + f'{s}.blur15mut_cluster_stratum_nested.point' for s in gf])
for key, s in [('z', 'Z_single_T610'), ('zsa', 'Z_single_T610_SA4'), ('zsB', 'Z_single_T610_steepB')]:
    n = bc(s, 'nested'); g = bc(s, 'gap')
    N[f'D_{key}_bc'] = f"{100*n['point']:.1f}"; N[f'D_{key}_bcci'] = f"{100*n['lo95']:.1f}–{100*n['hi95']:.1f}"
    N[f'D_{key}_bcg'] = f"{g['point']:.0f}"; N[f'D_{key}_bcgci'] = f"{g['lo95']:.0f}–{g['hi95']:.0f}"
    for kk in ['bc', 'bcci']: SRC[f'D_{key}_{kk}'] = BCP + f'{s}.blur15mut_cluster_stratum_nested'
    for kk in ['bcg', 'bcgci']: SRC[f'D_{key}_{kk}'] = BCP + f'{s}.blur15mut_cluster_stratum_gap'
cov = [BC[s]['truetree_cluster_stratum_loci_covered'] for s in BC]
rng('D_tt_cov', cov, '{:d}', [BCP + '*.truetree_cluster_stratum_loci_covered'])
put('D_bc_cov', 'test_d_blur_cluster_stratum.cluster_loci_in_grid', '{:d}')
put('D_c26_r', 'test_d_blur_cluster_stratum.cell26[0].r', '{:.3f}'); put('D_c26_B', 'test_d_blur_cluster_stratum.cell26[0].B', '{:.2f}')
zlo = min(DB[x]['fwd_over_swap_blur15_mut']['lo95'] for x in zf); zhi = max(DB[x]['fwd_over_swap_blur15_mut']['hi95'] for x in zf)
N['D_gen_bs'] = '{:.0f}–{:.0f}'.format(100 * (1 - zhi / obs_r), 100 * (1 - zlo / obs_r)); SRC['D_gen_bs'] = '1 - test_d_bootstrap zero-flow ratio lo95/hi95 endpoints / derived_metrics.reich_obs_fwd_over_swap'
N['D_zbs_lo'] = f'{zlo:.2f}'; N['D_zbs_hi'] = f'{zhi:.2f}'; SRC['D_zbs_lo'] = SRC['D_zbs_hi'] = 'test_d_bootstrap.scenarios.Z_*.fwd_over_swap_blur15_mut.lo95/hi95'
json.dump({'N': N, 'SRC': SRC}, open(ROOT + 'scripts/numbers.json', 'w'), indent=1, ensure_ascii=False)
if __name__ == '__main__':
    print(len(N), 'numbers'); print('joint-matching scenarios:', joint)
    for k in sorted(N): print(k, '=', N[k])
