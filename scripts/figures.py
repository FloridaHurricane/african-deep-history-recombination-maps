#!/usr/bin/env python3
"""Paper 3.0 figures (300 dpi). Every plotted value is read from on-disk JSON; the only SOURCE-TEXT value is the
95% CI of the observed Denisovan-branch share (18.95-47.00%), transcribed from the audited Paper 2.0 manuscript."""
import json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.patches
D = ROOT + 'data/reich_66_stress_test/'
F = ROOT + 'data/previous/'
OUT = ROOT + 'figures/'; os.makedirs(OUT, exist_ok=True)
L = lambda p: json.load(open(p))
TA, TB, DM, TC, TD, BS = [L(D + f + '.json') for f in ['test_a_results', 'test_b_results', 'derived_metrics', 'test_c_results', 'test_d_results', 'test_d_bootstrap']]
BC = L(D + 'test_d_blur_cluster_stratum.json')['scenarios']
B1 = L(F + 'b1_per_map_refit.json'); FV = L(F + 'figure_values.json')
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.titlesize': 9, 'axes.labelsize': 8, 'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5, 'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 300, 'figure.dpi': 100})
BLUE, ORANGE, GREEN, RED, PURPLE, GREY = '#1b6ca8', '#f28e2b', '#59a14f', '#c0392b', '#7b5ea7', '#7f7f7f'
VALUES = {}
def panel(ax, s): ax.text(-0.12, 1.05, s, transform=ax.transAxes, fontsize=11, fontweight='bold', va='bottom')

# ---------------- Figure 1: Paper 2.0 tract core ----------------
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={'width_ratios': [1.5, 1]})
ax = axs[0]; dc = FV['fig3']['deserts_constraint']; gd = FV['fig3']['gene_density']
rows = [('Gene-density gradient (Q3/Q0), unmatched', gd['background'][3] / gd['background'][0], None, ORANGE),
        ('Gene-density gradient (Q3/Q0), matched', gd['matched'][3] / gd['matched'][0], None, BLUE),
        ('Archaic-desert overlap, raw', dc[0][1], None, ORANGE), ('Archaic-desert overlap, matched', dc[1][1], dc[1][2], BLUE),
        ('phastCons elements, matched', dc[2][1], dc[2][2], BLUE), ('LOEUF<0.35 coding seq., matched', dc[4][1], dc[4][2], BLUE),
        ('Candidate cis-regulatory, matched', dc[5][1], dc[5][2], BLUE)]
for i, (lab, v, ci, c) in enumerate(rows):
    y = len(rows) - 1 - i
    if ci: ax.plot(ci, [y, y], color=c, lw=1.6)
    ax.plot(v, y, 'o', color=c, ms=5); ax.text(1.62, y, f'{v:.2f}' if not ci else f'{v:.2f} [{ci[0]:.2f}–{ci[1]:.2f}]', va='center', fontsize=6.6)
ax.axvline(1, color=GREY, ls='--', lw=0.8); ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=6.8)
ax.set_xlim(0.3, 1.6); ax.set_xlabel('Ratio to background or matched controls'); ax.set_title('Matched controls remove filter-driven patterns', loc='left')
panel(ax, 'A'); VALUES['fig1A'] = rows
ax = axs[1]; f4 = FV['fig4']
labs = ['Observed\n(20 int.)', 'Single\nstem', 'Split-\nrejoin\n(prior)', 'Near-\n80/20\n(refit)']
vals = [f4['real'], f4['S'], f4['R'], f4['Ralt']]; cols = [RED, GREY, GREY, GREY]
ax.bar(range(4), vals, color=cols, width=0.62, alpha=0.85)
ax.errorbar(0, f4['real'], yerr=[[f4['real'] - 18.95], [47.00 - f4['real']]], color='k', capsize=3, lw=1)  # SOURCE-TEXT CI
ax.plot([3] * 3, f4['Ralt_reps'], 'o', color='k', ms=3)
for i, v in enumerate(vals): ax.text(i - (0.12 if i == 3 else 0), v + 1.2 if i else 48.5, f'{v:.1f}%', ha='right' if i == 3 else 'center', fontsize=7)
ax.set_xticks(range(4)); ax.set_xticklabels(labs, fontsize=6.6); ax.set_ylabel('Denisovan-branch share of diagnostic\ntransversions (%)'); ax.set_ylim(0, 55)
ax.set_title('Ascertainment null', loc='left'); panel(ax, 'B'); VALUES['fig1B'] = vals
fig.tight_layout(); fig.savefig(OUT + 'fig1.png'); plt.close(fig)

# ---------------- Figure 2: recombination-map flip ----------------
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0))
ax = axs[0]; rf = FV['fig5']['refitted']; maps = ['Blended\n(fitting map)', 'Frozen\n(modern map)', 'Fully shifted']
names = {'C': ('2020-style ghost pulse', ORANGE), 'R_alt': ('Near-80/20 split-and-rejoin', BLUE), 'R': ('Split-and-rejoin', '#6fa8dc'),
         'E': ('Structured stem', GREEN), 'E_alt': ('Alt. structured stem', '#9fd38f')}
for k, (lab, c) in names.items():
    ax.plot(range(3), rf[k], '-o', color=c, lw=1.8 if k in ('C', 'R_alt') else 1.0, ms=4 if k in ('C', 'R_alt') else 3, label=lab)
for k in ('C', 'R_alt'):
    for i, v in enumerate(rf[k]): ax.text(i + (0.08 if i else -0.05), v + ((-0.9 if i == 1 else 0.35) if k == 'C' else (0.45 if i == 1 else -0.9)), f'{v:.2f}', fontsize=6.4, color=names[k][1], ha='left' if i else 'right' if False else 'left')
ax.set_xticks(range(3)); ax.set_xticklabels(maps); ax.set_ylabel('Held-out distance (lower = closer)'); ax.set_xlim(-0.3, 2.5)
ax.legend(frameon=False, fontsize=6.2, loc='upper left'); ax.set_title('Fits made on a blended map', loc='left'); panel(ax, 'A'); VALUES['fig2A'] = rf
ax = axs[1]; cls = [('C', '2020 ghost pulse', ORANGE), ('E', '2023 structured stem', GREEN), ('R', '2025 split-and-rejoin', BLUE)]
for j, m in enumerate(['frozen', 'shifted']):
    for i, (c, lab, col) in enumerate(cls):
        pc = B1['maps'][m]['per_class'][c]; x = j * 4 + i
        ax.bar(x, pc['distance_mean'], color=col, alpha=0.8, width=0.8, label=lab if j == 0 else None)
        reps = [r['distance'] for r in pc['replicates']]; ax.plot([x] * len(reps), reps, 'o', color='k', ms=2.6)
        ax.text(x, max(reps) + 0.5, f"{pc['distance_mean']:.2f}", ha='center', fontsize=6.6)
        VALUES.setdefault('fig2B', {})[f'{m}_{c}'] = [pc['distance_mean'], reps]
ax.set_xticks([1, 5]); ax.set_xticklabels(['Refit + score on frozen map', 'Refit + score on shifted map'])
ax.set_ylabel('Distance, fully held-out chromosomes'); ax.set_ylim(0, 23.5); ax.legend(frameon=False, fontsize=6.4, loc='upper left')
ax.set_title('Refitted per map, three replicates', loc='left'); panel(ax, 'B')
fig.tight_layout(); fig.savefig(OUT + 'fig2.png'); plt.close(fig)

# ---------------- Figure 3: empirical profile of the 141 loci (Tests A, C) ----------------
fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.25], hspace=0.5, wspace=0.55)
ax = fig.add_subplot(gs[0, 0]); dec = TA['rec_deciles_of_reich_loci']; n = sum(dec)
ax.bar(range(1, 11), [100 * d / n for d in dec], color=BLUE, alpha=0.85); ax.axhline(10, color=GREY, ls='--', lw=0.8)
ax.text(10.4, 11.2, 'control expectation 10%', ha='right', fontsize=6.4, color=GREY)
ax.text(1, 100 * dec[0] / n + 1.5, f'{100*dec[0]/n:.1f}%', ha='center', fontsize=7)
ax.set_xticks(range(1, 11)); ax.set_xlabel('Frozen-map fine-scale rate decile of controls (1 = coldest)'); ax.set_ylabel(f'Share of {n} loci (%)')
ax.set_title('Loci are cold on the frozen map', loc='left'); panel(ax, 'A'); VALUES['fig3A'] = dec
ax = fig.add_subplot(gs[0, 1]); cv = TA['covariates']; c4 = TC['C4_broad_rate_matched']['matched']
items = [('Fine-scale rate, frozen', cv['rec']['matched_obs_mean'], cv['rec']['matched_null_mean'], cv['rec']['matched_perm_p_two_sided']),
         ('±50 kb rate, frozen', cv['rec_flank50']['matched_obs_mean'], cv['rec_flank50']['matched_null_mean'], cv['rec_flank50']['matched_perm_p_two_sided']),
         ('Fine-scale rate, shifted', cv['rec_shift']['matched_obs_mean'], cv['rec_shift']['matched_null_mean'], cv['rec_shift']['matched_perm_p_two_sided']),
         ('Frozen, 2 Mb-rate matched', c4['rec']['obs_mean'], c4['rec']['matched_null_mean'], c4['rec']['perm_p_two_sided']),
         ('Shifted, 2 Mb-rate matched', c4['rec_shift']['obs_mean'], c4['rec_shift']['matched_null_mean'], c4['rec_shift']['perm_p_two_sided']),
         ('B (background selection)', cv['B']['matched_obs_mean'], cv['B']['matched_null_mean'], cv['B']['matched_perm_p_two_sided']),
         ('Exon fraction', cv['exon']['matched_obs_mean'], cv['exon']['matched_null_mean'], cv['exon']['matched_perm_p_two_sided']),
         ('LOEUF (gene constraint)', TA['loeuf']['matched_obs_mean'], TA['loeuf']['matched_null_mean'], TA['loeuf']['matched_perm_p_two_sided']),
         ('phastCons fraction', cv['phastcons']['matched_obs_mean'], cv['phastcons']['matched_null_mean'], cv['phastcons']['matched_perm_p_two_sided']),
         ('Segmental duplication', cv['segdup']['matched_obs_mean'], cv['segdup']['matched_null_mean'], cv['segdup']['matched_perm_p_two_sided']),
         ('SVs within ±10 kb', cv['sv_pm10kb']['matched_obs_mean'], cv['sv_pm10kb']['matched_null_mean'], cv['sv_pm10kb']['matched_perm_p_two_sided']),
         ('Overlap with 4,257 tracts', cv['cat4257']['matched_obs_mean'], cv['cat4257']['matched_null_mean'], cv['cat4257']['matched_perm_p_two_sided'])]
def pf(p): return 'p<0.001' if p < 0.001 else f'p={p:.2g}' if p < 0.01 else f'p={p:.3g}' if p < 0.1 else f'p={p:.2f}'
for i, (lab, o, nl, p) in enumerate(items):
    y = len(items) - 1 - i; r = o / nl; col = RED if p < 0.05 else GREY
    ax.plot(r, y, 'D', color=col, ms=4.5); ax.plot([1, r], [y, y], color=col, lw=0.8)
    ax.text(9.5, y, pf(p), va='center', fontsize=6.3)
ax.set_xscale('log'); ax.axvline(1, color=GREY, ls='--', lw=0.8); ax.set_xlim(0.02, 7); ax.set_yticks(range(len(items))); ax.set_yticklabels([x[0] for x in items][::-1], fontsize=6.6)
ax.set_xlabel('Loci / matched-control mean (log scale)'); ax.set_title('Matched-control contrasts (red: p<0.05)', loc='left'); panel(ax, 'B'); VALUES['fig3B'] = items
ax = fig.add_subplot(gs[1, 0]); pct = np.sort([x['TAfr_pct'] for x in TA['per_locus'] if 'TAfr_pct' in x])
ax.step(pct, np.arange(1, len(pct) + 1) / len(pct), where='post', color=BLUE, lw=1.6, label=f'{len(pct)} loci')
ax.plot([0, 100], [0, 1], color=GREY, ls='--', lw=0.8, label='uniform expectation')
ax.set_xlabel('African TMRCA percentile (genome-wide)'); ax.set_ylabel('Cumulative share of loci'); ax.legend(frameon=False, loc='lower right')
ax.set_title('Loci have shallow African genealogies', loc='left'); panel(ax, 'C'); VALUES['fig3C_median'] = float(np.median(pct))
ax = fig.add_subplot(gs[1, 1]); gz = TC['C3_heaping_audit']['gap_zero_loci']
ax.bar([0, 1], [100 * gz['frac_at_600_or_613'], 100 * gz['frac_at_600_or_613_nonzero_gap']], color=[ORANGE, GREY], width=0.55)
for i, v in enumerate([gz['frac_at_600_or_613'], gz['frac_at_600_or_613_nonzero_gap']]): ax.text(i, 100 * v + 0.8, f'{100*v:.1f}%', ha='center', fontsize=7)
ax.set_xticks([0, 1]); ax.set_xticklabels([f"Gap-zero loci (n={gz['n']})", f"Non-zero gap (n={141-gz['n']})"])
ax.set_ylabel('African TMRCA printed as 600 or 613 ka (%)'); ax.set_ylim(0, 32)
ax.text(0.5, 29, f"Fisher p = {gz['fisher_p']:.1e}", ha='center', fontsize=7); ax.set_title('Age heaping in zero-gap loci', loc='left'); panel(ax, 'D')
VALUES['fig3D'] = gz
fig.savefig(OUT + 'fig3.png', bbox_inches='tight'); plt.close(fig)

# ---------------- scenario labels ----------------
LAB = {'Z_single_T610': 'Zero flow', 'Z_single_T610_SA4': 'Zero flow + 4% super-archaic', 'Z_single_T610_steepB': 'Zero flow, steep B (Ne∝B²)',
       'P_single_T650_afr2': 'African stem, 2%', 'P_single_T650_afr4': 'African stem, 4%', 'P_single_T650_afr8': 'African stem, 8%',
       'P_single_T650_afr4_steepB': 'African stem 4%, steep B', 'P_single_T690_afr4': 'African stem 4%, split 690 ka',
       'P_8020_T650_A4': 'Inside-Africa 80/20, 4% from A', 'P_sister350_T650_4': 'Isolated sister 350 ka, 4%', 'P_sister400_T650_4': 'Isolated sister 400 ka, 4%',
       'P_sister450_T650_4': 'Isolated sister 450 ka, 4%', 'P_sister500_T650_4': 'Isolated sister 500 ka, 4%', 'P_sister400_T650_8': 'Isolated sister 400 ka, 8%',
       'WA_BTA80_T650_4': 'Outside core + 80% back-to-Africa, 4%', 'WA_BTA80_T650_8': 'Outside core + 80% back-to-Africa, 8%'}
def colr(s): return GREY if s.startswith('Z_') else PURPLE if 'sister' in s else RED if s.startswith('WA') else GREEN if '8020' in s else BLUE
S = BS['scenarios']; order = list(S.keys())
obs_r = DM['reich_obs_fwd_over_swap']; obs_l = TB['reich_reference']['loci_per_Gb']; obs_n = TD['reich_targets']['frac_nested']; obs_g = TD['reich_targets']['gap_median_ka']
json.dump({'labels': LAB}, open(OUT + 'scenario_labels.json', 'w'), indent=1, ensure_ascii=False)

# ---------------- Figure 4: forward/swap ratio and density ----------------
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.9), gridspec_kw={'width_ratios': [1.15, 1]})
ax = axs[0]; zlo, zhi = DM['zero_flow_label_swap_ratio_range_4v2']
ax.axvspan(zlo, zhi, color=GREY, alpha=0.15, lw=0); ax.text((zlo + zhi) / 2, -1.25, 'Test B\nzero flow', ha='center', fontsize=5.8, color='#555', va='bottom')
for i, s in enumerate(order):
    y = len(order) - 1 - i; r = S[s]['fwd_over_swap_blur15_mut']
    ax.plot([r['lo95'], r['hi95']], [y, y], color=colr(s), lw=1.6); ax.plot(r['point'], y, 'o', color=colr(s), ms=4.2)
ax.axvline(obs_r, color='k', lw=1.1); ax.text(obs_r + 0.08, -1.0, f'observed {obs_r:.2f}', fontsize=6.6)
ax.set_yticks(range(len(order))); ax.set_yticklabels([LAB[s] for s in order][::-1], fontsize=6.5); ax.set_ylim(-1.4, len(order) + 0.9)
ax.set_xlabel('Neanderthal / Denisovan-label ratio (95% bootstrap CI)'); ax.set_title('Gene flow beats zero-flow sorting', loc='left'); panel(ax, 'A')
ax = axs[1]
for s in order:
    r = S[s]['fwd_over_swap_blur15_mut']; l = S[s]['loci_per_Gb']
    ax.errorbar(l['point'], r['point'], xerr=[[l['point'] - l['lo95']], [l['hi95'] - l['point']]], yerr=[[r['point'] - r['lo95']], [r['hi95'] - r['point']]],
                fmt='o', color=colr(s), ms=4, lw=0.8, capsize=0, alpha=0.9)
ax.plot(obs_l, obs_r, '*', color='k', ms=13, zorder=5); ax.annotate('observed clusters', (obs_l, obs_r), (obs_l + 22, obs_r + 0.6), fontsize=6.8, arrowprops=dict(arrowstyle='-', lw=0.6))
ax.set_xlabel('Loci per Gb'); ax.set_ylabel('Neanderthal / Denisovan-label ratio'); ax.set_xlim(0, 285); ax.set_ylim(0, 6.5)
leg = [Line2D([0], [0], marker='o', color=c, lw=0, label=l, ms=5) for c, l in [(GREY, 'zero flow'), (BLUE, 'African stem donor'), (GREEN, 'inside-Africa 80/20'),
       (PURPLE, 'isolated sister donor'), (RED, 'outside core + 80% back-to-Africa')]]
ax.legend(handles=leg, frameon=False, fontsize=6.2, loc='upper center', bbox_to_anchor=(0.45, -0.17), ncol=2); ax.set_title('No model hits both targets', loc='left'); panel(ax, 'B')
fig.tight_layout(); fig.savefig(OUT + 'fig4.png', bbox_inches='tight'); plt.close(fig)
VALUES['fig4'] = {s: [S[s]['fwd_over_swap_blur15_mut'], S[s]['loci_per_Gb']] for s in order}

# ---------------- Figure 5: identifiability of donor geography and turnover ----------------
fig = plt.figure(figsize=(7.2, 5.4)); gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.55, wspace=0.75)
ax = fig.add_subplot(gs[0, 0])
zf = ['Z_single_T610', 'Z_single_T610_SA4', 'Z_single_T610_steepB']; blur = [100 * BC[s]['blur15mut_cluster_stratum_nested']['point'] for s in zf]
ax.axvspan(min(blur), max(blur), color=GREY, alpha=0.18, lw=0)
VALUES['fig5A'] = {}
for i, s in enumerate(order):
    y = len(order) - 1 - i; nn = S[s]['truetree_reich_strata_nested']; nb = BC[s]['blur15mut_cluster_stratum_nested']
    ax.plot([100 * nn['lo95'], 100 * nn['hi95']], [y + 0.17, y + 0.17], color=colr(s), lw=1.4); ax.plot(100 * nn['point'], y + 0.17, 'o', color=colr(s), ms=3.8)
    ax.plot([100 * nb['lo95'], 100 * nb['hi95']], [y - 0.17, y - 0.17], color=colr(s), lw=1.0, alpha=0.75); ax.plot(100 * nb['point'], y - 0.17, 's', mfc='white', mec=colr(s), ms=3.6, mew=1.0)
    VALUES['fig5A'][s] = dict(true=nn, blur=nb)
ax.axvline(100 * obs_n, color='k', lw=1.1); ax.text(100 * obs_n + 1.5, -1.1, f'observed {100*obs_n:.1f}%', fontsize=6.6)
ax.legend(handles=[Line2D([0], [0], marker='o', color='k', lw=1.4, ms=3.8, label='true trees'), Line2D([0], [0], marker='s', mfc='white', mec='k', color='k', lw=1.0, ms=3.6, label='15% age blur'),
                   matplotlib.patches.Patch(color=GREY, alpha=0.3, label='zero flow, blur')], frameon=False, fontsize=5.6, loc='upper center', bbox_to_anchor=(0.5, 1.13), ncol=3, handlelength=1.4, columnspacing=0.8)
ax.set_yticks(range(len(order))); ax.set_yticklabels([LAB[s] for s in order][::-1], fontsize=6.3); ax.set_xlim(-2, 102); ax.set_ylim(-1.5, len(order) + 0.4)
ax.set_xlabel('Crown nesting in cluster stratum (%)'); ax.set_title('Nesting separates flow only on true trees', loc='left', pad=14); panel(ax, 'A')
ax = fig.add_subplot(gs[0, 1])
for s in order:
    if s.startswith('Z_'): continue
    nn = S[s]['truetree_reich_strata_nested']['point']; g = S[s]['truetree_reich_strata_gap']['point']
    ax.plot(100 * nn, g, 'o', color=colr(s), ms=5)
    if 'sister' in s and s.endswith('_4'): ax.annotate(LAB[s].replace('Isolated sister ', 'sister ').replace(', 4%', ''), (100 * nn, g), (3, 4), textcoords='offset points', fontsize=6, color=colr(s))
ax.text(98, 20, 'all other gene-flow\nmodels: gap 0 ka', ha='right', fontsize=6, color='#444')
ax.plot(100 * obs_n, obs_g, '*', color='k', ms=13); ax.annotate('observed', (100 * obs_n, obs_g), (4, -9), textcoords='offset points', fontsize=6.6)
ax.set_xlabel('Crown nesting (%)'); ax.set_ylabel('Median nesting gap (ka)'); ax.set_xlim(25, 100); ax.set_ylim(-4, 40)
ax.set_title('True trees: sister donors sit closest', loc='left'); panel(ax, 'B')
ax = fig.add_subplot(gs[1, :])
src = [('African\nstem', 'P_single_T650_afr4', 'P_single_T650_afr4', BLUE), ('Inside-Africa\n80/20 (A)', 'P_8020_T650_A4', 'P_8020_T650_A4', GREEN),
       ('Isolated sister\n350 ka', 'P_sister350_T650_4', None, PURPLE), ('Isolated sister\n400 ka', 'P_sister400_T650_4', 'P_single_T650_sister4', PURPLE),
       ('Isolated sister\n450 ka', 'P_sister450_T650_4', None, PURPLE), ('Isolated sister\n500 ka', 'P_sister500_T650_4', None, PURPLE),
       ('Outside core + 80%\nback-to-Africa', 'WA_BTA80_T650_4', None, RED)]
for i, (lab, sd, sb, c) in enumerate(src):
    r = S[sd]['fwd_over_swap_blur15_mut']; ax.plot([i, i], [r['lo95'], r['hi95']], color=c, lw=2); ax.plot(i, r['point'], 'o', color=c, ms=5.5)
    if sb: ax.plot(i + 0.18, DM['positive_blur15_mut_ratio'][sb], 'D', mfc='white', mec=c, ms=5.5)
ax.axhline(obs_r, color='k', lw=1); ax.text(len(src) - 0.5, obs_r + 0.1, f'observed {obs_r:.2f}', ha='right', fontsize=6.6)
ax.axhspan(zlo, zhi, color=GREY, alpha=0.15, lw=0)
ax.set_xticks(range(len(src))); ax.set_xticklabels([s[0] for s in src], fontsize=6.6); ax.set_ylabel('Ratio, 4% pulse at 320 ka'); ax.set_ylim(0, 5.6)
ax.legend(handles=[Line2D([0], [0], marker='o', color='k', lw=2, label='Test D: 10 replicates, 95% CI'), Line2D([0], [0], marker='D', mfc='white', mec='k', lw=0, label='Test B: single run')],
          frameon=False, fontsize=6.4, loc='upper left', ncol=2, bbox_to_anchor=(0, 1.02))
ax.set_title('Donor sources overlap once Monte Carlo noise is controlled', loc='left'); panel(ax, 'C')
fig.savefig(OUT + 'fig5.png', bbox_inches='tight'); plt.close(fig)
json.dump(VALUES, open(OUT + 'figure_values.json', 'w'), indent=1, default=str)
print('TestB sister spec:', TB['scenarios']['P_single_T650_sister4']['spec'])
print('done', sorted(os.listdir(OUT)))
