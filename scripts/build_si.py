#!/usr/bin/env python3
"""Fill the Supplementary Information template from the Stage B/C result files. Author: R. Taylor."""
import json, re, sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'  # repository root
sys.path.insert(0, ROOT + 'scripts'); import b_common as bc
t = open(ROOT + 'scripts/si_sources/SI_template.md').read()
R, SD = bc.REAL, bc.SD
fm = {'density': ('density_per_Gb', 1, 1), 'span': ('span_kb_mean', 2, 3), 'hbp': ('highB_pyrho_yri', 3, 4), 'hbd': ('highB_decode2019', 3, 4),
      'share': ('sharing_LWK_MKK', 3, 4), 'age': ('inside_diversity_ratio', 3, 4), 'we': ('WE_double_ratio', 3, 4)}
for k, (m, dr, ds) in fm.items():
    t = t.replace('{{R_%s}}' % k, f'{R[m]:,.{dr}f}').replace('{{SD_%s}}' % k, f'{SD[m]:,.{ds}f}')
LAB = {'C': 'Ghost-population pulse (2020-style)', 'E': 'Structured stem (2023-style)', 'R': 'Split-and-rejoin (2025-style)'}
SHORT = {'density_per_Gb': 'density', 'span_kb_mean': 'span', 'highB_pyrho_yri': 'high-B Pyrho', 'highB_decode2019': 'high-B deCODE',
         'sharing_LWK_MKK': 'East sharing', 'inside_diversity_ratio': 'inside diversity', 'WE_double_ratio': 'W-E/W-W'}
# ---- B1
p = ROOT + 'results/b1_per_map_refit.json'
if os.path.exists(p):
    B = json.load(open(p)); L = []
    L.append('Per-map refits evaluated on the 255 held-out even-chromosome tiles (training tiles disjoint). For selection on the training tiles, the two internal ratios use the genome-wide real values because real per-tile internal ratios are not stored.')
    L.append('')
    L.append('| Map | Class | Replicate distances (r0, r1, r2) | Mean (SD) | Range | Misses (abs z > 2) per replicate | East sharing mean | Parameters at a bound |')
    L.append('|---|---|---|---|---|---|---:|---|')
    for tag in ('frozen', 'shifted'):
        for m in 'CER':
            c = B['maps'][tag]['per_class'][m]
            L.append(f"| {tag} | {LAB[m]} | {', '.join(f'{x['distance']:.2f}' for x in c['replicates'])} | {c['distance_mean']:.2f} ({c['distance_sd']:.2f}) | "
                     f"{c['distance_min']:.2f}–{c['distance_max']:.2f} | {', '.join(str(x['n_abs_z_gt2']) for x in c['replicates'])} | {c['metric_mean']['sharing_LWK_MKK']:.3f} | {', '.join(c['params_at_bound']) or 'none'} |")
    L.append('')
    for tag in ('frozen', 'shifted'):
        mp = B['maps'][tag]
        rk = '; '.join(f"r{x['rep']}: {' < '.join(x['order'])}" for x in mp['per_replicate_ranking'])
        L.append(f"*{tag.capitalize()} map:* per-replicate order (closest first; C ghost pulse, E structured stem, R split-and-rejoin) {rk}.")
        L.append('')
    L.append('Fitted parameters of the selected per-map designs:')
    L.append('')
    for tag in ('frozen', 'shifted'):
        for m in 'CER':
            P = B['maps'][tag]['per_class'][m]['params']
            L.append(f"- {tag}, {LAB[m]}: " + '; '.join(f"{k} = {v:.4g}" for k, v in P.items()))
    t = t.replace('{{B1_TABLE}}', '\n'.join(L))
# ---- B2
p = ROOT + 'results/b2_direct_denisovan_rule.json'
if os.path.exists(p):
    B = json.load(open(p)); rd = B['real_direct']; S = B['simulations']; rp = B['reproduction_check_rep0']; L = []
    L.append('Reproduction check (replicate 0, original seeds): ' + '; '.join(
        f"{'single stem' if k == 'S' else 'prior-draw split-and-rejoin'} {v['clean_loci']} clean loci (stored {v['stored_clean_loci']}), {v['den_selected']} Denisovan-matching (stored {v['stored_den_selected']}), {v['nea_selected']} Neanderthal-matching (stored {v['stored_nea_selected']}): {'exact' if v['exact'] else 'NOT exact'}"
        for k, v in rp.items()) + '.')
    L.append('')
    L.append('| Data set | Replicate | Clean deep intervals | Africa-only, eligible | Denisovan-matching (direct rule) | Neanderthal-matching (direct rule) | Denisovan-branch share of usable TVs in Denisovan-matching set (%) | Per 1,000 eligible |')
    L.append('|---|---|---:|---:|---:|---:|---:|---:|')
    def row(name, rep, d):
        sh = d['den_matching_tv_den_branch_pct']; e = d['n_africa_only_eligible']
        return f"| {name} | {rep} | {d['n_loci']:,} | {e:,} | {d['n_denisovan_matching']} | {d['n_neanderthal_matching']} | {('%.1f' % sh) if sh is not None else '–'} ({d['den_matching_tv_usable']} TVs) | {1000 * d['n_denisovan_matching'] / e if e else 0:.1f} |"
    ci = rd['den_matching_tv_den_branch_pct_ci95']
    L.append(row('Real catalog (4,257)', '–', rd).replace(' TVs) |', f" TVs; 95% CI {ci[0]:.1f}–{ci[1]:.1f}) |", 1))
    NM = {'S': 'Single-stem null', 'R': 'Split-and-rejoin null, prior draws', 'Ralt': 'Split-and-rejoin null, refitted near-80/20 (R-alt)'}
    for lab in ('S', 'R', 'Ralt'):
        for r in S[lab]['replicates']:
            L.append(row(NM[lab], r, S[lab][str(r)]['direct_rule']))
    L.append('')
    L.append(f"Of the 20 intervals in the earlier short-read-defined Denisovan-matching set, {rd['overlap_with_20_short_read_defined']} meet the direct long-read rule. Bootstrap 95% interval for the real count of Denisovan-matching intervals: {rd['n_denisovan_matching_ci95'][0]:.0f}–{rd['n_denisovan_matching_ci95'][1]:.0f}. Because the direct rule selects on Denisovan-only derived alleles among the same diagnostic sites that are then counted, the share within the selected set is high by construction in both real and simulated data; the informative comparisons are the counts per eligible interval and the real-versus-null difference.")
    L.append('')
    o = S['Ralt']['pooled']
    L.append(f"Original (short-read parent-style) rule under the refitted near-80/20 null, 3 replicates pooled: {o['original_rule_den_selected']} Denisovan-matching intervals, Denisovan-branch share {(o['original_rule_den_tv_den_branch_pct'] or 0):.1f}% of usable transversions (stored prior-draw split-and-rejoin null 15.5%; single-stem null 23.9%; observed 32.6%). Per replicate: "
             + '; '.join(f"r{r}: {S['Ralt'][str(r)]['original_rule']['den_selected']} intervals, {S['Ralt'][str(r)]['original_rule']['den_tv_den_branch_pct'] or 0:.1f}%" for r in S['Ralt']['replicates']) + '.')
    t = t.replace('{{B2_TABLE}}', '\n'.join(L))
# ---- B3
p = ROOT + 'results/b3_geneflow_sensitivity.json'
if os.path.exists(p):
    B = json.load(open(p)); L = []
    NM = {'C_pub': '2020 ghost pulse', 'E_pub': '2023 structured stem', 'R_pub': '2025 split-and-rejoin'}
    keys = bc.M
    L.append('| Translation | Map | Pulse fraction | Distance | Misses | ' + ' | '.join(SHORT[k] for k in keys) + ' |')
    L.append('|---|---|---:|---:|---:|' + '---:|' * len(keys))
    for r in sorted(B['rows'], key=lambda r: (r['map'], r['model'], r['f_bantu'])):
        m = r['metrics']
        L.append(f"| {NM[r['model']]} | {r['map']} | {r['f_bantu']:.2f} | {r['distance']:.2f} | {r['n_abs_z_gt2']} | " + ' | '.join(f"{m[k]:,.3f}" if k != 'density_per_Gb' else f"{m[k]:,.0f}" for k in keys) + ' |')
    L.append(f"| Real held-out | – | – | – | – | " + ' | '.join(f"{R[k]:,.3f}" if k != 'density_per_Gb' else f"{R[k]:,.0f}" for k in keys) + ' |')
    rc = B['reproduction_check']
    L.append('')
    L.append('Zero-pulse 2025 reproduction check: ' + '; '.join(f"{k} map {v['rerun_n_tracts']:,} intervals (stored {v['stored_n_tracts']:,}), distance {v['rerun_distance']:.2f} (stored {v['stored_distance']:.2f}), largest metric difference {v['max_abs_metric_diff']:.3f}" for k, v in rc.items()) + '. Interval sets are identical; the small distance difference reflects rescoring with the Stage B scorer. Zero-pulse rows show the stored values.')
    t = t.replace('{{B3_TABLE}}', '\n'.join(L))
# ---- SN1 (methods + result, moved from the main text)
t = t.replace('{{SN1}}', open(ROOT + 'scripts/si_sources/sn1_text.md').read().strip())
t = t.replace('{{T1FULL}}', open(ROOT + 'scripts/si_sources/table1_full.md').read().strip())
t = t.replace('{{SUPPMETH}}', open(ROOT + 'scripts/si_sources/supp_methods.md').read().strip())
left = re.findall(r'\{\{[A-Za-z0-9_]+\}\}', t)
open(ROOT + 'Supplementary_Information_R_Taylor.md', 'w').write(t)
print('written; unfilled placeholders:', left)
