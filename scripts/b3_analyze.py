#!/usr/bin/env python3
"""Stage B3 analysis: unrefitted published translations with a nonzero Bantu-era West-to-East pulse. Writes results/b3_geneflow_sensitivity.json.
Zero-pulse values are the verified published-replay results; R_pub zero-pulse is re-run here as an exact-reproduction check. Author: R. Taylor."""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b_common as bc
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
SCR = os.path.join(ROOT, '_scratch'); OUT = os.path.join(ROOT, 'results', 'b3_geneflow_sensitivity.json')
S = json.load(open(f'{SCR}/b3_scored.json'))['designs']
res = {'design': {'pulse': 'fraction f of Luhya-like (LWK, 12 of 14 East haplotypes) lineages traced into the West African deme at 120 generations (3.48 ka); Maasai-like (MKK, 2 haplotypes) receive none',
                  'levels': [0.0, 0.25, 0.50], 'maps': ['frozen', 'shifted'], 'replicates': 1, 'tiles': 255, 'seed_offset': 3160000,
                  'parameters_otherwise': 'identical to the verified published replay'},
       'real_held_out': bc.REAL, 'rows': [], 'reproduction_check': {}}
for name in ('R_pub', 'E_pub', 'C_pub'):
    for tag in ('shifted', 'frozen'):
        pz = bc.PUB['results'][f'{name}_{tag}']
        base = {'model': name, 'map': tag, 'f_bantu': 0.0, 'source': 'published replay (stored)', 'distance': round(pz['standardized_distance'], 2),
                'n_abs_z_gt2': pz['n_metrics_abs_z_gt2'], 'metrics': {k: round(pz['metrics'][k], 4) for k in bc.M}}
        res['rows'].append(base)
        for fb in (0.25, 0.50):
            D = S[f'{name}_{tag}_fb{int(round(fb*100)):02d}']; m = bc.metrics(D); d, z, nz = bc.distance(m)
            gap0 = bc.REAL['sharing_LWK_MKK'] - pz['metrics']['sharing_LWK_MKK']; gap = bc.REAL['sharing_LWK_MKK'] - m['sharing_LWK_MKK']
            res['rows'].append({'model': name, 'map': tag, 'f_bantu': fb, 'source': 'this run', 'distance': round(d, 2), 'n_abs_z_gt2': nz,
                                'metrics': {k: round(v, 4) for k, v in m.items()}, 'z': {k: round(v, 2) for k, v in z.items()},
                                'east_sharing_gap_closed_frac': round(1 - gap / gap0, 3) if gap0 else None,
                                'sharing_LWK_only': round(D['sharing_LWK_only'], 4)})
        if name == 'R_pub':
            D = S[f'{name}_{tag}_fb00']; m = bc.metrics(D); d, z, nz = bc.distance(m)
            res['reproduction_check'][tag] = {'rerun_distance': round(d, 4), 'stored_distance': round(pz['standardized_distance'], 4),
                                              'rerun_n_tracts': D['n_tracts'], 'stored_n_tracts': pz['n_tracts'],
                                              'max_abs_metric_diff': max(abs(m[k] - pz['metrics'][k]) for k in bc.M)}
json.dump(res, open(OUT, 'w'), indent=1)
for r in res['rows']: print(r['model'], r['map'], r['f_bantu'], r['distance'], r['n_abs_z_gt2'], r['metrics']['sharing_LWK_MKK'], r.get('east_sharing_gap_closed_frac'))
print(res['reproduction_check'])
