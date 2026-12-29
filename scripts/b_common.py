"""Shared scoring helpers for the Stage B analyses (same metric definitions, real held-out targets and scaling SDs as the
verified fitted-model and published-model replays). Author: R. Taylor."""
import os
import json, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
P9 = os.path.join(INPUTS, 'prior_analyses') + '/'
PUB = json.load(open(P9 + 'published_model_replays/published_models_unblended_replay.json'))
FIT = json.load(open(P9 + 'fitted_model_replay/fitted_model_replay_results.json'))
M = ['density_per_Gb', 'span_kb_mean', 'highB_pyrho_yri', 'highB_decode2019', 'sharing_LWK_MKK', 'inside_diversity_ratio', 'WE_double_ratio']
REAL = PUB['real_held_out']; SD = PUB['scale_sd']

def from_pt(pt):
    A = np.array([v for v in pt.values()], float); s = A.sum(0)
    n, cov, span, shared = s[0], s[1], s[2], s[3]
    return {'density_per_Gb': n / (cov * 0.005), 'span_kb_mean': span / n if n else None, 'sharing_LWK_MKK': shared / n if n else None,
            'inside_diversity_ratio': (s[4] / s[5]) / (s[6] / s[7]) if s[5] and s[6] and s[7] else None,
            'WE_double_ratio': (s[8] / s[9]) / (s[10] / s[11]) if s[9] and s[10] and s[11] else None}

def metrics(D, pts=None):
    """D: one scored design (or list of designs to pool). Internal ratios keep all tracts (per-tile sufficient statistics)."""
    Ds = D if isinstance(D, list) else [D]
    pt = {}
    for d in Ds:
        for t, v in d['per_tile'].items(): pt[t] = (np.array(pt[t]) + np.array(v, float)) if t in pt else np.array(v, float)
    m = from_pt(pt)
    for k in ('highB_pyrho_yri', 'highB_decode2019'): m[k] = float(np.mean([d[k] for d in Ds]))
    return m

def distance(m):
    z = {k: (m[k] - REAL[k]) / SD[k] for k in M}
    return float(np.sqrt(sum(v * v for v in z.values()))), z, int(sum(abs(v) > 2 for v in z.values()))
