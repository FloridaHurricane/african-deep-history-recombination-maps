#!/usr/bin/env python3
"""Stage B3 designs: unrefitted published translations (C_pub 2020, E_pub 2023, R_pub 2025; parameters identical to the verified
published replay) with a nonzero Bantu-era West-to-East pulse into the Luhya-like sample (MKK receives none) at f_bantu = 0.25 and 0.50,
bantu_gen = 120 generations (3.48 ka), unblended frozen (rho = 1) and shifted (rho = 0) maps, one replicate, all 255 held-out tiles.
Seeds identical to the published zero-pulse replay (seed_off 3160000), so only the pulse differs. Also re-runs R_pub with f_bantu = 0
on both maps as an exact-reproduction check of the stored published-replay numbers. Author: R. Taylor."""
import os
import sys, json, copy
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
sys.path.insert(0, os.path.join(INPUTS, 'simulation_library'))
import gatelib as g
PUB = json.load(open(os.path.join(INPUTS, 'prior_analyses', 'published_model_replays', 'published_models_unblended_replay.json')))
HELD = [t['tile_id'] for t in g.build_tiles() if int(t['chrom'][3:]) % 2 == 0]; assert len(HELD) == 255
OPTS = {'missing': True, 'callability': True, 'gap_bp': 2000, 'west_only_pulse': True}
design = []
for name, model in (('C_pub', 'C'), ('E_pub', 'E'), ('R_pub', 'R')):
    base = PUB['parameters'][f'{name}_frozen']
    for rho, tag in ((1.0, 'frozen'), (0.0, 'shifted')):
        levels = (0.25, 0.50) + ((0.0,) if name == 'R_pub' else ())
        for fb in levels:
            p = copy.deepcopy(base); p['f_bantu'] = fb; p['bantu_gen'] = 120.0
            design.append(dict(design=f'{name}_{tag}_fb{int(round(fb*100)):02d}', model=model, rho=rho, rep=0, seed_off=3160000,
                               tiles=HELD, params=p, opts=OPTS))
json.dump(design, open(os.path.join(ROOT, '_scratch', 'b3_design.json'), 'w'), indent=1)
print(len(design), sum(len(d['tiles']) for d in design))
