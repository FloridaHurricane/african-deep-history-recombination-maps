#!/usr/bin/env python3
"""Stage B2 simulation: the verified selection-aware four-archaic null (selection_aware_archaic_null/01_sim_null.py, loaded
verbatim) run (a) under the REFITTED near-80/20 split-and-rejoin parameters (R-alt: all shared modern-human and split-and-rejoin
parameters fixed at the refitted values; archaic branch parameters unchanged), 3 genome replicates x 519 tiles; and (b) replicate 0 of
the original single-stem (S) and prior-draw split-and-rejoin (R) nulls with their original seeds and parameter draws, to verify exact
reproduction of the stored candidate counts. Zero archaic gene flow into Africa in all runs.
Usage: b2_sim_null_ralt.py [nproc]      Author: R. Taylor. Local CPU only."""
import os, sys, json, time, pickle, importlib.util
import numpy as np, multiprocessing as mp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
SRC = os.path.join(INPUTS, 'prior_analyses', 'selection_aware_archaic_null', '01_sim_null.py')
spec = importlib.util.spec_from_file_location('null01', SRC); M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
SCR = os.path.join(ROOT, '_scratch')
RALT = json.load(open(os.path.join(INPUTS, 'prior_analyses', 'fitted_model_replay', 'fitted_model_replay_results.json')))['alternative_fits']['R_alt']['params']
R_KEYS = ['T_split_R_Ma', 'T_join_ka', 'gamma', 'Ne_B', 'Ne_bott', 'bott_dur_ka']
SHARED = ['Ne_AFR', 'mu', 'east_ratio', 'T_we_ka', 'm_we', 'bf_frac', 'bf_gen']

def jobs():
    out = []
    orig = M.make_jobs('main:3')
    out += [('S', rep, tid, seed, p, 'S') for (mdl, rep, tid, seed, p) in orig if rep == 0 and mdl == 'S']
    out += [('R', rep, tid, seed, p, 'R') for (mdl, rep, tid, seed, p) in orig if rep == 0 and mdl == 'R']
    for (mdl, rep, tid, seed, p) in orig:
        if mdl != 'R': continue
        q = dict(p)
        for k in SHARED + R_KEYS: q[k] = float(RALT[k])
        out.append(('R', rep, tid, seed, q, 'Ralt'))
    return out

def run(a):
    mdl, rep, tid, seed, p, label = a
    r = M.job((mdl, rep, tid, seed, p)); r['label'] = label; return r

def main():
    flag = os.path.join(SCR, 'b2_started.flag')
    if os.environ.get('B2_EARLY') != '1' and os.path.exists(flag):
        print('B2 already launched early; skipping duplicate run', flush=True); return
    open(flag, 'w').write(time.ctime())
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    for t in M.g.build_tiles(): M.TILES[t['tile_id']] = t
    J = jobs(); outf = os.path.join(SCR, 'b2_null.pkl')
    print(len(J), 'jobs', {l: sum(1 for j in J if j[5] == l) for l in ('S', 'R', 'Ralt')}, flush=True)
    T = time.time(); ctx = mp.get_context('fork')
    with ctx.Pool(nproc, initializer=M.init_worker) as pool, open(outf, 'wb') as fo:
        for k, r in enumerate(pool.imap_unordered(run, J, chunksize=1)):
            pickle.dump(r, fo); fo.flush()
            if k % 100 == 0: print(k, len(J), round(time.time() - T, 1), r['label'], r['secs'], r['rss_mb'], flush=True)
    print('ALL DONE', round(time.time() - T, 1), flush=True)

if __name__ == '__main__':
    main()
