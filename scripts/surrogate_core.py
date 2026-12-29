#!/usr/bin/env python3
"""Fitted model replay, step 4: surrogate fit of each model from the sweep.
For each model, a quadratic ridge surrogate maps the (standardised) demographic parameters to each summary metric, using the
sweep designs on the training chromosomes. The surrogate is optimised (differential evolution + local polish) for the
standardised distance to the real metric vector; the best surrogate candidates and the best raw sweep designs are written out
for a refinement simulation round. Also reports surrogate cross-validation error.
Usage: 04_fit_surrogate.py <sweep_scored.json> <sweep_params.json> <out.json>
Author: R. Taylor."""
import os, sys, json
import numpy as np
from scipy.optimize import differential_evolution, minimize
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.path.join(ROOT, '_scratch')
sys.path.insert(0, HERE)
import importlib.util
spec = importlib.util.spec_from_file_location('mk', os.path.join(HERE, 'designs_core.py')); mk = importlib.util.module_from_spec(spec); spec.loader.exec_module(mk)

METRICS = ['density_per_Gb', 'span_kb_mean', 'highB_pyrho_yri', 'highB_decode2019', 'sharing_LWK_MKK', 'inside_diversity_ratio', 'WE_double_ratio']
# real uncertainty (bootstrap SD from the exact-filter replay 95% CIs) -- used to standardise residuals
REAL_SD = {'density_per_Gb': (1712 - 1571) / 3.92, 'span_kb_mean': (52.9 - 51.0) / 3.92, 'highB_pyrho_yri': (0.811 - 0.739) / 3.92,
           'highB_decode2019': (0.747 - 0.630) / 3.92, 'sharing_LWK_MKK': (0.821 - 0.797) / 3.92,
           'inside_diversity_ratio': (0.4366 - 0.4015) / 3.92, 'WE_double_ratio': (1.1314 - 1.0708) / 3.92}

def features(X):
    n, p = X.shape
    cols = [np.ones(n)] + [X[:, j] for j in range(p)] + [X[:, j] ** 2 for j in range(p)]
    for j in range(p):
        for k in range(j + 1, p):
            cols.append(X[:, j] * X[:, k])
    return np.column_stack(cols)

def ridge_fit(F, y, lam):
    A = F.T @ F + lam * np.eye(F.shape[1]); A[0, 0] -= lam
    return np.linalg.solve(A, F.T @ y)

def fit_metric(X, y, lams=(0.01, 0.1, 1.0, 10.0)):
    F = features(X); best = None
    for lam in lams:
        err = 0.0
        for i in range(len(y)):  # leave-one-out
            m = np.ones(len(y), bool); m[i] = False
            w = ridge_fit(F[m], y[m], lam); err += (F[i] @ w - y[i]) ** 2
        if best is None or err < best[0]: best = (err, lam)
    lam = best[1]; w = ridge_fit(F, y, lam)
    ss = np.sum((y - y.mean()) ** 2)
    return w, lam, 1 - best[0] / ss if ss > 0 else None

def predict(w, X):
    return features(np.atleast_2d(X)) @ w

class Scaler:
    def __init__(self, ranges, keys):
        self.keys = keys; self.ranges = ranges
    def to_u(self, p):
        u = []
        for k in self.keys:
            kind, a, b = self.ranges[k]
            u.append((p[k] - a) / (b - a) if kind == 'u' else (np.log(p[k]) - np.log(a)) / (np.log(b) - np.log(a)))
        return np.array(u)
    def from_u(self, u):
        p = {}
        for j, k in enumerate(self.keys):
            kind, a, b = self.ranges[k]
            p[k] = float(a + u[j] * (b - a)) if kind == 'u' else float(np.exp(np.log(a) + u[j] * (np.log(b) - np.log(a))))
        return p

def main():
    scored = json.load(open(sys.argv[1])); sp = json.load(open(sys.argv[2])); outf = sys.argv[3]
    real = scored['real_all_tiles']
    target = {m: real[m] for m in METRICS}
    res = {'target': target, 'real_sd': REAL_SD, 'models': {}}
    for model in 'CER':
        keys = list(mk.SHARED) + list(mk.SPEC[model]); ranges = dict(mk.SHARED); ranges.update(mk.SPEC[model])
        sc = Scaler(ranges, keys)
        dids = sorted(d for d in scored['designs'] if d.startswith(f'sw_{model}_'))
        X = []; Y = []; ok_ids = []
        for d in dids:
            D = scored['designs'][d]
            if any(D.get(m) is None for m in METRICS): continue
            X.append(sc.to_u(sp['params'][d])); Y.append([D[m] for m in METRICS]); ok_ids.append(d)
        X = np.array(X); Y = np.array(Y)
        sur = {}; cv = {}
        for j, m in enumerate(METRICS):
            w, lam, r2 = fit_metric(X, Y[:, j]); sur[m] = w; cv[m] = {'lambda': lam, 'loo_r2': None if r2 is None else round(float(r2), 3)}
        sd = np.array([REAL_SD[m] for m in METRICS]); tg = np.array([target[m] for m in METRICS])
        def obj(u):
            pred = np.array([predict(sur[m], u)[0] for m in METRICS])
            pen = 0.0 if mk.valid(sc.from_u(u), model) else 100.0
            return float(np.sum(((pred - tg) / sd) ** 2)) + pen
        cands = []
        for seed in range(4):
            r = differential_evolution(obj, [(0, 1)] * len(keys), seed=seed, tol=1e-8, maxiter=400, popsize=20, polish=True)
            cands.append((r.fun, r.x))
        cands.sort(key=lambda c: c[0])
        # raw sweep distances
        raw = []
        for i, d in enumerate(ok_ids):
            dist = float(np.sum(((Y[i] - tg) / sd) ** 2)); raw.append((dist, d))
        raw.sort()
        best_u = cands[0][1]
        out_c = []
        seen = []
        for fun, u in cands:
            if any(np.linalg.norm(u - v) < 0.05 for v in seen): continue
            seen.append(u); out_c.append({'surrogate_chi2': round(fun, 3), 'params': sc.from_u(u),
                                          'surrogate_pred': {m: round(float(predict(sur[m], u)[0]), 4) for m in METRICS}})
        res['models'][model] = {'n_designs': len(ok_ids), 'param_keys': keys, 'surrogate_cv': cv,
                                'surrogate_candidates': out_c[:3],
                                'best_raw_sweep': [{'design': d, 'chi2': round(dist, 3), 'params': sp['params'][d],
                                                    'metrics': {m: scored['designs'][d][m] for m in METRICS}} for dist, d in raw[:4]],
                                'sweep_table': [{'design': d, 'chi2': round(float(np.sum(((Y[i] - tg) / sd) ** 2)), 3)} for i, d in enumerate(ok_ids)]}
        print(model, 'n', len(ok_ids), 'cv', {m: cv[m]['loo_r2'] for m in METRICS}, 'best surrogate chi2', round(cands[0][0], 2), 'best raw', round(raw[0][0], 2), raw[0][1])
    json.dump(res, open(outf, 'w'), indent=1)

if __name__ == '__main__':
    main()
