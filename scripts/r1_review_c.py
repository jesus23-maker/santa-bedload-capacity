"""Revision analyses on the observed-discharge pipeline (run after q1_capacity.py and q1_robust.py):
(a) Sobol ranking under other assumptions: two formulas only (Wong-Parker, Rickenmann) and surface-D50 ranges of
    25-50 mm and 15-80 mm, with the three formula families of the main analysis;
(b) along-river Spearman correlations of capacity with width and slope, with moving-block bootstrap intervals.
Writes results/res_r1_review_c.json."""
import json, numpy as np, pandas as pd
from scipy import stats
# reuse the hydraulics, formulas and Sobol routine of r1_review.py without re-running its analyses
src = open('scripts/r1_review.py').read()
cut = src.index('# ---------- (2) reach results with observed discharge')
head = '\n'.join(l for l in src[:cut].splitlines() if not l.startswith("print('validation'"))
g = {}
exec(compile(head, 'r1_head', 'exec'), g)
s3 = src[src.index("names = ['slope'"):src.index('for code, i in')]
exec(s3, g)
R = json.load(open('results/res_q1_capacity.json'))
out = {}
for code, i in (('T1', 0), ('T4', 3)):
    t = R['reaches'][i]
    out[f'sobol_2formulas_{code}'] = g['run_sobol'](t, g['Q_obs'], 512, forms=['WP', 'R'])
    for lo, hi in ((0.025, 0.050), (0.015, 0.080)):
        out[f'sobol_3formulas_D50_{int(lo*1000)}_{int(hi*1000)}_{code}'] = g['run_sobol'](t, g['Q_obs'], 512, lo, hi, forms=['WP', 'R', 'RK'])
    for k, v in out.items():
        if k.endswith(code): print(k, dict(zip(v['names'], np.round(v['ST'], 3))), round(v['p5'], 2), round(v['p50'], 2), round(v['p95'], 2), flush=True)
P = pd.DataFrame(R['profile']); rng = np.random.default_rng(20261214)
def block_boot(x, y, L=4, n=5000):
    N = len(x); rs = []
    for _ in range(n):
        st = rng.integers(0, N - L + 1, int(np.ceil(N / L))); idx = np.concatenate([np.arange(s, s + L) for s in st])[:N]
        rs.append(stats.spearmanr(x[idx], y[idx])[0])
    return np.percentile(rs, [2.5, 97.5]).tolist()
cw = stats.spearmanr(P.cap, P.B); cs = stats.spearmanr(P.cap, P.S); ac = np.corrcoef(P.cap[:-1], P.cap[1:])[0, 1]
out['profile_correlations'] = dict(n=int(len(P)), rho_cap_width=float(cw[0]), p_width=float(cw[1]), ci_block_width=block_boot(P.cap.values, P.B.values),
                                   rho_cap_slope=float(cs[0]), p_slope=float(cs[1]), ci_block_slope=block_boot(P.cap.values, P.S.values),
                                   lag1_autocorr_cap=float(ac), n_eff=float(len(P) * (1 - ac) / (1 + ac)))
print(out['profile_correlations'])
json.dump(out, open('results/res_r1_review_c.json', 'w'), indent=1)
