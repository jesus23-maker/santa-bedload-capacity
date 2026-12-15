"""Pre-submission review analyses (December 2026).
(1) Observed discharge: daily flows at Condorcerro (ANA-SNIRH station 211402, operated by Chavimochic) transferred to
    La Balsa with monthly ratios of long-term means; gaps (483 of 10,227 days) filled with the corrected reanalysis.
    Validation of the corrected reanalysis against the Condorcerro observations.
(2) All reach results recomputed with the observed-discharge series.
(3) Sobol with four transport formulas (Wong-Parker, Rickenmann, Meyer-Peter-Mueller, Recking 2013) and the
    critical-Shields factor, at T1 and T4.
(4) Sensitivity of the Sobol ranking to the range assumed for surface D50.
(5) Along-river correlations with a moving-block bootstrap for spatial autocorrelation.
Run from the repository root."""
import numpy as np, json, csv, pandas as pd
from scipy.optimize import brentq
from scipy import stats
from SALib.sample import saltelli
from SALib.analyze import sobol
g = 9.81; Rr = 1.65; rho_s = 2650.
R = json.load(open('results/res_q1_capacity.json'))
G = pd.read_csv('data/Q_bias_corrected_daily.csv', parse_dates=['date']).set_index('date')
O = pd.read_csv('data/Q_LaBalsa_from_Condorcerro_obs.csv', parse_dates=['date']).set_index('date')
hy = G['hy'].values; YEARS = np.arange(1998, 2026)
Q_rea = G['Q_La Balsa'].values; Q_obs = O['Q_LB_obsbased'].values
out = {}
# ---------- (1) validation of the corrected reanalysis at Condorcerro
c = pd.read_csv('data/condorcerro_daily_ANA.csv', index_col=0, parse_dates=True)['Q']
c = c[~c.index.duplicated()]
j = pd.concat([c.rename('obs'), G['Q_Condorcerro'].rename('sim'), G['hy']], axis=1, sort=True).dropna()
def kge(s, o):
    r = np.corrcoef(s, o)[0, 1]; return float(1 - np.sqrt((r - 1) ** 2 + (s.std() / o.std() - 1) ** 2 + (s.mean() / o.mean() - 1) ** 2)), float(r)
m = j[['obs', 'sim']].resample('MS').mean().dropna()
a = j.groupby('hy').agg(obs=('obs', 'mean'), sim=('sim', 'mean'), n=('obs', 'count')); a = a[a.n > 330]
out['validation_reanalysis_condorcerro'] = dict(n_days=int(len(j)), daily_KGE_r=kge(j.sim, j.obs),
    daily_NSE=float(1 - ((j.sim - j.obs) ** 2).sum() / ((j.obs - j.obs.mean()) ** 2).sum()), monthly_KGE_r=kge(m.sim, m.obs),
    annual_r=float(np.corrcoef(a.sim, a.obs)[0, 1]), n_years=int(len(a)), cv_annual_obs=float(a.obs.std() / a.obs.mean()), cv_annual_sim=float(a.sim.std() / a.sim.mean()),
    ratio_1998_obs=float(a.obs[1998] / a.obs.drop(1998).mean()), ratio_1998_sim=float(a.sim[1998] / a.sim.drop(1998).mean()),
    q99_obs=float(j.obs.quantile(0.99)), q99_sim=float(j.sim.quantile(0.99)))
print('validation', out['validation_reanalysis_condorcerro'], flush=True)
# ---------- hydraulics and formulas
def U_vpe(h, S, B, d84, fU=1.0):
    Rh = B * h / (B + 2 * h); r = Rh / d84
    return fU * np.sqrt(g * Rh * S) * 6.5 * 2.5 * r / np.sqrt(6.5 ** 2 + 2.5 ** 2 * r ** (5 / 3))
def qb(q, S, B, d50, f='WP', fU=1.0, fc=1.0):
    S = max(S, 0.001); d84, d90, d30 = 1.58 * d50, 1.72 * d50, 0.67 * d50
    h = brentq(lambda h: B * h * U_vpe(h, S, B, d84, fU) - q, 1e-6, 80); Rh = B * h / (B + 2 * h); U = q / (B * h)
    th = Rh * S / (Rr * d50); Fr = U / np.sqrt(g * h)
    if f == 'WP':
        phi = 3.97 * max(th - 0.0495 * fc, 0) ** 1.5; return phi * np.sqrt(Rr * g * d50 ** 3) * B * rho_s
    if f == 'R':
        phi = 3.1 * (d90 / d30) ** 0.2 * np.sqrt(th) * max(th - 0.15 * fc * S ** 0.25, 0) * Fr ** 1.1 / np.sqrt(Rr); return phi * np.sqrt(Rr * g * d50 ** 3) * B * rho_s
    if f == 'MPM':
        phi = 8.0 * max(th - 0.047 * fc, 0) ** 1.5; return phi * np.sqrt(Rr * g * d50 ** 3) * B * rho_s
    # Recking (2013): Phi84 = 14 tau84*^2.5 / (1 + (taum*/tau84*)^4)
    t84 = Rh * S / (Rr * d84); tm = fc * (5 * S + 0.06) * (d84 / d50) ** (4.4 * np.sqrt(S) - 1.5)
    phi = 14 * t84 ** 2.5 / (1 + (tm / t84) ** 4); return phi * np.sqrt(Rr * g * d84 ** 3) * B * rho_s
QG = np.logspace(0, np.log10(3000), 140)
def daily(Qd, **kw):
    r = np.array([qb(q, **kw) for q in QG]); return np.interp(np.log(Qd), np.log(QG), r)
def annual(qbd): return np.array([qbd[hy == y].sum() * 86400 / 1e9 for y in YEARS])
D50 = 0.0386
# ---------- (2) reach results with observed discharge
reach = []
for t in R['reaches']:
    B = max(t['B_act_med'], 20.0); row = dict(code=t['code'])
    for lab, Q in (('obs', Q_obs), ('rea', Q_rea)):
        Qd = Q * t['fQ']
        for f in ('WP', 'R', 'MPM', 'RK'):
            an = annual(daily(Qd, S=t['S30'], B=B, d50=D50, f=f)); row[f'mean_{f}_{lab}'] = float(an.mean())
            if f == 'WP': row[f'annual_WP_{lab}'] = an.tolist(); row[f'cv_{lab}'] = float(an.std(ddof=1) / an.mean())
        qd = daily(Qd, S=t['S30'], B=B, d50=D50); row[f'days_mobile_{lab}'] = float((qd > 1).mean())
    reach.append(row); print(row['code'], {k: round(v, 3) for k, v in row.items() if isinstance(v, float)}, flush=True)
out['reaches'] = reach
# interannual at T4 with observed discharge; suspended load from the same rating applied to observed discharge
t4 = R['reaches'][3]
inter = {}
for lab, Q in (('obs', Q_obs), ('rea', Q_rea)):
    Qa = np.array([Q[hy == y].mean() for y in YEARS]); cap = np.array(next(r for r in reach if r['code'] == 'T4')[f'annual_WP_{lab}'])
    sus = np.array([(0.0118 * Q[hy == y] ** 2.73).sum() / 1e6 for y in YEARS])
    bc = stats.linregress(np.log(Qa), np.log(cap)); bs = stats.linregress(np.log(Qa), np.log(sus))
    nrm = YEARS != 1998
    inter[lab] = dict(exp_cap=float(bc.slope), exp_cap_se=float(bc.stderr), exp_sus=float(bs.slope), cv_cap=float(cap.std(ddof=1) / cap.mean()),
                      cv_Q=float(Qa.std(ddof=1) / Qa.mean()), mean_cap=float(cap.mean()), mean_sus=float(sus.mean()), median_sus=float(np.median(sus)),
                      years_cap_gt_sus=int((cap > sus).sum()), mult98_Q=float(Qa[~nrm][0] / Qa[nrm].mean()), mult98_cap=float(cap[~nrm][0] / cap[nrm].mean()),
                      mult98_sus=float(sus[~nrm][0] / sus[nrm].mean()), sus_annual=sus.tolist(), cap_annual=cap.tolist(), Qa=Qa.tolist())
    mon = G.index.month; qd = daily(Q * t4['fQ'], S=t4['S30'], B=max(t4['B_act_med'], 20), d50=D50)
    inter[lab]['share_JanApr'] = float(qd[(mon >= 1) & (mon <= 4)].sum() / qd.sum()); inter[lab]['share_JunSep'] = float(qd[(mon >= 6) & (mon <= 9)].sum() / qd.sum())
    for nm, fac in (('dry-30', 0.7), ('dry+20', 1.2)):
        Qs = Q.copy(); Qs[(mon >= 6) & (mon <= 9)] *= fac
        inter[lab][nm] = float(daily(Qs * t4['fQ'], S=t4['S30'], B=max(t4['B_act_med'], 20), d50=D50).sum() / qd.sum() - 1)
    print('inter', lab, {k: round(v, 3) for k, v in inter[lab].items() if isinstance(v, float)}, flush=True)
out['interannual_T4'] = inter
# ---------- (3) Sobol with four formulas and theta_c (observed discharge)
names = ['slope', 'width', 'D50_surface', 'velocity_factor', 'discharge_factor', 'formula', 'theta_c_factor']
FORM = ['WP', 'R', 'MPM', 'RK']
def run_sobol(t, Q, N, d50_lo=0.02, d50_hi=0.06, forms=FORM):
    prob = dict(num_vars=7, names=names, bounds=[[0.85 * t['S_win_min'], 1.15 * t['S_win_max']], [t['B_act_p25'] * 0.8, t['B_act_p75'] * 1.2],
                [np.log(d50_lo), np.log(d50_hi)], [0.7, 1.0], [0.8, 1.2], [0, 1], [0.75, 1.25]])
    X = saltelli.sample(prob, N, calc_second_order=False); Y = []
    Qr = Q * t['fQ']
    for x in X:
        f = forms[min(int(x[5] * len(forms)), len(forms) - 1)]
        cap = daily(Qr * x[4], S=x[0], B=max(x[1], 15), d50=np.exp(x[2]), f=f, fU=x[3], fc=x[6]).mean() * 86400 * 365.25 / 1e9
        Y.append(np.log(cap + 1e-4))
    Y = np.array(Y); Si = sobol.analyze(prob, Y, calc_second_order=False)
    return dict(names=names, forms=forms, S1=Si['S1'].tolist(), ST=Si['ST'].tolist(), ST_conf=Si['ST_conf'].tolist(),
                p5=float(np.exp(np.percentile(Y, 5))), p50=float(np.exp(np.median(Y))), p95=float(np.exp(np.percentile(Y, 95))))
for code, i in (('T1', 0), ('T4', 3)):
    t = R['reaches'][i]
    out[f'sobol_obs_4formulas_{code}'] = s = run_sobol(t, Q_obs, 1024)
    print(code, '4 formulas', dict(zip(names, np.round(s['ST'], 3))), round(s['p5'], 2), round(s['p50'], 2), round(s['p95'], 2), flush=True)
    out[f'sobol_obs_2formulas_{code}'] = s = run_sobol(t, Q_obs, 512, forms=['WP', 'R'])
    print(code, '2 formulas', dict(zip(names, np.round(s['ST'], 3))), flush=True)
    for lo, hi in ((0.025, 0.050), (0.015, 0.080)):
        k = f'sobol_obs_D50_{int(lo*1000)}_{int(hi*1000)}_{code}'
        out[k] = s = run_sobol(t, Q_obs, 512, lo, hi)
        print(code, k, dict(zip(names, np.round(s['ST'], 3))), flush=True)
    json.dump(out, open('results/res_r1_review.json', 'w'), indent=1)
# ---------- (5) along-river correlations with moving-block bootstrap
P = pd.DataFrame(R['profile'])
rng = np.random.default_rng(20261214)
def block_boot(x, y, L=4, n=5000):
    N = len(x); rs = []
    for _ in range(n):
        starts = rng.integers(0, N - L + 1, int(np.ceil(N / L))); idx = np.concatenate([np.arange(s, s + L) for s in starts])[:N]
        rs.append(stats.spearmanr(x[idx], y[idx])[0])
    return np.percentile(rs, [2.5, 97.5]).tolist()
cw = stats.spearmanr(P.cap, P.B); cs = stats.spearmanr(P.cap, P.S)
ac = np.corrcoef(P.cap[:-1], P.cap[1:])[0, 1]
out['profile_correlations'] = dict(n=int(len(P)), rho_cap_width=float(cw[0]), p_width=float(cw[1]), ci_block_width=block_boot(P.cap.values, P.B.values),
                                   rho_cap_slope=float(cs[0]), p_slope=float(cs[1]), ci_block_slope=block_boot(P.cap.values, P.S.values), lag1_autocorr_cap=float(ac),
                                   n_eff=float(len(P) * (1 - ac) / (1 + ac)))
print('profile', out['profile_correlations'], flush=True)
json.dump(out, open('results/res_r1_review.json', 'w'), indent=1)
