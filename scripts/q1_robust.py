"""Robustness tests requested in the internal review:
(A) Sobol with the critical Shields number as a separate input (7 inputs) and three formula families (Wong-Parker, Rickenmann, Recking 2013) at T1 and T4;
(B) flow-dependent transport width B(Q) between wetted and active width;
(C) Wilcock-Crowe (2003) mixture model in T1 with the field bulk GSD of sites PA-01..PA-03 (inside T1)."""
import os
QFILE = os.environ.get('QFILE', 'data/Q_daily_obsbased.csv')  # observed (Condorcerro-based); 'data/Q_bias_corrected_daily.csv' = reanalysis
import numpy as np, json, csv
from scipy.optimize import brentq
from SALib.sample import saltelli
from SALib.analyze import sobol
g = 9.81; Rr = 1.65; rho = 1000.; rho_s = 2650.
R = json.load(open('results/res_q1_capacity.json'))
rows = list(csv.DictReader(open(QFILE)))
Q = np.array([float(r['Q_La Balsa']) for r in rows]); hy = np.array([int(r['hy']) for r in rows])
YEARS = np.arange(1998, 2026)
def U_vpe(h, S, B, d84, fU=1.0):
    Rh = B * h / (B + 2 * h); r = Rh / d84
    return fU * np.sqrt(g * Rh * S) * 6.5 * 2.5 * r / np.sqrt(6.5 ** 2 + 2.5 ** 2 * r ** (5 / 3))
def hyd(q, S, B, d84, fU=1.0):
    h = brentq(lambda h: B * h * U_vpe(h, S, B, d84, fU) - q, 1e-6, 80); Rh = B * h / (B + 2 * h); return h, Rh, q / (B * h)
def qb(q, S, B, d50, f='WP', fU=1.0, fc=1.0):
    d84, d90, d30 = 1.58 * d50, 1.72 * d50, 0.67 * d50
    h, Rh, U = hyd(q, S, B, d84, fU); th = Rh * S / (Rr * d50); Fr = U / np.sqrt(g * h)
    if f == 'WP': phi = 3.97 * max(th - 0.0495 * fc, 0) ** 1.5
    elif f == 'R': phi = 3.1 * (d90 / d30) ** 0.2 * np.sqrt(th) * max(th - 0.15 * fc * S ** 0.25, 0) * Fr ** 1.1 / np.sqrt(Rr)
    else:  # Recking (2013): Phi84 = 14 tau84*^2.5 / (1 + (taum*/tau84*)^4), on D84
        t84 = Rh * S / (Rr * d84); tm = fc * (5 * S + 0.06) * (d84 / d50) ** (4.4 * np.sqrt(S) - 1.5)
        return 14 * t84 ** 2.5 / (1 + (tm / t84) ** 4) * np.sqrt(Rr * g * d84 ** 3) * B * rho_s
    return phi * np.sqrt(Rr * g * d50 ** 3) * B * rho_s
QG = np.logspace(0, np.log10(3000), 140)
def mean_annual(fun):
    r = np.array([fun(q) for q in QG]); return lambda Qd: np.interp(np.log(Qd), np.log(QG), r)
out = {}
# ---------- (A) Sobol with theta_c factor
names = ['slope', 'width', 'D50_surface', 'velocity_factor', 'discharge_factor', 'formula', 'theta_c_factor']
# three formula families with equal probability; Meyer-Peter-Mueller omitted because Wong-Parker (2006) is its correction on the same data
FORMS = ['WP', 'R', 'RK']
for code, idx in (('T1', 0), ('T4', 3)):
    t = R['reaches'][idx]
    prob = dict(num_vars=7, names=names, bounds=[[0.85 * t['S_win_min'], 1.15 * t['S_win_max']], [t['B_act_p25'] * 0.8, t['B_act_p75'] * 1.2],
                [np.log(0.02), np.log(0.06)], [0.7, 1.0], [0.8, 1.2], [0, 1], [0.75, 1.25]])
    X = saltelli.sample(prob, 1024, calc_second_order=False); Y = []
    Qr = Q * t['fQ']
    for x in X:
        f = FORMS[min(int(x[5] * len(FORMS)), len(FORMS) - 1)]
        cap = mean_annual(lambda q: qb(q * x[4], x[0], max(x[1], 15), np.exp(x[2]), f, x[3], x[6]))(Qr).mean() * 86400 * 365.25 / 1e9
        Y.append(np.log(cap + 1e-4))
    Si = sobol.analyze(prob, np.array(Y), calc_second_order=False)
    out[f'sobol7_{code}'] = dict(names=names, forms=FORMS, S1=Si['S1'].tolist(), ST=Si['ST'].tolist(), ST_conf=Si['ST_conf'].tolist(),
                                 p5=float(np.exp(np.percentile(Y, 5))), p50=float(np.exp(np.median(Y))), p95=float(np.exp(np.percentile(Y, 95))))
    print(code, dict(zip(names, np.round(Si['ST'], 3))), out[f'sobol7_{code}']['p5'], out[f'sobol7_{code}']['p95'], flush=True)
# ---------- (B) flow-dependent width
bw = {}
for t in R['reaches']:
    Qr = Q * t['fQ']; Bact = max(t['B_act_med'], 20); Bwet = max(t['B_wet_med'], 10); Qfull = np.percentile(Qr, 90)
    ref = mean_annual(lambda q: qb(q, t['S30'], Bact, 0.0386))(Qr).mean()
    var = mean_annual(lambda q: qb(q, t['S30'], Bwet + (Bact - Bwet) * min(1.0, q / Qfull), 0.0386))(Qr).mean()
    bw[t['code']] = dict(B_wet=Bwet, B_act=Bact, ratio=float(var / ref))
out['flow_dependent_width'] = bw; print('B(Q)', bw, flush=True)
# ---------- (C) Wilcock-Crowe with field bulk GSD in T1
gsd = {'PA-01': [9.651, 18.344, 25.934, 29.681, 41.422, 54.464], 'PA-02': [1.060, 5.418, 13.656, 18.762, 35.293, 44.316], 'PA-03': [1.586, 10.879, 17.868, 22.615, 35.543, 42.344]}
P_ = np.array([10, 30, 50, 60, 84, 90])
def fractions(dd):
    lp = np.log2(np.array(dd)); pts_p = np.r_[0, P_, 100]; pts_l = np.r_[lp[0] - 2.0, lp, lp[-1] + 0.6]
    edges = np.arange(np.floor(pts_l[0]), np.ceil(pts_l[-1]) + 0.5, 0.5)
    cdf = np.interp(edges, pts_l, pts_p) / 100; Fi = np.diff(cdf); Di = 2 ** (0.5 * (edges[1:] + edges[:-1])) / 1000
    m = Fi > 0; return Fi[m] / Fi[m].sum(), Di[m]
def wc_rate(q, S, B, Fi, Di, d84):
    h, Rh, U = hyd(q, S, B, d84); tau = rho * g * Rh * S
    Fs = Fi[Di < 0.002].sum(); Dsm = np.exp(np.sum(Fi * np.log(Di)))
    trm = (0.021 + 0.015 * np.exp(-20 * Fs)) * Rr * rho * g * Dsm
    b = 0.67 / (1 + np.exp(1.5 - Di / Dsm)); ph = tau / (trm * (Di / Dsm) ** b)
    Ws = np.where(ph < 1.35, 0.002 * ph ** 7.5, 14 * np.maximum(1 - 0.894 / np.sqrt(ph), 0) ** 4.5)
    return float((Ws * Fi * np.sqrt(tau / rho) ** 3 / (Rr * g)).sum() * B * rho_s), Fs, Dsm
t1 = R['reaches'][0]; Qr = Q * t1['fQ']; B1 = t1['B_act_med']; wcres = {}
for k, dd in gsd.items():
    Fi, Di = fractions(dd); d84 = dd[4] / 1000
    fun = mean_annual(lambda q: wc_rate(q, t1['S30'], B1, Fi, Di, d84)[0])
    cap = fun(Qr).mean() * 86400 * 365.25 / 1e9; _, Fs, Dsm = wc_rate(50, t1['S30'], B1, Fi, Di, d84)
    capWP = mean_annual(lambda q: qb(q, t1['S30'], B1, dd[2] / 1000))(Qr).mean() * 86400 * 365.25 / 1e9
    mob = float((fun(Qr) > 1.0).mean())
    wcres[k] = dict(Fs=float(Fs), Dsm_mm=float(Dsm * 1000), D50_mm=dd[2], cap_WC=float(cap), cap_WP_bulkD50=float(capWP), days_mobile_WC=mob)
out['wilcock_crowe_T1_field'] = wcres; print('WC T1', wcres, flush=True)
json.dump(out, open('results/res_q1_robust.json', 'w'), indent=1)
