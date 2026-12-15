"""Q1 manuscript - bedload transport capacity of the Santa River (Recuay-La Balsa), 1998-2025.
Inputs: daily discharge at La Balsa transferred from observed discharge at Condorcerro (ANA-SNIRH 211402) with monthly ratios (QFILE; the corrected GloFAS reanalysis is the alternative), reach slopes from
Copernicus GLO-30, active-channel widths from Sentinel-2 (June 2024), surface grain size bounded by the course
sample and eight field samples (Díaz-Salas et al., 2020). Formulas: Wong-Parker (2006), Rickenmann (2001).
Flow resistance: Ferguson (2007) VPE with a velocity factor (0.7-1.0) bracketing the field over-prediction."""
import os
QFILE = os.environ.get('QFILE', 'data/Q_daily_obsbased.csv')  # observed (Condorcerro-based); 'data/Q_bias_corrected_daily.csv' = reanalysis
import numpy as np, json, csv
from scipy.optimize import brentq
from scipy import stats
from SALib.sample import saltelli
from SALib.analyze import sobol
g = 9.81; Rr = 1.65; rho_s = 2650.
rng = np.random.default_rng(20261123)
P = np.load('data/perfil.npz'); d, z90, A, LL = P['d'], P['z'], P['A'], P['ll']
z30 = np.load('results/z30_profile.npy')
W = [o for o in json.load(open('results/res_s2_widths.json')) if o['ok'] and not o['edge']]
wkm = np.array([o['km'] for o in W]); wact = np.array([o['active'] for o in W]); wwet = np.array([o['wet'] for o in W])
rows = list(csv.DictReader(open(QFILE)))
dates = np.array([r['date'] for r in rows]); hy = np.array([int(r['hy']) for r in rows]); Qlb = np.array([float(r['Q_La Balsa']) for r in rows])
iLB = 1432; A_LB = A[iLB]
# ---------- hydraulics / transport (rectangular section, VPE resistance)
def U_vpe(h, S, B, d84, fU):
    R = B * h / (B + 2 * h); r = R / d84
    return fU * np.sqrt(g * R * S) * 6.5 * 2.5 * r / np.sqrt(6.5 ** 2 + 2.5 ** 2 * r ** (5 / 3))
def qb_rate(Q, S, B, d50, f='WP', fU=1.0):
    """bedload capacity, kg/s"""
    S = max(S, 0.001)
    d84, d90, d30 = 1.58 * d50, 1.72 * d50, 0.67 * d50
    h = brentq(lambda h: B * h * U_vpe(h, S, B, d84, fU) - Q, 1e-5, 80)
    R = B * h / (B + 2 * h); U = Q / (B * h); th = R * S / (Rr * d50); Fr = U / np.sqrt(g * h)
    if f == 'WP': phi = 3.97 * max(th - 0.0495, 0) ** 1.5
    else: phi = 3.1 * (d90 / d30) ** 0.2 * np.sqrt(th) * max(th - 0.15 * S ** 0.25, 0) * Fr ** 1.1 / np.sqrt(Rr)
    return phi * np.sqrt(Rr * g * d50 ** 3) * B * rho_s, th
QG = np.logspace(np.log10(1), np.log10(3000), 160)
def rating(S, B, d50, f='WP', fU=1.0):
    return np.array([qb_rate(q, S, B, d50, f, fU)[0] for q in QG])
def daily_cap(Qd, S, B, d50, f='WP', fU=1.0):
    r = rating(S, B, d50, f, fU); return np.interp(np.log(Qd), np.log(QG), r)
def annual_Mt(qbd):  # kg/s daily -> Mt per hydrological year
    return np.array([qbd[hy == y].sum() * 86400 / 1e9 for y in YEARS])
YEARS = np.arange(1998, 2026)
# ---------- reach properties
def slope(zz, a, b):
    m = (d >= a) & (d <= b) & np.isfinite(zz); p, cov = np.polyfit(d[m] * 1000, zz[m], 1, cov=True); return -p[0], np.sqrt(cov[0, 0])
TR = [('T1', 'Ticapampa-Recuay', 50, 66), ('T2', 'Huaraz', 80, 95), ('T3', 'Carhuaz-Mancos', 120, 140), ('T4', 'Caraz-La Balsa', 170, 189.5)]
reach = []
for code, name, a, b in TR:
    S30, se30 = slope(z30, a, b); S90, _ = slope(z90, a, b)
    # local (1 km) slope variability inside the reach
    loc = [slope(z30, k - 0.5, k + 0.5)[0] for k in np.arange(a + 0.5, b - 0.49, 0.5)]
    m = (wkm >= a) & (wkm <= b); m_ = (d >= a) & (d <= b)
    win = [slope(z30, (a + b) / 2 - w / 2, (a + b) / 2 + w / 2)[0] for w in (2, 5, 10, 20)] + [slope(z90, a, b)[0], S30 - 2 * se30, S30 + 2 * se30]
    reach.append(dict(S_win_min=float(min(win)), S_win_max=float(max(win)), code=code, name=name, km0=a, km1=b, A=float(A[m_].mean()), fQ=float(A[m_].mean() / A_LB), S30=S30, S30_se=se30, S90=S90,
                      S_loc_p10=float(np.percentile(loc, 10)), S_loc_p50=float(np.median(loc)), S_loc_p90=float(np.percentile(loc, 90)),
                      B_act_med=float(np.median(wact[m])), B_act_p25=float(np.percentile(wact[m], 25)), B_act_p75=float(np.percentile(wact[m], 75)),
                      B_wet_med=float(np.median(wwet[m])), n_transects=int(m.sum())))
# ---------- reference daily capacity per reach, 1998-2025
D50_ref = 0.0386
for r in reach:
    Qd = Qlb * r['fQ']; B = max(r['B_act_med'], 20.0)
    for f in ('WP', 'R'):
        qbd = daily_cap(Qd, r['S30'], B, D50_ref, f)
        an = annual_Mt(qbd); r[f'annual_{f}'] = an.tolist(); r[f'mean_{f}'] = float(an.mean())
    qbd = daily_cap(Qd, r['S30'], B, D50_ref, 'WP')
    r['frac_days_mobile'] = float((qbd > 1.0).mean())
    # threshold discharge for motion (WP)
    th = np.array([qb_rate(q * r['fQ'], r['S30'], B, D50_ref)[1] for q in QG])
    r['Q_LB_threshold'] = float(np.interp(0.0495, th, QG))
    r['cv_annual_WP'] = float(np.std(r['annual_WP'], ddof=1) / np.mean(r['annual_WP']))
# ---------- interannual response at T4 and comparison with suspended load
t4 = reach[3]
Qa = np.array([Qlb[hy == y].mean() for y in YEARS])
capT4 = np.array(t4['annual_WP'])
b_cap, a_cap, rr, pp, se = stats.linregress(np.log(Qa), np.log(capT4))
H = json.load(open('data/res_b1_hindcast.json' if 'obsbased' in QFILE else 'data/res_b1_hindcast_reanalysis.json'))['La Balsa']
sus = np.array(H['annual_Mt_median'])
b_sus, *_ = stats.linregress(np.log(Qa), np.log(sus))
mor = np.array([float(x['santa_station_load_t']) for x in csv.DictReader(open('data/morera2010_annual_suspended_loads.csv'))]) / 1e6
i98 = list(YEARS).index(1998); i17 = list(YEARS).index(2017)
normal = np.array([y not in (1998, 2017) for y in YEARS])
inter = dict(years=YEARS.tolist(), Qa=Qa.tolist(), cap_T4=capT4.tolist(), sus_hindcast=sus.tolist(),
             exp_cap_Q=b_cap, exp_cap_se=se, r2=rr ** 2, exp_sus_Q=b_sus,
             cv_cap=float(np.std(capT4, ddof=1) / capT4.mean()), cv_Q=float(np.std(Qa, ddof=1) / Qa.mean()),
             cv_morera_measured_2002_2009=float(np.std(mor, ddof=1) / mor.mean()),
             mult_1998_cap=float(capT4[i98] / capT4[normal].mean()), mult_1998_sus=float(sus[i98] / sus[normal].mean()),
             mult_2017_cap=float(capT4[i17] / capT4[normal].mean()), mult_2017_sus=float(sus[i17] / sus[normal].mean()),
             mult_1998_Q=float(Qa[i98] / Qa[normal].mean()), mult_2017_Q=float(Qa[i17] / Qa[normal].mean()))
# ---------- seasonal concentration and dry-season (glacier) scenario at T4
mon = np.array([int(x[5:7]) for x in dates])
qbd = daily_cap(Qlb * t4['fQ'], t4['S30'], max(t4['B_act_med'], 20), D50_ref)
inter['share_JanApr'] = float(qbd[(mon >= 1) & (mon <= 4)].sum() / qbd.sum())
inter['share_JunSep'] = float(qbd[(mon >= 6) & (mon <= 9)].sum() / qbd.sum())
scen = {}
for lab, fac in (('dry-season flow -30%', 0.7), ('dry-season flow +20% (pre-peak)', 1.2)):
    Qs = Qlb.copy(); Qs[(mon >= 6) & (mon <= 9)] *= fac
    scen[lab] = float(daily_cap(Qs * t4['fQ'], t4['S30'], max(t4['B_act_med'], 20), D50_ref).sum() / qbd.sum() - 1)
inter['glacier_scenarios_change_annual_capacity'] = scen
# ---------- global sensitivity (Sobol) of mean annual capacity at T4
Qclim = Qlb * t4['fQ']
# reduce cost: representative year set = all days, but use rating interpolation
problem = dict(num_vars=6, names=['slope', 'width', 'D50_surface', 'velocity_factor', 'discharge_factor', 'formula'],
               bounds=[[0.85 * t4['S_win_min'], 1.15 * t4['S_win_max']], [t4['B_act_p25'] * 0.8, t4['B_act_p75'] * 1.2], [np.log(0.020), np.log(0.060)], [0.7, 1.0], [0.8, 1.2], [0, 1]])
X = saltelli.sample(problem, 1024, calc_second_order=False)
Y = []
for x in X:
    S_, B_, d50_, fU, fQ, ff = x[0], max(x[1], 15), np.exp(x[2]), x[3], x[4], ('WP' if x[5] < 0.5 else 'R')
    Y.append(np.log(daily_cap(Qclim * fQ, S_, B_, d50_, ff, fU).mean() * 86400 * 365.25 / 1e9 + 1e-6))
Y = np.array(Y); Si = sobol.analyze(problem, Y, calc_second_order=False)
sens = dict(names=problem['names'], S1=Si['S1'].tolist(), ST=Si['ST'].tolist(), S1_conf=Si['S1_conf'].tolist(), ST_conf=Si['ST_conf'].tolist(),
            bounds=problem['bounds'], N_eval=int(len(Y)), cap_p5=float(np.exp(np.percentile(Y, 5))), cap_p50=float(np.exp(np.median(Y))), cap_p95=float(np.exp(np.percentile(Y, 95))))
# ---------- continuous profile (2.5 km) with satellite width
prof = []
for k in np.arange(47.5, 188, 2.5):
    S_, _ = slope(z30, k - 5, k + 5); m = (wkm >= k - 2.5) & (wkm <= k + 2.5); mi = int(np.argmin(abs(d - k)))
    B_ = float(np.median(wact[m])) if m.sum() >= 3 else np.nan
    if not np.isfinite(B_): continue
    f = A[mi] / A_LB
    cap = daily_cap(Qlb * f, max(S_, 0.002), max(B_, 15), D50_ref).mean() * 86400 * 365.25 / 1e9
    om = 1000 * g * np.percentile(Qlb, 90) * f * S_ / max(B_, 15)
    prof.append(dict(km=float(k), S=float(S_), B=B_, A=float(A[mi]), cap=float(cap), omega_Q90=float(om)))
out = dict(reaches=reach, interannual=inter, sobol=sens, profile=prof, D50_ref=D50_ref, Q_stats=dict(Q50=float(np.median(Qlb)), Q90=float(np.percentile(Qlb, 90)), Qmax=float(Qlb.max())))
json.dump(out, open('results/res_q1_capacity.json', 'w'), indent=1, default=float)
for r in reach:
    print(r['code'], 'S30 %.4f S90 %.4f Sloc %.4f-%.4f B %.0f (%.0f-%.0f) mean WP %.2f R %.2f Mt/yr  mobile %.2f  Qthr %.0f  CV %.2f' % (
        r['S30'], r['S90'], r['S_loc_p10'], r['S_loc_p90'], r['B_act_med'], r['B_act_p25'], r['B_act_p75'], r['mean_WP'], r['mean_R'], r['frac_days_mobile'], r['Q_LB_threshold'], r['cv_annual_WP']))
print('T4 slope window range', t4['S_win_min'], t4['S_win_max']); print('mean sus hindcast', sus.mean(), 'ratio cap/sus', capT4.mean()/sus.mean())
print({k: (round(v, 3) if isinstance(v, float) else '') for k, v in inter.items() if not isinstance(v, (list, dict))})
print(scen)
print('Sobol', dict(zip(sens['names'], np.round(sens['ST'], 3))), 'S1', np.round(sens['S1'], 3), 'p5/50/95', sens['cap_p5'], sens['cap_p50'], sens['cap_p95'])
# ---------- Sobol at the braided reach T1 (state dependence of width sensitivity)
t1 = reach[0]
problem1 = dict(num_vars=6, names=problem['names'], bounds=[[0.85 * t1['S_win_min'], 1.15 * t1['S_win_max']], [t1['B_act_p25'] * 0.8, t1['B_act_p75'] * 1.2],
                [np.log(0.020), np.log(0.060)], [0.7, 1.0], [0.8, 1.2], [0, 1]])
X1 = saltelli.sample(problem1, 1024, calc_second_order=False); Y1 = []
for x in X1:
    Y1.append(np.log(daily_cap(Qlb * t1['fQ'] * x[4], x[0], x[1], np.exp(x[2]), 'WP' if x[5] < 0.5 else 'R', x[3]).mean() * 86400 * 365.25 / 1e9 + 1e-4))
S1i = sobol.analyze(problem1, np.array(Y1), calc_second_order=False)
out['sobol_T1'] = dict(names=problem1['names'], S1=S1i['S1'].tolist(), ST=S1i['ST'].tolist(), ST_conf=S1i['ST_conf'].tolist(), bounds=problem1['bounds'],
                       cap_p5=float(np.exp(np.percentile(Y1, 5))), cap_p50=float(np.exp(np.median(Y1))), cap_p95=float(np.exp(np.percentile(Y1, 95))))
json.dump(out, open('results/res_q1_capacity.json', 'w'), indent=1, default=float)
print('Sobol T1 ST', dict(zip(problem1['names'], np.round(S1i['ST'], 3))), out['sobol_T1']['cap_p5'], out['sobol_T1']['cap_p50'], out['sobol_T1']['cap_p95'])
