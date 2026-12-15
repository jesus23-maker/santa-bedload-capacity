"""Armour test: mean annual bedload capacity at T4 (Caraz-La Balsa) as a function of surface D50,
and the D50 at which capacity equals the mean suspended load at La Balsa (1998-2025)."""
import os
QFILE = os.environ.get('QFILE', 'data/Q_daily_obsbased.csv')  # observed (Condorcerro-based); 'data/Q_bias_corrected_daily.csv' = reanalysis
import numpy as np, json, csv
from scipy.optimize import brentq
g = 9.81; Rr = 1.65
R = json.load(open('results/res_q1_capacity.json')); t = R['reaches'][3]
Q = np.array([float(r['Q_La Balsa']) for r in csv.DictReader(open(QFILE))]) * t['fQ']
def cap(d50, S=t['S30'], B=40.0):
    d84 = 1.58 * d50; QG = np.logspace(0, np.log10(3000), 140); r = []
    for q in QG:
        U = lambda h: (lambda Rh: np.sqrt(g * Rh * S) * 6.5 * 2.5 * (Rh / d84) / np.sqrt(6.5 ** 2 + 2.5 ** 2 * (Rh / d84) ** (5 / 3)))(B * h / (B + 2 * h))
        h = brentq(lambda h: B * h * U(h) - q, 1e-6, 80); Rh = B * h / (B + 2 * h); th = Rh * S / (Rr * d50)
        r.append(3.97 * max(th - 0.0495, 0) ** 1.5 * np.sqrt(Rr * g * d50 ** 3) * B * 2650)
    return np.interp(np.log(Q), np.log(QG), r).mean() * 86400 * 365.25 / 1e9
res = {d: cap(d / 1000) for d in (38.6, 60, 80, 100, 128, 160, 200)}
sus = np.mean(R['interannual']['sus_hindcast'])
ds = np.array(list(res)); cs = np.array(list(res.values()))
d_eq = float(np.exp(np.interp(np.log(sus), np.log(cs[::-1]), np.log(ds[::-1]))))
d_half = float(np.exp(np.interp(np.log(sus / 2), np.log(cs[::-1]), np.log(ds[::-1]))))
json.dump(dict(cap_by_D50=res, D50_equal_sus=d_eq, D50_half_sus=d_half), open('results/res_q1_armour.json', 'w'), indent=1)
print(res, d_eq, d_half)
