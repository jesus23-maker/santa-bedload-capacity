"""Field test of flow-resistance equations and channel geometry with the eight Santa River sites of
Díaz-Salas, Guevara-Pérez & Rosales-Cueva (2020, Revista Ingeniería UC 27(3)), Catac–Pariahuanca, dry season.
Also compares the measured water-surface slope with DEM-derived reach slopes (GLO-90 profile and GLO-30)."""
import numpy as np, json, glob
import rasterio
from pyproj import Transformer
g = 9.81; Rr = 1.65
sites = ['PA-01 Catac', 'PA-02 Ticapampa', 'PA-03 Recuay', 'PA-04 Olleros', 'PA-05 Huaraz', 'PA-06 Independencia', 'PA-07 Jangas', 'PA-08 Pariahuanca']
E = np.array([233116, 232155, 231340, 226914, 221892, 221386, 219370, 215570.])
N = np.array([8915258, 8920136, 8922889, 8932961, 8944496, 8950581, 8957413, 8964181.])
zf = np.array([3545, 3460, 3419, 3256, 3042, 2945, 2850, 2743.])
Aw = np.array([52.42, 51.46, 36.95, 98.45, 91.30, 111.65, 159.28, 115.10])
Pw = np.array([158.36, 176.39, 131.01, 263.57, 242.72, 238.03, 364.75, 235.20])
Rh = np.array([0.3310, 0.2917, 0.2820, 0.3735, 0.3762, 0.4691, 0.4367, 0.4894])
S = np.array([0.0045, 0.0035, 0.0075, 0.0019, 0.0043, 0.0037, 0.0018, 0.0032])
Q = np.array([27.724, 31.179, 31.018, 54.290, 71.346, 101.387, 102.944, 110.651])
n_vel = np.array([0.0680, 0.0421, 0.0324, 0.0315, 0.0345, 0.0276, 0.0280, 0.0237])
gsd = {  # d10 d30 d50 d60 d84 d90 (mm)
 'PA-01': [9.651, 18.344, 25.934, 29.681, 41.422, 54.464], 'PA-02': [1.060, 5.418, 13.656, 18.762, 35.293, 44.316],
 'PA-03': [1.586, 10.879, 17.868, 22.615, 35.543, 42.344], 'PA-04': [0.659, 3.545, 8.835, 13.759, 30.529, 35.301],
 'PA-05': [0.904, 5.720, 15.727, 22.436, 48.377, 58.811], 'PA-06': [0.939, 3.145, 6.372, 8.433, 41.340, 54.412],
 'PA-07': [0.491, 2.634, 8.551, 13.137, 33.420, 44.442], 'PA-08': [0.202, 0.734, 3.473, 8.300, 24.170, 29.394]}
G = np.array(list(gsd.values())) / 1000.0
D50, D84, D90 = G[:, 2], G[:, 4], G[:, 5]
U = Q / Aw; h = Aw / Pw  # mean depth (wide sections: ~R)
us = np.sqrt(g * Rh * S)
def U_strickler(R, S, d90): return (d90 ** (1 / 6) / 26) ** -1 * R ** (2 / 3) * S ** 0.5
def U_keulegan(R, S, d84): return np.sqrt(g * R * S) * 2.5 * np.log(11 * R / (3.5 * d84))
def U_bathurst(R, S, d84): return np.sqrt(g * R * S) * (5.62 * np.log10(R / d84) + 4.0)
def U_vpe(R, S, d84):
    r = R / d84; return np.sqrt(g * R * S) * 6.5 * 2.5 * r / np.sqrt(6.5 ** 2 + 2.5 ** 2 * r ** (5 / 3))
res = {'sites': sites, 'U_meas': U.tolist(), 'h_mean': h.tolist(), 'width_wet_approx_m': Pw.tolist(), 'R_over_D84': (Rh / D84).tolist()}
stats = {}
for name, f, dd in [('Manning-Strickler', U_strickler, D90), ('Keulegan', U_keulegan, D84), ('Bathurst1985', U_bathurst, D84), ('Ferguson VPE', U_vpe, D84)]:
    Up = f(Rh, S, dd)
    lr = np.log(Up / U)
    stats[name] = dict(U_pred=Up.round(3).tolist(), ratio=(Up / U).round(2).tolist(), mean_ratio=float(np.exp(lr.mean())),
                       rmse_log=float(np.sqrt((lr ** 2).mean())), within_factor_1_5=int((abs(lr) < np.log(1.5)).sum()))
res['resistance'] = stats
# Shields numbers at the measured (low-flow) state
th50 = Rh * S / (Rr * D50); th84 = Rh * S / (Rr * D84)
res['theta50'] = th50.round(4).tolist(); res['theta84'] = th84.round(4).tolist()
res['theta_course_sample'] = (Rh * S / (Rr * 0.0386)).round(4).tolist()
# DEM slopes at sites
tr = Transformer.from_crs('EPSG:32718', 'EPSG:4326', always_xy=True)
lon, lat = tr.transform(E, N)
P = np.load('data/perfil.npz'); d, z, A, LL = P['d'], P['z'], P['A'], P['ll']
# GLO-30 sampled along the 90 m profile path (min of 5x5 window ~ channel bottom)
dem = [rasterio.open(f) for f in sorted(glob.glob('data/dem/*.tif'))]
def z30(lo, la):
    for ds in dem:
        b = ds.bounds
        if b.left <= lo < b.right and b.bottom <= la < b.top:
            r, c = ds.index(lo, la); w = ds.read(1, window=((r - 2, r + 3), (c - 2, c + 3)))
            return float(w.min())
    return np.nan
z30p = np.array([z30(lo_, la_) for lo_, la_ in LL])
np.save('results/z30_profile.npy', z30p)
def slope(zz, i, half_km):
    m = (d >= d[i] - half_km) & (d <= d[i] + half_km) & np.isfinite(zz)
    return -np.polyfit(d[m] * 1000, zz[m], 1)[0]
rows = []
for k in range(8):
    dist = np.hypot(LL[:, 0] - lon[k], LL[:, 1] - lat[k]); i = int(np.argmin(dist))
    rows.append(dict(site=sites[k], km_profile=float(d[i]), offset_m=float(dist[i] * 111000), A_km2=float(A[i]), z_field=float(zf[k]), z_glo90=float(z[i]), z_glo30=float(z30p[i]),
                     S_field=float(S[k]), S90_10km=float(slope(z, i, 5)), S30_10km=float(slope(z30p, i, 5)), S30_2km=float(slope(z30p, i, 1)), S30_1km=float(slope(z30p, i, 0.5))))
res['dem_slopes'] = rows
json.dump(res, open('results/res_field_sites.json', 'w'), indent=1)
print('U_meas', U.round(2)); print('h', h.round(2)); print('R/D84', (Rh / D84).round(1))
for k, v in stats.items(): print(k, v['ratio'], 'geo-mean', round(v['mean_ratio'], 2), 'rmse_log', round(v['rmse_log'], 3), 'within1.5', v['within_factor_1_5'])
print('theta50', th50.round(3)); print('theta84', th84.round(3)); print('theta course', res['theta_course_sample'])
for r in rows: print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
