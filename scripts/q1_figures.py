"""Figures for the Geomorphology manuscript (bedload capacity, Santa River)."""
import numpy as np, json, glob, csv
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
import rasterio
from rasterio.enums import Resampling
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5, 'axes.linewidth': 0.6})
OUT = 'figures/'; import os; os.makedirs(OUT, exist_ok=True)
R = json.load(open('results/res_q1_capacity.json')); F = json.load(open('results/res_field_sites.json'))
P = np.load('data/perfil.npz'); d, z90, A, LL = P['d'], P['z'], P['A'], P['ll']
z30 = np.load('results/z30_profile.npy')
Wd = [o for o in json.load(open('results/res_s2_widths.json')) if o['ok'] and not o['edge']]
col = {'T1': '#c0392b', 'T2': '#e67e22', 'T3': '#27ae60', 'T4': '#2c6fbb'}
# ---------------- Fig 1: study area
fig, ax = plt.subplots(1, 2, figsize=(7.2, 4.6), gridspec_kw=dict(width_ratios=[1.05, 1]))
mos = []
for f in sorted(glob.glob('data/dem/*.tif')):
    ds = rasterio.open(f); a = ds.read(1, out_shape=(ds.height // 10, ds.width // 10), resampling=Resampling.average); mos.append((ds.bounds, a))
mos.sort(key=lambda x: -x[0].top); arr = np.vstack([m[1] for m in mos]); W_, E_ = mos[0][0].left, mos[0][0].right; N_, S_ = mos[0][0].top, mos[-1][0].bottom
ls = LightSource(azdeg=315, altdeg=40); hs = ls.hillshade(arr, vert_exag=0.05, dx=300, dy=300)
ax[0].imshow(hs, cmap='gray', extent=[W_, E_, S_, N_], alpha=0.9)
im = ax[0].imshow(arr, cmap='terrain', extent=[W_, E_, S_, N_], alpha=0.45, vmin=1000, vmax=6500)
m = (d >= 40) & (d <= 190.5)
ax[0].plot(LL[m, 0], LL[m, 1], color='#1f4e79', lw=1.2)
for r in R['reaches']:
    mm = (d >= r['km0']) & (d <= r['km1']); ax[0].plot(LL[mm, 0], LL[mm, 1], color=col[r['code']], lw=3.2, solid_capstyle='butt')
    ax[0].text(LL[mm, 0].mean() + 0.06, LL[mm, 1].mean(), r['code'], color=col[r['code']], fontweight='bold')
from pyproj import Transformer
tr = Transformer.from_crs('EPSG:32718', 'EPSG:4326', always_xy=True)
E = [233116, 232155, 231340, 226914, 221892, 221386, 219370, 215570.]; Nn = [8915258, 8920136, 8922889, 8932961, 8944496, 8950581, 8957413, 8964181.]
lo, la = tr.transform(E, Nn); ax[0].scatter(lo, la, marker='^', s=22, color='k', zorder=5, label='Field sites (Díaz-Salas et al., 2020)')
ax[0].scatter(*LL[1432], marker='s', s=36, color='w', edgecolor='k', zorder=6, label='La Balsa (Cañón del Pato intake)')
for nm, (x, y) in {'Recuay': (-77.456, -9.722), 'Huaraz': (-77.53, -9.53), 'Carhuaz': (-77.646, -9.282), 'Caraz': (-77.81, -9.048)}.items():
    ax[0].plot(x, y, 'o', ms=3, color='0.2'); ax[0].text(x - 0.03, y, nm, ha='right', fontsize=7)
ax[0].set_xlim(-78.05, -77.1); ax[0].set_ylim(-10.25, -8.7); ax[0].set_xlabel('Longitude (°)'); ax[0].set_ylabel('Latitude (°)')
ax[0].legend(loc='lower left', fontsize=6.5, framealpha=0.9); ax[0].set_title('(a)', loc='left', fontweight='bold')
cb = fig.colorbar(im, ax=ax[0], fraction=0.035, pad=0.02); cb.set_label('Elevation (m a.s.l.)')
# (b) longitudinal profile + slope
ax[1].plot(d, z30, color='0.3', lw=0.8, label='Bed profile (GLO-30)')
ax[1].set_xlim(40, 191); ax[1].set_xlabel('Distance from Conococha (km)'); ax[1].set_ylabel('Elevation (m a.s.l.)')
for r in R['reaches']: ax[1].axvspan(r['km0'], r['km1'], color=col[r['code']], alpha=0.18)
ax2 = ax[1].twinx(); pr = R['profile']
ax2.plot([p['km'] for p in pr], [100 * p['S'] for p in pr], color='#8e44ad', lw=1.1, label='Slope, 10 km window')
for s in F['dem_slopes']:
    ax2.plot(s['km_profile'], 100 * s['S_field'], 'v', color='k', ms=4)
ax2.plot([], [], 'v', color='k', ms=4, label='Local slope at field sites'); ax2.set_ylabel('Slope (%)', color='#8e44ad'); ax2.set_ylim(0, 3)
h1, l1 = ax[1].get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels(); ax[1].legend(h1 + h2, l1 + l2, fontsize=6.5, loc='upper right')
ax[1].set_title('(b)', loc='left', fontweight='bold')
fig.tight_layout(); _n='Fig1_study_area.png'; fig.savefig(OUT + _n, dpi=500); fig.savefig(OUT + _n.replace('.png','.pdf')); plt.close()
# ---------------- Fig 2: widths, grain size, capacity along the river
fig, ax = plt.subplots(3, 1, figsize=(7.2, 6.6), sharex=True)
km = np.array([o['km'] for o in Wd]); act = np.array([o['active'] for o in Wd]); wet = np.array([o['wet'] for o in Wd])
ax[0].scatter(km, act, s=5, color='#d4a017', label='Active channel (Sentinel-2, June 2024)'); ax[0].scatter(km, wet, s=5, color='#2c6fbb', label='Wetted width')
k5 = np.arange(47.5, 188, 2.5); med = [np.median(act[(km >= k - 2.5) & (km <= k + 2.5)]) if ((km >= k - 2.5) & (km <= k + 2.5)).sum() >= 3 else np.nan for k in k5]
ax[0].plot(k5, med, color='#7d5a00', lw=1.2, label='Active, 5 km median')
for s, Pw in zip(F['dem_slopes'], F['width_wet_approx_m']): ax[0].plot(s['km_profile'], Pw, '^', color='k', ms=4)
ax[0].plot([], [], '^', color='k', ms=4, label='Wetted perimeter reported at field sites'); ax[0].set_yscale('log'); ax[0].set_ylabel('Width (m)'); ax[0].legend(fontsize=6.5, ncol=2, loc='upper right'); ax[0].set_ylim(5, 900)
ax[0].set_title('(a)', loc='left', fontweight='bold')
G = [[9.651, 18.344, 25.934, 29.681, 41.422, 54.464], [1.060, 5.418, 13.656, 18.762, 35.293, 44.316], [1.586, 10.879, 17.868, 22.615, 35.543, 42.344], [0.659, 3.545, 8.835, 13.759, 30.529, 35.301],
     [0.904, 5.720, 15.727, 22.436, 48.377, 58.811], [0.939, 3.145, 6.372, 8.433, 41.340, 54.412], [0.491, 2.634, 8.551, 13.137, 33.420, 44.442], [0.202, 0.734, 3.473, 8.300, 24.170, 29.394]]
for s, g in zip(F['dem_slopes'], G):
    ax[1].vlines(s['km_profile'], g[0], g[5], color='0.5', lw=0.8); ax[1].plot(s['km_profile'], g[2], 'o', color='k', ms=4); ax[1].plot(s['km_profile'], g[4], 's', mfc='w', mec='k', ms=4)
ax[1].axhspan(20, 60, color='#e67e22', alpha=0.15, label='Surface D50 sampled in the uncertainty analysis (20–60 mm)')
ax[1].axhline(38.6, color='#e67e22', lw=1, ls='--', label='Course sample D50 = 38.6 mm (reference surface)')
ax[1].plot([], [], 'o', color='k', ms=4, label='Bulk D50, field sites'); ax[1].plot([], [], 's', mfc='w', mec='k', ms=4, label='Bulk D84'); ax[1].set_yscale('log'); ax[1].set_ylabel('Grain size (mm)'); ax[1].legend(fontsize=6.3, ncol=2, loc='lower right')
ax[1].set_title('(b)', loc='left', fontweight='bold')
ax[2].plot([p['km'] for p in pr], [p['cap'] for p in pr], color='#2c6fbb', lw=1.4, label='Mean annual capacity 1998–2025 (Wong–Parker, D50 = 38.6 mm)')
for r in R['reaches']:
    ax[2].axvspan(r['km0'], r['km1'], color=col[r['code']], alpha=0.18); ax[2].text((r['km0'] + r['km1']) / 2, 0.12, r['code'], ha='center', color=col[r['code']], fontweight='bold')
ax[2].axhline(np.mean(R['interannual']['sus_hindcast']), color='k', ls=':', lw=1, label='Mean suspended load at La Balsa, 1998–2025 (hindcast)')
ax[2].set_yscale('log'); ax[2].set_ylabel('Capacity (Mt yr$^{-1}$)'); ax[2].set_xlabel('Distance from Conococha (km)'); ax[2].legend(fontsize=6.5, loc='upper left'); ax[2].set_ylim(0.1, 60)
ax[2].set_title('(c)', loc='left', fontweight='bold'); ax[2].set_xlim(44, 191)
fig.tight_layout(); _n='Fig3_width_grain_capacity.png'; fig.savefig(OUT + _n, dpi=500); fig.savefig(OUT + _n.replace('.png','.pdf')); plt.close()
# ---------------- Fig 3: interannual capacity vs suspended load
I = R['interannual']; yrs = np.array(I['years']); cap = np.array(I['cap_T4']); sus = np.array(I['sus_hindcast']); Qa = np.array(I['Qa'])
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw=dict(width_ratios=[1.6, 1]))
ax[0].bar(yrs - 0.2, cap, 0.4, color='#2c6fbb', label='Bedload capacity, T4')
ax[0].bar(yrs + 0.2, sus, 0.4, color='#a0522d', label='Suspended load, La Balsa (hindcast)')
ax[0].set_ylabel('Mt yr$^{-1}$ (hydrological year)'); ax[0].set_yscale('log'); ax[0].legend(fontsize=6.5, loc='upper right'); ax[0].set_title('(a)', loc='left', fontweight='bold')
ax[0].annotate('1997–98 El Niño', xy=(1998, max(cap[0], sus[0]) * 1.05), xytext=(2002, max(cap.max(), sus.max()) * 1.8), fontsize=7, arrowprops=dict(arrowstyle='->', lw=0.6))
x = np.log(Qa / Qa.mean())
ax[1].scatter(Qa / Qa.mean(), cap / cap.mean(), s=12, color='#2c6fbb', label=f"Capacity: exponent {I['exp_cap_Q']:.2f}")
ax[1].scatter(Qa / Qa.mean(), sus / sus.mean(), s=12, color='#a0522d', label=f"Suspended load: exponent {I['exp_sus_Q']:.2f}")
ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xlabel('Annual discharge / mean'); ax[1].set_ylabel('Annual flux / mean'); ax[1].legend(fontsize=6.5); ax[1].set_title('(b)', loc='left', fontweight='bold')
fig.tight_layout(); _n='Fig4_interannual.png'; fig.savefig(OUT + _n, dpi=500); fig.savefig(OUT + _n.replace('.png','.pdf')); plt.close()
# ---------------- Fig 4: Sobol + reach Monte Carlo summary
Sb = R['sobol']
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
RB = json.load(open('results/res_q1_robust.json'))
nm = ['Slope', 'Width', 'Surface D50', 'Resistance', 'Discharge', 'Formula', 'Critical θ']; xx = np.arange(7)
S1T = RB['sobol7_T1']; S4T = RB['sobol7_T4']
ax[0].bar(xx - 0.18, S1T['ST'], 0.36, yerr=S1T['ST_conf'], color=col['T1'], label='T1 braided (near threshold)', capsize=2)
ax[0].bar(xx + 0.18, S4T['ST'], 0.36, yerr=S4T['ST_conf'], color=col['T4'], label='T4 single-thread (high excess shear)', capsize=2)
ax[0].set_xticks(xx); ax[0].set_xticklabels(nm, rotation=30, ha='right'); ax[0].set_ylabel('Total Sobol index (ST)'); ax[0].legend(fontsize=6.5); ax[0].set_title('(a) Log mean annual capacity', loc='left', fontweight='bold', fontsize=8)
rr = R['reaches']; codes = [r['code'] for r in rr]
ax[1].bar(codes, [r['mean_WP'] for r in rr], color=[col[c] for c in codes], alpha=0.85)
for i, r in enumerate(rr): ax[1].text(i, r['mean_WP'] * 1.08, f"{100 * r['frac_days_mobile']:.0f}% days\nmobile", ha='center', fontsize=6.5)
ax[1].set_ylabel('Mean annual capacity (Mt yr$^{-1}$)'); ax[1].set_ylim(0, max(r['mean_WP'] for r in rr) * 1.35); ax[1].set_title('(b) Reaches, 1998–2025', loc='left', fontweight='bold', fontsize=8)
fig.tight_layout(); _n='Fig5_sensitivity_reaches.png'; fig.savefig(OUT + _n, dpi=500); fig.savefig(OUT + _n.replace('.png','.pdf')); plt.close()
print('ok')
