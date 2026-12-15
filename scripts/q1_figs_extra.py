"""Supplementary figures, graphical abstract and vector/TIFF exports for the Geomorphology submission."""
import numpy as np, json, glob, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5, 'axes.linewidth': 0.6, 'pdf.fonttype': 42})
OUT = 'figures/'
F = json.load(open('results/res_field_sites.json')); R = json.load(open('results/res_q1_capacity.json'))
RB = json.load(open('results/res_q1_robust.json')); AR = json.load(open('results/res_q1_armour.json'))
# ---- Fig S1: resistance check at field sites
fig, ax = plt.subplots(figsize=(3.5, 3.3))
U = np.array(F['U_meas']); mk = {'Manning-Strickler': 's', 'Keulegan': 'o', 'Bathurst1985': '^', 'Ferguson VPE': 'D'}
for k, m in mk.items():
    ax.scatter(U, F['resistance'][k]['U_pred'], marker=m, s=18, label=f"{k} (×{F['resistance'][k]['mean_ratio']:.2f})")
x = np.array([0.3, 2.5]); ax.plot(x, x, 'k-', lw=0.8); ax.plot(x, 1.5 * x, 'k:', lw=0.6); ax.plot(x, x / 1.5, 'k:', lw=0.6)
ax.set_xlim(0.4, 1.2); ax.set_ylim(0.4, 2.2); ax.set_xlabel('Measured velocity Q/A (m s$^{-1}$)'); ax.set_ylabel('Predicted velocity (m s$^{-1}$)'); ax.legend(fontsize=6.3)
fig.tight_layout(); fig.savefig(OUT + 'FigS1_resistance_field.png', dpi=300); fig.savefig(OUT + 'FigS1_resistance_field.pdf'); plt.close()
# ---- Fig S2: widths June vs July
a = {o['km']: o for o in json.load(open('results/res_s2_widths.json')) if o['ok'] and not o['edge']}
b = {o['km']: o for o in json.load(open('results/res_s2_widths_july.json')) if o['ok'] and not o['edge']}
k = sorted(set(a) & set(b))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1, 1.8]))
ax[0].scatter([a[i]['active'] for i in k], [b[i]['active'] for i in k], s=5, alpha=0.6); ax[0].plot([5, 800], [5, 800], 'k-', lw=0.7)
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('Active width, June 2024 (m)'); ax[0].set_ylabel('Active width, July 2024 (m)'); ax[0].set_title('(a)', loc='left', fontweight='bold')
ax[1].plot(k, [a[i]['active'] for i in k], lw=0.7, label='June 2024'); ax[1].plot(k, [b[i]['active'] for i in k], lw=0.7, label='July 2024')
ax[1].set_yscale('log'); ax[1].set_xlabel('Distance from Conococha (km)'); ax[1].set_ylabel('Active width (m)'); ax[1].legend(fontsize=7); ax[1].set_title('(b)', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(OUT + 'FigS2_widths_two_dates.png', dpi=300); fig.savefig(OUT + 'FigS2_widths_two_dates.pdf'); plt.close()
# ---- Fig S3: armour test at T4
d = np.array([float(x) for x in AR['cap_by_D50']]); c = np.array(list(AR['cap_by_D50'].values()))
sus = np.mean(R['interannual']['sus_hindcast'])
fig, ax = plt.subplots(figsize=(3.5, 3.0))
ax.plot(d, c, 'o-', color='#2c6fbb'); ax.axhline(sus, color='#a0522d', ls='--', lw=1, label='Mean suspended load, La Balsa')
ax.axhline(sus / 2, color='#a0522d', ls=':', lw=1, label='Half the suspended load')
ax.axvspan(20, 60, color='#e67e22', alpha=0.15, label='Surface D50 range sampled')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('Surface D50 (mm)'); ax.set_ylabel('Mean annual capacity, T4 (Mt yr$^{-1}$)'); ax.legend(fontsize=6.3)
fig.tight_layout(); fig.savefig(OUT + 'FigS3_armour_T4.png', dpi=300); fig.savefig(OUT + 'FigS3_armour_T4.pdf'); plt.close()
# ---- Graphical abstract (13 x 5.2 cm at 300 dpi -> 1535 x 614 px; export also at 2x)
fig = plt.figure(figsize=(13 / 2.54 * 2, 5.2 / 2.54 * 2))
ax = fig.add_axes([0.075, 0.14, 0.45, 0.74]); pr = R['profile']
ax.plot([p['km'] for p in pr], [p['cap'] for p in pr], color='#2c6fbb', lw=2.2)
ax.set_yscale('log'); ax.set_xlim(45, 190); ax.set_ylim(0.3, 30)
for kk, lab in ((60, 'braided'), (85, 'braided'), (110, 'braided'), (137.5, 'braided')):
    ax.annotate(lab, xy=(kk, 0.9 if kk == 60 else 1.6), xytext=(kk, 0.42), ha='center', fontsize=9, color='#c0392b', arrowprops=dict(arrowstyle='->', color='#c0392b', lw=1))
ax.text(52, 18, 'Mining legacies\nTicapampa–Recuay', fontsize=8.5, color='0.25')
ax.text(160, 18, 'Cañón del Pato\nintake →', fontsize=8.5, color='0.25')
ax.set_xlabel('Distance along the Santa River (km)', fontsize=10); ax.set_ylabel('Bedload capacity (Mt yr$^{-1}$)', fontsize=10)
ax.set_title('Capacity minima = braided reaches', fontsize=11, fontweight='bold', loc='left')
names = ['Slope', 'Width', 'Grain\nsize + θc', 'Other']
for i, (code, title, colr) in enumerate((('T1', 'Braided reach\n(near threshold)', '#c0392b'), ('T4', 'Single-thread reach\n(high excess shear)', '#2c6fbb'))):
    S = dict(zip(RB[f'sobol7_{code}']['names'], RB[f'sobol7_{code}']['ST']))
    vals = [S['slope'], S['width'], S['D50_surface'] + S['theta_c_factor'], S['velocity_factor'] + S['discharge_factor'] + S['formula']]
    axp = fig.add_axes([0.58 + i * 0.21, 0.14, 0.18, 0.58])
    w, _ = axp.pie(vals, colors=['#8e44ad', '#d4a017', '#e67e22', '#bdc3c7'], startangle=90, wedgeprops=dict(edgecolor='w'))
    axp.set_title(f'{title}', fontsize=9, color=colr, fontweight='bold')
    axp.text(0, -1.35, f"slope {100 * vals[0] / sum(vals):.0f}% · grain+θc {100 * vals[2] / sum(vals):.0f}%", ha='center', fontsize=8)
fig.legend(w, ['Slope', 'Width', 'Surface grain size + critical Shields', 'Resistance, discharge, formula'], loc='upper right', fontsize=8, ncol=2, frameon=False, bbox_to_anchor=(0.995, 1.0))
fig.text(0.58, 0.80, 'What controls capacity uncertainty?', fontsize=10, fontweight='bold')
fig.savefig(OUT + 'Graphical_abstract.png', dpi=300); fig.savefig(OUT + 'Graphical_abstract.pdf'); plt.close()
im = Image.open(OUT + 'Graphical_abstract.png').convert('RGB'); print('GA px', im.size); im.save(OUT + 'Graphical_abstract.tif', compression='tiff_lzw')
# ---- TIFF exports of main figures (500 dpi line/halftone combination)
for f in sorted(glob.glob(OUT + 'Fig[1-4]_*.png')):
    Image.open(f).convert('RGB').save(f.replace('.png', '.tif'), compression='tiff_lzw', dpi=(500, 500))
print('done')
