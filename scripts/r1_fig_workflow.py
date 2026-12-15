"""Study-design flowchart (Fig. 2 of the revised manuscript): data, processing, analyses and outputs."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.set_xlim(0, 100); ax.set_ylim(0, 64); ax.axis('off')
C = dict(data='#e8eef7', proc='#fdf1dc', ana='#e6f2e6', out='#f3e6ef')
def box(x, y, w, h, txt, kind, fs=6.6, bold_first=True):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.3,rounding_size=1.2', fc=C[kind], ec='#555555', lw=0.6))
    lines = txt.split('\n')
    ax.text(x + w / 2, y + h - 1.6, lines[0], ha='center', va='top', fontsize=fs, fontweight='bold' if bold_first else 'normal')
    if len(lines) > 1:
        ax.text(x + w / 2, y + h - 4.4, '\n'.join(lines[1:]), ha='center', va='top', fontsize=fs - 0.6, linespacing=1.25)
def arrow(x0, y0, x1, y1):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle='-|>', lw=0.7, color='#444444', shrinkA=0, shrinkB=0))
# column headers
for x, t in ((12, 'Public data'), (37.5, 'Inputs by reach'), (63, 'Analyses'), (88, 'Outputs')):
    ax.text(x, 62.5, t, ha='center', va='center', fontsize=7.4, fontweight='bold', color='#333333')
# data column
box(1, 49, 22, 11, 'Copernicus DEM\nGLO-30 and GLO-90\nprofile, drainage area', 'data')
box(1, 36, 22, 11, 'Sentinel-2 L2A\n2 dry-season dates (2024)\n291 transects', 'data')
box(1, 22, 22, 12, 'Field and grain size\n8 published sites; course\nsample; D50 20-60 mm', 'data')
box(1, 7, 22, 13, 'Daily discharge 1998-2025\nobserved at Condorcerro\n(ANA 211402) -> La Balsa;\nreanalysis as alternative', 'data')
# inputs column
box(27, 49, 21, 11, 'Reach slope\n2-20 km windows;\nlocal vs reach scale', 'proc')
box(27, 36, 21, 11, 'Active width\nMNDWI/NDWI/NDVI\n+ height above water', 'proc')
box(27, 22, 21, 12, 'Hydraulics\nVPE resistance;\nvelocity factor 0.7-1.0', 'proc')
box(27, 7, 21, 13, 'Daily flow per reach\nscaled by drainage\narea (4 reaches,\n57 profile points)', 'proc')
# analyses column
box(52, 47, 22, 13, 'Daily capacity\nWong-Parker, Rickenmann,\nRecking; profile and\nreaches T1-T4', 'ana')
box(52, 31, 22, 14, 'Sobol sensitivity\n7 inputs incl. formula\nand critical Shields;\nT1 braided, T4 single', 'ana')
box(52, 15, 22, 14, 'Supply test\ncapacity vs suspended\nload (measured and\nhindcast); armour D50', 'ana')
box(52, 1, 22, 12, 'Robustness\nsecond date, B(Q),\nWilcock-Crowe, D50 range,\nblock bootstrap', 'ana')
# outputs
box(78, 45, 21, 15, 'Where capacity is low\nbraided storage reaches\nbelow mining legacies', 'out')
box(78, 26, 21, 16, 'What controls\nuncertainty\nslope vs grain size\nby excess shear', 'out')
box(78, 7, 21, 16, 'Supply-limited river\nimplications for intakes,\nmonitoring and\ndeglaciation', 'out')
for y in (54.5, 41.5, 28, 13.5):
    arrow(23.6, y, 26.4, y)
for y0, y1 in ((54.5, 53.5), (41.5, 50), (28, 48.5), (13.5, 48)):
    arrow(48.6, y0, 51.4, y1)
arrow(48.6, 28, 51.4, 38); arrow(48.6, 13.5, 51.4, 22)
arrow(63, 46.6, 63, 45.4); arrow(63, 30.6, 63, 29.4); arrow(63, 14.6, 63, 13.4)
arrow(74.6, 53.5, 77.4, 52.5); arrow(74.6, 38, 77.4, 34); arrow(74.6, 22, 77.4, 15)
fig.savefig('figures/Fig2_workflow.png', dpi=500, bbox_inches='tight'); fig.savefig('figures/Fig2_workflow.pdf', bbox_inches='tight')
print('ok')
