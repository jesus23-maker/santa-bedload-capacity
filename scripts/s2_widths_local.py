"""Wetted and active-channel widths of the Santa River from Sentinel-2 L2A, dry season 2024 (1 and 6 June).
Transects every 500 m, 1.4 km long, perpendicular to the smoothed DEM centerline (Copernicus GLO-90 trace).
Water: MNDWI=(B03-B11)/(B03+B11)>0 or NDWI=(B03-B08)/(B03+B08)>0 (clouds/shadows masked with SCL 3,8,9,10).
Active channel: water or unvegetated (NDVI<0.20) pixels lying <=2.5 m above the local water surface (GLO-30),
contiguous with the thread nearest the centerline (gaps up to 20 m bridged).
Wetted width = sum of water pixels inside the active corridor (all threads)."""
import numpy as np, json, glob, sys
DATES = sys.argv[1].split(',') if len(sys.argv) > 1 else ['2024-06-01', '2024-06-06']
OUTF = sys.argv[2] if len(sys.argv) > 2 else 'results/res_s2_widths.json'
import rasterio
from pyproj import Transformer
P = np.load('data/perfil.npz'); d, z, A, LL = P['d'], P['z'], P['A'], P['ll']
tiles = []
for date in DATES:
    meta = json.load(open(f'data/s2/{date}/meta.json'))
    for tid, m in meta.items():
        f = lambda b: f'data/s2/{date}/{tid}_{b}.tif'
        bands = {}
        for b in ('green', 'nir', 'red', 'swir16', 'scl'):
            ds = rasterio.open(f(b)); bands[b] = (ds.read(1).astype(float), ds.transform)
        tiles.append(dict(id=tid, epsg=m['epsg'], bounds=m['bounds'], bands=bands, cloud=m['cloud']))
print([ (t['id'], t['cloud']) for t in tiles])
DEM = [rasterio.open(f) for f in sorted(glob.glob('data/dem/*.tif'))]
DEMA = [ds.read(1) for ds in DEM]
def zline(lons, lats):
    out = np.full(len(lons), np.nan)
    for ds, arr in zip(DEM, DEMA):
        b = ds.bounds; m = (lons >= b.left) & (lons < b.right) & (lats >= b.bottom) & (lats < b.top)
        if m.any():
            r, c = rasterio.transform.rowcol(ds.transform, lons[m], lats[m]); out[m] = arr[np.array(r), np.array(c)]
    return out
def smooth(a, k=9): return np.convolve(np.pad(a, k // 2, mode='edge'), np.ones(k) / k, mode='valid')
def run(mask, k, gap=2):
    lo = k; g = 0
    while lo > 0:
        if mask[lo - 1]: lo -= 1; g = 0
        elif g < gap and lo - 2 >= 0 and mask[lo - 2]: lo -= 2; g += 1
        else: break
    hi = k; g = 0
    while hi < len(mask) - 1:
        if mask[hi + 1]: hi += 1; g = 0
        elif g < gap and hi + 2 < len(mask) and mask[hi + 2]: hi += 2; g += 1
        else: break
    return lo, hi
out = []
for km in np.arange(45, 190.01, 0.5):
    i = int(np.argmin(abs(d - km))); lon, lat = LL[i]
    rec = dict(km=float(km), lon=float(lon), lat=float(lat), A=float(A[i]), ok=False)
    # pick tile: lowest cloud among tiles containing the transect
    best = None
    for t in tiles:
        tr = Transformer.from_crs('EPSG:4326', f"EPSG:{t['epsg']}", always_xy=True)
        x, y = tr.transform(lon, lat); b = t['bounds']
        if b[0] + 800 < x < b[2] - 800 and b[1] + 800 < y < b[3] - 800:
            if best is None or t['cloud'] < best[0]['cloud']: best = (t, tr)
    if best is None: out.append(rec); continue
    t, tr = best; tri = Transformer.from_crs(f"EPSG:{t['epsg']}", 'EPSG:4326', always_xy=True)
    j0, j1 = max(i - 6, 0), min(i + 6, len(d) - 1)
    X, Y = tr.transform(LL[j0:j1 + 1, 0], LL[j0:j1 + 1, 1])
    tx, ty = X[-1] - X[0], Y[-1] - Y[0]; nr = np.hypot(tx, ty); nx, ny = -ty / nr, tx / nr
    x0, y0 = tr.transform(lon, lat)
    s = np.arange(-700, 700.1, 10.0); px, py = x0 + s * nx, y0 + s * ny
    v = {}
    for b, (arr, T) in t['bands'].items():
        r, c = rasterio.transform.rowcol(T, px, py); r = np.clip(r, 0, arr.shape[0] - 1); c = np.clip(c, 0, arr.shape[1] - 1)
        v[b] = arr[r, c]
    G, N, R, S1, SCL = v['green'], v['nir'], v['red'], v['swir16'], v['scl']; e = 1e-6
    mndwi = (G - S1) / (G + S1 + e); ndwi = (G - N) / (G + N + e); ndvi = (N - R) / (N + R + e)
    cloud = np.isin(SCL, [3, 8, 9, 10]) | (G == 0)
    water = ((mndwi > 0) | (ndwi > 0)) & ~cloud
    tl, ta = tri.transform(px, py); zz = zline(np.array(tl), np.array(ta))
    cand = np.where(water & (abs(s) <= 250))[0]
    if cand.size == 0 or cloud[abs(s) <= 250].mean() > 0.3:
        rec['err'] = 'no water near centerline'; out.append(rec); continue
    k0 = cand[np.argmin(abs(s[cand]))]
    zw = zz[k0]
    low = (zz - zw) <= 2.5
    active = (water | ((ndvi < 0.20) & ~cloud)) & low
    alo, ahi = run(active, k0, 2)
    wet = float(water[alo:ahi + 1].sum() * 10.0); act = float((ahi - alo + 1) * 10.0)
    nthreads = int(np.sum(np.diff(water[alo:ahi + 1].astype(int)) == 1) + int(water[alo]))
    rec.update(ok=True, tile=t['id'], wet=wet, active=act, threads=nthreads, edge=bool(alo == 0 or ahi == len(s) - 1), offset_m=float(s[k0]))
    out.append(rec)
json.dump(out, open(OUTF, 'w'), indent=0)
ok = [o for o in out if o['ok'] and not o['edge']]
w = np.array([o['wet'] for o in ok]); a = np.array([o['active'] for o in ok])
print('valid', len(ok), 'of', len(out), 'edge', sum(o.get('edge', False) for o in out))
print('wet median/p10/p90', np.median(w), np.percentile(w, [10, 90]), 'active', np.median(a), np.percentile(a, [10, 90]))
for k0, k1 in [(50, 66), (80, 95), (120, 140), (170, 189.5)]:
    m = [o for o in ok if k0 <= o['km'] <= k1]
    print(k0, k1, len(m), 'wet med', np.median([o['wet'] for o in m]), 'active med', np.median([o['active'] for o in m]), 'threads', np.median([o['threads'] for o in m]))
