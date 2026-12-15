"""Clip Sentinel-2 L2A bands to the Santa River corridor with system GDAL (gdal_translate over /vsicurl)."""
import numpy as np, subprocess, sys, os, json
from pystac_client import Client
from shapely.geometry import Point, shape
from pyproj import Transformer
DATE = sys.argv[1]
P = np.load('data/perfil.npz'); d, LL = P['d'], P['ll']
sel = (d >= 44) & (d <= 191)
c = Client.open('https://earth-search.aws.element84.com/v1')
ZONE = int(sys.argv[2]) if len(sys.argv) > 2 else 18
items = [it for it in c.search(collections=['sentinel-2-l2a'], bbox=[-77.95, -10.22, -77.17, -8.79], datetime=DATE).items() if it.properties.get('mgrs:utm_zone') == ZONE]
tr = Transformer.from_crs('EPSG:4326', f'EPSG:327{ZONE}', always_xy=True)
os.makedirs(f'data/s2/{DATE}', exist_ok=True)
env = dict(os.environ, CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif', GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', GDAL_HTTP_MULTIRANGE='YES')
mp = f'data/s2/{DATE}/meta.json'
meta = json.load(open(mp)) if os.path.exists(mp) else {}
for it in items:
    geom = shape(it.geometry)
    inside = [i for i in np.where(sel)[0] if geom.contains(Point(*LL[i]))]
    if not inside: continue
    X, Y = tr.transform(LL[inside, 0], LL[inside, 1])
    xmin, xmax, ymin, ymax = min(X) - 1500, max(X) + 1500, min(Y) - 1500, max(Y) + 1500
    meta[it.id] = dict(epsg=32700 + ZONE, bounds=[xmin, ymin, xmax, ymax], cloud=it.properties['eo:cloud_cover'], kms=[float(d[inside[0]]), float(d[inside[-1]])])
    for b in ('green', 'nir', 'red', 'swir16', 'scl'):
        out = f'data/s2/{DATE}/{it.id}_{b}.tif'
        if os.path.exists(out): continue
        cmd = ['gdal_translate', '-q', '-projwin', str(xmin), str(ymax), str(xmax), str(ymin), '-co', 'COMPRESS=DEFLATE', '/vsicurl/' + it.assets[b].href, out]
        r = subprocess.run(cmd, env=env, capture_output=True, text=True)
        print(it.id, b, r.returncode, r.stderr[:120], flush=True)
json.dump(meta, open(f'data/s2/{DATE}/meta.json', 'w'), indent=1)
print(meta)
