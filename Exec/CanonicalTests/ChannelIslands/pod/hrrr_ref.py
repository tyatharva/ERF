#!/usr/bin/env python3
"""HRRR 0-3 h APCP -> the ocean-domain grid, same pinned LCC as every other ref.

Uses message step=0-3 directly (the run's own 0-3 h accumulation), so no
differencing is needed. HRRR is ~3 km native against a 3 km target, so plain
bin-averaging leaves holes; anything empty is filled by nearest neighbour from
the binned field, and the hole fraction is reported rather than hidden.
"""
import numpy as np, pygrib, pyproj
from scipy.ndimage import distance_transform_edt

OURS = ("+proj=lcc +lat_1=32.041667 +lat_2=35.208333 +lat_0=33.625000 "
        "+lon_0=-119.250000 +datum=WGS84 +units=m +no_defs")
PROB_LO = (-417000.0, -117000.0)
NX = NY = 96
DX = 3000.0

g = pygrib.open('/app/ERF/hrrr/hrrr.t00z.wrfprsf03.grib2')
m = g[629]
assert m.stepRange == '0-3', f'unexpected step {m.stepRange}'
vals = np.asarray(m.values, dtype=float)
lat, lon = m.latlons()
g.close()
lon = np.where(lon > 180, lon - 360, lon)

tr = pyproj.Transformer.from_crs('EPSG:4326', OURS, always_xy=True)
box = (np.isfinite(vals) & (vals >= 0.0) & (lat > 31.0) & (lat < 38.0)
       & (lon > -126.0) & (lon < -114.0))
x, y = tr.transform(lon[box], lat[box])
v = vals[box]
i = np.floor((x - PROB_LO[0]) / DX).astype(int)
j = np.floor((y - PROB_LO[1]) / DX).astype(int)
ok = (i >= 0) & (i < NX) & (j >= 0) & (j < NY)
s = np.zeros((NX, NY)); c = np.zeros((NX, NY))
np.add.at(s, (i[ok], j[ok]), v[ok])
np.add.at(c, (i[ok], j[ok]), 1.0)

hole = c == 0
print(f'binned coverage {100*(~hole).mean():.1f}%  ({int(hole.sum())} empty cells of {NX*NY})')
out = np.where(c > 0, s / np.maximum(c, 1), np.nan)
if hole.any():
    _, idx = distance_transform_edt(hole, return_distances=True, return_indices=True)
    out = out[idx[0], idx[1]]
    print('  empty cells filled by nearest neighbour')

np.save('/app/ERF/refs/ocean_hrrr_h0_h3.npy', out)
print(f'wrote refs/ocean_hrrr_h0_h3.npy  mean {out.mean():.3f} max {out.max():.2f} mm')
for nm in ('d02', 'mrms'):
    r = np.load(f'/app/ERF/refs/ocean_{nm}_h0_h3.npy')
    ii, jj = np.meshgrid(np.arange(NX), np.arange(NY), indexing='ij')
    M = np.minimum.reduce([ii, jj, NX-1-ii, NY-1-jj]) >= 10
    print(f'  vs {nm:5s}: corr {np.corrcoef(out[M], r[M])[0,1]:+.3f}   '
          f'mean {out[M].mean():.2f} vs {r[M].mean():.2f}')
