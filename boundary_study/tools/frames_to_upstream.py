#!/usr/bin/env python3
"""Rewrite this campaign's CONUS404 frames in the layout stock upstream ERF reads.

  frames_to_upstream.py <src pod_data dir> <dst dir> <first> <last>    (YYYY_MM_DD_HH)

3-D frames:  keep the first 8 fields (rho u v w theta qv qc qr); upstream aborts above 8.
Surface:     drop the lat/lon planes, which upstream's reader does not expect, and
             keep 5 fields (SST, 2 fluxes, u*, land mask).
"""
import glob, os, sys
import numpy as np

src, dst, first, last = sys.argv[1:5]
for sub, out, keep, latlon in (('CONUS404Data_3D', '3d', 8, True),
                               ('CONUS404Data_Surface', 'sfc', 5, False)):
    os.makedirs(f'{dst}/{out}', exist_ok=True)
    n = 0
    for f in sorted(glob.glob(f'{src}/{sub}/*.bin')):
        stamp = os.path.basename(f)[len('ERF_IC_'):-len('_00.bin')]
        if not first <= stamp <= last:
            continue
        h = np.fromfile(f, '<i4', 4); a = np.fromfile(f, '<f4', offset=16)
        nx, ny, nz, nd = (int(v) for v in h)
        p, c, v = 2*nx*ny, nx + ny + nz, nx*ny*nz
        assert a.size == p + c + nd*v, f'{f}: unexpected layout'
        with open(f'{dst}/{out}/{os.path.basename(f)}', 'wb') as o:
            np.array([nx, ny, nz, keep], '<i4').tofile(o)
            if latlon:
                a[:p].tofile(o)
            a[p:p + c + keep*v].tofile(o)
        n += 1
    print(sub, n, 'files')
