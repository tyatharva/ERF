#!/usr/bin/env python3
"""Score any number of ERF runs on the ocean case: one row per run.

  score_arms.py [--refs DIR] [--hours H0 H1] [--save FILE.npz] LABEL=RUNDIR[@FIELD] ...

FIELD is the accumulated TOTAL precipitation. The default, precip_accum, is right for
current ERF. Runs made on the old fork need @rain_accum, which was the total there; in
current ERF rain_accum is rain alone, so using it would make a run look too dry.

Metrics, against MRMS over the interior (outer 10 cells excluded):
  bias, pattern correlation (MRMS and WRF d02), share of cells above 10 mm, and the
  fractions skill score (Roberts and Lean 2008) at 1 mm/15 km, 5 mm/27 km, 10 mm/45 km.
"""
import argparse
import os

import numpy as np
import yt
from scipy.ndimage import uniform_filter

from plt_guard import plotfiles_by_time, reject_if_poisoned

yt.set_log_level(50)
BAND = 10
FSS = [(1.0, 5), (5.0, 9), (10.0, 15)]      # threshold (mm), neighbourhood (3 km cells)


def accumulation(label, rundir, field, h0, h1):
    got = {}
    for p in plotfiles_by_time(rundir):
        ds = yt.load(p)
        h = float(ds.current_time) / 3600.0
        for hr in (h0, h1):
            if abs(h - hr) < 0.02 and hr not in got:
                g = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
                got[hr] = np.asarray(g[('boxlib', field)])[:, :, 0]
                reject_if_poisoned(f'{label} h{hr:g}', p, got[hr])
    missing = [h for h in (h0, h1) if h not in got]
    if missing:
        raise SystemExit(f'{label}: no plotfile at hour {missing} in {rundir}')
    return np.maximum(got[h1] - got[h0], 0.0)


def fss(fc, ob, thr, n, M):
    a, b = (uniform_filter((f >= thr).astype(float), size=n, mode='nearest')[M] for f in (fc, ob))
    den = np.mean(a*a) + np.mean(b*b)
    return 100*(1 - np.mean((a - b)**2)/den) if den > 0 else np.nan


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--refs', default=os.path.expanduser('~/ERF/refs'))
    ap.add_argument('--hours', nargs=2, type=float, default=[0, 3])
    ap.add_argument('--save')
    ap.add_argument('runs', nargs='+')
    o = ap.parse_args()
    h0, h1 = o.hours

    def ref(name):
        return np.load(f'{o.refs}/ocean_{name}_h{h0:g}_h{h1:g}.npy')

    mrms, d02 = ref('mrms'), ref('d02')
    fields = {}
    for r in o.runs:
        label, where = r.split('=', 1)
        rundir, _, field = where.partition('@')
        fields[label] = accumulation(label, rundir, field or 'precip_accum', h0, h1)
    fields['WRF d02'] = d02
    if os.path.exists(f'{o.refs}/ocean_hrrr_h{h0:g}_h{h1:g}.npy'):
        fields['HRRR'] = ref('hrrr')
    fields['MRMS'] = mrms

    i, j = np.indices(mrms.shape)
    edge = np.minimum.reduce([i, j, mrms.shape[0]-1-i, mrms.shape[1]-1-j])
    M = (edge >= BAND) & np.isfinite(mrms) & np.isfinite(d02)
    print(f'hours {h0:g}-{h1:g}, {M.sum()} interior cells, MRMS mean {mrms[M].mean():.3f} mm')
    print(f'{"run":26s} {"bias":>6s} {"corr":>7s} {"c.d02":>7s} {">10mm":>6s} {"FSS1":>6s} {"FSS5":>6s} {"FSS10":>6s}')
    for label, f in fields.items():
        s = [fss(f, mrms, t, n, M) for t, n in FSS]
        print(f'{label:26s} {f[M].mean()/mrms[M].mean():6.2f} {np.corrcoef(f[M], mrms[M])[0,1]:+7.3f} '
              f'{np.corrcoef(f[M], d02[M])[0,1]:+7.3f} {100*(f[M] > 10).mean():5.1f}% '
              + ' '.join(f'{v:6.1f}' for v in s))
    if o.save:
        np.savez(o.save, **fields)


if __name__ == '__main__':
    main()
