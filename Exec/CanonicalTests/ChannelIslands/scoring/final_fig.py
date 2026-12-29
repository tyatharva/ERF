#!/usr/bin/env python3
"""Presentation figures: 3 h accumulated precipitation, ERF vs nested WRF vs MRMS.

Deliberately spare: panel titles only, one shared horizontal turbo colorbar,
no axes, no ticks, no annotation. Every panel is the SAME grid on the SAME
0-20 mm scale, so the comparison is read straight off the colour.

  fig 1  erf_vs_wrf_3h_precip.png   ERF Davies | Nested WRF
  fig 2  four_panel_3h_precip.png   Davies, NSCBC / Nested WRF, MRMS
"""
import os, sys
sys.path.insert(0, '/app/ERF/Exec/CanonicalTests/ChannelIslands/scoring')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import yt
from plt_guard import plotfiles_by_time, reject_if_poisoned

yt.set_log_level(50)
VMIN, VMAX = 0.0, 20.0
CBLABEL = '3-hour accumulated precipitation (mm)'
# Outer 10 cells = the lateral relaxation band. It is NOT part of the forecast
# and is excluded from every skill number in this campaign; Davies piles up to
# 123 mm there (6x the colour scale, 7.4% of its panel saturated), which buries
# the interior comparison. CROP=1 shows only the scored interior.
CROP = int(os.environ.get('CROP', '0'))
SUF = '_interior' if CROP else ''
B = 10


def erf_window(rundir, h0=0, h1=3):
    got = {}
    for p in plotfiles_by_time(rundir):
        ds = yt.load(p)
        h = float(ds.current_time) / 3600.0
        for hr in (h0, h1):
            if abs(h - hr) < 0.03 and hr not in got:
                g = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
                ra = np.asarray(g[('boxlib', 'rain_accum')])[:, :, 0]
                reject_if_poisoned(f'h{hr:g}', p, ra)
                got[hr] = ra
    if len(got) < 2:
        raise SystemExit(f'{rundir}: missing h{h0} or h{h1}')
    return np.maximum(got[h1] - got[h0], 0.0)


def panel(a, arr, title, fs):
    if CROP:
        arr = arr[B:-B, B:-B]
    im = a.pcolormesh(np.ma.masked_invalid(arr).T, cmap='turbo',
                      vmin=VMIN, vmax=VMAX, shading='auto')
    a.set_title(title, fontsize=fs, pad=10)
    a.set_aspect('equal')
    a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values():
        s.set_linewidth(0.8)
    return im


davies = erf_window('/app/ERF/run_M_davies')
nscbc  = erf_window('/app/ERF/run_M_nscbc')
wrf    = np.load('/app/ERF/refs/ocean_d02_h0_h3.npy')
mrms   = np.load('/app/ERF/refs/ocean_mrms_h0_h3.npy')

# ------------------------------------------------------------------ figure 1
fig, ax = plt.subplots(1, 2, figsize=(11.0, 5.9))
for a, arr, t in ((ax[0], davies, 'No-Nest ERF'), (ax[1], wrf, 'Nested WRF')):
    im = panel(a, arr, t, 17)
fig.subplots_adjust(left=0.03, right=0.97, top=0.93, bottom=0.16, wspace=0.06)
cax = fig.add_axes([0.22, 0.085, 0.56, 0.032])
cb = fig.colorbar(im, cax=cax, orientation='horizontal')
cb.set_label(CBLABEL, fontsize=13, labelpad=7)
cb.set_ticks([0, 5, 10, 15, 20]); cb.ax.tick_params(labelsize=11)
fig.savefig('/app/ERF/figs_final/erf_vs_wrf_3h_precip%s.png'%SUF+'', dpi=200)
print('wrote figs_final/erf_vs_wrf_3h_precip%s.png'%SUF+'  (ERF Davies | Nested WRF)')

# ------------------------------------------------------------------ figure 2
fig, ax = plt.subplots(2, 2, figsize=(10.4, 10.9))
for a, arr, t in ((ax[0, 0], davies, 'ERF Davies'),
                  (ax[0, 1], nscbc,  'ERF NSCBC'),
                  (ax[1, 0], wrf,    'Nested WRF'),
                  (ax[1, 1], mrms,   'MRMS')):
    im = panel(a, arr, t, 17)
fig.subplots_adjust(left=0.03, right=0.97, top=0.955, bottom=0.10,
                    wspace=0.06, hspace=0.10)
cax = fig.add_axes([0.22, 0.048, 0.56, 0.018])
cb = fig.colorbar(im, cax=cax, orientation='horizontal')
cb.set_label(CBLABEL, fontsize=13, labelpad=7)
cb.set_ticks([0, 5, 10, 15, 20]); cb.ax.tick_params(labelsize=11)
fig.savefig('/app/ERF/figs_final/four_panel_3h_precip%s.png'%SUF+'', dpi=200)
print('wrote figs_final/four_panel_3h_precip%s.png'%SUF+'  (Davies, NSCBC / WRF, MRMS)')


# ------------------------------------------------------------------ figure 3
# ERF NSCBC against HRRR, the operational 3 km model -- same grid, same scale,
# same 0-3 h window. HRRR is a like-for-like resolution comparison in a way
# nested WRF is not, so this is the fairer of the two operational contrasts.
hrrr = np.load('/app/ERF/refs/ocean_hrrr_h0_h3.npy')
fig, ax = plt.subplots(1, 2, figsize=(11.0, 5.9))
for a, arr, t in ((ax[0], nscbc, 'No-Nest ERF'), (ax[1], hrrr, 'HRRR')):
    im = panel(a, arr, t, 17)
fig.subplots_adjust(left=0.03, right=0.97, top=0.93, bottom=0.16, wspace=0.06)
cax = fig.add_axes([0.22, 0.085, 0.56, 0.032])
cb = fig.colorbar(im, cax=cax, orientation='horizontal')
cb.set_label(CBLABEL, fontsize=13, labelpad=7)
cb.set_ticks([0, 5, 10, 15, 20]); cb.ax.tick_params(labelsize=11)
fig.savefig('/app/ERF/figs_final/erf_vs_hrrr_3h_precip%s.png' % SUF, dpi=200)
print('wrote figs_final/erf_vs_hrrr_3h_precip%s.png  (ERF NSCBC | HRRR)' % SUF)

print(f'\n{"field":12s} {"min":>6s} {"max":>7s} {"mean":>7s}  clipped by the 20 mm cap')
for nm, a in (('ERF Davies', davies), ('ERF NSCBC', nscbc),
              ('Nested WRF', wrf), ('MRMS', mrms), ('HRRR', hrrr)):
    v = a[B:-B, B:-B] if CROP else a
    print(f'{nm:12s} {v.min():6.2f} {v.max():7.2f} {v.mean():7.2f}  {100*(v>VMAX).mean():.2f}%')
