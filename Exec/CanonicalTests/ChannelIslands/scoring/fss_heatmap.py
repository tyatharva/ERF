#!/usr/bin/env python3
"""FSS heatmap: 3 threshold/neighbourhood rows x 3 verification datasets,
each cell split into ERF Davies (left half) and ERF NSCBC (right half).

FSS is Roberts & Lean (2008): binary-threshold both fields, convolve each with
an n x n uniform kernel to get neighbourhood fractions, then
    FSS = 1 - <(Pf - Po)^2> / (<Pf^2> + <Po^2>)
1 is perfect, 0 is no skill. Reported here as a percentage.

Rows pair a heavier threshold with a larger neighbourhood, which is the standard
convention -- rare events cannot be expected to verify at the grid scale.

Scored over the interior only: the outer 10 cells are the boundary relaxation
band and are excluded from every number in this campaign.
"""
import sys
sys.path.insert(0, '/app/ERF/Exec/CanonicalTests/ChannelIslands/scoring')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import yt
from matplotlib.patches import Rectangle
from scipy.ndimage import uniform_filter
from plt_guard import plotfiles_by_time

yt.set_log_level(50)
NX = NY = 96
BAND = 10
DX_KM = 3.0

# (threshold mm, neighbourhood cells) -- heavier threshold, wider neighbourhood
ROWS = [(1.0, 5), (5.0, 9), (10.0, 15)]
COLS = [('WRF d02', 'ocean_d02_h0_h3.npy'),
        ('MRMS',    'ocean_mrms_h0_h3.npy'),
        ('HRRR',    'ocean_hrrr_h0_h3.npy')]
ARMS = [('ERF Davies', '/app/ERF/run_M_davies'),
        ('ERF NSCBC',  '/app/ERF/run_M_nscbc')]

ii, jj = np.meshgrid(np.arange(NX), np.arange(NY), indexing='ij')
INT = np.minimum.reduce([ii, jj, NX-1-ii, NY-1-jj]) >= BAND


def window(rundir, h0=0, h1=3):
    got = {}
    for p in plotfiles_by_time(rundir):
        ds = yt.load(p)
        h = float(ds.current_time) / 3600.0
        for hr in (h0, h1):
            if abs(h - hr) < 0.03 and hr not in got:
                g = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
                got[hr] = np.asarray(g[('boxlib', 'rain_accum')])[:, :, 0]
    if len(got) < 2:
        raise SystemExit(f'{rundir}: missing h{h0}/h{h1} -- run not finished?')
    return np.maximum(got[h1] - got[h0], 0.0)


def fss(fc, ob, thr, n):
    """Fractions Skill Score over the interior."""
    Pf = uniform_filter((fc >= thr).astype(float), size=n, mode='nearest')
    Po = uniform_filter((ob >= thr).astype(float), size=n, mode='nearest')
    a, b = Pf[INT], Po[INT]
    den = np.mean(a*a) + np.mean(b*b)
    if den == 0:
        return np.nan          # neither field has the event anywhere
    return 1.0 - np.mean((a - b)**2) / den


erf = {name: window(rd) for name, rd in ARMS}
refs = {name: np.load(f'/app/ERF/refs/{fn}') for name, fn in COLS}
OBS = refs['MRMS']

# EVERY score is verified against MRMS. Each column supplies the BASELINE that
# ERF is measured against:
#     value = 100 * ( FSS(ERF_arm, MRMS) / FSS(baseline, MRMS) - 1 )
# so 0 means "matches that model", +20 means "20% more skilful than it".
# The MRMS column's baseline is MRMS itself, FSS = 1 by construction, so that
# column reads as the shortfall from a perfect forecast and is always <= 0.
S = np.full((len(ROWS), len(COLS)*2), np.nan)
RAW = np.full((len(ROWS), len(COLS)*2), np.nan)
print(f'{"threshold / neighbourhood":24s} {"baseline FSS":>13s}   percent gain/loss vs that baseline')
for r, (thr, n) in enumerate(ROWS):
    f_erf = {a: fss(erf[a], OBS, thr, n) for a, _ in ARMS}
    line = []
    for c, (cname, _) in enumerate(COLS):
        base = 1.0 if cname == 'MRMS' else fss(refs[cname], OBS, thr, n)
        for k, (aname, _) in enumerate(ARMS):
            v = f_erf[aname]
            S[r, 2*c + k] = 100.0 * (v / base - 1.0) if base > 0 else np.nan
            RAW[r, 2*c + k] = 100.0 * v
        line.append(f'{cname} base {base*100:5.1f} -> D {S[r,2*c]:+6.1f}% N {S[r,2*c+1]:+6.1f}%')
    lab = f'{thr:g} mm / {n*DX_KM:.0f} km'
    print(f'{lab:24s} ' + ' | '.join(line))
print(f'\nraw FSS(%) of each ERF arm vs MRMS (same in every column, by construction):')
for r, (thr, n) in enumerate(ROWS):
    print(f'  {thr:g} mm / {n*DX_KM:.0f} km : Davies {RAW[r,0]:5.1f}   NSCBC {RAW[r,1]:5.1f}')

fig, ax = plt.subplots(figsize=(9.6, 5.4))
# DIVERGING and centred on zero: the quantity is a signed gain/loss, so the
# colour must say "better" vs "worse" at a glance. A sequential map (turbo)
# would hide the sign change, which is the whole point of the figure.
lim = float(np.nanmax(np.abs(S)))
lim = min(max(lim, 20.0), 100.0)
im = ax.imshow(S, cmap='RdBu_r', vmin=-lim, vmax=lim, aspect='auto')

for r in range(len(ROWS)):
    for c in range(len(COLS)):
        for k in range(2):
            v = S[r, 2*c + k]
            ax.text(2*c + k, r, f'{v:+.0f}%', ha='center', va='center',
                    fontsize=13, fontweight='bold',
                    color='white' if abs(v) > 0.62*lim else 'black')
        # box around the logical cell
        ax.add_patch(Rectangle((2*c - 0.5, r - 0.5), 2, 1, fill=False,
                               edgecolor='white', lw=2.2))
    # thin divider between the two halves
    for c in range(len(COLS)):
        ax.plot([2*c + 0.5, 2*c + 0.5], [r - 0.5, r + 0.5],
                color='white', lw=0.9, alpha=0.85)

ax.set_xticks([2*c + 0.5 for c in range(len(COLS))])
ax.set_xticklabels([c for c, _ in COLS], fontsize=14)
ax.set_xticks(range(len(COLS)*2), minor=True)
ax.set_xticklabels(['Davies', 'NSCBC'] * len(COLS), minor=True, fontsize=9)
ax.tick_params(axis='x', which='minor', pad=20, length=0)
ax.tick_params(axis='x', which='major', length=0)
ax.set_yticks(range(len(ROWS)))
ax.set_yticklabels([f'{t:g} mm\n{n*DX_KM:.0f} km' for t, n in ROWS], fontsize=12)
ax.set_ylim(len(ROWS) - 0.5, -0.5)

cb = fig.colorbar(im, ax=ax, pad=0.02)
cb.set_label('ERF FSS gain / loss vs baseline (%)', fontsize=12)
fig.tight_layout()
fig.savefig('/app/ERF/figs_final/fss_heatmap.png', dpi=200)
print('\nwrote figs_final/fss_heatmap.png')
