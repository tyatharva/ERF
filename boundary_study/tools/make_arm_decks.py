#!/usr/bin/env python3
"""Write one deck per lateral boundary scheme from the baseline deck; they differ in the keys
listed here and in nothing else.

  make_arm_decks.py <baseline deck> <frames dir> <out dir>
"""
import sys, os
src, frames, out = sys.argv[1:4]
# August's controls, the same in every arm
common = {'erf.use_real_bcs': 'true', 'erf.real_bdy_mass_tau': '60', 'erf.real_bdy_mass_du_max': '2.0',
          'erf.real_bdy_wall_flux_tau': '3600', 'erf.real_bdy_corner_w_clamp': 'true'}
drop = ['erf.custom_binary.lateral_sponge_strength', 'erf.custom_binary.lateral_sponge_length']
davies = lambda width, factor: {'erf.real_width': width, 'erf.bdy_nudge_factor': factor}
nscbc = lambda dens, char, sigma='0.25': {'erf.real_width': 0, 'erf.nscbc': 'true',
        'erf.nscbc_inflow_density': dens, 'erf.nscbc_characteristic_outflow': char, 'erf.nscbc_sigma': sigma}
arms = {'davies_aug': davies(10, 10.0),               # 7.5 s at dt = 0.75
        'davies_wrf': davies(5, 240.0),               # 180 s
        'wall_only': {'erf.real_width': 0},
        'open_outflow': nscbc('false', 'false'),
        'nscbc_aug': nscbc('true', 'false'),
        'nscbc_char': nscbc('true', 'true'),
        'nscbc_paper': {'erf.real_width': 0, 'erf.nscbc': 'true', 'erf.nscbc_ghost_cell': 'true', 'erf.nscbc_sigma': '0.25', 'erf.nscbc_eta': '2.0'}}
base = open(src).read().replace('../frames8/', f'{frames}/').splitlines()
os.makedirs(out, exist_ok=True)
for name, keys in arms.items():
    new = {**common, **keys}
    skip = set(new) | set(drop)
    lines = [l for l in base if l.split('=')[0].strip() not in skip]
    if any(l.startswith('erf.custom_binary.lateral_forcing') for l in lines) is False: raise SystemExit('no lateral_forcing')
    # upstream still wants the sponge keys to be non-negative; they are not used with use_real_bcs
    lines += ['erf.custom_binary.lateral_sponge_strength = 0.0', 'erf.custom_binary.lateral_sponge_length = 30000']
    lines += [f'{k} = {v}' for k, v in new.items()]
    open(f'{out}/inputs_{name}', 'w').write('\n'.join(lines) + '\n')
print(len(arms), 'decks')
