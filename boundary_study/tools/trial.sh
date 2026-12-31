#!/bin/bash
# trial.sh: which fix helps?  48 cells, December, 3 h, perfect and hourly moved data, erf_CB.  slow: only the changing part of theta' drives the wall's wind (30 min).  zone: 5 cells, 90 s, only where air comes in.  both.  davin: Davies tuned with the outlet, inflow only, no NSCBC.
cd "$HOME/ERF-port-runs"; S='s/^erf.nscbc = true/erf.nscbc = true\nerf.nscbc_slow_tau = 1800/'; Z='s/^erf.real_width = .*/erf.real_width = 5\nerf.bdy_nudge_factor = 30\nerf.real_bdy_relax_inflow_only = true/'
export BIN=erf_CB; tools/wm.sh slow perfect mv -- "$S"; tools/wm.sh zone perfect mv -- "$Z"; tools/wm.sh both perfect mv -- "$S; $Z"
source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB
for t in perfect mv; do sed "s/^erf.real_bdy_wall_flux_tau = .*/erf.real_bdy_wall_flux_tau = 9.4/; s/^erf.real_width = .*/erf.real_width = 5\nerf.real_bdy_relax_inflow_only = true/; s/^stop_datetime = .*/stop_datetime = \"2020-12-28 04:01:00\"/" decks/inputs_$([ $t = mv ] && echo b3m || echo b3)_davies_tuned > decks/inputs_wm_davin_$t; go inputs_wm_davin_$t run_wm_davin_$t b3/terrain_small.txt terrain.txt; done
tools/py.sh theory/trialscore.py 2>&1 | grep -vE "warn|nvidia"
