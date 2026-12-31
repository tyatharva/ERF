#!/bin/bash
# wm3.sh: the wind-aware wall (no zone) in the three tests it had not been in: radar at 96 cells, Channel Islands 3 h, January 11 h. erf_WM, step 3 s, everything else as the gravity-wave runs.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_WM; T96=$(ls run_RN_morr/terrain*.txt)
W='s/^erf.nscbc_modal = true/erf.nscbc_modal = true\nerf.nscbc_modal_wind = true/; s/^erf.fixed_dt = .*/erf.fixed_dt = 3.0/; s/^erf.rad_freq_in_steps = .*/erf.rad_freq_in_steps = 100/; s/^erf.real_width = .*/erf.real_width = 0/; /^erf.bdy_nudge_factor/d'
sed "$W" decks/inputs_96_hybrid > decks/inputs_96_wm; sed "$W" decks/inputs_landb3_nscbc_modal > decks/inputs_landb3_wm; sed "$W" decks/inputs_s2_nscbc_hybrid_48 > decks/inputs_s2_wm_48
go inputs_landb3_wm run_landb3_wm land/terrain_3km_192x96_domA.txt unused.txt
go inputs_96_wm run_96_wm $T96 $(basename $T96)
go inputs_s2_wm_48 run_s2_wm_48 storm2/terrain_48.txt terrain.txt
