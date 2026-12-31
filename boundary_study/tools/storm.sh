#!/bin/bash
# storm.sh: (1) 96 cells against radar with every fix, for the rain maps: tuned Davies and plain wall with the 9.4 s wall, NSCBC by modes with 3 cells.
# (2) the storm the driving files do not know of (b3/storm.py): 128 cells with and without it from the same 01:00 file, then the schemes on 48 cells, driven by the truth WITHOUT the storm every 5 min.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW; F='s/^erf.real_bdy_wall_flux_tau = .*/erf.real_bdy_wall_flux_tau = 9.4/'
T96=$(ls run_RN_morr/terrain*.txt)
R96(){ go inputs_96_$1 run_96_$1 $T96 $(basename $T96); }
sed "$F" decks/inputs_rain_morr > decks/inputs_96_wall_fl
sed "$F; s/^erf.real_width = .*/erf.real_width = 5\nerf.bdy_nudge_factor = 30/" decks/inputs_rain_morr > decks/inputs_96_davies_fl
sed 's/^erf.fixed_dt = .*/erf.fixed_dt = 0.75/; s/^erf.rad_freq_in_steps = .*/erf.rad_freq_in_steps = 400/; s/^erf.real_width = .*/erf.real_width = 3\nerf.bdy_nudge_factor = 800.0\nerf.nscbc = true\nerf.nscbc_inflow_density = false\nerf.nscbc_modal = true\nerf.nscbc_modal_cut = 20.0/' decks/inputs_rain_morr > decks/inputs_96_hybrid
R96 davies_fl
for s in plain storm; do sed "s#^erf.custom_binary.init_file = .*#erf.custom_binary.init_file = \"../b3/storm/$s.bin\"#; s/^start_datetime = .*/start_datetime = \"2020-12-28 01:00:00\"/; s/^stop_datetime = .*/stop_datetime = \"2020-12-28 04:01:00\"/" decks/inputs_b3_big > decks/inputs_st_big_$s; go inputs_st_big_$s run_st_big_$s b3/terrain_big.txt terrain.txt; done
D(){ sed "s#^erf.custom_binary.init_file = .*#erf.custom_binary.init_file = \"../b3/storm/$2.bin\"#; $4" decks/inputs_b3_$1 > decks/inputs_st_$3_$2; go inputs_st_$3_$2 run_st_$3_$2 b3/terrain_small.txt terrain.txt; }
for s in plain storm; do D wall_only $s wall; D wall_only $s wall_fl "$F"; done   # without the storm the others are last night's run_b3_*; wall plain checks that
D davies_tuned storm davies_tuned; D davies_aug storm davies_aug; D nscbc_char storm char; D nscbc_hybrid storm hybrid
touch tools/storm_quick
R96 hybrid; R96 wall_fl
D nscbc_modal storm modal
