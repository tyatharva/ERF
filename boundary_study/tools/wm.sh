#!/bin/bash
# wm.sh <name> <storm|mv|hr|perfect>... [-- 'sed script']: the wind-aware wall (erf.nscbc_modal_wind) in last night's December tests, 48 cells, 3 h, step 3 s, binary erf_WM, then its scores beside the others'.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=${BIN:-erf_WM}; n=$1; shift
K(){ sed "s/^erf.nscbc_modal = true/erf.nscbc_modal = true\nerf.nscbc_modal_wind = true/; s/^erf.fixed_dt = .*/erf.fixed_dt = 3.0/; s/^erf.rad_freq_in_steps = .*/erf.rad_freq_in_steps = 100/; s/^stop_datetime = .*/stop_datetime = \"2020-12-28 04:01:00\"/; $1; $X" decks/inputs_b3_nscbc_modal; }
T=(); while [ $# -gt 0 ]; do [ "$1" = -- ] && { X=$2; break; }; T+=($1); shift; done
for t in "${T[@]}"; do case $t in perfect) s='';; hr) s='s#\.\./b3/frames#../b3/frames_hr#g';; mv) s='s#^erf.custom_binary.boundary_data_dir = .*#erf.custom_binary.boundary_data_dir = "../b3/frames_mv"#';; storm) s='s#^erf.custom_binary.init_file = .*#erf.custom_binary.init_file = "../b3/storm/storm.bin"#';; esac
  K "$s" > decks/inputs_wm_${n}_$t; go inputs_wm_${n}_$t run_wm_${n}_$t b3/terrain_small.txt terrain.txt; done
