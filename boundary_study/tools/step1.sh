#!/bin/bash
# step1.sh: the known-answer test on the ocean with realistic wall data: hourly; hourly and smoothed to 33 km (start file sharp); then the noise with hourly data.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW
T() { tools/py.sh b3/score.py run_b3_big "$@" 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'; }
tools/b3h.sh wall_only davies_aug davies_tuned nscbc_char nscbc_hybrid nscbc_modal
C="wall_only davies_aug davies_tuned nscbc_hybrid"
for a in $C; do sed 's#^erf.custom_binary.boundary_data_dir = .*#erf.custom_binary.boundary_data_dir = "../b3/frames_co"#' decks/inputs_b3_$a > decks/inputs_b3c_$a; go inputs_b3c_$a run_b3c_$a b3/terrain_small.txt terrain.txt; done
echo "== coarse"; T $(for a in $C; do echo $a=run_b3c_$a; done)
tools/noise48.sh b3h wall_only davies_tuned nscbc_hybrid
echo "== noise, hourly"; T $(for a in wall_only davies_tuned nscbc_hybrid; do for s in 1 2 3; do echo ${a}_s$s=run_b3h_${a}_s$s; done; done)
touch tools/done_step1
