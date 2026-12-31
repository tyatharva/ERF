#!/bin/bash
# stage3.sh: the Gulf case, hourly data, four methods and a larger box, after everything of stage2.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB; until [ -e t/c4_all_done ] && [ -e t/gulf_ready ]; do sleep 2; done
for n in g_davies_h1 g_wall_h1 g_wind_h1 g_comb_h1; do go inputs_c4_$n run_c4_$n c404/terrain_64_g.txt terrain.txt; done; go inputs_c4_g_davies_h1_big run_c4_g_davies_h1_big c404/terrain_96_g.txt terrain.txt
