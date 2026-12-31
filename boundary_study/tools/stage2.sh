#!/bin/bash
# stage2.sh: the rest of the approved CONUS404 test, after stage1: January hourly, December and January 3-hourly, two larger boxes, two repeats (theta changed at random at the start).
cd "$HOME/ERF-port-runs"; until grep -q "run_c4_d_comb_h1 e" stage1.out; do sleep 1; done
tools/c4.sh j_davies_h1 j_wall_h1 j_wind_h1 j_comb_h1 d_davies_h3 d_wall_h3 d_wind_h3 d_comb_h3 j_davies_h3 j_wall_h3 j_wind_h3 j_comb_h3
touch t/c4_main_done
tools/c4.sh d_davies_h1_big j_davies_h1_big
source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB
for m in davies wind; do sed 's#^erf.custom_binary.init_file = .*#erf.custom_binary.init_file = "../c404/2020_12_28/seeds/seed1.bin"#' decks/inputs_c4_d_${m}_h1 > decks/inputs_c4_d_${m}_h1_s1; go inputs_c4_d_${m}_h1_s1 run_c4_d_${m}_h1_s1 c404/terrain_64.txt terrain.txt; done
touch t/c4_all_done
