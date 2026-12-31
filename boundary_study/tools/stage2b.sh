#!/bin/bash
# stage2b.sh: "Davies, inflow only" with the outlet, no NSCBC, in place of the combined wall: December and January, hourly and 3-hourly, after the 12 main runs of stage2; then the Gulf's, once that is ready.
cd "$HOME/ERF-port-runs"; until [ -e t/c4_main_done ]; do sleep 1; done
tools/c4.sh d_davin_h1 j_davin_h1 d_davin_h3 j_davin_h3; touch t/c4_davin_done
source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB; go inputs_c4_g_davin_h1 run_c4_g_davin_h1 c404/terrain_64_g.txt terrain.txt
