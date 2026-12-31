#!/bin/bash
# repro.sh <program> <tag>: the MYNN spike.  Wind-aware NSCBC, Gulf, to step 2830 (it spiked at 2802 with erf_CB), then tuned Davies, December, 1 h (must stay as it was).  Waits for the GPU between other runs.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=$1
go inputs_c4_g_wind_h1 run_rp_g_wind_$2 c404/terrain_64_g.txt terrain.txt max_step=2830
go inputs_c4_d_davies_h1 run_rp_d_davies_$2 c404/terrain_64.txt terrain.txt max_step=1230
