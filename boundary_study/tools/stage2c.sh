#!/bin/bash
# stage2c.sh: full Davies (density relaxed, no outlet; erf_FD) in the CONUS404 test: December and January, hourly and 3-hourly; then the Gulf, hourly.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_FD
for n in d_dfull_h1 j_dfull_h1 d_dfull_h3 j_dfull_h3; do go inputs_c4_$n run_c4_$n c404/terrain_64.txt terrain.txt; done; touch t/c4_dfull_done
go inputs_c4_g_dfull_h1 run_c4_g_dfull_h1 c404/terrain_64_g.txt terrain.txt
