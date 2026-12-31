#!/bin/bash
# stage1.sh: fade check of method 4 (January, 48 cells, 11 h), then December hourly, four methods.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB
go inputs_s2_zone_48 run_s2_zone_48 storm2/terrain_48.txt terrain.txt
tools/c4.sh d_davies_h1 d_wall_h1 d_wind_h1 d_comb_h1
