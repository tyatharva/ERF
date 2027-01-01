#!/bin/bash
# slow_test.sh: Carolina summer, characteristic scheme, waves slower than a limit counted as coming in; output every 10 min.  Diagnosis, not scored.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SL; O="erf.plot_per_1=600 max_step=3900"
for v in 0.5 1 2; do go inputs_c4_e6_wind_h1 run_dg_e6_slow_$v c404/terrain_64_e6.txt terrain.txt "$O erf.nscbc_modal_wind_slow=$v"; done
go inputs_c4_e6_loc_h1 run_dg_e6_loc_slow_0.5 c404/terrain_64_e6.txt terrain.txt "$O erf.nscbc_modal_wind_slow=0.5"
go inputs_c4_e6_loc_h1 run_dg_e6_loc c404/terrain_64_e6.txt terrain.txt "$O"
