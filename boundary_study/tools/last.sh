#!/bin/bash
# last.sh: after extra.sh: Carolina summer, the characteristic wall without the wind in its waves, step 0.75 s, to 12 h (diag6.sh ran it to 2.5 h, short of the time the other form fails at).  Not scored with the ten cases.
cd "$HOME/ERF-port-runs"; until [ -e t/extra_done ]; do sleep 5; done; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
go inputs_c4_e6_wind_h1 run_dg_e6_modal_12h c404/terrain_64_e6.txt terrain.txt "erf.fixed_dt=0.75 erf.nscbc_modal_wind=false"; touch t/last_done
