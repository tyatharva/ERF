#!/bin/bash
# diag6.sh: why the characteristic wall stopped in Carolina summer. A: again, output every 10 min. B: without the wind in the waves, to 3.2 h.  Not scored.  Waits for the GPU between other runs.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
go inputs_c4_e6_wind_h1 run_dg_e6_wind_A c404/terrain_64_e6.txt terrain.txt "erf.plot_per_1=600"
go inputs_c4_e6_wind_h1 run_dg_e6_modal_B_dt3 c404/terrain_64_e6.txt terrain.txt "erf.plot_per_1=600 max_step=3840 erf.nscbc_modal_wind=false"
# B at 3 s stopped after 61 steps: that form needs a quarter of the step (known from the calibration).  So both at 0.75 s: B to 2.5 h, A to 3.2 h.
go inputs_c4_e6_wind_h1 run_dg_e6_modal_B c404/terrain_64_e6.txt terrain.txt "erf.plot_per_1=600 erf.fixed_dt=0.75 max_step=12120 erf.nscbc_modal_wind=false"
go inputs_c4_e6_wind_h1 run_dg_e6_wind_A075 c404/terrain_64_e6.txt terrain.txt "erf.plot_per_1=600 erf.fixed_dt=0.75 max_step=15480"
