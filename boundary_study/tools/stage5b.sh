#!/bin/bash
# stage5b.sh: the rest of the 2 and 6 hourly runs (stage5 was stopped after four, 2026-12-30 20:55) and the Gulf's plain wall with hourly blended data, which crashed with erf_CB by the MYNN fault at step 4490: all with the fixed program, erf_MX.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX; G() { T=c404/terrain_64.txt; [[ $1 = g_* ]] && T=c404/terrain_64_g.txt; go inputs_c4_$1 run_c4_$1 $T terrain.txt; }
G g_wall_f1; for n in j_wall j_wind g_davies g_wall g_wind; do G ${n}_h2; done; touch t/s5_h2
for c in d j g; do for m in davies wall wind; do G ${c}_${m}_h6; done; done; touch t/s5_h6
