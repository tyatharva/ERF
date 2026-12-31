#!/bin/bash
# stage5.sh: data every 2 and 6 h, three walls, three cases, after stage4.  Program of the main test.  2 h first (it decides whether the wall or the interval costs more).
cd "$HOME/ERF-port-runs"; until [ -e t/s4_done ] && [ -e decks/inputs_c4_g_wind_h6 ]; do sleep 3; done
source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB
for h in 2 6; do for c in d j g; do T=c404/terrain_64.txt; [ $c = g ] && T=c404/terrain_64_g.txt; for m in davies wall wind; do go inputs_c4_${c}_${m}_h$h run_c4_${c}_${m}_h$h $T terrain.txt; done; done; touch t/s5_h$h; done
