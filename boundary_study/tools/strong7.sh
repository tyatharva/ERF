#!/bin/bash
# strong7.sh: after last.sh: Davies with the strong zone (10 cells, 7.5 s; all else as tuned Davies), erf_MX: the seven evaluation cases with hourly data, then the three main cases with 3-hourly data.  Expectations S1 to S5 in EXPERIMENTS.md, 2026-12-31, 07:05, written before.
cd "$HOME/ERF-port-runs"; until [ -e t/last_done ]; do sleep 5; done; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
for n in 1 2 3 4 5 6 7; do go inputs_c4_e${n}_strong_h1 run_c4_e${n}_strong_h1 c404/terrain_64_e$n.txt terrain.txt; done
for c in d j g; do T=c404/terrain_64.txt; [ $c = g ] && T=c404/terrain_64_g.txt; go inputs_c4_${c}_strong_h3 run_m_${c}_strong_h3 $T terrain.txt; done; touch t/strong7_done
