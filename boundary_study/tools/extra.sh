#!/bin/bash
# extra.sh: after night.sh: Davies with a zone 6 times too strong (10 cells, 7.5 s; all else as tuned Davies), main cases, hourly data, erf_MX.  The paper's claim on zone strength (pressure hole, dp = rho du W / (3 tau)) rests so far on August's program alone.
cd "$HOME/ERF-port-runs"; until [ -e t/night_done ]; do sleep 5; done; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
for c in d j g; do T=c404/terrain_64.txt; [ $c = g ] && T=c404/terrain_64_g.txt; go inputs_c4_${c}_strong_h1 run_m_${c}_strong_h1 $T terrain.txt; done; touch t/extra_done
