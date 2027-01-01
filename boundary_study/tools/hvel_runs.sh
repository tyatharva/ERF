#!/bin/bash
# hvel_runs.sh: 3-hourly fields moved with the velocities of the hourly data (EXPERIMENTS.md, "6. 3-hourly fields moved with the velocities of the hourly data"): c404/<day>/v3, run_m_<case>_davies_v3, erf_MX
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
T() { case $1 in d|j) echo c404/terrain_64.txt;; *) echo c404/terrain_64_$1.txt;; esac; }
for c in j d g e1 e2 e3 e4 e5 e6 e7; do [ -e decks/inputs_c4_${c}_davies_v3 ] || tools/py.sh c404/hvel.py $c; go inputs_c4_${c}_davies_v3 run_m_${c}_davies_v3 $(T $c) terrain.txt; done; touch t/hvel_done
