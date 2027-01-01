#!/bin/bash
# thvel_runs.sh: the same-model test with 3-hourly fields moved with the hourly velocities (EXPERIMENTS.md, "7. The same with ERF as the source and the reference"): c404/<day>/Tv3, run_tr_<case>_davies_v3, erf_MX
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
T() { case $1 in d|j) echo c404/terrain_64.txt;; *) echo c404/terrain_64_$1.txt;; esac; }
for c in j d g e1 e2 e3 e4 e5 e6 e7; do until [ -e decks/inputs_tr_${c}_davies_v3 ]; do sleep 2; done; go inputs_tr_${c}_davies_v3 run_tr_${c}_davies_v3 $(T $c) terrain.txt; done; touch t/thvel_done
