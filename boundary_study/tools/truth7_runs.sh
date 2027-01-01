#!/bin/bash
# truth7_runs.sh: the same-model test in the seven evaluation cases (EXPERIMENTS.md, 2026-12-31, "4. The same-model test in all ten cases"): for each case ERF on 108 x 108 columns, its files (c404/truth.py), then the 64 x 64 runs: four schemes hourly, both zones 3-hourly.  erf_MX, the characteristic scheme erf_NS
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh)
for c in e1 e2 e3 e4 e5 e6 e7; do
  B=erf_MX; go inputs_tr_${c}_truth run_tr_${c}_truth c404/terrain_108_$c.txt terrain.txt && tools/py.sh c404/truth.py files $c || { echo "$c: larger run or files failed"; continue; }
  for x in davies_h1 strong_h1 wall_h1 slow_h1 davies_h3 strong_h3; do B=erf_MX; [ ${x%_*} = slow ] && B=erf_NS; go inputs_tr_${c}_$x run_tr_${c}_$x c404/terrain_64_$c.txt terrain.txt; done; done
touch t/truth7_done
