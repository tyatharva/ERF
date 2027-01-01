#!/bin/bash
# calm_runs.sh: the same-model test with blended 3-hourly fields in the three calm cases (EXPERIMENTS.md, "5. Blended 3-hourly fields in the calm cases"): c404/<day>/Tf3, run_tr_<case>_davies_f3
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh)
tools/py.sh c404/tblend.py g e4 e6 || exit 1
for c in g e4 e6; do B=erf_MX; go inputs_tr_${c}_davies_f3 run_tr_${c}_davies_f3 c404/terrain_64_$c.txt terrain.txt; done; touch t/calm_done
