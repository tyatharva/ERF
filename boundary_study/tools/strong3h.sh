#!/bin/bash
# strong3h.sh: Davies with the strong zone (10 cells, 7.5 s), 3-hourly data, erf_MX: the seven evaluation cases.  Expectations U1 to U4 in EXPERIMENTS.md, 2026-12-31, written before.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
for n in 1 2 3 4 5 6 7; do go inputs_c4_e${n}_strong_h3 run_c4_e${n}_strong_h3 c404/terrain_64_e$n.txt terrain.txt; done; touch t/strong3h_done
