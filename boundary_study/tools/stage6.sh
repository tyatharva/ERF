#!/bin/bash
# stage6.sh: the Gulf with blended driving files, Davies and plain wall, hourly and 3-hourly.  Waits for the GPU between other runs.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB
for h in 1 3; do for m in davies wall; do go inputs_c4_g_${m}_f$h run_c4_g_${m}_f$h c404/terrain_64_g.txt terrain.txt; done; done; touch t/s6_done
