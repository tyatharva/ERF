#!/bin/bash
# smdiag.sh: the Gulf, tuned Davies, 12 h, with erf_MXdiag: follows MYNN's formula as it was, prints every cell and step where SM > 1.5 and what the fixed formula gives there.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MXdiag
go inputs_c4_g_davies_h1 run_rp_g_davies_diag c404/terrain_64_g.txt terrain.txt
