#!/bin/bash
# c4.sh <deck name after inputs_c4_>...: the CONUS404 test, one run after the other, erf_CB.  Names: <d|j>_<davies|wall|wind|comb>_<h1|h3>[_big].
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB
for n in "$@"; do t=c404/terrain_64.txt; [[ $n = *_big ]] && t=c404/terrain_96.txt; go inputs_c4_$n run_c4_$n $t terrain.txt; done
