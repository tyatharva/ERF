#!/bin/bash
# big2.sh: the Gulf's 96 x 96 domain again, tuned Davies, with the MYNN fix (erf_MX); after stage4, before stage5.
cd "$HOME/ERF-port-runs"; until [ -e t/s4_done ]; do sleep .3; done; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
go inputs_c4_g_davies_h1_big run_c4_g_davies_h1_big2 c404/terrain_96_g.txt terrain.txt
