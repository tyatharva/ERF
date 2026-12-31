#!/bin/bash
# smset.sh: does a runaway of MYNN's SM kick the wind, and from what size?  The Gulf, tuned Davies, 700 steps, erf_MXset: at the cells and steps where the old formula runs away by itself (SM > 1.5), SM is set to 1e3, 1e4, 1e5 (the formula reaches 9e5).  Waits for the GPU.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MXset
for x in 1e3 1e4 1e5; do sed '$a test.smset = '$x decks/inputs_c4_g_davies_h1 > decks/inputs_rp_smset_$x; go inputs_rp_smset_$x run_rp_smset_$x c404/terrain_64_g.txt terrain.txt max_step=700; done
