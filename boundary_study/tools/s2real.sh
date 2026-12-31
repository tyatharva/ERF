#!/bin/bash
# s2real.sh: January, 48 cells driven by the CONUS404 files (every 5 min, moved), against radar and those files.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW; S="davies_tuned wall_only nscbc_hybrid davies_aug"
for a in $S; do go inputs_s2real_$a run_s2real_$a storm2/terrain_48.txt terrain.txt; done; tools/py.sh storm2/score_real.py $(for a in $S; do echo $a=run_s2real_$a; done) 2>&1 | grep UTC
