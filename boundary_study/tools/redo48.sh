#!/bin/bash
# redo48.sh <scheme>...: single schemes of r48.sh real, then the table of all.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW; for a in "$@"; do go inputs_${a}_48 run_48_$a smoke_ocean/terrain_3km_96x96_ocean.txt ""; done
tools/py.sh checks/score48.py $(for a in wall_only davies_aug davies_tuned davies_wrf nscbc_hybrid nscbc_modal nscbc_aug nscbc_char nscbc_paper open_outflow; do echo $a=run_48_$a; done) 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'
