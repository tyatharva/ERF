#!/bin/bash
# b3h.sh <scheme>...: the known-answer test with hourly driving data (b3/frames_hr); then the table of all.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW
for a in "$@"; do sed 's#\.\./b3/frames#../b3/frames_hr#g' decks/inputs_b3_$a > decks/inputs_b3h_$a; go inputs_b3h_$a run_b3h_$a b3/terrain_small.txt terrain.txt; done
tools/py.sh b3/score.py run_b3_big $(for a in "$@"; do echo $a=run_b3h_$a; done) 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'
