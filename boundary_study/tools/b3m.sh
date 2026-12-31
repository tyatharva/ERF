#!/bin/bash
# b3m.sh <scheme>...: the known-answer test with hourly data, the weather moved along between the hours (b3/moved.py).
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW
for a in "$@"; do sed 's#^erf.custom_binary.boundary_data_dir = .*#erf.custom_binary.boundary_data_dir = "../b3/frames_mv"#' decks/inputs_b3_$a > decks/inputs_b3m_$a; go inputs_b3m_$a run_b3m_$a b3/terrain_small.txt terrain.txt; done
tools/py.sh b3/score2.py run_b3_big $(for a in "$@"; do echo $a=run_b3m_$a; done) 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'
