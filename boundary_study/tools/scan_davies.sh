#!/bin/bash
# scan_davies.sh <width>_<seconds>...: Davies with hourly data, December known-answer test, zone width (cells) and relaxation time at the wall.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW
for a in "$@"; do w=${a%_*}; s=${a#*_}; sed "s/^erf.real_width = .*/erf.real_width = $w/; s/^erf.bdy_nudge_factor = .*/erf.bdy_nudge_factor = $(python3 -c "print($s/3)")/" decks/inputs_b3h_davies_tuned > decks/inputs_b3h_dav_$a; go inputs_b3h_dav_$a run_b3h_dav_$a b3/terrain_small.txt terrain.txt; done
tools/py.sh b3/score2.py run_b3_big hours=3 $(for a in "$@"; do echo w$a=run_b3h_dav_$a; done) 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'
