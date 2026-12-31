#!/bin/bash
# rain_runs.sh: what makes our rain differ from the UCSB WRF run? 96 cells, wall only, against Morrison with drop numbers and WENO3 (morr): WSM6 as in that run; its
# horizontal mixing; and morr again from a start changed by +-0.01 K (the noise). Usage: rain_runs.sh <arm>... One 40-step trial of each new physics first.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"
exec 9>gpu.lock; flock 9; for a in "$@"; do [ $a = morr -o $a = seed1 ] || run r_$a erf_SW decks/inputs_rain_$a max_step=40 erf.plot_per_1=100000; done; flock -u 9; exec 9>&-
L=""; for a in "$@"; do [ $a = morr -o $a = seed1 ] || [ -e t/r_$a/plt00040 ] || { echo "$a trial failed"; continue; }; tools/arm.sh rain_$a erf_SW run_RN_$a > RN_$a.txt 2>&1; echo "$a exit $?"; L="$L $a=run_RN_$a"; done
tools/py.sh ~/ERF-port/Exec/CanonicalTests/ChannelIslands/scoring/score_arms.py before=run_PG_wall_only $L 2>&1 | grep -viE 'warn|nvidia|toolkit'
tools/py.sh theory/rainwater.py before=run_PG_wall_only $L 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'
