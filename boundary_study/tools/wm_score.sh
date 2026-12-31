#!/bin/bash
# wm_score.sh <name>: the runs of tools/wm.sh <name> beside last night's: wind and theta against the known answer, rain (CSI, ETS, FB, FSS), the hidden storm. Three jobs at once.
cd "$HOME/ERF-port-runs"; q(){ grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'; }; n=$1; O=score/wm_$n; mkdir -p $O
L(){ local s=$1; shift; for a in "$@"; do [ -e run_$s$a ] && echo ${s}$a=run_$s$a; done; }
W=$(for t in perfect mv hr; do [ -e run_wm_${n}_$t ] && echo WIND_$t=run_wm_${n}_$t; done)
A="$(L b3_ davies_tuned davies_aug wall_only nscbc_modal nscbc_hybrid nscbc_char) $(L b3m_ davies_tuned dfl wall_only flather nscbc_hybrid) $(L b3h_ davies_tuned davies_aug wall_only nscbc_modal nscbc_hybrid nscbc_char)"
tools/py.sh b3/score2.py hours=1,3 run_b3_big $W $A 2>&1 | q > $O/wind.txt &
tools/py.sh score/known.py dec $W $A 2>&1 | q > $O/rain.txt &
tools/py.sh theory/storm_score.py 2>&1 | q > $O/storm.txt &
wait; cat $O/wind.txt; cut -c1-200 $O/rain.txt; cat $O/storm.txt
