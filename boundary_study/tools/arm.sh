#!/bin/bash
# arm.sh <arm> <binary> [run dir]: the full 3 h run of one arm, checked for its end time and scored.
cd "$HOME/ERF-port-runs"; exec 9>gpu.lock; flock 9; [ -e tools/hold ] && { echo "$1 held: see tools/hold"; exit 1; }; grep -qxF "$1 $3" tools/skip 2>/dev/null && { echo "$1 skipped: see tools/skip"; exit 1; }; [ -s tools/use_binary ] && set -- "$1" "$(cat tools/use_binary)" "${@:3}"; R=${3:-run_$1}; [ -e $R ] && { echo "$R exists"; exit 1; }
mkdir -p $R; cp smoke_ocean/{terrain_3km_96x96_ocean.txt,rrtmgp-*.nc} $R/; cp decks/inputs_$1 $R/inputs; echo "$2 $(sha256sum < bin/$2 | cut -c1-16)" > $R/binary
s=$(date +%s); ERF_EXE=$PWD/bin/$2 tools/erf.sh $R inputs erf.v=1 > $R/run.log 2>&1; rc=$?
echo "== $1: exit $rc, $(( $(date +%s)-s )) s, $(grep -a 'ends. TIME' $R/run.log | tail -1 | cut -c1-60)"
[ $rc = 0 ] || grep -aiE 'abort|not finite|NaN' $R/run.log | grep -av '^Testing' | tail -4
grep -a 'mass control' $R/run.log | awk 'NR%9000==2' | cut -d: -f2- | cut -c1-150
flock -u 9
tools/py.sh checks/walls.py $R 2>&1 | grep -vi warn
tools/py.sh ~/ERF-port/Exec/CanonicalTests/ChannelIslands/scoring/score_arms.py "$1=$R" 2>&1 | grep -vi warn
exit $rc
