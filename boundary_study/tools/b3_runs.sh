#!/bin/bash
# b3_runs.sh <binary>: the known-answer test. The truth (192x128, 4 h 50), its output as driving files from 1 h on, then each scheme at 96 and 48 cells.
cd "$HOME/ERF-port-runs"
go() { # deck, dir, terrain
  exec 9>gpu.lock; flock 9; [ -e $2 ] && { echo "$2 exists"; flock -u 9; return 1; }; mkdir -p $2; cp smoke_ocean/rrtmgp-*.nc $2/; cp $3 $2/terrain.txt; cp decks/$1 $2/inputs; echo "$B $(sha256sum < bin/$B | cut -c1-16)" > $2/binary
  local s=$(date +%s); ERF_EXE=$PWD/bin/$B tools/erf.sh $2 inputs erf.check_per=-1 amr.check_per=-1 $4 > $2/run.log 2>&1; local rc=$?; flock -u 9; echo "$2 exit $rc, $(( $(date +%s)-s )) s, $(grep -a 'ends. TIME' $2/run.log | tail -1 | cut -c1-60)"; return $rc; }
B=$1; go inputs_b3_big run_b3_big b3/terrain_big.txt "$2" || exit 1; [ -n "$2" ] && exit 0
tools/py.sh b3/to_frames.py run_b3_big b3/frames 3600 17400 300 2>&1 | grep -vi warn; mkdir -p b3/sfc1; cp b3/sfc/ERF_IC_2020_12_28_0[1-4]_*.bin b3/sfc1/; [ "$(ls b3/frames | wc -l)" = "$(ls b3/sfc1 | sort | head -47 | wc -l)" ] || echo "frames $(ls b3/frames | wc -l), surface $(ls b3/sfc1 | wc -l)"
for n in 48 96; do for a in wall_only davies_aug davies_wrf nscbc_aug nscbc_modal; do go inputs_b3_${a}_$n run_b3_${a}_$n b3/terrain_small.txt; done; done
tools/py.sh b3/score.py run_b3_big $(for n in 48 96; do for a in wall_only davies_aug davies_wrf nscbc_aug nscbc_modal; do [ -e run_b3_${a}_$n ] && echo ${a}_$n=run_b3_${a}_$n; done; done) 2>&1 | grep -vi warn
