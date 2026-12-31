#!/bin/bash
# r48.sh real | try | b3: the schemes on 48 x 48 cells. real: the real case from 00:00, 3 h 10. try: 40 steps of the truth. b3: the truth (128 x 128, 4 h 50),
# its output as driving files from 1 h on, and the schemes against it.  One run at a time (gpu.lock).  The gravity-wave form needs tools/modal_ok.
cd "$HOME/ERF-port-runs"; B=erf_SW; S="wall_only davies_aug davies_wrf nscbc_aug nscbc_char nscbc_paper open_outflow"; [ -e tools/modal_ok ] && S="wall_only davies_aug davies_tuned nscbc_hybrid nscbc_modal nscbc_aug davies_wrf nscbc_char nscbc_paper open_outflow"
go() { # deck, dir, terrain, [option]
  exec 9>gpu.lock; flock 9; [ -e $2 ] && { echo "$2 exists"; flock -u 9; return 1; }; mkdir -p $2; cp smoke_ocean/rrtmgp-*.nc $2/; cp $3 $2/$4; cp decks/$1 $2/inputs; echo "$B $(sha256sum < bin/$B | cut -c1-16)" > $2/binary
  local s=$(date +%s); ERF_EXE=$PWD/bin/$B tools/erf.sh $2 inputs erf.check_per=-1 amr.check_per=-1 $5 > $2/run.log 2>&1; local rc=$?; flock -u 9; echo "$2 exit $rc, $(( $(date +%s)-s )) s, $(grep -a 'ends. TIME' $2/run.log | tail -1 | cut -c1-60)"; [ $rc = 0 ] || grep -aiE 'abort|not finite' $2/run.log | head -3; return $rc; }
case $1 in
real) for a in $S; do go inputs_${a}_48 run_48_$a smoke_ocean/terrain_3km_96x96_ocean.txt ""; done
  tools/py.sh checks/score48.py $(for a in $S; do [ -e run_48_$a/plt00000 ] && echo $a=run_48_$a; done; [ -e run_PG_wall_only ]) 2>&1 | grep -vi warn;;
try) go inputs_b3_big b3_try b3/terrain_big.txt terrain.txt max_step=40;;
b3) [ -e run_b3_big/plt05816 ] || go inputs_b3_big run_b3_big b3/terrain_big.txt terrain.txt || exit 1
  tools/py.sh b3/to_frames.py run_b3_big b3/frames 3600 17400 300 2>&1 | grep -vi warn; [ "$(ls b3/frames | wc -l)" = 47 ] || { echo "driving files incomplete"; exit 1; }; rm -rf b3/sfc1; mkdir -p b3/sfc1; for f in b3/frames/*.bin; do cp b3/sfc/$(basename $f) b3/sfc1/; done
  for a in $S; do go inputs_b3_$a run_b3_$a b3/terrain_small.txt terrain.txt; done
  tools/py.sh b3/score.py run_b3_big $(for a in $S; do [ -e run_b3_$a/plt00000 ] && echo $a=run_b3_$a; done) 2>&1 | grep -vi warn;;
esac
