#!/bin/bash
# step34.sh prep|truth|schemes|sizes: the second storm (2021-01-28), known-answer test with hourly data. One truth of 12 h serves the schemes (48 cells, to 11 h) and the box sizes (6 h).
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW; export DAY=2021_01_28; q() { grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'; }
case $1 in
prep) [ "$(ls storm2/raw/3d | wc -l)" = 14 ] || { echo "files missing"; exit 1; }; rm -rf storm2/moved; tools/py.sh storm2/sfc5.py 2>&1 | q; tools/py.sh tools/move_frames.py storm2/raw/3d storm2/raw/sfc5 storm2/moved 0 775 5 --dry 2>&1 | q; tools/py.sh storm2/prep.py 2>&1 | q;;
truth) go inputs_s2_big run_s2_big storm2/terrain_128.txt terrain.txt || exit 1; tools/py.sh b3/to_frames.py run_s2_big storm2/hours 3600 43200 3600 2>&1 | q; tools/py.sh storm2/blend.py 2>&1 | q;;
schemes) for a in davies_tuned wall_only nscbc_hybrid davies_aug; do go inputs_s2_${a}_48 run_s2_${a}_48 storm2/terrain_48.txt terrain.txt; done
  tools/py.sh b3/score2.py hours=1,2,3,6,9,11 run_s2_big $(for a in davies_tuned wall_only nscbc_hybrid davies_aug; do echo $a=run_s2_${a}_48; done) 2>&1 | q;;
sizes) for r in davies_tuned_32 davies_tuned_64 nscbc_hybrid_32; do go inputs_s2_$r run_s2_$r storm2/terrain_${r##*_}.txt terrain.txt; done
  for i in 16 28; do tools/py.sh b3/score2.py inner=$i hours=3,6 run_s2_big $(for r in davies_tuned_32 davies_tuned_48 davies_tuned_64 davies_tuned_96 nscbc_hybrid_32 nscbc_hybrid_48; do echo $r=run_s2_$r; done) 2>&1 | q; done;;
esac
