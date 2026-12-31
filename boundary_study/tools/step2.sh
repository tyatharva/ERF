#!/bin/bash
# step2.sh truth|schemes|noise: the known-answer test over the Channel Islands. Truth: Domain A, 4 h 50. Small: 48 cells from 01:00 with hourly data; control: the whole domain again from the truth's own 01:00 file.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_LD
T() { tools/py.sh b3/score2.py run_landb3_big "$@" 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'; }; S="davies_tuned wall_only davies_aug nscbc_char nscbc_hybrid nscbc_modal"
case $1 in
truth) go inputs_landb3_big run_landb3_big land/terrain_3km_192x96_domA.txt unused.txt || exit 1; tools/py.sh checks/scoreland.py full_wall_only=run_landb3_big 2>&1 | grep -E 'bias|not reach'
  tools/py.sh b3/to_frames_land.py run_landb3_big land/b3/frames land/b3/start_0100.bin 2>&1 | grep -viE 'warn|nvidia|toolkit|docs';;
schemes) go inputs_landb3_control run_landb3_control land/terrain_3km_192x96_domA.txt unused.txt; for a in $S; do go inputs_landb3_$a run_landb3_$a land/terrain_3km_192x96_domA.txt unused.txt; done
  T control=run_landb3_control $(for a in $S; do echo $a=run_landb3_$a; done);;
noise) for s in 1 2; do for a in davies_tuned nscbc_hybrid; do sed "s#land/b3/start_0100.bin#land/b3/seeds/seed$s.bin#" decks/inputs_landb3_$a > decks/inputs_landb3_${a}_s$s; go inputs_landb3_${a}_s$s run_landb3_${a}_s$s land/terrain_3km_192x96_domA.txt unused.txt; done; done
  T $(for a in davies_tuned nscbc_hybrid; do for s in 1 2; do echo ${a}_s$s=run_landb3_${a}_s$s; done; done);;
esac
