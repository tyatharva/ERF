#!/bin/bash
# fair.sh: PARKED, not to be started before it is agreed.  The known-answer tests again with truths whose OWN outer walls are driven by FADED hourly files, which favours fading.  With the tests so far
# (truths driven by moved files) this brackets the gain of moving the weather.  December: truth 12 min + 4 runs of 2 min.  January: truth 30 min + 4 runs of 6 min.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW; F='s/^erf.real_bdy_wall_flux_tau = .*/erf.real_bdy_wall_flux_tau = 9.4/'; q(){ grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'; }
K(){ sed "s#^erf.custom_binary.boundary_data_dir = .*#erf.custom_binary.boundary_data_dir = \"../$2\"#; s#^erf.custom_binary.init_file = .*#erf.custom_binary.init_file = \"../$3\"#; $4" decks/$1; }
dec(){ K inputs_b3_big frames_b3f/3d frames_b3f/3d/ERF_IC_2020_12_28_00_00.bin > decks/inputs_f_dec_big; go inputs_f_dec_big run_f_dec_big b3/terrain_big.txt terrain.txt || return 1
  tools/py.sh b3/to_frames.py run_f_dec_big b3/f_hours 3600 14400 3600 2>&1 | q; tools/py.sh b3/fill.py b3/f_hours 2020_12_28 1 4 b3/f_faded b3/f_moved 2>&1 | q
  for w in faded moved; do for a in davies_tuned wall_only; do K inputs_b3_$a b3/f_$w b3/f_hours/ERF_IC_2020_12_28_01_00.bin "$F; s/^stop_datetime = .*/stop_datetime = \"2020-12-28 04:01:00\"/" > decks/inputs_f_dec_${a}_$w; go inputs_f_dec_${a}_$w run_f_dec_${a}_$w b3/terrain_small.txt terrain.txt; done; done
  tools/py.sh b3/score2.py hours=3 run_f_dec_big $(for w in faded moved; do for a in davies_tuned wall_only; do echo ${a}_$w=run_f_dec_${a}_$w; done; done) 2>&1 | q; }
jan(){ K inputs_s2_big storm2/faded/3d storm2/faded/3d/ERF_IC_2021_01_28_00_00.bin > decks/inputs_f_jan_big; go inputs_f_jan_big run_f_jan_big storm2/terrain_128.txt terrain.txt || return 1
  DAY=2021_01_28 tools/py.sh b3/to_frames.py run_f_jan_big storm2/f_hours 3600 43200 3600 2>&1 | q; tools/py.sh b3/fill.py storm2/f_hours 2021_01_28 1 12 storm2/f_faded storm2/f_moved 2>&1 | q
  for w in faded moved; do for a in davies_tuned wall_only; do K inputs_s2_${a}_48 storm2/f_$w storm2/f_hours/ERF_IC_2021_01_28_01_00.bin "$F" > decks/inputs_f_jan_${a}_$w; go inputs_f_jan_${a}_$w run_f_jan_${a}_$w storm2/terrain_48.txt terrain.txt; done; done
  tools/py.sh b3/score2.py hours=3,6,11 run_f_jan_big $(for w in faded moved; do for a in davies_tuned wall_only; do echo ${a}_$w=run_f_jan_${a}_$w; done; done) 2>&1 | q; }
"${1:?dec or jan}"
