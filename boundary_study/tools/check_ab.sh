#!/bin/bash
# check_ab.sh <binary>: 5-minute driving files. Those faded in time must reproduce the hourly run; every scheme must run with the moved
# ones and hydrometeors on, one of them across a change of file. Writes tools/ab_ok if every run finishes.
cd "$HOME/ERF-port-runs"; exec 9>gpu.lock; flock 9; rm -f tools/ab_ok
source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"; need=t/ab_still/plt00200
run ab_still $1 decks/inputs_wall_still max_step=200
for d in davies_aug davies_wrf wall_only open_outflow nscbc_aug nscbc_char; do run ab_$d $1 decks/inputs_${d}_ab max_step=100 erf.plot_per_1=100000; need="$need t/ab_$d/plt00100"; done
run ab_nscbc_paper $1 decks/inputs_nscbc_paper_ab max_step=600 erf.plot_per_1=100000; need="$need t/ab_nscbc_paper/plt00600"
echo "== start pressure, moist files (old)"; py checks/start_pressure.py t/ab_still 200
echo "== start pressure, dry files (new)"; py checks/start_pressure.py t/ab_nscbc_paper 200 | tee t/ab_pressure.txt
grep -q "START PRESSURE PASS" t/ab_pressure.txt && ls -d $need > /dev/null && touch tools/ab_ok && echo "ALL RUNS FINISHED"
flock -u 9
echo "== 5-minute faded files against hourly files (two identical runs differ ~0.2 Pa, 2e-3 K)"; py checks/same.py t/h_wall_only/plt00200 t/ab_still/plt00200 | grep -E 'IDENT|DIFF|pressure|theta|velocity|qv'
echo "== moved files, 600 steps"; py checks/walls.py t/ab_nscbc_paper; grep -a 'Reading weather data' t/ab_nscbc_paper/run.log
