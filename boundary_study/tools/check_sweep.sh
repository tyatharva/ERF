#!/bin/bash
# check_sweep.sh <binary>: the fixes of the sweep of 2026-12-29. (1) mass and force checks of the start; (2) every scheme 600 steps on 48 cells; (3) WSM6 40 steps; (4) one
# hour of wall only with dt 0.75 s, again (the noise), with buoyancy 2 (what the fix does), and with dt 1.5 and 3 s (may the runs be faster?).  Writes tools/sweep_ok.
cd "$HOME/ERF-port-runs"; for i in $(seq 400); do [ -x bin/$1 ] && ! pgrep -f 'tools/build[.]sh' >/dev/null && break; sleep 2; done; [ -x bin/$1 ] || { echo "no binary"; exit 1; }
exec 9>gpu.lock; flock 9; rm -f tools/sweep_ok; source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"; need=""
run s_96 $1 decks/inputs_rain_morr max_step=100
for a in davies_aug davies_wrf davies_tuned open_outflow nscbc_aug nscbc_char nscbc_paper nscbc_modal nscbc_hybrid; do run s_$a $1 decks/inputs_${a}_48 max_step=600 erf.plot_per_1=100000; need="$need t/s_$a/plt00600"; done
run s_wsm6 $1 decks/inputs_rain_wsm6 max_step=40 erf.plot_per_1=100000
D=decks/hour_48; BIN=$1; one() { local n=$1; shift; run $n $BIN $D "$@"; }
one s_h; one s_h2; one s_b2 erf.buoyancy_type=2; one s_dt15 erf.fixed_dt=1.5 erf.rad_freq_in_steps=200; one s_dt3 erf.fixed_dt=3.0 erf.rad_freq_in_steps=100
ls -d $need t/s_96/plt00100 t/s_wsm6/plt00040 > /dev/null && touch tools/sweep_ok && echo "ALL RUNS FINISHED"; flock -u 9
