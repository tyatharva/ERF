#!/bin/bash
# check_numbers.sh <binary>: hydrometeor numbers from mass. Off, nothing changes; on, 48 cells, 30 min of the ocean case against off: what falls, what stays, and what the walls bring in.
cd "$HOME/ERF-port-runs"; for i in $(seq 300); do [ -x bin/$1 ] && ! pgrep -f 'tools/build[.]sh' >/dev/null && break; sleep 3; done; [ -x bin/$1 ] || { echo "no binary"; exit 1; }
exec 9>gpu.lock; flock 9; rm -f tools/num_ok; source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"; D=decks/inputs_wall_only_48; N=erf.custom_binary.hydrometeor_numbers
run n_old erf_MO2 $D max_step=100; run n_old2 erf_MO2 $D max_step=100; run n_off $1 $D max_step=100 $N=false
run n_0 $1 $D max_step=2400 erf.plot_per_1=600 $N=false; run n_1 $1 $D max_step=2400 erf.plot_per_1=600 $N=true
run n_hyb $1 decks/inputs_nscbc_hybrid_48 max_step=600 erf.plot_per_1=100000 $N=true
ls -d t/n_{0,1}/plt02400 t/n_hyb/plt00600 >/dev/null && touch tools/num_ok && echo "ALL FINISHED"; flock -u 9
echo "== the same binary twice, then new with it off"; for a in n_old2 n_off; do py checks/same.py t/n_old/plt00100 t/$a/plt00100 | grep -E 'IDENT|DIFF|pressure|theta|qv'; done
py theory/hydronum.py
