#!/bin/bash
# check_modal.sh <binary>: the gravity-wave NSCBC. Off, nothing changes; the wave speeds are those of theory/modes2.py; one grid gives what
# split grids give; the wall wind is the one the formula gives (checks/modal_wall.py); 600 steps stay clean.  Writes tools/modal_ok.
cd "$HOME/ERF-port-runs"; for i in $(seq 200); do pgrep -f "tools/build[.]sh" >/dev/null || break; sleep 3; done; [ -x bin/$1 ] || { echo "no binary $1"; exit 1; }; exec 9>gpu.lock; flock 9; rm -f tools/modal_ok
source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"; D=decks/inputs_nscbc_modal_pg
run m_off1 erf_HY decks/inputs_nscbc_aug_pg max_step=100; run m_off2 $1 decks/inputs_nscbc_aug_pg max_step=100
run m_gc1 erf_HY decks/inputs_nscbc_paper_pg max_step=100; run m_gc2 $1 decks/inputs_nscbc_paper_pg max_step=100
run m_split $1 $D max_step=200; run m_one $1 $D max_step=200 amr.max_grid_size=96
run m_long $1 $D max_step=600 erf.plot_per_1=100000
run m_hyb $1 decks/inputs_nscbc_hybrid_pg max_step=600 erf.plot_per_1=100000; run m_five $1 decks/inputs_nscbc_modal5_48 max_step=600 erf.plot_per_1=100000
ls -d t/m_{off1,off2,gc1,gc2}/plt00100 t/m_{split,one}/plt00200 t/m_{long,hyb,five}/plt00600 > /dev/null && touch tools/modal_ok && echo "ALL RUNS FINISHED"
flock -u 9
P="IDENT|DIFF|pressure|theta|velocity"
echo "== off: unchanged, August form and paper form (two identical runs differ ~0.2 Pa, 2e-3 K)"; for q in off gc; do py checks/same.py t/m_${q}1/plt00100 t/m_${q}2/plt00100 | grep -E "$P"; done
echo "== wave speeds (theory/modes2.py: 289 85 41 31 22 18 15)"; grep -a nscbc_modal: t/m_split/run.log
echo "== one grid against split grids"; py checks/same.py t/m_one/plt00200 t/m_split/plt00200 | grep -E "$P"
echo "== walls"; py checks/walls.py t/m_split t/m_long t/m_hyb t/m_five
