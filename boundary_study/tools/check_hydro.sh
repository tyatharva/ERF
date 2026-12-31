#!/bin/bash
# check_hydro.sh <binary>: erf.real_bdy_hydrometeors off changes nothing; on, the right amount enters under each scheme.
cd "$HOME/ERF-port-runs"; exec 9>gpu.lock; flock 9
source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"; H=erf.real_bdy_hydrometeors=true
run q_off $1 decks/inputs_davies_aug max_step=200
for d in wall_only nscbc_aug nscbc_paper; do run q0_$d $1 decks/inputs_$d max_step=20; run q1_$d $1 decks/inputs_$d max_step=20 $H; done
for d in davies_aug wall_only nscbc_paper; do run q2_$d $1 decks/inputs_$d max_step=200 $H; done
flock -u 9
echo "== off: unchanged (two identical runs differ ~0.2 Pa, 2e-3 K)"; py checks/same.py t/g_davies_aug/plt00200 t/q_off/plt00200 | grep -E 'IDENT|DIFF|pressure|theta|velocity'
for d in wall_only nscbc_aug nscbc_paper; do echo "== $d"; py checks/hydro_in.py t/q1_$d/plt00020 t/q0_$d/plt00020 frames11/3d/ERF_IC_2020_12_28_00_00.bin; done
echo "== 200 steps with it on"; py checks/walls.py t/q2_davies_aug t/q2_wall_only t/q2_nscbc_paper | grep -vE 'z  1007'
