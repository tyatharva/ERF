#!/bin/bash
# check_GC.sh <binary>: checks of the two NSCBC forms, holding the GPU lock. If every run finishes, the
# arms still in the queue use this binary (tools/use_binary); if not, they are held (tools/hold).
cd "$HOME/ERF-port-runs"; exec 9>gpu.lock; flock 9
source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"
for d in nscbc_aug nscbc_paper; do sed 's/^erf.plot_vars_1 = .*/erf.plot_vars_1 = density x_velocity y_velocity theta rhoKE KE/' decks/inputs_$d > t/inputs_ke_$d; done
N="davies_aug open_outflow nscbc_char nscbc_aug nscbc_paper"; need=""
for d in $N; do run g_$d $1 decks/inputs_$d max_step=200; need="$need t/g_$d/plt00200"; done
for d in nscbc_aug nscbc_paper; do
  run g1_$d $1 decks/inputs_$d max_step=200 amr.max_grid_size=96
  run gk1_$d $1 t/inputs_ke_$d max_step=20 erf.nscbc_inflow_tke=1.0; run gk2_$d $1 t/inputs_ke_$d max_step=20
  need="$need t/g1_$d/plt00200 t/gk1_$d/plt00020 t/gk2_$d/plt00020"; done
run gr_new $1 t/inputs_ke_nscbc_aug max_step=20 erf.nscbc_inflow_density=false
run go_on erf_A45c t/inputs_ke_nscbc_aug max_step=20; run go_off erf_A45c t/inputs_ke_nscbc_aug max_step=20 erf.nscbc_inflow_density=false
run g600 $1 decks/inputs_nscbc_paper max_step=600 erf.plot_per_1=100000
need="$need t/gr_new/plt00020 t/go_on/plt00020 t/go_off/plt00020 t/g600/plt00600"
if ls -d $need >/dev/null; then echo $1 > tools/use_binary; echo "ALL RUNS FINISHED; queue uses $1"; else touch tools/hold; echo "QUEUE HELD"; fi
flock -u 9
echo "== Davies unchanged (two identical runs differ ~0.2 Pa, 2e-3 K)"; py checks/same.py t/h_davies_aug/plt00200 t/g_davies_aug/plt00200 | grep -E 'IDENT|DIFF|pressure|theta|velocity'
for d in nscbc_aug nscbc_paper; do echo "== $d: one grid against split grids"; py checks/same.py t/g1_$d/plt00200 t/g_$d/plt00200 | grep -E 'IDENT|DIFF|pressure|theta|velocity'
  echo "== $d: inflow and outflow"; py checks/regime.py t/gk1_$d/plt00020 t/gk2_$d/plt00020; done
echo "== theta shift by the density correction: before the fix, after"; py checks/inflow_theta.py t/go_on/plt00020 t/go_off/plt00020; py checks/inflow_theta.py t/gk2_nscbc_aug/plt00020 t/gr_new/plt00020
echo "== walls"; py checks/walls.py $(for d in $N; do echo t/g_$d; done) t/g600
