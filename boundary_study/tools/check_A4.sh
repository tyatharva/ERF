#!/bin/bash
# check_A4.sh <binary>: 200 steps of every arm with the controls on; wall pressure and mass drift.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"
O="erf.real_bdy_mass_tau=-1 erf.real_bdy_wall_flux_tau=-1 erf.real_bdy_corner_w_clamp=false"
run h_off $1 decks/inputs_davies_aug max_step=200 $O
D=""; for d in davies_aug wall_only open_outflow nscbc_aug nscbc_char; do run h_$d $1 decks/inputs_$d max_step=200; D="$D t/h_$d"
  grep -a 'mass control' t/h_$d/run.log | sed -n '1p;2p;300p;$p' | cut -d: -f2- | cut -c1-150; done
py checks/same.py t/a3_200/plt00200 t/h_off/plt00200 | grep -E 'IDENT|DIFF|pressure|velocity'
py checks/walls.py $D
