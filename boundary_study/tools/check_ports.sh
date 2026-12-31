#!/bin/bash
# Checks for steps A2 to A5: short runs of the ocean case, one at a time on the GPU.
cd "$HOME/ERF-port-runs"; mkdir -p t; B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"
py() { tools/py.sh "$@" 2>&1 | grep -vi warn; }
run() { # name, binary, deck, overrides...
  local n=$1 x=$2 d=$3; shift 3; rm -rf t/$n; mkdir -p t/$n; cp smoke_ocean/{terrain_3km_96x96_ocean.txt,rrtmgp-*.nc} t/$n/
  sed 's#"\.\./frames#"../../frames#' $d > t/$n/inputs
  local s=$(date +%s); ERF_EXE=$B/$x tools/erf.sh t/$n inputs $A "$@" > t/$n/run.log 2>&1
  echo "-- $n: exit $?, $(grep -a 'ends. TIME' t/$n/run.log | tail -1 | cut -c1-60), $(( $(date +%s)-s )) s"
  grep -aiE 'abort|assert|non-finite|NaNs found' t/$n/run.log | head -3; }
case $1 in
A2) run up1 erf_upstream smoke_ocean/inputs_stock max_step=100; run up2 erf_upstream smoke_ocean/inputs_stock max_step=100
    run a2_8 erf_A2 smoke_ocean/inputs_stock max_step=100; run a2_11 erf_A2 smoke_ocean/inputs_stock max_step=0 \
      erf.custom_binary.boundary_data_dir=../../frames11/3d erf.custom_binary.init_file=../../frames11/3d/ERF_IC_2020_12_28_00_00.bin
    py checks/same.py t/up1/plt00100 t/up2/plt00100; py checks/same.py t/up1/plt00100 t/a2_8/plt00100
    F=frames11/3d/ERF_IC_2020_12_28_0; py checks/planes_vs_frames.py t/a2_11/plt00000 ${F}0_00.bin ${F}1_00.bin 0 --ice;;
A3) run a3_off erf_A3 smoke_ocean/inputs_stock max_step=100; py checks/same.py t/up1/plt00100 t/a3_off/plt00100
    # frames 0.06 h apart, five hours of change in between, so that 200 steps come near the midpoint
    O="erf.real_bdy_mass_tau=-1 erf.real_bdy_wall_flux_tau=-1 erf.real_bdy_corner_w_clamp=false"
    run a3_mid erf_A3 decks/inputs_davies_aug max_step=200 $O erf.custom_binary.data_interval_in_hrs=0.06 erf.custom_binary.boundary_data_dir=../../frames_fast/3d erf.custom_binary.surface_data_dir=../../frames_fast/sfc
    run a3_200 erf_A3 decks/inputs_davies_aug max_step=200 $O
    py checks/finite.py t/a3_200/plt00200
    W=$(python3 -I -c "import re;t=float(re.findall(r'ends. TIME = ([\d.]+)',open('t/a3_mid/run.log',errors='ignore').read())[-1]);print(t/216)")
    for p in 00000:0 00200:$W; do py checks/planes_vs_frames.py t/a3_mid/plt${p%:*} frames_fast/3d/f0.bin frames_fast/3d/f1.bin ${p#*:}; done;;
A45) O="erf.real_bdy_mass_tau=-1 erf.real_bdy_wall_flux_tau=-1 erf.real_bdy_corner_w_clamp=false"
    run a45_off erf_A45 decks/inputs_davies_aug max_step=200 $O; py checks/same.py t/a3_200/plt00200 t/a45_off/plt00200
    for d in davies_aug wall_only open_outflow nscbc_aug nscbc_char; do run a45_$d erf_A45 decks/inputs_$d max_step=200; py checks/finite.py t/a45_$d/plt00200
      grep -a 'mass control' t/a45_$d/run.log | awk 'NR%3==1' | sed -n '1p;2p;20p;60p;120p;$p' | cut -d: -f2; done
    W=$(python3 -I -c "import re;t=float(re.findall(r'ends. TIME = ([\d.]+)',open('t/a45_nscbc_aug/run.log',errors='ignore').read())[-1]);print(t/3600)")
    F=frames11/3d/ERF_IC_2020_12_28_0; for d in wall_only nscbc_aug; do echo $d; py checks/regime.py t/a45_$d/plt00200 ${F}0_00.bin ${F}1_00.bin $W; done;;
esac
