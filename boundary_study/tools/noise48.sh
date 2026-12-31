#!/bin/bash
# noise48.sh real|b3|b3h <scheme>...: the noise level (B2) on 48 cells. Each scheme again from starts that differ by +-0.01 K in theta (seeds 1-3; seed 0 is the run already made).
cd "$HOME/ERF-port-runs"; B=erf_SW; k=$1; shift
[ $k != real ] && { [ -e ic_seeds_b3 ] || tools/py.sh tools/perturb_ic.py b3/frames/ERF_IC_2020_12_28_01_00.bin ic_seeds_b3 > /dev/null 2>&1; }
for s in 1 2 3; do for a in "$@"; do
  [ $k = real ] && { D=decks/inputs_${a}_48; I=ic_seeds_dry; O=run_48_${a}_s$s; T=smoke_ocean/terrain_3km_96x96_ocean.txt; N=; } || { D=decks/inputs_${k}_$a; I=ic_seeds_b3; O=run_${k}_${a}_s$s; T=b3/terrain_small.txt; N=terrain.txt; }
  exec 9>gpu.lock; flock 9; [ -e $O ] && { flock -u 9; continue; }; mkdir -p $O; cp smoke_ocean/rrtmgp-*.nc $O/; cp $T $O/$N; sed "s#^erf.custom_binary.init_file = .*#erf.custom_binary.init_file = \"../$I/seed$s.bin\"#" $D > $O/inputs; grep -q "$I/seed$s" $O/inputs || { echo "seed not set in $O"; exit 1; }
  ERF_EXE=$PWD/bin/$B tools/erf.sh $O inputs erf.check_per=-1 amr.check_per=-1 > $O/run.log 2>&1; echo "$O exit $?"; flock -u 9; done; done
