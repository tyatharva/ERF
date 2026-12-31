#!/bin/bash
# check_wm.sh: erf.nscbc_modal_wind, 48 cells, December, perfect driving data. off: SW = WM with nscbc_modal (80 steps of 0.75 s). on: 20 min at 3 s and at 0.75 s, and at 3 s without the two mass controls.
cd "$HOME/ERF-port-runs"; exec 9>gpu.lock; flock 9; mkdir -p t; N="erf.check_per=-1 amr.check_per=-1"; W="erf.nscbc_modal_wind=true erf.plot_per_1=600"; T3="erf.fixed_dt=3.0 erf.rad_freq_in_steps=100 max_step=400"
r(){ R=t/wm_$1; [ -e $R ] && mv $R $R.old$(date +%s); mkdir -p $R; cp smoke_ocean/rrtmgp-*.nc $R/; cp b3/terrain_small.txt $R/terrain.txt; sed 's#"\.\./#"../../#' decks/inputs_b3_nscbc_modal > $R/inputs; local s=$(date +%s); ERF_EXE=$PWD/bin/$2 tools/erf.sh $R inputs $N $3 > $R/run.log 2>&1
 echo "$1 exit $?, $(( $(date +%s)-s )) s, $(ls -d $R/plt* | tail -1)"; grep -a "nscbc_modal_wind: wall" $R/run.log | head -4; grep -aiE 'abort|not finite|assert' $R/run.log | head -3; }
r off_SW erf_SW "max_step=80 erf.plot_per_1=60"; r off_WM erf_WM "max_step=80 erf.plot_per_1=60"; r on_3s erf_WM "$W $T3"; r on_3s_free erf_WM "$W $T3 erf.real_bdy_mass_tau=0 erf.real_bdy_wall_flux_tau=0"; r on_075 erf_WM "$W max_step=1600"
flock -u 9; tools/py.sh theory/wmcheck.py 2>&1 | grep -vE "warn|nvidia"
