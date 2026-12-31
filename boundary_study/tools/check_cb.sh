#!/bin/bash
# check_cb.sh: the combined wall's options. off: CB = WM with nscbc_modal_wind (100 steps of 3 s) and with Davies; then on for 20 min. 48 cells, December, perfect data.
cd "$HOME/ERF-port-runs"; exec 9>gpu.lock; flock 9; mkdir -p t; N="erf.check_per=-1 amr.check_per=-1"
r(){ R=t/cb_$1; [ -e $R ] && mv $R $R.old$(date +%s); mkdir -p $R; cp smoke_ocean/rrtmgp-*.nc $R/; cp b3/terrain_small.txt $R/terrain.txt; sed 's#"\.\./#"../../#' decks/$3 > $R/inputs; local s=$(date +%s); ERF_EXE=$PWD/bin/$2 tools/erf.sh $R inputs $N $4 > $R/run.log 2>&1
 echo "$1 exit $?, $(( $(date +%s)-s )) s, $(ls -d $R/plt* | tail -1)"; grep -aiE 'abort|not finite|assert' $R/run.log | head -3; }
r wind_WM erf_WM inputs_wm_a_perfect "max_step=100"; r wind_CB erf_CB inputs_wm_a_perfect "max_step=100"; r dav_WM erf_WM inputs_b3_davies_tuned "max_step=100"; r dav_CB erf_CB inputs_b3_davies_tuned "max_step=100"
C="erf.nscbc_slow_tau=1800 erf.real_bdy_relax_inflow_only=true erf.real_width=5 erf.bdy_nudge_factor=30"; r comb erf_CB inputs_wm_a_perfect "$C max_step=400 erf.plot_per_1=600"
flock -u 9; tools/py.sh theory/cbcheck.py 2>&1 | grep -vE "warn|nvidia"
touch t/cb_done
