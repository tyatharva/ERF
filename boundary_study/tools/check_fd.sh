#!/bin/bash
# check_fd.sh: erf_FD, density in the Davies zone with our files (erf.use_wrf_bdy_density). off: FD = CB, 100 steps, Davies and the wind-aware wall. on: 1 h of December, hourly, 64 cells: as in the test; with the outlet; at WRF's usual strength (10 steps of 24 s = 240 s); and neither density nor outlet.
cd "$HOME/ERF-port-runs"; until [ -e bin/erf_FD ]; do sleep 1; done; exec 9>gpu.lock; flock 9
r(){ R=t/fd_$1; [ -e $R ] && mv $R $R.old$(date +%s); mkdir -p $R; cp smoke_ocean/rrtmgp-*.nc $R/; cp c404/terrain_64.txt $R/terrain.txt; sed 's#"\.\./#"../../#' decks/inputs_c4_d_$3_h1 > $R/inputs; local s=$(date +%s); ERF_EXE=$PWD/bin/$2 tools/erf.sh $R inputs erf.check_per=-1 amr.check_per=-1 $4 > $R/run.log 2>&1
 echo "$1 exit $?, $(( $(date +%s)-s )) s, $(ls -d $R/plt* | tail -1)"; grep -a "density forcing" $R/run.log | head -1; grep -aiE 'abort|not finite|assert' $R/run.log | head -3; }
r dav_CB erf_CB davies max_step=100; r dav_FD erf_FD davies max_step=100; r wind_CB erf_CB wind max_step=100; r wind_FD erf_FD wind max_step=100
r full erf_FD dfull max_step=1230; r full_outlet erf_FD dfull "max_step=1230 erf.real_bdy_wall_flux_tau=12.6"; r full_240s erf_FD dfull "max_step=1230 erf.bdy_nudge_factor=80"; r bare erf_FD davies "max_step=1230 erf.real_bdy_wall_flux_tau=-1"
flock -u 9; tools/py.sh theory/fdcheck.py 2>&1 | grep -viE "warn|nvidia"; touch t/fd_done
