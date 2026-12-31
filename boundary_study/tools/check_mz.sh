#!/bin/bash
# check_mz.sh: erf.real_bdy_relax_dynamics. 48 cells, December, 200 steps of 3 s, one lock. Default: MZ = SW. False: qv in the zone as near the driving data as Davies, wind and theta as with the plain wall.
cd "$HOME/ERF-port-runs"; exec 9>gpu.lock; flock 9; mkdir -p t; A="max_step=200 erf.plot_per_1=600 erf.check_per=-1 amr.check_per=-1"
r(){ R=t/mz_$1; mkdir -p $R; cp smoke_ocean/rrtmgp-*.nc $R/; cp b3/terrain_small.txt $R/terrain.txt; sed 's#"\.\./#"../../#' decks/$3 > $R/inputs; ERF_EXE=$PWD/bin/$2 tools/erf.sh $R inputs $A $4 > $R/run.log 2>&1; echo "$1 exit $? $(ls -d $R/plt* | tail -1)"; }
r dav_SW erf_SW inputs_b3_davies_tuned; r dav_MZ erf_MZ inputs_b3_davies_tuned; r moist_MZ erf_MZ inputs_b3_davies_tuned erf.real_bdy_relax_dynamics=false; r wall_MZ erf_MZ inputs_b3_wall_only
flock -u 9; tools/py.sh theory/mzcheck.py 2>&1 | grep -vE "warn|nvidia"
