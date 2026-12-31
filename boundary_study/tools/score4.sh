#!/bin/bash
# score4.sh gulf|repeats|fill|gulf3: scores of stage4's runs (and the Gulf's larger box) with c404/score.py.  One storm after the other per letter, since score.py writes score_<letter>.npz; the letters at the same time.
cd "$HOME/ERF-port-runs"; S() { local d=$1 o=$2; shift 2; tools/py.sh c404/score.py $d "$@" > c404/score_$o.txt && cp c404/score_$d.npz c404/score_$o.npz; }
G="Davies=run_c4_g_davies_h1 full_Davies=run_c4_g_dfull_h1 inflow_only=run_c4_g_davin_h1 larger_box=run_c4_g_davies_h1_big2 plain_wall=run_c4_g_wall_h1 wind_aware=run_c4_g_wind_h1"
F() { for h in 1 3; do S $1 $1_fill_h$h Davies_moved=run_c4_$1_davies_h$h Davies_blended=run_c4_$1_davies_f$h plain_moved=run_c4_$1_wall_h$h plain_blended=run_c4_$1_wall_f$h; done; }
case $1 in
 gulf) S g g_h1 $G;;
 repeats) S g g_controls Davies=run_c4_g_davies_h1 Davies_again=run_c4_g_davies_h1_s1 wind_aware=run_c4_g_wind_h1 wind_aware_again=run_c4_g_wind_h1_s1;;
 fill) F d & F j & wait;;
 gulf3) S g g_h3 Davies=run_c4_g_davies_h3 plain_wall=run_c4_g_wall_h3 wind_aware=run_c4_g_wind_h3;;
esac
