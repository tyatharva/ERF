#!/bin/bash
# three.sh faded|coarse|moved: PARKED, not to be started before it is agreed.  January known-answer test with driving data every 3 hours (b3/fill3.py), 48 cells, 9 h.  McDonald (2003) saw characteristic walls beat a relaxation zone there.
# About 5 min each for Davies, the 9.4 s wall and characteristic NSCBC, 19 min for NSCBC by modes with 3 cells.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW; w=${1:?faded, coarse or moved}; q(){ grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'; }
F='s/^erf.real_bdy_wall_flux_tau = .*/erf.real_bdy_wall_flux_tau = 9.4/'; L=""
for a in davies_tuned:dfl wall_only:wall_fl nscbc_char:char nscbc_hybrid:hybrid; do d=${a%:*}; n=${a#*:}; f=""; case $n in dfl|wall_fl) f="$F";; esac
  sed "s#^erf.custom_binary.boundary_data_dir = .*#erf.custom_binary.boundary_data_dir = \"../storm2/h3_$w\"#; s/^stop_datetime = .*/stop_datetime = \"2021-01-28 10:01:00\"/; $f" decks/inputs_s2_${d}_48 > decks/inputs_h3_${n}_$w
  go inputs_h3_${n}_$w run_h3_${n}_$w storm2/terrain_48.txt terrain.txt; L="$L $n=run_h3_${n}_$w"; done
tools/py.sh b3/score2.py hours=3,6,9 run_s2_big $L 2>&1 | q
