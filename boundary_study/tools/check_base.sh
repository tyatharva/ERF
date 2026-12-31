#!/bin/bash
# check_base.sh <binary>: erf.custom_binary.height_base. (1) off: nothing changes; (2) flat sea, 1 h: height base with p - p0 gives the forecast of the full gradient;
# (3) still air over real mountains, 30 min: how much wind each form makes.
cd "$HOME/ERF-port-runs"; for i in $(seq 300); do [ -x bin/$1 ] && ! pgrep -f 'tools/build[.]sh' >/dev/null && break; sleep 2; done; [ -x bin/$1 ] || { echo "no binary"; exit 1; }
source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"; P="erf.custom_binary.height_base=true erf.use_pert_pres_gradient=true"
g() { exec 9>gpu.lock; flock 9; run "$@"; flock -u 9; }
g h_old erf_SW decks/hour3_48; g h_off $1 decks/hour3_48; g h_on $1 decks/hour3_48 $P
R=decks/rest_mtn; g r_full $1 $R; g r_pert $1 $R $P; g r_hyb $1 $R $P erf.gradp_type=HydrostaticHybrid
sed "s/('s_h','s_h2','s_b2','s_dt15','s_dt3')/('h_old','h_off','h_on')/; s/rn('s_h')/rn('h_old')/; s/from s_h/from h_old/g" theory/dtcheck.py > theory/basecheck.py; py theory/basecheck.py | grep -viE 'nvidia|toolkit|docs' | grep -v '^$'
py theory/restcheck.py r_full r_pert r_hyb | grep ' s '; grep -a 'Base state of height' t/h_on/run.log t/r_pert/run.log
