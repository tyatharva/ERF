#!/bin/bash
# ring2.sh: the wall that lets the external wave out (wall flux correction at tau = dx/c = 9.4 s), alone (fl) and with the tuned Davies zone (dfl), on every test; moved data in January.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); q(){ grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'; }
F='s/^erf.real_bdy_wall_flux_tau = .*/erf.real_bdy_wall_flux_tau = 9.4/'; L=land/terrain_3km_192x96_domA.txt; t=storm2/terrain_48.txt
R(){ # deck in, name, binary, terrain, terrain name, sed
  B=$3; sed "$6" decks/$1 > decks/inputs_$2; go inputs_$2 run_$2 $4 $5; }
MV='s#^erf.custom_binary.boundary_data_dir = .*#erf.custom_binary.boundary_data_dir = "../storm2/frames_mv"#'
R inputs_landb3_wall_only landb3_fl erf_LD $L unused.txt "$F"
R inputs_landb3_davies_tuned landb3_dfl erf_LD $L unused.txt "$F"
R inputs_b3m_davies_tuned b3m_dfl erf_SW b3/terrain_small.txt terrain.txt "$F"
R inputs_s2_davies_tuned_48 s2_dfl_48 erf_SW $t terrain.txt "$F"
R inputs_s2_davies_tuned_48 s2mv_dfl_48 erf_SW $t terrain.txt "$F; $MV"
R inputs_s2_wall_only_48 s2mv_fl_48 erf_SW $t terrain.txt "$F; $MV"
R inputs_s2_wall_only_32 s2_fl_32 erf_SW storm2/terrain_32.txt terrain.txt "$F"
R inputs_s2_wall_only_48 s2_flnomass_48 erf_SW $t terrain.txt "$F; s/^erf.real_bdy_mass_tau = .*/erf.real_bdy_mass_tau = -1/"
echo "== land"; tools/py.sh b3/score2.py run_landb3_big wall_let_out=run_landb3_fl davies_let_out=run_landb3_dfl 2>&1 | q
echo "== December moved"; tools/py.sh b3/score2.py run_b3_big davies_let_out=run_b3m_dfl 2>&1 | q
echo "== January"; tools/py.sh b3/score2.py hours=3,6,9,11 run_s2_big dfl=run_s2_dfl_48 dfl_moved=run_s2mv_dfl_48 fl_moved=run_s2mv_fl_48 fl_nomass=run_s2_flnomass_48 2>&1 | q
echo "== January 32"; tools/py.sh b3/score2.py inner=16 hours=3,6 run_s2_big fl_32=run_s2_fl_32 2>&1 | q
