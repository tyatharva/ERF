#!/bin/bash
# ring.sh: the trapped pressure wave of plain walls over 11 h (January known-answer test). Variants change one setting of wall_only_48.
# flather: wall flux correction at tau = dx/c = 9.4 s, u = u_ext +- c (m - m_ext)/m, lets the external (Lamb) wave out.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW; D=decks/inputs_s2_wall_only_48; t=storm2/terrain_48.txt
S(){ sed "$2" $D > decks/inputs_ring_$1; cmp -s $D decks/inputs_ring_$1 && echo "$1: nothing changed"; go inputs_ring_$1 run_ring_$1 $t terrain.txt; }
S flather  's/^erf.real_bdy_wall_flux_tau = .*/erf.real_bdy_wall_flux_tau = 9.4/'
S nomass   's/^erf.real_bdy_mass_tau = .*/erf.real_bdy_mass_tau = -1/; s/^stop_datetime = .*/stop_datetime = "2021-01-28 08:01:00"/'
S nowall   's/^erf.real_bdy_wall_flux_tau = .*/erf.real_bdy_wall_flux_tau = -1/; s/^stop_datetime = .*/stop_datetime = "2021-01-28 08:01:00"/'
go inputs_s2_nscbc_char_48 run_s2_nscbc_char_48 $t terrain.txt
sed 's/^erf.real_bdy_wall_flux_tau = .*/erf.real_bdy_wall_flux_tau = 9.4/; s#^erf.custom_binary.boundary_data_dir = .*#erf.custom_binary.boundary_data_dir = "../b3/frames_mv"#' decks/inputs_b3_wall_only > decks/inputs_b3m_flather
go inputs_b3m_flather run_b3m_flather b3/terrain_small.txt terrain.txt
q(){ grep -viE 'warn|nvidia|toolkit|docs' | grep -v '^$'; }
tools/py.sh theory/drift.py run_s2_big 3600 flather=run_ring_flather nomass=run_ring_nomass nowall=run_ring_nowall char=run_s2_nscbc_char_48 2>&1 | q
tools/py.sh b3/score2.py hours=1,3,6,9,11 run_s2_big flather=run_ring_flather char=run_s2_nscbc_char_48 2>&1 | q
tools/py.sh b3/score2.py run_b3_big flather=run_b3m_flather 2>&1 | q
