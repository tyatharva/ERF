#!/bin/bash
# try_land.sh <binary>: Domain A for 10 min, with the files' ground temperature and without (300 K, dry); the 48-cell box with a plain wall, tuned Davies and C with the thin zone.
cd "$HOME/ERF-port-runs"; for i in $(seq 400); do [ -x bin/$1 ] && ! pgrep -f 'tools/build[.]sh' >/dev/null && break; sleep 2; done; [ -x bin/$1 ] || { echo "no binary"; exit 1; }
rm -f tools/land_ok; source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"
g() { local d=$3; sed 's#"\.\./land/#"../../land/#' $d > t/deck_$1; exec 9>gpu.lock; flock 9; run $1 $2 t/deck_$1 ${@:4}; flock -u 9; }
g l_full $1 decks/inputs_land_full max_step=216 erf.plot_per_1=100000; g l_300 $1 decks/inputs_land_full max_step=216 erf.plot_per_1=100000 erf.custom_binary.land_wetness=-1
g l_wall $1 decks/inputs_land48_wall_only max_step=216 erf.plot_per_1=100000; g l_dav $1 decks/inputs_land48_davies_tuned max_step=216 erf.plot_per_1=100000; g l_hyb $1 decks/inputs_land48_nscbc_hybrid max_step=600 erf.plot_per_1=100000
ls -d t/l_{full,wall,dav}/plt00216 t/l_hyb/plt00600 >/dev/null && touch tools/land_ok && echo "ALL FINISHED"; py theory/landtrial.py l_full l_300 l_wall l_dav l_hyb | grep ' s |'
