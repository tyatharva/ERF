#!/bin/bash
# eval_prep.sh <case 1..7>: after c404/pick7.py: fetch 00 to 12 UTC (0.43 GB), driving files moved and blended, input files.  Writes t/e<n>_ready.
cd "$HOME/ERF-port-runs"; n=$1; read D _ < c404/e$n.txt || exit 1; q(){ grep -viE 'warn|nvidia|toolkit|docs|^$'; }
f(){ docker run --rm --entrypoint python3 -u "$(id -u):$(id -g)" -e HOME="$HOME" -v "$HOME/ERF:$HOME/ERF:ro" -v "$HOME/ERF-port-runs:$HOME/ERF-port-runs" -w "$HOME/ERF-port-runs" erf-hindcast c404/fetch.py $1 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | tail -1; }; export -f f
for r in 1 2 3 4; do for h in $(seq -w 0 12); do [ -e c404/raw/${D}_$h.npz ] || echo ${D//_/-}T$h; done | xargs -r -P 2 -I{} bash -c 'f {}'; done
exec 8>t/build.lock; flock 8
tools/py.sh c404/build.py $D hours 2>&1 | q | tail -3; tools/py.sh c404/build.py $D fill 2>&1 | q; tools/py.sh c404/blend.py $D 2>&1 | q; python3 c404/decks.py e$n | q
sed '/^erf.custom_binary.boundary_data_dir/s#/h1"#/f1"#' decks/inputs_c4_e${n}_davies_h1 > decks/inputs_c4_e${n}_davies_f1; [ -e c404/terrain_64_e$n.txt ] && [ $(ls c404/$D/f1 | wc -l) = 146 ] && touch t/e${n}_ready; echo "case $n $D ready: $(ls t/e${n}_ready)"
