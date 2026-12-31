#!/bin/bash
# gulf_prep.sh: after c404/scan.sh: pick the night by the rule, fetch 00 to 12 UTC (0.43 GB), build the driving files and decks.
cd "$HOME/ERF-port-runs"; q(){ grep -viE 'warn|nvidia|toolkit|docs|^$'; }
for i in $(seq 1 600); do grep -qE '^[0-9]+$' c404/scan.out && break; sleep 2; done
tools/py.sh c404/pick.py 2>&1 | q; [ -s c404/gulf_day.txt ] || exit 1; D=$(cat c404/gulf_day.txt)
f(){ docker run --rm --entrypoint python3 -u "$(id -u):$(id -g)" -e HOME="$HOME" -v "$HOME/ERF:$HOME/ERF:ro" -v "$HOME/ERF-port-runs:$HOME/ERF-port-runs" -w "$HOME/ERF-port-runs" erf-hindcast c404/fetch.py $1 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | tail -1; }; export -f f
for r in 1 2 3; do for h in $(seq -w 0 12); do [ -e c404/raw/${D}_$h.npz ] || echo ${D//_/-}T$h; done | xargs -r -P 3 -I{} bash -c 'f {}'; done
tools/py.sh c404/build.py $D hours 2>&1 | q; tools/py.sh c404/build.py $D fill 2>&1 | q; python3 c404/decks.py g; ls decks/inputs_c4_g_*; touch t/gulf_ready
