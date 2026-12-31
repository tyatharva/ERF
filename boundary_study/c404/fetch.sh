#!/bin/bash
# fetch.sh: 26 hourly CONUS404 files (0.85 GB), 3 at a time, up to 3 rounds for the ones that fail.
cd "$HOME/ERF-port-runs"; f(){ docker run --rm --entrypoint python3 -u "$(id -u):$(id -g)" -e HOME="$HOME" -v "$HOME/ERF:$HOME/ERF:ro" -v "$HOME/ERF-port-runs:$HOME/ERF-port-runs" -w "$HOME/ERF-port-runs" erf-hindcast c404/fetch.py $1 2>&1 | grep -viE 'warn|nvidia|toolkit|docs' | tail -2; }; export -f f
for r in 1 2 3; do for d in 2020-12-28 2021-01-28; do for h in $(seq -w 0 12); do [ -e c404/raw/${d//-/_}_$h.npz ] || echo ${d}T$h; done; done | xargs -r -P 3 -I{} bash -c 'f {}'; done; ls c404/raw/*.npz | wc -l; du -sh c404/raw
