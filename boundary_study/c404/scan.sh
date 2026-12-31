#!/bin/bash
# scan.sh: c404/scan.py for every night of July 2021, 4 at a time, two rounds.
cd "$HOME/ERF-port-runs"; f(){ docker run --rm --entrypoint python3 -u "$(id -u):$(id -g)" -e HOME="$HOME" -v "$HOME/ERF:$HOME/ERF:ro" -v "$HOME/ERF-port-runs:$HOME/ERF-port-runs" -w "$HOME/ERF-port-runs" erf-hindcast c404/scan.py "$@" 2>&1 | grep -E '^2021'; }; export -f f
for r in 1 2; do printf '2021-07-%02d\n' $(seq 1 31) | xargs -P 4 -n 4 bash -c 'f "$@"' _; done; ls c404/scan | wc -l
