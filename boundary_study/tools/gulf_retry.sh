#!/bin/bash
# gulf_retry.sh: the nights scan.sh could not read, one at a time, up to 5 rounds; then gulf_prep.sh.
cd "$HOME/ERF-port-runs"
for r in 1 2 3 4 5; do for d in $(printf '2021-07-%02d\n' $(seq 1 31)); do [ -e c404/scan/$d.npz ] || docker run --rm --entrypoint python3 -u "$(id -u):$(id -g)" -e HOME="$HOME" -v "$HOME/ERF:$HOME/ERF:ro" -v "$HOME/ERF-port-runs:$HOME/ERF-port-runs" -w "$HOME/ERF-port-runs" erf-hindcast c404/scan.py $d 2>&1 | grep -E '^2021'; done; done
tools/gulf_prep.sh
