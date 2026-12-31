#!/bin/bash
# pick7.sh: c404/pick7.py for the seven cases, one after the other (the server refuses more than a few requests at once).
cd "$HOME/ERF-port-runs"; for n in 1 3 5 4 6 7 2; do [ -e c404/e$n.txt ] || docker run --rm --entrypoint python3 -u "$(id -u):$(id -g)" -e HOME="$HOME" -v "$HOME/ERF:$HOME/ERF:ro" -v "$HOME/ERF-port-runs:$HOME/ERF-port-runs" -w "$HOME/ERF-port-runs" erf-hindcast c404/pick7.py $n 2>&1 | grep --line-buffered -E '^[1-7] ' > c404/pick7_$n.out; done; cat c404/pick7_[1-7].out; cat c404/e?.txt
