#!/bin/bash
# py.sh <script> [args...]  -- run a Python script in the image; ~/ERF is read-only there.
exec docker run --rm --entrypoint python3 -u "$(id -u):$(id -g)" -e HOME="$HOME" -e MPLCONFIGDIR=/tmp ${DAY:+-e DAY=$DAY} \
  -v "$HOME/ERF:$HOME/ERF:ro" -v "$HOME/ERF-port:$HOME/ERF-port:ro" -v "$HOME/ERF-port-runs:$HOME/ERF-port-runs" \
  -w "$HOME/ERF-port-runs" erf-hindcast "$@"
