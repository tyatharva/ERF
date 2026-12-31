#!/bin/bash
# erf.sh <run dir> <inputs file> [overrides...]  -- run ERF there, on the GPU.
# ERF_EXE picks the binary; the default is the current build without CUDA fast math.
set -o pipefail
R=$(realpath "$1"); shift
exec docker run --rm --gpus all -u "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$HOME/ERF-port:$HOME/ERF-port:ro" -v "$HOME/ERF-port-runs:$HOME/ERF-port-runs" \
  -w "$R" erf-hindcast "${ERF_EXE:-$HOME/ERF-port/build_nofast/Exec/erf_exec}" "$@"
