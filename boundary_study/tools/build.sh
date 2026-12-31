#!/bin/bash
# build.sh <tag>  -- incremental build of ~/ERF-port; saves the binary as bin/erf_<tag>.
cd "$HOME/ERF-port-runs"; L=build_$1.log
docker run --rm --gpus all -u $(id -u):$(id -g) -e HOME=/tmp -e ERF_BUILD_DIR=$HOME/ERF-port/build_nofast -e ERF_BUILD_JOBS=${JOBS:-18} \
  -v $HOME/ERF/.git:$HOME/ERF/.git:ro -v $HOME/ERF-port:$HOME/ERF-port -w $HOME/ERF-port erf-hindcast \
  bash -c 'set -o pipefail; time nice -n 10 Build/cmake_single_precision_cuda.sh' > $L 2>&1; rc=$?
echo "build $1: exit $rc, compiled $(grep -ac 'Building C' $L) files, $(grep -a ^real $L)"
[ $rc = 0 ] && cp -p ~/ERF-port/build_nofast/Exec/erf_exec bin/erf_$1 || grep -aE 'error|Error [0-9]' $L | head -20
exit $rc
