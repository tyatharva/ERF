#!/bin/bash
# aug.sh davies|nscbc [override...]: August's own program (~/ERF/build, 26.06-180-g79e3d0b48851) and deck, in aug/run_<scheme>, with buoyancy type 1, which is right about any base state. ~/ERF is read-only here.
cd "$HOME/ERF-port-runs"; a=$1; shift; R=aug/run_$a; [ -e $R ] && { echo "$R exists"; exit 1; }; mkdir -p $R
for l in $(find ~/ERF/run_M_davies -maxdepth 1 -type l); do t=$(readlink $l); ln -s /app/ERF/${t#../} $R/$(basename $l); done
exec 9>gpu.lock; flock 9; s=$(date +%s); docker run --rm --gpus all -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$HOME/ERF:/app/ERF:ro" -v "$PWD/$R:/run_aug" -w /run_aug erf-hindcast /app/ERF/build/Exec/erf_exec /app/ERF/Exec/CanonicalTests/ChannelIslands/inputs_c404_ocean_25h \
  erf.nscbc_lateral=$([ $a = nscbc ] && echo 1 || echo 0) erf.nscbc_outflow=0 erf.buoyancy_type=1 amr.check_per=-1 erf.check_per=-1 "$@" > $R/run.log 2>&1; echo "aug $a exit $?, $(( $(date +%s)-s )) s, $(grep -a 'ends. TIME' $R/run.log | tail -1 | cut -c1-60)"
