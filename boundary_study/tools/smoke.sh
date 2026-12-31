#!/bin/bash
# Quick check of a fresh build: upstream's synthetic CustomBinary case, then 200 steps of
# the ocean case. An exit code of 0 is not proof, so also look for the final step and NaNs.
cd "$HOME/ERF-port-runs"
check() { # log, last step
  # "Testing ... for NaNs" is printed every step by erf.check_for_nans; it is not a finding
  if grep -av '^Testing new state' "$1" | grep -aqiE 'nans|non-finite|abort|error' || ! grep -aqE "STEP $2 ends|Coarse STEP $2 " "$1"; then
    echo "FAIL $1"; grep -av '^Testing new state' "$1" | grep -aiE 'nans|non-finite|abort|error|assert' | head -8; tail -n 4 "$1" | cut -c1-200
  else echo "PASS $1 (reached step $2)"; fi; }
tools/erf.sh smoke_synth/CustomBinary_Surface CustomBinary_Surface.i > synth.log 2>&1; echo "synthetic exit $?"; check synth.log 10
tools/erf.sh smoke_ocean inputs_stock max_step=200 erf.check_per=-1 amr.check_per=-1 > ocean200.log 2>&1; echo "ocean exit $?"; check ocean200.log 200
tools/py.sh checks/finite.py smoke_ocean/plt00200 2>&1 | grep -v -i warn
