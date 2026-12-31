#!/bin/bash
# noise.sh <binary> <arm>...: B2. Four 3 h runs of each arm from starting files that differ by +-0.01 K
# (ic_seeds, made by perturb_ic.py), in the order seed 1 of every arm, seed 2 of every arm, ...
cd "$HOME/ERF-port-runs"; b=$1; shift
for s in 1 2 3 4; do for a in "$@"; do
  sed "s#^erf.custom_binary.init_file = .*#erf.custom_binary.init_file = \"../ic_seeds/seed$s.bin\"#" decks/inputs_$a > decks/inputs_${a}_s$s
  grep -q ic_seeds decks/inputs_${a}_s$s || { echo "no init_file in deck $a"; exit 1; }
  tools/arm.sh ${a}_s$s $b run_B2_${a}_s$s > B2_${a}_s$s.txt 2>&1; echo "$a seed $s: exit $?"; done; done
