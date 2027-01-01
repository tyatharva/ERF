#!/bin/bash
# round1_runs.sh: the runs asked for by the first review round; expectations in EXPERIMENTS.md, 2026-12-31.  One at a time on the GPU.
#  truth: ERF on 108 x 108 columns for three cases, and its files (c404/truth.py); erf_MX, the program of the paper
#  slow:  the characteristic scheme with waves slower than 0.5 m/s counted as coming in, ten cases, hourly; erf_NS
#  small: three cases driven by the larger ERF run, four schemes, hourly and 3-hourly; erf_MX, the characteristic scheme erf_NS
#  main:  the characteristic scheme as in slow, main cases, 2-, 3- and 6-hourly
# (same, first, loc: matrices for single columns, erf_LM, not used: patches/local_matrices_not_used.patch)
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); T() { case $1 in d|j) echo c404/terrain_64.txt;; *) echo c404/terrain_64_$1.txt;; esac; }
P() { [ $1 = slow ] && echo erf_NS || echo erf_MX; }
case $1 in
truth) for c in d j g; do B=erf_MX; go inputs_tr_${c}_truth run_tr_${c}_truth c404/terrain_108_$c.txt terrain.txt && { tools/py.sh c404/truth.py files $c & }; done; wait; touch t/truth108_ready;;
slow) for c in e6 d j g e1 e2 e3 e4 e5 e7; do B=$(P slow); go inputs_c4_${c}_slow_h1 run_m_${c}_slow_h1 $(T $c) terrain.txt; done; touch t/slow_done;;
small) [ -e t/truth108_ready ] || exit 1; for h in h1 h3; do for c in d j g; do for m in davies strong wall slow; do B=$(P $m); go inputs_tr_${c}_${m}_$h run_tr_${c}_${m}_$h $(T $c) terrain.txt; done; done; done; touch t/small_done;;
main) for h in h3 h2 h6; do for c in d j g; do B=$(P slow); go inputs_c4_${c}_slow_$h run_m_${c}_slow_$h $(T $c) terrain.txt; done; done; touch t/main_done;;
esac
