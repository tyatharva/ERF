#!/bin/bash
# limit_runs.sh: the characteristic scheme with the limit on slow waves at 1 and 2 instead of 0.5 m/s (EXPERIMENTS.md, 2026-12-31, "Is .5 a lucky value?"); erf_NS
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); T() { case $1 in d|j) echo c404/terrain_64.txt;; *) echo c404/terrain_64_$1.txt;; esac; }
for x in e6_slow1 e6_slow2 d_slow2 g_slow2; do B=erf_NS; go inputs_c4_${x}_h1 run_m_${x}_h1 $(T ${x%%_*}) terrain.txt; done; touch t/limit_done
