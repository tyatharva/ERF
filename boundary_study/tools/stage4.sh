#!/bin/bash
# stage4.sh: after stage3 (waits on gpu.lock).  Gulf repeats (noise); December and January with blended driving files, Davies and plain wall, hourly and 3-hourly; Gulf 3-hourly.  Same program as the main test.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_CB; T=c404/terrain_64.txt
for m in davies wind; do go inputs_c4_g_${m}_h1_s1 run_c4_g_${m}_h1_s1 c404/terrain_64_g.txt terrain.txt; done; touch t/s4_repeats
for h in 1 3; do for d in d j; do for m in davies wall; do go inputs_c4_${d}_${m}_f$h run_c4_${d}_${m}_f$h $T terrain.txt; done; done; done; touch t/s4_blend
for m in davies wall wind; do go inputs_c4_g_${m}_h3 run_c4_g_${m}_h3 c404/terrain_64_g.txt terrain.txt; done; touch t/s4_done
