#!/bin/bash
# night.sh: the night's GPU work after stage5b, program erf_MX.  Evaluation cases first, five runs each, whichever is ready; while none is, the main runs once more (run_m_*), so that the GPU never waits for the download.
cd "$HOME/ERF-port-runs"; until [ -e t/s5_h6 ]; do sleep 3; done; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_MX
M=(); for c in d j g; do for m in davies wall wind dfull davin; do M+=(${c}_${m}_h1); done; done; for c in d j g; do for m in davies wall wind; do M+=(${c}_${m}_h3); done; done; for c in d j; do for m in dfull davin; do M+=(${c}_${m}_h3); done; done
M+=(d_davies_h2 d_wall_h2 d_wind_h2 j_davies_h2 d_davies_f1 d_wall_f1 j_davies_f1 j_wall_f1 d_davies_f3 d_wall_f3 j_davies_f3 j_wall_f3 g_davies_f1 g_davies_f3 g_wall_f3 d_davies_h1_s1 d_wind_h1_s1 g_davies_h1_s1 g_wind_h1_s1 d_davies_h1_big j_davies_h1_big)
G() { T=c404/terrain_64; [[ $1 = *_big ]] && T=c404/terrain_96; [[ $1 = g_* ]] && T=${T}_g; go inputs_c4_$1 run_m_$1 $T.txt terrain.txt; }
i=0; while :; do e=; for n in 1 2 3 4 5 6 7; do [ -e t/e${n}_ready ] && [ ! -e t/s7_e$n ] && { e=$n; break; }; done
 if [ -n "$e" ]; then for m in davies_h1 wall_h1 wind_h1 davies_h3 davies_f1; do go inputs_c4_e${e}_$m run_c4_e${e}_$m c404/terrain_64_e$e.txt terrain.txt; done; touch t/s7_e$e; [ $(ls t/s7_e? | wc -l) = 7 ] && touch t/s7_done
 elif [ $i -lt ${#M[@]} ]; then G ${M[$i]}; i=$((i+1))
 elif [ -e t/s7_done ]; then break; else sleep 5; fi; done; touch t/night_done
