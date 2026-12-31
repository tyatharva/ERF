#!/bin/bash
# ab_runs.sh <binary>: the seven schemes for 3 h with moved driving files, hydrometeors at inflow and the corrected NSCBC.
cd "$HOME/ERF-port-runs"
for a in wall_only nscbc_aug nscbc_paper davies_wrf davies_aug open_outflow nscbc_char; do
  tools/arm.sh ${a}_ab $1 run_AB_$a > AB_$a.txt 2>&1; echo "$a exit $?"; grep -E '^==|^wall|^nscbc|^davies|^open' AB_$a.txt; done
