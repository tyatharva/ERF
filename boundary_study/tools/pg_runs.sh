#!/bin/bash
# pg_runs.sh: the eight schemes for 3 h with the full pressure gradient, moved driving files, hydrometeors at inflow and the corrected
# NSCBC. The gravity-wave form uses erf_MO and runs only if its checks passed (tools/modal_ok); the others use erf_HY.
cd "$HOME/ERF-port-runs"
one() { tools/arm.sh ${1}_pg $2 run_PG_$1 > PG_$1.txt 2>&1; echo "$1 exit $?"; grep -E '^==|^wall|^nscbc|^davies|^open' PG_$1.txt; }
done_modal=0
for a in wall_only davies_aug nscbc_aug nscbc_paper davies_wrf nscbc_char open_outflow; do
  one $a erf_HY
  [ $done_modal = 0 ] && [ -e tools/modal_ok ] && { one nscbc_modal erf_MO; done_modal=1; }
done
[ $done_modal = 1 ] || { [ -e tools/modal_ok ] && one nscbc_modal erf_MO || echo "nscbc_modal not run: its checks have not passed"; }
