#!/bin/bash
# check48.sh: C at cut 20 m/s and C at 12 with the thin zone, 600 steps on 48 cells; both must finish. Writes tools/modal_ok.
cd "$HOME/ERF-port-runs"; exec 9>gpu.lock; flock 9; source <(sed -n '/^py()/,/^  grep -aiE/p' tools/check_ports.sh); B=$PWD/bin; A="erf.check_per=-1 amr.check_per=-1"
run m48_modal erf_MO2 decks/inputs_nscbc_modal_48 max_step=600 erf.plot_per_1=100000; run m48_hyb erf_MO2 decks/inputs_nscbc_hybrid_48 max_step=600 erf.plot_per_1=100000
ls -d t/m48_{modal,hyb}/plt00600 >/dev/null && touch tools/modal_ok && echo "BOTH FINISHED"; flock -u 9
