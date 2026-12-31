#!/bin/bash
# r96b.sh: 96 cells against radar with every fix, dt 3 s: the August forms of Davies and NSCBC, and NSCBC with characteristic outflow (settings as in inputs_b3_*).
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_SW; T=run_RN_morr/terrain_3km_96x96_ocean.txt; D=decks/inputs_rain_morr
sed 's/^erf.real_width = .*/erf.real_width = 10\nerf.bdy_nudge_factor = 2.5/' $D > decks/inputs_96_davies_aug
for o in aug:false char:true; do sed "s/^erf.real_width = .*/erf.real_width = 0\nerf.nscbc = true\nerf.nscbc_inflow_density = true\nerf.nscbc_characteristic_outflow = ${o#*:}\nerf.nscbc_sigma = 0.25/" $D > decks/inputs_96_nscbc_${o%:*}; done
for a in nscbc_char nscbc_aug davies_aug; do go inputs_96_$a run_96_$a $T $(basename $T); done
