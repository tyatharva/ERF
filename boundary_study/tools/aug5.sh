#!/bin/bash
# aug5.sh: with aug3 (nscbcmass, wall) a 2 x 2 in August's code, buoyancy 1, mass controller on in all: NSCBC's wall on/off x 10-cell moisture-only zone on/off.
# nscbc_parts=0 with nscbc_lateral=1 leaves the driving data at the wall, no wind/theta zone, and the moisture zone; real_width=0 takes the moisture zone away. If width 0 fails, width 1.
cd "$HOME/ERF-port-runs"
tools/aug2.sh wall_moist 1 erf.nscbc_parts=0 erf.nscbc_mass_tau=60
tools/aug2.sh nscbc_nomoist 1 erf.nscbc_mass_tau=60 erf.real_width=0
[ -e aug/run_nscbc_nomoist/plt14416 ] || tools/aug2.sh nscbc_nomoist1 1 erf.nscbc_mass_tau=60 erf.real_width=1
until grep -q "aug wall exit" aug3.out; do sleep 10; done
[ -e aug/run_wall/plt14416 ] || tools/aug2.sh wall1 0 erf.real_width=1
