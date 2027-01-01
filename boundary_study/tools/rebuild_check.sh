#!/bin/bash
# rebuild_check.sh: the program built again from the committed source (d709d0ada's, tag RB): December, gentle zone, hourly; compared with the scored run of erf_MX.
cd "$HOME/ERF-port-runs"; source <(sed -n '/^go() {/,/return \$rc; }/p' tools/r48.sh); B=erf_RB
go inputs_c4_d_davies_h1 run_rb_d_davies_h1 c404/terrain_64.txt terrain.txt
