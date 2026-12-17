#!/bin/bash
# the scan: 6 offsets x (charge on a gap stays / goes to the nearest strip edge) x 3 angle files x 2 seeds; 6 at a time
cd "$(dirname "$0")"; ./run_kernels.sh
for s in 5 6; do for a in th00 thy05 thy10; do for u in 200 390 300 100 0 -200; do for f in 0 1; do echo $u $f $a $s; done; done; done; done | xargs -P 6 -L 1 ./job.sh
