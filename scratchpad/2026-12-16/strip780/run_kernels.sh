#!/bin/bash
# kernels for the offsets of the scan (about 6 min each on 14 cores)
cd "$(dirname "$0")/../../.."; W=${WORK_DATA:?}/MX17_Geant/strip780; mkdir -p $W/kern
for u in ${@:-390 300 100 0 -200}; do f=$W/kern/greens_comb_w2_p780_u$(printf '%+d' $u)_rho4M.npz; [ -s $f ] || ~/PycharmProjects/nTof_x17/.venv/bin/python scratchpad/2026-12-16/strip780/solve.py $u $W/kern > $W/kern/u$u.log 2>&1; done
