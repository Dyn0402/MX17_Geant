#!/usr/bin/env bash
# run_w2_local.sh — the W2 kernel grid on ONE machine, for one insulator stack.
#
# Same products as the condor fan-out (scripts/condor/run_w2_family.sh +
# run_w2_combine.sh), with the two exact reductions of 2026-12-14:
#   --range-pinv  pseudo-inverse of R D R from the gap projector's range
#   --mirror      only Y-box families 0..gy/2 are solved; the rest are their
#                 y-mirror images (w2_validate tests 9 and 10)
# At nx = 1560 (20 µm in x) a family is N = 12 480 modes and takes ~3-4 min
# on 3 OpenBLAS threads, so one stack is ~35 families, ~1-2 h on 6 cores.
# At the production nx = 3120 a family is 8x more expensive: that is condor.
#
#   response/solver/run_w2_local.sh STACK NX OUTBASE [WORKERS] [THREADS]
#   e.g. response/solver/run_w2_local.sh prod3498A_central 1560 \
#            $WORK_DATA/board_2026-12-14/response-kernels 2 3
#
# Writes OUTBASE/<stack>_nx<NX>/slabs/ and .../products/. The slabs are
# intermediate: delete them once the products exist.
set -euo pipefail
STACK=${1:?stack}; NX=${2:?nx}; OUTBASE=${3:?outbase}
WORKERS=${4:-2}; THREADS=${5:-3}
PY=${PY:-$HOME/PycharmProjects/nTof_x17/.venv/bin/python}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
D="$OUTBASE/${STACK}_nx${NX}"
mkdir -p "$D/slabs" "$D/products" "$D/logs"
cd "$REPO"

# gy for the Y box (64 at ny = 512), from the solver itself
GY=$("$PY" -c "
from response.solver import w2_production as P
print(P.make_solver('y', nx=$NX, stack='$STACK').gy)")
HALF=$((GY / 2))

jobs=()
for f in $(seq 0 "$HALF"); do jobs+=("y $f"); done
jobs+=("x 0" "x 1")

run_one() {
    box=$1; fam=$2
    out=$(printf "%s/slabs/w2slab_%s%03d.npz" "$D" "$box" "$fam")
    [ -s "$out" ] && { echo "skip $box$fam"; return 0; }
    OPENBLAS_NUM_THREADS=$THREADS OMP_NUM_THREADS=$THREADS \
        "$PY" -m response.solver.w2_production family --box "$box" \
        --fam "$fam" --nx "$NX" --stack "$STACK" --range-pinv \
        --outdir "$D/slabs" > "$D/logs/${box}${fam}.log" 2>&1
    echo "done $box$fam $(tail -1 "$D/logs/${box}${fam}.log")"
}
export -f run_one
export D NX STACK PY THREADS

printf '%s\n' "${jobs[@]}" | xargs -P "$WORKERS" -I{} bash -c 'run_one {}'

OPENBLAS_NUM_THREADS=$((WORKERS * THREADS)) "$PY" -m response.solver.w2_production \
    combine --slabdir "$D/slabs" --outdir "$D/products" --stack "$STACK" \
    --nx "$NX" --mirror 2>&1 | tee "$D/logs/combine.log"
