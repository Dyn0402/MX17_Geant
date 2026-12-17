#!/bin/bash
# job.sh U FUNNEL ANGLE SEED [RHO_TAG=4] : one digitizer run (v5a recipe of October, run_xoff_job.sh) + raw_asym.py on X and Y. Decoded ROOT is deleted.
set -euo pipefail
U=$1; F=$2; ANG=$3; SEED=$4; RHO=${5:-4}; HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(cd $HERE/../../.. && pwd); W=${WORK_DATA:?}/MX17_Geant/strip780
PY=~/PycharmProjects/nTof_x17/.venv/bin/python; TAG=u${U}_f${F}_r${RHO}_${ANG}_s${SEED}; [ -s $W/npz/${TAG}_y.npz ] && exit 0
T=$W/out/$TAG; rm -rf $T; mkdir -p $T/dec; cd $REPO
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MX17_SKIP_HEADER_CHECK=1 MX17_GAS_TABLE=$REPO/design/gas/drift_velocity_Ar_iC4H10_95_5_H2O_1.0.json
# loading the kernel peaks at 12 GB for ~15 s (5-6 GB after): one job loads at a time, and only with 18 GB free (seven at once ran out of memory)
exec 9> /dev/shm/strip780.lock; flock 9; until [ $(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo) -ge 18 ]; do sleep 5; done; (sleep 30) & exec 9>&-
SC=$(python3 -c "print((390-($U))%780)"); SG=$(printf '%+d' $U)
$PY -u $HERE/digi.py $SC $W/in/mx17_muons_3k_ang_${ANG}_e17_t0.root --run-config $W/in/run_config_sat_det3.json --detector mx17_3 \
  --kernel $W/kern/greens_comb_w2_p780_u${SG}_rho${RHO}M.npz --calib $W/in/aval_calib_meshfield_nc1_pooled.json --noise $W/in/noise_det3_satscan_feu07_cmq.json \
  --decoded-out $T/dec/sim_$TAG --decoded-tag ${TAG}_000 --ion-model reconstructed --ion-mobility K0=2.05 --drift-gap-mm 26.5 --feedback-bg 0.45 --feedback-spread-um 150 \
  --shaper-tp-ns 166 --wiring connector-inverted --seed $SEED --gap-funnel $F --gap-funnel-width-um 486 ${MAXEV:+--max-events $MAXEV} --out $T/s.json > $W/npz/$TAG.log 2>&1
for v in "7 x" "8 y"; do set -- $v; $PY $W/in/raw_asym.py $T/dec $1 $W/npz/${TAG}_$2.npz --files 1 >> $W/npz/$TAG.log 2>&1; done
rm -rf $T; tail -1 $W/npz/$TAG.log | cut -c1-120
