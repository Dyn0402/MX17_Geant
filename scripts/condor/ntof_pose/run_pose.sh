#!/usr/bin/env bash
# Capsule at the measured position (nTof_x17 capsule_b12, 2026-12-25) against the drawn one: Geant4 + per-lepton pair truth in one job.
# Same geometry, gas, gaps, mechanics and Al cascade as the library g3163d6b; captures in the capsule's Al are enhanced x20 (event weight 1/20).
#   args: <mode b12_moved|cap_moved|cap_drawn> <tag> <nevents> <seed> <eos dir for ROOT> <eos dir for pair truth>
set -eo pipefail
MODE=$1; TAG=$2; NEV=$3; SEED=$4; EOSDIR=$5; PAIRS=$6
L=/afs/cern.ch/work/d/dneff/git/MX17_Full_Geant_g4lib; EXE=$L/bin/mx17_full_sim_459c06b_he055e49; EOSIO=/afs/cern.ch/user/d/dneff/bin/eosio
POSE="--capsule-pose -12.2,-35,-5.7,-0.082,0.097"; BEAM="--beam-offset -6.2 -5.7"
cd "${_CONDOR_SCRATCH_DIR:-$PWD}"
N="--neutron $L/data/Final_evaluated_flux_Phase4_EAR2.root $L/data/ear2_profile_july2021_L19.3.root --emin 0.001 --emax 2.0 --al-cascade --bias-capsule 20"; RED=""
case $MODE in
  b12_moved) SRC="--ion 5:12 --pair-vertex-lib $L/data/geometry/b12_cfrp_ear2_pose1225.csv --pair-vertex-vol He3Cap_CFRP $POSE"; RED="--block 10000 --from-decay";;
  cap_moved) SRC="$N $POSE $BEAM";;
  cap_drawn) SRC="$N";;
  *) echo "bad mode $MODE"; exit 1;;
esac
echo "node $(hostname) mode $MODE tag $TAG seed $SEED n $NEV start $(date)"
( set +u; source $L/scripts/setup_lxplus.sh > /dev/null 2>&1
  $EXE -t 1 -n $NEV -o ./$TAG -s $SEED -g ArIso9010 $SRC --mechanics $L/data/geometry/ntof_mechanics_g4.csv \
       --drift-gaps 26.7,31.4,27.7,29.1 --gas-pressure-torr 720.8 > $TAG.g4.log 2>&1 ) || { echo "mx17_full_sim failed"; tail -40 $TAG.g4.log; exit 1; }
need() { grep -q -- "$1" $TAG.g4.log || { echo "missing in log: $1"; tail -40 $TAG.g4.log; exit 1; }; }
need "Run Summary"; need "--mechanics: placed"
[ "$(grep -c "Drift gap    : arm" $TAG.g4.log)" = 4 ] || { echo "drift gaps not applied"; exit 1; }
[ $MODE = cap_drawn ] || need "--capsule-pose: tip at (-9.35"
[ $MODE = b12_moved ] || { need "al-cascade: measured .* in 1 capture model"; need "He3Cap_Al)"; }
echo "g4 done $(date); $(stat -c %s ${TAG}_t0.root) bytes"
( set +u; source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh > /dev/null 2>&1
  python3 $L/scripts/same_arm_pairs.py reduce ./${TAG}_t0.root -o ./pairs_$TAG $RED | tail -2 )
tar cf pairs_$TAG.tar pairs_$TAG*.parquet pairs_$TAG*.json; echo "pairs done $(date)"
$EOSIO out ${TAG}_t0.root $EOSDIR/${TAG}_t0.root; $EOSIO out pairs_$TAG.tar $PAIRS/pairs_$TAG.tar
tail -4 $TAG.g4.log; rm -f $TAG.g4.log ${TAG}_t0.root pairs_$TAG*; echo "job done $(date)"
