#!/usr/bin/env bash
# n_TOF EAR2 Geant4 library of 2026-12-24, binary 3163d6b_he055e49: measured Al capture cascade, aluminium mechanics, and a separate 12B sample.
# Geometry, gas and gaps as the library of 2026-12-23 (ArIso9010, 720.8 Torr, gaps D 26.7 B 31.4 A 27.7 C 29.1 mm).
# Written in the condor scratch dir; the ROOT file goes to EOS with eosio (checksummed). Nothing goes through /eos FUSE.
#   args: <mode neutron|b12|casc|mech> <tag> <nevents> <seed> <eos output dir>
set -eo pipefail
MODE=$1; TAG=$2; NEV=$3; SEED=$4; EOSDIR=$5
L=/afs/cern.ch/work/d/dneff/git/MX17_Full_Geant_g4lib; EXE=$L/bin/mx17_full_sim_3163d6b_he055e49; EOSIO=/afs/cern.ch/user/d/dneff/bin/eosio
cd "${_CONDOR_SCRATCH_DIR:-$PWD}"
MECH="--mechanics $L/data/geometry/ntof_mechanics_g4.csv"
case $MODE in
  neutron) SRC="--neutron $L/data/Final_evaluated_flux_Phase4_EAR2.root $L/data/ear2_profile_july2021_L19.3.root --emin 0.001 --emax 2.0 --al-cascade";;
  casc)    SRC="--neutron $L/data/Final_evaluated_flux_Phase4_EAR2.root $L/data/ear2_profile_july2021_L19.3.root --emin 0.001 --emax 2.0 --al-cascade"; MECH="";;   # factorial test: cascade only
  mech)    SRC="--neutron $L/data/Final_evaluated_flux_Phase4_EAR2.root $L/data/ear2_profile_july2021_L19.3.root --emin 0.001 --emax 2.0";;                          # factorial test: mechanics only
  b12)     SRC="--ion 5:12 --pair-vertex-lib $L/data/geometry/b12_cfrp_ear2.csv --pair-vertex-vol He3Cap_CFRP";;
  *) echo "bad mode $MODE"; exit 1;;
esac
echo "node $(hostname) mode $MODE tag $TAG seed $SEED n $NEV start $(date)"
( set +u; source $L/scripts/setup_lxplus.sh > /dev/null 2>&1
  $EXE -t 1 -n $NEV -o ./$TAG -s $SEED -g ArIso9010 $SRC $MECH \
       --drift-gaps 26.7,31.4,27.7,29.1 --gas-pressure-torr 720.8 > $TAG.g4.log 2>&1 ) || { echo "mx17_full_sim failed"; tail -40 $TAG.g4.log; exit 1; }
grep -q "Run Summary" $TAG.g4.log || { echo "no Run Summary"; tail -40 $TAG.g4.log; exit 1; }
[ "$(grep -c "Drift gap    : arm" $TAG.g4.log)" = 4 ] || { echo "drift gaps not applied"; exit 1; }
[ $MODE = casc ] || grep -q -- "--mechanics: placed" $TAG.g4.log || { echo "mechanics not placed"; exit 1; }
[ $MODE = b12 ] || [ $MODE = mech ] || grep -q "al-cascade: measured .* in 1 capture model" $TAG.g4.log || { echo "Al cascade not installed"; exit 1; }
echo "g4 done $(date); $(stat -c %s ${TAG}_t0.root) bytes"
$EOSIO out ${TAG}_t0.root $EOSDIR/${TAG}_t0.root
grep "mechanics: placed\|al-cascade\|Mode  " $TAG.g4.log; tail -5 $TAG.g4.log
rm -f $TAG.g4.log ${TAG}_t0.root
echo "job done $(date)"
