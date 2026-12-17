#!/usr/bin/env bash
# n_TOF EAR2 thermal-neutron Geant4 library, binary 1d69adf_h281eee1 (2026-12-17, ledger audit; gas ArIso9010 = 90/10): one job = NEV neutrons.
# Everything is written in the condor scratch dir; the ROOT file goes to EOS with eosio (xrdcp, adler32-verified),
# which deletes the local copy. Nothing is read or written through /eos FUSE.
#   args: <tag> <nevents> <seed> <gas> <emin_eV> <emax_eV> <eos output dir>
set -eo pipefail
TAG=$1; NEV=$2; SEED=$3; GAS=$4; EMIN=$5; EMAX=$6; EOSDIR=$7
L=/afs/cern.ch/work/d/dneff/git/MX17_Full_Geant_g4lib
EXE=$L/bin/mx17_full_sim_1d69adf_h281eee1      # frozen copy: Full_Geant 1d69adf (gas ArIso9010, geometry print) + MX17_Geant header 281eee1 (ledger audit 2026-12-17)
EOSIO=/afs/cern.ch/user/d/dneff/bin/eosio
cd "${_CONDOR_SCRATCH_DIR:-$PWD}"
echo "node $(hostname) tag $TAG seed $SEED n $NEV gas $GAS E $EMIN-$EMAX eV start $(date)"
( set +u; source $L/scripts/setup_lxplus.sh > /dev/null 2>&1
  $EXE -t 1 -n $NEV -o ./$TAG -s $SEED -g $GAS \
       --neutron $L/data/Final_evaluated_flux_Phase4_EAR2.root $L/data/ear2_profile_july2021_L19.3.root \
       --emin $EMIN --emax $EMAX > $TAG.g4.log 2>&1 ) || { echo "mx17_full_sim failed"; tail -40 $TAG.g4.log; exit 1; }
grep -q "Run Summary" $TAG.g4.log || { echo "no Run Summary"; tail -40 $TAG.g4.log; exit 1; }
if grep -q "Overlap is detected" $TAG.g4.log; then echo "geometry overlap"; grep -A6 "Overlap is detected" $TAG.g4.log | head -30; exit 1; fi
echo "g4 done $(date); $(ls -la ${TAG}_t0.root | awk "{print \$5}") bytes"
$EOSIO out ${TAG}_t0.root $EOSDIR/${TAG}_t0.root
grep -v "Checking overlaps" $TAG.g4.log | head -60; echo ...; tail -15 $TAG.g4.log
rm -f $TAG.g4.log ${TAG}_t0.root
echo "job done $(date)"
