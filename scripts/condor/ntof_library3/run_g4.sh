#!/usr/bin/env bash
# n_TOF EAR2 thermal library WITHOUT the rear Al sheet of the SiPM walls, capsule where we measured it (2026-12-28; nTof_x17 docs/SIPM_WALL_ALUMINIUM.md).
# Changes against the library g3163d6b: mechanics table without the sheet; capsule pose (12B tracks); wrap density x1.77 (12.0 g of fibre, published liner);
# beam offset as in the room study; --skim: only events that can pass the trigger are written (loose: 0.2 MeV in a wall bar, 1.5 MeV in a plastic, 0.5 MIP is 0.24 and 1.67).
# Works in the condor scratch dir; output to EOS with eosio (checksummed). Nothing goes through /eos FUSE.
#   args: <tag> <nevents> <seed> <eos output dir> [extra Geant4 options, '@' for spaces]
set -eo pipefail
TAG=$1; NEV=$2; SEED=$3; EOSDIR=$4; OPT=$(echo "${5:-}" | sed 's/@/ /g')
L=/afs/cern.ch/work/d/dneff/git/MX17_Full_Geant_np; EXE=$L/bin/mx17_full_sim_5a1ea47_he055e49; EOSIO=/afs/cern.ch/user/d/dneff/bin/eosio
cd "${_CONDOR_SCRATCH_DIR:?set it to a scratch dir}"
echo "node $(hostname) tag $TAG seed $SEED n $NEV opt '$OPT' start $(date)"
( set +u; source $L/scripts/setup_lxplus.sh > /dev/null 2>&1
  $EXE -t 1 -n $NEV -o ./$TAG -s $SEED -g ArIso9010 --neutron $L/data/Final_evaluated_flux_Phase4_EAR2.root $L/data/ear2_profile_july2021_L19.3.root \
       --emin 0.001 --emax 2.0 --al-cascade --mechanics $L/data/geometry/ntof_mechanics_g4.csv --capsule-pose -12.2,-35,-5.7,-0.082,0.097 --cfrp-scale 1.77 \
       --beam-offset -2.2 -1.2 --drift-gaps 26.7,31.4,27.7,29.1 --gas-pressure-torr 720.8 --skim 0.2:1.5 $OPT > $TAG.g4.log 2>&1 ) || { echo "Geant4 failed"; tail -40 $TAG.g4.log; exit 1; }
need(){ grep -q -- "$1" $TAG.g4.log || { echo "missing in the log: $1"; tail -40 $TAG.g4.log; exit 1; }; }
need "Run Summary"; need "--mechanics: placed"; need "--capsule-pose: tip"; need "--cfrp-scale"; need "al-cascade: measured .* in 1 capture model"; need "--skim: kept .* of $NEV events"
[ "$(grep -c "Drift gap    : arm" $TAG.g4.log)" = 4 ] || { echo "drift gaps not applied"; exit 1; }
grep -h "mechanics: placed\|capsule-pose\|cfrp-scale\|al-cascade: measured\|--skim: kept\|Mode  " $TAG.g4.log
echo "$(stat -c %s ${TAG}_t0.root) bytes"; SK=$(ls ${TAG}*_skim.csv); $EOSIO out $SK $EOSDIR/${TAG}_skim.csv; $EOSIO out ${TAG}_t0.root $EOSDIR/${TAG}_t0.root
rm -f $TAG.g4.log; echo "job done $(date)"
