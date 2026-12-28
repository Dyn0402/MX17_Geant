#!/usr/bin/env bash
# Stage 2: for each library file, drift-gas steps of A and C, gap/wall reduction, and the per-lepton pair truth. Skimmed files are ~1 MB, so one job does 50 files.
#   args: <list file>; each line: <eos dir of the library> <file stem> <eos dir angle_scale> <library tag>
set -eo pipefail
EOSIO=/afs/cern.ch/user/d/dneff/bin/eosio; C=/afs/cern.ch/user/d/dneff/condor; G=/afs/cern.ch/work/d/dneff/git/MX17_Full_Geant_np/scripts
cd "${_CONDOR_SCRATCH_DIR:?set it to a scratch dir}"; echo "node $(hostname) list $1 start $(date)"
set +u; source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh > /dev/null 2>&1; set -u
while read -r IN F A T; do
  [ -z "$IN" ] && continue
  $EOSIO in $IN/${F}_t0.root ./${F}_t0.root
  python3 $C/mx17_digi_steps/extract_steps.py ./${F}_t0.root ./s.parquet --arms 2 3
  python3 $C/ntof/G4LIB1223/reduce_gap_wall.py ./${F}_t0.root ./r.parquet --step 1000000
  python3 $G/same_arm_pairs.py reduce ./${F}_t0.root -o ./p
  $EOSIO out s.parquet $A/steps_$T/$F.parquet; $EOSIO out r.parquet $A/neutrons_$T/$F.parquet; $EOSIO out p.parquet $A/samearm_$T/$F.parquet; $EOSIO out p.json $A/samearm_$T/$F.json
  rm -f ${F}_t0.root s.parquet r.parquet p.parquet p.json
done < "$1"
echo "job done $(date)"
