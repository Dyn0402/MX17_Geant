#!/usr/bin/env bash
# Stage 2 of the n_TOF library (binary 6040c32_he055e49): for each line of a list file, one Geant4 ROOT file -> its prompt
# DriftGas steps (arms 2, 3 = A, C) and the gap/wall reduction. Same python as the October make_ear2_subs.sh jobs
# (~/condor/mx17_digi_steps/extract_steps.py, and reduce_gap_wall.py with the memory-light EventTree join of
# 2026-12-17: identical output, 1.6 GB peak instead of 16 GB). The ROOT file is staged in with eosio and both
# parquet files go out with eosio (checksummed). Nothing is read or written through /eos FUSE; nothing is left
# in scratch. Several files per job, so that a job runs 20-40 min.
#   args: <list file>; each line: <eos ROOT file> <eos steps parquet> <eos reduce parquet>
set -eo pipefail
LIST=$1
EOSIO=/afs/cern.ch/user/d/dneff/bin/eosio
D=/afs/cern.ch/user/d/dneff/condor/ntof/G4LIB1223
cd "${_CONDOR_SCRATCH_DIR:-$PWD}"
echo "node $(hostname) list $LIST start $(date)"
while read -r IN OSTEP ORED; do
  [ -z "$IN" ] && continue
  echo "== $IN $(date +%T)"
  F=$(basename "$IN")            # keep the job name: extract_steps.py writes it into the file column
  $EOSIO in "$IN" "./$F"
  ( set +u; source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh > /dev/null 2>&1
    /usr/bin/time -f "steps  %e s, peak %M kB" python3 /afs/cern.ch/user/d/dneff/condor/mx17_digi_steps/extract_steps.py "./$F" ./s.parquet --arms 2 3
    /usr/bin/time -f "reduce %e s, peak %M kB" python3 $D/reduce_gap_wall.py "./$F" ./r.parquet --step 1000000 )
  rm -f "./$F"
  $EOSIO out s.parquet "$OSTEP"
  $EOSIO out r.parquet "$ORED"
done < "$LIST"
echo "job done $(date)"
