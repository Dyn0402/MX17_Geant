#!/usr/bin/env bash
# Per-lepton drift-gap truth (MX17_Full_Geant scripts/same_arm_pairs.py) for a list of library files, for nTof_x17
# sept26_prelim_analysis/same_chamber_g4.py.  args: <list file>; each line: <eos ROOT file> <eos output stem>
# Files are staged in and out with eosio (checksummed); nothing goes through /eos FUSE and nothing is left in scratch.
set -eo pipefail
LIST=$1; EOSIO=/afs/cern.ch/user/d/dneff/bin/eosio; G=/afs/cern.ch/work/d/dneff/git/MX17_Full_Geant_g4lib/scripts
cd "${_CONDOR_SCRATCH_DIR:-$PWD}"
echo "node $(hostname) list $LIST start $(date)"
while read -r IN OUT; do
  [ -z "$IN" ] && continue
  F=$(basename "$IN"); $EOSIO in "$IN" "./$F"
  ( set +u; source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh > /dev/null 2>&1
    /usr/bin/time -f "samearm %e s, peak %M kB" PYTHONPATH=$G:$PYTHONPATH python3 $G/same_arm_pairs.py reduce "./$F" -o ./out )
  rm -f "./$F"
  $EOSIO out out.parquet "$OUT.parquet"; $EOSIO out out.json "$OUT.json"
done < "$LIST"
echo "job done $(date)"
