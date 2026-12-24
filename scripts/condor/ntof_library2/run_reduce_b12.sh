#!/usr/bin/env bash
# One 12B file (1e6 decays, 10 GB) -> per-lepton truth in blocks of 2e4 events (1e5 needs 12 GB) + drift-gas steps.  Staged with eosio; nothing through /eos FUSE.  args: <job number> [truth: skip the steps]
set -eo pipefail
J=$(printf %03d "$1"); E=/eos/experiment/ntof/data/x17/full_sim; IO=/afs/cern.ch/user/d/dneff/bin/eosio; D=/afs/cern.ch/user/d/dneff/condor/ntof/G4LIB1224; G=/afs/cern.ch/work/d/dneff/git/MX17_Full_Geant_g4lib/scripts
cd "${_CONDOR_SCRATCH_DIR:-$PWD}"; F=b12_job${J}_t0.root; echo "node $(hostname) $F $(date)"; $IO in $E/b12_cfrp_ear2_g3163d6b_m2/$F ./$F
( set +u; source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh > /dev/null 2>&1; export PYTHONPATH=$G:$PYTHONPATH
  /usr/bin/time -f "truth %e s %M kB" python3 $G/same_arm_pairs.py reduce ./$F -o ./p$J --from-decay --block 10000
  [ -n "$2" ] || /usr/bin/time -f "steps %e s %M kB" python3 $D/extract_steps_b12.py ./$F ./steps.parquet 10000 )
rm -f ./$F
for f in p${J}_b*; do $IO out $f $E/angle_scale/samearm_b12_g3163d6b_m2/$f; done
[ -n "$2" ] || $IO out steps.parquet $E/angle_scale/steps_b12_g3163d6b_m2/b12_job$J.parquet; rm -f steps.parquet p${J}_b*; echo "job done $(date)"
