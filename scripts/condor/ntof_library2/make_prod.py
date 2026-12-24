#!/usr/bin/env python3
"""Write the production of the 2026-12-24 n_TOF library: 500 jobs x 1e7 neutrons, binary 3163d6b_he055e49 (measured Al cascade, mechanics).  Run on lxplus.
Seeds: unique, and disjoint from every integer in any .sub under ~/condor.  The 12B sample is the test cluster 4887578 (1e7 decays), nothing more is needed."""
import glob, os, random, re
D = os.path.expanduser('~/condor/ntof/G4LIB1224'); used = set()
for f in glob.glob(os.path.expanduser('~/condor/**/*.sub'), recursive=True): used |= {int(x) for x in re.findall(r'(?<![\w.])\d{4,10}(?![\w.])', open(f, errors='ignore').read())}
r = random.Random(12241224163); seeds = []
while len(seeds) < 500:
    s = r.randrange(1, 2**31 - 1)
    if s not in used and s not in seeds: seeds.append(s)
os.makedirs(f'{D}/prod/logs', exist_ok=True)
head = f'''# n_TOF Geant4 library of 2026-12-24: 500 x 1e7 neutrons, measured Al(n,gamma) cascade, 38.3 kg Al mechanics, gaps D 26.7 B 31.4 A 27.7 C 29.1 mm, ArIso9010 720.8 Torr.
# Sized from test 4887578 (90 min median, 96 max, 840 MB, 99 % CPU): ~750 core-hours, ~800 GB.  {len(used)} earlier integers excluded from the seeds.
executable = {D}/run_g4.sh
arguments  = neutron $(tag) 10000000 $(seed) /eos/experiment/ntof/data/x17/full_sim/neutrons_thermal_ear2_g3163d6b
output     = {D}/prod/logs/$(tag).out
error      = {D}/prod/logs/$(tag).err
log        = {D}/prod/logs/prod.log
+JobFlavour = "workday"
request_cpus = 1
request_memory = 2000
requirements = (OpSysAndVer =?= "AlmaLinux9")
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
max_materialize = 250
queue tag,seed from (
'''
open(f'{D}/prod.sub', 'w').write(head + ''.join(f'  neutron_bg_job{j:03d} {s}\n' for j, s in enumerate(seeds)) + ')\n'); print('excluded', len(used), 'seeds', len(set(seeds)))
