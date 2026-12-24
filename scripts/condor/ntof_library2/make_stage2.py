#!/usr/bin/env python3
"""Stage 2 of the 2026-12-24 library: 25 jobs x 20 files each for (a) drift-gas steps + gap/wall reduction and (b) per-lepton pair truth.  The runners are those of G4LIB1223 (unchanged); only lists and outputs are new.
Run on lxplus after all 500 files are on EOS."""
import os
H = os.path.expanduser('~/condor/ntof'); D = H + '/G4LIB1224'; O = H + '/G4LIB1223'; E = '/eos/experiment/ntof/data/x17/full_sim'; I = E + '/neutrons_thermal_ear2_g3163d6b'; A = E + '/angle_scale'
have = {f for f in os.listdir(I) if os.path.getsize(f'{I}/{f}') > 1.3e9}; want = [f'neutron_bg_job{j:03d}_t0.root' for j in range(500)]; miss = [f for f in want if f not in have]
if miss: raise SystemExit(f'{len(miss)} files missing or small: {miss[:5]}')
for d in ('steps', 'neutrons', 'samearm'): os.makedirs(f'{A}/{d}_ear2_g3163d6b', exist_ok=True)
for d in ('stage2/logs_steps', 'stage2/logs_pairs'): os.makedirs(f'{D}/{d}', exist_ok=True)
for k in range(25):
    J = range(20 * k, 20 * k + 20)
    open(f'{D}/stage2/steps_{k}.txt', 'w').write(''.join(f'{I}/{want[j]} {A}/steps_ear2_g3163d6b/neutron_bg_job{j:03d}.parquet {A}/neutrons_ear2_g3163d6b/neutron_bg_job{j:03d}.parquet\n' for j in J))
    open(f'{D}/stage2/pairs_{k}.txt', 'w').write(''.join(f'{I}/{want[j]} {A}/samearm_ear2_g3163d6b/p{j:03d}\n' for j in J))
for n, exe, mem in (('steps', O + '/run_stage2.sh', 2500), ('pairs', O + '/samearm/run_samearm.sh', 4000)):
    open(f'{D}/stage2/{n}.sub', 'w').write(f'''executable = {exe}
arguments = {D}/stage2/{n}_$(k).txt
output = {D}/stage2/logs_{n}/$(k).out
error = {D}/stage2/logs_{n}/$(k).err
log = {D}/stage2/logs_{n}/{n}.log
+JobFlavour = "workday"
request_cpus = 1
request_memory = {mem}
requirements = (OpSysAndVer =?= "AlmaLinux9")
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
queue k in ({' '.join(map(str, range(25)))})
''')
print('written')
