#!/usr/bin/env python3
"""Write test.sub (10 jobs), prod.sub (500 x 1e7 neutrons) and the stage-2 lists of the library without the rear Al sheet. Run on lxplus in ~/condor/ntof/G4LIB1228. Submits nothing.
Seeds: unique, and disjoint from every integer in any .sub under ~/condor. Order: test.sub -> condor_budget size -> prod.sub -> stage2.sub."""
import glob, os, random, re
D = os.path.expanduser('~/condor/ntof/G4LIB1228'); E = '/eos/experiment/ntof/data/x17/full_sim'; T = 'ear2_np5a1ea47'; used = set()
for f in glob.glob(os.path.expanduser('~/condor/**/*.sub'), recursive=True):
    if not f.startswith(D): used |= {int(x) for x in re.findall(r'(?<![\w.])\d{4,10}(?![\w.])', open(f, errors='ignore').read())}
r = random.Random(12281228); seeds = []
while len(seeds) < 510:
    s = r.randrange(1, 2**31 - 1)
    if s not in used and s not in seeds: seeds.append(s)
def sub(name, exe, args, mem, var, rows, cap, flavour):
    os.makedirs(f'{D}/{name}/logs', exist_ok=True)
    open(f'{D}/{name}.sub', 'w').write(f'''# {name}: n_TOF thermal library without the rear Al sheet (nTof_x17 docs/SIPM_WALL_ALUMINIUM.md), MX17_Geant scripts/condor/ntof_library3
executable = {D}/{exe}
arguments  = {args}
output     = {D}/{name}/logs/$(tag).out
error      = {D}/{name}/logs/$(tag).err
log        = {D}/{name}/logs/{name}.log
+JobFlavour = "{flavour}"
request_cpus = 1
request_memory = {mem}
requirements = (OpSysAndVer =?= "AlmaLinux9") && (TARGET.Machine =!= "b9g34p5265.cern.ch") && (TARGET.Machine =!= "b9g34p3712.cern.ch")
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
max_materialize = {cap}
queue {var} from (
''' + ''.join(f'  {x}\n' for x in rows) + ')\n')
g = '$(tag) 10000000 $(seed) ' + E
sub('test', 'run_g4.sh', f'{g}/neutrons_thermal_{T}_test', 2000, 'tag,seed', [f'np_test{j:03d} {s}' for j, s in enumerate(seeds[500:])], 10, 'workday')
sub('prod', 'run_g4.sh', f'{g}/neutrons_thermal_{T}', 2000, 'tag,seed', [f'neutron_bg_job{j:03d} {s}' for j, s in enumerate(seeds[:500])], 250, 'workday')
os.makedirs(f'{D}/lists', exist_ok=True)
for k in range(10): open(f'{D}/lists/s2_{k}.txt', 'w').write(''.join(f'{E}/neutrons_thermal_{T} neutron_bg_job{j:03d} {E}/angle_scale {T}\n' for j in range(50 * k, 50 * k + 50)))
sub('stage2', 'run_stage2.sh', f'{D}/lists/$(tag).txt', 3000, 'tag', [f's2_{k}' for k in range(10)], 10, 'longlunch')
print('excluded integers', len(used), 'seeds', len(set(seeds)))
