#!/usr/bin/env python3
"""Write the 5e9-neutron n_TOF library production files (500 jobs x 1e7) for binary 6040c32_he055e49, gas ArIso9010, 720.8 Torr, drift gaps D 26.7 B 31.4 A 27.7 C 29.1 mm (Dylan 2026-12-23).
Seeds: unique, and disjoint from every seed in any .sub under ~/condor (October library, G4LIB1216 tests, old prod)."""
import glob, os, random, re
D = os.path.expanduser("~/condor/ntof/G4LIB1223/prod")
TAG = "he055e49"
NJ, NEV, PER = 500, 10_000_000, 20
used = set()
for f in glob.glob(os.path.expanduser("~/condor/**/*.sub"), recursive=True):
    col = None
    for line in open(f, errors="ignore"):
        q = re.match(r"\s*queue\s+([\w,\s]+?)\s+from\s*\(", line)
        if q:
            names = [n.strip() for n in q.group(1).split(",")]
            col = names.index("seed") if "seed" in names else None
            continue
        if line.strip().startswith(")"):
            col = None
        elif col is not None:
            parts = [x.strip() for x in line.split(",")]
            if len(parts) > col and parts[col].isdigit():
                used.add(int(parts[col]))
rng = random.Random(20261223)
seeds = []
while len(seeds) < NJ:
    s = rng.randrange(1, 2**31 - 1)
    if s not in used and s not in seeds: seeds.append(s)
out = f"/eos/experiment/ntof/data/x17/full_sim/neutrons_thermal_ear2_{TAG}"
hdr = f"""# n_TOF EAR2 thermal-neutron Geant4 library: 500 jobs x 1e7 = 5e9 neutrons (Dylan 2026-12-17: "5 billion"). Submit approved by Dylan 2026-12-23.
# Drift gaps D 26.7, B 31.4, A 27.7, C 29.1 mm (nTof_x17 rerun/ntof/pass2/gaps/report.html), 720.8 Torr.
# Binary mx17_full_sim_6040c32_he055e49 (Full_Geant 6040c32 + MX17_Geant header e055e49, audited against nTof_x17
# docs/detector_spec/DECISIONS_LEDGER_2026-12-17.md). Gas ArIso9010 = Ar/iC4H10 90/10, the n_TOF production gas
# (the earlier proposal ran ArIso = 95/5, the bench gas). 1 meV - 2 eV, Phase-4 flux, L19.3 profile, as the October library.
# Seeds unique and disjoint from every seed in ~/condor/**/*.sub ({len(used)} checked). Sized from test 4887233
# (56 min median, 95 min max, 883 MB peak, 99 % CPU). ~500 core-hours.
# max_materialize 250 (about 3 h of wall). Stage 2 (steps + reduction) follows with stage2_prod.sub.
# Submit from this directory with logs/ empty: condor_submit neutrons_prod.sub
executable             = /afs/cern.ch/user/d/dneff/condor/ntof/G4LIB1223/run_neutron_job.sh
arguments              = $(tag) $(nevents) $(seed) $(gas) $(emin) $(emax) {out} 26.7,31.4,27.7,29.1
output                 = /afs/cern.ch/user/d/dneff/condor/ntof/G4LIB1223/prod/logs/$(tag).out
error                  = /afs/cern.ch/user/d/dneff/condor/ntof/G4LIB1223/prod/logs/$(tag).err
log                    = /afs/cern.ch/user/d/dneff/condor/ntof/G4LIB1223/prod/logs/prod.log
+JobFlavour            = "workday"
request_cpus           = 1
request_memory         = 2000
requirements           = (OpSysAndVer =?= "AlmaLinux9")
should_transfer_files  = YES
when_to_transfer_output = ON_EXIT
max_materialize        = 250
queue tag,nevents,seed,gas,emin,emax from (
"""
with open(f"{D}/neutrons_prod.sub", "w") as f:
    f.write(hdr)
    for j, s in enumerate(seeds):
        f.write(f"  neutron_bg_job{j:03d}, {NEV}, {s}, ArIso9010, 0.001, 2.0\n")
    f.write(")\n")
for old in glob.glob(f"{D}/stage2_list*.txt"): os.remove(old)
nl = NJ // PER
for k in range(nl):
    with open(f"{D}/stage2_list{k}.txt", "w") as f:
        for j in range(k * PER, (k + 1) * PER):
            f.write(f"{out}/neutron_bg_job{j:03d}_t0.root "
                    f"/eos/experiment/ntof/data/x17/full_sim/angle_scale/steps_ear2_{TAG}/s{j:03d}.parquet "
                    f"/eos/experiment/ntof/data/x17/full_sim/angle_scale/neutrons_ear2_{TAG}/r{j:03d}.parquet\n")
s2 = open(f"{D}/stage2_prod.sub").read()
s2 = re.sub(r"^# PROPOSED.*\n(#.*\n)*", f"# Stage 2 of the 5e9 library (NOT SUBMITTED): steps + gap/wall reduction of the {NJ} ROOT files, {PER} files per job,\n"
            f"# {nl} jobs (about 30 min, 1.7 GB peak each; test 4883156: 83 s and 1.66 GB per file). Submit after all {NJ}\n"
            f"# files of neutrons_prod.sub are on EOS.\n", s2, count=1)
s2 = re.sub(r"queue k from \((.|\n)*\)\s*$", "queue k from (\n" + "".join(f"{k}\n" for k in range(nl)) + ")\n", s2)
open(f"{D}/stage2_prod.sub", "w").write(s2)
print(len(used), "seeds checked;", NJ, "jobs;", nl, "stage-2 lists; out", out)
