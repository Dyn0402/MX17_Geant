# Full response simulation with 486 µm strips on the 780 µm pad pitch (2026-12-17)

**The strip offset reproduces the X asymmetry of chamber B in shape and size, without a fitted amplitude. It gives the right shape but half the size on chamber E, and it does not explain a constant part on chamber A.**

![simulation against data](strip780.png)

Six offsets, two treatments of the charge that lands on a gap, 3000 muons per job, 72 jobs. Production insulator, 4 MΩ/□, the October digitizer recipe (v5a) and the data's estimator and cuts.
The table gives the factor by which the simulated curve has to be multiplied to fit the data, plus a free constant (`scale.py`). The gap charge goes to the nearest strip.

| session | asymmetry: factor | asymmetry: constant | sharing: factor |
|---|---|---|---|
| B, 22 June | 1.04 ± 0.19 | −0.003 ± 0.009 | 1.13 ± 0.05 |
| E, 24 June | 2.3 ± 0.4 | +0.03 ± 0.02 | 1.47 ± 0.12 |
| A, 22 June | 0.34 ± 0.17 | −0.128 ± 0.008 | 1.05 ± 0.03 |
| A, 27 June | 0.56 ± 0.21 | −0.075 ± 0.009 | 0.94 ± 0.04 |
| B, 17 June (degraded night) | 3.5 ± 0.1 | −0.009 ± 0.005 | 2.01 ± 0.03 |
| A, 23 June (degraded night) | 1.9 ± 0.3 | −0.127 ± 0.010 | 1.30 ± 0.03 |

The degraded nights are those of `2026-10-21/FOLLOWUP.md` §13, which already advised to leave them out of sharing studies.

- **The charge that lands on a gap has to move to the nearest strip.** If it stays, the sharing varies 2 to 3 times too little and the asymmetry is close to zero.
- **Chamber A has a constant of −0.08 to −0.13** that a strip offset cannot give, since the simulated asymmetry averages to zero over the offsets. A covers only half of the offsets, so its phase and its constant are partly exchangeable. The cause is not known.
- **The sharing levels differ** (constants in `scale.txt`): the cloud width of the simulation is that of one run, not of each session.
- The phase of the data was fitted to the asymmetry (three parameters per board). The sharing was not used in that fit.
- Not varied: the sheet resistance, the strip width, the cloud width. 10° tracks almost never pass the clean-Y cut, so a third of the jobs only count in the X-only numbers.

With equal pitches the solver's matrices are 40 times smaller, so one offset takes 5 minutes on the desktop. Checks: X prompt against an independent full-grid solution 1.5e-7, shift by whole pads 2e-7.
The kernels (1.3 GB each) were deleted: `run_kernels.sh` makes them again. Inputs: lxplus `/afs/cern.ch/work/d/dneff/mx17_s1` (`clusters_ang_e17`, `calib`, `raw_asym.py`) into `$WORK_DATA/MX17_Geant/strip780/in`.

Order: `run_scan.sh` (`solve.py`, `job.sh`, `digi.py`; 7 h), `evaluate.py`, `compare.py`, `by_share.py`, `scale.py`, `figure.py`.
