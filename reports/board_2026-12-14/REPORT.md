# What the 0.50 mm readout board changes in the Geant4 simulation

2026-12-14. The simulated readout board went from the 1.70 mm body of the mechanical CAD to the 0.53 mm production
stack-up (MX17_Geant commit `e932346`; `mm_sim --cad-board` builds the old board). This report compares the two boards
with electrons, positrons and photons from 1.5 to 20 MeV in `mm_sim -m full`, and with the legacy module
(`--legacy-geometry`) that the n_TOF neutron campaign of July used. The statements on other analyses are estimates
from this scan. No analysis was rerun. The same content with figures is in `report.html` (built by `make_report.py`).

## Answer

**Energy.**
- An electron that leaves the drift gas at 7 MeV deposits 576 keV in the old board and 210 keV in the new one, a change of −365 ± 2 keV. That is −482 keV at 2 MeV and −346 keV at 14 MeV at the source.
- The energy goes into the layers behind the board. Wall + LS + CFRP deposit +438, +404, +361 and +373 keV (± 10 each) at 4, 6, 8 and 10 MeV, +64 keV at 14 MeV and 0 at 18 MeV (these electrons leave the stack).
- The sum over all volumes is unchanged from 6 to 10 MeV (differences under 20 keV).
- How the gain splits between scintillator and the CFRP vessel walls wanders with energy (+322, +304, +440, +266, +354 keV in wall + LS at 2, 4, 6, 8, 10 MeV). That is this vessel, not noise: repeat runs at 6 and 8 MeV agree within 0.02 MeV. For the n_TOF arms use the gain downstream, not the split.
- The 3 mm wall deposit falls by 20 to 56 keV at 4 to 10 MeV (3 to 8 %).
- Positrons, 20° and 30° give the same changes within 5 to 10 %.

**Reach at low energy.** The fraction of events where the primary deposits energy in the wall:

| Energy at source | Old board | New board |
|---|---|---|
| 1.5 MeV | 0.001 | 0.085 |
| 2 MeV | 0.13 | 0.33 |
| 4 MeV | 0.78 | 0.82 |
| ≥ 6 MeV | — | changes by < 0.01 |

**Scattering.**
- At 8 MeV at the source, the 68 % half-width of the projected angle behind the board is 11.3° (old) and 7.6° (new), a ratio of 0.67. Across 4 to 14 MeV the ratio is 0.67 to 0.72, and Highland gives 0.72.
- The pointing residual at the wall goes from 6.6 to 4.3 mm.
- Highland for the new board (7.4° at the 7 MeV the electron has at the board) matches the simulation within 2 %. The old board is 9 % wider than Highland, as expected for a thicker scatterer.

**Chamber signal unchanged.**
- Mean drift-gas deposit is 8.72 keV (old) and 8.73 keV (new), for about 10⁶ electrons and positrons of 4 to 18 MeV at 0, 20 and 30°.
- Fraction of events with a track returning into the gas: 0.47 % and 0.46 %, a difference of −0.007 ± 0.010 percentage points.
- Photons of 2 to 20 MeV (10⁶ per point) put energy in the drift gas in 1.0 % of events with either board, and the counts agree within Poisson errors.
- A caveat on the method: the "returning track" flag cannot separate board backscatter from delta rays that the primary throws backward inside the gas. The comparison between boards is the test. It does respond to material: the legacy module gives 0.76 %. But legacy differs from the new build in more than the board, so that is not proof that copper is the cause.

**Photons and the wall.** Photons that put energy in the wall, per million: 30529 → 29560 at 2 MeV (−3 %), 30067 → 26208 at 5 MeV (−13 %), 25882 → 22117 at 10 MeV (−15 %), 22984 → 19406 at 20 MeV (−16 %).

**Two older simulated boards.**
- The big n_TOF neutron campaign (the "nose" libraries, the July 23 production) was generated before the 6 August module refactor. It has the legacy module (`--legacy-geometry`): a 554 µm board with 104 µm of solid copper. Samples made after 6 August (C2 singles on 8 October, the EAR2 libraries) have the CAD board.
- Against legacy, the new board gives +146 to +188 keV downstream at 4 to 10 MeV (±10 keV), and a scattering angle of 7.6° against 10.7° at 8 MeV. That is the change of the whole module (mesh, resistive layer and window also differ), not of the board alone.

## Analysis numbers to revisit, in order of importance

1. **Low-energy response and trigger below 4 MeV** (`ntof_calorimetry/g4_response.py`, C2 singles on the CAD board).
   - P(plastic) goes 0.001 → 0.09 at 1.5 MeV and 0.13 → 0.33 at 2 MeV.
   - The "missing energy" floor falls by about 0.36 MeV.
   - The median deposit of stopping electrons rises by 0.3 to 0.4 MeV.
   - The kNN energy estimators trained on these singles (`mm_edep_combo.py`, T below 3.5 MeV) shift by the same amount, against their 0.45 to 0.8 MeV width.
2. **`wall_plastic.py`** (legacy sample). The new board raises the simulated plastic energy by about 0.15 MeV and lowers the wall deposit by 3 to 7 %. Both move the data/Geant4 ratios toward 1, so agreement improves.

   | | Quoted | Estimated with new board |
   |---|---|---|
   | Plastic A1 | 1.05 | ≈ 1.02 |
   | Plastic A2 | 1.03 | ≈ 1.00 |
   | Plastic C2 | 1.02 | ≈ 0.99 |
   | Plastic C1 | 1.15 | ≈ 1.12 |
   | Wall A | 0.95 | ≈ 0.98 to 1.01 |
   | Wall C | 0.96 | ≈ 0.98 to 1.01 |

   The C1 excess is not explained by the board. On a CAD sample the shift would be about +0.35 MeV (7 % at 5 MeV), and the plastic ratios would fall 2 to 5 % below 1.
3. **Scattering between chamber and counters** (`ntof_scint_stack` λ = 0.85, `track_passport` "wall follows the gap angle 0.5 in data, 0.1 in Geant4"). Both Geant4 libraries scatter 1.4 to 1.5 times too much. The explanation that these effects come from beam-electron scattering must be redone with the new board. The direction is that the Geant4 exponent rises toward the data, but I cannot size it from this scan.
4. **`same_chamber_g4.py` and `pair_sensitivity.py`** (legacy sample). Above 4 MeV the trigger fraction changes by less than 0.01. For soft legs at 1.5 to 2 MeV it rises by 0.07 to 0.1. The data/Geant4 factor of 0.10 is calibrated on the single-track rate, so it should be nearly unaffected.
5. **Gas-only analyses** (`g4_digi` libraries, pose fits, angle-distortion map, `mm_edep` simulations, γ-flash chamber response): unchanged within the backscatter limits above.

## Cross-checks and things to flag outside my scope

- **Energy lost.** Collision stopping power times thickness (my formula, not reference tables) gives 344 keV removed at 7 MeV, against 365 keV in Geant4. The simulated change is 6 % larger. I have no explanation beyond the formula's accuracy and bremsstrahlung.
- **Dylan's first check is reproduced.** At 8 MeV the whole PCB group deposits 640 keV (old) and 273 keV (new), against his 626 and 268. The gain in wall + LS is +266 keV against his +270.
- **The brief's radiation lengths do not match the model.** The brief says 0.60 % X0 for the old board and 0.42 % for the new. The model's materials give 1.26 % and 0.63 % (FR4 X0 = 16.9 cm, from the composition in `DetectorConstruction.cc`). The measured scattering supports the model.
- **`papers/paper1_v2/figs/out/material_stack.json`** sums to 0.587 % for the new board with a prepreg X0 of 19.4 cm, against the model's 16.9 cm for FR4. It needs a check.
- **Board thickness.** The old board is 1.53 mm inside the active window (the 1.70 mm is the CAD body outside it). The new board is 0.500 mm.
- **Only the board differs between the default build and `--cad-board`** (geometry dumps compared). All volumes shift rigidly by 0.51 mm, and the capsule-to-window and board-to-wall distances are unchanged.
- **MX17_Full_Geant arm placement.** `MX17_Full_Geant` uses `mmModule.readoutDepth` for the depth chain. If the wall follows the board, the wall moves about 1 mm closer to the chamber. I did not verify this, and the effect is negligible.

## Method limits

- 40° is not simulated for the counters. The wall and cells are 400 mm wide, so at 40° from the capsule the track misses them. The analysis gate |tan| < 0.5 is about 27°.
- The scattering angle comes from the Geant4 step printout of the primary, which has three significant digits, so I used only normal incidence. It includes the Rohacell, back foil and 30 mm of air, not only the board.
- The simulated counters are two 2 cm liquid cells with CFRP walls, not the plastic bars of the arms.
- The tracks start at the capsule centre, so the "8 MeV" electron reaches the board with 7.0 MeV.

## Questions

- ~~**Stephan:** what fills the CAD's 1.70 mm slot behind the board?~~ Settled by Dylan, 2026-12-17: nothing; only the 5 mm Rohacell is glued directly under the board. The 0.53 mm board numbers of this report stand.
- **Bertrand:** the EM-528 and EM-370 prepreg radiation length (glass fraction), since the model's FR4 (16.9 cm) and the material table (19.4 cm) disagree.

## Files

All in `/home/dylan/CLionProjects/MX17_Geant/reports/board_2026-12-14/`:
- `report.html` (built by `make_report.py`)
- `make_verdict.py`
- `tables/` (`summary.csv`, `diff.csv`, `diff_legacy.csv`, `photons.csv`, `angle_scatter.csv`, `sec_exponent.csv`, `expect_*.csv`, `verdict.html`)
- `figures/` (`energy_loss_and_gain.png`, `reach_fractions.png`, `spectra_E8.png`, `spectra_E4.png`, `backscatter.png`, `scattering.png`)
- `run_point.py`, `angle_run.py`, `summarize.py`, `derive.py`, `expectations.py`, `make_figures.py`
- `jobs/` (job lists)

Per-event reductions (270 MB, regenerable) are in `/media/ucla/work/board_2026-12-14/g4-consequences/reduced/`. The ROOT event files were deleted after reduction, and the mm_sim build is in `build/` there.
