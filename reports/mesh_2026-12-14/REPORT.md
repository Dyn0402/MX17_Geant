# The Asada MS-400/19 mesh in the Geant4 module, against the mesh we had

2026-12-14. The mesh of the chambers is Asada MS-400/19 with the 23 µm calender (Dylan, 2026-12-14;
https://asadamesh-global.com/en/product-introduction/product_information/hardmesh_type_ms/). This report says how the
mesh in `shared/MX17ModuleGeometry.hh` changed and what the change does in the simulation. The numbers are in
`compare.md` and `compare.json`, made by `compare.py`.

## Answer

The new mesh holds four times more steel than the mesh we had in Geant4. The chamber signal changes by half a percent.
The fraction of events with a track that returns into the drift gas rises from 0.44 % to 0.56 %. Nothing behind the
chamber changes at a level that matters. The Paper I material table already used a mesh of nearly the same mass, so
its totals do not change.

## The mesh

The catalogue row for MS-400/19 gives 400 wires per inch (63.5 µm pitch), 19 µm wire, 45 µm opening and 49 % open
area. The cloth is 42 ± 2 µm thick as woven. It is 30 ± 2, 23 ± 1 or 18 ± 1 µm thick with the soft, middle or heavy
calender. Ours has the middle calender. The page gives neither the steel grade nor the weight.

| | microscope sample (in Geant4 since 2026-11-18) | Stephan, 2026-11-24 (in Paper I) | Asada MS-400/19, 23 µm calender |
|---|---|---|---|
| wire | 18 µm wide seen from above | 19 µm | 19 µm |
| opening | 50 µm | 45 µm | 45 µm (44.5 µm from the pitch) |
| pitch | 68 µm | 64 µm | 63.5 µm |
| thickness | 11 µm | 20 µm | 23 ± 1 µm |
| open area | 54 % | 49 % | 49 % |
| steel per area, as solid steel | 2.3 µm (Geant4 model) | 8.9 µm | 8.9 µm |
| areal mass | 0.0018 g/cm² | 0.0070 g/cm² | 0.0071 g/cm² |
| radiation length | 0.013 % | 0.051 % | 0.052 % |

Stephan's description was the right mesh. The only differences are the calendered thickness (20 against 23 µm) and
the pitch (64 against 63.5 µm). The microscope sample was not wrong in its widths. The Geant4 model built from it was
wrong in its mass, for the reason in the next section.

## What was wrong in the Geant4 model

The model is a slab of steel of reduced density. Its fill fraction was π·w/(4p) for any slab thickness t, which takes
each wire as an ellipse w wide and t/2 thick. For an uncalendered weave (t = 2w) this is exact. For a calendered weave
it removes steel in proportion to the thickness. Calendering flattens the wires where they cross, but it removes no
steel. With t = 11 µm the model therefore held 11/36 of the steel of a round-wire weave.

The fill is now π·d²/(2·p·t), with d the wire diameter before calendering. It is the same as before for t = 2d, and
it keeps the steel of the round wires for any t. `LegacySpec` and the `--cad-board` option do not use this branch
differently: the geometry dumps of `--legacy-geometry` are byte-identical before and after. The crimp of the wires
adds about 5 % of steel and is not included.

In `AsBuiltSpec()`: `meshWire_um = 19`, `meshOpen_um = 44.5`, `meshThick_um = 23`. The slab is 23 µm thick at fill
0.388. Every volume behind the mesh moves by 12 µm. No overlaps.

## What it changes in the simulation

We reran the points of the board scan (`reports/board_2026-12-14`, production board) with the new mesh. These are
1.26 × 10⁶ electrons and positrons of 2 to 18 MeV at 0°, 20° and 30°, and 4 × 10⁶ photons of 2 to 20 MeV. The old
numbers are the "new board" points of that scan.

| quantity | old mesh | new mesh |
|---|---|---|
| energy left in the mesh, electrons and positrons | 2.6 keV | 10.2 keV |
| mean deposit in the drift gas, electrons and positrons | 7.987 ± 0.009 keV | 8.025 ± 0.009 keV (+0.5 ± 0.2 %) |
| events with a track returning into the gas | 0.442 ± 0.006 % | 0.556 ± 0.007 % |
| events where the primary itself returns | 0.023 ± 0.001 % | 0.025 ± 0.001 % |
| mean drift-gas deposit from returning tracks | 0.124 keV | 0.167 keV |
| events where the primary reaches the scintillator wall | 78.37 ± 0.04 % | 78.23 ± 0.04 % |
| mean deposit in the readout board | 263.4 keV | 264.2 keV |
| photons that leave energy in the drift gas | 1.037 ± 0.005 % | 1.038 ± 0.005 % |

The rise of the drift-gas deposit, 0.04 keV, is the rise of the deposit from returning tracks. These are electrons
that scatter back from the mesh, or delta rays made in it. The board scan had found that the returning-track fraction
does not depend on the board. It does depend on the mesh, which is the material that touches the gas.

The mean deposits are in the units of the event tree, read as eV. The drift-gas mean includes the 11 % of events that
miss the gas.

## What is not redone

- The Garfield field maps, the electron transparency and the avalanche calibration (`response/meshcell/`,
  `response/avalanche/`) use 19 µm round wires on a 67 µm pitch, uncalendered. The real weave has a 63.5 µm pitch and
  is 23 µm thick. The optical open area is 0.49 instead of 0.51.
- Every Geant4 production made before this commit has the 0.0018 g/cm² mesh (2026-11-18 to 2026-12-14), the
  19/48 µm placeholder weave at 0.0067 g/cm² (2026-08-06 to 2026-11-18) or the 30 µm solid slab of the legacy module
  (before 2026-08-06). The placeholder weave is within 6 % of the real mass.

## Files

`compare.py`, `compare.md`, `compare.json` in this folder. The reduced events are in
`$WORK_DATA/board_2026-12-14/mesh/reduced` (new mesh) and `.../g4-consequences/reduced` (old mesh). They are
regenerable with `reports/board_2026-12-14/run_point.py` (`BOARD_SCAN_WORK` selects the build).
