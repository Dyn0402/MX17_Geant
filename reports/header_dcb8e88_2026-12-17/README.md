# Paper I's Geant4 numbers on the completed header (MX17_Geant dcb8e88, 2026-12-17)

Paper I quotes one Geant4 result: for electrons and positrons of 2 to 18 MeV, the fraction of events in which a track
returns into the drift gas, and the statement that it does not change when the board is three times thicker. Both came
from runs made before the header was complete (`reports/mesh_2026-12-14`, header `1eaefe9`; `reports/board_2026-12-14`,
header `e932346`). Those builds had the 550/800 µm strips, a 0.1 µm Al window on the drift side, a 25 µm back foil, plain
FR4 field-cage boards, and no Ni/Au or pad vias.

We reran the same 42 points (2, 4, 6, 8, 10, 14, 18 MeV; e⁻ and e⁺; 0, 20, 30°; 30 000 events each; same seeds;
`-m full -g ArIso`) with `reports/board_2026-12-14/run_point.py` on a build of `dcb8e88`, with the production board and
with `--cad-board` (the CAD's 1.70 mm body, everything else current). Reduced files:
`$WORK_DATA/claude-jobs/edd8bcff/g4_dcb8e88/reduced/` (desktop). `returning.py` makes the table.

| set | events | track returning into the gas | primary returns | primary reaches the wall |
|---|---|---|---|---|
| dcb8e88, production board | 1 260 000 | 0.530 ± 0.006 % | 0.025 ± 0.001 % | 78.18 ± 0.04 % |
| dcb8e88, CAD 1.70 mm board | 1 260 000 | 0.549 ± 0.007 % | 0.026 ± 0.001 % | 74.74 ± 0.04 % |
| 1eaefe9, production board (the Paper I source) | 1 260 000 | 0.556 ± 0.007 % | 0.025 ± 0.001 % | 78.23 ± 0.04 % |

The returning fraction is 0.53 %, against 0.556 % before (−0.026 ± 0.009 points). Paper I's "0.6 %" becomes "0.5 %".
The three times thicker board gives 0.55 %, so the fraction still barely depends on the board (+0.02 ± 0.01 points).
The drift-gas deposit is unchanged (8026 against 8025 tree units).
