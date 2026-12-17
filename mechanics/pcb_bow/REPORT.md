# Bow of the MX17 readout board: the 0.50 mm production board against the bench dish

2026-12-14 (rework for the production stack-up), **updated 2026-12-17 for Dylan's decision that the Rohacell is glued
directly under the board and that nothing else fills the CAD's 1.70 mm slot** (text only; every number below was already
computed). The first study (2026-10-28, a 1.6 mm board) is kept as section H at the end. Slide note:
`deck/mx17-board-mechanics.html` (generator `make_mech_deck.py`), published at
https://dylan-neff.web.cern.ch/notes/mx17-board-mechanics.html. Every table below is generated in
`results/production_compare.md`. The figures are `figures/prod_*.png`.

## Nominal since 2026-12-17 evening: no back-foil skin, Rohacell glue from perfect to none

Dylan, 2026-12-17: "There is no way a 60 um mylar sheet has any bearing on the bowing. We don't know how well the
Rohacell was glued so please don't assume it's perfect." The rows with a skin (`bonded_sandwich`, the `P_nominal`
family) model the back foil as glued to the far face of the Rohacell. The foil is then the second face of a sandwich
panel 5 mm from the board, and it stiffens the panel strongly. That is the only reason the 25 → 60 µm change lowered the
depth. Those rows no longer describe the chamber. The nominal is now the pair `bonded_roh` (Rohacell glued over its
whole face) and `loose_noskin` (Rohacell not glued, shared deflection only); a partial glue lies between them. New
scenarios `N_*` in `production_scan.py` add the edge bracket to both (run 2026-12-17, about 30 s each). Bench depth
(the fitted dish, the measured observable), mm:

| mounting | glued Rohacell @3 mbar | @5 mbar | Δp for 1.2 mm | not glued @3 mbar | @5 mbar | Δp for 1.2 mm |
|---|---|---|---|---|---|---|
| edge immovable in plane (also with K = 450) | 0.67 | 0.89 | 9.5 | 0.90 | 1.08 | 6.8 |
| nominal edge (K = 200, k_ip = 3×10⁷) | 0.94 | 1.25 | 4.6 | 1.18 | 1.44 | 3.1 |
| edge free to slide | 1.11 | 1.53 | 3.4 | 1.54 | 1.99 | 1.9 |
| softest (free, K = 100) | 1.21 | 1.65 | 3.0 | 1.61 | 2.07 | 1.7 |

- At 3 mbar the depth is 0.94–1.18 mm for the nominal edge and 0.67–1.61 mm over the whole bracket, against the
  measured 1.3–1.9 mm. A few mbar of overpressure can therefore explain most or all of the dish.
- Weight alone (bench, 0 mbar): 0.06 mm glued, 0.18 mm not glued. Mesh tension: 0.11 mm not glued (`M_noskin`); not
  computed for the glued Rohacell without skin.
- The thinner board bows more, as it should: the 1.6 mm board (section H) gave 0.25–0.44 mm at 3 mbar.
- Shape test (w0 route, 9 views, `results/production_compare.md` §6a): Rohacell not glued, no skin Σχ² 781; glued, no
  skin 952; glued sandwich with skin 1328; uniform curvature 1065. The h route cannot separate them (105–107). This leans
  toward a partial glue, but every shape is a poor fit for 63 dof.
- Paper I v5 `A2_bow.tex` uses these numbers (2026-12-17 evening). The sections below still quote the skin rows.

## Back foil 60 µm, rerun 2026-12-17 (superseded the same evening: the skin rows no longer apply)

The back foil (skin) of the Rohacell is 60 µm Mylar + 0.2 µm Al (Stephan, 2026-12-15; ledger §4), not 25 µm.
`scenarios.py` now has `T_MY = 60e-6`; `production_scan.py` caches it in `results/cache_prod_skin60/`. The full scan was
rerun; `results/production_scan.json`, `production_compare.{md,json}` and `figures/prod_*.png` are the 60 µm values. The
25 µm scan is kept as `results/production_scan_skin25.json`. **The tables in the sections below are still the 25 µm
numbers**; `results/production_compare.md` has the current ones. What changes (bench depth, mm):

| mounting | 3 mbar, 25 → 60 µm | 5 mbar | Δp for 1.2 mm (mbar) |
|---|---|---|---|
| Rohacell + skin bonded (Paper I nominal since 12-17, Rohacell glued) | 0.68 → 0.47 | 1.00 → 0.75 | 6.6 → 9.0 |
| bonded, edge free to slide | 0.83 → 0.62 | 1.22 → 0.96 | 4.9 → 6.7 |
| stiffest (bonded, K = 450, immovable) | 0.48 → 0.32 | 0.69 → 0.50 | 12.9 → 17.4 |
| Rohacell bonded, skin not bonded | 0.93 → 0.94 | 1.25 → 1.25 | 4.6 → 4.6 |
| nominal of 12-14 (loose Rohacell with skin) | 1.11 → 1.05 | 1.38 → 1.33 | 3.6 → 4.0 |
| weight alone (bonded) | 0.03 → 0.02 | | |
| mesh tension 12 N/cm at 0 mbar (bonded, minus weight) | 0.05 → 0.04 | | |

Shape test (w0, 7 dof, 9 views): Σχ² loose 786 → 811, bonded 1265 → 1328; the bonded board still fits worse. Rows
without the skin (bonded_roh, loose_noskin, none) do not change. Paper I v5 `A2_bow.tex` was updated with these numbers.

## Detector description changed on 2026-12-14: what this folder still carries

- This report is the rework for the 0.50 mm production board. Only section H (2026-10-28, a 1.6 mm board) carries the old board.
- **Decided by Dylan, 2026-12-17 afternoon:** "Only the rochelle was glued directly under the board, but we should already be accounting for that 5mm." So the Rohacell is bonded to the board, the "bonded Rohacell" rows apply and the "loose" rows do not, and the slot holds no plate (the FR4-plate rows of §8 do not apply).
- Result (estimate from a model, not a measurement): with the Rohacell glued, the dish from 3 mbar is 0.68 mm at nominal, 0.48 to 0.93 mm over the mountings, against a measured dish of 1.2 to 2.3 mm. The bending stiffness of the board is 0.30 N·m, against 7.4 N·m for the old board.
- What remains open: how firmly the board edge is held in its plane, whether the back foil is bonded to the Rohacell, and the overpressure on the bench (never recorded). The model's back foil is 25 µm; the real one is 60 µm (Stephan, via Dylan, 2026-12-16), which makes the bonded rows slightly too soft. Not recomputed.
- Ledger: `/home/dylan/PycharmProjects/nTof_x17/docs/detector_spec/CHANGES_2026-12-14.md`.

## Answer

**With the 0.50 mm production board and the Rohacell glued to it, the gas overpressure explains part of the measured
dish: 0.5 to 0.9 mm at 3 mbar, against 1.2 to 2.3 mm measured.** It would explain all of it only at an overpressure of
about 5 to 13 mbar. The October conclusion, that pressure gives a third of the dish at most, was for a 1.6 mm board and
does not hold for the real board. Which fraction pressure gives depends on three things we do not know. The first is
the overpressure on the bench, which was never recorded. The second is how firmly the board edge is held in its own
plane. The third is whether the back foil is bonded to the Rohacell. Dylan decided on 2026-12-17 that the Rohacell is
glued directly under the board and that nothing else fills the CAD's 1.70 mm slot. The bonded rows below therefore
apply, and the loose rows are kept only for comparison. The table gives the bench depth for each cause we can
compute. The bench depth is the observable of the bench analysis: the quadratic surface fitted over
the efficient area, evaluated at 150 mm. The measured dish is 1.2 to 2.3 mm.

| cause | bench depth at 3 mbar | at 5 mbar | share of the measured 1.2–2.3 mm at 3 mbar | what decides it |
|---|---|---|---|---|
| gas overpressure, nominal mounting (Rohacell + back foil glued) | 0.68 mm | 1.00 mm | 30–57 % | the bench overpressure (unknown) |
| gas overpressure, bracket with the Rohacell glued | 0.48–0.93 mm | 0.69–1.25 mm | 21–78 % | in-plane hold of the edge (0.48 immovable, 0.83 free), back foil bonded or not (0.68 / 0.93) |
| board weight (bench only; included in the rows above) | 0.03 mm alone with the Rohacell glued | | about 1–3 % | nothing: it is small |
| mesh tension about 12 N/cm, on top of the pressure | +0.05 mm (glued) | +0.03 mm | 2–4 % | how freely the edge rotates, where the mesh ends |
| mesh tension alone (0 mbar) | 0.05 mm (glued; 0.11 mm loose) | | small | as above |
| *for comparison, no longer applies:* loose Rohacell, nominal / full bracket | 1.11 / 0.48–1.61 mm | 1.38 / 0.69–2.07 mm | | superseded by the decision of 2026-12-17 |
| built-in warp, lamination, cure shrinkage | not computed | | unknown | cannot be computed with the information we have |

- With the Rohacell glued, the bracket for pressure runs from a stiff, immovable edge (0.48 mm at 3 mbar) to a back
  foil that is not bonded to the Rohacell (0.93 mm). With the back foil bonded, the in-plane hold of the edge moves
  the depth at 3 mbar from 0.48 mm (immovable) to 0.83 mm (free to slide). The combination of a free edge and an
  unbonded back foil was not computed; it would lie somewhat above 0.93 mm.
- The nominal glued model reaches the measured band at 6.6 mbar (1.2 mm) and 12.0 mbar (1.7 mm). With the edge free
  to slide it needs 4.9 and 8.2 mbar; with the back foil not bonded, 4.6 and 9.4 mbar. The stiffest mounting needs
  12.9 mbar for 1.2 mm.
- The rows above assume a full-face glue. A partial bond (§6) lies between the glued and the loose rows.
- Nothing fills the CAD's 1.70 mm slot (Dylan, 2026-12-17), so the FR4-plate rows of §8 do not apply.
- The shape test (§9) fits the bonded Rohacell worse than the loose one (Σχ² 1265 against 786 on the w0 route). With
  the real, glued mounting, the measured shape therefore leans more toward a built-in shape or an edge load than
  toward pressure alone.
- The old numbers, for comparison: the 1.6 mm board gave 0.25 (bonded) to 0.44 mm (loose) at 3 mbar and 0.38 to
  0.59 mm at 5 mbar (section H).
- The shape of the measured profiles favours a soft board, but it does not decide between pressure and a built-in
  shape (§9). The comparison between the bench and n_TOF does not decide either (§10).
- Three things would decide it: the bench overpressure, how the board edge is held in its plane, and whether the back
  foil is bonded to the Rohacell. These are questions for Stephan (§13). We cannot answer them from the data.

## 1. What changed

The production stack-up of the CERN MPT workshop (B. Mehl, 2026-12-14; nTof_x17
`docs/detector_spec/stackup_3498A/README.md`) gives a readout board of 0.53 mm, and 0.50 mm inside the active area.
The October study took the board as a structural laminate of 1.6 mm (scanned from 1.2 to 2.4 mm), from the 1.70 mm
body of the mechanical CAD. The bending stiffness of a plate grows as the cube of its thickness. The production board
has D = 0.30 N·m, where the 1.6 mm laminate had 7.4 N·m. The board is therefore 24 times less stiff in bending.

The production layers, from the resistive strips down, are 25 µm polyimide (Upisel), 28 µm prepreg (EM-528), the pad
copper (30 µm, coverage 0.76), 100 µm prepreg, the Y strips (17 µm, coverage 0.458), a 100 µm core, the X strips
(17 µm, coverage 0.457), 100 µm prepreg, the via lands (30 µm, coverage 0.53), 28 µm prepreg and 25 µm polyimide. We
take glass-epoxy at 20 GPa (17 and 24 GPa as variants), polyimide at 2.5 GPa (9 GPa as a variant) and copper at
117 GPa, scaled by its coverage. These moduli are datasheet-class values, not measurements of this board. The board's
membrane stiffness is A = 15.1 MN/m, and its neutral surface sits 0.24 mm below the top.

Two consequences change the whole problem.

1. The 5 mm Rohacell behind the board, with the 25 µm mylar on its back, has D = 1.39 N·m. It is now stiffer in
   bending than the board, even when it is not glued to it. In the October study it was a small addition.
2. At a few mbar the board deflects by several times its own thickness (2.8 mm at the centre at 3 mbar, nominal). A
   plate in this regime carries most of the load by stretching, like a drum skin, not by bending. Stretching needs an
   edge that does not move inward. For this reason the in-plane hold of the board edge, which was a 10–35 % effect in
   October, now sets the answer.

The thin board bows about two to three times more than the 1.6 mm board, not 24 times more, because of this
stretching. The first estimate made this morning (`production_board.py`, `results/production_board.md`, kept as an
addendum in section H) gave 0.84 mm at 3 mbar with loose Rohacell and immovable edges, and 1.27 mm with free edges. It
used the October foam-pinch edge (K = 3900 N·m/m, nearly clamped). With the edge of the thin board computed properly
(§4), the immovable case gives 0.87 mm and the free case 1.38 mm. The first estimate is therefore consistent with the
full scan.

## 2. Geometry: what holds the board

The geometry is the one read from the STEP file in October (section H, "Geometry"). The board spans the 402 × 402 mm
aperture of the 8 mm Al support plate, with only the Rohacell and its mylar behind it. Outside 201 mm the board lies on
the Rohacell over the plate. The 30 mm Al gas frame (410 mm aperture, 15 mm wall) presses the board from above over
205–206.55 mm and 210.25–220 mm. The O-ring seals on the board at 208.4 mm. Screws pass through the window flange, the
frame and the board at 214 mm, on a 55 mm pitch.

The CAD draws the board as a 1.70 mm solid between the frame and the Rohacell. The real board is 0.53 mm. Dylan
decided on 2026-12-17 that nothing fills the remaining 1.17 mm: only the 5 mm Rohacell is glued directly under the
board. In the STEP file the space between the Rohacell top (z 271.247) and the frame bottom (z 272.847) is 1.600 mm, a
generic board thickness, and the 1.70 mm board solid overlaps the frame by 0.1 mm. The 32 long screws clamp the window
flange, the frame, the board and the Rohacell toward the plate, so with the 0.53 mm board the stack closes by 1.17 mm.
The frame therefore presses the board onto the glued Rohacell (§8).

## 3. The model and its checks for a thin plate

The model (`plate.py`) is the large-deflection (von Kármán) two-layer plate of October. Layer 1 is the board, and layer
2 is the Rohacell with its skin. Both layers share one deflection, and each has its own in-plane displacement. An
interface spring couples them (0 means loose, 10¹² N/m³ means glued, and a map describes a tape pattern). The edge has
a rotational spring K. Two options were added for this rework. The first is an elastic in-plane support of the edge,
k_ip [N/m²], in both directions, with an optional imposed inward displacement of the edge (used for the window pull,
§4.3). The second is a stability check: the smallest eigenvalue of the tangent stiffness at the solution. A positive
value means that the computed shape is stable.

We checked the model again in the regime of the thin board (`validate_thin.py`, `results/validate_thin.json`).

- **Grid.** The bench depth on the 41-node grid of the scans differs from the value extrapolated from 41, 61 and 81
  nodes by less than 0.3 %. This holds for clamped, spring, immovable, elastic and free edges, at 3 and 10 mbar.
- **Load stepping.** The depth at 10 mbar is the same to 10⁻¹² mm when the load is applied in 1, 2 or 4 sub-steps per
  point, or in a single jump. Newton converged at every point of every run.
- **Membrane limit.** For a bare 0.50 mm laminate on clamped, immovable edges, the centre deflection divided by the
  Vlassak–Nix square-membrane law is 0.89 at w/t = 2, 0.96 at 4.6, 0.99 at 10 and 0.99 at 22. The plate result
  approaches the membrane law from below as bending becomes negligible, as it should. The membrane law is itself an
  energy solution, good to a few percent.
- **Linear limit.** At a very small load the clamped coefficient is α = 0.001268 on 61 nodes, against Timoshenko's
  0.00126.
- **In-plane spring.** k_ip = 10³ N/m² reproduces the free edge, and k_ip = 10¹⁴ N/m² reproduces the immovable edge, to
  10⁻⁴ mm.
- **Stability.** The smallest eigenvalue stays positive along every sweep of the scan.

The numerical uncertainty is therefore below 0.5 %. It is negligible next to the physical unknowns. The model limits
that remain are listed in §12.

## 4. How the board edge is held

### 4.1 Rotation (`edge1d_thin.py`, `results/edge1d_thin.json`)

The 1-D model of the mounting (October, `edge1d.py`) was redone for the thin board. The span carries the board and the
loose Rohacell together. Outside the aperture, either the board alone resists rotation (the foam acts as an elastic
bed), or the board and the foam lift together (an upper bound). The edge stiffness at the aperture is K = 100 N·m/m in
the first case and 260–440 N·m/m in the second. It hardly depends on the pressure, the O-ring force or whether the
frame bottoms on the board. The 1.6 mm board had 1110 N·m/m. We take K = 200 N·m/m as nominal, and we scan 100 and
450 N·m/m, a clamped edge and a simply supported edge. Relative to the stiffness of the span, K·a/D = 24 to 105. The
edge is therefore still close to a clamp. The depth at 3 mbar changes only from 1.05 mm (clamped) to 1.14 mm
(K = 100). A simply supported edge would give 1.26 mm.

### 4.2 In-plane hold

A board that bows by more than its thickness must stretch, and stretching pulls the edge inward. The board's membrane
stiffness is A = 15 MN/m. Over half the span this corresponds to an edge stiffness of order 2A/a ≈ 7×10⁷ N/m². Any
support of comparable or lower stiffness lets the board bow more.

What holds the board edge in its plane, from the mounting (our estimates, not measurements):

- **Friction under the frame.** The frame face presses the board over 10 mm, and the screws clamp it. The membrane force
  at the edge is 1.4 to 5.4 kN/m at 20 mbar, depending on the case, and well below 1 kN/m at a few mbar. Screws
  torqued on a 55 mm pitch give clamping forces of order 10 kN/m. The board should therefore not slide under the frame,
  provided the frame bottoms on the board. If the frame rides on the O-ring, only the O-ring force holds the board, and
  sliding is possible. We do not know the clearance of the screw holes in the board.
- **Bending of the frame.** The board edge moves with the frame, and the frame bends inward between its corners. The
  gas frame wall (15 × 30 mm), the rim of the support plate (34 × 8 mm) and the window flange (15 × 5 mm) together have
  an in-plane bending stiffness EI ≈ 2.5×10³ N·m² (aluminium, 70 GPa). Over L = 0.43 m between corners, a clamped beam
  gives 384 EI/L⁴ = 2.8×10⁷ N/m² at mid-side and 720 EI/L⁴ = 5.3×10⁷ N/m² on average along a side. We take
  k_ip = 3×10⁷ N/m² as nominal. This is the same order as the board's own membrane stiffness, which is why the answer
  is sensitive to it.

| in-plane support of the edge | 1 mbar | 3 mbar | 5 mbar | 10 mbar | Δp for 1.2 mm | Δp for 1.7 mm |
|---|---|---|---|---|---|---|
| immovable | 0.54 | 0.87 | 1.06 | 1.36 | 7.1 | 19.5 |
| k_ip = 3×10⁸ N/m² | 0.57 | 0.92 | 1.12 | 1.45 | 6.0 | 16.1 |
| k_ip = 1×10⁸ N/m² | 0.60 | 0.99 | 1.21 | 1.57 | 4.9 | 12.6 |
| k_ip = 3×10⁷ N/m² (nominal, frame bending) | 0.65 | 1.11 | 1.38 | 1.81 | 3.6 | 8.6 |
| k_ip = 1×10⁷ N/m² | 0.69 | 1.22 | 1.54 | 2.07 | 2.9 | 6.3 |
| k_ip = 3×10⁶ N/m² | 0.72 | 1.30 | 1.68 | 2.30 | 2.6 | 5.2 |
| free to slide | 0.74 | 1.38 | 1.80 | 2.56 | 2.4 | 4.5 |

The table gives the bench depth in mm and Δp in mbar, with the Rohacell and its skin loose and K = 200 N·m/m. Figure
`figures/prod_inplane.png` shows the same numbers.

### 4.3 The window pulls the frame inward

The overpressure also stretches the 60 µm window, which pulls the window flange and the frame inward. In the window
model of October (no pre-tension), the membrane force at the middle of a side is 240 N/m at 1 mbar, 500 N/m at 3 mbar
and 1110 N/m at 10 mbar. On the frame stiffness above, this moves the middle of each side inward by 9, 18 and 40 µm.
The pre-tension of the cathode foil and of the window does not matter here, because it was there before the board was
screwed on. Only the change with pressure moves the board edge. If all of the window pull reaches the board edge, the
depth at 3 mbar grows from 1.11 to 1.22 mm. If half of it does, the depth is 1.16 mm. With a soft edge as well
(k_ip = 10⁷ N/m², K = 100 N·m/m), the full window pull gives 1.33 mm. The frame is 30 mm tall, so the real fraction
lies between zero and the full pull.

## 5. Pressure: the scan

All rows give the bench depth in mm, in the bench orientation (the weight of the board, the foam and the skin adds to
the gas load). The nominal mounting is: Rohacell and skin loose, K = 200 N·m/m, k_ip = 3×10⁷ N/m².

| scenario | weight only | 1 mbar | 3 mbar | 5 mbar | 10 mbar | 20 mbar | Δp for 1.2 mm | 1.7 mm | 2.3 mm |
|---|---|---|---|---|---|---|---|---|---|
| no backing (board alone) | 0.33 | 0.89 | 1.30 | 1.53 | 1.92 | 2.41 | 2.4 | 6.8 | 17.5 |
| Rohacell loose, no skin | 0.18 | 0.74 | 1.18 | 1.44 | 1.86 | 2.36 | 3.1 | 7.9 | 18.6 |
| **nominal** | 0.13 | 0.65 | 1.11 | 1.38 | 1.81 | 2.33 | 3.6 | 8.6 | 19.3 |
| Rohacell bonded, no skin | 0.06 | 0.43 | 0.93 | 1.25 | 1.75 | 2.33 | 4.6 | 9.4 | 19.3 |
| Rohacell + skin bonded | 0.03 | 0.26 | 0.68 | 1.00 | 1.55 | 2.20 | 6.6 | 12.0 | >20 |
| edge clamped | 0.11 | 0.60 | 1.05 | 1.32 | 1.76 | 2.30 | 4.0 | 9.2 | >20 |
| edge K = 450 N·m/m | 0.12 | 0.62 | 1.08 | 1.35 | 1.79 | 2.32 | 3.8 | 8.8 | 19.6 |
| edge K = 100 N·m/m | 0.14 | 0.69 | 1.14 | 1.41 | 1.83 | 2.34 | 3.4 | 8.2 | 19.1 |
| edge simply supported | 0.30 | 0.86 | 1.26 | 1.49 | 1.87 | 2.33 | 2.6 | 7.5 | 19.2 |
| n_TOF, vertical (no weight term) | 0.00 | 0.59 | 1.08 | 1.36 | 1.80 | 2.33 | 3.8 | 8.7 | 19.5 |
| glass-epoxy 17 GPa | 0.13 | 0.66 | 1.12 | 1.40 | 1.84 | 2.36 | 3.5 | 8.3 | 18.6 |
| glass-epoxy 24 GPa | 0.13 | 0.64 | 1.09 | 1.36 | 1.78 | 2.29 | 3.8 | 8.9 | >20 |
| polyimide 9 GPa | 0.13 | 0.64 | 1.10 | 1.37 | 1.80 | 2.32 | 3.7 | 8.7 | 19.5 |
| Rohacell 31 instead of 51 | 0.16 | 0.72 | 1.17 | 1.44 | 1.86 | 2.37 | 3.2 | 7.9 | 18.5 |
| mesh counted as a face sheet (A = 8.6×10⁵ N/m) | 0.12 | 0.63 | 1.08 | 1.36 | 1.79 | 2.31 | 3.8 | 8.9 | 19.9 |
| stiffest: bonded, K = 450, immovable | 0.03 | 0.19 | 0.48 | 0.69 | 1.05 | 1.50 | 12.9 | >20 | >20 |
| softest: foam without skin, K = 100, free in-plane | 0.20 | 0.92 | 1.61 | 2.07 | 2.88 | 3.96 | 1.7 | 3.4 | 6.3 |

Figure `figures/prod_depth_vs_pressure.png` shows the depth as a function of the overpressure for the loose and the
bonded Rohacell, with the band from an immovable to a free edge, and the October 1.6 mm curve for comparison. Figure
`figures/prod_cross_sections.png` shows the cross-sections.

What we see:

- **The depth grows slower than the pressure.** Between 3 and 10 mbar it grows roughly as Δp^0.4 (nominal), because
  the board stretches. A factor of two in pressure gives roughly a factor of 1.3 in depth.
- **The bench depth is about 40 % of the true centre deflection.** At 3 mbar, nominal, the centre moves 2.79 mm away
  from the cathode, the true dip between the centre and 150 mm is 1.85 mm, and the bench depth is 1.11 mm. The bench
  estimator fits a parabola to a shape that is flatter at the centre and steeper near the edge, which is why it reads
  low. All the numbers in this report are bench depths, so that they compare directly with the measurement.
- **The weight matters only near zero pressure.** The weight alone gives 0.13 mm (loose Rohacell). It changes the depth
  at 3 mbar by 0.03 mm, because the stretched board is already stiff. At n_TOF the boards stand vertical, and the depth
  at a given overpressure is therefore almost the same as on the bench.
- **The materials matter little.** The glass-epoxy modulus, the polyimide modulus, the Rohacell grade and the stiffness
  of the mesh change the depth at 3 mbar by less than 6 %.

## 6. How the Rohacell is attached

The October bonding patterns were redone on the thin board (sandwich backing, nominal edge). "Captured" is the share of
the reduction from loose to fully glued, at 3 mbar.

| bond | 1 mbar | 3 mbar | 5 mbar | 10 mbar | captured at 3 mbar |
|---|---|---|---|---|---|
| loose | 0.65 | 1.11 | 1.38 | 1.81 | 0 % |
| soft tape, full face (k = 10⁸ N/m³) | 0.43 | 0.92 | 1.24 | 1.72 | 43 % |
| acrylic PSA, full face (k = 10⁹ N/m³) | 0.29 | 0.74 | 1.07 | 1.62 | 86 % |
| stiff PSA, full face (k = 10¹⁰ N/m³) | 0.27 | 0.69 | 1.02 | 1.57 | 98 % |
| 25 mm band at the aperture edge only | 0.56 | 1.03 | 1.32 | 1.78 | 18 % |
| 60 mm band at the aperture edge only | 0.37 | 0.80 | 1.10 | 1.60 | 71 % |
| bonded, centre r < 100 mm unstuck | 0.27 | 0.69 | 1.01 | 1.55 | 97 % |
| bonded, centre r < 150 mm unstuck | 0.36 | 0.79 | 1.08 | 1.59 | 75 % |
| central r < 100 mm patch only | 0.49 | 0.98 | 1.27 | 1.73 | 29 % |
| strips 50 mm wide every 100 mm | 0.29 | 0.74 | 1.06 | 1.60 | 87 % |
| strips 25 mm wide every 134 mm | 0.36 | 0.84 | 1.15 | 1.67 | 63 % |
| glued, full face | 0.26 | 0.68 | 1.00 | 1.55 | 100 % |

The October pattern holds. A bond near the rim does most of the work, and a centre that has come unstuck costs little.
The reason is that the shear the sandwich must carry is largest near the supports. The effect of the bond shrinks with
pressure. At 10 mbar the glued board bows only 15 % less than the loose one, because the stretching of the board then
carries most of the load, whatever the backing. Dylan decided on 2026-12-17 that the Rohacell is glued directly under
the board, so the glued rows apply. We have no record of the glue pattern. A full-face glue gives the "glued, full face"
row, and a partial glue lies between it and the loose row.

## 7. Mesh tension

### 7.1 What we assume

The mesh is laminated on the board by the bulk process at about 12 N/cm (1200 N/m; Dylan, 2026-12-16, "say around 12").
Stephan's notebook gives 9 to 15 N/cm, depending on the board (nTof_x17 `docs/detector_spec/DECISIONS_LEDGER_2026-12-17.md`
§3). We assume the following.

1. The pillars hold the mesh on the board everywhere, and the mesh tension is uniform. The pillars (0.6 mm on a
   4.68 mm grid, 150 µm tall) couple the mesh to the board over a few mm, which is much less than the span.
2. After the bulk is cut from the stretching frame, the mesh tension T is balanced by an equal compression of the
   board. The pair carries no net in-plane force. The board shortens by T/A ≈ 8×10⁻⁵, which relaxes the mesh tension by
   a few percent only.
3. The tension is anchored where the mesh ends. Since February 2026 the mesh has been cut on Kapton tape around the
   active area (dossier), so it ends within a few mm of the aperture edge at 201 mm. We bracket the mesh end from 195 to
   205 mm.
4. The tension did not change after lamination. The cure at 145 °C and the different thermal expansion of the steel
   mesh and the board could change it. We have no number for this.

These assumptions transfer the tension measured at lamination to the mounted chamber. They are inferences, not
measurements.

### 7.2 Magnitude and sign

The mesh sits e = 0.40 mm above the board's neutral surface (0.24 mm to the board top, the 0.15 mm gap, and half the
mesh). For this reason the balanced pair is a moment m = T·e = 0.48 N·m/m. It acts like the mismatch in a bimetal
strip, and it curls the board concave toward the mesh. On a mounted board this moves the centre away from the
cathode, which is the measured sign. The sign is the same on the bench and at n_TOF. The moment does not depend on the
orientation or on the pressure.

Because the net in-plane force is zero, the pre-stress cannot make the board buckle like an Euler column. The board is
in compression, but the mesh bonded to it is in tension by the same amount, and both follow the same deflection. The
term that would drive buckling therefore cancels between the two.

A free board would curl strongly. The curvature of a free 0.50 mm board is m/(D(1+ν)) ≈ 1.2 m⁻¹. This is a radius of
0.8 m, and a sag of about 3 cm over 470 mm. A square plate cannot take such a curvature as a dome, because a dome
needs the plate to stretch. It would take a nearly cylindrical shape instead, as pre-stressed laminates do. This is an
inference from the theory of such laminates. We have no record of whether the bulked boards curled when they were free.

### 7.3 On the mounted board

A uniform moment does nothing to a plate whose edges cannot rotate, because it is balanced at the edge. On the mounted
board, only the rotation that the edge allows lets the moment through.

| mesh tension 12 N/cm, scenario | depth at 0 mbar (without mesh) | added to the pressure depth at 3 mbar | at 10 mbar |
|---|---|---|---|
| nominal (K = 200, k_ip 3×10⁷, loose) | 0.24 (0.13) | +0.02 | +0.01 |
| n_TOF, vertical | 0.12 (0.00) | +0.02 | +0.01 |
| T = 6 N/cm | 0.19 (0.13) | +0.01 | 0.00 |
| edge K = 100 / 450 N·m/m | 0.30 / 0.20 | +0.03 / +0.02 | 0.00 / +0.01 |
| edge clamped | 0.11 (0.11) | 0.00 | 0.00 |
| edge simply supported | 0.63 (0.30) | +0.02 | −0.01 |
| in-plane immovable / free | 0.22 / 0.25 | +0.01 / +0.05 | 0.00 / +0.03 |
| Rohacell + skin bonded | 0.08 (0.03) | +0.05 | +0.03 |
| no backing | 0.42 (0.33) | 0.00 | −0.01 |
| simply supported and free in-plane (a limit, not the mounting) | 0.99 | | |

On the nominal mounting, the mesh tension adds 0.11 mm at zero pressure and 0.02 mm at 3 mbar. It adds almost nothing
under pressure, because the stretched board is then much stiffer than the moment. Only an edge that rotates freely lets
it reach 0.3 to 1.0 mm, and the 1-D model says the real edge does not rotate freely (K = 100–440 N·m/m).

Where the mesh ends matters as much as the edge. The 1-D model (linear, cylindrical bending) gives, for the mesh alone
with the moment applied where the mesh ends:

| mesh ends at (aperture edge at 201 mm) | 195 mm | 199 mm | 201 mm | 203 mm | 205 mm |
|---|---|---|---|---|---|
| 1-D depth (mm), board + loose foam, board alone restrains the rim | 0.34 | 0.28 | 0.25 | 0.10 | 0.01 |
| same, board and foam lift together | 0.16 | 0.10 | 0.07 | 0.04 | 0.02 |

If the mesh ends inside the free span, the strip of board between the mesh end and the aperture edge acts as a hinge.
In this case the mesh alone gives up to about 0.3 mm. This is still a small part of 1.2–2.3 mm.

### 7.4 One shape or several

A pre-stressed laminate can have more than one stable shape. We therefore solved each case from five starting shapes:
a flat board, a ±2 mm near-cylinder and a ±2 mm dome (`bistability.py`, `results/bistability.json`, table in
`results/production_compare.md` §4). The cases were the nominal mounting with and without the mesh tension, a simply
supported edge, immovable and free in-plane edges, K = 450 N·m/m, half the tension, a bonded Rohacell, a bare board,
and a bare board that is simply supported and free to slide. Each was solved at 0 and 3 mbar on the 41-node grid, and
the nominal case also on 61 nodes.

Every start converged to the same shape. The relative residual is below 2×10⁻¹¹, and the smallest eigenvalue is
positive. The mounted board therefore has one equilibrium, whatever its mounting within our bracket. Even the bare,
simply supported board that is free to slide has one, already slightly cylindrical (fitted curvatures 0.15 and
0.10 m⁻¹ along the two axes, depth 1.40 mm). One start diverged (bare board at 3 mbar from the +2 mm cylinder). Newton
failed from that start, and it found no second state.

A first version of this check, earlier today, found second stable states (for example −0.52 mm and +0.61 mm at 0 mbar
on the nominal mounting). They were an artefact. The starting shape did not vanish on two edges, where the deflection
is fixed, so it imposed a 2 mm displacement of the board edge. The no-mesh control showed the same false states. With
a starting shape that vanishes on all four edges they disappear. The probes in `production_scan.py` were corrected in
the same way and now agree.

## 8. What fills the CAD's 1.70 mm slot: nothing (decided 2026-12-17)

**Dylan, 2026-12-17 afternoon:** "Only the rochelle was glued directly under the board, but we should already be
accounting for that 5mm." Nothing else fills the slot. Only the "nothing" rows of the table below apply; with the
Rohacell glued, the depths are those of the bonded rows of §5. The FR4-plate rows were computed before the decision, to
bracket a stiffener that does not exist, and are kept for the record.

The CAD reserves 1.70 mm for the board, which is 0.53 mm. If a stiffener or a glued spacer filled part of the slot under
the active area, the board would be stiffer. The table gives the answer for an FR4 plate of three thicknesses. The plate is
either glued to the board (composite bending) or lies loose under it (its own bending only). It is computed with the
nominal edge and with an edge free to slide.

| under the board | in-plane | D of board (+ glued plate) (N·m) | weight only | 1 mbar | 3 mbar | 5 mbar | 10 mbar | Δp for 1.2 mm | 1.7 mm |
|---|---|---|---|---|---|---|---|---|---|
| nothing | nominal | 0.30 | 0.13 | 0.65 | 1.11 | 1.38 | 1.81 | 3.6 | 8.6 |
| nothing | free | 0.30 | 0.13 | 0.74 | 1.38 | 1.80 | 2.56 | 2.4 | 4.5 |
| 0.20 mm FR4, glued | nominal | 0.76 | 0.13 | 0.59 | 1.03 | 1.29 | 1.72 | 4.3 | 9.8 |
| 0.20 mm FR4, glued | free | 0.76 | 0.13 | 0.65 | 1.23 | 1.62 | 2.30 | 2.9 | 5.6 |
| 0.20 mm FR4, loose | nominal | 0.30 | 0.16 | 0.62 | 1.02 | 1.26 | 1.63 | 4.5 | 11.4 |
| 0.20 mm FR4, loose | free | 0.30 | 0.16 | 0.72 | 1.31 | 1.70 | 2.41 | 2.6 | 5.0 |
| 0.60 mm FR4, glued | nominal | 2.91 | 0.10 | 0.43 | 0.84 | 1.10 | 1.52 | 6.2 | 13.5 |
| 0.60 mm FR4, glued | free | 2.91 | 0.10 | 0.45 | 0.93 | 1.26 | 1.85 | 4.6 | 8.7 |
| 0.60 mm FR4, loose | nominal | 0.30 | 0.18 | 0.57 | 0.93 | 1.15 | 1.50 | 5.7 | 14.7 |
| 0.60 mm FR4, loose | free | 0.30 | 0.18 | 0.65 | 1.16 | 1.51 | 2.12 | 3.2 | 6.6 |
| 1.17 mm FR4, glued (fills the slot) | nominal | 10.0 | 0.07 | 0.26 | 0.57 | 0.80 | 1.22 | 9.7 | 19.2 |
| 1.17 mm FR4, glued | free | 10.0 | 0.07 | 0.26 | 0.59 | 0.86 | 1.36 | 8.4 | 15.0 |
| 1.17 mm FR4, loose | nominal | 0.30 | 0.13 | 0.42 | 0.77 | 0.98 | 1.34 | 8.1 | 18.5 |
| 1.17 mm FR4, loose | free | 0.30 | 0.14 | 0.45 | 0.87 | 1.16 | 1.68 | 5.3 | 10.2 |
| 1.17 mm FR4, glued, with mesh tension | nominal | 10.0 | 0.13 | 0.31 | 0.61 | 0.84 | 1.25 | 9.4 | 18.9 |
| October study: 1.6 mm, loose, K = 1113, immovable | | 7.4 | 0.06 | 0.21 | 0.44 | 0.59 | 0.86 | | |
| October study: 1.6 mm, bonded | | | 0.03 | 0.11 | 0.25 | 0.38 | 0.64 | | |

A glued 1.17 mm plate brings the dish at 3 mbar down to about half of the nominal value. A loose plate helps less,
because it only adds its own bending stiffness. With a glued plate that fills the slot, the in-plane hold of the edge
stops mattering (0.57 against 0.59 mm), because the plate is again stiff enough to carry the load by bending. Figure
`figures/prod_slot.png` shows the same numbers.

An earlier version of this section worried about a second way in which an empty slot could matter: the frame might
clamp the board at a different height from the top of the Rohacell, which would add a fixed shape. The CAD read of
2026-12-17 removes this concern. The screws clamp the flange, the frame, the board and the Rohacell toward the plate,
so the stack closes by the 1.17 mm and the frame presses the board onto the glued Rohacell. There is no step between
the clamp and the foam top.

## 9. Shape test

The October test is repeated with the thin-board shapes (`compare_production.py` §6). Each measured w0 profile (the
offset of the drift tilt, 9 bins along each view's own axis) is fitted as w0 = c + α·s(u), where s is the slope profile
of the model. Each measured position-route profile h is fitted as h = c + g·u + α·h_model(u). The amplitude α is free in
each view. The χ² is summed over 9 views (det7 X, with its faulty half, is left out).

| model shape | Σχ², w0 route (63 dof) | Σχ², position route (54 dof) |
|---|---|---|
| parabola (uniform curvature) | 1065 | 106 |
| pressure, nominal (10 mbar, depth 1.81 mm) | 786 | 106 |
| pressure, in-plane immovable | 822 | 105 |
| pressure, in-plane free | 838 | 106 |
| pressure, simply supported edge | 819 | 106 |
| pressure, Rohacell bonded | 1265 | 107 |
| pressure + window pull | 788 | 107 |
| mesh tension alone, nominal edge | 1108 | 106 |
| mesh tension alone, simply supported edge | 893 | 106 |
| mesh tension + 5 mbar | 843 | 106 |
| 1.17 mm glued stiffener, pressure | 1346 | 107 |
| October: pressure on the 1.6 mm board, real edge | 1431 | |

What we see:

- On the w0 route, the pressure shapes of the thin board fit better than the parabola (786 against 1065), and much
  better than the October pressure shape of the 1.6 mm board (1431). A thin, stretched board has its steepest slope
  closer to the edge, which is what the data show. The October statement that the measured profile shape is not a
  pressure shape therefore no longer holds as an argument against pressure.
- No shape fits, though. The best Σχ² is 786 for 63 degrees of freedom. Part of the excess comes from the
  reconstruction near the strip ends, as noted in October. The stiff shapes (bonded Rohacell, a glued stiffener, mesh
  tension on a held edge) fit worst.
- The position route is noisier and does not separate any of the shapes (all Σχ² are about 106).
- The mesh tension on a held edge has nearly the shape of a parabola. By its shape it cannot be told apart from a
  built-in uniform curvature.

Therefore the shape test favours a soft board (thin and loosely backed) over a stiff one. However, it does not decide
between pressure and a built-in shape. Since the Rohacell is in fact glued (Dylan, 2026-12-17), the pressure shape of
the real mounting is one of the worse fits (1265), and the measured shape leans more toward a built-in shape or an edge
load than toward pressure alone. Figures `figures/prod_shape_test_w0.png` and `figures/prod_shape_test_h.png`.

## 10. What the existing data say about the cause

What each cause predicts:

- **Gas overpressure** gives a dish of the measured sign in any orientation. The dish grows with the overpressure,
  roughly as Δp^0.4 to Δp^0.5 above 2 mbar. It would differ between setups with a different gas flow or exhaust.
- **The board weight** exists only on the bench, where the chambers lie flat with the cathode up. It gives 0.13 mm
  alone and 0.03 mm on top of 3 mbar. It cannot be a large part of the dish.
- **Mesh tension** gives the measured sign. It does not change with the orientation or the pressure, and it is small
  on the mounted board (§7).
- **A built-in shape** (warp of the board, lamination, cure shrinkage, a step in the mounting heights, §8) does not
  change with the orientation or the pressure. Its size is not known.

What the data show (nTof_x17; measurements, as recorded there):

1. **Bench, five chambers.** All five chambers show a dish of the same sign. It is 1.5 to 2.3 mm from the surface fit,
   and 1.2 to 1.9 mm (±0.4 mm systematic) from the pivot estimator. The dish is round to within about 30 %
   (`rerun/model_audit/followups/fb_bow_maps/REPORT.md`, `SKEPTIC_REVIEW_2026-10-28.md`). Similar chambers on a similar
   gas setup give a similar dish, which any of the causes would do.
2. **Bench, chamber A, two mountings.** The mesh shape agrees between the 6-25 mounting (bottom slot) and the golden
   runs (top slot), while the cathode changed (`rerun/paper1_gap/audit/AUDIT_2026-11-24.md`). Both mountings were
   horizontal. We have no record of the gas flow or the overpressure on the bench (audit item 18;
   `rerun/paper1_gas/README.md`). If the overpressure was the same, a pressure dish and a built-in dish both stay the
   same. This observation therefore does not separate the causes.
3. **n_TOF, chambers vertical.** The field-tilt maps (`rerun/paper1_gap/audit/results/g_RESULT.md`) show the bench dish
   of chamber C at full size, and the bench dish of chamber A mostly absent (10 to 30 % of it; the A x ratio is
   ill-conditioned). The four chambers were flushed in series A → B → C → D at 7.8 l/h (`docs/WATER_INGRESS.md`). In a
   series chain the pressure drops along the chain, so A had at least the overpressure of C. This last statement is our
   inference. No overpressure was recorded at n_TOF either.

How the predictions compare with the data:

- The weight term is too small to explain the change of A, and too small to matter for C.
- Pressure alone does not explain A and C together. If the same pressure response made both dishes, A, being upstream,
  should have kept its dish at n_TOF as C did. Pressure would need the overpressure of A to have fallen from the bench
  to n_TOF while that of C stayed the same. This is the opposite of what the series order suggests.
- A built-in dish explains C at n_TOF, but not the change of A.
- The n_TOF maps measure the tilt of the drift field. The tilt depends on the cathode as well as on the mesh, and the
  cathode of A is known to change between mountings. The change of A at n_TOF may therefore be a change of its
  cathode, and not of its mesh.

**Stated limitation.** With the existing data we cannot separate pressure from a built-in shape. The bench pressure was
not recorded, the bench mountings were all horizontal, and the only vertical comparison (n_TOF) mixes the mesh with a
cathode that is known to move. The mechanical model now allows pressure to explain the dish at a few mbar, and it also
allows a built-in shape to explain it. It rules out the weight, and it rules out the mesh tension as the main term.

## 11. What the bow means for the gaps

- **Amplification gap.** The pillars hold the mesh on the board every 4.68 mm. The local radius of curvature of the
  board is at least a few metres everywhere in the model. Over one pillar pitch the board therefore departs from a
  straight line by at most about 1 µm. The amplification gap stays at its 150 µm to better than 1 % across the board.
  The board bow does not change it.
- **Drift gap.** The cathode is held by the frame and moves on its own (it changes between mountings). In the pressure
  model with the loose-Rohacell mounting at 3 mbar (the glued Rohacell gives about 0.6 times these depths), the mesh centre moves 2.8 mm away from the cathode relative to the
  aperture edge, and 1.9 mm relative to a point 150 mm out. At 5 mbar these are 3.5 and 2.2 mm. With a 30 mm drift gap
  this means a drift 6 to 9 % longer at the centre than at 150 mm, and up to 12 % longer relative to the edge of the
  active area. The bench analysis measures this directly as the dish, so the model adds no new correction. It does say
  that, if the dish is pressure, it was also there at n_TOF, unless the overpressure there was lower. The vertical
  mounting changes the depth by less than 0.05 mm.
- **The mesh on the pillars.** A tensioned mesh on a dished board pulls away from the pillars, because the mesh wants
  to lie on the chord. The pull per unit area is T·κ. With the nominal dish at 3 mbar (κ ≈ 0.1 to 0.15 m⁻¹), this is
  about 150 Pa, or about 3 mN per pillar. We do not know the strength of the bond between a pillar and the mesh, so we
  cannot say whether this matters for the mesh detachment that the dossier describes. This is an inference, not a
  measurement.

## 12. Model limits

- Kirchhoff kinematics in each layer, so there is no transverse shear in the Rohacell (estimated below 1 % at this
  span).
- The board stays in contact with the Rohacell over the aperture. This is true under pressure and for the measured sign
  of the mesh moment.
- Isotropic layers, a square aperture and uniform edge springs. The real in-plane support (frame bending) is non-local
  and stiffer near the corners. The uniform spring is a bracket, not a model of the frame.
- No initial warp of the board. The model gives the change from an unloaded flat board.
- The window has no pre-tension, which makes the window pull an upper bound.
- The 1-D edge model is linear in bending and nonlinear only in contact. Its K is used as a linear spring in 2-D.
- The mesh tension after the cure and the position of the mesh border are not known. They are bracketed.
- The back foil is modelled as 25 µm of Mylar; the real foil is 60 µm with 0.2 µm of Al. With the foil bonded, the
  real sandwich is slightly stiffer than the bonded rows. Not recomputed.

## 13. Questions for Stephan

Settled by Dylan on 2026-12-17 and no longer asked: the Rohacell is glued directly under the board, and nothing else
fills the CAD's 1.70 mm slot.

1. Is the Rohacell glued over the full face, or only in places?
2. Is the 60 µm mylar on the back of the Rohacell bonded to it?
3. Does the frame bottom on the board or ride on the O-ring, and how tight are the screws?
4. Do the screws pass through clearance holes in the board, and how large is the clearance?
5. What was the mesh tension at lamination (12 N/cm?), and did the bulked boards curl when they were free?
6. Where exactly does the mesh end (the cut on the Kapton tape) relative to the 402 mm plate aperture?
7. What overpressure did the bench and the n_TOF gas systems run at (bubbler, exhaust line)?

## 14. Files and how to rerun

All files are in `MX17_Geant/mechanics/pcb_bow/`. Python runs from `~/PycharmProjects/nTof_x17/.venv`.

| file | what |
|---|---|
| `plate.py` | 2-D two-layer large-deflection plate. Added 2026-12-14: in-plane edge springs with an imposed edge displacement, a convergence flag, the `lowest_eig` stability check |
| `validate_thin.py` | checks in the thin-plate regime → `results/validate_thin.json` (about 25 min on 4 cores) |
| `edge1d_thin.py` | 1-D edge model for the thin board: rotation stiffness, and the mesh moment at the mesh border → `results/edge1d_thin.json` |
| `production_scan.py` | the scenario scan (groups P, B, M, S) → `results/production_scan.json`, `results/prod_maps.npz`, cache in `results/cache_prod/` (about 25 min on 4 cores) |
| `bistability.py` | seeded solves, energies and residuals for the mesh-tension cases → `results/bistability.json` (about 10 min) |
| `compare_production.py` | tables `results/production_compare.md` and `.json`, the shape test, figures `figures/prod_*.png` |
| `production_board.py` | the first estimate of 2026-12-14 (foam-pinch edge) → `results/production_board.md` |
| `make_mech_deck.py` | the slide note → `deck/mx17-board-mechanics.html` (production slides first, then the October slides as a historical section) |
| October files | `validate.py`, `scenarios.py`, `edge1d.py`, `real_edge.py`, `high_pressure.py`, `window_gauge.py`, `compare.py` (unchanged; their results are section H) |

Order: `validate_thin.py`, `edge1d_thin.py`, `production_scan.py`, `bistability.py`, `compare_production.py`,
`make_mech_deck.py`.

---

## H. Historical: the 1.6 mm board study (2026-10-28)

This is the report of 28 October 2026, with the addendum added on the morning of 14 December. Its headings are one
level lower. Its list of hardware checks and its re-taping advice are removed, because the detectors are gone. It
assumed a 1.6 mm structural laminate. The production board is 0.50 mm, so its numbers are superseded by the sections
above. Its methods (edge model, bonding patterns, window model, validation of the thick plate) still apply. The
addendum's numbers come from the first estimate with the foam-pinch edge, and §1 above compares them with the full
scan.

Original header: 2026-10-28. Slide note: https://dylan-neff.web.cern.ch/notes/mx17-board-mechanics.html
(generator `make_mech_deck.py`). Every table is in `results/compare.md` (generated); figures are in `figures/`.

> **Addendum 2026-12-14: the board is 0.50 mm, not 1.6 mm.** The production stack-up of the CERN MPT workshop
> (nTof_x17 `docs/detector_spec/stackup_3498A`) gives a board of 0.50 mm inside the active area. This report took a
> structural laminate of 1.6 mm and scanned 1.2 to 2.4 mm, from the 1.70 mm body of the mechanical CAD. The bending
> stiffness of the production board is 0.30 N m against 7.4 N m, 24 times smaller. `production_board.py` runs the
> same plate model on the production layers (table: `results/production_board.md`). The bench-equivalent depth is:
>
> | board | Rohacell | 3 mbar | 5 mbar | 10 mbar |
> |---|---|---|---|---|
> | 1.6 mm (scenario A of this report) | bonded | 0.25 mm | 0.38 mm | 0.63 mm |
> | 1.6 mm (scenario A of this report) | loose | 0.41 mm | 0.57 mm | 0.83 mm |
> | 0.50 mm production | bonded | 0.47 mm | 0.69 mm | 1.05 mm |
> | 0.50 mm production | loose | 0.84 mm | 1.03 mm | 1.34 mm |
> | 0.50 mm production, edges free to slide in the plane | loose | 1.27 mm | 1.67 mm | 2.39 mm |
>
> The 1.6 mm rows reproduce the stored scenarios `A_t1.6_*` exactly. The Answer table below quotes 0.44 and
> 0.59 mm for loose Rohacell, from the comparison with the board alone. The thin board bows about twice as much as the 1.6 mm board. The increase is not a factor of 24, because a thin
> plate at these deflections carries the load by stretching, not by bending. For this reason the result now depends
> mostly on how well the edges hold the board in its plane. With edges that cannot move in the plane, pressure gives
> 0.8 to 1.0 mm at 3 to 5 mbar with loose Rohacell. This is about half of the measured 1.2 to 2.3 mm, where the
> report says a third at most. With edges that are free to slide, 3 mbar already gives 1.3 mm, which is inside the
> measured range. Therefore the statement "pressure gives a third of the dish at most" does not hold for the
> production board. Pressure can give half of the dish or all of it, depending on the in-plane restraint of the
> edges. The rest of this report (the shape test, the Rohacell bonding patterns, the edge models) was computed for
> the 1.6 mm board and is not redone here. It also assumes that nothing else stiffens the board. What fills the
> rest of the CAD's 1.70 mm slot is not known.

### Question

The bench data (nTof_x17 `rerun/model_audit/followups/fb_bow_maps/`) show the mesh centre of every chamber 1.2–2.3 mm
below a point 150 mm out:
- the report gives 1.5–2.3 ± 0.2–0.4 mm;
- the skeptic review's pivot estimator gives 1.2–1.9 mm with a ±0.4 mm systematic per chamber;
- the cathode is roughly flat.

The chambers run a few mbar over atmosphere, which visibly bulges the 60 µm window. The questions:
1. Does the same pressure bow the readout PCB by the measured amount?
2. How much does the Rohacell taped behind the board help, given doubts about how well it sticks?
3. Does mesh tension (stated as 5–10 N/m) add to it?
4. What are the true edge constraints of the board, which is larger than the active area and sealed by an O-ring on
   the Al frame?

### Answer

**Pressure gives a third of the dish at most.** A large-deflection two-layer plate model, with the mounting's own edge
stiffness, gives for a 1.6 mm PCB:

| Δp | Rohacell bonded | Rohacell loose |
|---|---|---|
| 3 mbar | 0.25 mm | 0.44 mm |
| 5 mbar | 0.38 mm | 0.59 mm |

These are bench-equivalent depths, comparable with the measured 1.2–2.3 mm.
- Across PCB 1.2–2.4 mm, every bond pattern, every edge model and mesh tension, nothing reaches 1.2 mm below about
  15 mbar (16 mbar for the softest realistic board).
- The measured 1.7 mm would need about 50 mbar (1.6 mm board, loose Rohacell). The window would then bulge about
  22 mm, against about 8.5 mm at 3 mbar.
- The measured profile shape is not a pressure shape either.

**Rohacell.** Glued full face, with the back mylar as the second skin, it cuts the bow by 35 %. Loose, it does almost
nothing (−3 %). Where it is stuck matters far more than how strongly:
- bonding the outer 60 mm captures 78 % of the full-glue gain;
- a centre that has come unstuck out to r = 100 mm costs nothing (98 % kept);
- even a soft full-face tape captures ≥ 85 %.

**Mesh tension** (Dylan: ~10 N/cm, i.e. 1000 N/m) adds only 0.02–0.04 mm with the real edge (0.05–0.23 mm on a simply
supported edge). 5–10 N/m would add less than 1 µm.

**Edges.** The board's bending span is the 402 mm support-plate aperture. The O-ring (seal at 208.4 mm) and the frame
face sit just outside it and pinch the board onto the foam, so the edge is 96–97 % of a clamp. If the frame rides on
the O-ring rather than bottoming on the board, that drops to 89–95 % at 10 mbar. The exact edge moves the dish by only
5–10 %.

### 1. Geometry: what holds the board (from the STEP file)

`MX17 2026 v1.3 05 06 2026.stp`, global placements from gmsh's OCC importer (bounding boxes per labelled volume) plus a
direct parse of the `joint` product. Distances are from the active-area axis.

| mm | part |
|---|---|
| 0 – 201 | free span: the 8 mm Al support plate has a 402 × 402 mm through-aperture; only the Rohacell is behind the board |
| 201 – 205 | board on the Rohacell over the plate, gas above (inside the 410 mm frame aperture) |
| 205 – 206.55 | inner lip of the frame's lower face |
| 206.55 – 210.25 | O-ring groove; O-ring ("joint", 3.7 mm wide, 6 mm tall in the CAD, overlapping the uncompressed board) seals at ≈ 208.4 |
| 210.25 – 220 | frame face on the board; screws (Ø ~7.6 mm heads, 40 mm) at 214 mm on a 55 mm pitch through flange, frame and board |
| 220 – 250 | board overhang (470 mm board, Rohacell and plate offset +15, +15 mm) |

A second O-ring seals the window flange to the top of the frame (z 299–305 mm).

The screws end 1.5 mm into the Rohacell in the CAD (tips at z = 267.7, plate top at 266.2), so the drawing does not
show what they thread into. The model needs only that the frame bears on the board.

The board is larger than the active area (470 vs 399 mm), but outside 201 mm it is pressed onto the foam and plate,
and beyond the O-ring it is pinched under the frame face. So the span that bends is the plate aperture, not the board,
the frame aperture (410) or the O-ring line (417).

### 2. Models

#### 2.1 Plate (`plate.py`)

Large-deflection (von Kármán) two-layer plate over the aperture.

- **Layers.** The PCB (layer 1) and the Rohacell (layer 2, optionally with the 25 µm mylar on its far face as part of
  it) share the deflection w. Each has its own in-plane displacement at its own neutral surface.
- **Energy:**
  - bending ½ΣD_i[w_xx² + w_yy² + 2νw_xx w_yy + 2(1−ν)w_xy²];
  - membrane ½Σε_iᵀA_iε_i with ε = sym∇u_i + ½∇w∇wᵀ;
  - interface ½k(x, y)(s_x² + s_y²), slip s = u₁ − u₂ + d∇w, with d the distance between the neutral surfaces;
  - loads −q w − m∇²w (gas plus weight, and the mesh-tension moment).
- **Edges.** w = 0, with rotation clamped, simply supported, an elastic spring K, or an imposed rotation. In-plane
  immovable (bolted) or free.
- **Discretisation.** Bending by finite differences (w_xy at cell centres, ghost nodes at the edge); membrane on Q4
  cells (2×2 Gauss); interface slip with one-point quadrature (the 2×2 rule locks as k → ∞). Newton iteration with
  pressure continuation; 41×41 grid in the scans.
- **Bench observable.** The surface is fitted with the bench basis [1, U, W, U²/2, W²/2, UW] (U, W in 100 mm) over
  the efficient area 399 × 360 mm, and the depth is 0.5·k̄·1.5², exactly as `fb_bow_maps/summary.py` computes it.
  For an edge-held board this is about half the true dip w(150) − w(0), because the shape is not a parabola.

#### 2.2 Edge (`edge1d.py`)

The 10–20 mm clamping zone is below the 2-D grid (10 mm cells), so a 1-D cross-section in cylindrical bending at
0.25 mm resolution models it, from the centre to the overhang end:
- Rohacell foundation outside 201 mm: k_f = E/t = 1.4×10¹⁰ N/m³, compression only (the tape cannot pull the board onto
  the plate), optional precompression.
- Frame face as a rigid one-sided contact over 205–206.55 and 210.25–220 mm ("bottomed").
- O-ring sealing reaction (0 or 2000 N/m) at 208.4.
- Gas inside the seal.
- Alternative: the frame rides on the O-ring as a preloaded line spring (10⁶–10⁷ N/m²).

It returns K_eff = M/θ at the aperture edge, which the 2-D model uses as its spring edge ("real edge").

#### 2.3 Window (`window_gauge.py`)

The same solver in its membrane limit: 60 µm PET, E 3.8–5.0 GPa, ν 0.38, on the 400.2 mm flange aperture, with no
pre-tension.

#### 2.4 Materials and stack

| part | values |
|---|---|
| PCB | structural laminate t (FR4 + 5 Cu layers + 50 µm coverlay); nominal 1.6 mm, scanned 1.2–2.4. The CAD's 1.70 mm counts the mesh and the 150 µm gap |
| FR4 | 20 GPa (17–24) |
| Cu | 117 GPa, smeared by in-window coverage (0, 0.76, 0.458, 0.457, 0.53) |
| Rohacell 51 | E 70 MPa, 52 kg/m³ (31 IG at 36 MPa as a variant) |
| back mylar | 25 µm, 4.5 GPa |
| bench load | board weight, cathode up: ≈ 0.35 mbar equivalent |

#### 2.5 Validation (`validate.py`, `results/validate.json`)

| check | model | reference |
|---|---|---|
| linear α = w₀D/(qa⁴), simply supported | 0.004062 | 0.00406 (Timoshenko, +0.05 %) |
| linear α, clamped | 0.001268 | 0.00126 (+0.6 % at N = 61, +1 % at N = 41) |
| spring edge, K → 0 / ∞ | SS / clamped | — |
| interface k = 0 | 10.29 N·m | D₁ + D₂ = 10.39 |
| interface k = 10¹² N/m³ | 18.13 N·m | composite section 18.26 |
| SS plate under edge moment m = 1 N·m/m | 1.3228 mm | exact (Poisson / Prandtl constant) 1.3231 mm |
| membrane limit (0.2 mm plate, 0.5–10 mbar) | — | Vlassak–Nix law, within 0.6–1.2 % |
| window solver | — | Vlassak–Nix, within 0.1 mm |

### 3. Results

#### 3.1 Edge stiffness of the real mounting (`results/edge1d.json`, compare.md §7)

| PCB | K_eff, frame bottomed (N·m/m) | K·a/D | 1-D centre, toward pinned | frame on O-ring, 10 mbar |
|---|---|---|---|---|
| 1.3 mm | 700–770 | 70–77 | 3 % | K 370, 5 % |
| 1.6 mm | 1110–1200 | 60–64 | 3 % | K 460, 8 % |
| 2.0 mm | 1800–1880 | 50–52 | 4 % | K 590, 11 % |

- The result is almost independent of pressure and of the O-ring sealing force. A 20 µm foam precompression stiffens
  it by 40 %; a softer foam (half k_f) softens it by 15 %.
- The board lifts by less than 40 µm anywhere outside the aperture. With the frame riding on the O-ring at 10 mbar, the
  rim pivots about the seal and the overhang lifts about 0.5 mm.
- The first version of this study used K = E b³/12t ≈ 3900 N·m/m (a 15 mm foam pinch). That is 3.5× too stiff; the
  dish moves by +3–7 %.

#### 3.2 Bow vs pressure, thickness and backing (real edge; `figures/pcb_and_window.png`, slide 7)

Bench depth (mm) at 5 / 10 mbar:

| PCB | Rohacell loose | Rohacell + skin bonded |
|---|---|---|
| 1.3 mm | 0.72 / 0.99 | 0.47 / 0.75 |
| 1.6 mm | 0.59 / 0.86 | 0.38 / 0.64 |
| 2.0 mm | 0.43 / 0.68 | 0.28 / 0.49 |

- **True centre deflection** is 2–2.5× larger (1.6 mm, loose: 1.55 mm at 5 mbar, 2.2 mm at 10 mbar). The bench quotes
  the fitted depth, so that is the number to compare.
- **Weight alone** gives 0.03–0.08 mm. At n_TOF (vertical) drop that term.
- **Response is sub-linear,** ∝ Δp^0.5–0.6 at 5–10 mbar, because membrane stretching takes over once w ≈ t. The
  earlier linear estimate ("0.3–0.7 mm per mbar", `physmodel.py` and `08b_bow.tex`) over-predicts by 2–3× and compares
  the true dip.
- **Other variants:**
  - FR4 17 / 24 GPa: +7 / −9 %.
  - Rohacell 31: +3 % loose, +13 % bonded.
  - Ideal clamped vs simply supported (loose, 5 mbar): 0.55 vs 0.76 mm.
  - In-plane free edges: +10–35 %.

#### 3.3 Rohacell: how and where it sticks (slides 8–9; compare.md §2)

Share of the full-glue stiffening captured at 5 mbar (1.6 mm PCB), from loose (0.57 mm) to glued (0.38 mm):

| bond | captured | depth at 5 mbar |
|---|---|---|
| loose (contact only; also tape joining the foam's edge to the board outside the aperture) | 0 % | 0.57 mm |
| 25 mm band at the aperture edge only | 33 % | 0.50 |
| soft foam tape, full face (k = 10⁸ N/m³) | 40 % | 0.49 |
| central r < 100 mm patch only | 45 % | 0.48 |
| tape strips 25 mm wide every 134 mm | 68 % | 0.44 |
| 60 mm band at the aperture edge only | 78 % | 0.42 |
| bonded, centre unstuck to r = 150 mm | 81 % | 0.41 |
| thin acrylic PSA, full face (k = 10⁹) | 85 % | 0.41 |
| tape strips 50 mm wide every 100 mm | 92 % | 0.39 |
| stiff PSA, full face (k = 10¹⁰) | 97 % | 0.38 |
| bonded, centre unstuck to r = 100 mm | 98 % | 0.38 |
| glued, full face | 100 % | 0.38 |

**Why the rim matters.** The foam stiffens the board as a sandwich core between the PCB and the back mylar, carrying
shear between them. In a uniformly loaded plate that shear is largest near the supports and zero at the centre. So a
bond near the edge does the work and a debonded centre costs little. The foam is soft in-plane (70 MPa), so even a weak
adhesive can drag it along: grip barely matters, coverage does. Without the bonded mylar skin the gain is about half.

The patterns were run with the 3900 N·m/m edge; the fractions do not depend on the edge.

#### 3.4 Window as a pressure gauge (slide 6, `figures/gauge.png`)

Window centre sag (E = 4.5 GPa; the 3.8–5.0 GPa band is ±0.4 mm at 3 mbar):

| Δp (mbar) | 1 | 3 | 5 | 10 | 20 | 40 | 100 |
|---|---|---|---|---|---|---|---|
| sag (mm) | 5.9 | 8.5 | 10.1 | 12.7 | 16.0 | 20.2 | 27.4 |

- Sag ∝ Δp^⅓, so ±1 mm on a ~10 mm sag gives Δp to ±30 % and the board prediction to ±15 %.
- A pre-tensioned window sags less, so a measured sag means at least the tabulated Δp.
- `gauge.png` plots the expected board dish directly against the window sag.
- Overpressure for the measured dish from pressure alone (real edge):

  | scenario | 1.2 mm | 1.7 mm | 2.3 mm |
  |---|---|---|---|
  | 1.3 mm PCB, loose (softest realistic) | ≈ 16 mbar | ≈ 42 mbar | > 100 mbar |
  | 1.6 mm, loose | ≈ 21 mbar | ≈ 53 mbar | > 100 mbar |
  | 1.6 mm, bonded | ≈ 30 mbar | ≈ 63 mbar | > 100 mbar |
  | 2.0 mm, bonded | ≈ 40 mbar | ≈ 82 mbar | > 100 mbar |

#### 3.5 Mesh tension (slide 10, compare.md §7)

**Bulk mesh.** The mesh is laminated on the board (bulk pillars). Its tension T is balanced by an equal compression
in the board, so the pair carries no net in-plane force and no stress stiffening or softening. Only the moment
m = T·e about the board's neutral surface is left, with e ≈ 0.8 mm. It cups the board in the measured sense.

| T | real edge, 0 / 3 / 10 mbar | simply supported edge |
|---|---|---|
| 10 N/m | +0.3 µm | — |
| 10 N/cm (1000 N/m; the actual tension, Dylan 2026-10-28) | +0.04 / +0.02 / +0.01 mm | +0.23 mm at 0 mbar, +0.05 at 3 |

The moment and the pressure add almost linearly. A perfectly clamped plate suppresses a uniform moment completely.

**Floating mesh** (not bulk), for completeness. The mesh's own tension needs T·κ ≤ ε₀E²/2 ≈ 48 Pa to keep it on the
pillars. At 10 N/m that is about 0.6 Pa, so the mesh follows the board. At 10 N/cm the mesh would stop following
beyond about 0.5 mm of dish.

#### 3.6 Shape test (slide 11, compare.md §5)

Each view's measured w0 profile is fitted as w0 = c + α·s_model(u). Σχ² over 9 views (63 dof):

| model shape | Σχ² |
|---|---|
| pressure, real edge | 1431 |
| pressure, clamped | 1626 |
| parabola | 1065 |
| pressure, SS | 924 |
| mesh-tension moment, SS edge | 848 |
| imposed edge rotation | 864 |

- An edge-held plate's slope turns over before the rim. The data steepen toward it (det2 Y, det3 X/Y, det4 X/Y,
  det6 Y). None of the shapes fits.
- Part of that is reconstruction near the strip ends. Read as geometry, it points to an edge load or a built-in shape,
  not a uniform pressure.
- The w0 amplitude with a flat cathode implies a dish of 2.8–3.0 mm.

### 4. What it means, and checks

1. **Pressure explains 0.25–0.6 mm of the 1.2–2.3 mm dish at 3–5 mbar.** Bond quality moves this by ±25 %, the edge
   by 5–10 %, the board thickness by about ±30 %, and mesh tension not at all.
2. **Not ruled out:**
   - The bench overpressure is really 20–60 mbar.
   - Built-in board warp: ordinary fab tolerance 0.75 % ≈ 3 mm over 400 mm. It would survive vertical mounting at
     n_TOF.
   - An edge load from the mounting (frame flatness, screw torque, cables, M1 cards); the rim-steepening shape points
     there.
   - The bench depth is over-read: the ±0.4 mm reconstruction systematic and the ≤ 0.6 mm M3 bow put the low end at
     0.8–1.2 mm.
3. **Open questions** (now asked of Stephan, §13).

### 5. Files and how to rerun

All in `MX17_Geant/mechanics/pcb_bow/`; Python from `~/PycharmProjects/nTof_x17/.venv`.

| file | what |
|---|---|
| `plate.py` | 2-D two-layer large-deflection plate solver; `fit_depth` = the bench observable |
| `validate.py` | closed-form checks → `results/validate.json` |
| `scenarios.py` | 60-scenario scan, groups A–F (thickness × backing, bond patterns, edges, materials, vertical, non-pressure shapes) → `results/scenarios.json`, `maps.npz`; per-scenario cache in `results/cache/` (git-ignored); `NPROC` workers, ≈ 45 min on 3 |
| `edge1d.py` | 1-D model of the real mounting → `results/edge1d.json` |
| `real_edge.py` | 2-D with the real-edge K and mesh tension (groups G, M) → `results/real_edge.json` |
| `high_pressure.py` | sweeps to 100 mbar (H: earlier edges, HG: real edge) → `results/high_pressure.json` |
| `window_gauge.py` | window sag vs pressure → `results/window_gauge.json` |
| `compare.py` | tables (`results/compare.md`, `compare.json`) and figures; reads nTof_x17 `fb_bow_maps/results` |
| `make_mech_deck.py` | the slide note → `deck/mx17-board-mechanics.html` |

Order: `validate.py`, `scenarios.py`, `edge1d.py`, `real_edge.py`, `high_pressure.py`, `window_gauge.py`,
`compare.py`, `make_mech_deck.py`. Publish with
`python3 ~/PycharmProjects/dylan-cern-site/scripts/add-note.py deck/mx17-board-mechanics.html --slug mx17-board-mechanics --force --deploy`.

### 6. Limits

- Kirchhoff kinematics per layer: no Rohacell core shear (estimated < 1 % at this span).
- Grid ≈ 1 %.
- The board stays in contact with the foam over the aperture (true under pressure; with the weight alone and a loose
  foam they could separate, a ≤ 0.05 mm effect).
- Isotropic FR4 and a square aperture.
- No initial warp: the model gives the change from the unloaded shape.
- The window has no pre-tension.
- The 1-D edge model is linear in bending, nonlinear only in contact; its K is used as a linear spring in 2-D.
- The bond-pattern scan used the earlier edge stiffness.
