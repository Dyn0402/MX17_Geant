# Needed external inputs — the register of what the MX17 model assumes

**Written:** 2026-08-06, when the as-built geometry
(`shared/MX17ModuleGeometry.hh`) landed. One place for every number the module
description *assumes* because nobody has given us the measurement, ordered by
how much the answer would move a result. Each item states the current
assumption, why it matters, and what to ask for. Companion figure:
`design/figures/mx17_stack_status.png`.

Legend: ⬜ needed · 🟡 partially known · ✅ resolved.

**Audited 2026-12-17 against the ground-truth ledger** (nTof_x17
`docs/detector_spec/DECISIONS_LEDGER_2026-12-17.md`; decisions by Dylan and statements by
Stephan and Bertrand outrank this register). The chambers are gone, so no item here can be
answered by a new measurement: only records, Stephan, Bertrand and Dylan's decisions. Changes
made by the audit: the Ni/Au finish on L3 is placed (§6), the response model's default
insulator is the production stack (§6), and the n_TOF gas `ArIso9010` (90/10) exists
(the n_TOF libraries before ran the 95/5 `ArIso`). Items the ledger leaves open and the
header keeps as assumptions: the overpressure (§2), the Rohacell grade (§3), the barrel plating of the pad vias
(20 µm, §6), the pillar material and shape (§6d), the photoresist passivation bands at the strip ends (not placed),
and the gas at 1 atm (to become the best-estimate pressure for the n_TOF library, decided 2026-12-17, not started).
**Settled by Dylan on 2026-12-17 afternoon (do not list as open again):** nothing fills the CAD's 1.70 mm slot (only the
5 mm Rohacell, glued directly under the board; the model puts the board directly on the Rohacell, no glue layer); the
pad vias are NOT filled (open, plated barrels; placed in the header in dcb8e88); the 5 mm window–cathode gap is flushed
by the chamber gas (the model has chamber gas there).

---

## 1. ✅ Micromesh weave specification

**Known since 2026-12-14 (Dylan): the mesh is Asada MS-400/19**, a woven stainless-steel cloth of the "MS hard mesh"
type (https://asadamesh-global.com/en/product-introduction/product_information/hardmesh_type_ms/). The catalogue row
gives 400 mesh (63.5 µm pitch), 19 µm wire, 45 µm opening, 49 % open area, 42 ± 2 µm thick as woven, and 30 ± 2,
23 ± 1 or 18 ± 1 µm with the soft, middle or heavy calender. Ours has the middle calender, 23 µm. The page does not
give the steel grade or the weight. Stephan named AISI 316 (2026-11-24).

In the header: `meshWire_um = 19`, `meshOpen_um = 44.5`, `meshThick_um = 23`. Calendering flattens the wires where
they cross but removes no steel, so the steel per unit area is that of the round wires, π·19²/(2·63.5) = 8.9 µm of
solid steel, 0.0071 g/cm² and 0.05 % of a radiation length. The slab is 23 µm thick at fill 0.388. The crimp of the
wires adds about 5 % and is not included.

**What this replaces.** The header had the microscope sample of 2026-11-18 (next paragraph) as an 11 µm slab at fill
0.208, which is 0.0018 g/cm². That model took each wire as an ellipse 18 µm wide and 5.5 µm thick. It therefore held
four times less steel than the real mesh. The fill formula was π·w/(4p) for any thickness. It is now π·d²/(2·p·t),
which is the same for an uncalendered weave (t = 2d) and conserves the steel for a calendered one.

**Not redone:** the Garfield field maps and the transparency study (`response/meshcell/`) use 19 µm wires on a 67 µm
pitch, uncalendered (38 µm). The real weave has a 63.5 µm pitch and is 23 µm thick. The optical open area is 0.49
instead of 0.51.

*History.* **Measured 2026-11-18 (Alexandra, microscope image + "Calendered Mesh
Anatomy" note):** calendered plain weave, **18 µm wire width** (seen from
above), **50 µm opening**, **68 µm pitch** (≈ 374 wires/inch), **11 µm thick**
after calendering, optical open area (50/68)² = 54 %. In the header as
`meshWire_um = 18`, `meshOpen_um = 50`, `meshThick_um = 11` → 11 µm
effective-density slab at fill π·18/(4·68) = 0.208, 0.0018 g/cm² of steel
(was the 19/48 µm round-wire placeholder: 38 µm at fill 0.223, 0.0067 g/cm²).
The 38 → 11 µm goes into the FR4 residual (264.4 → 269.8 µm per layer).

**Still assumed:** each wire is a flat ellipse 18 µm wide and 11/2 = 5.5 µm
thick (the two wire sets just touch at a crossing), which is the note's own
model. That cross-section implies a ~10 µm round wire before pressing. If the
wire was really 18 µm round and only flattened at the crossings, the steel per
area would be ~3× higher (≈ 0.006 g/cm², close to the old placeholder). The
wire diameter before calendering, or the mesh areal weight from the supplier,
settles it. Either way it is < 5·10⁻⁴ X₀.

*History:* the P2 weave (19 µm wire, 48 µm opening → 38 µm slab at fill 0.223)
was chosen as a placeholder on 2026-08-06 because the real MX17 spec was not
to hand.

**Why it matters:** the mesh is directly above the amplification gap; its
areal mass sets electron backscatter/absorption at the gap boundary and the
X-ray conversion rate closest to the amp region. The previous solid-30 µm
model overstated the mass ×3.5; a wrong weave spec moves it by tens of
percent. Optical transparency (54 % measured; ~51 % for the P2 weave) is *not* modelled —
only the material budget.

**Ask for:** the mesh designation on the MX17 build sheet (e.g. "48/19" or
wires-per-inch + wire Ø).

## 2. ⬜ Operating gas overpressure (window bulge)

**Assume now:** ~3 mbar → 8 mm sag from Hencky's membrane solution
(w₀ ≈ 0.662·a·(p·a/(E·t))^⅓, a = 200.1 mm half-span, E = 4.5 GPa, t = 60 µm).
Exposed as `--bulge-front <mm>`; the p^⅓ scaling means 1–10 mbar only spans
≈ 6–12 mm.

**Why it matters:** the bulge adds up to 8 mm of chamber gas on the beam path
ahead of the drift region and changes the window-to-mesh distance across the
face. Only a recorded overpressure (Stephan's records) can pin it now; the n_TOF
library runs without the bulge (Full_Geant turns it off).

## 3. ✅ Rohacell-back aluminized mylar thicknesses

**Answered (Stephan Aune, 2026-12-15), in the header since 2026-12-16:** the back foil is
the window foil, 60 µm Mylar with 200 nm of Al on one side, the Al facing away from the
chamber (downstream). Before: 25 µm mylar + 0.1 µm Al, assumed. The Rohacell grade (51)
is still assumed.

**Why it matters:** small on-axis effect (it sits behind the 1.70 mm board and
5 mm rohacell), but it is the last layer before the support plate and shows up
in albedo/backscatter for the Sr-90 runs. The Rohacell grade is a question for
Stephan's records (ledger §10).

## 4. ✅ Amplification gap: 150 µm

**Confirmed by Dylan, 2026-08-06.** The 150 µm both sims carried is correct;
the 128 µm bulk-standard question is closed.

## 5. 🟡 Which side the window Al and cathode Cu face

**Window: answered (Stephan Aune, 2026-12-15), in the header since 2026-12-16.**
200 nm of Al on the outer face, away from the chamber (Al → mylar in beam order,
`winAlOutside`). Before: 0.1 µm on the drift side. **Cathode: copper on one side only,
9 µm, on 50 µm Kapton** (Dylan 2026-12-16, Stephan confirmed what the paper had). Which
face carries it is not stated; the header puts it on the drift side, where the drift
electrode has to be.

**Assumed until 2026-12-16:** both metals face the drift gas (mylar → Al and kapton → Cu in
beam order). This is the physically sensible reading — P2 confirmed the
analogous question for their cathode ("Al on gas side") — but it is untraced
for MX17.

**Why it matters:** sub-µm layers; irrelevant to energy deposit, marginally
relevant to very-low-energy electron emission off the surfaces.

## 6. ✅ Readout PCB internal stackup: production stack-up received 2026-12-14

**Closed 2026-12-14.** Bertrand Mehl (CERN MPT workshop) sent the production stack-up of board 3498-A. The reply, the
production drawing and the comparison with what we assumed are filed in nTof_x17
`docs/detector_spec/stackup_3498A/` (`README.md` there is the reference). `AsBuiltSpec()` now builds this stack.

| layer, from the resistive strips down | thickness | in the model |
|---|---|---|
| polyimide, UBE Upisel | 25 µm | `PCB_Kapton` |
| prepreg EM-528 (1 × 28 µm) | 28 µm | `PCB_Cu_1`, FR4 inside the active window |
| L3 top copper, outside the active area only | 9 → 30 µm, Ni/Au finish | `PCB_Cu_1` outside the window (finish included since 2026-12-17) |
| L4 pads | 9 → 30 µm (± a few µm) | `PCB_Cu_2` |
| prepreg EM-370 (2 × 50 µm) | 100 µm | `PCB_FR4_2` |
| L5 Y strips | 17 µm (can be less) | `PCB_Cu_3` |
| core EM-370 | 100 µm | `PCB_FR4_3` |
| L6 X strips | 17 µm | `PCB_Cu_4` |
| prepreg EM-370 (2 × 50 µm) | 100 µm | `PCB_FR4_4` |
| L7 via lands | 9 → 30 µm | `PCB_Cu_5` |
| prepreg EM-528 | 28 µm | `PCB_FR4_5` |
| polyimide, UBE Upisel | 25 µm | `PCB_Kapton` (second slab) |
| L8 | no copper (removed in production) | not placed |

The board is 0.53 mm, and 0.50 mm inside the active area. The model until 2026-12-14 was the 1.70 mm body of the
mechanical CAD with 50 µm of kapton, five 26 µm copper layers and 5 × 269.8 µm of FR4. It had 1349 µm of glass-epoxy
where the board has 356 µm. `mm_sim --cad-board` (`MX17::UseCadBoard170`) still builds the old board, and its
geometry dump is byte-identical to the dump of the code before the change.

What the change does, for 8 MeV electrons at normal incidence in `-m full` (100 000 events each):

| quantity | old board | production board |
|---|---|---|
| mean energy deposit in the drift gas | 8.14 ± 0.03 keV | 8.14 ± 0.03 keV |
| mean energy deposit in the board | 626 keV | 268 keV |
| mean energy deposit in the SiPM wall + liquid scintillator | 4917 keV | 5187 keV |

The drift gas does not see the difference. The calorimeter behind the chamber does: about 270 keV more of the
electron's energy reaches it.

**What is still open, and what is not modelled.**

- *The 1.70 mm of the CAD* (settled). Bertrand did not know what the 1.70 mm is ("May the 1,7 is the MUX board ?").
  Dylan decided on 2026-12-17: nothing fills it; only the 5 mm Rohacell is glued directly under the board. The model
  puts the 0.53 mm board directly on the Rohacell, so the module is 1.03 mm shorter than the CAD. In the CAD the
  screws close the stack by 1.17 mm, and the drift gap and the window-to-mesh distance are set by the frame.
- *The L3 top copper.* It lies on the polyimide, outside the active window. The model keeps it under the polyimide,
  in the slab that is the prepreg inside the window (see the comment in `AsBuiltSpec()`).
- *The Ni/Au finish* (about 5 µm Ni and 0.1 µm Au on the top copper) is placed since 2026-12-17, as copper of
  equal mass in the L3 slab (coverage factor 35.19/28 instead of 30/28). It lies outside the active window.
- *The pad vias.* Each pad has a Ø 0.25 mm hole plated from L4 to L7 (Gerber). **They are NOT filled** (Dylan,
  2026-12-17: "We have already established that pad vias are NOT filled"): open, plated barrels. The barrels are
  placed in the header since dcb8e88 (see `HANDOFF.md`). Only the barrel plating (20 µm) is an assumption.
- *The response model* uses the production insulator by default since 2026-12-17: 25 µm of polyimide and 28 µm of
  prepreg (`prod3498A_central`, 53 µm; the ledger value, STATED by Bertrand). The 50 µm kapton + 18.8 µm glue stack
  (70.5 µm effective) of the shipped kernels stays selectable (`MX17_RESPONSE_STACK=shipped`), and every product
  records its stack. Still open: whether the 28 µm is before or after the resin fills the pad channels (the
  `_thin` / `_thick` stacks bracket it), and the model treats L5 as a grounded plane while it is the Y-strip layer
  (`design/report/PRODUCTION_INSULATOR_2026-12-14.md`).
- *The board bow study* (`mechanics/pcb_bow`) took a 1.6 mm board. Its addendum of 2026-12-14 reruns the model on
  the 0.50 mm board.

Everything below this line is the history of the question, kept for the record. It describes the model before
2026-12-14.

---

> **Partially closed for the RESPONSE side 2026-08-08 (V6,
> `design/report/V6_PAD_GAPS_2026-08-08.md`):** the internal dielectric split
> does not propagate into the induced signal — bracketing the board under the
> inter-pad gaps from "ground at the pad plane" to "no conductor at all" moves
> prompt capture by only 1.7 %, so the ±90 µm FR4 ambiguity below is irrelevant
> to the weighting solve. The fab stackup drawing is still wanted for the
> GEANT4/material-budget side (backscatter off the board) and to settle the
> header's kapton→L3→FR4→pads ordering question — but it is no longer a
> response-chain blocker.

> **Names, corrected 2026-12-14.** The text below calls L3 a "guard ring" and
> L7 "fan-out", and gives every copper layer 26 µm. From the production files,
> L3 is top copper that exists only outside the active area (30 µm), L7 holds only
> the via lands under the pads (30 µm, no fan-out), and the thicknesses are
> 30 / 17 / 17 / 30 µm for pads, Y strips, X strips and via lands. The coverage
> table below is still the measured one.

**Now measured (2026-08-06, rev 2).** The copper is modelled as the five
physical gerber layers (L3 guard ring, L4 pads, L5 Y strips, L6 X strips,
L7 fan-out; L8 carries only the outline stroke), each a 26 µm sheet
density-scaled by its measured area coverage, and each split into two zones —
inside and outside the 399.36 mm active window:

| layer | active | outside | board avg |
|---|---|---|---|
| L3 guard  | 0.0000 | 0.3385 | 0.0941 |
| L4 pads   | 0.7600 | 0.0568 | 0.5645 |
| L5 Y      | 0.4577 | 0.1189 | 0.3635 |
| L6 X      | 0.4568 | 0.1194 | 0.3630 |
| L7 fan-out| 0.5285 | 0.0584 | 0.3978 |

**How the FR4 filler is obtained (and the assumption buried in it).** The CAD
gives one number for the readout board: a 1.70 mm solid body, mesh front face
to laminate back face. The model does not know the real internal dielectric
split, so it treats the FR4 as the *residual*: it subtracts everything whose
thickness we do think we know — mesh, amp gap, ESL, kapton, and the five 26 µm
copper layers — and divides what is left equally over the five FR4 layers.

The consequence is that **changing any other layer silently changes the FR4**.
When the ESL went 100 → 10 µm, the residual grew by 90 µm and the FR4 filler
went 246.4 → 264.4 µm per layer, keeping the board at exactly 1.7000 mm.

That is a *choice*, and it may be the wrong one. It assumes the CAD 1.70 mm is
the reliable number and the laminate takes up the slack. The alternative — that
the dielectric stack is fixed and the real board is 1.61 mm — is equally
consistent with what we know. The two differ by 90 µm of FR4, which is not
nothing for backscatter off the board.

**Needed:** a fab stackup drawing, which would settle the per-layer dielectric
thicknesses and turn this residual into a real number. Until then, anyone
reading a board-body thickness out of this model should know it is pinned to
CAD by construction, not derived.

Two corrections went in with this revision, both of which changed the as-built
result (`--legacy-geometry` is unaffected and remains bit-identical):

1. **Rasterizer bias.** `analyze_cu_coverage.py` drew every aperture with
   PIL's endpoint-*inclusive* `rectangle`/`ellipse`, inflating each feature by
   one pixel per dimension — +16 % on the 0.68 mm pads at the old 0.05 mm/px
   default. The previous numbers (0.095/0.651/0.419/0.420/0.456) were
   therefore ~13 % high on every fine-featured layer; the L3 guard ring, being
   one large solid shape, was almost unaffected. Fixed, default raster raised
   to 0.02 mm/px, and `--selftest` now checks the rasterizer against the
   analytically exact pad grid (0.68²/0.78² = 0.76003) so it cannot regress.
2. **Radial smearing.** One board-wide coverage per layer put ~26 % too little
   copper in the active area and up to 10× too much outside it. Hence the
   two-zone build, which costs nothing.

**Still open:** the per-layer copper *thickness* (26 µm is the historical
guess; ½-oz 18 µm is the common fab default) and the kapton/dielectric split.
A fab stackup drawing would settle it — this is now the dominant uncertainty
on the board, well above the ~0.2 % residuals in the coverage measurement.

**Update 2026-08-08 — the coverlay kapton is closed, the adhesive under it is
not.** The kapton is 50 µm (`pcbKapton_um`, matching the MX17_Full_Geant PCB
stack), so it is no longer a response-model scan axis. What is *not* known is
the acrylic adhesive laminating it to the pad copper. Estimated at 25 µm as
supplied — the standard pairing for a 2 mil coverlay — less the volume that
lamination drives into the 100 µm trenches between the 26 µm-tall pads, giving
**18.8 µm over the pad face**. That is 29 % of the insulator the pads see and
moves the prompt sum rule S(0)/C(0) from 0.913043 to 0.881583, so it is not a
rounding error. Two things would close it: the same fab stackup drawing, or a
direct capacitance measurement of a pad against the ESL.

**🟡 Sub-question, and it is the one that actually decides the number: does a
coverlay adhesive spec quote the AS-SUPPLIED coating or the FINAL BOND LINE
over copper?** This is a datasheet/process fact, not physics, and it is open
(2026-08-08). It selects `GLUE_FLOW_MODEL` in `response/common/constants.py`:

- *as-supplied* → `"conserved"` (the default). Lamination redistributes the
  adhesive; the channels between pads must fill from somewhere and the only
  source is the adhesive itself, so the over-pad layer thins by the channel
  volume. Adhesive **flow is a specified, required property** of coverlay —
  void-free encapsulation of copper topography is the whole point, "low-flow"
  coverlay is sold separately *because* flow is the default, and a heated
  vacuum press exists precisely to fill the channels rather than trap air. On a
  400 mm panel the interior is a closed system: ~200 mm of viscous thermoset to
  a free edge. The 50 µm film cannot dip into a 100 µm channel either
  (span/thickness = 2, so it is rigid there and sits flat on the pad tops).
- *final bond line* → `"uniform"`. The spec already accounts for flow, so no
  correction applies.

**It matters less than it looks.** `conserved` at 25 µm supplied gives
d_eff = 70.5 µm; `uniform` at 18 µm gives 69.7 µm — the two disagreements
largely cancel. Across the whole plausible space (either model, 12–35 µm
supplied) d_eff spans 56–88 µm, *all* of it far from the 50 µm that assuming no
glue would give. Production stays `conserved` @ 25 µm (decision 2026-08-08).

⚠️ **A related discrepancy this surfaced, still unresolved.** Read literally,
the header stacks coverlay kapton → L3 guard ring → 264 µm FR4 → L4 pads, i.e.
it puts a quarter of a millimetre of laminate between the ESL and the pads.
L3 has *zero* copper inside the active window and the FR4 is the equal-division
residual, so that separation is an artifact of the residual rather than
measured geometry — but the response model assumes the physical adjacency for a
resistive Micromegas (ESL on kapton, kapton laminated straight to the pads) and
the two therefore disagree about the one distance that sets the induced signal.
Irrelevant to material budget, decisive for the response. See the note under
the stack table in `README.md`.

### Real copper pattern — now the DEFAULT (2026-08-06, Dylan)

The three signal layers are an exactly regular 512 × 512 grid on a 0.78 mm
pitch spanning ±199.29 mm, verified flash-by-flash against the gerbers. The
model builds their real geometry — 0.68 mm square pads (L4), Ø0.50 mm dots +
0.098 mm bus traces (L5/L6) — via nested `G4PVReplica`, at ~+3 % CPU and no
extra memory. `--homogenized-readout` falls back to density-scaled sheets.

Only the dot→bus connector stub is approximated: it exists in ~2/3 of the
cells (so it is not periodic and cannot go in a replica cell as-is), and is
therefore entered in every cell at the width that reproduces the measured
layer coverage exactly.

**L3 (guard ring) and L7 (fan-out) are NOT patterned** — their artwork is
irregular, so they stay as the two-zone density-scaled sheets above. That is
the remaining approximation in the board copper. L7 in particular is 0.53
covered inside the active area (vias/fan-out), so if board backscatter ever
turns out to matter at the percent level, L7 is the next thing to model.

## 6b. 🟡 M1 front-end cards

**Now gerber-anchored (2026-08-06, rev 2):** the M1 gerbers turn out to be
drawn in the readout-board frame at the as-mounted position — card outline
41 × 160 mm at radial 219.4..260.4, tangential centre +100 (edge-mill layer),
with the bottom pogo-pad field landing exactly on the board's connector
copper. The model places four cards (2 per connector edge, tangential ±100),
laminate flat on the board with **no standoff** (Dylan), six Cu layers at
26 µm density-scaled by card-window coverage (0.1405/0.1034/0.1078/0.1109/
0.1051/0.0362, re-measured after the rasterizer fix in §6 — the previous
0.147/0.110/0.114/0.117/0.111/0.041 were 4–12 % high) with FR4 filler.

**Still assumed:** bare-laminate thickness 1.6 mm (the CAD 6.6 mm envelope
includes the Mec8 output connectors soldered on top and the thin JZ pogo-pin
connector underneath — both omitted from the model; add simple blocks if the
M1 mass ever matters). The card inner edge is clipped 219.4 → 220.0 mm where
the plain-ring gas-frame model has its outer wall (the real frame must be
relieved there).

## 6c. 🟡 Resistive layer: ESL strips 486/294 µm on 780 µm — thickness still open

**Width and pitch locked 2026-12-16 (Dylan):** 486 µm wide with 294 µm gaps on the
0.78 mm pad pitch, the gaps over the pad centres, from Saclay microscope photos of two
June 2026 boards (nTof_x17 `docs/detector_spec/microscope_2026-12-15/FINDINGS.md`).
The January–May boards carried another print (683 µm, the M-Cube screen); chambers A, B
and E show none of its beat.

*Superseded:* "Confirmed (Dylan 2026-08-06): vertical ESL resistive strips, 550 µm wide
with 250 µm gaps (0.8 mm pitch — deliberately not the 0.78 mm pad pitch)"; that was from memory. Both:
over 412 × 412 (the deposit boundary from `3498A_top-resist.gbr`; the strip
artwork itself is not in the gerber set — the strips are built from the
confirmed spec, not from a gerber).

**Thickness 🟡 about 10 µm — STATED, never measured after curing.** Modelled as
10 µm since 2026-08-07; Stephan, via Dylan (2026-12-16): "height of resist is roughly
10 um" (ledger §2). It replaced an earlier 100 µm guess.
It is the right *order* for a screen-printed thick-film resistive layer — the
ATLAS NSW resistive strips are ~15–20 µm, and 100 µm would be unusually thick
for a single print pass — but "right order" is not a measurement. **Wanted: the
ESL paste grade + fired thickness from the screen-printing house**, which would
also pin the sheet resistivity that `design/RESPONSE_SIM_PLAN.md` currently
scans over. (No new measurement is possible: the chambers are gone.)

Sensitivity: this sets both the ESL material budget and the depth of the
inter-strip gas grooves, and the grooves are scored as amplification gas — so
the groove contribution scales linearly with it (2.0 % of amp-gas edep at
10 µm; it was ~20 % at 100 µm).

**Now built as real strips (default).** 527 strips of 486 µm on the 0.78 mm
pitch (until 2026-12-16: 515 of 550 µm on 0.8 mm), one `G4PVReplica` level inside a
`ResistLayer` envelope. Coverage 527 × 0.486 / 412 = 0.622 (was 0.6875), the same as
the density-scaled slab within 0.2 % — but the 294 µm inter-strip grooves are real
chamber gas rather than reduced-density paste.
`--homogenized-readout` restores the slab.

**Grooves are scored as amplification gas (Dylan, 2026-08-07).** The replica
cell is named `AmpGas`, so ionisation in the grooves counts toward the
amplification signal — right, because the grooves are only 10 µm deep at the
bottom of a 150 µm gap, so the amplification field runs through them
essentially undisturbed. The strips keep the exact name `ResistivePaste`, so
`edepResistPaste` is unchanged in meaning. Measured effect: the grooves add
**2.03 % of the amp-gas energy deposit**, matching the 2.04 % expected from
0.3125 × 10 µm / (150 + 3.125) µm.

> ⚠️ **Caveat for anything consuming `ClusterTree`.** The groove cells are
> thin, so Geant4 forces short steps there and each step writes its own row.
> Grooves are 2.0 % of amp-gas *energy* but **21.7 %** of amp-gas *rows*
> (mean 2.8 eV/row against 37.3 eV/row in the main gap). Sum `edep` or
> `nPrimary`; do **not** count rows as a proxy for ionisation. `nPrimary`
> itself is safe — `SteppingAction` carries the sub-W remainder
> probabilistically (`G4UniformRand() < frac`), so it does not lose
> ionisation to step segmentation.

**Still open:** nothing major on this layer now. Noted: the strip/pad pitch
mismatch (0.80 vs 0.78 mm) means a slowly beating moiré between strips and
pads; irrelevant for material budget, relevant for any charge-sharing model
downstream. The ESL sheet resistivity is still unknown (see
`design/RESPONSE_SIM_PLAN.md`, which scans it).

## 6d. 🔴 Bulk pillars

**Reopened 2026-12-20 (Dylan): `3498A_bulk.gbr` is the wrong mask.** Tracks show the pillars of chambers A to E on a triangular
grid with a spacing of 4.49 to 4.50 mm. Their effective diameter is 1.0 to 1.5 mm, so they shadow 4 to 10 % of the area, not
1.3 %. The header still builds the grid described below, and no replacement is decided. We wait for Stephan to say which mask
film was used. Evidence: nTof_x17 `detector_rnd/pillars/report.html`, ledger §0c.

An exact 85 × 85 grid at 4.68 mm pitch spanning ±196.56 mm (`3498A_bulk.gbr`, mask
Ø 0.6 mm), standing in the amplification gap. The June 2026 bulk is larger than the mask:
0.69 mm across the top of the cap, 1.05 mm across the ring around it, footprint
0.75–1.0 mm (nTof_x17 `docs/detector_spec/microscope_2026-12-15/FINDINGS.md` §4). The
header nevertheless builds the mask, Ø 0.6 mm (1.3 % of the gap volume): Dylan, 2026-12-16,
"take the gerber at face value". The larger as-built size is a stated limit. (Commits
7d345c6 to 3342f1c built 0.88 mm cylinders by mistake.)
Modelled as polyimide-coverlay cylinders placed as daughters of the AmpGas volume.
Pillar material (coverlay ≈ kapton) is an approximation.

## 7. 🟡 Per-arm orientation of the module asymmetries (Full_Geant)

**Assume now:** every arm has the module's +x/+y connector edges (the
(+15,+15) plate offset and the M1 card edges) oriented the same way in its
local frame.

**Why it matters:** only for peripheral scattering in the 4-arm sim; the
active regions are unaffected. The photos/survey of the actual arm mounting
would settle it. Note also two Full_Geant-only deviations, commented in its
`DetectorConstruction.cc`: window bulge off (square terraced-dome corners
would falsely hit the neighbour arm's flange) and M1 cards off (straddling
cards reach 263 mm from the active axis and interpenetrate the neighbour
arm's flange at the surveyed arm distances).

## 8. 🟡 The 0.1 mm CAD seam at the frame/readout interface

The CAD places the readout-board top 0.100 mm *inside* the gas-frame z-range
while the drift gap is nominally "exactly 30.000 mm". The model keeps
kapton → mesh = 30.000 mm (frame = spacer; the 9 µm Cu cladding eats into the
gas), which makes the model's window-face → readout-top 35.11 mm vs the CAD's
35.01 mm. Sub-0.1 mm bookkeeping — flagged so nobody chases it as a bug.
