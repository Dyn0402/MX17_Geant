#pragma once
// MX17ModuleGeometry.hh
//
// Single source of truth for the MX17 Micromegas module layer stack, shared
// between MX17_Geant and MX17_Full_Geant (the latter includes this header via
// a relative path configured in its CMakeLists.txt — see the guard there).
//
// The module is described in a LOCAL frame: x,y transverse, z along the module
// normal with z = 0 at the upstream face of the flat window sheet and +z
// downstream into the detector. A bulged window extends upstream to z < 0
// (Module::frontExtent). Consumers place the returned pieces with their own
// rotation / translation, so each keeps its own axis convention (MX17_Geant:
// z along beam, one module on axis; MX17_Full_Geant: (u,v,w) per arm, 4 arms).
//
// Two factory specs:
//   LegacySpec(faceX, faceY) — reproduces the pre-2026-08 stack exactly
//     (uniform transverse face, 40 µm window, contiguous layers, solid mesh,
//     0.554 mm laminate, 50 µm Al back foil, no lateral structure).
//   AsBuiltSpec() — the CAD-derived module (design/GEOMETRY_FROM_CAD.md +
//     design/GEOMETRY_IMPLEMENTATION_NOTES.md): 60 µm window with 0.2 µm Al
//     on its outer face, 5 mm flange gas gap, per-layer transverse faces
//     (440/406/410/470), Al frame + flange rings, field cage with three 17 µm
//     copper rings, woven-mesh effective-density slab, Ø0.6 mm bulk pillars (mask),
//     486/780 µm ESL strips, 0.53 mm readout board (production stack-up,
//     2026-12-14; the CAD's 1.70 mm body until then, see UseCadBoard170),
//     60 µm aluminized-mylar back foil, 8 mm support plate with the 402 mm
//     aperture, optional terraced-dome window bulge. Header completed
//     2026-12-16 (nTof_x17 docs/detector_spec/REWORK_PLAN_2026-12-16.md §3.2).
//     Audited 2026-12-17 against the ground-truth ledger, nTof_x17
//     docs/detector_spec/DECISIONS_LEDGER_2026-12-17.md (the plan tables are
//     not ground truth); the Ni/Au finish on L3 was added then. The plated
//     pad vias (L4 → L7, open, 20 µm wall) were added the same afternoon,
//     after Dylan decided that they are not filled.
//
// Volume names are load-bearing: SteppingAction in both repos scores by name
// ("DriftGas", "AmpGas", "GasWindow_Mylar", "PCB_*", ...). All window-mylar
// pieces (flat sheet, annulus, dome terraces) share the name "GasWindow_Mylar"
// deliberately so the scoring stays correct; same for "GasWindow_Al".

#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4SubtractionSolid.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4PVReplica.hh"
#include "G4Material.hh"
#include "G4ThreeVector.hh"
#include "G4VisAttributes.hh"
#include "G4Color.hh"
#include "G4Exception.hh"
#include "G4SystemOfUnits.hh"
#include "G4NistManager.hh"
#include <utility>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace MX17 {

// ─────────────────────────────────────────────────────────────────────────────
struct ModuleSpec {
    // Uniform transverse face (legacy). When > 0, every layer uses this
    // rectangle and all lateral structure (rings, cage, plate aperture,
    // offsets, bulge) is disabled regardless of the fields below.
    double uniformFaceX_mm = 0.0;
    double uniformFaceY_mm = 0.0;

    // ── Window (upstream face) ──
    double winMylar_um   = 40.0;   // mylar sheet
    double winAl_um      = 0.1;    // aluminization
    bool   winAlOutside  = false;  // true: the Al is on the upstream face (away from the
                                   // chamber); false: on the drift side (legacy order)
    double winFace_mm    = 400.0;  // sheet transverse extent (as-built 440)
    double flangeGap_mm  = 0.0;    // window-flange thickness = window→cathode gas gap (as-built 5)
    double flangeAp_mm   = 0.0;    // flange aperture = window free span (as-built 400.2)
    double flangeOuter_mm= 0.0;    // flange ring outer (as-built 440); 0 → no flange/gap
    double bulgeSag_mm   = 0.0;    // overpressure dome sag over the aperture; 0 → flat
    int    bulgeSteps    = 6;      // terraces in the dome

    // ── Drift cathode ──
    double cathKapton_um = 50.0;
    double cathCu_um     = 9.0;    // copper on ONE side, 9 µm (Dylan 2026-12-16, Stephan
                                   // confirmed); built on the drift-facing side
    double cathFace_mm   = 400.0;  // as-built 406

    // ── Drift gap ──
    double drift_mm      = 30.0;   // kapton back face → mesh front (frame height)
    double driftFace_mm  = 400.0;  // drift gas transverse (as-built: frame aperture − 2×field cage)
    bool   cuInsideDrift = false;  // true: Cu cladding protrudes into the 30 mm (gas = drift − cathCu)
    double frameOuter_mm = 0.0;    // Al gas frame ring outer (as-built 440); 0 → none
    double frameAp_mm    = 0.0;    // frame aperture (as-built 410)
    double cageThick_mm  = 0.0;    // field-cage PCB thickness lining the aperture; 0 → none
    // Copper rings on the gas side of the field-cage boards. ringN bands of
    // cageRingCu_um copper, cageRingW_mm tall on a cageRingPitch_mm pitch; the
    // lowest band starts cageRing1_mm above the mesh plane (= the frame bottom).
    // 0 → plain FR4 boards (the model until 2026-12-16).
    double cageRingCu_um   = 0.0;
    double cageRingW_mm    = 5.0;
    double cageRingPitch_mm= 10.0;
    double cageRing1_mm    = 5.0;
    int    cageRingN       = 3;

    // ── Micromesh ──
    double meshWire_um   = 0.0;    // woven model: wire diameter before calendering; 0 → legacy solid slab
    double meshOpen_um   = 0.0;    // woven model: opening
    double meshThick_um  = 0.0;    // woven model: total thickness after calendering; 0 → 2×wire (uncalendered)
    double meshSolid_um  = 30.0;   // legacy solid-steel slab thickness
    double meshFace_mm   = 400.0;  // as-built 410

    // ── Amplification gap + resistive layer ──
    double amp_um        = 150.0;
    double paste_um      = 100.0;  // LegacySpec relies on this default — the
                                   // as-built value is 10 µm, set in AsBuiltSpec
    double ampFace_mm    = 400.0;  // as-built 410
    double pasteFace_mm  = 0.0;    // 0 → ampFace; as-built 412 (resist-coat gerber)
    // ESL resistive strips: 486 µm wide / 294 µm gaps on the 780 µm pad pitch,
    // with the gaps over the pad centres (microscope photos of the June 2026
    // boards; locked 2026-12-16, nTof_x17 docs/detector_spec/microscope_2026-12-15/
    // FINDINGS.md). Until 2026-12-16: 550 / 250 µm on 800 µm (from memory).
    // Screen-printed, running along y. 0 → uniform sheet.
    // pasteCoverage density-scales the slab in the homogenized build; with
    // patternedResist the strips are built as real geometry instead and this
    // is unused.
    double pasteCoverage    = 0.0;
    double pasteStripW_mm   = 0.486;
    double pasteStripPitch_mm = 0.780;
    // Build the ESL as discrete strips in a gas-filled envelope rather than a
    // density-scaled slab: the resist is the first solid the avalanche region
    // sees, and the 294 µm inter-strip grooves are really gas. (The "100 µm"
    // that motivated this was the legacy paste guess; the as-built print is
    // about 10 µm, Stephan via Dylan, 2026-12-16.)
    bool   patternedResist  = false;
    // WRONG GRID, known since 2026-12-20 (Dylan): 3498A_bulk.gbr is not the mask
    // of chambers A-E. Tracks show a triangular grid, 4.49-4.50 mm spacing,
    // effective diameter 1.0-1.5 mm (4-10 % of the area). Values below are left
    // as they were until a replacement is decided (nTof_x17 ledger, section 0c).
    // Bulk pillars supporting the mesh, standing in the amplification gap:
    // a regular 85×85 grid at 4.68 mm pitch spanning ±196.56 mm
    // (3498A_bulk.gbr, exact). The mask diameter is 0.6 mm, and AsBuiltSpec
    // uses it (Dylan, 2026-12-16). Placed as daughters of the AmpGas volume so
    // the scored gas is properly displaced (1.3 % of the gap volume at 0.6 mm).
    double pillarD_mm    = 0.0;    // 0 → no pillars
    double pillarPitch_mm= 4.68;
    int    pillarN       = 85;

    // ── Readout laminate ──
    bool   includeReadout = true;  // false: stop after ResistivePaste (vacuum mode)
    double pcbKapton_um  = 50.0;
    double pcbCu_um      = 26.0;
    double pcbFR4_um     = 100.0;  // per layer; ignored when pcbTotal_mm > 0
    int    pcbNLayers    = 4;
    double pcbTotal_mm   = 0.0;    // >0: FR4 per-layer solved so mesh front → laminate back = pcbTotal
    // Cu coverage per readout layer (physical L3..L7; L8 is outline-only),
    // measured over the 470 mm board face from the production gerbers
    // (scripts/gerber/analyze_cu_coverage.py). When non-empty it replaces the
    // pcbNLayers full-density sheets with one density-scaled 26 µm sheet per
    // entry: L3 guard ring, L4 pads, L5 Y strips, L6 X strips, L7 fan-out.
    std::vector<double> pcbCuCoverage;

    // ── Production stack-up of the readout board (optional) ──
    // Per-layer thicknesses from the production sheet of the CERN MPT workshop
    // (B. Mehl, 2026-12-14; nTof_x17 docs/detector_spec/stackup_3498A). When
    // pcbCuThick_um is non-empty it must have one entry per copper layer, and:
    //   * copper layer i is pcbCuThick_um[i] thick instead of pcbCu_um;
    //   * pcbDielThick_um[i] of FR4 follows it instead of the solved residual
    //     (0 → no slab). pcbTotal_mm and pcbFR4_um are then ignored;
    //   * pcbBackKapton_um of polyimide closes the laminate (0 → none). It is
    //     named "PCB_Kapton" like the top polyimide, so it is scored with it.
    std::vector<double> pcbCuThick_um;
    std::vector<double> pcbDielThick_um;
    double pcbBackKapton_um = 0.0;

    // ── Real readout pattern (optional) ──
    // The three signal layers are a PERFECT 512 × 512 grid on a 0.78 mm pitch
    // spanning ±199.29 mm — verified flash-by-flash against the production
    // gerbers (262144 flashes each, one single pitch value, no exceptions):
    //   L4  DFS3498A_L2-pads    0.68 × 0.68 mm square pad per cell
    //   L5  DFS3498A_L3-TrackY  Ø0.50 mm dot + 0.10 mm bus running along y
    //   L6  DFS3498A_L4-TrackX  Ø0.50 mm dot + 0.10 mm bus running along x
    // patternedReadout=true replaces the three density-scaled sheets with that
    // real structure. Because the grid is exactly regular it is built as two
    // nested G4PVReplica levels inside a 399.36 mm active window, so each layer
    // costs 4 extra logical volumes rather than 262144 placements: memory stays
    // flat and navigation stays O(1) index arithmetic. Copper outside the
    // active window (guard ring, fan-out) stays homogenized — see
    // pcbCuCoverageOuter.
    //
    // ON by default in AsBuiltSpec (Dylan, 2026-08-06): it costs ~3 % CPU and
    // no memory, so accuracy wins. Turn it off with --homogenized-readout when
    // you want the cheaper build — for anything scored in the gas the
    // homogenized zones give the same answer, since the signal copper sits
    // DOWNSTREAM of both gas gaps. See design/NEEDED_INPUTS.md and the README.
    bool   patternedReadout = false;
    double padPitch_mm   = 0.78;   // gerber-exact
    int    padN          = 512;    // gerber-exact (512 × 512)
    double padSize_mm    = 0.68;   // L4 square pad (gerber aperture R 0.68)
    double dotDia_mm     = 0.50;   // L5/L6 round dot (gerber aperture C 0.50)
    double traceW_mm     = 0.098;  // L5/L6 bus, measured off the folded cell
    // The stub bridging dot→bus exists in only ~2/3 of the cells, so it is not
    // periodic. It is entered in EVERY cell at the width that reproduces the
    // measured layer coverage exactly: dot 0.19635 + bus 0.07644 + stub
    // 0.00603 = 0.27882 mm² per 0.78² cell = 0.4583, the rasterized value.
    double stubW_mm      = 0.0663;
    // Cu coverage of L3..L7 split by zone: inside the 399.36 mm active window
    // and outside it. When BOTH are supplied each layer is built as two zones
    // rather than one board-wide average, which is a strict accuracy gain at
    // no CPU cost — see BuildReadoutZone. Measured / derived by
    // scripts/gerber/analyze_cu_coverage.py.
    std::vector<double> pcbCuCoverageActive;
    std::vector<double> pcbCuCoverageOuter;

    // ── Plated pad vias (optional; needs the zoned stack-up build) ──
    // One plated through-hole per pad, from L4 to L7 (copper layer indices
    // viaFromLayer..viaToLayer, 1-based as in pcbCuThick_um), at the centre of
    // every cell of the 512 × 512 grid. The vias are NOT filled (Dylan,
    // 2026-12-17): each is a copper barrel of wall viaPlate_um inside the
    // Ø viaDrill_mm hole, and the bore (Ø drill − 2·plate) is empty (air).
    //   * In the dielectric slabs between viaFromLayer and viaToLayer the
    //     barrel copper and the empty bore are folded into the slab as a
    //     density-scaled FR4 + Cu mixture, zoned like the copper layers
    //     (active window: one via per 0.78² cell; outside: viaOuter).
    //   * In the copper layers the Gerber flashes cover the hole, so the bore
    //     is removed from them: an air cylinder inside each patterned pad and
    //     dot, and a lower coverage in the homogenized zones.
    // viaDrill_mm = 0 → no vias (legacy and CAD-board builds).
    double viaDrill_mm   = 0.0;
    double viaPlate_um   = 0.0;
    int    viaFromLayer  = 2;      // L4 pads
    int    viaToLayer    = 5;      // L7 via lands
    // Vias of the same file outside the active window: {drill mm, count}.
    // They enter only the outer zone of the dielectric slabs (their bores in
    // the outer copper zones, < 0.05 µm of copper, are neglected).
    std::vector<std::pair<double, int>> viaOuter;

    double pcbFace_mm    = 400.0;  // as-built 470
    double pcbOffset_mm  = 0.0;    // +x,+y offset of the 470 mm plates from the active-area axis (as-built 15)

    // ── Front-end (multi M1) cards ──
    // Four cards lying FLAT on the drift-gas side of the readout-board edge,
    // straddling it longways, two per connector edge (+x and +y in the
    // active-area frame). The M1 gerbers are drawn in the BOARD frame at the
    // as-mounted position: card outline 41 × 160 mm at radial 219.4..260.4,
    // tangential centre +100 (edge-mill layer DFS3498AM1_ebm); the pogo-pad
    // field on the card bottom lands exactly on the board's connector copper
    // clusters (tangential ±83..117 on both edges). No standoff: the card
    // laminate sits directly on the board (the thin pogo-pin connector and
    // the Mec8 output connectors on top are not modelled —
    // design/NEEDED_INPUTS.md). The inner edge is clipped from 219.4 to
    // 220.0 mm where the plain-ring gas-frame model has its outer wall.
    double feThick_mm    = 0.0;    // card laminate thickness; 0 → none
    double feInner_mm    = 220.0;  // inner edge (gerber 219.4, clipped to frame)
    double feOuter_mm    = 260.4;  // outer edge (10.4 mm beyond the board edge)
    double feLen_mm      = 160.0;  // tangential length
    double feTang_mm     = 100.0;  // tangential centres at ±feTang on each edge
    double feCu_um       = 26.0;   // per Cu layer (same guess as the readout)
    // Cu coverage per M1 layer (top,L2..L5,bot) over the card outline, from
    // scripts/gerber/analyze_cu_coverage.py; empty → solid FR4 card.
    std::vector<double> feCuCoverage;

    // ── Backing ──
    double rohacell_mm   = 5.0;
    double backMylar_um  = 0.0;    // aluminized-mylar foil behind the rohacell
    double backAl_um     = 50.0;   // its aluminization, on the downstream face (away
                                   // from the chamber) — legacy uses 50 µm bare Al here
    double plate_mm      = 0.0;    // Al support plate; 0 → none (as-built 8)
    double plateAp_mm    = 0.0;    // its square aperture, centred on the active-area axis (as-built 402)

    bool Uniform() const { return uniformFaceX_mm > 0.0; }
};

// Legacy stack: numerically identical to the pre-refactor DetectorConstruction
// in both repos (only the transverse face differs per consumer).
inline ModuleSpec LegacySpec(double faceX_mm, double faceY_mm) {
    ModuleSpec s;
    s.uniformFaceX_mm = faceX_mm;
    s.uniformFaceY_mm = faceY_mm;
    return s;
}

// As-built module from the mechanical CAD + hardware knowledge.
// bulgeSag_mm default from a Hencky estimate at ~3 mbar overpressure for the
// 400.2 mm free span and 60 µm foil (design/GEOMETRY_IMPLEMENTATION_NOTES.md §4).
inline ModuleSpec AsBuiltSpec(double bulgeSag_mm = 8.0) {
    ModuleSpec s;
    s.winMylar_um    = 60.0;    // CAD (was 40); 60 µm confirmed by Stephan Aune, 2026-12-15
    // Window aluminium: 200 nm on one side, facing away from the chamber
    // (Stephan Aune, 2026-12-15; nTof_x17 docs/detector_spec/spec.py "window",
    // CONSTRUCTION_DOSSIER.md). Until 2026-12-16: 0.1 µm on the drift side (assumed).
    s.winAl_um       = 0.2;
    s.winAlOutside   = true;
    s.winFace_mm     = 440.0;
    s.flangeGap_mm   = 5.0;
    s.flangeAp_mm    = 400.2;
    s.flangeOuter_mm = 440.0;
    s.bulgeSag_mm    = bulgeSag_mm;
    s.cathFace_mm    = 406.0;
    s.cuInsideDrift  = true;    // frame is the 30 mm spacer, kapton→mesh = 30.000
    s.frameOuter_mm  = 440.0;
    s.frameAp_mm     = 410.0;
    s.cageThick_mm   = 1.62;    // 4× drift field PCB lining the aperture
    // Field-cage rings (nTof_x17 docs/detector_spec/FIELD_CAGE.md §2, from the
    // module STEP of 2026-06-05): 1.6 mm FR4 with 17 µm copper on the gas side,
    // three 5 mm bands on a 10 mm pitch at 5–10, 15–20 and 25–30 mm above the
    // mesh plane, joined at the corners into rings. The copper is the same on
    // all five chambers: they differ only in the resistor chain (three ~1 GΩ
    // resistors on A, C, D, two on E, none on B, where the rings float), which
    // is electrical and not material. Until 2026-12-16: plain FR4 boards.
    s.cageRingCu_um  = 17.0;
    s.cageRingW_mm   = 5.0;
    s.cageRingPitch_mm = 10.0;
    s.cageRing1_mm   = 5.0;
    s.cageRingN      = 3;
    s.driftFace_mm   = 410.0 - 2*1.62;
    s.meshWire_um    = 19.0;    // Asada MS-400/19 (Dylan, 2026-12-14): 400 mesh,
    s.meshOpen_um    = 44.5;    // 19 µm wire, 63.5 µm pitch (opening 45 µm in the
    s.meshThick_um   = 23.0;    // catalogue), "middle" calender 23 ± 1 µm (42 µm
                                // before). Steel per area π·19²/(2·63.5) = 8.9 µm,
                                // 0.0071 g/cm². Was the microscope sample of
                                // 2026-11-18 (18/50 µm, 11 µm thick, 0.0018 g/cm²).
    s.meshFace_mm    = 410.0;
    s.ampFace_mm     = 410.0;
    s.pasteFace_mm   = 412.0;   // resistive coat boundary (3498A_top-resist)
    s.paste_um       = 10.0;    // screen-printed ESL film, "roughly 10 um"
                                // (Stephan via Dylan, 2026-12-16; never measured
                                // after curing). Was a 100 µm guess.
                                // It no longer moves the board: since
                                // 2026-12-14 the laminate is the production
                                // stack-up, not a residual of the CAD 1.70 mm.
    s.pasteCoverage  = 486.0 / 780.0;   // ESL strips 486/294 µm (microscope, 2026-12-16; was 550/800)
    s.patternedResist  = true;  // real ESL strips, not a density-scaled slab
    s.patternedReadout = true;  // real 512×512 pad/X/Y copper
    // Bulk pillars on the 3498A_bulk.gbr grid: Ø0.6 mm, the mask, taken at face
    // value (Dylan, 2026-12-16: pillars can come out larger than the mask with
    // the exposure, but we use the Gerber). The microscope photos of the June
    // 2026 bulk show 0.69 mm across the cap and a 0.75–1.0 mm footprint
    // (nTof_x17 docs/detector_spec/microscope_2026-12-15/FINDINGS.md §4); that
    // is a stated limit, not the model. 1.3 % of the gap. (7d345c6 to the
    // commit after 3342f1c built 0.88 mm by mistake.)
    s.pillarD_mm     = 0.6;
    s.feThick_mm     = 1.6;     // multi M1 cards: bare-laminate guess
    s.feCuCoverage   = {0.1405, 0.1034, 0.1078, 0.1109, 0.1051, 0.0362};
    // Readout board: the production stack-up of the CERN MPT workshop, sent by
    // B. Mehl on 2026-12-14 (nTof_x17 docs/detector_spec/stackup_3498A). From
    // the resistive strips down:
    //   25 µm polyimide (UBE Upisel) | 28 µm EM-528 prepreg | L4 pads 30 µm |
    //   100 µm EM-370 | L5 Y strips 17 µm | 100 µm EM-370 | L6 X strips 17 µm |
    //   100 µm EM-370 | L7 via lands 30 µm | 28 µm EM-528 | 25 µm polyimide.
    // The board is 530 µm with the L3 top copper (30 µm) and 500 µm inside the
    // active area, where L3 has no copper. Until 2026-12-14 the board was the
    // CAD's 1.70 mm body: 50 µm kapton, five 26 µm copper layers and the rest
    // split into five equal FR4 layers (UseCadBoard170 below restores it).
    //
    // L3 lies ON the polyimide, at the level of the resistive strips, and only
    // outside the active window. It is kept as the first slab under the
    // polyimide, and that slab is made 28 µm thick: inside the active window
    // it is then exactly the EM-528 prepreg (a layer with no copper is filled
    // with FR4), so the stack under the resistive strips is right. Outside,
    // the slab carries the L3 copper, with its coverage scaled by 30/28 to
    // keep the copper mass. The cost is that the L3 copper sits 25 µm too deep
    // and the prepreg is missing outside the active window.
    //
    // The L3 copper carries the finish, about 5 µm of Ni and 0.1 µm of Au
    // (B. Mehl, production stack-up; Dylan 2026-12-16: "use Bertrand's
    // numbers" for the HV-contact bus). It is added to the same slab as copper
    // of equal mass: 5 µm Ni = 4.971 µm Cu, 0.1 µm Au = 0.216 µm Cu (X0 per
    // g/cm² of Ni is within 1.4 % of Cu's). L3 is outside the active window,
    // so nothing inside it changes. Until 2026-12-17 the finish was not placed.
    const double l3CuEq_um = 30.0 + 5.0 * 8.908 / 8.96 + 0.1 * 19.32 / 8.96;  // 35.187
    s.pcbKapton_um     = 25.0;
    s.pcbCuThick_um    = {28.0, 30.0, 17.0, 17.0, 30.0};
    s.pcbDielThick_um  = { 0.0, 100.0, 100.0, 100.0, 28.0};
    s.pcbBackKapton_um = 25.0;
    // Re-measured 2026-08-06 at 0.02 mm/px after fixing an endpoint-inclusive
    // rasterizer bias that inflated every feature by one pixel per dimension
    // (the signal layers read ~13 % high before; the L3 guard ring, being one
    // large solid shape, was unaffected). Cross-check: the pad layer now
    // rasterizes to 0.7600 over the active area against the exact
    // 0.68²/0.78² = 0.76003 — see analyze_cu_coverage.py --selftest.
    // The first entry (L3) carries the factor l3CuEq_um/28 explained above
    // (30 µm of copper plus the Ni/Au finish in a 28 µm slab); the measured
    // coverages are 0.0941 (board) and 0.3385 (outside).
    s.pcbCuCoverage       = {0.0941 * l3CuEq_um/28.0, 0.5645, 0.3635, 0.3630, 0.3978};
    s.pcbCuCoverageActive = {0.0000, 0.7600, 0.4577, 0.4568, 0.5285};
    s.pcbCuCoverageOuter  = {0.3385 * l3CuEq_um/28.0, 0.0568, 0.1189, 0.1194, 0.0584};
    // Pad vias L4 → L7, plated, NOT filled (Dylan, 2026-12-17: "We have
    // already established that pad vias are NOT filled"). Gerber
    // DFS3498A_pla2-5.gbr ("Plated,4,7,PTH", 2025-05-23): 262144 flashes of
    // Ø0.25 mm, one at the centre of every 0.78 mm cell of the 512 × 512 grid,
    // plus 1712 of Ø0.25 mm and 64 of Ø0.50 mm outside the active window.
    // Barrel wall 20 µm, ASSUMED (ledger §1). It agrees with the 9 → 30 µm of
    // the L4 and L7 foils, which are plated in the same step as the barrels.
    // Per active cell: barrel 2.375 % of the area, empty bore 5.693 %. Over
    // the 300 µm of EM-370 the barrels are 7.1 µm of copper, and the bores
    // remove 5.4 µm of copper from L4–L7. Until 2026-12-17 not placed.
    s.viaDrill_mm    = 0.25;
    s.viaPlate_um    = 20.0;
    s.viaFromLayer   = 2;
    s.viaToLayer     = 5;
    s.viaOuter       = {{0.25, 1712}, {0.50, 64}};
    s.pcbFace_mm     = 470.0;
    s.pcbOffset_mm   = 15.0;    // plates offset (+15,+15) from the active-area axis (STEP + gerbers)
    // Back foil: the window foil, 60 µm Mylar with 200 nm Al on one side,
    // the Al facing away from the chamber (Stephan Aune, 2026-12-15; nTof_x17
    // docs/detector_spec/spec.py "backfoil"). Until 2026-12-16: 25 µm + 0.1 µm (assumed).
    s.backMylar_um   = 60.0;
    s.backAl_um      = 0.2;
    s.plate_mm       = 8.0;
    s.plateAp_mm     = 402.0;   // through-aperture, concentric with the active area
    return s;
}

// The readout board as it was modelled until 2026-12-14: the single 1.70 mm
// body of the mechanical CAD, with 50 µm of kapton, five 26 µm copper layers
// and the remainder split into five equal FR4 layers. Kept so that a result
// obtained with the old board can be reproduced and compared (mm_sim
// --cad-board). Apply it to the spec returned by AsBuiltSpec().
inline void UseCadBoard170(ModuleSpec& s) {
    s.pcbCuThick_um.clear();
    s.pcbDielThick_um.clear();
    s.pcbBackKapton_um = 0.0;
    s.pcbKapton_um     = 50.0;
    s.pcbTotal_mm      = 1.70;
    if (!s.pcbCuCoverage.empty())      s.pcbCuCoverage[0]      = 0.0941;
    if (!s.pcbCuCoverageOuter.empty()) s.pcbCuCoverageOuter[0] = 0.3385;
    s.viaDrill_mm = 0.0;   // the old board model had no vias
    s.viaOuter.clear();
}

// ─────────────────────────────────────────────────────────────────────────────
struct Materials {
    G4Material* mylar    = nullptr;
    G4Material* al       = nullptr;
    G4Material* kapton   = nullptr;
    G4Material* cu       = nullptr;
    G4Material* steel    = nullptr;
    G4Material* fr4      = nullptr;
    G4Material* resPaste = nullptr;
    G4Material* rohacell = nullptr;
    G4Material* gas      = nullptr;   // chamber gas (drift/amp/gap/bulge)
};

struct Piece {
    G4LogicalVolume* lv;
    G4ThreeVector    pos;      // centre in the module local frame
    double           thick;    // z the piece advances the stack by (0 for rings)
    bool             advance;  // true: slab in the z-chain; false: side structure
};

// Recommended placement: accumulate a running z front over the advancing
// pieces (centre = run + thick/2), which reproduces the historical per-slab
// `zF += t` arithmetic bit-for-bit; non-advancing pieces (rings, field cage,
// dome terraces) are placed at zFront + pos.z().
//   G4double run = zFront;
//   for (auto& p : mod.pieces) {
//       G4double z = p.advance ? run + p.thick/2 : zFront + p.pos.z();
//       ... place at (p.pos.x(), p.pos.y(), z) ...
//       if (p.advance) run += p.thick;
//   }

struct Module {
    std::vector<Piece> pieces;
    double frontExtent = 0.0;  // upstream reach beyond z=0 (window bulge sag)
    double mmDepth     = 0.0;  // z=0 → back of ResistivePaste (legacy "mmTotalZ")
    double readoutDepth= 0.0;  // laminate + backing depth (legacy "pcbTotalZ")
    double totalDepth  = 0.0;  // z=0 → back of last placed layer
    double halfX       = 0.0;  // max transverse half-extent incl. placement offsets
    double halfY       = 0.0;
    G4LogicalVolume* driftGasLV = nullptr;
    G4LogicalVolume* ampGasLV   = nullptr;
};

// ─────────────────────────────────────────────────────────────────────────────
// The ESL resistive layer as discrete strips inside a gas-filled envelope.
//
// `mother` is the 412 mm coat-boundary envelope, which is filled with the
// CHAMBER GAS: the 294 µm grooves between strips are really gas, not
// reduced-density paste as the homogenized slab implies.
//
// Naming is load-bearing twice over:
//   * the strips keep the exact name "ResistivePaste", so SteppingAction's
//     edepResistPaste counter is unchanged in meaning;
//   * the replica CELL is named "AmpGas" so the groove gas is scored as
//     amplification gas (Dylan 2026-08-07). The grooves are only ~10 µm deep
//     at the bottom of a 150 µm gap, so the amplification field runs through
//     them essentially undisturbed. Note the cell, not the envelope, must
//     carry the name: the cells tile the envelope exactly, so every step
//     happens inside a cell and it is the cell name the navigator reports.
//
// Strips run along y on the 0.78 mm pad pitch, so one G4PVReplica level suffices.
//
// Registration: the replica centres its cells on x = 0, and an ODD number of
// cells puts a strip centre on x = 0. The 512 pads (even) have their centres
// at ±0.39 mm, ±1.17 mm, ..., so with the strips on the pad pitch every gap
// lies over a pad centre, as on the June boards. n is the largest odd number
// of whole pitches inside the print: 527 × 0.78 = 411.06 mm of the 412 mm
// (the legacy 0.80 mm pitch gives 515 × 0.80 = 412.00 mm, as before).
//
// A G4PVReplica must fill its mother completely. The envelope is therefore
// exactly n pitches wide in x (ResistStripSpan), and the strips run the full
// 412 mm print in y. The 0.47 mm left at each x side of the print is built
// by BuildModule as two plain gas boxes named "AmpGas", outside the 399.36 mm
// active area. Until 2026-12-17 the envelope was the full 412 mm square while
// the replica covered 411.06 mm: an electron crossing the uncovered sliver
// was stuck there for ~6 million nanometre steps (memory up to ~6 GB per job,
// found in the n_TOF library test cluster 4883147). With the 0.80 mm pitch
// the replica filled the envelope exactly, so builds before 3cb5bb8 were fine.
inline int ResistStripCount(const ModuleSpec& s) {
    const double pitch = s.pasteStripPitch_mm * mm;
    const double face  = (s.pasteFace_mm > 0 ? s.pasteFace_mm : s.ampFace_mm) * mm;
    int          n     = int(std::floor(face / pitch + 1e-9));   // 412 / 0.78 → 528
    if (n % 2 == 0) --n;                                          // → 527, strip centre on x = 0
    return n;
}
inline double ResistStripSpan(const ModuleSpec& s) {
    return ResistStripCount(s) * s.pasteStripPitch_mm * mm;
}

// `mother` must be ResistStripSpan(s) wide in x and the print (pasteFace) long in y.
inline void BuildResistStrips(const ModuleSpec& s, const Materials& m,
                              G4LogicalVolume* mother, double t,
                              G4VisAttributes* vis) {
    const double pitch = s.pasteStripPitch_mm * mm;
    const int    n     = ResistStripCount(s);
    const double lenH  = (s.pasteFace_mm > 0 ? s.pasteFace_mm : s.ampFace_mm) * mm / 2;

    auto* cellLV = new G4LogicalVolume(
        new G4Box("AmpGas", pitch/2, lenH, t/2), m.gas, "AmpGas");
    cellLV->SetVisAttributes(new G4VisAttributes(false));
    new G4PVReplica("AmpGas", cellLV, mother, kXAxis, n, pitch);

    auto* stripLV = new G4LogicalVolume(
        new G4Box("ResistivePaste", s.pasteStripW_mm*mm/2, lenH, t/2),
        m.resPaste, "ResistivePaste");
    stripLV->SetVisAttributes(vis);
    new G4PVPlacement(nullptr, G4ThreeVector(), stripLV, "ResistivePaste",
                      cellLV, false, 0, false);
}

// ─────────────────────────────────────────────────────────────────────────────
// Which readout copper layers carry the real 512 × 512 pattern. Layer index
// i (1..5) ↔ physical gerber layer L(i+2); L3 (guard ring) and L7 (fan-out)
// are irregular and stay homogenized, so they return -1.
inline int PatternKind(int layerIndex) {
    switch (layerIndex) {
        case 2:  return 0;   // L4  square pads
        case 3:  return 1;   // L5  dot + bus running along y
        case 4:  return 2;   // L6  dot + bus running along x
        default: return -1;
    }
}

// Build the 399.36 mm active-area zone of one 26 µm readout copper layer.
//
// Why a separate zone at all: the copper is very unevenly distributed. Modelling
// a layer with ONE board-wide coverage smears it radially — the L4 pad layer,
// 0.7600 covered inside the active area and 0.0568 outside, averages to 0.5645
// over the board, which puts 26 % too little copper where the beam actually
// passes and ~10× too much out at the edges. Splitting each layer into an
// active window plus a homogenized remainder costs two volumes and no CPU.
//
//   kind <  0 : fill the window with `activeMat` (density-scaled sheet)
//   kind >= 0 : build the real 512 × 512 pattern, per PatternKind()
//
// The pattern is expressed as two nested G4PVReplica levels, so it costs 3
// logical volumes + a handful of placements per layer instead of 262144
// G4PVPlacements: memory stays flat and the navigator finds a cell by index
// arithmetic rather than by searching a daughter list.
//
// (cx, cy) is where the ACTIVE-AREA axis sits inside the layer volume — the
// 470 mm board is mounted with a (+15, +15) offset, so the zone must be
// pushed back by that much to stay concentric with the active area.
inline void BuildReadoutZone(const ModuleSpec& s, const Materials& m,
                             G4LogicalVolume* mother, const std::string& tag,
                             int kind, G4Material* activeMat, double tCu,
                             double cx, double cy,
                             G4VisAttributes* visCu,
                             G4VisAttributes* visFR4,
                             double rViaHole = 0.0,
                             G4Material* viaHoleMat = nullptr) {
    const double pitch = s.padPitch_mm * mm;
    const double win   = s.padN * pitch;          // 512 × 0.78 = 399.36 mm
    auto* invis = new G4VisAttributes(false);

    // The active window: either a density-scaled sheet, or the prepreg the
    // real copper features sit in.
    auto* winLV = new G4LogicalVolume(
        new G4Box(tag + "_Win", win/2, win/2, tCu/2),
        kind >= 0 ? m.fr4 : activeMat, tag + "_Win");
    winLV->SetVisAttributes(kind >= 0 ? visFR4 : visCu);
    new G4PVPlacement(nullptr, G4ThreeVector(cx, cy, 0), winLV,
                      tag + "_Win", mother, false, 0, false);
    if (kind < 0) return;

    auto* colLV = new G4LogicalVolume(
        new G4Box(tag + "_Col", pitch/2, win/2, tCu/2), m.fr4, tag + "_Col");
    colLV->SetVisAttributes(invis);
    new G4PVReplica(tag + "_Col", colLV, winLV, kXAxis, s.padN, pitch);

    auto* cellLV = new G4LogicalVolume(
        new G4Box(tag + "_Cell", pitch/2, pitch/2, tCu/2), m.fr4,
        tag + "_Cell");
    cellLV->SetVisAttributes(invis);
    new G4PVReplica(tag + "_Cell", cellLV, colLV, kYAxis, s.padN, pitch);

    // The empty bore of the pad via, at the cell centre, through the pad or
    // the dot (the Gerber flash covers it). See ModuleSpec::viaDrill_mm.
    auto addViaHole = [&](G4LogicalVolume* copperLV) {
        if (rViaHole <= 0.0 || !viaHoleMat) return;
        auto* hLV = new G4LogicalVolume(
            new G4Tubs(tag + "_ViaHole", 0, rViaHole, tCu/2, 0, 360*deg),
            viaHoleMat, tag + "_ViaHole");
        hLV->SetVisAttributes(invis);
        new G4PVPlacement(nullptr, G4ThreeVector(), hLV, tag + "_ViaHole",
                          copperLV, false, 0, false);
    };

    if (kind == 0) {                     // L4: one square pad per cell
        const double h = s.padSize_mm * mm / 2;
        auto* padLV = new G4LogicalVolume(
            new G4Box(tag + "_Pad", h, h, tCu/2), m.cu, tag + "_Pad");
        padLV->SetVisAttributes(visCu);
        new G4PVPlacement(nullptr, G4ThreeVector(), padLV, tag + "_Pad",
                          cellLV, false, 0, false);
        addViaHole(padLV);
        return;
    }

    // L5/L6: the Ø0.5 dot sits on the cell centre (the gerber flash position)
    // and the bus runs exactly midway between dot columns — i.e. straight down
    // the cell boundary. It is therefore placed as two half-width boxes
    // hugging the opposite cell edges, which neighbouring cells rejoin into a
    // continuous line.
    const bool   alongY = (kind == 1);
    const double rDot   = s.dotDia_mm * mm / 2;
    const double wBus   = s.traceW_mm * mm;
    const double half   = pitch / 2;

    auto* dotLV = new G4LogicalVolume(
        new G4Tubs(tag + "_Dot", 0, rDot, tCu/2, 0, 360*deg), m.cu,
        tag + "_Dot");
    dotLV->SetVisAttributes(visCu);
    new G4PVPlacement(nullptr, G4ThreeVector(), dotLV, tag + "_Dot",
                      cellLV, false, 0, false);
    addViaHole(dotLV);

    const double hb = wBus / 4;          // half-thickness of one half-bus
    const double cb = half - hb;         // ... centred this far out
    auto* busLV = new G4LogicalVolume(
        alongY ? new G4Box(tag + "_Bus", hb, half, tCu/2)
               : new G4Box(tag + "_Bus", half, hb, tCu/2),
        m.cu, tag + "_Bus");
    busLV->SetVisAttributes(visCu);
    for (int k = -1; k <= 1; k += 2) {
        const G4ThreeVector p = alongY ? G4ThreeVector(k*cb, 0, 0)
                                       : G4ThreeVector(0, k*cb, 0);
        new G4PVPlacement(nullptr, p, busLV, tag + "_Bus", cellLV, false,
                          (k + 1) / 2, false);
    }

    const double e0 = rDot, e1 = half - wBus/2;   // dot edge → bus inner edge
    if (e1 > e0 && s.stubW_mm > 0.0) {
        const double hl = (e1 - e0) / 2, cs = (e0 + e1) / 2;
        const double hw = s.stubW_mm * mm / 2;
        auto* stubLV = new G4LogicalVolume(
            alongY ? new G4Box(tag + "_Stub", hl, hw, tCu/2)
                   : new G4Box(tag + "_Stub", hw, hl, tCu/2),
            m.cu, tag + "_Stub");
        stubLV->SetVisAttributes(visCu);
        const G4ThreeVector p = alongY ? G4ThreeVector(cs, 0, 0)
                                       : G4ThreeVector(0, cs, 0);
        new G4PVPlacement(nullptr, p, stubLV, tag + "_Stub", cellLV, false,
                          0, false);
    }
}

// ─────────────────────────────────────────────────────────────────────────────
inline Module BuildModule(const ModuleSpec& s, const Materials& m) {
    Module out;

    // Vis attributes (same palette both consumers used)
    auto visMylar    = new G4VisAttributes(G4Color(0.7, 0.9, 0.7, 0.5));
    auto visAl       = new G4VisAttributes(G4Color(0.7, 0.7, 0.7, 0.8));
    auto visKapton   = new G4VisAttributes(G4Color(0.9, 0.7, 0.0, 0.7));
    auto visCu       = new G4VisAttributes(G4Color(0.8, 0.4, 0.1, 0.8));
    auto visDrift    = new G4VisAttributes(G4Color(0.2, 0.5, 1.0, 0.3));
    auto visMesh     = new G4VisAttributes(G4Color(0.5, 0.5, 0.5, 0.9));
    auto visAmp      = new G4VisAttributes(G4Color(1.0, 0.3, 0.3, 0.3));
    auto visResPaste = new G4VisAttributes(G4Color(0.2, 0.2, 0.2, 0.8));
    auto visFR4      = new G4VisAttributes(G4Color(0.2, 0.6, 0.2, 0.8));
    auto visRohacell = new G4VisAttributes(G4Color(0.9, 0.9, 0.6, 0.5));
    auto visGasV     = new G4VisAttributes(G4Color(0.55, 0.85, 0.95, 0.15));
    auto visFrame    = new G4VisAttributes(G4Color(0.75, 0.75, 0.78, 0.85));

    double zF = 0.0;   // running upstream face of the next layer

    auto grow = [&](double hx, double hy, double ox, double oy) {
        out.halfX = std::max(out.halfX, hx + std::abs(ox));
        out.halfY = std::max(out.halfY, hy + std::abs(oy));
    };
    auto addBox = [&](const std::string& name, double hx, double hy, double t,
                      G4Material* mat, G4VisAttributes* vis,
                      double ox = 0.0, double oy = 0.0) -> G4LogicalVolume* {
        auto* box = new G4Box(name, hx, hy, t/2);
        auto* lv  = new G4LogicalVolume(box, mat, name);
        if (vis) lv->SetVisAttributes(vis);
        out.pieces.push_back({lv, G4ThreeVector(ox, oy, zF + t/2), t, true});
        grow(hx, hy, ox, oy);
        zF += t;
        return lv;
    };
    // Square ring (outer minus aperture), centre of the OUTER square at (ox,oy),
    // aperture centred on the module axis. Advances zF only when `advances`.
    auto addRing = [&](const std::string& name, double outHX, double outHY,
                       double apHalf, double t, G4Material* mat,
                       G4VisAttributes* vis, double zFront,
                       double ox = 0.0, double oy = 0.0, bool advances = false) {
        auto* outer = new G4Box(name + "_o", outHX, outHY, t/2);
        auto* inner = new G4Box(name + "_i", apHalf, apHalf, t/2 + 1.0*mm);
        auto* ring  = new G4SubtractionSolid(name, outer, inner,
                                             nullptr, G4ThreeVector(-ox, -oy, 0));
        auto* lv = new G4LogicalVolume(ring, mat, name);
        if (vis) lv->SetVisAttributes(vis);
        out.pieces.push_back({lv, G4ThreeVector(ox, oy, zFront + t/2),
                              advances ? t : 0.0, advances});
        grow(outHX, outHY, ox, oy);
        if (advances) zF += t;
        return lv;
    };

    const double tWinMy  = s.winMylar_um * um;
    const double tWinAl  = s.winAl_um    * um;
    const double tKap    = s.cathKapton_um * um;
    const double tCu     = s.cathCu_um   * um;
    const double tAmp    = s.amp_um      * um;
    const double tPaste  = s.paste_um    * um;
    const double tPCBKap = s.pcbKapton_um* um;
    const double tPCBCu  = s.pcbCu_um    * um;
    const double tRoh    = s.rohacell_mm * mm;

    // Mesh: woven effective-density slab or the legacy solid slab. A plain
    // weave of round wires of diameter d on pitch p holds 2·(π/4)·d²/p of
    // steel per unit area. Calendering flattens the wires where they cross and
    // thins the weave to t, but it removes no steel. The slab is therefore t
    // thick with fill fraction π·d²/(2·p·t). Uncalendered (t = 2d) this is
    // π·d/(4p). Before 2026-12-14 the fill was π·d/(4p) for any t, which
    // took the wire as an ellipse d wide and t/2 thick and lost steel when
    // t < 2d. The crimp of the wires (about +5 % of path length) is not included.
    // Optical transparency (~(open/pitch)²) is NOT modelled — material budget only.
    double tMesh;
    G4Material* matMesh;
    if (s.meshWire_um > 0.0) {
        const double dWire = s.meshWire_um * um;
        const double pitch = dWire + s.meshOpen_um * um;
        tMesh = (s.meshThick_um > 0.0) ? s.meshThick_um * um : 2.0 * dWire;
        const double fill = M_PI * dWire * dWire / (2.0 * pitch * tMesh);
        matMesh = G4Material::GetMaterial("MX17MeshSteelEff", false);
        if (!matMesh) {
            matMesh = new G4Material("MX17MeshSteelEff",
                                     m.steel->GetDensity() * fill, 1);
            matMesh->AddMaterial(m.steel, 1.0);
        }
    } else {
        tMesh   = s.meshSolid_um * um;
        matMesh = m.steel;
    }

    // Readout laminate FR4 thickness: fixed per-layer (legacy), or solved so
    // that mesh front → laminate back equals the CAD 1.70 mm board body.
    const int nPCBCu = s.pcbCuCoverage.empty()
        ? s.pcbNLayers : static_cast<int>(s.pcbCuCoverage.size());
    double tPCBFR4 = s.pcbFR4_um * um;
    const bool stackup = !s.pcbCuThick_um.empty();
    if (stackup) {
        if (s.pcbCuThick_um.size() != size_t(nPCBCu) ||
            s.pcbDielThick_um.size() != size_t(nPCBCu))
            G4Exception("MX17::BuildModule", "MX17Stackup", FatalException,
                        "pcbCuThick_um and pcbDielThick_um need one entry per "
                        "copper layer");
    } else if (s.pcbTotal_mm > 0.0) {
        const double lamTotal = s.pcbTotal_mm*mm - tMesh - tAmp - tPaste
                              - tPCBKap - nPCBCu*tPCBCu;
        tPCBFR4 = lamTotal / nPCBCu;
    }
    // Thickness of copper layer i (1-based) and of the dielectric under it:
    // the production stack-up when it is given, else the uniform legacy values.
    auto cuT = [&](int i) {
        return stackup ? s.pcbCuThick_um[i - 1] * um : tPCBCu;
    };
    auto dielT = [&](int i) {
        return stackup ? s.pcbDielThick_um[i - 1] * um : tPCBFR4;
    };

    // Density-scaled copper for partially covered layers (p2-style): a
    // full-thickness sheet whose density is the gerber-measured area fraction.
    auto EffCu = [&](const std::string& name, double frac) -> G4Material* {
        if (frac >= 0.999) return m.cu;
        G4Material* mat = G4Material::GetMaterial(name, false);
        if (!mat) {
            mat = new G4Material(name, m.cu->GetDensity() * frac, 1);
            mat->AddMaterial(m.cu, 1.0);
        }
        return mat;
    };

    // ── Uniform (legacy) transverse face ─────────────────────────────────────
    if (s.Uniform()) {
        const double hx = s.uniformFaceX_mm * mm / 2;
        const double hy = s.uniformFaceY_mm * mm / 2;
        auto slab = [&](const std::string& n, double t, G4Material* mat,
                        G4VisAttributes* v) { return addBox(n, hx, hy, t, mat, v); };

        slab("GasWindow_Mylar",     tWinMy, m.mylar,  visMylar);
        slab("GasWindow_Al",        tWinAl, m.al,     visAl);
        slab("DriftCathode_Kapton", tKap,   m.kapton, visKapton);
        slab("DriftCathode_Cu",     tCu,    m.cu,     visCu);
        out.driftGasLV = slab("DriftGas", s.drift_mm*mm, m.gas, visDrift);
        slab("Micromesh",           tMesh,  matMesh,  visMesh);
        out.ampGasLV = slab("AmpGas", tAmp, m.gas, visAmp);
        slab("ResistivePaste",      tPaste, m.resPaste, visResPaste);
        out.mmDepth = zF;

        if (s.includeReadout) {
            slab("PCB_Kapton", tPCBKap, m.kapton, visKapton);
            for (int i = 1; i <= s.pcbNLayers; ++i) {
                slab("PCB_Cu_"  + std::to_string(i), tPCBCu,  m.cu,  visCu);
                slab("PCB_FR4_" + std::to_string(i), tPCBFR4, m.fr4, visFR4);
            }
            slab("PCB_Rohacell", tRoh, m.rohacell, visRohacell);
            if (s.backMylar_um > 0.0)
                slab("PCB_BackMylar", s.backMylar_um*um, m.mylar, visMylar);
            if (s.backAl_um > 0.0)
                slab("PCB_AlFoil", s.backAl_um*um, m.al, visAl);
            // Same expression shape as the historical pcbTotalZ sum so the
            // value is bit-identical to the pre-refactor build.
            double rd = tPCBKap + s.pcbNLayers*(tPCBCu + tPCBFR4) + tRoh;
            if (s.backMylar_um > 0.0) rd += s.backMylar_um*um;
            if (s.backAl_um > 0.0)    rd += s.backAl_um*um;
            out.readoutDepth = rd;
        }
        out.totalDepth = zF;
        return out;
    }

    // ── As-built transverse faces ────────────────────────────────────────────
    const double winH   = s.winFace_mm   * mm / 2;
    const double apH    = s.flangeAp_mm  * mm / 2;   // window free span
    const double cathH  = s.cathFace_mm  * mm / 2;
    const double frameApH = s.frameAp_mm * mm / 2;
    const double driftH = s.driftFace_mm * mm / 2;
    const double meshH  = s.meshFace_mm  * mm / 2;
    const double ampH   = s.ampFace_mm   * mm / 2;
    const double pcbH   = s.pcbFace_mm   * mm / 2;
    const double off    = s.pcbOffset_mm * mm;

    // 1) Window: flat sheet (no bulge) or flange annulus + terraced dome.
    const bool bulged = (s.bulgeSag_mm > 0.0 && s.flangeOuter_mm > 0.0);
    // The Al goes on the upstream face with winAlOutside (as built), else on
    // the drift side (the order before 2026-12-16).
    if (!bulged) {
        if (s.winAlOutside)
            addBox("GasWindow_Al",    winH, winH, tWinAl, m.al,    visAl);
        addBox("GasWindow_Mylar", winH, winH, tWinMy, m.mylar, visMylar);
        if (!s.winAlOutside)
            addBox("GasWindow_Al",    winH, winH, tWinAl, m.al,    visAl);
    } else {
        // Flat annulus over the flange face; the aperture part becomes the dome.
        if (s.winAlOutside)
            addRing("GasWindow_Al",    winH, winH, apH, tWinAl, m.al,    visAl,
                    zF, 0, 0, true);
        addRing("GasWindow_Mylar", winH, winH, apH, tWinMy, m.mylar, visMylar,
                zF, 0, 0, true);
        if (!s.winAlOutside)
            addRing("GasWindow_Al",    winH, winH, apH, tWinAl, m.al,    visAl,
                    zF, 0, 0, true);

        // Terraced dome rising upstream from the flange front plane (= zF).
        // Spherical-cap profile: σ_k = cos(kπ/2N), h_k = H·sin(kπ/2N). Every
        // z-parallel path crosses exactly one mylar (+Al) thickness; oblique
        // tracks through terrace risers are the residual approximation error.
        // The Al is stacked on the UPSTREAM face of each terrace, which is
        // also the as-built side (away from the chamber, Stephan 2026-12-15).
        // Before winAlOutside it was there only to avoid slicing the gas steps.
        const double zBase = zF;
        const int    N     = s.bulgeSteps;
        const double H     = s.bulgeSag_mm * mm;
        std::vector<double> sig(N + 1), h(N + 1);
        for (int k = 0; k <= N; ++k) {
            const double a = k * M_PI / (2.0 * N);
            sig[k] = std::max(std::cos(a), 0.04);
            h[k]   = H * std::sin(a);
        }
        for (int k = 0; k < N; ++k) {
            const double hw = apH * sig[k];
            const double dz = h[k+1] - h[k];
            // gas step
            auto* gbox = new G4Box("WindowBulgeGas", hw, hw, dz/2);
            auto* glv  = new G4LogicalVolume(gbox, m.gas, "WindowBulgeGas");
            glv->SetVisAttributes(visGasV);
            out.pieces.push_back({glv, G4ThreeVector(0, 0, zBase - h[k] - dz/2),
                                  0.0, false});
            // mylar terrace: annulus, full cap on the last step
            auto terrace = [&](const std::string& nm, double t, G4Material* mat,
                               G4VisAttributes* vis, double zTop) {
                G4VSolid* sol;
                if (k < N - 1) {
                    const double ihw = apH * sig[k+1];
                    sol = new G4SubtractionSolid(nm,
                              new G4Box(nm + "_o", hw, hw, t/2),
                              new G4Box(nm + "_i", ihw, ihw, t/2 + 1.0*mm));
                } else {
                    sol = new G4Box(nm, hw, hw, t/2);
                }
                auto* lv = new G4LogicalVolume(sol, mat, nm);
                lv->SetVisAttributes(vis);
                out.pieces.push_back({lv, G4ThreeVector(0, 0, zTop + t/2),
                                      0.0, false});
            };
            terrace("GasWindow_Mylar", tWinMy, m.mylar, visMylar,
                    zBase - h[k+1] - tWinMy);
            terrace("GasWindow_Al", tWinAl, m.al, visAl,
                    zBase - h[k+1] - tWinMy - tWinAl);
        }
        out.frontExtent = H;   // dome apex reaches z ≈ -H
    }

    // 2) Window flange ring + gas gap inside its aperture.
    if (s.flangeOuter_mm > 0.0) {
        const double tGap = s.flangeGap_mm * mm;
        addRing("WindowFlange_Al", s.flangeOuter_mm*mm/2, s.flangeOuter_mm*mm/2,
                apH, tGap, m.al, visFrame, zF);
        auto* gbox = new G4Box("WindowGapGas", apH, apH, tGap/2);
        auto* glv  = new G4LogicalVolume(gbox, m.gas, "WindowGapGas");
        glv->SetVisAttributes(visGasV);
        out.pieces.push_back({glv, G4ThreeVector(0, 0, zF + tGap/2), tGap, true});
        zF += tGap;
    }

    // 3) Drift cathode (copper-clad kapton; CAD omits the cladding).
    addBox("DriftCathode_Kapton", cathH, cathH, tKap, m.kapton, visKapton);
    const double zFrameTop = zF;   // frame top face = kapton back face
    addBox("DriftCathode_Cu", cathH, cathH, tCu, m.cu, visCu);

    // 4) Gas frame ring (the 30 mm spacer) + field-cage PCBs lining its
    //    aperture + drift gas. The Cu cladding protrudes into the frame
    //    height, so the gas is drift_mm − cathCu (cuInsideDrift).
    const double tFrame = s.drift_mm * mm;
    const double tDriftGas = s.cuInsideDrift ? tFrame - tCu : tFrame;
    if (s.frameOuter_mm > 0.0)
        addRing("GasFrame_Al", s.frameOuter_mm*mm/2, s.frameOuter_mm*mm/2,
                frameApH, tFrame, m.al, visFrame, zFrameTop);
    if (s.cageThick_mm > 0.0) {
        // 4 boards pinwheeled inside the aperture: length = aperture − thickness.
        const double tC   = s.cageThick_mm * mm;
        const double lenH = frameApH - tC/2;
        const double p = frameApH - tC/2;   // board centreline
        const double sft = tC/2;            // pinwheel slide
        const double zC = zFrameTop + tFrame/2;
        // With cageRingCu_um > 0 the copper rings are daughters of the board,
        // set into its gas-side face (the face towards the module axis), so the
        // board keeps its outer dimensions. Each of the four placements then
        // needs its own LV, since the gas side is a different local face. The
        // CAD has the copper standing 17 µm proud of a 1.600 mm board; here the
        // 1.62 mm board holds 1.603 mm of FR4 behind each ring and 1.62 mm of
        // FR4 between the rings (3 µm of FR4 in place of 17 µm of gas there).
        // Ring heights are above the mesh plane, the bottom of the board.
        const double tRing = s.cageRingCu_um * um;
        const double wRing = s.cageRingW_mm * mm;
        // gx, gy: the inward normal of the gas-side face (±1 or 0).
        auto cageBoard = [&](const std::string& tag, bool alongY,
                             int gx, int gy) {
            G4Box* box = alongY
                ? new G4Box("FieldCagePCB_" + tag, tC/2, lenH, tFrame/2)
                : new G4Box("FieldCagePCB_" + tag, lenH, tC/2, tFrame/2);
            auto* lv = new G4LogicalVolume(box, m.fr4, "FieldCagePCB");
            lv->SetVisAttributes(visFR4);
            if (tRing > 0.0 && s.cageRingN > 0) {
                auto* rsol = alongY
                    ? new G4Box("FieldCageRing_" + tag, tRing/2, lenH, wRing/2)
                    : new G4Box("FieldCageRing_" + tag, lenH, tRing/2, wRing/2);
                auto* rlv = new G4LogicalVolume(rsol, m.cu, "FieldCageRing");
                rlv->SetVisAttributes(visCu);
                const double xr = gx * (tC/2 - tRing/2);
                const double yr = gy * (tC/2 - tRing/2);
                for (int k = 0; k < s.cageRingN; ++k) {
                    // band k spans [h0, h0 + w] above the mesh plane
                    const double h0 = (s.cageRing1_mm + k * s.cageRingPitch_mm) * mm;
                    const double zl = tFrame/2 - (h0 + wRing/2);   // local z, +z → mesh
                    new G4PVPlacement(nullptr, G4ThreeVector(xr, yr, zl), rlv,
                                      "FieldCageRing", lv, false, k, true);
                }
            }
            return lv;
        };
        // Gas side faces the axis: the +x board's gas side is its local −x face.
        out.pieces.push_back({cageBoard("xp", true,  -1, 0),
                              G4ThreeVector(+p, -sft, zC), 0.0, false});
        out.pieces.push_back({cageBoard("xm", true,  +1, 0),
                              G4ThreeVector(-p, +sft, zC), 0.0, false});
        out.pieces.push_back({cageBoard("yp", false, 0, -1),
                              G4ThreeVector(+sft, +p, zC), 0.0, false});
        out.pieces.push_back({cageBoard("ym", false, 0, +1),
                              G4ThreeVector(-sft, -p, zC), 0.0, false});
    }
    out.driftGasLV = addBox("DriftGas", driftH, driftH, tDriftGas, m.gas, visDrift);

    // 5) Front-end (multi M1) cards: four cards flat on the drift-gas side of
    //    the readout-board edge (no standoff — the card laminate sits directly
    //    on the board), two per connector edge, tangentially centred on the
    //    board's connector-copper clusters at ±feTang. The laminate holds the
    //    six gerber Cu layers (density-scaled) with FR4 filling the rest.
    const double zMeshFront = zF;
    if (s.feThick_mm > 0.0) {
        const double tCard = s.feThick_mm * mm;
        const double feWH  = (s.feOuter_mm - s.feInner_mm) * mm / 2;
        const double feR   = (s.feOuter_mm + s.feInner_mm) * mm / 2;
        const double feLH  = s.feLen_mm * mm / 2;
        // sub-stack: [Cu + FR4 gap] per gerber layer, top (upstream) first
        const int nFeCu = static_cast<int>(s.feCuCoverage.size());
        const double tFeCu  = s.feCu_um * um;
        const double tFeFR4 = nFeCu > 0 ? (tCard - nFeCu*tFeCu) / nFeCu : tCard;
        struct Sub { double z0, t; G4Material* mat; };
        std::vector<Sub> subs;
        double zs = zMeshFront - tCard;
        for (int i = 0; i < std::max(nFeCu, 1); ++i) {
            if (nFeCu > 0) {
                subs.push_back({zs, tFeCu,
                                EffCu("MX17M1CuEff_" + std::to_string(i),
                                      s.feCuCoverage[i])});
                zs += tFeCu;
            }
            subs.push_back({zs, tFeFR4, m.fr4});
            zs += tFeFR4;
        }
        // 2 cards on the +x edge, 2 on the +y edge
        for (const auto& sub : subs) {
            auto* lvx = new G4LogicalVolume(
                new G4Box("FrontEndPCB_x", feWH, feLH, sub.t/2),
                sub.mat, "FrontEndPCB");
            auto* lvy = new G4LogicalVolume(
                new G4Box("FrontEndPCB_y", feLH, feWH, sub.t/2),
                sub.mat, "FrontEndPCB");
            auto* vis = (sub.mat == m.fr4) ? visFR4 : visCu;
            lvx->SetVisAttributes(vis);
            lvy->SetVisAttributes(vis);
            const double zc = sub.z0 + sub.t/2;
            for (double tang : {+s.feTang_mm * mm, -s.feTang_mm * mm}) {
                out.pieces.push_back({lvx, G4ThreeVector(feR, tang, zc),
                                      0.0, false});
                out.pieces.push_back({lvy, G4ThreeVector(tang, feR, zc),
                                      0.0, false});
            }
        }
        grow(feR + feWH, feR + feWH, 0, 0);
    }

    // 6) Micromesh / amplification gap / resistive layer (top of the readout
    //    board body; mesh front face = frame bottom face).
    addBox("Micromesh", meshH, meshH, tMesh, matMesh, visMesh);
    out.ampGasLV = addBox("AmpGas", ampH, ampH, tAmp, m.gas, visAmp);
    // Bulk pillars: one LV placed on the measured grid inside the amp gas, so
    // wherever the module is placed the scored gas is displaced correctly.
    // Material: polyimide coverlay (kapton) — the photoimageable film used by
    // the bulk process. checkOverlaps off for the grid: 7225 regular daughters
    // with pitch >> diameter, and the O(n²) sibling check would dominate
    // startup for no benefit.
    if (s.pillarD_mm > 0.0 && out.ampGasLV) {
        auto* pilSolid = new G4Tubs("BulkPillar", 0, s.pillarD_mm*mm/2,
                                    tAmp/2, 0, 360*deg);
        auto* pilLV = new G4LogicalVolume(pilSolid, m.kapton, "BulkPillar");
        pilLV->SetVisAttributes(new G4VisAttributes(G4Color(0.9, 0.88, 0.8, 0.9)));
        const double pitch = s.pillarPitch_mm * mm;
        const double o = (s.pillarN - 1) / 2.0;
        int copy = 0;
        for (int i = 0; i < s.pillarN; ++i)
            for (int j = 0; j < s.pillarN; ++j)
                new G4PVPlacement(nullptr,
                    G4ThreeVector((i - o)*pitch, (j - o)*pitch, 0),
                    pilLV, "BulkPillar", out.ampGasLV, false, copy++, false);
    }

    // Resistive layer: ESL strips 486 µm / 294 µm gap → density-scaled slab
    // (or real strips with patternedResist).
    const double pasteH = (s.pasteFace_mm > 0 ? s.pasteFace_mm : s.ampFace_mm)
                          * mm / 2;
    G4Material* matPaste = m.resPaste;
    if (s.pasteCoverage > 0.0 && s.pasteCoverage < 0.999) {
        matPaste = G4Material::GetMaterial("MX17ResistEff", false);
        if (!matPaste) {
            matPaste = new G4Material("MX17ResistEff",
                                      m.resPaste->GetDensity() * s.pasteCoverage, 1);
            matPaste->AddMaterial(m.resPaste, 1.0);
        }
    }
    if (s.patternedResist && s.pasteStripPitch_mm > 0.0
        && s.pasteStripW_mm > 0.0 && m.gas) {
        // Gas-filled envelope with the real ESL strips replicated inside. The
        // envelope is exactly the replica span in x (a replica must fill its
        // mother); the rest of the print width is two gas boxes scored as
        // AmpGas, at the same z (see BuildResistStrips).
        const double spanH = ResistStripSpan(s) / 2;
        const double zEnv  = zF;
        G4LogicalVolume* env = addBox("ResistLayer", spanH, pasteH, tPaste,
                                      m.gas, visResPaste);
        BuildResistStrips(s, m, env, tPaste, visResPaste);
        const double sliver = pasteH - spanH;
        if (sliver > 1e-6 * mm) {
            auto* sLV = new G4LogicalVolume(
                new G4Box("AmpGas", sliver/2, pasteH, tPaste/2), m.gas, "AmpGas");
            sLV->SetVisAttributes(new G4VisAttributes(false));
            for (double sx : {+1.0, -1.0})
                out.pieces.push_back({sLV, G4ThreeVector(sx * (spanH + sliver/2), 0,
                                                         zEnv + tPaste/2),
                                      0.0, false});
        }
    } else {
        addBox("ResistivePaste", pasteH, pasteH, tPaste, matPaste, visResPaste);
    }
    out.mmDepth = zF;

    if (s.includeReadout) {
        // 6) Readout laminate — per-layer thicknesses from the production
        //    stack-up when pcbCuThick_um is set (AsBuiltSpec since 2026-12-14);
        //    else, with pcbTotal_mm, the FR4 filler is solved so that
        //    mesh + amp + paste + laminate = the CAD 1.70 mm board body. With
        //    pcbCuCoverage set, the copper is one density-scaled sheet per
        //    physical gerber layer (L3 top copper, L4 pads, L5 Y strips,
        //    L6 X strips, L7 via lands; L8 carries no copper).
        addBox("PCB_Kapton", pcbH, pcbH, tPCBKap, m.kapton, visKapton, off, off);
        // Layer index i (1..5) ↔ physical gerber layer L(i+2). When the
        // separate active-area / outside-active coverages are available each
        // layer is built as two zones (see BuildReadoutZone for why); the
        // three signal layers L4/L5/L6 (i = 2,3,4) can additionally carry the
        // real 512 × 512 copper pattern.
        const bool zoned = !s.pcbCuCoverage.empty()
                        && s.pcbCuCoverageOuter.size() >= size_t(nPCBCu)
                        && s.padN > 0 && s.padPitch_mm > 0.0;
        const bool pattern = zoned && s.patternedReadout;

        // Pad vias (ModuleSpec::viaDrill_mm): area fractions of the barrel
        // copper and of the empty bore, per active cell and over the outer
        // zone (the board face minus the 512 × 0.78 mm window).
        const bool vias = zoned && stackup && s.viaDrill_mm > 0.0
                        && s.viaPlate_um > 0.0
                        && s.viaFromLayer >= 1 && s.viaToLayer <= nPCBCu
                        && s.viaFromLayer < s.viaToLayer;
        double viaBarAct = 0.0, viaHoleAct = 0.0;
        double viaBarOut = 0.0, viaHoleOut = 0.0, rViaHole = 0.0;
        G4Material* viaHoleMat = nullptr;
        if (vias) {
            auto ann = [](double d, double t) {          // [mm²]
                const double ro = d / 2, ri = std::max(0.0, d / 2 - t);
                return std::make_pair(M_PI * (ro*ro - ri*ri), M_PI * ri*ri);
            };
            const double tPl  = s.viaPlate_um * 1e-3;        // mm
            const double cell = s.padPitch_mm * s.padPitch_mm;
            const auto a = ann(s.viaDrill_mm, tPl);
            viaBarAct  = a.first / cell;
            viaHoleAct = a.second / cell;
            const double win = s.padN * s.padPitch_mm;
            const double aOut = s.pcbFace_mm * s.pcbFace_mm - win * win;
            for (const auto& v : s.viaOuter) {
                const auto b = ann(v.first, tPl);
                viaBarOut  += v.second * b.first  / aOut;
                viaHoleOut += v.second * b.second / aOut;
            }
            rViaHole = (s.viaDrill_mm / 2 - tPl) * mm;
            viaHoleMat = G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
        }
        // FR4 + barrel copper with the empty bores folded in as missing mass.
        auto ViaFR4 = [&](const std::string& name, double fBar, double fHole)
                -> G4Material* {
            if (fBar <= 0.0 && fHole <= 0.0) return m.fr4;
            G4Material* mat = G4Material::GetMaterial(name, false);
            if (!mat) {
                const double mFR4 = m.fr4->GetDensity() * (1.0 - fBar - fHole);
                const double mCu  = m.cu->GetDensity()  * fBar;
                mat = new G4Material(name, mFR4 + mCu, 2);
                mat->AddMaterial(m.fr4, mFR4 / (mFR4 + mCu));
                mat->AddMaterial(m.cu,  mCu  / (mFR4 + mCu));
            }
            return mat;
        };
        auto viaLayer = [&](int i) {          // copper layer crossed by the bore
            return vias && i >= s.viaFromLayer && i <= s.viaToLayer;
        };
        auto viaDiel = [&](int i) {           // dielectric under layer i crossed
            return vias && i >= s.viaFromLayer && i < s.viaToLayer;
        };

        for (int i = 1; i <= nPCBCu; ++i) {
            const std::string nm = "PCB_Cu_" + std::to_string(i);
            const std::string ltag = std::to_string(i + 2);
            // Material of the layer box: the whole board when unzoned, else
            // only the copper outside the active window.
            G4Material* outerMat =
                s.pcbCuCoverage.empty() ? m.cu
              : zoned ? EffCu("MX17PCBCuOuter_L" + ltag,
                              s.pcbCuCoverageOuter[i - 1])
              : EffCu("MX17PCBCuEff_L" + ltag, s.pcbCuCoverage[i - 1]);
            G4LogicalVolume* layLV =
                addBox(nm, pcbH, pcbH, cuT(i), outerMat, visCu, off, off);
            if (zoned) {
                const int kind = pattern ? PatternKind(i) : -1;
                double ca = s.pcbCuCoverageActive.empty()
                          ? 0.0 : s.pcbCuCoverageActive[i - 1];
                // The via bore is not copper: in a homogenized zone it lowers
                // the coverage, in the real pattern it is an air cylinder.
                const bool bore = viaLayer(i);
                if (bore && kind < 0 && ca > viaHoleAct) ca -= viaHoleAct;
                // A layer with no copper at all inside the active window (the
                // L3 guard ring) gets plain prepreg there, not a zero-density
                // "copper" that Geant4 would reject.
                G4Material* activeMat = (ca < 1e-4) ? m.fr4
                    : EffCu((bore && kind < 0 ? "MX17PCBCuActVia_L"
                                              : "MX17PCBCuAct_L") + ltag, ca);
                BuildReadoutZone(s, m, layLV, nm, kind, activeMat, cuT(i),
                                 -off, -off, visCu, visFR4,
                                 bore ? rViaHole : 0.0,
                                 bore ? viaHoleMat : nullptr);
            }
            if (dielT(i) > 0.0) {
                const std::string dn = "PCB_FR4_" + std::to_string(i);
                if (viaDiel(i)) {
                    // Zoned like the copper: barrels and bores at one per
                    // cell inside the window, the sparse outer vias outside.
                    G4LogicalVolume* dLV = addBox(dn, pcbH, pcbH, dielT(i),
                        ViaFR4("MX17PCBViaFR4Outer", viaBarOut, viaHoleOut),
                        visFR4, off, off);
                    const double win = s.padN * s.padPitch_mm * mm;
                    auto* wLV = new G4LogicalVolume(
                        new G4Box(dn + "_Win", win/2, win/2, dielT(i)/2),
                        ViaFR4("MX17PCBViaFR4Act", viaBarAct, viaHoleAct),
                        dn + "_Win");
                    wLV->SetVisAttributes(visFR4);
                    new G4PVPlacement(nullptr, G4ThreeVector(-off, -off, 0),
                                      wLV, dn + "_Win", dLV, false, 0, false);
                } else {
                    addBox(dn, pcbH, pcbH, dielT(i), m.fr4, visFR4, off, off);
                }
            }
        }
        if (stackup && s.pcbBackKapton_um > 0.0)
            addBox("PCB_Kapton", pcbH, pcbH, s.pcbBackKapton_um*um,
                   m.kapton, visKapton, off, off);

        // 7) Rohacell + aluminized-mylar back foil + support plate ring
        //    (402 mm aperture concentric with the active area).
        addBox("PCB_Rohacell", pcbH, pcbH, tRoh, m.rohacell, visRohacell, off, off);
        if (s.backMylar_um > 0.0)
            addBox("PCB_BackMylar", pcbH, pcbH, s.backMylar_um*um,
                   m.mylar, visMylar, off, off);
        if (s.backAl_um > 0.0)
            addBox("PCB_AlFoil", pcbH, pcbH, s.backAl_um*um,
                   m.al, visAl, off, off);
        if (s.plate_mm > 0.0)
            addRing("SupportPlate_Al", pcbH, pcbH, s.plateAp_mm*mm/2,
                    s.plate_mm*mm, m.al, visAl, zF, off, off, true);
    }
    out.readoutDepth = zF - out.mmDepth;
    out.totalDepth   = zF;
    return out;
}

}  // namespace MX17
