#!/usr/bin/env python3
"""
Python mirror of the MX17 as-built module geometry
(shared/MX17ModuleGeometry.hh, AsBuiltSpec) — a quick numeric reference
(`python scripts/model/mx17_model.py` prints the stack). The figures in
plot_mx17_model.py now render the TRUE geometry from design/mx17_geometry.json
(`mm_sim --dump-geometry`), so this mirror is no longer load-bearing for them.

KEEP IN SYNC with shared/MX17ModuleGeometry.hh — that header is the single
source of truth consumed by both MX17_Geant and MX17_Full_Geant;
design/GEOMETRY_FROM_CAD.md records where each number comes from and
design/NEEDED_INPUTS.md which are still assumptions.

Coordinates: module local frame, mm everywhere. x,y transverse with the
active-area axis at (0,0); z = 0 at the upstream face of the flat window
sheet, +z downstream. The bulged window rises to z < 0.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

# ── AsBuiltSpec values (shared/MX17ModuleGeometry.hh) ───────────────────────
WIN_MYLAR   = 0.060    # CAD
WIN_AL      = 0.0002   # 200 nm Al on the outer face, away from the chamber (Stephan, 2026-12-15)
WIN_FACE    = 440.0
FLANGE_GAP  = 5.0      # window flange thickness = window→cathode gas gap
FLANGE_AP   = 400.2    # window free span
FLANGE_OUT  = 440.0
BULGE_SAG   = 8.0      # Hencky ~3 mbar, 400.2 mm span, 60 um foil (assumed p)
BULGE_N     = 6

CATH_KAPTON = 0.050
CATH_CU     = 0.009    # cladding, drift side (assumed side; CAD omits it)
CATH_FACE   = 406.0

DRIFT       = 30.0     # kapton back → mesh front (frame is the spacer)
FRAME_OUT   = 440.0
FRAME_AP    = 410.0
CAGE_T      = 1.62     # 4× drift field PCB lining the aperture
DRIFT_FACE  = FRAME_AP - 2 * CAGE_T

MESH_WIRE   = 0.019    # Asada MS-400/19: 19 µm wire, 63.5 µm pitch
MESH_OPEN   = 0.0445   #   (400 mesh), opening 44.5 µm
MESH_T      = 0.023    # "middle" calender, 23 ± 1 µm (42 µm before calendering)
MESH_FILL   = math.pi * MESH_WIRE ** 2 / (2 * (MESH_WIRE + MESH_OPEN) * MESH_T)
MESH_FACE   = 410.0

AMP         = 0.150
# As-built screen-printed ESL film. This tracked the ModuleSpec DECLARATION
# default (100 µm) long after AsBuiltSpec() moved to 10 µm, which quietly put
# 90 µm of paste in the figures and, through the PCB_FR4 residual below, took
# 18 µm per layer out of the laminate (246.4 instead of 264.4). Corrected
# 2026-08-08; scripts/stack_table.py reads the header directly and is the check.
PASTE       = 0.010
AMP_FACE    = 410.0
PASTE_FACE  = 412.0    # resistive coat boundary (3498A_top-resist)
PASTE_COV   = 486.0/780.0  # ESL strips 486 um / 294 um gaps on 780 um (microscope, 2026-12-16; 550/800 before)
# WRONG GRID, known since 2026-12-20: the real one is triangular, 4.5 mm (design/NEEDED_INPUTS.md 6d)
PILLAR_D    = 0.6      # bulk pillars in the amp gap: the mask, taken at face value (Dylan 2026-12-16): 85x85 grid, 4.68 mm
PILLAR_PITCH= 4.68     # pitch, spanning +-196.56 (3498A_bulk.gbr, exact)
PILLAR_N    = 85

# Readout board: the production stack-up of the CERN MPT workshop (B. Mehl,
# 2026-12-14; nTof_x17 docs/detector_spec/stackup_3498A), as in AsBuiltSpec().
# Until then: the CAD's 1.70 mm body, 50 µm kapton, 5 × 26 µm copper and the
# FR4 as the residual.
PCB_KAPTON  = 0.025    # UBE Upisel under the resistive strips
# Copper layer thicknesses L3..L7. The L3 slab is 28 µm: inside the active
# window it is the EM-528 prepreg (L3 has no copper there); see the header.
PCB_CU_T    = [0.028, 0.030, 0.017, 0.017, 0.030]
# Dielectric under each copper layer (FR4); 0 = none.
PCB_DIEL_T  = [0.0, 0.100, 0.100, 0.100, 0.028]
PCB_BACK_KAPTON = 0.025
# Physical copper layers L3..L7 (L8 is outline-only) with the gerber-measured
# area coverage over the 470 mm board face (scripts/gerber/analyze_cu_coverage.py).
# The Geant4 model splits each layer into an active-window zone and an outside
# zone rather than using these board averages — see shared/MX17ModuleGeometry.hh.
# The L3 coverages carry the factor L3_CU_EQ_UM/28: 30 µm of copper plus the
# Ni/Au finish (5 µm Ni, 0.1 µm Au as copper of equal mass; header 2026-12-17)
# in a 28 µm slab.
L3_CU_EQ_UM = 30.0 + 5.0 * 8.908 / 8.96 + 0.1 * 19.32 / 8.96
PCB_CU_LAYERS = [("L3", 0.0941 * L3_CU_EQ_UM/28.0), ("L4", 0.5645), ("L5", 0.3635),
                 ("L6", 0.3630), ("L7", 0.3978)]
PCB_CU_ACTIVE = [0.0000, 0.7600, 0.4577, 0.4568, 0.5285]
PCB_CU_OUTER  = [0.3385 * L3_CU_EQ_UM/28.0, 0.0568, 0.1189, 0.1194, 0.0584]
PCB_N       = len(PCB_CU_LAYERS)
PCB_FACE    = 470.0
PCB_OFF     = 15.0     # 470 mm plates offset (+15,+15) from the active axis

ROHACELL    = 5.0
BACK_MYLAR  = 0.060    # the window foil (Stephan, 2026-12-15; was 25 um assumed)
BACK_AL     = 0.0002   # 200 nm, away from the chamber
PLATE       = 8.0
PLATE_AP    = 402.0    # through-aperture, concentric with the active area

# M1 cards: gerbers are drawn in the board frame at the as-mounted position
# (card outline 41 x 160 at x 219.4..260.4, y centre +100; DFS3498AM1_ebm).
# No standoff: laminate directly on the board; Mec8/pogo connectors omitted.
FE_THICK    = 1.6      # bare-laminate guess
FE_INNER    = 220.0    # inner edge (gerber 219.4, clipped to the frame ring)
FE_OUTER    = 260.4    # outer edge (10.4 beyond the board edge at +250)
FE_LEN      = 160.0    # tangential length
FE_TANG     = (100.0, -100.0)  # tangential centres = board connector clusters
FE_CU       = [0.1405, 0.1034, 0.1078, 0.1109, 0.1051, 0.0362]  # card-window coverage

ACTIVE      = 399.36   # readout active area (gerbers), centred


@dataclass
class Layer:
    name: str
    z0: float                    # upstream face
    t: float
    material: str
    hx: float                    # half-extents of the outer box
    hy: float
    ox: float = 0.0              # centre offset of the outer box
    oy: float = 0.0
    hole: float | None = None    # half-width of a square aperture at (0,0)
    color: str = "0.5"
    alpha: float = 0.85


def terrace_profile(H: float, n: int = BULGE_N):
    sig = [max(math.cos(k * math.pi / (2 * n)), 0.04) for k in range(n + 1)]
    h = [H * math.sin(k * math.pi / (2 * n)) for k in range(n + 1)]
    return sig, h


def build_stack(bulge: float = BULGE_SAG):
    """Returns (layers, side, windows, key_z); all entries are Layer.

    layers  — the z-advancing slab chain
    side    — rings / field cage / front-end cards (fixed z, not advancing)
    windows — bulge terraces (gas steps + mylar/Al caps)
    """
    layers: list[Layer] = []
    side: list[Layer] = []
    windows: list[Layer] = []
    z = 0.0

    def add(name, t, mat, hx, hy, color, alpha=0.85, ox=0.0, oy=0.0, hole=None):
        nonlocal z
        layers.append(Layer(name, z, t, mat, hx, hy, ox, oy, hole, color, alpha))
        z += t

    apH = FLANGE_AP / 2
    bulged = bulge > 0

    # window sheet (annulus when bulged — the aperture part becomes the dome)
    # Al on the outer (upstream) face, as built (Stephan, 2026-12-15)
    add("GasWindow_Al", WIN_AL, "Al", WIN_FACE/2, WIN_FACE/2,
        color="#b0b0b0", hole=apH if bulged else None)
    add("GasWindow_Mylar", WIN_MYLAR, "mylar", WIN_FACE/2, WIN_FACE/2,
        color="#63b8d8", alpha=0.9, hole=apH if bulged else None)
    z_flange = z

    side.append(Layer("WindowFlange_Al", z_flange, FLANGE_GAP, "Al",
                      FLANGE_OUT/2, FLANGE_OUT/2, hole=apH,
                      color="#c9c9cf", alpha=0.9))
    add("WindowGapGas", FLANGE_GAP, "gas", apH, apH, color="#8dd8f0", alpha=0.15)

    add("DriftCathode_Kapton", CATH_KAPTON, "kapton", CATH_FACE/2, CATH_FACE/2,
        color="#e6b300")
    z_frame_top = z
    add("DriftCathode_Cu", CATH_CU, "Cu", CATH_FACE/2, CATH_FACE/2,
        color="#cc6619")

    side.append(Layer("GasFrame_Al", z_frame_top, DRIFT, "Al",
                      FRAME_OUT/2, FRAME_OUT/2, hole=FRAME_AP/2,
                      color="#c9c9cf", alpha=0.9))
    # field cage: 4 pinwheeled boards lining the aperture (drawn as one ring)
    side.append(Layer("FieldCagePCB", z_frame_top, DRIFT, "FR4",
                      FRAME_AP/2, FRAME_AP/2, hole=DRIFT_FACE/2,
                      color="#339933", alpha=0.9))
    add("DriftGas", DRIFT - CATH_CU, "gas", DRIFT_FACE/2, DRIFT_FACE/2,
        color="#3380ff", alpha=0.30)
    z_mesh = z

    # front-end M1 cards: two per connector edge, laminate flat on the board
    # edge, tangentially centred on the connector-copper clusters
    fe_r  = (FE_INNER + FE_OUTER) / 2
    fe_wh = (FE_OUTER - FE_INNER) / 2
    for tang in FE_TANG:
        side.append(Layer("FrontEndPCB", z_mesh - FE_THICK, FE_THICK, "FR4+Cu",
                          fe_wh, FE_LEN/2, ox=fe_r, oy=tang,
                          color="#339933", alpha=0.9))
        side.append(Layer("FrontEndPCB", z_mesh - FE_THICK, FE_THICK, "FR4+Cu",
                          FE_LEN/2, fe_wh, ox=tang, oy=fe_r,
                          color="#339933", alpha=0.9))

    add("Micromesh", MESH_T, f"steel(x{MESH_FILL:.2f})", MESH_FACE/2, MESH_FACE/2,
        color="#808080")
    add("AmpGas", AMP, "gas", AMP_FACE/2, AMP_FACE/2, color="#ff4d4d", alpha=0.35)
    add("ResistivePaste", PASTE, f"resistive(x{PASTE_COV:.2f})",
        PASTE_FACE/2, PASTE_FACE/2, color="#333333")

    add("PCB_Kapton", PCB_KAPTON, "kapton", PCB_FACE/2, PCB_FACE/2,
        color="#e6b300", ox=PCB_OFF, oy=PCB_OFF)
    for (lay, cov), t_cu, t_di in zip(PCB_CU_LAYERS, PCB_CU_T, PCB_DIEL_T):
        add(f"PCB_Cu_{lay}", t_cu, f"Cu(x{cov:.2f})", PCB_FACE/2, PCB_FACE/2,
            color="#cc6619", ox=PCB_OFF, oy=PCB_OFF)
        if t_di > 0:
            add(f"PCB_FR4_{lay}", t_di, "FR4", PCB_FACE/2, PCB_FACE/2,
                color="#339933", ox=PCB_OFF, oy=PCB_OFF)
    add("PCB_Kapton", PCB_BACK_KAPTON, "kapton", PCB_FACE/2, PCB_FACE/2,
        color="#e6b300", ox=PCB_OFF, oy=PCB_OFF)
    z_pcb_end = z

    add("PCB_Rohacell", ROHACELL, "rohacell", PCB_FACE/2, PCB_FACE/2,
        color="#e8e89a", ox=PCB_OFF, oy=PCB_OFF)
    add("PCB_BackMylar", BACK_MYLAR, "mylar", PCB_FACE/2, PCB_FACE/2,
        color="#63b8d8", alpha=0.9, ox=PCB_OFF, oy=PCB_OFF)
    add("PCB_AlFoil", BACK_AL, "Al", PCB_FACE/2, PCB_FACE/2,
        color="#b0b0b0", ox=PCB_OFF, oy=PCB_OFF)
    add("SupportPlate_Al", PLATE, "Al", PCB_FACE/2, PCB_FACE/2,
        color="#9a9aa2", alpha=0.95, ox=PCB_OFF, oy=PCB_OFF, hole=PLATE_AP/2)
    z_back = z

    # terraced window dome over the aperture, rising upstream from z_flange
    if bulged:
        sig, h = terrace_profile(bulge)
        for k in range(BULGE_N):
            hw = apH * sig[k]
            dz = h[k+1] - h[k]
            windows.append(Layer(f"WindowBulgeGas{k}", z_flange - h[k] - dz, dz,
                                 "gas", hw, hw, color="#8dd8f0", alpha=0.15))
            hole = apH * sig[k+1] if k < BULGE_N - 1 else None
            windows.append(Layer(f"BulgeMylar{k}",
                                 z_flange - h[k+1] - WIN_MYLAR, WIN_MYLAR,
                                 "mylar", hw, hw, hole=hole,
                                 color="#63b8d8", alpha=0.9))
            windows.append(Layer(f"BulgeAl{k}",
                                 z_flange - h[k+1] - WIN_MYLAR - WIN_AL, WIN_AL,
                                 "Al", hw, hw, hole=hole,
                                 color="#b0b0b0", alpha=0.9))

    key_z = dict(window_plane=0.0, flange_front=z_flange,
                 mesh_front=z_mesh, pcb_end=z_pcb_end, module_back=z_back,
                 z_min=-bulge, z_max=z_back)
    return layers, side, windows, key_z


if __name__ == "__main__":
    layers, side, windows, key_z = build_stack()
    print(f"{'layer':22s} {'z0 [mm]':>10s} {'t [mm]':>9s}  face  material")
    for L in layers:
        face = f"{2*L.hx:.1f}x{2*L.hy:.1f}"
        off = f" @({L.ox:+.0f},{L.oy:+.0f})" if L.ox or L.oy else ""
        print(f"{L.name:22s} {L.z0:10.4f} {L.t:9.4f}  {face}{off}  {L.material}")
    for L in side:
        hol = f" ap {2*L.hole:.1f}" if L.hole else ""
        print(f"{L.name:22s} {L.z0:10.4f} {L.t:9.4f}  ring{hol}  {L.material}")
    print(f"\nwindows: {len(windows)} bulge terrace volumes, sag {BULGE_SAG} mm")
    for k, v in key_z.items():
        print(f"  {k:14s} z = {v:9.4f} mm")
    print(f"\nmesh fill {MESH_FILL:.3f}; readout board (active area) "
          f"{(PCB_KAPTON + sum(PCB_CU_T) + sum(PCB_DIEL_T) + PCB_BACK_KAPTON)*1000:.0f} um")
