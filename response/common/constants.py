"""
constants.py — the single Python source of truth for MX17 response geometry.

design/RESPONSE_SIM_PLAN.md §2 asks for exactly one place where the geometry
numbers live on the Python side, cross-checked against the C++ header so the
two cannot drift apart silently. `assert_against_header()` runs that check and
is called at import; set MX17_SKIP_HEADER_CHECK=1 to suppress it (only useful
off-machine, e.g. on a condor worker with no repo checkout).

Units: SI throughout (metres, seconds, farads). The _MM / _UM suffixed values
are the human-readable duplicates, and are what the assertions compare.
"""

from __future__ import annotations

import os
import re
import warnings

# ── Physical constants ───────────────────────────────────────────────────────
EPS0 = 8.8541878128e-12          # F/m

# ── Amplification region ─────────────────────────────────────────────────────
# CONFIRMED by the user 2026-08-06; plan §1 row 2 says explicitly: not 128, and
# not a scan axis.
AMP_GAP_UM = 150.0
AMP_GAP_M = AMP_GAP_UM * 1e-6

# ── ESL resistive strips ─────────────────────────────────────────────────────
# Screen-printed after fab, so NOT in the gerber set.
# LOCKED 2026-12-16 (Dylan): 486 µm wide, 294 µm gaps, on the 780 µm pad pitch,
# with the GAPS OVER THE PAD CENTRES. Source: Saclay microscope photos of two
# June 2026 boards (strip pitch / pad pitch = 0.997 ± 0.004), and no 683 µm
# beat in chambers A, B, E (nTof_x17 docs/detector_spec/microscope_2026-12-15/
# FINDINGS.md §3, §10).
#
# History: 550 / 250 µm on 800 µm (from memory, 2026-08-06) until 2026-12-16;
# the 2026-10-22 film photo gave ~761 µm (scratchpad/2026-10-21/FOLLOWUP.md
# §14-16), which the microscope photos exclude.
#
# ⚠ Every kernel product made before 2026-12-16 (response_sim/s1_*, s1_w2_*,
# prod3498A_*) was solved with 550/800 and carries the 31.2 mm beat; its meta
# records the ESL it used. Those files are unchanged. A digitiser run on them
# with the gap funnel on must pass --gap-funnel-width-um 550 (the funnel reads
# ESL_WIDTH_M / ESL_PITCH_M from here).
#
# The registration falls out of the frames already in use: the solver puts a
# strip CENTRE at x = 0 (kernels.ESL_PHASE_CENTERED_M), pad centres sit at
# (i - 255.5) × 0.78 mm, so with equal pitches every gap is centred on a pad.
# Geant4 (shared/MX17ModuleGeometry.hh) builds an odd number of strips for
# the same reason.
#
# Grid note: 486 µm is not a whole number of solver cells (10 µm at nx=3120,
# 20 µm at nx=1560), so the sampled strip is 490 µm (nx=3120) or 500 µm
# (nx=1560) wide. Use nx=15600 (2 µm) for the exact width.
ESL_WIDTH_UM = 486.0
ESL_GAP_UM = 294.0
ESL_PITCH_UM = ESL_WIDTH_UM + ESL_GAP_UM     # 780.0, the pad pitch
# As-built print thickness is 10 µm (user, 2026-08-07; AsBuiltSpec() sets
# s.paste_um = 10.0). It does NOT enter the response model at all — S1 treats
# the ESL as a zero-thickness sheet and absorbs the thickness into rho_s — so
# this constant exists only for the header cross-check below, which reads the
# ModuleSpec *declaration* default (still 100.0, kept because LegacySpec relies
# on it) rather than the as-built assignment.
ESL_THICK_UM = 100.0                          # header declaration default
ESL_THICK_AS_BUILT_UM = 10.0                  # AsBuiltSpec value; unused by S1
ESL_PITCH_M = ESL_PITCH_UM * 1e-6
ESL_WIDTH_M = ESL_WIDTH_UM * 1e-6

# Surface resistivity is UNKNOWN — it is a scan axis, not a constant.
# plan §1 row 3: scan {0.5, 1, 2, 5} MΩ/sq.
RHO_S_SCAN_OHM_SQ = (0.5e6, 1.0e6, 2.0e6, 5.0e6)

# ── Readout pads ─────────────────────────────────────────────────────────────
# Exact, measured flash-by-flash from DFS3498A_L2-pads.gbr.
PAD_N = 512
PAD_PITCH_UM = 780.0
PAD_SIZE_UM = 680.0
PAD_PITCH_M = PAD_PITCH_UM * 1e-6
ACTIVE_WIDTH_MM = PAD_N * PAD_PITCH_UM * 1e-3   # 399.36

# ── Insulator between pad copper and the ESL ─────────────────────────────────
# TWO dielectrics in series, not one. The ESL is screen-printed on the top face
# of a kapton coverlay whose bottom face is LAMINATED to the pad copper with an
# adhesive, so the pad sees kapton + glue. Layer order is fixed and matters:
# C(k) is the admittance looking down from the ESL and is NOT symmetric under
# swapping the layers (2.9 % at k = 2/pad-pitch), even though S(k) is.
#
# ⚠ 2026-12-14: THE VALUES BELOW ARE THE SHIPPED MODEL, NOT THE BOARD.
# The production stack-up arrived from the CERN MPT workshop (B. Mehl; nTof_x17
# docs/detector_spec/stackup_3498A). The insulator is 25 µm of polyimide (UBE
# Upisel) and 28 µm of EM-528 glass-epoxy prepreg, and the pad copper is about
# 30 µm. It is not 50 µm of kapton and 25 µm of acrylic glue. The "confirmed
# 2026-08-08" below compared two of our own models, which shared the same
# guess. The production values are in the PROD_* block further down. The
# KAPTON_* / GLUE_* values are kept unchanged ON PURPOSE: every shipped kernel
# and every number quoted from them was solved with these, the same way
# ESL_PITCH_UM is kept.
# Since 2026-12-14 (evening) the solver does not read KAPTON_* / GLUE_*
# directly any more: it reads the ACTIVE named stack (RESPONSE_STACKS and
# DEFAULT_RESPONSE_STACK below; "kapton_glue_2026-08-08" is these numbers,
# "prod3498A_*" the production board). design/report/
# PRODUCTION_INSULATOR_2026-12-14.md has the comparison.
#
# Kapton thickness is now KNOWN: 50 µm, confirmed 2026-08-08 against
# shared/MX17ModuleGeometry.hh (pcbKapton_um) and the MX17_Full_Geant PCB stack,
# and cross-checked below. It is no longer a scan axis — the {50, 75, 125} scan
# is retired (plan §1 row 4).
KAPTON_EPS_R = 3.5
KAPTON_THICK_UM = 50.0

# The glue is an ESTIMATE, and it is now the dominant uncertainty in the stack.
# Reasoning, in order of how much each step is worth trusting:
#  1. A 50 µm (2 mil) polyimide coverlay is supplied with an acrylic adhesive
#     layer; the standard pairing for 2 mil film is 1 mil = 25 µm of adhesive.
#     Common alternatives are 12.5 and 35 µm, hence the bracket below.
#  2. Acrylic/epoxy coverlay adhesive has eps_r ~ 3.0-3.5. The stack is barely
#     sensitive to it: over that whole range the series thickness moves ~5 %.
#  3. What is supplied is NOT what ends up over the pad. Vacuum lamination
#     drives adhesive into the 100 µm trenches between the 680 µm pads, which
#     are 26 µm deep, so the over-pad layer is thinner by the trench volume:
#     t_pad = t_supplied - (1 - pad_coverage) * t_cu.  That is the electrically
#     relevant thickness, because the pad face is the electrode.
# Net: 25 µm supplied -> 18.8 µm over the pad. NOT a production scan axis; the
# bracket exists for sensitivity checks only.
GLUE_EPS_R = 3.2
GLUE_THICK_SUPPLIED_UM = 25.0
GLUE_THICK_SUPPLIED_UM_BRACKET = (12.5, 25.0, 35.0)
PAD_CU_THICK_UM = 26.0            # L4 copper (design/NEEDED_INPUTS.md §6)


# Which quantity the supplied thickness refers to. This is an OPEN question and
# it is not a physics question — it is what the vendor/process number means:
#
#   "conserved" — the quoted thickness is the AS-SUPPLIED coating on the
#       coverlay, and lamination redistributes it. The inter-pad channels must
#       fill from somewhere and the only source is the adhesive itself, so the
#       over-pad layer thins by the channel volume. Three things argue for this
#       being the physical picture: adhesive FLOW is a specified, required
#       property of coverlay (void-free encapsulation of copper topography is
#       the whole point, and "low-flow" coverlay is a separate product because
#       flow is the default); a heated vacuum press exists precisely to fill
#       the channels rather than trap air; and on a 400 mm panel the interior
#       is a closed system, since the flow path to a free edge is ~200 mm of
#       viscous thermoset. The 50 µm film cannot dip into a 100 µm channel
#       either — span/thickness = 2, so it is rigid there and sits flat on the
#       pad tops.
#
#   "uniform" — the quoted thickness is the FINAL bond line over the copper,
#       i.e. the process spec already accounts for flow. Then no correction
#       applies.
#
# Settled by a datasheet or a fab process sheet, not by argument. "conserved"
# is the default because it is the one derivable from geometry we know exactly;
# the difference is ~0.010 in S(0)/C(0), well inside the spread from the
# supplied thickness itself (12-35 µm -> 0.893 to 0.856).
GLUE_FLOW_MODEL = "conserved"                         # or "uniform"


def glue_over_pad_um(t_supplied_um: float = GLUE_THICK_SUPPLIED_UM,
                     t_cu_um: float = PAD_CU_THICK_UM,
                     model: str = None) -> float:
    """
    Adhesive thickness left over the pad face after lamination [µm].

    Volume bookkeeping per unit area, referred to the pad top: the adhesive
    first fills the inter-pad channel, (1 - coverage) * t_cu, and what remains
    sits above the pads. Clipped at 0 — a coverlay too thin to fill the channel
    would not laminate void-free, and this returns 0 rather than a negative gap.

    `model="uniform"` returns the supplied thickness unchanged; see
    GLUE_FLOW_MODEL for why that is a live alternative rather than a wrong one.
    """
    if (model or GLUE_FLOW_MODEL) == "uniform":
        return t_supplied_um
    coverage = (PAD_SIZE_UM / PAD_PITCH_UM) ** 2      # 0.76003, exact
    return max(0.0, t_supplied_um - (1.0 - coverage) * t_cu_um)


GLUE_THICK_UM = glue_over_pad_um()                    # 18.76 µm

# ── The x box of the solver (was: the pitch beat) ────────────────────────────
# Until 2026-12-16 the ESL was taken as 800 µm against the 780 µm pads, which
# beat with LCM(800, 780) = 31.2 mm = 39 ESL = 40 pad pitches, and every kernel
# was periodic with that period (plan §1). With the ESL on the pad pitch there
# is NO beat: the stack is periodic with one pad pitch (two, with the comb).
# The box is kept at 31.2 mm = 40 ESL = 40 pad pitches, because the kernel LUT,
# the digitiser and the tests fold x into SUPERPERIOD_M, and a box much wider
# than the charge spread is what the periodic solve needs anyway. All 40 X
# kernels are now the same up to translation.
SUPERPERIOD_UM = 31200.0
SUPERPERIOD_M = SUPERPERIOD_UM * 1e-6
N_ESL_PER_SUPER = 40                          # 39 with the 800 µm ESL
N_PAD_PER_SUPER = 40

assert abs(N_ESL_PER_SUPER * ESL_PITCH_UM - SUPERPERIOD_UM) < 1e-9
assert abs(N_PAD_PER_SUPER * PAD_PITCH_UM - SUPERPERIOD_UM) < 1e-9


def insulator_d_eff_m(kapton_m: float = None,
                      eps_r: float = None,
                      glue_m: float = None,
                      glue_eps_r: float = None) -> float:
    """
    Thickness of a SINGLE kapton layer with the same series capacitance as the
    real kapton + glue stack [m]:

        d_eff = d_kapton + d_glue * (eps_kapton / eps_glue)

    Use only where one number is genuinely needed (reporting, c'). It is exact
    at k -> 0 and wrong where the kernels live: substituted into the
    single-layer stack it understates S(k) by 0.3 % at k = 1/pad-pitch and
    5.3 % at 5/pad-pitch. The solver uses the real two-layer cascade
    (response/solver/wpot.py::stack_coeffs), never this.

    Arguments left at None take the ACTIVE stack's values (since 2026-12-14;
    before, they were the KAPTON_* / GLUE_* numbers, which is what the active
    stack gives when it is the shipped one). "kapton" is the layer against the
    resistive strips, "glue" the layer on the pads.
    """
    kapton_m = INS_TOP_M if kapton_m is None else kapton_m
    eps_r = INS_TOP_EPS_R if eps_r is None else eps_r
    glue_m = INS_BOT_M if glue_m is None else glue_m
    glue_eps_r = INS_BOT_EPS_R if glue_eps_r is None else glue_eps_r
    return kapton_m + glue_m * (eps_r / glue_eps_r)


def c_prime(gap_m: float = AMP_GAP_M,
            kapton_m: float = None,
            eps_r: float = None,
            glue_m: float = None,
            glue_eps_r: float = None) -> float:
    """
    Areal capacitance c' seen by the resistive sheet [F/m^2].

        c' = eps0 * (1/gap + 1/(d_kapton/eps_kapton + d_glue/eps_glue))

    the two insulating layers adding in SERIES. This is the k -> 0 limit of the
    stack's total areal capacitance (response/solver/wpot.py) and is what sets
    the sheet diffusivity D = 1/(rho_s c').

    Plan §3 quoted c' ~ 5e-7 F/m^2 and D ~ 2.0 m^2/s at 1 MΩ/sq from the old
    75 µm single-layer default. The kapton+glue stack lands at essentially the
    same place (d_eff = 70.5 µm), so those figures survive — but they survive
    by accident, and a bare 50 µm kapton with no glue would NOT reproduce them.
    """
    eps_r = INS_TOP_EPS_R if eps_r is None else eps_r
    d_eff = insulator_d_eff_m(kapton_m, eps_r, glue_m, glue_eps_r)
    return EPS0 * (1.0 / gap_m + eps_r / d_eff)


def sheet_diffusivity(rho_s_ohm_sq: float, **kw) -> float:
    """Sheet charge diffusivity D = 1/(rho_s c') [m^2/s]."""
    return 1.0 / (rho_s_ohm_sq * c_prime(**kw))


# ── Production insulator (2026-12-14), recorded but NOT used by the kernels ──
# From the production sheet of the CERN MPT workshop (B. Mehl). From the
# resistive strips down to the pad copper:
#   25 µm polyimide, UBE Upisel (Upilex film)   eps_r 3.2 to 3.5 (datasheets)
#   28 µm prepreg, EM-528 (1 x 28 µm)           eps_r 3.2 to 3.8 (3.5 to 3.8 on
#                                               the datasheet; lower for a ply
#                                               this rich in resin)
#   pad copper (L4), a 9 µm foil plated to about 30 µm ("± few µm")
# The permittivities are datasheet values that we looked up. They are not from
# the workshop.
# Two things are not known. (1) Whether the 28 µm is the prepreg before or
# after pressing. (2) How much resin flows into the 100 µm channels between the
# 30 µm-tall pads. If the resin fills the channels from the 28 µm, the layer
# over the pad face is 28 - (1 - 0.76) * 30 = 20.8 µm.
PROD_POLYIMIDE_UM = 25.0
PROD_POLYIMIDE_EPS_R_RANGE = (3.2, 3.5)
PROD_PREPREG_UM = 28.0
PROD_PREPREG_EPS_R_RANGE = (3.2, 3.8)
PROD_PAD_CU_UM = 30.0


def prod_insulator_d_eff_um(fill_channels: bool = False,
                            eps_polyimide: float = 3.5,
                            eps_prepreg: float = 3.5) -> float:
    """
    Effective thickness of the PRODUCTION insulator, as one layer of the
    reference permittivity KAPTON_EPS_R with the same series capacitance [µm].
    Comparable to insulator_d_eff_m() of the shipped model (70.5 µm).

    fill_channels=False: the 28 µm of prepreg stays over the pad face.
    fill_channels=True : the resin that fills the channels between the pads is
                         taken from the 28 µm (20.8 µm left over the pads).

    The four corners give 44 to 58 µm:
        28.0 µm over the pads: 50.8 (eps 3.5 / 3.8) to 58.0 (3.2 / 3.2)
        20.8 µm over the pads: 44.2 (eps 3.5 / 3.8) to 50.1 (3.2 / 3.2)
    """
    t_pp = PROD_PREPREG_UM
    if fill_channels:
        t_pp -= (1.0 - (PAD_SIZE_UM / PAD_PITCH_UM) ** 2) * PROD_PAD_CU_UM
    return KAPTON_EPS_R * (PROD_POLYIMIDE_UM / eps_polyimide
                           + t_pp / eps_prepreg)


def prod_c_prime(fill_channels: bool = False, eps_polyimide: float = 3.5,
                 eps_prepreg: float = 3.5, gap_m: float = AMP_GAP_M) -> float:
    """Areal capacitance c' of the production insulator [F/m^2]. The shipped
    model has 0.4985e-6; the production stack gives 1.19 to 1.53 times that."""
    d_eff = prod_insulator_d_eff_um(fill_channels, eps_polyimide,
                                    eps_prepreg) * 1e-6
    return EPS0 * (1.0 / gap_m + KAPTON_EPS_R / d_eff)


# ── Named insulator stacks: what the solver is built on (2026-12-14) ────────
# The response solver needs five things about the board under the resistive
# strips. From the strips down:
#   top    the dielectric the resistive strips are printed on (solver slot
#          "kapton": d_kapton_m, eps_r)
#   bot    the dielectric between that and the pad FACE (solver slot "glue":
#          d_glue_m, glue_eps_r)
#   the pad plane (z = -d), pads 680 µm on 780 µm
#   trench what fills the 100 µm channel between the pads, as deep as the pad
#          copper (the first layer of the W2 substrate)
#   under  the dielectric from the bottom of the pad copper to L5, which the
#          W2 substrate reads as a ground plane (the maximum-screening choice;
#          L5 is really the Y routing strips)
#
# The ORDER of top and bot matters for C(k) (see stack_coeffs). In the shipped
# model the kapton is on top and the glue below; in the production board the
# polyimide is on top (the resistive strips are printed on it) and the EM-528
# prepreg below it, on the pads. Same slot order, so the solver code is
# unchanged; only the numbers move.
#
# Each stack is selectable by name everywhere in the solver chain
# (`stack_kwargs`, `stack_w2_kwargs`, `--stack` on the production scripts).
# The ACTIVE stack — the one every solver default and c_prime() use — is
# DEFAULT_RESPONSE_STACK unless the environment sets MX17_RESPONSE_STACK.

from dataclasses import dataclass, field


@dataclass(frozen=True)
class InsulatorStack:
    name: str
    top_um: float
    top_eps: float
    bot_um: float
    bot_eps: float
    pad_cu_um: float
    trench_eps: float
    under_um: float
    under_eps: float
    tag: str                  # product filename tag
    origin: str               # where each number comes from

    def d_eff_um(self, ref_eps: float = KAPTON_EPS_R) -> float:
        """Series thickness as one layer of permittivity ref_eps [µm]."""
        return ref_eps * (self.top_um / self.top_eps + self.bot_um / self.bot_eps)

    def c_prime(self, gap_m: float = AMP_GAP_M) -> float:
        """Areal capacitance seen by the resistive sheet, k -> 0 [F/m^2]."""
        return EPS0 * (1.0 / gap_m
                       + 1.0 / ((self.top_um / self.top_eps
                                 + self.bot_um / self.bot_eps) * 1e-6))

    def sum_rule(self, gap_m: float = AMP_GAP_M) -> float:
        """S(0)/C(0): the fraction of a charge's image on a whole pad plane."""
        ci = 1.0 / ((self.top_um / self.top_eps + self.bot_um / self.bot_eps)
                    * 1e-6)
        return ci / (ci + 1.0 / gap_m)

    def sub_layers(self):
        """W2 substrate under the inter-pad channel, top down [(m, eps)]."""
        return [(self.pad_cu_um * 1e-6, self.trench_eps),
                (self.under_um * 1e-6, self.under_eps)]


_COVERAGE = (PAD_SIZE_UM / PAD_PITCH_UM) ** 2                   # 0.76003

RESPONSE_STACKS = {
    # Every kernel shipped before 2026-12-14 (s1_ny1024, s1_w2_ny512). Its tag
    # is the one already in those filenames, so they resolve to this stack.
    "kapton_glue_2026-08-08": InsulatorStack(
        name="kapton_glue_2026-08-08",
        top_um=KAPTON_THICK_UM, top_eps=KAPTON_EPS_R,
        bot_um=GLUE_THICK_UM, bot_eps=GLUE_EPS_R,
        pad_cu_um=PAD_CU_THICK_UM, trench_eps=GLUE_EPS_R,
        under_um=264.0, under_eps=4.4,
        tag="dk50um_g19um",
        origin="our 2026-08-08 assumption: 50 µm kapton coverlay + 25 µm "
               "acrylic glue (18.76 µm over the pad after flow), 26 µm pad "
               "copper, 264 µm FR4 (residual of the CAD 1.70 mm board) to L5"),
    # Production stack-up of board 3498-A (B. Mehl, CERN MPT, 2026-12-14).
    # Thicknesses from the production sheet; permittivities from datasheets
    # we looked up (Upisel 3.2-3.5, EM-528 3.2-3.8, EM-370 4.1). Central case
    # = the sheet values at eps 3.5 for both, 28 µm over the pad face.
    "prod3498A_central": InsulatorStack(
        name="prod3498A_central",
        top_um=PROD_POLYIMIDE_UM, top_eps=3.5,
        bot_um=PROD_PREPREG_UM, bot_eps=3.5,
        pad_cu_um=PROD_PAD_CU_UM, trench_eps=3.5,
        under_um=100.0, under_eps=4.1,
        tag="prod3498A_c",
        origin="production sheet: 25 µm Upisel + 28 µm EM-528 over the pad "
               "face, pads 30 µm, 100 µm EM-370 to L5; eps 3.5/3.5/4.1 "
               "(datasheets, not the workshop)"),
    # Bracket corner with the LARGEST c': the resin that fills the channels
    # between the pads comes out of the 28 µm (20.8 µm left over the face),
    # and both permittivities at the top of their ranges.
    "prod3498A_thin": InsulatorStack(
        name="prod3498A_thin",
        top_um=PROD_POLYIMIDE_UM, top_eps=3.5,
        bot_um=PROD_PREPREG_UM - (1.0 - _COVERAGE) * PROD_PAD_CU_UM,
        bot_eps=3.8,
        pad_cu_um=PROD_PAD_CU_UM, trench_eps=3.8,
        under_um=100.0, under_eps=4.1,
        tag="prod3498A_thin",
        origin="bracket corner, largest c': 25 µm polyimide eps 3.5 + 20.8 "
               "µm prepreg eps 3.8 over the pad face (channels filled from "
               "the 28 µm)"),
    # Bracket corner with the SMALLEST c': 28 µm over the pad face, both
    # permittivities at the bottom of their ranges.
    "prod3498A_thick": InsulatorStack(
        name="prod3498A_thick",
        top_um=PROD_POLYIMIDE_UM, top_eps=3.2,
        bot_um=PROD_PREPREG_UM, bot_eps=3.2,
        pad_cu_um=PROD_PAD_CU_UM, trench_eps=3.2,
        under_um=100.0, under_eps=4.1,
        tag="prod3498A_thick",
        origin="bracket corner, smallest c': 25 µm polyimide eps 3.2 + 28 µm "
               "prepreg eps 3.2 over the pad face"),
}
RESPONSE_STACKS["shipped"] = RESPONSE_STACKS["kapton_glue_2026-08-08"]
RESPONSE_STACKS["production"] = RESPONSE_STACKS["prod3498A_central"]

# The stack every solver default, c_prime() and prompt_sum_rule() use.
# Since 2026-12-17 it is the PRODUCTION board's central case: the insulator
# under the resistive strips is 25 µm Upisel + 28 µm EM-528 (STATED by
# B. Mehl; nTof_x17 docs/detector_spec/DECISIONS_LEDGER_2026-12-17.md §1).
# Whether the 28 µm is before or after the resin fills the pad channels is
# open; the prod3498A_thin / _thick stacks bracket it. Until 2026-12-17 the
# default was the shipped 50 µm kapton + glue stack (70.5 µm effective),
# which the ledger lists as superseded. Every kernel product records its own
# stack in its metadata, so the products made on "shipped" keep reading as
# such; MX17_RESPONSE_STACK=shipped reproduces them.
DEFAULT_RESPONSE_STACK = "prod3498A_central"
RESPONSE_STACK = os.environ.get("MX17_RESPONSE_STACK", DEFAULT_RESPONSE_STACK)
if RESPONSE_STACK not in RESPONSE_STACKS:
    raise ValueError(f"MX17_RESPONSE_STACK={RESPONSE_STACK!r} is not one of "
                     f"{sorted(RESPONSE_STACKS)}")
ACTIVE_STACK = RESPONSE_STACKS[RESPONSE_STACK]

# Generic names for the active stack. The solver's defaults read THESE, never
# KAPTON_* / GLUE_* (which stay the shipped model's own numbers).
INS_TOP_M = ACTIVE_STACK.top_um * 1e-6
INS_TOP_EPS_R = ACTIVE_STACK.top_eps
INS_BOT_M = ACTIVE_STACK.bot_um * 1e-6
INS_BOT_EPS_R = ACTIVE_STACK.bot_eps
INS_PAD_CU_UM = ACTIVE_STACK.pad_cu_um


def get_stack(stack=None) -> InsulatorStack:
    """Resolve a stack name (or an InsulatorStack, or None = active)."""
    if stack is None:
        return ACTIVE_STACK
    if isinstance(stack, InsulatorStack):
        return stack
    try:
        return RESPONSE_STACKS[stack]
    except KeyError:
        raise ValueError(f"unknown response stack {stack!r}; known: "
                         f"{sorted(RESPONSE_STACKS)}") from None


def stack_kwargs(stack=None) -> dict:
    """The four insulator arguments of wpot / W2Solver for a stack."""
    s = get_stack(stack)
    return dict(d_kapton_m=s.top_um * 1e-6, eps_r=s.top_eps,
                d_glue_m=s.bot_um * 1e-6, glue_eps_r=s.bot_eps)


def stack_w2_kwargs(stack=None) -> dict:
    """stack_kwargs plus the W2 substrate under the inter-pad channel."""
    s = get_stack(stack)
    return dict(stack_kwargs(s), sub_layers=s.sub_layers())


def stack_meta(stack=None) -> dict:
    """What a product's metadata records about the stack it was solved on."""
    s = get_stack(stack)
    return {"stack": s.name, "stack_tag": s.tag,
            "stack_layers_um_eps": [[s.top_um, s.top_eps],
                                    [s.bot_um, s.bot_eps]],
            "stack_pad_cu_um": s.pad_cu_um,
            "stack_sub_layers_um_eps": [[t * 1e6, e] for t, e in s.sub_layers()],
            "stack_d_eff_um": s.d_eff_um(),
            "stack_c_prime_F_m2": s.c_prime(),
            "stack_origin": s.origin}


# ── Cross-check against the C++ header ───────────────────────────────────────
_HEADER = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "..", "..", "shared", "MX17ModuleGeometry.hh")


def assert_against_header(path: str = _HEADER) -> dict:
    """
    Re-read the numbers this module duplicates straight out of
    shared/MX17ModuleGeometry.hh and fail loudly if they have drifted.

    Deliberately narrow: it checks only the handful of values the response
    chain actually depends on, matched by the assignment text in AsBuiltSpec().
    A header refactor that renames those fields will make this raise, which is
    the point — better a hard failure at import than a simulation quietly run
    on a stale gap.
    """
    path = os.path.normpath(path)
    if not os.path.exists(path):
        warnings.warn(f"[mx17.constants] header not found at {path}; "
                      "geometry cross-check SKIPPED")
        return {}

    src = open(path).read()

    def grab(field):
        # The ModuleSpec fields carry their values as member default
        # initialisers ("double amp_um = 150.0;"), not as assignments in
        # AsBuiltSpec(), so match the declaration.
        m = re.search(rf"\b{field}\s*=\s*([0-9.eE+-]+)\s*;", src)
        return float(m.group(1)) if m else None

    fields = ("amp_um", "paste_um", "padPitch_mm", "padSize_mm",
              "pasteStripW_mm", "pasteStripPitch_mm", "padN")
    found = {f: grab(f) for f in fields}
    # The polyimide under the resistive strips is ASSIGNED in AsBuiltSpec()
    # since 2026-12-14 (the member default, 50, is the legacy stack), so match
    # the assignment.
    m = re.search(r"\bs\.pcbKapton_um\s*=\s*([0-9.eE+-]+)\s*;", src)
    found["pcbKapton_um"] = float(m.group(1)) if m else None

    # The production laminate (AsBuiltSpec, 2026-12-14): the first assignment
    # of each list is AsBuiltSpec's (UseCadBoard170 clears them). Entry 0 of
    # pcbCuThick_um is the slab under the polyimide, which inside the active
    # area IS the 28 µm EM-528 prepreg; entry 1 is the L4 pad copper; entry 1
    # of pcbDielThick_um is the EM-370 between the pads and L5.
    def grab_list(field):
        mm = re.search(rf"\bs\.{field}\s*=\s*\{{([^}}]*)\}}\s*;", src)
        if not mm:
            return None
        try:
            return [float(v) for v in mm.group(1).split(",") if v.strip()]
        except ValueError:
            return None

    cu = grab_list("pcbCuThick_um")
    diel = grab_list("pcbDielThick_um")
    found["prepreg_over_pads_um"] = cu[0] if cu and len(cu) > 1 else None
    found["pad_cu_um"] = cu[1] if cu and len(cu) > 1 else None
    found["diel_pads_to_L5_um"] = diel[1] if diel and len(diel) > 1 else None

    checks = [
        ("amp_um", found["amp_um"], AMP_GAP_UM),
        ("paste_um", found["paste_um"], ESL_THICK_UM),
        ("padPitch_mm", found["padPitch_mm"], PAD_PITCH_UM * 1e-3),
        ("padSize_mm", found["padSize_mm"], PAD_SIZE_UM * 1e-3),
        ("pasteStripW_mm", found["pasteStripW_mm"], ESL_WIDTH_UM * 1e-3),
        ("pasteStripPitch_mm", found["pasteStripPitch_mm"], ESL_PITCH_UM * 1e-3),
        ("padN", found["padN"], PAD_N),
        # The polyimide the ESL is printed on. Since 2026-12-14 the G4 geometry
        # carries the PRODUCTION value (25 µm), so it is checked against
        # PROD_POLYIMIDE_UM. The shipped kernels' KAPTON_THICK_UM (50) is known
        # to differ from the board and is deliberately not checked any more
        # (see the note above KAPTON_THICK_UM).
        ("pcbKapton_um", found["pcbKapton_um"], PROD_POLYIMIDE_UM),
        # The rest of the production insulator and the board under the pads,
        # as the response model's production stacks carry them.
        ("pcbCuThick_um[0] (prepreg)", found["prepreg_over_pads_um"],
         PROD_PREPREG_UM),
        ("pcbCuThick_um[1] (L4 pads)", found["pad_cu_um"], PROD_PAD_CU_UM),
        ("pcbDielThick_um[1] (L4-L5)", found["diel_pads_to_L5_um"],
         RESPONSE_STACKS["prod3498A_central"].under_um),
    ]
    # The ACTIVE stack, when it is a production one, must be the header's
    # board: same polyimide, same pad copper, same dielectric to L5, and a
    # prepreg over the pad face that is either the sheet's 28 µm or what is
    # left of it after the channels between the pads fill.
    act = ACTIVE_STACK
    if act.name.startswith("prod3498A") and found["pad_cu_um"] is not None:
        checks += [
            (f"active {act.name}: polyimide", found["pcbKapton_um"], act.top_um),
            (f"active {act.name}: pad copper", found["pad_cu_um"], act.pad_cu_um),
            (f"active {act.name}: L4-L5", found["diel_pads_to_L5_um"],
             act.under_um),
        ]
        filled = (found["prepreg_over_pads_um"]
                  - (1.0 - _COVERAGE) * found["pad_cu_um"])
        if min(abs(act.bot_um - found["prepreg_over_pads_um"]),
               abs(act.bot_um - filled)) > 1e-6:
            checks.append((f"active {act.name}: prepreg over the pad face",
                           found["prepreg_over_pads_um"], act.bot_um))
    bad = []
    for name, header_val, py_val in checks:
        if header_val is None:
            warnings.warn(f"[mx17.constants] '{name}' not found in the header; "
                          "cross-check for it SKIPPED (field renamed?)")
            continue
        if abs(header_val - py_val) > 1e-9:
            bad.append(f"{name}: header {header_val} != python {py_val}")
    if bad:
        raise AssertionError(
            "MX17 geometry has drifted between shared/MX17ModuleGeometry.hh "
            "and response/common/constants.py:\n  " + "\n  ".join(bad))
    return found


if not os.environ.get("MX17_SKIP_HEADER_CHECK"):
    assert_against_header()
