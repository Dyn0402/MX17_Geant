# The production insulator of board 3498-A in the response kernels

**Date:** 2026-12-14. **Code:** `response/common/constants.py` (the named insulator stacks),
`response/solver/prod_insulator.py` (every number and figure in this note), `response/solver/run_w2_local.sh` (the
local W2 solve). **Numbers:** `design/report/production_insulator_2026-12-14.json`. **Figures:**
`design/figures/response/prod_insulator_*.png`, made by `python -m response.solver.prod_insulator figures`.

## Summary

The response kernels we shipped in August assume an insulator of 50 µm Kapton and 18.8 µm of acrylic glue between the
resistive strips and the pads. That is 70.5 µm effective at a permittivity of 3.5. Bertrand Mehl sent the production
stack-up of board 3498-A on 2026-12-14. The insulator is 25 µm of polyimide (UBE Upisel) on 28 µm of EM-528 prepreg,
and the pads are 30 µm of copper. The effective thickness is 53 µm in our central case and 44 to 58 µm over what we do
not know. The board under the pads is also different. The first copper layer below the pads (L5, the Y strips) is
100 µm under them, where the shipped model put it 264 µm under them.

We added the production insulator to the solver as named stacks next to the shipped one, solved the W2 kernels of the
central case on a grid twice as coarse in x as the shipped one, and compared old and new. The main results are these.

1. The capacitance per unit area of the resistive layer, c', is 1.29 times larger (1.19 to 1.53 over the bracket).
2. The prompt charge captured by the pads hardly changes. On the converged static solve it goes from 0.853 to 0.860
   (+0.8 %), with a bracket of 0.850 to 0.875. The thinner insulator alone would raise it by 3 %. The first copper
   layer below the pads (L5), which is 164 µm closer to them than in the shipped model, takes most of that back.
3. At a fixed sheet resistance the charge spreads more slowly along the resistive strips, by about the c' ratio. The
   time for the charge to spread over one pad pitch goes from 159 ns to 201 ns at 1 MΩ/□ (186 to 235 ns over the
   bracket).
4. The sheet resistance we inferred from the measured spread (T2b) therefore goes down. Redone with each stack's own
   kernels, the band moves from 1.45 to 2.58 MΩ/□ (shipped) to 1.14 to 2.04 MΩ/□ (central). The whole bracket covers
   0.98 to 2.21 MΩ/□.
5. The data fix the spread, so the fair comparison of shaped signals keeps D unchanged (rho_s = 1.55 MΩ/□ for the
   central stack against 2 MΩ/□ for the shipped one). Then the central-channel amplitude is about 3 % larger in both
   views (X +3.6 %, Y +2.8 %, ion-folded), the Y sharing width is unchanged (+0.4 %), and the rise times move by
   less than 1 ns. At the same rho_s of 2 MΩ/□ instead, Y is 9 % larger and 10 % narrower.
6. The new kernels pass every validation we can run locally. We have not switched the default to them, for the
   reasons in the section "The default".

## What changed, and why it matters for the kernels

The resistive strips sit on an insulator, and the pads sit under it. The charge that lands on the resistive strips
induces a signal on the pads through this insulator. Two numbers of the insulator matter.

The first number is the capacitance per unit area between the resistive layer and its surroundings,

    c' = eps0 (1/g + eps_ref / d_eff),

where g = 150 µm is the amplification gap and d_eff is the thickness of a single layer of permittivity eps_ref = 3.5
with the same series capacitance as the real insulator. The charge spreads along the resistive strips like heat, with
a diffusivity D = 1/(rho_s c'), where rho_s is the sheet resistance. So c' sets how fast the charge spreads for a given
rho_s.

The second number is the prompt sum rule S(0)/C(0). It is the fraction of the charge on the resistive layer that is
imaged on an infinite, continuous pad plane, rather than on the mesh. A thinner insulator couples the resistive layer
more strongly to the pads, so S(0)/C(0) goes up.

Table 1 gives the two numbers for the shipped stack and for the three production stacks we solved. The central case
takes both permittivities at 3.5 and the full 28 µm of prepreg over the pad faces. The thin corner takes the resin
that fills the 100 µm channels between the pads out of the 28 µm (20.8 µm left over the pads) and the highest prepreg
permittivity, 3.8. The thick corner keeps the 28 µm and takes both permittivities at 3.2. These two corners are the
smallest and the largest effective thickness the data sheets allow.

**Table 1.** The insulator stacks. The thicknesses are Bertrand's. The permittivities are data-sheet ranges (EM-528
3.5 to 3.8, Upisel 3.2 to 3.5, and 3.2 for the low end of the prepreg). EM-370 under the pads is 4.1 (data sheet).
Which corner is real is not known.

| stack (name in `constants.RESPONSE_STACKS`) | over the pads | d_eff (µm) | c' (µF/m²) | c' / shipped | S(0)/C(0) |
|---|---|---|---|---|---|
| shipped, `kapton_glue_2026-08-08` | 50 µm Kapton (3.5) + 18.76 µm glue (3.2), Cu 26 µm, 264 µm FR4 to L5 | 70.5 | 0.4985 | 1 | 0.8816 |
| **central, `prod3498A_central`** | 25 µm polyimide (3.5) + 28 µm prepreg (3.5), Cu 30 µm, 100 µm EM-370 to L5 | **53.0** | **0.6437** | **1.291** | **0.9083** |
| thin corner, `prod3498A_thin` | 25 µm (3.5) + 20.8 µm (3.8) | 44.2 | 0.7608 | 1.526 | 0.9224 |
| thick corner, `prod3498A_thick` | 25 µm (3.2) + 28 µm (3.2) | 58.0 | 0.5936 | 1.191 | 0.9006 |

Figure 1 (`design/figures/response/prod_insulator_transfer.png`) shows the full transfer functions C(k) and S(k)/C(k)
as a function of the lateral wavenumber. The production stacks differ from the shipped one mostly at long wavelength.
At the wavelength of a pad pitch, k = 2/pitch, C(k) is within 1.5 % of c' for all four stacks.

## How the production insulator is put in the solver

The solver represents the insulator as two layers in series. The layer against the resistive strips is the 25 µm
polyimide, and the layer on the pads is the prepreg. We checked that the order does not matter. Swapping the two layers
changes C(k) at k = 2/pitch by 0 in the central case (both layers have permittivity 3.5) and by 5 × 10⁻⁴ in the thin
corner.

The W2 boundary model lets the 100 µm channels between the pads float. Under each channel it places a trench as deep
as the pad copper, filled with the resin of the layer above, and then the board down to a grounded conductor. For the
production stacks the trench is 30 µm deep with the prepreg's permittivity, and the board is 100 µm of EM-370
(permittivity 4.1) down to L5. The shipped model had a 26 µm trench of glue and 264 µm of FR4 (4.4).

The stacks are defined once, in `response/common/constants.py` (`InsulatorStack`, `RESPONSE_STACKS`). The solver,
the W2 production, V6 and the validation all read the active stack. The active stack is the shipped one unless the
environment variable `MX17_RESPONSE_STACK` names another (for example `prod3498A_central` or its alias
`production`). With the shipped stack active, every default is bit-identical to before (c' = 4.98476 × 10⁻⁷ F/m²,
S(0)/C(0) = 0.881583, and the same product file names). `assert_against_header()` now also checks the pad copper
(30 µm), the prepreg (28 µm) and the 100 µm below the pads against `AsBuiltSpec()` in the geometry header, and it
checks the active production stack against them.

## Result 1: the prompt capture barely moves

The prompt capture is the fraction of a point charge on the resistive layer that is imaged on all the pads together,
just after it lands. In the shipped W2 kernels it is 0.842. Figure 2 (`design/figures/response/prod_insulator_v6.png`)
shows it for the four stacks and for several models of the board under the pads, from the V6 static solve on a 5 µm
grid. Table 2 gives the numbers.

**Table 2.** Prompt capture on all pads (V6 static solve, 5 µm cells, mean over the deposit position), and the
modulation of the capture across one pad cell (largest over smallest).

| model of the board under the pads | shipped | central | thin | thick |
|---|---|---|---|---|
| W1, channels between the pads grounded | 0.6700 | 0.6903 | 0.7011 | 0.6845 |
| **W2, own board (production: L5 100 µm below the pads)** | **0.8519** | **0.8583** | **0.8732** | **0.8483** |
| W2, the shipped board under the pads (26 + 264 µm) | 0.8519 | 0.8780 | 0.8921 | 0.8694 |
| W2, L5 at half the distance | 0.8365 | 0.8382 | 0.8527 | 0.8282 |
| W2, L5 at twice the distance | 0.8616 | 0.8750 | 0.8899 | 0.8653 |
| W2, no conductor below | 0.8635 | 0.8897 | 0.9040 | 0.8807 |
| W2 own board, Richardson limit (10 and 5 µm cells) | 0.8530 | **0.8600** | 0.8750 | 0.8501 |
| modulation across a pad cell, W2 own board | 1.17 | 1.37 | 1.39 | 1.39 |

Two effects nearly cancel. The thinner insulator alone raises the capture by 3.1 % (0.852 to 0.878, the third row).
This is the change of S(0)/C(0). Moving L5 from 264 µm to 100 µm below the pads lowers it by 2.2 % (0.878 to 0.858).
A grounded conductor close under a channel between the pads pulls that channel's potential down. In the shipped model
the channel floats at 0.86 of the pad potential. In the central production model it floats at 0.77. The net change is
+0.8 % on the converged value (0.8530 to 0.8600). The bracket is −0.3 % (thick corner) to +2.6 % (thin corner).

This also changes one conclusion of V6 (`V6_PAD_GAPS_2026-08-08.md`). V6 found that the board under the pads does not
matter, because the capture moved by 1.7 % over the whole range of boards. With L5 at 100 µm the same range moves the
central capture by 6 % (0.838 to 0.890). The board under the pads now matters at the level of a few percent.

The modulation of the capture across one pad cell grows from 1.17 to 1.37. This means that a charge that lands at the
worst place between two pads gives 0.73 of the capture it gives over a pad centre, against 0.86 in the shipped model.

**A caveat that applies to old and new alike.** The W2 model treats L5 as a continuous grounded plane. On the board,
L5 is the layer of Y strips, with a copper coverage of about 0.36 in our Gerber files, and the X strips (L6) are 117 µm
further down. Those strips are the readout lines of the pads themselves. For the sum over all channels they sit at the
pad potential, not at ground. So the grounded plane 100 µm below the pads is the low side of what the real board
does, and the "twice the distance" and "no conductor below" rows are closer to its upper side. We did not model the strip layers
explicitly. With them the central capture would lie between 0.858 and about 0.89, and the change against the shipped
model between +0.8 % and +3 %.

On the W2 production grid (ny = 512, 97.5 µm cells in y) the capture of the central stack is 0.8413, against 0.8420
for the shipped stack (conjugate-gradient solve, nx = 3120). That is −0.1 %, against +0.8 % on the converged grid. The
coarse y grid resolves a 100 µm channel with about one cell, and it underestimates the capture by 1.3 % on the shipped
stack and by 2.2 % on the central one, because the channel matters more there. This is a known property of the ny = 512
grid (`test_ny_grid`, audit C6). It enters every W2 product, old and new, and it is 1 % on the comparison.

## Result 2: the charge spreads more slowly at a given sheet resistance

Figure 3 (`design/figures/response/prod_insulator_spread.png`) shows the rms width of the charge along the resistive
strips as a function of time, at 1 MΩ/□, from the W1 kernels at full resolution (nx = 3120). The width starts at the
prompt footprint, about 210 to 220 µm, and grows as the charge diffuses along the strips. Table 3 gives the numbers.

**Table 3.** Transport along the resistive strips. "Fit" is the fit sigma² = sigma_p² + 2 D_fit t to the width of
the kernel. The time to one pitch is the time at which the width reaches the 780 µm pad pitch. The drain time is
L² rho_s c' / pi² for strips bused at both ends of their 412 mm length.

| | shipped | central | thin | thick |
|---|---|---|---|---|
| D = 1/(rho_s c') at 2 MΩ/□ (m²/s) | 1.003 | 0.777 | 0.657 | 0.842 |
| D_fit / D, W1 at 1 MΩ/□ | 0.881 | 0.902 | 0.914 | 0.901 |
| prompt footprint sigma_p, W1 (µm) | 217.9 | 211.0 | 207.9 | 211.4 |
| time to spread over one pitch, W1 at 1 MΩ/□ (ns) | 158.6 | 201.1 | 235.2 | 185.7 |
| the same, ratio to shipped | 1 | 1.268 | 1.483 | 1.171 |
| drain time through the strip ends at 2 MΩ/□ (ms) | 17.1 | 22.1 | 26.2 | 20.4 |
| W2 kernel at 2 MΩ/□, time to one pitch (ns) | 298 (nx 3120) | 380 (nx 1560), 377 corrected to nx 3120 | | |

The time to one pitch grows a little less than c' (1.268 against 1.291 in the central case). The reason is that the
prompt footprint is 7 µm narrower with the thinner insulator, so the charge starts closer to its final width.

The drain time is the time for the whole sheet to discharge through the bus strips at both ends of the resistive
strips. At a fixed rho_s it scales with c'. At a fixed D it does not change (17.1 ms). V4 of the S1 validation already
showed that this drain is about 3,000 times slower than the 5.3 to 7.3 µs tau_g fitted on the data, and that tau_g is
a shape observable and not a drain (plan §1). That conclusion does not change.

## Result 3: the sheet resistance inferred from the spread (T2b)

The sheet resistance rho_s of our resistive strips has never been measured. The one constraint on it is T2b (plan §3).
The data give tau_X ≈ 230 ns and tau_Y ≈ 410 ns, which we read as the time for the charge to spread over about one
pad pitch. The model gives that time at 1 MΩ/□, and it scales as rho_s. So rho_s = tau / t_pitch(1 MΩ/□). The
original inference used W1 kernels of a bare 75 µm Kapton insulator (t_pitch = 151 ns, 1.5 to 2.7 MΩ/□). The T14
freeze re-quoted it for the kapton-plus-glue stack by the ratio of c' alone (0.947), which gave the 1.42 to 2.56 MΩ/□
that every later note quotes.

We redid the inference with each stack's own kernels. This is a redo and not a scaling, since t_pitch comes from new
solves. The data side (230 and 410 ns) is taken as quoted, since it is a property of the data. Table 4 gives the bands.

**Table 4.** The sheet resistance band from T2b (MΩ/□).

| | shipped | central | thin | thick |
|---|---|---|---|---|
| as quoted (c' scaling of the bare 75 µm band) | 1.42 – 2.56 | | | |
| W1 kernels of the stack, full resolution | 1.45 – 2.58 | **1.14 – 2.04** | 0.98 – 1.74 | 1.24 – 2.21 |
| W2 kernels of the stack | 1.55 – 2.76 (nx 3120) | 1.21 – 2.16 (nx 1560), 1.22 – 2.18 corrected to nx 3120 | | |
| c' scaling of 1.42 – 2.56 (what `mm_flash/insulator.py` uses) | | 1.10 – 1.98 | 0.93 – 1.68 | 1.19 – 2.15 |

The redo with W1 kernels reproduces the quoted shipped band to 2 %. The c' scaling of the quoted band agrees with the
redo to 3 to 5 %. The W2 kernels, which let the channels between the pads float, spread the charge about 7 % faster
than W1 and give a band about 7 % higher. So the central production band is 1.14 to 2.04 MΩ/□ (W1) or 1.22 to 2.18 MΩ/□ (W2),
and the whole bracket covers 0.98 to 2.21 MΩ/□ (W1). The W1 row is the like-for-like replacement of the quoted 1.42
to 2.56, because the quoted band was made with W1 kernels. The T14 default of 2 MΩ/□ sits at the top edge of the central band.

Two other rho_s values were inferred from the shipped kernels by matching the shape of simulated signals to the data.
FRESH_LOOK §18.10 found that the Y wings want about 2.5 MΩ/□. FRESH_LOOK §20.2 (the chain point at 5 MΩ/□) found that
the Y wings match the data at about 4 to 5.6 MΩ/□. Those are not T2b inferences. If the wings depend on D alone, the production values are
the shipped ones divided by 1.29 (1.9 and about 3.1 to 4.3 MΩ/□). Whether they depend on D alone is what the equal-D
comparison in the next section tests.

## Result 4: the shaped signals, old against new

The digitizer does not see c' or the capture directly. It sees the kernels through the lookup table, and then the
DREAM shaper. So we pushed both W2 kernels through the same path that `RHO_S_SENSITIVITY_2026-08-09.md` used. A unit
charge lands on the resistive layer at y = 0 and at 8 positions across two pad pitches. We fold in the ion signal
(electron fraction 0.092, 340 ns transit), shape with the 180 ns DREAM response, and read four numbers per view. These
are the shaped peak of the central channel (amp0, a fraction of the deposited charge), its 10–90 % rise time, the
number of channels above 5 % of the largest one, and the rms width of the amplitude profile in channels.

We compare the central kernels in two ways. At the same rho_s (2 MΩ/□) the new kernels spread more slowly, because
c' is larger. At equal D (rho_s = 1.55 MΩ/□ for the central stack) the spread is the same as in the shipped kernels.
The second comparison is the one to use against data, since T2b fixes D. The W2 kernel depends on rho_s only through
t/rho_s, so we obtain the equal-D kernel by rescaling the time axis of the 2 MΩ/□ product (`w2_validate` test 3
checks this property to 10⁻¹²).

The central W2 product is on the coarser grid (nx = 1560), and the shipped one on nx = 3120. We removed the effect of
the grid with a W1 pair of the central stack at both grids (`prod_insulator w1products`). The W1 ratios central/shipped
agree between the two grids to 0.2 % for every number except the X sharing width, which the 20 µm grid does not
resolve. Table 5 gives the result.

**Table 5.** Shaped signals, ion-folded, central stack against the shipped stack (`prod_insulator compare`). "W2" is
the central W2 product corrected to nx = 3120 with the W1 pair. "W1" is the same comparison with W1 kernels at full
resolution, for reference. Percentages are relative changes, and rise times are differences in ns.

| quantity | shipped W2 (2 MΩ/□) | central, same rho_s, W2 | central, same rho_s, W1 | **central, equal D, W2** | central, equal D, W1 |
|---|---|---|---|---|---|
| X amp0 | 0.231 | +5.2 % | +7.6 % | **+3.6 %** | +5.7 % |
| X rise (ns) | 239.0 | +0.5 | +1.4 | **−0.2** | +0.2 |
| X channels above 5 % | 2.0 | 0 | 0 | **0** | 0 |
| X rms width (channels) | 0.46 | not resolved | −1.2 % | **not resolved** | +0.1 % |
| Y amp0 | 0.199 | +9.0 % | +11.1 % | **+2.8 %** | +5.1 % |
| Y rise (ns) | 207.1 | +2.9 | +3.4 | **−0.8** | −0.1 |
| Y channels above 5 % | 5.5 | 0.0 | −0.2 | **−0.2** | −0.2 |
| Y rms width (channels) | 1.42 | −10.5 % | −11.2 % | **+0.4 %** | −0.1 % |

The prompt (electron-only) numbers behave the same way (`compare` in the JSON). Figure 4
(`design/figures/response/prod_insulator_sharing.png`) shows the amplitude profile across the channels, on a log scale,
for one deposit position. At equal D the Y profile of the central stack lies on the shipped one out to ±8 channels. At
the same rho_s of 2 MΩ/□ the Y wings are lower, because the charge spreads more slowly.

Three things follow. First, at equal D the sharing does not change. The Y wings therefore depend on D alone, to 0.4 %,
and the rho_s values matched on the Y wings with the shipped kernels scale by 1/1.29 (Result 3). Second, the central
amplitude goes up by about 3 % at equal D. We attribute this to the stronger prompt coupling of a thinner insulator to
the pad directly under the charge. W1 gives about 5 %, because in W1 the total capture also rises by 3 %, while in W2 it rises
by 0.8 %. Third, the timing does not change at equal D (less than 1 ns). These changes are small compared with the
discrepancies that T14 left open (an amplitude deficit of ×1.7 to 1.9 and a voltage slope that differs by 12 sigma,
`RHO_S_SENSITIVITY_2026-08-09.md`). The production insulator does not close any of them.

We did not solve the bracket corners as W2 products. For them we have the analytic numbers, the V6 and CG captures and
the W1 spread (Tables 1 to 4). The corners change c' by +19 % (thick) and +53 % (thin), against +29 % for the central
case. If the equal-D amplitude change scales with the change of c', it lies between about +2 % (thick corner) and
about +5 % (thin corner). This is an inference from the central case, not a solved result.

## Validation

All of the tests below ran on this machine. Table 6 lists them.

**Table 6.** Validation of the production stack and of the new kernels.

| test | what it checks | result |
|---|---|---|
| `w2_validate` 1–6, 8, with `MX17_RESPONSE_STACK=prod3498A_central` | W2 machinery: families against one dense family, CG, rho_s scaling, ODE, W2 = W1 when the substrate is grounded or the gap closes, the sum rule (0.908304), production path against the prototype | all PASS (worst 3.05 × 10⁻⁸ against a 3 × 10⁻⁶ bar) |
| `w2_validate` 9 (new) | the range-basis pseudo-inverse used by the local solve against the eigen-decomposition one | PASS, 1.6 × 10⁻¹⁷; on the real central geometry at nx = 780, 1.8 × 10⁻¹⁰ |
| `w2_validate` 10 (new) | the mirror symmetry used to skip half of the Y families | PASS, 7.9 × 10⁻¹⁸; on the real geometry, family 59 against 5, 9.1 × 10⁻¹¹ |
| `w2_validate` 7 | the CG capture ladder in ny against V6 | Richardson of ny 1024/2496 0.8616 against V6 0.8600 (+0.18 %). The shipped stack gave +0.14 % in August |
| `validate.py` (S1 V1–V4b), production stack | uniform sheet, small-k limit, strip conservation, prompt limit, drain term | 5/5 PASS. V4 is the expected FAIL that refutes the strip-end drain, as before |
| `v6_pad_gaps` verification, production stack | two-port against the solver, sum rule, W2 → W1 as the substrate closes, an independent real-space FD solve | 4/4 PASS (FD 6.4 × 10⁻⁴ against 10⁻³) after the passivity fix below |
| central product: prompt capture against an independent CG solve on the same grid | the whole local chain (range basis, families, mirror, combine) | 0.84471573 against 0.84471573 (6 × 10⁻⁹). The shipped product against CG at nx 3120: 1 × 10⁻⁸ |
| central product: `x_fraction_prompt` | the X/Y symmetry, pinned at 0.5 | 0.49999998 |
| `test_lut_vs_solver --kernel` central rho2M | the LUT's indexing, striding and time resampling, per channel | PASS, worst 1 × 10⁻⁴ against 0.02. The shipped rho2M on this machine gives the same |
| `test_induce_equivalence` central rho2M | the vectorised induction against the reference loop | PASS, relative 7.5 × 10⁻¹⁶ |
| `manifest --check` on the central products | grid completeness per (rho_s, stack), and each product's gate | grid complete (0.5, 1, 2, 5 MΩ/□), all pass. The check used to fail every W2 product because W2 carries no closed-form sum rule. It now gates W2 on x_fraction and capture |
| `t10_slowpath` | the lateral shape against the slow path | not run. Its calibration file is on AFS only. It failed at 7.55 % on the shipped W2 kernels for a reason that does not involve the insulator (plan T10) |
| `test_charge_audit` | the area × sum-rule anchor | not run. The anchor is the W1 one, and W2 products fail it by design, the shipped ones included |

**One fix to a test.** The V6 verification asked that the two-port determinant A11 A22 − A12² be positive at every
wavenumber. At k = 0 the insulator two-port is a plain series capacitance, so the determinant is exactly zero there.
Its sign in floating point is round-off (+2.6 × 10⁻¹⁶ relative on the shipped stack, 0 on the central one, −2 × 10⁻¹⁶
on the thin one). The test now asks for a relative value above −10⁻¹² at k = 0 and a positive value at every k > 0.
All four stacks pass.

**Two speedups in the W2 production, both exact.** The shipped W2 production ran 66 condor jobs at nx = 3120. A family
takes about 45 minutes on this machine, so the full set would take about 48 hours on 6 cores. We could not use condor.
We therefore made two changes, and tests 9 and 10 check both. The first replaces the eigen-decomposition used for a
pseudo-inverse by a randomized range basis of the same rank (46 s against 134 s). The second uses the mirror symmetry
y → −y of the geometry to obtain Y families 33 to 63 from families 31 to 1. Even so, nx = 3120 was too slow. We solved
the central stack at nx = 1560 (20 µm cells in x), the coarsest grid on which both the 800 µm and the 780 µm pitches
are whole numbers of cells. On it the resistive strips are 540 µm wide instead of 550 µm.

**What the coarser grid costs.** We measured it twice. The W1 kernels at nx = 1560 against nx = 3120 change the time
to one pitch by +1.0 % (shipped) and +1.0 % (central), so the ratio central/shipped is the same to 0.1 %. The W2
prompt capture (CG, ny = 512) goes up by 0.25 % (shipped) and 0.40 % (central) at nx = 1560. So the coarser grid moves
absolute numbers by about 1 % and the comparison by about 0.2 %.

## The default

We did not make the production stack the default. The shipped stack stays active unless `MX17_RESPONSE_STACK` names
another. Three things block the switch.

1. The production kernels exist only for the central case and only at nx = 1560. The shipped set is at nx = 3120, has
   been certified there, and is on EOS. The production products were copied to EOS on 2026-12-14
   (`/eos/experiment/ntof/data/x17/response_sim/s1_w2_prod3498A_nx1560/products/`, four files of 0.57 GB,
   `greens_comb_w2_rho{0.5,1,2,5}M_prod3498A_c_nx1560.npz`, with a README next to them). The slabs were not kept.
2. `nTof_x17/ntof_processing/mm_flash/insulator.py` (`check_against_mx17_geant()`) asserts that `constants.c_prime()`
   is the shipped value. With the production stack as the default that assert would fail. Since 2026-12-14 it reads
   `get_stack("shipped").c_prime()`, so this point is closed.
3. Which production corner is real is not known. Switching to the central case is a choice we should make with
   Stephan's and Bertrand's answers, not before.

The digitizer has no default kernel. It always takes an explicit `--kernel` path, so the choice between the two sets is
made by the path. The default above is the one of the solver and of `constants` (`c_prime()`, `prompt_sum_rule()`,
the solver defaults). A session selects the production stack with `MX17_RESPONSE_STACK=production` (or
`prod3498A_central`, `prod3498A_thin`, `prod3498A_thick`), or with the `stack=` argument and the `--stack` option of
`kernels`, `w2_production` and `run_w2_local.sh`.

The old set stays selectable by its name, and so does every production stack. Each product records its stack in its
metadata (`stack`, `stack_tag`, `layers`, `d_eff`, `c_prime`), the LUT's `describe()` reports it, and the manifest
checks grid completeness per stack.

## What changes downstream

The reconstruction does not use the response kernels or the insulator. The survey found no path from the kernels, c'
or the insulator thickness into `wft/`, `ntof_tracking/` or the `rerun/` passes. The spreading term of `wft`
(`rc_D_y`) is a hyperparameter calibrated on data. So no reconstructed angle, position or efficiency changes.

What does change is simulation, accounting and text. Table 7 lists it with our estimate of the size of the change.

**Table 7.** Products and numbers made with the shipped insulator. "Fixed D" means that rho_s is re-inferred from
the spread, so D stays as it was. "Fixed rho_s" means that rho_s stays at the value used (2 or 5 MΩ/□).

| where | what it uses | what changes, and by how much |
|---|---|---|
| **MX17_Geant** stageB/C W2 simulations at 2 MΩ/□ (T14 verdict 1, the angled ladder, `scripts/condor/stageBC_w2*.sub`), and the v4c run at 5 MΩ/□ (`scratchpad/2026-10-18/stageBC_w4_cand.sub`) | the shipped W2 kernels | digitized samples. At equal D: amplitude +3 % in both views, sharing and timing unchanged. At the same rho_s: X +5 %, Y +9 %, Y 10 % narrower, Y rise +3 ns (Table 5). Not regenerated |
| `design/report/RHO_S_SENSITIVITY_2026-08-09.md`, `T14_FREEZE_QUEUE_2026-08-09.md` §1 | the T2b band 1.42–2.56 MΩ/□ | the band becomes 1.14–2.04 MΩ/□ (central, W1). The 2 MΩ/□ default is at its top edge |
| `design/report/V6_PAD_GAPS_2026-08-08.md` | "the board under the pads does not matter" (1.7 %) | true for the shipped board only. With L5 at 100 µm the same range of boards moves the capture by 6 % |
| `design/report/FRESH_LOOK_2026-10-12.md` §18.10, §20.2; `HANDOFF.md` ("rho_s ~4–5 MΩ/sq for the Y wings") | rho_s matched on the Y wings with the shipped kernels | at fixed D, ÷1.29: 2.5 → 1.9 and 4–5.6 → 3.1–4.3 MΩ/□ (a scaling, valid if the wings depend on D alone; Result 4) |
| `HANDOFF.md` next step 1 | "prompt signal on the pads 2 to 5 % larger" | +0.8 % (−0.3 % to +2.6 %), Result 1 |
| `README.md`, `scripts/stack_table.py` | "still 70.5 µm" | correct for the kernels as shipped. Add that a production stack now exists |
| **nTof_x17** `ntof_processing/mm_flash/insulator.py`, `production_insulator_table.md`, `results_production_insulator.json` | c' cases (correct), CAPTURE 0.85, the row "capture if it scales with the pad share" (0.868 / 0.876 / 0.889), the band 1.10–1.98 | the c' rows stand. The capture row should be the solver's: 0.85 × (0.997 / 1.008 / 1.026) = 0.847 / 0.857 / 0.872. The rows that use the capture (gain of A 2.43 → 2.48 × 10⁴, primaries, charge per channel) move back by about 2 %. The rho_s band becomes 1.14–2.04 (central) |
| `mm_flash/insulator.py` `check_against_mx17_geant()` | asserts `constants.c_prime()` is the shipped value | breaks if the default stack changes (see "The default") |
| `ntof_gamma_flash/abs_gain/analyse.py` (`IMAGING = 0.85`), `strip_waveform/t03_fluct.py`, `t03b_fluct_summary.py` (`IMG = 0.85*0.5`), their FINDINGS | the W2 prompt capture | +0.8 % (−0.3 % to +2.6 %), so the gain and the primary electrons go down by the same fraction |
| `gain_recovery/FINDINGS.md`, `mm_flash/HANDOFF_CHARGE_COMPARISON_2026-08-11.md`, `make_report.py` text | c' 0.4985, 70.5 µm, 17 ms drain | c' 0.644 (×1.29). The drain stays 17 ms at fixed D, or 22 ms at fixed rho_s = 2 MΩ/□ |
| `mx17_sim_wft/t13_reco.py`, `t14_compare.py`, `t14_angle_trend.py`, `hv_slope/*`, `xy_shape.py` | the frozen T14 simulation (shipped W2, 2 MΩ/□) | the same as the MX17_Geant simulations above. `t14_compare.py:909` quotes T2b 1.4–2.6 |
| `mx17_sim_wft/sheet_screening_sizing.py` | c' = 4.985e-7 | ×1.29 |
| `rerun/pairing_sim/*`, `rerun/calib/templates/t3_sim_template.py`, `sps_beam_test_26/analysis/cloud_basics/XASYM_CONTINGENCY.md` | v4c simulation (shipped W2 at 5 MΩ/□) | the same as the v4c run above |
| `rerun/model_audit/followups/fc_sigma0_trade/stackup_induction.py` | its own field solve at 70.5 µm | it has its own addendum. Its insulator is the shipped one |
| `docs/detector_spec/spec.py:129`, `CONSTRUCTION_DOSSIER.md:128` | "1.4–2.6 MΩ/□ inferred from the charge spread" | 1.1–2.0 MΩ/□ for the central production stack (1.0–2.2 over the bracket) |
| `docs/detector_spec/stackup_3498A/README.md` | "the prompt signal induced on the pads is 2 to 5 % larger" | +0.8 % (−0.3 % to +2.6 %). The README's band "about 0.9 to 2.2 MΩ/□" agrees with our 0.98–2.21 |
| `papers/paper2/hits_daq/research_notes/.../mechanism_and_scaling.md` | c' ≈ 4.3e-7 at 70.5 µm, capture 0.85, 17 ms | c' 0.644 µF/m² (its own formula, eps 3.4 over 53 µm, gives 5.7e-7 without the gap term) |
| Paper I v2 and the technical report (`A0_construction.tex:58`, `A6_moved.tex:80`, `T2_design_production.tex:136`, `T6_parked.tex:81`) | 70.5 µm as the old model's value | the text is correct as a statement about the old model. A sentence that quotes a model number (capture, c', rho_s band) would need the production one |

The size of the change on digitized samples depends on which of "fixed D" or "fixed rho_s" is right. The data fix D
(T2b), so "fixed D" is the comparison to use for anything compared with data.

## What we still do not know

- Whether the 28 µm of prepreg is the thickness over the pad faces after pressing, or before the resin fills the
  channels between the pads. This is the largest single unknown (d_eff 53 µm against 46 µm at the same permittivity).
- The permittivities of the EM-528 and of the Upisel at the frequencies of our signals, and the grade of the EM-370.
  We used data-sheet values.
- Whether the pad vias are filled. Hollow vias could take resin and thin the prepreg further over the pads.
- How the strip layers L5 and L6 load the channels between the pads. The model treats L5 as a grounded plane. Table 2
  brackets this.
- The sheet resistance itself. It has never been measured on our boards. T2b fixes the product rho_s c', and so the
  production stack changes rho_s and not D.
