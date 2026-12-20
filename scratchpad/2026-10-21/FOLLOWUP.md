# det3 X asymmetry: follow-up to the audit (2026-10-21 evening, dylan-MS-7C84)

Continues `audit/AUDIT.md` §4.3. Scripts and JSON in the subdirectories named below; data = raw survey (NB_RAW=~/x17/nb_asym_raw),
sim arms copied from yoga `~/x17/nb_asym_raw/{simgapleak,simfunnel,simxoff}`.


> **REOPENED 2026-12-16.** The June boards were printed at 780 ± 3 µm, not at the film's 761 µm, so the exclusion of strip registration below no longer holds.
> One registration phase explains chambers A and B, and probably E (nTof_x17 `rerun/paper1_gap/xasym_registration/README.md`). The full simulation with 486/780 µm strips (`../2026-12-16/strip780/`)
> reproduces the size on chamber B, half of it on E, and not a constant part on A.
>
> **CLOSED 2026-10-23 — cause not identified.** Final state, for the paper and for anyone reopening this:
> - **Observation (solid):** every June-built board (det2/3/4/6/7) carries a smooth, two-signed, X-only (across-strip)
>   field of neighbour asymmetry a1. It moves charge from pad n−1 to n+1 with the ±1 sum unchanged. It is locked to the
>   pad pitch, fixed in geometry per board, and its size is set by the cloud width (gas, drift field). Pre-June builds
>   (det0, det1, det3 May on the same FEU) show none.
> - **Excluded:** code/clustering, electronics after the input, connector or linear channel mixing, copper layout,
>   copy/Y→X transfer, track angle, gas flow, charging transients (flat with gain ×6 and over hours), gap conduction as the
>   local cause, and strip registration in every form (film pitch 761 µm ≠ 780: §14–15).
>   Pillar moiré is also excluded (§16 B), as are fast-equalising or graded strips (§10).
> - **Not decidable from archive data:** attractor vs displacement (needs a point source across one pad, §16 A); surface
>   charge on the fresh June bulks; the bulk process (mesh, lamination).
> - **Handled in the analysis:** `wft.xasym` (nTof_x17) corrects det2 and det3 June-15 positions with the measured map
>   × per-run scale (K = −0.77 ± 0.13 vs M3), up to ±70 µm, with the resolution unchanged. For the paper: quote it as an
>   empirically corrected, board-specific systematic of unknown origin.
> - **Side results worth keeping:** the sim's strip imprint on sharing is ≥ 5–10× too strong (§15). Degraded nights in
>   the bottom bench slot (det2 6-17, det3 6-23) should be excluded from timing/sharing studies (§13). Cosmic sharing and
>   timing comparisons need M3 angles and matched pulse length (§11–12).

## 1. The even term: the exclusion does not hold (corrected the same evening; `even/`, `loop/`)
**Correction.** The first version of this section (and audit §3.1) said the even term retires the attractor family. It does not:
both compared the sharing at large |a1| with the sharing at delta = 0 *inside the same attractor*, not with an unpulled board.
- **Toy loop** (`loop/toy_loop.py`, the audit toy with a no-pull baseline over a full period of delta): a1(delta) is zero at
  delta = 0 (attractor over the pad centre: cluster narrowest, Δs1 −0.1 … −0.5) and at P/2 (over the boundary: widest,
  Δs1 ≈ 0 … +0.2). Where |a1| ≥ 0.1, Δs1 vs no pull spans negative to ~0, e.g. σ 450 µm, f 0.2: a1 up to 0.29 with Δs1
  −0.23 … −0.02. So "sharing unchanged at a1 0.14" (same PCB, below) is allowed for a pull at offsets between the a1 maximum
  and P/2, and the det2 slope of s1 vs |a1| depends on which zero crossings its cells sit at.
- **Sim arms** (`even/sim_even.py` → `sim_even.json`, 25 arms): E/O = 1.2–2.5 is the within-attractor contrast
  s1(150–350 µm) − s1(< 100 µm), the same kind of comparison as the det2 cell regression. Not an exclusion by itself.
- **Same PCB** (`even/same_pcb.py`): det3 May vs June-15 X sharing at matched Y share equal to ±0.02 over 7 bins while a1 goes
  0 → 0.14. Consistent with no pull, or with a pull sampled around the a1 maximum (board average of a loop ≈ 0).
- **Loop signature in the data** (`loop/det2_crossings_np.py`, residual s1X − F(s1Y) per band, F = board's own binned
  relation): an attractor whose offset sweeps across a board predicts a1 ∝ sin φ and Δs1 ∝ −cos φ (quadrature).
  - det3 June-15 by x: a1 +0.09 → +0.21 → +0.09 while the residual goes +0.08 → 0.01 (at the a1 maximum) → −0.11.
  - det2 by y: residual +0.08 at its rising a1 zero crossing, ≈ 0 near the extrema, −0.04 … −0.08 at the falling crossing.
  - det4 by x: +0.08 / +0.05 / −0.19 with a1 0.03 / 0.11 / 0.03.
  - **But the quiet same-PCB control has residual structure of the same size**: det3 May by x −0.15 / +0.13 in adjacent bands
    with a1 ≈ 0 (bulk-local, not PCB or electronics: June-15 doesn't repeat it). So the loop is suggestive, not evidence.
- **Shape of the transfer** (`even/det2_profile.py`, `even/antisym.py`): per unit a1 on det2, −0.54 / +0.47 at ∓1, −0.08 / +0.04
  at ∓2, ~0 at ∓3; det3 June-15 the same shape. A fixed linear channel operator fails: a nearest-neighbour antisymmetric
  coupling puts ~40 % at ±2, a copy gives n−1 no loss. Position-level mechanisms (where the charge lands) are favoured; an
  attractor is one of them.
- **Reading:** the even term doesn't discriminate at the current level because bulk-local sharing structure (±0.1) is as large
  as the attractor's loop. Registration is neither excluded nor supported by it. The remaining problem for the strip
  attractor is still its size in the full sim (×2–5 short) and its physics (the across-strip pull must be fast without fast
  along-strip spreading, which the Y view forbids); an electrostatic pull (charged gaps focusing avalanche electrons onto the
  strips: prompt, X-only, gain-independent once saturated) is a candidate the sim hasn't tried in that form.

## 2. Time, gain and the session jumps (`time/time_a1.py` → `time_a1_det3.json`)
- On the direct a1 (not the copy estimator, which misreads low-amplitude runs: the 6-23 early runs "0.035/0.057" are
  +0.06 ± 0.05 / +0.16 ± 0.02 on a1, consistent with the night's 0.19), every det3 June-15 session falls on one curve in the
  median Y share: 0.19–0.20 at 0.5, 0.16 at 0.56–0.65, 0.14–0.15 at 0.75, 0.07–0.11 at 1.0.
- Flat with gain at fixed width: 6-23 resist 525 → 465 V (pulse ×6 smaller), a1 0.15–0.21 throughout; 6-22 likewise.
- Flat over hours: 6-22's 8 h scan, 6-27 afternoon → overnight. No charging transient at the survey's resolution (≤ 2 files
  per sub-run; within-run splits agree).
- Charging-up would scale with deposited charge; the data scale with cloud width only.

## 3. 6-19/20 was det2, mislabelled (`s619/`)
- The "det3 FEU 7" 6-19 data (a1 0.03, all 8 chips lit) has det2's readout-chain noise pattern (r = 0.957 with det2 X on
  6-22) and not det3's on the same FEU 7 slot on 6-17 (`fingerprint619.py`). The pattern follows the chain + board, not the
  FEU slot (`fp_validate.py`: same board, other FEU, r ≈ 0; different boards median 0.04).
- Board properties agree (`board_props.py`): FEU 7 lights all 8 chips and reads a1 +0.026 like det2; det3's X readout on
  6-17 lit only chips 0–3, and on 6-19 that 4-chip readout is the FEU 3 file (372 events, a1 +0.077 ± ~0.03, s1 0.75).
- So the one falsifier of "fixed map × cloud width" is a labelling error. Real det3 on 6-19 is low-statistics and ~2σ low.
  The raw_daq_data HV scan + long run could still be decoded for more FEU 3 events.

## 4. A strip pull reproduces the transfer shape at the data's operating point (`loop/toy_shape.py`)
- In the attractor toy, the points where a1 = 0.10–0.20 with |Δs1| ≤ 0.03 vs no pull (the det3 June-15 vs May situation) have
  ±2 odd / ±1 odd = 0.01–0.14 (σ 450 µm: 0.10–0.14) and a small negative ±2 even part (−0.03 … −0.07 per a1). det2: 0.12 and −0.07.
- Representative point (30 % of the charge pulled onto lines 300 µm off the pad centres, σ 450 µm, 200 µm induction): per unit a1
  −0.09 / −0.49 / +0.51 / +0.01 at k = −2 / −1 / +1 / +2, against det2's −0.08 / −0.54 / +0.47 / +0.04; a1 0.16, Δs1 +0.003.
- **Caveat (found next, §5):** this toy pulls a fraction of the WHOLE cloud to the line nearest the cloud centre, a cloud-level
  (non-local) pull that a linear detector can't make. The physical, per-electron version is far weaker unless the electron
  cloud is narrow; see §5. The full resistive-spreading sim's effective pull is much weaker; the
  open question is the physics of a prompt pull that strong (electrostatic focusing by charged gaps is the candidate).

## 5. What a physical pull needs (`loop/toy_local.py`, `toy_local_narrow.py`, `toy_funnel*.py`)
- A linear detector responds electron by electron, so any pull must be per-electron (each electron moved by where it lands).
  Per-electron pulls with σ 300–450 µm Gaussian clouds and 100–200 µm induction give a1 ≤ 0.04–0.07 at |Δs1| ≤ 0.03.
- **Electrostatics of charged gaps:** insulating gaps saturate at σ = ε0E0 ≈ 3.5 nC/cm² (39 kV/cm), after which no field line
  ends on a gap and every gap electron lands on the nearer strip edge. With 540–700 µm strips this funnel alone gives a1 ≈ 0 (each
  gap feeds both its edges); with spreading across a wide strip it widens the cluster (Δs1 +0.2–0.4).
- **The regime that works:** the observed sharing fixes only cloud width ⊗ induction. With a narrow electron cloud
  (σ 100–200 µm) and wide induction (300–350 µm; no-pull s1 0.5–0.67, in the data's range), the saturated funnel onto narrow
  strips gives at |Δs1| ≤ 0.03: 100 µm strips a1 0.13–0.24, 200 µm 0.11–0.22, 300 µm 0.07–0.18, 400 µm 0.03–0.10 (≈ 0 at 540).
  Per-electron pulls onto narrow lines behave the same (f 0.3–0.6: a1 0.1–0.2).
- Why a narrow cloud is plausible: a vertical track's electrons are a depth mixture (30 mm gap, each primary diffused by its own
  depth), whose pitch-scale Fourier content is ~10× that of a Gaussian of the same rms; attachment in the ~1 % H2O gas at low
  drift field removes deep electrons, which is why the Y share narrows at low drift field (0.98 → 0.56, 1100 → 100 V) as a1 rises.
- **Prediction:** the June prints have narrow strips (≲ 300 µm) and wide gaps at a 780 µm pitch; the May prints wider strips.
  A photo decides it. Mechanism is prompt, X-only, gain-independent (saturated), the same over both pad types, bigger for
  narrow clouds.
- **Full-sim test running:** X kernels with 190 / 290 µm strips (condor 4526243), then paired arms w190, w190f1, w290, w290f1
  (`narrow_chain.sh`; funnel width matched with the new `--gap-funnel-width-um`). Note the earlier w690f1 arms funnelled onto
  550 µm edges (the funnel used the production width regardless of the kernel's); fixed by the new option.

## 6. Full-sim narrow-strip test: fails (`paired_odd_narrow.json`, 2026-10-21 19:50)
- Paired arms vs glg0 (36 angle/seed pairs each, condor 4526326; hybrid X kernels 190 / 290 µm strips, 5 MΩ/sq; funnel
  width matched). Odd amplitude O (all / narrow half), ratio to glg0, and X sharing s1 (glg0 0.760):

  | arm      | O all  | ratio | O narrow | ratio | s1    |
  |----------|--------|-------|----------|-------|-------|
  | glg0     | +0.053 | 1     | +0.068   | 1     | 0.760 |
  | w190     | +0.011 | 0.21  | +0.022   | 0.33  | 0.715 |
  | w190f1   | +0.031 | 0.59  | +0.043   | 0.63  | 0.664 |
  | w290     | +0.028 | 0.52  | +0.035   | 0.51  | 0.728 |
  | w290f1   | +0.049 | 0.92  | +0.062   | 0.92  | 0.705 |

  (paired diff errors ±0.004–0.005.) Pass needed ×2.5–5 with no sharing change; every arm is BELOW the 550 µm control,
  and the funnel arms also narrow the sharing (Δs1 −0.05 … −0.10).
- In the full sim the odd amplitude grows with strip width (190 < 290 < 550; funnel adds ~+0.02–0.025 at each width), the
  opposite of the 1-D toy (§5). The sim carries the real depth mixture of a track's electrons (Stage A clusters), so the
  §5 "narrow cloud" regime is not what the sim's clouds look like at the pitch scale, or the toy's induction is not the
  resistive kernel's. Either way the narrow-print prediction is not supported; a strip photo is no longer the decisive
  next step for this branch.
- Y view and the even term were not scored (the odd amplitude already fails).

## 7. Skewed induction: the resistive version is already simulated; ion return paths closed (`skew/`, 2026-10-21 ~21:00)
- **The resistive-strip version of route 9 is not a new test.** The W2 X box is the 31.2 mm superperiod (`kernels.pad_x`
  folds into `C.SUPERPERIOD_M`): 39 strips at 800 µm over 40 pads at 780 µm, so every production and hybrid kernel already
  carries offset resistive strips at every δ with the full time-dependent (Riegler) weighting physics. glg0's O = +0.053 IS
  the skewed-induction + attraction answer for 550 µm strips at 5 MΩ/sq (per-δ: `r5/kernel_delta*.json`).
- **What the sim cannot do, tested in a 2-D toy (`skew/ion_path_toy.py`):** with a saturated funnel the avalanche ions
  drift back along their electron's field line and reach the mesh above where it came from, while the digitizer sends
  them straight up from the strip edge with one shared ion time profile. Integrated charge is path-independent (mesh
  ψ = 0); a1 is an in-phase projection, so the path could matter. Exact layered weighting potentials over the
  superperiod, the sim's DreamShaper, the data's α projection, 20 k clouds per point (O error ≈ ±0.002).
  - ESL transparent: |O| ≤ 0.005 in every case (no funnel, funnel with straight ions, funnel with return paths),
    σ 100–450 µm. (The 200-event test's ±0.05 was noise.)
  - ESL strips floating (`skew/float_psi.py`, zero net charge per strip): the return paths reduce the funnel's |O| by
    5–10 % (σ 100: −0.221 → −0.204; σ 300: −0.106 → −0.094). **Closed: ion paths do not add a skew; they slightly undo
    the funnel's attraction.**
- **The floating-strip limit itself** (`ion_path_toy_float.json`), no funnel / funnel:

  | σ (µm) | O | O funnel | ±2/±1 | s1 |
  |---|---|---|---|---|
  | 100 | −0.160 | −0.221 | 0.00 / 0.02 | 0.37 |
  | 200 | −0.085 | −0.148 | 0.05 / 0.09 | 0.49 |
  | 300 | −0.062 | −0.106 | 0.18 / 0.24 | 0.63 |
  | 450 | −0.025 | −0.052 | 0.76 / 0.71 | 0.88 |

  - It SHRINKS with cloud width (the data's direction), unlike route 9's 3-D `bus_float` + `fwd_parity` note ("growing
    with σ"); the difference is unexplained (2-D full-column X pads here vs the 3-D comb there, and a different estimator).
  - ±2/±1 reaches the data's 1/8–1/4 at σ 250–330 µm.
  - But at the full sim's sharing (s1 ≈ 0.76, σ ≈ 370 µm) O ≈ 0.04, the full sim's own 0.053: **the full sim is already at
    the conducting-strip limit.** At the data's sharing no strip-induction variant reaches ×2.5–5; it would need a cloud
    narrower than the sim's with the same sharing, i.e. wide late spreading after the strip has fixed the centroid (the
    §5 narrow-cloud regime again, which §6 showed the sim does not have).
- Sign: the toy's O is negative in the +x / sim_delta convention; magnitudes are what compare (the data's δ is unknown).

## 8. Prompt vs in-phase sharing, data vs sim (`prompt/prompt_share.py`, 2026-10-21 night)
- r(f) = (W₊₁ + W₋₁)/W_c at the central's 25/50/75 % rising crossings, its peak and 50 % falling (ratio of sums, bootstrap
  errors), in bins of in-phase s1. Data `d3jun/d2/d3may_x.npz`, sim glg0 (all 36 arms).
- **All events are dominated by x-inclination.** Data |t(n+1) − t(n−1)| median 134–199 ns vs the sim's 69 ns (the arms are
  th00 + thy only, no x tilt): inclined tracks give one neighbour early and the other late, so the data's neighbour sum is
  wider in time than the central at both ends. Any data/sim timing or sharing comparison must cut on it.
- Near-vertical (`SEL=vert DTN_MAX=80 FW_PCT=25`: |Δt_nb| < 80 ns, central FWHM above its 25th percentile; 380–790 data
  events per board; `prompt_share_vert_80_25.json`), r@25 % vs sim at the same s1:

  | s1 | sim | det3 May | det2 | det3 June-15 |
  |---|---|---|---|---|
  | 0.38 | 0.12 | 0.16 ± 0.02 | 0.28 ± 0.09 | 0.36 ± 0.02 |
  | 0.52 | 0.24 | 0.23 ± 0.02 | 0.23 ± 0.06 | 0.56 ± 0.03 |
  | 0.68 | 0.50 | 0.40 ± 0.03 | 0.34 ± 0.05 | 0.73 ± 0.05 |
  | 0.82 | 0.72 | 0.75 ± 0.08 | 0.58 ± 0.06 | 0.81 ± 0.07 |
  | 0.99 | 0.93 | 0.87 ± 0.06 | 0.62 ± 0.06 | 0.79 ± 0.10 |

  - det3 May (no asymmetry) matches the sim: the method is sound.
  - det2 has the strip routes' regime: prompt sharing narrower than the sim at s1 ≥ 0.68 (by 0.15–0.3), late wider (fall50
    1.12–1.36 vs 0.80–0.85).
  - det3 June-15, the board with the largest asymmetry, has the opposite: prompt sharing wider than the sim by 6–14σ at
    s1 ≤ 0.68, and nearly flat through the pulse (s1 0.37: 0.36 / 0.34 / 0.34 / 0.35 / 0.46 from 25 % rise to 50 % fall),
    with less late content than the sim. Its pulses are also the shortest (FWHM median 318 ns vs 400 det2/May, 598 sim).
    Not neighbour crosstalk on its FEU: injection nearest-neighbour correlation excess 0.08 (det3 May 0.11).
- **Verdict:** the narrow-prompt / late-spreading regime is not common to the asymmetric boards, so it cannot be what
  enables the asymmetry; strip routes that need it fail on det3 June. New fingerprint: the det3 June bulk spreads its X
  charge wide BEFORE the peak (same chamber as det3 May, different bulk), like a fast (low-ρ_s) X spreading; uniform low
  ρ_s failed the Y view (round 8), so this would have to be X-only.
- **No sim arm makes it** (`prompt_share_vert_arms.json`; SIMS=glax10,glax3,glax10w690f1,glr05g0,glr2g0,glw690f1,glg0.1):
  at s1 0.37 / 0.52 det3 June r@25 % = 0.36 / 0.56 vs 0.10–0.17 / 0.14–0.34 across anisotropic strips (σ_xx = 3, 10 σ_yy,
  with 690 µm + funnel), uniform 0.5 and 2 MΩ/sq, 690 µm + funnel and the 10 % gap leak. Every arm's r(f) rises through the
  pulse at low s1; det3 June's is flat.

## 9. det3 June's flat X sharing is response, not coupling; it looks like fast-equalising strips (`prompt/coupling_checks.py`)
Near-vertical cut (|Δt_nb| < 80 ns, FWHM ≥ its 25th pct), `coupling_checks.json`:
- **Rise profile, s1 0.2–0.45** (r = (W₊₁+W₋₁)/W_c at 5/10/15/25/50/75 % rise, peak, 75/50 % fall):
  det3 June X 0.36 / 0.34 / 0.33 / 0.31 / 0.30 / 0.30 / 0.31 / 0.35 / 0.41 (flat from the onset, little late growth);
  det3 May X 0.17 / 0.16 / 0.15 / 0.15 / 0.18 / 0.20 / 0.26 / 0.41 / 0.60; sim glg0 0.09 / 0.10 / … / 0.31 / 0.54 / 0.78.
  At equal in-phase sharing, det3 June's X sharing is all prompt; det3 May's (same chamber, other bulk) and the sim's grow late.
- **s1 floor:** det3 June X p1/p5 = 0.125/0.19, 6 % of events below 0.2 (det3 May 0.04/0.09, 12 %). A uniform pad-to-pad
  coupling is therefore ≤ ~0.06 per neighbour, not the ~0.15 the flat level would need: the flat sharing scales with the
  event, so it is detector response, not crosstalk (and the FEU noise/injection correlations were not elevated, §8).
- **Every det3 June session** with statistics (mesh 465–525 V, drift 100–1000 V, 6-22 / 6-23 / 6-27) has r10 ≈ r25
  ≈ 0.26–0.40 in the s1 0.2–0.45 bin: a stable property of the bulk. Y view: det3 June and det3 May alike (flat-ish early).
- **Interpretation (hypothesis):** a time-flat neighbour shape is what strips that equalise across their width before the
  first samples give: the floating-strip limit of §7 (instant, so r(f) flat by construction). That limit also shrinks with
  cloud width and has data-like ±2/±1, and its size tracks det3 June's per-session survey `a`:
  data (s1 p50 → a) ≈ (0.38 → 0.19–0.21), (0.6 → 0.12–0.15), (0.8 → 0.07–0.10); toy floating (0.37 → 0.16), (0.63 → 0.06),
  (0.88 → 0.03); floating + funnel (0.43 → 0.22), (0.55 → 0.15), (0.68 → 0.11), (0.91 → 0.05). (`a` is the survey's board
  estimator, not the toy's sgn(δ)-weighted O, and the toy is 2-D: suggestive, not a fit.) The sim's 5 MΩ/sq strips
  spread slowly (late-growing r(f), O ≈ 0.05), like det3 May. With audit fact 7 (June builds conduct across their gaps), a
  lower-resistivity June print is a consistent story.
- **The test:** a full-sim arm whose strips equalise across their width in ≪ 60 ns while keeping the Y view: an
  anisotropic sheet far beyond round 8's σ_xx = 10 σ_yy (glax10 still has rising r(f): r25 0.14 at s1 0.38), e.g. σ_xx
  = 100 σ_yy, with and without the funnel. Pass: flat r(f) like det3 June, O ×2.5–5 of glg0, Y view intact.

## 10. Fast-equalising strips fail in the full sim; a strip resistivity gradient does nothing; §9's toy argument was flawed (2026-10-22 ~01:00)
- **σ_xx = 100 σ_yy** (condor 4526340 kernel, 4526745 arms; `paired_odd_ax100.json`, `prompt/prompt_share_vert_ax100.json`):
  glax100 vs glg0 O ×1.04 (diff +0.002 ± 0.002), narrow ×0.99, s1 unchanged; glax100f1 ×1.41 / narrow ×1.71. Identical to
  glax10 (×1.06): across-width equalisation was already fast enough at ×10 and is not what limits the sim. r(f) still rises
  (s1 0.38: 0.14 at 25 % rise → 0.33 peak). Fails size and shape.
- **§9's interpretation was flawed:** the 2-D toys deposit every electron at t = 0, so a static (floating) response is flat in
  time by construction. In the full sim electrons arrive over the drift time, later ones from deeper and wider, and the
  sharing grows through the pulse whatever the strips do.
- **Where the sim's growth comes from, and what the data show instead** (near-vertical, s1 0.2–0.45; r at 5 % rise / 25 % /
  peak / 50 % fall): sim X 0.08 / 0.10 / 0.29 / 0.82, sim Y (th00) 0.05 / 0.10 / 0.25 / 0.89; det3 May X 0.17 / 0.15 / 0.26 /
  0.60, det3 May Y 0.23 / 0.20 / 0.25 / 0.63, det3 June Y 0.20 / 0.22 / 0.29 / 0.57, det3 June X 0.36 / 0.31 / 0.31 / 0.41.
  - General data/sim mismatch, both views, every board: the data's early sharing is flat to the onset, the sim's rises
    2–3× before the peak (the sim's early clouds too narrow, or its width too dependent on arrival time / drift depth).
  - Specific to det3 June X (the asymmetric board and view): late growth suppressed (peak → fall +0.10, vs det3 May X +0.34
    and det3 June's own Y +0.28) on top of a higher early level. Less late X spreading, not faster.
- **Resistivity gradient across the strip (Dylan's idea; `skew/grad_strip_toy.py`, `grad_strip_toy.json`):** 1-D RC
  spreading across a 550 µm strip with σ(x) = σ̄ (1 + g x/(w/2)), insulating gaps, same weighting / shaper / α as the toys,
  12 k clouds per point. g = 0.9 (19:1 across the strip) vs g = 0: |ΔA| ≤ 0.011 ± 0.006, |ΔO| ≤ 0.012, r(f) unchanged, at
  5 MΩ/sq and ×100, σ 150/300, with and without the funnel (toy floor ~0.01–0.02 from the asymmetric δ set). A strip settles
  to one potential whatever its profile, so only the transient acts, and it is < 1/10 of the data. Closed.

## 11. The sim's "too narrow early clouds" was a selection mismatch; the data carry partial-column pulses the sim lacks (2026-10-22)
Scripts and outputs: `../2026-10-22/cloud/` (README in each docstring). Condor 4526808 (cloud arms) and 4526809 (x-tilt arms),
`run_cloud_job.sh`; digitizer options `--diff-t-scale` and `--x-tilt-deg` (default-off, bit-identical: `cg0chk` = glg0 npz).
- **The §8–10 near-vertical cut compared different populations.** FWHM ≥ the set's own 25th percentile keeps short pulses
  in the data: det3 May X |dt_nb| < 30 ns has median FWHM 423 ns vs the vertical sim's 590 ns. In absolute FWHM bins
  (`fwhm_bins.py`) det3 May X matches glg0 at the sim's pulse lengths (s1 0.45–0.7, FWHM 450–550: r05 0.33 ± 0.09 /
  0.39, f50 0.92 / 0.95; 550–650: 0.21 ± 0.06 / 0.33, f50 1.00 / 0.95); early/peak climbs to ~1–2 only below 350–450 ns.
- **The short pulses are partial drift columns, not small tilts** (`short_pulses.py`): det3 May X/Y: onset ~4 samples
  (~240 ns, ~9 mm of drift) later than long pulses, the same 50 % fall, amplitude −25 % (top of the column missing);
  det3 June-15 (6-23, 600 V drift): normal onset, fall 12.6 vs 20.6 samples (bottom missing). Fraction of |dt_nb| < 80:
  det3 May 29 % X / 43 % Y, det3 June 62 / 84 %, sim 1–4 %. Sheared th00 at 1/2/3/5° and Stage A thx05/thx10
  (`mix_score.py`) almost never pass |dt_nb| < 80 (median 120–270 ns) and those that do have LOWER early sharing
  (tilt 2°: r05 0.03); a FWHM-matched tilt mixture does not reproduce the data's profile on any board.
- **Cloud-width arms vs det3 May X in matched-FWHM cells** (`arm_chi2.py`, shape χ² of r05, r25, f50 over the peak, 6 cells
  common to all arms, 18 dof): glg0 23.9, σ0 400 µm 17.5, feedback spread 400 µm 19.0, **dry-gas D_T 86**, no drift
  diffusion + σ0 400 / 250 µm: 57 / 565. The time profile excludes the dry-gas D_T (the board's "widens like dry gas"
  question) and depth-independent clouds; σ0 / feedback spread are unconstrained at this statistics (26–48 events per
  data cell). det3 May Y has too few long pulses for a matched comparison (sim Y pulses are also shorter than X: 521 vs 592 ns).
- **det3 June's reference set is the 6-23 session at drift 600 V** (`d3jun_x/y` = 6-23 long_run); det3 May is 900 V,
  the sim 1000 V. The §8–10 det3 June vs sim timing comparisons mixed drift fields and the short-pulse fraction.
- **det3 June X late growth, per session** (`late_xy.py`, G = r(f50)/r(peak) on each session's longest pulses, X/Y
  within a session): det3 May 0.64–0.81 (≈ 0.72), det3 June 1000 V 0.51–0.68, 600 V 0.47–0.55, 100 V 0.46 ± 0.07, det2
  0.50–0.61, vertical sim 0.56–0.60. det3 May is the high one; the sim sits with the asymmetric boards, so "suppressed
  late X growth" is not a clean det3 June fingerprint (weak drift-field trend within det3 June, ~2σ).
- **Consequence:** compare data and sim timing only at matched absolute FWHM (and drift field). The open item is what
  makes the partial-column pulses (out-of-time tracks, a dead/low-field layer near the mesh or edge, attachment at low
  drift field?), and whether any det3 June X timing feature survives once they are removed.

## 12. The partial columns: inclined tracks in May, a degraded session in June; clean det3 June X timing = sim (2026-10-22, dylan-Yoga)
Scripts, logs and JSON: `../2026-10-22/partial/` (docstrings). M3 reference tracks joined to the raw npz by decoded file number
and eventId (`m3lib.py`, vectorised; Chi2X, Chi2Y < 5, single good track). The view X <-> M3 y mapping holds in May as well as
June (chip medians, `diag.py`), whatever the May run_config's rotation says.
- **det3 May: the short pulses are tracks inclined across the pads** (`partial_m3.py`). In the |dt_nb| < 80 sample, FWHM < 350 ns
  pulses have M3 |th_meas| 6.3 deg (p25-p75 2.6-9.5), 350-450 ns 2.5 deg, >= 450 ns 1.3 deg; the |dt_nb| cut does not select
  vertical tracks (P(|dt_nb| < 80) is 0.41 at < 2 deg but 0.37 again at 10-20 deg). Among M3-vertical tracks (|th_meas| < 2 deg)
  only 11 % (X) / 24 % (Y) are short. The 9-pad column end is sharp (p10-p90 18-21 samples). Nothing anomalous: a selection effect.
- **det3 June 6-23 (the d3jun reference of §8-11, every 600 V sub-run) is a degraded session** (`session_profile.py`,
  `event_ends.py`, `trunc_map.py`, `m3_match.py`, `xy_timing.py`, `det4_timing.py`). Per M3-vertical muon the drift column
  arrives as a ~0.5 us burst at a random depth: 9-pad 30 % onset p10/50/90 = 4/7/15 samples (6-27: 6/7/10), end flat from 9
  to 31 (6-27: sharp peak at 19-20), late-ending events carry little early charge. Checked and excluded as the cause:
  - other particles / out-of-time tracks: 95 % have the M3 track on the hit chip (same as full columns), M3 multiplicity flat;
  - trigger timing: det4 in the same events (FEU 6, z 702) has its own onsets, r = 0.04 with det3's;
  - FEU / DAQ: X and Y (FEU 3 and 4) agree event by event (onset r 0.83, peak 0.87); no dropped-sample (-pedestal) floors;
  - position, angle, time in the run: truncated fraction 0.17-0.30 in every board quartile, angle bin and run quarter;
  - drift field: 6-25 at 500 V and the 6-27 scan at 500-1100 V have sharp column ends; HV readback normal (drift 600.0 V,
    resist 494.9 V at 0.62 uA vs ~1.1 uA in other sessions).
  The 9-pad amplitude of vertical tracks is 4-5x below the other sessions (922 vs 4261 ADC on 6-27 at 490 V) and nearly flat
  over the 465-525 V resist scan (x1.5, vs x8 for 425-495 V on 6-27); alpha+1 0.08-0.2 vs 0.3-0.47 elsewhere (copy_survey).
  Mechanism not identified. A gain that does not follow the resist supply points to the amplification side (a resistive layer
  charging or poorly connected) rather than the gas; electron loss in the drift (attachment) cannot cut columns at random
  depths and the mean 9-pad profile only sags ~30 % over 0.7 us. 6-22 (1000 V, night before) is intermediate: slow, sagging
  columns ending past the window, 23-37 % short.
- **Drift field in clean sessions** (6-27 scan, M3-vertical, X): short fraction 0.50 / 0.38 / 0.29 / 0.16 / 0.09 / 0.04 at
  100 / 300 / 500 / 700 / 900 / 1100 V; at <= 500 V the column ends past the 1.92 us window, so the FWHM is not a length there.
- **Step 2: det3 June X timing re-scored on clean sessions at the sim's field** (`rescore.py`, `rescore_chi2.py`): 6-27
  long_run + 6-27 overnight sanity run (490 V resist, 1000 V drift = sim), same absolute FWHM x s1 cells as `cloud/fwhm_bins.py`,
  chi2 over r(5 %), r(25 %), r(peak), r(50 % fall) vs sim glg0:
  | set (|dt_nb| < 80) | chi2 / cells x 4 | early/peak | late/peak |
  |---|---|---|---|
  | det3 June 6-27, 1000 V | 34 / 16 | 0.78 | 2.02 |
  | det3 June 6-23, 600 V (old ref) | 639 / 24 | 1.51 | 1.34 |
  | det3 May, 900 V | 121 / 36 | 0.83 | 1.76 |
  | sim glg0 | - | 0.58 | 1.87 |
  With M3 |th_meas| < 2 deg vs sim th00: June 44 / 16 (early/pk 1.24, late/pk 1.84), May 77 / 28 (1.59, 1.86), sim (0.73, 1.86).
  Clean det3 June X is as sim-like as det3 May (closer, in fact). Its late growth is not suppressed, and its early sharing sits
  above the sim by the same amount as det3 May's. **§8-10's det3 June fingerprint ("prompt-wide, flat in time, suppressed late X
  growth") is the 6-23 session, not the June bulk.** §8's det2 regime and the per-session statements of §9/§11 (late_xy G
  values) used the |dt_nb| / FW_PCT cuts and should be read with this in mind. The asymmetry itself is in the clean sessions
  (copy_survey a ≈ 0.07-0.11 on 6-27; direct a1 per §2), so nothing here removes it.
- **Consequence for the timing route:** with clean data at the sim's field, the det3 June X timing carries no June-specific
  feature at the present statistics. The early-sharing excess over the sim (early/peak ~0.8 vs 0.6 with |dt_nb|, larger with M3)
  is common to both det3 bulks. Timing no longer discriminates the asymmetry mechanisms; the remaining discriminators are the
  strip photo / mask and the detector tests.

## 13. Degraded nights recur in the bottom slot; det2's clean timing is sim-like too (2026-10-22, dylan-Yoga)
Scripts, logs and JSON: `../2026-10-22/partial/` (`slot_table.py`, `scan617.py`, `det2_rescore.py`, `board_vs_board.py`).
- **Every detector-session with M3 tracks** (`slot_table.py`, M3-vertical tracks, long/longer runs). Degraded (9-pad amplitude
  ~4x low, columns cut before sample 14 in 13-41 %, s1 0.29-0.46): **det2 on 6-17** (s001) and **det3 on 6-23** (s052, s054).
  Both boards sat in the bottom slot (z 232) on drift 0:7 / resist 3:3. The same slot and channels were healthy for det3 on 6-22
  (slower columns, A9 3897), det3 on 6-25 (4911) and det6 on 6-26 (drift 0:6; 3156-4387), and det3 May (5-6, bottom) is healthy.
  Every top-slot board is healthy (A9 3300-4800, <= 9 % cut short). So it is a per-night condition of the bottom-slot board,
  not the slot or the HV channel as such. (Bottom-slot boards have lower s1 in general, 0.34-0.86 vs 0.79-1.03 on top; not followed up.)
- **6-17 resist scan** (`scan617.py`, one file per sub-run extracted to `~/x17/nb_asym_raw/scan617/`, 11 MB): det2 (FEU 3,
  bottom) A9 499 -> 1304 over 450 -> 510 V (x2.6; healthy boards ~x6 per 60 V), cut-short 11-26 %, s1 0.24-0.29 at every
  voltage. Same signature as 6-23 (x1.5 over 465 -> 525 V). The 6-17 top board (FEU 7) passes too few isolated events (13-128 per
  file) to serve as a control. No hv_monitor.csv exists for 6-17.
- Cause still open. A resistive layer not following its supply (bad contact / floating at the bottom slot on those nights) fits
  the gain that ignores the resist HV and could cut columns by charging within an event; nothing here tests it. Next check: the
  bench logbook (cabling, connector or gas changes on 6-17 and 6-23).
- **det2's §8 regime re-scored** (`det2_rescore.py`): det2's §8 data (d2 = 6-22 long_run) were from a healthy night (top slot,
  1000 V). With the §12 cells vs sim glg0: |dt_nb| < 80 chi2 56 / 20, r25/peak 0.61 (sim 0.60), late/peak 2.16 (1.87); M3 |th| < 2 deg:
  63 / 16, r25/pk 0.92 (0.72), late/pk 2.02 (1.86). det2 6-17 (degraded): 1292 / 28. Direct det2 - det3 June (6-27) over common cells
  (`board_vs_board.py`): r25/pk -0.16 +- 0.09 (|dt_nb|), -0.09 +- 0.11 (M3); late/pk +0.13 +- 0.14, +0.21 +- 0.10.
- **Consequence:** §8's contrast "det2 narrow-prompt / late-wide, det3 June wide-before-peak and flat" was mostly the degraded
  6-23 session. On healthy nights both asymmetric boards are near the sim, with at most a <= 2 sigma lean of det2 toward
  narrow-prompt / late-wide. Timing no longer constrains the strip routes either way; the strip photo / mask and the detector
  tests are the remaining discriminators.

## 14. The resistive-strip print film, photographed (2026-10-22, dylan-Yoga)
Dylan photographed the strip pattern printed on a transparency (phone macro shots with a steel ruler, 2026-10-22 11:05).
Raw photos: desktop Windows `Downloads/Photos-1-001.zip`; laptop `../2026-10-22/strip_photo/raw/` (git-ignored, 22 MB).
Scripts, logs, JSON: `../2026-10-22/strip_photo/` (`level.py`: level on the ruler edge; `measure.py`: cubic mm(x) from the mm
ticks, scale-vs-row from the strips' own pitch, strip edges at the local mid-level; `count.py`: ruler-free count, failed).
- **Pitch 760.7 µm** (p1, p2, p3, p5: 757.6 / 760.0 / 760.9 / 764.1; photo spread 2.3 µm; blurred p4 757.6). Systematic: lens
  distortion leaves the middle third of every frame ~10 µm below the outer thirds, so ±1 %. The ruler's height above the film
  does not bias it: the same pitch at 31 px/mm (p1) and 73-93 px/mm (slope 0.09 µm per px/mm), so parallax is <= 0.5 %.
  The ruler's two-band tilt estimate disagreed with the strips' own row gradient (barrel distortion, 5-mm tick indexing) and
  is reported only.
- **Shape: fill (dark / pitch) 0.694 ± 0.016**, dark 528 µm, clear 242 µm at this scale; the spec's 550 / 800 = 0.6875.
- **Regularity:** strip-to-strip placement jitter 6-10 µm; edge-to-edge width scatter 32-49 µm rms (includes edge noise);
  gap ends rounded; one scratched patch (p3).
- **Ruler-free count across the film** (overview photo, phase unwrapping; over the 399.4 mm active width 499 strips at 800 µm,
  512 at 780, 525 at 761): column-to-column scatter ±20 (reflections, wrinkles), inconclusive.
- **Reading.** Whether this is 1:1 decides it:
  - 1:1 (the production film): the as-built pitch is ~761 µm, not 800. Against 780 µm pads it beats with period
    761 x 780 / 19 ≈ 31.2 mm, the same superperiod as the 800 µm design, with the registration drifting the other way per pad.
    The sim's superperiod structure stands; per-board registration maps would mirror.
  - A scaled print (95.1 % of the 800 µm design): the shape is exactly the spec and nothing changes.
  - Either way the film shows no print irregularity at the 10 µm level that could make a smooth, two-signed, board-scale field
    by itself; that would have to come from how the film was laid on each board (rotation, scale, offset).
- Open: what the transparency is (production screen film or a printout, and at what scale). A long ruler or tape along the
  full pattern width in one photo from >= 40 cm would give the total width, hence the strip count.

## 15. Consequences if the film is the true pattern (2026-10-22, dylan-Yoga)
**Assumption:** the photographed film (§14) is the pattern printed on the boards, at 1:1. Dylan believes it is and is
checking. Script and log: `../2026-10-22/film761/consequences.py` → `consequences.json`, `consequences.log`.

**A. Geometry.** Strips 760.7 µm against pads 780 µm: the strip offset under each pad column advances +19.3 µm per column
(the 800 µm design: −20 µm, the other way). The beat (moiré) period is 30.7 mm = 39.4 columns, about 13 beats across the
board. With the ±1 % pitch systematic it is 22–51 mm (f = 0.015–0.036 per column). 525 strips cover the 399.36 mm active
width (800 µm design: 499). A pitch of 780 × 39 / 40 = 760.5 µm (inside the error) closes exactly on a 30.42 mm box,
40 strips per 39 pads: the natural kernel box for a sim of this pattern.

**B. What strip registration can do on this geometry** (the full sim's a1(δ) and s1(δ), `r5/sim_delta.json`, laid onto the
512 columns at every starting offset):
| print pitch | beat harmonic a1 / s1 | max \|a1\| of a 64-column cell | board-mean a1 |
|---|---|---|---|
| 760.7 µm (film) | 0.074 / 0.127 | 0.025 | −0.010 |
| 800 µm (design, sim) | 0.074 / 0.127 | 0.026 | −0.010 |
| 780 µm (pad-locked) | 0 / 0 | 0.148 | −0.148 … +0.081 |
The sim's a1(δ) is odd and averages to ~0 over δ (event-weighted mean +0.000). Whenever the strips and pads have different
pitches, every offset recurs every ~39 columns, so registration can only make a ~30 mm ripple, never a board-scale field:
≤ 0.025 in any 64-column cell. The data's cells run 0.07–0.20 on det3 June-15 (map fit b = 0.137, A = 0.066, kx = −0.012
rad/column, a period of ~500 columns) and ±0.11 on det2. Only a pad-locked (780 µm) print could do it, which is why the audit
(§4.3 step 6, §4.4) named the pitch as the decisive measurement.

**C. The ripple the strips should leave is not in the data** (per-column first harmonic over f = 0.013–0.038, detrended,
permutation null of the column means):
| board, view | s1 max (p) | d1 max (p) | sim prediction s1 / d1 |
|---|---|---|---|
| det3 June-15 X | 0.0116 (0.05) | 0.0057 (0.98) | 0.127 / 0.074 |
| det2 X | 0.023 (0.16) | 0.018 (0.38) | |
| det3 May X / Y | 0.057 / 0.040 (0.01 / 0.01) | 0.021 / 0.015 (0.99 / 0.95) | |
det3 May's s1 peaks sit at f = 0.0155 (the 64-channel chip period) and appear in its Y control view too; they are not
the strip beat. det4/det6/det7 lack the per-column statistics. The data's strip imprint is ≥ 5× (det2) to ≥ 10× (det3 June)
below the sim's, in both sharing and asymmetry.

**Consequences (all under the assumption):**
1. **Strip registration is excluded as the cause of the asymmetry**, as an attractor or as a skewed response, since both
   are functions of δ: the field has the wrong spatial structure (board-scale, no 30 mm ripple), and the cell amplitude it
   could reach is ≤ 1/3–1/8 of the data's. The pad-locked escape is gone: every third of every photo reads 748–768 µm, and 780
   would need a 2.5 % scale error against a ±1 % estimate.
2. **The sim overstates the strips' imprint on charge sharing** by ≥ 5–10× (s1 ripple 0.127 predicted, ≤ 0.012–0.023
   seen), on every board with the statistics, det3 May included. This is the audit's row 3 tension, now without its escape.
   Whatever the strips do in the sim (resistivity, kernel treatment of the strip/gap contrast) is too visible; any
   sim-derived statement that leans on strip structure (registration size, funnel, anisotropic strips, narrow-print
   arms, §6–§10) is weakened accordingly.
3. **The sim's geometry is wrong in detail but not in kind:** a 760.5 µm print gives the same superperiod length
   (30.4 vs 31.2 mm), the same fill (0.694 vs 0.6875) and the opposite drift direction. Registration-averaged quantities
   change by a few % at most (strips and gaps 5 % narrower). Only per-column / per-offset predictions mirror. Rebuilding
   the kernels for 760.5 µm is worth it only to study the imprint discrepancy (2), not for the asymmetry.
4. **What survives for the asymmetry** is a mechanism that is pad-pitch locked or column-independent, X-only, smooth over
   the board with two signs, June bulks only, amplitude set by the cloud width. Strip-print routes (registration, offset
   strips, width/funnel/anisotropy levers, strip resistivity gradient) are out. Left from the audit's list: surface charge
   on the fresh June bulks (lamination, coverlay), something in the pad/via layer of the June PCBs, or the bulk process
   itself (mesh, pillars). These need the detector tests (§4.3 step 7: collimated scan across a pad, HV ramps/dwell, dry gas).
5. Unchanged: `wft.xasym` (data-driven correction), the per-session / timing results (§12–13).

If the film turns out to be a scaled printout rather than the production film, (1)–(2) still hold for the 800 µm design
(B: identical numbers); only a production pitch of exactly 780 µm would reopen registration.

## 16. Last checks before closing: a software pad scan and the pillar lattice (2026-10-23, dylan-Yoga)
Scripts, logs and JSON: `../2026-10-23/lastditch/` (docstrings). Per-event tables from the wft bench caches (raw windows +
M3 truth, `extract.py`; git-ignored `tables/`), production `events.parquet`, and the raw survey (`r5lib.ev`).

**A. Sub-pad scan with M3 (`subpad.py`): not feasible with tracks.** The idea was a collimated scan in software: a1 vs the
M3 sub-pad phase, strong-field vs reference cells of the same board (a flat difference = position-independent transfer,
the derivative shape = a displacement, a localised feature = an attractor).
- The M3 point has to be moved to the cluster plane: the max channel sits at ref_x + 12.6–13.8 mm × tan_x. Only
  |tan_x| < 0.03 is kept.
- Even then the charge centroid scatters **0.53 mm** (det3) / 0.62 (det2) about the M3 line. That is ionisation
  fluctuation along the track, not M3's 0.21 mm pointing, and at the 0.78 mm pitch it leaves no phase contrast.
- Sensitivity check fails. The reference cells' a1(φ) spans ≈ 0.13 peak to peak, while a symmetric response at the data's
  sharing (s1 ≈ 0.85) should give ≈ ±0.8 across a pad.
- The strong − reference difference is flat: det3 June c0 = −0.116 ± 0.023, χ² 2.5/7. det2: −0.136 ± 0.036, 8.5/7. That is
  only the cell-mean difference and carries no shape information.
- Distinguishing an attractor from a displacement needs a point-like source (⁵⁵Fe / X-ray). Tracks cannot do it.

> **Void since 2026-12-20:** this test used the 4.68 mm square grid, which is the wrong mask. The real pillars are on a triangular
> 4.5 mm grid (nTof_x17 `detector_rnd/pillars/`). Whether they contribute to the X asymmetry was not tested.

**B. Pillar lattice (`pillar.py`, `pillar_inject.py`): pillars are not the cause.** The pillars (Dynamask, Ø 0.6 mm on a
4.68 mm = 6-pad grid, `3498A_bulk.gbr`) are the one June-bulk structure laid out on the pad grid. A pillar film printed
~0.2 % off scale or a few mrad rotated would make a smooth two-signed moiré, X-only because Y is smeared along the strips.
The 10-19 "flat mod 6" check averaged column mod 6 over the whole board, which cancels a drifting phase, so it never
tested this.
- **Method:** 2-D Fourier power at the lattice fundamentals, Hann-windowed. Search: scale 0.975–1.025, rotation ±1.5°.
  Look-elsewhere null: the same search at off-lattice pitches (×0.86/0.90/1.10/1.14).
- **No lattice on any June board, in anything** (Z_max at the lattice vs the off-lattice maxima):

  | quantity | det3 June-15 | det2 | det4/6/7 |
  |---|---|---|---|
  | production occupancy | 5.3 vs 2.7–6.4 | 6.9 vs 4.2–6.1 | 3.6–5.2 vs ≤ 14.5 |
  | production charge | 8.1 vs 4.9–5.9 | 5.0 vs 4.7–5.6 | 5.0–9.4 vs ≤ 12.2 |
  | survey a1, 4 × 4 patches | 37.5 vs 49.0 | 31.1 vs 43.2 | |

  det3 May (control): a1 47.0 vs 76.9.
- **Sensitivity (pillars injected into the real events):**
  - A fully dead pillar footprint in charge would give Z 106 (det3) / 85 (det2); a 50 % dip is marginal (10.5 / 14.9).
  - A pillar-locked a1 with its sign flipping between patches, injected on 0.53 mm-smeared positions: patch field
    0.057 → Z 133 / 66; 0.071 → 245 / 107; 0.142 → 411 / 179.
  - The data's cells run 0.07–0.20, so a pillar-driven field of that size would have been seen at many times the null.
- **Only escape:** a pillar influence spread uniformly over the whole 4.68 mm cell. That has no lattice signature, so
  nothing would tie it to the pillars.

**Consequence:** the last archive-data routes are spent. Strips (§15), pillars (B), electronics, copper, coupling, charging
transients and gap conduction are excluded. Attractor vs displacement needs a point source on the detector, which isn't
available. **The study is closed** (Dylan, 2026-10-23). Stephan has not confirmed the strip film; the 761 µm photo is taken
as the production pattern.

## What this leaves
- The fingerprint (audit §4.1) gains: (2) the transfer is n−1 → n+1 direct, ±2 odd ≈ 12 % of ±1; (5) gain- and
  time-independent at fixed width; no session outlier. The even term is not a usable discriminator at the ±0.1 level.
- Excluded on top of the audit: a fixed linear channel operator (copy or antisymmetric coupling), charging-up.
- Open: what physical, position-level, sum-conserving mechanism moves charge from the n−1 pad to the n+1 pad, X-only (across the strips), with a smooth two-signed geometry per board, June bulks only, and an
  amplitude set by the cloud width.
- Strip-induction routes are now exhausted at the data's sharing (§6, §7): offset resistive strips are in the full sim and
  sit at the conducting-strip limit; ion return paths subtract; a lateral field from strips at different potentials would
  need ~kV between neighbours (E_z ≈ 33 V/µm) to tilt the ions by 0.1, implausible for cosmic-rate currents.
- Every strip route needs a cloud the strip pins while narrow, widened later; §8 tested it on archive data: det2 has that
  regime, det3 June-15 has the opposite (prompt-wide, flat in time). So no strip route covers both asymmetric boards.
  **Reopened by §12:** the det3 June-15 side of this came from the degraded 6-23 session; on clean 6-27 data det3 June X
  timing is sim-like, so the strip routes are no longer excluded by timing on det3 June (det2's regime should be re-checked
  the same way: M3 angles, its cleanest session).
  §13: done. det2's healthy-night timing is near the sim, ≤ 2σ from det3 June; the contrast is gone.
- Fingerprints (§8–10): det3 June X has a high, flat early sharing and suppressed late X growth, stable over all sessions,
  not a coupling. Fast-equalising strips (σ_xx = 100 σ_yy) and strip resistivity gradients are excluded (§10).
  **Withdrawn by §12:** that fingerprint is the degraded 6-23 session (the d3jun reference); clean det3 June X (6-27, 1000 V)
  matches the sim as well as det3 May does.
- §10's "general sim problem" (data early sharing flat, sim rising) is withdrawn (§11): at matched pulse length det3 May X
  = sim. The data's near-vertical samples are dominated by partial-column pulses (late onset or early end) the sim lacks;
  dry-gas D_T and depth-independent clouds are excluded by the time profile. §12: in det3 May they are inclined tracks the
  |dt_nb| cut lets in; in det3 June they come from the 6-23 session, where det3 collected each column as a burst at a random
  depth (mechanism open, amplification side suspected). Use M3 angles and clean sessions (6-27, 1000 V) from now on.
- **§14–15 (strip film photo):** pitch 761 µm ≠ 780 µm pads, so registration cannot make a board-scale field (≤ 0.025 per
  64-column cell) and the 30 mm ripple it requires is absent (≥ 5–10× below the sim). If the film is the production pattern,
  strip routes are out and the sim's strip imprint is too strong. What remains needs the detector tests (collimated scan
  across a pad, HV ramps and dwell, dry gas) and a look at the June bulk process / pad layer.
