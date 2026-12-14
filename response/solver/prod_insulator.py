#!/usr/bin/env python3
"""
prod_insulator.py — what the production insulator of board 3498-A changes in
the response model (2026-12-14).

The shipped kernels were solved with 50 µm kapton (eps 3.5) + 18.76 µm glue
(eps 3.2) between the resistive strips and the pads, 26 µm pad copper, and
264 µm of FR4 between the pads and L5. The production board (B. Mehl, CERN
MPT, 2026-12-14) has 25 µm polyimide + 28 µm EM-528 prepreg, 30 µm pads and
100 µm of EM-370 to L5. The named stacks live in
response/common/constants.py (RESPONSE_STACKS). This module computes, for the
shipped stack, the production central case and the bracket corners:

  analytic   c', d_eff, S(0)/C(0), D = 1/(rho_s c'), the strip-end drain time,
             and C(k), S(k)/C(k) at the lateral scales the kernels live on
  v6         the prompt pad-plane problem on V6's exact 5 µm grid: W1 (gaps
             grounded), W2 on the stack's own board, W2 with the old 264 µm
             board under the pads, L5 moved, and the open limit
  cg         the prompt all-pad capture on the production solver grid
             (nx 3120, ny 512), the number the products are certified on
  w1         full-resolution W1 kernels (nx 3120, ny 512) at 1 MOhm/sq: the
             sheet-spreading law sigma^2 = sigma_p^2 + 2 D t, the time to
             spread one pad pitch, and the charge-level sharing
  products   the same transport numbers plus the shaped (DREAM) amplitude,
             rise and sharing width from W2 product files (CombKernelLUT)
  w1products W1 products at 2 MOhm/sq (ny 512) for the shipped and central
             stacks at nx 3120 and 1560, through the same LUT metrics: the
             grid effect of the coarser production grid, and the stack effect
             at full resolution. Products are written to --scratch and deleted
  compare    the old/new table of the shaped signals: the central W2 product
             (nx 1560) against the shipped one (nx 3120), raw and corrected
             for the grid with the W1 pair, at fixed rho_s and at equal D
  t2b        the sheet-resistance inference of T2b, redone with each stack
  figures    the report figures, from the JSON the steps above write

    python3 -m response.solver.prod_insulator analytic v6 cg w1 \\
        --out design/report/production_insulator_2026-12-14.json
    python3 -m response.solver.prod_insulator products --products A.npz B.npz
    python3 -m response.solver.prod_insulator w1products compare t2b figures
"""

from __future__ import annotations

import argparse
import json
import os
import time

import numpy as np

from ..common import constants as C
from . import kernels as K
from . import spread as SP
from . import wpot as W
from .v6_pad_gaps import PadPlane, capture, pad_split, stack_2port

STACKS = ["kapton_glue_2026-08-08", "prod3498A_central",
          "prod3498A_thin", "prod3498A_thick"]
LABEL = {"kapton_glue_2026-08-08": "shipped (kapton + glue)",
         "prod3498A_central": "production, central",
         "prod3498A_thin": "production, thin corner",
         "prod3498A_thick": "production, thick corner"}
RHO_REF = 2.0e6               # the T14 frozen default
STRIP_LEN_M = 0.412           # active strip length, wpot.drain_time_from_strip_ends
# T2b data: time for the charge to spread about one pad pitch, read off the
# shaped waveforms (plan §3, RESPONSE_SIM_PLAN.md:786). Data, not model.
TAU_T2B_NS = (230.0, 410.0)
DEFAULT_OUT = "design/report/production_insulator_2026-12-14.json"


def _load(path):
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    return {}


def _save(res, path):
    with open(path, "w") as f:
        json.dump(res, f, indent=1)
    print(f"-> {path}")


# ── analytic ────────────────────────────────────────────────────────────────

def all_corners():
    """The four corners of the datasheet range plus the central case, as
    plain dicts (only the first set is solved; these are for the table)."""
    out = {}
    for fill in (False, True):
        for ep, eq in ((3.5, 3.8), (3.5, 3.5), (3.2, 3.2)):
            t_pp = C.PROD_PREPREG_UM
            if fill:
                t_pp -= (1 - (C.PAD_SIZE_UM / C.PAD_PITCH_UM) ** 2) * C.PROD_PAD_CU_UM
            st = C.InsulatorStack(
                name=f"pp{t_pp:.1f}_eps{ep}_{eq}", top_um=C.PROD_POLYIMIDE_UM,
                top_eps=ep, bot_um=t_pp, bot_eps=eq, pad_cu_um=C.PROD_PAD_CU_UM,
                trench_eps=eq, under_um=100.0, under_eps=4.1, tag="", origin="")
            out[st.name] = st
    return out


def analytic_row(st):
    ks = {"1/pad pitch": 1.0 / C.PAD_PITCH_M, "2/pad pitch": 2.0 / C.PAD_PITCH_M,
          "2pi/pad pitch": 2 * np.pi / C.PAD_PITCH_M}
    kw = C.stack_kwargs(st)
    cp = st.c_prime()
    row = {"d_eff_um": st.d_eff_um(), "c_prime_uF_m2": cp * 1e6,
           "sum_rule": st.sum_rule(),
           "D_m2_s_at_1M": 1.0 / (1e6 * cp), "D_m2_s_at_2M": 1.0 / (2e6 * cp),
           "drain_strip_ends_us_at_2M":
               STRIP_LEN_M ** 2 / (np.pi ** 2 / (RHO_REF * cp)) * 1e6,
           "RC_time_one_pitch_ns_at_2M":
               RHO_REF * cp * C.PAD_PITCH_M ** 2 * 1e9}
    for name, k in ks.items():
        Cv, Sv = W.stack_coeffs(np.array([k]), C.AMP_GAP_M, **kw)
        row[f"C_over_cprime@{name}"] = float(Cv[0] / cp)
        row[f"S_over_C@{name}"] = float(Sv[0] / Cv[0])
    return row


def do_analytic(res):
    base = C.get_stack(STACKS[0])
    rows = {s: analytic_row(C.get_stack(s)) for s in STACKS}
    corners = {n: analytic_row(st) for n, st in all_corners().items()}
    for r in list(rows.values()) + list(corners.values()):
        r["c_prime_ratio"] = r["c_prime_uF_m2"] / (base.c_prime() * 1e6)
    # layer order: C(k) is not symmetric under swapping the two layers
    st = C.get_stack("prod3498A_central")
    swp = C.InsulatorStack(**{**st.__dict__, "name": "swapped",
                              "top_um": st.bot_um, "top_eps": st.bot_eps,
                              "bot_um": st.top_um, "bot_eps": st.top_eps})
    k = np.array([2.0 / C.PAD_PITCH_M])
    c1 = W.stack_coeffs(k, C.AMP_GAP_M, **C.stack_kwargs(st))[0][0]
    c2 = W.stack_coeffs(k, C.AMP_GAP_M, **C.stack_kwargs(swp))[0][0]
    thin = C.get_stack("prod3498A_thin")
    swt = C.InsulatorStack(**{**thin.__dict__, "name": "swapped",
                              "top_um": thin.bot_um, "top_eps": thin.bot_eps,
                              "bot_um": thin.top_um, "bot_eps": thin.top_eps})
    c3 = W.stack_coeffs(k, C.AMP_GAP_M, **C.stack_kwargs(thin))[0][0]
    c4 = W.stack_coeffs(k, C.AMP_GAP_M, **C.stack_kwargs(swt))[0][0]
    res["analytic"] = {"stacks": rows, "corners": corners,
                       "layer_order_dC_at_2_over_pitch": {
                           "central": float(c2 / c1 - 1),
                           "thin": float(c4 / c3 - 1)},
                       "stack_defs": {s: C.stack_meta(s) for s in STACKS}}
    print(f"{'stack':<26}{'d_eff':>8}{'c_prime':>9}{'ratio':>7}{'S/C':>9}"
          f"{'D@2M':>7}{'drain':>8}")
    for n, r in list(rows.items()) + list(corners.items()):
        print(f"{n:<26}{r['d_eff_um']:8.2f}{r['c_prime_uF_m2']:9.4f}"
              f"{r['c_prime_ratio']:7.3f}{r['sum_rule']:9.6f}"
              f"{r['D_m2_s_at_2M']:7.3f}{r['drain_strip_ends_us_at_2M']:8.1f}")
    print("layer order (swap polyimide and prepreg), dC at k = 2/pitch:",
          res["analytic"]["layer_order_dC_at_2_over_pitch"])


# ── V6: prompt pad-plane problem on the exact 5 µm grid ─────────────────────

def do_v6(res, dx_um=5.0, n_pad=4):
    out = {}
    old_sub = C.get_stack(STACKS[0]).sub_layers()
    for s in STACKS:
        st = C.get_stack(s)
        sub = st.sub_layers()
        models = {
            "W1 gaps grounded": dict(sub_layers=[]),
            "W2 own board": {},
            "W2 old board under the pads (26+264 µm)": dict(sub_layers=old_sub),
            "W2 L5 at half the distance": dict(
                sub_layers=[sub[0], (sub[1][0] / 2, sub[1][1])]),
            "W2 L5 at twice the distance": dict(
                sub_layers=[sub[0], (sub[1][0] * 2, sub[1][1])]),
            "W2 open (no conductor below)": dict(sub_layers=[],
                                                 sub_terminated=False),
        }
        rows = {}
        for name, kw in models.items():
            pp = PadPlane(n_pad=n_pad, dx_um=dx_um, stack=st, **kw)
            m, lo, hi, it = capture(pp)
            sp, _ = pad_split(pp)
            rows[name] = {"capture": m, "min": lo, "max": hi,
                          "modulation": hi / lo, "self": sp["self"]}
        # Richardson on the own-board W2 capture (first order in dx)
        caps = [capture(PadPlane(n_pad=n_pad, dx_um=d, stack=st))[0]
                for d in (10.0, 5.0)]
        rich = caps[1] + (caps[1] - caps[0])
        out[s] = {"models": rows, "richardson_W2": rich,
                  "sum_rule": st.sum_rule(),
                  "W1_closed_form": (C.PAD_SIZE_UM / C.PAD_PITCH_UM) ** 2
                  * st.sum_rule()}
        w1 = rows["W1 gaps grounded"]["capture"]
        print(f"\n{s}: S(0)/C(0) {st.sum_rule():.6f}  W1 {w1:.6f} "
              f"(closed form {out[s]['W1_closed_form']:.6f})  "
              f"W2 Richardson {rich:.6f}")
        for name, r in rows.items():
            print(f"   {name:<44}{r['capture']:.6f}  {r['capture']/w1-1:+7.2%}"
                  f"  modulation {r['modulation']:.3f}")
    res["v6"] = out


# ── the prompt capture on the production solver grid ────────────────────────

def do_cg(res, nx=3120, ny=512):
    from .wpot_w2 import W2Solver
    out = {}
    for s in STACKS:
        for nxx in (nx, 1560):
            sv = W2Solver(1e6, nx=nxx, ny=ny, ly_m=K.Y_BOX_M,
                          esl_phase_m=K.ESL_PHASE_CENTERED_M, stack=s)
            v0, it = sv.solve_prompt_cg(sv.metal_hard)
            out.setdefault(s, {})[f"nx{nxx}"] = float(v0.mean())
        print(f"{s:<26} all-pad prompt capture nx3120 {out[s]['nx3120']:.6f}"
              f"  nx1560 {out[s]['nx1560']:.6f}")
    res["cg_capture"] = out


# ── W1 full resolution: spreading and sharing ───────────────────────────────

def spread_from_gy(sy, gy, times, rho):
    """sigma_p, D_fit and t(one pitch) from in-memory Y kernels (spread.py's
    estimator, deposit on a strip near the box centre)."""
    xw = C.SUPERPERIOD_M / 2
    xw = xw - np.mod(xw, C.ESL_PITCH_M)
    x0 = float(K.pad_x(K.nearest_column(xw)))
    ix = int(np.argmin(np.abs(sy.x - np.mod(x0, C.SUPERPERIOD_M))))
    G = gy[0][:, :, ix].astype(float) + gy[1][:, :, ix].astype(float)
    sig = SP.sigma_of_t(sy.y, G)
    sp, D = SP.fit_spread(times, sig)
    return {"sigma_p_um": sp * 1e6, "D_fit": D,
            "t_one_pitch_ns": SP.time_to_spread(sp, D) * 1e9,
            "sigma_um_vs_t": [float(v) * 1e6 for v in sig]}


def do_w1(res, rho=1e6, nx=3120, ny=512, nt=60):
    times = K.log_times(nt)
    out = {"times_s": [float(t) for t in times], "rho_s": rho}
    for s in STACKS:
        st = C.get_stack(s)
        t0 = time.time()
        sy, gy = K.y_kernels(rho, None, times, nx=nx, ny=ny, verbose=False,
                             stack=st)
        sx, gx = K.x_kernels(rho, None, times, nx=nx, ny=K.x_ny(ny),
                             verbose=False, stack=st)
        r = spread_from_gy(sy, gy, times, rho)
        r["D_exact"] = 1.0 / (rho * st.c_prime())
        r["D_ratio"] = r["D_fit"] / r["D_exact"]
        tot = K.sum_over_rows(sy, gy) + K.sum_over_columns(sx, gx)
        r["capture_prompt"] = float(tot[0].mean())
        r["capture_late"] = float(tot[-1].mean())
        r["sharing"] = K.sharing_report(sy, gy, sx, gx, times, verbose=False)
        out[s] = r
        print(f"{s:<26} W1: sigma_p {r['sigma_p_um']:.1f} µm  D_fit "
              f"{r['D_fit']:.3f} (exact {r['D_exact']:.3f}, ratio "
              f"{r['D_ratio']:.3f})  t(pitch) {r['t_one_pitch_ns']:.0f} ns  "
              f"capture {r['capture_prompt']:.5f}  [{time.time()-t0:.0f} s]",
              flush=True)
        del sy, gy, sx, gx, tot
    res["w1"] = out


# ── W2 products ─────────────────────────────────────────────────────────────

def product_stack(meta):
    if "stack" in meta:
        return C.get_stack(meta["stack"])
    if "d_glue_m" in meta and abs(meta["d_kapton_m"] - 50e-6) < 1e-9:
        return C.get_stack("kapton_glue_2026-08-08")
    raise ValueError("product predates the stack registry and is not the "
                     "shipped kapton+glue stack")


def _scaled_lut(path, tscale, **kw):
    """CombKernelLUT of a product re-timed to another rho_s. The W2 kernel
    depends on rho_s only through t/rho_s (exact: M_sheet is proportional to
    1/rho_s and C_eff does not depend on it; w2_validate test 3), so the
    kernel at rho' is the stored one with every source time multiplied by
    tscale = rho'/rho. The LUT interpolates the log time axis onto its own
    uniform grid anyway, so this adds no new approximation."""
    from ..digitizer.kernel_lut import CombKernelLUT

    class _L(CombKernelLUT):
        def _resample(self, t_src, G):
            return super()._resample(np.asarray(t_src, float) * tscale, G)
    return _L(path, **kw)


def do_products(res, paths, x_stride_um=40.0, equal_d=True):
    """Transport and shaped-signal numbers of W2 products. With `equal_d`,
    a production-stack product is ALSO evaluated at the rho_s that gives the
    same sheet diffusivity D = 1/(rho_s c') as the shipped stack at the same
    nominal rho_s (rho' = rho c'_shipped / c'_stack): that is the comparison
    that matters when rho_s is re-inferred from the measured spread (T2b),
    which pins D, not rho_s."""
    from ..dream.shaper import DreamShaper
    from ..validation import rho_s_sensitivity as RS
    out = res.setdefault("products", {})
    shaper = DreamShaper(dt_ns=RS.DT_NS)
    c_ship = C.get_stack(STACKS[0]).c_prime()
    jobs = []
    for p in paths:
        with np.load(p) as d:
            meta = json.loads(str(d["meta"]))
        st = product_stack(meta)
        jobs.append((p, 1.0, ""))
        if equal_d and st.name != STACKS[0]:
            jobs.append((p, c_ship / st.c_prime(), "@equalD"))
    for p, fac, suffix in jobs:
        with np.load(p) as d:
            meta = json.loads(str(d["meta"]))
            t, y, G = SP.profile_at(d)
            nx = len(d["x"])
        st = product_stack(meta)
        rho = meta["rho_s_ohm_sq"] * fac
        t = t * fac                      # the kernel at rho*fac
        sig = SP.sigma_of_t(y, G)
        sp, D = SP.fit_spread(t, sig)
        key = os.path.basename(p) + suffix
        r = {"path": p, "stack": st.name, "rho_s": rho, "nx": nx,
             "rho_s_file": meta["rho_s_ohm_sq"], "time_scale": fac,
             "channel_capture_prompt": meta["channel_capture_prompt"],
             "channel_capture_late": meta["channel_capture_late"],
             "x_fraction_prompt": meta["x_fraction_prompt"],
             "x_fraction_late": meta["x_fraction_late"],
             "sharing": meta["sharing"],
             "sigma_p_um": sp * 1e6, "D_fit": D,
             "D_exact": 1.0 / (rho * st.c_prime()),
             "t_one_pitch_ns": SP.time_to_spread(sp, D) * 1e9,
             "sigma_um_vs_t": [float(v) * 1e6 for v in sig],
             "times_s": [float(v) for v in t]}
        r["D_ratio"] = r["D_fit"] / r["D_exact"]
        stride = max(1, int(round(x_stride_um * 1e-6 / (C.SUPERPERIOD_M / nx))))
        lut = _scaled_lut(p, fac, dt_ns=RS.DT_NS, t_max_ns=RS.T_MAX_NS,
                          n_side=RS.N_SIDE, x_stride=stride)
        r["prompt_X"], r["prompt_Y"] = RS.avg_metrics(shaper, lut)
        lut.apply_ion_transit(RS.F_ELECTRON, RS.TRANSIT_NS)
        r["ion_X"], r["ion_Y"] = RS.avg_metrics(shaper, lut)
        # the per-channel shaped amplitude profile (ion-folded), for a figure
        t_ns = lut.t * 1e9
        ix = int(lut.ix(5 * C.PAD_PITCH_M))
        xcur, ycur = RS.channel_currents(lut, ix)
        r["profile_X"] = {int(n): float(shaper.apply(c, dt_ns=RS.DT_NS).max())
                          for n, c in xcur.items()}
        r["profile_Y"] = {int(n): float(shaper.apply(c, dt_ns=RS.DT_NS).max())
                          for n, c in ycur.items()}
        del lut
        out[key] = r
        print(f"{key}: capture {r['channel_capture_prompt']:.5f} -> "
              f"{r['channel_capture_late']:.5f}  sigma_p {r['sigma_p_um']:.1f}"
              f"  D_ratio {r['D_ratio']:.3f}  t(pitch) "
              f"{r['t_one_pitch_ns']:.0f} ns")
        for tag in ("prompt", "ion"):
            for v in ("X", "Y"):
                m = r[f"{tag}_{v}"]
                print(f"   {tag:6s} {v}: amp0 {m['amp0']:.4f}  rise "
                      f"{m['rise']:6.1f} ns  n>5% {m['n5']:.1f}  rms "
                      f"{m['rms']:.2f}", flush=True)


# ── W1 product pair: grid effect and stack effect ──────────────────────────

W1P_CASES = [("kapton_glue_2026-08-08", 3120), ("kapton_glue_2026-08-08", 1560),
             ("prod3498A_central", 3120), ("prod3498A_central", 1560)]


def do_w1products(res, scratch, rho=RHO_REF, ny=512):
    """W1 products through do_products. W1 is cheap (minutes), so it measures
    what the coarser x grid of the local W2 solve (nx 1560 instead of 3120)
    does to every shaped-signal number, for both stacks, and it gives the
    stack effect at full resolution. Each product is deleted after use."""
    out = res.setdefault("w1_products", {})
    for stack, nx in W1P_CASES:
        key = f"{stack}_nx{nx}"
        if key in out:
            continue
        d = os.path.join(scratch, key)
        K.run_point(rho, None, K.log_times(60), nx=nx, ny=ny, outdir=d,
                    verbose=False, stack=stack)
        path = [os.path.join(d, f) for f in os.listdir(d)
                if f.endswith(".npz")][0]
        r = {}
        do_products(r, [path], equal_d=True)
        out[key] = r["products"]
        os.remove(path)
        os.rmdir(d)


def _pick(d, equal_d=False):
    ks = [k for k in d if k.endswith("@equalD") == equal_d]
    return d[ks[0]] if ks else None


COMPARE_METRICS = [("amp0", "rel"), ("rise", "abs"), ("n5", "abs"),
                   ("rms", "rel")]


def do_compare(res):
    """
    Old against new for the shaped signals, ion-folded and prompt.
      raw        central W2 (nx 1560) / shipped W2 (nx 3120)
      corrected  raw x W1central(nx 3120) / W1central(nx 1560): removes what
                 the coarser grid does, measured on the same stack in W1
      W1 3120    central / shipped, both W1 at full resolution
    each at the same rho_s (2 MOhm/sq) and at equal D (rho_s x c'_shipped/c').
    The W1 ratios at nx 3120 and 1560 agree to 0.2 % except the X sharing
    width (rms), which the 20 µm grid does not resolve; that row is flagged.
    """
    pr = res.get("products", {})
    w1 = res.get("w1_products", {})
    ship = [r for r in pr.values() if r["stack"] == STACKS[0]
            and r["nx"] == 3120 and abs(r["rho_s"] - RHO_REF) < 1]
    cen = {r.get("time_scale", 1.0) != 1.0: r for r in pr.values()
           if r["stack"] == STACKS[1] and abs(r["rho_s_file"] - RHO_REF) < 1}
    if not ship or len(cen) < 2 or len(w1) < 4:
        print("compare: needs the shipped and central W2 products and "
              "w1products")
        return
    S = ship[0]
    S3 = _pick(w1[f"{STACKS[0]}_nx3120"])
    out = {}
    for eq in (False, True):
        Cw2 = cen[eq]
        C3 = _pick(w1[f"{STACKS[1]}_nx3120"], eq)
        C15 = _pick(w1[f"{STACKS[1]}_nx1560"], eq)
        tag = "equal_D" if eq else "same_rho"
        rows = {}
        for sig in ("ion", "prompt"):
            for v in ("X", "Y"):
                k = f"{sig}_{v}"
                for m, kind in COMPARE_METRICS:
                    a, b = Cw2[k][m], S[k][m]
                    g = C3[k][m], C15[k][m]
                    w = C3[k][m], S3[k][m]
                    if kind == "rel":
                        raw = a / b - 1
                        cor = (a / b) * (g[0] / g[1]) - 1
                        w1r = w[0] / w[1] - 1
                    else:
                        raw = a - b
                        cor = a - b + g[0] - g[1]
                        w1r = w[0] - w[1]
                    rows[f"{k}_{m}"] = {
                        "shipped": b, "central_nx1560": a, "kind": kind,
                        "raw": raw, "corrected": cor, "w1_nx3120": w1r,
                        "grid_resolved": not (v == "X" and m == "rms")}
        rows["rho_s_central"] = Cw2["rho_s"]
        rows["t_pitch_ns_shipped"] = S["t_one_pitch_ns"]
        rows["t_pitch_ns_central_nx1560"] = Cw2["t_one_pitch_ns"]
        rows["t_pitch_ns_central_corrected"] = (
            Cw2["t_one_pitch_ns"] * C3["t_one_pitch_ns"] / C15["t_one_pitch_ns"])
        out[tag] = rows
        print(f"\n  {tag}: central at {Cw2['rho_s']/1e6:.2f} MOhm/sq against "
              f"shipped at 2 MOhm/sq")
        for key, r in rows.items():
            if not isinstance(r, dict):
                continue
            f = (lambda x: f"{x*100:+6.1f} %") if r["kind"] == "rel" else \
                (lambda x: f"{x:+6.1f}  ")
            print(f"   {key:16s} shipped {r['shipped']:8.4f}  raw {f(r['raw'])}"
                  f"  corrected {f(r['corrected'])}  W1 {f(r['w1_nx3120'])}"
                  + ("" if r["grid_resolved"] else "   (grid-limited)"))
    res["compare"] = out


# ── T2b: the sheet resistance inferred from the charge spread ───────────────

def do_t2b(res):
    """
    T2b (plan §3): the measured tau_X ~ 230 ns / tau_Y ~ 410 ns, read as the
    time to spread about one pad pitch, against the model's t(sigma = pitch),
    which is proportional to rho_s. So rho_s = tau / t_pitch(1 MOhm/sq).
    Originally done on the bare 75 µm W1 kernels (t_pitch = 151 ns ->
    1.5-2.7 MOhm/sq) and re-quoted for the kapton + glue stack by the c'
    ratio alone (-> 1.42-2.56). Here it is redone with each stack's own
    kernels: W1 at full resolution, and W2 where a product exists.
    """
    out = {"tau_data_ns": TAU_T2B_NS,
           "as_quoted": {"bare 75 µm kapton (plan §3)": [1.5, 2.7],
                         "kapton + glue, c' scaling (T14 freeze)": [1.42, 2.56]}}
    rows = {}
    for s, r in res.get("w1", {}).items():
        if s not in STACKS:
            continue
        tp = r["t_one_pitch_ns"] * 1e6 / res["w1"]["rho_s"]  # ns at 1 MOhm/sq
        rows[f"W1 {s}"] = {"t_pitch_ns_at_1M": tp,
                           "rho_band": [TAU_T2B_NS[0] / tp, TAU_T2B_NS[1] / tp]}
    for key, r in res.get("products", {}).items():
        if r.get("time_scale", 1.0) != 1.0:
            continue                 # a re-timed copy: same t_pitch at 1 MOhm/sq
        tp = r["t_one_pitch_ns"] * 1e6 / r["rho_s"]
        rows[f"W2 {key}"] = {"t_pitch_ns_at_1M": tp, "stack": r["stack"],
                             "nx": r["nx"],
                             "rho_band": [TAU_T2B_NS[0] / tp,
                                          TAU_T2B_NS[1] / tp]}
    # c'-only scaling of the quoted band, for comparison
    base = C.get_stack(STACKS[0]).c_prime()
    for s in STACKS[1:]:
        f = base / C.get_stack(s).c_prime()
        rows[f"c' scaling of 1.42-2.56, {s}"] = {
            "factor": f, "rho_band": [1.42 * f, 2.56 * f]}
    out["rows"] = rows
    res["t2b"] = out
    for k, v in rows.items():
        b = v["rho_band"]
        print(f"{k:<70} {b[0]:.2f} - {b[1]:.2f} MOhm/sq")


# ── figures ─────────────────────────────────────────────────────────────────

def do_figures(res, outdir="design/figures/response"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .figures import SERIES, INK2, MUTED, _save   # noqa: F401 (rcParams)
    os.makedirs(outdir, exist_ok=True)
    col = dict(zip(STACKS, [MUTED, SERIES[0], SERIES[1], SERIES[2]]))
    ls = dict(zip(STACKS, ["--", "-", "-", "-"]))

    # F1: the stack transfer functions, C(k)/c'_shipped and S(k)/C(k)
    k = np.logspace(2, 5.5, 400)
    fig, ax = plt.subplots(1, 2, figsize=(9.0, 3.4))
    c0 = C.get_stack(STACKS[0]).c_prime()
    for s in STACKS:
        Cv, Sv = W.stack_coeffs(k, C.AMP_GAP_M, **C.stack_kwargs(s))
        ax[0].plot(k * C.PAD_PITCH_M, Cv / c0, ls[s], color=col[s], label=LABEL[s])
        ax[1].plot(k * C.PAD_PITCH_M, Sv / Cv, ls[s], color=col[s], label=LABEL[s])
    for a in ax:
        a.set_xscale("log")
        a.set_xlabel("lateral wavenumber k × pad pitch")
    ax[0].set_yscale("log")
    ax[0].set_ylabel("C(k) / c′ of the shipped stack")
    ax[1].set_ylabel("prompt transfer S(k)/C(k)")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    _save(fig, outdir, "prod_insulator_transfer.png")

    # F2: sheet spreading sigma(t), W1 full resolution at 1 MOhm/sq
    if "w1" in res:
        t = np.array(res["w1"]["times_s"])
        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        for s in STACKS:
            r = res["w1"][s]
            ax.plot(t[1:] * 1e9, np.array(r["sigma_um_vs_t"][1:]) / 1e3,
                    ls[s], color=col[s], label=f"{LABEL[s]}: "
                    f"{r['t_one_pitch_ns']:.0f} ns to one pitch")
        ax.axhline(C.PAD_PITCH_M * 1e3, color=INK2, lw=0.8)
        ax.text(1.2e-1, C.PAD_PITCH_M * 1e3 * 1.05, "one pad pitch", fontsize=8,
                color=INK2)
        ax.set_xscale("log")
        ax.set_xlim(0.1, 3000)
        ax.set_ylim(0, 2.5)
        ax.set_xlabel("time after the deposit [ns]")
        ax.set_ylabel("rms width along the strips [mm]")
        ax.set_title("charge spread on the resistive strips, 1 MΩ/□ (W1)",
                     fontsize=10)
        ax.legend(fontsize=7.5, loc="upper left")
        fig.tight_layout()
        _save(fig, outdir, "prod_insulator_spread.png")

    # F3: V6 prompt capture against the board under the pads
    if "v6" in res:
        fig, ax = plt.subplots(figsize=(7.2, 3.4))
        names = list(res["v6"][STACKS[0]]["models"].keys())
        xs = np.arange(len(names))
        wbar = 0.2
        for i, s in enumerate(STACKS):
            vals = [res["v6"][s]["models"][n]["capture"] for n in names]
            ax.bar(xs + (i - 1.5) * wbar, vals, wbar, color=col[s],
                   label=LABEL[s])
        ax.set_xticks(xs)
        short = {"W1": "W1\ngaps grounded", "own": "W2\nown board",
                 "old": "W2\nold board\nunder the pads", "half": "W2\nL5 at half\nthe distance",
                 "twice": "W2\nL5 at twice\nthe distance", "open": "W2\nnothing\nbelow"}

        def _short(n):
            for k, v in short.items():
                if k in n:
                    return v
            return n
        ax.set_xticklabels([_short(n) for n in names], fontsize=7.5)
        ax.set_ylim(0.6, 0.95)
        ax.set_ylabel("prompt capture on all pads")
        ax.legend(fontsize=7.5, ncol=2, loc="upper left")
        fig.tight_layout()
        _save(fig, outdir, "prod_insulator_v6.png")

    # F4: shaped amplitude per channel, W2 products, shipped vs production
    prods = res.get("products", {})
    if prods:
        fig, ax = plt.subplots(1, 2, figsize=(9.0, 3.4), sharey=True)
        cmap = {}
        for key, r in sorted(prods.items()):
            if abs(r.get("rho_s_file", r["rho_s"]) - RHO_REF) > 1:
                continue
            eqd = r.get("time_scale", 1.0) != 1.0
            lab = (f"{LABEL.get(r['stack'], r['stack'])}, nx {r['nx']}, "
                   f"{r['rho_s']/1e6:.2f} MΩ/□" + (" (same D)" if eqd else ""))
            c = col.get(r["stack"], INK2)
            if eqd:
                c = SERIES[3] if len(SERIES) > 3 else INK2
            if r["stack"] == STACKS[0] and r["nx"] == 3120:
                lstyle = ":"
            elif eqd:
                lstyle = "-."
            else:
                lstyle = ls.get(r["stack"], "-")
            for j, v in enumerate(("X", "Y")):
                pr = r[f"profile_{v}"]
                n = np.array(sorted(int(q) for q in pr))
                a = np.array([pr[str(q)] if str(q) in pr else pr[q] for q in n])
                ax[j].plot(n, a * 100, lstyle, marker="o", ms=3, color=c,
                           label=lab)
        for j, v in enumerate(("X", "Y")):
            ax[j].set_yscale("log")
            ax[j].set_ylim(0.01, 40)
            ax[j].set_xlabel(f"{v} channel offset from the deposit")
            ax[j].set_title(f"{v} view, ion-folded, DREAM 180 ns", fontsize=10)
        ax[0].set_ylabel("shaped peak [% of the deposited charge]")
        ax[1].legend(fontsize=7)
        fig.tight_layout()
        _save(fig, outdir, "prod_insulator_sharing.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("steps", nargs="+",
                    choices=("analytic", "v6", "cg", "w1", "products",
                             "w1products", "compare", "t2b", "figures"))
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--products", nargs="*", default=[])
    ap.add_argument("--figdir", default="design/figures/response")
    ap.add_argument("--scratch", default=os.path.join(
        os.environ.get("WORK_DATA", "/tmp"), "prod_insulator_w1"),
        help="where w1products writes (and deletes) its W1 products")
    a = ap.parse_args()
    res = _load(a.out)
    for s in a.steps:
        print(f"\n=== {s} ===", flush=True)
        if s == "analytic":
            do_analytic(res)
        elif s == "v6":
            do_v6(res)
        elif s == "cg":
            do_cg(res)
        elif s == "w1":
            do_w1(res)
        elif s == "products":
            do_products(res, a.products)
        elif s == "w1products":
            do_w1products(res, a.scratch)
        elif s == "compare":
            do_compare(res)
        elif s == "t2b":
            do_t2b(res)
        elif s == "figures":
            do_figures(res, a.figdir)
        if s != "figures":
            _save(res, a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
