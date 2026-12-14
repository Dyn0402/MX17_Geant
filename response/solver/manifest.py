#!/usr/bin/env python3
"""
manifest.py — the production run register for S1 kernel products.

design/RESPONSE_SIM_PLAN.md §2: "No un-manifested runs — one CSV manifest row
per production run." Every greens_comb_*.npz already embeds its own provenance
(parameters, git hash of the producing tree, and the sum-rule result) in its
`meta` block, so the manifest is not a separate record that can disagree with
the data — it is read back out of the products themselves.

Reading `meta` is cheap: np.load on an npz is lazy, so this touches only the
small member and never decompresses the multi-GB arrays.

    python3 -m response.solver.manifest ~/x17/response_sim/s1
    python3 -m response.solver.manifest ~/x17/response_sim/s1 --check
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys

import numpy as np

# No transport timescale here on purpose. The products' meta carries a
# `sharing.*.tau_1e_s`, but that estimator is window-dependent and withdrawn
# (see response/solver/spread.py); a register people trust must not repeat it.
# Transport numbers come from `python3 -m response.solver.spread`.
COLUMNS = ["file", "rho_s_MOhm_sq", "d_kapton_um", "d_glue_um", "stack",
           "nx", "ny",
           "sum_rule_err", "tiling_err", "channel_capture_prompt",
           "x_fraction_prompt", "git", "bytes"]

# The closed-form sum rule is the acceptance gate (plan §3). A product that
# fails it must not reach the digitizer.
SUM_RULE_TOL = 2e-2


def row(path):
    with np.load(path) as d:
        m = json.loads(str(d["meta"]))
    sr = m.get("sum_rule") or {}
    return {
        "file": os.path.basename(path),
        "rho_s_MOhm_sq": m["rho_s_ohm_sq"] / 1e6,
        "d_kapton_um": m["d_kapton_m"] * 1e6,
        # No d_glue_m == solved before 2026-08-08, i.e. bare kapton with no
        # lamination adhesive. Reported as 0 rather than blank so the column
        # sorts, but see `stack` below for the flag that actually matters.
        "d_glue_um": m.get("d_glue_m", 0.0) * 1e6,
        # The named insulator stack (constants.RESPONSE_STACKS) since
        # 2026-12-14; before, "kapton+glue" was the only non-legacy stack.
        "stack": m.get("stack", "kapton_glue_2026-08-08" if "d_glue_m" in m
                       else "LEGACY bare-kapton"),
        "nx": m.get("nx"), "ny": m.get("ny"),
        "sum_rule_err": sr.get("err"),
        "tiling_err": sr.get("tiling_err"),
        "channel_capture_prompt": m.get("channel_capture_prompt"),
        "x_fraction_prompt": m.get("x_fraction_prompt"),
        "boundary_model": m.get("boundary_model", "W1"),
        "git": m.get("git", "")[:12],
        "bytes": os.path.getsize(path),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("indir")
    ap.add_argument("--out", default=None, help="default <indir>/MANIFEST.csv")
    ap.add_argument("--check", action="store_true",
                    help="exit nonzero if any product fails the sum rule or "
                         "if the rho_s x d_k grid has holes")
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(a.indir, "greens_comb_*.npz")))
    if not files:
        print(f"no greens_comb_*.npz under {a.indir}")
        return 1

    rows = []
    for f in files:
        try:
            rows.append(row(f))
        except Exception as e:
            print(f"  UNREADABLE {os.path.basename(f)}: {e}")
            if a.check:
                return 2
    rows.sort(key=lambda r: (r["d_kapton_um"], r["rho_s_MOhm_sq"]))

    out = a.out or os.path.join(a.indir, "MANIFEST.csv")
    # Take the column order from COLUMNS but the column SET from the rows, so
    # adding a field to row() can never again kill the writer mid-file after a
    # multi-minute read of a 36 GB directory.
    extra = [k for k in (rows[0] if rows else {}) if k not in COLUMNS]
    if extra:
        print(f"  note: row() has fields not in COLUMNS, appending: {extra}")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS + extra)
        w.writeheader()
        w.writerows(rows)

    print(f"{len(rows)} products in {a.indir}\n")
    print(f"{'file':40s} {'rho':>5s} {'d_k':>5s} {'d_g':>5s} {'sumrule':>9s} "
          f"{'tiling':>8s} {'capture':>8s} {'X frac':>7s}  git")
    # A product with no sum-rule block carries None here, and formatting None
    # with ':9.1e' raises TypeError — so `manifest --check`, whose entire job
    # is to find exactly those products, used to die before it could report
    # one (audit C13). Print the absence instead.
    def num(v, fmt, width):
        return f"{v:{fmt}}" if v is not None else f"{'absent':>{width}s}"

    for r in rows:
        print(f"{r['file']:40s} {r['rho_s_MOhm_sq']:5.1f} "
              f"{r['d_kapton_um']:5.0f} {r['d_glue_um']:5.0f} "
              f"{num(r['sum_rule_err'], '9.1e', 9)} "
              f"{num(r['tiling_err'], '8.0e', 8)} "
              f"{num(r['channel_capture_prompt'], '8.4f', 8)} "
              f"{num(r['x_fraction_prompt'], '7.4f', 7)}  {r['git']}")
    print(f"\nwrote {out}  ({sum(r['bytes'] for r in rows)/1e9:.1f} GB total)")

    if not a.check:
        return 0

    # The closed-form sum rule is a W1 gate: it needs pads that tile the
    # plane, and W2 products carry no `sum_rule` block (they never did, the
    # shipped 2026-08-09 set included). A W2 product is gated instead on what
    # its acceptance used (W2_NIGHT_REPORT_2026-08-09): x_fraction_prompt pinned
    # at 0.5 by symmetry, and a prompt capture between the W1 value and the
    # sum rule. Added 2026-12-14; before, `--check` failed every W2 product.
    def _bad(r):
        if r["boundary_model"] == "W2":
            xf, cap = r["x_fraction_prompt"], r["channel_capture_prompt"]
            return (xf is None or abs(xf - 0.5) > 1e-4 or cap is None
                    or not 0.6 < cap < 0.95)
        return r["sum_rule_err"] is None or r["sum_rule_err"] > SUM_RULE_TOL
    bad = [r for r in rows if _bad(r)]
    # Round before comparing: d_kapton round-trips through metres, so 50 µm
    # comes back as 50.000000000000007 and exact-equality reports every
    # existing point as a hole.
    from ..common import constants as C
    key = lambda r, d: (round(float(r), 6), round(float(d), 6))
    # Kapton thickness stopped being a scan axis on 2026-08-08 (it is 50 µm,
    # confirmed), so the grid is over rho_s alone. Legacy bare-kapton products
    # are deliberately NOT counted as covering a point: four of them sit at
    # d_k = 50 µm and would otherwise report the grid complete while every one
    # of them was solved without the lamination adhesive.
    legacy = [r for r in rows if r["stack"].startswith("LEGACY")]
    # Since 2026-12-14 the grid is per insulator stack: every non-legacy
    # stack present in the directory must cover the whole rho_s scan.
    have = {(round(float(r["rho_s_MOhm_sq"]), 6), r["stack"]) for r in rows
            if not r["stack"].startswith("LEGACY")}
    stacks = sorted({st for _, st in have}) or [C.RESPONSE_STACK]
    want = {(round(rr / 1e6, 6), st) for rr in C.RHO_S_SCAN_OHM_SQ
            for st in stacks}
    holes = sorted(want - have)

    if bad:
        print(f"\nFAIL: {len(bad)} product(s) miss the sum rule "
              f"(tol {SUM_RULE_TOL:.0e}; W2: x_fraction 0.5 +- 1e-4 and "
              f"capture in (0.6, 0.95)): "
              + ", ".join(r["file"] for r in bad))
    if legacy:
        print(f"\n{len(legacy)} LEGACY product(s) solved on the bare-kapton "
              f"stack (no lamination glue), superseded 2026-08-08 and not "
              f"counted toward the grid:\n    "
              + ", ".join(r["file"] for r in legacy))
    if holes:
        print(f"\nincomplete grid, {len(holes)} point(s) missing: "
              + ", ".join(f"rho={r:g}M/{st}" for r, st in holes))
    if not bad and not holes:
        print("\ngrid COMPLETE and every product passes its gate (W1: the sum "
              "rule; W2: x_fraction and capture).")
        return 0
    return 3


if __name__ == "__main__":
    raise SystemExit(main())
