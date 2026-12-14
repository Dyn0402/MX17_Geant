#!/usr/bin/env python3
"""edge1d_thin.py -- the 1-D edge model of edge1d.py for the 0.50 mm production board (2026-12-14).

edge1d.py took one bending stiffness D for the whole cross-section (a 1.3-2.0 mm board alone).  With the 0.50 mm board
the Rohacell under the span is stiffer in bending than the board (D_roh + skin 1.39 N m against 0.30 N m), so here the
span (x < 201 mm, over the plate aperture) carries D_span = D_board + D_backing (loose backing, shared deflection), and
the region over the plate carries D_out:
    'board'  D_out = D_board            (the foam outside the aperture is a Winkler bed, its own bending ignored)
    'both'   D_out = D_board + D_backing (board and foam lift together: an upper bound on the restraint)
Geometry, foam bed, frame contact and O-ring as in edge1d.py (STEP file, distances from the active-area axis).

Two loads:
  pressure  uniform overpressure inside the seal (+ nothing else): K_eff = M / theta at the aperture edge
  mesh      the mesh-tension moment m = T e acting on the board where the mesh is (x < r_m): in cylindrical bending a
            uniform pre-moment over x < r_m is a couple m at x = r_m.  We report the centre deflection and the
            fitted-depth proxy against the same couple on a pinned and a clamped 402 mm strip.
Writes results/edge1d_thin.json.  edge1d.json (the 1.6 mm study) is not touched.
"""
import json
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from edge1d import AP, LIP0, GR0, SEAL, GR1, FR1, END


def solve(D_span, D_out, q, m=0.0, r_m=201.0, kf=1.4e10, mode='bottomed', F_or=0.0, k_or=1e7, h_mm=0.25,
          kpen=1e14, x_ap=AP):
    """q [Pa] > 0 pushes the board toward the plate.  m [N m/m] > 0 = the mesh moment (mesh on top in tension:
    the board curls concave toward the mesh, i.e. the span dips away from the cathode).  Returns x [mm], w [m]
    (negative = toward the plate), K_eff [N m/m/rad] (pressure only), the edge rotation [rad]."""
    h = h_mm * 1e-3
    x = np.arange(0.0, END + 1e-9, h_mm)
    n = len(x)
    Dn = np.where(x < x_ap, D_span, D_out)
    rows, cols, vals, wt, Dc = [], [], [], [], []
    for i in range(n - 1):
        if i == 0:
            rows += [i, i]; cols += [0, 1]; vals += [-2 / h ** 2, 2 / h ** 2]; wt.append(h / 2)
        else:
            rows += [i] * 3; cols += [i - 1, i, i + 1]; vals += [1 / h ** 2, -2 / h ** 2, 1 / h ** 2]; wt.append(h)
        Dc.append(Dn[i])
    B = np.zeros((n - 1, n)); B[rows, cols] = vals
    Kb = B.T @ ((np.array(wt) * np.array(Dc))[:, None] * B)
    wn = np.full(n, h); wn[0] = wn[-1] = h / 2
    f = np.where(x < SEAL, -q, 0.0) * wn
    # pre-moment m over x < r_m: energy -m * int w'' dx over that region  ->  load vector m * B^T(weights) restricted
    reg = (x[:n - 1] < r_m)
    f = f + m * (B.T @ (np.array(wt) * reg))
    foam = x > x_ap
    frame = ((x >= LIP0) & (x < GR0)) | ((x >= GR1) & (x <= FR1)) if mode == 'bottomed' else np.zeros(n, bool)
    iseal = int(round(SEAL / h_mm))
    if mode == 'bottomed':
        f[iseal] -= F_or
    w = np.zeros(n)
    for it in range(200):
        Kt = Kb.copy(); ft = f.copy()
        a_foam = foam & (w < 0)
        Kt[np.diag_indices(n)] += np.where(a_foam, kf * wn, 0.0)
        a_fr = frame & (w > 0)
        Kt[np.diag_indices(n)] += np.where(a_fr, kpen * wn, 0.0)
        if mode == 'oring':
            Kt[iseal, iseal] += k_or
            ft[iseal] -= F_or
        wnew = np.linalg.solve(Kt, ft)
        if it > 0 and np.array_equal(a_foam, foam & (wnew < 0)) and np.array_equal(a_fr, frame & (wnew > 0)):
            w = wnew; break
        w = wnew
    i = int(round(x_ap / h_mm))
    kap = (w[i - 1] - 2 * w[i] + w[i + 1]) / h ** 2
    th = (w[i + 1] - w[i - 1]) / (2 * h)
    K = (D_out * kap) / th if th != 0 else np.inf
    return x, w, float(abs(K)), float(th)


def fit_depth_1d(x_mm, w):
    """1-D analogue of the bench depth: parabola fitted over |x| <= 200 mm, depth at 150 mm (mm, > 0 = centre lower)."""
    sel = x_mm <= 200
    X = x_mm[sel] / 100.0
    A = np.c_[np.ones(sel.sum()), 0.5 * X ** 2]
    beta, *_ = np.linalg.lstsq(A, w[sel] * 1e3, rcond=None)
    return float(0.5 * beta[1] * 1.5 ** 2)


def strip_ref(D, m, L=0.402, edge='pinned'):
    """centre deflection [m] of a strip of span L under end couples m (pinned) -- clamped: 0."""
    return -m * L ** 2 / (8 * D) if edge == 'pinned' else 0.0


def main():
    import production_board as PB
    import scenarios as S
    from plate import layer_props
    Lb, _ = PB.production_layers()
    Db = layer_props(Lb)['D']
    Dl = layer_props(S.backing('loose')[0])['D']
    Dlf = layer_props([(S.ROH['51']['E'], 5e-3)])['D']
    out = dict(D_board=Db, D_backing_loose=Dl, D_foam_only=Dlf, rows=[], mesh=[])
    for lab, Dsp in (('board+foam+skin (loose)', Db + Dl), ('board+foam, no skin (loose)', Db + Dlf), ('board alone', Db)):
        for outm in ('board', 'both'):
            Dout = Db if outm == 'board' else Dsp
            for mode, kw in (('bottomed', dict(F_or=0.0)), ('bottomed', dict(F_or=2000.0)),
                             ('bottomed', dict(kf=0.7e10)), ('oring', dict(F_or=2000.0, k_or=1e6))):
                for q in (100.0, 300.0, 500.0, 1000.0):
                    x, w, K, th = solve(Dsp, Dout, q, mode=mode, **kw)
                    L4 = (2 * AP * 1e-3) ** 4
                    c_ref, p_ref = -q * L4 / (384 * Dsp), -5 * q * L4 / (384 * Dsp)
                    frac = (w[0] - c_ref) / (p_ref - c_ref)
                    row = dict(span=lab, outside=outm, mode=mode, q_Pa=q, K_eff=K, K_a_over_D=K * 0.402 / Dsp,
                               frac_to_pinned=float(frac), lift_max_um=float(w[x > AP].max() * 1e6),
                               **{k: v for k, v in kw.items()})
                    out['rows'].append(row)
            print(f"{lab:30s} out={outm:5s} " + '  '.join(
                f"{r['mode'][:4]}{int(r.get('F_or', 0))}{'s' if 'kf' in r else ''}@{r['q_Pa']:.0f}:K={r['K_eff']:.0f}"
                for r in out['rows'][-16:] if r['q_Pa'] in (300.0,)))
    # mesh moment: T = 1200 N/m (12 N/cm, Stephan), e from the production layers + 150 um gap + half the mesh
    e = (layer_props(Lb)['zn']) + 0.150e-3 + 0.010e-3
    for T in (1200.0,):
        m = T * e
        for lab, Dsp in (('board+foam+skin (loose)', Db + Dl), ('board alone', Db)):
            for outm in ('board', 'both'):
                Dout = Db if outm == 'board' else Dsp
                for r_m in (195.0, 199.0, 201.0, 203.0, 205.0):
                    for q in (0.0,):
                        x, w, K, th = solve(Dsp, Dout, q, m=m, r_m=r_m)
                        d1 = fit_depth_1d(x, w)    # w = height toward the cathode; depth > 0 = centre further from it
                        # same couple on an ideal strip of 402 mm
                        wp = strip_ref(Dsp, m)
                        xs = np.arange(0, 201.0001, 0.25)
                        prof_p = -m / (2 * Dsp) * ((0.201) ** 2 - (xs * 1e-3) ** 2)   # pinned strip under end couples
                        dp = fit_depth_1d(xs, prof_p)
                        row = dict(T=T, e_mm=e * 1e3, m=m, span=lab, outside=outm, r_m=r_m, centre_mm=float(-w[0] * 1e3),
                                   depth1d_mm=d1, pinned_centre_mm=float(-wp * 1e3), pinned_depth1d_mm=dp,
                                   frac_of_pinned=d1 / dp, edge_rot_mrad=th * 1e3)
                        out['mesh'].append(row)
                        print(f"mesh T={T:.0f} e={e * 1e3:.3f} mm m={m:.3f} {lab:26s} out={outm:5s} r_m={r_m:5.1f}: "
                              f"centre {row['centre_mm']:+.3f} mm, 1-D depth {d1:+.3f} (pinned strip {dp:+.2f}) "
                              f"-> {100 * d1 / dp:5.1f} %")
    json.dump(out, open(f'{HERE}/results/edge1d_thin.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
