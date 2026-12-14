#!/usr/bin/env python3
"""validate_thin.py -- is plate.py trustworthy for the 0.50 mm production board? (2026-12-14)

validate.py checked the solver for a 1.7 mm plate (bending-dominated) and one membrane case.  The 0.50 mm board
deflects by 1-5 times its thickness at a few mbar, where the load is carried mostly by membrane stretching, and the
answer depends on the in-plane edge condition.  This script checks, in that regime:
  1. grid convergence of the bench depth and the centre deflection (N = 31, 41, 61, 81; Richardson estimate from
     41/61/81), production board + loose Rohacell, clamped and spring edges, immovable / spring / free in-plane;
  2. load stepping: the same end state reached in 1, 2, 4 substeps per pressure point, and directly (no sweep);
  3. the membrane limit at w/t >> 1: a bare 0.50 mm laminate on immovable clamped edges against the Vlassak-Nix
     square-membrane law (an energy solution, itself good to a few %), and the linear limit at w/t << 1 against
     Timoshenko's alpha = 0.00126;
  4. the in-plane spring: k_ip -> 0 gives the free result, k_ip -> inf the immovable one;
  5. stability: the smallest eigenvalue of the tangent stiffness stays positive along the sweeps.
Writes results/validate_thin.json.
"""
import json
import os
import sys
import time
from multiprocessing import Pool

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plate import Plate, layer_props, fit_depth
import scenarios as S
import production_board as PB

P = [0, 1, 3, 5, 10]
K_EDGE = 150.0          # N m/m: the order of the real-edge K of the thin board (edge1d_thin.py)


def setup():
    L1l, m1 = PB.production_layers()
    L2l, m2 = S.backing('loose')
    return layer_props(L1l), layer_props(L2l), (m1 + m2) * S.G


def conv(args):
    N, edge, inplane, kip = args
    L1, L2, qg = setup()
    kw = dict(K_rot=K_EDGE) if edge == 'spring' else {}
    if kip is not None:
        kw['k_ip'] = kip
    p = Plate(0.402, N, L1, L2, k=0.0, edge=edge, inplane=inplane, **kw)
    t0 = time.time()
    ws = p.sweep([-(100.0 * x + qg) for x in P], substeps=2)
    rows = []
    for x, w in zip(P, ws):
        r = fit_depth(p, w)
        rows.append(dict(p_mbar=x, depth=r['fit_depth_mm'], centre=r['centre_mm']))
    return dict(N=N, edge=edge, inplane=inplane, k_ip=kip, rows=rows, unconverged=getattr(p, 'n_unconverged', 0),
                eig_min=float(p.lowest_eig()[0]), secs=time.time() - t0)


def stepping(args):
    sub, = args
    L1, L2, qg = setup()
    p = Plate(0.402, 41, L1, L2, k=0.0, edge='clamped', inplane='immovable')
    if sub == 'direct':
        w = p.solve(-(1000.0 + qg), steps=8)
        ws = [w]
    else:
        ws = p.sweep([-(100.0 * x + qg) for x in P], substeps=sub)
    r = fit_depth(p, ws[-1])
    return dict(substeps=sub, depth10=r['fit_depth_mm'], centre10=r['centre_mm'],
                unconverged=getattr(p, 'n_unconverged', 0))


def membrane(args):
    q, N = args
    L1l, _ = PB.production_layers()
    L1 = layer_props(L1l)
    t = L1['t']
    Eeff = L1['A'] * (1 - 0.3 ** 2) / t                # membrane modulus of the laminate
    p = Plate(0.402, N, L1, None, edge='clamped', inplane='immovable')
    qs = list(np.geomspace(q / 30, q, 8))
    ws = p.sweep([-x for x in qs], substeps=2)
    w0 = -ws[-1][N // 2, N // 2]
    nu = 0.3
    wm = (q * 0.201 ** 4 * (1 - nu) * (0.8 + 0.062 * nu) ** 3 / (Eeff * t)) ** (1 / 3)
    wl = 0.00126 * q * 0.402 ** 4 / L1['D']
    return dict(q_Pa=q, N=N, w0_mm=w0 * 1e3, w_over_t=w0 / t, membrane_VN_mm=wm * 1e3, linear_mm=wl * 1e3,
                ratio_to_membrane=w0 / wm, ratio_to_linear=w0 / wl)


def linear_small(args):
    N, = args
    L1l, _ = PB.production_layers()
    L1 = layer_props(L1l)
    p = Plate(0.402, N, L1, None, edge='clamped', inplane='immovable')
    q = 1e-3
    w = p.solve(-q, steps=1)
    al = -w[N // 2, N // 2] * L1['D'] / (q * 0.402 ** 4)
    return dict(N=N, alpha=al, ref=0.00126)


def main():
    out = {}
    with Pool(int(os.environ.get('NPROC', 4))) as pool:
        jobs = [(N, e, ip, None) for N in (31, 41, 61, 81) for e, ip in
                (('clamped', 'immovable'), ('spring', 'immovable'), ('spring', 'free'))]
        jobs += [(N, 'spring', 'spring', 5e7) for N in (31, 41, 61, 81)]
        jobs += [(41, 'spring', 'spring', k) for k in (1e3, 1e14)]
        res = pool.map(conv, jobs, chunksize=1)
        out['convergence'] = res
        out['stepping'] = pool.map(stepping, [(1,), (2,), (4,), ('direct',)], chunksize=1)
        out['membrane'] = pool.map(membrane, [(q, N) for q in (30.0, 300.0, 3000.0, 30000.0) for N in (41, 61)],
                                   chunksize=1)
        out['linear'] = pool.map(linear_small, [(41,), (61,)])
    # Richardson estimate from 41 / 61 / 81 (h ~ 1/(N-1)); observed order and extrapolated value at 3 and 10 mbar
    rich = []
    for e, ip, kip in (('clamped', 'immovable', None), ('spring', 'immovable', None), ('spring', 'free', None),
                       ('spring', 'spring', 5e7)):
        sel = {r['N']: r for r in res if r['edge'] == e and r['inplane'] == ip and r['k_ip'] == kip}
        for pm in (3, 10):
            v = {N: [x['depth'] for x in sel[N]['rows'] if x['p_mbar'] == pm][0] for N in (31, 41, 61, 81)}
            hs = {N: 1 / (N - 1) for N in v}
            d1, d2 = v[41] - v[61], v[61] - v[81]
            if d1 * d2 > 0 and abs(d2) > 1e-12:
                pord = np.log(abs(d1 / d2)) / np.log(hs[61] / hs[81]) if abs(d1) != abs(d2) else 2.0
            else:
                pord = 2.0
            pord = float(np.clip(pord, 0.5, 4.0))
            ext = v[81] + (v[81] - v[61]) / ((hs[61] / hs[81]) ** pord - 1)
            rich.append(dict(edge=e, inplane=ip, k_ip=kip, p_mbar=pm, **{f'N{N}': v[N] for N in v}, order=pord,
                             extrapolated=float(ext), err_N41_pct=float(100 * (v[41] / ext - 1))))
    out['richardson'] = rich
    json.dump(out, open(f'{HERE}/results/validate_thin.json', 'w'), indent=1)
    for r in rich:
        print(f"{r['edge']:8s} {r['inplane']:9s} k_ip={r['k_ip']} {r['p_mbar']:2d} mbar: " +
              ' '.join(f"N{N}={r[f'N{N}']:.4f}" for N in (31, 41, 61, 81)) +
              f"  order {r['order']:.2f}  extrap {r['extrapolated']:.4f}  N41 err {r['err_N41_pct']:+.2f} %")
    for r in out['stepping']:
        print('stepping', r)
    for r in out['membrane']:
        print('membrane', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    for r in out['linear']:
        print('linear', r)
    for r in res:
        print(f"conv N={r['N']} {r['edge']} {r['inplane']} k_ip={r['k_ip']} unconverged={r['unconverged']} "
              f"eig_min={r['eig_min']:.2e} {r['secs']:.0f}s")


if __name__ == '__main__':
    main()
