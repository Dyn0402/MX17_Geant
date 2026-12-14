#!/usr/bin/env python3
"""bistability.py -- does the mounted 0.50 mm board have more than one equilibrium? (2026-12-14)

production_scan.py found that the mesh pre-moment (12 N/cm, m = T e) on the nominal mounting (loose Rohacell,
K = 200 N m/m, k_ip = 3e7 N/m^2) converges to different stable shapes depending on the starting shape.  This script
checks that finding: for each case and each seed (none, a +/-2 mm cylinder cos(pi x / a), +/-2 mm dome) it reports
the converged depth, curvatures, the residual norm, the smallest eigenvalue of the tangent stiffness and the total
potential energy, on the 41 and 61 grids, with and without mesh tension (the control: no pre-stress should give one
state).  Writes results/bistability.json.
"""
import json
import os
import sys
from multiprocessing import Pool

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plate import Plate, layer_props, fit_depth
import scenarios as S
import production_scan as PS


def energy(p, x, q, m):
    """total potential energy [J] of the state x under pressure q (Pa, signed) and moment m."""
    n = p.n
    w = x[:n]
    h = p.h
    wt = np.full((p.N, p.N), h * h); wt[0, :] *= 0.5; wt[-1, :] *= 0.5; wt[:, 0] *= 0.5; wt[:, -1] *= 0.5
    f = q * wt.ravel() + m * p.fm_unit
    E = 0.5 * w @ (p.Kb @ w) - f @ w
    wx, wy = p.Gx @ w, p.Gy @ w
    for l in range(p.nl):
        u = x[n * (1 + 2 * l):n * (2 + 2 * l)]; v = x[n * (2 + 2 * l):n * (3 + 2 * l)]
        A11 = p.Dlist[l]['A']; nu = p.nu
        ex = p.Gx @ u + 0.5 * wx ** 2; ey = p.Gy @ v + 0.5 * wy ** 2; g = p.Gy @ u + p.Gx @ v + wx * wy
        E += 0.5 * np.sum(p.wg * A11 * (ex ** 2 + ey ** 2 + 2 * nu * ex * ey + (1 - nu) / 2 * g ** 2))
    E += 0.5 * np.sum(p.kip_diag * (x - getattr(p, '_doff', 0.0)) ** 2)
    return float(E)


def case(args):
    name, sc, seed, N, pm = args
    sc = dict(sc, N=N)
    L1l, m1, e = PS.board(sc)
    L1 = layer_props(L1l)
    L2, m2, kind = PS.backing_layer(sc)
    edge = sc.get('edge', 'spring')
    inpl = sc.get('inplane', 'spring')
    kw = dict(k_ip=sc.get('k_ip', PS.KIP_NOM)) if inpl == 'spring' else {}
    k = S.kmap(('uniform', S.K_RIGID), 0.402) if kind.startswith('bonded') else 0.0
    p = Plate(0.402, N, L1, L2, k=k, edge=edge, K_rot=sc.get('K_rot', PS.K_NOM) if edge == 'spring' else None,
              inplane=inpl, **kw)
    qg = (m1 + m2) * S.G
    m = sc.get('T_mesh', 0.0) * e
    xs_ = None
    for s_ in np.linspace(0.1, 1.0, 10):
        p.solve(-qg * s_, m=m * s_, steps=1, x0=xs_)
        xs_ = p.x
    x0 = p.x.copy()
    X, Y = p.X.ravel(), p.Y.ravel()
    # near-cylindrical seed that vanishes on all four edges (w is fixed there: a seed that did not vanish on the
    # y = +-a/2 edges imposed an edge displacement -- the first version of this probe had that bug)
    cyl = np.cos(np.pi * X / 0.402) * (1 - (2 * Y / 0.402) ** 8)
    if seed == 'cyl+':
        x0[:p.n] += 2e-3 * cyl
    elif seed == 'cyl-':
        x0[:p.n] -= 2e-3 * cyl
    elif seed == 'dome+':
        x0[:p.n] += 2e-3 * np.cos(np.pi * X / 0.402) * np.cos(np.pi * Y / 0.402)
    elif seed == 'dome-':
        x0[:p.n] -= 2e-3 * np.cos(np.pi * X / 0.402) * np.cos(np.pi * Y / 0.402)
    q = -(100.0 * pm + qg)
    w = p.solve(q, m=m, steps=1, x0=x0, maxit=80)
    # residual at the converged state
    h = p.h
    wt = np.full((p.N, p.N), h * h); wt[0, :] *= 0.5; wt[-1, :] *= 0.5; wt[:, 0] *= 0.5; wt[:, -1] *= 0.5
    f = q * wt.ravel() + m * p.fm_unit
    R, _ = p.residual_tangent(p.x, f)
    rn = float(np.linalg.norm(R[p.free]) / max(np.linalg.norm(f), 1e-30))
    r = fit_depth(p, w)
    return dict(name=name, seed=seed, N=N, p_mbar=pm, T_mesh=sc.get('T_mesh', 0.0), depth=r['fit_depth_mm'],
                kuu=r['kuu'], kww=r['kww'], centre=r['centre_mm'], rel_residual=rn, converged=bool(p.converged),
                eig_min=float(p.lowest_eig(1)[0]), energy_J=energy(p, p.x, q, m))


def main():
    cases = {'nominal+mesh': dict(T_mesh=PS.T_MESH), 'nominal, no mesh': dict(),
             'ss+mesh': dict(T_mesh=PS.T_MESH, edge='ss'), 'immovable+mesh': dict(T_mesh=PS.T_MESH, inplane='immovable'),
             'free+mesh': dict(T_mesh=PS.T_MESH, inplane='free'), 'K450+mesh': dict(T_mesh=PS.T_MESH, K_rot=450.0),
             'half mesh': dict(T_mesh=PS.T_MESH / 2), 'bonded+mesh': dict(T_mesh=PS.T_MESH, backing='bonded_sandwich'),
             'bare+mesh': dict(T_mesh=PS.T_MESH, backing='none', K_rot=100.0)}
    jobs = []
    for name, sc in cases.items():
        for seed in ('none', 'cyl+', 'cyl-', 'dome+', 'dome-'):
            for pm in (0.0, 3.0):
                jobs.append((name, sc, seed, 41, pm))
    for seed in ('none', 'cyl+', 'cyl-'):
        jobs.append(('nominal+mesh', cases['nominal+mesh'], seed, 61, 0.0))
    for seed in ('none', 'cyl+', 'cyl-', 'dome-'):        # the unmounted-like extreme: bare board, SS, free in-plane
        jobs.append(('bare ss free+mesh', dict(T_mesh=PS.T_MESH, backing='none', edge='ss', inplane='free'), seed, 41, 0.0))
    with Pool(int(os.environ.get('NPROC', 4))) as pool:
        res = pool.map(case, jobs, chunksize=1)
    json.dump(res, open(os.path.join(HERE, 'results', 'bistability.json'), 'w'), indent=1)
    for r in res:
        print(f"{r['name']:18s} N={r['N']} p={r['p_mbar']:3.0f} seed={r['seed']:5s} depth {r['depth']:+.3f} kuu {r['kuu']:+.3f} "
              f"kww {r['kww']:+.3f} centre {r['centre']:+.3f}  res {r['rel_residual']:.1e} conv {r['converged']} "
              f"eig {r['eig_min']:.1e}  E {r['energy_J'] * 1e3:+.4f} mJ")


if __name__ == '__main__':
    main()
