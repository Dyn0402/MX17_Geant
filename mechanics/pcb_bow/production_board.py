#!/usr/bin/env python3
"""production_board.py -- the bow model of scenarios.py, run on the PRODUCTION readout board.

scenarios.py took the board as a structural laminate of 1.6 mm (scanned 1.2-2.4 mm), from the 1.70 mm body of the
mechanical CAD.  The production stack-up of the CERN MPT workshop (B. Mehl, 2026-12-14; nTof_x17
docs/detector_spec/stackup_3498A) says the board is 0.50 mm inside the active area.  The bending stiffness of a plate
goes as t^3, so this is a large change.  This script runs the same plate model (plate.py, same edges, same backing
options, same bench load) on the production layers and on the old 1.6 mm board, and writes
results/production_board.json and results/production_board.md.

Nothing in results/scenarios.json or the cache is touched.
"""
import json
import os
import sys
from multiprocessing import Pool

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plate import Plate, layer_props, fit_depth
import scenarios as S

E_FR4 = 20e9
P_MBAR = [0, 1, 2, 3, 5, 10]


def production_layers():
    """(E, t) from the resistive-strip side down, and the areal mass [kg/m^2].  Copper layers are smeared with
    their in-window coverage, as in scenarios.pcb_layers."""
    cu = lambda f, t: (S.E_CU * f + S.E_RESIN * (1 - f), t)
    L = [(S.E_KAP, 25e-6),            # polyimide (UBE Upisel)
         (E_FR4, 28e-6),              # EM-528 prepreg
         cu(0.76, 30e-6),             # L4 pads
         (E_FR4, 100e-6),             # EM-370 prepreg
         cu(0.458, 17e-6),            # L5 Y strips
         (E_FR4, 100e-6),             # EM-370 core
         cu(0.457, 17e-6),            # L6 X strips
         (E_FR4, 100e-6),             # EM-370 prepreg
         cu(0.53, 30e-6),             # L7 via lands
         (E_FR4, 28e-6),              # EM-528 prepreg
         (S.E_KAP, 25e-6)]            # polyimide
    mass = (1420 * 50e-6 + 1850 * 356e-6 + 8960 * (0.76 * 30e-6 + 0.458 * 17e-6 + 0.457 * 17e-6 + 0.53 * 30e-6)
            + 7900 * 38e-6 * 0.223)   # + mesh, as in scenarios.pcb_layers
    return L, mass


def run(sc):
    a = 0.402
    L1l, m1 = production_layers() if sc['board'] == 'production' else S.pcb_layers(1.6e-3)
    L2l, m2 = S.backing(sc['backing'])
    L1 = layer_props(L1l)
    L2 = layer_props(L2l) if L2l else None
    k = S.K_RIGID if (L2 is not None and sc['backing'] != 'loose') else 0.0
    edge = sc.get('edge', 'spring')
    K = None
    if edge == 'spring':
        K = S.ROH['51']['E'] * (15e-3) ** 3 / (12 * 5e-3) if L2l else 1e7
    p = Plate(a, 41, L1, L2, k=k, edge=edge, K_rot=K, inplane=sc.get('inplane', 'immovable'))
    qg = (m1 + m2) * S.G
    ws = p.sweep([-(100.0 * x + qg) for x in P_MBAR], substeps=2)
    rows = [dict(p_mbar=x, **{kk: float(v) for kk, v in fit_depth(p, w).items()}) for x, w in zip(P_MBAR, ws)]
    return dict(sc, rows=rows, D_pcb=L1['D'], t_mm=sum(t for _, t in L1l) * 1e3, q_gravity_Pa=qg)


def main():
    SC = []
    for board in ('production', 'old_1.6mm'):
        for bk in ('loose', 'bonded_sandwich'):
            SC.append(dict(board=board, backing=bk))
    SC += [dict(board='production', backing='loose', edge='clamped'),
           dict(board='production', backing='loose', edge='ss'),
           dict(board='production', backing='loose', inplane='free')]
    with Pool(len(SC)) as pool:
        res = pool.map(run, SC, chunksize=1)
    os.makedirs(S.RES, exist_ok=True)
    json.dump(res, open(f'{S.RES}/production_board.json', 'w'), indent=1)
    out = ['| board | t (mm) | D (N m) | Rohacell | edge | in-plane | ' + ' | '.join(f'{x} mbar' for x in P_MBAR) + ' |',
           '|---|---|---|---|---|---|' + '---|' * len(P_MBAR)]
    for r in res:
        out.append(f"| {r['board']} | {r['t_mm']:.2f} | {r['D_pcb']:.3f} | {r['backing']} | {r.get('edge', 'spring')} | "
                   f"{r.get('inplane', 'immovable')} | "
                   + ' | '.join(f"{x['fit_depth_mm']:.2f}" for x in r['rows']) + ' |')
    txt = '\n'.join(out)
    open(f'{S.RES}/production_board.md', 'w').write(
        'Bench-equivalent depth (mm at 150 mm, the fb_bow_maps observable), cathode up, weight included.\n\n' + txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
