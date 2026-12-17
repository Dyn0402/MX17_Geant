#!/usr/bin/env python3
"""production_scan.py [--only PREFIX] -- bow of the 0.50 mm production readout board, full scenario scan (2026-12-14).

scenarios.py (2026-10-28) scanned a 1.2-2.4 mm structural laminate.  The production stack-up (B. Mehl, 2026-12-14;
nTof_x17 docs/detector_spec/stackup_3498A) gives 0.50 mm in the active area, with a bending stiffness of 0.30 N m
against 7.4 N m.  This scan redoes the study with the production board as the baseline.  scenarios.json, real_edge.json
and the other 1.6 mm results are not touched; this script writes results/production_scan.json, results/prod_maps.npz,
and caches each scenario in results/cache_prod/ (git-ignored like results/cache/).

Nominal model (each group varies one thing around it):
  board      production layers (production_board.py), FR4 20 GPa, polyimide 2.5 GPa, copper smeared by coverage
  backing    Rohacell 51, 5 mm, with the 60 um mylar skin (25 um until 2026-12-17) on its far face, loose on the board (shared deflection,
             no shear transfer)
  edge       rotational spring K = 200 N m/m at the 402 mm support-plate aperture (edge1d_thin.py: 100 with only the
             board restraining the rim, 440 if board and foam lift together)
  in-plane   elastic support k_ip = 3e7 N/m^2 on the board edge (the in-plane bending of the Al gas frame + support
             plate + window flange between the frame corners: 384 EI/L^4 = 2.8e7 at mid-side, 720 EI/L^4 = 5.3e7 on
             average along a side, EI = 2.5e3 N m^2, L = 0.43 m), bracketed by 'immovable' and 'free'
  load       gas overpressure + board, foam and skin weight (bench, cathode up); n_TOF: no weight term
Groups:
  P  pressure: backing, edge rotation, in-plane restraint, window pull on the frame, orientation, materials
  B  partial bonding of the Rohacell (the patterns of the 1.6 mm report)
  M  mesh tension 12 N/cm as the eccentric moment m = T e, alone and with pressure; edge and in-plane variants
  S  what could fill the rest of the CAD's 1.70 mm slot: an FR4 stiffener glued to the board or loose under it
Outputs per pressure point: fit_depth_mm (the fb_bow_maps bench observable), dip150_mm, centre_mm, slope and height
profiles in the FB bins (shape test), the board's membrane force at the mid-side edge (N/m), stability (smallest
eigenvalue of the tangent stiffness at the last point).
"""
import json
import os
import pickle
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

RES = os.path.join(HERE, 'results')
CACHE = os.path.join(RES, 'cache_prod' if abs(S.T_MY - 25e-6) < 1e-9 else f'cache_prod_skin{S.T_MY * 1e6:.0f}')
P_MBAR = [0, 0.5, 1, 2, 3, 4, 5, 7, 10, 15, 20]
K_NOM, KIP_NOM = 200.0, 3e7
T_MESH = 1200.0                        # N/m: 12 N/cm, all five chambers (Stephan, CONSTRUCTION_DOSSIER.md)
GAP, T_MESH_SHEET = 150e-6, 20e-6      # amplification gap; calendered mesh thickness
A_MESH = 8.6e5                         # N/m: straight-wire upper bound, 19 um 316L wire on 64 um pitch (E 193 GPa)
EI_FRAME, L_FRAME = 2.5e3, 0.43        # in-plane bending of the Al frame stack (N m^2), corner-to-corner span (m)
K_FRAME_MID = 384 * EI_FRAME / L_FRAME ** 4
PB_LAYERS = None


def production_layers(E_fr4=20e9, E_pi=S.E_KAP):
    cu = lambda f, t: (S.E_CU * f + S.E_RESIN * (1 - f), t)
    L = [(E_pi, 25e-6), (E_fr4, 28e-6), cu(0.76, 30e-6), (E_fr4, 100e-6), cu(0.458, 17e-6), (E_fr4, 100e-6),
         cu(0.457, 17e-6), (E_fr4, 100e-6), cu(0.53, 30e-6), (E_fr4, 28e-6), (E_pi, 25e-6)]
    mass = (1420 * 50e-6 + 1850 * 356e-6 + 8960 * (0.76 * 30e-6 + 0.458 * 17e-6 + 0.457 * 17e-6 + 0.53 * 30e-6)
            + 7900 * 38e-6 * 0.223)
    return L, mass


def board(sc):
    """layer-1 list (top = mesh side), areal mass, and the mesh moment arm e (mesh mid-plane above the board's own
    neutral surface)."""
    L, mass = production_layers(sc.get('E_fr4', 20e9), sc.get('E_pi', S.E_KAP))
    zb = layer_props(L)['zn']
    e = zb + GAP + T_MESH_SHEET / 2
    if sc.get('mesh_sheet'):                       # the mesh as a face sheet, 150 um above the board, through pillars
        Am = sc['mesh_sheet']
        L = [(Am * (1 - 0.09) / T_MESH_SHEET, T_MESH_SHEET), (1.0, GAP)] + L
    st = sc.get('stiffener')
    if st and st[1] == 'glued':
        L = L + [(sc.get('E_fr4', 20e9), st[0])]
        mass += 1850 * st[0]
    elif st:
        mass += 1850 * st[0]
    return L, mass, e


def backing_layer(sc):
    kind = sc.get('backing', 'loose')
    grade = sc.get('grade', '51')
    if kind == 'loose_noskin':
        L, m = [(S.ROH[grade]['E'], 5e-3)], S.ROH[grade]['rho'] * 5e-3
        P2 = layer_props(L)
    elif kind == 'none':
        P2, m = None, 0.0
    else:
        L, m = S.backing('loose' if kind == 'loose' else kind, grade)
        P2 = layer_props(L)
    st = sc.get('stiffener')
    if st and st[1] == 'loose':                     # a loose FR4 plate between board and foam: adds D and A, no shear
        Ps = layer_props([(sc.get('E_fr4', 20e9), st[0])])
        if P2 is None:
            P2 = Ps
        else:
            P2 = dict(A=P2['A'] + Ps['A'], D=P2['D'] + Ps['D'], zn=P2['zn'], t=P2['t'])
    return P2, m, kind


def edge_force(p, layer=0, band=0.04):
    """mean normal membrane force N_x [N/m] of a layer in the first cell row at the x = +a/2 edge, |y| < band."""
    x = p.x
    n = p.n
    w = x[:n]
    u = x[n * (1 + 2 * layer):n * (2 + 2 * layer)]
    v = x[n * (2 + 2 * layer):n * (3 + 2 * layer)]
    wx, wy = p.Gx @ w, p.Gy @ w
    A11 = p.Dlist[layer]['A']
    ex = p.Gx @ u + 0.5 * wx ** 2
    ey = p.Gy @ v + 0.5 * wy ** 2
    Nx = A11 * (ex + p.nu * ey)
    sel = (p.gx > p.a / 2 - p.h) & (np.abs(p.gy) < band)
    return float(Nx[sel].mean())


def window_edge_force(p_mbar, E=4.5e9, nu=0.38):
    """membrane force of the 60 um window at its mid-side edge [N/m] (window_gauge.py model, no pre-tension)."""
    L = layer_props([(E, 60e-6)], nu=nu)
    p = Plate(0.4002, 31, L, edge='clamped', inplane='immovable', nu=nu)
    out = []
    xp = None
    for pm in p_mbar:
        if pm <= 0:
            out.append(0.0); continue
        p.sweep([-100.0 * pm], substeps=3, x0=xp)
        xp = p.x
        out.append(edge_force(p))
    return out


def profiles(p, w, other=180.0):
    """slope (mm/mm) and height (mm, toward the cathode) along each axis, averaged over |other| < 180 mm, FB bins."""
    dwdx = np.gradient(w, p.xs, axis=0); dwdy = np.gradient(w, p.xs, axis=1)
    oth = np.linspace(-other, other, 37) * 1e-3
    prof = {}
    for ax, F in (('x', dwdx), ('y', dwdy)):
        sl, hh = [], []
        for lo, hi in zip(S.BINS[:-1], S.BINS[1:]):
            pos = (np.linspace(lo, hi, 7) - 200.0) * 1e-3
            P_, O = np.meshgrid(pos, oth, indexing='ij')
            sl.append(float(np.mean(p.interp(F, P_, O) if ax == 'x' else p.interp(F, O, P_))))
            hh.append(float(np.mean(p.interp(w, P_, O) if ax == 'x' else p.interp(w, O, P_))) * 1e3)
        prof[ax] = sl
        prof[f'h_{ax}'] = hh
    return prof


def run(sc):
    try:
        return _run(sc)
    except Exception as ex:                       # e.g. Newton diverging from a far-off seed: record, do not abort
        print(f"{sc['name']:40s} FAILED: {ex!r}", flush=True)
        return dict(sc, failed=repr(ex), rows=[])


def _run(sc):
    cache = os.path.join(CACHE, sc['name'] + '.pkl')
    if os.path.exists(cache):
        return pickle.load(open(cache, 'rb'))
    t0 = time.time()
    a = 0.402
    L1l, m1, e = board(sc)
    L1 = layer_props(L1l)
    L2, m2, kind = backing_layer(sc)
    k = 0.0
    if L2 is not None and kind.startswith('bonded'):
        k = S.kmap(sc.get('bond', ('uniform', S.K_RIGID)), a)
    edge = sc.get('edge', 'spring')
    K = sc.get('K_rot', K_NOM) if edge == 'spring' else None
    inpl = sc.get('inplane', 'spring')
    kw = dict(k_ip=sc.get('k_ip', KIP_NOM)) if inpl == 'spring' else {}
    p = Plate(a, sc.get('N', 41), L1, L2, k=k, edge=edge, K_rot=K, inplane=inpl, **kw)
    qg = (m1 + m2) * S.G if sc.get('gravity', True) else 0.0
    pm = sc.get('p_mbar', P_MBAR)
    T = sc.get('T_mesh', 0.0)
    m = T * e
    deltas = None
    if sc.get('window_pull'):
        Nw = window_edge_force(pm)
        deltas = [sc['window_pull'] * x / K_FRAME_MID for x in Nw]
    x0 = None
    if m != 0.0:                                   # the mesh moment is built in: apply it first, then the pressure
        xs_ = None
        for s_ in np.linspace(0.1, 1.0, 10):       # ramp the moment (and the weight) up from zero
            p.solve(-qg * s_, m=m * s_, steps=1, x0=xs_)
            xs_ = p.x
        x0 = p.x.copy()
        if sc.get('cyl_seed'):                     # bistability probe: perturb towards a cylindrical shape that
            X, Y = p.X.ravel(), p.Y.ravel()        # vanishes on all four edges.  w is fixed on the edge nodes, so a
            # seed that does not vanish there imposes an edge displacement (the first version, cos(pi x/a) alone,
            # had that bug and produced spurious 'second states'; see bistability.py)
            x0[:p.n] += -sc['cyl_seed'] * np.cos(np.pi * X / a) * (1 - (2 * Y / a) ** 8)
    ws = p.sweep([-(100.0 * x + qg) for x in pm], m=m, substeps=sc.get('substeps', 2), deltas=deltas, x0=x0)
    rows = []
    for i, (x, w) in enumerate(zip(pm, ws)):
        r = fit_depth(p, w)
        r.update(p_mbar=x, **profiles(p, w))
        rows.append(r)
    # membrane force at the last point
    eig = float(p.lowest_eig(1)[0])
    out = dict(sc, rows=rows, D_board=layer_props(production_layers()[0])['D'], D_layer1=L1['D'],
               D_backing=(L2['D'] if L2 else 0.0), A_layer1=L1['A'], q_gravity_Pa=qg, K_rot=K, e_mesh_m=e, m_mesh=m,
               N_edge_last=edge_force(p), eig_min_last=eig, unconverged=getattr(p, 'n_unconverged', 0),
               deltas=deltas, secs=time.time() - t0)
    if 'bond' in out:
        out['bond'] = list(out['bond'])
    if 'stiffener' in out:
        out['stiffener'] = list(out['stiffener'])
    if sc.get('keep_map'):
        out['_maps'] = {f'{x:g}': w for x, w in zip(pm, ws)}
    os.makedirs(CACHE, exist_ok=True)
    pickle.dump(out, open(cache, 'wb'))
    i3 = pm.index(3) if 3 in pm else 0
    print(f"{sc['name']:40s} {time.time() - t0:6.1f} s  depth@0 {rows[0]['fit_depth_mm']:.3f}  @3 "
          f"{rows[i3]['fit_depth_mm']:.3f}  @{pm[-1]:g} {rows[-1]['fit_depth_mm']:.3f}  N_edge {out['N_edge_last']:.0f}"
          f"  eig {eig:.1e}  unconv {out['unconverged']}", flush=True)
    return out


def scenario_list():
    L = []
    add = lambda name, group, **kw: L.append(dict(name=name, group=group, **kw))
    # ---- P: pressure ---------------------------------------------------------------------------------------------
    add('P_nominal', 'P', keep_map=True)
    add('P_vertical', 'P', gravity=False)
    for bk in ('none', 'loose_noskin', 'bonded_roh', 'bonded_sandwich'):
        add(f'P_backing_{bk}', 'P', backing=bk, keep_map=(bk in ('bonded_sandwich', 'bonded_roh', 'loose_noskin')))
    for nm, kw in (('K100', dict(K_rot=100.0)), ('K450', dict(K_rot=450.0)), ('clamped', dict(edge='clamped')),
                   ('ss', dict(edge='ss'))):
        add(f'P_edge_{nm}', 'P', keep_map=(nm in ('clamped', 'ss')), **kw)
    for nm, kw in (('immovable', dict(inplane='immovable')), ('kip1e7', dict(k_ip=1e7)), ('kip1e8', dict(k_ip=1e8)),
                   ('kip3e8', dict(k_ip=3e8)), ('kip3e6', dict(k_ip=3e6)), ('free', dict(inplane='free'))):
        add(f'P_inplane_{nm}', 'P', keep_map=(nm in ('immovable', 'free')), **kw)
    for bk in ('bonded_sandwich',):
        for nm, kw in (('immovable', dict(inplane='immovable')), ('free', dict(inplane='free'))):
            add(f'P_{bk}_inplane_{nm}', 'P', backing=bk, **kw)
    for fr in (0.5, 1.0):
        add(f'P_windowpull_{fr:g}', 'P', window_pull=fr, keep_map=(fr == 1.0))
    add('P_windowpull_1_free_K100', 'P', window_pull=1.0, K_rot=100.0, k_ip=1e7)
    for nm, kw in (('E17', dict(E_fr4=17e9)), ('E24', dict(E_fr4=24e9)), ('pi9GPa', dict(E_pi=9e9)),
                   ('roh31', dict(grade='31')), ('meshsheet', dict(mesh_sheet=A_MESH))):
        add(f'P_mat_{nm}', 'P', **kw)
    add('P_softest', 'P', K_rot=100.0, inplane='free', backing='loose_noskin')
    # ---- N: no back-foil skin (Dylan 2026-12-17: the 60 um back foil has no bearing on the bow; the glue quality of the
    #      Rohacell is unknown). Glued (bonded_roh) and unglued (loose_noskin) Rohacell, each with the edge bracket. --------
    for bk in ('bonded_roh', 'loose_noskin'):
        for nm, kw in (('immovable', dict(inplane='immovable')), ('free', dict(inplane='free')),
                       ('stiffest', dict(K_rot=450.0, inplane='immovable')), ('softest', dict(K_rot=100.0, inplane='free'))):
            add(f'N_{bk}_{nm}', 'N', backing=bk, **kw)
    add('P_stiffest', 'P', K_rot=450.0, inplane='immovable', backing='bonded_sandwich')
    # ---- B: partial bonding (sandwich backing, nominal edge) ---------------------------------------------------------
    for nm, bond in (('psa_1e8', ('uniform', 1e8)), ('psa_1e9', ('uniform', 1e9)), ('psa_1e10', ('uniform', 1e10)),
                     ('band25', ('band', S.K_RIGID, 0.025)), ('band60', ('band', S.K_RIGID, 0.060)),
                     ('debond_R100', ('debond_centre', S.K_RIGID, 0.100)),
                     ('debond_R150', ('debond_centre', S.K_RIGID, 0.150)),
                     ('patch_R100', ('patch_centre', S.K_RIGID, 0.100)),
                     ('strips50_p100', ('strips', S.K_RIGID, 0.050, 0.100)),
                     ('strips25_p130', ('strips', S.K_RIGID, 0.025, 0.134))):
        add(f'B_{nm}', 'B', backing='bonded_sandwich', bond=bond, p_mbar=[0, 1, 2, 3, 5, 10])
    # ---- M: mesh tension 12 N/cm ----------------------------------------------------------------------------------
    add('M_nominal', 'M', T_mesh=T_MESH, keep_map=True)
    add('M_vertical', 'M', T_mesh=T_MESH, gravity=False)
    add('M_half', 'M', T_mesh=T_MESH / 2)
    add('M_meshsheet', 'M', T_mesh=T_MESH, mesh_sheet=A_MESH)
    for nm, kw in (('K100', dict(K_rot=100.0)), ('K450', dict(K_rot=450.0)), ('clamped', dict(edge='clamped')),
                   ('ss', dict(edge='ss')), ('immovable', dict(inplane='immovable')), ('free', dict(inplane='free')),
                   ('K100_free', dict(K_rot=100.0, inplane='free')), ('bonded', dict(backing='bonded_sandwich')),
                   ('noskin', dict(backing='loose_noskin')), ('none', dict(backing='none'))):
        add(f'M_{nm}', 'M', T_mesh=T_MESH, keep_map=(nm == 'ss'), **kw)
    add('M_ss_free', 'M', T_mesh=T_MESH, edge='ss', inplane='free', keep_map=True)
    add('M_none_ss_free', 'M', T_mesh=T_MESH, edge='ss', inplane='free', backing='none', keep_map=True)
    add('M_none_K100', 'M', T_mesh=T_MESH, backing='none', K_rot=100.0, p_mbar=[0, 1, 3])
    for seed in (2e-3, -2e-3):
        add(f'M_nominal_cyl{seed * 1e3:+.0f}', 'M', T_mesh=T_MESH, cyl_seed=seed, p_mbar=[0, 1, 3])
        add(f'M_ss_cyl{seed * 1e3:+.0f}', 'M', T_mesh=T_MESH, edge='ss', cyl_seed=seed, p_mbar=[0, 1, 3])
        add(f'M_none_K100_cyl{seed * 1e3:+.0f}', 'M', T_mesh=T_MESH, backing='none', K_rot=100.0, cyl_seed=seed,
            p_mbar=[0, 1, 3])
    # ---- S: the slot (stiffener under the board) ----------------------------------------------------------------
    for ts in (0.2e-3, 0.6e-3, 1.17e-3):
        for how in ('glued', 'loose'):
            add(f'S_{how}_{ts * 1e3:.2f}mm', 'S', stiffener=(ts, how), K_rot=K_NOM * (1 if how == 'loose' else 1),
                p_mbar=[0, 1, 2, 3, 5, 10, 20])
            add(f'S_{how}_{ts * 1e3:.2f}mm_free', 'S', stiffener=(ts, how), inplane='free', p_mbar=[0, 1, 2, 3, 5, 10, 20])
    add('S_glued_1.17mm_mesh', 'S', stiffener=(1.17e-3, 'glued'), T_mesh=T_MESH, p_mbar=[0, 1, 2, 3, 5, 10, 20])
    return L


def main():
    SC = scenario_list()
    if '--only' in sys.argv:
        pre = sys.argv[sys.argv.index('--only') + 1]
        SC = [s for s in SC if s['name'].startswith(pre)]
    if '--list' in sys.argv:
        print('\n'.join(s['name'] for s in SC)); return
    os.makedirs(CACHE, exist_ok=True)
    # longest first
    SC.sort(key=lambda s: -len(s.get('p_mbar', P_MBAR)) - 5 * ('inplane' in s and s['inplane'] == 'free'))
    with Pool(int(os.environ.get('NPROC', 4))) as pool:
        res = pool.map(run, SC, chunksize=1)
    if '--only' in sys.argv:
        return
    failed = [r['name'] for r in res if r.get('failed')]
    res = [r for r in res if not r.get('failed')]
    maps = {}
    for r in res:
        for kx, w in r.pop('_maps', {}).items():
            maps[f"{r['name']}|{kx}"] = w
    json.dump(res, open(f'{RES}/production_scan.json', 'w'), indent=1, default=float)
    json.dump(failed, open(f'{RES}/production_scan_failed.json', 'w'))
    np.savez_compressed(f'{RES}/prod_maps.npz', **maps)
    print(f'{len(res)} scenarios -> {RES}/production_scan.json')


if __name__ == '__main__':
    main()
