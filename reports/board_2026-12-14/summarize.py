#!/usr/bin/env python
"""Reduce the per-event npz files (run_point.py) to one table: summary.csv (one row per board/particle/E/theta) and
diff.csv (new minus old with uncertainties).   usage: summarize.py [reduced_dir]"""
import os, sys, glob, re
import numpy as np, pandas as pd

WORK = os.environ.get('WORK_DATA', '/media/ucla/work') + '/board_2026-12-14/g4-consequences'
HERE = os.path.dirname(os.path.abspath(__file__))
WALL_TRIG_MEV = 0.5 * 0.4751     # half the MIP deposit of the 3 mm wall, as same_chamber_g4.py

def mean_sem(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 2: return np.nan, np.nan
    return x.mean(), x.std(ddof=1) / np.sqrt(len(x))

def frac_err(mask):
    m = np.asarray(mask, float); n = len(m); p = m.mean()
    return p, np.sqrt(max(p * (1 - p), 1e-12) / n)

def mode_of(x, width=0.1):
    if len(x) < 50: return np.nan
    hi = np.percentile(x, 99.5)
    if hi <= 3 * width: width = hi / 30.0
    if hi <= 0: return np.nan
    h, e = np.histogram(x, bins=np.arange(0, hi + width, width))
    if len(h) < 3: return np.nan
    hs = np.convolve(h, np.ones(3) / 3, mode='same')
    return 0.5 * (e[np.argmax(hs)] + e[np.argmax(hs) + 1])

def row_for(path):
    m = re.match(r'(new|old|legacy)_(\w+?)_E([\d.]+)_th([\d.]+)(_axis)?\.npz', os.path.basename(path))
    board, part, E, th, axis = m.group(1), m.group(2), float(m.group(3)), float(m.group(4)), bool(m.group(5))
    d = np.load(path)
    n = len(d['edepDrift'])
    r = dict(board=board, particle=part, E=E, theta=th, aim='axis' if axis else 'capsule', n=n)
    MeV = 1e-6
    wall, ls1, ls2 = d['edepScintWall'] * MeV, d['edepLS1'] * MeV, d['edepLS2'] * MeV
    scint = wall + ls1 + ls2
    boardE = (d['edepPCBKapton'] + d['edepPCBCu'] + d['edepPCBFR4']) * MeV
    inDrift = d['primInDrift'] > 0
    inWall = d['primInScintWall'] > 0
    r['f_prim_drift'], r['f_prim_drift_err'] = frac_err(inDrift)
    r['f_prim_wall'], r['f_prim_wall_err'] = frac_err(inWall)
    r['f_prim_ls1'], r['f_prim_ls1_err'] = frac_err(d['primInLS1'] > 0)
    r['f_prim_ls2'], r['f_prim_ls2_err'] = frac_err(d['primInLS2'] > 0)
    r['f_wall_trig'], r['f_wall_trig_err'] = frac_err(wall > WALL_TRIG_MEV)
    # energy of the primary entering / leaving the drift gas, events with a primary in the gas
    r['keIn'], r['keIn_err'] = mean_sem(d['keIn'][inDrift])
    r['keOut'], r['keOut_err'] = mean_sem(d['keOut'][inDrift])
    for name, v in (('board', boardE), ('pcb_all', d['edepPCB'] * MeV), ('roh', d['edepPCBRohacell'] * MeV),
                    ('cu', d['edepPCBCu'] * MeV), ('fr4', d['edepPCBFR4'] * MeV), ('kapton', d['edepPCBKapton'] * MeV)):
        r[f'E_{name}'], r[f'E_{name}_err'] = mean_sem(v[inDrift])
    # everything downstream of the board, and the sum over every volume (energy bookkeeping)
    cfrp = d['edepLSCFRP'] * MeV
    down = wall + (d['edepScintTape'] + d['edepScintAlFoil']) * MeV + ls1 + ls2 + cfrp
    allv = sum(d[k] for k in ('edepHe3Gas', 'edepMylar', 'edepCathode', 'edepDrift', 'edepAmp', 'edepMicromesh', 'edepPCB', 'edepScintTape', 'edepScintAlFoil', 'edepScintWall', 'edepLS1', 'edepLS2', 'edepLSCFRP')) * MeV
    for name, v in (('cfrp', cfrp), ('down', down), ('all', allv)):
        mm, ee = mean_sem(v[inDrift]); r[f'E_{name}'], r[f'E_{name}_err'] = mm, ee
    # scintillator energies, all events whose primary entered the gas
    for name, v in (('wall', wall), ('ls1', ls1), ('ls2', ls2), ('scint', scint)):
        mm, ee = mean_sem(v[inDrift]); r[f'E_{name}'], r[f'E_{name}_err'] = mm, ee
    # spectrum shape for events whose primary reached the wall
    s = scint[inWall]
    if len(s) > 100:
        r['scint_median'] = np.median(s); r['scint_p16'], r['scint_p84'] = np.percentile(s, [16, 84])
        r['scint_mode'] = mode_of(s)
        r['scint_lowtail'], r['scint_lowtail_err'] = frac_err(s < 0.5 * np.median(s))
        r['scint_mean_wall'], r['scint_mean_wall_err'] = mean_sem(s)
        l = ls1[inWall]
        r['ls1_median'] = np.median(l); r['ls1_mode'] = mode_of(l)
        w = wall[inWall]; r['wall_median'] = np.median(w); r['wall_mean'], r['wall_mean_err'] = mean_sem(w)
    # drift gas and backscatter, events with a primary in the gas
    ed = d['edepDrift'][inDrift]
    r['edepDrift'], r['edepDrift_err'] = mean_sem(ed * 1e-3)       # keV
    r['edepDrift_median'] = np.median(ed) * 1e-3
    r['edepAmp'], r['edepAmp_err'] = mean_sem(d['edepAmp'][inDrift] * 1e-3)
    for k in ('nBackTracks',):
        r['f_back'], r['f_back_err'] = frac_err(d[k][inDrift] > 0)
    r['f_primback'], r['f_primback_err'] = frac_err(d['primBack'][inDrift] > 0)
    r['back_edep_drift'], r['back_edep_drift_err'] = mean_sem(d['backEdepDrift'][inDrift] * 1e-3)   # keV per event
    r['back_edep_amp'], r['back_edep_amp_err'] = mean_sem(d['backEdepAmp'][inDrift] * 1e-3)
    r['back_nprim_drift'], r['back_nprim_drift_err'] = mean_sem(d['backNPrimDrift'][inDrift])
    r['back_nprim_amp'], r['back_nprim_amp_err'] = mean_sem(d['backNPrimAmp'][inDrift])
    r['f_back_amp'], r['f_back_amp_err'] = frac_err(d['backEdepAmp'][inDrift] > 0)
    for thr in ('0.05', '0.1', '0.2'):
        r[f'f_late{thr}'], r[f'f_late{thr}_err'] = frac_err(d[f'lateEdep_{thr}'][inDrift] > 0)
        r[f'late_edep{thr}'], r[f'late_edep{thr}_err'] = mean_sem(d[f'lateEdep_{thr}'][inDrift] * 1e-3)
        r[f'late_n{thr}'], r[f'late_n{thr}_err'] = mean_sem(d[f'lateN_{thr}'][inDrift])
    # events with any energy in the drift gas (photons)
    r['f_drift_edep'], r['f_drift_edep_err'] = frac_err(d['edepDrift'] > 0)
    return r

def main():
    red = sys.argv[1] if len(sys.argv) > 1 else WORK + '/reduced'
    rows = [row_for(p) for p in sorted(glob.glob(red + '/*.npz'))]
    df = pd.DataFrame(rows)
    df.to_csv(HERE + '/tables/summary.csv', index=False)
    key = ['particle', 'E', 'theta', 'aim']
    for ref, fn in (('old', 'diff.csv'), ('legacy', 'diff_legacy.csv')):
        new = df[df.board == 'new'].set_index(key); old = df[df.board == ref].set_index(key)
        common = new.index.intersection(old.index)
        if len(common) == 0: continue
        cols = {}
        for c in new.columns:
            if c in ('board', 'n') or c.endswith('_err'): continue
            if not np.issubdtype(new[c].dtype, np.number): continue
            cols[c + '_old'] = old.loc[common, c]; cols[c + '_new'] = new.loc[common, c]
            cols[c + '_diff'] = cols[c + '_new'] - cols[c + '_old']
            if c + '_err' in new.columns:
                cols[c + '_diff_err'] = np.hypot(new.loc[common, c + '_err'], old.loc[common, c + '_err'])
        pd.DataFrame(cols, index=common).reset_index().to_csv(HERE + '/tables/' + fn, index=False)
        print(ref, len(common), 'pairs')
    print(len(df), 'points')

if __name__ == '__main__':
    os.makedirs(HERE + '/tables', exist_ok=True)
    main()
