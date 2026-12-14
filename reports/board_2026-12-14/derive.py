#!/usr/bin/env python
"""Derived numbers for the report, from tables/summary.csv, the angle runs and the per-event files.
Writes tables/derived.json and tables/angle_scatter.csv, tables/sec_exponent.csv."""
import os, glob, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('WORK_DATA', '/media/ucla/work') + '/board_2026-12-14/g4-consequences'
S = pd.read_csv(HERE + '/tables/summary.csv')

def robust_sigma(x):
    lo, hi = np.percentile(x, [15.87, 84.13]); return 0.5 * (hi - lo)

def angle_table():
    rows = []
    for f in sorted(glob.glob(WORK + '/angle_reduced/*.npy')):
        b, p, e = os.path.basename(f)[:-4].split('_'); E = float(e[1:])
        r = np.load(f)
        if len(r) < 200: continue
        ang = np.degrees(np.r_[r[:, 0], r[:, 1]]); pos = np.r_[r[:, 2], r[:, 3]]
        n = len(ang) // 2
        rows.append(dict(board=b, E=E, n=len(r), ang_rms=ang.std(), ang_core=robust_sigma(ang), ang_core_err=robust_sigma(ang) / np.sqrt(2 * len(ang)),
                         pos_rms=pos.std(), pos_core=robust_sigma(pos), pos_core_err=robust_sigma(pos) / np.sqrt(2 * len(pos))))
    return pd.DataFrame(rows)

def sec_exponent():
    """E_wall ~ sec(theta)^n between normal incidence and theta (events with the primary in the gas)"""
    rows = []
    for part in ('electron', 'positron'):
        for b in ('old', 'new', 'legacy'):
            for E in sorted(S.E.unique()):
                s = S[(S.board == b) & (S.particle == part) & (S.E == E) & (S.aim == 'capsule')].set_index('theta')
                if 0 not in s.index: continue
                for th in (20, 30):
                    if th not in s.index: continue
                    w0, w1 = s.loc[0, 'wall_mean'], s.loc[th, 'wall_mean']
                    e0, e1 = s.loc[0, 'wall_mean_err'], s.loc[th, 'wall_mean_err']
                    sec = 1 / np.cos(np.radians(th))
                    n = np.log(w1 / w0) / np.log(sec); err = np.hypot(e0 / w0, e1 / w1) / np.log(sec)
                    rows.append(dict(particle=part, board=b, E=E, theta=th, n_sec=n, n_sec_err=err))
    return pd.DataFrame(rows)

if __name__ == '__main__':
    a = angle_table(); a.to_csv(HERE + '/tables/angle_scatter.csv', index=False); print(a.round(3).to_string())
    x = sec_exponent(); x.to_csv(HERE + '/tables/sec_exponent.csv', index=False); print(x.round(3).to_string())

def photons():
    rows = []
    for f in sorted(glob.glob(WORK + '/reduced/*_gamma_*.npz')):
        b, _, e, _t = os.path.basename(f)[:-4].split('_'); E = float(e[1:])
        d = np.load(f); n = len(d['edepDrift'])
        def cnt(m): return int(np.sum(m))
        rows.append(dict(board=b, E=E, n=n, n_drift=cnt(d['edepDrift'] > 0), n_amp=cnt(d['edepAmp'] > 0), n_back=cnt(d['nBackTracks'] > 0),
                         n_late=cnt(d['lateEdep_0.1'] > 0), n_back_or_late=cnt((d['nBackTracks'] > 0) | (d['lateEdep_0.1'] > 0)),
                         back_edep_keV_per_event=float(d['backEdepDrift'].mean() * 1e-3), drift_edep_keV_per_event=float(d['edepDrift'].mean() * 1e-3),
                         wall_hit=cnt(d['edepScintWall'] > 0)))
    df = pd.DataFrame(rows).sort_values(['E', 'board']); df.to_csv(HERE + '/tables/photons.csv', index=False); return df

if __name__ == '__main__':
    print(photons().to_string())
