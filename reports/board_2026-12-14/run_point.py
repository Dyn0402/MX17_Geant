#!/usr/bin/env python
"""Run mm_sim (-m full -g ArIso) for one point and reduce the event file to a small npz.

usage: run_point.py <board: new|old> <particle> <E_MeV> <theta_deg> <nevents> <seed> [outdir] [aim: capsule|axis]

The impact point is sampled from a primaries table (a +-15.6 mm square around the chamber axis in x and y, so every
pad / resistive-strip phase is sampled, and the track crosses the axis at mid drift gas for any angle theta_x).
The same table (same seed) is used for the old and the new board. The ROOT event file is deleted after the reduction.
"""
import os, sys, subprocess, numpy as np, uproot

HERE = os.path.dirname(os.path.abspath(__file__))
# BOARD_SCAN_WORK points at another work directory with its own build/mm_sim (used for the mesh comparison,
# reports/mesh_2026-12-14).
WORK = os.environ.get('BOARD_SCAN_WORK') or os.environ.get('WORK_DATA', '/media/ucla/work') + '/board_2026-12-14/g4-consequences'
SIM = WORK + '/build/mm_sim'
SEEDOFF = {'new': 0, 'old': 1, 'legacy': 2}
FLAGS = {'new': '', 'old': '--cad-board ', 'legacy': '--legacy-geometry '}   # production board / CAD 1.70 mm board / pre-2026-08 module
GUN_TO_MID_DRIFT_MM = 236.5   # He3 gas centre -> middle of the drift gas (geometry dump)

def make_table(path, part, E, th, n, seed, aim='capsule'):
    rng = np.random.default_rng(seed)
    t = np.radians(th)
    # 'capsule': the track starts at the capsule centre (as in the experiment), so it crosses the capsule, the air and
    # reaches the chamber at x = L tan(theta). 'axis': it starts off-axis so as to cross the chamber axis (no capsule).
    x0 = -np.tan(t) * GUN_TO_MID_DRIFT_MM if aim == 'axis' else 0.0
    dx = x0 + rng.uniform(-15.6, 15.6, n); dy = rng.uniform(-15.6, 15.6, n)
    with open(path, 'w') as f:
        f.write('# event particle E ux uy uz dx dy\n')
        for i in range(n):
            f.write(f'{i} {part} {E} {np.sin(t):.6f} 0 {np.cos(t):.6f} {dx[i]:.3f} {dy[i]:.3f}\n')

def reduce_file(root, nev):
    f = uproot.open(root)
    e = f['EventTree'].arrays(library='np')
    order = np.argsort(e['eventID']); 
    out = {}
    for k in ['edepDrift','edepAmp','nPrimDrift','nPrimAmp','nClusDrift','nClusAmp','edepHe3Gas','edepMylar','edepCathode',
              'edepMicromesh','edepPCB','edepPCBKapton','edepPCBCu','edepPCBFR4','edepPCBRohacell','edepScintWall',
              'edepScintTape','edepScintAlFoil','edepLS1','edepLS2','edepLSCFRP','primInPCB','primInScintWall','primInLS1',
              'primInLS2','primInDrift','primInAmp','vertexX','vertexY']:
        out[k] = np.asarray(e[k], dtype=np.float32)[order]
    evid = np.asarray(e['eventID'])[order]
    n = len(evid)
    c = f['ClusterTree'].arrays(['eventID','trackID','parentID','z','time','edep','ke','nPrimary','volume'], library='np')
    ev = np.asarray(c['eventID']); tid = np.asarray(c['trackID']); z = np.asarray(c['z']); t = np.asarray(c['time'])
    ed = np.asarray(c['edep']); ke = np.asarray(c['ke']); npri = np.asarray(c['nPrimary'])
    amp = (np.asarray(c['volume']) == 'AmpGas')
    # event index 0..n-1 (eventIDs are 0..n-1 already)
    ei = np.searchsorted(evid, ev)
    def bc(w, mask): return np.bincount(ei[mask], weights=w[mask], minlength=n)
    # --- primary in the drift gas: entering / leaving kinetic energy, time-vs-z line
    pm = (tid == 1) & (~amp)
    idx = np.nonzero(pm)[0]
    keIn = np.full(n, np.nan); keOut = np.full(n, np.nan)
    if len(idx):
        e_p = ei[idx]
        first = np.r_[True, e_p[1:] != e_p[:-1]]; last = np.r_[e_p[1:] != e_p[:-1], True]
        keIn[e_p[first]] = ke[idx[first]]; keOut[e_p[last]] = ke[idx[last]]
    out['keIn'] = keIn.astype(np.float32); out['keOut'] = keOut.astype(np.float32)
    N = bc(np.ones_like(z), pm); Sz = bc(z, pm); St = bc(t, pm); Szz = bc(z*z, pm); Szt = bc(z*t, pm)
    with np.errstate(all='ignore'):
        den = N*Szz - Sz**2
        b = (N*Szt - Sz*St)/den; a = (St - b*Sz)/N
    ok = (N >= 5) & (den > 0)
    dt = t - (a[ei] + b[ei]*z)          # delay of every cluster behind the primary's own time at that z [ns]
    dt = np.where(ok[ei], dt, np.nan)
    notp = ~pm
    for thr in (0.05, 0.1, 0.2):
        m = notp & (dt > thr) & (~amp)
        out[f'lateEdep_{thr}'] = bc(ed, m).astype(np.float32)
        out[f'lateN_{thr}'] = bc(np.ones_like(ed), m).astype(np.float32)
    # primary's own late clusters (primary returning) are included above because pm excludes only amp; add amp
    # --- returning tracks: >= 2 clusters, net motion toward -z, KE at first cluster > 50 keV
    key = ev.astype(np.int64)*1000000 + tid
    u, first_i, inv, cnt = np.unique(key, return_index=True, return_inverse=True, return_counts=True)
    last_i = np.r_[first_i[1:], len(key)] - 1 if np.all(np.diff(key) != 0) else None
    # clusters of one track are contiguous in the file (a track is tracked to its end before the next one), but a
    # track can appear in two volumes; use first/last occurrence from the sorted-unique index arrays instead.
    last_i = len(key) - 1 - np.unique(key[::-1], return_index=True)[1]
    dz = z[last_i] - z[first_i]
    back = (cnt >= 2) & (dz < -0.5) & (ke[first_i] > 0.05)
    cb = back[inv]
    out['nBackTracks'] = np.bincount(ei[first_i][back], minlength=n).astype(np.float32)
    out['backEdepDrift'] = bc(ed, cb & ~amp).astype(np.float32)
    out['backEdepAmp'] = bc(ed, cb & amp).astype(np.float32)
    out['backNPrimDrift'] = bc(npri.astype(float), cb & ~amp).astype(np.float32)
    out['backNPrimAmp'] = bc(npri.astype(float), cb & amp).astype(np.float32)
    # primary itself returning
    out['primBack'] = np.bincount(ei[first_i][back & ((u % 1000000) == 1)], minlength=n).astype(np.float32)
    # energy of the clusters near the mesh from non-primary tracks (z within 1 mm of the mesh side of the drift gas)
    out['nClusters'] = np.bincount(ei, minlength=n).astype(np.float32)
    return out

def main():
    board, part, E, th, nev, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    outdir = sys.argv[7] if len(sys.argv) > 7 else WORK + '/reduced'
    os.makedirs(outdir, exist_ok=True)
    aim = sys.argv[8] if len(sys.argv) > 8 else 'capsule'
    tag = f'{board}_{part}_E{E:g}_th{th:g}' + ('' if aim == 'capsule' else '_axis')
    run = f'{WORK}/runs/{tag}'
    os.makedirs(run, exist_ok=True)
    tab = f'{run}/table.csv'
    make_table(tab, part, E, th, nev, seed, aim)
    cmd = (f'source /home/dylan/Software/geant4-11.4.3/bin/geant4.sh; source /home/dylan/Software/root_6_40/bin/thisroot.sh; '
           f'cd {run}; {SIM} -m full -g ArIso -t 1 -n {nev} -s {seed*7+SEEDOFF[board]} --primaries-table table.csv '
           f'{FLAGS[board]}-o ev > sim.log 2>&1')
    subprocess.run(['bash', '-c', cmd], check=True)
    root = [f'{run}/{x}' for x in os.listdir(run) if x.endswith('.root')][0]
    out = reduce_file(root, nev)
    np.savez_compressed(f'{outdir}/{tag}.npz', **out)
    os.remove(root)
    os.remove(tab)
    print('done', tag, len(out['edepDrift']))

if __name__ == '__main__':
    main()
