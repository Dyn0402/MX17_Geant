#!/usr/bin/env python
"""Scattering of the primary behind the board, from the Geant4 step printout of the primary (/tracking/verbose 1).

The ROOT output of mm_sim has no direction of the primary after the drift gas, so the step table of track 1 is read from
the stdout stream (G4 prints positions with 3 significant digits: 0.05 mm at |x| < 100 mm, so only normal incidence is
used). Per event with the primary reaching the SiPM wall:
  slope_gas   straight-line fit x(z), y(z) through the primary's steps in the drift gas (what the chamber measures)
  slope_back  line from the point where the primary leaves the board (enters the Rohacell) to where it enters the wall
  d_ang       slope_back - slope_gas   (projected angle, x and y views; includes board, Rohacell, back foil, 30 mm of air)
  d_pos       x at the wall entry minus the gas-line extrapolation to the same z (the pointing residual at the wall)
usage: angle_run.py <board new|old> <E_MeV> <nevents> <seed> [particle]
"""
import os, sys, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('WORK_DATA', '/media/ucla/work') + '/board_2026-12-14/g4-consequences'
sys.path.insert(0, HERE)
from run_point import make_table, FLAGS, SEEDOFF

def parse_stream(lines):
    ev = -1; cur = None; out = []
    isprim = False; rows = []
    def flush():
        if rows: out.append(list(rows))
    for ln in lines:
        if 'G4Track Information' in ln:
            if isprim: flush_rows = True
            if isprim and rows: out.append(list(rows))
            rows.clear()
            isprim = ('Track ID = 1,' in ln)
            continue
        if not isprim: continue
        p = ln.split('>', 1)[-1].split()
        if len(p) >= 9 and p[0].isdigit():
            try: rows.append((float(p[1]), float(p[2]), float(p[3]), float(p[4]), p[8]))
            except ValueError: pass
    if isprim and rows: out.append(list(rows))
    return out

def analyse(prim_tracks):
    res = []
    for rows in prim_tracks:
        v = np.array([[r[0], r[1], r[2]] for r in rows]); nxt = [r[4] for r in rows]
        gas = np.array([n == 'DriftGas' for n in nxt])
        if gas.sum() < 6: continue
        iw = [i for i, n in enumerate(nxt) if n == 'ScintWall_BlackTape1']
        ir = [i for i, n in enumerate(nxt) if n == 'PCB_Rohacell']
        if not iw or not ir: continue
        zg = v[gas, 2]
        if zg.max() - zg.min() < 5: continue
        cx = np.polyfit(zg, v[gas, 0], 1); cy = np.polyfit(zg, v[gas, 1], 1)
        pw = v[iw[0]]; pr = v[ir[0]]
        if abs(pw[0]) > 95 or abs(pw[1]) > 95: continue
        L = pw[2] - pr[2]
        if L < 10: continue
        sbx = (pw[0] - pr[0]) / L; sby = (pw[1] - pr[1]) / L
        res.append([sbx - cx[0], sby - cy[0], pw[0] - np.polyval(cx, pw[2]), pw[1] - np.polyval(cy, pw[2]), pr[0] - np.polyval(cx, pr[2]), pr[1] - np.polyval(cy, pr[2])])
    return np.array(res)

def main():
    board, E, nev, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    part = sys.argv[5] if len(sys.argv) > 5 else 'electron'
    tag = f'{board}_{part}_E{E:g}'
    run = f'{WORK}/angle/{tag}'; os.makedirs(run, exist_ok=True)
    make_table(f'{run}/table.csv', part, E, 0.0, nev, seed)
    open(f'{run}/v.mac', 'w').write(f'/tracking/verbose 1\n/run/beamOn {nev}\n')
    cmd = (f'source /home/dylan/Software/geant4-11.4.3/bin/geant4.sh; source /home/dylan/Software/root_6_40/bin/thisroot.sh; '
           f'cd {run}; {WORK}/build/mm_sim -m full -g ArIso -t 1 -n {nev} -s {seed*7+SEEDOFF[board]} '
           f'--primaries-table table.csv {FLAGS[board]}-o ev v.mac')
    p = subprocess.Popen(['bash', '-c', cmd], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    tracks = parse_stream(p.stdout); p.wait()
    r = analyse(tracks)
    os.makedirs(f'{WORK}/angle_reduced', exist_ok=True)
    np.save(f'{WORK}/angle_reduced/{tag}.npy', r)
    for f in os.listdir(run):
        if f.endswith('.root'): os.remove(f'{run}/{f}')
    print('done', tag, len(tracks), 'primary tracks', len(r), 'used')

if __name__ == '__main__': main()
