#!/usr/bin/env python
"""returning.py -- Paper I's Geant4 numbers on the current header (MX17_Geant dcb8e88, 2026-12-17).

Paper I v5 (Sec. 2.3) and the technical report (T2c) quote, for electrons and positrons of 2-18 MeV at 0/20/30 deg on
the chamber (the 42 points of reports/board_2026-12-14/jobs/jobs_main.txt, 30000 events each, -m full -g ArIso):
  * the fraction of events with a track returning into the drift gas (0.556 % in reports/mesh_2026-12-14, header 1eaefe9);
  * that this fraction does not change when the board is made three times thicker (0.46 vs 0.47 %,
    reports/board_2026-12-14, header e932346 with the old mesh).
Both were run before the header was completed (window/back foil 60 um + 0.2 um Al, 486/780 um strips, field-cage rings,
pillars 0.6 mm, Ni/Au on L3, open pad vias). This reruns the same points, same seeds, with
reports/board_2026-12-14/run_point.py on the dcb8e88 build: 'new' = production board, 'old' = --cad-board (1.70 mm body,
everything else current).

usage: returning.py <reduced dir, dcb8e88> <reduced dir, 1eaefe9 new-mesh set>  -> returning.json, returning.md here
"""
import glob, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C, M = sys.argv[1], sys.argv[2]


def load(files):
    d = {}
    for f in files:
        z = np.load(f)
        for k in ('nBackTracks', 'primBack', 'edepDrift', 'edepPCB', 'primInScintWall'):
            d.setdefault(k, []).append(z[k])
    return {k: np.concatenate(v) for k, v in d.items()}


def frac(m):
    p = float(np.mean(m)); return p, float(np.sqrt(p * (1 - p) / len(m)))


def mean(x):
    return float(np.mean(x)), float(np.std(x) / np.sqrt(len(x)))


pts = sorted(os.path.basename(f)[4:] for f in glob.glob(f'{C}/new_*_E*_th*.npz'))
sets = {'dcb8e88, production board': [f'{C}/new_{p}' for p in pts],
        'dcb8e88, CAD 1.70 mm board': [f'{C}/old_{p}' for p in pts],
        '1eaefe9, production board (Paper I source)': [f'{M}/new_{p}' for p in pts]}
out = {}
for name, files in sets.items():
    assert all(os.path.exists(f) for f in files), name
    d = load(files)
    out[name] = dict(events=len(d['edepDrift']), returning=frac(d['nBackTracks'] > 0), primary_returns=frac(d['primBack'] > 0),
                     drift_edep=mean(d['edepDrift']), board_edep=mean(d['edepPCB']), reaches_wall=frac(d['primInScintWall'] > 0))
json.dump(out, open(f'{HERE}/returning.json', 'w'), indent=1)
L = ['| set | events | track returning into the gas | primary returns | drift-gas deposit | board deposit | primary reaches the wall |',
     '|---|---|---|---|---|---|---|']
for n, r in out.items():
    L.append(f"| {n} | {r['events']} | {100*r['returning'][0]:.3f} ± {100*r['returning'][1]:.3f} % | "
             f"{100*r['primary_returns'][0]:.3f} ± {100*r['primary_returns'][1]:.3f} % | {r['drift_edep'][0]:.5g} ± {r['drift_edep'][1]:.2g} | "
             f"{r['board_edep'][0]:.5g} ± {r['board_edep'][1]:.2g} | {100*r['reaches_wall'][0]:.2f} ± {100*r['reaches_wall'][1]:.2f} % |")
open(f'{HERE}/returning.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
