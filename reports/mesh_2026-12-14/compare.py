#!/usr/bin/env python
"""Compare the chamber with the mesh of the microscope sample (11 um slab, 0.0018 g/cm2) and with the Asada MS-400/19
mesh calendered to 23 um (0.0071 g/cm2), on the points of reports/board_2026-12-14 (production board in both).

usage: compare.py <reduced dir, old mesh> <reduced dir, new mesh>   -> compare.json, compare.md next to this file
The reduced files come from reports/board_2026-12-14/run_point.py (BOARD_SCAN_WORK selects the build).
"""
import glob, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
A, B = sys.argv[1], sys.argv[2]


def stats(files):
    d = {}
    for f in files:
        z = np.load(f)
        for k in z.files:
            d.setdefault(k, []).append(z[k])
    return {k: np.concatenate(v) for k, v in d.items()}


def mean_err(x):
    return float(np.mean(x)), float(np.std(x) / np.sqrt(len(x)))


def frac_err(m):
    p = float(np.mean(m)); return p, float(np.sqrt(p * (1 - p) / len(m)))


def row(name, fa, fb, unit, kind):
    (a, ea), (b, eb) = fa, fb
    d, ed = b - a, float(np.hypot(ea, eb))
    return dict(quantity=name, unit=unit, old=a, old_err=ea, new=b, new_err=eb, diff=d, diff_err=ed,
                ratio=(b / a if a else None), kind=kind)


out = {}
groups = {'electrons and positrons, 2-18 MeV, 0/20/30 deg': ('electron', 'positron'),
          'photons, 2-20 MeV': ('gamma',)}
for title, parts in groups.items():
    fb = sorted(f for p in parts for f in glob.glob(f'{B}/new_{p}_E*_th*.npz'))
    fa = [f'{A}/' + os.path.basename(f) for f in fb]          # the same points, old mesh
    assert fb and all(os.path.exists(f) for f in fa), 'a point is missing in the old-mesh set'
    a, b = stats(fa), stats(fb)
    rows = [dict(quantity='events', unit='', old=len(a['edepDrift']), new=len(b['edepDrift']), kind='n')]
    q = lambda k, s=1.0: (mean_err(a[k] * s), mean_err(b[k] * s))
    # the unit of the edep branches is read from the data: the drift-gas deposit of a charged track is ~8.7 keV
    rows.append(row('mean deposit in the drift gas', *q('edepDrift'), 'tree units', 'mean'))
    rows.append(row('mean deposit in the mesh', *q('edepMicromesh'), 'tree units', 'mean'))
    rows.append(row('mean deposit in the amplification gas', *q('edepAmp'), 'tree units', 'mean'))
    rows.append(row('mean primary electrons in the drift gas', *q('nPrimDrift'), '', 'mean'))
    rows.append(row('events with energy in the drift gas', frac_err(a['edepDrift'] > 0), frac_err(b['edepDrift'] > 0), 'fraction', 'frac'))
    rows.append(row('events with a track returning into the gas', frac_err(a['nBackTracks'] > 0), frac_err(b['nBackTracks'] > 0), 'fraction', 'frac'))
    rows.append(row('events where the primary itself returns', frac_err(a['primBack'] > 0), frac_err(b['primBack'] > 0), 'fraction', 'frac'))
    rows.append(row('mean drift-gas deposit of returning tracks', *q('backEdepDrift'), 'tree units', 'mean'))
    rows.append(row('events with a late cluster (> 0.1 ns behind the primary)', frac_err(a['lateN_0.1'] > 0), frac_err(b['lateN_0.1'] > 0), 'fraction', 'frac'))
    rows.append(row('mean deposit in the readout board', *q('edepPCB'), 'tree units', 'mean'))
    rows.append(row('mean deposit in the scintillator wall', *q('edepScintWall'), 'tree units', 'mean'))
    rows.append(row('mean deposit in LS1 + LS2', (mean_err(a['edepLS1'] + a['edepLS2'])), (mean_err(b['edepLS1'] + b['edepLS2'])), 'tree units', 'mean'))
    rows.append(row('events where the primary reaches the wall', frac_err(a['primInScintWall'] > 0), frac_err(b['primInScintWall'] > 0), 'fraction', 'frac'))
    out[title] = rows

# per-energy returning-track fraction for electrons at 0 deg
per = []
for f in sorted((f'{A}/' + os.path.basename(x) for x in glob.glob(f'{B}/new_electron_E*_th0.npz')), key=lambda s: float(os.path.basename(s).split('_E')[1].split('_')[0])):
    g = f'{B}/' + os.path.basename(f)
    za, zb = np.load(f), np.load(g)
    E = float(os.path.basename(f).split('_E')[1].split('_')[0])
    per.append(dict(E_MeV=E, back_old=frac_err(za['nBackTracks'] > 0), back_new=frac_err(zb['nBackTracks'] > 0),
                    drift_old=mean_err(za['edepDrift']), drift_new=mean_err(zb['edepDrift'])))
out['electrons at 0 deg, per energy'] = per
json.dump(out, open(f'{HERE}/compare.json', 'w'), indent=1)

L = []
for title in groups:
    L += [f'### {title}', '', '| quantity | old mesh | new mesh | difference |', '|---|---|---|---|']
    for r in out[title]:
        if r['kind'] == 'n':
            L.append(f"| events | {r['old']} | {r['new']} | |"); continue
        if r['kind'] == 'frac':
            L.append(f"| {r['quantity']} | {100*r['old']:.3f} ± {100*r['old_err']:.3f} % | {100*r['new']:.3f} ± {100*r['new_err']:.3f} % | "
                     f"{100*r['diff']:+.3f} ± {100*r['diff_err']:.3f} |")
        else:
            rel = f" ({100*(r['ratio']-1):+.1f} %)" if r['ratio'] else ''
            L.append(f"| {r['quantity']} ({r['unit']}) | {r['old']:.5g} ± {r['old_err']:.2g} | {r['new']:.5g} ± {r['new_err']:.2g} | "
                     f"{r['diff']:+.3g} ± {r['diff_err']:.2g}{rel} |")
    L.append('')
L += ['### electrons at 0 deg, per energy', '', '| E (MeV) | returning-track fraction, old (%) | new (%) | drift-gas deposit, old | new |', '|---|---|---|---|---|']
for p in per:
    L.append(f"| {p['E_MeV']:g} | {100*p['back_old'][0]:.2f} ± {100*p['back_old'][1]:.2f} | {100*p['back_new'][0]:.2f} ± {100*p['back_new'][1]:.2f} | "
             f"{p['drift_old'][0]:.5g} ± {p['drift_old'][1]:.2g} | {p['drift_new'][0]:.5g} ± {p['drift_new'][1]:.2g} |")
open(f'{HERE}/compare.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
