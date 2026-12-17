"""compare.py -- the simulated asymmetry and sharing against chambers A, B, E, with the same two-harmonic fit on both, at the same sharing.
Data: survey events of nTof_x17 rerun/paper1_gap/xasym_registration with the blind phase (fitted to the asymmetry only)."""
import json, os, sys
from pathlib import Path
import numpy as np, pandas as pd
R = Path.home() / 'PycharmProjects/nTof_x17/rerun/paper1_gap/xasym_registration'; sys.path.insert(0, str(R)); os.chdir(R); import one_phase as O
H = Path(__file__).resolve().parent if '__file__' in dir() else Path('.'); o = json.load(open(R / 'results/one_phase.json')); rng = np.random.default_rng(2); out = {}
def h(f, a, s, w):
    A = np.linalg.lstsq(np.c_[np.ones(len(f)), np.sin(f), np.sin(2 * f)] * w[:, None], a * w, rcond=None)[0]; B = np.linalg.lstsq(np.c_[np.ones(len(f)), np.cos(f), np.cos(2 * f)] * w[:, None], s * w, rcond=None)[0]
    return np.r_[A[1:], B]
def show(n, f, a, s, s1y, w):
    v = h(f, a, s, w); e = np.std([h(f[i], a[i], s[i], w[i]) for i in (rng.integers(0, len(f), len(f)) for _ in range(150))], 0)
    out[n] = dict(zip(('B1', 'B2', 's0', 'As', 'A2'), map(list, zip(v.tolist(), e.tolist()))), n=len(f), s1y=float(np.mean(s1y)))
    print(f'{n:34s} n {len(f):6d} mean Y share {np.mean(s1y):.2f}  ' + '  '.join(f'{k} {x:+.3f}+-{y:.3f}' for k, x, y in zip(('B1', 'B2', 's0', 'As', 'A2'), v, e)))
for n, b in (('A', 'det3 June-15'), ('B', 'det2'), ('E', 'det4')):
    d = O.S.table(b); d = d[(d.s1.abs() < 3) & (d.a1.abs() < 1.5) & (d.s1y.abs() < 3)]
    for ss, e in d.groupby('sess'):
        if len(e) < 400: continue
        f = O.ph(o[n]['blind']['phase'], (e.c.values - 255.5) * .0078, (e.r.values - 255.5) * .0078); show(f'{n} {ss[5:27]}', f, e.a1.values, e.s1.values, e.s1y.values, np.ones(len(e)))
d = pd.read_parquet(Path(os.environ['WORK_DATA']) / 'MX17_Geant/strip780/events.parquet').reset_index(drop=True)
for (r, fn), e in d.groupby(['rho', 'f']):
    w = 1 / np.sqrt(e.groupby('u').a1.transform('size').values); show(f'simulation, gap charge moved {fn:g}', 2 * np.pi * e.u.values / 780, e.a1.values, e.s1.values, e.s1y.values, w)
json.dump(out, open(H / 'compare.json', 'w'), indent=1)
