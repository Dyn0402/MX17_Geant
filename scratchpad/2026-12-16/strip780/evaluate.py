"""evaluate.py -- asymmetry a1 and sharing s1 of the simulated X view against the strip offset, with the estimator and the cuts of the data survey
(asym_lib.load, matched X/Y events, r5lib edge cut; nTof_x17 rerun/paper1_gap/xasym_registration/survey.py), and against chambers A, B, E.
a1 = alpha(+x neighbour) - alpha(-x neighbour), s1 = their sum, s1y the same sum in Y. Harmonics: a1 = B1 sin f + B2 sin 2f, s1 = s0 + As cos f,
f = 2 pi u / 780, with the mirror symmetry of the offset (a1 odd, s1 even) used as a constraint.
"matched" = the data's selection; "X only" = no condition on the Y view, about four times the events, other selection."""
import glob, json, os, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
H = Path(__file__).resolve().parent; sys.path.insert(0, str(H.parents[1] / '2026-10-19/asym_deck')); import asym_lib as L
W = Path(os.environ['WORK_DATA']) / 'MX17_Geant/strip780'
rows, XO = [], []
for f in sorted(glob.glob(f'{W}/npz/*_x.npz')):
    u, fn, rho, ang, s = re.match(r'u(-?\d+)_f([\d.]+)_r([\d.]+)_(\w+)_s(\d+)_x', Path(f).name).groups()
    if not os.path.exists(f.replace('_x.npz', '_y.npz')): continue
    fy = f.replace('_x.npz', '_y.npz'); x = L.load(f, veto=False); y = L.load(fy, veto=False) if len(np.load(fy)['p']) else None   # 10 deg in y: almost no clean Y
    i, j = [], []
    if y is not None: _, i, j = np.intersect1d(x['ev'], y['ev'], return_indices=True)
    XO.append(pd.DataFrame(dict(u=float(u), f=float(fn), rho=float(rho), a1=x['al'][-1] - x['al'][1], s1=x['al'][-1] + x['al'][1])))
    if len(i): rows.append(pd.DataFrame(dict(u=float(u), f=float(fn), rho=float(rho), ang=ang, seed=int(s), a1=(x['al'][-1] - x['al'][1])[i], s1=(x['al'][-1] + x['al'][1])[i],
                                  ay=(y['al'][-1] - y['al'][1])[j], s1y=(y['al'][-1] + y['al'][1])[j])))
d = pd.concat(rows); d = d[(d.s1.abs() < 3) & (d.a1.abs() < 1.5) & (d.s1y.abs() < 3)]; d.to_parquet(W / 'events.parquet'); out = {}
g = d.groupby(['rho', 'f', 'u']); t = g[['a1', 's1', 'ay', 's1y']].mean(); t['n'] = g.size()
for c in ('a1', 's1', 'ay'): t['e_' + c] = g[c].std() / np.sqrt(t.n)
print(t.round(4).to_string())
rng = np.random.default_rng(1)


def harm(e):
    p = 2 * np.pi * e.u.values / 780; A = np.c_[np.sin(p), np.sin(2 * p)]; B = np.c_[np.ones(len(p)), np.cos(p), np.cos(2 * p)]
    w = 1 / np.sqrt(e.groupby('u').a1.transform('size').values)                        # every offset counts once
    return np.r_[np.linalg.lstsq(A * w[:, None], e.a1.values * w, rcond=None)[0], np.linalg.lstsq(B * w[:, None], e.s1.values * w, rcond=None)[0]]


X = pd.concat(XO); X = X[(X.s1.abs() < 3) & (X.a1.abs() < 1.5)]
for sel, (rho, f), e in [(n, k, e) for n, D in (('matched', d), ('X only', X)) for k, e in D.groupby(['rho', 'f'])]:
    if e.u.nunique() < 5: continue
    e = e.reset_index(drop=True); h = harm(e); s = np.std([harm(e.iloc[rng.integers(0, len(e), len(e))]) for _ in range(200)], 0)
    out[f'{sel} rho{rho:g}_f{f:g}'] = {k: [float(a), float(b)] for k, a, b in zip(('B1', 'B2', 's0', 'As', 'A2'), h, s)} | dict(n=len(e))
    print(f'{sel}: rho {rho:g} MOhm/sq, funnel {f:g}: n {len(e)}  ' + '  '.join(f'{k} {a:+.3f}+-{b:.3f}' for k, a, b in zip(('B1', 'B2', 's0', 'As', 'A2'), h, s)))
q = X.groupby(['rho', 'f', 'u']); t2 = q.a1.agg(['mean', 'sem', 'size']).join(q.s1.agg(['mean', 'sem']), rsuffix='_s1'); print('X only (no condition on Y)'); print(t2.round(4).to_string()); out['table_xonly'] = t2.reset_index().to_dict('records')
out['table'] = t.reset_index().to_dict('records'); json.dump(out, open(H / 'evaluate.json', 'w'), indent=1)
