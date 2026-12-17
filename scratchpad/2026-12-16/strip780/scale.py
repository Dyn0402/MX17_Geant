"""scale.py -- data = constant + scale x simulated curve (odd for a1, even for s1; X-only statistics, interpolated), per chamber and session.
scale = 1 and constant = 0 for a1: the simulation reproduces the size. Phase: the blind plane, fitted to a1 with a sine over all sessions, so a1 is not free of tuning
(three phase parameters); s1 is. chi2 over 12 offset bins. Errors: bootstrap at fixed phase."""
import io, json, os
from contextlib import redirect_stdout
from pathlib import Path
import numpy as np, pandas as pd
H = Path(__file__).resolve().parent
with redirect_stdout(io.StringIO()): import compare as Q
t = pd.DataFrame(json.load(open(H / 'evaluate.json'))['table_xonly']); rng = np.random.default_rng(4); out = {}
def curve(fn, c):
    g = t[t.f == fn].set_index('u'); v = g['mean' if c == 'a1' else 'mean_s1']; sg = -1 if c == 'a1' else 1
    y = {0: 0. if c == 'a1' else v[0], 100: v[100], 200: (v[200] + sg * v[-200]) / 2, 300: v[300], 390: 0. if c == 'a1' else v[390]}
    x = np.array(sorted(y)); y = np.array([y[k] for k in x]); return lambda u: np.interp(np.abs(u), x, y) * (np.sign(u) if c == 'a1' else 1)
for n, b in (('A', 'det3 June-15'), ('B', 'det2'), ('E', 'det4')):
    d = Q.O.S.table(b); d = d[(d.s1.abs() < 3) & (d.a1.abs() < 1.5) & (d.s1y.abs() < 3)]
    for ss, e in d.groupby('sess'):
        if len(e) < 400: continue
        f = Q.O.ph(Q.o[n]['blind']['phase'], (e.c.values - 255.5) * .0078, (e.r.values - 255.5) * .0078); u = (np.mod(f + np.pi, 2 * np.pi) - np.pi) / (2 * np.pi) * 780; i = np.digitize(u, np.linspace(-390, 390, 13)) - 1
        for fn in (1., 0.):
            for c in ('a1', 's1'):
                X, y = np.c_[np.ones(len(u)), curve(fn, c)(u)], e[c].values; fit = lambda k: np.linalg.lstsq(X[k], y[k], rcond=None)[0]; v = fit(np.arange(len(u)))
                s = np.std([fit(rng.integers(0, len(u), len(u))) for _ in range(200)], 0); B = [j for j in range(12) if (i == j).sum() > 25]
                chi = lambda m: sum((y[i == j].mean() - m[i == j].mean()) ** 2 / (y[i == j].var() / (i == j).sum()) for j in B)
                o = dict(const=[v[0], s[0]], scale=[v[1], s[1]], chi2_fit=chi(X @ v), chi2_sim=chi(X[:, 1]), chi2_zero=chi(np.full(len(u), y.mean())), nbins=len(B)); out[f'{n} {ss} f{fn:g} {c}'] = o
                print(f"{n} {ss[5:27]:22s} gap charge {'moved' if fn else 'stays'} {c}: constant {v[0]:+.3f}+-{s[0]:.3f}  scale {v[1]:5.2f}+-{s[1]:.2f}   chi2 ({len(B)} bins): fit {o['chi2_fit']:.0f}, simulation as it is {o['chi2_sim']:.0f}, constant only {o['chi2_zero']:.0f}")
json.dump(out, open(H / 'scale.json', 'w'), indent=1, default=float)
