"""by_share.py -- the same fits in bins of the Y share of the event (the width of the cloud, read in the view that has no asymmetry), data and simulation."""
import io, json, os
from contextlib import redirect_stdout
from pathlib import Path
H = Path(__file__).resolve().parent; old = (H / 'compare.json').read_text()
import numpy as np, pandas as pd
with redirect_stdout(io.StringIO()): import compare as Q
(H / 'compare.json').write_text(old); O, o, h, rng = Q.O, Q.o, Q.h, Q.rng; BINS = ((.2, .6), (.6, .9), (.9, 1.4)); out = {}
def line(n, f, a, s, w):
    v = h(f, a, s, w); e = np.std([h(f[i], a[i], s[i], w[i]) for i in (rng.integers(0, len(f), len(f)) for _ in range(150))], 0); out[n] = dict(n=len(f), v=v.tolist(), e=e.tolist())
    print(f'{n:44s} n {len(f):5d}  ' + '  '.join(f'{k} {x:+.3f}+-{y:.3f}' for k, x, y in zip(('B1', 'B2', 's0', 'As'), v, e)))
sim = pd.read_parquet(Path(os.environ['WORK_DATA']) / 'MX17_Geant/strip780/events.parquet').reset_index(drop=True)
for lo, hi in BINS:
    print(f'Y share {lo} to {hi}')
    for n, b in (('A', 'det3 June-15'), ('B', 'det2'), ('E', 'det4')):
        d = O.S.table(b); d = d[(d.s1.abs() < 3) & (d.a1.abs() < 1.5) & d.s1y.between(lo, hi)]; f = O.ph(o[n]['blind']['phase'], (d.c.values - 255.5) * .0078, (d.r.values - 255.5) * .0078)
        if len(d) > 200: line(f'chamber {n}, share {lo}-{hi}', f, d.a1.values, d.s1.values, np.ones(len(d)))
    for fn, e in sim[sim.s1y.between(lo, hi)].groupby('f'):
        w = 1 / np.sqrt(e.groupby('u').a1.transform('size').values); line(f'simulation, gap charge moved {fn:g}, share {lo}-{hi}', 2 * np.pi * e.u.values / 780, e.a1.values, e.s1.values, w)
json.dump(out, open(H / 'by_share.json', 'w'), indent=1)
