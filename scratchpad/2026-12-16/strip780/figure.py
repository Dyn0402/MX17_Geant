"""figure.py -- simulated and measured asymmetry and sharing against the strip offset (matched selection on both) -> strip780.png"""
import io, os
from contextlib import redirect_stdout
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = Path(__file__).resolve().parent
with redirect_stdout(io.StringIO()): import compare as Q
plt.rcParams.update({'font.size': 10.5}); BL, OR, G = '#257de0', '#f47230', '#52514e'
d = pd.read_parquet(Path(os.environ['WORK_DATA']) / 'MX17_Geant/strip780/events.parquet')
m = d[d.u == 200].assign(u=-200.); d = pd.concat([d[d.u != -200], *[d[d.u.isin([100., 200., 300.])].assign(u=lambda e: -e.u, a1=lambda e: -e.a1)]])     # mirror image
fig, ax = plt.subplots(2, 3, figsize=(10.4, 6), dpi=160, sharex=True, sharey='row', constrained_layout=True)
for k, (n, b, sel, lab) in enumerate((('A', 'det3 June-15', 'det2_det3', 'Chamber A, 22 June'), ('B', 'det2', 'det2_det3', 'Chamber B, 22 June'), ('E', 'det4', 'det4_day', 'Chamber E, 24 June'))):
    e = Q.O.S.table(b); e = e[(e.s1.abs() < 3) & (e.a1.abs() < 1.5) & (e.s1y.abs() < 3) & e.sess.str.contains(sel)]
    f = Q.O.ph(Q.o[n]['blind']['phase'], (e.c.values - 255.5) * .0078, (e.r.values - 255.5) * .0078); u = (np.mod(f + np.pi, 2 * np.pi) - np.pi) / (2 * np.pi) * 780; i = np.digitize(u, np.linspace(-390, 390, 13)) - 1
    for q, c in enumerate(('a1', 's1')):
        a = ax[q, k]; a.axhline(0, color='#c9c8c0', lw=.8) if not q else None
        r = [(u[i == j].mean(), e[c].values[i == j].mean(), e[c].values[i == j].std() / (i == j).sum() ** .5) for j in range(12) if (i == j).sum() > 25]
        for fn, col, l in ((1., OR, 'simulation, gap charge moved to the strip'), (0., BL, 'simulation, gap charge stays')):
            g = d[d.f == fn].groupby('u')[c].agg(['mean', 'sem']); a.fill_between(g.index, g['mean'] - g['sem'], g['mean'] + g['sem'], color=col, alpha=.2, lw=0); a.plot(g.index, g['mean'], color=col, lw=2, label=l)
        a.errorbar(*np.array(r).T[:2], yerr=np.array(r).T[2], fmt='o', color=G, ms=5.5, label='data'); a.spines[['top', 'right']].set_visible(False)
    ax[0, k].set_title(lab, fontsize=11); ax[1, k].set(xticks=[-390, -195, 0, 195, 390], xlabel='pad center − strip center (µm)')
ax[0, 0].set_ylabel('asymmetry (right − left)'); ax[1, 0].set_ylabel('sharing (right + left)'); h, l = ax[0, 0].get_legend_handles_labels(); fig.legend(h, l, frameon=False, ncol=3, loc='outside upper center', fontsize=9.5)
fig.savefig(H / 'strip780.png')
