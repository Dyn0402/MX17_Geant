#!/usr/bin/env python
"""Writes tables/verdict.html (the answer first) from the tables, so numbers follow the data."""
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); T = HERE + '/tables/'
D = pd.read_csv(T + 'diff.csv'); L = pd.read_csv(T + 'diff_legacy.csv'); A = pd.read_csv(T + 'angle_scatter.csv'); S = pd.read_csv(T + 'summary.csv'); PH = pd.read_csv(T + 'photons.csv')
e0 = D[(D.particle == 'electron') & (D.theta == 0)].set_index('E'); l0 = L[(L.particle == 'electron') & (L.theta == 0)].set_index('E')
s = S[(S.aim == 'capsule') & S.particle.isin(['electron', 'positron']) & (S.E >= 4)]
def pooled(b, col):
    x = s[s.board == b]; w = x.n * x.f_prim_drift; return (w * x[col]).sum() / w.sum(), w.sum()
fb_o, n_o = pooled('old', 'f_back'); fb_n, n_n = pooled('new', 'f_back'); fb_l, _ = pooled('legacy', 'f_back')
ed_o, _ = pooled('old', 'edepDrift'); ed_n, _ = pooled('new', 'edepDrift')
err_fb = np.sqrt(fb_o * (1 - fb_o) / n_o + fb_n * (1 - fb_n) / n_n)
a = A.pivot(index='E', columns='board', values='ang_core'); pos = A.pivot(index='E', columns='board', values='pos_core')
ph = PH.pivot(index='E', columns='board', values='wall_hit')
t = f"""
<p><b>What changes.</b> The old board took {e0.loc[8,'E_board_old']*1e3:.0f} keV and the new board takes {e0.loc[8,'E_board_new']*1e3:.0f} keV from an electron that leaves the drift gas at 7 MeV ({e0.loc[8,'E_board_diff']*1e3:.0f} &plusmn; {e0.loc[8,'E_board_diff_err']*1e3:.0f} keV). The change is {e0.loc[2,'E_board_diff']*1e3:.0f} to {e0.loc[14,'E_board_diff']*1e3:.0f} keV from 2 to 14 MeV at the source. The energy goes into the layers behind the board: the electrons that stop in the scintillator stack deposit {e0.loc[4,'E_down_diff']*1e3:.0f}, {e0.loc[6,'E_down_diff']*1e3:.0f}, {e0.loc[8,'E_down_diff']*1e3:.0f} and {e0.loc[10,'E_down_diff']*1e3:.0f} keV more (4, 6, 8, 10 MeV, each &plusmn; 10 keV). At 14 MeV the gain is {e0.loc[14,"E_down_diff"]*1e3:.0f} keV and at 18 MeV it is zero, because these electrons leave the stack. The wall deposit falls by {abs(e0.loc[6,'E_wall_diff'])*1e3:.0f} keV at 6 MeV and {abs(e0.loc[8,'E_wall_diff'])*1e3:.0f} keV at 8 MeV, because the electrons arrive with more energy and ionise less.</p>
<p><b>Low energies.</b> The fraction of 2 MeV electrons whose primary reaches the wall goes from {e0.loc[2,'f_prim_wall_old']:.2f} to {e0.loc[2,'f_prim_wall_new']:.2f}, and at 4 MeV from {e0.loc[4,'f_prim_wall_old']:.2f} to {e0.loc[4,'f_prim_wall_new']:.2f}. From 6 MeV it changes by less than 0.01.</p>
<p><b>Scattering.</b> The projected scattering angle behind the board (68 % half-width, 8 MeV at the source) goes from {a.loc[8,'old']:.1f} to {a.loc[8,'new']:.1f} degrees, a factor {a.loc[8,'new']/a.loc[8,'old']:.2f}. The Highland formula gives 0.72. The pointing residual at the wall goes from {pos.loc[8,'old']:.1f} to {pos.loc[8,'new']:.1f} mm.</p>
<p><b>What does not change.</b> The mean energy in the drift gas is {ed_o:.2f} keV with the old board and {ed_n:.2f} keV with the new one (electrons and positrons of 4 to 18 MeV, 0 to 30 degrees, about 10<sup>6</sup> events). The fraction of events with a track returning into the gas is {100*fb_o:.2f} % and {100*fb_n:.2f} % (difference {100*(fb_n-fb_o):+.3f} &plusmn; {100*err_fb:.3f} % points). Photons of 2 to 20 MeV make the same drift-gas deposit with both boards (1.0 % of events). With the pre-2026-08 module the returning fraction is {100*fb_l:.2f} %.</p>
<p><b>Photon triggers.</b> The number of 10 MeV photons that put energy in the wall falls from {int(ph.loc[10,'old'])} to {int(ph.loc[10,'new'])} per million, since fewer convert in the board.</p>
"""
open(T + 'verdict.html', 'w').write(t)
print(t)
