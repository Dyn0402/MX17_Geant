#!/usr/bin/env python
"""Build report.html from tables/*.csv and figures/*.png (run summarize.py, derive.py, make_figures.py first)."""
import os, numpy as np, pandas as pd, html
HERE = os.path.dirname(os.path.abspath(__file__)); T = HERE + '/tables/'
def rd(f):
    p = T + f
    return pd.read_csv(p) if os.path.exists(p) else pd.DataFrame()
S, D, DL = rd('summary.csv'), rd('diff.csv'), rd('diff_legacy.csv')
ANG, SEC, EXC = rd('angle_scatter.csv'), rd('sec_exponent.csv'), rd('expect_collision.csv')
HL = rd('expect_highland.csv')

def pm(v, e, nd=3):
    return f'{v:.{nd}f} &plusmn; {e:.{nd}f}' if np.isfinite(v) and np.isfinite(e) else '-'
def table(rows, header):
    h = ''.join(f'<th>{c}</th>' for c in header)
    b = ''.join('<tr>' + ''.join(f'<td>{c}</td>' for c in r) + '</tr>' for r in rows)
    return f'<table><tr>{h}</tr>{b}</table>'
def sel(df, particle='electron', theta=0, aim='capsule'):
    if df.empty: return df
    return df[(df.particle == particle) & (df.theta == theta) & (df.aim == aim)].sort_values('E')
def fig(name, cap):
    return f'<figure><img src="figures/{name}" width="860"><figcaption>{cap}</figcaption></figure>' if os.path.exists(HERE + '/figures/' + name) else ''

def sec_energy(df, title, ref='old'):
    d = sel(df)
    rows = [[f'{r.E:g}', f'{r.keIn_new:.2f}', pm(r.E_board_old, r.E_board_old_diff_err / 1.4 if False else 0, 3).split(' ')[0], f'{r.E_board_new:.3f}', pm(r.E_board_diff, r.E_board_diff_err),
             pm(r.E_down_diff, r.E_down_diff_err), pm(r.E_scint_diff, r.E_scint_diff_err), pm(r.E_wall_diff, r.E_wall_diff_err, 3), pm(r.E_ls1_diff, r.E_ls1_diff_err)] for r in d.itertuples()] if not d.empty else []
    return f'<h3>{title}</h3>' + table(rows, ['E at source [MeV]', 'E of primary entering drift gas [MeV]', f'board deposit {ref} [MeV]', 'board deposit new [MeV]', 'change in board [MeV]', 'change downstream total [MeV]', 'change wall+LS1+LS2 [MeV]', 'change wall [MeV]', 'change LS1 [MeV]'])

def sec_reach(df, ref):
    d = sel(df)
    rows = [[f'{r.E:g}', f'{r.f_prim_wall_old:.3f}', f'{r.f_prim_wall_new:.3f}', f'{r.f_prim_ls1_old:.3f}', f'{r.f_prim_ls1_new:.3f}', f'{r.f_prim_ls2_old:.3f}', f'{r.f_prim_ls2_new:.3f}', f'{r.f_wall_trig_old:.3f}', f'{r.f_wall_trig_new:.3f}'] for r in d.itertuples()] if not d.empty else []
    return table(rows, ['E [MeV]', f'wall {ref}', 'wall new', f'LS1 {ref}', 'LS1 new', f'LS2 {ref}', 'LS2 new', f'wall &gt; half MIP {ref}', 'wall &gt; half MIP new'])

def sec_shape(df, ref):
    d = sel(df)
    rows = [[f'{r.E:g}', f'{r.scint_median_old:.2f}', f'{r.scint_median_new:.2f}', f'{r.scint_mode_old:.2f}', f'{r.scint_mode_new:.2f}', f'{r.scint_p16_old:.2f}-{r.scint_p84_old:.2f}', f'{r.scint_p16_new:.2f}-{r.scint_p84_new:.2f}', pm(100 * r.scint_lowtail_old, 100 * r.scint_lowtail_diff_err / 1.41, 1).split(' ')[0], f'{100 * r.scint_lowtail_new:.1f}'] for r in d.itertuples()] if not d.empty else []
    return table(rows, ['E [MeV]', f'median {ref}', 'median new', f'mode {ref}', 'mode new', f'16-84 % {ref}', '16-84 % new', f'low tail {ref} [%]', 'low tail new [%]'])

def pooled_back(ref='old'):
    pass

def pooled_back(ref='old'):
    out = []
    for lab, pre in (('electrons+positrons, all energies and angles', None),):
        s = S[(S.aim == 'capsule') & (S.particle.isin(['electron', 'positron']))]
        for b in (ref, 'new', 'legacy'):
            x = s[s.board == b]
            n = (x.n * x.f_prim_drift).sum()
            for col in ('f_back', 'f_primback', 'f_late0.1', 'f_back_amp'):
                pass
            out.append((b, n, (x.n * x.f_prim_drift * x.f_back).sum() / n, (x.n * x.f_prim_drift * x['f_late0.1']).sum() / n,
                        (x.n * x.f_prim_drift * x.back_edep_drift).sum() / n, (x.n * x.f_prim_drift * x.edepDrift).sum() / n, (x.n * x.f_prim_drift * x.f_back_amp).sum() / n))
    return out

CSS = '''body{font-family:system-ui,sans-serif;max-width:980px;margin:2em auto;line-height:1.45;padding:0 1em}
table{border-collapse:collapse;font-size:12px;margin:.6em 0}td,th{border:1px solid #bbb;padding:2px 6px;text-align:right}th{background:#eee}
figure{margin:1em 0}figcaption{font-size:12px;color:#444}.v{background:#eef5ee;border-left:4px solid #4a8;padding:.5em 1em}h3{margin-top:1.4em}'''

def main():
    P = []
    P.append(f'<html><head><meta charset="utf-8"><title>Readout board in Geant4: consequences</title><style>{CSS}</style></head><body>')
    P.append('<h1>The thinner readout board in the Geant4 simulation: what changes</h1>')
    verdict = open(T + 'verdict.html').read() if os.path.exists(T + 'verdict.html') else '<p>(verdict.html missing)</p>'
    P.append(f'<div class="v">{verdict}</div>')
    P.append('<p>All numbers below are generated from the tables in <code>tables/</code> by <code>make_report.py</code>. The full text is in <code>REPORT.md</code>. Statistical errors are standard errors of the mean (30 000 events per point, same impact positions for both boards, independent random streams). Boards: <b>old</b> = <code>mm_sim --cad-board</code> (CAD body, 1.53 mm inside the active window), <b>new</b> = production stack-up (0.50 mm), <b>legacy</b> = <code>--legacy-geometry</code> (pre-2026-08 module, 0.554 mm with full-density copper).</p>')
    P.append('<h2>1. Electrons from the capsule centre, normal incidence, new minus old</h2>')
    P.append(sec_energy(D, 'Energy bookkeeping (events whose primary entered the drift gas)'))
    P.append(fig('energy_loss_and_gain.png', 'Left: energy deposited in the board against the energy of the primary leaving the drift gas, Geant4 and the collision-loss formula. Right: change of the mean energy in wall + LS1 + LS2 for each angle.'))
    P.append('<h3>Fraction of events in which the primary deposits energy in a layer</h3>' + sec_reach(D, 'old'))
    P.append(fig('reach_fractions.png', 'Fraction of events with primary energy deposit in the wall, LS1 and LS2.'))
    P.append('<h3>Spectrum of wall + LS1 + LS2 (events whose primary reaches the wall)</h3>' + sec_shape(D, 'old'))
    P.append(fig('spectra_E8.png', 'Spectra at 8 MeV.') + fig('spectra_E4.png', 'Spectra at 4 MeV.'))
    for th in (20, 30):
        P.append(f'<h2>Angle {th} degrees</h2>' + sec_energy(D[D.theta == th].assign(), f'{th} degrees') if False else '')
    for th in (20, 30):
        d = sel(D, 'electron', th)
        if not d.empty:
            P.append(f'<h3>Electrons at {th} degrees: change in energy behind the board</h3>' + table([[f'{r.E:g}', pm(r.E_board_diff, r.E_board_diff_err), pm(r.E_scint_diff, r.E_scint_diff_err), pm(r.E_wall_diff, r.E_wall_diff_err), f'{r.f_prim_wall_old:.3f}', f'{r.f_prim_wall_new:.3f}'] for r in d.itertuples()], ['E [MeV]', 'board', 'wall+LS', 'wall', 'reach wall old', 'reach wall new']))
    d = sel(D, 'positron', 0)
    if not d.empty:
        P.append('<h3>Positrons, normal incidence</h3>' + table([[f'{r.E:g}', pm(r.E_board_diff, r.E_board_diff_err), pm(r.E_scint_diff, r.E_scint_diff_err), pm(r.E_wall_diff, r.E_wall_diff_err), f'{r.f_prim_wall_old:.3f}', f'{r.f_prim_wall_new:.3f}'] for r in d.itertuples()], ['E [MeV]', 'board', 'wall+LS', 'wall', 'reach wall old', 'reach wall new']))
    if not SEC.empty:
        P.append('<h3>Wall deposit against secant of the angle: E<sub>wall</sub> ~ sec<sup>n</sup></h3>' + table([[r.particle, r.board, f'{r.E:g}', r.theta, pm(r.n_sec, r.n_sec_err, 2)] for r in SEC[SEC.particle == 'electron'].itertuples()], ['particle', 'board', 'E', 'theta', 'n']))
    P.append('<h2>2. Scattering behind the board</h2>')
    if not ANG.empty:
        P.append(table([[r.board, f'{r.E:g}', r.n, pm(r.ang_core, r.ang_core_err, 2), f'{r.ang_rms:.2f}', pm(r.pos_core, r.pos_core_err, 2), f'{r.pos_rms:.2f}'] for r in ANG.sort_values(['E', 'board']).itertuples()], ['board', 'E [MeV]', 'tracks', 'angle sigma core [deg]', 'angle rms [deg]', 'pointing at wall core [mm]', 'rms [mm]']))
    P.append(fig('scattering.png', 'Projected scattering angle behind the board and pointing residual at the wall, Geant4 primary step table (4000 events per point, normal incidence), with the Highland formula.'))
    if not HL.empty:
        P.append('<h3>Highland expectation</h3>' + table([[f'{r.T:g}', f'{r.board_x0_pct_old:.2f}', f'{r.board_x0_pct_new:.2f}', f'{r.theta0_total_old:.2f}', f'{r.theta0_total_new:.2f}', f'{r.ratio_total:.3f}'] for r in HL.itertuples()], ['T [MeV]', 'board x/X0 old [%]', 'new [%]', 'theta0 old, whole chain [deg]', 'new [deg]', 'new/old']))
    if not EXC.empty:
        P.append('<h3>Collision loss in the board, formula</h3>' + table([[f'{r.T:g}', f'{r.col_old_keV:.0f}', f'{r.col_new_keV:.0f}', f'{r.col_removed_keV:.0f}', f'{r.r100_removed_keV:.0f}'] for r in EXC.itertuples()], ['T [MeV]', 'old [keV]', 'new [keV]', 'removed, total [keV]', 'removed, delta cut 100 keV [keV]']))
    P.append('<h2>3. Backscatter into the drift gas</h2>')
    pb = pooled_back()
    P.append(table([[b, f'{n:.0f}', f'{100 * fb:.3f}', f'{100 * fl:.2f}', f'{ebk:.3f}', f'{ed:.3f}', f'{100 * fa:.4f}'] for b, n, fb, fl, ebk, ed, fa in pb], ['board', 'events (primary in gas)', 'events with a returning track [%]', 'events with clusters &gt; 0.1 ns late [%]', 'returning-track deposit [keV/event]', 'drift deposit [keV/event]', 'returning track reaches amp gap [%]']))
    P.append(fig('backscatter.png', 'Per-energy returning-track metrics, normal incidence.'))
    d = sel(D)
    if not d.empty:
        P.append(table([[f'{r.E:g}', pm(100 * r.f_back_diff, 100 * r.f_back_diff_err, 2), pm(r.back_edep_drift_diff, r.back_edep_drift_diff_err), pm(r.edepDrift_diff, r.edepDrift_diff_err), pm(100 * r['f_late0.1_diff'] if False else 0, 0)] for r in []], []))
        P.append(table([[f'{r.E:g}', pm(100 * r.f_back_diff, 100 * r.f_back_diff_err, 2), pm(r.back_edep_drift_diff, r.back_edep_drift_diff_err), pm(r.edepDrift_diff, r.edepDrift_diff_err)] for r in d.itertuples()], ['E [MeV]', 'change of returning-track fraction [% points]', 'change of returning deposit [keV]', 'change of mean drift deposit [keV]']))
    PH = rd('photons.csv')
    if not PH.empty:
        rows = []
        for E in sorted(PH.E.unique()):
            o = PH[(PH.E == E) & (PH.board == 'old')].iloc[0]; n = PH[(PH.E == E) & (PH.board == 'new')].iloc[0]
            def ratio(a, b):
                r = b / a; return f'{r:.3f} &plusmn; {r * np.sqrt(1 / max(a, 1) + 1 / max(b, 1)):.3f}'
            rows.append([f'{E:g}', int(o.n), int(o.n_drift), int(n.n_drift), ratio(o.n_drift, n.n_drift), int(o.n_back), int(n.n_back), int(o.n_amp), int(n.n_amp), int(o.wall_hit), int(n.wall_hit), ratio(o.wall_hit, n.wall_hit)])
        P.append('<h3>Photons from the capsule centre, normal incidence (1 000 000 per point; counts of events)</h3>' + table(rows, ['E [MeV]', 'events', 'drift deposit old', 'new', 'new/old', 'returning track old', 'new', 'amp deposit old', 'new', 'wall deposit old', 'new', 'new/old']))
    if not DL.empty:
        P.append('<h2>4. Pre-2026-08 module (legacy) against the production board</h2>' + sec_energy(DL, 'new minus legacy', 'legacy') + sec_reach(DL, 'legacy'))
    P.append('<h2>5. What these runs do not show</h2><ul><li>Only the board differs between old and new (checked in the geometry dumps), but the legacy build differs in more than the board.</li><li>The simulation has liquid scintillator with CFRP walls behind the wall, not the plastic bars of the arms: use the energy gain downstream, not the split.</li><li>No new data can be taken; the backscatter flag is a track-direction criterion on gas clusters, not a truth label.</li></ul></body></html>')
    open(HERE + '/report.html', 'w').write('\n'.join(P))
    print('report.html written')
if __name__ == '__main__': main()
