#!/usr/bin/env python
"""Figures for the board report from tables/summary.csv, tables/diff.csv, the per-event npz files and the angle runs."""
import os, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('WORK_DATA', '/media/ucla/work') + '/board_2026-12-14/g4-consequences'
FIG = HERE + '/figures'; os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({'figure.dpi': 110, 'font.size': 9, 'axes.grid': True, 'grid.alpha': 0.25, 'figure.figsize': (6.2, 4.0)})
C = {'old': '#b5503c', 'new': '#2f6f9f'}
S = pd.read_csv(HERE + '/tables/summary.csv'); D = pd.read_csv(HERE + '/tables/diff.csv')
THS = sorted(S.theta.unique())

def pair_plot(ax, particle, theta, col, scale=1.0, label=None, aim='capsule'):
    for b in ('old', 'new'):
        s = S[(S.board == b) & (S.particle == particle) & (S.theta == theta) & (S.aim == aim)].sort_values('E')
        if col not in s: return
        ax.errorbar(s.E, s[col] * scale, yerr=(s[col + '_err'] * scale if col + '_err' in s else None), marker='o', ms=3.5, color=C[b], label=f'{b} board')

def fig_energy_loss():
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
    for b in ('old', 'new'):
        s = S[(S.board == b) & (S.particle == 'electron') & (S.theta == 0) & (S.aim == 'capsule')].sort_values('E')
        ax[0].errorbar(s.keIn, s.E_board * 1e3, yerr=s.E_board_err * 1e3, marker='o', ms=3.5, color=C[b], label=f'{b}: Geant4 deposit in board')
    ex = pd.read_csv(HERE + '/tables/expect_collision.csv')
    ax[0].plot(ex['T'], ex.col_old_keV, '--', color=C['old'], label='old: collision loss, formula')
    ax[0].plot(ex['T'], ex.col_new_keV, '--', color=C['new'], label='new: collision loss, formula')
    ax[0].set_xlabel('kinetic energy of the primary leaving the drift gas [MeV]'); ax[0].set_ylabel('energy deposited in the board [keV]'); ax[0].legend(fontsize=7)
    ax[0].set_title('Energy lost in the board (kapton + Cu + FR4)', fontsize=9)
    for th in THS:
        d = D[(D.particle == 'electron') & (D.theta == th) & (D.aim == 'capsule')].sort_values('E')
        ax[1].errorbar(d.E, d.E_scint_diff * 1e3, yerr=d.E_scint_diff_err * 1e3, marker='o', ms=3.5, label=f'{th:g} deg')
    ax[1].axhline(0, color='k', lw=0.6)
    ax[1].set_xlabel('electron energy at the source [MeV]'); ax[1].set_ylabel('change of mean energy in wall + LS [keV]')
    ax[1].set_title('Energy gained behind the board (new - old)', fontsize=9); ax[1].legend(fontsize=7, title='angle')
    fig.tight_layout(); fig.savefig(FIG + '/energy_loss_and_gain.png'); plt.close(fig)

def fig_reach():
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    for ax, th in zip(axs, THS):
        for b in ('old', 'new'):
            for col, ls, lab in (('f_prim_wall', '-', 'wall'), ('f_prim_ls1', '--', 'LS 1'), ('f_prim_ls2', ':', 'LS 2')):
                s = S[(S.board == b) & (S.particle == 'electron') & (S.theta == th) & (S.aim == 'capsule')].sort_values('E')
                ax.errorbar(s.E, s[col], yerr=s[col + '_err'], color=C[b], ls=ls, marker='o', ms=3, label=f'{b} {lab}')
        ax.set_title(f'electrons, {th:g} deg'); ax.set_xlabel('energy at the source [MeV]')
    axs[0].set_ylabel('fraction of events, primary deposits energy in layer'); axs[0].legend(fontsize=6, ncol=2)
    fig.tight_layout(); fig.savefig(FIG + '/reach_fractions.png'); plt.close(fig)

def fig_spectra(E=8, th=0):
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
    for b in ('old', 'new'):
        f = f'{WORK}/reduced/{b}_electron_E{E}_th{th}.npz'
        if not os.path.exists(f): continue
        d = np.load(f); inw = d['primInScintWall'] > 0
        for a, (nm, v, hi) in zip(ax, (('wall (3 mm PVT)', d['edepScintWall'], 2.0), ('LS 1', d['edepLS1'], 8.0), ('wall + LS 1 + LS 2', d['edepScintWall'] + d['edepLS1'] + d['edepLS2'], 10.0))):
            a.hist(v[inw] * 1e-6, bins=np.linspace(0, hi, 100), histtype='step', color=C[b], label=f'{b}'); a.set_title(nm, fontsize=9); a.set_xlabel('deposited energy [MeV]')
    ax[0].legend(); ax[0].set_ylabel('events (primary reaches the wall)')
    fig.suptitle(f'{E} MeV electrons from the capsule, normal incidence', fontsize=9); fig.tight_layout(); fig.savefig(FIG + f'/spectra_E{E}.png'); plt.close(fig)

def fig_back():
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
    for a, (col, ttl, sc) in zip(ax, (('f_back', 'events with a track returning to the gas [%]', 100), ('back_edep_drift', 'mean returning-track deposit in drift gas [keV/event]', 1), ('f_late0.1', 'events with clusters > 0.1 ns late [%]', 100))):
        for b in ('old', 'new'):
            s = S[(S.board == b) & (S.particle == 'electron') & (S.theta == 0) & (S.aim == 'capsule')].sort_values('E')
            a.errorbar(s.E, s[col] * sc, yerr=s[col + '_err'] * sc, marker='o', ms=3.5, color=C[b], label=b)
        a.set_title(ttl, fontsize=8); a.set_xlabel('energy at the source [MeV]')
    ax[0].legend(); fig.tight_layout(); fig.savefig(FIG + '/backscatter.png'); plt.close(fig)

def fig_angle():
    import sys; sys.path.insert(0, HERE)
    A = pd.read_csv(HERE + '/tables/angle_scatter.csv')
    if A.empty: return
    from expectations import highland_deg
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8))
    col = {'old': C['old'], 'new': C['new'], 'legacy': '#6a8f3a'}
    keIn = S[(S.board == 'new') & (S.particle == 'electron') & (S.theta == 0) & (S.aim == 'capsule')].set_index('E').keIn
    for b in ('old', 'new', 'legacy'):
        a = A[A.board == b].sort_values('E')
        ax[0].errorbar(a.E, a.ang_core, yerr=a.ang_core_err, marker='o', ms=3.5, color=col[b], label=f'{b}: Geant4')
        ax[1].errorbar(a.E, a.pos_core, yerr=a.pos_core_err, marker='o', ms=3.5, color=col[b], label=b)
    Es = np.array(sorted(A.E.unique()))
    for kind, xx in (('old', 1.257), ('new', 0.629)):
        t = np.array([keIn.get(e, e * 0.88) for e in Es])
        ax[0].plot(Es, [highland_deg(tt, (xx + 0.1358) / 100) for tt in t], '--', color=C[kind], lw=1, label=f'{kind}: Highland')
    ax[0].set_yscale('log'); ax[0].set_xscale('log')
    ax[0].set_xlabel('electron energy at the source [MeV]'); ax[0].set_ylabel('projected angle behind the board, 68 % half-width [deg]'); ax[0].legend(fontsize=7)
    ax[1].set_yscale('log'); ax[1].set_xscale('log'); ax[1].set_xlabel('electron energy at the source [MeV]'); ax[1].set_ylabel('pointing residual at the wall, 68 % half-width [mm]'); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(FIG + '/scattering.png'); plt.close(fig)

if __name__ == '__main__':
    fig_angle(); fig_energy_loss(); fig_reach(); fig_spectra(8); fig_spectra(4); fig_back()
