"""solve.py -- response kernels with the resistive strips ON THE PAD PITCH (486 um on 780 um), at one fixed offset u to the pads.

u = pad centre minus strip centre (um; the convention of nTof_x17 rerun/paper1_gap/xasym_registration). Everything repeats every 780 um in x, so the
Bloch families of wpot_w2.W2Solver have 624 modes (24,960 for the 800 um strips) and all 2,560 + 80 of them run on a desktop. Same operators as
wpot_w2 (complex, so an offset that is not mirror symmetric is allowed), production insulator. nx = 3120 (10 um): the strip is 49 cells = 490 um wide.
Output: kernels.run_point schema, read by digitizer/kernel_lut.py. The 40 X columns are copies of two (even, odd row parity), shifted by whole pads.
Usage (repo root): python -m scratchpad...  see run_kernels.sh:  solve.py U_UM OUTDIR [--rho 4e6] [--procs 14] [--check]
"""
import argparse, json, os, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '1')
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import scipy.linalg as sla
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from response.common import constants as C
from response.solver import kernels as K
from response.solver.wpot_w2 import W2Solver
from response.solver.w2_production import drives_for
P, W, STACK = 780e-6, 486e-6, 'prod3498A_central'
S = VH = T = None


def solver(box, u, rho):
    c = (K.PAD_ORIGIN_M % P) - u * 1e-6                                  # strip centre
    return W2Solver(rho, nx=3120, ny=512 if box == 'y' else 16, ly_m=K.Y_BOX_M if box == 'y' else K.X_BOX_M, stack=STACK,
                    esl_pitch_m=P, esl_width_m=W, esl_phase_m=c - W / 2)


def fam(i):
    IX, IY = S.families()[i]; ops = S._family_ops(IX, IY); S._fam_cache.clear(); out = []
    for vh in VH:
        co = ops['Q'].conj().T @ (ops['L'].conj().T @ S._prompt_family(ops, vh[IY, IX]))
        out.append(sla.solve_triangular(ops['L'].conj().T, ops['Q'] @ (np.exp(-np.outer(ops['w'], T)) * co[:, None]), lower=False).T.astype(np.complex64))
    return i, np.array(out)


def run(box, u, rho, procs):
    global S, VH, T
    S, T = solver(box, u, rho), K.log_times(60); dr = drives_for(S, box)[:2]; VH = [np.fft.fft2(v) for _, v in dr]; F = S.families(); t0 = time.time()
    H = np.zeros((len(dr), len(T), S.ny, S.nx), np.complex64)
    with Pool(procs) as p:
        for i, o in p.imap_unordered(fam, range(len(F)), chunksize=4): H[:, :, F[i][1], F[i][0]] = o
    G = np.array([np.fft.ifft2(h, axes=(1, 2)).real.astype(np.float32) for h in H])
    print(f'{box} box: {len(F)} families of {len(F[0][0])}, {time.time()-t0:.0f} s', flush=True)
    return S, dr, G


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('u', type=float); ap.add_argument('out'); ap.add_argument('--rho', type=float, default=4e6)
    ap.add_argument('--procs', type=int, default=14); ap.add_argument('--check', action='store_true'); a = ap.parse_args()
    sx, dx, gx = run('x', a.u, a.rho, a.procs); n = int(round(P / (sx.lx / sx.nx)))
    if a.check:
        v, it = sx.solve_prompt_cg(dx[0][1]); print(f'X prompt, families against full-grid CG ({it} it): max diff {np.abs(v-gx[0][0]).max():.2e} of {v.max():.3f}')
        o = [k for k in drives_for(sx, 'x') if k[0] == 'X3'][0][1]; v, _ = sx.solve_prompt_cg(o); print(f'X3 from X1 shifted by two pads: max diff {np.abs(v-np.roll(gx[1][0], 2*n, axis=-1)).max():.2e}')
    GX = np.stack([np.roll(gx[c % 2], (c - c % 2) * n, axis=-1) for c in range(C.N_PAD_PER_SUPER)])
    sy, dy, gy = run('y', a.u, a.rho, a.procs)
    if a.check: print(f'Y odd from Y even shifted by one pad: max diff {np.abs(gy[1]-np.roll(gy[0], n, axis=-1)).max():.2e}')
    st = C.get_stack(STACK); tot = (K.sum_over_rows(sy, {0: gy[0], 1: gy[1]}) + K.sum_over_columns(sx, {c: GX[c] for c in range(40)})).mean(axis=(1, 2))
    print(f'all channels: {tot[0]:.4f} prompt, {tot[-1]:.4f} late (closed form for tiling pads {K.prompt_sum_rule(stack=st):.4f})')
    m = dict(rho_s_ohm_sq=a.rho, d_kapton_m=st.top_um * 1e-6, d_glue_m=st.bot_um * 1e-6, boundary_model='W2', esl_pitch_um=780., esl_width_um=486., offset_u_um=a.u,
             strip_centre_um=(390. - a.u) % 780., nx=sx.nx, git='strip780', **C.stack_meta(st))
    os.makedirs(a.out, exist_ok=True); f = os.path.join(a.out, f'greens_comb_w2_p780_u{a.u:+.0f}_rho{a.rho/1e6:g}M.npz')
    np.savez(f, t=K.log_times(60), x=sx.x, y_Y=sy.y, y_X=sx.y, G_Y_even=gy[0], G_Y_odd=gy[1], G_X=GX, x_cols=K.pad_x(np.arange(40)), meta=json.dumps(m)); print('->', f)
