#!/usr/bin/env python
"""Simple expectations for the board change: collision stopping power x thickness and the Highland formula.

Layer content of the board INSIDE the 399 mm active window (the area the beam crosses), from the Geant4 geometry dump of
`mm_sim -m full --dump-geometry` for both boards and shared/MX17ModuleGeometry.hh (copper coverages 0 / 0.76 / 0.4577 /
0.4568 / 0.5285 for L3..L7; the copper not covered is filled with FR4 in the model).
Materials as in src/DetectorConstruction.cc: FR4 = 1.85 g/cm3 (Si 0.2805, O 0.4195, C 0.275, H 0.025 by mass).
Radiation lengths with Tsai's formula (what Geant4 uses), collision stopping power with the ICRU 37 / Berger-Seltzer
electron formula and Sternheimer's density effect in its asymptotic form (good to ~3 % for 2-18 MeV).
Writes tables/expectations.csv
"""
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
ALPHA, RE, NA, MC2 = 1/137.036, 2.8179403e-13, 6.02214e23, 0.510999   # cm, MeV

# element: Z, A, I [eV]
EL = {'H': (1, 1.008, 19.2), 'C': (6, 12.011, 81.0), 'N': (7, 14.007, 82.0), 'O': (8, 15.999, 95.0),
      'Si': (14, 28.086, 173.0), 'Cu': (29, 63.546, 322.0)}
_LRAD = {1: (5.31, 6.144), 2: (4.79, 5.621), 3: (4.74, 5.805), 4: (4.71, 5.924)}
def lrad(Z):
    if Z <= 4: return _LRAD[Z]
    L = np.log(184.15 * Z ** (-1/3)); return L, np.log(1194 * Z ** (-2/3))
def fcoul(Z):
    a = ALPHA * Z; a2 = a * a
    return a2 * (1/(1+a2) + 0.20206 - 0.0369*a2 + 0.0083*a2**2 - 0.002*a2**3)
def inv_x0_element(Z, A):       # 1/X0 in cm2/g
    L, Lp = lrad(Z)
    return 4 * ALPHA * RE**2 * NA / A * (Z**2 * (L - fcoul(Z)) + Z * Lp)
class Mat:
    def __init__(self, name, rho, mass_fractions):
        self.name, self.rho, self.w = name, rho, mass_fractions
        self.ZA = sum(w * EL[e][0] / EL[e][1] for e, w in mass_fractions.items())
        lnI = sum(w * EL[e][0] / EL[e][1] * np.log(EL[e][2]) for e, w in mass_fractions.items()) / self.ZA
        self.I = np.exp(lnI) * 1e-6                                   # MeV
        self.X0 = 1 / sum(w * inv_x0_element(EL[e][0], EL[e][1]) for e, w in mass_fractions.items())   # g/cm2
        self.X0cm = self.X0 / rho
    def scol(self, T, cut=None):
        """collision stopping power [MeV cm2/g] for kinetic energy T [MeV]; cut: delta-ray cut T_c [MeV] (restricted)"""
        tau = T / MC2; g = tau + 1; b2 = 1 - 1 / g**2
        hw = 28.816e-6 * np.sqrt(self.rho * self.ZA)                  # MeV, plasma energy
        delta = 2 * np.log(hw / self.I) + np.log(b2 * g**2) - 1       # asymptotic Sternheimer
        delta = max(delta, 0.0)
        K = 2 * np.pi * RE**2 * MC2 * NA * self.ZA                    # MeV cm2/g
        lead = np.log(tau**2 * (tau + 2) / (2 * (self.I / MC2)**2))
        if cut is None or cut >= T / 2:
            F = 1 - b2 + (tau**2 / 8 - (2 * tau + 1) * np.log(2)) / (tau + 1)**2
            return K / b2 * (lead + F - delta)
        D = cut / MC2
        G = -1 - b2 + np.log((tau - D) * D) + tau / (tau - D) + (D**2 / 2 + (2 * tau + 1) * np.log(1 - D / tau)) / (tau + 1)**2
        return K / b2 * (lead + G - delta)

CU = Mat('Cu', 8.96, {'Cu': 1.0})
KAP = Mat('Kapton', 1.42, {'H': 0.0264, 'C': 0.6911, 'N': 0.0733, 'O': 0.2092})
FR4 = Mat('FR4', 1.85, {'Si': 0.2805, 'O': 0.4195, 'C': 0.2750, 'H': 0.0250})
COV = [0.0, 0.76, 0.4577, 0.4568, 0.5285]

def board(kind):
    """layer contents inside the active window, thicknesses in um (copper as equivalent full-density thickness)"""
    if kind == 'new':
        cut = [30, 30, 17, 17, 30]; cu = [c * v for c, v in zip(cut, COV)]
        cu = [0.0] + cu[1:]
        kap = 50.0
        fr4 = 28.0 + 300.0 + 28.0 + sum((t - c) for t, c in zip([30, 17, 17, 30], cu[1:]))
    else:
        cut = [26] * 5; cu = [26 * v for v in COV]
        kap = 50.0
        fr4 = 5 * 269.8 + 26.0 + sum((26 - c) for c in cu[1:])
    return dict(kapton=kap, cu=sum(cu), fr4=fr4)

def highland_deg(T, xx0):
    p = np.sqrt(T * (T + 2 * MC2)); b = p / (T + MC2)
    return np.degrees(13.6 / (b * p) * np.sqrt(xx0) * (1 + 0.038 * np.log(xx0)))

def main():
    rows = []
    for kind in ('old', 'new'):
        b = board(kind)
        tot = sum(b.values())
        xx0 = sum(b[k] * 1e-4 * m.rho / m.X0 for k, m in (('kapton', KAP), ('cu', CU), ('fr4', FR4)))
        rows.append(dict(board=kind, kapton_um=b['kapton'], cu_equiv_um=b['cu'], fr4_um=b['fr4'], total_um=tot, x_over_X0_pct=100 * xx0))
    df = pd.DataFrame(rows)
    print(df.round(3).to_string())
    print({m.name: dict(X0_g_cm2=round(m.X0, 2), X0_cm=round(m.X0cm, 2), I_eV=round(m.I * 1e6, 1)) for m in (CU, KAP, FR4)})
    # collision loss in the board at the energy of the primary entering the board
    out = []
    for T in (1, 2, 3, 4, 6, 8, 10, 14, 18):
        r = dict(T=T)
        for kind in ('old', 'new'):
            b = board(kind)
            for cut, nm in ((None, 'col'), (0.1, 'r100')):
                r[f'{nm}_{kind}_keV'] = 1e3 * sum(b[k] * 1e-4 * m.rho * m.scol(T, cut) for k, m in (('kapton', KAP), ('cu', CU), ('fr4', FR4)))
        r['col_removed_keV'] = r['col_old_keV'] - r['col_new_keV']
        r['r100_removed_keV'] = r['r100_old_keV'] - r['r100_new_keV']
        out.append(r)
    d2 = pd.DataFrame(out)
    # Highland (per projection) for the whole chain between the last drift-gas point and the wall:
    #   same_X0: mesh + ampgap + ESL + Rohacell + back foil + 30 mm air (identical in both builds), from material_stack.json
    SAME = 0.05122 + 0.00013 + 0.00072 + 0.065 + 0.00876 + 0.0099      # per cent
    def highland(T, xx0):          # xx0 as a fraction; returns degrees
        p = np.sqrt(T * (T + 2 * MC2)); b = p / (T + MC2)
        return np.degrees(13.6 / (b * p) * np.sqrt(xx0) * (1 + 0.038 * np.log(xx0)))
    hl = []
    for T in (2, 4, 6, 8, 10, 14, 18):
        r = dict(T=T)
        for kind in ('old', 'new'):
            xb = df.loc[df.board == kind, 'x_over_X0_pct'].iloc[0]
            r[f'board_x0_pct_{kind}'] = xb
            r[f'theta0_board_{kind}'] = highland(T, xb / 100)
            r[f'theta0_total_{kind}'] = highland(T, (xb + SAME) / 100)
        r['ratio_total'] = r['theta0_total_new'] / r['theta0_total_old']
        hl.append(r)
    d3 = pd.DataFrame(hl)
    os.makedirs(HERE + '/tables', exist_ok=True)
    df.to_csv(HERE + '/tables/expect_board_content.csv', index=False)
    d2.to_csv(HERE + '/tables/expect_collision.csv', index=False)
    d3.to_csv(HERE + '/tables/expect_highland.csv', index=False)
    print(d2.round(1).to_string()); print(d3.round(3).to_string())

if __name__ == '__main__': main()
