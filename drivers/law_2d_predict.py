# -*- coding: utf-8 -*-
"""law_2d_predict.py — G1 (2-D): PREREGISTRATION of the T-matrix predictions.  Only A (the flat strip) is solved; MoM data with the flap are NOT read.
Output: results/g1_prereg_2d.json  (predictions; compared by law_2d_compare.py after this file was committed).
Read from A: edge-wave coefficients a_1, a_3, a_5, a_7 (least squares on the Bessel expansion of the current near the edge),
at all incidence angles (1440);  ||F_A||.  The even-n coefficients are exact (part of the incident wave of opposite parity)."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'src'))
import numpy as np
from scipy import special
import em2d as e
import kmatrix_2d as g

OUT = os.path.join(HERE, '..', 'results')
os.makedirs(OUT, exist_ok=True)
M = 80
NMAX = 8
ODD = [1, 3, 5, 7]
phi, Fm = e.farfield_matrix(M, 1440)                 # code angle (from +x)
ANG = [0.0, 30.0, 60.0]
FP = [1e-3, 1e-2, 2e-2, 5e-2, 0.1, 0.2]
t0 = time.time()


def l2(F):
    return float(np.sqrt(np.sum(np.abs(F) ** 2) * (2 * np.pi / len(phi))))


def strip(pol, w, hmax=1 / 200, hmin=1e-7, r=1.2, rho_max=0.12, rho_min=3e-6):
    a = w / 2
    mesh = e.Mesh([(-a, 0), (a, 0)], hmax, hmin, r)
    Body = e.BodyTM if pol == 'TM' else e.BodyTE
    A = Body(mesh, M)
    AL = np.stack([e.alpha_plane(p_, M) for p_ in phi], axis=1)
    edge_phase = np.exp(1j * e.K0 * a * np.cos(phi))                      # phase of the incident wave at the edge x = +a
    if pol == 'TM':
        I = A.solve(A.S.conj().T @ AL / np.sqrt(e.K0 * e.ETA / 4.0))
        r1 = a - mesh.P0[:, 0]; r0 = a - mesh.P1[:, 0]
        sel = np.nonzero((r1 < rho_max) & (r0 > rho_min))[0]
        u, wq = np.polynomial.legendre.leggauss(8)
        s0 = np.sqrt(r0[sel]); s1 = np.sqrt(r1[sel])
        sq = 0.5 * (s0 + s1)[:, None] + 0.5 * (s1 - s0)[:, None] * u[None, :]
        wj = 0.5 * (s1 - s0)[:, None] * wq[None, :] * 2 * sq              # d rho = 2 s ds
        rho = sq ** 2
        Bm = np.stack([np.sum(wj * n * special.jv(n / 2.0, e.K0 * rho) / rho, axis=1) / (r1[sel] - r0[sel]) for n in ODD], axis=1)
        rhs = 1j * e.K0 * e.ETA * I[sel, :]                                # j k eta J = sum_n a_n n J_{n/2}(k rho)/rho
        sc = np.sqrt(0.5 * (r0[sel] + r1[sel]))
    else:
        I = A.solve((e.ETA / (1j * e.K0)) * (A.U.conj().T @ AL))
        xn = np.array([mesh.nodes[mesh.n1[cL], 0] for (cL, cR) in A.roofs])
        rr = a - xn
        sel = np.nonzero((rr < rho_max) & (rr > rho_min))[0]
        Bm = np.stack([2 * special.jv(n / 2.0, e.K0 * rr[sel]) for n in ODD], axis=1)   # jump of H_z = 2 sum a_n J_{n/2}
        rhs = I[sel, :]
        sc = 1.0 / np.sqrt(rr[sel])
    coef, *_ = np.linalg.lstsq(Bm * sc[:, None], rhs * sc[:, None], rcond=None)        # (4, nphi)
    res = np.linalg.norm(Bm @ coef - rhs, axis=0) / np.linalg.norm(rhs, axis=0)
    aA = coef / edge_phase[None, :]                                        # origin at the edge
    FA = {}
    for th in ANG:
        al = e.alpha_plane(np.pi / 2 - np.deg2rad(th), M)
        FA[th] = l2(Fm @ A.T_apply(al))
    return dict(aA=aA, residual=float(res.max()), FA=FA, N=A.N, nsel=int(sel.size))


def interp(aA, phic):
    return np.array([np.interp(phic, phi, aA[i].real) + 1j * np.interp(phic, phi, aA[i].imag) for i in range(aA.shape[0])])


def pred(pol, p, D, th, S, w, level, helm=None, nmax=NMAX, cut=None):
    """Semi-analytic T-matrix prediction (with the edge coefficients of A)."""
    eps = e.K0 * D
    phi0 = np.pi / 2 + np.deg2rad(th)
    phic = np.pi - phi0                                                   # code angle
    a = g.a_hp(pol, phi0, nmax)
    aint = interp(S['aA'], phic)
    a_fw = g.a_hp(pol, phi0 + np.pi, nmax)
    aint_m = interp(S['aA'], np.pi - phic) * (1.0 if pol == 'TM' else -1.0)   # f_m^A(phi0 + pi) = +-f_m^A(pi - phi0), m odd
    for i, n in enumerate(ODD):
        a[n - 1] = aint[i]; a_fw[n - 1] = aint_m[i]
    idx = np.arange(1, nmax + 1); even = idx % 2 == 0
    kap, P, E = g.kappa_static(p, eps, nmax, pol)
    if cut is not None:
        kap = kap.copy(); kap[cut:, :] = 0; kap[:, cut:] = 0
    if level in ('leading', 'second'):
        k2 = np.zeros_like(kap); k2[1, 0] = kap[1, 0]; k2[0, 1] = kap[0, 1]
        if level == 'second':
            k2[1, 1] = kap[1, 1]
        T = 1j * k2
    else:
        if helm is not None:
            kap = kap.copy(); kap[1, 0] *= (1 + helm); kap[0, 1] *= (1 + helm)
        T = 1j * kap @ np.linalg.inv(np.eye(nmax) - 1j * kap)
    b = T @ a
    b2 = T @ np.where(even, a, 0)
    # norm of the odd-m channel: singular eigensolution patterns of A f_m^A(phi) = a_m^A(phi)/2 (Gram matrix)
    fA = S['aA'] / 2.0
    Gr = (fA.conj() @ fA.T) * (2 * np.pi / len(phi))
    bo = np.array([b2[n - 1] for n in ODD])
    err2 = np.pi * np.sum(np.abs(b[even]) ** 2) + float(np.real(bo.conj() @ Gr @ bo))
    nFA2 = S['FA'][th] ** 2
    if level in ('leading', 'second'):
        nFB2 = nFA2
    else:
        nFB2 = nFA2 - 2 * np.pi * float(np.real(np.sum(b * a_fw / 2)))
    return float(np.sqrt(err2 / nFB2)), float(nFB2 / nFA2)


if __name__ == "__main__":
    out = dict(description="G1 2-D preregistration: T-matrix predictions; MoM data with the flap were not read", M=M, nmax=NMAX, cases=[], strip={})
    for pol in ('TM', 'TE'):
        for w in (2.0, 1.0, 4.0):
            S = strip(pol, w)
            # ratio to the half-plane value (check)
            den = []
            for th in ANG:
                phi0 = np.pi / 2 + np.deg2rad(th)
                aint = interp(S['aA'], np.pi - phi0)
                ahp = g.a_hp(pol, phi0, 8)
                den.append([complex(aint[i] / ahp[n - 1]) if abs(ahp[n - 1]) > 1e-9 else None for i, n in enumerate(ODD)])
            fA = S['aA'] / 2.0
            Gr = (fA.conj() @ fA.T) * (2 * np.pi / len(phi))
            out['strip']['%s_%g' % (pol, w)] = dict(N=S['N'], nsel=S['nsel'], residual=S['residual'], FA=S['FA'],
                a_over_hp=[[None if x is None else [x.real, x.imag] for x in row] for row in den], Gram_over_pi=[[ [float(z.real), float(z.imag)] for z in row] for row in Gr / np.pi])
            print(pol, 'w=%g N=%d selected %d residual %.1e  a1/hp %s  a3/hp %s  Gram/pi diagonal %s [%.0f s]' % (w, S['N'], S['nsel'], S['residual'],
                  ' '.join('%.4f%+.4fj' % (r[0].real, r[0].imag) for r in den), ' '.join('None' if r[1] is None else '%.3f%+.3fj' % (r[1].real, r[1].imag) for r in den),
                  np.round(np.real(np.diag(Gr)) / np.pi, 4), time.time() - t0), flush=True)
            plan = [(0.5, D) for D in FP] if w == 2.0 else [(0.5, D) for D in (1e-2, 5e-2)]
            if w == 2.0:
                plan += [(p, D) for p in (0.25, 0.75, 1 / 3, 2 / 3, 0.42, -0.5) for D in (1e-2, 5e-2, 1e-1)]
            for (p, D) in plan:
                eps = e.K0 * D
                helm = g.helmholtz_d2(p, eps)['ratio'] * (1 if pol == 'TM' else -1)   # TE: d2_TE = -d2_TM
                if pol == 'TM' and p < 0:
                    pass                                      # the Helmholtz term is not derived for p < 0 (sign symmetry treated separately)
                for th in ANG:
                    row = dict(pol=pol, w=w, p=p, D=D, theta=th)
                    for dz in ('leading', 'second', 'static'):
                        row[dz], row[dz + '_denom'] = pred(pol, p, D, th, S, w, dz)
                    row['static4'], _ = pred(pol, p, D, th, S, w, 'static', cut=4)
                    if helm is not None:
                        row['full'], row['full_denom'] = pred(pol, p, D, th, S, w, 'static', helm=helm)
                        row['helm'] = float(helm)
                    out['cases'].append(row)
                json.dump(out, open(os.path.join(OUT, 'g1_prereg_2d.json'), 'w'), indent=1)
    print('done %.0f s' % (time.time() - t0))
