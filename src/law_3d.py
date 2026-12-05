# -*- coding: utf-8 -*-
"""law_3d.py — G1 (3-D): corrected semi-analytic floor "SA-T".
Only the MoM solution of the flat plate A + the closed-form K-matrix (kmatrix_2d) are used; the structure with the flap is NOT built.

Theory: along the edge, for each k_y component the transverse problem splits into two scalar problems (E_y: Dirichlet/TM type, H_y: Neumann/TE type),
transverse wavenumber k_t = sqrt(k^2 - k_y^2).  In the far field the direction r^ selects the component k_y = k r_y, so the correction factor is applied per direction:
   F1_new(r^) = sum_{pol} e_pol [ rho^pol_21 (e_pol . F^(1)) + rho^pol_22 (e_pol . F^(2)) + rho^pol_23 (e_pol . F^(3)) ],
   rho_2n(eps_t) = T_2n / (j kappa0_2n),   T = j kappa (I - j kappa)^{-1}   (3x3 kappa; Helmholtz factor 1 +- ratio on kappa_21 = kappa_12),
   eps_t = k Delta sqrt(1 - r_y^2),   e_TM = (y^ - r_y r^)/s,  e_TE = (y^ x r^)/s.
F^(1), F^(2), F^(3): the Delta^{3/2} (U1), Delta^2 (odd part of the incident field) and Delta^{5/2} (U3, second Meixner coefficient) terms of SA.
Channel 2 (even output, odd input) by reciprocity: the same factors in the incidence direction (eps_t,i) with the TM/TE split of the incident polarization.
Denominator: ||F_B||^2 = ||F_A'||^2 + 2 Re<F_A, F2> + ||F2||^2 + ||F1||^2;  A' = flat plate with the fold edge extended by 2 beta Delta (kappa_11 = beta eps).
"""
import os, sys
import numpy as np
import scipy.linalg as sla
K = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, K)
import rwg3d as rw, experiment_3d as ex3d, theory_3d as th3d, sa_third_term_3d as sa3t
import kmatrix_2d as g

K0 = rw.K0
_HELM = {}


def beta_p(p):
    return (1 - p * p) / (2 * g.D_p(p))


def helm_ab(p):
    """ratio(eps) = eps'^2 (alpha + beta ln eps'),  eps' = eps/D_p  (with the TM sign)."""
    if p not in _HELM:
        D = g.D_p(p); e1, e2 = 0.05, 0.5
        o1 = g.helmholtz_d2(p, e1)['ratio'] / (e1 / D) ** 2; o2 = g.helmholtz_d2(p, e2)['ratio'] / (e2 / D) ** 2
        b = (o2 - o1) / np.log(e2 / e1); a = o1 - b * np.log(e1 / D)
        _HELM[p] = (a, b)
    return _HELM[p]


def rho_table(p, epst, pol, cut=3, helm=True, back=True):
    """Array of rho_2n (n = 1..cut) for epst (M,).  Returns (M, cut)."""
    epst = np.maximum(np.asarray(epst, float), 1e-9)
    kap1, P, E = g.kappa_static(p, 1.0, cut, pol)
    idx = np.arange(1, cut + 1); ex = (idx[:, None] + idx[None, :]) / 2.0
    kap = kap1[None] * epst[:, None, None] ** ex[None]
    kh = kap.copy()
    if helm:
        a, b = helm_ab(p); ep = epst / g.D_p(p)
        h = ep ** 2 * (a + b * np.log(ep)) * (1.0 if pol == 'TM' else -1.0)
        kh[:, 1, 0] *= (1 + h); kh[:, 0, 1] *= (1 + h)
    if back:
        T = 1j * kh @ np.linalg.inv(np.eye(cut)[None] - 1j * kh)
    else:
        T = 1j * kh
    return T[:, 1, :] / (1j * kap[:, 1, :])


def pole(rh):
    """e_TM, e_TE (M,3) and s = sqrt(1 - r_y^2)."""
    rh = np.atleast_2d(rh)
    s = np.sqrt(np.maximum(1 - rh[:, 1] ** 2, 1e-24))
    yh = np.array([0.0, 1.0, 0.0])
    eTM = (yh[None, :] - rh[:, [1]] * rh) / s[:, None]
    eTE = np.cross(yh[None, :], rh) / s[:, None]
    return eTM, eTE, s


def sa_T(A, Delta, p, rhi, ehi, fnl, luA, cut=3, correct=True, helm=True, back=True, mask=None):
    LJ1, LQ1, LJ3, LQ3, yc, hy = fnl
    kq, S = A["kq"], A["S"]; a = A["xn"][-1]
    c = {1: 2 * np.pi * th3d.Qp(p) * Delta ** 1.5, 2: 4 * th3d.q2p(p) * Delta ** 2, 3: sa3t.m3p(p) * Delta ** 2.5}
    VA = rw.V_plane(A["mesh"], rhi, ehi); IA = sla.lu_solve(luA, VA); FA = S @ IA
    phasej = np.exp(1j * K0 * (rhi[None, :, 0] * a + rhi[None, :, 1] * yc[:, None])) * np.sinc(rhi[None, :, 1] * hy[:, None])
    Hx = -np.cross(rhi, ehi)[:, 0] / rw.ETA; Ez = ehi[:, 2]
    kay = {1: (c[1] * (LJ1 @ IA), c[1] * (LQ1 @ IA)),
           2: (c[2] * Hx[None, :] * phasej * (1.0 if mask is None else mask[0][:, None]), 1j * (K0 / rw.ETA) * c[2] * Ez[None, :] * phasej * (1.0 if mask is None else mask[1][:, None])),
           3: (c[3] * (LJ3 @ IA), c[3] * (LQ3 @ IA))}
    rh = kq["rh"]
    eTM, eTE, s = pole(rh)
    epst = K0 * Delta * s
    F1c = 0.0
    for n in (1, 2, 3):
        Fn = th3d.line_far(rh, a, yc, hy, kay[n][0].T, kay[n][1].T)                 # (M, 3, m)
        for pol, ev in (('TM', eTM), ('TE', eTE)):
            r = rho_table(p, epst, pol, cut, helm, back)[:, n - 1] if correct else np.ones(len(s))
            F1c = F1c + (r[:, None] * np.einsum("mxa,mx->ma", Fn, ev))[:, None, :] * ev[:, :, None]
    F1 = ex3d.pile(F1c, kq)
    # channel 2 (reciprocity); factors in the incidence direction
    eTMi, eTEi, si = pole(rhi)
    epsi = K0 * Delta * si
    xh = np.array([1.0, 0, 0]); zh = np.array([0, 0, 1.0])
    V2 = 0.0
    for n, (LJ, LQ) in ((1, (LJ1, LQ1)), (3, (LJ3, LQ3))):
        g1 = 0.0; g2 = 0.0
        for pol, ev in (('TM', eTMi), ('TE', eTEi)):
            r = rho_table(p, epsi, pol, cut, helm, back)[:, n - 1] if correct else np.ones(len(si))
            w = r * np.einsum("mx,mx->m", ehi, ev)
            g1 = g1 + w * np.einsum("mx,mx->m", ev, np.cross(rhi, xh))
            g2 = g2 + w * (ev @ zh)
        pref = -(1j * K0 * rw.ETA / (4 * np.pi)) * c[n]
        V2 = V2 + LJ.T @ (pref * 1j * K0 * g1[None, :] * phasej * hy[:, None]) + LQ.T @ (pref * g2[None, :] * phasej * hy[:, None])   # local flap: rows of LJ, LQ weighted
    cc = K0 * np.sqrt(rw.ETA) / (4 * np.pi)
    F2 = (1j / (cc * np.sqrt(rw.ETA))) * (S @ sla.lu_solve(luA, V2))
    n1 = np.linalg.norm(F1, axis=0) ** 2; n2 = np.linalg.norm(F2, axis=0) ** 2; nA = np.linalg.norm(FA, axis=0) ** 2
    crossed = 2 * np.real(np.sum(FA.conj() * F2, axis=0))
    return dict(F1=F1, F2=F2, FA=FA, n1=n1, n2=n2, nA=nA, crossed=crossed)


def norm_extended(Lx, Ly, extn, rhi, ehi, level=1):
    """||F_A'||^2 / ||F_A||^2 :  flat plate with the fold edge extended by extn (level: a coarse mesh is enough; the ratio is insensitive to the mesh)."""
    o = []
    for L in (Lx, Lx + extn):
        A = ex3d.build_A(L, Ly, level, log=lambda *a: None)
        V = rw.V_plane(A["mesh"], rhi, ehi)
        o.append(np.linalg.norm(A["S"] @ np.linalg.solve(A["Z"], V), axis=0) ** 2)
    return o[1] / o[0]
