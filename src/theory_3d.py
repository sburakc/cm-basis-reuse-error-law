# -*- coding: utf-8 -*-
"""theory_3d.py — 3-D prediction from the 2-D floor theory (plate + flap folded along an edge).

Geometry: plate z = 0, |x| <= Lx/2, |y| <= Ly/2.  Flap: along the edge x = a = Lx/2 (edge along the y axis),
at the angle gamma = pi*p with the continuation of the plate (+x), on the +z side, of height Delta.
Time e^{jwt}; lambda = 1, k = 2 pi, eta = 1.  Incident plane wave: E = e_i exp(+jk r_i . r)  (r_i = direction the wave COMES FROM).

Theory (derivation in the paper):
  On the edge x = a of the plate A, at distance d from the edge (sum of the two faces):
      J_y  ~ JJ(y) d^{-1/2}   (current parallel to the edge: magnetostatic inner problem, 2-D TM type)
      sigma ~ QQ(y) d^{-1/2}  (charge: electrostatic inner problem, 2-D TE type)
  The flap (Delta << lambda) is equivalent to two line sources along the edge (both mirror-odd):
      M1(y)  = int_flap J_y z ds   = 2 pi Q(p) Delta^{3/2} JJ(y) + 4 q2(p) Delta^2 H_x^inc(y)
      p_z(y) = int_flap sigma z ds = 2 pi Q(p) Delta^{3/2} QQ(y) + 4 q2(p) Delta^2 eps E_z^inc(y)
  Odd (mirror-odd) radiation vector:  N(r) = e^{jk r_x a} int dy e^{jk r_y y} { jk M1(y) (r x x^) + jw p_z(y) z^ }
  Far field: F = -(jk eta / 4 pi) N_transverse  (E_far = F e^{-jkr}/r).
  Second channel (even output, odd input) by reciprocity: F2(r, e) = e_i . F1(r_i ; incident = (r, e)).
"""
import numpy as np

K0 = 2 * np.pi
ETA = 1.0
C0 = 2 * np.sqrt(2 / np.pi) * np.exp(1j * np.pi / 4)      # half-plane edge coefficient factor (2 sqrt2 e^{j pi/4}/sqrt pi)


def D_p(p):
    return (1 - p) ** (1 - p) * (1 + p) ** (1 + p)


def Qp(p):
    return (2 * p / 3.0) * (1 - p * p) / D_p(p) ** 1.5


def q2p(p):
    return np.pi * p * p * (1 - p * p) / D_p(p) ** 2


def sphere_quad(nth, nph):
    """Gauss-Legendre (cos theta) x uniform (phi).  Returns: rh (M,3), th^ (M,3), ph^ (M,3), w (M,), theta, phi."""
    u, wu = np.polynomial.legendre.leggauss(nth)
    th = np.arccos(u)
    ph = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    W = np.outer(wu, np.full(nph, 2 * np.pi / nph))
    st, ct, sp, cp = np.sin(TH), np.cos(TH), np.sin(PH), np.cos(PH)
    rh = np.stack([st * cp, st * sp, ct], -1).reshape(-1, 3)
    thh = np.stack([ct * cp, ct * sp, -st], -1).reshape(-1, 3)
    phh = np.stack([-sp, cp, 0 * sp], -1).reshape(-1, 3)
    return rh, thh, phh, W.ravel(), TH.ravel(), PH.ravel()


def direction(theta_deg, phi_deg):
    t, p = np.deg2rad(theta_deg), np.deg2rad(phi_deg)
    rh = np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
    thh = np.array([np.cos(t) * np.cos(p), np.cos(t) * np.sin(p), -np.sin(t)])
    phh = np.array([-np.sin(p), np.cos(p), 0.0])
    return rh, thh, phh


def hp_coef(rh, eh):
    """Half-plane (x < a, z = 0; edge along y), plane wave of unit amplitude (incidence direction rh, polarization eh).
    Returns: JJ0, jwQQ0  (J_y ~ JJ0 d^{-1/2},  jw sigma ~ jwQQ0 d^{-1/2}); the phase e^{jk(r_x a + r_y y)} is left out."""
    rh = np.asarray(rh, float); eh = np.asarray(eh, float)
    rx, ry, rz = rh[..., 0], rh[..., 1], rh[..., 2]
    kt = K0 * np.sqrt(rx ** 2 + rz ** 2)
    ky = K0 * ry
    phi0 = np.mod(np.arctan2(rz, -rx), 2 * np.pi)
    Ey0 = eh[..., 1]
    Hy0 = -np.cross(rh, eh)[..., 1] / ETA
    KE = Ey0 * C0 * np.sin(phi0 / 2) * np.sqrt(kt)          # E_y ~ KE rho^{1/2} sin(phi/2)
    KH = Hy0 * C0 * np.cos(phi0 / 2) * np.sqrt(kt)          # H_y ~ H0 + KH rho^{1/2} cos(phi/2)
    JJ0 = -(1j / kt ** 2) * ((K0 / ETA) * KE + ky * KH)
    jwQQ0 = -(K0 / (ETA * kt ** 2)) * (K0 * ETA * KH + ky * KE)
    return JJ0, jwQQ0


def line_far(rh, a, yj, hj, M1j, Ipj):
    """Far field F (M,3) of the line sources on the edge x = a, z = 0 (samples yj, widths hj).
    M1j: z-moment of J_y (per unit length), Ipj = jw p_z.  M1j, Ipj may have shape (..., J)."""
    rh = np.asarray(rh, float)
    ph = np.exp(1j * K0 * (rh[:, [0]] * a + rh[:, [1]] * yj[None, :])) * hj[None, :] * np.sinc(rh[:, [1]] * hj[None, :])
    # np.sinc(x) = sin(pi x)/(pi x);  k r_y h/2 = pi r_y h  (lambda = 1)
    A1 = ph @ np.asarray(M1j).T if np.ndim(M1j) > 1 else ph @ M1j
    A2 = ph @ np.asarray(Ipj).T if np.ndim(Ipj) > 1 else ph @ Ipj
    rxx = np.cross(rh, np.array([1.0, 0, 0]))               # r x x^
    zperp = np.array([0, 0, 1.0])[None, :] - rh[:, [2]] * rh
    if np.ndim(A1) == 1:
        N = 1j * K0 * A1[:, None] * rxx + A2[:, None] * zperp
    else:
        N = 1j * K0 * A1[:, None, :] * rxx[:, :, None] + A2[:, None, :] * zperp[:, :, None]
    return -(1j * K0 * ETA / (4 * np.pi)) * N


def cf_floor(Lx, Ly, Delta, p, rhi, ehi, nth=160, nph=320, ny=400, second=True):
    """Closed-form (CF) floor prediction: half-plane edge coefficients (uniform amplitude along the edge, phase of the incident wave),
    finite edge array factor (quadrature), physical-optics denominator: ||F_A||^2 = 2 Lx Ly cos(theta_i).
    Returns: tau, (||F1||^2, ||F2||^2, ||F_A||^2)."""
    a = Lx / 2; b = Ly / 2
    Q = Qp(p); q2 = q2p(p) if second else 0.0
    rh, thh, phh, w, _, _ = sphere_quad(nth, nph)
    yj = (np.arange(ny) + 0.5) * Ly / ny - b
    hj = np.full(ny, Ly / ny)
    JJ0, jwQQ0 = hp_coef(rhi, ehi)
    Hx = -np.cross(rhi, ehi)[0] / ETA
    Ez = ehi[2]
    M10 = 2 * np.pi * Q * Delta ** 1.5 * JJ0 + 4 * q2 * Delta ** 2 * Hx
    Ip0 = 2 * np.pi * Q * Delta ** 1.5 * jwQQ0 + 1j * (K0 / ETA) * 4 * q2 * Delta ** 2 * Ez
    phase = np.exp(1j * K0 * rhi[1] * yj)
    F1 = line_far(rh, a, yj, hj, M10 * phase, Ip0 * phase)
    n1 = np.sum(w * np.sum(np.abs(F1) ** 2, 1))
    # second channel (reciprocity): incident = (rh_q, e_p), observation = (rhi, ehi)
    Sy = Ly * np.sinc((rh[:, 1] + rhi[1]) * Ly)             # int e^{jk(r_y + r_iy) y} dy
    g1 = np.dot(ehi, np.cross(rhi, np.array([1.0, 0, 0])))
    g2 = ehi[2]
    n2 = 0.0
    for eh in (thh, phh):
        Jq, Qq = hp_coef(rh, eh)
        F2 = -(1j * K0 * ETA / (4 * np.pi)) * Sy * 2 * np.pi * Q * Delta ** 1.5 * (1j * K0 * Jq * g1 + Qq * g2)
        n2 += np.sum(w * np.abs(F2) ** 2)
    nA = 2 * Lx * Ly * abs(rhi[2])
    return np.sqrt((n1 + n2) / nA), (n1, n2, nA)
