# -*- coding: utf-8 -*-
"""closed_form_2d.py — closed form of the floor law (T1: TM; T2: TE). The derivation is given in the paper.
Notation (half-plane notation): half-plane face phi = 0, incidence angle phi_0, F[x] Fresnel.
In the code the incidence direction is phi_i (polar angle measured from +x at the strip edge x = +a): phi_0 = pi - phi_i, theta_i = pi/2 - phi_i.
Flap: a segment of length Delta at the edge, making the angle gamma = pi*p with the continuation of the strip (+x) (p > 0: +y side).
  Conformal map: z = -(Delta/D_p) (zeta'+1+p)^{1-p} (zeta'-1+p)^{1+p},  D_p = (1-p)^{1-p}(1+p)^{1+p}
  z = -(Delta/D_p)[ zeta'^2 + s2 + s3/zeta' + c2/zeta'^2 + ... ],  s2 = -(1-p^2), s3 = 4p(1-p^2)/3, c2 = -2p^2(1-p^2)
  Q(p)  = s3 / (2 D_p^{3/2}) = (2p/3)(1-p)^{(3p-1)/2}(1+p)^{-(3p+1)/2}
  q1(p) = sqrt(2 pi) Q(p),   q2(p) = pi p^2 (1-p^2) / D_p^2
"""
import numpy as np


def D_p(p):
    return (1 - p) ** (1 - p) * (1 + p) ** (1 + p)


def Q(p):
    return (2 * p / 3.0) * (1 - p * p) / D_p(p) ** 1.5


def q1(p):
    return np.sqrt(2 * np.pi) * Q(p)


def q2(p):
    return np.pi * p * p * (1 - p * p) / D_p(p) ** 2


KE0 = 2 * np.sqrt(2 / np.pi) * np.exp(1j * np.pi / 4)        # half-plane edge coefficient factor


def tm_kernels(phi, phi_i, kD, p, ka):
    """TM error kernel (with the half-plane edge coefficient): T_oe (odd pattern, even incidence), T_oo, T_eo."""
    ph = np.exp(1j * ka * (np.cos(phi) + np.cos(phi_i)))
    Toe = -q1(p) * np.exp(1j * np.pi / 4) * kD ** 1.5 * np.cos(phi_i / 2) * np.sin(phi) * ph
    Too = -1j * q2(p) * kD ** 2 * np.sin(phi_i) * np.sin(phi) * ph
    Teo = -q1(p) * np.exp(1j * np.pi / 4) * kD ** 1.5 * np.sin(phi_i) * np.cos(phi / 2) * ph
    return Toe, Too, Teo


def te_kernels(phi, phi_i, kD, p, ka):
    """TE error kernel (H_z pattern): T_eo (even pattern, odd incidence), T_ee, T_oe."""
    ph = np.exp(1j * ka * (np.cos(phi) + np.cos(phi_i)))
    Teo = -q1(p) * np.exp(1j * np.pi / 4) * kD ** 1.5 * np.sin(phi_i / 2) * np.cos(phi) * ph
    Tee = 1j * q2(p) * kD ** 2 * np.cos(phi_i) * np.cos(phi) * ph
    Toe = -q1(p) * np.exp(1j * np.pi / 4) * kD ** 1.5 * np.cos(phi_i) * np.sin(phi / 2) * ph
    return Teo, Tee, Toe


def C_TM(theta_i, p):
    """Leading-order constant: floor = C (k Delta)^{3/2} (k w)^{-1/2};  ||F_A||^2 = pi k w cos(theta_i) (high-frequency limit)."""
    s = np.sin(theta_i); cth = np.cos(theta_i)
    return q1(p) * np.sqrt(((1 + s) / 2 + cth ** 2) / cth)


def C_TE(theta_i, p):
    s = np.sin(theta_i); cth = np.cos(theta_i)
    return q1(p) * np.sqrt(((1 - s) / 2 + s ** 2) / cth)


def err2_TM(theta_i, kD, p, order=2):
    """||error||^2 / pi (far-field L2 over phi): leading term + (k Delta)^{1/2} correction (T_oo interference)."""
    phi_i = np.pi / 2 - theta_i
    c = np.cos(phi_i / 2); s = np.sin(phi_i)
    v = q1(p) ** 2 * (c * c + s * s)
    if order >= 2:
        v = v + np.sqrt(2) * q1(p) * q2(p) * c * s * np.sqrt(kD) + q2(p) ** 2 * s * s * kD
    return v * kD ** 3


def err2_TE(theta_i, kD, p, order=2):
    phi_i = np.pi / 2 - theta_i
    s = np.sin(phi_i / 2); c = np.cos(phi_i)
    v = q1(p) ** 2 * (s * s + c * c)
    if order >= 2:
        v = v - np.sqrt(2) * q1(p) * q2(p) * s * c * np.sqrt(kD) + q2(p) ** 2 * c * c * kD
    return v * kD ** 3


def floor_closed(pol, theta_i, kD, kw, p, order=1):
    e2 = (err2_TM if pol == 'TM' else err2_TE)(theta_i, kD, p, order)
    return np.sqrt(np.pi * e2) / np.sqrt(np.pi * kw * np.cos(theta_i))


if __name__ == "__main__":
    for p in (0.25, 1 / 3, 0.42, 0.5, 2 / 3, 0.75):
        print("p=%.3f D_p=%.5f Q=%.5f q1=%.5f q2=%.5f  C_TM(0,30,60)=%s  C_TE=%s" % (p, D_p(p), Q(p), q1(p), q2(p),
              ' '.join('%.4f' % C_TM(np.deg2rad(t), p) for t in (0, 30, 60)), ' '.join('%.4f' % C_TE(np.deg2rad(t), p) for t in (0, 30, 60))))
    # numerical check of the conformal-map coefficients: expansion of W(zeta') = (zeta'+1+p)^{1-p}(zeta'-1+p)^{1+p}
    import mpmath as mp
    mp.mp.dps = 40
    for p in (0.25, 0.5, 0.75):
        f = lambda t: (1 + (1 + p) * t) ** (1 - p) * (1 - (1 - p) * t) ** (1 + p)      # t = 1/zeta': W/zeta'^2 = 1 + s2 t^2 + s3 t^3 + c2 t^4
        cs = mp.taylor(f, mp.mpf(0), 4)
        print("p=%.2f Taylor (1, 0, s2, s3, c2) =" % p, [mp.nstr(x, 12) for x in cs], " closed: s2=%.10f s3=%.10f c2=%.10f" % (-(1 - p * p), 4 * p * (1 - p * p) / 3, -2 * p * p * (1 - p * p)))
