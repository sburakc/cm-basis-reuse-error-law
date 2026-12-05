# -*- coding: utf-8 -*-
"""kmatrix_2d.py — higher orders of the 2-D floor law (edge-wave T-matrix form).

Notation (paper, Section 4; half-plane notation): edge at the origin, strip face phi = 0, incidence angle phi_0,
u_i = exp[jk rho cos(phi - phi_0)], time e^{jwt}.  eps = k Delta, p = gamma/pi.

Edge waves (eigensolutions of the half-plane):
   regular   psi_n = J_{n/2}(k rho) s_n(phi),   singular  Y_n = Y_{n/2}(k rho) s_n(phi),   outgoing  chi_n = H^(2)_{n/2}(k rho) s_n(phi)
   s_n = sin(n phi/2) (TM, Dirichlet),  cos(n phi/2) (TE, Neumann);  n = 1, 2, 3, ...
   n odd  : parity of the pattern space of A (field even in y for TM);  n even: opposite parity (free-space multipoles).
Plane wave on the half-plane:  u = sum_n a_n psi_n,   a_n = 2 e^{j n pi/4} s_n(phi_0).
With the flap:  u = sum a_n psi_n + sum b_m chi_m (rho > Delta),   b = T a.
Standing wave (K-matrix):  psi_n + sum_m kappa_mn Y_m  =>  T = j kappa (I - j kappa G)^{-1}  (G: regular part, at the edge, of the
   singular outgoing solution of A; G = I for the half-plane).
Static limit:  kappa_mn = -pi P_mn (eps/(2 D_p))^{(m+n)/2} / (Gamma(n/2+1) Gamma(m/2)),  P_mn: multipole coefficients of the
   conformal map (response rho^{-m/2} s_m to the drive rho^{n/2} s_n; unit l = Delta/D_p).  TE: P^N = -P^D.
Helmholtz correction (TM, only kappa_21 = kappa_12; relative eps^2):  kappa_21 = kappa0_21 (1 + (eps/D_p)^2 d2/e2).
Far-field pattern:  F(phi) = sum_m b_m e^{j m pi/4} s_m(phi);  ||s_m||^2 = pi, orthogonal.
Error:  m even (all inputs) + m odd (only even-n inputs).   Denominator: optical theorem  ||F_B||^2 = -2 pi Re F_B(phi_0 + pi).
"""
import numpy as np
from math import gamma as Gam, pi
import mpmath as mp

NS = 14                                   # length of the 1/t series
EULER = 0.5772156649015329


def D_p(p):
    return (1 - p) ** (1 - p) * (1 + p) ** (1 + p)


# ----------------------------------------------------------------------------- power-series arithmetic (s = 1/t)
def _mul(a, b):
    return np.convolve(a, b)[:NS]


def _pow(a, n):
    r = np.zeros(NS); r[0] = 1.0
    for _ in range(n):
        r = _mul(r, a)
    return r


def series_e(p):
    """zeta = t (1 + e1 s^2 + e2 s^3 + ...), s = 1/t, t^2 = W = -z D_p/Delta.  Returns: E (E[k] = coefficient of s^k), w (series of W/zeta^2)."""
    mp.mp.dps = 40
    f = lambda u: (1 + (1 + p) * u) ** (1 - p) * (1 - (1 - p) * u) ** (1 + p)       # u = 1/zeta: W/zeta^2
    w = np.array([float(x) for x in mp.taylor(f, mp.mpf(0), NS - 1)])
    # t/zeta = sqrt(w(u)) = v(u);  t = zeta v(1/zeta).  Inverse: zeta = t E(1/t).  Fixed-point iteration: E = 1 / v(s/E).
    v = np.zeros(NS); v[0] = 1.0
    for _ in range(60):                                                              # v^2 = w  (Newton)
        v = 0.5 * (v + _div(w, v))
    E = np.zeros(NS); E[0] = 1.0
    for _ in range(NS + 2):
        # u = s / E(s);  v(u) = sum v_k u^k
        invE = _div(_one(), E)
        acc = np.zeros(NS); uk = _one()
        sh = np.zeros(NS); sh[1] = 1.0
        u = _mul(sh, invE)
        for k in range(NS):
            acc = acc + v[k] * uk
            uk = _mul(uk, u)
        E = _div(_one(), acc)
    return E, w


def _one():
    r = np.zeros(NS); r[0] = 1.0
    return r


def _div(a, b):
    q = np.zeros(NS)
    r = a.copy().astype(float)
    for k in range(NS):
        q[k] = r[k] / b[0]
        r[k:] -= q[k] * b[:NS - k]
    return q


def multipole(p, nmax=8):
    """Dirichlet multipole matrix P[m, n] (m, n = 1..nmax; unit l = Delta/D_p = 1):
    H_n = rho^{n/2} sin(n phi/2) + sum_m P_mn rho^{-m/2} sin(m phi/2)  (zero on the conductor, harmonic).
    Also returns e (e[i] = e_i)."""
    E, w = series_e(p)
    # zeta^n = t^n E(s)^n = sum_k En[k] t^{n-k}
    B = {}
    for n in range(1, nmax + 1):
        c = _pow(E, n)                                         # c[k]: coefficient of t^{n-k}
        co = {n - k: c[k] for k in range(NS)}
        for n2 in range(n - 1, 0, -1):                         # remove the growing lower-order terms
            a = co.get(n2, 0.0)
            if a != 0.0:
                for mm, val in B[n2].items():
                    co[mm] = co.get(mm, 0.0) - a * val
        B[n] = co
    P = np.zeros((nmax + 1, nmax + 1))
    for n in range(1, nmax + 1):
        for m in range(1, nmax + 1):
            if (n + m) < NS - 1:
                P[m, n] = (-1) ** (m + n + 1) * B[n].get(-m, 0.0)
    return P, E


def kappa_static(p, eps, nmax=8, pol="TM"):
    P, E = multipole(p, nmax)
    D = D_p(p)
    kap = np.zeros((nmax, nmax))
    for m in range(1, nmax + 1):
        for n in range(1, nmax + 1):
            kap[m - 1, n - 1] = -pi * P[m, n] * (eps / (2 * D)) ** ((m + n) / 2.0) / (Gam(n / 2.0 + 1) * Gam(m / 2.0))
    if pol == "TE":
        kap = -kap
    return kap, P, E


def helmholtz_d2(p, eps):
    """TM (Dirichlet): relative eps'^2 correction d2 of the dipole (rho^{-1} sin phi) coefficient under the psi_1 drive (unit l = 1).
    U = U0 + eps'^2 U2,  U0 = Im zeta,  lap U2 = -U0,  U2 = (1/2) Im W Re F(W) + Im g1 + sum c_n H_n,  F = int zeta dW.
    d2 = -e6/8 - m1/pi - P_25/6 - (e1/2) P_23 + (e3/2) P_21 + c2 P_22,
    c2 = e2 [(1 - 2 gamma_E)/4 - (1/2) ln(eps'/2)] + Re(C_F)/2,   eps' = eps/D_p.
    C_F: F = (2/3) t^3 + 2 e1 t + 2 e2 ln t + C_F + O(1/t);  m1 = int_flap x Im g1(x) dx, Im g1 = -(1/4) sin(2 pi p) |W| Phi."""
    P, E = multipole(p, 8)
    e = {i: E[i + 1] for i in range(1, 9)}                    # e_i = coefficient of s^{i+1}
    D = D_p(p)
    epsp = eps / D
    mp.mp.dps = 30
    pp = mp.mpf(p)
    Wf = lambda z: (z + 1 + pp) ** (1 - pp) * (z - 1 + pp) ** (1 + pp)
    dWf = lambda z: 2 * (z + 2 * pp) * (z + 1 + pp) ** (-pp) * (z - 1 + pp) ** pp
    # C_F: F minus its asymptotic form, on large zeta = jY
    z0 = 1 - pp
    def Ff(z):
        return mp.quad(lambda x: x * dWf(x), mp.linspace(z0 + mp.mpf('1e-30'), z0 + mp.mpf(1), 2)) if False else None
    def F_at(z):
        # path: z0 -> z0 + j -> z (in the upper half-plane)
        path = [z0, z0 + 1j * mp.mpf(1), z]
        return mp.quad(lambda x: x * dWf(x), path)
    CF = []
    for Y in (40, 80):
        z = 1j * mp.mpf(Y)
        F = F_at(z)
        W = Wf(z)
        t = mp.sqrt(W)
        if mp.im(t) < 0:
            t = -t
        asy = (mp.mpf(2) / 3) * t ** 3 + 2 * e[1] * t + 2 * e[2] * mp.log(t) - 2 * e[3] / t - e[4] / t ** 2 - (mp.mpf(2) / 3) * e[5] / t ** 3 - 0.5 * e[6] / t ** 4
        CF.append(complex(F - asy))
    CFv = CF[-1]
    # m1: flap interval I = (-(1+p), 1-p);  |W|(x), Phi(x) = int_{1-p}^{x} zeta d|W|
    if abs(np.sin(2 * pi * p)) < 1e-14:
        m1 = 0.0
    else:
        absW = lambda x: (x + 1 + pp) ** (1 - pp) * (1 - pp - x) ** (1 + pp)
        dabsW = lambda x: -2 * (x + 2 * pp) * (x + 1 + pp) ** (-pp) * (1 - pp - x) ** pp
        Phi = lambda x: mp.quad(lambda y: y * dabsW(y), [1 - pp, x])
        m1 = float(mp.quad(lambda x: x * (-(mp.mpf(1) / 4) * mp.sin(2 * mp.pi * pp) * absW(x) * Phi(x)), [-(1 + pp), -2 * pp, 1 - pp]))
    c2 = e[2] * ((1 - 2 * EULER) / 4 - 0.5 * np.log(epsp / 2)) + CFv.real / 2
    d2 = -e[6] / 8 - m1 / pi - P[2, 5] / 6 - (e[1] / 2) * P[2, 3] + (e[3] / 2) * P[2, 1] + c2 * P[2, 2]
    return dict(d2=d2, e2=e[2], ratio=epsp ** 2 * d2 / e[2], CF=CFv, CF_convergence=abs(CF[0] - CF[1]), m1=m1, c2=c2,
                parts=dict(e6=-e[6] / 8, m1=-m1 / pi, P25=-P[2, 5] / 6, P23=-(e[1] / 2) * P[2, 3], P21=(e[3] / 2) * P[2, 1], c2P22=c2 * P[2, 2]))


def s_fn(pol):
    return (lambda n, x: np.sin(n * x / 2)) if pol == "TM" else (lambda n, x: np.cos(n * x / 2))


def a_hp(pol, phi0, nmax=8):
    s = s_fn(pol)
    n = np.arange(1, nmax + 1)
    return 2 * np.exp(1j * n * pi / 4) * s(n, phi0)


def floor(pol, p, eps, phi0, nFA2, nmax=8, level="full", a=None, a_opposite=None, helm=None, G=None, denom="optical"):
    """Floor prediction.  nFA2 = ||F_A||^2.
    level: 'leading' (only kappa_21 a_1, kappa_12 a_2: the leading law of the paper), 'second' (eq:law2 of the paper: + kappa_22),
           'static' (all of the static kappa, feedback included), 'full' (static + TM Helmholtz correction of kappa_21; if helm is given).
    a: incidence coefficients (half-plane if None);  a_opposite: coefficients for f_m(phi_0 + pi) = a_m(phi_0 + pi)/2 (half-plane if None).
    Returns: dict(tau, err2, nFB2, b, ...)."""
    s = s_fn(pol)
    idx = np.arange(1, nmax + 1)
    if a is None:
        a = a_hp(pol, phi0, nmax)
    kap, P, E = kappa_static(p, eps, nmax, pol)
    if level in ("leading", "second"):
        k2 = np.zeros_like(kap)
        k2[1, 0] = kap[1, 0]; k2[0, 1] = kap[0, 1]
        if level == "second":
            k2[1, 1] = kap[1, 1]
        T = 1j * k2
    else:
        if level == "full" and helm is not None:
            kap = kap.copy()
            kap[1, 0] *= (1 + helm); kap[0, 1] *= (1 + helm)
        Gm = np.eye(nmax) if G is None else G
        T = 1j * kap @ np.linalg.inv(np.eye(nmax) - 1j * Gm @ kap)
    even = (idx % 2 == 0)
    b = T @ a
    a_c = np.where(even, a, 0)
    b2 = T @ a_c
    err2 = pi * (np.sum(np.abs(b[even]) ** 2) + np.sum(np.abs(b2[~even]) ** 2))
    if a_opposite is None:
        a_opposite = a_hp(pol, phi0 + pi, nmax)
    dn = -2 * pi * np.real(np.sum(b * a_opposite / 2))
    if denom == "optical" and level not in ("leading", "second"):
        nFB2 = nFA2 + dn
    else:
        nFB2 = nFA2
    return dict(tau=float(np.sqrt(err2 / nFB2)), err2=float(err2), nFB2=float(nFB2), dn=float(dn), b=b, b2=b2, T=T, kap=kap)


if __name__ == "__main__":
    np.set_printoptions(precision=6, linewidth=160)
    for p in (0.5, 0.25):
        P, E = multipole(p, 6)
        D = D_p(p)
        s2 = -(1 - p * p); s3 = 4 * p * (1 - p * p) / 3; c2 = -2 * p * p * (1 - p * p)
        print("p=%.2f  e1..e6 =" % p, E[2:8])
        print("   check: e1 = -s2/2: %.3e   e2 = -s3/2: %.3e   P22 = c2: %.3e   m P_mn = n P_nm max dev: %.2e" % (
            E[2] + s2 / 2, E[3] + s3 / 2, P[2, 2] - c2, max(abs(m * P[m, n] - n * P[n, m]) for m in range(1, 6) for n in range(1, 6))))
        m3 = -2 * pi * P[2, 3] * 0  # placeholder
        print("   P_23 = %.8f  (m3 relation below)   P_41 = %.8f" % (P[2, 3], P[4, 1]))
        print("   P (m=1..5, n=1..5):\n", P[1:6, 1:6])
