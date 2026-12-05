# -*- coding: utf-8 -*-
"""
em2d.py — 2-D MoM engine (PEC, open or closed polygonal line; e^{+jwt}; lambda = 1, eta = 1).

TM (E_z, Dirichlet): pulse basis + Galerkin.
  Z = R + jX,  Z_{mu,nu} = (k eta/4) int int H0^(2)(k|r-r'|) dl dl'
  S_{m,nu} = c int_nu J_m(k rho) e^{-jm phi} dl, c = sqrt(k eta/4);  R = S^H S;  T = -S Z^{-1} S^H
TE (H_z, Neumann): piecewise linear (rooftop) basis + Galerkin EFIE.
  Z_{mn} = (k eta/4) int int [ t.t' f_m f_n - (1/k^2) f_m' f_n' ] H0^(2)(k|r-r'|) ds ds'
  H_z^inc = sum_m alpha_m J_m(k rho) e^{jm phi};  E_t^inc = (eta/(jk)) d_n H_z^inc,  n = z x t = (-t_y, t_x)
  U_{m,n} = int f_n d_n[ J_m(k rho) e^{-jm phi} ] ds;  V = (eta/(jk)) U^H alpha;  beta = (1/(4j)) U I
  S = sqrt(eta/(4k)) U;  R = S^H S;  T = -S Z^{-1} S^H
Both: scattered field  sum_m beta_m H_m^(2)(k rho) e^{jm phi};  far field F(phi) = sum_m beta_m j^m e^{jm phi}.

Mesh: each straight segment is graded geometrically towards its marked ends (cell length ~ (r-1) x distance to the end,
    between h_min and h_max). Cell pairs are classified by node number (touching = shared node).
Quadrature (Y0 kernel, weights (1-u),(u)):
  - self cell: difference variable d = |u-v|, inner integral in closed form (polynomial), outer integral d = t^6 + Gauss-Legendre;
  - touching pair: Duffy (two triangles), xi = t^3 + Gauss-Legendre;
  - separated pair: Gauss-Legendre, number of points by distance (24 / 14 / 8 / 4).
Thread limit 4.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "4"

import numpy as np
from scipy import special, linalg

LAM = 1.0
K0 = 2.0 * np.pi / LAM
ETA = 1.0


def _gl01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


# ----------------------------------------------------------------------------- mesh
def nodes_1d(L, hmax, hmin, r, ga, gb):
    """Nodes on [0, L]. ga / gb: grade towards the first / last end."""
    def march(Lh):
        t = [0.0]
        while t[-1] < Lh * (1 - 1e-12):
            h = min(hmax, max(hmin, (r - 1.0) * t[-1]))
            t.append(t[-1] + h)
        t = np.array(t)
        if len(t) > 2 and (t[-1] - Lh) > 0.5 * (t[-1] - t[-2]):
            t = t[:-1]
        return t * (Lh / t[-1])
    if ga and gb:
        a = march(0.5 * L)
        return np.concatenate([a, L - a[-2::-1]])
    if ga:
        return march(L)
    if gb:
        return L - march(L)[::-1]
    n = max(1, int(np.ceil(L / hmax - 1e-9)))
    return np.linspace(0.0, L, n + 1)


class Mesh:
    """Polygonal line mesh. vertices: list of corners; grade: grading for each corner (list of bool, or None = all);
    closed: closed polygon (the last corner is joined to the first)."""

    def __init__(self, vertices, hmax, hmin=None, r=1.3, grade=None, closed=False, uniform=False):
        V = np.asarray(vertices, dtype=float)
        nv = len(V)
        if grade is None:
            grade = [True] * nv
        if uniform:
            grade = [False] * nv
        if hmin is None:
            hmin = hmax
        segs = [(i, i + 1) for i in range(nv - 1)]
        if closed:
            segs.append((nv - 1, 0))
        pts = [V[0]]
        self.vertex_node = {0: 0}
        for (i0, i1) in segs:
            a, b = V[i0], V[i1]
            L = np.hypot(*(b - a))
            t = nodes_1d(L, hmax, hmin, r, grade[i0], grade[i1])
            seg_pts = a[None, :] + (t[1:, None] / L) * (b - a)[None, :]
            seg_pts[-1] = b
            pts.extend(list(seg_pts))
            self.vertex_node[i1] = len(pts) - 1
        pts = np.array(pts)
        ncell = len(pts) - 1
        n0 = np.arange(ncell); n1 = np.arange(1, ncell + 1)
        if closed:
            n1[-1] = 0
            nodes = pts[:-1]
        else:
            nodes = pts
        self.nodes = nodes
        self.n0 = n0; self.n1 = n1
        self.closed = closed
        self.P0 = pts[:-1].copy(); self.P1 = pts[1:].copy()
        d = self.P1 - self.P0
        self.L = np.hypot(d[:, 0], d[:, 1])
        self.t = d / self.L[:, None]
        self.N = ncell
        self.nnode = len(nodes)


# ----------------------------------------------------------------------------- Y0 moments
def y0_moments(mesh, k=K0, chunk=60000):
    """W[a][b][i,j] = L_i L_j int_0^1 int_0^1 phi_a(u) phi_b(v) Y0(k|r_i(u)-r_j(v)|) du dv,
    phi_0 = 1-u, phi_1 = u (u: local coordinate of the cell from P0 to P1)."""
    N = mesh.N
    P0, P1, L, tv = mesh.P0, mesh.P1, mesh.L, mesh.t
    mid = 0.5 * (P0 + P1)
    W = np.zeros((2, 2, N, N))
    iu, ju = np.triu_indices(N, k=1)
    touch = (mesh.n0[iu] == mesh.n0[ju]) | (mesh.n0[iu] == mesh.n1[ju]) | (mesh.n1[iu] == mesh.n0[ju]) | (mesh.n1[iu] == mesh.n1[ju])
    dist = np.hypot(mid[iu, 0] - mid[ju, 0], mid[iu, 1] - mid[ju, 1])
    gap = (dist - 0.5 * (L[iu] + L[ju])) / np.maximum(L[iu], L[ju])

    def quad_pairs(sel, n):
        idx = np.nonzero(sel)[0]
        if idx.size == 0:
            return
        u, w = _gl01(n)
        f0 = w * (1 - u); f1 = w * u
        for s0 in range(0, idx.size, max(1, chunk * 16 // (n * n))):
            sl = idx[s0:s0 + max(1, chunk * 16 // (n * n))]
            ii = iu[sl]; jj = ju[sl]
            pi = P0[ii][:, None, :] + u[None, :, None] * (P1[ii] - P0[ii])[:, None, :]
            pj = P0[jj][:, None, :] + u[None, :, None] * (P1[jj] - P0[jj])[:, None, :]
            R = np.hypot(pi[:, :, None, 0] - pj[:, None, :, 0], pi[:, :, None, 1] - pj[:, None, :, 1])
            Yv = special.y0(k * R)
            LL = L[ii] * L[jj]
            A0 = np.einsum('pab,a->pb', Yv, f0); A1 = np.einsum('pab,a->pb', Yv, f1)
            w00 = (A0 @ f0) * LL; w01 = (A0 @ f1) * LL; w10 = (A1 @ f0) * LL; w11 = (A1 @ f1) * LL
            W[0, 0, ii, jj] = w00; W[0, 1, ii, jj] = w01; W[1, 0, ii, jj] = w10; W[1, 1, ii, jj] = w11
            W[0, 0, jj, ii] = w00; W[1, 0, jj, ii] = w01; W[0, 1, jj, ii] = w10; W[1, 1, jj, ii] = w11
    nt = ~touch
    quad_pairs(nt & (gap < 0.05), 40)
    quad_pairs(nt & (gap >= 0.05) & (gap < 0.3), 24)
    quad_pairs(nt & (gap >= 0.3) & (gap < 1.5), 14)
    quad_pairs(nt & (gap >= 1.5) & (gap < 6.0), 8)
    quad_pairs(nt & (gap >= 6.0), 4)

    # touching pairs (shared node): Duffy + xi = t^3
    idx = np.nonzero(touch)[0]
    if idx.size:
        ii = iu[idx]; jj = ju[idx]
        ci0 = (mesh.n0[ii] == mesh.n0[jj]) | (mesh.n0[ii] == mesh.n1[jj])      # is the shared end of i its P0
        cj0 = (mesh.n0[jj] == mesh.n0[ii]) | (mesh.n0[jj] == mesh.n1[ii])      # is the shared end of j its P0
        ei = np.where(ci0[:, None], tv[ii], -tv[ii])
        ej = np.where(cj0[:, None], tv[jj], -tv[jj])
        Li = L[ii]; Lj = L[jj]
        q = 3
        tq, wt = _gl01(30)
        xi = tq ** q; wxi = wt * q * tq ** (q - 1)
        et, we = _gl01(30)
        G = np.zeros((2, 2, idx.size))                                         # weights measured from the shared corner (u', v'): psi_0 = 1-u', psi_1 = u'
        # triangle 1: u' = xi, v' = xi*eta ; triangle 2: u' = xi*eta, v' = xi
        for tri in (1, 2):
            if tri == 1:
                cvec = Li[:, None, None] * ei[:, None, :] - (Lj[:, None] * et[None, :])[:, :, None] * ej[:, None, :]
            else:
                cvec = (Li[:, None] * et[None, :])[:, :, None] * ei[:, None, :] - Lj[:, None, None] * ej[:, None, :]
            cn = np.hypot(cvec[:, :, 0], cvec[:, :, 1])                         # (p, n_eta)
            Yv = special.y0(k * cn[:, :, None] * xi[None, None, :])              # (p, n_eta, n_xi)
            if tri == 1:
                up = np.broadcast_to(xi[None, :], (et.size, xi.size)); vp = et[:, None] * xi[None, :]
            else:
                up = et[:, None] * xi[None, :]; vp = np.broadcast_to(xi[None, :], (et.size, xi.size))
            base = we[:, None] * (wxi * xi)[None, :]                             # Jacobian xi
            for a in (0, 1):
                fa = (1 - up) if a == 0 else up
                for b in (0, 1):
                    fb = (1 - vp) if b == 0 else vp
                    G[a, b] += np.einsum('pen,en->p', Yv, base * fa * fb)
        LL = Li * Lj
        for a in (0, 1):
            for b in (0, 1):
                # local weight indices: phi_a = psi_a if the shared end is P0, phi_a = psi_{1-a} if it is P1
                ai = np.where(ci0, a, 1 - a); bj = np.where(cj0, b, 1 - b)
                val = G[ai, bj, np.arange(idx.size)] * LL
                W[a, b, ii, jj] = val
                W[b, a, jj, ii] = val
    # self cells
    tq, wt = _gl01(60)
    p = 6
    d = tq ** p; wd = wt * p * tq ** (p - 1)
    m = 1 - d
    P00 = m ** 2 - m ** 3 / 3.0
    P01 = m ** 3 / 3.0 + m - m ** 2
    Yv = special.y0(k * L[:, None] * d[None, :])
    s00 = (Yv @ (wd * P00)) * L ** 2
    s01 = (Yv @ (wd * P01)) * L ** 2
    ar = np.arange(N)
    W[0, 0, ar, ar] = s00; W[1, 1, ar, ar] = s00; W[0, 1, ar, ar] = s01; W[1, 0, ar, ar] = s01
    return W


def cyl_harm(pts, M, k=K0):
    """psi_m = J_m(k rho) e^{-jm phi}, m = -M..M, pts (...,2) -> (2M+1, ...)."""
    rho = np.hypot(pts[..., 0], pts[..., 1]); phi = np.arctan2(pts[..., 1], pts[..., 0])
    m = np.arange(-M, M + 1).reshape((-1,) + (1,) * rho.ndim)
    return special.jv(m, k * rho[None]) * np.exp(-1j * m * phi[None])


def cyl_harm_grad(pts, M, k=K0):
    """d_x psi_m, d_y psi_m (psi_m = J_m(k rho) e^{-jm phi}) — raising / lowering relations."""
    ps = cyl_harm(pts, M + 1, k)                 # m = -M-1..M+1
    lo = ps[:-2]; hi = ps[2:]                   # psi_{m-1}, psi_{m+1}
    dx = 0.5 * k * (lo - hi)
    dy = (0.5 * k / 1j) * (lo + hi)
    return dx, dy


# ----------------------------------------------------------------------------- bodies
class BodyTM:
    """TM (E_z): pulse basis, Galerkin."""

    def __init__(self, mesh, M, W=None):
        self.mesh = mesh; self.M = M
        if W is None:
            W = y0_moments(mesh)
        self.X = -(K0 * ETA / 4.0) * (W[0, 0] + W[0, 1] + W[1, 0] + W[1, 1])
        u, w = _gl01(6)
        pts = mesh.P0[:, None, :] + u[None, :, None] * (mesh.P1 - mesh.P0)[:, None, :]
        ps = cyl_harm(pts, M)                                       # (2M+1, N, nq)
        self.S = np.sqrt(K0 * ETA / 4.0) * (ps @ w) * mesh.L[None, :]
        R = self.S.conj().T @ self.S
        self.R_imag_max = float(np.abs(R.imag).max())
        self.R = R.real
        self.N = mesh.N
        self._factor()

    def _factor(self):
        Z = self.R + 1j * self.X
        self.dsc = 1.0 / np.sqrt(np.abs(np.diag(Z)))
        self._lu = linalg.lu_factor(Z * self.dsc[:, None] * self.dsc[None, :])

    def solve(self, rhs):
        rhs = np.asarray(rhs, dtype=complex)
        sc = self.dsc if rhs.ndim == 1 else self.dsc[:, None]
        return sc * linalg.lu_solve(self._lu, sc * rhs)

    def T_apply(self, alpha):
        return -self.S @ self.solve(self.S.conj().T @ alpha)


class BodyTE(BodyTM):
    """TE (H_z): rooftop basis, Galerkin EFIE."""

    def __init__(self, mesh, M, W=None):
        self.mesh = mesh; self.M = M
        if W is None:
            W = y0_moments(mesh)
        Nc = mesh.N
        # rooftops: every node shared by two cells. (cL: cell that ends at the node, cR: cell that starts at the node)
        endc = {int(mesh.n1[c]): c for c in range(Nc)}
        begc = {int(mesh.n0[c]): c for c in range(Nc)}
        roofs = [(endc[n], begc[n]) for n in range(mesh.nnode) if n in endc and n in begc]
        self.roofs = roofs
        Nb = len(roofs)
        # A0: (Nc x Nb) coefficient of phi_0 (falling) in each cell; A1: phi_1 (rising); Dm: derivative (pulse) coefficient
        A0 = np.zeros((Nc, Nb)); A1 = np.zeros((Nc, Nb)); Dm = np.zeros((Nc, Nb))
        for b, (cL, cR) in enumerate(roofs):
            A1[cL, b] = 1.0; Dm[cL, b] = 1.0 / mesh.L[cL]
            A0[cR, b] = 1.0; Dm[cR, b] = -1.0 / mesh.L[cR]
        tt = mesh.t @ mesh.t.T
        Wp = W[0, 0] + W[0, 1] + W[1, 0] + W[1, 1]
        vec = (A0.T @ (tt * W[0, 0]) @ A0 + A0.T @ (tt * W[0, 1]) @ A1 + A1.T @ (tt * W[1, 0]) @ A0 + A1.T @ (tt * W[1, 1]) @ A1)
        chg = Dm.T @ Wp @ Dm
        self.X = -(K0 * ETA / 4.0) * (vec - chg / K0 ** 2)
        self.X = 0.5 * (self.X + self.X.T)
        # U_{m,b} = int f_b d_n psi_m ds, n = (-t_y, t_x)
        u, w = _gl01(8)
        pts = mesh.P0[:, None, :] + u[None, :, None] * (mesh.P1 - mesh.P0)[:, None, :]
        dx, dy = cyl_harm_grad(pts, M)                               # (2M+1, Nc, nq)
        dn = -mesh.t[None, :, 1, None] * dx + mesh.t[None, :, 0, None] * dy
        c0 = (dn @ (w * (1 - u))) * mesh.L[None, :]                  # (2M+1, Nc)
        c1 = (dn @ (w * u)) * mesh.L[None, :]
        self.U = c0 @ A0 + c1 @ A1
        self.S = np.sqrt(ETA / (4.0 * K0)) * self.U
        R = self.S.conj().T @ self.S
        self.R_imag_max = float(np.abs(R.imag).max())
        self.R = R.real
        self.N = Nb
        self.A0 = A0; self.A1 = A1; self.Dm = Dm
        self._factor()


# ----------------------------------------------------------------------------- far field, incidence, parity
def alpha_plane(phi_i, M):
    """Plane wave  exp(jk(x cos phi_i + y sin phi_i))  (incident from the direction phi_i): alpha_m = j^m e^{-jm phi_i}."""
    m = np.arange(-M, M + 1)
    return (1j ** m) * np.exp(-1j * m * phi_i)


def farfield_matrix(M, nphi=720):
    phi = -np.pi + (np.arange(nphi) + 0.5) * 2 * np.pi / nphi
    m = np.arange(-M, M + 1)
    return phi, (1j ** m)[None, :] * np.exp(1j * phi[:, None] * m[None, :])


def parity_embeddings(M):
    """E (even patterns), O (odd patterns): F(phi) = sum beta_m j^m e^{jm phi}; under phi -> -phi
    even: beta_{-m} = (-1)^m beta_m ; odd: beta_{-m} = -(-1)^m beta_m. The columns are orthonormal."""
    E = np.zeros((2 * M + 1, M + 1)); O = np.zeros((2 * M + 1, M))
    E[M, 0] = 1.0
    for m in range(1, M + 1):
        E[M + m, m] = 1 / np.sqrt(2.0); E[M - m, m] = ((-1) ** m) / np.sqrt(2.0)
        O[M + m, m - 1] = 1 / np.sqrt(2.0); O[M - m, m - 1] = -((-1) ** m) / np.sqrt(2.0)
    return E, O


def cm_modes(X, Sreal, s_tol=1e-14):
    """Characteristic modes by the far-field route: K = S X^{-1} S^T, kappa = 1/lam.
    Sreal: real (n_sub x N) — the real form of S in the pattern subspace of A."""
    Y, sv, Wt = np.linalg.svd(Sreal, full_matrices=False)
    r = int(np.sum(sv > s_tol * sv[0]))
    Yr = Y[:, :r]
    d = 1.0 / np.sqrt(np.abs(np.diag(X)))
    Xs = X * d[:, None] * d[None, :]
    XiSt = d[:, None] * linalg.solve(Xs, d[:, None] * Sreal.T, assume_a='sym')
    Kf = Sreal @ XiSt
    Kf = 0.5 * (Kf + Kf.T)
    Kr = Yr.T @ Kf @ Yr
    Kr = 0.5 * (Kr + Kr.T)
    kap, v = np.linalg.eigh(Kr)
    order = np.argsort(-np.abs(kap))
    kap = kap[order]; v = v[:, order]
    with np.errstate(divide='ignore'):
        lam = 1.0 / kap
    return lam, Yr @ v, sv, kap
