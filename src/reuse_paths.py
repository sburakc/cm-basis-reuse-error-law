# -*- coding: utf-8 -*-
"""reuse_paths.py — algebra SHARED by the 2-D and 3-D versions of Task A (cost / accuracy comparison).  Far-field space, real stacked form.

A structure (body) is given by the triple:
  Z    (N x N complex symmetric; Z = R + jX, R = Shat^T Shat),
  Shat (m2 x N REAL; m2 = 2 x number of pattern samples; Shat = [Re S; Im S]),
  Vp   (N x m complex; excitation vectors such that field = unstack(Shat Z^{-1} Vp)).
3-D (rwg3d): S I = F (stacked far field), Vp = V_plane.   2-D (em2d): beta = -S I, Vp = S^H alpha (the common sign does not affect the error measure).

Routes:
  cm_far      : characteristic modes by the far-field route (same method as experiment_3d.cm_compute).
  route_i     : first N modes of A + P^{ABA} = U^T Z_B^{-1} U,  U = Shat_B^T Ghat_A.
  route_ii    : the own modes of B.
  route_iva   : enrichment in pattern space (N mode patterns of A + r of the local RWG patterns).
  route_ivb   : enrichment in current space (reduced Galerkin: N mode currents of A + local RWGs).
  schur_solve : exact solution of B when the LU of A is at hand (incremental full MoM).
"""
import time
import numpy as np
import scipy.linalg as sla


def unstack(x):
    """Stacked (upper; lower) complex vector -> complex pattern: upper + j lower."""
    h = x.shape[0] // 2
    return x[:h] + 1j * x[h:]


def field(Shat, I):
    h = Shat.shape[0] // 2
    return Shat[:h] @ I + 1j * (Shat[h:] @ I)


def rel(F, Fref):
    return np.linalg.norm(F - Fref, axis=0) / np.linalg.norm(Fref, axis=0)


class Counter:
    """Step-by-step wall-clock time (perf_counter)."""

    def __init__(self):
        self.t = {}
        self._t0 = None

    def start(self):
        self._t0 = time.perf_counter()

    def bit(self, name):
        self.t[name] = self.t.get(name, 0.0) + time.perf_counter() - self._t0
        self._t0 = time.perf_counter()


def median_elapsed(f, n=5):
    ts = []
    out = None
    for _ in range(n):
        t0 = time.perf_counter(); out = f(); ts.append(time.perf_counter() - t0)
    return float(np.median(ts)), out


# ----------------------------------------------------------------------------- characteristic modes (far-field route)
def cm_far(Z, Shat, tol=1e-13, mu=0.6180339887, lam_max=1e8, lu=None):
    """T^ = Shat Z^{-1} Shat^T = sum g g^T/(1 + j lam)  (in the range of Shat).
    Returns: lam (increasing |lam|), t = 1/(1 + j lam), Ghat (m2 x n real orthonormal), Icm (N x n real), lu, sv, rank, elapsed (per step)."""
    sa = Counter(); sa.start()
    U, sv, Vt = sla.svd(Shat, full_matrices=False, lapack_driver="gesdd")
    r = int(np.sum(sv > tol * sv[0]))
    U = U[:, :r]; Vr = Vt[:r].T; sr = sv[:r]
    sa.bit("svd")
    if lu is None:
        lu = sla.lu_factor(Z)
    sa.bit("lu")
    W = Vr.T @ sla.lu_solve(lu, Vr.astype(complex))
    sa.bit("solution_r")
    Tr = (sr[:, None] * W) * sr[None, :]
    Tr = 0.5 * (Tr + Tr.T)
    w, Q = np.linalg.eigh(Tr.real + mu * Tr.imag)
    D = Q.T @ Tr @ Q
    t = np.diag(D).copy()
    offd = float(np.abs(D - np.diag(t)).max())
    with np.errstate(divide="ignore", invalid="ignore"):
        it = 1.0 / t
    lam = it.imag
    order = np.argsort(np.abs(lam))
    lam = lam[order]; t = t[order]; Q = Q[:, order]
    n = int(np.sum(np.abs(lam) <= lam_max))
    lam = lam[:n]; t = t[:n]; Q = Q[:, :n]
    gh = U @ Q
    sa.bit("eigdecomp")
    Ic = sla.lu_solve(lu, (Shat.T @ gh).astype(complex)) * (1 + 1j * lam)[None, :]
    sa.bit("mode_current")
    return dict(lam=lam, t=t, Ghat=gh, Icm=Ic.real, lu=lu, sv=sv, rank=r, offd=offd,
                Icm_imag=float(np.abs(Ic.imag).max() / np.abs(Ic.real).max()), elapsed=dict(sa.t))


# ----------------------------------------------------------------------------- routes
def route_i(cmA, VpA, ZB_lu, ShatB, Nlist, Fref):
    """Reuse.  Returns: eps (len(Nlist), m), P, U, elapsed."""
    sa = Counter(); sa.start()
    G = cmA["Ghat"]
    U = ShatB.T @ G                                           # (N_B, n)
    sa.bit("U")
    X = sla.lu_solve(ZB_lu, U.astype(complex))
    sa.bit("solution_n")
    P = U.T @ X
    sa.bit("P")
    a = cmA["Icm"].T @ VpA
    eps = np.zeros((len(Nlist), VpA.shape[1]))
    for i, N in enumerate(Nlist):
        eps[i] = rel(unstack(G[:, :N] @ (P[:N, :N] @ a[:N])), Fref)
    return dict(eps=eps, P=P, U=U, a=a, elapsed=dict(sa.t))


def route_ii(cmB, VpB, Nlist, Fref):
    a = cmB["Icm"].T @ VpB
    eps = np.zeros((len(Nlist), VpB.shape[1]))
    for i, N in enumerate(Nlist):
        eps[i] = rel(unstack(cmB["Ghat"][:, :N] @ (cmB["t"][:N, None] * a[:N])), Fref)
    return dict(eps=eps, a=a)


def route_iva(cmA, VpA, ZB_lu, ShatB, VpB, local, N, rlist, Fref, tol=1e-12):
    """Enrichment in pattern space.  rlist: values of r to try (None -> automatic, r_full included).
    Returns: r (list), eps (len(r), m), r_full, sv_local, elapsed."""
    sa = Counter(); sa.start()
    G = cmA["Ghat"][:, :N]
    Sl = ShatB[:, local]
    C = G.T @ Sl                                              # (N, n_local) = U_{local,N}^T
    Slp = Sl - G @ C
    Uq, sq, Wt = sla.svd(Slp, full_matrices=False)
    rt = int(np.sum(sq > tol * sq[0]))
    sa.bit("svd_local")
    Q = np.concatenate([G, Uq[:, :rt]], 1)
    U = ShatB.T @ Q
    X = sla.lu_solve(ZB_lu, U.astype(complex))
    P = U.T @ X
    sa.bit("solution_and_P")
    aN = cmA["Icm"][:, :N].T @ VpA
    al = (Wt[:rt] @ (VpB[local] - C.T @ aN)) / sq[:rt, None]
    a = np.concatenate([aN, al], 0)
    rl = sorted(set([r for r in (rlist or []) if r <= rt] + [rt]))
    eps = np.zeros((len(rl), VpA.shape[1]))
    for i, r in enumerate(rl):
        ix = np.r_[np.arange(N), N + np.arange(r)]
        eps[i] = rel(unstack(Q[:, ix] @ (P[np.ix_(ix, ix)] @ a[ix])), Fref)
    return dict(r=rl, eps=eps, r_full=rt, sv_local=sq, elapsed=dict(sa.t))


def route_ivb(cmA, ZB, ShatB, VpB, nA, local, N, Fref, ZAA_diagonal=None):
    """Enrichment in current space (reduced Galerkin).  local: degrees of freedom of B added as unit vectors.
    Returns: eps (m,), size, elapsed."""
    sa = Counter(); sa.start()
    Ic = cmA["Icm"][:, :N]
    local = np.asarray(local)
    if ZAA_diagonal is None:
        Znn = Ic.T @ (ZB[:nA, :nA] @ Ic)
    else:
        Znn = np.diag(ZAA_diagonal[:N])
    sa.bit("Z_mode_mode")
    Znl = Ic.T @ ZB[:nA][:, local]
    Zll = ZB[np.ix_(local, local)]
    nl = len(local)
    Zr = np.zeros((N + nl, N + nl), complex)
    Zr[:N, :N] = Znn; Zr[:N, N:] = Znl; Zr[N:, :N] = Znl.T; Zr[N:, N:] = Zll
    sa.bit("Z_reduced")
    lu = sla.lu_factor(Zr)
    sa.bit("lu")
    Vr = np.concatenate([Ic.T @ VpB[:nA], VpB[local]], 0)
    c = sla.lu_solve(lu, Vr)
    sa.bit("solution")
    I = np.zeros((ZB.shape[0], VpB.shape[1]), complex)
    I[:nA] = Ic @ c[:N]
    I[local] += c[N:]
    F = field(ShatB, I)
    return dict(eps=rel(F, Fref), size=int(N + len(local)), elapsed=dict(sa.t), I=I)


def schur_solve(luA, ZB, nA, VpB):
    """Exact solution of B when the LU of A is at hand.  Returns: I, elapsed."""
    sa = Counter(); sa.start()
    ZAB = ZB[:nA, nA:]
    Y = sla.lu_solve(luA, ZAB)
    sa.bit("solution_ny")
    Sc = ZB[nA:, nA:] - ZAB.T @ Y
    luS = sla.lu_factor(Sc)
    sa.bit("lu_schur")
    xA0 = sla.lu_solve(luA, VpB[:nA])
    xn = sla.lu_solve(luS, VpB[nA:] - ZAB.T @ xA0)
    xA = xA0 - Y @ xn
    sa.bit("solution_excitation")
    return np.concatenate([xA, xn], 0), dict(sa.t)
