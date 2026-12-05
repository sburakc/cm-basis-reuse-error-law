# -*- coding: utf-8 -*-
"""experiment_3d.py — building blocks of the 3-D experiment: construction of A and B, CM, the P^{ABA} error, the mode-free floor, the SA prediction.
Definitions: data/plate3d/results/prereg_sa.json;  theory: theory_3d.py;  engine: rwg3d.py.
"""
import os, tempfile, time
import numpy as np
import scipy.linalg as sla
import rwg3d as rw
import meshes_3d
import theory_3d as th3d

K0 = rw.K0
CACHE = os.environ.get("CM3D_CACHE", os.path.join(tempfile.gettempdir(), "cm3d_cache"))   # cache of the plate integrals
os.makedirs(CACHE, exist_ok=True)

EXCITATIONS = [("E1", 0.0, 0.0, "y"), ("E2", 0.0, 0.0, "x"), ("E3", 30.0, 0.0, "ph"), ("E4", 30.0, 0.0, "th"),
          ("E5", 45.0, 60.0, "th"), ("E6", 45.0, 60.0, "ph")]
MIRROR = np.array([1.0, 1.0, -1.0])


def excitation_vec(th, ph, pol):
    rh, thh, phh = th3d.direction(th, ph)
    e = {"y": np.array([0, 1.0, 0]), "x": np.array([1.0, 0, 0]), "th": thh, "ph": phh}[pol]
    return rh, e


def excitation_list():
    rh = np.array([excitation_vec(t, p, q)[0] for _, t, p, q in EXCITATIONS])
    eh = np.array([excitation_vec(t, p, q)[1] for _, t, p, q in EXCITATIONS])
    return rh, eh


def sphere_sec(Lx, Ly, Delta=0.2):
    r = np.sqrt((Lx / 2 + Delta) ** 2 + (Ly / 2) ** 2 + Delta ** 2)
    L = K0 * r + 1.8 * 5.3 * (K0 * r) ** (1 / 3)
    nth = int(2 * np.ceil((L + 4) / 2))
    return rw.sphere(nth, 2 * nth)


def Z_correct(Z, S):
    """Replace the real part of Z by R = Re(S^H S) (R is positive semidefinite by construction); X is symmetrized."""
    R = (S.conj().T @ S).real
    X = 0.5 * (Z.imag + Z.imag.T)
    return R + 1j * X, R, X


def build_A(Lx, Ly, level, kq=None, nproc=6, log=print):
    mesh, xn, yn = meshes_3d.mesh_A(Lx, Ly, level)
    nt = len(mesh.T)
    name = os.path.join(CACHE, "KA_%g_%g_d%d.npz" % (Lx, Ly, level))
    Kd = rw.Kstore(nt)
    t0 = time.time()
    if os.path.exists(name):
        z = np.load(name)
        Kd.K0, Kd.K1, Kd.K3 = z["K0"], z["K1"], z["K3"]
    else:
        Kd.fill(mesh, np.arange(nt), np.arange(nt), nproc=nproc)
        np.savez(name, K0=Kd.K0, K1=Kd.K1, K3=Kd.K3)
    Zp = rw.Z_build(mesh, Kd)
    kq = kq or sphere_sec(Lx, Ly)
    S = rw.S_matrix(mesh, kq)
    Z, R, X = Z_correct(Zp, S)
    log("A: Lx=%g Ly=%g level %d: triangle %d, RWG %d, sphere %dx%d, elapsed %.1f s" % (Lx, Ly, level, nt, mesh.N, kq["nth"], kq["nph"], time.time() - t0))
    return dict(mesh=mesh, xn=xn, yn=yn, Kd=Kd, Z=Z, Zp=Zp, R=R, X=X, S=S, kq=kq, Lx=Lx, Ly=Ly, level=level,
                dReZ=np.linalg.norm(Zp.real - R) / np.linalg.norm(R), asym=np.linalg.norm(Zp - Zp.T) / np.linalg.norm(Zp))


def build_B(A, Delta, gamma, nproc=6, log=print):
    """B = A + flap (gamma: angle with +x; 0 = in-plane extension).  The triangles and RWGs of A come first (nested)."""
    t0 = time.time()
    mesh, nt0, sn = meshes_3d.mesh_B(A["Lx"], A["Ly"], A["level"], Delta, gamma)
    nt = len(mesh.T)
    assert nt0 == len(A["mesh"].T) and mesh.n_inner == A["mesh"].N
    assert np.array_equal(mesh.tri_pm[:mesh.n_inner], A["mesh"].tri_pm)
    Kd = rw.Kstore(nt)
    Kd.K0[:nt0, :nt0] = A["Kd"].K0; Kd.K1[:nt0, :nt0] = A["Kd"].K1; Kd.K3[:nt0, :nt0] = A["Kd"].K3
    wing = np.arange(nt0, nt); allc = np.arange(nt)
    k0, k1, k2, k3 = rw.K_block_par(mesh, wing, allc, nproc=nproc)
    ix = np.ix_(wing, allc)
    Kd.K0[ix] = k0; Kd.K1[ix] = k1; Kd.K3[ix] = k3
    pl = np.arange(nt0)
    Kd.symmetry_writeout(wing, pl, k0[:, :nt0], k1[:, :nt0], k2[:, :nt0], k3[:, :nt0])
    Zp = rw.Z_build(mesh, Kd)
    S = rw.S_matrix(mesh, A["kq"])
    Z, R, X = Z_correct(Zp, S)
    nA = A["mesh"].N
    log("B: Delta=%g gamma=%.0f: flap cell %d, triangle %d, RWG %d (A: %d), elapsed %.1f s" % (Delta, np.rad2deg(gamma), len(sn) - 1, nt, mesh.N, nA, time.time() - t0))
    return dict(mesh=mesh, Z=Z, Zp=Zp, R=R, X=X, S=S, sn=sn, nA=nA, nt0=nt0, Delta=Delta, gamma=gamma,
                dReZ=np.linalg.norm(Zp.real - R) / np.linalg.norm(R), asym=np.linalg.norm(Zp - Zp.T) / np.linalg.norm(Zp),
                dZAA=np.linalg.norm(Zp[:nA, :nA] - A["Zp"]) / np.linalg.norm(A["Zp"]))


# ----------------------------------------------------------------------------- characteristic modes
def cm_compute(Z, S, tol=1e-13, mu=0.6180339887, lam_max=1e8):
    """CM in the far-field space: T = S^ Z^{-1} S^^T = sum g g^T /(1 + j lambda).  S^ = [Re S; Im S].
    Returns: lam (sorted by increasing |lam|), Gc (2M x n, complex mode patterns, orthonormal), Icm (N x n, real mode currents),
    t = 1/(1 + j lam), sv (singular values of S^), diagn."""
    M2, N = S.shape
    Sh = np.concatenate([S.real, S.imag], 0)
    U, sv, Vt = sla.svd(Sh, full_matrices=False, lapack_driver="gesdd")
    r = int(np.sum(sv > tol * sv[0]))
    U = U[:, :r]; Vr = Vt[:r].T; sr = sv[:r]
    lu = sla.lu_factor(Z)
    W = Vr.T @ sla.lu_solve(lu, Vr.astype(complex))
    Tr = (sr[:, None] * W) * sr[None, :]
    Tr = 0.5 * (Tr + Tr.T)
    w, Q = np.linalg.eigh(Tr.real + mu * Tr.imag)
    D = Q.T @ Tr @ Q
    t = np.diag(D).copy()
    offd = np.abs(D - np.diag(t)).max()
    with np.errstate(divide="ignore", invalid="ignore"):
        it = 1.0 / t
    lam = it.imag
    order = np.argsort(np.abs(lam))
    lam = lam[order]; t = t[order]; Q = Q[:, order]; it = it[order]
    n = int(np.sum(np.abs(lam) <= lam_max))
    lam = lam[:n]; t = t[:n]; Q = Q[:, :n]
    gh = U @ Q
    Gc = gh[:M2] + 1j * gh[M2:]
    Ic = sla.lu_solve(lu, (Sh.T @ gh).astype(complex)) * (1 + 1j * lam)[None, :]
    diagn = dict(rank=r, offd=float(offd), re_it_max=float(np.abs(it[:n].real - 1).max()), Icm_imag=float(np.abs(Ic.imag).max() / np.abs(Ic.real).max()),
                orthonorm=float(np.abs(Gc.conj().T @ Gc - np.eye(n)).max()))
    return dict(lam=lam, t=t, Gc=Gc, Icm=Ic.real, sv=sv, diagn=diagn, lu=lu)


def cm_check(A, cm, nmax=None):
    """Residual of X I = lam R I, I^T R I = delta, diagonality of P^AAA."""
    I = cm["Icm"]; lam = cm["lam"]; n = len(lam) if nmax is None else nmax
    I = I[:, :n]; lam = lam[:n]
    RI = A["R"] @ I; XI = A["X"] @ I
    res = np.linalg.norm(XI - RI * lam[None, :], axis=0) / np.maximum(np.linalg.norm(XI, axis=0), 1e-300)
    G = I.T @ RI
    U = RI                                                        # U^{AA} = R I_CM
    P = U.T @ sla.lu_solve(cm["lu"], U.astype(complex))
    d = np.diag(P)
    return dict(eigval_residual=res, IRI=float(np.abs(G - np.eye(n)).max()), P_offdiag=float(np.abs(P - np.diag(d)).max()),
                P_diag_diff=float(np.abs(d - 1 / (1 + 1j * lam)).max()))


# ----------------------------------------------------------------------------- error measures
def solution(Y, V, rhi, ehi):
    """Y: dict(mesh, Z, S).  Returns: I (N,m), F (2M,m) stacked far field (sphere-weighted)."""
    Vv = rw.V_plane(Y["mesh"], rhi, ehi)
    I = np.linalg.solve(Y["Z"], Vv)
    return Vv, I, Y["S"] @ I


def modefree_floor(B, kq, rhi, ehi):
    """tau = ||F_B(a) - Pi_+ F_B(a_+)|| / ||F_B(a)||;  also the channel shares."""
    V1 = rw.V_plane(B["mesh"], rhi, ehi)
    V2 = rw.V_plane(B["mesh"], rhi * MIRROR, ehi * MIRROR)
    I = np.linalg.solve(B["Z"], np.concatenate([V1, V2], 1))
    m = V1.shape[1]
    F = B["S"] @ I[:, :m]; Fm = B["S"] @ I[:, m:]
    Fp = 0.5 * (F + Fm)                                         # response of B to the even incidence
    Fn = 0.5 * (F - Fm)                                         # response to the odd incidence
    e = F - rw.mirror_even(Fp, kq)
    nF = np.linalg.norm(F, axis=0)
    odd_even = Fp - rw.mirror_even(Fp, kq)                        # T_-+ (odd output, even input)
    even_odd = rw.mirror_even(Fn, kq)                             # T_+- (even output, odd input)
    odd_odd = Fn - even_odd                                     # T_--
    return dict(tau=np.linalg.norm(e, axis=0) / nF, normF=nF, F=F, I=I[:, :m],
                k_tc=np.linalg.norm(odd_even, axis=0) / nF, k_ct=np.linalg.norm(even_odd, axis=0) / nF, k_tt=np.linalg.norm(odd_odd, axis=0) / nF,
                e=e)


def pABA_error(A, cm, B, rhi, ehi, Nlist=None):
    """eps(N) = ||G_N P_N a_N - F_B|| / ||F_B||;  U = Re(S_B^H G_c) (far-field route)."""
    Gc = cm["Gc"]; n = Gc.shape[1]
    VA = rw.V_plane(A["mesh"], rhi, ehi)
    a = cm["Icm"].T @ VA                                        # (n, m)
    U = (B["S"].conj().T @ Gc).real                             # (N_B, n)
    VB = rw.V_plane(B["mesh"], rhi, ehi)
    lu = sla.lu_factor(B["Z"])
    FB = B["S"] @ sla.lu_solve(lu, VB)
    P = U.T @ sla.lu_solve(lu, U.astype(complex))               # (n, n)
    nF = np.linalg.norm(FB, axis=0)
    Nlist = list(range(1, n + 1)) if Nlist is None else Nlist
    eps = np.zeros((len(Nlist), VA.shape[1]))
    for i, N in enumerate(Nlist):
        f = P[:N, :N] @ a[:N]
        eps[i] = np.linalg.norm(Gc[:, :N] @ f - FB, axis=0) / nF
    return dict(N=np.array(Nlist), eps=eps, P=P, a=a, U=U, FB=FB)


# ----------------------------------------------------------------------------- semi-analytic (SA) prediction
def edge_functional(A, m_list=(2, 3, 4, 5, 6)):
    """Linear functionals for JJ(y_j) and jw QQ(y_j) on the edge x = a of the flat plate A (preregistered rule).
    JJ_j: in row j, area integral of J_y from the edge down to the depth d_m / (h_y 2 sqrt(d_m)); intercept at d = 0 of the
    linear fit in d for m = 2..6.  Returns: LJ (ny, N), LQ (ny, N), yc, hy, raw (functionals for each m)."""
    mesh, xn, yn = A["mesh"], A["xn"], A["yn"]
    nx, ny = len(xn) - 1, len(yn) - 1
    hy = np.diff(yn); yc = 0.5 * (yn[1:] + yn[:-1])
    N = mesh.N
    # functional contribution per triangle: int_T f_n,y dS = -pref A pc_y ;  jw int_T sigma dS = -sign l
    d = np.cumsum(np.diff(xn)[::-1])                              # depths from the edge
    cell_of_tri = np.arange(len(mesh.T)) // 2
    ci = cell_of_tri // ny; cj = cell_of_tri % ny
    LJm = np.zeros((len(m_list), ny, N)); LQm = np.zeros((len(m_list), ny, N))
    for s in range(2):
        Tn = mesh.tri_pm[:, s]
        cJ = -mesh.pref[:, s] * mesh.field[Tn] * mesh.pc[:, s, 1]
        cQ = -mesh.sign[s] * mesh.extn
        for im, m in enumerate(m_list):
            ok = ci[Tn] >= nx - m
            n_idx = np.flatnonzero(ok)
            np.add.at(LJm[im], (cj[Tn[n_idx]], n_idx), cJ[n_idx])
            np.add.at(LQm[im], (cj[Tn[n_idx]], n_idx), cQ[n_idx])
    dm = np.array([d[m - 1] for m in m_list])
    sc = 1.0 / (2 * np.sqrt(dm))
    # intercept of the linear fit: g_m = c0 + c1 d_m  -> c0 = sum_m w_m g_m
    Amat = np.stack([np.ones_like(dm), dm], 1)
    w0 = np.linalg.pinv(Amat)[0]
    LJ = np.einsum("m,mjn->jn", w0 * sc, LJm) / hy[:, None]
    LQ = np.einsum("m,mjn->jn", w0 * sc, LQm) / hy[:, None]
    raw = dict(dm=dm, LJm=LJm * sc[:, None, None] / hy[None, :, None], LQm=LQm * sc[:, None, None] / hy[None, :, None])
    return LJ, LQ, yc, hy, raw


def pile(F, kq):
    """Cartesian far field F (M,3[,m]) -> stacked form of the engine (same scale and phase as S I): j sqrt(w) (e . F)/sqrt(eta)."""
    sw = np.sqrt(kq["w"])
    if F.ndim == 2:
        Ft = np.einsum("mx,mx->m", F, kq["thh"]) * sw; Fp = np.einsum("mx,mx->m", F, kq["phh"]) * sw
    else:
        Ft = np.einsum("mxa,mx->ma", F, kq["thh"]) * sw[:, None]; Fp = np.einsum("mxa,mx->ma", F, kq["phh"]) * sw[:, None]
    return 1j * np.concatenate([Ft, Fp], 0) / np.sqrt(rw.ETA)


def sa_pred(A, Delta, p, rhi, ehi, fnl=None, luA=None, second=True):
    """Semi-analytic (SA) floor: only the MoM solution of A + Q(p), q2(p).  rhi, ehi: (m,3).
    Channel 1 (odd output): line sources M1_j, jw p_z,j along the edge (radiating in free space).
    Channel 2 (even output, odd input): by reciprocity, response of A to the excitation V2 = L^T d.
    Returns: dict(tau, n1, n2, nA, F1, F2, JJ, jwQQ)."""
    mesh, kq, S = A["mesh"], A["kq"], A["S"]
    LJ, LQ, yc, hy, _ = fnl if fnl is not None else edge_functional(A)
    a = A["xn"][-1]
    Q = th3d.Qp(p); q2 = th3d.q2p(p) if second else 0.0
    luA = luA if luA is not None else sla.lu_factor(A["Z"])
    rhi = np.atleast_2d(rhi); ehi = np.atleast_2d(ehi); m = len(rhi)
    VA = rw.V_plane(mesh, rhi, ehi)
    IA = sla.lu_solve(luA, VA)
    FA = S @ IA
    JJ = LJ @ IA; jwQQ = LQ @ IA                                  # (ny, m)
    # odd part of the incident field at the edge: H_x, E_z (cell average is not needed)
    phasej = np.exp(1j * K0 * (rhi[None, :, 0] * a + rhi[None, :, 1] * yc[:, None])) * np.sinc(rhi[None, :, 1] * hy[:, None])   # (ny, m)
    Hx = -np.cross(rhi, ehi)[:, 0] / rw.ETA
    Ez = ehi[:, 2]
    c15 = 2 * np.pi * Q * Delta ** 1.5
    M1 = c15 * JJ + 4 * q2 * Delta ** 2 * Hx[None, :] * phasej
    Ip = c15 * jwQQ + 1j * (K0 / rw.ETA) * 4 * q2 * Delta ** 2 * Ez[None, :] * phasej
    F1 = pile(th3d.line_far(kq["rh"], a, yc, hy, M1.T, Ip.T), kq)                # (2M, m)
    # channel 2
    g1 = np.einsum("mx,mx->m", ehi, np.cross(rhi, np.array([1.0, 0, 0])))        # e_i . (r_i x x^)
    g2 = ehi[:, 2]
    pref = -(1j * K0 * rw.ETA / (4 * np.pi)) * c15
    dJ = pref * 1j * K0 * g1[None, :] * phasej * hy[:, None]                       # (ny, m)
    dQ = pref * g2[None, :] * phasej * hy[:, None]
    V2 = LJ.T @ dJ + LQ.T @ dQ                                                   # (N, m)
    cc = K0 * np.sqrt(rw.ETA) / (4 * np.pi)
    F2 = (1j / (cc * np.sqrt(rw.ETA))) * (S @ sla.lu_solve(luA, V2))
    n1 = np.linalg.norm(F1, axis=0) ** 2; n2 = np.linalg.norm(F2, axis=0) ** 2; nA = np.linalg.norm(FA, axis=0) ** 2
    return dict(tau=np.sqrt((n1 + n2) / nA), n1=n1, n2=n2, nA=nA, F1=F1, F2=F2, JJ=JJ, jwQQ=jwQQ, FA=FA)
