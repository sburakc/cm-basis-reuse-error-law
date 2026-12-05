# -*- coding: utf-8 -*-
"""ngsolve_efie.py — INDEPENDENT second solver: EFIE Galerkin on an open PEC surface with NGSolve (ngsolve.bem).

NO function of rwg3d.py is used.  Matrix: the HelmholtzSL operators of NGSolve (with their own singular quadrature),
basis: HDivSurface (order = 0 -> RWG / RT0), excitation vector: NGSolve LinearForm, far field: numpy sum of the current
evaluated at the NGSolve quadrature points.

NGSolve convention e^{-i w t}, G = e^{+i kappa R}/(4 pi R).  The functions in this file work with e^{-i w t};
ON RETURN the results are converted to the e^{+j w t} convention of rwg3d.py by taking the COMPLEX CONJUGATE (exactly equivalent for real polarization vectors).

  E_sca = i kappa eta [ A + (1/kappa^2) grad div A ],  A = int G J dS
  Galerkin:  -i kappa eta [ M1 - M2/kappa^2 ] I = b,   M1 = <v, int G u>,  M2 = <div v, int G div u>,
             b_m = int f_m . e exp(-i kappa r_i . r) dS      (r_i: direction the wave COMES FROM)
  Far field: E = F e^{i kappa r}/r,  F = (i kappa eta / 4 pi) [N - r(r.N)],  N(r) = int J e^{-i kappa r.r'} dS'
"""
import time
import numpy as np
import scipy.linalg as sla
import ngsolve as ng
from ngsolve.bem import HelmholtzSL
from netgen.meshing import Mesh as NGMesh, MeshPoint, Element2D, FaceDescriptor, Pnt

KAPPA = 2 * np.pi
ETA = 1.0


def direction_inconsistent(T):
    """Number of shared edges traversed in the same direction (must be 0: neighbouring triangles traverse a shared edge in opposite directions)."""
    T = np.asarray(T)
    E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]], 0)
    key = E[:, 0].astype(np.int64) * (int(T.max()) + 1) + E[:, 1]
    _, c = np.unique(key, return_counts=True)
    return int((c > 1).sum())


def fix_orientation(T):
    """Make the triangle orientations consistent through the adjacency (breadth-first propagation).  REQUIRED for the normal
    continuity of HDivSurface at the fold: on a mesh with inconsistent orientation (the two faces from Netgen) the optical theorem was off by 13 %."""
    T = np.array(T, dtype=int).copy()
    nt = len(T)
    from collections import defaultdict, deque
    nbr = defaultdict(list)
    for t in range(nt):
        for i in range(3):
            a, b = T[t, i], T[t, (i + 1) % 3]
            nbr[(min(a, b), max(a, b))].append(t)
    per = np.zeros(nt, bool)
    for t0 in range(nt):
        if per[t0]:
            continue
        per[t0] = True; q = deque([t0])
        while q:
            t = q.popleft()
            for i in range(3):
                a, b = T[t, i], T[t, (i + 1) % 3]
                for u in nbr[(min(a, b), max(a, b))]:
                    if u == t or per[u]:
                        continue
                    # u must traverse the edge in the direction (b, a)
                    iu = list(T[u]).index(a)
                    if T[u, (iu + 1) % 3] == b:
                        T[u] = T[u, ::-1]
                    per[u] = True; q.append(u)
    return T


def ngmesh_from(V, T):
    """NGSolve mesh from node / triangle arrays (open surface).  The triangle orientations must be consistent."""
    if direction_inconsistent(T) != 0:
        raise ValueError("inconsistent triangle orientation (%d shared edges in the same direction); run fix_orientation first" % direction_inconsistent(T))
    m = NGMesh(dim=3)
    pids = [m.Add(MeshPoint(Pnt(float(v[0]), float(v[1]), float(v[2])))) for v in V]
    fd = m.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    for t in T:
        m.Add(Element2D(fd, [pids[int(i)] for i in t]))
    return ng.Mesh(m)


def free_dof(mesh, fes):
    """The edge degrees of freedom on the boundary edges of the open surface (belonging to one triangle) are removed (J.nu = 0)."""
    cnt = np.zeros(mesh.nedge, int)
    for el in mesh.Elements(ng.BND):
        for e in el.edges:
            cnt[e.nr] += 1
    if cnt.max() > 2:
        raise ValueError("an edge is shared by more than two triangles")
    bnd_edge = cnt == 1
    bd = set()
    for el in fes.Elements(ng.BND):
        for e in el.edges:
            if bnd_edge[e.nr]:
                bd.update(fes.GetDofNrs(ng.NodeId(ng.EDGE, e.nr)))
    if len(bd) == 0 and bnd_edge.any():
        # if GetDofNrs(NodeId) returns empty: for order = 0 the element dof order = the element edge order
        for el in fes.Elements(ng.BND):
            dofs = list(el.dofs); eds = list(el.edges)
            if len(dofs) != 3:
                raise RuntimeError("edge-dof mapping not found for higher order")
            for d, e in zip(dofs, eds):
                if bnd_edge[e.nr]:
                    bd.add(d)
    free = np.setdiff1d(np.arange(fes.ndof), np.array(sorted(bd), dtype=int))
    return free.astype(np.int32), int(bnd_edge.sum()), int((cnt == 2).sum())


def _asym(Zv, part=256):
    """max|Z - Z^T| / max|Z|, block by block (without a full temporary matrix)."""
    mx = 0.0; mm = 0.0
    for i0 in range(0, Zv.shape[0], part):
        blk = Zv[i0:i0 + part, :]
        mx = max(mx, float(np.abs(blk - Zv[:, i0:i0 + part].T).max())); mm = max(mm, float(np.abs(blk).max()))
    return mx / mm


def matrix(mesh, order=0, bonus=4, kappa=KAPPA, log=print):
    """Z (free x free, dense, complex).  bonus: ds(bonus_intorder)."""
    t0 = time.time()
    fes = ng.HDivSurface(mesh, order=order, complex=True)
    u, v = fes.TnT()
    free, nb, ni = free_dof(mesh, fes)
    dsb = ng.ds(bonus_intorder=bonus)
    with ng.TaskManager():
        # memory: M2 first, then M1; Z is built in place (same arithmetic: Z = -i kappa eta (M1 - M2/kappa^2)).
        # the memory of the NGSolve matrix is used without a copy (.NumPy() view); no full temporary matrix is created.
        op2 = HelmholtzSL(ng.div(u.Trace()) * dsb, kappa, use_fmm=False) * ng.div(v.Trace()) * dsb
        m2 = op2.CalcSubMatrix(free, free); Z = m2.NumPy()
        as2 = _asym(Z)
        Z *= (1j * ETA / kappa)
        del op2
        op1 = HelmholtzSL(u.Trace() * dsb, kappa, use_fmm=False) * v.Trace() * dsb
        m1 = op1.CalcSubMatrix(free, free); M1 = m1.NumPy()
        as1 = _asym(M1)
        M1 *= (-1j * kappa * ETA)
        Z += M1
        del M1, m1, op1
    log("NG matrix: triangle %d, dof %d, free %d (limit edge %d, inner edge %d), order %d, bonus %d, asymmetry %.1e / %.1e, elapsed %.1f s"
        % (mesh.GetNE(ng.BND), fes.ndof, len(free), nb, ni, order, bonus, as1, as2, time.time() - t0))
    return dict(mesh=mesh, fes=fes, free=free, Z=Z, _hold=m2, order=order, bonus=bonus, asym=(float(as1), float(as2)), elapsed=time.time() - t0)


def excitation(Y, rhi, ehi, kappa=KAPPA, bonus=None):
    """b (free, m): b_m = int f . e exp(-i kappa r_i . r) dS  (NGSolve LinearForm)."""
    fes, free = Y["fes"], Y["free"]
    bonus = Y["bonus"] if bonus is None else bonus
    v = fes.TestFunction()
    rhi = np.atleast_2d(rhi); ehi = np.atleast_2d(ehi)
    B = np.zeros((len(free), len(rhi)), complex)
    for m in range(len(rhi)):
        r, e = rhi[m], ehi[m]
        ph = ng.exp(-1j * kappa * (float(r[0]) * ng.x + float(r[1]) * ng.y + float(r[2]) * ng.z))
        E = ng.CF((float(e[0]), float(e[1]), float(e[2]))) * ph
        f = ng.LinearForm(fes)
        f += E * v.Trace() * ng.ds(bonus_intorder=bonus)
        with ng.TaskManager():
            f.Assemble()
        B[:, m] = f.vec.FV().NumPy()[free]
    return B


def quad_points(mesh, order=6):
    """Quadrature points on all surface triangles (array of NGSolve MeshPoint), coordinates (P,3), weights (P,)."""
    ir = ng.IntegrationRule(ng.TRIG, order)
    wref = np.array(ir.weights)
    pts = mesh.MapToAllElements(ir, ng.BND)
    xyz = np.array(ng.CF((ng.x, ng.y, ng.z))(pts)).real.reshape(-1, 3)
    field = []
    for el in mesh.Elements(ng.BND):
        p = np.array([mesh[vv].point for vv in el.vertices])
        field.append(0.5 * np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0])))
    field = np.array(field)
    w = (2 * field[:, None] * wref[None, :]).ravel()
    return pts, xyz, w, field


def current_point(Y, I, kn=None, order=6):
    """Solution coefficients I (free, m) -> J (P,3,m) at the quadrature points."""
    fes, free, mesh = Y["fes"], Y["free"], Y["mesh"]
    if kn is None:
        kn = quad_points(mesh, order)
    pts, xyz, w, _ = kn
    I = I.reshape(len(free), -1)
    J = np.zeros((len(w), 3, I.shape[1]), complex)
    gf = ng.GridFunction(fes)
    for m in range(I.shape[1]):
        gf.vec.FV().NumPy()[:] = 0
        gf.vec.FV().NumPy()[free] = I[:, m]
        J[:, :, m] = np.array(gf(pts)).reshape(-1, 3)
    return J, xyz, w


def far_field(J, xyz, w, rh, thh, phh, kappa=KAPPA, part=400):
    """F_theta, F_phi (M, m), e^{-i w t} convention:  F = (i kappa eta/4 pi) N_transverse,  N = int J e^{-i kappa r.r'}."""
    M = len(rh); m = J.shape[2]
    Ft = np.zeros((M, m), complex); Fp = np.zeros((M, m), complex)
    Jw = J * w[:, None, None]
    c = 1j * kappa * ETA / (4 * np.pi)
    for i0 in range(0, M, part):
        sl = slice(i0, i0 + part)
        ph = np.exp(-1j * kappa * (rh[sl] @ xyz.T))                # (q, P)
        N = np.einsum("qp,pxm->qxm", ph, Jw)                        # (q,3,m)
        Ft[sl] = c * np.einsum("qxm,qx->qm", N, thh[sl])
        Fp[sl] = c * np.einsum("qxm,qx->qm", N, phh[sl])
    return Ft, Fp


def sphere(nth, nph):
    """Gauss-Legendre (cos theta) x uniform (phi) sphere quadrature; mirror (z -> -z) paired node index."""
    u, wu = np.polynomial.legendre.leggauss(nth)
    th = np.arccos(u)
    ph = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    W = np.outer(wu, np.full(nph, 2 * np.pi / nph)).ravel()
    st, ct, sp, cp = np.sin(TH).ravel(), np.cos(TH).ravel(), np.sin(PH).ravel(), np.cos(PH).ravel()
    rh = np.stack([st * cp, st * sp, ct], 1)
    thh = np.stack([ct * cp, ct * sp, -st], 1)
    phh = np.stack([-sp, cp, 0 * sp], 1)
    mirror = np.arange(nth * nph).reshape(nth, nph)[::-1, :].ravel()
    return dict(rh=rh, thh=thh, phh=phh, w=W, mirror=mirror, nth=nth, nph=nph, th=TH.ravel(), ph=PH.ravel())


def direction(theta_deg, phi_deg):
    t, p = np.deg2rad(theta_deg), np.deg2rad(phi_deg)
    rh = np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
    thh = np.array([np.cos(t) * np.cos(p), np.cos(t) * np.sin(p), -np.sin(t)])
    phh = np.array([-np.sin(p), np.cos(p), 0.0])
    return rh, thh, phh


EXCITATIONS = [("E1", 0.0, 0.0, "y"), ("E2", 0.0, 0.0, "x"), ("E3", 30.0, 0.0, "ph"), ("E4", 30.0, 0.0, "th"),
          ("E5", 45.0, 60.0, "th"), ("E6", 45.0, 60.0, "ph")]
MIRROR = np.array([1.0, 1.0, -1.0])


def excitation_list():
    R, E = [], []
    for _, t, p, q in EXCITATIONS:
        rh, thh, phh = direction(t, p)
        e = {"y": np.array([0, 1.0, 0]), "x": np.array([1.0, 0, 0]), "th": thh, "ph": phh}[q]
        R.append(rh); E.append(e)
    return np.array(R), np.array(E)


def mirror_even(Ft, Fp, kq):
    a = kq["mirror"]
    return 0.5 * (Ft - Ft[a]), 0.5 * (Fp + Fp[a])


def solution_full(Y, kq, rhi, ehi, far_order=6, log=print, saving_threshold=5000):
    """Solution for the incidence + the mirrored incidence; far field (converted to the rwg3d.py convention: conjugate), tau, optical theorem.
    Returns: dict(Ft, Fp (M,m) [e^{+jwt}], tau (m,), optical (m,), I (free, 2m) [e^{-iwt}])."""
    t0 = time.time()
    m = len(rhi)
    B = excitation(Y, np.concatenate([rhi, rhi * MIRROR]), np.concatenate([ehi, ehi * MIRROR]))
    if len(Y["free"]) > saving_threshold:
        # memory saving: in-place LU of Z^T (Fortran-ordered view); Z x = b  <=>  (Z^T)^T x = b  (trans = 1).  Z is overwritten, the residual is not computed.
        lu = sla.lu_factor(Y["Z"].T, overwrite_a=True, check_finite=False)
        I = sla.lu_solve(lu, B, trans=1, check_finite=False)
        res = float("nan"); Y["Z"] = None
    else:
        I = np.linalg.solve(Y["Z"], B)
        res = np.linalg.norm(Y["Z"] @ I - B) / np.linalg.norm(B)
    kn = quad_points(Y["mesh"], far_order)
    J, xyz, w = current_point(Y, I, kn)
    Ft, Fp = far_field(J, xyz, w, kq["rh"], kq["thh"], kq["phh"])
    # optical theorem (e^{-iwt}): sigma_ext = (4 pi/kappa) Im[e . F(forward)], forward direction = -r_i
    out = dict()
    opt = np.zeros(2 * m)
    rall = np.concatenate([rhi, rhi * MIRROR]); eall = np.concatenate([ehi, ehi * MIRROR])
    for i in range(2 * m):
        rf = -rall[i]
        ph = np.exp(-1j * KAPPA * (xyz @ rf))
        N = np.einsum("p,px->x", ph * w, J[:, :, i])
        Ff = (1j * KAPPA * ETA / (4 * np.pi)) * (N - rf * (rf @ N))
        s_last = (4 * np.pi / KAPPA) * np.imag(eall[i] @ Ff)
        s_sac = np.sum(kq["w"] * (np.abs(Ft[:, i]) ** 2 + np.abs(Fp[:, i]) ** 2))
        opt[i] = s_last / s_sac
    # rwg3d.py convention: conjugate
    Ft = Ft.conj(); Fp = Fp.conj()
    F1t, F1p = Ft[:, :m], Fp[:, :m]
    Fmt, Fmp = Ft[:, m:], Fp[:, m:]
    Pt, Pp = mirror_even(0.5 * (F1t + Fmt), 0.5 * (F1p + Fmp), kq)
    wq = kq["w"][:, None]
    nF = np.sqrt(np.sum(wq * (np.abs(F1t) ** 2 + np.abs(F1p) ** 2), 0))
    tau = np.sqrt(np.sum(wq * (np.abs(F1t - Pt) ** 2 + np.abs(F1p - Pp) ** 2), 0)) / nF
    log("NG solution: %d excitation (+mirror), residual %.1e, optical theorem max dev %.1e, elapsed %.1f s" % (m, res, np.abs(opt - 1).max(), time.time() - t0))
    return dict(Ft=F1t, Fp=F1p, Ft_mirror=Fmt, Fp_mirror=Fmp, tau=tau, normF=nF, optical=opt, residual=float(res), I=I, field=float(w.sum()))


def backscatter(Y, rhi, ehi, I_col, far_order=6):
    """Backscattering amplitude e . F(r = r_i) (rwg3d.py convention)."""
    kn = quad_points(Y["mesh"], far_order)
    J, xyz, w = current_point(Y, I_col.reshape(-1, 1), kn)
    ph = np.exp(-1j * KAPPA * (xyz @ rhi))
    N = np.einsum("p,px->x", ph * w, J[:, :, 0])
    Ff = (1j * KAPPA * ETA / (4 * np.pi)) * (N - rhi * (rhi @ N))
    return np.conj(ehi @ Ff)
