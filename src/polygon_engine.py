# -*- coding: utf-8 -*-
"""polygon_engine.py — the 3-D RWG engine of this package (src/rwg3d.py, src/experiment_3d.py; src/law_3d.py) applied to a polygonal structure.
The engine was NOT rewritten: Z, S, CM, the mode-free floor, the P^{ABA} error and the law (SA-T) are computed with the functions of the 3-D engine.  This file only adds:
  - set-up of A / nested B on an arbitrary triangle mesh (counterparts of the steps in experiment_3d.build_A / build_B),
  - the edge functional on the band (band counterpart of experiment_3d.edge_functional; same summation rule),
  - the law for port (delta-gap) excitation (channel 1; only the n = 1, 3 terms),
  - the weights of the tip model (as in the tip study of the 3-D package; on the flap interval [y_a, y_b]).
Time e^{jwt}; lambda = 1, k = 2 pi, eta = 1.
"""
import os, sys, tempfile, time, json
import numpy as np
import scipy.linalg as sla

THIS = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(THIS, "..", "data"))      # the published json data
CACHE_DIR = os.environ.get("POLYGON_CACHE", os.path.join(tempfile.gettempdir(), "polygon_cache"))   # cache of the plate integrals
os.makedirs(CACHE_DIR, exist_ok=True)
os.environ.setdefault("CM3D_CACHE", os.path.join(CACHE_DIR, "cm3d"))
sys.path.insert(0, THIS)
import rwg3d as rw, experiment_3d as ex3d, theory_3d as th3d, sa_third_term_3d as sa3t      # noqa: E402
import law_3d as law3d                                                      # noqa: E402
import polygon_geometry as geo                                                      # noqa: E402

K0 = rw.K0
OUT = os.path.join(THIS, "..", "results", "polygon")         # outputs of the polygon drivers
os.makedirs(OUT, exist_ok=True)
NPROC = int(os.environ.get("POLYGON_NPROC", "10"))
MIRROR = np.array([1.0, 1.0, -1.0])
EXCITATIONS_NAME = [u[0] for u in ex3d.EXCITATIONS]
# ports (in the edge frame; one RWG edge, length 0.03 lambda).  Pa: segment parallel to the edge (current normal to the edge), Pb: segment normal to the edge (current parallel to the edge), Pc: far from the edge
# (centre, direction); the centre is multiplied by the scale of the structure, the length 0.03 lambda is fixed
PORT_DEFN = {"Pa": ((0.25, 0.294), (0.0, 1.0)), "Pb": ((0.25, 0.60), (1.0, 0.0)), "Pc": ((-0.72, -0.30), (0.0, 1.0))}
PORT_LENGTH = 0.03


def ports(scale=1.0):
    o = {}
    for name, (c, d) in PORT_DEFN.items():
        c = scale * np.array(c); d = np.array(d)
        o[name] = (tuple(c - 0.5 * PORT_LENGTH * d), tuple(c + 0.5 * PORT_LENGTH * d))
    return o


def sphere_sec(rmax):
    r = rmax
    L = K0 * r + 1.8 * 5.3 * (K0 * r) ** (1 / 3)
    nth = int(2 * np.ceil((L + 4) / 2))
    return rw.sphere(nth, 2 * nth)


def _finish(mesh, Kd, kq):
    Zp = rw.Z_build(mesh, Kd)
    S = rw.S_matrix(mesh, kq)
    Z, R, X = ex3d.Z_correct(Zp, S)
    return dict(mesh=mesh, Kd=Kd, Z=Z, Zp=Zp, R=R, X=X, S=S, kq=kq,
                dReZ=float(np.linalg.norm(Zp.real - R) / np.linalg.norm(R)), asym=float(np.linalg.norm(Zp - Zp.T) / np.linalg.norm(Zp)))


def build(V, T, kq, cache=None, log=print, lbl=""):
    """Independent structure (all K arrays are filled)."""
    t0 = time.time()
    mesh = rw.Mesh(V, T)
    nt = len(mesh.T)
    Kd = rw.Kstore(nt)
    name = os.path.join(CACHE_DIR, cache + ".npz") if cache else None
    loaded = False
    if name and os.path.exists(name):
        z = np.load(name)
        if z["K0"].shape[0] == nt and np.array_equal(z["T"], mesh.T) and np.allclose(z["V"], mesh.V, atol=1e-13):
            Kd.K0, Kd.K1, Kd.K3 = z["K0"], z["K1"], z["K3"]; loaded = True
        else:
            log("   (cache mismatch, recomputed: %s)" % name)
    if not loaded:
        Kd.fill(mesh, np.arange(nt), np.arange(nt), nproc=NPROC)
        if name:
            np.savez(name, K0=Kd.K0, K1=Kd.K1, K3=Kd.K3, T=mesh.T, V=mesh.V)
    Y = _finish(mesh, Kd, kq)
    Y["elapsed_s"] = time.time() - t0
    log("%s: triangle %d, RWG %d, sphere %dx%d, dReZ %.1e, asymmetry %.1e, elapsed %.1f s" % (lbl or "structure", nt, mesh.N, kq["nth"], kq["nph"], Y["dReZ"], Y["asym"], Y["elapsed_s"]))
    return Y


def build_inner_ice(A, V2, T2, log=print, lbl="B", keep_K=False):
    """B = A + new triangles (triangles and RWGs of A first; same steps as experiment_3d.build_B)."""
    t0 = time.time()
    nt0 = len(A["mesh"].T)
    assert np.array_equal(np.asarray(T2)[:nt0], A["mesh"].T)
    mesh = rw.Mesh(V2, T2, n_first=nt0)
    nt = len(mesh.T)
    assert mesh.n_inner == A["mesh"].N and np.array_equal(mesh.tri_pm[:mesh.n_inner], A["mesh"].tri_pm)
    Kd = rw.Kstore(nt)
    Kd.K0[:nt0, :nt0] = A["Kd"].K0; Kd.K1[:nt0, :nt0] = A["Kd"].K1; Kd.K3[:nt0, :nt0] = A["Kd"].K3
    wing = np.arange(nt0, nt); allc = np.arange(nt)
    k0, k1, k2, k3 = rw.K_block_par(mesh, wing, allc, nproc=NPROC)
    ix = np.ix_(wing, allc)
    Kd.K0[ix] = k0; Kd.K1[ix] = k1; Kd.K3[ix] = k3
    Kd.symmetry_writeout(wing, np.arange(nt0), k0[:, :nt0], k1[:, :nt0], k2[:, :nt0], k3[:, :nt0])
    Y = _finish(mesh, Kd, A["kq"])
    nA = A["mesh"].N
    Y.update(nA=nA, nt0=nt0, dZAA=float(np.linalg.norm(Y["Zp"][:nA, :nA] - A["Zp"]) / np.linalg.norm(A["Zp"])), elapsed_s=time.time() - t0)
    if not keep_K:
        Y["Kd"] = None
    log("%s: triangle %d (+%d), RWG %d (A: %d), dReZ %.1e, dZAA %.1e, elapsed %.1f s" % (lbl, nt, nt - nt0, mesh.N, nA, Y["dReZ"], Y["dZAA"], Y["elapsed_s"]))
    return Y


def build_A(frm, level, local=None, kq=None, log=print, lbl=None, cache=True, **kw):
    prt = ports(frm.scale)
    m = geo.mesh_A(frm, level, local=local, ports=tuple(prt.values()), **kw)
    kq = kq or sphere_sec(np.linalg.norm(frm.A, axis=1).max() + 0.2)
    name = "KA_k%d_s%g_d%d%s" % (frm.edge, frm.scale, level, "" if local is None else "_y%g_%g" % local)
    A = build(m["V"], m["T"], kq, cache=name if cache else None, log=log, lbl=lbl or ("A d%d" % level))
    A.update(xn=m["xn"], yn=m["yn"], n_band=m["n_band"], level=level, frm=frm, h_e=m["h_e"], D=m["D"])
    # port RWGs
    kv = np.sort(A["mesh"].edge_v, 1)
    A["port"] = {}
    for (name_p, _), (i, j) in zip(prt.items(), m["port_node"]):
        n = np.flatnonzero((kv[:, 0] == min(i, j)) & (kv[:, 1] == max(i, j)))
        assert len(n) == 1, "port edge is not an RWG edge"
        A["port"][name_p] = int(n[0])
    return A


def V_port(Y, A):
    """Delta-gap excitation vectors (N, n_port): V_n = l_n (1 V)."""
    V = np.zeros((Y["mesh"].N, len(A["port"])))
    for c, (name, n) in enumerate(A["port"].items()):
        V[n, c] = Y["mesh"].extn[n]
    return V


def flapped(A, Delta, gamma=np.pi / 2, local_j=None, n_uniform=None, log=print, lbl=None):
    """B = A + flap (on the full edge or between yn[j0..j1])."""
    sn = geo.flap_node(Delta, A["level"], n_uniform)
    j0, j1 = local_j if local_j is not None else (0, len(A["yn"]) - 1)
    V2, T2 = geo.flap_add(A["mesh"].V, A["mesh"].T, A["xn"], A["yn"], sn, gamma, j0, j1)
    B = build_inner_ice(A, V2, T2, log=log, lbl=lbl or ("B D=%g g=%.0f" % (Delta, np.rad2deg(gamma))))
    B.update(sn=sn, Delta=Delta, gamma=gamma, j0=j0, j1=j1)
    return B


# ----------------------------------------------------------------------------- error measures
def floor_plane(B, kq, rhi, ehi):
    return ex3d.modefree_floor(B, kq, rhi, ehi)


def floor_port(B, A, lu=None, rhi=None, ehi=None):
    """Port-fed radiation: F = S Z^{-1} V_port;  floor = ||Pi_- F|| / ||F|| (channel 1);  Y_in = V^T Z^{-1} V.
    If rhi, ehi are given, RECEIVING mode: short-circuit current of the port under a plane wave I_sc = v^T Z^{-1} V_wave and its mirror-odd incidence share."""
    Vp = V_port(B, A)
    I = sla.lu_solve(lu, Vp.astype(complex)) if lu is not None else np.linalg.solve(B["Z"], Vp.astype(complex))
    F = B["S"] @ I
    Fc = rw.mirror_even(F, B["kq"])
    nF = np.linalg.norm(F, axis=0)
    Y = np.einsum("nc,nc->c", Vp, I)
    out = dict(tau=np.linalg.norm(F - Fc, axis=0) / nF, normF=nF, F=F, I=I, Yin=Y, e=F - Fc, G_error=1 - np.linalg.norm(Fc, axis=0) ** 2 / nF ** 2)
    if rhi is not None:
        V1 = rw.V_plane(B["mesh"], rhi, ehi); V2 = rw.V_plane(B["mesh"], rhi * MIRROR, ehi * MIRROR)
        i1 = V1.T @ I; i2 = V2.T @ I                                        # (m_dalga, n_port): I_sc(alpha), I_sc(M alpha)
        out["Isc"] = i1; out["receive_odd_over_total"] = np.abs(0.5 * (i1 - i2)) / np.abs(i1)
    return out


# ----------------------------------------------------------------------------- law (SA-T): band functional
def edge_functional_band(A, m_list):
    """Band counterpart of experiment_3d.edge_functional: row j, area integral of J_y up to the depth d_m from the edge / (h_y 2 sqrt d_m), and the same for the charge."""
    mesh, xn, yn = A["mesh"], A["xn"], A["yn"]
    nx, ny = len(xn) - 1, len(yn) - 1
    nb = A["n_band"]
    assert nb == 2 * nx * ny
    hy = np.diff(yn); yc = 0.5 * (yn[1:] + yn[:-1])
    N = mesh.N
    d = np.cumsum(np.diff(xn)[::-1])
    tri = np.arange(len(mesh.T))
    cell = tri // 2; ci = cell // ny; cj = cell % ny
    inband = tri < nb
    LJm = np.zeros((len(m_list), ny, N)); LQm = np.zeros((len(m_list), ny, N))
    for s in range(2):
        Tn = mesh.tri_pm[:, s]
        cJ = -mesh.pref[:, s] * mesh.area[Tn] * mesh.pc[:, s, 1]
        cQ = -mesh.sign[s] * mesh.extn
        for im, m in enumerate(m_list):
            ok = inband[Tn] & (ci[Tn] >= nx - m)
            n_idx = np.flatnonzero(ok)
            np.add.at(LJm[im], (cj[Tn[n_idx]], n_idx), cJ[n_idx])
            np.add.at(LQm[im], (cj[Tn[n_idx]], n_idx), cQ[n_idx])
    dm = np.array([d[m - 1] for m in m_list])
    sc = 1.0 / (2 * np.sqrt(dm))
    return dict(dm=dm, LJm=LJm * sc[:, None, None] / hy[None, :, None], LQm=LQm * sc[:, None, None] / hy[None, :, None], yc=yc, hy=hy)


def window_m(A, win=(0.02, 0.135)):
    dd = np.cumsum(np.diff(A["xn"])[::-1])
    return tuple(int(m) for m in range(1, len(dd) + 1) if win[0] <= dd[m - 1] <= win[1]), dd


def functional_q_band(A, m_list=None, deg=2, win=(0.02, 0.135)):
    """Band counterpart of sa_third_term_3d.functional_q.  Default: the rule of the manuscript (fixed window 0.02..0.135 lambda, second degree)."""
    if m_list is None:
        m_list, _ = window_m(A, win)
    raw = edge_functional_band(A, m_list)
    dm = raw["dm"]
    W = np.linalg.pinv(np.stack([dm ** q for q in range(deg + 1)], 1))
    return (np.einsum("m,mjn->jn", W[0], raw["LJm"]), np.einsum("m,mjn->jn", W[0], raw["LQm"]),
            np.einsum("m,mjn->jn", W[1], raw["LJm"]), np.einsum("m,mjn->jn", W[1], raw["LQm"]), raw["yc"], raw["hy"])


def weight_model(yc, y_a, y_b, Delta, tab, a):
    """Tip model of the manuscript (as in the tip study of the 3-D package): w = P(d/Delta) [1 - a (2 Delta/ell)^{3/2}], d = distance to the nearest flap tip."""
    ell = y_b - y_a
    inner = (yc > y_a) & (yc < y_b)
    d = np.maximum(np.minimum(yc - y_a, y_b - yc), 1e-9) / Delta
    P = np.interp(np.log(d), np.log(tab[0]), tab[1], left=tab[1][0], right=1.0)
    return np.where(inner, P * (1 - a * (2 * Delta / ell) ** 1.5), 0.0)


def weight_plain(yc, hy, y_a, y_b):
    return np.clip((np.minimum(yc + hy / 2, y_b) - np.maximum(yc - hy / 2, y_a)) / hy, 0.0, 1.0)


_MODEL = None


def three_model():
    global _MODEL
    if _MODEL is None:
        _MODEL = json.load(open(os.path.join(DATA, "studies", "results", "g3_model.json")))
    return _MODEL


def law_plane(A, luA, fnl, Delta, p, rhi, ehi, ext, weight=None, **kw):
    """Manuscript Eq. (tauT): tau^2 = (||f1||^2 + ||f2||^2) / ||f_B||^2;  ||f_B||^2 = ||f_A'||^2 + 2 Re<f_A, f2> + ||f2||^2 + ||f1||^2.
    ext = ||f_A'||^2 / ||f_A||^2 (extended flat structure; separate computation).  weight = (wJ, wQ): partial flap / tip model."""
    LJ1, LQ1, LJ3, LQ3, yc, hy = fnl
    mask = None
    if weight is not None:
        wJ, wQ = weight
        fnl = (LJ1 * wJ[:, None], LQ1 * wQ[:, None], LJ3 * wJ[:, None], LQ3 * wQ[:, None], yc, hy); mask = (wJ, wQ)
    r = law3d.sa_T(A, Delta, p, rhi, ehi, fnl, luA, mask=mask, **kw)
    nB = r["nA"] * ext + r["crossed"] + r["n2"] + r["n1"]
    return dict(tau=np.sqrt((r["n1"] + r["n2"]) / nB), n1=r["n1"], n2=r["n2"], nA=r["nA"], nB=nB, crossed=r["crossed"], F1=r["F1"], F2=r["F2"],
                k1=np.sqrt(r["n1"] / nB), k2=np.sqrt(r["n2"] / nB))


def law_port(A, luA, fnl, Delta, p, ext_port, weight=None, cut=3, correct=True, rhi=None, ehi=None):
    """Channel 1 of the port-fed radiation: f1 = equivalent line sources of the flap (only n = 1, 3: the feed field has no mirror-odd part).
    tau_port = ||f1|| / sqrt(||f_A'||^2 + ||f1||^2).
    If rhi, ehi are given, also the prediction in RECEIVING mode (reciprocity): for a plane wave (r_i, e), the odd-incidence share of the
    short-circuit current of the port / total = |e . f1(r_i)| / |e . (F_A + f1)(r_i)|   (the port counterpart of channel 2)."""
    LJ1, LQ1, LJ3, LQ3, yc, hy = fnl
    if weight is not None:
        wJ, wQ = weight
        LJ1, LQ1, LJ3, LQ3 = LJ1 * wJ[:, None], LQ1 * wQ[:, None], LJ3 * wJ[:, None], LQ3 * wQ[:, None]
    kq, S = A["kq"], A["S"]; a = A["xn"][-1]
    c = {1: 2 * np.pi * th3d.Qp(p) * Delta ** 1.5, 3: sa3t.m3p(p) * Delta ** 2.5}
    Vp = V_port(A, A)
    IA = sla.lu_solve(luA, Vp.astype(complex)); FA = S @ IA
    kay = {1: (c[1] * (LJ1 @ IA), c[1] * (LQ1 @ IA)), 3: (c[3] * (LJ3 @ IA), c[3] * (LQ3 @ IA))}

    def f1_cartesian(rh):
        eTM, eTE, s = law3d.pole(rh)
        epst = K0 * Delta * s
        F1c = 0.0
        for n in (1, 3):
            Fn = th3d.line_far(rh, a, yc, hy, kay[n][0].T, kay[n][1].T)
            for pol, ev in (("TM", eTM), ("TE", eTE)):
                r = law3d.rho_table(p, epst, pol, cut, True, True)[:, n - 1] if correct else np.ones(len(s))
                F1c = F1c + (r[:, None] * np.einsum("mxa,mx->ma", Fn, ev))[:, None, :] * ev[:, :, None]
        return F1c

    F1 = ex3d.pile(f1_cartesian(kq["rh"]), kq)
    n1 = np.linalg.norm(F1, axis=0) ** 2; nA = np.linalg.norm(FA, axis=0) ** 2
    nB = nA * ext_port + n1
    out = dict(tau=np.sqrt(n1 / nB), n1=n1, nA=nA, nB=nB, F1=F1, FA=FA)
    if rhi is not None:
        f1i = np.einsum("mxc,mx->mc", f1_cartesian(rhi), ehi)                 # (m_dalga, n_port)
        FAi = np.einsum("mxc,mx->mc", rw.far_field(A["mesh"], IA, rhi), ehi)
        out["receive_odd_over_total"] = np.abs(f1i) / np.abs(FAi + f1i)
    return out


def extension_ratio(A, extn, rhi, ehi, local_j=None, log=lambda *a: None):
    """ext = ||F_A'||^2 / ||F_A||^2;  A' = A + an IN-PLANE strip of width extn along the flap edge (same mesh level).  Plane waves and ports."""
    sn = np.linspace(0.0, extn, 5)
    j0, j1 = local_j if local_j is not None else (0, len(A["yn"]) - 1)
    V2, T2 = geo.flap_add(A["mesh"].V, A["mesh"].T, A["xn"], A["yn"], sn, 0.0, j0, j1)
    Ap = build_inner_ice(A, V2, T2, log=log, lbl="A'")
    o = []
    for Y in (A, Ap):
        V = np.concatenate([rw.V_plane(Y["mesh"], rhi, ehi), V_port(Y, A)], 1)
        o.append(np.linalg.norm(Y["S"] @ np.linalg.solve(Y["Z"], V), axis=0) ** 2)
    m = len(rhi)
    r = o[1] / o[0]
    return r[:m], r[m:]


def cm_A(A, rhi, ehi, threshold=1e-4):
    """Characteristic modes of A and N_a (smallest N for which the truncation error of A itself is <= the threshold; six plane waves), N_b = 2 N_a."""
    cm = ex3d.cm_compute(A["Z"], A["S"])
    n = len(cm["lam"])
    VA = rw.V_plane(A["mesh"], rhi, ehi)
    FA = A["S"] @ sla.lu_solve(cm["lu"], VA)
    aA = cm["Icm"].T @ VA
    epsA = np.array([np.linalg.norm(cm["Gc"][:, :N] @ (cm["t"][:N, None] * aA[:N]) - FA, axis=0) / np.linalg.norm(FA, axis=0) for N in range(1, n + 1)])
    ok = epsA.max(1) <= threshold
    Na = int(np.argmax(ok)) + 1 if ok.any() else -1
    cm.update(N_max=n, N_a=Na, N_b=min(2 * Na, n) if Na > 0 else n, epsA=epsA)
    return cm


def eps_port(cm, F):
    """Projection error of the port-fed pattern onto the first N mode patterns of A: ||F - G_N G_N^H F|| / ||F||."""
    G = cm["Gc"]
    c = G.conj().T @ F
    nF2 = np.linalg.norm(F, axis=0) ** 2
    res = nF2[None, :] - np.cumsum(np.abs(c) ** 2, axis=0)
    return np.sqrt(np.maximum(res, 0.0) / nF2[None, :])


def jsave(name, d):
    json.dump(d, open(os.path.join(OUT, name), "w"), indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else float(o))
