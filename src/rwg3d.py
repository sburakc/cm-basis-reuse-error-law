# -*- coding: utf-8 -*-
"""rwg3d.py — 3-D PEC, RWG, EFIE Galerkin engine (numpy).  Time e^{jwt}; lambda = 1, k = 2 pi, eta = 1.

  Z_mn = jk eta  iint [ f_m . f_n - (1/k^2) div f_m div f_n ] G dS dS',   G = e^{-jkR}/(4 pi R)
  V_m  = int f_m . E_inc dS,   Z I = V,   E_inc = e exp(+jk r_i . r)  (r_i = direction the wave COMES FROM)
  Far field: E = F e^{-jkr}/r,  F = -(jk eta/4 pi) [N - r(r.N)],  N = sum_n I_n int f_n e^{jk r.r'} dS'
  S (2M x N): rows (direction q, polarization theta/phi), S = (k sqrt(eta)/4 pi) sqrt(w_q) e_p . N_n(r_q);  R = Re Z = S^H S.

Triangle-pair integrals (5 complex numbers for each ordered pair; c = centroid):
  K0 = iint G,  K1 = iint (r' - c') G,  K2 = iint (r - c) G  [K2(T,T') = K1(T',T)],  K3 = iint (r - c).(r' - c') G
Singular / near pairs: same triangle, shared edge, shared vertex -> Sauter-Schwab (Duffy-type) transformation;
non-touching near pairs -> high-order tensor Gauss; far pairs -> 7 points x 7 points.
"""
import numpy as np

K0 = 2 * np.pi
ETA = 1.0


# ----------------------------------------------------------------------------- quadrature rules
def gl01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w


def tri7():
    a1, b1, w1 = 0.0597158717897698, 0.4701420641051151, 0.1323941527885062
    a2, b2, w2 = 0.7974269853530873, 0.1012865073234563, 0.1259391805448271
    L = np.array([[1 / 3, 1 / 3, 1 / 3], [a1, b1, b1], [b1, a1, b1], [b1, b1, a1], [a2, b2, b2], [b2, a2, b2], [b2, b2, a2]])
    w = np.array([0.225, w1, w1, w1, w2, w2, w2])
    return L, w


def tri_tensor(n):
    """Collapsed (Duffy) tensor Gauss rule; barycentric (q,3), weights sum to 1."""
    u, wu = gl01(n)
    U, V = np.meshgrid(u, u, indexing="ij")
    W = np.outer(wu, wu) * U * 2.0
    x1 = U.ravel(); x2 = (U * V).ravel()
    return np.stack([1 - x1, x1 - x2, x2], 1), W.ravel()


_SS_CACHE = {}


def ss_rule(kind, n):
    """Sauter-Schwab rules. Reference triangle {0 <= x2 <= x1 <= 1}; r = P0 + x1 (P1-P0) + x2 (P2-P1).
    Returns: list of regions [(Lx (Q,3), Ly (Q,3), w (Q,))]; weights on T^ x T^ (measure 1/4)."""
    key = (kind, n)
    if key in _SS_CACHE:
        return _SS_CACHE[key]
    x, w = gl01(n)
    XI, E1, E2, E3 = np.meshgrid(x, x, x, x, indexing="ij")
    W = np.einsum("i,j,k,l->ijkl", w, w, w, w).ravel()
    xi, e1, e2, e3 = XI.ravel(), E1.ravel(), E2.ravel(), E3.ravel()
    one = np.ones_like(xi)

    def bary(a):
        return np.stack([1 - a[0], a[0] - a[1], a[1]], 1)

    regs = []
    if kind == "same":
        jac = xi ** 3 * e1 ** 2 * e2
        pairs = [
            ((xi, xi * (1 - e1 + e1 * e2)), (xi * (1 - e1 * e2 * e3), xi * (1 - e1))),
            ((xi * (1 - e1 * e2 * e3), xi * (1 - e1)), (xi, xi * (1 - e1 + e1 * e2))),
            ((xi, xi * e1 * (1 - e2 + e2 * e3)), (xi * (1 - e1 * e2), xi * e1 * (1 - e2))),
            ((xi * (1 - e1 * e2), xi * e1 * (1 - e2)), (xi, xi * e1 * (1 - e2 + e2 * e3))),
            ((xi * (1 - e1 * e2 * e3), xi * e1 * (1 - e2 * e3)), (xi, xi * e1 * (1 - e2))),
            ((xi, xi * e1 * (1 - e2)), (xi * (1 - e1 * e2 * e3), xi * e1 * (1 - e2 * e3))),
        ]
        for x_a, y_a in pairs:
            regs.append((bary(x_a), bary(y_a), W * jac))
    elif kind == "edge":
        j1 = xi ** 3 * e1 ** 2
        j2 = j1 * e2
        pairs = [
            ((xi, xi * e1 * e3), (xi * (1 - e1 * e2), xi * e1 * (1 - e2)), j1),
            ((xi, xi * e1), (xi * (1 - e1 * e2 * e3), xi * e1 * e2 * (1 - e3)), j2),
            ((xi * (1 - e1 * e2), xi * e1 * (1 - e2)), (xi, xi * e1 * e2 * e3), j2),
            ((xi * (1 - e1 * e2 * e3), xi * e1 * e2 * (1 - e3)), (xi, xi * e1), j2),
            ((xi * (1 - e1 * e2 * e3), xi * e1 * (1 - e2 * e3)), (xi, xi * e1 * e2), j2),
        ]
        for x_a, y_a, jac in pairs:
            regs.append((bary(x_a), bary(y_a), W * jac))
    elif kind == "vertex":
        jac = xi ** 3 * e2
        pairs = [
            ((xi, xi * e1), (xi * e2, xi * e2 * e3)),
            ((xi * e2, xi * e2 * e3), (xi, xi * e1)),
        ]
        for x_a, y_a in pairs:
            regs.append((bary(x_a), bary(y_a), W * jac))
    else:
        raise ValueError(kind)
    _SS_CACHE[key] = regs
    return regs


# ----------------------------------------------------------------------------- mesh
class Mesh:
    """Triangle mesh + RWG.  V (Nv,3), T (Nt,3).  RWG: interior edges (exactly two triangles)."""

    def __init__(self, V, T, n_first=None):
        self.V = np.asarray(V, float)
        self.T = np.asarray(T, int)
        P = self.V[self.T]                                   # (Nt,3,3)
        self.P = P
        self.cen = P.mean(1)
        cr = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
        self.field = 0.5 * np.linalg.norm(cr, axis=1)
        e = np.stack([P[:, 1] - P[:, 2], P[:, 2] - P[:, 0], P[:, 0] - P[:, 1]], 1)
        self.cap = np.linalg.norm(e, axis=2).max(1)
        self._rwg(n_first)

    def _rwg(self, n_first):
        T = self.T; Nt = len(T)
        ed = np.concatenate([T[:, [1, 2]], T[:, [2, 0]], T[:, [0, 1]]], 0)      # edge i: opposite vertex i
        tri = np.tile(np.arange(Nt), 3)
        loc = np.repeat(np.arange(3), Nt)
        eds = np.sort(ed, 1)
        key = eds[:, 0].astype(np.int64) * (len(self.V) + 1) + eds[:, 1]
        order = np.argsort(key, kind="stable")
        ks = key[order]
        same = ks[1:] == ks[:-1]
        # interior edge: key that occurs exactly twice
        cnt_start = np.flatnonzero(np.r_[True, ~same])
        cnt = np.diff(np.r_[cnt_start, len(ks)])
        if np.any(cnt > 2):
            raise ValueError("an edge is shared by more than two triangles")
        i2 = cnt_start[cnt == 2]
        a = order[i2]; b = order[i2 + 1]
        tp, tm = tri[a], tri[b]
        lp, lm = loc[a], loc[b]
        # nested ordering: first those with both triangles < n_first (inside the plate), in the same relative order
        if n_first is not None:
            first = (tp < n_first) & (tm < n_first)
            idx = np.r_[np.flatnonzero(first), np.flatnonzero(~first)]
            tp, tm, lp, lm = tp[idx], tm[idx], lp[idx], lm[idx]
            self.n_inner = int(first.sum())
        else:
            self.n_inner = len(tp)
        self.tri_pm = np.stack([tp, tm], 1)                   # (N,2)
        self.loc_pm = np.stack([lp, lm], 1)
        ev = T[tp][np.arange(len(tp))[:, None], np.stack([(lp + 1) % 3, (lp + 2) % 3], 1)]
        self.edge_v = ev
        self.extn = np.linalg.norm(self.V[ev[:, 0]] - self.V[ev[:, 1]], axis=1)
        self.N = len(tp)
        self.serb = np.stack([self.V[T[tp, lp]], self.V[T[tm, lm]]], 1)          # free vertices (N,2,3)
        self.sign = np.array([1.0, -1.0])
        # pref[n,s] = s l/(2A),  pc[n,s] = p - c
        self.pref = self.sign[None, :] * self.extn[:, None] / (2 * self.field[self.tri_pm])
        self.pc = self.serb - self.cen[self.tri_pm]


def graded(L, h_start, h_last, h_max, g=1.5, n_min=4):
    """Nodes on [0, L]: cells start at h_start from the beginning and at h_last from the end and grow by the ratio g up to h_max."""
    if L / max(h_start, h_last) <= n_min + 0.5:
        n = max(n_min, int(round(L / max(h_start, h_last))))
        return np.linspace(0, L, n + 1)
    a = []; b = []; ha, hb = h_start, h_last
    while True:
        if sum(a) <= sum(b):
            h = min(ha, h_max)
            if sum(a) + sum(b) + h > L + 1e-12:
                break
            a.append(h); ha *= g
        else:
            h = min(hb, h_max)
            if sum(a) + sum(b) + h > L + 1e-12:
                break
            b.append(h); hb *= g
    cells = np.array(a + b[::-1])
    r = L - cells.sum()
    if r > 1e-14:
        big = cells >= 0.7 * cells.max()
        cells[big] += r / big.sum()
    return np.r_[0, np.cumsum(cells)]


def plate_mesh(xn, yn):
    """Structured triangle mesh in the plane z = 0; node (i,j) -> i*(ny+1)+j."""
    nx, ny = len(xn) - 1, len(yn) - 1
    X, Y = np.meshgrid(xn, yn, indexing="ij")
    V = np.stack([X.ravel(), Y.ravel(), np.zeros(X.size)], 1)
    I, J = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    n00 = (I * (ny + 1) + J).ravel(); n10 = n00 + (ny + 1); n01 = n00 + 1; n11 = n10 + 1
    T = np.concatenate([np.stack([n00, n10, n11], 1), np.stack([n00, n11, n01], 1)], 0)
    # the two triangles of a cell come one after the other
    T = T.reshape(2, -1, 3).transpose(1, 0, 2).reshape(-1, 3)
    return V, T


def flap_add(V, T, xn, yn, sn, gamma):
    """Flap on the edge x = xn[-1], making the angle gamma with +x (towards z > 0); sn: nodes along the flap (sn[0] = 0)."""
    nx, ny = len(xn) - 1, len(yn) - 1
    nw = len(sn) - 1
    edge = nx * (ny + 1) + np.arange(ny + 1)                 # nodes of the plate at x = a
    a = xn[-1]
    Vw = []
    for m in range(1, nw + 1):
        Vw.append(np.stack([a + sn[m] * np.cos(gamma) * np.ones(ny + 1), yn, sn[m] * np.sin(gamma) * np.ones(ny + 1)], 1))
    Vw = np.concatenate(Vw, 0)
    nv0 = len(V)

    def nid(m, j):
        return np.where(m == 0, edge[j], nv0 + (m - 1) * (ny + 1) + j)

    M, J = np.meshgrid(np.arange(nw), np.arange(ny), indexing="ij")
    M = M.ravel(); J = J.ravel()
    n00 = nid(M, J); n10 = nid(M + 1, J); n01 = nid(M, J + 1); n11 = nid(M + 1, J + 1)
    Tw = np.concatenate([np.stack([n00, n10, n11], 1), np.stack([n00, n11, n01], 1)], 0)
    Tw = Tw.reshape(2, -1, 3).transpose(1, 0, 2).reshape(-1, 3)
    return np.concatenate([V, Vw], 0), np.concatenate([T, Tw], 0)


def icosphere(nsub, a=1.0, field_equalize=True):
    """Sphere mesh by icosahedron subdivision; field_equalize: scale so that the mesh area is 4 pi a^2."""
    t = (1 + 5 ** 0.5) / 2
    V = np.array([[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t],
                  [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]], float)
    V /= np.linalg.norm(V[0])
    T = np.array([[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
                  [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]])
    for _ in range(nsub):
        cache = {}
        Vl = list(V)

        def mid(i, j):
            key = (min(i, j), max(i, j))
            if key not in cache:
                m = Vl[i] + Vl[j]
                Vl.append(m / np.linalg.norm(m)); cache[key] = len(Vl) - 1
            return cache[key]
        Tn = []
        for (i, j, k) in T:
            a_, b_, c_ = mid(i, j), mid(j, k), mid(k, i)
            Tn += [[i, a_, c_], [j, b_, a_], [k, c_, b_], [a_, b_, c_]]
        V = np.array(Vl); T = np.array(Tn)
    V = V * a
    if field_equalize:
        P = V[T]
        A = 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1).sum()
        V = V * np.sqrt(4 * np.pi * a * a / A)
    return V, T


# ----------------------------------------------------------------------------- pair integrals
def _green(R, k):
    return np.exp(-1j * k * R) / (4 * np.pi * R)


def _quad_block(Pt, ct, At, Ps, cs, As, Lt, wt, Ls, ws, k):
    """Product rule: Pt (p,3,3) test triangles, Ps (p,3,3) source triangles (matched pairs)."""
    rt = np.einsum("qa,pax->pqx", Lt, Pt)                    # (p,qt,3)
    rs = np.einsum("qa,pax->pqx", Ls, Ps)
    d = rt[:, :, None, :] - rs[:, None, :, :]
    R = np.sqrt(np.einsum("pabx,pabx->pab", d, d))
    GW = _green(R, k) * (wt[None, :, None] * ws[None, None, :]) * (At * As)[:, None, None]
    drt = rt - ct[:, None, :]; drs = rs - cs[:, None, :]
    sa = GW.sum(2); sb = GW.sum(1)
    k0 = sa.sum(1)
    k2 = np.einsum("pa,pax->px", sa, drt)
    k1 = np.einsum("pb,pbx->px", sb, drs)
    tmp = np.einsum("pab,pbx->pax", GW, drs)
    k3 = np.einsum("pax,pax->p", drt, tmp)
    return k0, k1, k2, k3


def _ss_block(Pt, ct, At, Ps, cs, As, kind, n, k):
    """Sauter-Schwab: vertex order of Pt, Ps follows the rule (shared edge: P0-P1; shared vertex: P0)."""
    p = len(Pt)
    k0 = np.zeros(p, complex); k1 = np.zeros((p, 3), complex); k2 = np.zeros((p, 3), complex); k3 = np.zeros(p, complex)
    for Lx, Ly, w in ss_rule(kind, n):
        rt = np.einsum("qa,pax->pqx", Lx, Pt)
        rs = np.einsum("qa,pax->pqx", Ly, Ps)
        d = rt - rs
        R = np.sqrt(np.einsum("pqx,pqx->pq", d, d))
        GW = _green(R, k) * w[None, :] * (4 * At * As)[:, None]
        drt = rt - ct[:, None, :]; drs = rs - cs[:, None, :]
        k0 += GW.sum(1)
        k2 += np.einsum("pq,pqx->px", GW, drt)
        k1 += np.einsum("pq,pqx->px", GW, drs)
        k3 += np.einsum("pq,pq->p", GW, np.einsum("pqx,pqx->pq", drt, drs))
    return k0, k1, k2, k3


SETTING = dict(n_far=None, r_mid=4.0, n_mid=6, r_near=1.5, n_near=12, n_ss_same=14, n_ss_edge=14, n_ss_vertex=10,
            part=4.0e6)


def K_block(mesh, rows, cols, k=K0, setting=None, log=None):
    """Triangle-pair integrals, rows (test) x cols (source).  Returns: K0 (nr,nc), K1 (nr,nc,3), K2 (nr,nc,3), K3 (nr,nc)."""
    ay = dict(SETTING)
    if setting:
        ay.update(setting)
    rows = np.asarray(rows); cols = np.asarray(cols)
    nr, nc = len(rows), len(cols)
    P, cen, A, cap, T = mesh.P, mesh.cen, mesh.field, mesh.cap, mesh.T
    Kz = np.zeros((nr, nc), complex); K1 = np.zeros((nr, nc, 3), complex); K2 = np.zeros((nr, nc, 3), complex); K3 = np.zeros((nr, nc), complex)
    L7, w7 = tri7()
    # 1) all pairs: 7 x 7
    q = 49
    ch = max(1, int(ay["part"] // (nc * q)))
    for i0 in range(0, nr, ch):
        ri = rows[i0:i0 + ch]
        rt = np.einsum("qa,pax->pqx", L7, P[ri])            # (r,7,3)
        rs = np.einsum("qa,pax->pqx", L7, P[cols])          # (c,7,3)
        d = rt[:, None, :, None, :] - rs[None, :, None, :, :]
        R = np.sqrt(np.einsum("rcabx,rcabx->rcab", d, d))
        R[R == 0] = 1.0                                     # (same triangle only; overwritten below)
        GW = _green(R, k) * (w7[None, None, :, None] * w7[None, None, None, :]) * (A[ri][:, None, None, None] * A[cols][None, :, None, None])
        drt = rt - cen[ri][:, None, :]; drs = rs - cen[cols][:, None, :]
        sa = GW.sum(3); sb = GW.sum(2)
        Kz[i0:i0 + ch] = sa.sum(2)
        K2[i0:i0 + ch] = np.einsum("rca,rax->rcx", sa, drt)
        K1[i0:i0 + ch] = np.einsum("rcb,cbx->rcx", sb, drs)
        tmp = np.einsum("rcab,cbx->rcax", GW, drs)
        K3[i0:i0 + ch] = np.einsum("rax,rcax->rc", drt, tmp)
    # 2) classification
    cats = {"same": [], "edge": [], "vertex": [], "near": [], "mid": []}
    chc = max(1, int(4e6 // nc))
    for i0 in range(0, nr, chc):
        ri = rows[i0:i0 + chc]
        dc = np.linalg.norm(cen[ri][:, None, :] - cen[cols][None, :, :], axis=2)
        hm = np.maximum(cap[ri][:, None], cap[cols][None, :])
        rat = dc / hm
        cand = rat <= ay["r_mid"]
        ii, jj = np.nonzero(cand)
        if len(ii) == 0:
            continue
        tt = T[ri[ii]]; ts = T[cols[jj]]
        ns = (tt[:, :, None] == ts[:, None, :]).sum((1, 2))
        r_ = rat[ii, jj]
        gi = ii + i0
        cats["same"].append(np.stack([gi[ns == 3], jj[ns == 3]], 1))
        cats["edge"].append(np.stack([gi[ns == 2], jj[ns == 2]], 1))
        cats["vertex"].append(np.stack([gi[ns == 1], jj[ns == 1]], 1))
        m = (ns == 0) & (r_ <= ay["r_near"])
        cats["near"].append(np.stack([gi[m], jj[m]], 1))
        m = (ns == 0) & (r_ > ay["r_near"])
        cats["mid"].append(np.stack([gi[m], jj[m]], 1))
    for c in cats:
        cats[c] = np.concatenate(cats[c], 0) if cats[c] else np.zeros((0, 2), int)
    if log is not None:
        log({c: int(len(v)) for c, v in cats.items()})

    def writeout(pr, res):
        k0, k1, k2, k3 = res
        Kz[pr[:, 0], pr[:, 1]] = k0; K1[pr[:, 0], pr[:, 1]] = k1; K2[pr[:, 0], pr[:, 1]] = k2; K3[pr[:, 0], pr[:, 1]] = k3

    # 3) medium and near (non-touching): tensor Gauss
    for cname, n in (("mid", ay["n_mid"]), ("near", ay["n_near"])):
        pr = cats[cname]
        if len(pr) == 0:
            continue
        Lq, wq = tri_tensor(n)
        ch = max(1, int(ay["part"] // (len(wq) ** 2)))
        for i0 in range(0, len(pr), ch):
            pp = pr[i0:i0 + ch]
            ti = rows[pp[:, 0]]; si = cols[pp[:, 1]]
            writeout(pp, _quad_block(P[ti], cen[ti], A[ti], P[si], cen[si], A[si], Lq, wq, Lq, wq, k))
    # 4) touching pairs: Sauter-Schwab
    for cname, n in (("same", ay["n_ss_same"]), ("edge", ay["n_ss_edge"]), ("vertex", ay["n_ss_vertex"])):
        pr = cats[cname]
        if len(pr) == 0:
            continue
        nreg = {"same": 6, "edge": 5, "vertex": 2}[cname]
        ch = max(1, int(ay["part"] // (n ** 4)))
        for i0 in range(0, len(pr), ch):
            pp = pr[i0:i0 + ch]
            ti = rows[pp[:, 0]]; si = cols[pp[:, 1]]
            tt = T[ti]; ts = T[si]
            ar = np.arange(len(pp))
            if cname == "same":
                ot = np.tile(np.arange(3), (len(pp), 1)); os_ = ot
            else:
                eq = tt[:, :, None] == ts[:, None, :]
                mt = eq.any(2); ms = eq.any(1)
                if cname == "vertex":
                    it = mt.argmax(1); is_ = ms.argmax(1)
                    ot = np.stack([it, (it + 1) % 3, (it + 2) % 3], 1)
                    os_ = np.stack([is_, (is_ + 1) % 3, (is_ + 2) % 3], 1)
                else:
                    ft = (~mt).argmax(1); fs = (~ms).argmax(1)
                    at = (ft + 1) % 3; bt = (ft + 2) % 3
                    as_ = eq[ar, at].argmax(1); bs = eq[ar, bt].argmax(1)
                    ot = np.stack([at, bt, ft], 1); os_ = np.stack([as_, bs, fs], 1)
            Pt = P[ti][ar[:, None], ot]; Ps = P[si][ar[:, None], os_]
            writeout(pp, _ss_block(Pt, cen[ti], A[ti], Ps, cen[si], A[si], cname, n, k))
    return Kz, K1, K2, K3


_PAR = {}


def _K_worker(args):
    i, rows, cols, k, setting = args
    return i, K_block(_PAR["mesh"], rows, cols, k=k, setting=setting)


def K_block_par(mesh, rows, cols, k=K0, setting=None, nproc=6):
    """Process-pool version of K_block (the rows are split into nproc parts; fork)."""
    import multiprocessing as mp
    rows = np.asarray(rows); cols = np.asarray(cols)
    if nproc <= 1 or len(rows) * len(cols) < 20000:
        return K_block(mesh, rows, cols, k=k, setting=setting)
    _PAR["mesh"] = mesh
    npar = min(len(rows), nproc * 4)
    parts = np.array_split(np.arange(len(rows)), npar)
    ctx = mp.get_context("fork")
    nr, nc = len(rows), len(cols)
    Kz = np.zeros((nr, nc), complex); K1 = np.zeros((nr, nc, 3), complex); K2 = np.zeros((nr, nc, 3), complex); K3 = np.zeros((nr, nc), complex)
    with ctx.Pool(nproc) as pool:
        for i, res in pool.imap_unordered(_K_worker, [(i, rows[p], cols, k, setting) for i, p in enumerate(parts)]):
            p = parts[i]
            Kz[p] = res[0]; K1[p] = res[1]; K2[p] = res[2]; K3[p] = res[3]
    return Kz, K1, K2, K3


class Kstore:
    """K arrays for all triangle pairs (K2 is not stored: K2[T,T'] = K1[T',T])."""

    def __init__(self, nt):
        self.K0 = np.zeros((nt, nt), complex); self.K1 = np.zeros((nt, nt, 3), complex); self.K3 = np.zeros((nt, nt), complex)

    def fill(self, mesh, rows, cols, nproc=1, **kw):
        kw.pop("log", None) if nproc > 1 else None
        k0, k1, k2, k3 = K_block_par(mesh, rows, cols, nproc=nproc, **kw) if nproc > 1 else K_block(mesh, rows, cols, **kw)
        ix = np.ix_(rows, cols)
        self.K0[ix] = k0; self.K1[ix] = k1; self.K3[ix] = k3
        return k0, k1, k2, k3

    def symmetry_writeout(self, rows, cols, k0, k1, k2, k3):
        """Write the (cols x rows) block from the (rows x cols) block."""
        ix = np.ix_(cols, rows)
        self.K0[ix] = k0.T; self.K3[ix] = k3.T; self.K1[ix] = k2.transpose(1, 0, 2)


def Z_build(mesh, Kd, k=K0, line=400):
    """Z (N x N, complex symmetric) from the K arrays."""
    N = mesh.N
    Z = np.zeros((N, N), complex)
    for s in range(2):
        Tm = mesh.tri_pm[:, s]; pm = mesh.pc[:, s]; fm = mesh.pref[:, s]
        for s2 in range(2):
            Tn = mesh.tri_pm[:, s2]; pn = mesh.pc[:, s2]; fn = mesh.pref[:, s2]
            for i0 in range(0, N, line):
                sl = slice(i0, i0 + line)
                ix = np.ix_(Tm[sl], Tn)
                k0 = Kd.K0[ix]
                blk = Kd.K3[ix] - np.einsum("mx,mnx->mn", pm[sl], Kd.K1[ix])
                k2 = Kd.K1[np.ix_(Tn, Tm[sl])]              # (n,m,3) = K2[m,n]
                blk -= np.einsum("nx,nmx->mn", pn, k2)
                blk += (pm[sl] @ pn.T - 4.0 / k ** 2) * k0
                Z[sl] += (fm[sl][:, None] * fn[None, :]) * blk
    return 1j * k * ETA * Z


def N_matrix(mesh, rh, k=K0, n=5, part=3.0e7):
    """Radiation vector matrix: Nm (M,N,3) = int f_n e^{jk r.r'} dS'  (rh: (M,3))."""
    Lq, wq = tri_tensor(n)
    rq = np.einsum("qa,pax->pqx", Lq, mesh.P)                  # (Nt,q,3)
    dr = rq - mesh.cen[:, None, :]
    M = len(rh); Nt = len(mesh.T)
    m0 = np.zeros((M, Nt), complex); m1 = np.zeros((M, Nt, 3), complex)
    ch = max(1, int(part // (Nt * len(wq))))
    for i0 in range(0, M, ch):
        ph = np.exp(1j * k * np.einsum("mx,pqx->mpq", rh[i0:i0 + ch], rq)) * wq[None, None, :]
        m0[i0:i0 + ch] = ph.sum(2) * mesh.field[None, :]
        m1[i0:i0 + ch] = np.einsum("mpq,pqx->mpx", ph, dr) * mesh.field[None, :, None]
    Nm = np.zeros((M, mesh.N, 3), complex)
    for s in range(2):
        Tn = mesh.tri_pm[:, s]
        # f = pref (r - p) = pref [(r - c) - (p - c)]
        Nm += mesh.pref[None, :, s, None] * (m1[:, Tn, :] - m0[:, Tn, None] * mesh.pc[None, :, s, :])
    return Nm


def sphere(nth, nph):
    """Gauss-Legendre x uniform; mirror (z -> -z) with the paired node index."""
    u, wu = np.polynomial.legendre.leggauss(nth)
    th = np.arccos(u)
    ph = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    W = np.outer(wu, np.full(nph, 2 * np.pi / nph)).ravel()
    st, ct, sp, cp = np.sin(TH).ravel(), np.cos(TH).ravel(), np.sin(PH).ravel(), np.cos(PH).ravel()
    rh = np.stack([st * cp, st * sp, ct], 1)
    thh = np.stack([ct * cp, ct * sp, -st], 1)
    phh = np.stack([-sp, cp, 0 * sp], 1)
    idx = np.arange(nth * nph).reshape(nth, nph)
    mirror = idx[::-1, :].ravel()
    return dict(rh=rh, thh=thh, phh=phh, w=W, mirror=mirror, nth=nth, nph=nph)


def S_matrix(mesh, kq, k=K0, n=5):
    """S (2M x N): theta rows first, then phi rows.  R = S^H S;  F_sample = S I / (c sqrt w)."""
    Nm = N_matrix(mesh, kq["rh"], k, n)
    c = k * np.sqrt(ETA) / (4 * np.pi)
    sw = np.sqrt(kq["w"])[:, None]
    St = np.einsum("mnx,mx->mn", Nm, kq["thh"]) * sw * c
    Sp = np.einsum("mnx,mx->mn", Nm, kq["phh"]) * sw * c
    return np.concatenate([St, Sp], 0)


def V_plane(mesh, rhi, ehi, k=K0, n=5):
    """Plane-wave excitation vector (rhi (m,3) incidence directions, ehi (m,3) polarizations) -> (N,m)."""
    rhi = np.atleast_2d(rhi); ehi = np.atleast_2d(ehi)
    Nm = N_matrix(mesh, rhi, k, n)
    return np.einsum("mnx,mx->nm", Nm, ehi)


def far_field(mesh, I, rh, k=K0, n=5):
    """F (M,3[,m]): E_far = F e^{-jkr}/r."""
    Nm = N_matrix(mesh, rh, k, n)
    Nv = np.einsum("mnx,n...->mx...", Nm, I)
    if Nv.ndim == 2:
        Nv = Nv - rh * np.einsum("mx,mx->m", rh, Nv)[:, None]
    else:
        Nv = Nv - rh[:, :, None] * np.einsum("mx,mxa->ma", rh, Nv)[:, None, :]
    return -(1j * k * ETA / (4 * np.pi)) * Nv


def mirror_even(F2, kq):
    """Mirror-even projection of the stacked (theta; phi) pattern vector.  F2: (2M,...)"""
    M = len(kq["w"]); a = kq["mirror"]
    Ft, Fp = F2[:M], F2[M:]
    return np.concatenate([0.5 * (Ft - Ft[a]), 0.5 * (Fp + Fp[a])], 0)
