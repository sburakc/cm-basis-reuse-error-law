# -*- coding: utf-8 -*-
"""polygon_geometry.py — polygon of the prior work (Morlein & Manteuffel, IEEE TAP 2026, Fig. 3); edge frame; mesh generator.

The corners were read from the vector drawing in the PDF of the prior work (unit lambda_0).
Edge frame: the chosen edge (default E4: P4 -> P5) lies on the line x' = a, the plate on the side x' < a, y' along the edge (P4 -> P5),
z' = z.  The origin is the area centre of A.  So the edge / flap layout of the 3-D engine (src/rwg3d.py, src/meshes_3d.py) holds unchanged:
the flap lies on the edge x = a, makes the angle gamma with +x, towards +z.

Mesh: a STRUCTURED band along the edge (rows parallel to the edge, depth h_e 1.5^m; columns normal to the edge, hy ~ 0.025 lambda; the same
triangulation as the plate mesh of the 3-D engine) + unstructured triangles from gmsh (Frontal-Delaunay) outside the band.  The band
triangles come FIRST in T.
"""
import numpy as np

# --------------------------------------------------------------------------- prior work, Fig. 3 (lambda_0)
A_OUTER = np.array([(1.6169, 0.2736), (2.0, 0.4495), (1.6269, 1.7123), (1.0, 1.5571), (0.0, 0.8118), (0.1741, 0.3202), (0.8706, 0.5686)])
A_HOLE = np.array([(1.602, 0.6514), (1.4179, 0.6617), (1.4179, 1.2), (1.6269, 1.2)])
B_MM = np.array([(0.2292, 0.6505), (0.9072, 0.722), (1.1883, 0.6202), (1.3702, 0.8585), (1.2065, 1.2331), (0.6939, 1.27), (0.6839, 1.1335),
                 (1.0577, 1.1119), (1.1122, 0.9841), (0.9022, 0.8346), (0.2242, 0.761)])

H_E = {21: 0.01, 1: 0.005, 22: 0.0025}
G = 1.5
H_MAX = 0.085          # largest cell in the interior
H_K = 0.03             # cell on the other edges
NY1 = 40               # cells per lambda along the edge (hy ~ 0.025)
D_BAND_MIN = 0.16     # smallest depth of the band


def area(P):
    x, y = P[:, 0], P[:, 1]
    return 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)


def centre(P):
    x, y = P[:, 0], P[:, 1]
    c = x * np.roll(y, -1) - np.roll(x, -1) * y
    A = 0.5 * c.sum()
    return np.array([np.sum((x + np.roll(x, -1)) * c), np.sum((y + np.roll(y, -1)) * c)]) / (6 * A), A


def area_centre():
    c1, a1 = centre(A_OUTER); c2, a2 = centre(A_HOLE)
    a2 = abs(a2)
    return (c1 * a1 - c2 * a2) / (a1 - a2), a1 - a2


class Frame:
    """Edge frame: r' = Rot (r - c0).  edge: edge index in A_OUTER (3 = E4: P4 -> P5).  scale: factor of the electrical size."""

    def __init__(self, edge=3, scale=1.0):
        self.edge = edge; self.scale = scale
        n = len(A_OUTER)
        pa, pb = A_OUTER[edge], A_OUTER[(edge + 1) % n]
        t = (pb - pa) / np.linalg.norm(pb - pa)
        nout = np.array([t[1], -t[0]])                     # outward normal of a CCW polygon
        self.R = np.stack([nout, t], 0)                    # x' = nout . r,  y' = t . r
        self.c0, self.areaA = area_centre()
        self.A = self.to_frame(A_OUTER); self.H = self.to_frame(A_HOLE); self.B = self.to_frame(B_MM)
        self.areaA *= scale ** 2
        self.a = self.A[edge, 0]
        self.y0, self.y1 = self.A[edge, 1], self.A[(edge + 1) % n, 1]
        assert abs(self.A[(edge + 1) % n, 0] - self.a) < 1e-12 and self.y1 > self.y0
        self.Le = self.y1 - self.y0

    def to_frame(self, P):
        return self.scale * (np.asarray(P, float) - self.c0) @ self.R.T


def band_line(h_e, depth_min=D_BAND_MIN, g=G, h_max=H_MAX):
    """Cell widths inward from the edge: h_e g^m (<= h_max), until the total depth is >= depth_min."""
    c = []; h = h_e
    while sum(c) < depth_min - 1e-12:
        c.append(min(h, h_max)); h *= g
    return np.array(c)


def graded(L, h_start, h_last, h_max, g=1.5, n_min=4):
    """Same as rwg3d.graded (copied here to avoid a dependency)."""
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


def edge_y_node(frm, local=None, hy_three=0.003):
    """Nodes along the edge.  local = (y_a, y_b): mesh refined towards the flap tips (same rule as in the tip study of the 3-D package)."""
    hy0 = 1.0 / NY1
    if local is None:
        ny = int(round(frm.Le / hy0))
        return np.linspace(frm.y0, frm.y1, ny + 1)
    y_a, y_b = local
    left = graded(y_a - frm.y0, hy_three, hy0, hy0, 1.5)        # from the flap tip towards the end of the edge
    inner = graded(y_b - y_a, hy_three, hy_three, hy0, 1.5)
    right = graded(frm.y1 - y_b, hy_three, hy0, hy0, 1.5)
    return np.concatenate([(y_a - left[::-1])[:-1], y_a + inner, (y_b + right)[1:]])


def band_mesh(xn, yn):
    """Same triangulation as rwg3d.plate_mesh; node (i,j) -> i*(ny+1)+j; x increasing (last column = edge)."""
    nx, ny = len(xn) - 1, len(yn) - 1
    X, Y = np.meshgrid(xn, yn, indexing="ij")
    V = np.stack([X.ravel(), Y.ravel(), np.zeros(X.size)], 1)
    I, J = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    n00 = (I * (ny + 1) + J).ravel(); n10 = n00 + (ny + 1); n01 = n00 + 1; n11 = n10 + 1
    T = np.concatenate([np.stack([n00, n10, n11], 1), np.stack([n00, n11, n01], 1)], 0)
    T = T.reshape(2, -1, 3).transpose(1, 0, 2).reshape(-1, 3)
    return V, T


def _gmsh_region(outer_ring, holes, fixed_part, cell_size, embedded=(), name="b"):
    """Planar region meshed with gmsh.  outer_ring: [(x,y), ...] nodes of the closed polygon (ordered); fixed_part: set of indices of the
    outer_ring segments (i -> i+1) that stay ONE element; holes: [(nodes, is_fixed)];  cell_size(x, y) -> target cell;  embedded: [(p, q)] embedded single-edge segments.
    Returns: V (n,2), T (m,3)."""
    import gmsh
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(name)
    geo = gmsh.model.geo

    def ring(P, const):
        ids = [geo.addPoint(float(x), float(y), 0.0) for x, y in P]
        ls = []
        for i in range(len(P)):
            l = geo.addLine(ids[i], ids[(i + 1) % len(P)])
            ls.append(l)
            if const is True or (const and i in const):
                geo.mesh.setTransfiniteCurve(l, 2)
        return geo.addCurveLoop(ls), ls

    lo, _ = ring(outer_ring, fixed_part)
    hl = [ring(P, s)[0] for P, s in holes]
    s = geo.addPlaneSurface([lo] + hl)
    gl = []
    for p, q in embedded:
        a = geo.addPoint(float(p[0]), float(p[1]), 0.0); b = geo.addPoint(float(q[0]), float(q[1]), 0.0)
        l = geo.addLine(a, b); geo.mesh.setTransfiniteCurve(l, 2); gl.append(l)
    geo.synchronize()
    if gl:
        gmsh.model.mesh.embed(1, gl, 2, s)
    gmsh.model.mesh.setSizeCallback(lambda dim, tag, x, y, z, lc: float(cell_size(x, y)))
    for k, v in (("Mesh.MeshSizeExtendFromBoundary", 0), ("Mesh.MeshSizeFromPoints", 0), ("Mesh.MeshSizeFromCurvature", 0),
                 ("Mesh.Algorithm", 6), ("Mesh.Smoothing", 5), ("General.NumThreads", 1)):
        gmsh.option.setNumber(k, v)
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    xyz = xyz.reshape(-1, 3)
    et, _, en = gmsh.model.mesh.getElements(2, s)
    assert len(et) == 1 and et[0] == 2
    tri = np.asarray(en[0], np.int64).reshape(-1, 3)
    gmsh.finalize()
    order = np.full(int(tags.max()) + 1, -1, np.int64); order[np.asarray(tags, np.int64)] = np.arange(len(tags))
    T = order[tri]
    used = np.unique(T)
    remap = np.full(len(xyz), -1, np.int64); remap[used] = np.arange(len(used))
    return xyz[used, :2], remap[T]


def _distance_part(x, y, P, Q):
    """Shortest distance from the point (x,y) to the segments PQ (P, Q: (m,2))."""
    p = np.array([x, y]); d = Q - P
    t = np.clip(((p - P) * d).sum(1) / (d * d).sum(1), 0, 1)
    return np.sqrt((((P + t[:, None] * d) - p) ** 2).sum(1)).min()


def _merge(Vb, Tb, V2, T2, tol=1e-9):
    """Band (Vb, Tb) + unstructured part (V2 2-D, T2): merge coincident nodes; band triangles first."""
    from scipy.spatial import cKDTree
    tr = cKDTree(Vb[:, :2])
    d, idx = tr.query(V2)
    new = d > tol
    map_ = np.where(new, len(Vb) + np.cumsum(new) - 1, idx)
    V = np.concatenate([Vb, np.column_stack([V2[new], np.zeros(int(new.sum()))])], 0)
    return V, np.concatenate([Tb, map_[T2]], 0), int((~new).sum())


def mesh_A(frm, level, local=None, hy_three=0.003, ports=(), h_k=H_K, h_max=H_MAX, hole_filled=False):
    """Mesh of A.  Returns: dict(V, T, xn, yn, n_band (number of band triangles), port_node [(i, j)], hole (boundary nodes for the fill triangles))."""
    s = frm.scale
    h_e = H_E[level]
    cells = band_line(h_e)
    D = cells.sum()
    xn = frm.a - np.r_[0, np.cumsum(cells)][::-1]
    xn[-1] = frm.a
    yn = edge_y_node(frm, local, hy_three)
    Vb, Tb = band_mesh(xn, yn)
    n = len(frm.A); k = frm.edge
    # outer ring: polygon edges P_{k+1} (y1 end) -> ... -> P_k (y0 end), then the band: the y0 side (inward from the edge), the inner boundary (y0 -> y1), the y1 side (from inside to the edge)
    ring = [tuple(frm.A[(k + 1 + i) % n]) for i in range(n)]            # P_{k+1}, ..., P_k   (n points; final point P_k = (a, y0))
    n_poly = len(ring)
    side0 = [(x, frm.y0) for x in xn[::-1][1:]]                           # inward from (a, y0): xn decreasing, final point = (a - D, y0)
    inner = [(xn[0], y) for y in yn[1:]]                                    # (a - D, y0) -> (a - D, y1)
    side1 = [(x, frm.y1) for x in xn[1:-1]]                               # (a - D, y1) -> towards the edge (up to the point before P_{k+1})
    ring += side0 + inner + side1
    const = set(range(n_poly - 1, len(ring)))                           # every band segment that starts at P_k is a single element
    Pb0 = np.array(ring[n_poly - 1:] + [ring[0]])                      # chain of the band boundary
    corners = np.array([[frm.a, frm.y0], [frm.a, frm.y1]])
    polyP = np.array(ring[:n_poly - 1]); polyQ = np.array(ring[1:n_poly])          # the other n - 1 edges of A
    HP = frm.H; HQ = np.roll(frm.H, -1, 0)
    innerP = np.array([[xn[0], frm.y0]]); innerQ = np.array([[xn[0], frm.y1]])
    hy = np.diff(yn).min() if local is not None else np.diff(yn).mean()
    ytips = [] if local is None else [np.array([xn[0], local[0]]), np.array([xn[0], local[1]])]
    sinP = polyP if hole_filled else np.concatenate([polyP, HP]); sinQ = polyQ if hole_filled else np.concatenate([polyQ, HQ])

    def cell_size(x, y):
        d1 = _distance_part(x, y, sinP, sinQ)
        hh = min(h_max, h_k + 0.35 * d1)
        dk = np.sqrt(((corners - np.array([x, y])) ** 2).sum(1)).min()
        hh = min(hh, h_e + 0.5 * dk)
        d3 = _distance_part(x, y, innerP, innerQ)
        hh = min(hh, np.diff(yn).max() + 0.35 * d3)
        for q in ytips:
            hh = min(hh, hy + 0.5 * np.hypot(x - q[0], y - q[1]))
        for p, q in ports:
            hh = min(hh, np.hypot(q[0] - p[0], q[1] - p[1]) + 0.35 * _distance_part(x, y, np.array([p]), np.array([q])))
        return hh

    holes = [] if hole_filled else [(frm.H, None)]
    V2, T2 = _gmsh_region(ring, holes, const, cell_size, embedded=ports)
    V, T, nmatch = _merge(Vb, Tb, V2, T2)
    assert nmatch == len(side0) + len(inner) + len(side1) + 2, (nmatch, len(side0) + len(inner) + len(side1) + 2)
    from scipy.spatial import cKDTree
    tr = cKDTree(V[:, :2])
    pd = []
    for p, q in ports:
        dp, ip = tr.query(p); dq, iq = tr.query(q)
        assert dp < 1e-9 and dq < 1e-9
        pd.append((int(ip), int(iq)))
    return dict(V=V, T=T, xn=xn, yn=yn, n_band=len(Tb), port_node=pd, D=D, h_e=h_e)


def flap_add(V, T, xn, yn, sn, gamma, j0=0, j1=None):
    """Flap between the y nodes j0..j1 of the edge x = xn[-1] (same triangulation as flap_add / flap_add_local of the 3-D engine).  Band nodes first."""
    nx, ny = len(xn) - 1, len(yn) - 1
    j1 = ny if j1 is None else j1
    nw = len(sn) - 1; nj = j1 - j0
    edge = nx * (ny + 1) + np.arange(j0, j1 + 1)
    a = xn[-1]; yy = yn[j0:j1 + 1]
    Vw = np.concatenate([np.stack([a + sn[m] * np.cos(gamma) * np.ones(nj + 1), yy, sn[m] * np.sin(gamma) * np.ones(nj + 1)], 1) for m in range(1, nw + 1)], 0)
    nv0 = len(V)

    def nid(m, j):
        return np.where(m == 0, edge[j], nv0 + (m - 1) * (nj + 1) + j)

    M, J = np.meshgrid(np.arange(nw), np.arange(nj), indexing="ij")
    M = M.ravel(); J = J.ravel()
    n00 = nid(M, J); n10 = nid(M + 1, J); n01 = nid(M, J + 1); n11 = nid(M + 1, J + 1)
    Tw = np.concatenate([np.stack([n00, n10, n11], 1), np.stack([n00, n11, n01], 1)], 0)
    Tw = Tw.reshape(2, -1, 3).transpose(1, 0, 2).reshape(-1, 3)
    return np.concatenate([V, Vw], 0), np.concatenate([T, Tw], 0)


def flap_node(Delta, level, n_uniform=None):
    """Nodes along the flap (as meshes_3d.flap_node; family Delta = 0.02: uniform 2 / 4 / 8 cells, additional preregistration record G4(c))."""
    h_e = H_E[level]
    if n_uniform:
        return np.linspace(0.0, Delta, n_uniform + 1)
    return graded(Delta, h_e, h_e, max(4 * h_e, 0.02), G)


def mesh_polygon(P, h_k=0.03, h_max=0.06):
    """Independent unstructured mesh (for the structure B of the prior work)."""
    P = np.asarray(P); Q = np.roll(P, -1, 0)
    V2, T2 = _gmsh_region([tuple(p) for p in P], [], None, lambda x, y: min(h_max, h_k + 0.35 * _distance_part(x, y, P, Q)))
    return np.column_stack([V2, np.zeros(len(V2))]), T2


def hole_fill(frm, V, T, h_max=H_MAX, tol=1e-9):
    """Hole-fill mesh that conforms to the nodes of mesh A on the hole boundary.  Returns: V_new, T_new (triangles of A first)."""
    H = frm.H; nH = len(H)
    # nodes of mesh A on the hole boundary, ordered
    chain = []
    for i in range(nH):
        p, q = H[i], H[(i + 1) % nH]
        d = q - p; L = np.linalg.norm(d)
        t = ((V[:, :2] - p) @ d) / L ** 2
        dist = np.abs((V[:, 0] - p[0]) * d[1] - (V[:, 1] - p[1]) * d[0]) / L
        on = np.flatnonzero((dist < tol) & (t > -tol) & (t < 1 - tol))
        on = on[np.argsort(t[on])]
        chain += list(on)
    ring = [tuple(V[i, :2]) for i in chain]
    P = np.array(ring); Q = np.roll(P, -1, 0)
    seg = np.linalg.norm(Q - P, axis=1).mean()
    V2, T2 = _gmsh_region(ring, [], True, lambda x, y: min(h_max, seg + 0.35 * _distance_part(x, y, P, Q)))
    from scipy.spatial import cKDTree
    tr = cKDTree(V[:, :2]); d, idx = tr.query(V2)
    new = d > tol
    map_ = np.where(new, len(V) + np.cumsum(new) - 1, idx)
    assert (~new).sum() == len(chain)
    Vn = np.concatenate([V, np.column_stack([V2[new], np.zeros(int(new.sum()))])], 0)
    return Vn, np.concatenate([T, map_[T2]], 0)
