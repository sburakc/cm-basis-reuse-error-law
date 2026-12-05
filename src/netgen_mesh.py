# -*- coding: utf-8 -*-
"""netgen_mesh.py — INDEPENDENT mesh: unstructured, consistently oriented triangle mesh with Netgen (OCC); plate + 90 degree flap (full edge or local).
The mesh generator of meshes_3d.py is not used.  h_f on the flap and the fold edge, h_k on the other plate edges, <= h_inner in the interior; grading ratio 'grading'.
Output: mesh/<name>.npz (V, T).   Usage: python netgen_mesh.py name Delta h_f [h_k=0.03] [h_inner=0.085] [grading=0.3] [y0 y1]
"""
import os, sys
import numpy as np
from netgen.occ import WorkPlane, Axes, Glue, OCCGeometry, X, Y, Z
import ngsolve as ng

THIS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS)


def generate(Delta, h_f, h_k=0.03, h_inner=0.085, grading=0.3, y0=-0.5, y1=0.5, a=0.5):
    plate = WorkPlane(Axes((-a, -0.5, 0), n=Z, h=X)).Rectangle(2 * a, 1.0).Face()
    # flap: in the plane x = a, y0 <= y <= y1, 0 <= z <= Delta   (plane normal X, local horizontal axis Y -> local vertical axis Z)
    flap = WorkPlane(Axes((a, y0, 0), n=X, h=Y)).Rectangle(y1 - y0, Delta).Face()
    flap.maxh = h_f
    shape = Glue([plate, flap])
    for e in shape.edges:
        c = e.center
        if abs(c.x - a) < 1e-9 and abs(c.z) < 1e-9 and y0 - 1e-9 <= c.y <= y1 + 1e-9:
            e.maxh = h_f                                   # fold edge (part with the flap)
        elif abs(c.z) < 1e-9:
            e.maxh = h_k                                   # the other edges of the plate (and, for a local flap, the parts of the fold edge without the flap)
        else:
            e.maxh = h_f                                   # free edges of the flap
    for f in shape.faces:
        if abs(f.center.z) > 1e-9:
            f.maxh = h_f
    geo = OCCGeometry(shape)
    ngm = geo.GenerateMesh(maxh=h_inner, grading=grading)
    mesh = ng.Mesh(ngm)
    V = np.array([mesh[v].point for v in mesh.vertices])
    T = np.array([[v.nr for v in el.vertices] for el in mesh.Elements(ng.BND)])
    # the two faces from Netgen (plate, flap) may have arbitrary relative orientation -> make it consistent (ngsolve_efie.fix_orientation)
    import ngsolve_efie
    n0 = ngsolve_efie.direction_inconsistent(T)
    T = ngsolve_efie.fix_orientation(T)
    assert ngsolve_efie.direction_inconsistent(T) == 0
    print("   orientation fix: %d inconsistent shared edges before, 0 after" % n0)
    return V, T


def quality(V, T):
    P = V[T]
    e = np.stack([np.linalg.norm(P[:, 1] - P[:, 2], axis=1), np.linalg.norm(P[:, 2] - P[:, 0], axis=1), np.linalg.norm(P[:, 0] - P[:, 1], axis=1)], 1)
    A = 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)
    aspect = e.max(1) ** 2 * np.sqrt(3) / (4 * A)            # equilateral = 1
    kan = P[:, :, 2].max(1) > 1e-9
    return dict(triangle=int(len(T)), node=int(len(V)), flap_triangle=int(kan.sum()), field=float(A.sum()), edge_min=float(e.min()), edge_max=float(e.max()),
                flap_edge_avg=float(e[kan].mean()) if kan.any() else 0.0, aspect_max=float(aspect.max()), unused_node=int(len(V) - len(np.unique(T))))


if __name__ == "__main__":
    name = sys.argv[1]; Delta = float(sys.argv[2]); h_f = float(sys.argv[3])
    kw = {}
    if len(sys.argv) > 4: kw["h_k"] = float(sys.argv[4])
    if len(sys.argv) > 5: kw["h_inner"] = float(sys.argv[5])
    if len(sys.argv) > 6: kw["grading"] = float(sys.argv[6])
    if len(sys.argv) > 8: kw["y0"] = float(sys.argv[7]); kw["y1"] = float(sys.argv[8])
    V, T = generate(Delta, h_f, **kw)
    q = quality(V, T)
    os.makedirs(os.path.join(THIS, "..", "mesh"), exist_ok=True)
    np.savez(os.path.join(THIS, "..", "mesh", name + ".npz"), V=V, T=T, Delta=Delta, h_f=h_f, **{k: v for k, v in kw.items()})
    print(name, q)
