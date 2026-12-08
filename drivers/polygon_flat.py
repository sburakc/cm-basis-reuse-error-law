# -*- coding: utf-8 -*-
"""polygon_flat.py — builds the flat structures A (K cache), stores the checks and the CM summary.
Usage: python drivers/polygon_flat.py level [scale] [y_a y_b]      Output: results/polygon/A_<label>.json"""
import os, sys, time
import numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import polygon_engine as bm                                   # noqa: E402
from polygon_engine import rw, ex3d, geo

level = int(sys.argv[1]); scale = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
local = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else None
frm = geo.Frame(scale=scale)
A = bm.build_A(frm, level, local=local)
rhi, ehi = ex3d.excitation_list()
t0 = time.time(); cm = bm.cm_A(A, rhi, ehi)
VA = rw.V_plane(A["mesh"], rhi, ehi); IA = sla.lu_solve(cm["lu"], VA); F = A["S"] @ IA
Rm = VA.T @ IA
kt = bm.floor_plane(A, A["kq"], rhi, ehi); tp = bm.floor_port(A, A, cm["lu"]); ep = bm.eps_port(cm, tp["F"])
P = A["mesh"].P; e = np.stack([P[:, 1] - P[:, 2], P[:, 2] - P[:, 0], P[:, 0] - P[:, 1]], 1); L = np.linalg.norm(e, axis=2)
out = dict(level=level, scale=scale, local=local, h_e=A["h_e"], band_depth=A["D"], band_line=len(A["xn"]) - 1, ny=len(A["yn"]) - 1, triangle=len(A["mesh"].T), band_triangle=A["n_band"],
           RWG=A["mesh"].N, sphere=[A["kq"]["nth"], A["kq"]["nph"]], dReZ=A["dReZ"], asymmetry=A["asym"], quality_min=float((4 * np.sqrt(3) * A["mesh"].area / (L ** 2).sum(1)).min()),
           reciprocity=float(np.abs(Rm - Rm.T).max() / np.abs(Rm).max()), normFA2=np.linalg.norm(F, axis=0) ** 2, PO=2 * frm.areaA * np.abs(rhi[:, 2]),
           N_max=cm["N_max"], N_a=cm["N_a"], N_b=cm["N_b"], cm_diagn=cm["diagn"], lam=cm["lam"], epsA_max=cm["epsA"].max(1),
           tauA_plane=kt["tau"], tauA_port=tp["tau"], Yin=[[y.real, y.imag] for y in tp["Yin"]], normF_port2=tp["normF"] ** 2,
           eps_port_A=dict(N_a=ep[cm["N_a"] - 1], N_max=ep[-1]), port_RWG=A["port"], elapsed_s=A["elapsed_s"], cm_elapsed_s=time.time() - t0)
et = "k%d_s%g_d%d%s" % (frm.edge, scale, level, "" if local is None else "_y%g_%g" % local)
bm.jsave("A_%s.json" % et, out)
print("A %s: RWG %d, N_max %d, N_a %d, tauA %.1e, port tauA %.1e, reciprocity %.1e, eps_port(N_max) %s" % (et, out["RWG"], out["N_max"], out["N_a"], kt["tau"].max(), tp["tau"].max(), out["reciprocity"], np.round(ep[-1], 6)))
