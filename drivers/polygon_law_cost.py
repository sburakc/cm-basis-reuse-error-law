# -*- coding: utf-8 -*-
"""polygon_law_cost.py — addition to Task 7: cost of the LAW (wall-clock time) <-> full solution of the structure with the flap.
The law uses only the solution of the flat structure A.  Measured (mesh level as argument):
  t_fnl   : edge functional (computed a single time)
  t_law  : bm.law_plane(..., ext = 1) for each Delta (six plane waves; with the factors of A at hand)
  t_ext   : denominator ratio (A' = A + in-plane strip 2 beta Delta; nested fill + solution), the extra step in the protocol of the manuscript
  t_B     : structure with the flap: nested fill + LU + solution for six excitations and the mode-free floor
Also: how much the prediction changes if the denominator ratio is dropped (ext = 1).
Usage: python drivers/polygon_law_cost.py level [D1,D2,...]  ->  results/polygon/cost_law_d<level>.json"""
import sys, time, os
import numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import polygon_engine as bm                                   # noqa: E402
from polygon_engine import rw, ex3d, geo
law3d = bm.law3d
DEL = [0.02, 0.03, 0.05, 0.07, 0.1]
p = 0.5


def run(level):
    frm = geo.Frame(); rhi, ehi = ex3d.excitation_list()
    A = bm.build_A(frm, level); kq = A["kq"]
    t = time.perf_counter(); lu = sla.lu_factor(A["Z"]); tlu = time.perf_counter() - t
    t = time.perf_counter(); fnl = bm.functional_q_band(A); tfnl = time.perf_counter() - t
    out = dict(level=level, date=time.strftime("%F %T"), RWG_A=A["mesh"].N, lu_A_s=tlu, functional_s=tfnl, load_start=list(os.getloadavg()), NPROC=bm.NPROC, Delta=DEL, case={})
    print("A: RWG %d | LU %.2f s | functional %.3f s" % (A["mesh"].N, tlu, tfnl), flush=True)
    for D in DEL:
        best = np.inf
        for _ in range(3):
            t = time.perf_counter(); r = bm.law_plane(A, lu, fnl, D, p, rhi, ehi, np.ones(len(rhi)), weight=None); best = min(best, time.perf_counter() - t)
        tlaw = best
        t = time.perf_counter(); ext = bm.extension_ratio(A, 2 * law3d.beta_p(p) * D, rhi, ehi); text = time.perf_counter() - t
        nt = max(2, int(round(D / geo.H_E[level]))) if D <= 0.03 + 1e-12 else None
        t = time.perf_counter(); B = bm.flapped(A, D, np.pi / 2, n_uniform=nt, log=lambda *a: None); tfill = time.perf_counter() - t
        t = time.perf_counter(); kt = bm.floor_plane(B, kq, rhi, ehi); tsol = time.perf_counter() - t
        tau0 = np.array(r["tau"]); tau1 = np.array(bm.law_plane(A, lu, fnl, D, p, rhi, ehi, ext[0], weight=None)["tau"])
        out["case"]["D%g" % D] = dict(law_s=tlaw, ext_s=text, B_fill_s=tfill, B_solve_floor_s=tsol, RWG_B=B["mesh"].N, ext=np.array(ext[0]).tolist(), tau_law_noext=tau0.tolist(), tau_law_withext=tau1.tolist(),
                                       tau_meas_this_level=np.array(kt["tau"]).tolist(), noext_over_withext_minus1_max=float(np.abs(tau0 / tau1 - 1).max()))
        bm.jsave("cost_law_d%d.json" % level, out)
        print("D=%g: law %.4f s | denominator ratio (A') %.1f s | B: fill %.1f s + solution/floor %.2f s (RWG %d) | B / law = %.0f | change of the prediction if the denominator ratio is dropped, max %.2f %% | measurement/law(with ext) %s" %
              (D, tlaw, text, tfill, tsol, B["mesh"].N, (tfill + tsol) / tlaw, 100 * out["case"]["D%g" % D]["noext_over_withext_minus1_max"], " ".join("%.3f" % v for v in np.array(kt["tau"]) / tau1)), flush=True)
        del B
    out["load_end"] = list(os.getloadavg()); bm.jsave("cost_law_d%d.json" % level, out)


if __name__ == "__main__":
    if len(sys.argv) > 2:
        DEL[:] = [float(x) for x in sys.argv[2].split(",")]
    run(int(sys.argv[1]))
