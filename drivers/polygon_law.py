# -*- coding: utf-8 -*-
"""polygon_law.py — law predictions (manuscript Eq. (tauT); SA-T of the 3-D study) for the PREREGISTRATION.  ONLY solutions of the FLAT structure; the structure with the flap is NOT built.
Protocol of the manuscript: edge coefficients from the solution of the flat structure with h_e = 0.0025 lambda, I(d)/(2 sqrt d) at the cell boundaries, window
0.020 <= d <= 0.135 lambda, fit of second degree (value at d = 0: first coefficient; slope: second coefficient).  Denominator: A' = the structure extended in plane at the
flap edge by 2 beta Delta (ratio from the coarse mesh: level 1; sensitivity: level 22).
Forms (full edge):  L0 = NO tip model (the full-edge law of the manuscript; PRIMARY),  L2 = tip model of the manuscript at both ends (ell = L_e),
                    L1 = tip model only at the P4 end (157 degree corner; profile P(d4/Delta), half of the level shift).
Forms (partial flap): M = tip model of the manuscript (PRIMARY),  Y = plain restriction.
Usage: python drivers/polygon_law.py full|ell  [scale]      Output: results/polygon/law_<label>.json (+ .npz patterns)"""
import os, sys, time
import numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import polygon_engine as bm                                   # noqa: E402
from polygon_engine import rw, ex3d, geo, law3d

DEL = [0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05, 0.06, 0.07, 0.08, 0.1]
p = 0.5


def run(ell, scale=1.0):
    frm = geo.Frame(scale=scale)
    ymid = 0.5 * (frm.y0 + frm.y1)
    local = None if ell is None else (ymid - ell / 2, ymid + ell / 2)
    rhi, ehi = ex3d.excitation_list()
    mdl = bm.three_model()
    A = {}; lu = {}; fnl = {}; jj = None
    for dz in (22, 1):
        A[dz] = bm.build_A(frm, dz, local=local)
        lu[dz] = sla.lu_factor(A[dz]["Z"])
        fnl[dz] = bm.functional_q_band(A[dz])
    yn = A[22]["yn"]; yc, hy = fnl[22][4], fnl[22][5]
    if local is not None:
        jj = {dz: (int(np.argmin(np.abs(A[dz]["yn"] - local[0]))), int(np.argmin(np.abs(A[dz]["yn"] - local[1])))) for dz in (22, 1)}
        assert abs(yn[jj[22][0]] - local[0]) < 1e-12 and abs(yn[jj[22][1]] - local[1]) < 1e-12
    y_a, y_b = (frm.y0, frm.y1) if local is None else local
    mP, dd = bm.window_m(A[22]); mP1, dd1 = bm.window_m(A[1])
    out = dict(date=time.strftime("%F %T"), scale=scale, ell=ell, flap_interval=[y_a, y_b], Le=frm.Le, Delta=DEL, excitation=bm.EXCITATIONS_NAME, port=list(A[22]["port"]),
               window_depth_d22=[float(dd[m - 1]) for m in mP], window_depth_d1=[float(dd1[m - 1]) for m in mP1], RWG_d22=A[22]["mesh"].N, RWG_d1=A[1]["mesh"].N,
               three_model=dict(aJ=mdl["aJ"], aQ=mdl["aQ"]), table={})
    # profiles of the edge coefficients (for the report): |J_e(y)|, |jw Q_e(y)| for the plane waves and the ports
    VA = rw.V_plane(A[22]["mesh"], rhi, ehi); IA = sla.lu_solve(lu[22], VA)
    Ip = sla.lu_solve(lu[22], bm.V_port(A[22], A[22]).astype(complex))
    out["edge_profile"] = dict(yc=yc, hy=hy, J1=np.abs(fnl[22][0] @ IA), Q1=np.abs(fnl[22][1] @ IA), J1_port=np.abs(fnl[22][0] @ Ip), Q1_port=np.abs(fnl[22][1] @ Ip))
    pat = {}
    for D in DEL:
        t0 = time.time()
        extn = 2 * law3d.beta_p(p) * D
        ext = {dz: bm.extension_ratio(A[dz], extn, rhi, ehi, local_j=None if jj is None else jj[dz]) for dz in (1, 22)}
        rec = dict(extension=extn, ext_d1=ext[1][0], ext_d22=ext[22][0], ext_port_d1=ext[1][1], ext_port_d22=ext[22][1])

        def weight(dz, form):
            yc_, hy_ = fnl[dz][4], fnl[dz][5]
            if form in ("L0", "Y"):
                return None if local is None else (bm.weight_plain(yc_, hy_, y_a, y_b),) * 2
            if form in ("L2", "M"):
                return (bm.weight_model(yc_, y_a, y_b, D, mdl["PJ"], mdl["aJ"]), bm.weight_model(yc_, y_a, y_b, D, mdl["PQ"], mdl["aQ"]))
            if form == "L1":                                              # only the y = y_a (P4) end; half of the level shift
                d = np.maximum(yc_ - y_a, 1e-9) / D
                w = []
                for tab, a_ in ((mdl["PJ"], mdl["aJ"]), (mdl["PQ"], mdl["aQ"])):
                    P = np.interp(np.log(d), np.log(tab[0]), tab[1], left=tab[1][0], right=1.0)
                    w.append(P * (1 - 0.5 * a_ * (2 * D / (y_b - y_a)) ** 1.5))
                return tuple(w)

        for form in (("L0", "L1", "L2") if local is None else ("M", "Y")):
            for dz in (22, 1):
                w = weight(dz, form)
                r = bm.law_plane(A[dz], lu[dz], fnl[dz], D, p, rhi, ehi, ext[1][0], weight=w)
                rp = bm.law_port(A[dz], lu[dz], fnl[dz], D, p, ext[1][1], weight=w, rhi=rhi, ehi=ehi)
                rec["%s_d%d" % (form, dz)] = dict(tau=r["tau"], k1=r["k1"], k2=r["k2"], error_norm=np.sqrt(r["n1"] + r["n2"]), n1=r["n1"], n2=r["n2"], nA=r["nA"], nB=r["nB"],
                                                   tau_port=rp["tau"], n1_port=rp["n1"], nA_port=rp["nA"], nB_port=rp["nB"], receive=rp["receive_odd_over_total"])
                if dz == 22:
                    pat["F1_%s_D%g" % (form, D)] = r["F1"]; pat["F2_%s_D%g" % (form, D)] = r["F2"]; pat["F1p_%s_D%g" % (form, D)] = rp["F1"]
            # without the K-matrix factors (for comparison)
            r0 = bm.law_plane(A[22], lu[22], fnl[22], D, p, rhi, ehi, ext[1][0], weight=weight(22, form), correct=False)
            rec["%s_d22" % form]["tau_noK"] = np.sqrt((r0["n1"] + r0["n2"]) / r0["nA"])
        # sensitivity of the denominator: ext from level 22
        b0 = "L0" if local is None else "M"
        r = bm.law_plane(A[22], lu[22], fnl[22], D, p, rhi, ehi, ext[22][0], weight=weight(22, b0))
        rec["%s_d22_ext22" % b0] = dict(tau=r["tau"])
        out["table"]["D%g" % D] = rec
        et = "%s_s%g" % ("full" if ell is None else "ell%g" % ell, scale)
        bm.jsave("law_%s.json" % et, out)
        print("%s D=%g [%s] tau: %s | port: %s  [%.0f s]" % (et, D, b0, " ".join("%.4e" % v for v in rec[b0 + "_d22"]["tau"]), " ".join("%.4e" % v for v in rec[b0 + "_d22"]["tau_port"]), time.time() - t0), flush=True)
    np.savez(bm.os.path.join(bm.OUT, "law_%s.npz" % et), **pat)


if __name__ == "__main__":
    ell = None if sys.argv[1] == "full" else float(sys.argv[1])
    run(ell, float(sys.argv[2]) if len(sys.argv) > 2 else 1.0)
