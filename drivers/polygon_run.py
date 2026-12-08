# -*- coding: utf-8 -*-
"""polygon_run.py — full solutions (measurement).  json (+ npz) is stored after each case.
Usage:
  python drivers/polygon_run.py flap     level ell(full|number) gamma_degrees Delta1,Delta2,...  [scale]
  python drivers/polygon_run.py inplane  level                     (Task 2: D1 extension, D2 hole fill, D3 prior B, D4 reverse)
Output: results/polygon/run_<label>.json (+ .npz: error patterns, eps(N))
Measures (manuscript Eqs. (eps), (floor), (channels)):
  tau      = mode-free floor ||F_B(a) - Pi_+ F_B(a_+)|| / ||F_B||          (six plane waves)
  eps(N)   = ||G_N P_N a_N - F_B|| / ||F_B||                            (formula P^{ABA} of the prior work; first N modes of A)
  channels = odd output (||e_odd||) and even output (||e_even||) separately
  port     = delta-gap fed radiation: ||Pi_- F|| / ||F||, eps_port(N) = ||F - G_N G_N^H F|| / ||F||, Y_in, conductance error, receiving mode
"""
import os, sys, time, resource
import numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import polygon_engine as bm                                   # noqa: E402
from polygon_engine import rw, ex3d, geo

rhi, ehi = ex3d.excitation_list()


def family_uniform(Delta, level):
    """Cell family of the flap: Delta <= 0.03: uniform, cell = h_e (0.02: 2 / 4 / 8; additional preregistration record G4(c));  Delta > 0.03: graded rule of the 3-D engine."""
    if Delta <= 0.03 + 1e-12:
        return max(2, int(round(Delta / geo.H_E[level])))
    return None


def meas(A, cm, B, extra=None):
    t0 = time.time()
    kq = A["kq"]
    kt = bm.floor_plane(B, kq, rhi, ehi)
    ph = ex3d.pABA_error(A, cm, B, rhi, ehi)
    eps = ph["eps"]; Na, Nb = cm["N_a"], cm["N_b"]
    e = kt["e"]; e_even = rw.mirror_even(e, kq); e_odd = e - e_even
    out = dict(RWG_A=A["mesh"].N, RWG_B=B["mesh"].N, triangle_B=len(B["mesh"].T), dReZ=B["dReZ"], asymmetry=B["asym"], dZAA=B.get("dZAA"),
               N_max=cm["N_max"], N_a=Na, N_b=Nb, tau=kt["tau"], k_odd_even=kt["k_tc"], k_even_odd=kt["k_ct"], k_odd_odd=kt["k_tt"],
               error_odd=np.linalg.norm(e_odd, axis=0), error_even=np.linalg.norm(e_even, axis=0), normFB2=kt["normF"] ** 2,
               eps_Na=eps[Na - 1], eps_Nb=eps[Nb - 1], eps_Nmax=eps[-1], excitation=bm.EXCITATIONS_NAME)
    arr = dict(eps=eps, e=e, lam=cm["lam"])
    if "port" in A and B.get("nA") is not None:
        tp = bm.floor_port(B, A, rhi=rhi, ehi=ehi)
        ep = bm.eps_port(cm, tp["F"])
        out.update(port=list(A["port"]), tau_port=tp["tau"], normF_port2=tp["normF"] ** 2, Yin=[[y.real, y.imag] for y in tp["Yin"]], G_error=tp["G_error"],
                   receive_odd_over_total=tp["receive_odd_over_total"], eps_port_Na=ep[Na - 1], eps_port_Nb=ep[Nb - 1], eps_port_Nmax=ep[-1])
        arr.update(eps_port=ep, e_port=tp["e"])
    out["meas_elapsed_s"] = time.time() - t0
    if extra:
        out.update(extra)
    return out, arr


def flap(level, ell, gam, DEL, scale=1.0):
    frm = geo.Frame(scale=scale)
    ymid = 0.5 * (frm.y0 + frm.y1)
    local = None if ell is None else (ymid - ell / 2, ymid + ell / 2)
    A = bm.build_A(frm, level, local=local)
    cm = bm.cm_A(A, rhi, ehi)
    yj = None
    if local is not None:
        yj = (int(np.argmin(np.abs(A["yn"] - local[0]))), int(np.argmin(np.abs(A["yn"] - local[1]))))
    for D in DEL:
        t0 = time.time()
        nt = family_uniform(D, level) if gam > 0 else None
        B = bm.flapped(A, D, np.deg2rad(gam), local_j=yj, n_uniform=nt)
        out, arr = meas(A, cm, B, extra=dict(level=level, scale=scale, ell=ell, gamma_deg=gam, Delta=D, flap_node=B["sn"], flap_cell=len(B["sn"]) - 1, h_e=A["h_e"], date=time.strftime("%F %T")))
        out["elapsed_s"] = time.time() - t0; out["memory_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
        et = "%s_s%g_d%d_g%g_D%g" % ("full" if ell is None else "ell%g" % ell, scale, level, gam, D)
        bm.jsave("run_%s.json" % et, out)
        np.savez(bm.os.path.join(bm.OUT, "run_%s.npz" % et), **arr)
        print("%s: RWG %d, flap cell %d | tau %s | eps(Nb)/tau-1 max %.1e | port tau %s  [%.0f s, %.1f GB]"
              % (et, out["RWG_B"], out["flap_cell"], " ".join("%.4e" % v for v in out["tau"]), np.abs(out["eps_Nb"] / np.maximum(out["tau"], 1e-300) - 1).max(),
                 " ".join("%.4e" % v for v in out["tau_port"]), out["elapsed_s"], out["memory_GB"]), flush=True)
        del B


def inplane(level):
    frm = geo.Frame()
    A = bm.build_A(frm, level)
    cm = bm.cm_A(A, rhi, ehi)
    kq = A["kq"]
    res = dict(level=level, N_max=cm["N_max"], N_a=cm["N_a"], N_b=cm["N_b"], date=time.strftime("%F %T"), case={})
    arr = {}

    def writeout(name, out, ar):
        res["case"][name] = out
        for k, v in ar.items():
            arr["%s_%s" % (name, k)] = v
        bm.jsave("inplane_d%d.json" % level, res)
        np.savez(bm.os.path.join(bm.OUT, "inplane_d%d.npz" % level), **arr)
        print("%s: RWG_B %d | tau max %.1e | eps(Na) max %.3e, eps(Nb) max %.3e, eps(Nmax) max %.3e" % (name, out["RWG_B"], np.max(out["tau"]), np.max(out["eps_Na"]), np.max(out["eps_Nb"]), np.max(out["eps_Nmax"])), flush=True)

    # D1: in-plane extension along the edge E4
    for D in (0.02, 0.05, 0.1):
        B = bm.flapped(A, D, 0.0)
        out, ar = meas(A, cm, B, extra=dict(Delta=D, defn="A + in-plane strip along E4 (Omega_B is NOT a subset of Omega_A)"))
        writeout("D1_extension_D%g" % D, out, ar); del B
    # D2: hole filled
    V2, T2 = geo.hole_fill(frm, A["mesh"].V, A["mesh"].T)
    B = bm.build_inner_ice(A, V2, T2, lbl="B with the hole filled")
    out, ar = meas(A, cm, B, extra=dict(defn="A + hole fill (added area %.4f lambda^2)" % abs(geo.area(frm.H))))
    writeout("D2_hole_filled", out, ar); del B
    # D3: structure B of the prior work (a subset; independent mesh)
    Vb, Tb = geo.mesh_polygon(frm.B)
    BM = bm.build(Vb, Tb, kq, lbl="prior B (independent mesh)")
    out, ar = meas(A, cm, BM, extra=dict(defn="prior work, Fig. 3(b): B, a subset of A; independent mesh", area=float(BM["mesh"].area.sum())))
    writeout("D3_prior_B", out, ar)
    # D4: reverse direction: basis = modes of the prior B, scatterer = A (superset)
    cmB = bm.cm_A(BM, rhi, ehi)
    out, ar = meas(BM, cmB, A, extra=dict(defn="REVERSE: basis = modes of the prior B, scatterer A (Omega_scatterer is a superset of Omega_basis)"))
    writeout("D4_inv", out, ar)


if __name__ == "__main__":
    if sys.argv[1] == "flap":
        level = int(sys.argv[2]); ell = None if sys.argv[3] == "full" else float(sys.argv[3]); gam = float(sys.argv[4])
        flap(level, ell, gam, [float(x) for x in sys.argv[5].split(",")], float(sys.argv[6]) if len(sys.argv) > 6 else 1.0)
    else:
        inplane(int(sys.argv[2]))
