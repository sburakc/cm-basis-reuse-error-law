# -*- coding: utf-8 -*-
"""run_3d.py — runs of the structures B with a flap (or with an in-plane extension).  A json file is saved after each case.
Usage: python drivers/run_3d.py Lx Ly level gamma_degrees Delta1 [Delta2 ...]
Output: results/run_L<Lx>x<Ly>_d<level>_g<gamma>_D<Delta>.json (+ .npz)
"""
import json, os, sys, time
import numpy as np
import scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import rwg3d as rw, experiment_3d as ex3d, theory_3d as th3d

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(OUT, exist_ok=True)
Lx, Ly, level, gam = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
DEL = [float(x) for x in sys.argv[5:]]
rhi, ehi = ex3d.excitation_list()
NAME = [u[0] for u in ex3d.EXCITATIONS]
t00 = time.time()
A = ex3d.build_A(Lx, Ly, level)
kq = A["kq"]
luA = sla.lu_factor(A["Z"])
cm = ex3d.cm_compute(A["Z"], A["S"])
n = len(cm["lam"])
VA = rw.V_plane(A["mesh"], rhi, ehi)
IA = sla.lu_solve(luA, VA); FA = A["S"] @ IA
aA = cm["Icm"].T @ VA
epsA = np.array([np.linalg.norm(cm["Gc"][:, :N] @ (cm["t"][:N, None] * aA[:N]) - FA, axis=0) / np.linalg.norm(FA, axis=0) for N in range(1, n + 1)])
ok = epsA.max(1) <= 1e-4
Na = int(np.argmax(ok)) + 1 if ok.any() else -1
Nb = min(2 * Na, n)
tauA = ex3d.modefree_floor(A, kq, rhi, ehi)["tau"]
print("A ready: N_max=%d N_a=%d N_b=%d  mode-free floor of A itself (must be 0): %.1e" % (n, Na, Nb, tauA.max()), flush=True)
fnl = ex3d.edge_functional(A) if gam > 0 else None

for Delta in DEL:
    t0 = time.time()
    B = ex3d.build_B(A, Delta, np.deg2rad(gam))
    nA = B["nA"]
    kt = ex3d.modefree_floor(B, kq, rhi, ehi)
    ph = ex3d.pABA_error(A, cm, B, rhi, ehi)
    eps = ph["eps"]
    FB = ph["FB"]; nFB = np.linalg.norm(FB, axis=0)
    out = dict(Lx=Lx, Ly=Ly, level=level, gamma_deg=gam, Delta=Delta, date=time.strftime("%F %T"), excitation=NAME,
               RWG_A=nA, RWG_B=B["mesh"].N, flap_cell=len(B["sn"]) - 1, flap_node=list(B["sn"]),
               dReZ_SHS=B["dReZ"], asymmetry=B["asym"], dZAA=B["dZAA"],
               N_max=n, N_a=Na, N_b=Nb, tau=list(kt["tau"]), k_odd_even=list(kt["k_tc"]), k_even_odd=list(kt["k_ct"]), k_odd_odd=list(kt["k_tt"]),
               eps_Na=list(eps[Na - 1]), eps_Nb=list(eps[Nb - 1]), eps_Nmax=list(eps[-1]), eps_N=eps.tolist(), epsA_Na=float(epsA[Na - 1].max()),
               C=list(kt["tau"] * np.sqrt(th3d.K0 * Lx) / (th3d.K0 * Delta) ** 1.5),
               dF_BA=list(np.linalg.norm(FB - FA, axis=0) / np.linalg.norm(FA, axis=0)), normFB2=list(nFB ** 2), normFA2=list(np.linalg.norm(FA, axis=0) ** 2))
    # (d) reference formula with the double-integral R^{BA} (independent of the far-field route) -- N <= 20
    Ud = B["Zp"].real[:, :nA] @ cm["Icm"]
    out["d_U_diff"] = float(np.linalg.norm(Ud[:, :20] - ph["U"][:, :20]) / np.linalg.norm(ph["U"][:, :20]))
    luBp = sla.lu_factor(B["Zp"])
    VB = rw.V_plane(B["mesh"], rhi, ehi)
    FBp = B["S"] @ sla.lu_solve(luBp, VB)
    Pd = Ud[:, :20].T @ sla.lu_solve(luBp, Ud[:, :20].astype(complex))
    epsd = np.array([np.linalg.norm(cm["Gc"][:, :N] @ (Pd[:N, :N] @ aA[:N]) - FBp, axis=0) / np.linalg.norm(FBp, axis=0) for N in range(1, 21)])
    out["d_eps_diff_max"] = float(np.abs(epsd / eps[:20] - 1).max())
    out["d_P_diff"] = float(np.abs(Pd - ph["P"][:20, :20]).max() / np.abs(ph["P"][:20, :20]).max())
    # (d) projection route: the response of B to the "projected incident wave" is computed and its far field is projected explicitly (stacked inner product)
    N20 = 20
    Iproj = np.linalg.solve(B["Z"], ph["U"][:, :N20] @ aA[:N20])
    top = B["S"].real @ Iproj; bot = B["S"].imag @ Iproj
    cproj = cm["Gc"][:, :N20].real.T @ top + cm["Gc"][:, :N20].imag.T @ bot
    Fproj = cm["Gc"][:, :N20] @ cproj
    Fform = cm["Gc"][:, :N20] @ (ph["P"][:N20, :N20] @ aA[:N20])
    out["d_projection_diff"] = float(np.linalg.norm(Fproj - Fform) / np.linalg.norm(Fform))
    # SA pattern comparison (flap only)
    if gam > 0:
        p = gam / 180.0
        sa = ex3d.sa_pred(A, Delta, p, rhi, ehi, fnl=fnl, luA=luA, second=True)
        sa1 = ex3d.sa_pred(A, Delta, p, rhi, ehi, fnl=fnl, luA=luA, second=False)
        e = kt["e"]
        e_even = rw.mirror_even(e, kq); e_odd = e - e_even
        out["tau_SA2"] = list(sa["tau"]); out["tau_SA1"] = list(sa1["tau"])
        out["ratio_measured_SA2"] = list(kt["tau"] * nFB / np.sqrt(sa["nA"]) / sa["tau"])       # with the same denominator (||F_A||)
        out["ratio_tau_SA2"] = list(kt["tau"] / sa["tau"])
        out["channel1_norm_ratio"] = list(np.linalg.norm(e_odd, axis=0) / np.sqrt(sa["n1"]))
        with np.errstate(divide="ignore", invalid="ignore"):
            out["channel2_norm_ratio"] = list(np.where(sa["n2"] > 1e-20, np.linalg.norm(e_even, axis=0) / np.sqrt(np.maximum(sa["n2"], 1e-300)), np.nan))
            out["channel1_shape_diff"] = list(np.linalg.norm(e_odd - sa["F1"], axis=0) / np.linalg.norm(e_odd, axis=0))
            out["channel2_shape_diff"] = list(np.where(sa["n2"] > 1e-20, np.linalg.norm(e_even - sa["F2"], axis=0) / np.maximum(np.linalg.norm(e_even, axis=0), 1e-300), np.nan))
            out["channel1_shape_diff_SA1"] = list(np.linalg.norm(e_odd - sa1["F1"], axis=0) / np.linalg.norm(e_odd, axis=0))
    out["elapsed_s"] = time.time() - t0
    name = os.path.join(OUT, os.environ.get("RUN_PREFIX", "run") + "_L%gx%g_d%d_g%g_D%g" % (Lx, Ly, level, gam, Delta))
    json.dump(out, open(name + ".json", "w"), indent=1, default=float)
    np.savez(name + ".npz", eps=eps, e=kt["e"], FB=FB, lam=cm["lam"])
    print("Delta=%g gamma=%g: RWG %d, dReZ %.1e, dZAA %.1e, elapsed %.1f s" % (Delta, gam, B["mesh"].N, B["dReZ"], B["dZAA"], out["elapsed_s"]))
    print("   tau      :", " ".join("%.4e" % v for v in kt["tau"]))
    print("   eps(N_a) :", " ".join("%.4e" % v for v in eps[Na - 1]), " eps(N_b):", " ".join("%.4e" % v for v in eps[Nb - 1]))
    print("   C        :", " ".join("%.4f" % v for v in out["C"]), "  dF_BA:", " ".join("%.3e" % v for v in out["dF_BA"]))
    print("   (d) U diff %.1e, P diff %.1e, eps diff %.1e, projection route %.1e" % (out["d_U_diff"], out["d_P_diff"], out["d_eps_diff_max"], out["d_projection_diff"]))
    if gam > 0:
        print("   tau/SA2  :", " ".join("%.3f" % v for v in out["ratio_tau_SA2"]), "  channel-1 norm ratio:", " ".join("%.3f" % v for v in out["channel1_norm_ratio"]))
        print("   channel-2 norm ratio:", " ".join("%.3f" % v for v in out["channel2_norm_ratio"]), "  pattern difference k1:", " ".join("%.3f" % v for v in out["channel1_shape_diff"]), " k2:", " ".join("%.3f" % v for v in out["channel2_shape_diff"]))
    sys.stdout.flush()
print("total %.1f s" % (time.time() - t00))
