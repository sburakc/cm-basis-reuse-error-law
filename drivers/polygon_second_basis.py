# -*- coding: utf-8 -*-
"""polygon_second_basis.py — Task 6 (B1): the same floor in a second basis.  Definition in preregistration/polygon.md, PR-5:
  current basis {u_n} on A; Q_N = orthonormal basis of the space spanned by the first N patterns g_n = S_A u_n (numerically dependent directions are dropped: threshold 1e-10 ||S_A||);
  reuse  f_N = Q_N [Q_N^H T_B Q_N^*] Q_N^T alpha,  T_B = S_B Z_B^{-1} S_B^T;  Q_N^T alpha = I'^T V_A  (S_A I' = Q_N).
IMPLEMENTATION NOTE: the first version built Q_N with sequential Gram-Schmidt; it was unstable for nearly dependent patterns.
This version builds the same space from the singular value decomposition of G_N = S_A U_N (left singular vectors with sigma > threshold); same definition, stable method.
Bases: CM (|lambda| increasing), ZSVD (right singular vectors of Z_A; sigma increasing), ZSVDa (sigma decreasing), RAD (eigenvectors of R_A = Re Z_A; eigenvalue decreasing).
Usage: python drivers/polygon_second_basis.py level   ->  results/polygon/b1_d<level>.json (+ .npz curves)"""
import os, sys, time
import numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import polygon_engine as bm                                   # noqa: E402
from polygon_engine import rw, ex3d, geo

rhi, ehi = ex3d.excitation_list()
THRESHOLD = 1e-10


def space(S, Ucur, N, threshold_absval):
    G = S @ Ucur[:, :N]
    Ug, sg, Vgh = sla.svd(G, full_matrices=False, lapack_driver="gesdd")
    r = int((sg > threshold_absval).sum())
    return Ug[:, :r], Ucur[:, :N] @ (Vgh[:r].conj().T / sg[:r][None, :])


def run(level):
    frm = geo.Frame(); A = bm.build_A(frm, level); kq = A["kq"]
    cm = bm.cm_A(A, rhi, ehi)
    S = A["S"]; sS = np.linalg.norm(S, 2); nA = A["mesh"].N
    t0 = time.time()
    Extn, sz, Vzh = sla.svd(A["Z"]); Vz = Vzh.conj().T
    w, E = np.linalg.eigh(A["R"])
    floor = {"CM": cm["Icm"].astype(complex), "ZSVD": Vz[:, ::-1], "ZSVDa": Vz, "RAD": E[:, ::-1].astype(complex)}
    print("bases ready [%.0f s]; sigma(Z) %.2e .. %.2e" % (time.time() - t0, sz[-1], sz[0]), flush=True)
    NL = {"CM": list(range(1, cm["N_max"] + 1))}
    for name in ("ZSVD", "ZSVDa", "RAD"):
        NL[name] = [5, 10, 20, 35, 51, 75, 101, 150, 200, 300, 400, 600, 1000, 1600, 2400, nA]
    VA = rw.V_plane(A["mesh"], rhi, ehi)
    out = dict(level=level, threshold=THRESHOLD, date=time.strftime("%F %T"), excitation=bm.EXCITATIONS_NAME, RWG_A=nA, N_list=NL, rank={}, mirror_odd_share={}, SI_Q={}, case={})
    Bs = {}
    for et, D, gam in (("flap_D0.02", 0.02, 90.0), ("flap_D0.05", 0.05, 90.0), ("flap_D0.1", 0.1, 90.0), ("inplane_D0.05", 0.05, 0.0)):
        nt = max(2, int(round(D / geo.H_E[level]))) if (gam > 0 and D <= 0.03 + 1e-12) else None
        B = bm.flapped(A, D, np.deg2rad(gam), n_uniform=nt)
        kt = bm.floor_plane(B, kq, rhi, ehi)
        luB = sla.lu_factor(B["Z"])
        FB = B["S"] @ sla.lu_solve(luB, rw.V_plane(B["mesh"], rhi, ehi))
        Bs[et] = dict(S=B["S"], lu=luB, FB=FB, nF=np.linalg.norm(FB, axis=0), tau=kt["tau"])
        out["case"][et] = dict(tau=kt["tau"])
        print("%s: tau %s" % (et, " ".join("%.4e" % v for v in kt["tau"])), flush=True)
        del B
    arr = {}
    for name, Three in floor.items():
        eps = {et: [] for et in Bs}; rank = []; odd = []; siq = []
        for N in NL[name]:
            t0 = time.time()
            Q, Ip = space(S, Three, N, THRESHOLD * sS)
            rank.append(Q.shape[1]); odd.append(float(np.linalg.norm(Q - rw.mirror_even(Q, kq)) / np.linalg.norm(Q))); siq.append(float(np.linalg.norm(S @ Ip - Q) / np.sqrt(Q.shape[1])))
            a = Ip.T @ VA
            for et, b in Bs.items():
                W = b["S"].conj().T @ Q
                P = W.conj().T @ sla.lu_solve(b["lu"], W.conj())
                eps[et].append(np.linalg.norm(Q @ (P @ a) - b["FB"], axis=0) / b["nF"])
            if name != "CM":
                print("  %s N=%d: rank %d, mirror-odd share %.1e, ||S I' - Q|| %.1e | flap D=0.05 eps/tau-1: %s  [%.0f s]"
                      % (name, N, rank[-1], odd[-1], siq[-1], " ".join("%+.2e" % v for v in eps["flap_D0.05"][-1] / Bs["flap_D0.05"]["tau"] - 1), time.time() - t0), flush=True)
        out["rank"][name] = rank; out["mirror_odd_share"][name] = odd; out["SI_Q"][name] = siq
        for et, b in Bs.items():
            e = np.array(eps[et]); full = e[-1]
            inner = np.all(np.abs(e / full[None, :] - 1) <= 0.01, axis=1)
            first = int(np.array(NL[name])[np.argmax(np.cumsum(~inner[::-1])[::-1] == 0)]) if inner[-1] else -1
            out["case"][et][name] = dict(eps_full=full, eps_full_over_tau_minus1=full / np.maximum(b["tau"], 1e-300) - 1, N_full=int(NL[name][-1]), rank_full=int(rank[-1]), N_plateau_percent1=first)
            arr["%s_%s_eps" % (et, name)] = e
            print("%s %s: N_full %d (rank %d) | eps_full %s | eps_full/tau-1 %s | N_plateau(%%1) <= %d" % (et, name, NL[name][-1], rank[-1], " ".join("%.4e" % v for v in full), " ".join("%+.1e" % v for v in out["case"][et][name]["eps_full_over_tau_minus1"]), first), flush=True)
        bm.jsave("b1_d%d.json" % level, out)
        np.savez(bm.os.path.join(bm.OUT, "b1_d%d.npz" % level), **arr)


if __name__ == "__main__":
    run(int(sys.argv[1]))
