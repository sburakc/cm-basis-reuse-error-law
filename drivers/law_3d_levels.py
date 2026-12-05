# -*- coding: utf-8 -*-
"""law_3d_levels.py — G7: mesh consistency of the law (SA-T).  FLAT PLATE solutions only; the structure with the flap is not built.
The measured floor was extrapolated in the Richardson family (h_e = 0.01 / 0.005 / 0.0025: levels 21 / 1 / 22) while the law came from the level-1 flat plate.
This script produces the law on the same three levels.  Extra: law with U3 (second edge coefficient, Delta^{5/2} term) set to zero ("LAW_U1") -> which coefficient is mesh sensitive.
For the denominator, ||F_A'||^2/||F_A||^2 (ratio of the extended plate; insensitive to the mesh) is read from g1_prereg_3d_L*_d1.json (not solved again).
Extra 2 ("LAW_P"): the edge coefficients are read in a FIXED PHYSICAL WINDOW (all cell boundaries between the depths WIN[0]..WIN[1] lambda, second-degree
fit).  On level 1 this window is THE SAME as the preregistered rule (2..6 cells: 0.0125..0.104 lambda); on the coarse / fine meshes the rule moves with the cell count, so
U3 (the slope) drifted like 1/h with the mesh (G7 finding).
Usage: python drivers/law_3d_levels.py Lx Ly level1,level2,...     Output: results/g7_law_L<Lx>x<Ly>.json (cumulative)"""
import json, os, sys, time, resource
import numpy as np, scipy.linalg as sla
K = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(K, "..", "src"))
OUT = os.path.join(K, "..", "results")
os.makedirs(OUT, exist_ok=True)
DEL = [0.02, 0.035, 0.05, 0.07, 0.1]
WIN = (0.012, 0.125)
WIN2 = (0.02, 0.135)      # similar depths on all three levels (0.02..0.13 lambda): pure mesh-convergence test


def run(Lx, Ly, levels):
    import law_3d as t
    from law_3d import ex3d, rw, sa3t
    import meshes_3d
    meshes_3d.LEVEL[21] = dict(h_e=0.01, ny1=40, h_far=0.03, h_max=0.085, g=1.5)
    meshes_3d.LEVEL[22] = dict(h_e=0.0025, ny1=40, h_far=0.03, h_max=0.085, g=1.5)
    name = os.path.join(OUT, "g7_law_L%gx%g.json" % (Lx, Ly)); out = json.load(open(name)) if os.path.exists(name) else {}
    kay = json.load(open(os.path.join(K, "..", "data", "studies", "results", "g1_prereg_3d_L%gx%g_d1.json" % (Lx, Ly))))["table"]
    rhi, ehi = ex3d.excitation_list()
    for level in levels:
        t0 = time.time()
        A = ex3d.build_A(Lx, Ly, level, log=print); luA = sla.lu_factor(A["Z"])
        fnl = sa3t.functional_q(A)
        fnl1 = (fnl[0], fnl[1], 0 * fnl[2], 0 * fnl[3], fnl[4], fnl[5])
        dd = np.cumsum(np.diff(A["xn"])[::-1])
        mP = tuple(int(m) for m in range(1, len(dd) + 1) if WIN[0] <= dd[m - 1] <= WIN[1])
        fnlP = sa3t.functional_q(A, m_list=mP)
        mP2 = tuple(int(m) for m in range(1, len(dd) + 1) if WIN2[0] <= dd[m - 1] <= WIN2[1]); fnlP2 = sa3t.functional_q(A, m_list=mP2)
        rec = dict(level=level, h_e=meshes_3d.LEVEL[level]["h_e"], RWG=A["mesh"].N, Delta=DEL, LAW={}, LAW_U1={}, LAW_P={}, LAW_P2={}, SA3_P2={}, record_d1_LAW={}, window2=list(WIN2), window2_depth=[float(dd[m - 1]) for m in mP2],
                   rule_depth=[float(dd[m - 1]) for m in (2, 3, 4, 5, 6)], window=list(WIN), window_m=list(mP), window_depth=[float(dd[m - 1]) for m in mP])
        print("   rule depths (2..6 cell):", np.round(rec["rule_depth"], 4), " window m:", mP, np.round(rec["window_depth"], 4), flush=True)
        for D in DEL:
            ext = np.array(kay["g90_D%g" % D]["nAext_over_nA"])
            for lname, i in (("LAW", fnl), ("LAW_U1", fnl1), ("LAW_P", fnlP), ("LAW_P2", fnlP2)):
                r = t.sa_T(A, D, 0.5, rhi, ehi, i, luA)
                nB = r["nA"] * ext + r["crossed"] + r["n2"] + r["n1"]
                rec[lname]["%g" % D] = dict(tau=list(np.sqrt((r["n1"] + r["n2"]) / nB)), error_norm=list(np.sqrt(r["n1"] + r["n2"])), nA=list(r["nA"]), nB=list(nB))
            r = t.sa_T(A, D, 0.5, rhi, ehi, fnlP2, luA, correct=False)      # without the K-matrix factors (same definition as "SA3" of the 3-D preregistration), fixed window
            rec["SA3_P2"]["%g" % D] = dict(tau=list(np.sqrt((r["n1"] + r["n2"]) / r["nA"])))
            rec["record_d1_LAW"]["%g" % D] = kay["g90_D%g" % D]["LAW"]["tau"]
            print("L=%g d%d D=%g tau_LAW: %s | P2: %s" % (Lx, level, D, " ".join("%.5e" % v for v in rec["LAW"]["%g" % D]["tau"]), " ".join("%.5e" % v for v in rec["LAW_P2"]["%g" % D]["tau"])), flush=True)
        rec["elapsed_s"] = time.time() - t0; rec["memory_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
        out["d%d" % level] = rec
        json.dump(out, open(name, "w"), indent=1, default=float)
        print("L=%g d%d done: RWG %d, %.0f s, %.1f GB" % (Lx, level, A["mesh"].N, rec["elapsed_s"], rec["memory_GB"]), flush=True)
        del A, luA, fnl, fnl1, fnlP, fnlP2


if __name__ == "__main__":
    run(float(sys.argv[1]), float(sys.argv[2]), [int(x) for x in sys.argv[3].split(",")])
