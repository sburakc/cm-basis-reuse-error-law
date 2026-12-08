# -*- coding: utf-8 -*-
"""quick_test.py — two short checks, a few seconds on a laptop.

Part 1, the 2-D error law against the 2-D method of moments (MoM).
Case: TM polarization, strip of width w = 2 (lengths in wavelengths), flap angle p = 0.5 (gamma = 90 degrees), flap lengths
Delta = 0.02 and 0.05, normal incidence (theta_i = 0).  For each case the script computes
  1. the MoM floor: the relative error of the reused characteristic-mode basis of the strip on the strip with the flap
     (same mesh and discretization as drivers/floor_2d.py);
  2. the closed-form law (src/closed_form_2d.py): leading order and with the (k Delta)^{1/2} correction;
  3. the semi-analytic T-matrix law (drivers/law_2d_predict.py): second-order and full levels;
and compares 1 and 3 with the values stored in data/studies/results/g1_comparison_2d.json.

Part 2, the polygon test (published polygon; no solver run).
From the stored files in data/polygon/results/ and the vertices in src/polygon_geometry.py, the script recomputes the numbers of the
polygon test that tables/make_tables.py writes as fixed values, and the nine ranges of Table 1 of the manuscript, and compares them
with the printed values.

    python quick_test.py            # both parts
    python quick_test.py 2d         # part 1 only
    python quick_test.py polygon    # part 2 only

Exit code 0 if part 1 agrees with the stored values within a relative 1e-6 and every number of part 2 equals the printed value.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "src"))
sys.path.insert(0, os.path.join(HERE, "drivers"))
import numpy as np                 # noqa: E402

POL, W, P, TH = "TM", 2.0, 0.5, 0.0
DELTAS = (0.02, 0.05)
TOL = 1e-6

# Table 1 of the manuscript: range of the ratio law / measured floor over the six plane waves (mesh value), three sizes of the polygon
TABLE1 = {"full_s0.75": ("1.52", ("0.995--1.013", "0.990--1.028", "0.976--1.054")),
          "full_s1": ("2.03", ("0.988--1.019", "0.972--1.035", "0.942--1.081")),
          "full_s1.5": ("3.05", ("0.997--1.007", "0.986--1.015", "0.961--1.043"))}


def mom_floor(e, M, w, p, D, th, hmax=1 / 200, hminf=1e-4, r=1.2):
    """MoM floor ||b - Pi T_B Pi alpha|| / ||b|| (as in drivers/floor_2d.py, case())."""
    a = w / 2
    verts = [(-a, 0), (a, 0), (a + D * np.cos(np.pi * p), D * np.sin(np.pi * p))]
    B = e.BodyTM(e.Mesh(verts, hmax, hminf * D, r), M)
    E, _ = e.parity_embeddings(M)                       # TM: the pattern space of the strip is the even space
    al = e.alpha_plane(np.pi / 2 - np.deg2rad(th), M)
    b = B.T_apply(al)
    bA = E @ (E.T @ B.T_apply(E @ (E.T @ al)))
    return float(np.linalg.norm(b - bA) / np.linalg.norm(b)), B.N


def check_2d():
    import em2d as e                   # noqa: E402
    import closed_form_2d as cf2d      # noqa: E402
    import law_2d_predict as lp        # noqa: E402
    M = lp.M
    t0 = time.time()
    stored = json.load(open(os.path.join(HERE, "data", "studies", "results", "g1_comparison_2d.json")))
    S = lp.strip(POL, W)                                # strip alone: edge-wave coefficients and ||F_A||
    print("Part 1: 2-D law against the 2-D MoM")
    print("strip w = %g: N = %d, %d cells in the edge fit, fit residual %.1e  [%.0f s]" % (W, S["N"], S["nsel"], S["residual"], time.time() - t0))
    worst = 0.0
    print()
    print("%-7s %-12s %-12s %-12s %-12s %-12s %-12s" % ("Delta", "MoM", "closed_1", "closed_2", "TM_second", "TM_full", "full/MoM-1"))
    for D in DELTAS:
        kD, kw = e.K0 * D, e.K0 * W
        mom, N = mom_floor(e, M, W, P, D, TH)
        c1 = float(cf2d.floor_closed(POL, np.deg2rad(TH), kD, kw, P, order=1))
        c2 = float(cf2d.floor_closed(POL, np.deg2rad(TH), kD, kw, P, order=2))
        sec, _ = lp.pred(POL, P, D, TH, S, W, "second")
        helm = lp.g.helmholtz_d2(P, kD)["ratio"]            # TM sign, as in drivers/law_2d_predict.py
        full, _ = lp.pred(POL, P, D, TH, S, W, "static", helm=helm)
        print("%-7g %-12.6e %-12.6e %-12.6e %-12.6e %-12.6e %+.4f" % (D, mom, c1, c2, sec, full, full / mom - 1))
        ref = [s for s in stored if s["pol"] == POL and s["w"] == W and abs(s["p"] - P) < 1e-9 and s["D"] == D and s["theta"] == TH][0]
        for name, new, old in (("MoM floor", mom, ref["mom"]), ("law, second", sec, ref["second"]), ("law, full", full, ref["full"])):
            d = abs(new / old - 1)
            worst = max(worst, d)
            print("    %-12s recomputed %.12e   stored %.12e   relative difference %.1e" % (name, new, old, d))
        print("    MoM unknowns N = %d, Helmholtz ratio %.4e" % (N, helm))
    ok = worst < TOL
    print()
    print("Part 1: largest relative difference from the stored values: %.1e  ->  %s  [%.0f s]" % (worst, "PASS" if ok else "FAIL", time.time() - t0))
    return ok


def check_polygon():
    import polygon_geometry as pg      # noqa: E402  (numpy only; gmsh is imported only by the mesh generator)
    t0 = time.time()
    R = os.path.join(HERE, "data", "polygon", "results")

    def J(f):
        return json.load(open(os.path.join(R, f)))
    rows = []                                           # (quantity, recomputed, printed in the manuscript)
    V = pg.A_OUTER
    rows.append(("largest extent of the polygon A / lambda", "%.2f" % max(np.linalg.norm(a - b) for a in V for b in V), "2.03"))
    rows.append(("flap edge E4 = |P5 - P4| / lambda", "%.2f" % np.linalg.norm(V[4] - V[3]), "1.25"))
    tmax = max(v["tau_max"] for v in J("inplane_summary.json").values())
    rows.append(("in-plane changes: largest floor below 2e-16", "yes" if tmax <= 2e-16 else "no (%.1e)" % tmax, "yes"))
    # decisions of the law (preregistered rule, no margin): two tolerances, plane waves and ports, the six sets of cases
    n = good = 0
    other = []
    for label, v in J("decision_summary.json").items():
        if label == "TOTAL":
            continue
        for key, r in v["decision"].items():
            if not key.endswith("_g0"):
                continue
            tol = float(key.split("_")[1])
            wrong = r["false_accept"] + r["false_ret"]
            n += r["total"]
            good += r["total"] - len(wrong)
            other += [x[3] / tol - 1 for x in wrong]    # x = (Delta, excitation, law, measured floor)
    rows.append(("decisions of the law that agree with the full solution", "%d of %d" % (good, n), "781 of 792"))
    rows.append(("other decisions: measured floor / tolerance - 1", "%+.0f%% ... %+.0f%%" % (100 * min(other), 100 * max(other)), "-11% ... +5%"))
    rows.append(("same: largest |floor / tolerance - 1|, percent rounded up", "%d" % math.ceil(100 * max(abs(x) for x in other)), "11"))
    summ = J("summary_table.json")
    part = max(100 * summ[b][D]["max"] for b in summ if b.startswith("ell") for D in summ[b] if float(D[1:]) <= 0.05 + 1e-12)
    rows.append(("flap along a part of the edge, Delta <= 0.05 lambda: largest deviation, percent", "%.1f" % part, "9.1"))
    basis = max(b["floor"][k]["eps_full_over_tau_minus1_max"][D] for b in (J("b1_summary_d1.json"), J("b1_summary_d22.json"))
                for k in ("ZSVD", "ZSVDa", "RAD") for D in b["floor"][k]["eps_full_over_tau_minus1_max"])
    rows.append(("three additional current bases, two meshes: largest |eps_full / tau - 1|", "%.1e" % basis, "4.2e-09"))
    cost = J("cost_law_d1.json")["case"]
    q = [(c["B_fill_s"] + c["B_solve_floor_s"]) / c["law_s"] for c in cost.values()]
    rows.append(("time of the law / time of one full solution (rounded to tens)", "1/%d ... 1/%d" % (10 * math.floor(max(q) / 10), 10 * math.floor(min(q) / 10)), "1/360 ... 1/140"))
    ratio = max(c["noext_over_withext_minus1_max"] for c in cost.values())
    rows.append(("prediction without the denominator ratio: largest rise, percent rounded up", "%.1f" % (math.ceil(1000 * ratio) / 10), "2.5"))
    ext = max(np.linalg.norm(a - b) for a in V for b in V)
    for label, (size, printed) in TABLE1.items():
        scale = float(label.split("_s")[1])
        rows.append(("Table 1, largest extent of the polygon at scale %g / lambda" % scale, "%.2f" % (scale * ext), size))
        for D, pr in zip(("D0.02", "D0.05", "D0.1"), printed):
            Rv = summ[label][D]["R"]
            rows.append(("Table 1, largest extent %s lambda, Delta = %s lambda" % (size, D[1:]), "%.3f--%.3f" % (min(Rv), max(Rv)), pr))
    print("Part 2: polygon test, numbers of the manuscript recomputed from data/polygon/results/")
    print()
    print("%-86s %-18s %-18s %s" % ("quantity", "recomputed", "manuscript", ""))
    bad = 0
    for name, new, old in rows:
        ok = new == old
        bad += not ok
        print("%-86s %-18s %-18s %s" % (name, new, old, "ok" if ok else "DIFFERENT"))
    print()
    print("Part 2: %d of %d numbers equal the printed values  ->  %s  [%.1f s]" % (len(rows) - bad, len(rows), "PASS" if not bad else "FAIL", time.time() - t0))
    return not bad


def main():
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    oks = []
    if what in ("all", "2d"):
        oks.append(check_2d())
        print()
    if what in ("all", "polygon"):
        oks.append(check_polygon())
    if not oks:
        raise SystemExit("usage: python quick_test.py [2d | polygon]")
    print()
    print("quick test: %s" % ("PASS" if all(oks) else "FAIL"))
    sys.exit(0 if all(oks) else 1)


if __name__ == "__main__":
    main()
