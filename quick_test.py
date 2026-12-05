# -*- coding: utf-8 -*-
"""quick_test.py — a short check of the 2-D error law against the 2-D method of moments (MoM), a few seconds on a laptop.

Case: TM polarization, strip of width w = 2 (lengths in wavelengths), flap angle p = 0.5 (gamma = 90 degrees), flap lengths
Delta = 0.02 and 0.05, normal incidence (theta_i = 0).  For each case the script computes
  1. the MoM floor: the relative error of the reused characteristic-mode basis of the strip on the strip with the flap
     (same mesh and discretization as drivers/floor_2d.py);
  2. the closed-form law (src/closed_form_2d.py): leading order and with the (k Delta)^{1/2} correction;
  3. the semi-analytic T-matrix law (drivers/law_2d_predict.py): second-order and full levels;
and compares 1 and 3 with the values stored in data/studies/results/g1_comparison_2d.json.

    python quick_test.py

Exit code 0 if the recomputed MoM floor and the recomputed law agree with the stored values within a relative 1e-6.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "src"))
sys.path.insert(0, os.path.join(HERE, "drivers"))
import numpy as np                 # noqa: E402
import em2d as e                   # noqa: E402
import closed_form_2d as cf2d      # noqa: E402
import law_2d_predict as lp        # noqa: E402

POL, W, P, TH = "TM", 2.0, 0.5, 0.0
DELTAS = (0.02, 0.05)
TOL = 1e-6
M = lp.M


def mom_floor(w, p, D, th, hmax=1 / 200, hminf=1e-4, r=1.2):
    """MoM floor ||b - Pi T_B Pi alpha|| / ||b|| (as in drivers/floor_2d.py, case())."""
    a = w / 2
    verts = [(-a, 0), (a, 0), (a + D * np.cos(np.pi * p), D * np.sin(np.pi * p))]
    B = e.BodyTM(e.Mesh(verts, hmax, hminf * D, r), M)
    E, _ = e.parity_embeddings(M)                       # TM: the pattern space of the strip is the even space
    al = e.alpha_plane(np.pi / 2 - np.deg2rad(th), M)
    b = B.T_apply(al)
    bA = E @ (E.T @ B.T_apply(E @ (E.T @ al)))
    return float(np.linalg.norm(b - bA) / np.linalg.norm(b)), B.N


def main():
    t0 = time.time()
    stored = json.load(open(os.path.join(HERE, "data", "studies", "results", "g1_comparison_2d.json")))
    S = lp.strip(POL, W)                                # strip alone: edge-wave coefficients and ||F_A||
    print("strip w = %g: N = %d, %d cells in the edge fit, fit residual %.1e  [%.0f s]" % (W, S["N"], S["nsel"], S["residual"], time.time() - t0))
    worst = 0.0
    print()
    print("%-7s %-12s %-12s %-12s %-12s %-12s %-12s" % ("Delta", "MoM", "closed_1", "closed_2", "TM_second", "TM_full", "full/MoM-1"))
    for D in DELTAS:
        kD, kw = e.K0 * D, e.K0 * W
        mom, N = mom_floor(W, P, D, TH)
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
    print("largest relative difference from the stored values: %.1e  ->  %s  [%.0f s]" % (worst, "PASS" if ok else "FAIL", time.time() - t0))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
