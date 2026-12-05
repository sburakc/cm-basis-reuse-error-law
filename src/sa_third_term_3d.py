# -*- coding: utf-8 -*-
"""sa_third_term_3d.py — POST-HOC (NOT preregistered) check: the third term (Delta^{5/2}).
The second Meixner term of the edge field (density ~ 3 U3 d^{1/2};  g(d) = U1 + U3 d) produces on the flap the z-moment
    m3(p) Delta^{5/2} U3,   m3(p) = (6 pi p / 5)(1 - p^2)(9 p^2 - 1) / D_p^{5/2}
(same conformal map; derivation in the paper).  m3 changes sign at p = 1/3.
This script: (i) checks m1, m2, m3 against the numerical expansion of the map; (ii) builds the SA3 = SA2 + third-term prediction
from the flat-plate solution alone; (iii) compares with the stored runs (tau and the error pattern).
Usage: python sa_third_term_3d.py Lx Ly level
Output: results/sa3_posthoc_L<Lx>x<Ly>_d<level>.json
"""
import json, os, sys, time
import numpy as np
import scipy.linalg as sla
import mpmath as mp
sys.path.insert(0, os.path.dirname(__file__))
import rwg3d as rw, experiment_3d as ex3d, theory_3d as th3d

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(OUT, exist_ok=True)
K0 = rw.K0


def m3p(p):
    return (6 * np.pi * p / 5) * (1 - p * p) * (9 * p * p - 1) / th3d.D_p(p) ** 2.5


def transform_check(p):
    """w = -kappa (t+1)^{1-p} (t-1)^{1+p}, t = T + p;  omega = -w/kappa.  The dipole coefficients are extracted numerically
    (Richardson) from the expansion at infinity of the Im P(T) solutions.  Returns: m1, m2, m3 (with kappa = Delta/D_p, Delta = 1)."""
    mp.mp.dps = 60
    p = mp.mpf(p); b = 1 - p * p; c = mp.mpf(4) * p / 3 * (1 - p * p)
    kap = 1 / ((1 - p) ** (1 - p) * (1 + p) ** (1 + p))
    om = lambda T: (T + p + 1) ** (1 - p) * (T + p - 1) ** (1 + p)

    def coef(F, exponent_start):
        # F(T) = sum_k a_k omega^{(exponent_start - k)/2};  coefficient of omega^{-1}: successive subtraction + Richardson
        Ts = [mp.mpf(2) ** n * mp.mpc(0, 1) for n in range(8, 20)]
        vals = [F(T) for T in Ts]; oms = [om(T) for T in Ts]
        a = []
        k = 0
        rem = vals
        while (exponent_start - k) / 2.0 >= -1 - 1e-9:
            exponent = mp.mpf(exponent_start - k) / 2
            q = [r / (o ** exponent) for r, o in zip(rem, oms)]
            # q = a_k + O(omega^{-1/2}) -> Richardson (omega^{-1/2} at successive points in the ratio 1/2)
            tab = q[:]
            for j in range(1, 9):
                tab = [(2 ** j * tab[i + 1] - tab[i]) / (2 ** j - 1) for i in range(len(tab) - 1)]
            ak = tab[-1]
            a.append(ak)
            rem = [r - ak * o ** exponent for r, o in zip(rem, oms)]
            k += 1
        return a  # a[k] ~ coefficient of omega^{(exponent_start-k)/2}

    # branch of omega^{1/2}: T ~ omega^{1/2} (upper half-plane)
    a1 = coef(lambda T: T, 1)                       # omega^{1/2}, omega^0, omega^{-1/2}, omega^{-1}
    a2 = coef(lambda T: T * T, 2)
    a3 = coef(lambda T: T ** 3 - mp.mpf(3) / 2 * b * T, 3)
    # U_n = kappa^{n/2} Im(P_n) (n=1,3), U_2 = -kappa Im(T^2);  dipole: -(m/2pi) sin(theta)/rho,  Im(omega^{-1}) = +kappa sin/rho
    m1 = -2 * mp.pi * kap ** (mp.mpf(1) / 2) * a1[3].real * kap
    m2 = -2 * mp.pi * (-kap) * a2[4].real * kap
    m3 = -2 * mp.pi * kap ** (mp.mpf(3) / 2) * a3[5].real * kap
    return float(m1), float(m2), float(m3), [complex(x) for x in a3]


def functional_q(A, m_list=(2, 3, 4, 5, 6), deg=2):
    LJ, LQ, yc, hy, raw = ex3d.edge_functional(A, m_list=m_list)
    dm = raw["dm"]
    W = np.linalg.pinv(np.stack([dm ** q for q in range(deg + 1)], 1))
    return (np.einsum("m,mjn->jn", W[0], raw["LJm"]), np.einsum("m,mjn->jn", W[0], raw["LQm"]),
            np.einsum("m,mjn->jn", W[1], raw["LJm"]), np.einsum("m,mjn->jn", W[1], raw["LQm"]), yc, hy)


def sa3(A, Delta, p, rhi, ehi, fnl, luA, ordr=3):
    """ordr = 1: only Delta^{3/2};  2: + Delta^2;  3: + Delta^{5/2}."""
    LJ1, LQ1, LJ3, LQ3, yc, hy = fnl
    kq, S = A["kq"], A["S"]; a = A["xn"][-1]
    c1 = 2 * np.pi * th3d.Qp(p) * Delta ** 1.5
    c2 = 4 * th3d.q2p(p) * Delta ** 2 if ordr >= 2 else 0.0
    c3 = m3p(p) * Delta ** 2.5 if ordr >= 3 else 0.0
    LJ = c1 * LJ1 + c3 * LJ3; LQ = c1 * LQ1 + c3 * LQ3
    VA = rw.V_plane(A["mesh"], rhi, ehi); IA = sla.lu_solve(luA, VA); FA = S @ IA
    phasej = np.exp(1j * K0 * (rhi[None, :, 0] * a + rhi[None, :, 1] * yc[:, None])) * np.sinc(rhi[None, :, 1] * hy[:, None])
    Hx = -np.cross(rhi, ehi)[:, 0] / rw.ETA; Ez = ehi[:, 2]
    M1 = LJ @ IA + c2 * Hx[None, :] * phasej
    Ip = LQ @ IA + 1j * (K0 / rw.ETA) * c2 * Ez[None, :] * phasej
    F1 = ex3d.pile(th3d.line_far(kq["rh"], a, yc, hy, M1.T, Ip.T), kq)
    g1 = np.einsum("mx,mx->m", ehi, np.cross(rhi, np.array([1.0, 0, 0]))); g2 = ehi[:, 2]
    pref = -(1j * K0 * rw.ETA / (4 * np.pi))
    V2 = LJ.T @ (pref * 1j * K0 * g1[None, :] * phasej * hy[:, None]) + LQ.T @ (pref * g2[None, :] * phasej * hy[:, None])
    cc = K0 * np.sqrt(rw.ETA) / (4 * np.pi)
    F2 = (1j / (cc * np.sqrt(rw.ETA))) * (S @ sla.lu_solve(luA, V2))
    n1 = np.linalg.norm(F1, axis=0) ** 2; n2 = np.linalg.norm(F2, axis=0) ** 2; nA = np.linalg.norm(FA, axis=0) ** 2
    return dict(tau=np.sqrt((n1 + n2) / nA), F1=F1, F2=F2, nA=nA)


if __name__ == "__main__":
    Lx, Ly, level = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    out = {"date": time.strftime("%F %T"), "not": "POST-HOC check; not preregistered", "transform": {}}
    for p in (0.5, 0.25, 0.1):
        m1, m2, m3, _ = transform_check(p)
        out["transform"]["p=%g" % p] = dict(m1_numeric=m1, m1_formula=2 * np.pi * th3d.Qp(p), m2_numeric=m2, m2_formula=4 * th3d.q2p(p), m3_numeric=m3, m3_formula=m3p(p))
        print("p=%g: m1 %.8f (formula %.8f)  m2 %.8f (formula %.8f)  m3 %.8f (formula %.8f)" % (p, m1, 2 * np.pi * th3d.Qp(p), m2, 4 * th3d.q2p(p), m3, m3p(p)))
    rhi, ehi = ex3d.excitation_list()
    A = ex3d.build_A(Lx, Ly, level, log=lambda *a: None)
    luA = sla.lu_factor(A["Z"]); kq = A["kq"]
    fnl = functional_q(A)
    fnl_b = functional_q(A, m_list=(2, 3, 4, 5, 6, 7), deg=2)
    out["table"] = {}
    for gam in (90.0, 45.0):
        for De in (0.01, 0.02, 0.035, 0.05, 0.07, 0.1, 0.2):
            f = os.path.join(OUT, "run_L%gx%g_d%d_g%g_D%g" % (Lx, Ly, level, gam, De))
            if not os.path.exists(f + ".json"):
                continue
            j = json.load(open(f + ".json")); z = np.load(f + ".npz")
            e = z["e"]; e2 = rw.mirror_even(e, kq); e1 = e - e2
            t = np.array(j["tau"]); nFB = np.sqrt(np.array(j["normFB2"]))
            rec = {"tau": list(t)}
            for ordr in (1, 2, 3):
                r = sa3(A, De, gam / 180.0, rhi, ehi, fnl, luA, ordr=ordr)
                rec["ratio_SA%d" % ordr] = list(t * nFB / np.sqrt(r["nA"]) / r["tau"])
                rec["shape1_SA%d" % ordr] = list(np.linalg.norm(e1 - r["F1"], axis=0) / np.linalg.norm(e1, axis=0))
                with np.errstate(divide="ignore", invalid="ignore"):
                    rec["shape2_SA%d" % ordr] = list(np.linalg.norm(e2 - r["F2"], axis=0) / np.maximum(np.linalg.norm(e2, axis=0), 1e-300))
            rb = sa3(A, De, gam / 180.0, rhi, ehi, fnl_b, luA, ordr=3)
            rec["ratio_SA3_fit_m2_7"] = list(t * nFB / np.sqrt(rb["nA"]) / rb["tau"])
            out["table"]["g%g_D%g" % (gam, De)] = rec
            print("gamma=%g Delta=%g" % (gam, De))
            for ordr in (1, 2, 3):
                print("   tau/SA%d:" % ordr, " ".join("%.3f" % v for v in rec["ratio_SA%d" % ordr]), "  pattern difference k1:", " ".join("%.3f" % v for v in rec["shape1_SA%d" % ordr]),
                      " k2:", " ".join("%.3f" % v for v in rec["shape2_SA%d" % ordr]))
            print("   tau/SA3 (fit m=2..7):", " ".join("%.3f" % v for v in rec["ratio_SA3_fit_m2_7"]), flush=True)
    json.dump(out, open(os.path.join(OUT, "sa3_posthoc_L%gx%g_d%d.json" % (Lx, Ly, level)), "w"), indent=1, default=float)
