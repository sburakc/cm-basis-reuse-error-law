# -*- coding: utf-8 -*-
"""polygon_analyse.py — measurement (run_*.json) <-> preregistered law (law_*.json).  Mesh-value rule: preregistration/polygon.md, PR-0 item 4:
  three levels (21/1/22): Richardson (if monotone and the order lies in 0.3..3; otherwise first order 2 t22 - t1, signed); two levels: first order.
Usage: python drivers/polygon_analyse.py <label: full_s1 | ell0.5_s1 | full_s0.75 | ...>      Output: results/polygon/analysis_<label>.json + markdown tables on screen"""
import sys, os, json
import numpy as np
THIS = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(THIS, "..", "results", "polygon"); os.makedirs(OUT, exist_ok=True)    # outputs of the polygon drivers
DATA = os.path.join(THIS, "..", "data", "polygon", "results")                           # the published results
_inp = lambda name: os.path.join(OUT, name) if os.path.exists(os.path.join(OUT, name)) else os.path.join(DATA, name)   # a fresh result first
TOL = (0.01, 0.03)
BAND = {0.02: 0.007, 0.05: 0.018, 0.1: 0.053}


def J(name):
    p = _inp(name)
    return json.load(open(p)) if os.path.exists(p) else None


def mesh_value(t21, t1, t22):
    """Returns: (value, order or nan, method)"""
    t1 = np.asarray(t1, float); t22 = np.asarray(t22, float)
    one = 2 * t22 - t1
    if t21 is None:
        return one, np.full(t1.shape, np.nan), np.array(["first"] * t1.size).reshape(t1.shape)
    t21 = np.asarray(t21, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = (t1 - t21) / (t22 - t1); p = np.log2(r)
        ric = t22 + (t22 - t1) / (r - 1)
    ok = (r > 0) & (p > 0.3) & (p < 3)
    return np.where(ok, ric, one), p, np.where(ok, "Richardson", "first*")


def solve(et):
    kind, scale = et.split("_s")
    Y = J("law_%s.json" % et)
    full_edge = Y["ell"] is None
    Bi = "L0" if full_edge else "M"
    two = ("L1", "L2") if full_edge else ("Y",)
    U = Y["excitation"]; P = Y["port"]
    out = dict(lbl=et, primary=Bi, excitation=U, port=P, Delta=[], case={})
    for D in Y["Delta"]:
        k = {dz: J("run_%s_d%d_g90_D%g.json" % (et, dz, D)) for dz in (21, 1, 22)}
        if k[1] is None or k[22] is None:
            continue
        y = Y["table"]["D%g" % D]
        rec = dict(levels=[dz for dz in (21, 1, 22) if k[dz] is not None], RWG=[k[dz]["RWG_B"] for dz in (21, 1, 22) if k[dz] is not None],
                   flap_cell=[k[dz]["flap_cell"] for dz in (21, 1, 22) if k[dz] is not None])

        def al(keyname):
            return (None if k[21] is None else np.array(k[21][keyname], float)), np.array(k[1][keyname], float), np.array(k[22][keyname], float)

        for name, keyname, yk in (("tau", "tau", "tau"), ("port", "tau_port", "tau_port")):
            t21, t1, t22 = al(keyname)
            v, p, direction = mesh_value(t21, t1, t22)
            yb = np.array(y[Bi + "_d22"][yk])
            rec[name] = dict(d21=t21, d1=t1, d22=t22, mesh_value=v, order=p, method=direction, law=yb, ratio=v / yb, ratio_fine=t22 / yb,
                           **{"law_" + b: np.array(y[b + "_d22"][yk]) for b in two}, **{"ratio_" + b: v / np.array(y[b + "_d22"][yk]) for b in two})
        # channels (measurement: odd output = error_odd / ||F_B||, even output = k_even_odd)
        nF = [None if k[dz] is None else np.sqrt(np.array(k[dz]["normFB2"])) for dz in (21, 1, 22)]
        ht = [None if k[dz] is None else np.array(k[dz]["error_odd"]) / nF[i] for i, dz in enumerate((21, 1, 22))]
        v1, p1, _ = mesh_value(ht[0], ht[1], ht[2]); v2, p2, _ = mesh_value(*al("k_even_odd"))
        k1 = np.array(y[Bi + "_d22"]["k1"]); k2 = np.array(y[Bi + "_d22"]["k2"])
        with np.errstate(divide="ignore", invalid="ignore"):
            rec["channel"] = dict(odd_output=v1, even_output=v2, law_k1=k1, law_k2=k2, ratio1=v1 / k1, ratio2=np.where(k2 > 1e-12, v2 / k2, np.nan),
                                odd_odd_d22=np.array(k[22]["k_odd_odd"]), odd_even_d22=np.array(k[22]["k_odd_even"]))
        # plateau
        rec["plateau"] = {("d%d" % dz): dict(epsNb_over_epsNa_minus1=np.array(k[dz]["eps_Nb"]) / np.array(k[dz]["eps_Na"]) - 1, epsNb_over_tau_minus1=np.array(k[dz]["eps_Nb"]) / np.array(k[dz]["tau"]) - 1,
                                               port_epsNmax_over_tau_minus1=np.array(k[dz]["eps_port_Nmax"]) / np.array(k[dz]["tau_port"]) - 1,
                                               port_epsNa_over_tau=np.array(k[dz]["eps_port_Na"]) / np.array(k[dz]["tau_port"]), N_a=k[dz]["N_a"], N_b=k[dz]["N_b"], N_max=k[dz]["N_max"])
                        for dz in (21, 1, 22) if k[dz] is not None}
        # port: conductance identity, receiving mode
        a21, a1, a22 = al("receive_odd_over_total")
        va, pa, _ = mesh_value(a21, a1, a22)
        law_rx = np.array(y[Bi + "_d22"]["receive"])
        with np.errstate(divide="ignore", invalid="ignore"):
            rec["receive"] = dict(meas=va, d22=a22, law=law_rx, ratio=np.where(law_rx > 1e-9, va / law_rx, np.nan))
        rec["conductance"] = dict(G_error_d22=np.array(k[22]["G_error"]), tau_port_square_d22=np.array(k[22]["tau_port"]) ** 2, Yin_d22=k[22]["Yin"], Yin_d1=k[1]["Yin"])
        out["Delta"].append(D); out["case"]["D%g" % D] = rec
    # tolerance decisions
    dec = {}
    for tol in TOL:
        for name, n in (("tau", len(U)), ("port", len(P))):
            L = np.array([out["case"]["D%g" % D][name]["law"] for D in out["Delta"]]); G = np.array([out["case"]["D%g" % D][name]["mesh_value"] for D in out["Delta"]])
            yk = L < tol; gk = G < tol
            false_accept = [(out["Delta"][i], (U if name == "tau" else P)[j], float(L[i, j]), float(G[i, j])) for i, j in zip(*np.nonzero(yk & ~gk))]
            false_ret = [(out["Delta"][i], (U if name == "tau" else P)[j], float(L[i, j]), float(G[i, j])) for i, j in zip(*np.nonzero(~yk & gk))]
            dec["%s_%g" % (name, tol)] = dict(total=int(L.size), law_K=int(yk.sum()), real_K=int(gk.sum()), correct=int((yk == gk).sum()), false_accept=false_accept, false_ret=false_ret)
    out["decision"] = dec
    json.dump(out, open(os.path.join(OUT, "analysis_%s.json" % et), "w"), indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else float(o))
    return out


def f(v, b="%.3f", c=1.0):
    return " | ".join(b % (c * x) for x in np.asarray(v, float))


def printout(o):
    U, P = o["excitation"], o["port"]
    print("\n### %s — floor: measurement (mesh value) / law (%s)\n" % (o["lbl"], o["primary"]))
    print("| Δ/λ | levels | " + " | ".join(U) + " | " + " | ".join(P) + " |"); print("|---|---|" + "---|" * (len(U) + len(P)))
    for D in o["Delta"]:
        r = o["case"]["D%g" % D]
        print("| %g | %s | %s | %s |" % (D, "/".join(str(x) for x in r["levels"]), f(r["tau"]["ratio"]), f(r["port"]["ratio"])))
    print("\nMeasured mesh value τ (%):\n")
    print("| Δ/λ | " + " | ".join(U) + " | " + " | ".join(P) + " |"); print("|---|" + "---|" * (len(U) + len(P)))
    for D in o["Delta"]:
        r = o["case"]["D%g" % D]
        print("| %g | %s | %s |" % (D, f(r["tau"]["mesh_value"], "%.3f", 100), f(r["port"]["mesh_value"], "%.3f", 100)))
    for b in [k[len("ratio_"):] for k in o["case"]["D%g" % o["Delta"][0]]["tau"] if k.startswith("ratio_") and k != "ratio_fine"]:
        print("\nSecondary form %s: measurement / law\n" % b)
        print("| Δ/λ | " + " | ".join(U) + " | " + " | ".join(P) + " |"); print("|---|" + "---|" * (len(U) + len(P)))
        for D in o["Delta"]:
            r = o["case"]["D%g" % D]
            print("| %g | %s | %s |" % (D, f(r["tau"]["ratio_" + b]), f(r["port"]["ratio_" + b])))
    print("\nMesh: observed order and mesh value / finest level − 1 (%):\n")
    for D in o["Delta"]:
        r = o["case"]["D%g" % D]
        if len(r["levels"]) == 3:
            print("- Δ = %g: order %s | port %s | method %s" % (D, f(r["tau"]["order"], "%.2f").replace(" | ", " "), f(r["port"]["order"], "%.2f").replace(" | ", " "), " ".join(sorted(set(list(r["tau"]["method"]) + list(r["port"]["method"]))))))
        print("  Δ = %g: mesh value/d22 − 1: %s | port %s" % (D, f(np.array(r["tau"]["mesh_value"]) / np.array(r["tau"]["d22"]) - 1, "%+.2f", 100).replace(" | ", " "), f(np.array(r["port"]["mesh_value"]) / np.array(r["port"]["d22"]) - 1, "%+.2f", 100).replace(" | ", " ")))
    print("\nChannels: measurement / law (odd output ↔ channel 1; even output ↔ channel 2) and share of Π_−T_BΠ_− / τ (level 22):\n")
    for D in o["Delta"]:
        r = o["case"]["D%g" % D]["channel"]
        print("- Δ = %g: channel 1 %s | channel 2 %s | odd-odd/τ %s" % (D, f(r["ratio1"]).replace(" | ", " "), f(r["ratio2"]).replace(" | ", " "),
                                                                 f(np.array(r["odd_odd_d22"]) / np.array(o["case"]["D%g" % D]["tau"]["d22"]), "%.4f").replace(" | ", " ")))
    pl = [o["case"]["D%g" % D]["plateau"] for D in o["Delta"]]
    m1 = max(np.abs(np.array(q[d]["epsNb_over_epsNa_minus1"])).max() for q in pl for d in q); m2 = max(np.abs(np.array(q[d]["epsNb_over_tau_minus1"])).max() for q in pl for d in q)
    m3 = max(np.abs(np.array(q[d]["port_epsNmax_over_tau_minus1"])).max() for q in pl for d in q)
    print("\nPlateau: max |ε(N_b)/ε(N_a) − 1| = %.2e; max |ε(N_b)/τ − 1| = %.2e; port max |ε_port(N_max)/τ_port − 1| = %.2e  (all Δ, levels, excitations)" % (m1, m2, m3))
    print("\nKararlar:")
    for kx, v in o["decision"].items():
        print("- %s: total %d, law K %d, actual K %d, correct %d, false accept %d %s, false reject %d %s" % (kx, v["total"], v["law_K"], v["real_K"], v["correct"], len(v["false_accept"]),
              [(a, b, "%.4f" % c, "%.4f" % d) for a, b, c, d in v["false_accept"]], len(v["false_ret"]), [(a, b, "%.4f" % c, "%.4f" % d) for a, b, c, d in v["false_ret"]]))


if __name__ == "__main__":
    for et in sys.argv[1:]:
        printout(solve(et))
