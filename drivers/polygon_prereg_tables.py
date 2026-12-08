# -*- coding: utf-8 -*-
"""polygon_prereg_tables.py — writes the law tables of the preregistration (appends; the file is not rewritten).  The numbers come only from law_*.json.
The published record is preregistration/polygon.md; this script appends to results/polygon/prereg_tables.md.
Usage: python drivers/polygon_prereg_tables.py <law label: full_s1 | ell0.5_s1 | full_s0.75 ...> <title>"""
import sys, json, os, time, hashlib
import numpy as np
THIS = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(THIS, "..", "results", "polygon"); os.makedirs(OUT, exist_ok=True)    # outputs of the polygon drivers
DATA = os.path.join(THIS, "..", "data", "polygon", "results")                           # the published results
_inp = lambda name: os.path.join(OUT, name) if os.path.exists(os.path.join(OUT, name)) else os.path.join(DATA, name)   # a fresh result first
OK = os.path.join(OUT, "prereg_tables.md")     # the published record: preregistration/polygon.md
MAIN = (0.02, 0.05, 0.1)
TOL = (0.01, 0.03)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def line(name, v, bic="%.3f", carp=100.0):
    return "| %s | %s |" % (name, " | ".join(bic % (carp * x) for x in v))


def writeout(et, title):
    p = _inp("law_%s.json" % et)
    d = json.load(open(p))
    full = d["ell"] is None
    B = "L0" if full else "M"
    secondary = ("L1", "L2") if full else ("Y",)
    U = d["excitation"]; P = d["port"]
    o = []
    o.append("\n## %s\n" % title)
    o.append("Recorded: **%s** (local time). Source: `results/law_%s.json` (written %s; sha256[:16] = `%s`); scripts `drivers/polygon_law.py` `%s`, `src/polygon_engine.py` `%s`, `src/polygon_geometry.py` `%s`."
             % (time.strftime("%Y-%m-%d %H:%M:%S"), et, d["date"], sha(p), sha(os.path.join(THIS, "polygon_law.py")), sha(os.path.join(THIS, "..", "src", "polygon_engine.py")), sha(os.path.join(THIS, "..", "src", "polygon_geometry.py"))))
    o.append("Scale of the structure s = %g; flap y′ ∈ [%.4f, %.4f] (%s); edge length L_e = %.4f λ. Law: solution of the flat structure on level 22 (h_e = 0.0025λ), cell-boundary depths in the window %s; ratio of the denominator A′ from level 1. At the time of this record, the structure with the flap had NOT been solved for this case."
             % (d["scale"], d["flap_interval"][0], d["flap_interval"][1], "full edge" if full else "partial flap, ℓ = %g λ" % d["ell"], d["Le"], ", ".join("%.4f" % x for x in d["window_depth_d22"])))
    o.append("\n**Primary prediction (%s): mode-free floor τ (%%), six plane waves**\n" % B)
    o.append("| Δ/λ | " + " | ".join(U) + " |"); o.append("|---|" + "---|" * len(U))
    for D in d["Delta"]:
        o.append(line("%g" % D, d["table"]["D%g" % D][B + "_d22"]["tau"]))
    o.append("\n**Primary prediction (%s): floor of the port-fed radiation τ_port (%%)**\n" % B)
    o.append("| Δ/λ | " + " | ".join(P) + " |"); o.append("|---|" + "---|" * len(P))
    for D in d["Delta"]:
        o.append(line("%g" % D, d["table"]["D%g" % D][B + "_d22"]["tau_port"]))
    for b in secondary:
        o.append("\n**Secondary form %s: τ (%%) and τ_port (%%), main Δ**\n" % b)
        o.append("| Δ/λ | " + " | ".join(U + P) + " |"); o.append("|---|" + "---|" * (len(U) + len(P)))
        for D in d["Delta"]:
            if any(abs(D - a) < 1e-9 for a in MAIN):
                r = d["table"]["D%g" % D][b + "_d22"]
                o.append(line("%g" % D, list(r["tau"]) + list(r["tau_port"])))
    o.append("\n**Channel split (%s; manuscript Eq. (channels)): odd output ‖f_1‖/‖f_B‖ (channel 1) and even output ‖f_2‖/‖f_B‖ (channel 2), %%; main Δ**\n" % B)
    o.append("| Δ/λ | channel | " + " | ".join(U) + " |"); o.append("|---|---|" + "---|" * len(U))
    for D in MAIN:
        r = d["table"]["D%g" % D][B + "_d22"]
        o.append("| %g | 1 | %s |" % (D, " | ".join("%.3f" % (100 * x) for x in r["k1"])))
        o.append("| %g | 2 | %s |" % (D, " | ".join("%.3f" % (100 * x) for x in r["k2"])))
    o.append("\n**Receiving mode (%s): mirror-odd incidence share of the short-circuit current of a port under a plane wave |I_sc(α) − I_sc(Mα)| / (2|I_sc(α)|), %%; main Δ**\n" % B)
    o.append("| Δ/λ | port | " + " | ".join(U) + " |"); o.append("|---|---|" + "---|" * len(U))
    for D in MAIN:
        al = np.array(d["table"]["D%g" % D][B + "_d22"]["receive"])
        for c, pn in enumerate(P):
            o.append("| %g | %s | %s |" % (D, pn, " | ".join("%.3f" % (100 * x) for x in al[:, c])))
    o.append("\n**Tolerance decision (rule: law < ε_tol → \"keep the basis\" (K), otherwise \"enrich\" (E)); primary form %s**\n" % B)
    o.append("| ε_tol | excitation | " + " | ".join("%g" % D for D in d["Delta"]) + " |"); o.append("|---|---|" + "---|" * len(d["Delta"]))
    for tol in TOL:
        for i, u in enumerate(U):
            o.append("| %g%% | %s | %s |" % (100 * tol, u, " | ".join("K" if d["table"]["D%g" % D][B + "_d22"]["tau"][i] < tol else "E" for D in d["Delta"])))
        for i, u in enumerate(P):
            o.append("| %g%% | %s | %s |" % (100 * tol, u, " | ".join("K" if d["table"]["D%g" % D][B + "_d22"]["tau_port"][i] < tol else "E" for D in d["Delta"])))
    nK = {tol: sum(int(d["table"]["D%g" % D][B + "_d22"]["tau"][i] < tol) for D in d["Delta"] for i in range(len(U))) for tol in TOL}
    o.append("\nPlane-wave decisions, number of K among %d cases: ε_tol = 1%%: %d; ε_tol = 3%%: %d." % (len(d["Delta"]) * len(U), nK[0.01], nK[0.03]))
    # sensitivity
    D = d["Delta"]; T22 = np.array([d["table"]["D%g" % x][B + "_d22"]["tau"] for x in D]); T1 = np.array([d["table"]["D%g" % x][B + "_d1"]["tau"] for x in D])
    Te = np.array([d["table"]["D%g" % x][B + "_d22_ext22"]["tau"] for x in D])
    o.append("Mesh sensitivity of the law itself (for information): level 1 / level 22 − 1 at most %.2f %%; change if the denominator ratio is taken from level 22: at most %.3f %%." % (100 * np.abs(T1 / T22 - 1).max(), 100 * np.abs(Te / T22 - 1).max()))
    if full:
        s = []
        for b in secondary:
            Tb = np.array([d["table"]["D%g" % x][b + "_d22"]["tau"] for x in D])
            s.append("%s/L0 − 1: %+.1f … %+.1f %% (at Δ = 0.1λ: %s)" % (b, 100 * (Tb / T22 - 1).min(), 100 * (Tb / T22 - 1).max(), " ".join("%+.1f" % (100 * v) for v in (Tb / T22 - 1)[-1])))
        o.append("Difference of the secondary forms from the primary form: " + "; ".join(s) + ".")
    else:
        Tb = np.array([d["table"]["D%g" % x]["Y_d22"]["tau"] for x in D])
        o.append("Plain restriction (Y) / tip model (M) − 1: %+.1f … %+.1f %%." % (100 * (Tb / T22 - 1).min(), 100 * (Tb / T22 - 1).max()))
    open(OK, "a").write("\n".join(o) + "\n")
    print("\n".join(o))


if __name__ == "__main__":
    writeout(sys.argv[1], sys.argv[2])
