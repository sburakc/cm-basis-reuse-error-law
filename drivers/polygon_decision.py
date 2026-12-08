# -*- coding: utf-8 -*-
"""polygon_decision.py — Task 5 (tolerance decision): summary over the files analysis_<label>.json.
Rule (preregistration/polygon.md, PR-4): law (primary form) < eps_tol -> "keep the basis", otherwise "enrich".  Actual: measured mesh value < eps_tol.
Addition (POST HOC, not preregistered): rule with a safety margin g,  law (1 + g) < eps_tol;  Delta_max (law <-> measurement; log-log interpolation);  local exponent d ln tau / d ln Delta.
Usage: python drivers/polygon_decision.py label1 label2 ...   ->  results/polygon/decision_summary.json + markdown"""
import sys, os, json
import numpy as np
THIS = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(THIS, "..", "results", "polygon"); os.makedirs(OUT, exist_ok=True)    # outputs of the polygon drivers
DATA = os.path.join(THIS, "..", "data", "polygon", "results")                           # the published results
_inp = lambda name: os.path.join(OUT, name) if os.path.exists(os.path.join(OUT, name)) else os.path.join(DATA, name)   # a fresh result first
TOL = (0.01, 0.03); MARGIN = (0.0, 0.05, 0.10)


def dmax(D, t, tol):
    """Crossing tau(Delta) = tol (log-log linear interpolation); None outside the grid."""
    D = np.asarray(D); t = np.asarray(t)
    if t.min() >= tol or t.max() <= tol:
        return None
    i = int(np.flatnonzero((t[:-1] < tol) & (t[1:] >= tol))[0])
    a = (np.log(tol) - np.log(t[i])) / (np.log(t[i + 1]) - np.log(t[i]))
    return float(np.exp(np.log(D[i]) + a * (np.log(D[i + 1]) - np.log(D[i]))))


out = {}
top = {(k, tol, g): np.zeros(4, int) for k in ("tau", "port") for tol in TOL for g in MARGIN}      # total, correct, false accept, false reject
for et in sys.argv[1:]:
    route = _inp("analysis_%s.json" % et)
    if not os.path.exists(route):
        print("(none: %s)" % et); continue
    A = json.load(open(route)); FP = sorted(A["Delta"]); U = A["excitation"]; P = A["port"]
    M = {k: np.array([A["case"]["D%g" % D][k]["mesh_value"] for D in FP]) for k in ("tau", "port")}
    Y = {k: np.array([A["case"]["D%g" % D][k]["law"] for D in FP]) for k in ("tau", "port")}
    rec = dict(Delta=FP, decision={}, dmax={}, exponent={})
    print("\n### %s (%d Δ: %s)" % (et, len(FP), ", ".join("%g" % d for d in FP)))
    for k, names in (("tau", U), ("port", P)):
        for tol in TOL:
            for g in MARGIN:
                yk = Y[k] * (1 + g) < tol; gk = M[k] < tol
                false_accept = [(FP[i], names[j], float(Y[k][i, j]), float(M[k][i, j])) for i, j in zip(*np.nonzero(yk & ~gk))]
                false_ret = [(FP[i], names[j], float(Y[k][i, j]), float(M[k][i, j])) for i, j in zip(*np.nonzero(~yk & gk))]
                n = yk.size; rec["decision"]["%s_%g_g%g" % (k, tol, g)] = dict(total=n, law_K=int(yk.sum()), real_K=int(gk.sum()), false_accept=false_accept, false_ret=false_ret)
                top[(k, tol, g)] += [n, n - len(false_accept) - len(false_ret), len(false_accept), len(false_ret)]
                if g == 0 or false_accept or g == 0.10:
                    print("- %s, ε_tol = %g, margin %g: total %d, law K %d, actual K %d, false accept %d %s, false reject %d %s" % (
                        k, tol, g, n, yk.sum(), gk.sum(), len(false_accept), [(a, b, "%.4f" % c, "%.4f" % d) for a, b, c, d in false_accept] if false_accept else "",
                        len(false_ret), [(a, b, "%.4f" % c, "%.4f" % d) for a, b, c, d in false_ret] if len(false_ret) <= 4 else "(%d)" % len(false_ret)))
        # Delta_max
        if len(FP) >= 4:
            for tol in TOL:
                dy = [dmax(FP, Y[k][:, j], tol) for j in range(len(names))]; dm = [dmax(FP, M[k][:, j], tol) for j in range(len(names))]
                rr = [None if (a is None or b is None) else b / a for a, b in zip(dy, dm)]
                rec["dmax"]["%s_%g" % (k, tol)] = dict(law=dy, meas=dm, meas_over_law=rr)
                print("- Δ_max (%s, ε_tol = %g): law %s | measurement %s | measurement/law %s" % (k, tol, " ".join("-" if v is None else "%.4f" % v for v in dy), " ".join("-" if v is None else "%.4f" % v for v in dm),
                                                                                       " ".join("-" if v is None else "%.3f" % v for v in rr)))
            exponent = np.polyfit(np.log(FP), np.log(M[k]), 1)[0]; lexp = np.polyfit(np.log(FP), np.log(Y[k]), 1)[0]
            rec["exponent"][k] = dict(meas=exponent.tolist(), law=lexp.tolist())
            print("- local exponent d ln τ / d ln Δ (%s; whole grid, least squares): measurement %s | law %s" % (k, " ".join("%.2f" % v for v in exponent), " ".join("%.2f" % v for v in lexp)))
    out[et] = rec
print("\n### TOTAL (%s)" % ", ".join(out))
print("| measure | ε_tol | safety margin | number of decisions | correct | false accept | false reject |\n|---|---|---|---|---|---|---|")
for (k, tol, g), v in top.items():
    print("| %s | %g | %g | %d | %d | %d | %d |" % ("plane wave τ" if k == "tau" else "port τ_port", tol, g, *v))
out["TOTAL"] = {"%s_%g_g%g" % k: v.tolist() for k, v in top.items()}
json.dump(out, open(os.path.join(OUT, "decision_summary.json"), "w"), indent=1)
