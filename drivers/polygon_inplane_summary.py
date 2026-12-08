# -*- coding: utf-8 -*-
"""polygon_inplane_summary.py — summary table of Task 2: inplane_d1.json, inplane_d22.json  ->  results/polygon/inplane_summary.json + markdown"""
import os, json
import numpy as np
THIS = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(THIS, "..", "results", "polygon"); os.makedirs(OUT, exist_ok=True)    # outputs of the polygon drivers
DATA = os.path.join(THIS, "..", "data", "polygon", "results")                           # the published results
_inp = lambda name: os.path.join(OUT, name) if os.path.exists(os.path.join(OUT, name)) else os.path.join(DATA, name)   # a fresh result first
out = {}
print("| case | level | RWG (A → B) | N_a / N_b | max τ | range of ε(N_a) | range of ε(N_b) | max ε(N_b)/ε(N_a) | max τ_port | max ε_port(N_a) | max ε_port(N_b) |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for dz in (1, 22):
    d = json.load(open(_inp("inplane_d%d.json" % dz)))["case"]
    for k, v in d.items():
        ea, eb = np.array(v["eps_Na"]), np.array(v["eps_Nb"])
        rec = dict(RWG_A=v["RWG_A"], RWG_B=v["RWG_B"], N_a=v["N_a"], N_b=v["N_b"], tau_max=float(np.max(v["tau"])), epsNa=[float(ea.min()), float(ea.max())], epsNb=[float(eb.min()), float(eb.max())],
                   ratio_max=float(np.max(eb / ea)), eps_Nmax_max=float(np.max(v["eps_Nmax"])), N_max=v["N_max"])
        s = "| %s | %d | %d → %d | %d / %d | %.1e | %.2e … %.2e | %.2e … %.2e | %.3f |" % (k, dz, v["RWG_A"], v["RWG_B"], v["N_a"], v["N_b"], rec["tau_max"], ea.min(), ea.max(), eb.min(), eb.max(), rec["ratio_max"])
        if "tau_port" in v:
            rec.update(tau_port_max=float(np.max(v["tau_port"])), eps_port_Na_max=float(np.max(v["eps_port_Na"])), eps_port_Nb_max=float(np.max(v["eps_port_Nb"])))
            s += " %.1e | %.2e | %.2e |" % (rec["tau_port_max"], rec["eps_port_Na_max"], rec["eps_port_Nb_max"])
        else:
            s += " – | – | – |"
        print(s); out["%s_d%d" % (k, dz)] = rec
json.dump(out, open(os.path.join(OUT, "inplane_summary.json"), "w"), indent=1)
d = json.load(open(_inp("inplane_d22.json")))["case"]
for k in d:
    print(k, "|", str(d[k].get("defn", ""))[:300], "| area:", d[k].get("area", ""))
