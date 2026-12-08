# -*- coding: utf-8 -*-
"""polygon_summary_table.py — one summary table of all cases (full edge s = 0.75/1/1.5; partial flap ell = 0.25/0.5/0.75).
Source: results/polygon/analysis_<label>.json (polygon_analyse.py).  Primary form: full edge L0, partial flap M.
Usage: python drivers/polygon_summary_table.py label1 label2 ...  ->  results/polygon/summary_table.json + markdown (stdout)"""
import sys, json, os
import numpy as np
THIS = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(THIS, "..", "results", "polygon"); os.makedirs(OUT, exist_ok=True)    # outputs of the polygon drivers
DATA = os.path.join(THIS, "..", "data", "polygon", "results")                           # the published results
_inp = lambda name: os.path.join(OUT, name) if os.path.exists(os.path.join(OUT, name)) else os.path.join(DATA, name)   # a fresh result first
BAND = {0.02: 0.007, 0.05: 0.018, 0.1: 0.053}
out = {}
print("| case | Δ/λ | plane wave R (smallest … largest) | largest \\|R − 1\\| (%) | port R (Pa, Pb, Pc) | port: largest \\|R − 1\\| (%) | secondary form: largest \\|R − 1\\| (%) | band of the manuscript (%) |")
print("|---|---|---|---|---|---|---|---|")
for et in sys.argv[1:]:
    p = _inp("analysis_%s.json" % et)
    if not os.path.exists(p):
        continue
    d = json.load(open(p)); out[et] = {}
    for D in d["Delta"]:
        k = d["case"].get("D%g" % D)
        if k is None or k["tau"].get("ratio") is None:
            continue
        R = np.array(k["tau"]["ratio"], float); Rp = np.array(k["port"]["ratio"], float)
        two = {}
        for a in ("ratio_Y", "ratio_L1", "ratio_L2"):
            if k["tau"].get(a) is not None:
                two[a[len("ratio_"):]] = float(np.abs(np.array(k["tau"][a], float) - 1).max())
        out[et]["D%g" % D] = dict(R=R.tolist(), Rport=Rp.tolist(), max=float(np.abs(R - 1).max()), max_port=float(np.abs(Rp - 1).max()), secondary=two, levels=k["levels"])
        if any(abs(D - a) < 1e-9 for a in BAND):
            print("| %s | %g | %.3f … %.3f | %.2f | %s | %.2f | %s | %.1f |" % (et, D, R.min(), R.max(), 100 * np.abs(R - 1).max(), " ".join("%.3f" % v for v in Rp), 100 * np.abs(Rp - 1).max(),
                                                                         ", ".join("%s %.2f" % (a, 100 * v) for a, v in two.items()), 100 * BAND[min(BAND, key=lambda a: abs(a - D))]))
json.dump(out, open(os.path.join(OUT, "summary_table.json"), "w"), indent=1)
