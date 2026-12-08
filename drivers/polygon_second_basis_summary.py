# -*- coding: utf-8 -*-
"""polygon_second_basis_summary.py — table of Task 6 (B1): full-basis bound eps_full / tau - 1 in four current bases, in-plane check, N needed for the plateau, mirror-odd share.
Needs the .npz curves written by polygon_second_basis.py (the .npz files are not published).
Usage: python drivers/polygon_second_basis_summary.py level  ->  results/polygon/b1_summary_d<level>.json + markdown (stdout)"""
import sys, json, os
import numpy as np
THIS = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(THIS, "..", "results", "polygon"); os.makedirs(OUT, exist_ok=True)    # outputs of the polygon drivers
DATA = os.path.join(THIS, "..", "data", "polygon", "results")                           # the published results
_inp = lambda name: os.path.join(OUT, name) if os.path.exists(os.path.join(OUT, name)) else os.path.join(DATA, name)   # a fresh result first
dz = int(sys.argv[1])
d = json.load(open(_inp("b1_d%d.json" % dz))); z = np.load(os.path.join(OUT, "b1_d%d.npz" % dz))   # .npz: run polygon_second_basis.py first
TAB = ("CM", "ZSVD", "ZSVDa", "RAD"); KAN = ("flap_D0.02", "flap_D0.05", "flap_D0.1")
out = dict(level=dz, RWG_A=d["RWG_A"], threshold=d["threshold"], floor={})
print("| basis | N_full | rank of the patterns | mirror-odd share (largest) | Δ = 0.02λ | Δ = 0.05λ | Δ = 0.1λ | in plane, Δ = 0.05λ: ε_full (largest) | N for the plateau (1%; 0.02 / 0.05 / 0.1) |")
print("|---|---|---|---|---|---|---|---|---|")
for t in TAB:
    r = {}
    for k in KAN:
        r[k] = float(np.abs(d["case"][k][t]["eps_full_over_tau_minus1"]).max())
    di = float(np.max(d["case"]["inplane_D0.05"][t]["eps_full"]))
    npl = [d["case"][k][t]["N_plateau_percent1"] for k in KAN]
    odd = float(np.max(d["mirror_odd_share"][t])); ker = d["case"][KAN[0]][t]["rank_full"]; Nt = d["case"][KAN[0]][t]["N_full"]
    out["floor"][t] = dict(N_full=Nt, rank=ker, mirror_odd_share_max=odd, eps_full_over_tau_minus1_max=r, inplane_eps_full_max=di, N_plateau=npl)
    print("| %s | %d | %d | %.1e | %.1e | %.1e | %.1e | %.1e | %s |" % (t, Nt, ker, odd, r[KAN[0]], r[KAN[1]], r[KAN[2]], di, " / ".join("≤ %d" % n for n in npl)))
# comparison of the bases at the same N: eps(N)/tau - 1 (largest, six excitations), Delta = 0.05
print("\n| N | " + " | ".join(TAB) + " |"); print("|---|" + "---|" * len(TAB))
NL = d["N_list"]; tau = np.array(d["case"]["flap_D0.05"]["tau"])
esN = {}
for N in (20, 51, 75, 101, 150, 300):
    s = []
    for t in TAB:
        if N in NL[t]:
            e = z["flap_D0.05_%s_eps" % t][NL[t].index(N)]; v = float(np.abs(e / tau - 1).max()); s.append("%.1e" % v); esN.setdefault(t, {})[str(N)] = v
        else:
            s.append("—")
    print("| %d | %s |" % (N, " | ".join(s)))
out["eps_over_tau_minus1_max_D0.05"] = esN
# in plane: largest eps(N) (six excitations)
print("\n| N | " + " | ".join(TAB) + " |  (in-plane strip Δ = 0.05λ: ε(N), largest)"); print("|---|" + "---|" * len(TAB))
diN = {}
for N in (51, 101, 300, 1000, NL["ZSVD"][-1]):
    s = []
    for t in TAB:
        if N in NL[t]:
            v = float(z["inplane_D0.05_%s_eps" % t][NL[t].index(N)].max()); s.append("%.1e" % v); diN.setdefault(t, {})[str(N)] = v
        else:
            s.append("—")
    print("| %d | %s |" % (N, " | ".join(s)))
out["inplane_eps_max"] = diN
json.dump(out, open(os.path.join(OUT, "b1_summary_d%d.json" % dz), "w"), indent=1)
