# -*- coding: utf-8 -*-
"""fig12_law2d.py -- deviation of the three levels of the 2-D law from the MoM floor (TM and TE).

Data (read only): data/studies/results/g1_comparison_2d.json (rows: pol, w, p, D, theta, o_second, o_static, o_full;
  o_* = prediction / MoM - 1).  Selection: p = 1/2, w = 2 lambda, theta_i = 0, 30, 60 degrees, Delta = 0.001 ... 0.2 lambda.
Levels: two-term form (eq. twoterm), static K-matrix + radiation feedback (kappa, TK), full law (+ Helmholtz, helm).
Plotted: for each level the MAXIMUM deviation over the three angles (thick line + marker) and the three angles separately (thin, no markers).
"""
import numpy as np
from matplotlib.lines import Line2D
import style

d = style.J("studies", "results", "g1_comparison_2d.json")
FLAT = (("o_second", "two-term form", style.DARKGREY, style.DASHDOT, "s"),
       ("o_static", "static K-matrix", style.GREEN, style.DASHDOT, "D"),
       ("o_full", "complete law", style.CINNABAR, "-", "o"))
fig, axs = style.figure(11.0, 2)
summary = {}
for ax, pol, letter in zip(axs, ("TM", "TE"), "ab"):
    r = [t for t in d if t["pol"] == pol and t["w"] == 2.0 and abs(t["p"] - 0.5) < 1e-12]
    Ds = sorted(set(t["D"] for t in r))
    for keyname, name, clr, ls, mk in FLAT:
        tab = np.array([[abs(t[keyname]) * 100 for t in sorted([q for q in r if q["D"] == D], key=lambda q: q["theta"])] for D in Ds])
        for j in range(tab.shape[1]):
            ax.loglog(Ds, tab[:, j], color=clr, lw=0.5, ls="-", alpha=0.55, zorder=1)
        ax.loglog(Ds, tab.max(axis=1), color=clr, ls=ls, marker=mk, mfc="white" if keyname != "o_full" else clr, zorder=3)
        summary[(pol, keyname)] = [float("%.3g" % v) for v in tab.max(axis=1)]
    ax.axhline(2.0, color=style.LIGHTGREY, lw=0.6, ls=(0, (1, 2)), zorder=0)
    ax.set_ylim(1e-3, 5e2)   # 2026-12-05: the panel letter and the TM/TE text stay above the data
    ax.set_yticks([1e-2, 1e-1, 1e0, 1e1, 1e2]); ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
    ax.set_ylabel("deviation from MoM (%)")
    style.panel_letter(ax, letter, x=0.955)
    ax.text(0.90, 0.93, pol, transform=ax.transAxes, ha="right", va="top")
h = [Line2D([], [], color=c, ls=ls, marker=mk, mfc="white" if k != "o_full" else c, label=name) for k, name, c, ls, mk in FLAT]
h.append(Line2D([], [], color=style.DARKGREY, lw=0.5, alpha=0.55, label=r"$\theta_i=0^{\!\circ},30^{\!\circ},60^{\!\circ}$"))
axs[0].legend(handles=h, loc="upper left", ncol=2)
axs[1].set_xlabel(r"$\Delta/\lambda$")
axs[1].set_xlim(7e-4, 0.28)
style.save(fig, "fig12_law2d")
print("Delta:", sorted(set(t["D"] for t in d if t["w"] == 2.0 and abs(t["p"] - 0.5) < 1e-12)))
for k, v in summary.items():
    print(k, v)
