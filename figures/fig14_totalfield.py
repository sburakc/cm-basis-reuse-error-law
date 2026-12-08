# -*- coding: utf-8 -*-
"""fig14_totalfield.py -- convergence of the total far field in two independent solvers and two independent mesh families.

Data (read only): data/studies/results/g4b_analysis2.json  D{0.02,0.05,0.1}:
  dF_pilot4_inner[h]   structured family (the four edges and the flap are refined together), difference h -> finest (0.0025 lambda)
  dF_NG_inner[h]       NGSolve unstructured family, difference h -> finest (0.005 lambda)
  dF_crossed[hNG_hp]   difference between the two solvers;  "0.005_0.0025" finest levels
  dF_extrap_value      difference between the extrapolated fields
d_F = ||f_1 - f_2|| / ||f_2|| (total scattered pattern).  Each point: max over three Delta x six excitations; bar: min - max.
"""
import numpy as np
from matplotlib.lines import Line2D
import style

a = style.J("studies", "results", "g4b_analysis2.json")
DS = ("D0.02", "D0.05", "D0.1")


def ar(keyname, lower=None):
    v = []
    for D in DS:
        x = a[D][keyname] if lower is None else a[D][keyname][lower]
        v += list(x)
    return min(v), max(v)


fig, ax = style.figure(7.6, 1)
# 2026-12-05: the circle and diamond series are shifted by a factor along the h axis (the bars are not hidden under the triangles); the triangles are at the true h
KAY = 1.04
series = (("dF_pilot4_inner", ("0.02", "0.01", "0.005"), style.BLUE, "-", "o", "first code, structured family", 1 / KAY),
        ("dF_NG_inner", ("0.02", "0.01"), style.GREEN, style.DASHDOT, "D", "second code, unstructured family", KAY))
summary = {}
for keyname, hs, clr, ls, mk, name, kay in series:
    lo = np.array([ar(keyname, h)[0] for h in hs]); hi = np.array([ar(keyname, h)[1] for h in hs]); x = np.array([float(h) for h in hs]) * kay
    ax.loglog(x, hi, color=clr, ls=ls, marker=mk, mfc=clr, zorder=3, label=name)
    ax.vlines(x, lo, hi, color=clr, lw=0.6, zorder=2)
    summary[keyname] = [float("%.3g" % v) for v in hi]
hs = ("0.02", "0.01", "0.005")
lo = np.array([ar("dF_crossed", "%s_%s" % (h, h))[0] for h in hs]); hi = np.array([ar("dF_crossed", "%s_%s" % (h, h))[1] for h in hs]); x = np.array([float(h) for h in hs])
ax.loglog(x, hi, color=style.CINNABAR, ls=style.DASHED, marker="^", mfc="white", zorder=3, label="between the codes, same $h$")
ax.vlines(x, lo, hi, color=style.CINNABAR, lw=0.6, zorder=2)
summary["crossed"] = [float("%.3g" % v) for v in hi]
lo, hi = ar("dF_crossed", "0.005_0.0025")
ax.errorbar([0.0036], [hi], yerr=[[hi - lo], [0]], color=style.DARKGREY, marker="s", mfc=style.DARKGREY, ls="None", elinewidth=0.6, capsize=0, zorder=4, label="between the codes, finest levels")
lo2, hi2 = ar("dF_extrap_value")
ax.errorbar([0.0027], [hi2], yerr=[[hi2 - lo2], [0]], color=style.DARKGREY, marker="s", mfc="white", ls="None", elinewidth=0.6, capsize=0, zorder=4, label="between the codes, extrapolated")
summary["finest"] = (lo, hi); summary["outer"] = (lo2, hi2)
xx = np.array([0.0045, 0.022]); ax.loglog(xx, 0.012 * xx / 0.022, color=style.LIGHTGREY, lw=0.6, zorder=0)
ax.text(0.0125, 0.0106, "first order", fontsize=9, color=style.DARKGREY, ha="left", va="bottom")   # 2026-12-05: above the line
# the abscissa of the squares is representative (finest levels / extrapolation): small label
ax.text(0.0036, hi * 1.16, "finest", fontsize=9, color=style.DARKGREY, ha="center", va="bottom")
ax.text(0.0027, hi2 * 1.16, "extrap.", fontsize=9, color=style.DARKGREY, ha="center", va="bottom")
ax.set_xlim(0.0022, 0.026); ax.set_ylim(2.5e-4, 6e-2)
ax.set_xticks([0.0025, 0.005, 0.01, 0.02]); ax.set_xticklabels(["0.0025", "0.005", "0.01", "0.02"]); ax.minorticks_off()
ax.set_yticks([1e-3, 1e-2]); ax.set_yticklabels([r"$10^{-3}$", r"$10^{-2}$"])
ax.set_xlabel(r"cell size at the edges, $h/\lambda$")
ax.set_ylabel(r"difference of the total pattern, $d_F$")
ax.legend(loc="upper left", ncol=1)
style.save(fig, "fig14_totalfield")
print(summary)
