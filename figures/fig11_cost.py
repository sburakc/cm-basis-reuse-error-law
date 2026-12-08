# -*- coding: utf-8 -*-
"""fig11_cost.py -- 3-D, accuracy / size trade-off: reuse, the own modes of B, two enrichments.

Data (read only): data/supplement/results/taskA_3d_D0.02.json  (1 lambda x 1 lambda plate, 90 degree flap, Delta = 0.02 lambda)
  tau[excitation]; eps_i[N-1][excitation] (route (i): first N modes of A); eps_ii[N-1][excitation] (route (ii): first N own modes of B);
  iva["35"]: r, eps[r_index][excitation] (route (iv-a): 35 modes + r local patterns; size 35 + r);
  ivb["35"][t]: size, depth, eps[excitation] (route (iv-b): 35 mode currents + new RWGs + buffer of depth b).
(a) eps(N) / tau: route (i) solid, route (ii) dashed; E1 filled circle, E4 open square.
(b) eps / tau versus the reduced size: (iv-a) and (iv-b); horizontal lines eps = tau (reuse) and eps = 0.1 tau.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import style

k = style.J("supplement", "results", "taskA_3d_D0.02.json")
assert k["excitation"][0] == "E1" and k["excitation"][3] == "E4" and k["N_a"] == 35
tau = np.array(k["tau"])
style.build()
fig = plt.figure(figsize=(style.WIDTH_CM / 2.54, 13.2 / 2.54))
gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 0.34, 1.0], hspace=0.0)
ax = fig.add_subplot(gs[0]); bx = fig.add_subplot(gs[2])
BG = ((0, "o", None), (3, "s", "white"))
ei = np.array(k["eps_i"]) / tau; eii = np.array(k["eps_ii"]) / tau
summary = {}
for i, mk, mfc in BG:
    ax.semilogy(np.arange(1, len(ei) + 1), ei[:, i], marker=mk, ls="-", color=style.CINNABAR, mfc=style.CINNABAR if mfc is None else mfc, markevery=(2 if i else 0, 6), zorder=3)
    ax.semilogy(np.arange(1, len(eii) + 1), eii[:, i], marker=mk, ls=style.DASHED, color=style.BLUE, mfc=style.BLUE if mfc is None else mfc, markevery=(2 if i else 0, 6), zorder=2)
    summary["E%d" % (i + 1)] = dict(route_i_N35=float("%.4g" % ei[34, i]), route_ii_N35=float("%.3g" % eii[34, i]), route_ii_N70=float("%.3g" % eii[69, i]))
ax.axhline(1.0, color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), zorder=1)
ax.axvline(k["N_a"], color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), zorder=1)
ax.set_xlim(0, 88); ax.set_ylim(1e-7, 3e2)   # 2026-12-05: the B modes fall below 1e-6 for N = 82-86 (smallest 1.7e-7)
ax.set_yticks([1e-6, 1e-4, 1e-2, 1, 1e2])
ax.set_xlabel(r"number of modes $N$"); ax.set_ylabel(r"$\varepsilon/\tau$")
ax.legend(handles=[Line2D([], [], ls="-", color=style.CINNABAR, label=r"modes of $A$, reused"),
                   Line2D([], [], ls=style.DASHED, color=style.BLUE, label=r"modes of $B$"),
                   Line2D([], [], marker="o", ls="-", color=style.DARKGREY, mfc=style.DARKGREY, label="E1"),
                   Line2D([], [], marker="s", ls="-", color=style.DARKGREY, mfc="white", label="E4")], loc="lower left", ncol=2, **style.LEGEND_BACKGROUND)   # 2026-12-05: the N_a line does not cross the legend
style.panel_letter(ax, "a", x=0.955)

a = k["iva"]["35"]; ra = np.array(a["r"]); ea = np.array(a["eps"]) / tau
tb = sorted(k["ivb"]["35"].keys(), key=int)
nb = np.array([k["ivb"]["35"][t]["size"] for t in tb]); eb = np.array([k["ivb"]["35"][t]["eps"] for t in tb]) / tau
for i, mk, mfc in BG:
    bx.loglog(35 + ra, ea[:, i], marker=mk, ls="-", color=style.BLUE, mfc=style.BLUE if mfc is None else mfc, zorder=3)
    bx.loglog(nb, eb[:, i], marker=mk, ls=style.DASHED, color=style.GREEN, mfc=style.GREEN if mfc is None else mfc, zorder=3)
    summary["E%d" % (i + 1)].update(iva=[float("%.3g" % v) for v in ea[:, i]], ivb=[float("%.3g" % v) for v in eb[:, i]])
bx.axhline(1.0, color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), zorder=1)
bx.axhline(0.1, color=style.LIGHTGREY, lw=0.6, zorder=1)
bx.set_xlim(30, 2000); bx.set_ylim(1e-5, 8)
bx.set_yticks([1e-4, 1e-2, 1])
bx.set_xlabel(r"dimension of the reduced model"); bx.set_ylabel(r"$\varepsilon/\tau$")
bx.legend(handles=[Line2D([], [], ls="-", color=style.BLUE, label=r"enrichment by patterns, $35+r$"),
                   Line2D([], [], ls=style.DASHED, color=style.GREEN, label=r"enrichment by currents, buffer $b$"),
                   Line2D([], [], color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), label=r"reuse, $\varepsilon=\tau$"),
                   Line2D([], [], color=style.LIGHTGREY, lw=0.6, label=r"$\varepsilon=0.1\,\tau$")], loc="lower left", ncol=2)
style.panel_letter(bx, "b", x=0.955)
fig.subplots_adjust(left=0.115, right=0.985, top=0.975, bottom=0.085)
style.save(fig, "fig11_cost", compress=False)
for u, v in summary.items():
    print(u, v)
