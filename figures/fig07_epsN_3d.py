# -*- coding: utf-8 -*-
"""fig07_epsN_3d.py -- 3-D, error eps(N) of the reused basis: it settles on the floor for a flap and decays for an in-plane extension.

Data (read only):
  data/plate3d/results/run_L1x1_d1_g90_D0.05.json   (1 lambda x 1 lambda plate, 90 degree flap, Delta = 0.05 lambda; eps_N, tau)
  data/plate3d/results/run_L1x1_d1_g0_D0.05.json    (same plate, in-plane extension, Delta = 0.05 lambda; eps_N)
  data/supplement/results/taskB_L2x2_d1_D0.05.json  (2 lambda x 2 lambda plate, 90 degree flap, Delta = 0.05 lambda; eps_N, tau)
  fields: eps_N[N-1][excitation], tau[excitation], N_a;  excitation order E1..E6 (E1: index 0, E4: index 3).
Strip (b): |eps(N)/tau - 1| in percent (flap cases).
"""
import numpy as np
from matplotlib.lines import Line2D
import style

k1 = style.J("plate3d", "results", "run_L1x1_d1_g90_D0.05.json")
k0 = style.J("plate3d", "results", "run_L1x1_d1_g0_D0.05.json")
k2 = style.J("supplement", "results", "taskB_L2x2_d1_D0.05.json")
assert k1["excitation"][0] == "E1" and k1["excitation"][3] == "E4" and k2["excitation"][3] == "E4"

fig, (ax, bx) = style.figure(11.0, 2, ratios=[2.5, 1.0])
summary = {}
for k, clr, name, ev in ((k1, style.CINNABAR, "1x1 flap", 6), (k2, style.GREEN, "2x2 flap", 12), (k0, style.BLUE, "1x1 in-plane", 6)):
    e = np.array(k["eps_N"]); N = np.arange(1, len(e) + 1)
    for i, mk, mfc, ls in ((0, "o", None, "-"), (3, "s", "white", style.DASHED)):
        ax.semilogy(N, e[:, i], marker=mk, ls=ls, color=clr, mfc=clr if mfc is None else mfc, markevery=(ev // 2 if i else 0, ev), zorder=3)
        if k is not k0:
            tau = k["tau"][i]
            ax.plot([N[-1] * 0.72, N[-1] + 4], [tau, tau], color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), zorder=1)
            f = np.abs(e[:, i] / tau - 1) * 100
            bx.semilogy(N, np.maximum(f, 1e-7), marker=mk, ls=ls, lw=style.STRIP, color=clr, mfc=clr if mfc is None else mfc, ms=3.0,
                        markevery=(ev // 2 if i else 0, ev))
            na = k["N_a"]
            summary["%s E%d" % (name, i + 1)] = dict(tau=float("%.4g" % tau), N_a=na, diff_Na_percent=float("%.3g" % f[na - 1]), diff_last_percent=float("%.3g" % f[-1]))
        else:
            summary["%s E%d" % (name, i + 1)] = dict(eps_Na=float("%.3g" % e[k["N_a"] - 1, i]), eps_Nb=float("%.3g" % e[k["N_b"] - 1, i]))
for k, clr in ((k1, style.CINNABAR), (k2, style.GREEN)):
    ax.axvline(k["N_a"], color=clr, lw=0.5, ls=(0, (1, 2)), zorder=1)
    bx.axvline(k["N_a"], color=clr, lw=0.5, ls=(0, (1, 2)), zorder=1)
h = [Line2D([], [], ls="-", color=style.CINNABAR, label=r"flap, $1\lambda\times1\lambda$ plate"),
     Line2D([], [], ls="-", color=style.GREEN, label=r"flap, $2\lambda\times2\lambda$ plate"),
     Line2D([], [], ls="-", color=style.BLUE, label=r"in-plane extension, $1\lambda\times1\lambda$"),
     Line2D([], [], marker="o", ls="-", color=style.DARKGREY, mfc=style.DARKGREY, label="E1"),
     Line2D([], [], marker="s", ls=style.DASHED, color=style.DARKGREY, mfc="white", label="E4"),
     Line2D([], [], color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), label=r"floor $\tau$; $N_a$")]
ax.legend(handles=h, loc="lower left", ncol=2, bbox_to_anchor=(0.06, 0.0), **style.LEGEND_BACKGROUND)   # 2026-12-05: the N_a lines do not cross the legend
ax.set_ylim(1e-6, 3)
ax.set_yticks([1e-6, 1e-4, 1e-2, 1])
ax.set_ylabel(r"$\varepsilon(N)$")
style.panel_letter(ax, "a", x=0.955)
bx.set_ylim(1e-6, 1e4)
bx.set_yticks([1e-5, 1e-2, 1e1, 1e4]); bx.set_yticklabels([r"$10^{-5}$", r"$10^{-2}$", r"$10^{1}$", r"$10^{4}$"])
bx.set_ylabel(r"$|\varepsilon(N)/\tau-1|$ (%)")
bx.set_xlabel(r"number of modes $N$")
bx.set_xlim(0, 162)
style.panel_letter(bx, "b", x=0.955)
style.save(fig, "fig07_epsN_3d")
for a, v in summary.items():
    print(a, v)
