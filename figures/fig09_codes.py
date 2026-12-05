# -*- coding: utf-8 -*-
"""fig09_codes.py -- 3-D, two independent codes and independent meshes: scaled floor tau / (k Delta)^{3/2}.

Data (read only): data/crosscheck3d/results/evaluation.json "BA"
  "U1|Delta", "U2|Delta" (Delta = 0.01, 0.02, 0.05 lambda): tau_NG (second code, independent Netgen mesh U1 / U2),
  tau_RWG_d2 (first code, own mesh, level 2), tau_diff (= tau_NG / tau_RWG_d2 - 1).
(a) tau / (k Delta)^{3/2}: first code (filled, solid), second code on mesh U2 (open, dashed).
(b) strip: |tau_NG / tau_RWG - 1| in percent; U2 (solid, with markers), U1 (dashed).
"""
import numpy as np
from matplotlib.lines import Line2D
import style

ba = style.J("crosscheck3d", "results", "evaluation.json")["BA"]
FP = [0.01, 0.02, 0.05]
D = np.array(FP); s = (2 * np.pi * D) ** 1.5
t1 = np.array([ba["U2|%g" % d]["tau_RWG_d2"] for d in FP])
n2 = np.array([ba["U2|%g" % d]["tau_NG"] for d in FP])
n1 = np.array([ba["U1|%g" % d]["tau_NG"] for d in FP])
for d in FP:
    assert np.allclose(np.array(ba["U2|%g" % d]["tau_NG"]) / np.array(ba["U2|%g" % d]["tau_RWG_d2"]) - 1, ba["U2|%g" % d]["tau_diff"], atol=1e-12)
fig, (ax, bx) = style.figure(10.6, 2, ratios=[2.0, 1.0])
summary = {}
for i, (clr, mk) in enumerate(zip(style.COLORS6, style.MARKER6)):
    ax.semilogx(D, t1[:, i] / s, marker=mk, ls="-", color=clr, mfc=clr, zorder=3)
    ax.semilogx(D, n2[:, i] / s, marker=mk, ls=style.DASHED, color=clr, mfc="white", zorder=2)
    f2 = np.abs(n2[:, i] / t1[:, i] - 1) * 100; f1 = np.abs(n1[:, i] / t1[:, i] - 1) * 100
    bx.loglog(D, f2, marker=mk, ls="-", lw=style.STRIP, color=clr, mfc="white", ms=3.0, zorder=3)
    bx.loglog(D, f1, ls=style.DASHED, lw=0.6, color=clr, zorder=2)
    summary["E%d" % (i + 1)] = dict(U2_percent=[float("%.3g" % v) for v in f2], U1_percent=[float("%.3g" % v) for v in f1])
h = [Line2D([], [], marker=mk, ls="-", color=c, mfc=c, label="E%d" % (i + 1)) for i, (c, mk) in enumerate(zip(style.COLORS6, style.MARKER6))]
h += [Line2D([], [], marker="o", ls="-", color=style.DARKGREY, mfc=style.DARKGREY, label="first code"),
      Line2D([], [], marker="o", ls=style.DASHED, color=style.DARKGREY, mfc="white", label="second code, independent mesh")]
ax.legend(handles=h, loc="upper left", ncol=4)
ax.set_ylabel(r"$\tau/(k\Delta)^{3/2}$")
ax.set_ylim(0.05, 0.36)
style.panel_letter(ax, "a", x=0.955, y=0.08)
style.strip_axis(bx, 1e-1, 1e2, lbl="difference (%)")
bx.set_yticks([1e-1, 1, 1e1]); bx.set_yticklabels(["0.1", "1", "10"])
bx.set_xlabel(r"$\Delta/\lambda$")
bx.set_xlim(0.0085, 0.059)
bx.set_xticks([0.01, 0.02, 0.05]); bx.set_xticklabels(["0.01", "0.02", "0.05"])
bx.xaxis.set_minor_formatter(__import__("matplotlib").ticker.NullFormatter())
bx.legend(handles=[Line2D([], [], marker="o", ls="-", lw=style.STRIP, color=style.DARKGREY, mfc="white", ms=3.0, label="fine independent mesh"),
                   Line2D([], [], ls=style.DASHED, lw=0.6, color=style.DARKGREY, label="coarse independent mesh")], loc="upper left", ncol=2)
style.panel_letter(bx, "b", x=0.955)
style.save(fig, "fig09_codes")
for a, v in summary.items():
    print(a, v)
