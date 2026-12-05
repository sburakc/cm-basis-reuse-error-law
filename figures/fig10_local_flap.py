# -*- coding: utf-8 -*-
"""fig10_local_flap.py -- 3-D, flap on only a part of the edge (length 0.5 lambda, at the middle of the edge).

Data (read only): data/crosscheck3d/results/evaluation.json "B" ("0.02", "0.05", "0.1")
  tau (MoM, local flap), tau_SA2_local (prediction fixed before the runs: edge integral over the flap interval only),
  ratio (= tau / tau_SA2_local), ratio_full (ratio of the full-edge flap on the same mesh level).
(a) tau: MoM (filled, solid), prediction (open, dashed).
(b) strip: tau / tau_sa - 1 in percent; local flap (with markers, solid), full-edge flap (dashed).
"""
import numpy as np
from matplotlib.lines import Line2D
import style

B = style.J("crosscheck3d", "results", "evaluation.json")["B"]
FP = ["0.02", "0.05", "0.1"]
D = np.array([float(x) for x in FP])
tau = np.array([B[x]["tau"] for x in FP]); tsa = np.array([B[x]["tau_SA2_local"] for x in FP])
smp = np.array([B[x]["ratio"] for x in FP]); full = np.array([B[x]["ratio_full"] for x in FP])
assert np.allclose(tau / tsa, smp, rtol=1e-10)
fig, (ax, bx) = style.figure(10.6, 2, ratios=[2.0, 1.1])
summary = {}
for i, (clr, mk) in enumerate(zip(style.COLORS6, style.MARKER6)):
    ax.loglog(D, tau[:, i], marker=mk, ls="-", color=clr, mfc=clr, zorder=3)
    ax.loglog(D, tsa[:, i], marker=mk, ls=style.DASHED, color=clr, mfc="white", zorder=2)
    bx.semilogx(D, (smp[:, i] - 1) * 100, marker=mk, ls="-", lw=style.STRIP, color=clr, mfc="white", ms=3.0, zorder=3)
    bx.semilogx(D, (full[:, i] - 1) * 100, ls=style.DASHED, lw=0.6, color=clr, zorder=2)
    summary["E%d" % (i + 1)] = dict(local_percent=[float("%.3g" % v) for v in (smp[:, i] - 1) * 100], full_percent=[float("%.3g" % v) for v in (full[:, i] - 1) * 100])
h = [Line2D([], [], marker=mk, ls="-", color=c, mfc=c, label="E%d" % (i + 1)) for i, (c, mk) in enumerate(zip(style.COLORS6, style.MARKER6))]
h += [Line2D([], [], marker="o", ls="-", color=style.DARKGREY, mfc=style.DARKGREY, label="MoM"),
      Line2D([], [], marker="o", ls=style.DASHED, color=style.DARKGREY, mfc="white", label=r"prediction $\tau_{\mathrm{sa}}$")]
ax.legend(handles=h, loc="upper left", ncol=4)
ax.set_ylabel(r"$\tau$")
ax.set_ylim(1.5e-3, 1.2)
style.panel_letter(ax, "a", x=0.955, y=0.08)
for y in (-5, 5):
    bx.axhline(y, color=style.LIGHTGREY, lw=0.6, zorder=1)
bx.axhline(0, color=style.DARKGREY, lw=0.4, zorder=1)
bx.set_ylim(-30, 62)
bx.set_yticks([-25, 0, 25, 50])
bx.set_ylabel(r"$\tau/\tau_{\mathrm{sa}}-1$ (%)")
bx.set_xlabel(r"$\Delta/\lambda$")
bx.set_xlim(0.017, 0.128)
bx.set_xticks([0.02, 0.05, 0.1]); bx.set_xticklabels(["0.02", "0.05", "0.1"])
bx.xaxis.set_minor_formatter(__import__("matplotlib").ticker.NullFormatter())
bx.legend(handles=[Line2D([], [], marker="o", ls="-", lw=style.STRIP, color=style.DARKGREY, mfc="white", ms=3.0, label=r"local flap, $\ell=0.5\lambda$"),
                   Line2D([], [], ls=style.DASHED, lw=0.6, color=style.DARKGREY, label="flap along the whole edge")], loc="upper left", ncol=2)
style.panel_letter(bx, "b", x=0.955, y=0.1)
style.save(fig, "fig10_local_flap")
for a, v in summary.items():
    print(a, v)
