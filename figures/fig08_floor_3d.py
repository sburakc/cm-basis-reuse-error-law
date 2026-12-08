# -*- coding: utf-8 -*-
"""fig08_floor_3d.py -- 3-D, floor tau versus the flap height Delta: MoM and the semi-analytic prediction tau_sa.

Data (read only): data/plate3d/results/run_L1x1_d{1,2}_g90_D{0.02,0.035,0.05,0.07,0.1,0.2}.json
  (1 lambda x 1 lambda plate, 90 degree flap; d1, d2 = two mesh levels of the first code)
  fields: tau[excitation] (MoM floor).
  data/plate3d/results/prereg_sa.json plates.P1_1x1_d1.90.<Delta>.tau_SA2 (semi-analytic prediction fixed before the runs).
(a) tau: MoM level 2 (filled, solid), tau_sa (open, dashed); dotted line: slope Delta^{3/2}.
(b) strip: tau / tau_sa - 1 in percent; level 2 (with markers), level 1 (thin, no markers); grey lines +-5 %.
"""
import numpy as np
from matplotlib.lines import Line2D
import style

FP = [0.02, 0.035, 0.05, 0.07, 0.1, 0.2]
k = {d: [style.J("plate3d", "results", "run_L1x1_d%d_g90_D%g.json" % (d, D)) for D in FP] for d in (1, 2)}
tau = {d: np.array([x["tau"] for x in k[d]]) for d in (1, 2)}
sa = style.J("plate3d", "results", "prereg_sa.json")["plates"]["P1_1x1_d1"]["90"]
tsa = np.array([sa["%g" % D]["tau_SA2"] for D in FP])          # preregistered prediction (flat plate, edge coefficients of level 1)
assert np.allclose(tsa, np.array([x["tau_SA2"] for x in k[1]]), rtol=1e-12)
# tau_SA2 in the level-2 run files is computed with the edge coefficients of the level-2 flat plate; mesh sensitivity of the prediction:
print("tau_sa(level 2 coefs) / tau_sa(preregistration) - 1, max: %.3g" % np.max(np.abs(np.array([x["tau_SA2"] for x in k[2]]) / tsa - 1)))
D = np.array(FP)
fig, (ax, bx) = style.figure(11.4, 2, ratios=[2.2, 1.1])
summary = {}
for i, (clr, mk) in enumerate(zip(style.COLORS6, style.MARKER6)):
    ax.loglog(D, tau[2][:, i], marker=mk, ls="-", color=clr, mfc=clr, zorder=3)
    ax.loglog(D, tsa[:, i], marker=mk, ls=style.DASHED, color=clr, mfc="white", zorder=2)
    f2 = (tau[2][:, i] / tsa[:, i] - 1) * 100; f1 = (tau[1][:, i] / tsa[:, i] - 1) * 100
    bx.semilogx(D, f2, marker=mk, ls="-", lw=style.STRIP, color=clr, mfc="white", ms=3.0, zorder=3)
    bx.semilogx(D, f1, ls=style.DASHED, lw=0.6, color=clr, zorder=2)
    summary["E%d" % (i + 1)] = dict(level2_percent=[float("%.3g" % v) for v in f2], level1_percent=[float("%.3g" % v) for v in f1])
ax.loglog(D, 0.6 * tau[2][0, 1] * (D / D[0]) ** 1.5, color=style.DARKGREY, lw=0.6, ls=(0, (1, 2)), zorder=1)
h = [Line2D([], [], marker=mk, ls="-", color=c, mfc=c, label="E%d" % (i + 1)) for i, (c, mk) in enumerate(zip(style.COLORS6, style.MARKER6))]
h += [Line2D([], [], marker="o", ls="-", color=style.DARKGREY, mfc=style.DARKGREY, label="MoM"),
      Line2D([], [], marker="o", ls=style.DASHED, color=style.DARKGREY, mfc="white", label=r"prediction $\tau_{\mathrm{sa}}$"),
      Line2D([], [], ls=(0, (1, 2)), lw=0.6, color=style.DARKGREY, label=r"slope $3/2$")]
ax.legend(handles=h, loc="upper left", ncol=3)
ax.set_ylabel(r"$\tau$")
ax.set_ylim(1.5e-3, 3)
style.panel_letter(ax, "a", x=0.955, y=0.08)
for y in (-5, 5):
    bx.axhline(y, color=style.LIGHTGREY, lw=0.6, zorder=1)
bx.axhline(0, color=style.DARKGREY, lw=0.4, zorder=1)
bx.axvline(0.05, color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), zorder=1)
bx.set_ylim(-34, 48)
bx.set_yticks([-25, 0, 25])
bx.set_ylabel(r"$\tau/\tau_{\mathrm{sa}}-1$ (%)")
bx.set_xlabel(r"$\Delta/\lambda$")
bx.set_xlim(0.017, 0.235)
bx.set_xticks([0.02, 0.05, 0.1, 0.2]); bx.set_xticklabels(["0.02", "0.05", "0.1", "0.2"])
bx.xaxis.set_minor_formatter(__import__("matplotlib").ticker.NullFormatter())
bx.legend(handles=[Line2D([], [], marker="o", ls="-", lw=style.STRIP, color=style.DARKGREY, mfc="white", ms=3.0, label="mesh level 2"),
                   Line2D([], [], ls=style.DASHED, lw=0.6, color=style.DARKGREY, label="mesh level 1")], loc="upper left", ncol=2, **style.LEGEND_BACKGROUND)   # 2026-12-05: 0.5 pt between the vertical line at Delta = 0.05 and the legend text
style.panel_letter(bx, "b", x=0.955, y=0.7)   # 2026-12-05: away from the grey +5 % line
style.save(fig, "fig08_floor_3d")
for a, v in summary.items():
    print(a, v)
