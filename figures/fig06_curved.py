# -*- coding: utf-8 -*-
"""fig06_curved.py -- curved reference (circular arc, radius rho_c) + tangent straight extension (Delta).

Data (read only): data/theory2d/results/t3_curve.json
  "cases"[.]: rc, D, "angles"[i]: theta, dF_norm (MoM: ||f_B - f_B'||), pred_closed (paper eq. (curvednorm)), ratio,
                 plateau_pred (= ||delta f|| / ||f_B||), eps_tangent / eps_circle (error for basis size r = 6, 8, ..., 30; basis = first r
                 left singular vectors of S_A).
(a) rho_c = 2 lambda, Delta = 0.1 lambda, theta_i = 0: tangent extension (shoulder) and extension along the same circle (decays).
(b) ||delta f||, four radii, theta_i = 0: MoM and closed form.  (c) strip: max over three incidence angles of |MoM / closed - 1| (%).
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import style

t = style.J("theory2d", "results", "t3_curve.json")
RL = [6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30]
style.build()
fig = plt.figure(figsize=(style.WIDTH_CM / 2.54, 14.6 / 2.54))
gs = fig.add_gridspec(4, 1, height_ratios=[1.5, 0.52, 2.0, 0.95], hspace=0.0)
ax = fig.add_subplot(gs[0]); bx = fig.add_subplot(gs[2]); cx = fig.add_subplot(gs[3], sharex=bx)

r = [x for x in t["cases"] if x["rc"] == 2.0 and x["D"] == 0.1][0]["angles"][0]
n = len(r["eps_tangent"])
ax.semilogy(RL[:n], r["eps_circle"], "-o", color=style.BLUE, mfc=style.BLUE, label="extension on the same circle")
ax.semilogy(RL[:n], r["eps_tangent"], marker="^", ls=style.DASHED, color=style.CINNABAR, mfc="white", label="tangent extension")
ax.axhline(r["plateau_pred"], color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), label=r"$\|\delta f\|/\|f_B\|$, closed form")
ax.set_xlabel(r"size of the basis $r$")
ax.set_ylabel(r"relative error")
ax.set_xlim(5, 31); ax.set_ylim(1e-9, 1)
ax.set_yticks([1e-8, 1e-6, 1e-4, 1e-2, 1])
ax.legend(loc="lower left")
style.panel_letter(ax, "a", x=0.955)

COLORS = (style.BLUE, style.CINNABAR, style.GREEN, style.DARKGREY); MK = ("o", "^", "D", "s")
summary = {}
for rc, clr, mk in zip((2.0, 4.0, 8.0, 16.0), COLORS, MK):
    rows = sorted([x for x in t["cases"] if x["rc"] == rc], key=lambda x: x["D"])
    D = np.array([x["D"] for x in rows])
    m = np.array([x["angles"][0]["dF_norm"] for x in rows]); c = np.array([x["angles"][0]["pred_closed"] for x in rows])
    bx.loglog(D, m, marker=mk, ls="-", color=clr, mfc=clr, zorder=3)
    bx.loglog(D, c, marker=mk, ls=style.DASHED, color=clr, mfc="white", zorder=2)
    max_ = np.array([max(abs(a["dF_norm"] / a["pred_closed"] - 1) for a in x["angles"]) for x in rows]) * 100
    cx.loglog(D, max_, marker=mk, ls="-", lw=style.STRIP, color=clr, mfc="white", ms=3.0)
    summary[rc] = [float("%.3g" % v) for v in max_]
h = [Line2D([], [], marker=mk, ls="-", color=c, mfc=c, label=r"$\rho_c=%d\lambda$" % rc) for rc, c, mk in zip((2, 4, 8, 16), COLORS, MK)]
h += [Line2D([], [], marker="o", ls="-", color=style.DARKGREY, mfc=style.DARKGREY, label="MoM"),
      Line2D([], [], marker="o", ls=style.DASHED, color=style.DARKGREY, mfc="white", label="closed form")]
bx.legend(handles=h, loc="upper left", ncol=2)
bx.set_ylabel(r"$\|\delta f\|$")
bx.set_ylim(3e-7, 2e-1)
plt.setp(bx.get_xticklabels(), visible=False)
style.panel_letter(bx, "b", x=0.955, y=0.12)
style.strip_axis(cx, 1e-2, 1e2, lbl="difference (%)")
cx.set_yticks([1e-1, 1, 1e1]); cx.set_yticklabels(["0.1", "1", "10"])
cx.set_xlabel(r"$\Delta/\lambda$")
cx.set_xlim(4e-3, 0.25)
cx.legend(handles=[Line2D([], [], marker="o", ls="-", lw=style.STRIP, color=style.DARKGREY, mfc="white", ms=3.0, label=r"closed form $-$ MoM, largest of three $\theta_i$")], loc="upper left")
style.panel_letter(cx, "c", x=0.955)
fig.subplots_adjust(left=0.115, right=0.985, top=0.975, bottom=0.07)
style.save(fig, "fig06_curved", compress=False)
print(summary)
