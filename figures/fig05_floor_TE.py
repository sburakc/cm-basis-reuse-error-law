# -*- coding: utf-8 -*-
"""fig05_floor_TE.py -- TE, floor constant C: MoM, the prediction fixed in advance (P1, paper eq. (lawTE1)), semi-analytic form.

Data (read only): data/theory2d/results/t1_te_comparison.json "floor" (w = 2 lambda, p = 1/2): "mom", "semi_analytic", "C_leading" (= C_TE^(0));
                  data/theory2d/results/te_pred.json "w2_p0.50"[i]["C1"] (the P1 constant recorded before the runs).
Strip (b): |prediction / MoM - 1| in percent: semi-analytic (solid), P1 constant (dashed).
"""
import numpy as np
from matplotlib.lines import Line2D
import style

d = style.J("theory2d", "results", "t1_te_comparison.json")
p1 = {r["theta"]: r["C1"] for r in style.J("theory2d", "results", "te_pred.json")["w2_p0.50"]}
K0 = 2 * np.pi
W = 2.0
fig, (ax, bx) = style.figure(10.4, 2, ratios=[2.2, 1.0])
summary = {}
for th, clr, mk in zip((0.0, 30.0, 60.0), style.COLORS3, style.MARKER3):
    r = sorted([t for t in d["floor"] if t["w"] == W and abs(t["p"] - 0.5) < 1e-12 and t["theta"] == th], key=lambda t: t["D"])
    D = np.array([t["D"] for t in r]); s = np.sqrt(K0 * W) / (K0 * D) ** 1.5
    Cm = np.array([t["mom"] for t in r]) * s
    Cy = np.array([t["semi_analytic"] for t in r]) * s
    C0 = r[0]["C_leading"]; C1 = p1[th]
    ax.semilogx(D, Cm, marker=mk, ls="-", color=clr, mfc=clr, zorder=3)
    ax.semilogx(D, Cy, marker=mk, ls=style.DASHED, color=clr, mfc="white", zorder=2)
    ax.axhline(C1, color=clr, lw=0.8, ls=style.DASHDOT, zorder=1)
    ax.axhline(C0, color=clr, lw=0.6, ls=(0, (1, 2)), zorder=1)
    bx.loglog(D, np.abs(Cy / Cm - 1) * 100, marker=mk, ls="-", lw=style.STRIP, color=clr, mfc="white", ms=3.0)
    bx.loglog(D, np.abs(C1 / Cm - 1) * 100, ls=style.DASHED, lw=style.STRIP, color=clr)
    summary[th] = dict(C0=C0, C1=C1, P1_percent=[float("%.3g" % v) for v in np.abs(C1 / Cm - 1) * 100], sa_percent=[float("%.3g" % v) for v in np.abs(Cy / Cm - 1) * 100])
h = [Line2D([], [], marker=mk, ls="-", color=c, mfc=c, label=r"$\theta_i=%d^{\!\circ}$" % th) for th, c, mk in zip((0, 30, 60), style.COLORS3, style.MARKER3)]
h += [Line2D([], [], marker="o", ls="-", color=style.DARKGREY, mfc=style.DARKGREY, label="MoM"),
      Line2D([], [], marker="o", ls=style.DASHED, color=style.DARKGREY, mfc="white", label="semi-analytic form"),
      Line2D([], [], ls=style.DASHDOT, lw=0.8, color=style.DARKGREY, label=r"$C_{\mathrm{TE}}^{(1)}$ (fixed before the runs)"),
      Line2D([], [], ls=(0, (1, 2)), lw=0.6, color=style.DARKGREY, label=r"$C_{\mathrm{TE}}^{(0)}$ (half-plane)")]
ax.legend(handles=h, loc="upper left", ncol=2)
ax.set_ylabel(r"$C=\tau\,(kw)^{1/2}/(k\Delta)^{3/2}$")
ax.set_ylim(0.15, 1.15)
style.panel_letter(ax, "a", x=0.955)
style.strip_axis(bx, 1e-3, 1e3, lbl="difference (%)")
bx.set_yticks([1e-3, 1e-1, 1e1]); bx.set_yticklabels(["0.001", "0.1", "10"])
bx.set_xlabel(r"$\Delta/\lambda$")
bx.set_xlim(7e-6, 0.3)
bx.legend(handles=[Line2D([], [], marker="o", ls="-", lw=style.STRIP, color=style.DARKGREY, mfc="white", ms=3.0, label="semi-analytic $-$ MoM"),
                   Line2D([], [], ls=style.DASHED, lw=style.STRIP, color=style.DARKGREY, label=r"$C_{\mathrm{TE}}^{(1)}-$ MoM")], loc="upper left", ncol=2)
style.panel_letter(bx, "b", x=0.955)
style.save(fig, "fig05_floor_TE")
for th, v in summary.items():
    print(th, v)
