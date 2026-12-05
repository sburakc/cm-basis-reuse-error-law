# -*- coding: utf-8 -*-
"""fig13_law3d.py -- 3-D, 1 lambda x 1 lambda plate, perpendicular flap: floor and law (eq. tauT), six excitations.

Data (read only):
  data/studies/results/g1_comparison_3d.json  P1[Delta].tau_extrap  (computed floor; first-order extrapolated value from levels 1 and 2, 2 tau_2 - tau_1)
  data/studies/results/g7_law_L1x1.json  d21 / d1 / d22 . LAW_P2 (law; edge coefficients from the fixed window 0.02..0.135 lambda, three mesh levels;
      the law is taken from the FINEST level (d22; same as _law_fine in tables/make_tables.py), d22.SA3_P2 (without the factors)
(a) floor: computed (filled markers) and law (dashed line).  (b) computed / prediction: law (filled, solid) and the form without the factors (open, dotted).
The same law as in the table tab_law3d (mesh consistent).  Delta = 0.02 ... 0.1 lambda (five values).
"""
import numpy as np
from matplotlib.lines import Line2D
import style

k = style.J("studies", "results", "g1_comparison_3d.json")["P1"]
g7 = style.J("studies", "results", "g7_law_L1x1.json")
Ds = [0.02, 0.035, 0.05, 0.07, 0.1]


def consistent(D):
    out = []
    for a, b, c in zip(*(g7["d%d" % d]["LAW_P2"]["%g" % D]["tau"] for d in (21, 1, 22))):
        v = c
        if (b - a) * (c - b) > 0:
            r = (b - a) / (c - b); m = np.log2(r)
            if 0.3 < m < 3: v = c + (c - b) / (r - 1)
        out.append(v)
    return out


tau = np.array([k["%g" % D]["tau_extrap"] for D in Ds])
yat = np.array([g7["d22"]["LAW_P2"]["%g" % D]["tau"] for D in Ds])      # the law is taken from the finest mesh, no Richardson extrapolation
sa3 = np.array([g7["d22"]["SA3_P2"]["%g" % D]["tau"] for D in Ds])
fig, (ax, bx) = style.figure(11.4, 2, ratios=[1.5, 1.0])
for i, (clr, mk) in enumerate(zip(style.COLORS6, style.MARKER6)):
    ax.loglog(Ds, yat[:, i], color=clr, ls=style.DASHED, zorder=2)
    ax.loglog(Ds, tau[:, i], color=clr, ls="None", marker=mk, mfc=clr, zorder=3)
    bx.semilogx(Ds, tau[:, i] / sa3[:, i], color=clr, ls=(0, (1, 1.5)), lw=style.STRIP, marker=mk, mfc="white", ms=3.0, zorder=2)
    bx.semilogx(Ds, tau[:, i] / yat[:, i], color=clr, ls="-", lw=style.STRIP, marker=mk, mfc=clr, ms=3.0, zorder=3)
h = [Line2D([], [], color=c, ls="None", marker=mk, mfc=c, label="E%d" % (i + 1)) for i, (c, mk) in enumerate(zip(style.COLORS6, style.MARKER6))]
h += [Line2D([], [], color=style.DARKGREY, ls="None", marker="o", mfc=style.DARKGREY, label="computed"),
      Line2D([], [], color=style.DARKGREY, ls=style.DASHED, label="law")]
ax.legend(handles=h, loc="upper left", ncol=4)
ax.set_ylabel(r"floor $\tau$")
ax.set_ylim(2.5e-3, 0.9)
style.panel_letter(ax, "a", x=0.955, y=0.12)
bx.axhline(1.0, color=style.LIGHTGREY, lw=0.6, zorder=0)
bx.set_ylim(0.82, 1.14)
bx.set_ylabel("computed / predicted")
bx.set_xlabel(r"$\Delta/\lambda$")
bx.set_xlim(0.017, 0.118)
bx.set_xticks(Ds); bx.set_xticklabels(["%g" % D for D in Ds]); bx.minorticks_off()
bx.legend(handles=[Line2D([], [], color=style.DARKGREY, ls="-", lw=style.STRIP, marker="o", mfc=style.DARKGREY, ms=3.0, label="law"),
                   Line2D([], [], color=style.DARKGREY, ls=(0, (1, 1.5)), lw=style.STRIP, marker="o", mfc="white", ms=3.0, label="without the K-matrix factors")],
          loc="lower left", ncol=2)
style.panel_letter(bx, "b", x=0.955)
style.save(fig, "fig13_law3d")
for D, a, b in zip(Ds, tau / yat, tau / sa3):
    print("D=%g  law %.3f-%.3f  no-K %.3f-%.3f" % (D, a.min(), a.max(), b.min(), b.max()))
