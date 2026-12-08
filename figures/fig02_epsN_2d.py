# -*- coding: utf-8 -*-
"""fig02_epsN_2d.py -- 2-D, error eps(N) of the reused basis: it decays for an in-plane change and settles on the floor for a flap.

Data (read only): data/results/mp_summary.json  (strip w = 2 lambda, TM, theta_i = 30 degrees; modes with 220 digits, N = 1..60).
  cases: "i_D0.10" (in-plane extension), "iii_D-0.10" (shortening), "ii90_D0.02/0.05/0.10" (90 degree flap).
  fields: angles[1] (theta = 30, below = False): "eps" (eps(N)), "eps_limit" (mode-free floor, paper eq. (floor)).
Strip (b): |eps(N)/tau - 1| in percent (flap cases).
"""
import numpy as np
from matplotlib.lines import Line2D
import style

d = style.J("results", "mp_summary.json")
TH = 1                                        # theta_i = 30 degrees
NMAX = 30


def case(name):
    c = [x for x in d if x["name"] == name][0]
    a = c["angles"][TH]
    assert a["theta"] == 30.0 and not a["below"]
    return np.array(a["eps"][:NMAX]), a["eps_limit"]


fig, (ax, bx) = style.figure(10.4, 2, ratios=[2.6, 1.0])
N = np.arange(1, NMAX + 1)
e, _ = case("i_D0.10")
ax.semilogy(N, e, "-o", color=style.BLUE, mfc=style.BLUE, label=r"in-plane extension, $\Delta=0.1\lambda$")
e, _ = case("iii_D-0.10")
ax.semilogy(N, e, "-D", color=style.GREEN, mfc=style.GREEN, label=r"shortened strip, $\Delta=0.1\lambda$")
flap = (("ii90_D0.10", "^", style.CINNABAR, "-", r"$90^{\!\circ}$ flap, $\Delta=0.1\lambda$"),
         ("ii90_D0.05", "^", "none", style.DASHED, r"$90^{\!\circ}$ flap, $\Delta=0.05\lambda$"),
         ("ii90_D0.02", "v", "none", style.DASHDOT, r"$90^{\!\circ}$ flap, $\Delta=0.02\lambda$"))
count = {}
for name, mk, mfc, ls, et in flap:
    e, tau = case(name)
    ax.semilogy(N, e, marker=mk, ls=ls, color=style.CINNABAR, mfc=mfc, label=et, zorder=3)
    ax.axhline(tau, color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), zorder=1)
    f = np.abs(e / tau - 1) * 100
    f = np.where(f >= 1e-10, f, np.nan)   # 8.12.2026: points below the rounding level are not drawn (the curve would hit the axis and be cut); stated in the caption
    bx.semilogy(N, f, marker=mk, ls="-", lw=style.STRIP, color=style.CINNABAR, mfc=mfc if mfc != "none" else "white", ms=3.0, label=et.replace(r"$90^{\!\circ}$ flap, ", ""))
    count[name] = dict(tau=tau, eps7=float(e[6]), eps9=float(e[8]), eps11=float(e[10]), eps30=float(e[29]))
ax.plot([], [], color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)), label=r"floor $\tau$ (mode-free)")
ax.set_ylim(1e-16, 5)
ax.set_yticks([1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1])
ax.set_ylabel(r"$\varepsilon(N)$")
ax.legend(loc="lower left", ncol=1)
style.panel_letter(ax, "a", x=0.955, y=0.74)
bx.set_ylim(1e-11, 3e4)   # 2026-12-05: the markers for N = 1-2 are not clipped at the upper limit
bx.set_yticks([1e-9, 1e-5, 1e-1, 1e3]); bx.set_yticklabels([r"$10^{-9}$", r"$10^{-5}$", r"$10^{-1}$", r"$10^{3}$"])
bx.set_ylabel(r"$|\varepsilon(N)/\tau-1|$ (%)")
bx.set_xlabel(r"number of modes $N$")
bx.set_xlim(0.5, NMAX + 0.5)
bx.legend(loc="upper right", ncol=3, bbox_to_anchor=(0.94, 1.0))
style.panel_letter(bx, "b", x=0.955, y=0.3)   # lower right panel: legend in the upper right corner
style.save(fig, "fig02_epsN_2d")
print({k: {kk: float("%.4g" % vv) for kk, vv in v.items()} for k, v in count.items()})
