# -*- coding: utf-8 -*-
"""fig15_buffer.py -- error of the enriched basis (divided by the floor tau) versus the depth of the buffer strip.

Data (read only): data/studies/results/g5_L1x1_d1_D{0.02,0.05,0.1}.json, g5_L2x2_d1_D{0.02,0.05}.json
  ivb[N_b][m].eps_over_tau (six excitations), .depth (lambda); N_b = key with the largest mode count; m = 0 without buffer.
Plotted: max over the six excitations; depth 0 ... 0.104 lambda (m = 0 ... 6).  The points with d < 0.02 lambda (one, two cell columns) are also plotted.
"""
import numpy as np
import style

CASE = (("L1x1", "0.02", style.BLUE, "o", "-", r"$1\lambda\times1\lambda$, $\Delta=0.02\lambda$"),
         ("L1x1", "0.05", style.BLUE, "^", "-", r"$1\lambda\times1\lambda$, $\Delta=0.05\lambda$"),
         ("L1x1", "0.1", style.BLUE, "D", "-", r"$1\lambda\times1\lambda$, $\Delta=0.1\lambda$"),
         ("L2x2", "0.02", style.CINNABAR, "o", style.DASHED, r"$2\lambda\times2\lambda$, $\Delta=0.02\lambda$"),
         ("L2x2", "0.05", style.CINNABAR, "^", style.DASHED, r"$2\lambda\times2\lambda$, $\Delta=0.05\lambda$"))
fig, ax = style.figure(7.8, 1)
for L, D, clr, mk, ls, name in CASE:
    g = style.J("studies", "results", "g5_%s_d1_D%s.json" % (L, D))
    iv = g["ivb"][str(max(int(x) for x in g["ivb"]))]
    ms = [m for m in sorted(iv, key=int) if int(m) <= 6]
    d = np.array([iv[m]["depth"] for m in ms]); e = np.array([max(iv[m]["eps_over_tau"]) for m in ms])
    ax.semilogy(d, e, color=clr, ls=ls, marker=mk, mfc="white" if L == "L2x2" else clr, label=name)
    print(L, D, [(round(float(x), 4), float("%.3g" % v)) for x, v in zip(d, e)])
ax.axhline(1.0, color=style.LIGHTGREY, lw=0.6, zorder=0)
ax.set_xlim(-0.004, 0.110); ax.set_ylim(2e-4, 3e1)
ax.set_yticks([1e-3, 1e-2, 1e-1, 1e0, 1e1]); ax.set_yticklabels(["0.001", "0.01", "0.1", "1", "10"])
ax.set_xlabel(r"depth of the buffer strip, $d/\lambda$")
ax.set_ylabel(r"error / floor, $\varepsilon/\tau$")
ax.legend(loc="upper right", ncol=2)
style.save(fig, "fig15_buffer")
