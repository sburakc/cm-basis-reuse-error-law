# -*- coding: utf-8 -*-
"""fig04_Qp.py -- flap-angle factor Q(p): closed form (paper eq. (Q)) and points recovered from MoM (TM, TE).

Data (read only): data/theory2d/results/figure_theory_numbers.json "Q_mom_TM", "Q_mom_TE" {p, Q, Q_closed}, "Q_max".
  Definition of the points: Q_MoM = Q(p) x tau_MoM / tau_semi-analytic, Delta = 1e-4 lambda, theta_i = 0, w = 2 lambda.
Strip (b): |Q_MoM / Q - 1| in percent.
"""
import numpy as np
import style

s = style.J("theory2d", "results", "figure_theory_numbers.json")


def Q(p):
    return (2 * p / 3) * (1 - p) ** ((3 * p - 1) / 2) * (1 + p) ** (-(3 * p + 1) / 2)


fig, (ax, bx) = style.figure(9.4, 2, ratios=[2.4, 1.0])
pp = np.linspace(0, 1, 801)[1:-1]
ax.plot(180 * pp, Q(pp), **dict(style.METHOD, ls="-"), label=r"$Q(p)$, closed form")
ax.plot(180 * pp[pp < 0.36], 2 * pp[pp < 0.36] / 3, color=style.DARKGREY, lw=0.6, ls=(0, (1, 2)), label=r"small angle, $2p/3$")
summary = {}
for name, mk, mfc, et, ms, zo in (("Q_mom_TM", "o", style.BLUE, "MoM, TM", 3.0, 5), ("Q_mom_TE", "s", "none", "MoM, TE", 5.6, 4)):
    p = np.array(s[name]["p"]); q = np.array(s[name]["Q"]); qk = np.array(s[name]["Q_closed"])
    assert np.allclose(qk, Q(p), rtol=1e-12)
    i = np.argsort(p)
    ax.plot(180 * p[i], q[i], mk, color=style.BLUE, mfc=mfc, ms=ms, label=et, zorder=zo)
    bx.semilogy(180 * p[i], np.abs(q[i] / qk[i] - 1) * 100, marker=mk, ls="-", lw=style.STRIP, color=style.BLUE, mfc=mfc if mfc != "none" else "white", ms=3.4, label=et)
    summary[name] = dict(p=[float("%.4g" % v) for v in p[i]], percent=[float("%.3g" % v) for v in np.abs(q[i] / qk[i] - 1) * 100])
qe = s["Q_max"]
ax.plot([qe["angle_deg"]] * 2, [0, qe["Q"]], color=style.DARKGREY, lw=0.5, ls=(0, (1, 2)))
ax.set_ylim(0, 0.245)
ax.set_ylabel(r"$Q(p)$")
ax.legend(loc="upper right", ncol=2, bbox_to_anchor=(1.0, 1.0))
style.panel_letter(ax, "a")
style.strip_axis(bx, 1e-3, 1e1, lbl="difference (%)")
bx.set_yticks([1e-3, 1e-2, 1e-1, 1]); bx.set_yticklabels(["0.001", "0.01", "0.1", "1"])
bx.set_xlabel(r"flap angle $\gamma=p\pi$ (degrees)")
bx.set_xlim(0, 180); bx.set_xticks(range(0, 181, 30))
bx.legend(loc="upper right", ncol=2)
style.panel_letter(bx, "b")
style.save(fig, "fig04_Qp")
print(summary, qe)
