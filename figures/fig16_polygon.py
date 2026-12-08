# -*- coding: utf-8 -*-
"""fig16_polygon.py — polygon test: polygon of the prior work, eps(N), preregistered law <-> measured floor.
Style: figures/style.py (called unchanged).  Text in the figure is in English.
Input: data/polygon/results/analysis_full_s1.json, eps_curves.json, law_full_s1.json
Output: figures/out/fig16_polygon.pdf, .png  + figures/out/fig16_polygon_check.json (overlap check of the text boxes)
Usage: python figures/fig16_polygon.py [law form: L0 | Lq]"""
import os, sys, json
import numpy as np
THIS = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(THIS, "..", "data", "polygon", "results")       # the published results
FIGDIR = os.path.join(THIS, "out")                                   # figure files
sys.path.insert(0, THIS)
import style                                                     # noqa: E402
import matplotlib.pyplot as plt                                 # noqa: E402
from matplotlib.patches import Polygon                          # noqa: E402
sys.path.insert(0, os.path.join(THIS, "..", "src"))
import polygon_geometry as geo                                            # noqa: E402

J = lambda name: json.load(open(os.path.join(DATA, name)))
PORT = {"Pa": (0.25, 0.294), "Pb": (0.25, 0.60), "Pc": (-0.72, -0.30)}


def make_figure(form="L0"):
    style.build()
    an = J("analysis_full_s1.json"); law = J("law_full_s1.json")
    U = an["excitation"]
    fig = plt.figure(figsize=(style.WIDTH_CM / 2.54, 14.8 / 2.54))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.36], hspace=0.27, left=0.118, right=0.968, top=0.985, bottom=0.075)
    gs_top = gs[0].subgridspec(1, 2, width_ratios=[0.86, 1.0], wspace=0.36)
    axa = fig.add_subplot(gs_top[0, 0]); axb = fig.add_subplot(gs_top[0, 1])
    gs_lower = gs[1].subgridspec(2, 1, height_ratios=[1.0, 0.62], hspace=0.0)
    axc = fig.add_subplot(gs_lower[0, 0]); axd = fig.add_subplot(gs_lower[1, 0], sharex=axc)

    # (a) geometry (axes of the prior work: x / lambda, y / lambda)
    frm = geo.Frame()
    axa.add_patch(Polygon(geo.A_OUTER, closed=True, fc=(0.88, 0.88, 0.88), ec="k", lw=0.8, zorder=1))
    axa.add_patch(Polygon(geo.A_HOLE, closed=True, fc="w", ec="k", lw=0.8, zorder=2))
    axa.add_patch(Polygon(geo.B_MM, closed=True, fc="none", ec=style.DARKGREY, lw=0.8, ls=(0, (3, 2)), zorder=3))
    p4, p5 = geo.A_OUTER[3], geo.A_OUTER[4]
    axa.plot([p4[0], p5[0]], [p4[1], p5[1]], color=style.CINNABAR, lw=2.4, solid_capstyle="butt", zorder=4)
    for name, c in PORT.items():
        r = frm.c0 + np.array(c) @ frm.R
        axa.plot(r[0], r[1], "o", ms=4.6, mfc=style.BLUE, mec="w", mew=1.0, zorder=7)
        axa.annotate(name[1], r, xytext=(-3, -11) if name == "Pb" else (4, -1), textcoords="offset points", fontsize=9, color=style.BLUE, va="center", ha="center" if name == "Pb" else "left")
    axa.text(1.76, 0.86, "$A$", fontsize=10, ha="center", va="center"); axa.text(1.21, 0.87, "$B$", fontsize=10, color=style.DARKGREY, ha="center", va="center")
    axa.annotate("flap", xy=0.5 * (p4 + p5) + np.array([-0.015, 0.02]), xytext=(0.02, 1.47), fontsize=10, color=style.CINNABAR,
                 arrowprops=dict(arrowstyle="-", lw=0.6, color=style.CINNABAR, shrinkA=1, shrinkB=1))
    axa.text(p4[0] - 0.05, p4[1] + 0.07, "$P_4$", fontsize=10, ha="right", va="bottom"); axa.text(p5[0] - 0.04, p5[1] - 0.01, "$P_5$", fontsize=10, ha="right", va="center")
    axa.set_aspect("equal"); axa.set_xlim(-0.27, 2.12); axa.set_ylim(0.12, 1.90)
    axa.set_xticks([0, 0.5, 1, 1.5, 2]); axa.set_yticks([0.5, 1, 1.5])
    axa.set_xlabel(r"$x/\lambda$"); axa.set_ylabel(r"$y/\lambda$")
    axa.text(0.04, 0.085, "(a)", transform=axa.transAxes, fontsize=10)

    # (b) eps(N), E1
    EPS = J("eps_curves.json")                    # eps(N) curves of the runs (taken from their .npz files)
    zi = {q: np.array(v) for q, v in EPS["inplane_d22"].items()}
    k = 0
    N = np.arange(1, 102)
    for D, ms in ((0.02, "o"), (0.05, "^"), (0.1, "D")):
        z = {q: np.array(v) for q, v in EPS["run_full_s1_d22_g90_D%g" % D].items()}; e = z["eps"][:, k]
        axb.semilogy(N[:len(e)], e, color=style.BLUE, lw=style.THICK, zorder=2, marker=ms, markevery=(8, 12), ms=style.MARKER_PT, mfc="w")
        y = law["table"]["D%g" % D][form + "_d22"]["tau"][k]
        axb.plot([58, 104], [y, y], color="k", lw=0.9, ls=style.DASHED, zorder=4)
    e = zi["D1_extension_D0.05_eps"][:, k]; axb.semilogy(N[:len(e)], e, **{**style.SECOND, "color": "0.25"})
    e = zi["D3_prior_B_eps"][:, k]; axb.semilogy(N[:len(e)], e, **{**style.EXTRA, "color": "0.55"})
    axb.set_xlim(0, 104); axb.set_ylim(3e-8, 2.0); axb.set_xticks([0, 25, 50, 75, 100]); axb.set_yticks([1e-6, 1e-4, 1e-2, 1])
    axb.set_xlabel(r"number of modes $N$"); axb.set_ylabel(r"error $\varepsilon(N)$")
    h = [plt.Line2D([], [], color=style.BLUE, lw=style.THICK, marker=ms, ms=style.MARKER_PT, mfc="w") for ms in ("D", "^", "o")] + \
        [plt.Line2D([], [], color="k", lw=style.THICK, ls=style.DASHED),
         plt.Line2D([], [], **{**{kk: v for kk, v in style.SECOND.items() if kk != "zorder"}, "color": "0.25"}), plt.Line2D([], [], **{**{kk: v for kk, v in style.EXTRA.items() if kk != "zorder"}, "color": "0.55"})]
    axb.legend(h, [r"flap, $\Delta=0.1\lambda$", r"flap, $\Delta=0.05\lambda$", r"flap, $\Delta=0.02\lambda$", "law", "in-plane strip", "structure $B$"], loc="lower left", ncol=1, fontsize=9, handlelength=2.2,
               handletextpad=0.5, borderaxespad=0.3, labelspacing=0.25)
    axb.text(0.50, 0.90, "(b)", transform=axb.transAxes, fontsize=10)

    # (c) floor: measurement (marker) and preregistered law (line);  (d) ratio
    FP = np.array(an["Delta"]); Dy = np.array(law["Delta"])
    axd.axhline(1.0, color="k", lw=0.5, zorder=1)
    for i, u in enumerate(U):
        yv = np.array([law["table"]["D%g" % D][form + "_d22"]["tau"][i] for D in Dy])
        axc.loglog(Dy, yv, color=style.COLORS6[i], lw=style.THICK, ls=style.DASHED, zorder=2)
        m = np.array([an["case"]["D%g" % D]["tau"]["mesh_value"][i] for D in FP])
        axc.loglog(FP, m, ls="none", marker=style.MARKER6[i], ms=style.MARKER_PT + (1.6 if u == "E4" else 0.6), mfc=(style.COLORS6[i] if u == "E2" else "none" if u == "E4" else "w"), mec=style.COLORS6[i], color=style.COLORS6[i], zorder=(5 if u == "E2" else 3), label=u)
        yy = np.array([law["table"]["D%g" % D][form + "_d22"]["tau"][i] for D in FP])
        axd.semilogx(FP, m / yy, ls="-", lw=style.STRIP, marker=style.MARKER6[i], ms=style.MARKER_PT + (1.4 if u in ("E4", "E6") else 0.0), mfc=(style.COLORS6[i] if u == "E2" else "none" if u in ("E4", "E6") else "w"), mec=style.COLORS6[i], color=style.COLORS6[i], zorder=(4 if u == "E2" else 2))
    axc.set_ylabel(r"floor $\tau$"); axc.set_ylim(0.002, 0.2); axc.set_yticks([0.01, 0.1])
    axc.legend(loc="upper left", ncol=3, fontsize=9, columnspacing=1.0, handletextpad=0.2)
    axc.text(0.955, 0.08, "(c)", transform=axc.transAxes, fontsize=10)
    plt.setp(axc.get_xticklabels(), visible=False); plt.setp(axc.get_xticklabels(minor=True), visible=False)
    axd.set_ylim(0.915, 1.10); axd.set_yticks([0.95, 1.0, 1.05]); axd.set_yticklabels(["0.95", "1", "1.05"])
    axd.set_ylabel("floor / law"); axd.set_xlabel(r"flap length $\Delta/\lambda$")
    axd.text(0.045, 1.052, "E2, E4", fontsize=9, ha="center", va="center"); axd.text(0.045, 0.945, "E1, E3, E5, E6", fontsize=9, ha="center", va="center")
    axd.set_xlim(0.0135, 0.112); axd.set_xticks([0.015, 0.02, 0.03, 0.05, 0.07, 0.1]); axd.set_xticklabels(["0.015", "0.02", "0.03", "0.05", "0.07", "0.1"]); axd.minorticks_off()
    axd.text(0.015, 0.10, "(d)", transform=axd.transAxes, fontsize=10)
    os.makedirs(FIGDIR, exist_ok=True)
    name = "fig16_polygon" + ("" if form == "L0" else "_" + form)
    fig.savefig(os.path.join(FIGDIR, name + ".pdf")); fig.savefig(os.path.join(FIGDIR, name + ".png"), dpi=200)
    # overlap check of the text boxes (text-text) and overflow outside the axes
    fig.canvas.draw(); rn = fig.canvas.get_renderer()
    pole = []
    for ax in (axa, axb, axc, axd):
        axb_ = ax.get_window_extent(rn)
        for t in ax.texts + [ax.xaxis.label, ax.yaxis.label] + ax.get_xticklabels() + ax.get_yticklabels() + (ax.get_legend().get_texts() if ax.get_legend() else []):
            if t.get_visible() and t.get_text():
                b = t.get_window_extent(rn)
                if t in ax.get_xticklabels() and not (axb_.x0 - 2 <= 0.5 * (b.x0 + b.x1) <= axb_.x1 + 2):
                    continue                                    # marker text outside the visible range
                if t in ax.get_yticklabels() and not (axb_.y0 - 2 <= 0.5 * (b.y0 + b.y1) <= axb_.y1 + 2):
                    continue
                pole.append((t.get_text(), b.x0, b.y0, b.x1, b.y1))
    ovl = []
    for i in range(len(pole)):
        for j in range(i + 1, len(pole)):
            a, b = pole[i], pole[j]
            if min(a[3], b[3]) - max(a[1], b[1]) > 1 and min(a[4], b[4]) - max(a[2], b[2]) > 1:
                ovl.append((a[0], b[0]))
    W, H = fig.canvas.get_width_height()
    ovf = [k0[0] for k0 in pole if k0[1] < 0 or k0[2] < 0 or k0[3] > W or k0[4] > H]
    # text-line check: texts inside the axes and the legend box against the plotted curves (display coordinates, dense sampling)
    txl = []; lovf = []
    for axn, ax in (("a", axa), ("b", axb), ("c", axc), ("d", axd)):
        boxes = [("text:" + t.get_text(), t.get_window_extent(rn)) for t in ax.texts if t.get_visible() and t.get_text()]
        lg = ax.get_legend()
        if lg is not None:
            lb = lg.get_window_extent(rn); ab = ax.get_window_extent(rn)
            boxes.append(("legend", lb))
            if lb.x0 < ab.x0 - 1 or lb.x1 > ab.x1 + 1 or lb.y0 < ab.y0 - 1 or lb.y1 > ab.y1 + 1:
                lovf.append(axn)
        for ln in list(ax.lines) + list(ax.patches):
            if hasattr(ln, "get_xydata"):
                xy = ln.get_xydata()
                if len(xy) < 2 or not ln.get_visible() or ln.get_linestyle() in ("None", "", " "):
                    continue
                with np.errstate(all="ignore"):
                    p = ax.transData.transform(xy)
            else:
                try:
                    vv = ln.get_path().vertices; p = ln.get_patch_transform().transform(vv); p = ax.transData.transform(p); p = np.vstack([p, p[:1]])
                except Exception:
                    continue
            p = p[np.all(np.isfinite(p), axis=1)]
            if len(p) < 2:
                continue
            sg = np.concatenate([np.linspace(p[i], p[i + 1], 12, endpoint=False) for i in range(len(p) - 1)] + [p[-1:]])
            for adk, cf in boxes:
                inner = (sg[:, 0] > cf.x0 + 1) & (sg[:, 0] < cf.x1 - 1) & (sg[:, 1] > cf.y0 + 1) & (sg[:, 1] < cf.y1 - 1)
                if inner.any():
                    txl.append((axn, adk, ln.get_label()))
    json.dump(dict(text_count=len(pole), overlap=ovl, overflow=ovf, text_line=txl, legend_overflow=lovf, min_fontsize=min(t.get_fontsize() for ax in (axa, axb, axc, axd) for t in ax.texts)),
              open(os.path.join(FIGDIR, name + "_check.json"), "w"), indent=1, ensure_ascii=False)
    print("figure:", name, "| text", len(pole), "| overlap", ovl, "| overflow", ovf, "| text-line", txl, "| legend overflow", lovf)


if __name__ == "__main__":
    make_figure(sys.argv[1] if len(sys.argv) > 1 else "L0")
