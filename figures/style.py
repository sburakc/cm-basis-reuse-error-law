# -*- coding: utf-8 -*-
"""style.py -- common style and format check of the figures (matplotlib; LaTeX is not called).

Line rules:
  all data curves 1.1 pt; reference (MoM / full wave) modern blue solid; main method (closed form, prediction) cinnabar dashed (3,2), on top;
  second approximate method dark grey dash-dotted; extra curves green dash-dotted; in sweeps a separate marker for each case (o, triangle, diamond; 3.6 pt);
  every comparison that gives a percentage has a log difference strip below (percent relative to the reference; axis 0.001 % . 0.1 % . 10 %), 0.8 pt, with its own legend.
  Text width 13.7 cm; axes 10 pt, legend 9 pt; vector PDF, fonts embedded.
With GREY_BAND = True the reference is drawn as a thin light grey band (2 pt, [0.72]) and the main method in modern blue (alternative style);
  all figures switch with this single key.
Font: cmr10 of matplotlib + mathtext 'cm' (text.usetex is not needed).
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

GREY_BAND = False

HERE = os.path.dirname(os.path.abspath(__file__))
PILOT = os.path.normpath(os.path.join(HERE, "..", "data"))      # the published json data
OUTDIR = os.path.join(HERE, "out")                               # figure files and format_check.json

BLUE = (0.0, 0.447, 0.698)
CINNABAR = (0.835, 0.369, 0.0)
GREEN = (0.0, 0.62, 0.451)
DARKGREY = (0.25, 0.25, 0.25)
LIGHTGREY = (0.72, 0.72, 0.72)
COLORS3 = (BLUE, CINNABAR, GREEN)             # sweeps with three cases (for example theta_i = 0, 30, 60 degrees)
MARKER3 = ("o", "^", "D")
COLORS6 = (BLUE, CINNABAR, GREEN, DARKGREY, (0.8, 0.475, 0.655), (0.337, 0.706, 0.914))   # six excitations (Okabe-Ito)
MARKER6 = ("o", "^", "D", "s", "v", "P")

WIDTH_CM = 13.7
THICK = 1.1
STRIP = 0.8
MARKER_PT = 3.6

if GREY_BAND:
    REF = dict(color=LIGHTGREY, lw=2.0, ls="-", zorder=1)
    METHOD = dict(color=BLUE, lw=THICK, ls="-", zorder=3)
else:
    REF = dict(color=BLUE, lw=THICK, ls="-", zorder=2)
    METHOD = dict(color=CINNABAR, lw=THICK, ls=(0, (3, 2)), zorder=3)
SECOND = dict(color=DARKGREY, lw=THICK, ls=(0, (5, 1.5, 1, 1.5)), zorder=2.5)
EXTRA = dict(color=GREEN, lw=THICK, ls=(0, (5, 1.5, 1, 1.5)), zorder=2.6)
DASHED = (0, (3, 2))
DASHDOT = (0, (5, 1.5, 1, 1.5))


def J(*route):
    return json.load(open(os.path.join(PILOT, *route)))


def build():
    plt.rcParams.update({
        "font.family": "cmr10", "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
        "font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 9,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "lines.linewidth": THICK, "lines.markersize": MARKER_PT, "lines.markeredgewidth": 0.8,
        "legend.frameon": False, "legend.handlelength": 2.6, "legend.borderaxespad": 0.3, "legend.labelspacing": 0.25,
        "legend.columnspacing": 1.2, "legend.handletextpad": 0.5,
        "pdf.fonttype": 42, "savefig.dpi": 200, "figure.dpi": 100,
    })


def figure(height_cm, nrows=1, ratios=None, sharex=True, **kw):
    """Figure at text width; panels stacked vertically."""
    build()
    fig, ax = plt.subplots(nrows, 1, figsize=(WIDTH_CM / 2.54, height_cm / 2.54), sharex=sharex,
                           gridspec_kw=dict(height_ratios=ratios) if ratios else None, **kw)
    return fig, ax


def strip_axis(ax, lower=1e-3, upper=1e2, lbl="difference (%)"):
    """Log difference strip: percent axis, ticks 0.001 % . 0.1 % . 10 %."""
    ax.set_yscale("log")
    ax.set_ylim(lower, upper)
    sign = [t for t in (1e-5, 1e-3, 1e-1, 1e1) if lower <= t <= upper]
    ax.set_yticks(sign)
    ax.set_yticklabels([("%g" % t) for t in sign])
    ax.yaxis.set_minor_locator(matplotlib.ticker.LogLocator(base=10, subs=(1.0,), numticks=20))
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylabel(lbl)


# Legend background: for figures in which vertical marker lines (such as N_a) pass through the legend; no frame line, white and opaque background (2026-12-05)
LEGEND_BACKGROUND = dict(frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)

LETTER_GAP_PT = 2.5   # smallest gap between the panel letter and the end of an inward tick (pt); 2026-12-05, second check B14-0


def panel_letter(ax, letter, x=0.012, y=0.94, **kw):
    """Panel letter. If x > 0.5 the letter is right-aligned (ha="right"). Its final place is set by letter_place() inside save():
    the letter stays at least (tick length + LETTER_GAP_PT) away from every frame line."""
    t = ax.text(x, y, "(%s)" % letter, transform=ax.transAxes, ha="right" if x > 0.5 else "left", va="top", fontsize=10, **kw)
    t._panel_letter = True
    return t


def letter_place(fig):
    """Moves the panel letters away from the frame and from inward ticks (only if needed, by the smallest shift)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    px = fig.dpi / 72.0
    need = (max(plt.rcParams["xtick.major.size"], plt.rcParams["ytick.major.size"]) + LETTER_GAP_PT) * px
    for ax in fig.axes:
        A = ax.bbox
        for t in ax.texts:
            if not getattr(t, "_panel_letter", False):
                continue
            b = t.get_window_extent(r)
            dx = dy = 0.0
            if b.x1 > A.x1 - need:
                dx = (A.x1 - need) - b.x1
            elif b.x0 < A.x0 + need:
                dx = (A.x0 + need) - b.x0
            if b.y0 < A.y0 + need:
                dy = (A.y0 + need) - b.y0
            elif b.y1 > A.y1 - need:
                dy = (A.y1 - need) - b.y1
            if dx or dy:
                x, y = t.get_position()
                t.set_position((x + dx / A.width, y + dy / A.height))


# ---------------------------------------------------------------------------------------------------------------------
# Format check (by script, without looking at the image): text overflow, text-text overlap, legend-data overlap, font size.
# ---------------------------------------------------------------------------------------------------------------------
def _texts(fig):
    out = []
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        out.append(t)
    return out


def check(fig, name, margin_px=1.0):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fb = fig.bbox
    yz = _texts(fig)
    # tick labels outside the view are not drawn: excluded from the check
    hidden = set()
    for ax in fig.axes:
        for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            lo, hi = min(lim), max(lim)
            tol = 1e-9 * max(abs(lo), abs(hi))
            for tk in list(axis.get_major_ticks()) + list(axis.get_minor_ticks()):
                if not (lo - tol <= tk.get_loc() <= hi + tol):
                    hidden.add(id(tk.label1)); hidden.add(id(tk.label2))
    yz = [t for t in yz if id(t) not in hidden]
    box = []
    for t in yz:
        try:
            b = t.get_window_extent(r)
        except Exception:
            continue
        if b.width <= 0 or b.height <= 0:
            continue
        box.append((t, b))
    overflow = [t.get_text() for t, b in box if b.x0 < fb.x0 - 0.5 or b.x1 > fb.x1 + 0.5 or b.y0 < fb.y0 - 0.5 or b.y1 > fb.y1 + 0.5]
    overlap = []
    for i in range(len(box)):
        for j in range(i + 1, len(box)):
            a, b = box[i][1], box[j][1]
            if a.x0 < b.x1 - margin_px and b.x0 < a.x1 - margin_px and a.y0 < b.y1 - margin_px and b.y0 < a.y1 - margin_px:
                overlap.append((box[i][0].get_text(), box[j][0].get_text()))
    # data points that fall inside the legend box and the in-axes texts (panel letter etc.)
    legend = []
    for ax in fig.axes:
        lg = ax.get_legend()
        boxes = [lg.get_window_extent(r)] if lg is not None else []
        boxes += [t.get_window_extent(r) for t in ax.texts if t.get_visible() and t.get_text().strip()]
        if not boxes:
            continue
        for lb in boxes:
          n_inner = 0
          for ln in ax.lines:
              x, y = ln.get_xdata(orig=False), ln.get_ydata(orig=False)
              try:
                  x = np.asarray(x, float); y = np.asarray(y, float)
              except Exception:
                  continue
              if x.size < 1:
                  continue
              ok = np.isfinite(x) & np.isfinite(y)
              if ax.get_yscale() == "log":
                  ok &= y > 0
              if ax.get_xscale() == "log":
                  ok &= x > 0
              if not ok.any():
                  continue
              if ln.get_transform() != ax.transData:
                  continue
              p = ax.transData.transform(np.column_stack([x[ok], y[ok]]))
              if p.shape[0] > 1 and ln.get_linestyle() not in ("None", "", " "):
                  q = [p]
                  for s in (0.25, 0.5, 0.75):
                      q.append(p[:-1] + s * (p[1:] - p[:-1]))
                  p = np.vstack(q)
              inner = (p[:, 0] > lb.x0) & (p[:, 0] < lb.x1) & (p[:, 1] > lb.y0) & (p[:, 1] < lb.y1)
              n_inner += int(inner.sum())
          legend.append(n_inner)
    fontsizes = sorted(set(round(t.get_fontsize(), 1) for t, _ in box))
    results = dict(figure=name, width_cm=round(fig.get_figwidth() * 2.54, 2), height_cm=round(fig.get_figheight() * 2.54, 2),
                 text_count=len(box), overflow=overflow, overlap=overlap, legend_within_data=legend, text_sizes_pt=fontsizes)
    return results


def save(fig, name, compress=True):
    if compress:
        fig.tight_layout(pad=0.3, h_pad=0.25)
    letter_place(fig)
    s = check(fig, name)
    os.makedirs(OUTDIR, exist_ok=True)
    fig.savefig(os.path.join(OUTDIR, name + ".pdf"))
    fig.savefig(os.path.join(OUTDIR, name + ".png"), dpi=200)
    file = os.path.join(OUTDIR, "format_check.json")
    try:
        allitems = json.load(open(file))
    except Exception:
        allitems = {}
    allitems[name] = s
    json.dump(allitems, open(file, "w"), indent=1, ensure_ascii=False, sort_keys=True)
    case = "CLEAN" if not s["overflow"] and not s["overlap"] and not any(s["legend_within_data"]) else "CHECK"
    print("%s: %s  %.1f x %.1f cm  texts %d  overflow %d  overlap %d  legend-data %s  font sizes %s" % (
        name, case, s["width_cm"], s["height_cm"], s["text_count"], len(s["overflow"]), len(s["overlap"]), s["legend_within_data"], s["text_sizes_pt"]))
    for c in s["overlap"]:
        print("    overlap:", c)
    for c in s["overflow"]:
        print("    overflow:", c)
    plt.close(fig)
    return s


def Lstar(rgb):
    """CIE L* (check for greyscale printing)."""
    def lin(c):
        return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
    Y = 0.2126 * lin(rgb[0]) + 0.7152 * lin(rgb[1]) + 0.0722 * lin(rgb[2])
    return 116 * Y ** (1 / 3) - 16 if Y > 0.008856 else 903.3 * Y


if __name__ == "__main__":
    for name, c in (("blue", BLUE), ("cinnabar", CINNABAR), ("green", GREEN), ("dark grey", DARKGREY), ("light grey", LIGHTGREY),
                  ("purple-pink", COLORS6[4]), ("light blue", COLORS6[5])):
        print("%-10s L* = %.0f" % (name, Lstar(c)))
