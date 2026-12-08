# -*- coding: utf-8 -*-
"""fig01_geometry.py -- problem geometry (schematic; carries no numbers, not to scale).

(a) 2-D strip (width w) + flap (length Delta, angle gamma = p pi); polar coordinates (rho, phi) attached to the edge:
    x - w/2 = -rho cos(phi), y = rho sin(phi)  (paper, eq. (edgecoord)); incidence angle phi_0 = pi/2 + theta_i.
(b) 3-D rectangular plate (L_x x L_y, z = 0) + flap of height Delta along the edge x = L_x/2 (towards +z).
(c) local flap on a part of length ell of the same edge.
Definitions: paper, Sections 2 and 4.
Run: python figures/fig01_geometry.py   (output: figures/out/fig01_geometry.pdf / .png, one line in format_check.json)
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Polygon, FancyArrowPatch
import style

style.build()
fig = plt.figure(figsize=(style.WIDTH_CM / 2.54, 9.6 / 2.54))
axa = fig.add_axes([0.02, 0.47, 0.96, 0.53])
axb = fig.add_axes([0.02, 0.0, 0.47, 0.46])
axc = fig.add_axes([0.51, 0.0, 0.47, 0.46])
for ax in (axa, axb, axc):
    ax.set_aspect("equal"); ax.axis("off")

BLACK = "k"
FLAP = style.CINNABAR


def ok(ax, p0, p1, clr=BLACK, lw=0.7, style_ok="-|>", ms=7, ls="-", z=3):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style_ok, mutation_scale=ms, lw=lw, color=clr, linestyle=ls, zorder=z,
                                 shrinkA=0, shrinkB=0))


# ---------------------------------------------------------------- (a) strip + flap --------------------------------
w, D, gam = 5.2, 1.15, np.radians(30.0)
ex = w / 2
axa.plot([-w / 2, w / 2], [0, 0], color=BLACK, lw=2.2, solid_capstyle="butt", zorder=4)
axa.plot([ex, ex + D * np.cos(gam)], [0, D * np.sin(gam)], color=FLAP, lw=2.2, solid_capstyle="butt", zorder=4)
# axes (from the strip centre)
ok(axa, (-w / 2 - 0.9, 0), (ex + 2.6, 0), lw=0.5, ms=6, z=1)
ok(axa, (0, -0.75), (0, 2.5), lw=0.5, ms=6, z=1)
axa.text(ex + 2.68, 0.0, r"$x$", ha="left", va="center")
axa.text(0.0, 2.55, r"$y$", ha="center", va="bottom")
axa.text(-0.13, -0.17, r"$O$", ha="right", va="top")
# width dimension
yo = -0.52
axa.annotate("", xy=(-w / 2, yo), xytext=(w / 2, yo), arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color=BLACK, mutation_scale=6, shrinkA=0, shrinkB=0))
for xx in (-w / 2, w / 2):
    axa.plot([xx, xx], [yo - 0.1, -0.06], color=BLACK, lw=0.4)
axa.text(-1.2, yo - 0.08, r"$w$", ha="center", va="top")
axa.text(-1.55, 0.12, r"$A$", ha="center", va="bottom")
# flap angle gamma = p pi (between the strip continuation and the flap)
rg = 0.62
axa.add_patch(Arc((ex, 0), 2 * rg, 2 * rg, theta1=0, theta2=np.degrees(gam), lw=0.6, color=BLACK))
axa.text(ex + 1.42, 0.19, r"$\gamma=p\pi$", ha="center", va="center")
# flap length Delta (dimension line parallel to the flap, on the outer side)
nx, ny = -np.sin(gam), np.cos(gam)
of = 0.22   # 5.12: the end of the dimension arrow stays clear of the rho ray (third check)
p0 = (ex + of * nx, of * ny); p1 = (ex + D * np.cos(gam) + of * nx, D * np.sin(gam) + of * ny)
axa.annotate("", xy=p0, xytext=p1, arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color=BLACK, mutation_scale=5, shrinkA=0, shrinkB=0))
# Delta label near the outer end of the dimension line, right of the dashed extension of the incident ray (no overlap)
axa.text(ex + 0.72, 0.94, r"$\Delta$", ha="center", va="center")
# observation point P(rho, phi): phi is measured from the upper face (the -x direction from the edge)
phi = np.radians(48.0); rho = 2.55   # 5.12: 66 -> 48 degrees; the ray stays away from the end of the Delta dimension arrow
P = (ex - rho * np.cos(phi), rho * np.sin(phi))
axa.plot([ex, P[0]], [0, P[1]], color=BLACK, lw=0.7, zorder=2)
axa.plot([P[0]], [P[1]], "o", color=BLACK, ms=2.6, zorder=5)
axa.text(P[0] - 0.08, P[1] + 0.1, r"$P(\rho,\phi)$", ha="center", va="bottom")
axa.text(ex - 0.8 * rho * np.cos(phi) + 0.16, 0.8 * rho * np.sin(phi) + 0.02, r"$\rho$", ha="left", va="center")
rp = 1.05
axa.add_patch(Arc((ex, 0), 2 * rp, 2 * rp, theta1=180 - np.degrees(phi), theta2=180, lw=0.6, color=BLACK))
axa.text(ex - 1.27 * np.cos(phi / 2), 1.27 * np.sin(phi / 2), r"$\phi$", ha="center", va="center")
# incident plane wave: comes from the direction phi_0
phi0 = np.radians(112.0); r0 = 2.95; r1 = 1.95
S = (ex - r0 * np.cos(phi0), r0 * np.sin(phi0)); E = (ex - r1 * np.cos(phi0), r1 * np.sin(phi0))
axa.plot([ex - 0.45 * np.cos(phi0), E[0]], [0.45 * np.sin(phi0), E[1]], color=style.BLUE, lw=0.6, ls=(0, (2, 2)), zorder=2)
ok(axa, S, E, clr=style.BLUE, lw=1.0, ms=8)
axa.text(S[0] + 0.14, S[1] + 0.02, r"$u_i$", ha="left", va="center", color=style.BLUE)
rq = 1.55
axa.add_patch(Arc((ex, 0), 2 * rq, 2 * rq, theta1=180 - np.degrees(phi0), theta2=180 - np.degrees(phi) - 3.5, lw=0.6, color=style.BLUE, ls=(0, (1.5, 1.5))))
axa.add_patch(Arc((ex, 0), 2 * rq, 2 * rq, theta1=180 - np.degrees(phi) + 3.5, theta2=180, lw=0.6, color=style.BLUE, ls=(0, (1.5, 1.5))))
am = np.radians(24.0)
axa.text(ex - 1.8 * np.cos(am), 1.8 * np.sin(am), r"$\phi_0$", ha="center", va="center", color=style.BLUE)
# normal and theta_i
axa.plot([ex, ex], [0, 2.6], color=BLACK, lw=0.4, ls=(0, (1, 2)), zorder=1)
rt = 2.3
axa.add_patch(Arc((ex, 0), 2 * rt, 2 * rt, theta1=180 - np.degrees(phi0), theta2=90, lw=0.6, color=BLACK))
at = np.radians(90 - (np.degrees(phi0) - 90) / 2)
axa.text(ex + 2.56 * np.cos(at), 2.56 * np.sin(at), r"$\theta_i$", ha="center", va="center")
axa.text(-w / 2 - 0.85, 2.6, "(a)", ha="left", va="top")
axa.set_xlim(-w / 2 - 1.0, ex + 3.0); axa.set_ylim(-0.95, 3.05)

# ---------------------------------------------------------------- (b), (c) plate + flap ---------------------------
EX = np.array([0.80, -0.36]); EY = np.array([0.62, 0.40]); EZ = np.array([0.0, 1.0])


def pr(x, y, z=0.0):
    return x * EX + y * EY + z * EZ


def plate(ax, Lx, Ly, Dz, y0, y1, letter, local):
    k = [pr(-Lx / 2, -Ly / 2), pr(Lx / 2, -Ly / 2), pr(Lx / 2, Ly / 2), pr(-Lx / 2, Ly / 2)]
    ax.add_patch(Polygon(k, closed=True, fc=(0.90, 0.90, 0.90), ec=BLACK, lw=0.9, zorder=2))
    f = [pr(Lx / 2, y0), pr(Lx / 2, y1), pr(Lx / 2, y1, Dz), pr(Lx / 2, y0, Dz)]
    ax.add_patch(Polygon(f, closed=True, fc=(0.96, 0.80, 0.68), ec=FLAP, lw=0.9, zorder=4))
    # axis triad (outside the plate, lower left; the plate centre is the origin)
    o = np.array([-1.72, -1.02])
    for v, name, extn, kay in ((EX, r"$x$", 0.50, (0.09, -0.04)), (EY, r"$y$", 0.50, (0.08, 0.06)), (EZ, r"$z$", 0.50, (0.0, 0.10))):
        ok(ax, o, o + extn * v, lw=0.5, ms=5, z=3)
        t = o + extn * v + np.array(kay)
        ax.text(t[0], t[1], name, ha="center", va="center")
    # dimensions
    a = pr(-Lx / 2, -Ly / 2) + np.array([-0.05, -0.16]); b = pr(Lx / 2, -Ly / 2) + np.array([-0.05, -0.16])
    ax.annotate("", xy=a, xytext=b, arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color=BLACK, mutation_scale=5, shrinkA=0, shrinkB=0))
    m = 0.5 * (a + b)
    ax.text(m[0] - 0.12, m[1] - 0.12, r"$L_x$", ha="center", va="top")
    a = pr(-Lx / 2, -Ly / 2) + np.array([-0.13, 0.10]); b = pr(-Lx / 2, Ly / 2) + np.array([-0.13, 0.10])
    ax.annotate("", xy=a, xytext=b, arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color=BLACK, mutation_scale=5, shrinkA=0, shrinkB=0))
    m = 0.5 * (a + b)
    ax.text(m[0] - 0.10, m[1] + 0.12, r"$L_y$", ha="center", va="bottom")
    # Delta
    # for the local flap the dimension arrow is placed outside the corner of the plate (no overlap with the corner edge); thin extension lines
    dx = 0.42 if local else 0.13
    a = pr(Lx / 2, y1) + np.array([dx, 0.0]); b = pr(Lx / 2, y1, Dz) + np.array([dx, 0.0])
    if local:
        for q in (pr(Lx / 2, y1), pr(Lx / 2, y1, Dz)):
            ax.plot([q[0] + 0.04, q[0] + dx + 0.05], [q[1], q[1]], color=BLACK, lw=0.4, zorder=5)
    ax.annotate("", xy=a, xytext=b, arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color=BLACK, mutation_scale=4, shrinkA=0, shrinkB=0))
    ax.text(b[0] + 0.12, b[1] + 0.04, r"$\Delta$", ha="left", va="center")
    if local:
        a = pr(Lx / 2, y0) + np.array([0.10, -0.18]); b = pr(Lx / 2, y1) + np.array([0.10, -0.18])
        ax.annotate("", xy=a, xytext=b, arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color=BLACK, mutation_scale=4, shrinkA=0, shrinkB=0))
        m = 0.5 * (a + b)
        ax.text(m[0] + 0.10, m[1] - 0.10, r"$\ell$", ha="center", va="top")
    # incident wave (indicates the direction)
    s = np.array([-0.42, 1.52]); e = np.array([-0.16, 0.86])
    ok(ax, s, e, clr=style.BLUE, lw=1.0, ms=8)
    ax.text(s[0] - 0.1, s[1] - 0.02, r"$\mathbf{E}^i$", ha="right", va="center", color=style.BLUE)
    ax.text(-2.0, 1.66, "(%s)" % letter, ha="left", va="top")
    ax.set_xlim(-2.1, 2.0); ax.set_ylim(-1.42, 1.72)


plate(axb, 2.0, 2.0, 0.42, -1.0, 1.0, "b", False)
plate(axc, 2.0, 2.0, 0.42, -0.5, 0.5, "c", True)

style.save(fig, "fig01_geometry", compress=False)
