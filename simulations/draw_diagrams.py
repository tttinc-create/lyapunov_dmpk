"""Feynman diagrams for bottom_exponent.md, Appendix D.8.

Writes figures/diagrams_rules.svg, diagrams_mean.svg, diagrams_ladder.svg.
Usage: draw_diagrams.py [output directory [directory for PNG copies]]
"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "figures")
PNG = sys.argv[2] if len(sys.argv) > 2 else None   # optional directory for PNG copies
K = "#1a1a1a"      # lines
C = "#b3261e"      # contractions
plt.rcParams.update({"mathtext.fontset": "cm", "font.size": 11})


def line(ax, x0, x1, y, thick=False, arrow=True, back=False):
    lw = 3.0 if thick else 1.3
    ax.plot([x0, x1], [y, y], color=K, lw=lw, solid_capstyle="butt", zorder=2)
    if arrow:
        xm = 0.5 * (x0 + x1)
        d = -0.01 if back else 0.01
        ax.add_patch(FancyArrowPatch((xm - d, y), (xm + d, y), arrowstyle="-|>", mutation_scale=11 + 4 * thick,
                                     color=K, lw=0, zorder=3))


def dot(ax, x, y):
    ax.plot([x], [y], "o", color=C, ms=5, zorder=4)


def arc(ax, x0, x1, y, h=None, down=False):
    """dashed contraction between two vertices on the same line"""
    w = x1 - x0
    h = 0.9 * w if h is None else 2 * h
    ax.add_patch(Arc((0.5 * (x0 + x1), y), w, h, theta1=180 if down else 0, theta2=360 if down else 180,
                     color=C, lw=1.3, ls=(0, (3, 2)), zorder=1))
    dot(ax, x0, y); dot(ax, x1, y)


def rung(ax, xu, xl, yu, yl):
    ax.plot([xu, xl], [yu, yl], color=C, lw=1.3, ls=(0, (3, 2)), zorder=1)
    dot(ax, xu, yu); dot(ax, xl, yl)


def txt(ax, x, y, s, **kw):
    kw.setdefault("ha", "center"); kw.setdefault("va", "center")
    ax.text(x, y, s, **kw)


def canvas(w, h):
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, w); ax.set_ylim(0, h); ax.axis("off")
    return fig, ax


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".svg"), facecolor="white")
    if PNG:
        fig.savefig(os.path.join(PNG, name + ".png"), dpi=160, facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- rules
fig, ax = canvas(9.6, 3.9)
y = 3.2
txt(ax, 0.25, y + 0.45, "(a)", ha="left")
line(ax, 0.4, 2.0, y); txt(ax, 0.4, y - 0.25, r"$x'$"); txt(ax, 2.0, y - 0.25, r"$x$")
txt(ax, 3.9, y, r"$=\ \mathcal{G}_0(x-x')=\mathrm{sgn}(x-x')\,e^{-|S||x-x'|}E_{\mp}$", ha="center")
txt(ax, 6.05, y + 0.45, "(b)", ha="left")
line(ax, 6.2, 7.8, y, thick=True); txt(ax, 8.6, y, r"$=\ \bar{\mathcal{G}}(x-x')$")

y = 2.0
txt(ax, 0.25, y + 0.45, "(c)", ha="left")
line(ax, 0.4, 0.9, y, arrow=False); line(ax, 1.5, 2.0, y, arrow=False); dot(ax, 1.2, y)
ax.plot([0.9, 1.5], [y, y], color=K, lw=1.3)
txt(ax, 1.2, y - 0.27, r"$x$")
txt(ax, 3.3, y, r"$=\ \dot X(x)$, integrated over $x$")
txt(ax, 6.05, y + 0.45, "(d)", ha="left")
ax.plot([6.2, 7.8], [y - 0.15, y - 0.15], color=K, lw=1.3)
arc(ax, 6.55, 7.45, y - 0.15)
txt(ax, 7.0, y - 0.15, r"$Q$", bbox=dict(fc="white", ec="none", pad=1.5), zorder=5)
txt(ax, 8.75, y, r"$=\ \mathbb{E}[dX\,Q\,dX]/dx$")

# ribbon picture of the contraction
y = 0.75
txt(ax, 0.25, y + 0.5, "(e)", ha="left")
x0, x1, gap = 1.3, 3.3, 0.11
for (xa, xb) in ((0.4, x0), (x1, 4.2)):
    ax.plot([xa, xb], [y, y], color=K, lw=1.3)
ax.plot([x0, x1], [y, y], color=K, lw=1.3)
th = np.linspace(0, np.pi, 80)
for r, col in ((0.5 * (x1 - x0) + gap, K), (0.5 * (x1 - x0) - gap, K)):
    ax.plot(0.5 * (x0 + x1) + r * np.cos(th), y + 0.07 + 0.42 * r * np.sin(th), color=C, lw=1.0)
txt(ax, x0 - gap, y - 0.2, r"$i$", fontsize=10); txt(ax, x1 + gap, y - 0.2, r"$i$", fontsize=10)
txt(ax, x0 + gap, y - 0.2, r"$j$", fontsize=10); txt(ax, x1 - gap, y - 0.2, r"$j$", fontsize=10)
txt(ax, 0.5 * (x0 + x1), y - 0.22, r"$Q_{jj}$, summed over $j$", fontsize=10)
txt(ax, 6.9, y + 0.05, "each contraction: factor $1/N$, joins the outer indices\n"
    "and closes the inner ones into a loop (factor $N$)", fontsize=10)
save(fig, "diagrams_rules")

# ---------------------------------------------------------------- mean
fig, ax = canvas(9.6, 4.3)
y = 3.6
line(ax, 0.3, 1.5, y, thick=True); txt(ax, 1.8, y, "=")
line(ax, 2.1, 3.3, y); txt(ax, 3.6, y, "+")
line(ax, 3.9, 4.7, y, arrow=False)
ax.plot([4.7, 5.9], [y, y], color=K, lw=3.0, solid_capstyle="butt"); arc(ax, 4.7, 5.9, y)
line(ax, 5.9, 7.1, y, thick=True, arrow=False)
txt(ax, 8.35, y + 0.1, r"$\Sigma=\mathbb{E}[dX\,\bar{\mathcal{G}}(0)\,dX]/dx$", fontsize=10)
txt(ax, 5.3, y - 0.3, r"$\Sigma$")

y = 1.9
xs = [0.3, 2.7, 5.1, 7.5]
labels = [r"$O(1)$", r"$O(1)$, in $\Sigma$", r"$O(1)$, reducible", r"$O(1/N)$, dropped"]
for k, x0 in enumerate(xs):
    line(ax, x0, x0 + 1.9, y, arrow=False)
    txt(ax, x0 + 0.95, y - 0.75, labels[k], fontsize=10)
    txt(ax, x0 - 0.05, y + 0.85, "(%s)" % "abcd"[k], ha="left")
arc(ax, xs[0] + 0.5, xs[0] + 1.4, y)
arc(ax, xs[1] + 0.25, xs[1] + 1.65, y); arc(ax, xs[1] + 0.65, xs[1] + 1.25, y)
arc(ax, xs[2] + 0.2, xs[2] + 0.85, y); arc(ax, xs[2] + 1.05, xs[2] + 1.7, y)
arc(ax, xs[3] + 0.25, xs[3] + 1.25, y); arc(ax, xs[3] + 0.65, xs[3] + 1.65, y)
txt(ax, xs[0] + 0.5, y - 0.25, r"$x_1$", fontsize=9); txt(ax, xs[0] + 1.4, y - 0.25, r"$x_1$", fontsize=9)
for xx, lab in zip((0.25, 0.65, 1.25, 1.65), ("x_1", "x_2", "x_2", "x_1")):
    txt(ax, xs[1] + xx, y - 0.25, "$%s$" % lab, fontsize=9)
for xx, lab in zip((0.2, 0.85, 1.05, 1.7), ("x_1", "x_1", "x_2", "x_2")):
    txt(ax, xs[2] + xx, y - 0.25, "$%s$" % lab, fontsize=9)
for xx, lab in zip((0.25, 0.65, 1.25, 1.65), ("x_1", "x_2", "x_1", "x_2")):
    txt(ax, xs[3] + xx, y - 0.25, "$%s$" % lab, fontsize=9)
txt(ax, 4.8, 0.45, "the horizontal direction is the order of the matrix product, not the position: "
    "the two ends of a dashed line sit at the same $x$", fontsize=9.5)
save(fig, "diagrams_mean")

# ---------------------------------------------------------------- ladder
fig, ax = canvas(9.6, 4.6)
yu, yl = 3.9, 3.0


def pair(x0, x1, rungs=(), thick=True, cross=False, label=None, src=True):
    ax.plot([x0, x1], [yu, yu], color=K, lw=3.0 if thick else 1.3, solid_capstyle="butt")
    ax.plot([x0, x1], [yl, yl], color=K, lw=3.0 if thick else 1.3, solid_capstyle="butt")
    if src:
        ax.plot([x1, x1], [yl, yu], color=K, lw=1.0)
        txt(ax, x1 + 0.17, 0.5 * (yu + yl), r"$\rho$")
    for r in rungs:
        if isinstance(r, tuple): rung(ax, r[0], r[1], yu, yl)
        else: rung(ax, r, r, yu, yl)
    if label: txt(ax, 0.5 * (x0 + x1), yl - 0.4, label, fontsize=10)


txt(ax, 0.75, 0.5 * (yu + yl), r"$\mathcal{R}(x)\ =$")
pair(1.5, 2.7); txt(ax, 3.2, 0.5 * (yu + yl), "+")
pair(3.6, 5.2, rungs=(4.4,)); txt(ax, 5.7, 0.5 * (yu + yl), "+")
pair(6.1, 8.3, rungs=(6.85, 7.6)); txt(ax, 8.95, 0.5 * (yu + yl), r"$+\ \cdots$")
txt(ax, 1.5, yu + 0.25, r"$x$", fontsize=9); txt(ax, 2.7, yu + 0.25, r"$0$", fontsize=9)
txt(ax, 1.15, yu, r"$\bar{\mathcal{G}}$", fontsize=10); txt(ax, 1.15, yl, r"$\bar{\mathcal{G}}^\dagger$", fontsize=10)
txt(ax, 4.4, yl - 0.25, r"$x'$", fontsize=9)
txt(ax, 6.85, yl - 0.25, r"$x''$", fontsize=9); txt(ax, 7.6, yl - 0.25, r"$x'$", fontsize=9)

yu, yl = 1.75, 0.85
txt(ax, 0.25, yu + 0.45, "(a)", ha="left")
ax.plot([0.5, 1.5], [yu, yu], color=K, lw=1.3); ax.plot([0.5, 1.5], [yl, yl], color=K, lw=1.3)
rung(ax, 1.0, 1.0, yu, yl)
txt(ax, 1.3, 0.5 * (yu + yl), r"$\mathcal{R}$")
txt(ax, 3.0, 0.5 * (yu + yl), r"$=\ \mathcal{N}[\mathcal{R}]=\mathbb{E}[dX\,\mathcal{R}\,dX^\dagger]/dx$", fontsize=10.5)
txt(ax, 5.45, yu + 0.45, "(b)", ha="left")
pair(5.7, 7.9, rungs=((6.4, 7.2), (7.2, 6.4)), label=None)
txt(ax, 8.75, 0.5 * (yu + yl), r"$O(1/N)$," + "\ndropped", fontsize=10)
txt(ax, 6.4, yu + 0.25, r"$x''$", fontsize=9); txt(ax, 7.2, yu + 0.25, r"$x'$", fontsize=9)
txt(ax, 6.4, yl - 0.25, r"$x'$", fontsize=9); txt(ax, 7.2, yl - 0.25, r"$x''$", fontsize=9)
save(fig, "diagrams_ladder")
print("written to", os.path.abspath(OUT))
