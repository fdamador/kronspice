# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""A domed craft with a centre column, ring coil and wedge-plate floor, matched
to the two designs of polecoil.go and magrod.go. Field directions only, not to scale.
Usage: craft_layout.py [cutaway.png out.png]  (the user's drawing on top; that
drawing is not ours, so it is not kept in the repository)."""
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE, CB, CS, CW, INK = "#c0392b", "#1f5fae", "#1b8a4b", "#b87333", "#222222"


def arrow(ax, x0, y0, x1, y1, c, lw=2.6, ms=18, z=8):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0))


def sym(ax, x, y, c, out, r=0.15):
    ax.add_patch(Circle((x, y), r, fc="white", ec=c, lw=2, zorder=8))
    if out:
        ax.add_patch(Circle((x, y), r * 0.35, fc=c, ec=c, zorder=9))
    else:
        d = r * 0.62
        ax.plot([x - d, x + d], [y - d, y + d], c=c, lw=2, zorder=9)
        ax.plot([x - d, x + d], [y + d, y - d], c=c, lw=2, zorder=9)


def hull(ax, title, verdict, vc, col, sign=""):
    ax.set_xlim(-3.5, 3.5); ax.set_ylim(-0.75, 4.7); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=14, weight="bold", pad=6)
    ax.text(0, -0.5, verdict, fontsize=12.5, weight="bold", color=vc, ha="center")
    ax.add_patch(Polygon([(-3.3, 0), (3.3, 0), (2.25, 2.3), (1.6, 2.45), (1.35, 3.3), (0.75, 3.85), (0, 4.0),
                          (-0.75, 3.85), (-1.35, 3.3), (-1.6, 2.45), (-2.25, 2.3)], fc="#f7f8f9", ec=INK, lw=1.8))
    ax.plot([-1.6, 1.6], [2.45, 2.45], c="#8a949c", lw=1.5)
    ax.text(0.95, 2.95, "crew", fontsize=11, color="#6b747b", ha="center")
    ax.add_patch(Rectangle((-0.2, 0.42), 0.4, 3.75, fc=col, ec=INK, lw=1.5, zorder=6))
    for y in ((0.8, 1.5, 2.2, 2.9, 3.6) if sign else ()):
        ax.text(0, y, sign, fontsize=14, ha="center", va="center", zorder=9)


def flat(ax):
    """The floor stack in series: every gap's E points the same way, up."""
    for k, c in enumerate(("#e9b9b2", "#e4e4e4", "#e4e4e4", "#c5d0e6")):
        y = 0.05 + 0.24 * k
        w = 3.22 - 0.46 * (y + 0.06)
        ax.add_patch(Rectangle((-w, y), 2 * w, 0.06, fc=c, ec=INK, lw=0.7, zorder=3))


def ring(ax):
    """Wound round the axis, current out of the page on the left and into it on
    the right: counterclockwise from above, so B is up inside the ring."""
    for s in (-1, 1):
        x = min(s * 0.95, s * 1.75)
        ax.add_patch(Rectangle((x, 1.8), 0.8, 0.45, fc="#f3e3d2", ec=CW, lw=2, zorder=5))
        for i in (0.22, 0.58):
            sym(ax, x + i, 2.025, CW, s < 0, 0.1)


def drawn(ax):
    hull(ax, "As drawn", "E×B only circles the column", CE, "#dce8f6")
    flat(ax); ring(ax)
    arrow(ax, 0, 0.9, 0, 3.7, CB, 4, 26)
    ax.text(-0.62, 3.3, "B", color=CB, fontsize=15, weight="bold", ha="center")
    for x in (-2.3, -0.95, 0.95, 2.3):
        arrow(ax, x, 0.13, x, 0.75, CE, 2.6, 16)
    ax.text(2.55, 0.45, "E", color=CE, fontsize=15, weight="bold", va="center", ha="center", zorder=9)
    # below the column's middle B comes inward: z × (−x) is toward the viewer on the right
    sym(ax, -1.62, 0.45, CS, False, 0.24); sym(ax, 1.62, 0.45, CS, True, 0.24)
    for t in (-1, 1):
        arrow(ax, t * 2.35, 1.2, t * 0.5, 1.2, CB, 3, 18)


def toroid(ax):
    hull(ax, "Match 1: toroid round the column", "E×B up inside the coil", CS, "#f2c9c3", "+")
    flat(ax)
    for s in (-1, 1):
        x = min(s * 0.65, s * 2.15)
        ax.add_patch(Rectangle((x, 0.65), 1.5, 1.55, fc="#d6e4f5", ec=CW, lw=3.5, zorder=4))
        for y in (0.88, 1.97):
            arrow(ax, s * 0.25, y, s * 1.12, y, CE, 2.4, 15)
        sym(ax, s * 1.05, 1.43, CB, s < 0, 0.17)
        arrow(ax, s * 1.65, 0.85, s * 1.65, 2.05, CS, 6, 28)
    ax.text(1.35, 1.97, "E", color=CE, fontsize=13, weight="bold", va="center", ha="center", zorder=9)
    ax.text(1.05, 1.08, "B", color=CB, fontsize=13, weight="bold", va="center", ha="center", zorder=9)


def edge(ax):
    hull(ax, "Match 2: floor plates on edge", "E×B up in the gaps, down between pairs", CS, "#dce8f6")
    ring(ax)
    arrow(ax, 0, 0.9, 0, 3.7, CB, 4, 26)
    for s, c in ((-1, "#f2c9c3"), (1, "#ccd7ec")):
        x = min(s * 0.45, s * 2.45)
        ax.add_patch(Rectangle((x, 0.1), 2.0, 1.55, fc=c, ec=INK, lw=1.5, zorder=4))
        arrow(ax, s * 2.3, 0.35, s * 0.6, 0.35, CB, 3, 18)
        sym(ax, s * 0.9, 1.05, CE, s < 0, 0.18)
        arrow(ax, s * 1.75, 0.55, s * 1.75, 1.55, CS, 6, 28)
    ax.text(-0.62, 3.3, "B", color=CB, fontsize=15, weight="bold", ha="center")
    ax.text(1.27, 1.05, "E", color=CE, fontsize=13, weight="bold", va="center", ha="center", zorder=9)


here = os.path.dirname(os.path.abspath(__file__))
img = len(sys.argv) > 2
fig = plt.figure(figsize=(16.5, 14.4 if img else 5.6))
if img:
    top = fig.add_axes([0.0, 0.43, 1, 0.52]); im = plt.imread(sys.argv[1])
    top.imshow(im, cmap="gray", extent=(0, 680, 481, 0)); top.set_xlim(-10, 1000); top.set_ylim(481, 0); top.axis("off")
    for p, c in (([(330, 45), (358, 45), (358, 195), (330, 195)], CE),
                 ([(313, 228), (372, 228), (372, 338), (313, 338)], CE),
                 ([(273, 243), (301, 212), (301, 268), (273, 285)], CW),
                 ([(382, 233), (408, 251), (408, 285), (382, 262)], CW), ([(408, 251), (466, 242), (474, 277), (408, 285)], CW),
                 ([(260, 440), (400, 440), (525, 420), (533, 447), (430, 470), (330, 476), (260, 474)], CB),
                 ([(318, 345), (352, 345), (520, 418), (400, 438), (285, 440)], CB)):
        top.add_patch(Polygon(p, fc=c, alpha=0.33, ec=c, lw=2))
    for (x, y), (tx, ty), s, c, ha in (
            ((358, 90), (690, 60), "Centre column\n= our rod", CE, "left"),
            ((470, 258), (690, 200), "Ring coil round the column\n= our coil", CW, "left"),
            ((527, 435), (690, 420), "Floor of stacked wedge plates\n= our capacitor plates", CB, "left")):
        top.annotate(s, (x, y), (tx, ty), fontsize=15, weight="bold", color=c, ha=ha, va="center",
                     arrowprops=dict(arrowstyle="-", color=c, lw=2))
    fig.suptitle("Matching the craft to our two designs", fontsize=20, weight="bold", y=0.985)
h, b = (0.36, 0.045) if img else (0.86, 0.09)
for k, f in enumerate((drawn, toroid, edge)):
    f(fig.add_axes([0.01 + 0.33 * k, b, 0.32, h]))
for x, c, s in ((0.2, CE, "E, electric field"), (0.38, CB, "B, magnetic field"), (0.56, CS, "E×B"), (0.68, CW, "coil")):
    fig.text(x, 0.018, "▬ " + s, color=c, fontsize=13, weight="bold", ha="center")
fig.text(0.85, 0.018, "⊙ toward you   ⊗ away from you", fontsize=12.5, ha="center")
if img:
    fig.savefig(sys.argv[2], dpi=110)
else:
    fig.savefig(os.path.join(here, "craft_layout.svg")); fig.savefig(os.path.join(here, "craft_layout.png"), dpi=120)
