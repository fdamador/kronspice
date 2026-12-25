# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The charge outside the craft instead of on its column (user question,
2026-12-22): on the hull's outer skin with the toroid inside or outside it,
and on a separate body. Directions only, not to scale."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE, CB, CS, CW, INK = "#c0392b", "#1f5fae", "#1b8a4b", "#b87333", "#222222"
HULL = [(-1.65, 0), (1.65, 0), (1.12, 1.15), (0.8, 1.22), (0.67, 1.65), (0.37, 1.92), (0, 2.0),
        (-0.37, 1.92), (-0.67, 1.65), (-0.8, 1.22), (-1.12, 1.15)]
PLUS = [(-1.0, -0.16), (0, -0.16), (1.0, -0.16), (1.62, 0.5), (1.36, 1.02), (0.92, 1.55), (0.5, 2.03),
        (-1.62, 0.5), (-1.36, 1.02), (-0.92, 1.55), (-0.5, 2.03)]


def arrow(ax, x0, y0, x1, y1, c, lw=2.4, ms=18, z=8):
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


def craft(ax, title, sub, verdict, vc):
    ax.set_xlim(-3.5, 3.5); ax.set_ylim(-2.2, 3.1); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=15, weight="bold", pad=24)
    ax.text(0, 3.2, sub, fontsize=12, ha="center")
    ax.text(0, -2.1, verdict, fontsize=13.5, weight="bold", color=vc, ha="center")
    ax.add_patch(Polygon(HULL, fc="#f7f8f9", ec=INK, lw=2.2, zorder=3))
    for x, y in PLUS:
        ax.text(x, y, "+", fontsize=15, weight="bold", color=CE, ha="center", va="center", zorder=9)


def inside(ax):
    craft(ax, "Charge on the hull, toroid inside", "E stays outside, B stays inside", "they never meet: E×B = 0", CE)
    for s in (-1, 1):
        ax.add_patch(Rectangle((min(s * 0.2, s * 0.95), 0.2), 0.75, 0.8, fc="#d6e4f5", ec=CW, lw=3, zorder=4))
        sym(ax, s * 0.575, 0.6, CB, s < 0)
        arrow(ax, s * 1.85, 0.55, s * 2.9, 0.7, CE); arrow(ax, s * 1.55, 1.25, s * 2.4, 1.85, CE)
        arrow(ax, s * 0.8, -0.35, s * 1.15, -1.2, CE)
    arrow(ax, 0, 2.15, 0, 2.95, CE)
    ax.text(2.75, 1.0, "E", color=CE, fontsize=15, weight="bold", ha="center", va="center")
    ax.text(0, 0.6, "B", color=CB, fontsize=15, weight="bold", ha="center", va="center", zorder=9)


def outside(ax):
    craft(ax, "Charge on the hull, toroid outside", "the whole ship is now the rod", "E×B up all round the hull", CS)
    for s in (-1, 1):
        ax.add_patch(Rectangle((min(s * 1.85, s * 3.3), -0.15), 1.45, 1.75, fc="#d6e4f5", ec=CW, lw=3.5, zorder=4))
        for y in (0.1, 1.35):
            arrow(ax, s * 1.72, y, s * 2.55, y, CE)
        sym(ax, s * 2.2, 0.72, CB, s < 0, 0.17)
        arrow(ax, s * 2.92, 0.05, s * 2.92, 1.45, CS, 6, 28)
    ax.text(0, 0.75, "no E inside:\ncrew shielded", fontsize=11.5, ha="center", va="center", color="#6b747b", zorder=5)
    ax.text(2.22, 1.13, "E", color=CE, fontsize=13, weight="bold", ha="center", va="center", zorder=9)
    ax.text(2.52, 0.6, "B", color=CB, fontsize=13, weight="bold", ha="center", va="center", zorder=9)


def body(ax):
    craft(ax, "Charge on a separate body outside", "like charges repel", "real one-way push, equal and opposite", CS)
    ax.add_patch(Circle((0, -1.3), 0.27, fc="#f2c9c3", ec=INK, lw=2, zorder=6))
    ax.text(0, -1.31, "+", fontsize=18, weight="bold", color=CE, ha="center", va="center", zorder=9)
    arrow(ax, 0, 2.1, 0, 2.95, CS, 7, 30)
    ax.text(0.25, 2.6, "ship up", color=CS, fontsize=13, weight="bold", va="center")
    arrow(ax, 0.5, -1.05, 0.5, -1.75, CS, 7, 30)
    ax.text(0.75, -1.4, "charge down", color=CS, fontsize=13, weight="bold", va="center")


fig = plt.figure(figsize=(17, 6.9))
fig.suptitle("What if the charge is outside the ship?", fontsize=20, weight="bold", y=0.985)
for k, f in enumerate((inside, outside, body)):
    f(fig.add_axes([0.01 + 0.33 * k, 0.07, 0.32, 0.73]))
for x, c, s in ((0.2, CE, "E, electric field"), (0.38, CB, "B, magnetic field"), (0.56, CS, "E×B or force"), (0.68, CW, "coil")):
    fig.text(x, 0.02, "▬ " + s, color=c, fontsize=13, weight="bold", ha="center")
fig.text(0.85, 0.02, "⊙ toward you   ⊗ away from you", fontsize=12.5, ha="center")
here = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(here, "outside_charge.svg")); fig.savefig(os.path.join(here, "outside_charge.png"), dpi=120)
