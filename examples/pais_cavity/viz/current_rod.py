# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""One rod that is charged and carries a current from its top to its bottom
(user design, 2026-12-22): its own B circles it (Ampère), so E×B runs along
the rod without a toroid. Current returns in the hull. Prints the numbers."""
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE, CB, CS, CI, INK = "#c0392b", "#1f5fae", "#1b8a4b", "#b87333", "#222222"


def arrow(ax, x0, y0, x1, y1, c, lw=2.6, ms=18, z=8, cs=None):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0,
                                connectionstyle=cs))


def sym(ax, x, y, c, out, r=0.16):
    ax.add_patch(Circle((x, y), r, fc="white", ec=c, lw=2, zorder=8))
    if out:
        ax.add_patch(Circle((x, y), r * 0.35, fc=c, ec=c, zorder=9))
    else:
        d = r * 0.62
        ax.plot([x - d, x + d], [y - d, y + d], c=c, lw=2, zorder=9)
        ax.plot([x - d, x + d], [y + d, y - d], c=c, lw=2, zorder=9)


def side(ax):
    ax.set_xlim(-3.5, 3.5); ax.set_ylim(-0.5, 4.5); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Side view: rod negative, current down", fontsize=14.5, weight="bold", pad=8)
    ax.add_patch(Polygon([(-3.3, 0), (3.3, 0), (2.25, 2.3), (1.6, 2.45), (1.35, 3.3), (0.75, 3.85), (0, 4.0),
                          (-0.75, 3.85), (-1.35, 3.3), (-1.6, 2.45), (-2.25, 2.3)], fc="#f7f8f9", ec=INK, lw=2))
    ax.add_patch(Rectangle((-0.24, 0.05), 0.48, 3.9, fc="#ccd7ec", ec=INK, lw=1.6, zorder=5))
    for y in (0.35, 3.62):
        ax.text(0, y, "−", fontsize=17, weight="bold", ha="center", va="center", zorder=9)
    arrow(ax, 0, 3.35, 0, 0.62, CI, 5, 28, 7)
    ax.text(0.36, 2.98, "current", color=CI, fontsize=12.5, weight="bold", va="center", zorder=9)
    for s in (-1, 1):
        for y in (0.45, 2.05):
            arrow(ax, s * 1.55, y, s * 0.3, y, CE)
        sym(ax, s * 0.75, 1.25, CB, s > 0)
        arrow(ax, s * 1.6, 0.7, s * 1.6, 1.85, CS, 6.5, 30)
    ax.text(1.08, 1.25, "B", color=CB, fontsize=15, weight="bold", ha="center", va="center")
    ax.text(1.72, 0.45, "E", color=CE, fontsize=15, weight="bold", ha="center", va="center")
    ax.text(2.02, 1.4, "E×B", color=CS, fontsize=13, weight="bold", ha="center", va="center")


def top(ax):
    ax.set_xlim(-2.6, 2.6); ax.set_ylim(-2.3, 2.6); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("From above: B wraps round the rod", fontsize=14.5, weight="bold", pad=8)
    ax.add_patch(Circle((0, 0), 2.2, fc="#f7f8f9", ec=INK, lw=2))
    ax.add_patch(Circle((0, 0), 0.36, fc="#ccd7ec", ec=INK, lw=1.6, zorder=5))
    sym(ax, 0, 0, CI, False, 0.2)
    for r in (0.95, 1.4):
        ax.add_patch(Circle((0, 0), r, fc="none", ec=CB, lw=2.2, zorder=3))
        for a in np.radians([22.5, 112.5, 202.5, 292.5]):  # clockwise for a current going away
            x, y = r * math.cos(a), r * math.sin(a)
            arrow(ax, x, y, x + 0.09 * math.sin(a), y - 0.09 * math.cos(a), CB, 2.2, 22, 6)
    for a in np.radians(range(0, 360, 45)):
        arrow(ax, 1.65 * math.cos(a), 1.65 * math.sin(a), 0.45 * math.cos(a), 0.45 * math.sin(a), CE, 1.9, 15, 4)
        b = a + math.pi / 8
        sym(ax, 1.88 * math.cos(b), 1.88 * math.sin(b), CS, True, 0.14)


def signs(ax):
    ax.set_xlim(0, 4); ax.set_ylim(-0.35, 2.6); ax.axis("off")
    ax.set_title("Which way E×B points", fontsize=14.5, weight="bold", pad=8)
    for k, (q, down) in enumerate((("−", True), ("+", False), ("+", True), ("−", False))):
        x, up = 0.5 + k, (q == "−") == down
        ax.add_patch(Rectangle((x - 0.24, 0.35), 0.24, 1.6, fc="#ccd7ec" if q == "−" else "#f2c9c3", ec=INK, lw=1.5))
        arrow(ax, x - 0.12, 1.6 if down else 0.6, x - 0.12, 0.6 if down else 1.6, CI, 4, 20)
        ax.text(x - 0.12, 1.77, q, fontsize=15, weight="bold", ha="center", va="center")
        c = CS if up else "#8a949c"
        arrow(ax, x + 0.2, 0.6 if up else 1.6, x + 0.2, 1.6 if up else 0.6, c, 6.5, 26)
        ax.text(x + 0.04, 2.2, "up" if up else "down", fontsize=14, weight="bold", color=c, ha="center")
        ax.text(x + 0.04, 0.0, f"rod {q}\ncurrent {'down' if down else 'up'}", fontsize=11.5, ha="center", va="center")


fig = plt.figure(figsize=(18, 7.3))
fig.suptitle("One rod doing both jobs: charged, with a current from top to bottom", fontsize=20, weight="bold", y=0.985)
side(fig.add_axes([0.0, 0.09, 0.37, 0.75])); top(fig.add_axes([0.36, 0.09, 0.3, 0.75]))
signs(fig.add_axes([0.67, 0.2, 0.32, 0.56]))
for x, c, s in ((0.16, CE, "E, electric field"), (0.33, CB, "B, magnetic field"), (0.48, CS, "E×B"), (0.6, CI, "current")):
    fig.text(x, 0.025, "▬ " + s, color=c, fontsize=13, weight="bold", ha="center")
fig.text(0.8, 0.025, "⊙ toward you   ⊗ away from you", fontsize=12.5, ha="center")
here = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(here, "current_rod.svg")); fig.savefig(os.path.join(here, "current_rod.png"), dpi=115)

V, I, L, c = 1e6, 2e4, 5.0, 299792458.0
print(f"B at 0.35 m: {2e-7 * I / 0.35 * 1e3:.3g} mT at {I:.0f} A; {2e-7 * 1e5 / 0.35 * 1e3:.4g} mT at 100 kA (toroid of 100 kA-turns: 57.14)")
print(f"power carried up V·I {V * I:.3g} W; field momentum V·I·L/c² {V * I * L / c**2:.3g} N·s")
