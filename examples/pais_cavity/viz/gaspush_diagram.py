# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""One-way force on the ship: both designs pushing on a conducting gas.
Numbers: `go run ./examples/pais_cavity -gaspush` and `-polecoil`."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE, CB, CS, CG, CW, INK = "#c0392b", "#1f5fae", "#1b8a4b", "#8e5bb5", "#b87333", "#222222"
PLUS, MINUS, GAS = "#f3c9c3", "#cfd8ea", "#efe6f6"


def arrow(ax, x0, y0, x1, y1, c, lw=2.4, ms=18, z=7):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0))


def page(ax, x, y, into, c, r=0.11, z=9):
    ax.add_patch(Circle((x, y), r, fc="white", ec=c, lw=2.2, zorder=z))
    if into:
        d = r * 0.68
        ax.plot([x - d, x + d], [y - d, y + d], c=c, lw=2.2, zorder=z + 1)
        ax.plot([x - d, x + d], [y + d, y - d], c=c, lw=2.2, zorder=z + 1)
    else:
        ax.add_patch(Circle((x, y), r * 0.33, fc=c, ec=c, zorder=z + 1))


def frame(ax, title, sub):
    ax.set_xlim(-2.3, 2.3); ax.set_ylim(-2.05, 2.15); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=14, weight="bold", color=INK, pad=20)
    ax.text(0, 2.2, sub, fontsize=11.5, ha="center", color=INK)
    arrow(ax, 0, 1.2, 0, 2.05, CS, 9, 36)
    ax.text(0.22, 1.68, "ship", color=CS, fontsize=15, weight="bold", va="center")


def gas_jet(ax, x, top, bot):
    for dx in (-0.22, 0.22):
        arrow(ax, x + dx, top, x + dx, bot, CG, 5, 24)


def toroid(ax):
    frame(ax, "Toroid around the electric rod", "coil current reversed, open top and bottom")
    ax.add_patch(Rectangle((-0.09, -1), 0.18, 2, fc=PLUS, ec=INK, lw=1.4, zorder=4))
    for y in (-0.75, -0.25, 0.25, 0.75):
        ax.text(0, y, "+", ha="center", va="center", fontsize=14, weight="bold", zorder=8)
    for sx in (-1, 1):
        ax.add_patch(Rectangle((min(sx * .45, sx * 1.75), -0.9), 1.3, 1.8, fc=GAS, ec="none", zorder=1))
        for x, d in ((0.45, -1), (1.75, 1)):   # inner wall down, outer wall up
            ax.plot([sx * x] * 2, [-0.9, 0.9], c=CW, lw=3.2, zorder=3)
            arrow(ax, sx * x, -0.12 * d, sx * x, 0.14 * d, CW, 2, 22)
        for y in (-0.9, 0.9):                  # radial turns: spokes with gaps for the gas
            ax.plot([sx * .45, sx * 1.75], [y, y], c=CW, lw=3.2, ls=(0, (1.5, 1.2)), zorder=3)
        for y in (0.62,):
            arrow(ax, sx * 0.16, y, sx * 0.98, y, CE)
            page(ax, sx * 1.3, y, sx < 0, CB)
        gas_jet(ax, sx * 1.1, 0.3, -1.7)
    ax.text(0.7, 0.72, "current", color=CE, fontsize=11.5, ha="center", va="bottom", weight="bold")
    ax.text(1.5, 0.62, "B", color=CB, fontsize=14, weight="bold", va="center")
    ax.text(0, -1.5, "gas", color=CG, fontsize=15, weight="bold", ha="center", va="center")


def plates(ax):
    frame(ax, "Plates on edge around the magnetic rod", "plate polarity reversed, gas only in the gaps")
    ax.add_patch(Rectangle((-0.11, -1), 0.22, 2, fc="#dfe9f6", ec=INK, lw=1.4, zorder=4))
    arrow(ax, 0, -0.85, 0, 0.88, CB, 4, 26)
    ax.text(0.2, 0.55, "B", color=CB, fontsize=14, weight="bold")
    for sx in (-1, 1):
        ax.add_patch(Rectangle((min(sx * .35, sx * 1.65), -1), 1.3, 1, fc=GAS, ec=INK, lw=1.4, zorder=2))
        arrow(ax, sx * 1.58, -0.8, sx * 0.42, -0.8, CB, 2.8, 20)
        page(ax, sx * 0.6, -0.33, sx < 0, CE, 0.13)
        gas_jet(ax, sx * 1.12, -0.1, -1.75)
    ax.text(0.6, 0.1, "current", color=CE, fontsize=11.5, ha="center", va="bottom", weight="bold")
    ax.text(1.72, -0.5, "one gap\non each\nside", fontsize=10.5, va="center", color=INK)
    ax.text(0, -1.5, "gas", color=CG, fontsize=15, weight="bold", ha="center", va="center")


fig = plt.figure(figsize=(12, 11.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.62], left=0.05, right=0.97, top=0.88, bottom=0.095,
                      hspace=0.2, wspace=0.08)
fig.suptitle("Force on the ship that is only up", fontsize=19, weight="bold", y=0.985)
toroid(fig.add_subplot(gs[0, 0])); plates(fig.add_subplot(gs[0, 1]))
t = np.linspace(0, 2, 900)
for col, (f, ttl, txt, c) in enumerate([
        (-np.sin(4 * np.pi * t), "In a vacuum: nothing to push on", "average 0", INK),
        (np.sin(2 * np.pi * t) ** 2, "With conducting gas: current in step with B", "never below zero, average = half the peak", CS)]):
    ax = fig.add_subplot(gs[1, col])
    ax.plot(t, f, c=c, lw=2.6); ax.fill_between(t, f, color=c, alpha=0.2); ax.axhline(0, c="#999999", lw=1)
    if col:
        ax.axhline(0.5, c=c, lw=1.6, ls="--")
    ax.set_xlim(0, 2); ax.set_ylim(-1.15, 1.4); ax.set_yticks([]); ax.set_xticks([0, 0.5, 1, 1.5, 2])
    ax.set_xlabel("cycles"); ax.set_title(ttl, fontsize=13, weight="bold")
    ax.text(1, 1.15, txt, fontsize=12, ha="center", color=c)
    if col:
        ax.text(1, -0.55, "peak per 1,000 A through the gas:\ntoroid 18 N, plates 0.8 N", fontsize=11.5,
                ha="center", va="center", color=INK)
    for k in ("top", "right", "left"):
        ax.spines[k].set_visible(False)
kx = fig.add_axes([0.05, 0.008, 0.92, 0.025]); kx.axis("off"); kx.set_xlim(0, 100); kx.set_ylim(0, 1)
for x, c, lab in [(4, CE, "current through the gas"), (28, CB, "B, magnetic field"), (47, CG, "push on the gas"),
                  (64, CS, "push on the ship")]:
    kx.plot([x - 3, x - 0.8], [0.5, 0.5], c=c, lw=4); kx.text(x, 0.5, lab, va="center", fontsize=11)
kx.text(80, 0.5, "⊙ toward you  ⊗ away", va="center", fontsize=11)
here = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(here, "gaspush_diagram.svg")); fig.savefig(os.path.join(here, "gaspush_diagram.png"), dpi=130)
