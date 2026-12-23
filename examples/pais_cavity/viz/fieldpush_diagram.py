# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Steady push on a planet's field and on the Sun's light, without gas.
Numbers: `go run ./examples/pais_cavity -fieldpush`."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CI, CB, CS, INK, SUN = "#c0392b", "#1f5fae", "#1b8a4b", "#222222", "#e0a100"


def arrow(ax, x0, y0, x1, y1, c, lw=2.4, ms=18, z=7):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0))


def ship(ax, x, y):
    ax.add_patch(Ellipse((x, y), 0.62, 0.2, fc="#d5d9de", ec=INK, lw=1.5, zorder=9))
    ax.add_patch(Ellipse((x, y + 0.08), 0.26, 0.17, fc="#eef1f4", ec=INK, lw=1.3, zorder=8))


def panel(ax, title, sub):
    ax.set_xlim(-2.2, 2.2); ax.set_ylim(-1.5, 2.0); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=14, weight="bold", pad=20)
    ax.text(0, 2.07, sub, fontsize=11.5, ha="center", color=INK)


def planet(ax):
    """Seen from above the north pole: B toward the viewer, orbit counterclockwise."""
    panel(ax, "Push on the planet's magnetic field", "long wire hanging from the ship, seen from above the north pole")
    ax.add_patch(Circle((0, -3.1), 2.55, fc="#d8e8dc", ec=INK, lw=1.5, zorder=2))
    ax.text(0, -1.05, "planet", fontsize=13, ha="center", color=INK, zorder=5)
    for x in (-1.75, -1.05, 1.05, 1.75):
        for y in (0.25, 0.95, 1.6):
            ax.add_patch(Circle((x, y), 0.07, fc="white", ec=CB, lw=1.6, zorder=3))
            ax.add_patch(Circle((x, y), 0.025, fc=CB, ec=CB, zorder=4))
    ax.text(1.45, 1.27, "planet's B", color=CB, fontsize=12, weight="bold", ha="center", va="center")
    ax.plot([0, 0], [-0.25, 1.35], c="#b87333", lw=3.5, zorder=5)
    arrow(ax, 0, 1.0, 0, 0.35, CI, 3.5, 24)
    ax.text(0.14, 0.62, "steady\ncurrent", color=CI, fontsize=12, weight="bold", va="center")
    ship(ax, 0, 1.45)
    arrow(ax, -0.12, 0.6, -0.95, 0.6, CS, 8, 32)
    ax.text(-1.3, 0.6, "force", color=CS, fontsize=14, weight="bold", ha="center", va="center",
            bbox=dict(fc="white", ec="none", pad=1), zorder=6)


def sun(ax):
    panel(ax, "Push on the Sun's electromagnetic field", "its light, reflected by a large thin mirror")
    ax.add_patch(Circle((-3.0, 0.25), 1.35, fc="#ffe08a", ec=SUN, lw=2, zorder=2))
    ax.text(-1.94, 0.25, "Sun", fontsize=13, ha="center", va="center", zorder=5)
    for y in (-0.55, -0.1, 0.35, 0.8, 1.25):
        arrow(ax, -1.45, y, 0.36, y, SUN, 2.2, 18)
    for y in (-0.33, 0.13, 0.58, 1.02):
        arrow(ax, 0.36, y, -0.75, y, SUN, 1.4, 14)
    ax.plot([0.42, 0.42], [-0.95, 1.55], c=INK, lw=4, zorder=6)
    ax.text(0.42, 1.66, "mirror", fontsize=12, ha="center", color=INK)
    for y in (-0.95, 1.55):
        ax.plot([0.42, 1.0], [y, 0.3], c="#888888", lw=1.1, zorder=4)
    ship(ax, 1.1, 0.3)
    arrow(ax, 1.45, 0.3, 2.15, 0.3, CS, 8, 32)
    ax.text(1.78, 0.0, "force", color=CS, fontsize=14, weight="bold", ha="center")


fig = plt.figure(figsize=(12, 10.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.82], left=0.05, right=0.97, top=0.9, bottom=0.075,
                      hspace=0.22, wspace=0.08)
fig.suptitle("Pushing on outside fields, with no gas", fontsize=19, weight="bold", y=0.985)
planet(fig.add_subplot(gs[0, 0])); sun(fig.add_subplot(gs[0, 1]))
ax = fig.add_subplot(gs[1, :])
rows = [("Weight of the 10 t ship", 9.81e4, "98,000 N", INK),
        ("10 km wire, 10 A, close to Jupiter", 42, "42 N", CS),
        ("1 km² mirror at Earth's distance", 9.08, "9 N", CS),
        ("10 km wire, 10 A, low Earth orbit", 3, "3 N", CS),
        ("Hull at 1 MV near the ground", 0.0153, "0.015 N", "#8a949c"),
        ("10 km wire, 10 A, in the Sun's magnetic field", 5e-4, "0.0005 N", "#8a949c"),
        ("Magnetic rod, steady 0.1 T, over Earth's pole", 7.1e-8, "0.00000007 N", "#8a949c"),
        ("Toroid with the electric rod", None, "0", "#8a949c")]
lo = 1e-9
for i, (n, v, lab, c) in enumerate(rows):
    y = -i
    if v:
        ax.barh(y, np.log10(v / lo), height=0.62, color=c)
    ax.text((np.log10(v / lo) if v else 0) + 0.12, y, lab, va="center", fontsize=12, color=INK)
ax.set_yticks([-i for i in range(len(rows))]); ax.set_yticklabels([r[0] for r in rows], fontsize=12)
ax.set_xlim(0, 15.6); ax.set_xticks([]); ax.tick_params(length=0)
ax.set_title("Steady force on the ship (each step to the right is a much larger force: logarithmic scale)", fontsize=12)
for k in ("top", "right", "bottom"):
    ax.spines[k].set_visible(False)
p = ax.get_position(); ax.set_position([0.36, 0.03, 0.61, p.height + 0.02])
here = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(here, "fieldpush_diagram.svg")); fig.savefig(os.path.join(here, "fieldpush_diagram.png"), dpi=130)
