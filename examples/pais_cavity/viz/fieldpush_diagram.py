# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Steady push on a planet's and on the Sun's fields, without gas.
Numbers: `go run ./examples/pais_cavity -fieldpush`."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE0 = "#c0392b"
CI, CB, CS, INK, SUN = "#c0392b", "#1f5fae", "#1b8a4b", "#222222", "#e0a100"


def arrow(ax, x0, y0, x1, y1, c, lw=2.4, ms=18, z=7):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0))


def ship(ax):
    """The domed craft with its centre column holding the wire."""
    ax.add_patch(Polygon([(-1.5, -0.75), (1.5, -0.75), (1.0, 0.45), (0.72, 0.52), (0.6, 0.95), (0.32, 1.22), (0, 1.3),
                          (-0.32, 1.22), (-0.6, 0.95), (-0.72, 0.52), (-1.0, 0.45)], fc="#eef0f3", ec=INK, lw=2, zorder=4))
    ax.plot([0, 0], [-0.75, 1.3], c="#b87333", lw=6, zorder=5)


def panel(ax, title, sub):
    ax.set_xlim(-2.2, 2.2); ax.set_ylim(-1.5, 2.0); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=14, weight="bold", pad=20)
    ax.text(0, 2.07, sub, fontsize=11.5, ha="center", color=INK)


def bfield(ax):
    for x in (-1.95, 1.95):
        for y in (-0.2, 0.7, 1.6):
            ax.add_patch(Circle((x, y), 0.08, fc="white", ec=CB, lw=1.6, zorder=3))
            ax.add_patch(Circle((x, y), 0.028, fc=CB, ec=CB, zorder=4))
    ax.text(1.95, 1.15, "B", color=CB, fontsize=14, weight="bold", ha="center", va="center")


def closed(ax):
    panel(ax, "Current returns inside the ship", "the two pushes cancel")
    bfield(ax); ship(ax)
    arrow(ax, 0, 0.75, 0, -0.35, CI, 3.5, 24)
    for t in (-1, 1):
        ax.plot([0, t * 1.28], [-0.62, -0.62], c=CI, lw=2, zorder=6)
        ax.plot([t * 1.28, t * 0.88], [-0.62, 0.34], c=CI, lw=2, zorder=6)
        ax.plot([t * 0.88, 0], [0.34, 0.9], c=CI, lw=2, zorder=6)
        arrow(ax, t * 1.13, -0.26, t * 0.98, 0.1, CI, 2, 18)
    arrow(ax, -0.08, 0.1, -0.75, 0.1, CS, 7, 26, 9)
    arrow(ax, 1.2, -0.42, 1.85, -0.42, CS, 5, 20, 9); arrow(ax, -1.18, -0.42, -0.53, -0.42, CS, 5, 20, 9)
    ax.text(0, -1.15, "force on the ship: almost 0", color=CE0, fontsize=13, weight="bold", ha="center")


def opened(ax):
    panel(ax, "Current leaves through the column's ends", "and returns through the plasma already in space")
    bfield(ax); ship(ax)
    arrow(ax, 0, 0.75, 0, -0.35, CI, 3.5, 24)
    for x in (-0.5, 0, 0.5):
        arrow(ax, x * 1.2, 1.88, x * 0.25, 1.36, CI, 1.8, 15)
        arrow(ax, x * 0.25, -0.8, x * 1.2, -1.32, CI, 1.8, 15)
    ax.text(0.3, 0.1, "current", color=CI, fontsize=12, weight="bold", va="center", zorder=9)
    arrow(ax, -0.1, 0.1, -1.65, 0.1, CS, 8, 32, 9)
    ax.text(-1.35, -1.15, "one-way force", color=CS, fontsize=13, weight="bold", ha="center")


def sun(ax):
    """Seen from above the Sun's north pole. Spiral B outward and trailing;
    current toward the viewer: z × B points outward and forward."""
    panel(ax, "Push on the Sun's magnetic field", "ship seen from above, its column toward you")
    ax.add_patch(Circle((-1.95, -1.2), 0.42, fc="#ffe08a", ec=SUN, lw=2, zorder=5))
    ax.text(-1.95, -1.2, "Sun", fontsize=12, ha="center", va="center", zorder=6)
    r = np.linspace(0.44, 4.6, 120)
    for t0 in np.radians([35, 60, 85, 110, 135, 10, -15]):
        t = t0 - r / 3.0  # 45° at r = 3, the ship's distance
        x, y = -1.95 + r * np.cos(t), -1.2 + r * np.sin(t)
        k = (abs(x) < 2.15) & (y > -1.45) & (y < 1.85)
        x, y = x[k], y[k]
        ax.plot(x, y, c=CB, lw=1.6, alpha=0.75, zorder=3)
        if len(x) > 40:
            arrow(ax, x[34], y[34], x[36], y[36], CB, 1.6, 16, 4)
    ax.text(-0.95, 1.35, "Sun's B", color=CB, fontsize=12, weight="bold", ha="center", bbox=dict(fc="white", ec="none", pad=1), zorder=6)
    r0, t = 3.0, np.radians(38)
    x0, y0 = -1.95 + r0 * np.cos(t), -1.2 + r0 * np.sin(t)
    ax.add_patch(Circle((x0, y0), 0.3, fc="#d5d9de", ec=INK, lw=1.5, zorder=8))
    ax.add_patch(Circle((x0, y0), 0.13, fc="white", ec=CI, lw=2.4, zorder=9))
    ax.add_patch(Circle((x0, y0), 0.045, fc=CI, ec=CI, zorder=10))
    ax.text(x0 - 0.38, y0 - 0.42, "current\ntoward you", color=CI, fontsize=11, weight="bold", ha="center", va="center",
            bbox=dict(fc="white", ec="none", pad=1), zorder=7)
    f = t + np.pi / 4
    arrow(ax, x0 + 0.33 * np.cos(f), y0 + 0.33 * np.sin(f), x0 + 1.15 * np.cos(f), y0 + 1.15 * np.sin(f), CS, 8, 32)
    ax.text(x0 + 0.55, y0 + 1.0, "force", color=CS, fontsize=14, weight="bold", ha="center",
            bbox=dict(fc="white", ec="none", pad=1), zorder=6)


fig = plt.figure(figsize=(17, 11))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.95], left=0.02, right=0.98, top=0.88, bottom=0.05,
                      hspace=0.2, wspace=0.06)
fig.suptitle("Pushing on outside fields with the wire inside the ship", fontsize=20, weight="bold", y=0.985)
closed(fig.add_subplot(gs[0, 0])); opened(fig.add_subplot(gs[0, 1])); sun(fig.add_subplot(gs[0, 2]))
ax = fig.add_subplot(gs[1, :])
rows = [("Weight of the 10 t ship", 9.81e4, "98,000 N", INK),
        ("Column at 20,000 A, close to Jupiter", 42, "42 N", CS),
        ("Column at 20,000 A, low Earth orbit", 3, "3 N", CS),
        ("Column at 1 A, low Earth orbit", 1.5e-4, "0.00015 N", "#8a949c"),
        ("Hull at 1 MV near the ground", 0.0153, "0.015 N", "#8a949c"),
        ("Column at 20,000 A, Sun's B, at 1/10 of Earth's distance", 0.0355, "0.036 N", CS),
        ("Column at 20,000 A, Sun's B, at Earth's distance", 5e-4, "0.0005 N", "#8a949c"),
        ("Hull at 1 MV in the Sun's E, at Earth's distance", 3.06e-7, "0.0000003 N", "#8a949c"),
        ("Magnetic rod, steady 0.1 T, over Earth's pole", 7.1e-8, "0.00000007 N", "#8a949c"),
        ("Toroid with the electric rod", None, "0", "#8a949c")]
rows.sort(key=lambda w: -(w[1] or 0))
lo = 1e-9
for i, (n, v, lab, c) in enumerate(rows):
    y = -i
    if v:
        ax.barh(y, np.log10(v / lo), height=0.62, color=c)
    ax.text((np.log10(v / lo) if v else 0) + 0.12, y, lab, va="center", fontsize=12, color=INK)
ax.set_yticks([-i for i in range(len(rows))]); ax.set_yticklabels([r[0] for r in rows], fontsize=12)
ax.set_xlim(0, 15.6); ax.set_xticks([]); ax.tick_params(length=0)
ax.set_title("Steady force with a 5 m wire in the column (each step to the right is a much larger force: logarithmic scale)", fontsize=12)
for k in ("top", "right", "bottom"):
    ax.spines[k].set_visible(False)
p = ax.get_position(); ax.set_position([0.33, 0.03, 0.6, p.height + 0.02])
here = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(here, "fieldpush_diagram.svg")); fig.savefig(os.path.join(here, "fieldpush_diagram.png"), dpi=130)
