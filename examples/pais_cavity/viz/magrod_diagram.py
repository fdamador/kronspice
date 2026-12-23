# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Magnetic rod in the centre with capacitor plates round it (user design,
2026-12-22): flat plates, plates on edge, and the timing that keeps E×B up.
Numbers: `go run ./examples/pais_cavity -magrod`.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE, CB, CX, INK = "#c0392b", "#1f5fae", "#1b8a4b", "#222222"
PLUS, MINUS = "#f3c9c3", "#cfd8ea"


def arrow(ax, x0, y0, x1, y1, c, lw=2.4, ms=18, z=7):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0))


def page(ax, x, y, into, c, r=0.09, z=9):
    ax.add_patch(Circle((x, y), r, fc="white", ec=c, lw=2.2, zorder=z))
    if into:
        d = r * 0.68
        ax.plot([x - d, x + d], [y - d, y + d], c=c, lw=2.2, zorder=z + 1)
        ax.plot([x - d, x + d], [y + d, y - d], c=c, lw=2.2, zorder=z + 1)
    else:
        ax.add_patch(Circle((x, y), r * 0.33, fc=c, ec=c, zorder=z + 1))


def rod_side(ax, title, sub):
    """Rod from y = −1 to 1, B up, with its computed return lines (two end poles)."""
    ax.set_xlim(-2.1, 2.1); ax.set_ylim(-1.75, 1.75); ax.set_aspect("equal"); ax.axis("off")
    x, y = np.meshgrid(np.linspace(-2.1, 2.1, 240), np.linspace(-1.75, 1.75, 200))
    a, b = np.hypot(x, y - 1) ** 3, np.hypot(x, y + 1) ** 3
    bx, by = x / a - x / b, (y - 1) / a - (y + 1) / b
    seeds = [(sx * 0.16 * np.cos(t), 1 + 0.16 * np.sin(t)) for sx in (-1, 1)
             for t in np.radians([-65, -35, -5, 25, 52])]
    ax.streamplot(x, y, bx, by, color="#9db9dc", linewidth=1.3, arrowsize=1.1, start_points=seeds,
                  integration_direction="both", density=30, zorder=1)
    ax.add_patch(Rectangle((-0.11, -1), 0.22, 2, fc="#dfe9f6", ec=INK, lw=1.4, zorder=4))
    arrow(ax, 0, -0.85, 0, 0.88, CB, 4, 26)
    ax.text(0.2, 1.12, "B", color=CB, fontsize=15, weight="bold", zorder=9)
    ax.set_title(title + "\n", fontsize=13.5, weight="bold", color=INK, pad=4)
    ax.text(0, 1.8, sub[0], fontsize=12, color=sub[1], ha="center")


def flat(ax):
    rod_side(ax, "Flat plates at the middle and bottom", ("E×B only circles the rod, at any timing", CE))
    for sx in (-1, 1):
        for yy, fc, s in ((0, PLUS, "+"), (-1, MINUS, "−")):
            ax.add_patch(Rectangle((min(sx * 0.25, sx * 1.35), yy - 0.05), 1.1, 0.1, fc=fc, ec=INK, lw=1.3, zorder=6))
            ax.text(sx * 1.5, yy, s, fontsize=16, weight="bold", ha="center", va="center")
        for xx in (0.42, 1.18):
            arrow(ax, sx * xx, -0.1, sx * xx, -0.9, CE)
        page(ax, sx * 0.8, -0.5, sx > 0, CX, 0.15)
    ax.text(1.28, -0.5, "E", color=CE, fontsize=15, weight="bold", va="center")


def edge(ax):
    rod_side(ax, "Same plates turned on edge", ("E×B points up in the gaps", CX))
    for sx in (-1, 1):
        ax.add_patch(Rectangle((min(sx * 0.3, sx * 1.35), -1), 1.05, 1, fc=MINUS if sx > 0 else PLUS, ec=INK, lw=1.3, alpha=0.8, zorder=3))
        arrow(ax, sx * 1.27, -0.86, sx * 0.4, -0.86, CB, 2.8, 20)
        page(ax, sx * 0.55, -0.42, sx > 0, CE, 0.13)
        arrow(ax, sx * 1.0, -0.72, sx * 1.0, -0.06, CX, 6.5, 28)
        ax.text(sx * 0.82, -1.2, "−" if sx > 0 else "+", fontsize=16, weight="bold", ha="center", va="center")
    ax.text(1.47, -0.5, "plate face,\nfrom the\nmiddle to\nthe bottom", fontsize=10.5, va="center", color=INK)


def above(ax, s, title):
    ax.set_xlim(-2.1, 2.1); ax.set_ylim(-1.8, 1.8); ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(Circle((0, 0), 0.24, fc="#dfe9f6", ec=INK, lw=1.4, zorder=6))
    page(ax, 0, 0, s < 0, CB, 0.14, 7)
    n, h = 6, np.radians(11)
    for k in range(n):
        p = 2 * np.pi * k / n
        for sg in (-1, 1):       # E runs counterclockwise from the − angle side to the + side
            q = p + sg * h
            c = PLUS if sg * s < 0 else MINUS
            ax.plot([0.62 * np.cos(q), 1.6 * np.cos(q)], [0.62 * np.sin(q), 1.6 * np.sin(q)], c=INK, lw=7,
                    solid_capstyle="butt", zorder=3)
            ax.plot([0.63 * np.cos(q), 1.59 * np.cos(q)], [0.63 * np.sin(q), 1.59 * np.sin(q)], c=c, lw=4.6,
                    solid_capstyle="butt", zorder=4)
            ax.text(1.72 * np.cos(q), 1.72 * np.sin(q), "+" if sg * s < 0 else "−", fontsize=13, weight="bold",
                    ha="center", va="center")
        u = np.linspace(-0.8, 0.8, 20) * h * s
        for rr in (1.46,):
            ax.plot(rr * np.cos(p + u), rr * np.sin(p + u), c=CE, lw=2.6, zorder=6)
            e = p + u
            arrow(ax, rr * np.cos(e[-3]), rr * np.sin(e[-3]), rr * np.cos(e[-1]), rr * np.sin(e[-1]), CE, 2.6, 18)
        page(ax, 1.1 * np.cos(p), 1.1 * np.sin(p), False, CX, 0.13)
        m = p + np.pi / n
        a, b = (1.22, 0.5) if s > 0 else (0.5, 1.22)
        arrow(ax, a * np.cos(m), a * np.sin(m), b * np.cos(m), b * np.sin(m), CB, 2.6, 18)
        page(ax, 1.42 * np.cos(m), 1.42 * np.sin(m), True, "#8fbfa3", 0.09)
    ax.set_title(title, fontsize=12.5, color=INK, pad=4)


fig = plt.figure(figsize=(12, 15.8))
gs = fig.add_gridspec(4, 2, height_ratios=[1, 0.05, 1, 0.55], left=0.05, right=0.97, top=0.92, bottom=0.055,
                      hspace=0.17, wspace=0.06)
fig.suptitle("Magnetic rod in the middle, capacitor plates around it", fontsize=19, weight="bold", y=0.988)
flat(fig.add_subplot(gs[0, 0])); edge(fig.add_subplot(gs[0, 1]))
mx = fig.add_subplot(gs[1, :]); mx.axis("off")
mx.text(0.5, 0.1, "Seen from above: E×B is up in the gaps (⊙), and down between the pairs (pale ⊗)", ha="center", fontsize=14, weight="bold",
        transform=mx.transAxes)
above(fig.add_subplot(gs[2, 0]), 1, "First half cycle: rod's B up, E counterclockwise")
above(fig.add_subplot(gs[2, 1]), -1, "Second half cycle: rod's B down, E clockwise")

t = np.linspace(0, 2, 800); w = 2 * np.pi * t
for col, (e, ttl, txt, c) in enumerate([
        (np.sin(w), "Plates driven in step with the rod (0°)", "E×B always up", CX),
        (-np.cos(w), "E made by the rod's own changing B (90°)", "E×B up, then down: average 0", INK)]):
    ax = fig.add_subplot(gs[3, col])
    b = 0.93 * np.sin(w)
    ax.plot(t, e, c=CE, lw=2.3); ax.plot(t, b, c=CB, lw=2.3, ls="--")
    ax.plot(t, e * b / 0.93, c=CX, lw=2.4); ax.fill_between(t, e * b / 0.93, color=CX, alpha=0.25)
    ax.axhline(0, c="#999999", lw=1); ax.set_xlim(0, 2); ax.set_ylim(-1.15, 1.45)
    ax.text(1, 1.17, txt, color=c, fontsize=12, ha="center", weight="bold")
    ax.set_title(ttl, fontsize=12.5); ax.set_yticks([]); ax.set_xticks([0, 0.5, 1, 1.5, 2]); ax.set_xlabel("cycles")
    for k in ("top", "right", "left"):
        ax.spines[k].set_visible(False)

kx = fig.add_axes([0.05, 0.0, 0.92, 0.02]); kx.axis("off"); kx.set_xlim(0, 100); kx.set_ylim(0, 1)
for x, c, lab in [(8, CE, "E, electric field"), (31, CB, "B, magnetic field"), (55, CX, "E×B")]:
    kx.plot([x - 3, x - 0.8], [0.5, 0.5], c=c, lw=4); kx.text(x, 0.5, lab, va="center", fontsize=11)
kx.text(68, 0.5, "⊙ toward you   ⊗ away from you", va="center", fontsize=11)
here = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(here, "magrod_diagram.svg")); fig.savefig(os.path.join(here, "magrod_diagram.png"), dpi=130)
