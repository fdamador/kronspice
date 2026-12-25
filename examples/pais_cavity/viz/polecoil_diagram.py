# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Electric rod in the middle of a toroidal coil: E, B and E×B over both half
cycles (user's geometry, 2026-12-22). Numbers from
`go run ./examples/pais_cavity -polecoil`.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE, CB, CX, CW, INK = "#c0392b", "#1f5fae", "#1b8a4b", "#b87333", "#222222"


def arrow(ax, x0, y0, x1, y1, c, lw=2.2, ms=16, z=5):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms,
                                shrinkA=0, shrinkB=0))


def page(ax, x, y, into, c, r=0.085):
    """⊗ into the page, ⊙ out of the page."""
    ax.add_patch(Circle((x, y), r, fc="white", ec=c, lw=2, zorder=6))
    if into:
        d = r * 0.68
        ax.plot([x - d, x + d], [y - d, y + d], c=c, lw=2, zorder=7)
        ax.plot([x - d, x + d], [y + d, y - d], c=c, lw=2, zorder=7)
    else:
        ax.add_patch(Circle((x, y), r * 0.33, fc=c, ec=c, zorder=7))


def pole(ax, s):
    ax.add_patch(Rectangle((-0.07, -1.0), 0.14, 2.0, fc="#f3c9c3" if s > 0 else "#cfd8ea",
                           ec=INK, lw=1.4, zorder=4))
    for y in (-0.8, -0.27, 0.27, 0.8):
        ax.text(0, y, "+" if s > 0 else "−", ha="center", va="center", fontsize=14,
                weight="bold", color=INK, zorder=8)


def frame(ax, title):
    ax.set_xlim(-2.05, 2.05); ax.set_ylim(-1.5, 1.62); ax.set_aspect("equal"); ax.axis("off")
    ax.plot([0, 0], [-1.45, 1.45], c="#aaaaaa", lw=1, ls=(0, (6, 4)), zorder=0)
    ax.set_title(title, fontsize=12, color=INK, pad=2)


TILT = np.radians(28)  # viewing angle above the horizon


def proj(x, y, z):
    """Orthographic view from the front, tilted down by TILT (y points away)."""
    return x, z * np.cos(TILT) + y * np.sin(TILT)


def view3d(ax):
    ax.set_xlim(-2.2, 2.2); ax.set_ylim(-1.75, 2.0); ax.set_aspect("equal"); ax.axis("off")
    R, r, H = 1.25, 0.52, 1.55
    u = np.linspace(0, 2 * np.pi, 60)

    def turns(front):
        for ph in np.radians(np.arange(5, 365, 10)):
            if (np.sin(ph) < 0) != front:
                continue
            q = R + r * np.cos(u)
            px, py = proj(q * np.cos(ph), q * np.sin(ph), r * np.sin(u))
            ax.fill(px, py, fc="#fbf3ea", ec="none", alpha=0.5, zorder=8 if front else 1)
            ax.plot(px, py, c=CW, lw=1.7, zorder=9 if front else 2, alpha=1 if front else 0.7)

    turns(False)
    b, t = proj(0, 0, -H)[1], proj(0, 0, H)[1]
    ax.add_patch(Rectangle((-0.1, b), 0.2, t - b, fc="#f3c9c3", ec=INK, lw=1.4, zorder=5))
    for y in np.linspace(b + 0.2, t - 0.17, 6):
        ax.text(0, y, "+", ha="center", va="center", fontsize=14, weight="bold", zorder=6)
    turns(True)
    # B along the ring's centre line (counterclockwise from above).
    for a0, a1 in [(205, 245), (295, 335)]:
        p = np.radians(np.linspace(a0, a1, 40))
        px, py = proj(R * np.cos(p), R * np.sin(p), 0 * p)
        ax.plot(px, py, c="white", lw=7, zorder=10)
        ax.plot(px, py, c=CB, lw=3.5, zorder=11)
        arrow(ax, px[-2], py[-2], px[-1] + (px[-1] - px[-2]), py[-1] + (py[-1] - py[-2]), CB, 3.5, 26, 12)
    for sx in (-1, 1):
        arrow(ax, sx * 0.14, 1.18, sx * 0.78, 1.18, CE, 2.6, 20, 12)
        arrow(ax, sx * 1.3, -0.4, sx * 1.3, 0.5, CX, 7, 28, 13)
    ax.text(0.98, 1.14, "E", color=CE, fontsize=15, weight="bold", va="center", ha="right")
    ax.text(1.45, 0.72, "E×B", color=CX, fontsize=15, weight="bold")
    ax.text(-0.42, -1.12, "B", color=CB, fontsize=15, weight="bold", ha="center", zorder=13,
            bbox=dict(fc="white", ec="none", pad=2))
    ax.set_title("The rod in the middle of the toroid", fontsize=12.5, color=INK, pad=2)


def top(ax):
    ax.set_xlim(-2.2, 2.2); ax.set_ylim(-1.95, 1.95); ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(Circle((0, 0), 1.7, fc="#fbf3ea", ec=CW, lw=3, zorder=1))
    ax.add_patch(Circle((0, 0), 0.6, fc="white", ec=CW, lw=3, zorder=2))
    ax.add_patch(Circle((0, 0), 0.16, fc="#f3c9c3", ec=INK, lw=1.4, zorder=8))
    ax.text(0, -0.01, "+", ha="center", va="center", fontsize=14, weight="bold", zorder=9)
    for d in np.radians(np.arange(0, 360, 45)):
        c, n = np.cos(d), np.sin(d)
        arrow(ax, 0.2 * c, 0.2 * n, 0.9 * c, 0.9 * n, CE, 2.2, 16, 7)
        e = d + np.radians(22.5)
        page(ax, 1.45 * np.cos(e), 1.45 * np.sin(e), False, CX, 0.13)
    for a0 in (10, 100, 190, 280):
        p = np.radians(np.linspace(a0, a0 + 68, 40))
        px, py = 1.13 * np.cos(p), 1.13 * np.sin(p)
        ax.plot(px, py, c=CB, lw=3, zorder=5)
        arrow(ax, px[-2], py[-2], 2 * px[-1] - px[-2], 2 * py[-1] - py[-2], CB, 3, 22, 6)
    ax.set_title("From above: B circles the rod, E×B comes up at you", fontsize=12.5, color=INK, pad=2)


def toroidal(ax, s, title):
    pole(ax, s)
    for sx in (-1, 1):
        xi, xo, zb, zt = 0.42, 1.62, -0.9, 0.9
        # Shade by |B| ∝ 1/r, zero outside the winding.
        rr = np.linspace(xi, xo, 200)[None, ::sx]
        ax.imshow(xi / rr, extent=(min(sx * xi, sx * xo), max(sx * xi, sx * xo), zb, zt),
                  cmap="Blues", vmin=0, vmax=1.9, aspect="equal", zorder=0.5)
        ax.add_patch(Rectangle((min(sx * xi, sx * xo), zb), xo - xi, zt - zb, fc="none",
                               ec=CW, lw=3, zorder=1))
        d = s
        arrow(ax, sx * xi, -0.1 * d, sx * xi, 0.14 * d, CW, 2, 20)
        arrow(ax, sx * xo, 0.1 * d, sx * xo, -0.14 * d, CW, 2, 20)
        for y in (-0.6, 0.6):
            a, b = (0.12, 0.8) if s > 0 else (0.8, 0.12)
            arrow(ax, sx * a, y, sx * b, y, CE)
            page(ax, sx * 1.0, y, (sx > 0) == (s > 0), CB, 0.1)
        arrow(ax, sx * 1.33, -0.62, sx * 1.33, 0.68, CX, 6, 26)
    frame(ax, title)


fig = plt.figure(figsize=(12, 15.5))
gs = fig.add_gridspec(4, 2, height_ratios=[1.15, 0.05, 0.95, 0.62], left=0.05, right=0.97, top=0.925,
                      bottom=0.06, hspace=0.16, wspace=0.05)
fig.suptitle("Electric rod in the middle of a toroidal coil", fontsize=19, weight="bold", y=0.988)
fig.text(0.51, 0.95, "E and B oscillate in step, so E×B points up in both half cycles",
         ha="center", fontsize=13.5, color=CX)
view3d(fig.add_subplot(gs[0, 0]))
top(fig.add_subplot(gs[0, 1]))
mx = fig.add_subplot(gs[1, :]); mx.axis("off")
mx.text(0.5, 0.2, "Cut through the middle: B (blue shading) is only inside the toroid, strongest near the rod", ha="center", fontsize=14, weight="bold",
        transform=mx.transAxes)
toroidal(fig.add_subplot(gs[2, 0]), 1, "First half cycle: rod +")
toroidal(fig.add_subplot(gs[2, 1]), -1, "Second half cycle: rod −, coil current reversed")

t = np.linspace(0, 2, 800)
ax = fig.add_subplot(gs[3, 0])
ax.plot(t, np.sin(2 * np.pi * t), c=CE, lw=2.4)
ax.plot(t, 0.93 * np.sin(2 * np.pi * t), c=CB, lw=2.4, ls="--")
ax.fill_between(t, np.sin(2 * np.pi * t) ** 2, color=CX, alpha=0.25)
ax.plot(t, np.sin(2 * np.pi * t) ** 2, c=CX, lw=2.4)
ax.text(0.76, -1.24, "E and B reverse together", color=INK, fontsize=11, ha="center")
ax.text(1.26, 1.1, "E×B: always up", color=CX, fontsize=11, ha="center")
ax.set_title("Fields over two cycles", fontsize=12)
bx = fig.add_subplot(gs[3, 1])
bx.plot(t, -np.sin(4 * np.pi * t), c=INK, lw=2.4)
bx.fill_between(t, -np.sin(4 * np.pi * t), color="#888888", alpha=0.25)
bx.text(1.0, 1.1, "up as often as down: average 0 (peak ±0.005 N here)", fontsize=11, ha="center")
bx.set_title("Force on the whole ship in vacuum", fontsize=12)
for a in (ax, bx):
    a.axhline(0, c="#999999", lw=1); a.set_ylim(-1.45, 1.4); a.set_xlim(0, 2)
    a.set_yticks([]); a.set_xticks([0, 0.5, 1, 1.5, 2]); a.set_xlabel("cycles")
    for k in ("top", "right", "left"):
        a.spines[k].set_visible(False)

kx = fig.add_axes([0.05, 0.0, 0.92, 0.022]); kx.axis("off"); kx.set_xlim(0, 100); kx.set_ylim(0, 1)
for x, c, lab in [(4, CE, "E, electric field"), (24, CB, "B, magnetic field"), (45, CX, "E×B"),
                  (56, CW, "coil current")]:
    kx.plot([x - 3, x - 0.8], [0.5, 0.5], c=c, lw=4); kx.text(x, 0.5, lab, va="center", fontsize=11)
kx.text(72, 0.5, "⊙ toward you   ⊗ away from you", va="center", fontsize=11)
here = os.path.dirname(os.path.abspath(__file__))
fig.savefig(os.path.join(here, "polecoil_diagram.svg"))
fig.savefig(os.path.join(here, "polecoil_diagram.png"), dpi=130)
