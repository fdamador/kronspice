# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The circuit of Kron's Schrödinger network (examples/kron_schrodinger).

(a) The network on the (ρ, z) half-plane for H2+: junctions at ρ_i = (i + ½)h,
    series branches between neighbours, the two protons on the axis midway
    between junctions, the outer boundary shorted to ground (ψ = 0), and the
    AC drive at the junction nearest the bond centre. Drawn coarse (7 × 11);
    the run uses 1950 junctions.
(b) One junction in Kron's form (Phys. Rev. 67, 39, 1945): series inductors of
    admittance ρ_face/(2h²) (kinetic energy), a shunt inductor ρ·V (potential
    energy) and a shunt capacitor ρ (the energy eigenvalue).
(c) The same junction in the dual form kronspice runs (netlists/*.cir):
    series capacitors CS, shunt capacitor CV = ρ(V + V0), shunt inductor
    LB = 1/ρ; every eigenstate is a resonance at ω² = 1/(E + V0).

python examples/kron_schrodinger/viz/plot_circuit.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle

HERE = os.path.dirname(os.path.abspath(__file__))
INK, BLUE, RED, GREY, TEAL = "#1b1b1f", "#2a6fb0", "#b03a48", "#8a8a96", "#127b8a"


def inductor(ax, x0, y0, x1, y1, n=4, color=INK, lw=1.2):
    """Coil of n bumps from (x0, y0) to (x1, y1), horizontal or vertical."""
    if y0 == y1:
        w = (x1 - x0) / n
        for k in range(n):
            ax.add_patch(Arc((x0 + w * (k + 0.5), y0), abs(w), abs(w) * 1.2, theta1=0, theta2=180, color=color, lw=lw))
    else:
        h = (y1 - y0) / n
        for k in range(n):
            ax.add_patch(Arc((x0, y0 + h * (k + 0.5)), abs(h) * 1.2, abs(h), theta1=-90, theta2=90, color=color, lw=lw))


def capacitor(ax, x0, y0, x1, y1, color=INK, lw=1.2, g=0.08, p=0.2):
    if y0 == y1:
        xm = 0.5 * (x0 + x1)
        ax.plot([x0, xm - g], [y0, y0], color=color, lw=lw)
        ax.plot([xm + g, x1], [y0, y0], color=color, lw=lw)
        for s in (-g, g):
            ax.plot([xm + s, xm + s], [y0 - p, y0 + p], color=color, lw=1.8)
    else:
        ym = 0.5 * (y0 + y1)
        ax.plot([x0, x0], [y0, ym - g], color=color, lw=lw)
        ax.plot([x0, x0], [ym + g, y1], color=color, lw=lw)
        for s in (-g, g):
            ax.plot([x0 - p, x0 + p], [ym + s, ym + s], color=color, lw=1.8)


def ground(ax, x, y, color=INK):
    for k, w in enumerate([0.36, 0.24, 0.12]):
        ax.plot([x - w / 2, x + w / 2], [y - 0.09 * k] * 2, color=color, lw=1.2)


def grid_panel(ax):
    nr, nz = 7, 11
    xs = [i + 0.5 for i in range(nr)]
    ys = list(range(nz))
    # axis
    ax.plot([0, 0], [-0.8, nz - 0.2], color=GREY, lw=1.0, ls="--")
    ax.text(0, nz - 0.05, "axis ρ = 0", ha="center", fontsize=8, color=GREY)
    # series branches
    for j in ys:
        for i, x in enumerate(xs):
            if i + 1 < nr:
                ax.plot([x, xs[i + 1]], [j, j], color=BLUE, lw=1.0)
            if j + 1 < nz:
                ax.plot([x, x], [j, j + 1], color=BLUE, lw=1.0)
    # boundary short: outer edge and top/bottom rows tie to the ground rail
    rail = dict(color=INK, lw=2.4)
    ax.plot([nr + 0.3, nr + 0.3], [-0.7, nz - 0.3], **rail)
    ax.plot([0.1, nr + 0.3], [-0.7, -0.7], **rail)
    ax.plot([0.1, nr + 0.3], [nz - 0.3, nz - 0.3], **rail)
    for j in ys:
        ax.plot([xs[-1], nr + 0.3], [j, j], color=BLUE, lw=1.0)
    for x in xs:
        ax.plot([x, x], [0, -0.7], color=BLUE, lw=1.0)
        ax.plot([x, x], [nz - 1, nz - 0.3], color=BLUE, lw=1.0)
    ax.text(nr + 0.45, nz / 2 - 0.5, "short to ground (ψ = 0)", rotation=90, va="center", fontsize=8)
    # junctions
    for j in ys:
        for x in xs:
            ax.add_patch(Circle((x, j), 0.09, color=INK, zorder=3))
    # protons on the axis, midway between junction rows
    for zp in (3.5, 6.5):
        ax.add_patch(Circle((0, zp), 0.22, color=RED, zorder=4))
        ax.text(-0.35, zp, "p⁺", color=RED, ha="right", va="center", fontsize=10)
    ax.annotate("", xy=(-0.65, 6.5), xytext=(-0.65, 3.5), arrowprops=dict(arrowstyle="<->", color=RED, lw=0.9))
    ax.text(-0.75, 5.0, "R = 2 a₀", color=RED, rotation=90, ha="right", va="center", fontsize=8)
    # drive at the junction next to the axis, mid z
    ax.add_patch(Circle((xs[0], 5), 0.2, fill=False, edgecolor=TEAL, lw=2, zorder=5))
    ax.annotate("AC drive I1 (1 A)", xy=(xs[0] + 0.15, 5.1), xytext=(2.2, 8.3), fontsize=8, color=TEAL,
                arrowprops=dict(arrowstyle="->", color=TEAL, lw=1))
    ax.set_xlim(-1.4, nr + 1.0)
    ax.set_ylim(-1.2, nz + 0.4)
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.text(nr / 2, -1.15, "ρ (junctions at (i + ½)h) →", ha="center", fontsize=8)
    ax.text(-1.35, 0, "z →", rotation=90, fontsize=8, va="bottom")
    ax.set_title("(a) the network on the (ρ, z) half-plane (H₂⁺; drawn 7 × 11, run 1950 junctions)", fontsize=9, loc="left")


def cell_panel(ax, dual):
    ax.set_axis_off()
    jx, jy = 2.0, 2.2
    ax.add_patch(Circle((jx, jy), 0.07, color=INK, zorder=3))
    ax.text(jx - 1.65, jy + 0.75, "junction (i, j):\nψ = its voltage", fontsize=8)
    series = capacitor if dual else inductor
    col = BLUE
    # four series branches to neighbours
    series(ax, jx - 1.6, jy, jx - 0.15, jy, color=col)
    series(ax, jx + 0.15, jy, jx + 1.6, jy, color=col)
    series(ax, jx, jy + 0.15, jx, jy + 1.4, color=col) if not dual else capacitor(ax, jx, jy + 0.15, jx, jy + 1.4, color=col)
    for (x, y) in [(jx - 1.6, jy), (jx + 1.6, jy), (jx, jy + 1.4)]:
        ax.add_patch(Circle((x, y), 0.05, color=GREY, zorder=3))
    ax.text(jx - 1.65, jy + 0.35, "to i − 1", fontsize=7, color=GREY)
    ax.text(jx + 1.2, jy + 0.35, "to i + 1", fontsize=7, color=GREY)
    ax.text(jx + 0.2, jy + 1.35, "to j + 1 (and j − 1 below)", fontsize=7, color=GREY)
    # two shunt branches down to ground
    gy = 0.2
    ax.plot([jx, jx], [jy, jy - 0.35], color=INK, lw=1.2)
    ax.plot([jx - 0.6, jx + 0.6], [jy - 0.35, jy - 0.35], color=INK, lw=1.2)
    a, b = jx - 0.6, jx + 0.6
    if dual:
        capacitor(ax, a, jy - 0.35, a, gy, color=RED)
        ax.plot([b, b], [jy - 0.35, jy - 0.55], color=INK, lw=1.2)
        inductor(ax, b, jy - 0.55, b, gy + 0.2, color=TEAL)
        ax.plot([b, b], [gy + 0.2, gy], color=INK, lw=1.2)
        la, lb = "CV = ρ(V + V₀)", "LB = 1/ρ"
        ls = "CS = ρ_face/(2h²)  (series)"
    else:
        ax.plot([a, a], [jy - 0.35, jy - 0.55], color=INK, lw=1.2)
        inductor(ax, a, jy - 0.55, a, gy + 0.2, color=RED)
        ax.plot([a, a], [gy + 0.2, gy], color=INK, lw=1.2)
        capacitor(ax, b, jy - 0.35, b, gy, color=TEAL)
        la, lb = "shunt L: ρ·V\n(potential energy)", "shunt C: ρ\n(energy E)"
        ls = "series L: admittance ρ_face/(2h²)\n(kinetic energy)"
    ax.plot([a, b], [gy, gy], color=INK, lw=1.2)
    ground(ax, jx, gy)
    ax.text(a - 0.12, 1.15, la, ha="right", fontsize=7.5, color=RED)
    ax.text(b + 0.32, 1.15, lb, ha="left", fontsize=7.5, color=TEAL)
    ax.text(jx, 3.95, ls, ha="center", fontsize=7.5, color=BLUE)
    ax.set_xlim(-0.2, 4.2)
    ax.set_ylim(-0.2, 4.3)
    ax.set_aspect("equal")
    t = ("(c) dual form run by kronspice: ω² = 1/(E + V₀)" if dual
         else "(b) one junction in Kron's form (Phys. Rev. 67, 39, 1945)")
    ax.set_title(t, fontsize=9, loc="left")


fig = plt.figure(figsize=(11, 7.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1], hspace=0.25, wspace=0.08)
grid_panel(fig.add_subplot(gs[:, 0]))
cell_panel(fig.add_subplot(gs[0, 1]), dual=False)
cell_panel(fig.add_subplot(gs[1, 1]), dual=True)
fig.savefig(os.path.join(HERE, "circuit.png"), dpi=200, bbox_inches="tight")
print("wrote circuit.png")
