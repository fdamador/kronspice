# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""One of the variant's 20 oil cans with its Marx generator, as a schematic.

    python examples/flux_squeeze_ship/viz/plot_marx_can.py

The can (grounded, oil filled, 20 cm across, 2 m tall) is the outer box. The
Marx generator inside it is drawn upright as it stands in the can, stage 1 at
the bottom: in each stage the capacitor CS with its lead (RS, LS) from the
low node a_k (left rail) to the high node b_k (right rail); grounding
resistors RA up the left rail, charging resistors RB up the right rail; the
spark gap AGk from b_k to a_{k+1}; stray capacitance from every node to the
can wall. Stage 20's top leaves through the bushing. Values from marx.go.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plot_schematics import (BLUE, GREY, INK, RED, TEAL, capacitor, dot, gap, ground, inductor,  # noqa: E402
                             label, resistor, wire)

OIL, CAN = "#f6ecc4", "#7d7d88"


def marx_can(ax, x0=0.0, y0=0.0, labels=True):
    """Can with the generator inside; returns the bushing's top point."""
    W, xl, xr = 7.2, x0 + 1.6, x0 + 5.6   # can width, left and right rails
    rows = [1, 2, 3, None, 19, 20]
    dy = 2.2
    ys = [y0 + 1.2 + dy * i for i in range(len(rows))]
    H = ys[-1] + 2.4 - y0
    ax.add_patch(FancyBboxPatch((x0, y0), W, H, boxstyle="round,pad=0,rounding_size=0.3",
                                fc=OIL, ec=CAN, lw=3.5, zorder=0))
    ax.add_patch(Rectangle((x0 + W / 2 - 0.35, y0 + H - 0.1), 0.7, 0.55, fc="#e4e4ea", ec=INK, lw=1.2, zorder=1))
    if labels:
        label(ax, x0 + W + 0.25, y0 + H - 0.3, "oil can, grounded\n20 cm across, 2 m tall", CAN, size=8)
    for i, (k, y) in enumerate(zip(rows, ys)):
        if k is None:
            label(ax, (xl + xr) / 2, y, "⋮   stages 4–18   ⋮", ha="center", size=10)
            for x in (xl, xr):
                wire(ax, [(x, y - dy + 0.3), (x, y + dy - 0.3)], GREY, ls=":")
            continue
        # stage: a_k (left) — CS — RS — LS — b_k (right)
        capacitor(ax, xl, y, xl + 1.2, y, BLUE)
        resistor(ax, xl + 1.2, y, xl + 2.5, y, n=4, a=0.12, lead=0.15)
        inductor(ax, xl + 2.5, y, xr, y, n=3, lead=0.12)
        dot(ax, xl, y)
        dot(ax, xr, y)
        label(ax, xl - 0.1, y + 0.28, "ground" if k == 1 else f"a{k}", GREY, ha="right", size=7)
        label(ax, xr + 0.1, y + 0.28, f"b{k}", GREY, size=7)
        if labels and i == 0:
            label(ax, xl + 0.6, y - 0.5, "CS 67.5 nF, 40 kV", BLUE, ha="center", size=7)
            label(ax, xl + 1.85, y + 0.45, "RS 3 mΩ", ha="center", size=7)
            label(ax, xl + 3.3, y + 0.5, "LS 50 nH", ha="center", size=7)
        # strays to the can wall
        capacitor(ax, xl, y, x0, y, GREY, p=0.13)
        capacitor(ax, xr, y, x0 + W, y, GREY, p=0.13)
        if k == 1:
            ground(ax, xl, y)
        nxt = rows[i + 1] if i + 1 < len(rows) else "top"
        if nxt is None or nxt == "top":
            if nxt is None:
                wire(ax, [(xr, y), (xl + 1.5, y + 1.0)], GREY, ls=":")
            continue
        y2 = ys[i + 1]
        resistor(ax, xl, y, xl, y2, color=TEAL, n=6, a=0.12)
        resistor(ax, xr, y, xr, y2, color=TEAL, n=6, a=0.12)
        gap(ax, xr, y, xl, y2, RED, s=0.13)
        label(ax, (xl + xr) / 2 + 0.25, (y + y2) / 2 + 0.25, f"AG{k}", RED, size=7)
        if labels and i == 0:
            label(ax, xl - 0.2, (y + y2) / 2, "RA\n10 kΩ", TEAL, ha="right", size=7)
            label(ax, xr + 0.2, (y + y2) / 2 - 0.2, "RB\n10 kΩ", TEAL, size=7)
            label(ax, (xl + xr) / 2 + 0.25, (y + y2) / 2 - 0.35, "triggered", RED, size=6.5)
    # out through the bushing
    yt = ys[-1]
    wire(ax, [(xr, yt), (xr, yt + 1.0), (x0 + W / 2, yt + 1.0), (x0 + W / 2, y0 + H + 0.45)], RED)
    if labels:
        label(ax, x0 + W / 2 + 0.2, y0 + H + 0.75, "800 kV out", RED, size=8)
        label(ax, x0 + W + 0.25, ys[1], "strays 15 pF\nfrom every node\nto the can wall", GREY, size=7.5)
        label(ax, x0 + W + 0.25, ys[4] - 1.1, "19 gaps, 12 mm,\nbreak at 44 kV;\ngap 1 triggered", RED, size=7.5)
    # charging feed at the bottom
    wire(ax, [(xr, ys[0]), (xr, y0 + 0.45)], TEAL)
    if labels:
        label(ax, xr + 0.15, y0 + 0.55, "charging feed, +40 kV DC\nfrom the Tesla coil's\nrectified tap", TEAL, size=7)
    return x0 + W / 2, y0 + H + 0.45


def main():
    fig, ax = plt.subplots(figsize=(7.5, 10.5))
    ax.set_aspect("equal")
    ax.axis("off")
    marx_can(ax)
    ax.set_xlim(-1.4, 10.6)
    ax.set_ylim(-0.6, 16.8)
    fig.suptitle("Inside each oil can: one Marx generator, 20 stages of 40 kV\n"
                 "charged in parallel through RA and RB, discharged in series when the gaps break", fontsize=10.5)
    out = os.path.join(HERE, "flux_ship_marx_can.png")
    fig.savefig(out, dpi=170, bbox_inches="tight", pad_inches=0.1)
    print(out)


if __name__ == "__main__":
    main()
