# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The variant as one system schematic, with the user's two changes
(2026-12-24): the Tesla coil charges the Marx generators, and the 20
generators fire one at a time in sequence.

    python examples/flux_squeeze_ship/viz/plot_marx_sequence.py

Drawn, not simulated: the charging tap and rectifier, the output gaps
that isolate the cans from the shared bus, and the sequencer are design
sketches. The loop Marx → tube → pickup → Tesla coil → Marx returns at most
9 % of the bank per shot in the runs (all 20 together), so the ship's
20 kW supply makes up the rest; it is drawn feeding the primary.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plot_schematics import (BLUE, GREY, INK, ORANGE, RED, TEAL, capacitor, diode, dot, gap, ground,  # noqa: E402
                             inductor, label, resistor, source, varying, wire)

OIL, CAN, GREEN, PURPLE = "#f6ecc4", "#7d7d88", "#1b8a5a", "#6a4bb0"


def can_icon(ax, x, y, k, w=2.2, h=4.4):
    """One oil can with a Marx generator symbol inside; returns (bottom, top, trigger) points."""
    ax.add_patch(FancyBboxPatch((x - w / 2, y), w, h, boxstyle="round,pad=0,rounding_size=0.15",
                                fc=OIL, ec=CAN, lw=2.2))
    # capacitors in series through gaps, as the stages are when it fires
    yy = y + 0.55
    for i in range(3):
        capacitor(ax, x, yy, x, yy + 0.55, BLUE, g=0.06, p=0.2)
        gap(ax, x, yy + 0.55, x, yy + 1.1, RED, s=0.08)
        yy += 1.1
    label(ax, x, yy + 0.05, "⋮", ha="center", size=9)
    label(ax, x, y + h - 0.35, f"G{k}", INK, ha="center", size=8.5, weight="bold")
    label(ax, x, y + 0.25, "20 × 40 kV", GREY, ha="center", size=6.5)
    wire(ax, [(x, yy + 0.4), (x, y + h)], RED)
    xl, ys = x, [y + 0.55]
    return (x, y), (x, y + h), (xl, ys[0])


def main():
    fig, ax = plt.subplots(figsize=(17, 10.5))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.0, 38.0)
    ax.set_ylim(-6.6, 17.2)

    # ---- Tesla coil (left) with the 20 kW supply on the primary ----------
    yb, yt = 3.0, 8.4
    source(ax, -0.2, yt, -0.2, yb, "20 kW", GREEN, r=0.45)
    label(ax, -0.2, yb - 0.75, "ship's supply\n(makes up the loss)", GREEN, ha="center", size=7.5)
    wire(ax, [(-0.2, yt), (1.4, yt)], GREEN)
    capacitor(ax, 1.4, yt, 1.4, yb, BLUE)
    label(ax, 1.75, 5.1, "CP\n0.237 µF", BLUE, size=7.5)
    wire(ax, [(1.4, yt), (3.2, yt)])
    inductor(ax, 3.2, yt, 3.2, yb + 1.3, ORANGE, n=5)
    gap(ax, 3.2, yb + 1.3, 3.2, yb)
    wire(ax, [(-0.2, yb), (3.2, yb)])
    ground(ax, 1.4, yb)
    label(ax, 2.6, yt + 0.4, "primary, 4 turns", ORANGE, ha="center", size=7.5)
    xs = 5.4
    ground(ax, xs, yb)
    inductor(ax, xs, yb, xs, 14.0, TEAL, n=12, lead=0.1)
    ax.add_patch(plt.Circle((xs, 14.5), 0.45, fill=False, color=INK, lw=1.3))
    label(ax, xs + 0.6, 14.6, "Tesla coil top\n0.8–1.4 MV, 53 kHz", TEAL, size=7.5)
    label(ax, xs + 0.35, 10.5, "secondary,\n20 sections", TEAL, size=7.5)
    for yy in (5.0, 6.5, 8.0):
        wire(ax, [(3.55, 6.0), (xs - 0.35, yy)], GREY, ls=":", lw=0.8)
    label(ax, -0.6, 10.6, "Tesla coil", TEAL, size=10, weight="bold")

    # ---- charging tap and rectifier → +40 kV DC charging bus --------------
    ytap = 4.2
    dot(ax, xs, ytap)
    wire(ax, [(xs, ytap), (6.6, ytap)], TEAL)
    diode(ax, 6.6, ytap, 8.2, ytap, TEAL)
    wire(ax, [(8.2, ytap), (8.8, ytap)], TEAL)
    capacitor(ax, 8.8, ytap, 8.8, ytap - 1.6, TEAL, p=0.2)
    ground(ax, 8.8, ytap - 1.6)
    label(ax, 6.0, ytap + 0.85, "tap near the foot\n(≈ 40 kV peak) → rectifier", TEAL, size=7.5)
    ybus = 1.2
    wire(ax, [(8.8, ytap), (9.6, ytap), (9.6, ybus), (34.0, ybus)], TEAL, lw=2.0)
    label(ax, 10.0, ybus - 0.45, "charging bus, +40 kV DC: every can's stages charge in parallel between shots",
          TEAL, size=8)

    # ---- the 20 cans, each fired by the sequencer -------------------------
    yc = 3.6
    cans = [1, 2, 3, None, 19, 20]
    xcs = [12.0 + 3.6 * i for i in range(len(cans))]
    ytop = 12.6
    tr = []
    for k, x in zip(cans, xcs):
        if k is None:
            label(ax, x, yc + 2.2, "⋯\nG4–G18\n⋯", ha="center", size=10)
            continue
        bot, top, trig = can_icon(ax, x, yc, k)
        # charging feed from the bus through its isolating resistor
        resistor(ax, x + 0.8, ybus, x + 0.8, yc, TEAL, n=4, a=0.1, lead=0.15)
        dot(ax, x + 0.8, ybus)
        # output gap to the shared high-voltage bus
        gap(ax, top[0], top[1], top[0], ytop, RED, s=0.13)
        dot(ax, top[0], ytop)
        tr.append((k, x, trig))
    wire(ax, [(xcs[0], ytop), (34.0, ytop)], RED, lw=2.0)
    label(ax, xcs[0] - 0.2, ytop + 0.45, "shared high-voltage bus, 800 kV when a can fires", RED, size=8)
    label(ax, xcs[0] + 0.35, (yc + 4.4 + ytop) / 2, "output gap:\nholds the bus\nwhile its can\nis charging", RED,
          size=6.5)
    label(ax, xcs[0] - 1.4, yc + 2.2, "oil can\n(grounded)", CAN, ha="right", size=7.5)

    # ---- sequencer --------------------------------------------------------
    ysq = -2.6
    ax.add_patch(Rectangle((11.0, ysq - 0.9), 19.0, 1.8, fc="#eef0f6", ec=INK, lw=1.2))
    label(ax, 20.5, ysq, "trigger sequencer: fires G1, G2, … G20 one at a time, then repeats", ha="center", size=9)
    for k, x, (xg, yg) in tr:
        wire(ax, [(x - 0.75, ysq + 0.9), (x - 0.75, yc + 0.7), (xg, yc + 0.7)], PURPLE, lw=0.9, ls="--")
        label(ax, x - 0.65, ysq + 1.25, f"T{k}", PURPLE, size=7)

    # ---- tube and pickup (right), back to the primary ---------------------
    xt = 34.0
    varying(ax, xt, ytop, xt, 9.6, RED)
    source(ax, xt, 9.6, xt, 7.4, "I·Rp", RED)
    ground(ax, xt, 7.4)
    label(ax, xt + 0.45, 11.1, "helium tube\nL(R(t))", PURPLE, size=8)
    label(ax, xt + 0.45, 8.5, "shell's\nvoltage", RED, size=7)
    label(ax, xt + 0.2, 6.0, "pickup coil inside\nthe tube → rectifier", INK, ha="center", size=7.5)
    wire(ax, [(xt + 1.6, 6.6), (xt + 2.4, 6.6), (xt + 2.4, 15.6), (1.4, 15.6), (1.4, 9.6)], INK, ls="--", lw=1.0)
    ax.annotate("", xy=(1.4, yt + 0.1), xytext=(1.4, 9.7), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.0))
    label(ax, 18.0, 15.95, "pickup's energy back to the primary's capacitor CP (Figures 2b, 2c)", INK, size=8)

    # ---- timing strip -----------------------------------------------------
    y0t = -5.6
    label(ax, 0.0, y0t + 0.6, "firing order", INK, size=8.5, weight="bold")
    wire(ax, [(4.0, y0t), (36.0, y0t)], GREY)
    seq = [(1, 5.0), (2, 7.5), (3, 10.0), (None, 13.0), (19, 31.0), (20, 33.5)]
    for k, x in seq:
        if k is None:
            label(ax, 21.0, y0t + 0.35, "⋯ G4 … G18 ⋯", ha="center", size=9)
            continue
        wire(ax, [(x, y0t), (x, y0t + 0.8), (x + 0.25, y0t + 0.8), (x + 0.25, y0t)], RED, lw=1.6)
        label(ax, x + 0.12, y0t + 1.1, f"G{k}", RED, ha="center", size=7.5)
    label(ax, 36.2, y0t, "time", GREY, size=8)
    label(ax, 6.25, y0t - 0.5, "mode 1: Δt = 119 ms;  mode 2: T1–T20 together every 1.145 s", GREY, ha="center", size=7)

    fig.suptitle("The variant as one system: the Tesla coil charges the 20 Marx generators, "
                 "which fire one at a time into the tube\n(design sketch: the sequence is drawn; one can's charging "
                 "is simulated in charge.go)", fontsize=12)
    out = os.path.join(HERE, "flux_ship_marx_sequence.png")
    fig.savefig(out, dpi=150, bbox_inches="tight", pad_inches=0.15)
    print(out)


if __name__ == "__main__":
    main()
