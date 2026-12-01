# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Test setup drawing for E3a with Meyer's concentric tubes: an ultrasonic
transducer under the tube cell, drive chain and instruments. Not to scale."""
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyBboxPatch, Wedge, Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
C_W = 1501.5           # water sound speed [m/s], as ultrasonic.go
GAP = 0.0625 * 0.0254  # Example I gap [m]
LEN = 4 * 0.0254       # Example I length [m]
F_GAP = C_W / (2 * GAP)
F_LEN = C_W / (2 * LEN)
C0 = 4e-9
L_GAP = 1 / ((2 * math.pi * F_GAP) ** 2 * C0)

STEEL, WATER, PZT, CAP = "#9aa3ad", "#bfe0f5", "#e8b04a", "#5a5a5a"
INK, WIRE, SIG = "#222222", "#b03a2e", "#1f5fa8"


def box(ax, x, y, w, h, text, fc="#f4f4f4", fs=8.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                fc=fc, ec=INK, lw=1.1))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)


def wire(ax, pts, color=WIRE, lw=1.6):
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round")


def side_view(ax):
    ax.set_xlim(0, 15)
    ax.set_ylim(-1.9, 11)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0.2, 10.95, "Side section (not to scale)", fontsize=10)
    cx = 4.6
    ro, ri, wall = 1.25, 0.75, 0.16   # outer tube inner radius, inner tube outer radius, wall
    yb, yt = 2.6, 8.6                 # water column bottom / top
    # water annulus
    ax.add_patch(Rectangle((cx - ro, yb), ro - ri, yt - yb, fc=WATER, ec="none"))
    ax.add_patch(Rectangle((cx + ri, yb), ro - ri, yt - yb, fc=WATER, ec="none"))
    # outer tube walls
    ax.add_patch(Rectangle((cx - ro - wall, yb - 0.1), wall, yt - yb + 0.5, fc=STEEL, ec=INK, lw=0.8))
    ax.add_patch(Rectangle((cx + ro, yb - 0.1), wall, yt - yb + 0.5, fc=STEEL, ec=INK, lw=0.8))
    # inner tube (hollow)
    ax.add_patch(Rectangle((cx - ri, yb), 2 * ri, yt - yb + 0.4, fc="white", ec=INK, lw=0.8))
    ax.add_patch(Rectangle((cx - ri, yb), wall, yt - yb + 0.4, fc=STEEL, ec="none"))
    ax.add_patch(Rectangle((cx + ri - wall, yb), wall, yt - yb + 0.4, fc=STEEL, ec="none"))
    # end caps (insulating)
    ax.add_patch(Rectangle((cx - ro - wall - 0.15, yb - 0.55), 2 * (ro + wall + 0.15), 0.45, fc=CAP, ec=INK, lw=0.8))
    ax.add_patch(Rectangle((cx - ro - wall - 0.15, yt + 0.4), 2 * (ro + wall + 0.15), 0.4, fc=CAP, ec=INK, lw=0.8))
    ax.text(cx + ro + 0.55, yt + 0.6, "PTFE caps", fontsize=7.5, va="center")
    # Langevin transducer under the bottom cap
    ty = yb - 0.55
    ax.add_patch(Rectangle((cx - 1.0, ty - 0.45), 2.0, 0.45, fc=STEEL, ec=INK, lw=0.8))   # front mass
    for k in range(2):
        ax.add_patch(Rectangle((cx - 0.9, ty - 0.45 - 0.22 * (k + 1)), 1.8, 0.22, fc=PZT, ec=INK, lw=0.6))
    ax.add_patch(Rectangle((cx - 1.0, ty - 0.45 - 0.44 - 0.5), 2.0, 0.5, fc=STEEL, ec=INK, lw=0.8))  # back mass
    ax.plot([cx, cx], [ty - 1.45, ty], color=INK, lw=1.2)  # bolt
    ax.text(cx - 1.15, ty - 0.5, "Langevin\npiezo stack", fontsize=7.5, ha="right", va="center")
    # standing wave along the length (pressure, half-wave between rigid caps)
    import numpy as np
    yy = np.linspace(yb, yt, 100)
    amp = 0.18 * np.cos(math.pi * (yy - yb) / (yt - yb))
    ax.plot(cx - (ro + ri) / 2 + amp, yy, color=SIG, lw=1.0, ls="--")
    ax.plot(cx + (ro + ri) / 2 - amp, yy, color=SIG, lw=1.0, ls="--")
    # hydrophone needle into the annulus from the top
    hx = cx + (ro + ri) / 2
    ax.plot([hx, hx], [yt + 1.6, (yb + yt) / 2 + 1.6], color=INK, lw=2.0)
    ax.add_patch(Circle((hx, (yb + yt) / 2 + 1.6), 0.09, fc=INK))
    # quartz window + fibre to PMT
    wx = cx - (ro + ri) / 2
    ax.add_patch(Rectangle((wx - 0.22, yt + 0.4), 0.44, 0.4, fc="#e9f7ff", ec=INK, lw=0.8))
    ax.plot([wx, wx], [yt + 0.8, yt + 1.6], color="#6a3d9a", lw=1.6)
    ax.text(wx - 0.3, yt + 1.2, "quartz\nwindow", fontsize=7, ha="right", va="center")
    # dimensions
    ax.annotate("", xy=(cx + ro + 0.95, yb), xytext=(cx + ro + 0.95, yt),
                arrowprops=dict(arrowstyle="<->", lw=0.8))
    ax.text(cx + ro + 1.05, (yb + yt) / 2, f'4 in water column\nlength mode\n{F_LEN/1e3:.2f} kHz', fontsize=7.5, va="center")
    ax.text(cx, yb + 0.25, "water", fontsize=7, ha="center", color="#1b4f72")
    # labels
    ax.text(cx - ro - wall - 0.25, yt - 0.3, 'outer tube\n5/16 in ID', fontsize=7.5, ha="right", va="top")
    ax.text(cx, yt + 0.15, 'inner tube\n1/4 in OD', fontsize=7, ha="center", va="top")

    # drive chain (left/bottom)
    box(ax, 0.2, -1.35, 2.4, 0.85, "function generator\n+ RF amplifier")
    box(ax, 3.0, -1.35, 1.9, 0.85, "power meter\n(V·I, true W)")
    box(ax, 5.3, -1.35, 2.0, 0.85, f"tuning L\n{L_GAP*1e6:.0f} µH @ {F_GAP/1e3:.0f} kHz", fs=7.5)
    wire(ax, [(2.6, -0.93), (3.0, -0.93)])
    wire(ax, [(4.9, -0.93), (5.3, -0.93)])
    wire(ax, [(7.3, -0.93), (7.6, -0.93), (7.6, ty - 0.56), (cx + 0.9, ty - 0.56)])
    wire(ax, [(cx - 0.9, ty - 0.78), (2.9, ty - 0.78), (2.9, -0.2), (4.9 - 0.2, -0.2), (4.9 - 0.2, -0.5)], color=WIRE, lw=1.0)

    # instruments (right)
    box(ax, 9.6, 9.1, 2.3, 0.8, "hydrophone amp", fc="#eaf2fb")
    box(ax, 9.6, 7.7, 2.3, 0.8, "photomultiplier\n(fibre-coupled)", fc="#f1eafb")
    box(ax, 12.4, 7.7, 2.4, 2.2, "oscilloscope\nCH1 pressure\nCH2 light\nCH3 drive V\nCH4 drive I", fc="#f4f4f4", fs=7.5)
    wire(ax, [(hx, yt + 1.6), (hx, 9.5), (9.6, 9.5)], color=SIG, lw=1.2)
    wire(ax, [(wx, yt + 1.6), (wx, 10.4), (8.9, 10.4), (8.9, 8.1), (9.6, 8.1)], color="#6a3d9a", lw=1.2)
    wire(ax, [(11.9, 9.5), (12.4, 9.5)], color=SIG, lw=1.2)
    wire(ax, [(11.9, 8.1), (12.4, 8.1)], color="#6a3d9a", lw=1.2)
    wire(ax, [(3.95, -1.35), (3.95, -1.7), (13.6, -1.7), (13.6, 7.7)], color=INK, lw=0.9)
    ax.text(13.7, 0.5, "V, I from\npower meter", fontsize=7)
    # optional DC electrolysis leads
    box(ax, 9.6, 3.0, 3.1, 0.9, "optional: DC supply\n(electrolysis, Meyer leads)", fc="#fbf3e6", fs=7.5)
    wire(ax, [(9.6, 3.65), (cx + ro + wall, 3.65)], color="#888888", lw=1.0)
    wire(ax, [(9.6, 3.25), (8.6, 3.25), (8.6, 4.4), (cx + ri - wall / 2, 4.4)], color="#888888", lw=1.0)
    ax.text(11.15, 2.6, "off for the SL test", fontsize=7, ha="center", color="#888888")
    ax.text(0.2, 10.6, "Degassed water, 20–25 °C; argon-seeded for single-bubble SL", fontsize=7.5)


def top_view(ax):
    import numpy as np
    ax.set_xlim(-1.6, 1.6)
    ax.set_ylim(-1.9, 1.7)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Top section: gap mode", fontsize=10)
    ro, ri, wall = 1.2, 0.72, 0.12
    ax.add_patch(Circle((0, 0), ro + wall, fc=STEEL, ec=INK, lw=0.8))
    ax.add_patch(Circle((0, 0), ro, fc=WATER, ec="none"))
    ax.add_patch(Circle((0, 0), ri, fc=STEEL, ec=INK, lw=0.8))
    ax.add_patch(Circle((0, 0), ri - wall, fc="white", ec=INK, lw=0.8))
    th = np.linspace(0, 2 * math.pi, 200)
    rm = (ro + ri) / 2
    ax.plot(rm * np.cos(th), rm * np.sin(th), color=SIG, lw=0.9, ls="--")
    # radial pressure profile across the gap, half-wave between rigid walls
    r = np.linspace(ri, ro, 50)
    p = 0.25 * np.cos(math.pi * (r - ri) / (ro - ri))
    ax.plot(r, p, color=SIG, lw=1.4)
    ax.plot([ri, ro], [0, 0], color=INK, lw=0.5)
    ax.annotate("", xy=(ri, -0.45), xytext=(ro, -0.45), arrowprops=dict(arrowstyle="<->", lw=0.8))
    ax.text(rm, -0.62, "1/16 in", fontsize=7.5, ha="center", va="top")
    ax.text(0, -1.55, f"half-wave across the gap\n{F_GAP/1e3:.1f} kHz (rigid walls)", fontsize=8, ha="center")


def array_side(ax, n_stack=3):
    import numpy as np
    ax.set_xlim(0, 15)
    ax.set_ylim(-1.9, 11)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0.2, 10.95, "Side section through the middle row (not to scale)", fontsize=10)
    ax.text(0.2, 10.5, "Degassed water fills the vessel and every annulus; tubes stand on insulating feet, open at both ends", fontsize=7.5)
    x0, x1 = 0.9, 8.3          # vessel inner walls
    yb, yt = 2.4, 8.7          # vessel floor / water line
    wall = 0.18
    ax.add_patch(Rectangle((x0, yb), x1 - x0, yt - yb, fc=WATER, ec="none"))
    ax.add_patch(Rectangle((x0 - wall, yb - wall), wall, yt - yb + 1.0, fc=STEEL, ec=INK, lw=0.8))
    ax.add_patch(Rectangle((x1, yb - wall), wall, yt - yb + 1.0, fc=STEEL, ec=INK, lw=0.8))
    ax.add_patch(Rectangle((x0 - wall, yb - wall), x1 - x0 + 2 * wall, wall, fc=STEEL, ec=INK, lw=0.8))
    ax.add_patch(Rectangle((x0 - wall - 0.1, yt + 0.8), x1 - x0 + 2 * wall + 0.2, 0.35, fc=CAP, ec=INK, lw=0.8))
    ax.text(x0 - 0.35, yt + 0.97, "PTFE lid", fontsize=7.5, va="center", ha="right")
    ax.text(x1 - 0.1, yt - 0.3, "big outer vessel", fontsize=7.5, color="#1b4f72", ha="right")
    # tube pairs
    ro, ri, tw = 0.42, 0.24, 0.08
    tb, tt = yb + 0.55, yt - 0.7
    centres = np.linspace(x0 + 1.4, x1 - 1.4, 3)
    for cx in centres:
        for sgn in (-1, 1):
            ax.add_patch(Rectangle((cx + sgn * ro - (tw if sgn > 0 else 0) * 0 - (0 if sgn > 0 else tw), tb), tw, tt - tb, fc=STEEL, ec=INK, lw=0.6))
            ax.add_patch(Rectangle((cx + sgn * ri - (tw if sgn > 0 else 0), tb), tw, tt - tb, fc=STEEL, ec=INK, lw=0.6))
        ax.add_patch(Rectangle((cx - ri + tw, tb), 2 * (ri - tw), tt - tb, fc="white", ec="none"))
        ax.add_patch(Rectangle((cx - ro - 0.05, tb - 0.35), 0.2, 0.35, fc=CAP, ec="none"))
        ax.add_patch(Rectangle((cx + ro - 0.15, tb - 0.35), 0.2, 0.35, fc=CAP, ec="none"))
        # gap pressure profile marks
        yy = np.linspace(tb + 0.2, tt - 0.2, 6)
        for y in yy:
            ax.plot([cx - ro + tw, cx - ri], [y, y], color=SIG, lw=0.5, alpha=0.6)
            ax.plot([cx + ri, cx + ro - tw], [y, y], color=SIG, lw=0.5, alpha=0.6)
    ax.text(centres[0], tt + 0.15, "tube pair\n(Example I)", fontsize=7, ha="center")
    # transducers under the floor
    span = (x1 - x0) / n_stack
    for k in range(n_stack):
        cx = x0 + span * (k + 0.5)
        ty = yb - wall
        ax.add_patch(Rectangle((cx - 0.7, ty - 0.35), 1.4, 0.35, fc=STEEL, ec=INK, lw=0.7))
        for j in range(2):
            ax.add_patch(Rectangle((cx - 0.6, ty - 0.35 - 0.2 * (j + 1)), 1.2, 0.2, fc=PZT, ec=INK, lw=0.5))
        ax.add_patch(Rectangle((cx - 0.7, ty - 0.75 - 0.45), 1.4, 0.45, fc=STEEL, ec=INK, lw=0.7))
        ax.plot([cx, cx], [ty - 1.2, ty], color=INK, lw=1.0)
        wire(ax, [(cx + 0.6, ty - 0.55), (cx + 0.75, ty - 0.55), (cx + 0.75, 0.25)], lw=1.2)
    ax.text(x0 - 0.3, yb - 0.9, f"{n_stack} Langevin\nstacks in\nparallel", fontsize=7.5, ha="right", va="center")
    wire(ax, [(x0 + span * 0.5 + 0.75, 0.25), (x0 + span * (n_stack - 0.5) + 0.75, 0.25)], lw=1.2)
    l_arr = 1 / ((2 * math.pi * F_GAP) ** 2 * C0 * n_stack)
    box(ax, 0.2, -1.35, 2.4, 0.85, "function generator\n+ RF amplifier")
    box(ax, 3.0, -1.35, 1.9, 0.85, "power meter\n(V·I, true W)")
    box(ax, 5.3, -1.35, 2.3, 0.85, f"tuning L\n{l_arr*1e6:.1f} µH @ {F_GAP/1e3:.0f} kHz", fs=7.5)
    wire(ax, [(2.6, -0.93), (3.0, -0.93)])
    wire(ax, [(4.9, -0.93), (5.3, -0.93)])
    xr = x0 + span * (n_stack - 0.5) + 0.75
    wire(ax, [(7.6, -0.93), (xr, -0.93), (xr, 0.25)])
    # instruments
    hx = centres[1] + (ro + ri) / 2
    ax.plot([hx, hx], [yt + 1.4, (tb + tt) / 2], color=INK, lw=2.0)
    ax.add_patch(Circle((hx, (tb + tt) / 2), 0.09, fc=INK))
    wx = centres[0]
    ax.add_patch(Rectangle((wx - 0.25, yt + 0.8), 0.5, 0.35, fc="#e9f7ff", ec=INK, lw=0.8))
    ax.plot([wx, wx], [yt + 1.15, yt + 1.6], color="#6a3d9a", lw=1.6)
    ax.text(wx - 0.35, yt + 1.5, "quartz\nwindow", fontsize=7, ha="right", va="center")
    box(ax, 9.6, 9.1, 2.3, 0.8, "hydrophone amp", fc="#eaf2fb")
    box(ax, 9.6, 7.7, 2.3, 0.8, "photomultiplier\n(fibre-coupled)", fc="#f1eafb")
    box(ax, 12.4, 7.7, 2.4, 2.2, "oscilloscope\nCH1 pressure\nCH2 light\nCH3 drive V\nCH4 drive I", fs=7.5)
    wire(ax, [(hx, yt + 1.4), (9.0, yt + 1.4), (9.0, 9.5), (9.6, 9.5)], color=SIG, lw=1.2)
    wire(ax, [(wx, yt + 1.6), (8.8, yt + 1.6), (8.8, 8.1), (9.6, 8.1)], color="#6a3d9a", lw=1.2)
    wire(ax, [(11.9, 9.5), (12.4, 9.5)], color=SIG, lw=1.2)
    wire(ax, [(11.9, 8.1), (12.4, 8.1)], color="#6a3d9a", lw=1.2)
    wire(ax, [(3.95, -1.35), (3.95, -1.7), (13.6, -1.7), (13.6, 7.7)], color=INK, lw=0.9)
    ax.text(13.7, 0.5, "V, I from\npower meter", fontsize=7)
    box(ax, 9.6, 3.6, 3.1, 0.9, "optional: DC supply\n(all inner tubes −, outer +)", fc="#fbf3e6", fs=7.5)
    wire(ax, [(9.6, 4.05), (x1 + wall, 4.05)], color="#888888", lw=1.0)
    ax.text(11.15, 3.2, "off for the SL test", fontsize=7, ha="center", color="#888888")
    ax.annotate("", xy=(x1 + 0.6, yb), xytext=(x1 + 0.6, yt), arrowprops=dict(arrowstyle="<->", lw=0.8))
    ax.text(x1 + 0.7, (yb + yt) / 2, "each annulus:\nhalf-wave across\nthe gap\n" + f"{F_GAP/1e3:.1f} kHz", fontsize=7.5, va="center")


def array_top(ax):
    import numpy as np
    ax.set_xlim(-1.8, 2.1)
    ax.set_ylim(-2.0, 1.8)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Top section: 7 tube pairs", fontsize=10)
    ax.plot([-1.5, 1.5], [0, 0], color=INK, lw=0.7, ls="-.")
    ax.text(1.55, 0.05, "side\nsection", fontsize=6.5, va="bottom")
    R = 1.5
    ax.add_patch(Circle((0, 0), R + 0.08, fc=STEEL, ec=INK, lw=0.8))
    ax.add_patch(Circle((0, 0), R, fc=WATER, ec="none"))
    ro, ri, tw = 0.36, 0.2, 0.06
    pts = [(0, 0)] + [(0.85 * math.cos(math.pi / 3 * k), 0.85 * math.sin(math.pi / 3 * k)) for k in range(6)]
    for (x, y) in pts:
        ax.add_patch(Circle((x, y), ro + tw, fc=STEEL, ec=INK, lw=0.6))
        ax.add_patch(Circle((x, y), ro, fc=WATER, ec="none"))
        ax.add_patch(Circle((x, y), ri, fc=STEEL, ec=INK, lw=0.6))
        ax.add_patch(Circle((x, y), ri - tw, fc="white", ec=INK, lw=0.6))
    ax.text(0, -1.85, f"all annuli 1/16 in: one gap mode, {F_GAP/1e3:.1f} kHz\n(rigid walls)", fontsize=8, ha="center")


def build_array(out):
    fig = plt.figure(figsize=(11, 6.4))
    ax1 = fig.add_axes([0.0, 0.0, 0.72, 0.93])
    ax2 = fig.add_axes([0.72, 0.18, 0.27, 0.7])
    array_side(ax1)
    array_top(ax2)
    fig.suptitle("E3a test setup: several of Meyer's tube pairs in one vessel, driven by ultrasound", fontsize=11, y=0.985)
    fig.savefig(out, dpi=200)
    print("wrote", out)


def build(out):
    fig = plt.figure(figsize=(11, 6.4))
    ax1 = fig.add_axes([0.0, 0.0, 0.72, 0.93])
    ax2 = fig.add_axes([0.72, 0.18, 0.27, 0.7])
    side_view(ax1)
    top_view(ax2)
    fig.suptitle("E3a test setup: ultrasonic drive of Meyer's concentric tubes (Example I geometry)", fontsize=11, y=0.985)
    fig.savefig(out, dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    build(os.path.join(HERE, "tube_setup.png"))
    build_array(os.path.join(HERE, "tube_array.png"))
