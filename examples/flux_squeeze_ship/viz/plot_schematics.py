# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Schematics of the flux squeeze ship's circuits, as kronspice solves them.

    python examples/flux_squeeze_ship/viz/plot_schematics.py

flux_ship_circuit.png: the design's chain in three circuits.
  (a) the squeeze (squeeze.Tube.Twin): Kron's two meshes on one moving
      coordinate, the shell radius R(t). Axial mesh: bank, leads, the
      tube's inductance L(R) and the shell's resistive voltage I·Rp.
      Circling mesh: the shell as a one-turn coil holding the trapped field,
      and the voltage of the flux leaking through it.
  (b) the pickup (squeeze.Tube.CoreTwin): shell and pickup as two coaxial
      one-turn coils drawn as a T, rectifier, the pickup's capacitor.
  (c) the Tesla coil (coilpulse.go, Ring): the pickup's capacitor (at the
      14-turn winding's voltage) through the gap into the 4-turn primary,
      coupled section by section to the 20-section secondary ladder.
flux_ship_marx_circuit.png: one of the variant's 20 Marx generators stage
  by stage (marx.go), into its share of the 5 m tube.

Element names are those in export/*.cir; values from the runs.
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle, FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
INK, BLUE, RED, GREY, TEAL, ORANGE = "#1b1b1f", "#2a6fb0", "#b03a48", "#8a8a96", "#127b8a", "#c8762b"
LW = 1.3


def wire(ax, pts, color=INK, lw=LW, **kw):
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", **kw)


def dot(ax, x, y, color=INK):
    ax.add_patch(Circle((x, y), 0.07, color=color, zorder=5))


def _axis(x0, y0, x1, y1):
    import math
    L = math.hypot(x1 - x0, y1 - y0)
    return (x1 - x0) / L, (y1 - y0) / L, L


def resistor(ax, x0, y0, x1, y1, color=INK, n=6, a=0.16, lead=0.25):
    ux, uy, L = _axis(x0, y0, x1, y1)
    px, py = -uy, ux
    pts = [(x0, y0), (x0 + ux * lead, y0 + uy * lead)]
    s = (L - 2 * lead) / n
    for k in range(n):
        t = lead + s * (k + 0.5)
        sg = a if k % 2 == 0 else -a
        pts.append((x0 + ux * t + px * sg, y0 + uy * t + py * sg))
    pts += [(x1 - ux * lead, y1 - uy * lead), (x1, y1)]
    wire(ax, pts, color)


def inductor(ax, x0, y0, x1, y1, color=INK, n=4, lead=0.2):
    ux, uy, L = _axis(x0, y0, x1, y1)
    w = (L - 2 * lead) / n
    wire(ax, [(x0, y0), (x0 + ux * lead, y0 + uy * lead)], color)
    wire(ax, [(x1 - ux * lead, y1 - uy * lead), (x1, y1)], color)
    import math
    ang = math.degrees(math.atan2(uy, ux))
    for k in range(n):
        c = lead + w * (k + 0.5)
        ax.add_patch(Arc((x0 + ux * c, y0 + uy * c), w, min(w * 1.3, 0.5), angle=ang, theta1=0, theta2=180, color=color, lw=LW))


def varying(ax, x0, y0, x1, y1, color=INK):
    """Inductor with an arrow through it (value follows R(t))."""
    inductor(ax, x0, y0, x1, y1, color)
    ux, uy, L = _axis(x0, y0, x1, y1)
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    px, py = -uy, ux
    ax.add_patch(FancyArrowPatch((xm - ux * 0.45 - px * 0.35, ym - uy * 0.45 - py * 0.35),
                                 (xm + ux * 0.45 + px * 0.5, ym + uy * 0.45 + py * 0.5),
                                 arrowstyle="-|>", mutation_scale=9, color=color, lw=1.0))


def capacitor(ax, x0, y0, x1, y1, color=INK, g=0.09, p=0.24):
    ux, uy, L = _axis(x0, y0, x1, y1)
    px, py = -uy, ux
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    wire(ax, [(x0, y0), (xm - ux * g, ym - uy * g)], color)
    wire(ax, [(xm + ux * g, ym + uy * g), (x1, y1)], color)
    for s in (-g, g):
        cx, cy = xm + ux * s, ym + uy * s
        wire(ax, [(cx - px * p, cy - py * p), (cx + px * p, cy + py * p)], color, lw=2.0)


def source(ax, x0, y0, x1, y1, label="", color=INK, r=0.3):
    """Voltage source given as a waveform (PWL from the run)."""
    ux, uy, L = _axis(x0, y0, x1, y1)
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    wire(ax, [(x0, y0), (xm - ux * r, ym - uy * r)], color)
    wire(ax, [(xm + ux * r, ym + uy * r), (x1, y1)], color)
    ax.add_patch(Circle((xm, ym), r, fill=False, color=color, lw=LW))
    ax.text(xm, ym, label or "~", ha="center", va="center", fontsize=7, color=color)


def diode(ax, x0, y0, x1, y1, color=INK, s=0.22):
    ux, uy, L = _axis(x0, y0, x1, y1)
    px, py = -uy, ux
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    a = (xm - ux * s, ym - uy * s)
    b = (xm + ux * s, ym + uy * s)
    wire(ax, [(x0, y0), a], color)
    wire(ax, [b, (x1, y1)], color)
    ax.fill([a[0] + px * s, a[0] - px * s, b[0]], [a[1] + py * s, a[1] - py * s, b[1]], color=color)
    wire(ax, [(b[0] + px * s, b[1] + py * s), (b[0] - px * s, b[1] - py * s)], color, lw=2.0)


def gap(ax, x0, y0, x1, y1, color=INK, s=0.18):
    """Spark gap: two electrodes facing across a gap."""
    ux, uy, L = _axis(x0, y0, x1, y1)
    px, py = -uy, ux
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    a = (xm - ux * 0.12, ym - uy * 0.12)
    b = (xm + ux * 0.12, ym + uy * 0.12)
    for (cx, cy), sg in ((a, -1), (b, 1)):
        tip = (cx, cy)
        base = (cx + sg * ux * s * 1.6, cy + sg * uy * s * 1.6)
        ax.fill([tip[0], base[0] + px * s, base[0] - px * s], [tip[1], base[1] + py * s, base[1] - py * s], color=color)
    wire(ax, [(x0, y0), (xm - ux * (0.12 + s * 1.6), ym - uy * (0.12 + s * 1.6))], color)
    wire(ax, [(xm + ux * (0.12 + s * 1.6), ym + uy * (0.12 + s * 1.6)), (x1, y1)], color)


def ground(ax, x, y, color=INK):
    wire(ax, [(x, y), (x, y - 0.15)], color)
    for k, w in enumerate([0.4, 0.26, 0.12]):
        wire(ax, [(x - w / 2, y - 0.15 - 0.09 * k), (x + w / 2, y - 0.15 - 0.09 * k)], color)


def label(ax, x, y, s, color=INK, ha="left", va="center", size=7.5, **kw):
    ax.text(x, y, s, ha=ha, va=va, fontsize=size, color=color, **kw)


def frame(ax, title, xlim, ylim):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    ax._panel_title = title


# ----------------------------------------------------------------------------
# Figure 1: the design's chain
# ----------------------------------------------------------------------------

def squeeze_panel(ax):
    frame(ax, "(a) the squeeze: two meshes on one moving shell R(t)", (-0.6, 9.6), (-3.6, 4.4))
    # axial mesh
    y1, y0 = 3.0, 0.0
    capacitor(ax, 0, y0, 0, y1, BLUE)
    label(ax, 0.35, 1.5, "CBANK\n1.35 µF\n40 kV, 1080 J", BLUE)
    gap(ax, 0, y1, 1.6, y1)
    label(ax, 0.8, y1 + 0.45, "switch\n(closed at t = 0)", GREY, ha="center", size=6.5)
    inductor(ax, 1.6, y1, 3.4, y1)
    label(ax, 2.5, y1 + 0.5, "LLEAD 50 nH", ha="center")
    resistor(ax, 3.4, y1, 5.0, y1)
    label(ax, 4.2, y1 + 0.5, "RLEAD 3 mΩ", ha="center")
    varying(ax, 5.0, y1, 7.0, y1, RED)
    label(ax, 6.0, y1 + 0.62, "LAXIAL  L(R(t)) − Le\n24 nH at the start", RED, ha="center")
    wire(ax, [(7.0, y1), (8.0, y1)])
    source(ax, 8.0, y1, 8.0, y0, "I·Rp", RED)
    label(ax, 8.4, 1.5, "VSHELL\nshell's\nresistive\nvoltage", RED)
    wire(ax, [(0, y0), (8.0, y0)])
    ground(ax, 4.0, y0)
    label(ax, 4.0, 1.6, "axial mesh: the bank's current runs\nup the shell and back down the wall", GREY, ha="center", size=6.5)
    # circling mesh
    yb, yt = -3.0, -1.0
    varying(ax, 2.0, yt, 2.0, yb, RED)
    label(ax, 2.75, -2.0, "LCIRC  µ0πR²/l\nshell as a one-turn coil\n16.7 nH at the start\nholds the trapped field", RED)
    wire(ax, [(2.0, yt), (6.4, yt)])
    source(ax, 6.4, yt, 6.4, yb, "leak", RED)
    label(ax, 6.8, -2.0, "VLEAK\nflux leaking\nthrough the shell", RED)
    wire(ax, [(2.0, yb), (6.4, yb)])
    ground(ax, 4.2, yb)
    ax.annotate("", xy=(6.0, -0.75), xytext=(6.0, 2.35),
                arrowprops=dict(arrowstyle="<->", color=GREY, ls="--", lw=0.9))
    label(ax, 6.12, 0.85, "same R(t)", GREY, size=6.5)


def pickup_panel(ax):
    frame(ax, "(b) the pickup coil on the tube's axis", (-0.6, 9.0), (-3.6, 4.4))
    yt, yb = 3.0, -1.5
    source(ax, 0, yt, 0, yb, "leak", RED)
    label(ax, 0.38, 0.75, "VLEAK", RED)
    varying(ax, 0, yt, 2.6, yt, RED)
    label(ax, 1.3, yt + 0.62, "LSHELL  L2(R) − Lc\nshell's own arm", RED, ha="center")
    dot(ax, 2.6, yt)
    inductor(ax, 2.6, yt, 2.6, yb, TEAL, n=7)
    label(ax, 3.1, 0.75, "LPICK  Lc\n0.61 nH\n(shared arm)", TEAL)
    diode(ax, 2.6, yt, 5.0, yt)
    label(ax, 3.8, yt + 0.5, "DR rectifier", ha="center")
    resistor(ax, 5.0, yt, 6.8, yt)
    label(ax, 5.9, yt + 0.5, "RCU 8.9 µΩ\ncopper", ha="center")
    wire(ax, [(6.8, yt), (7.6, yt)])
    capacitor(ax, 7.6, yt, 7.6, yb, BLUE)
    label(ax, 7.95, 0.75, "CPICK\n45 µF", BLUE)
    wire(ax, [(0, yb), (7.6, yb)])
    ground(ax, 3.8, yb)
    label(ax, 4.3, -2.75,
          "Shell and pickup are coaxial one-turn coils whose mutual\n"
          "inductance is the pickup's own Lc, so they form a T.\n"
          "CPICK is drawn at one turn; the 14-turn winding puts the\n"
          "same 77.9 J on 0.237 µF at 25.7 kV.", GREY, ha="center", size=6.5)


def coil_panel(ax):
    frame(ax, "(c) the shot into the Tesla coil", (-2.4, 10.2), (-3.6, 9.4))
    yt, yb = 3.4, -1.0
    capacitor(ax, 0, yt, 0, yb, BLUE)
    label(ax, -0.38, 1.2, "CP\n0.237 µF\n25.7 kV\n(the pickup's\ncapacitor)", BLUE, ha="right")
    resistor(ax, 0, yt, 1.8, yt)
    label(ax, 0.9, yt + 0.48, "RP 10 mΩ", ha="center")
    wire(ax, [(1.8, yt), (3.0, yt)])
    inductor(ax, 3.0, yt, 3.0, yb + 0.9, ORANGE, n=5)
    label(ax, 2.15, 1.6, "LP\n18.7 µH\n4 turns", ORANGE, ha="center")
    gap(ax, 3.0, yb + 0.9, 3.0, yb)
    label(ax, 2.2, -0.45, "gap\nRG 20 mΩ", ha="center", size=6.5)
    wire(ax, [(0, yb), (3.0, yb)])
    ground(ax, 1.5, yb)
    # secondary ladder: 3 sections, dots, top section
    xs = 5.4
    secs = [(-1.0, 0.9), (0.9, 2.8), (2.8, 4.7)]
    ground(ax, xs, -1.0)
    for k, (a, b) in enumerate(secs):
        resistor(ax, xs, a, xs, a + 0.75, n=4, a=0.12, lead=0.15)
        inductor(ax, xs, a + 0.75, xs, b, TEAL, n=3, lead=0.1)
        dot(ax, xs, b)
        wire(ax, [(xs, b), (xs + 1.4, b)])
        capacitor(ax, xs + 1.4, b, xs + 1.4, b - 0.9, color=GREY, p=0.18)
        ground(ax, xs + 1.4, b - 0.9, GREY)
    label(ax, xs, 5.25, "⋮", ha="center", size=12)
    a, b = 5.8, 7.7
    resistor(ax, xs, a, xs, a + 0.75, n=4, a=0.12, lead=0.15)
    inductor(ax, xs, a + 0.75, xs, b, TEAL, n=3, lead=0.1)
    dot(ax, xs, b)
    wire(ax, [(xs, b), (xs + 1.4, b)])
    capacitor(ax, xs + 1.4, b, xs + 1.4, b - 0.9, color=GREY, p=0.18)
    ground(ax, xs + 1.4, b - 0.9, GREY)
    wire(ax, [(xs, b), (xs, b + 0.5)])
    ax.add_patch(Circle((xs, b + 0.85), 0.35, fill=False, color=INK, lw=LW))
    label(ax, xs + 0.55, b + 0.85, "top, n20 (globe RT when lit)")
    label(ax, xs + 1.75, 1.85,
          "secondary: 20 sections\nR 7.48 Ω, L 3.15 mH,\nC 8.66 pF each\n(top section C/2)\n75.7 kHz quarter wave", TEAL)
    # coupling
    for (a, b) in secs:
        ax.annotate("", xy=(xs - 0.35, (a + b) / 2 + 0.3), xytext=(3.35, 1.2),
                    arrowprops=dict(arrowstyle="-", color=GREY, ls=":", lw=0.8))
    label(ax, 4.15, 4.2, "K0…K19\nprimary to\neach section", GREY, ha="center", size=6.5)


def design_figure():
    fig = plt.figure(figsize=(13.0, 11.0))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.15])
    axs = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[1, 1:3])]
    squeeze_panel(axs[0])
    pickup_panel(axs[1])
    coil_panel(axs[2])
    fig.suptitle("The design's circuits in kronspice: bank → squeeze → pickup → Tesla coil\n"
                 "(red: values that follow the plasma run R(t))", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.94), h_pad=3)
    for ax in axs:
        pos = ax.get_position()
        fig.text(pos.x0, pos.y1 + 0.012, ax._panel_title, fontsize=11)
    out = os.path.join(HERE, "flux_ship_circuit.png")
    fig.savefig(out, dpi=170, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)
    return out


# ----------------------------------------------------------------------------
# Figure 2: one Marx generator, stage by stage
# ----------------------------------------------------------------------------

def marx_figure():
    fig, ax = plt.subplots(figsize=(15.5, 6.6))
    frame(ax, "", (-1.0, 21.6), (-2.6, 7.0))
    ya, yb, ycan = 0.0, 4.4, 6.4
    stages = [1, 2, 3, None, 19, 20]
    dx = 3.3
    xs = [1.0 + dx * i for i in range(len(stages))]
    # can (ground) rail on top
    ax.add_patch(Rectangle((-0.6, ycan), xs[-1] + 1.4, 0.12, color=GREY))
    label(ax, -0.6, ycan + 0.4, "its grounded oil can, 20 cm across, 2 m tall: the 20 stages stand inside it as one stack (strays 15 pF per node to the can)", GREY, size=7)
    for i, (k, x) in enumerate(zip(stages, xs)):
        if k is None:
            label(ax, x, 2.2, "⋯  stages 4–18  ⋯", ha="center", size=10)
            continue
        # stage: a_k bottom, CS, RS, LS up to b_k
        capacitor(ax, x, ya, x, 1.5, BLUE)
        resistor(ax, x, 1.5, x, 2.7, n=4, a=0.12, lead=0.15)
        inductor(ax, x, 2.7, x, yb, n=3, lead=0.12)
        dot(ax, x, ya)
        dot(ax, x, yb)
        if i == 0:
            label(ax, x - 0.35, 0.75, "CS 67.5 nF\n40 kV", BLUE, ha="right")
            label(ax, x - 0.25, 2.1, "RS 3 mΩ", ha="right")
            label(ax, x - 0.25, 3.55, "LS 50 nH", ha="right")
        label(ax, x + 0.12, yb + 0.25, f"b{k}", GREY, size=7)
        label(ax, x + 0.3 if k == 1 else x + 0.12, ya - 0.3, "ground" if k == 1 else f"a{k}", GREY, size=7)
        # strays
        capacitor(ax, x, yb, x, ycan, GREY, p=0.15)
        if k > 1:
            wire(ax, [(x, ya), (x, ya - 0.6)], GREY)
            capacitor(ax, x, ya - 0.6, x, ya - 1.6, GREY, p=0.15)
            ground(ax, x, ya - 1.6, GREY)
        else:
            ground(ax, x, ya)
    # charging chains and gaps between neighbours
    for i in range(len(stages) - 1):
        k, x = stages[i], xs[i]
        k2, x2 = stages[i + 1], xs[i + 1]
        if k is None or k2 is None:
            # dashed continuation
            for y in (yb, ya):
                wire(ax, [(x + 0.3 if k is None else x, y), (x2 - 0.3 if k2 is None else x2, y)], GREY, ls=":")
            if k is not None:
                wire(ax, [(x, yb), (x + 1.2, 1.7)], GREY, ls=":")
            continue
        resistor(ax, x, yb, x2, yb, color=TEAL, n=6, a=0.12)
        resistor(ax, x, ya, x2, ya, color=TEAL, n=6, a=0.12)
        gap(ax, x, yb, x2, ya, RED, s=0.14)
        label(ax, (x + x2) / 2 + 0.3, 2.2 + 0.3, f"AG{k}", RED, size=7)
    label(ax, (xs[0] + xs[1]) / 2, yb + 0.42, "RB 10 kΩ (charging)", TEAL, ha="center", size=7)
    label(ax, (xs[0] + xs[1]) / 2 + 0.3, ya - 0.65, "RA 10 kΩ (grounding)", TEAL, ha="center", size=7)
    label(ax, (xs[0] + xs[1]) / 2 + 0.5, 1.75, "triggered\nat t = 0", RED, ha="left", size=6.5)
    label(ax, (xs[1] + xs[2]) / 2 + 0.5, 1.75, "breaks at\n44 kV", RED, ha="left", size=6.5)
    # load from b20
    xl = xs[-1]
    wire(ax, [(xl, yb), (xl + 1.6, yb)])
    varying(ax, xl + 1.6, yb, xl + 1.6, 2.0, RED)
    source(ax, xl + 1.6, 2.0, xl + 1.6, ya - 0.4, "I·Rp", RED)
    ground(ax, xl + 1.6, ya - 0.4)
    label(ax, xl + 1.95, 3.25, "LAXIAL\n20 × (L(R(t)) − Le)\nits share of the tube", RED)
    label(ax, xl + 1.95, 0.85, "VSHELL\nshell's resistive\nvoltage", RED)
    label(ax, 10.8, -2.35,
          "Each gap: kronspice arc element, Cassie law; Rompe–Weizel spark law while the channel forms "
          "(τ = p·d²/(a·U0²), 12 mm, U0 250 V).   19 gaps; stage 20 drives the load directly.",
          GREY, ha="center", size=7.5)
    fig.suptitle("The Marx generator in one of the 20 oil cans, stage by stage (marx.go; export/flux_ship_marx_full.cir)",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out = os.path.join(HERE, "flux_ship_marx_circuit.png")
    fig.savefig(out, dpi=170, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)
    return out


if __name__ == "__main__":
    print(design_figure())
    print(marx_figure())
