# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figures of Ivo_coil_synch from viz/data (written by the Go program).

python examples/Ivo_coil_synch/viz/plot.py
"""
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, AQUA, GREY = "#257de0", "#f47230", "#00b894", "#666666"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e4e4e4", "axes.axisbelow": True, "legend.frameon": False})


def load(name):
    with open(os.path.join(HERE, "data", name + ".csv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, name), dpi=140)
    plt.close(fig)


def stack():
    fig, ax = plt.subplots(figsize=(9.5, 4))
    ax.grid(False)
    ax.add_patch(Rectangle((0, -12), 215, 224, color="#f7f1dc", zorder=0))
    ax.axvline(0, color=GREY, lw=1, ls="-.")
    coils = [(25, 22, 3.0, ORANGE), (30, 22, 3.0, ORANGE), (45, 98, 1.5, AQUA)]
    for r, n, d, c in coils:
        for k in range(n):
            ax.add_patch(plt.Circle((r, (k + 0.5) * 200 / n), d / 2, color=c, zorder=3))
    for k in range(12):
        ax.add_patch(Rectangle((101, k * 200 / 12 + 1.7), 2, 13.3, color=BLUE, zorder=3))
    ax.plot([204, 204], [-8, 208], color=GREY, lw=3)
    for y, x, t, c in ((185, 27.5, "coil 3: two series bifilar coils, r 25 and 30 mm\n(low voltage, high amps)", ORANGE),
                       (135, 45, "coil 2: output, 98 turns, r 45 mm, base grounded\n(also the electric shield)", AQUA),
                       (85, 102, "coil 1: parallel bifilar, 2 × 6 ribbon turns, r 102 mm\n(high voltage)", BLUE),
                       (35, 204, "grounded can, r 204 mm", GREY)):
        ax.plot([x + 3, 226], [y, y], color=c, lw=1, zorder=2)
        ax.text(230, y, t, va="center", fontsize=9)
    ax.annotate("", (46, 15), (101, 15), arrowprops=dict(arrowstyle="<->", color="#191919"))
    ax.text(73.5, 19, "gap 57 mm", ha="center")
    ax.text(152, 150, "degassed oil", ha="center", color=GREY)
    ax.set(xlim=(-4, 216), ylim=(-14, 214), aspect="equal", xlabel="distance from the axis [mm]", ylabel="height [mm]")
    save(fig, "stack.png")


def layout():
    """Circuit and cross-section of the matched machine (matched.go)."""
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(12, 12.6), height_ratios=[1.12, 1])
    ink = "#191919"
    ax.grid(False)
    ax.set(xlim=(-0.6, 21.4), ylim=(-1.7, 10.2), aspect="equal")
    ax.axis("off")
    ax.set_title("Circuit", loc="left", fontweight="bold")

    def wire(*p, c=ink, lw=1.6):
        ax.plot([a for a, _ in p], [b for _, b in p], color=c, lw=lw, solid_joinstyle="round", zorder=2)

    def coil(x, y0, y1, c, n=7, side=1):
        t = [i / 40 for i in range(40 * n + 1)]
        h = (y1 - y0) / n
        ax.plot([x + side * 0.32 * abs(math.sin(math.pi * u)) for u in t], [y0 + h * u for u in t], color=c, lw=2.4, zorder=3)

    def ground(x, y=0.0):
        for k, w in enumerate((0.36, 0.23, 0.1)):
            wire((x - w, y - 0.13 * k), (x + w, y - 0.13 * k))

    def source(x, y, c, text):
        ax.add_patch(plt.Circle((x, y), 0.5, fc="white", ec=c, lw=2, zorder=3))
        t = [i / 20 - 1 for i in range(41)]
        ax.plot([x + 0.3 * u for u in t], [y + 0.2 * math.sin(math.pi * u) for u in t], color=c, lw=1.6, zorder=4)
        ax.text(x, -0.55, text, ha="center", va="top", fontsize=8.5)

    def dot(x, y, c=ink):
        ax.add_patch(plt.Circle((x, y), 0.09, color=c, zorder=5))

    def free(x, y, c):
        ax.add_patch(plt.Circle((x, y), 0.12, fc="white", ec=c, lw=1.8, zorder=5))
        ax.text(x, y + 0.25, "free end", ha="center", fontsize=8.5, color=GREY)

    # High-voltage drive and Tesla transformer
    wire((0.4, 0), (0.4, 0.9))
    source(0.4, 1.4, BLUE, "HV drive\n252 V peak")
    ground(0.4)
    wire((0.4, 1.9), (0.4, 3.4), (2.2, 3.4), (2.2, 3.1))
    coil(2.2, 1.3, 3.1, ink, 4)
    wire((2.2, 1.3), (2.2, 0))
    ground(2.2)
    coil(3.4, 1.3, 3.1, ink, 6, -1)
    wire((3.4, 1.3), (3.4, 0.75))
    wire((3.1, 0.75), (3.7, 0.75), lw=2.4)
    wire((3.1, 0.58), (3.7, 0.58), lw=2.4)
    wire((3.4, 0.58), (3.4, 0))
    ground(3.4)
    ax.text(3.8, 0.66, "15.8 pF", va="center", fontsize=8.5)
    ax.text(2.8, 3.65, "Tesla transformer\n8 : 10.9 turns", ha="center", fontsize=8.5)
    # Coil 1
    wire((3.4, 3.1), (4.7, 3.1), (4.7, 2.7), (6.1, 2.7))
    wire((5.6, 2.7), (5.6, 3.0))
    wire((6.1, 2.7), (6.6, 2.7), (6.6, 3.0))
    for x in (5.6, 6.6):
        coil(x, 3.0, 7.4, BLUE)
        wire((x, 7.4), (x, 7.7))
    wire((5.6, 7.7), (6.6, 7.7))
    wire((6.1, 7.7), (6.1, 8.0))
    free(6.1, 8.0, BLUE)
    dot(5.6, 2.7)
    # Coil 2 and load
    wire((9.3, 0), (9.3, 3.0))
    ground(9.3)
    coil(9.3, 3.0, 7.4, AQUA)
    wire((9.3, 7.4), (9.3, 7.9), (11.2, 7.9), (11.2, 5.9))
    ax.add_patch(Rectangle((10.95, 4.5), 0.5, 1.4, fc="white", ec=ink, lw=1.8, zorder=3))
    wire((11.2, 4.5), (11.2, 0))
    ground(11.2)
    ax.text(11.6, 5.2, "load\n1 kΩ\n700 V\n0.70 A", va="center", fontsize=8.5)
    # Coil 3: B, then A inside it
    for x, name in ((13.9, "B"), (17.6, "A")):
        wire((x, 0), (x, 0.9))
        ground(x)
        source(x, 1.4, ORANGE, "half-bridge " + name + "\n255 V peak")
        wire((x, 1.9), (x, 3.0))
        for k in (0, 1.5):
            coil(x + k, 3.0, 7.4, ORANGE)
        wire((x, 7.4), (x, 7.75), (x + 0.75, 7.75), (x + 0.75, 2.65), (x + 1.5, 2.65), (x + 1.5, 3.0))
        wire((x + 1.5, 7.4), (x + 1.5, 8.0))
        free(x + 1.5, 8.0, ORANGE)
    for x, t, c in ((6.1, "COIL 1\nparallel bifilar, high voltage", BLUE), (10.0, "COIL 2\noutput and shield", AQUA),
                    (16.5, "COIL 3\nseries bifilar pair, B outside A", ORANGE)):
        ax.plot([x - 1.2, x + 1.2], [8.98, 8.98], color=c, lw=3)
        ax.text(x, 9.12, t, ha="center", va="bottom", fontsize=9.5)
    ax.text(10.4, -1.62, "All drives 8.23 MHz, coil 1's phase set so both sources are in step at the load. "
            "Every coil couples to every other through the oil; only ground joins them.", ha="center", fontsize=9, color=GREY)

    # Cross-section, to scale
    bx.grid(False)
    bx.set_title("Cross-section to scale (right half)", loc="left", fontweight="bold")
    bx.add_patch(Rectangle((0, -276), 553, 1152, color="#f7f1dc", zorder=0))
    bx.axvline(0, color=GREY, lw=1, ls="-.")
    for r, n, c in ((40.2, 24.59, ORANGE), (45.2, 21.87, ORANGE), (126.4, 7.72, AQUA)):
        for k in range(int(n) + 1):
            z = (k + 0.5) * 600 / n
            if z < 600:
                bx.add_patch(plt.Circle((r, z), 5 if c == AQUA else 3, color=c, zorder=3))
    for k in range(7):
        z = k * 600 / 7.04
        bx.add_patch(Rectangle((273.4, z + 8), 6, 68, color=BLUE, zorder=3))
    bx.plot([0, 553, 553, 0], [-276, -276, 876, 876], color=GREY, lw=3)
    for y, x, t, c in ((560, 45, "coil 3: B 21.87 turns at r 45 mm, A 24.59 turns at r 40 mm\n6.21 m of wire each", ORANGE),
                       (375, 126, "coil 2: 7.72 turns, r 126 mm\n6.13 m of wire (drawn thicker than its 1.5 mm)", AQUA),
                       (195, 276, "coil 1: 2 × 3.52 ribbon turns, r 276 mm\n6.11 m each strand", BLUE),
                       (-120, 553, "closed grounded can, 1.11 m across, 1.15 m high", GREY)):
        bx.plot([x + 6, 590], [y, y], color=c, lw=1, zorder=2)
        bx.text(602, y, t, va="center", fontsize=9)
    bx.text(415, 700, "degassed oil", ha="center", color=GREY)
    bx.annotate("", (0, -60), (276, -60), arrowprops=dict(arrowstyle="<->", color=ink))
    bx.text(138, -110, "276 mm", ha="center", fontsize=9)
    bx.set(xlim=(-8, 1240), ylim=(-290, 890), aspect="equal", xlabel="distance from the axis [mm]", ylabel="height [mm]",
           xticks=[0, 100, 200, 300, 400, 500])
    bx.spines["bottom"].set_bounds(0, 553)
    bx.xaxis.set_label_coords(0.22, -0.07)
    save(fig, "layout.png")


def gap():
    g = load("gap")
    x = g["gap"]
    fig, a = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
    a[0][0].plot(x, [v / 1e3 for v in g["Xgap"]], "o-", color=BLUE)
    a[0][0].set(title="Reactance across the gap [kΩ]", ylim=(0, None))
    a[0][1].plot(x, g["ZthR"], "o-", color=AQUA, label="resistance")
    a[0][1].plot(x, g["ZthX"], "o--", color=ORANGE, label="reactance")
    a[0][1].set(title="Source impedance the load sees [Ω]")
    a[0][1].legend()
    a[1][0].plot(x, [v / 1e3 for v in g["f"]], "o-", color=BLUE)
    a[1][0].set(title="Frequency that keeps coil 1 resonant [kHz]", xlabel="gap [mm]")
    a[1][1].plot(x, g["off"], "o-", color=ORANGE)
    a[1][1].axhline(0, color=GREY, lw=1)
    a[1][1].set(title="Out of step if nothing is retuned [°]", xlabel="gap [mm]")
    save(fig, "gap.png")


def feedback():
    runs = [("closed", "all three loops", AQUA), ("open", "no feedback", GREY)]
    fig, a = plt.subplots(4, 1, figsize=(9, 8.6), sharex=True, height_ratios=[1, 2, 2, 1.4])
    for m, lab, c in runs:
        d = load("control_kva_" + m)
        t = [1e3 * v for v in d["t"]]
        a[1].plot(t, d["V"], color=c, lw=1.6, label=lab, zorder=3 if m == "closed" else 2)
        a[2].plot(t, d["err"], color=c, lw=1.8, label=lab if m == "closed" else "without the sync loops")
        a[3].plot(t, [v / 1e3 for v in d["f"]], color=c, lw=1.8)
        if m == "closed":
            a[0].plot(t, [v * 1e3 for v in d["gap"]], color="#191919")
    a[0].set(title="Gap [mm]")
    a[1].set(title="Load voltage [V rms] (load steps at 40, 70 and 100 ms)", ylim=(600, 1200))
    a[1].legend(ncols=3, loc="upper right")
    a[2].set(title="Angle between the two sources at the load [°]")
    a[2].legend(loc="lower left")
    a[3].set(title="Drive frequency [kHz]", xlabel="time [ms]")
    save(fig, "feedback.png")


def two_signals():
    runs = [("closed", "all three loops", AQUA), ("voltage_only", "voltage loop only", GREY)]
    fig, a = plt.subplots(4, 1, figsize=(9, 9), sharex=True, height_ratios=[2, 1.4, 2, 1.4])
    for m, lab, c in runs:
        d = load("control_matched_" + m)
        t = [1e3 * v for v in d["t"]]
        z = 3 if m == "closed" else 2
        a[0].plot(t, d["V"], color=c, lw=1.4, label=lab, zorder=z)
        a[1].plot(t, d["u"], color=c, lw=1.4, zorder=z)
        a[2].plot(t, d["err"], color=c, lw=1.8, zorder=z)
        a[3].plot(t, [v / 1e6 for v in d["f"]], color=c, lw=1.8, zorder=z)
    a[0].set(title="Load voltage [V rms], set to 500 V", ylim=(300, 960))
    for x, s in [(4, "700 Ω"), (7, "1300 Ω"), (10, "1000 Ω"), (13, "signal 1\n10 ns late"), (18, "oil\n−2 %"), (23, "feed capacitor\n−2 %")]:
        a[0].text(x + 0.15, 945, s, va="top", fontsize=8.5)
        for b in a:
            b.axvline(x, color="#cccccc", lw=0.8, zorder=0)
    a[0].legend(loc="lower center", bbox_to_anchor=(0.47, 0.02))
    a[1].set(title="Amplitude of both signals (1 = 255 V peak, the bridges' limit)", ylim=(0, 1.08))
    a[2].set(title="Angle between the two sources at the load [°]")
    a[3].set(title="Drive frequency [MHz]", xlabel="time [ms]")
    a[3].ticklabel_format(useOffset=False)
    save(fig, "two_signals.png")


stack()
layout()
gap()
feedback()
two_signals()
