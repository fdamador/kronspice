# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figures of Kapanadze: the drawing redrawn, and results from viz/data.

go run ./examples/Kapanadze -data examples/Kapanadze/viz/data
python examples/Kapanadze/viz/plot.py
"""
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, INK, GREY = "#257de0", "#f47230", "#222222", "#666666"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "axes.axisbelow": True, "legend.frameon": False})


def load(name):
    with open(os.path.join(HERE, "data", name + ".csv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, name), dpi=140)
    plt.close(fig)


def schematic():
    fig, ax = plt.subplots(figsize=(12, 7))
    ax.set(xlim=(0, 24), ylim=(0, 14), aspect="equal")
    ax.axis("off")

    def w(*p, lw=1.4):
        ax.plot([a for a, _ in p], [b for _, b in p], color=INK, lw=lw, solid_joinstyle="round")

    def t(x, y, s, **k):
        ax.text(x, y, s, va="center", fontsize=9, color=INK, **k)

    def coil(x, y, length, n, vertical=False, lw=1.4, side=1):
        r = length / n / 2
        for k in range(n):
            q = [math.pi * i / 20 for i in range(21)]
            a = [x + r + 2 * r * k - r * math.cos(v) for v in q]
            b = [y + side * r * math.sin(v) for v in q]
            if vertical:
                a, b = [x + side * r * math.sin(v) for v in q], [y + r + 2 * r * k - r * math.cos(v) for v in q]
            ax.plot(a, b, color=INK, lw=lw)

    def earth(x, y, s):
        for k in range(4):
            w((x - 0.9 + 0.22 * k, y - 0.22 * k), (x + 0.9 - 0.22 * k, y - 0.22 * k), lw=3)
        t(x, y - 1.2, s, ha="center")

    # pulser
    ax.add_patch(plt.Circle((4, 12.6), 0.7, fill=False, color=INK, lw=1.4))
    t(4, 12.6, "~", ha="center")
    t(4, 13.65, "source 1–3 kV, 50 Hz", ha="center")
    w((3.3, 12.6), (1.6, 12.6), (1.6, 11.3))
    ax.add_patch(plt.Polygon([(1.25, 11.3), (1.95, 11.3), (1.6, 10.7)], fill=False, color=INK, lw=1.4))
    w((1.25, 10.7), (1.95, 10.7))
    w((1.6, 10.7), (1.6, 7.7), (3.7, 7.7), (3.7, 6.9))
    w((4.7, 12.6), (6.4, 12.6), (6.4, 11.9))
    coil(6.4, 10.1, 1.8, 4, vertical=True)
    w((6.95, 10.1), (6.95, 11.9), lw=4)
    t(7.25, 11, "choke (lamp ballast)\n1.2 H, 40 Ω")
    w((6.4, 10.1), (6.4, 8.75))
    w((1.6, 9.4), (3.45, 9.4))
    w((4.55, 9.4), (6.4, 9.4))
    ax.add_patch(plt.Circle((4, 9.4), 0.55, fill=False, color=INK, lw=1.4))
    w((3.6, 9.65), (3.85, 9.4), (3.6, 9.15))
    w((4.4, 9.65), (4.15, 9.4), (4.4, 9.15))
    t(4, 10.3, "gap, fires at 50 Hz", ha="center")
    w((6, 8.75), (6.8, 8.75), lw=3)
    w((6, 8.45), (6.8, 8.45), lw=3)
    t(7.1, 8.6, "C1  0.1 µF")
    w((6.4, 8.45), (6.4, 7.7), (4.3, 7.7), (4.3, 6.9), (4, 6.2), (3.7, 6.9))
    # core stack
    ax.add_patch(plt.Rectangle((2.7, 5.0), 2.6, 1.55, fill=False, color=GREY, lw=5))
    t(5.7, 6.0, "5 flyback (TVS) cores stacked\nprimary 1 turn, secondary 3 turns")
    # heavy side
    w((2.7, 4.7), (2.9, 5.3), (3.4, 4.6), (3.7, 5.3), (4.2, 4.6), (4.5, 5.3), (5, 4.7), lw=3)
    w((2.7, 4.7), (1.6, 4.7), (1.6, 2.4), lw=3)
    w((5, 4.7), (12, 4.7), lw=3)
    earth(1.6, 2.4, "earth rod 1 (58 Ω)")
    w((12, 6.4), (12, 3), (15.2, 3), lw=3)
    w((15.6, 3), (19, 3), (19, 6.4), lw=3)
    w((15.2, 2.4), (15.2, 3.6), lw=3)
    w((15.6, 2.4), (15.6, 3.6), lw=3)
    t(15.4, 1.95, "C2  20 µF, 1000 V", ha="center")
    coil(12, 6.4, 7, 6, lw=3)
    t(15.5, 5.6, "tank tuned to 50 Hz (0.507 H)", ha="center")
    w((12, 7.6), (19, 7.6), lw=8)
    t(19.4, 7.6, "power transformer\n(welding type), 220 : 60")
    coil(13.5, 8.8, 4, 4, lw=3, side=-1)
    w((13.5, 8.8), (13.5, 11), (14.6, 11), lw=3)
    w((17.5, 8.8), (17.5, 11), (16.4, 11), lw=3)
    ax.add_patch(plt.Rectangle((14.6, 10.7), 1.8, 0.6, fill=False, color=INK, lw=3))
    t(15.5, 11.75, "load 3.6 Ω", ha="center")
    w((19, 4.7), (22, 4.7), (22, 2.4), lw=3)
    earth(22, 2.4, "earth rod 2 (58 Ω)")
    ax.annotate("", (3.4, 0.6), (20.2, 0.6), arrowprops=dict(arrowstyle="<->", color=GREY))
    t(11.8, 0.95, "10 m", ha="center")
    for x, y in ((1.6, 9.4), (6.4, 9.4), (12, 4.7), (19, 4.7)):
        ax.plot(x, y, "o", color=INK, ms=5)
    save(fig, "circuit.png")


def results():
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    c = load("cycle")
    a, ms = ax[0][0], [1e3 * x for x in c["t"]]
    a.plot(ms, [-x / 1e3 for x in c["source"]], color=GREY, lw=1.5, label="source")
    a.plot(ms, [x / 1e3 for x in c["c1"]], color=BLUE, lw=2, label="C1")
    a.set(title="One mains cycle at 3 kV: C1 charges, holds, and fires at 6 ms", xlabel="time [ms]", ylabel="voltage [kV]")
    a.legend(loc="upper right")
    p = load("pulse")
    a = ax[0][1]
    us = [1e6 * x for x in p["t"]]
    a.plot(us, [-x for x in p["arc"]], color=BLUE, lw=2, label="gap and primary")
    a.plot(us, [-x for x in p["secondary"]], color=ORANGE, lw=2, label="heavy wire and earth rods")
    a.set(title="The pulse: over in microseconds, the tank needs 50 Hz", xlabel="time after firing [µs]", ylabel="current [A]")
    a.legend(loc="upper right")
    b = load("books")
    a = ax[1][0]
    names = [("earth", "earth rods"), ("arc", "arc"), ("supply", "source, choke, diode"), ("primary", "primary loop"), ("cores", "cores"), ("load", "load")]
    v = [b[k][-1] for k, _ in names]
    a.barh([n for _, n in names], v, color=[BLUE] * 5 + [ORANGE], height=0.6)
    a.invert_yaxis()
    a.grid(axis="y", visible=False)
    a.set(title=f"Where the {b['in'][-1]:.0f} W go at 3 kV", xlabel="mean power [W]", xlim=(0, 60))
    for i, x in enumerate(v):
        a.text(x + 0.7, i, f"{x:.1f} W" if x > 0.1 else f"{x * 1e9:.1f} nW", va="center", color=INK)
    g = load("ground")
    a = ax[1][1]
    a.loglog(g["loop"], g["v1kw"], "o-", color=BLUE, lw=2, ms=8)
    for x, y in zip(g["loop"], g["v1kw"]):
        a.annotate(f"{y:.0f} V", (x, y), xytext=(-6, 7), textcoords="offset points", ha="right", color=INK)
    a.axhline(230, color=GREY, lw=1.5, ls="--")
    a.text(118, 212, "a mains phase, 230 V", color=INK, va="top", ha="right")
    a.set(title="Voltage needed between the rods for 1 kW in the load", xlabel="resistance of the earth loop [Ω]", ylabel="50 Hz voltage [V rms]", ylim=(80, 1200), xlim=(0.55, 160))
    a.set_xticks([1, 4, 10, 20, 50, 116], ["1", "4", "10", "20", "50", "116"])
    a.set_yticks([100, 200, 500, 1000], ["100", "200", "500", "1000"])
    a.minorticks_off()
    save(fig, "results.png")


def evolved():
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    a = ax[0]
    for name, color, mark, label in (("wire", BLUE, "o", "wire in place of the earth"), ("wire_seed2", BLUE, "x", "same, second seed"),
                                     ("parts", ORANGE, "o", "earth rods kept"), ("parts_seed2", ORANGE, "x", "same, second seed")):
        d = load("evolved_" + name)
        a.loglog(d["in"], d["load"], mark, color=color, ms=6, label=label)
    a.loglog([10, 1300], [10, 1300], color=GREY, lw=1.5, ls="--")
    a.text(60, 75, "load = input", color=INK, ha="right")
    a.set(title="Evolved designs: load power against input", xlabel="input [W]", ylabel="power in the 3.6 Ω load [W]", xlim=(9, 1500), ylim=(0.3, 1500))
    a.legend(loc="lower right")
    a = ax[1]
    names = ["load", "load transformer", "arc", "windings", "wire", "source, choke, diode", "cores"]
    v = [379, 66.7, 47, 24.0, 20.2, 11, 0.5]  # run_output.txt, study 6, "wire, balanced"
    a.barh(names, v, color=[ORANGE] + [BLUE] * 6, height=0.6)
    a.invert_yaxis()
    a.grid(axis="y", visible=False)
    a.set(title="Where the 549 W go in the balanced design", xlabel="mean power [W]", xlim=(0, 430))
    for i, x in enumerate(v):
        a.text(x + 5, i, f"{x:.0f} W" if x > 1 else f"{x:.1f} W", va="center", color=INK)
    save(fig, "evolved.png")


schematic()
results()
evolved()
