# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The Tesla column with a 20 kW plasma ball as its load at the top.

    python examples/pais_cavity/viz/plasmaball_diagram.py [runs.json]
"""
import json
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) > 1:
    d = json.load(open(sys.argv[1]))
else:
    d = json.loads(subprocess.check_output(["go", "run", ".", "-plasmaball-json"], cwd=os.path.dirname(here)))
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False, "svg.hashsalt": "k"})
BLUE, ORANGE, GREEN, RED, GREY, COPPER = "#2a6fbb", "#d9822b", "#1b8a4a", "#c0392b", "#777777", "#b87333"

fig = plt.figure(figsize=(17, 12.4))
fig.suptitle("A 20 kW plasma ball as the load: does E×B stay up?", fontsize=22, weight="bold", y=0.975)


def head(a, t, s):
    a.text(0, 1.115, t, transform=a.transAxes, fontsize=16, weight="bold")
    a.text(0, 1.045, s, transform=a.transAxes, fontsize=13, color="#444444")


# 1. the parts
a = fig.add_axes([0.04, 0.07, 0.29, 0.78])
head(a, "1. How it is connected", "not to scale; cabin left out")
a.texts[-1].set_position((0, 1.015)); a.texts[-2].set_position((0, 1.045))
a.set_xlim(-2.6, 2.6)
a.set_ylim(0, 10)
a.axis("off")
y = np.linspace(1.75, 5.7, 900)
a.plot(0.28 * np.sin((y - 1.75) / 3.95 * 2 * np.pi * 16), y, color=COPPER, lw=1.8)
a.text(0.5, 3.6, "Tesla coil\n(the column)", color=COPPER, weight="bold", va="center")
a.add_patch(FancyBboxPatch((-0.62, 1.05), 1.24, 0.6, boxstyle="round,pad=0.03", fc="#ffd9a0", ec="#222222"))
a.text(0, 1.35, "primary", ha="center", va="center", weight="bold")
for k in range(5):
    a.plot([-1.7, 1.7], [0.62 - 0.12 * k] * 2, color=COPPER if k % 2 == 0 else "#222222", lw=2)
a.plot([0, 0], [1.02, 0.62], color=COPPER, lw=1.8)
a.text(1.85, 0.38, "plates", va="center", ha="left", fontsize=12)
a.annotate("", (-1.1, 5.4), (-1.1, 2.2), arrowprops=dict(arrowstyle="-|>", color=GREEN, lw=6, mutation_scale=30))
a.text(-1.35, 3.8, "E×B up\n20 kW", color=GREEN, weight="bold", ha="right", va="center", fontsize=15)
a.plot([0, 0], [5.7, 6.0], color=COPPER, lw=1.8)
a.plot([-1.9, 1.0], [6.0, 6.0], color=COPPER, lw=1.8)
# coil round the bulb, tank capacitor
t = np.linspace(0, 1, 700)
a.plot(1.0 * np.cos(2 * np.pi * 7 * t), 6.35 + 2.1 * t + 0.12 * np.sin(2 * np.pi * 7 * t), color=COPPER, lw=1.8, zorder=1)
a.plot([1.0, 1.0], [6.0, 6.35], color=COPPER, lw=1.8)
a.add_patch(Circle((0, 7.4), 0.86, fc="white", ec="#5b7fa6", lw=2.2, zorder=2))
for r_, c_ in ((0.68, "#ffe3b0"), (0.5, "#ffbf5e"), (0.3, "#ff8c2e")):
    a.add_patch(Circle((0, 7.4), r_, fc=c_, ec="none", zorder=3))
a.text(0, 7.4, "plasma", ha="center", va="center", zorder=4, weight="bold", fontsize=12)
a.plot([1.0, 1.0], [8.45, 8.9], color=COPPER, lw=1.8)
a.plot([-1.9, 1.0], [8.9, 8.9], color="#222222", lw=1.8)
a.plot([-1.9, -1.9], [6.0, 7.33], color=COPPER, lw=1.8)
a.plot([-1.9, -1.9], [7.47, 8.9], color="#222222", lw=1.8)
for yy in (7.33, 7.47):
    a.plot([-2.2, -1.6], [yy, yy], color="#222222", lw=3)
a.text(-1.78, 6.72, "0.99 nF", ha="left", va="center", fontsize=12)
a.plot([0, 0], [8.9, 9.15], color="#222222", lw=1.8)
a.add_patch(Rectangle((-0.75, 9.15), 1.5, 0.12, fc="#222222"))
a.text(0.9, 9.2, "hull", va="center", fontsize=12)
a.text(1.2, 7.4, "heating coil\n168 turns\n\nquartz bulb\nargon, 1 atm\nball 20 cm", va="center", fontsize=12)

# 2. flow within the cycle
a = fig.add_axes([0.42, 0.55, 0.555, 0.29])
head(a, "2. E×B flow through three cycles", "at the deck, column at 27.6 kV")
r = d["fixed"]
i = r["Time"].index(min(r["Time"], key=lambda q: abs(q - 0.19)))
x = np.linspace(0, 3, 1200)
w = lambda lo, hi: ((lo + hi) + (hi - lo) * np.cos(4 * np.pi * x)) / 2e3  # noqa: E731
m = w(r["Lo"][i], r["Hi"][i])
a.fill_between(x, 0, m, color=GREEN, alpha=0.25, lw=0)
a.plot(x, m, color=GREEN, lw=2.6, label="in its matched coil: always up, mean 20 kW")
g = w(d["direct"][0], d["direct"][1])
a.plot(x, g, color=RED, lw=2, ls="--", label="wired straight to the top: up and down, mean 0.3 kW")
a.axhline(0, color="#222222", lw=1)
a.set_xlabel("time, cycles (one cycle is 14.7 µs)")
a.set_ylabel("kW, up is positive")
a.set_xlim(0, 3)
a.set_ylim(-42, 62)
a.legend(frameon=False, loc="upper left", ncol=2, fontsize=12.5)

# 3. start and disturbances
t = np.array(r["Time"]) * 1e3
c = d["control"]
b1 = fig.add_axes([0.42, 0.3, 0.555, 0.135])
head(b1, "3. From lighting it, through two disturbances", "gas flow takes 40% more heat from 200 ms, 40% less from 400 ms")
b1.texts[-1].set_position((0, 1.08)); b1.texts[-2].set_position((0, 1.24))
b1.plot(t, np.array(r["T"]) / 1e3, color=BLUE, lw=2.2, label="primary's voltage fixed")
b1.plot(t, np.array(c["T"]) / 1e3, color=ORANGE, lw=2.2, label="voltage controlled")
b1.set_ylabel("ball,\nthousand K")
b1.set_ylim(6.2, 9)
b1.legend(frameon=False, loc="lower right", ncol=2, fontsize=12.5)
b2 = fig.add_axes([0.42, 0.07, 0.555, 0.18])
b2.fill_between(t, np.array(r["Lo"]) / 1e3, np.array(r["Hi"]) / 1e3, color=GREEN, alpha=0.25, lw=0)
b2.plot(t, np.array(r["Mean"]) / 1e3, color=GREEN, lw=2.4)
b2.axhline(0, color="#222222", lw=1)
b2.set_ylabel("E×B flow, kW")
b2.set_xlabel("time after lighting, ms")
b2.set_ylim(-8, 48)
b2.text(250, 26, "range within each cycle, and mean (voltage fixed)", color=GREEN, weight="bold")
b2.annotate("dips below zero for\nthe first 30 ms or so", (6, -1.8), (62, 3.5), color=RED, fontsize=12.5, arrowprops=dict(arrowstyle="-|>", color=RED))
for b in (b1, b2):
    b.set_xlim(0, 600)
    for q in (200, 400):
        b.axvline(q, color=GREY, ls=":", lw=1.5)
b1.set_xticklabels([])
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "plasmaball_diagram." + e), dpi=110, metadata={"Date": None} if e == "svg" else None)
