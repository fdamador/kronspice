# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Hydrogen's n = 2 levels in each theory, from levels.csv (go run . -viz viz)."""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
rows = [r for r in csv.DictReader(open(os.path.join(HERE, "levels.csv"))) if r["n"] == "2"]
by = {int(r["j"]): r for r in rows}
g = lambda j, k: float(by[j][k]) / 1000  # GHz

BLUE, ORANGE, GREY, INK = "#2a6fbb", "#c8641b", "#777777", "#222222"
fig, ax = plt.subplots(figsize=(9, 4.9), dpi=170)


def level(col, y, text, color, dy=0.0):
    ax.plot([col - 0.27, col + 0.27], [y, y], color=color, lw=2.6, solid_capstyle="butt")
    ax.text(col, y + 0.7 + dy, text, ha="center", va="bottom", fontsize=9, color=INK)


level(0, 0, "one level, 4 states", GREY)
level(1, g(-1, "gordon_MHz"), "l = 0", ORANGE)
level(1, g(1, "gordon_MHz"), "l = 1", ORANGE)
level(2, g(-2, "dirac_MHz"), "2P, total 3/2 (4 states)", BLUE)
level(2, g(1, "dirac_MHz"), "2S and 2P, total 1/2 (4 states)", BLUE)
lamb = 1.057845
top = g(1, "dirac_MHz")
level(3, top + 10.96905, "2P, total 3/2", INK)
level(3, top + lamb, "2S, total 1/2", INK)
ax.plot([2.73, 3.27], [top, top], color=INK, lw=2.6, solid_capstyle="butt")
ax.text(3, top - 0.7, "2P, total 1/2", ha="center", va="top", fontsize=9, color=INK)


def gap(col, a, b, text):
    ax.annotate("", (col, a), (col, b), arrowprops=dict(arrowstyle="<->", color=GREY, lw=1))
    ax.text(col + 0.04, (a + b) / 2, text, fontsize=9, va="center", color=GREY)


gap(1.0, g(-1, "gordon_MHz") + 2.6, g(1, "gordon_MHz"), "29.20 GHz")
gap(2.0, top + 2.6, g(-2, "dirac_MHz"), "10.95 GHz")
gap(3.0, top + lamb + 2.6, top + 10.96905, "9.91 GHz")
ax.set_xticks(range(4), ["Schrödinger\n1926", "Gordon–Klein\n1926–27, eq. (1)", "Dirac\n1928, exact solution",
                         "Real atom\n(measured 2S shift)"], fontsize=10)
ax.set_xlim(-0.5, 3.5)
ax.set_ylim(-40, 5)
ax.set_ylabel("Energy from Schrödinger's n = 2 level (GHz)")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.grid(axis="y", color="#e6e6e6", lw=0.7)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "levels.png"))
