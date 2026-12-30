# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The report's figures, from the CSV files (go run . -viz viz)."""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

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


# ---- the ladder, two cells ----
fig, ax = plt.subplots(figsize=(9, 3.9), dpi=170)
LW = 1.6


def coil_h(x0, x1, y, color):
    a, b = x0 + 0.28, x1 - 0.28
    ax.plot([x0, a], [y, y], color=INK, lw=LW)
    ax.plot([b, x1], [y, y], color=INK, lw=LW)
    t = np.linspace(0, 1, 200)
    ax.plot(a + (b - a) * t, y + 0.13 * np.abs(np.sin(4 * np.pi * t)), color=color, lw=2.1)


def coil_v(x, y0, y1, color):
    a, b = y0 + 0.45, y1 - 0.45
    ax.plot([x, x], [y0, a], color=INK, lw=LW)
    ax.plot([x, x], [b, y1], color=INK, lw=LW)
    t = np.linspace(0, 1, 200)
    ax.plot(x + 0.09 * np.abs(np.sin(4 * np.pi * t)), a + (b - a) * t, color=color, lw=2.1)


def cap_v(x, y0, y1, color):
    m = (y0 + y1) / 2
    ax.plot([x, x], [y0, m - 0.06], color=INK, lw=LW)
    ax.plot([x, x], [m + 0.06, y1], color=INK, lw=LW)
    for d in (-0.06, 0.06):
        ax.plot([x - 0.14, x + 0.14], [m + d, m + d], color=color, lw=2.6)


T, G = 2.0, 0.0
ax.plot([0.0, 7.1], [G, G], color=INK, lw=LW)
ax.add_patch(plt.Rectangle((-0.3, 0.55), 0.6, 0.9, fill=False, ec=INK, lw=LW))
ax.text(0, 1, "inside\nof node 1", ha="center", va="center", fontsize=8.5)
ax.plot([0, 0], [G, 0.55], color=INK, lw=LW)
ax.plot([0, 0, 1.0], [1.45, T, T], color=INK, lw=LW)
for k, x in enumerate((1.0, 3.2, 5.4)):
    ax.plot([x], [T], "o", color=INK, ms=5)
    ax.plot([x, x + 0.62], [T, T], color=INK, lw=LW)
    cap_v(x, G, T, BLUE)
    coil_v(x + 0.62, G, T, GREY)
    ax.text(x, T + 0.12, "v%s" % "\u2081\u2082\u2083"[k], ha="center", va="bottom", fontsize=11)
    ax.text(x - 0.19, 1.0, "1/x", color=BLUE, ha="right", va="center", fontsize=10)
    ax.text(x + 0.76, 1.0, "|e|", color=GREY, ha="left", va="center", fontsize=10)
    if k < 2:
        coil_h(x + 0.62, x + 2.2, T, ORANGE)
        ax.text(x + 1.41, T + 0.24, "2 + \u03b1\u00b2(e + 1/x)", color=ORANGE, ha="center", va="bottom", fontsize=10.5)
        ax.annotate("", (x + 1.75, T - 0.22), (x + 1.1, T - 0.22), arrowprops=dict(arrowstyle="->", color=INK, lw=1))
        ax.text(x + 1.42, T - 0.31, "i%s" % "\u2081\u2082"[k], ha="center", va="top", fontsize=10)
ax.plot([6.02, 6.75], [T, T], color=INK, lw=LW)
ax.plot([6.75, 7.1], [T, T], color=INK, lw=LW, ls=":")
ax.text(0, -0.2, "nucleus", ha="center", va="top", fontsize=10)
ax.text(7.1, -0.2, "far away: short circuit", ha="right", va="top", fontsize=10)
ax.annotate("", (4.4, -0.33), (1.0, -0.33), arrowprops=dict(arrowstyle="->", color=GREY, lw=1))
ax.text(2.7, -0.42, "distance from the nucleus, x = r/a\u2080", ha="center", va="top", fontsize=9.5, color=GREY)
ax.set_xlim(-0.5, 7.3)
ax.set_ylim(-0.75, 2.75)
ax.axis("off")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "ladder.png"))

# ---- what the coils do ----
diss = list(csv.reader(open(os.path.join(HERE, "coil_terms.csv"))))[1:]
fig, ax = plt.subplots(figsize=(9, 4.3), dpi=170)
names = ["Rest energy only, 2\n(Kron 1945)", "2 + \u03b1\u00b2e", "2 + \u03b1\u00b2/x", "2 + \u03b1\u00b2(e + 1/x)\n(Dirac 1928)"]
for c, r in enumerate(diss):
    s12, p12, p32 = (float(v) / 1000 for v in r[1:])
    if abs(p32 - p12) < 0.1:
        level(c, p12, "2S, 2P, all together", GREY, dy=-0.35)
    else:
        level(c, p32, "2P, total 3/2", BLUE, dy=-0.35)
        level(c, p12, "2S and 2P, total 1/2", BLUE, dy=-0.35)
        gap(c, p12 + 1.7, p32, "%.2f GHz" % (p32 - p12))
ax.set_xticks(range(4), names, fontsize=10)
ax.set_xlim(-0.5, 3.5)
ax.set_ylim(-19, 5)
ax.set_xlabel("What the series coils contain")
ax.set_ylabel("Resonance, from Schr\u00f6dinger's\nn = 2 level (GHz)")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.grid(axis="y", color="#e6e6e6", lw=0.7)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "coil_terms.png"))

# ---- the three kinds of line ----
bands = [r for r in csv.DictReader(open(os.path.join(HERE, "bands.csv")))]
fig, ax = plt.subplots(figsize=(9, 4.0), dpi=170)
w = np.linspace(1, 3.05, 300)
ax.axvspan(-1, 1, color="#eeeeee", lw=0)
ax.axhline(0, color=GREY, lw=0.8)
ax.plot(w, np.sqrt(w * w - 1), color=BLUE, lw=1.6, label="Dirac's equation")
ax.plot(-w, -np.sqrt(w * w - 1), color=BLUE, lw=1.6)
pts = [(float(r["W_mc2"]), float(r["phase_lag_mc_per_h"])) for r in bands if abs(float(r["W_mc2"])) > 1]
ax.plot(*zip(*pts[::2]), "o", color=ORANGE, ms=4.5, label="ladder circuit")
ax.text(2.0, -1.35, "series coils,\nshunt capacitors:\nphase moves outward", ha="center", va="center", fontsize=9.5)
ax.text(0, 1.5, "coils only:\nthe wave dies away\n(bound electrons\nlive here)", ha="center", va="center", fontsize=9.5)
ax.text(-2.0, 1.35, "series capacitors,\nshunt coils:\nphase moves inward", ha="center", va="center", fontsize=9.5)
ax.set_xlim(-3.05, 3.05)
ax.set_xlabel("Total energy W, including the rest energy (mc\u00b2)")
ax.set_ylabel("Phase lag per unit length (mc/h)")
ax.legend(frameon=False, loc="lower right", fontsize=9)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "bands.png"))
