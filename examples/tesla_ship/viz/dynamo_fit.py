# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Where a two-plate unipolar dynamo could sit in the ship's floor: a side view,
heights not to scale (platedynamo.go; not part of the design)."""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

here = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "font.size": 17, "svg.hashsalt": "k"})
INK, COPPER, BLUE, GREEN, QUARTZ, METAL = "#222222", "#b87333", "#1f5fae", "#1b8a4a", "#d3e6f2", "#b9c1c8"

f, a = plt.subplots(figsize=(12, 9.4))
f.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.01)
f.suptitle("Where the two turning plates could go", fontsize=25, weight="bold", y=0.975)
a.set(xlim=(-7.6, 7.6), ylim=(-3.6, 7.6))
a.axis("off")


def box(x, y, w, h, c, **k):
    a.add_patch(Rectangle((x, y), w, h, fc=c, ec=INK, lw=1.2, **k))


def arrow(p, q, c, lw=3.5):
    a.annotate("", q, p, arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=24, shrinkA=0, shrinkB=0), zorder=9)


# the floor as it is: hull skin, three quartz layers with metal between
box(-6, -2.75, 12, 0.22, METAL)
for k in range(3):
    box(-6, -2.53 + 0.62 * k, 12, 0.45, QUARTZ)
    box(-6, -2.08 + 0.62 * k, 12, 0.17, METAL)
a.text(0, -1.68, "three quartz layers and their switches, unchanged", ha="center", va="center")
a.text(0, -3.2, "hull skin", ha="center", va="center")

# housing, plates, shaft
box(-6.2, -0.45, 12.4, 2.95, "none", ls="--")
a.text(6.15, 2.75, "vacuum housing", color=INK, ha="right", va="center")
box(-5.9, 0.15, 11.8, 0.24, GREEN)
box(-5.9, 1.55, 11.8, 0.24, GREEN)
box(-0.28, -0.05, 0.56, 3.6, COPPER, zorder=5)
for s in (-1, 1):
    box(s * 5.75 - 0.15, 0.39, 0.3, 1.16, COPPER)
    arrow((s * 0.6, 1.24), (s * 4.0, 1.24), BLUE)
    arrow((s * 4.0, 0.7), (s * 0.6, 0.7), BLUE)
a.text(-4.85, 0.97, "current", color=BLUE, ha="center", va="center")
a.text(4.85, 0.97, "current", color=BLUE, ha="center", va="center")
box(0.9, 2.95, 2.9, 0.75, "#f3e3c8")
a.text(2.35, 3.32, "motor and gears", ha="center", va="center")
a.plot([0.28, 0.9], [3.32, 3.32], c=INK, lw=4)

# coil foot and field
for k in range(7):
    a.plot([-0.55, 0.55], [4.0 + 0.42 * k, 4.2 + 0.42 * k], c=COPPER, lw=5, solid_capstyle="round")
a.text(-0.9, 5.3, "foot of the\nTesla coil", ha="right", va="center")
for x, d in ((1.0, 0.25), (0.0, 0.0)):
    arrow((x + d, 3.95), (x + d, 7.3), GREEN, 4)
a.text(1.6, 5.9, "steady field,\n3.8 mT at the\ncoil's foot", color=GREEN, weight="bold", va="center")

for y, t in ((2.12, "upper plate turns one way"), (-0.17, "lower plate turns the other way")):
    a.text(3.2, y, t, ha="center", va="center", color=GREEN, weight="bold")
a.annotate("sliding contact\nround the rim", (-5.75, 1.0), (-7.5, 3.6), va="center", color=COPPER, weight="bold",
           arrowprops=dict(arrowstyle="-", color=COPPER, lw=1.6))
f.savefig(os.path.join(here, "dynamo_fit.png"), dpi=140)
