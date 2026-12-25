# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""ring_towers, double_hull and pais_cavity side by side, driven the same way.

    python examples/three_rings/viz/three_rings.py [three_rings.json]

Writes three_rings.gif (one cycle, looping) and three_rings.png from
`go run . -json`. Rings are drawn the same size; their gaps are not to scale.
"""
import json
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.collections import PolyCollection
from matplotlib.patches import Circle

here = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) > 1:
    cases = json.load(open(sys.argv[1]))
else:
    cases = json.loads(subprocess.check_output(["go", "run", ".", "-json"], cwd=os.path.dirname(here)))

INK, QUIET, GOLD, NF = "#1b1b1f", "#5b5b66", "#e0a030", 32
cmap, norm = plt.get_cmap("RdBu_r"), plt.Normalize(-1, 1)
SUB = {"ring_towers": "towers round the Earth\n(scaled model, 1.31 MHz)",
       "double_hull": "gap between a craft's two hulls\n5 m radius, 37.7 MHz, 1 kW",
       "pais_cavity": "cavity round the Pais ship's edge\n2 m radius, 381 MHz, 1 MW"}
LAUNCH = {"ring_towers": "towers", "double_hull": "radiators", "pais_cavity": "resonators"}


def volts(v):
    return f"{v / 1e3:.0f} kV" if v >= 1e4 else f"{v:,.0f} V" if v >= 100 else f"{v:.2f} V"


plt.rcParams.update({"font.size": 10, "text.color": INK})
fig, axs = plt.subplots(3, 3, figsize=(12, 13.6))
fig.subplots_adjust(left=0.01, right=0.99, top=0.865, bottom=0.075, wspace=0.0, hspace=0.05)
fig.suptitle("One ring, three examples", fontsize=18, weight="bold", y=0.985)
fig.text(0.5, 0.95, "The same evenly spaced launchers, timed by the same rule: each fires as the wave from the last one arrives",
         ha="center", fontsize=11, color=QUIET)
moving = []
for i, c in enumerate(cases):
    ax = axs[i // 3, i % 3]
    ax.set(xlim=(-2.75, 2.75), ylim=(-2.65, 2.65), aspect="equal"); ax.axis("off")
    if i < 3:
        ax.set_title(f"{c['name']}\n", fontsize=14, weight="bold", pad=20)
        ax.text(0.5, 1.02, SUB[c["example"]], transform=ax.transAxes, ha="center", va="bottom", fontsize=10, color=QUIET)
    v = (np.array(c["re_V"]) + 1j * np.array(c["im_V"])) / c["vmax_V"]
    n = len(v)
    a = 2 * np.pi * (np.arange(n + 1) - 0.5) / n
    ring = PolyCollection([[(r * np.cos(t), r * np.sin(t)) for r, t in ((1.6, a[k]), (2, a[k]), (2, a[k + 1]), (1.6, a[k + 1]))] for k in range(n)],
                          cmap=cmap, norm=norm, lw=0, antialiased=False)
    ax.add_collection(ring)
    for r in (1.6, 2.0):
        ax.add_patch(Circle((0, 0), r, fill=False, ec=INK, lw=0.8))
    for k in range(c["m"]):
        t = 2 * np.pi * k / c["m"]
        ax.add_patch(Circle((2.15 * np.cos(t), 2.15 * np.sin(t)), 0.12, fc=GOLD, ec=INK, lw=0.8))
        lag = (k * c["lag_deg"]) % 360
        ax.text(2.5 * np.cos(t), 2.45 * np.sin(t), f"{lag:.0f}°", ha="center", va="center", fontsize=8.5, color=QUIET)
    ax.text(0, 0.62, f"{c['m']} {LAUNCH[c['example']]}", ha="center", va="center", fontsize=12, weight="bold")
    ax.text(0, 0.0, "standing wave\npeaks stay in place" if c["standing"] else "travelling wave\nruns round the ring", ha="center", va="center", fontsize=11)
    ax.text(0, -0.72, f"{volts(c['vmax_V'])} peak\n{c['mode']} waves round", ha="center", va="center", fontsize=10, color=QUIET)
    moving.append((v, ring))

cb = fig.colorbar(plt.cm.ScalarMappable(norm, cmap), cax=fig.add_axes([0.33, 0.055, 0.34, 0.011]), orientation="horizontal")
cb.set_label("simulated voltage, as a share of each ring's own peak", labelpad=2)
fig.text(0.5, 0.006, "Gold: launchers, with how far each lags the first (degrees of the cycle). Rings are drawn the same size; gaps are not to scale.",
         ha="center", fontsize=9, color=QUIET)


def draw(f):
    for v, ring in moving:
        ring.set_array((v * np.exp(2j * np.pi * f / NF)).real)


for v, _ in moving:                        # start every ring with launcher 1 at its peak
    v *= np.exp(-1j * np.angle(v[0]))
draw(0)
fig.savefig(os.path.join(here, "three_rings.png"), dpi=130)
FuncAnimation(fig, draw, frames=NF).save(os.path.join(here, "three_rings.gif"), writer=PillowWriter(fps=12), dpi=72)
print("wrote three_rings.png, three_rings.gif")
