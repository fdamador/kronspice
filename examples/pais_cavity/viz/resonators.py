# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The Pais ship with 4, 6 and 8 microwave resonators round its edge.

    python examples/pais_cavity/viz/resonators.py [resonators.json]

Writes resonators.gif (one microwave cycle, looping) and resonators.png from
`go run . -resonators-json`. The hull and the resonators' shape and size are an
illustration; the colours are the simulated voltage across the edge cavity.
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
from matplotlib.patches import Circle, Ellipse, Polygon

here = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) > 1:
    cases = json.load(open(sys.argv[1]))
else:
    cases = json.loads(subprocess.check_output(["go", "run", ".", "-resonators-json"], cwd=os.path.dirname(here)))

INK, QUIET, HULL, HORN = "#1b1b1f", "#5b5b66", "#c9ced6", "#e0a030"
NF, TILT = 32, 0.34          # frames per cycle; height/width of the tilted disc
vmax = max(c["vmax_V"] for c in cases) / 1e3
cmap, norm = plt.get_cmap("RdBu_r"), plt.Normalize(-vmax, vmax)

plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK})
fig, axs = plt.subplots(2, 3, figsize=(13, 8.4), gridspec_kw={"height_ratios": [0.72, 1]})
fig.subplots_adjust(left=0.02, right=0.98, top=0.86, bottom=0.135, wspace=0.04, hspace=0.03)
fig.suptitle("The Pais ship with microwave resonators round its edge", fontsize=16, weight="bold", y=0.975)
fig.text(0.5, 0.915, f"2 m ring, 5 cm cavity, {cases[0]['f_Hz'] / 1e6:.0f} MHz, 1 MW shared by all resonators; colour is the simulated voltage across the cavity",
         ha="center", color=QUIET)


def ring_cells(n, r0, r1, sy=1.0, y0=0.0):
    a = 2 * np.pi * (np.arange(n + 1) - 0.5) / n
    c, s = np.cos(a), np.sin(a) * sy
    return [[(r0 * c[k], y0 + r0 * s[k]), (r1 * c[k], y0 + r1 * s[k]), (r1 * c[k + 1], y0 + r1 * s[k + 1]), (r0 * c[k + 1], y0 + r0 * s[k + 1])]
            for k in range(n)]


def wall_cells(n, r, h):
    """The front half of the edge, seen from outside: cells of height h."""
    a = 2 * np.pi * (np.arange(n + 1) - 0.5) / n
    cells, idx = [], []
    for k in range(n):
        if np.sin((a[k] + a[k + 1]) / 2) < 0:
            p, q = (r * np.cos(a[k]), r * np.sin(a[k]) * TILT), (r * np.cos(a[k + 1]), r * np.sin(a[k + 1]) * TILT)
            cells.append([(p[0], p[1] - h), (q[0], q[1] - h), (q[0], q[1] + h), (p[0], p[1] + h)])
            idx.append(k)
    return cells, np.array(idx)


moving = []
for j, c in enumerate(cases):
    v = (np.array(c["re_V"]) + 1j * np.array(c["im_V"])) / 1e3
    n, ang = len(v), np.radians(c["emitter_deg"])
    ax = axs[0, j]                                    # the ship, tilted
    ax.set(xlim=(-2.75, 2.75), ylim=(-1.25, 1.5), aspect="equal"); ax.axis("off")
    how = "in phase" if c["step_deg"] == 0 else f"each {abs(c['step_deg']):.0f}° after the last"
    ax.set_title(f"{c['m']} resonators, {how}", fontsize=13, weight="bold")

    def horn(t, z):
        x, y = np.cos(t), np.sin(t) * TILT
        ax.add_patch(Polygon([(2.04 * x - 0.05, 2.04 * y - 0.07), (2.04 * x + 0.05, 2.04 * y - 0.07), (2.04 * x + 0.05, 2.04 * y + 0.07), (2.04 * x - 0.05, 2.04 * y + 0.07)],
                             fc=HORN, ec=INK, lw=0.6, zorder=z))
        ax.add_patch(Ellipse((2.2 * x, 2.2 * y), 0.26, 0.2, fc=HORN, ec=INK, lw=0.8, zorder=z))

    for t in ang:                                     # those at the back go behind the hull
        if np.sin(t) > 1e-9:
            horn(t, 1)
    a = np.linspace(0, 2 * np.pi, 200)
    ax.add_patch(Polygon(np.c_[1.95 * np.cos(a), np.where(np.sin(a) < 0, 0.95, TILT) * 1.0 * np.sin(a) - 0.1], fc="#9aa1ad", ec=INK, lw=0.7, zorder=2))
    rim = PolyCollection(ring_cells(n, 1.78, 2.0, TILT, 0.16), cmap=cmap, norm=norm, lw=0, antialiased=False, zorder=3)
    ax.add_collection(rim)
    cells, idx = wall_cells(n, 2.0, 0.16)
    wall = PolyCollection(cells, cmap=cmap, norm=norm, lw=0, antialiased=False, zorder=4)
    ax.add_collection(wall)
    ax.add_patch(Ellipse((0, 0.16), 3.56, 3.56 * TILT, fc=HULL, ec=INK, lw=0.7, zorder=5))
    x = np.linspace(-0.95, 0.95, 100)
    ax.add_patch(Polygon(np.r_[np.c_[x, 0.2 + 0.85 * np.sqrt(1 - (x / 0.95) ** 2)], np.c_[x[::-1], 0.2 - 0.3 * np.sqrt(1 - (x[::-1] / 0.95) ** 2)]],
                         fc="#dfe6ee", ec=INK, lw=0.7, zorder=6))
    for t in ang:
        if np.sin(t) <= 1e-9:
            horn(t, 7)

    ax = axs[1, j]                                    # from above
    ax.set(xlim=(-2.85, 2.85), ylim=(-2.75, 2.75), aspect="equal"); ax.axis("off")
    top = PolyCollection(ring_cells(n, 1.62, 2.0), cmap=cmap, norm=norm, lw=0, antialiased=False)
    ax.add_collection(top)
    for r in (1.62, 2.0):
        ax.add_patch(Circle((0, 0), r, fill=False, ec=INK, lw=0.8))
    for t, p in zip(ang, c["emitter_phase_deg"]):
        ax.add_patch(Circle((2.17 * np.cos(t), 2.17 * np.sin(t)), 0.13, fc=HORN, ec=INK, lw=0.8))
        ax.text(2.56 * np.cos(t), 2.52 * np.sin(t), f"{np.degrees(t):.0f}°", ha="center", va="center", fontsize=9)
    kind = "standing wave:\npeaks stay in place" if c["step_deg"] == 0 else "travelling wave:\nruns round the edge"
    ax.text(0, 0.42, kind, ha="center", va="center", fontsize=12, weight="bold")
    ax.text(0, -0.42, f"{1000 / c['m']:.0f} kW each\n{c['vmax_V'] / 1e3:.0f} kV at the peak\n{c['stored_J']:.2f} J stored",
            ha="center", va="center", fontsize=10.5, color=QUIET)
    moving.append((v, idx, rim, wall, top))

cb = fig.colorbar(plt.cm.ScalarMappable(norm, cmap), cax=fig.add_axes([0.32, 0.085, 0.36, 0.018]), orientation="horizontal")
cb.set_label("voltage across the edge cavity [kV]")
fig.text(0.5, 0.008, "Resonators are the gold blocks. The hull shape is an illustration; the cavity is drawn wider than its 5 cm.", ha="center", fontsize=9, color=QUIET)


def draw(f):
    for v, idx, rim, wall, top in moving:
        now = (v * np.exp(2j * np.pi * f / NF)).real
        rim.set_array(now), top.set_array(now), wall.set_array(now[idx])


# The still: the instant at which the standing waves are at their peak.
v = moving[0][0]
draw(-np.angle(v[np.argmax(abs(v))]) / (2 * np.pi) * NF)
fig.savefig(os.path.join(here, "resonators.png"), dpi=150)
FuncAnimation(fig, draw, frames=NF).save(os.path.join(here, "resonators.gif"), writer=PillowWriter(fps=12), dpi=85)
print("wrote resonators.png, resonators.gif")
