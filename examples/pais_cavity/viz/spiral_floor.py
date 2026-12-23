# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Flat and spiral floor plates beside the Tesla coil (spiralfloor.go).

    python examples/pais_cavity/viz/spiral_floor.py [spiralfloor.json]

Without the file it runs `go run . -spiralfloor-json` (about 1.5 min).
"""
import json
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

here = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "font.size": 14, "svg.hashsalt": "k",
                     "axes.spines.top": False, "axes.spines.right": False})
INK, COPPER, BLUE, ORANGE, PLATE, GREY = "#222222", "#b87333", "#1f5fae", "#d2760f", "#e6c3a0", "#5a6168"

if len(sys.argv) > 1:
    doc = json.load(open(sys.argv[1]))
else:
    doc = json.loads(subprocess.check_output(["go", "run", ".", "-spiralfloor-json"], cwd=os.path.dirname(here)))
rows = {r["turns"]: r for r in doc["rows"]}

fig, ax = plt.subplots(2, 2, figsize=(14, 13), gridspec_kw=dict(height_ratios=[1.25, 1], hspace=0.2, wspace=0.24))
fig.subplots_adjust(left=0.08, right=0.97, top=0.86, bottom=0.07)
fig.suptitle("Spiral plates do couple with the Tesla coil,\nbut only by a few volts out of 27,600", fontsize=23, weight="bold", y=0.975)


def plate(a, turns, title, sub):
    a.set_aspect("equal")
    a.axis("off")
    a.set(xlim=(-6.6, 6.6), ylim=(-8.2, 6.4))
    rim = a.add_patch(Circle((0, 0), 5.9, fc=PLATE, ec=INK, lw=1.8))
    r = np.linspace(0.42, 5.9, 200)
    for k in range(12):
        p = 2 * np.pi * (k / 12 + turns * r / 5.9)
        if turns:
            a.plot(r * np.cos(p + np.pi / 12), r * np.sin(p + np.pi / 12), c="white", lw=2.6, solid_capstyle="butt", clip_path=rim)
        x, y = r * np.cos(p), r * np.sin(p)
        a.plot(x[15:184], y[15:184], c=BLUE, lw=1.8)
        a.annotate("", (x[186], y[186]), (x[183], y[183]), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=0.1, mutation_scale=19, shrinkA=0, shrinkB=0))
    a.add_patch(Circle((0, 0), 0.4, fc="white", ec=COPPER, lw=4, zorder=5))
    a.set_title(title, fontsize=17, weight="bold")
    a.text(0, -6.2, sub, ha="center", va="top", fontsize=13.5, color=INK, linespacing=1.35)


plate(ax[0, 0], 0, "Flat plate, seen from above", "Current runs straight out from the coil (centre).\nIts magnetic field is at right angles to the coil's: no coupling.")
plate(ax[0, 1], 1, "Plate cut into spiral arms (one turn drawn)", "Current also goes round the coil,\nso the two magnetic fields act on each other.")

a = ax[1, 0]
n = [0, 0.25, 1, 3, 10]
for s, c, t in ((1, ORANGE, "same way round\nas the coil"), (-1, BLUE, "opposite way")):
    y = [rows[s * k if k else 0]["up_plates"] for k in n]
    a.plot(range(len(n)), y, "-o", c=c, lw=2.5, ms=8)
    a.text(4.1, y[-1], t, color=c, weight="bold", va="center", fontsize=13)
a.set_xticks(range(len(n)), ["flat", "¼", "1", "3", "10"])
a.set(xlabel="Turns in each arm", xlim=(-0.2, 5.4), ylim=(0, 19))
a.set_title("Voltage on the floor plates, going up [V]", fontsize=16, weight="bold", loc="left")
a.grid(axis="y", color="#e4e7ea")
a.set_axisbelow(True)

a = ax[1, 1]
r = rows[3]
_z = [("Tesla coil", 27.6e3, COPPER, "27,600 V"), ("Floor plates", r["up_plates"], GREY, f"{r['up_plates']:.1f} V"),
      ("Coil acting\non the arms", r["up_emf"], ORANGE, f"{r['up_emf']:.2f} V"), ("Arms acting\non the coil", r["up_back"], BLUE, f"{r['up_back']:.2f} V")]
for i, (t, v, c, l) in enumerate(_z):
    a.plot(v, -i, "o", c=c, ms=15)
    a.text(v * 1.7, -i, l, va="center", weight="bold")
a.set_xscale("log")
a.set(xlim=(0.1, 1e6), ylim=(-3.5, 0.5))
a.grid(axis="x", color="#e4e7ea")
a.set_axisbelow(True)
a.set_yticks([-i for i in range(4)], [z[0] for z in _z])
a.set_xlabel("Volts (each step is 10 times more)")
a.set_title("With 3 turns the same way, going up", fontsize=16, weight="bold", loc="left")
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "spiral_floor." + e), dpi=140, metadata={"Date": None} if e == "svg" else None)
