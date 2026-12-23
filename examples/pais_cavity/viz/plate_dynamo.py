# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The top floor plate as Tesla's unipolar dynamo (platedynamo.go).

    python examples/pais_cavity/viz/plate_dynamo.py [platedynamo.json]

Without the file it runs `go run . -platedynamo-json`.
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
INK, COPPER, BLUE, GREEN, RED, METAL = "#222222", "#b87333", "#1f5fae", "#1b8a4a", "#b03060", "#dfe4e8"

if len(sys.argv) > 1:
    doc = json.load(open(sys.argv[1]))
else:
    doc = json.loads(subprocess.check_output(["go", "run", ".", "-platedynamo-json"], cwd=os.path.dirname(here)))

fig, ax = plt.subplots(2, 2, figsize=(14, 13.2), gridspec_kw=dict(height_ratios=[1.3, 1], hspace=0.22, wspace=0.26))
fig.subplots_adjust(left=0.08, right=0.97, top=0.87, bottom=0.07)
fig.suptitle("A turning spiral floor plate can make its own\nsteady magnetic field, if it turns the right way", fontsize=23, weight="bold", y=0.975)


def plate(a, s, title, c, sub):
    """Plate turning anticlockwise; s = 1: arms bend forward going outward."""
    a.set_aspect("equal")
    a.axis("off")
    a.set(xlim=(-7.6, 7.6), ylim=(-9.0, 7.6))
    rim = a.add_patch(Circle((0, 0), 5.9, fc=METAL, ec=INK, lw=1.8))
    r = np.linspace(0.42, 5.9, 200)
    for k in range(12):
        p = 2 * np.pi * (k / 12 + s * doc["best"] * r / 5.9)
        a.plot(r * np.cos(p + np.pi / 12), r * np.sin(p + np.pi / 12), c="white", lw=3, clip_path=rim)
        x, y = r * np.cos(p), r * np.sin(p)
        if s > 0:
            a.plot(x[15:182], y[15:182], c=BLUE, lw=1.9)
            a.annotate("", (x[185], y[185]), (x[182], y[182]), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=0.1, mutation_scale=19, shrinkA=0, shrinkB=0))
    a.add_patch(Circle((0, 0), 0.4, fc="white", ec=COPPER, lw=4, zorder=5))
    for q in (20, 200):
        t = np.radians(np.linspace(q, q + 50, 40))
        a.plot(6.6 * np.cos(t), 6.6 * np.sin(t), c=c, lw=5)
        a.annotate("", (6.6 * np.cos(t[-1] + 0.1), 6.6 * np.sin(t[-1] + 0.1)), (6.6 * np.cos(t[-1]), 6.6 * np.sin(t[-1])),
                   arrowprops=dict(arrowstyle="-|>", color=c, lw=0.1, mutation_scale=38, shrinkA=0, shrinkB=0))
    a.set_title(title, fontsize=17, weight="bold", color=c)
    a.text(0, -7.1, sub, ha="center", va="top", fontsize=13.5, color=INK, linespacing=1.35)


plate(ax[0, 0], 1, "Arms bend forward: it starts itself", GREEN, "Current (blue) strengthens the field that drives it.\nSeen from above; 240 turns a minute needed.")
plate(ax[0, 1], -1, "Arms bend backward: it never starts", RED, "Any current weakens its own field\nand dies away, at any speed.")

a = ax[1, 0]
for k, c, t, y in (("lead", GREEN, "arms forward", 40.3), ("trail", RED, "arms backward", 2.4)):
    d = doc[k]
    a.plot(d["t"], np.array(d["i"]) / 1e3, c=c, lw=2.8)
    a.text(398, y, t, color=c, weight="bold", ha="right")
a.set(xlabel="Seconds after the motor starts (it settles at 25 kW)", xlim=(0, 400), ylim=(0, 46))
a.set_title("Current in the plate, from rest [thousand A]", fontsize=16, weight="bold", loc="left")
a.grid(axis="y", color="#e4e7ea")
a.set_axisbelow(True)

a = ax[1, 1]
b = [doc["coil"] * 1e3, doc["bz"] * 1e3]
a.bar([0, 1], b, color=[COPPER, GREEN], width=0.55)
for i, v in enumerate(b):
    a.text(i, v + 0.06, f"{v:.1f}", ha="center", weight="bold")
a.set_xticks([0, 1], ["Tesla coil's own\n(alternating, peak)", "Turning plate\n(steady, 20 kW motor)"])
a.set(xlim=(-0.6, 1.6), ylim=(0, 3.2))
a.set_title("Vertical magnetic field at the coil's foot [mT]", fontsize=16, weight="bold", loc="left")
a.grid(axis="y", color="#e4e7ea")
a.set_axisbelow(True)
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "plate_dynamo." + e), dpi=140, metadata={"Date": None} if e == "svg" else None)
