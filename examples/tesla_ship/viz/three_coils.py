# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Three Tesla coils charging the hull: plan, failures, push against weight.
Usage: python3 three_coils.py [threecoils.json]"""
import json, os, subprocess, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

here = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 14, "font.family": "DejaVu Sans", "svg.hashsalt": "kronspice",
                     "axes.spines.top": False, "axes.spines.right": False})
INK, BLUE, METAL, C = "#222222", "#1f5fae", "#eef1f4", ["#b87333", "#1b8a4a", "#7a4fa3"]
if len(sys.argv) > 1:
    doc = json.load(open(sys.argv[1]))
else:
    doc = json.loads(subprocess.check_output(["go", "run", ".", "-threecoils-json"], cwd=os.path.dirname(here)))

fig = plt.figure(figsize=(14, 13.6))
g = fig.add_gridspec(2, 2, left=0.08, right=0.96, top=0.86, bottom=0.10, hspace=0.36, wspace=0.24,
                     height_ratios=[1.05, 1])
fig.suptitle("Three coils keep the hull charged when one or two fail,\nbut the push is still far below the weight",
             fontsize=23, weight="bold", y=0.975)

a = fig.add_subplot(g[0, 0])
a.set_aspect("equal"); a.axis("off"); a.set(xlim=(-7, 7), ylim=(-7.6, 6.6))
a.set_title("Seen from above", fontsize=16, weight="bold", loc="left")
a.add_patch(Circle((0, 0), 6, fc=METAL, ec=INK, lw=2))
a.add_patch(Circle((0, 0), 2.5, fc="none", ec="#9aa5ae", ls=":", lw=1.5))
for k, th in enumerate((90, 210, 330)):
    x, y = 2.5 * np.cos(np.radians(th)), 2.5 * np.sin(np.radians(th))
    a.add_patch(Circle((x, y), 0.5, fc=C[k], ec=INK, lw=1.2))
    s = 1.62 if k == 0 else 1.75
    a.text(x * s, y * s, f"Coil {k + 1}\n{120 * k}°", ha="center", va="center", color=C[k], weight="bold", fontsize=15)
a.text(0, 0, "2.5 m\nfrom axis", ha="center", va="center", fontsize=12)
a.text(0, -4.6, "hull, charged negative", ha="center", fontsize=13)
a.text(0, -7.2, "Each coil has its own rectifier and emitter\nthat sends the positive charge off the ship.",
       ha="center", va="center", fontsize=13)

a = fig.add_subplot(g[0, 1])
t, h = np.array(doc["t"]), -np.array(doc["hull"])
a.plot(t, h, color=BLUE, lw=2.6)
a.set(xlim=(0, 24), ylim=(0, 235), xlabel="Time [ms]", ylabel="Hull voltage, negative [kV]")
for i, s in enumerate(("all three\n120° apart", "one fails,\nuntouched", "two left,\n180° apart", "one left")):
    x = 6 * i
    if i:
        a.axvline(x, color="#9aa5ae", ls="--", lw=1.2)
    v = h[(t > x + 5.8) & (t <= x + 6)].mean()
    a.text(x + 3, 212, s, ha="center", va="center", fontsize=12.5)
    a.plot(x + 6, v, "o", color=BLUE, ms=8, clip_on=False)
    a.text(x + 5.7, v - (22 if i else 50), f"{v:.0f} kV", ha="right", weight="bold", color=BLUE)
a.grid(axis="y", color="#e4e7ea"); a.set_axisbelow(True)
a.set_title("Coils failing, with a hard leak (10 MΩ)", fontsize=16, weight="bold", loc="left")

a = fig.add_subplot(g[1, :])
r = {x["name"]: x for x in doc["rows"]}
q, dip, sun = r["ground, equator"], r["ground, 60° dip"], r["Sun's fields at 1 AU"]
b = [("Weight of the 10 t ship", doc["weight"], "#555555", None),
     ("Earth's magnetic field on q$_m$ (60° dip, up)", dip["qmup"], "#d98a3d", "//"),
     ("Sun's magnetic field on q$_m$ (sideways)", sun["qm"], "#d98a3d", "//"),
     ("Earth's fair-weather electric field on q (up)", q["qup"], BLUE, None),
     ("Sun's electric field on q", sun["q"], BLUE, None)]
for i, (n, v, c, hatch) in enumerate(b):
    a.barh(-i, v, color=c, height=0.6, hatch=hatch, edgecolor="white", lw=0)
    s = f"{v:,.0f} N" if v > 1 else f"{v:.3f} N" if v > 1e-3 else f"{v * 1e6:.1f} µN"
    a.text(v * 1.5, -i, s, va="center", weight="bold")
a.set_xscale("log"); a.set(xlim=(1e-8, 3e6), xlabel="Force [N], each grid line is 100 times the one before")
a.set_xticks([10.0**p for p in range(-8, 7, 2)]); a.minorticks_off()
a.set_yticks([-i for i in range(5)], [x[0] for x in b])
a.grid(axis="x", color="#e4e7ea"); a.set_axisbelow(True)
a.set_title("Push from the Earth's and Sun's fields", fontsize=16, weight="bold", loc="left")
fig.text(0.08, 0.02, "Hatched: assumes the ship's magnet acts as one magnetic charge, q$_m$ = 6.3 Wb. No magnetic charge has been observed.\n"
         "q = 0.15 mC, the hull at 275 kV in air with 20 kW shared by the coils.", fontsize=12.5)
p = a.get_position(); a.set_position([0.40, p.y0, 0.56, p.height])
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "three_coils." + e), dpi=140, metadata={"Date": None} if e == "svg" else None)
