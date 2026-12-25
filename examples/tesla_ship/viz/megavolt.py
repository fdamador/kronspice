# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The Tesla coil at a megavolt: power, build-up and what breaks down first.
Usage: python3 megavolt.py [megavolt.json]"""
import json, os, subprocess, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 14, "font.family": "DejaVu Sans", "svg.hashsalt": "kronspice",
                     "axes.spines.top": False, "axes.spines.right": False})
INK, COPPER, BLUE, GREEN, RED = "#222222", "#b87333", "#1f5fae", "#1b8a4a", "#b03060"
if len(sys.argv) > 1:
    doc = json.load(open(sys.argv[1]))
else:
    doc = json.loads(subprocess.check_output(["go", "run", ".", "-megavolt-json"], cwd=os.path.dirname(here)))

fig = plt.figure(figsize=(14, 13.2))
g = fig.add_gridspec(2, 2, left=0.08, right=0.96, top=0.86, bottom=0.08, hspace=0.36, wspace=0.24, height_ratios=[1.05, 1])
fig.suptitle("The coil can reach 1 MV with 103 kW and the globe off,\nif its sleeve is sealed with compressed air",
             fontsize=23, weight="bold", y=0.975)

a = fig.add_subplot(g[0, 0])
k = doc["rows"][1]["p"] / 1e12
v = np.linspace(0, 2.1, 200)
a.plot(v, k * v**2 * 1e9, color=COPPER, lw=2.8)
for x, s, dx, dy in ((doc["open"] / 1e6, "20 kW: 0.44 MV", 0.4, -13), (1, "103 kW: 1 MV", -0.03, 20), (2, "410 kW: 2 MV", -0.08, 0)):
    y = k * x * x * 1e9
    a.plot(x, y, "o", color=COPPER, ms=9)
    a.text(x + dx, y + dy, s, ha="center" if x < 0.9 else "right", weight="bold")
a.set_xticks([0, 0.5, 1, 1.5, 2])
a.set(xlim=(0, 2.1), ylim=(0, 450), xlabel="Top voltage, globe off [MV]", ylabel="Power into the coil [kW]")
a.grid(color="#e4e7ea"); a.set_axisbelow(True)
a.set_title("Power needed", fontsize=16, weight="bold", loc="left")

a = fig.add_subplot(g[0, 1])
a.plot(np.array(doc["t"]) * 1e3, np.array(doc["top"]) / 1e6, color=BLUE, lw=2.8)
a.axhline(1, color="#9aa5ae", ls="--", lw=1.2)
a.axhline(doc["lit"] / 1e6, color=RED, lw=2.2)
a.text(5.9, doc["lit"] / 1e6 + 0.025, "20 kW globe lit: 28 kV", color=RED, ha="right", weight="bold")
a.text(1.75, 0.78, "globe off", color=BLUE, weight="bold")
a.set(xlim=(0, 6), ylim=(0, 1.1), xlabel="Time after switch-on [ms]", ylabel="Top voltage, peak [MV]")
a.grid(color="#e4e7ea"); a.set_axisbelow(True)
a.set_title("Build-up to 1 MV", fontsize=16, weight="bold", loc="left")

a = fig.add_subplot(g[1, :])
L = doc["limits"]
b = [("Winding to the cabin's sleeve, plain air", L["sleeve"], RED), ("Top cap in its dome, plain air", L["cap"], RED),
     ("Sleeve sealed at 10 bar", L["press"], GREEN), ("Top cap sealed at 10 bar", L["cappress"], GREEN),
     ("Outside air round the smooth hull, sea level", doc["hull"], GREEN)]
for i, (n, x, c) in enumerate(b):
    a.barh(-i, x / 1e6, color=c, height=0.6)
    a.text(x / 1e6 * 0.95, -i, f"{x / 1e6:.1f} MV" if x > 1e6 else f"{x / 1e6:.2f} MV", va="center", ha="right", color="white", weight="bold")
a.axvline(1, color=INK, ls="--", lw=1.6, zorder=0.5)
a.text(1.02, 0.62, "1 MV wanted", ha="left", va="center", fontsize=13)
a.set_xscale("log"); a.set(xlim=(0.1, 20), ylim=(-4.6, 0.9), xlabel="Voltage at which it sparks over [MV]")
a.set_xticks([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"]); a.minorticks_off()
a.set_yticks([-i for i in range(5)], [x[0] for x in b])
a.grid(axis="x", color="#e4e7ea"); a.set_axisbelow(True)
a.set_title("What sparks over first", fontsize=16, weight="bold", loc="left")
p = a.get_position(); a.set_position([0.40, p.y0, 0.56, p.height])
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "megavolt." + e), dpi=140, metadata={"Date": None} if e == "svg" else None)
