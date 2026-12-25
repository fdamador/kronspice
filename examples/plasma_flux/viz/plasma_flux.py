# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Picture of the spark-driven squeeze, from the program's own curves.
   go run ./examples/plasma_flux -csv DIR; python3 plasma_flux.py DIR"""
import csv, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

BLUE, AQUA, INK, MUTE, GRID, BG = "#2a78d6", "#1baf7a", "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK, "axes.labelcolor": MUTE,
                     "xtick.color": MUTE, "ytick.color": MUTE, "axes.edgecolor": GRID, "figure.facecolor": BG, "axes.facecolor": BG})
d = sys.argv[1]
def load(n):
    with open(os.path.join(d, n + ".csv")) as f:
        r = list(csv.DictReader(f))
    return {k: [float(x[k]) for x in r] for k in r[0]}
h, a = load("hydrogen_pinch"), load("argon_pinch")

fig = plt.figure(figsize=(12, 9.6))
fig.text(.045, .962, "A spark squeezing a trapped magnetic field", fontsize=19, weight="bold")
fig.text(.045, .934, "Computed: tube 10 cm across and 10 cm long, 0.5 T trapped, 20 kJ bank at 20 kV. All sizes chosen by Claude.", color=MUTE)

# looking down the tube at three instants of the hydrogen run
peak = max(range(len(h["B_T"])), key=lambda i: h["B_T"][i])
half = min(range(peak), key=lambda i: abs(h["R_mm"][i] - 25))
names = ["1  The spark runs down the wall", "2  Its own field pushes it inward", "3  The field is squeezed"]
for k, i in enumerate([0, half, peak]):
    ax = fig.add_axes([.045 + .31 * k, .56, .29, .29]); ax.set_xlim(-62, 62); ax.set_ylim(-62, 62); ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(Circle((0, 0), 55, fc="none", ec=MUTE, lw=2.5))
    R, B = h["R_mm"][i], h["B_T"][i]
    ax.add_patch(Circle((0, 0), R, fc=BLUE, ec="none", alpha=min(1, .10 + .9 * (B / h["B_T"][peak]) ** .5)))
    ax.add_patch(Circle((0, 0), R, fc="none", ec="#eb6834", lw=5))
    if k == 1:
        for x, y in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ax.annotate("", (x * (R + 5), y * (R + 5)), (x * (R + 21), y * (R + 21)), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.6))
    ax.set_title(names[k], fontsize=12.5, weight="bold", pad=3)
    ax.text(0, -66, f"{h['t_us'][i]:.2f} µs     field {B:.2g} T     current {h['I_kA'][i]:.0f} kA", ha="center", va="top", color=MUTE)
fig.text(.5, .497, "grey ring: tube wall      orange ring: plasma      blue: trapped field, darker is stronger", ha="center", color=MUTE, fontsize=10.5)

ax = fig.add_axes([.075, .09, .37, .33])
ax.plot(h["t_us"], h["B_T"], color=BLUE, lw=2); ax.plot(a["t_us"], a["B_T"], color=AQUA, lw=2)
ax.set_xlim(0, 6.6); ax.set_ylim(0, 23); ax.grid(axis="y", color=GRID, lw=.8); ax.set_axisbelow(True)
ax.set_xlabel("time after the spark, µs"); ax.set_title("Trapped field in the tube, tesla", loc="left", fontsize=12.5, weight="bold")
ax.annotate(f"hydrogen, {max(h['B_T']):.0f} T", (2.3, 18.3)); ax.annotate(f"argon, {max(a['B_T']):.1f} T", (5.15, 3.2))
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)

rows = [("short tube, pushed by the spark's current", 20.2, "20 kJ"), ("short tube, pushed by the spark's heat", 2.96, "20 kJ"),
        ("full height, 5 m, same bank", 1.09, "20 kJ"), ("full height, 5 m, same field wanted", 20.2, "1 MJ at 1 MV")]
ax = fig.add_axes([.53, .09, .43, .33])
for i, (n, v, e) in enumerate(rows):
    y = -i
    ax.barh(y, v, height=.34, color=BLUE); ax.text(0, y + .24, n, va="bottom", fontsize=11); ax.text(v + .4, y, f"{v:.3g} T,  {e}", va="center", color=MUTE)
ax.set_xlim(0, 29); ax.set_ylim(-3.6, .75); ax.set_yticks([]); ax.set_xticks([])
ax.set_title("Peak field with hydrogen, starting from 0.5 T", loc="left", fontsize=12.5, weight="bold")
for s in ax.spines.values(): s.set_visible(False)
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "plasma_flux.png"), dpi=170)
