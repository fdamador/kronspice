# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figure 13: stacked homopolars with bucking feedback coils (stacked_feedback.go).

(a) Side view: two disks on one axis, each inside the coil fed by the other
    disk, and round each disk a feedback coil in its own loop wound against
    the stray field of its own main coil (K = −KS).
(b) I1(t) from the kronspice circuit at a 4 r_o gap: with the coils the field
    reverses again; without them (RK4) it locks to one polarity.
(c) A = ω1 − ω2: held at 1 by the coils, drained to 0 without them.
(d) Reversals in t = 5000 against the gap, with and without the coils, and the
    coil–coil coupling KM against its locking threshold (≈ 0.03–0.04).

Usage: python viz/plot_stacked_feedback.py [data_dir] [out_dir]
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

here = os.path.dirname(os.path.abspath(__file__))
data = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "data")
out = sys.argv[2] if len(sys.argv) > 2 else here
TEAL, ORANGE, INK, QUIET, PURPLE = "#127b8a", "#d9772b", "#1b1b1f", "#5b5b66", "#7a4fa3"


def rows(name):
    with open(os.path.join(data, name), newline="") as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


tr = rows("stacked_feedback.csv")
st = rows("stacked_feedback_study.csv")
t = [r["t"] for r in tr]

fig = plt.figure(figsize=(11, 7.6))
gs = fig.add_gridspec(3, 2, width_ratios=[1, 1.6], height_ratios=[1, 1, 1.05], hspace=0.55, wspace=0.28)

# (a) schematic
ax = fig.add_subplot(gs[:, 0])
ax.set_axis_off()
ax.plot([0, 0], [0.4, 6.4], color=QUIET, lw=1, ls="--")
for k, (z, col, lab) in enumerate([(1.5, TEAL, "1"), (4.5, ORANGE, "2")]):
    ax.add_patch(Rectangle((-1.0, z - 0.07), 2.0, 0.14, color=col))  # disk in its loop's colour
    ax.text(1.62, z, f"disk {lab}", va="center", fontsize=9, color=col)
    # main coil around this disk is fed by the OTHER loop
    other = ORANGE if col == TEAL else TEAL
    for s in (-1, 1):
        ax.add_patch(Rectangle((s * 1.2 - 0.07, z - 0.2), 0.14, 0.4, color=other, alpha=0.85))
        ax.add_patch(Rectangle((s * 1.45 - 0.05, z - 0.12), 0.1, 0.24, facecolor="none", edgecolor=col, lw=1.6, hatch="////"))
    ax.text(-2.1, z + 0.45, f"main coil (loop {2 if lab == '1' else 1})", fontsize=7.5, color=other)
    ax.text(-2.1, z - 0.45, f"bucking coil (loop {lab})\nK = −KS", fontsize=7.5, color=col, va="top")
ax.annotate("", xy=(2.3, 4.4), xytext=(2.3, 1.6), arrowprops=dict(arrowstyle="<->", color=INK))
ax.text(2.4, 3.0, "gap 4 r$_o$", fontsize=9, va="center")
ax.text(0, 6.2, "rotation axis", ha="center", fontsize=8, color=QUIET)
ax.text(-2.1, -0.15, "each loop: own disk → R → its bucking coil\n→ the main coil on the other disk", fontsize=7.5, color=INK, va="top")
ax.set_xlim(-2.3, 3.2)
ax.set_ylim(-1.0, 6.6)
ax.set_title("(a) stacked pair with bucking feedback coils", fontsize=10, loc="left")

# (b) I1
ax = fig.add_subplot(gs[0, 1])
ax.plot(t, [r["I1_nofb"] for r in tr], color=QUIET, lw=0.8, label="no feedback coils (RK4): locks")
ax.plot(t, [r["I1_fb"] for r in tr], color=TEAL, lw=0.8, label="bucking coils, kronspice circuit")
ax.axhline(0, color="#cccccc", lw=0.6)
ax.set_ylabel("I$_1$")
ax.set_title("(b) field current: 18 flips by t = 500 with the coils", fontsize=10, loc="left")
ax.legend(fontsize=7.5, loc="lower left")

# (c) A
ax = fig.add_subplot(gs[1, 1])
ax.plot(t, [r["A_nofb"] for r in tr], color=QUIET, lw=1, label="no coils: A drains")
ax.plot(t, [r["A_fb"] for r in tr], color=TEAL, lw=1, label="bucking coils: A held")
ax.set_ylabel("A = ω$_1$ − ω$_2$")
ax.set_xlabel("t (dimensionless)")
ax.set_title("(c) the speed difference Rikitake's chaos needs", fontsize=10, loc="left")
ax.legend(fontsize=7.5)

# (d) study
ax = fig.add_subplot(gs[2, 1])
gaps = sorted({r["gap"] for r in st})
rev0 = [next(r["reversals"] for r in st if r["gap"] == g and r["K"] == 0) for g in gaps]
rev1 = [next(r["reversals"] for r in st if r["gap"] == g and r["K"] == -1) for g in gaps]
km = [next(r["KM"] for r in st if r["gap"] == g) for g in gaps]
ax.plot(gaps, rev1, "o-", color=TEAL, label="bucking coils")
ax.plot(gaps, rev0, "s-", color=QUIET, label="no coils")
ax.set_xlabel("gap between the disks (disk radii)")
ax.set_ylabel("reversals in t = 5000")
ax2 = ax.twinx()
ax2.semilogy(gaps, km, "^--", color=PURPLE, ms=4, lw=0.9, label="coil–coil coupling KM")
ax2.axhspan(0.03, 0.04, color=PURPLE, alpha=0.12)
ax2.set_ylabel("KM", color=PURPLE)
ax.set_title("(d) the coils restore reversals once KM < 0.03 (gap ≥ 3 r$_o$)", fontsize=10, loc="left")
h1, l1 = ax.get_legend_handles_labels()
h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="center right")

fig.savefig(os.path.join(out, "fig13_stacked_feedback.png"), dpi=300, bbox_inches="tight")
print("wrote fig13_stacked_feedback.png")
