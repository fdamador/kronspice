# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figure 12: NdFeB magnets under the disks (magnet.go, layer 9).

(a) Start from zero current: no magnet never starts; any magnet does.
(b) Reversals in t = 5000 against magnet strength, aiding and opposed.
(c) The disks' speed difference A = w1 - w2: conserved without magnets,
    drained by aiding magnets, swung by opposed ones.
(d) Starter magnets slid away at t_off: reversals afterwards.
(e) The same runs against the A the magnets left: reversals need A
    away from 0.

Data: go run ./examples/earth_machine -magdata examples/earth_machine/viz/data
Usage: python viz/plot_magnets.py [data_dir] [out_dir]   (matplotlib, numpy)
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
data = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "data")
out = sys.argv[2] if len(sys.argv) > 2 else here
TEAL, ORANGE, PLUM, INK, QUIET = "#127b8a", "#d9772b", "#7a4f9a", "#1b1b1f", "#5b5b66"
GREY = "#9a9aa3"


def load(name):
    return np.genfromtxt(os.path.join(data, name), delimiter=",", names=True)


plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": QUIET, "axes.labelcolor": INK, "xtick.color": QUIET,
                     "ytick.color": QUIET, "legend.frameon": False})
fig = plt.figure(figsize=(11, 7.2))
gs = fig.add_gridspec(2, 6, hspace=0.42, wspace=0.9)
ax_a = fig.add_subplot(gs[0, 0:3])
ax_b = fig.add_subplot(gs[0, 3:6])
ax_c = fig.add_subplot(gs[1, 0:2])
ax_d = fig.add_subplot(gs[1, 2:4])
ax_e = fig.add_subplot(gs[1, 4:6])

# (a)
s = load("mag_start.csv")
for col, lab, c in [("I1_m0", "no magnet", GREY), ("I1_m1e4", "Mag 10⁻⁴", PLUM),
                    ("I1_m001", "Mag 0.01", TEAL), ("I1_m01", "Mag 0.1", ORANGE)]:
    ax_a.plot(s["t"], s[col], color=c, lw=1.1, label=lab)
ax_a.set_xlabel("time t")
ax_a.set_ylabel("loop current I₁")
ax_a.set_xlim(0, 60)
ax_a.legend(loc="lower right", ncol=4, fontsize=8, bbox_to_anchor=(1, 0.995), borderaxespad=0)
ax_a.set_ylim(-3.6, 3.6)
ax_a.set_title("(a) start from zero current", loc="left", fontsize=9, color=INK, pad=16)

# (b)
w = load("mag_sweep.csv")
ref = w[w["mag"] == 0][0]
w = w[w["mag"] > 0]
ax_b.semilogx(w["mag"], w["rev_aiding"], "o-", color=TEAL, ms=4, lw=1.2, label="aiding (both +)")
ax_b.semilogx(w["mag"], w["rev_opposed"], "s-", color=ORANGE, ms=4, lw=1.2, label="opposed (+, −)")
ax_b.axhline(ref["rev_aiding"], color=GREY, lw=1, ls="--")
ax_b.text(0.25, ref["rev_aiding"] - 70, "Rikitake,\nno magnet", color=QUIET, fontsize=8, ha="center", va="top")
for m, r, cv in zip(w["mag"], w["rev_opposed"], w["cv_opposed"]):
    if m in (0.01, 0.1, 1):
        ax_b.annotate(f"CV {cv:.2f}", (m, r), textcoords="offset points", xytext=(-14, 7), fontsize=7, color=ORANGE)
ax_b.set_xlabel("magnet coupling Mag (units of coil current)")
ax_b.set_ylabel("reversals in t = 5000")
ax_b.legend(loc="center left")
ax_b.set_title("(b) magnets left in place", loc="left", fontsize=9, color=INK, pad=16)

# (c)
A = load("mag_A.csv")
ax_c.plot(A["t"], A["A_opposed01"], color=ORANGE, lw=0.9, label="opposed ±0.1")
ax_c.plot(A["t"], A["A_aiding01"], color=TEAL, lw=1.4, label="aiding 0.1")
ax_c.plot(A["t"], A["A_none"], color=GREY, lw=1.2, ls="--", label="no magnet")
ax_c.set_xlabel("time t")
ax_c.set_ylabel("A = ω₁ − ω₂")
ax_c.set_ylim(-8.5, 5)
ax_c.legend(loc="lower left", fontsize=7.5, ncol=1)
ax_c.set_title("(c) speed difference", loc="left", fontsize=9, color=INK)

# (d), (e)
st = load("mag_starter.csv")
cols = {0.01: PLUM, 0.03: TEAL, 0.1: ORANGE, 1.0: INK}
for m, c in cols.items():
    sel = (st["sign"] == 1) & np.isclose(st["mag"], m)
    ax_d.plot(st["t_off"][sel], st["rev"][sel], "o-", color=c, ms=3.5, lw=1.1, label=f"Mag {m:g}")
    ax_e.plot(st["A_left"][sel], st["rev"][sel], "o", color=c, ms=4,
              label="aiding starters (colours as d)" if m == 0.01 else None)
op = st["sign"] == -1
ax_e.plot(st["A_left"][op], st["rev"][op], "^", mfc="none", color=QUIET, ms=4.5, label="opposed starters")
ax_d.axhline(ref["rev_aiding"], color=GREY, lw=1, ls="--")
ax_d.set_xlabel("magnet slid away at t_off")
ax_d.set_ylabel("reversals afterwards")
ax_d.legend(loc="center right", fontsize=7.5)
ax_d.set_title("(d) aiding starter magnets", loc="left", fontsize=9, color=INK)
ax_e.axvline(0, color=GREY, lw=0.8)
ax_e.set_xlabel("A left by the magnets")
ax_e.set_ylabel("reversals afterwards")
ax_e.legend(loc="upper right", fontsize=7.5)
ax_e.set_title("(e) what the starter leaves", loc="left", fontsize=9, color=INK)

fig.savefig(os.path.join(out, "fig12_magnets.png"), dpi=300, bbox_inches="tight")
print("wrote", os.path.join(out, "fig12_magnets.png"))
