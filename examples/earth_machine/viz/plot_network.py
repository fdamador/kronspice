# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figure 11: dynamo networks (network.go, layer 8).

(a) Growth rate of the modes that make the disks differ (symmetrical
    components about the steady state): > 0 on the ring, < 0 all-to-all.
(b) The dipole D = mean loop current: ring N = 5 reverses, all-to-all N = 4
    locks, the ring N = 4 with drives 1 ± 0.5 has long chrons and short
    transitions.
(c) The same heterogeneous ring under the declared slow drive
    Gk(1 + 0.7 sin 2πt/30000): chrons lengthen at every drive minimum.
(d) Chron survival (length / mean) against an exponential and the record's
    longest/mean of about 100.
(e) Chron length against the drive phase at its midpoint.

Data: go run ./examples/earth_machine -netdata examples/earth_machine/viz/data
Usage: python viz/plot_network.py [data_dir] [out_dir]   (matplotlib, numpy)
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
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": QUIET, "axes.labelcolor": INK, "xtick.color": QUIET,
                     "ytick.color": QUIET})


def load(name):
    return np.genfromtxt(os.path.join(data, name), delimiter=",", names=True)


modes, tr, slow, ch = (load(f) for f in ("net_modes.csv", "net_traces.csv", "net_slow.csv", "net_chrons.csv"))

fig = plt.figure(figsize=(11, 10))
gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 0.85, 1.1], hspace=0.42, wspace=0.25)

# (a) mode growth
ax = fig.add_subplot(gs[0, 0])
ax.axhline(0, color=QUIET, lw=0.8)
ax.plot(modes["N"], modes["ring"], "o-", color=ORANGE, label="ring: each disk in the previous loop's coil")
ax.plot(modes["N"], modes["all"], "s-", color=TEAL, label="all-to-all: each disk in every other coil")
ax.set_xlabel("number of disks N")
ax.set_ylabel("largest Re λ of modes m ≠ 0")
ax.text(7, 0.05, "differences grow → reversals", color=ORANGE, ha="center", va="top")
ax.text(8, -0.66, "differences decay → disks synchronize,\none polarity for N ≥ 3", color=TEAL, ha="center", va="top")
ax.set_ylim(-0.86, 0.22)
ax.legend(loc="center right", frameon=False, fontsize=8)
ax.set_title("(a) symmetrical components of the steady state", loc="left", fontsize=10)

# (b) three traces
sub = gs[0, 1].subgridspec(3, 1, hspace=0.15)
rows = [("ring5", "ring N = 5", ORANGE), ("all4", "all-to-all N = 4", TEAL), ("het4", "ring N = 4, drives 1 ± 0.5", PLUM)]
for i, (key, lab, col) in enumerate(rows):
    a = fig.add_subplot(sub[i])
    a.plot(tr["t"], tr[key], color=col, lw=0.6)
    a.axhline(0, color=QUIET, lw=0.5)
    a.set_ylim(-3.2, 3.2)
    a.set_xlim(0, tr["t"][-1])
    a.text(0.01, 0.95, lab, transform=a.transAxes, va="top", fontsize=8, color=col,
           bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.9))
    if i < 2:
        a.set_xticklabels([])
    else:
        a.set_xlabel("time")
    if i == 1:
        a.set_ylabel("dipole D (mean loop current)")
    if i == 0:
        a.set_title("(b) the dipole of three networks", loc="left", fontsize=10)

# (c) slow drive
ax = fig.add_subplot(gs[1, :])
t = slow["t"] / 1000
low = slow["drive"] < 1
ax.fill_between(t, -3.6, 3.6, where=low, color="#ece9f3", lw=0, label="drive below its mean")
ax.plot(t, slow["D"], color=PLUM, lw=0.35)
ax.set_xlim(0, t[-1])
ax.set_ylim(-3.6, 3.6)
ax.set_xlabel("time / 1000")
ax.set_ylabel("D")
ax.legend(loc="upper right", frameon=False, fontsize=8)
ax.set_title("(c) ring N = 4, drives (1 ± 0.5)(1 + 0.7 sin 2πt/30 000), declared slow forcing:"
             " the longest chrons sit at the drive minima", loc="left", fontsize=10)

# (d) survival
ax = fig.add_subplot(gs[2, 0])
labels = {0: ("no slow drive", QUIET), 1: ("a = 0.5", ORANGE), 2: ("a = 0.7", PLUM)}
for c, (lab, col) in labels.items():
    x = np.sort(ch["length_over_mean"][ch["case"] == c])
    s = 1 - np.arange(len(x)) / len(x)
    ax.loglog(x, s, color=col, lw=1.3, label=f"{lab} (longest {x[-1]:.0f}× mean)")
xx = np.logspace(-2, 2.7, 200)
ax.loglog(xx, np.exp(-xx), "--", color=INK, lw=0.9, label="exponential (Poisson reversals)")
ax.axvline(100, color=TEAL, lw=0.9, ls=":")
ax.text(105, 0.3, "record:\nlongest ≳ 100× mean", color=TEAL, fontsize=8)
ax.set_ylim(1e-4, 1.2)
ax.set_xlim(1e-2, 600)
ax.set_xlabel("chron length / mean")
ax.set_ylabel("fraction of chrons longer")
ax.legend(loc="lower left", frameon=False, fontsize=7.5)
ax.set_title("(d) chron survival, ring N = 4, drives 1 ± 0.5", loc="left", fontsize=10)

# (e) length vs phase
ax = fig.add_subplot(gs[2, 1])
for c in (1, 2):
    m = ch["case"] == c
    ax.semilogy(ch["sin_phase"][m], ch["length_over_mean"][m], ".", ms=2.5, alpha=0.5,
                color=labels[c][1], label=labels[c][0])
ax.axhline(100, color=TEAL, lw=0.9, ls=":")
ax.set_xlabel("sin(2πt/P) at the chron's midpoint (−1 = drive minimum)")
ax.set_ylabel("chron length / mean")
ax.set_ylim(5e-3, 4000)
ax.legend(loc="upper center", frameon=False, fontsize=8, markerscale=4, ncol=2)
ax.set_title("(e) where the long chrons sit in the drive cycle", loc="left", fontsize=10)

path = os.path.join(out, "fig11_networks.png")
fig.savefig(path, dpi=300, bbox_inches="tight")
print(path)
