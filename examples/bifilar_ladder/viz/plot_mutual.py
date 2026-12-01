# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Mutual-inductance figures for the per-turn ladder as the cone angle goes from tube (0°) to flat spiral (90°)."""
import csv, os, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
here = os.path.dirname(os.path.abspath(__file__))
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#bbbbbb", "xtick.color": INK2, "ytick.color": INK2})
def spines(a):
    for s in ("top", "right"): a.spines[s].set_visible(False)
    a.grid(True, color="#eeeeee", lw=0.6)
# one-hue ramp light -> dark for magnitude (angle is ordered): blue ramp steps
ramp = ["#9dc8f7", "#6aabf1", "#338ced", "#257de0", "#2370cd", "#1757ac", "#0e3d7e"]
angles = [0, 15, 30, 45, 60, 75, 90]
rows = list(csv.DictReader(open(os.path.join(here, "k_vs_separation.csv"))))

# 1. geometry cross-sections
fig, ax = plt.subplots(figsize=(6, 4.6))
for a, c in zip(angles, ramp):
    r = [25 + i*1.4*math.sin(math.radians(a)) for i in range(20)]
    z = [i*1.4*math.cos(math.radians(a)) for i in range(20)]
    ax.plot(r, z, "o", ms=4, color=c, label=f"{a}°")
ax.set_xlabel("turn radius r (mm)"); ax.set_ylabel("height z (mm)"); ax.set_aspect("equal")
ax.set_title("Wire positions, r–z half-plane", loc="left", color=INK, fontsize=10)
ax.legend(frameon=False, title="cone angle", loc="upper right", fontsize=8); spines(ax)
fig.tight_layout(); fig.savefig(os.path.join(here, "geometry_rz.png"), dpi=160); plt.close(fig)

# 2. k vs separation, from the first turn and from the middle turn
fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for col, title in (("k_from_first", "from the first (innermost / lowest) turn"), ("k_from_middle", "from turn 10 (middle) outward")):
    a_ = axs[0 if col == "k_from_first" else 1]
    for a, c in zip(angles, ramp):
        d = [int(x["separation"]) for x in rows if int(x["angle_deg"]) == a and x[col] != "NaN"]
        k = [float(x[col]) for x in rows if int(x["angle_deg"]) == a and x[col] != "NaN"]
        a_.plot(d, k, "-o", ms=3, lw=2, color=c, label=f"{a}°")
    a_.set_title(f"k {title}", loc="left", color=INK, fontsize=10)
    a_.set_xlabel("separation (wire positions)"); spines(a_)
axs[0].set_ylabel("coupling k = M / √(L_i L_j)"); axs[0].set_ylim(0, 0.8)
axs[0].legend(frameon=False, title="cone angle", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(here, "k_vs_separation.png"), dpi=160); plt.close(fig)

# 3. bifilar k matrices
cmap = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#cce3fd", "#84b9f3", "#257de0", "#1757ac", "#0e3d7e"])
fig, axs = plt.subplots(1, 3, figsize=(11, 4))
labels = [f"A{i}" for i in range(1, 11)] + [f"B{i}" for i in range(1, 11)]
for a_, (tag, title) in zip(axs, (("tube", "Tube (0°)"), ("cone45", "Cone (45°)"), ("flat", "Flat spiral (90°)"))):
    m = [[float(v) for v in line.split(",")] for line in open(os.path.join(here, f"kmatrix_{tag}_bifilar.csv"))]
    im = a_.imshow(m, cmap=cmap, vmin=0, vmax=1)
    a_.set_xticks(range(0, 20, 3)); a_.set_xticklabels(labels[0:20:3], fontsize=7)
    a_.set_yticks(range(0, 20, 3)); a_.set_yticklabels(labels[0:20:3], fontsize=7)
    a_.axhline(9.5, color="#ffffff", lw=1.5); a_.axvline(9.5, color="#ffffff", lw=1.5)
    a_.set_title(title, loc="left", color=INK, fontsize=10)
fig.colorbar(im, ax=axs, shrink=0.8, label="k")
fig.suptitle("Coupling between every pair of turns of the Tesla bifilar (wire order: strand A then strand B)", color=INK, fontsize=10, x=0.42)
fig.savefig(os.path.join(here, "kmatrix_bifilar.png"), dpi=160, bbox_inches="tight"); plt.close(fig)

# 4. angle sweep: L, mean k, f1 (separate panels, no dual axis)
s = list(csv.DictReader(open(os.path.join(here, "angle_sweep.csv"))))
A = [int(x["angle_deg"]) for x in s]
fig, axs = plt.subplots(1, 3, figsize=(11, 3.4))
axs[0].plot(A, [float(x["L_uH"]) for x in s], "-o", ms=3, lw=2, color="#257de0")
axs[0].set_title("Terminal inductance ΣL_ij (µH)", loc="left", color=INK, fontsize=10)
axs[1].plot(A, [float(x["k_nn_mean"]) for x in s], "-o", ms=3, lw=2, color="#257de0", label="neighbours")
axs[1].plot(A, [float(x["k_all_mean"]) for x in s], "-o", ms=3, lw=2, color="#f47230", label="all pairs")
axs[1].set_title("Mean coupling k", loc="left", color=INK, fontsize=10); axs[1].legend(frameon=False, fontsize=8)
axs[2].semilogy(A, [float(x["f1_ordinary_MHz"]) for x in s], "-o", ms=3, lw=2, color="#f47230", label="ordinary")
axs[2].semilogy(A, [float(x["f1_bifilar_MHz"]) for x in s], "-o", ms=3, lw=2, color="#257de0", label="Tesla bifilar")
axs[2].set_title("First resonance across terminals (MHz)", loc="left", color=INK, fontsize=10); axs[2].legend(frameon=False, fontsize=8)
for a_ in axs: a_.set_xlabel("cone angle from axis (°): 0 tube → 90 flat"); spines(a_)
fig.tight_layout(); fig.savefig(os.path.join(here, "angle_sweep.png"), dpi=160); plt.close(fig)
