# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Two detailed views of the Tesla column (../teslafield.go): where its magnetic
field comes from (teslafield_magnetic), and what the floor plates' electric
field does to E×B (teslafield_plates, from `go run . -teslafield-json`)."""
import json
import math
import os
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Circle, Polygon, Rectangle

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE, CB, CS, CI, INK, GR, CV = "#c0392b", "#1f5fae", "#1b8a4b", "#b87333", "#222222", "#8a949c", "#6c3fa0"
here = os.path.dirname(os.path.abspath(__file__))


def arrow(ax, x0, y0, x1, y1, c, lw=2.4, ms=18, z=8, cs=None):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0, connectionstyle=cs))


def sym(ax, x, y, c, out, r=0.13):
    ax.add_patch(Circle((x, y), r, fc="white", ec=c, lw=2, zorder=8))
    if out:
        ax.add_patch(Circle((x, y), r * 0.35, fc=c, ec=c, zorder=9))
    else:
        d = r * 0.62
        ax.plot([x - d, x + d], [y - d, y + d], c=c, lw=2, zorder=9)
        ax.plot([x - d, x + d], [y + d, y - d], c=c, lw=2, zorder=9)


def coil(ax, w=0.45, n=9, y0=0.4, y1=3.6):
    """Right-handed winding, front strands solid, back strands faint."""
    p = (y1 - y0) / n
    for k in range(n):
        y = y0 + k * p
        t = np.linspace(0, math.pi, 40)
        ax.plot(-w * np.cos(t), y + p * t / (2 * math.pi) - 0.09 * np.sin(t), c=CI, lw=3, zorder=6)
        t += math.pi
        ax.plot(-w * np.cos(t), y + p * t / (2 * math.pi) - 0.09 * np.sin(t), c=CI, lw=1.4, alpha=0.45, zorder=3)


def base(ax, title, sub):
    ax.set_xlim(-2.1, 2.1); ax.set_ylim(-0.35, 4.35); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=15, weight="bold", pad=28)
    ax.text(0, 4.42, sub, fontsize=12, ha="center", va="bottom")
    for s in (-1, 1):
        ax.plot([s * 1.9, s * 1.9], [0, 4], c=INK, lw=3.5)
    coil(ax)


fig = plt.figure(figsize=(17, 9.4))
fig.suptitle("Where the magnetic field comes from: the current in the Tesla coil's own wire", fontsize=20, weight="bold", y=0.985)
ax = fig.add_axes([0.01, 0.2, 0.31, 0.63])
base(ax, "1. The current", "goes round and climbs at the same time")
for y in (0.75, 1.82, 2.89):
    arrow(ax, -0.2, y - 0.045, 0.28, y + 0.03, CE, 2.6, 20)
arrow(ax, 0.95, 0.5, 0.95, 3.5, CE, 4, 26); ax.text(1.08, 2.0, "net\ncurrent\nup:\n52 A", color=CE, fontsize=12.5, weight="bold", va="center")
arrow(ax, -1.7, 3.5, -1.7, 0.5, CE, 4, 26); ax.text(-1.55, 2.0, "returns\ndown the\nhull", color=CE, fontsize=12.5, weight="bold", va="center")
ax = fig.add_axes([0.345, 0.2, 0.31, 0.63])
base(ax, "2. From going round", "strong field along the axis")
arrow(ax, 0, 0.1, 0, 3.95, CB, 9, 40, 5)
for s in (-1, 1):
    arrow(ax, s * 1.2, 3.4, s * 1.2, 0.6, CB, 2.2, 18)
ax.text(0, -0.2, "inside 13.2 mT, back down outside 0.21 mT", color=CB, fontsize=12.5, weight="bold", ha="center")
ax = fig.add_axes([0.68, 0.2, 0.31, 0.63])
base(ax, "3. From climbing", "weak field circling the column: this one makes E×B go up")
for y in (0.8, 1.9, 3.0):
    sym(ax, -1.0, y, CB, True); sym(ax, 1.0, y, CB, False)
for s in (-1, 1):
    arrow(ax, s * 0.5, 2.45, s * 1.3, 2.45, CE)
    arrow(ax, s * 1.55, 0.8, s * 1.55, 3.2, CS, 6, 28)
ax.text(1.18, 1.9, "B", color=CB, fontsize=15, weight="bold", va="center")
ax.text(0.78, 2.62, "E", color=CE, fontsize=15, weight="bold")
ax.text(0, -0.2, "42 µT at the wire, 10 µT at 1 m, 5 µT at the hull", color=CB, fontsize=12.5, weight="bold", ha="center")
fig.text(0.5, 0.115, "Field 2 comes back down outside the coil and meets E too, so E×B also runs round the column:\n"
         "5 times stronger than up at the wire, 20 times at 1 m. The power is a slow upward spiral that follows the wire.",
         fontsize=13.5, ha="center", va="center")
for x, c, s in ((0.2, CI, "coil wire"), (0.31, CE, "current, and E in 3"), (0.46, CB, "B, magnetic field"), (0.58, CS, "E×B")):
    fig.text(x, 0.025, "▬ " + s, color=c, fontsize=13, weight="bold", ha="center")
fig.text(0.76, 0.025, "⊙ toward you   ⊗ away from you", fontsize=12.5, ha="center")
for e in ("svg", "png"):
    fig.savefig(os.path.join(here, "teslafield_magnetic." + e), dpi=110)

d = json.loads(subprocess.check_output(["go", "run", ".", "-teslafield-json"], cwd=os.path.dirname(here)))
r, z = np.array(d["r"]), np.array(d["z"])
col = np.array(d["col_re"]) + 1j * np.array(d["col_im"])
pl = np.array(d["plates"])
cur = np.exp(-1j * np.array(d["phase"]))[:, None]
psi = np.real(col * np.conj(cur)) / 1e6  # mean flow lines: Ψ = ½Re(U·I*)


def mag(u):
    gz, gr = np.gradient(u, z, r)
    return np.sqrt(abs(gz) ** 2 + abs(gr) ** 2)


def metal(ax, zmax):
    for s in (-1, 1):
        for p in range(24):
            y = -0.6 - 0.02 * p
            if p % 2 == 0:
                ax.plot([s * 0.8, s * 2], [y, y], c=INK, lw=1.0, zorder=6)
            else:
                ax.plot([0, s * 0.98], [y, y], c=CI, lw=1.0, zorder=6)
        ax.plot([0, s * 0.25, s * 0.25], [0, 0, zmax], c=CI, lw=3.5, zorder=7)
        ax.plot([s * 2, s * 2], [-1.16, zmax], c=INK, lw=4, zorder=7)
    ax.plot([-2, 2], [-1.16, -1.16], c=INK, lw=4, zorder=7)
    ax.add_patch(Rectangle((-0.2, -0.56), 0.4, 0.52, fc="#ffd9a0", ec=INK, lw=1.4, zorder=8))
    ax.text(0, -0.3, "primary", fontsize=9, weight="bold", ha="center", va="center", zorder=9, rotation=90)


fig = plt.figure(figsize=(18, 8.6))
fig.suptitle("What the floor plates' electric field does to E×B", fontsize=20, weight="bold", y=0.985)
norm = LogNorm(1e2, 3e6)
R = np.concatenate([-r[::-1], r])
for k, (u, title, sub) in enumerate(((col, "The column's electric field", "2 million V/m beside the coil"),
                                     (pl, "The plates' electric field", "strong only inside the gaps"))):
    ax = fig.add_axes([0.05 + 0.32 * k, 0.2, 0.28, 0.6])
    e = np.clip(mag(u), 1e2, 3e6)
    im = ax.pcolormesh(R, z, np.concatenate([e[:, ::-1], e], 1), norm=norm, cmap="YlOrRd", shading="gouraud", rasterized=True)
    metal(ax, 2.45)
    ax.set_xlim(-2.05, 2.05); ax.set_ylim(-1.2, 2.45); ax.set_aspect("equal")
    ax.set_title(title, fontsize=15, weight="bold", pad=24); ax.text(0, 2.52, sub, fontsize=12, ha="center")
    ax.set_xlabel("metres from the axis", fontsize=11)
    if k == 0:
        ax.set_ylabel("metres above the coil's foot", fontsize=11)
cb = fig.colorbar(im, cax=fig.add_axes([0.15, 0.085, 0.4, 0.022]), orientation="horizontal")
cb.set_label("electric field, V/m (each step is ten times stronger)", fontsize=12)
ax = fig.add_axes([0.69, 0.2, 0.28, 0.6])
lv = np.linspace(0.05, 0.95, 10)
m = z < 2.46
P = np.concatenate([psi[:, ::-1], psi], 1)
ax.contour(R, z[m], P[m], levels=lv, colors=CS, linewidths=2, zorder=5)
metal(ax, 2.45)
for lev in lv[1::2]:
    j = np.argmin(abs(z - 1.7)); row = psi[j]
    ok = r > 0.26
    x = np.interp(-lev, -row[ok], r[ok])
    for s in (-1, 1):
        ax.annotate("", (s * x, 1.95), (s * x, 1.7), arrowprops=dict(arrowstyle="-|>", color=CS, lw=2, mutation_scale=22), zorder=8)
ax.set_xlim(-2.05, 2.05); ax.set_ylim(-1.2, 2.45); ax.set_aspect("equal")
ax.set_title("Average path of the power (E×B)", fontsize=15, weight="bold", pad=24)
ax.text(0, 2.52, "out of the primary, over the plates, then up", fontsize=12, ha="center")
ax.set_xlabel("metres from the axis", fontsize=11)
fig.text(0.83, 0.075, "Each line bounds a tenth of the power.\nThe turning round the column is not shown.", fontsize=12, ha="center", va="center")
for e in ("svg", "png"):
    fig.savefig(os.path.join(here, "teslafield_plates." + e), dpi=110)
