# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Animation: stacked homopolars with bucking feedback coils (stacked_feedback.go).

Left: the two disks on one axis. The arrow on each disk is the axial field it
sits in, from the main coil fed by the OTHER loop (disk 1 sees I2, disk 2 sees
I1); length ∝ the current, red up and blue down, so a reversal shows as both
arrows turning over. Right: I1(t) from the kronspice circuit at a 4 r_o gap
with the coils (it keeps reversing) and from RK4 without them (it locks),
drawn up to the current time, with the flip count and A = ω1 − ω2.

Reads viz/data/stacked_feedback.csv (writeFeedbackData). Writes
viz/stacked_feedback.gif.

Usage: python viz/animate_stacked_feedback.py [data_dir] [out_dir]
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import FancyArrow, Rectangle

here = os.path.dirname(os.path.abspath(__file__))
data = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "data")
out = sys.argv[2] if len(sys.argv) > 2 else here
TEAL, ORANGE, INK, QUIET, RED, BLUE = "#127b8a", "#d9772b", "#1b1b1f", "#5b5b66", "#b03a48", "#2a6fb0"


def ellipke(m):
    """Complete elliptic integrals K(m), E(m) by the arithmetic-geometric mean."""
    a, b = np.ones_like(m), np.sqrt(1 - m)
    c2sum, pw = m / 2, 0.5
    for _ in range(12):
        an, bn = (a + b) / 2, np.sqrt(a * b)
        c = (a - b) / 2
        pw *= 2
        c2sum = c2sum + pw * c * c
        a, b = an, bn
    K = np.pi / (2 * a)
    return K, K * (1 - c2sum)


def loop_flux(r, z, a, z0):
    """Flux function ψ = r·A_φ of a circular loop (radius a, height z0, unit
    current; constants dropped): field lines are the contours of ψ."""
    r = np.maximum(r, 1e-6)
    q = (a + r) ** 2 + (z - z0) ** 2
    m = np.clip(4 * a * r / q, 0, 1 - 1e-12)
    K, E = ellipke(m)
    # A_φ ∝ √(a/r)·[(1 − m/2)K − E]/√m (Jackson eq. 5.37), ψ = r·A_φ
    return r * np.sqrt(a / r) * ((1 - m / 2) * K - E) / np.sqrt(m)


with open(os.path.join(data, "stacked_feedback.csv"), newline="") as f:
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
t = [r["t"] for r in rows]
i1 = [r["I1_fb"] for r in rows]
i2 = [r["I2_fb"] for r in rows]
a = [r["A_fb"] for r in rows]
i1n = [r["I1_nofb"] for r in rows]
an = [r["A_nofb"] for r in rows]

# Flip times of I1 with the coils (sign changes, ignoring t < 1).
flips = [t[k] for k in range(1, len(t)) if t[k] > 1 and (i1[k] > 0) != (i1[k - 1] > 0)]
imax = max(max(abs(v) for v in i1), max(abs(v) for v in i1n))

NF = 200
idx = [min(len(t) - 1, round(k * (len(t) - 1) / (NF - 1))) for k in range(NF)]

fig = plt.figure(figsize=(10, 5.2))
gs = fig.add_gridspec(2, 2, width_ratios=[0.8, 1.7], hspace=0.45, wspace=0.25)
axs = fig.add_subplot(gs[:, 0])
ax1 = fig.add_subplot(gs[0, 1])
ax2 = fig.add_subplot(gs[1, 1])

axs.set_axis_off()
axs.set_xlim(-2.4, 2.4)
axs.set_ylim(-0.75, 6.8)
axs.plot([0, 0], [0.2, 6.2], color=QUIET, lw=1, ls="--")
zs = (1.5, 4.5)
for z, lab, other in [(1.5, "1", ORANGE), (4.5, "2", TEAL)]:
    own = TEAL if lab == "1" else ORANGE  # the disk takes its loop's colour, the colour of the coil it feeds
    axs.add_patch(Rectangle((-1.0, z - 0.07), 2.0, 0.14, color=own))
    for s in (-1, 1):
        axs.add_patch(Rectangle((s * 1.25 - 0.08, z - 0.25), 0.16, 0.5, color=other, alpha=0.85))
    axs.text(-2.35, z - 0.55, f"disk {lab} (loop {lab}) feeds the coil on disk {'2' if lab == '1' else '1'}", fontsize=8, color=own, zorder=3, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
axs.text(0, -0.15, "colour = loop: each disk drives the coil of its colour", ha="center", fontsize=7.5, color=QUIET)
axs.text(0, 6.45, "stacked homopolars, bucking coils (K = −KS), gap 4 r$_o$", ha="center", fontsize=8.5)
arrows = []
# Field lines of the two main coils (radius 1.25 in the drawing, each carrying
# its loop's current: the coil on disk 1 carries I2, the one on disk 2 I1),
# as contours of ψ at fixed flux steps, so line density shows field strength.
# The bucking coils' small field is left out.
RC = 1.25
rr, zz = np.meshgrid(np.linspace(0.0, 2.35, 160), np.linspace(-0.4, 6.4, 300))
PSI1 = loop_flux(rr, zz, RC, zs[0])   # coil on disk 1, per unit current
PSI2 = loop_flux(rr, zz, RC, zs[1])   # coil on disk 2
PSI_REF = loop_flux(np.array([0.9 * RC]), np.array([zs[0]]), RC, zs[0])[0]  # flux inside a coil, unit current
DPSI = PSI_REF / 8  # flux step: 8 lines inside 0.9 of a coil radius per unit current
lines = []
clock = axs.text(0, -0.55, "", ha="center", fontsize=10, color=INK)

for ax in (ax1, ax2):
    ax.set_xlim(0, t[-1])
    ax.grid(alpha=0.25)
ax1.set_ylim(-1.15 * imax, 1.15 * imax)
ax1.set_ylabel("I1")
ax1.axhline(0, color=QUIET, lw=0.6)
ax1.set_title("loop current I1 (dimensionless Rikitake units)", fontsize=9, loc="left")
l_fb, = ax1.plot([], [], color=TEAL, lw=1.0, label="with bucking coils (kronspice)")
l_nf, = ax1.plot([], [], color=ORANGE, lw=1.0, alpha=0.8, label="without (RK4): locks")
ax1.legend(loc="lower left", fontsize=7.5)
counter = ax1.text(0.99, 0.94, "", transform=ax1.transAxes, ha="right", va="top", fontsize=9,
                   bbox=dict(fc="white", ec=QUIET, lw=0.6))
ax2.set_ylim(-0.1, 1.15)
ax2.set_ylabel("A = ω1 − ω2")
ax2.set_xlabel("t")
ax2.set_title("the conserved quantity A: held by the coils, drained without them", fontsize=9, loc="left")
l_a, = ax2.plot([], [], color=TEAL, lw=1.2)
l_an, = ax2.plot([], [], color=ORANGE, lw=1.2, alpha=0.8)


def draw(fi):
    k = idx[fi]
    for ar in arrows:
        ar.remove()
    arrows.clear()
    for ln in lines:
        ln.remove()
    lines.clear()
    psi = i2[k] * PSI1 + i1[k] * PSI2
    pmax = np.abs(psi).max()
    lev = np.arange(DPSI / 2, pmax, DPSI)
    for sgn, col in [(1, RED), (-1, BLUE)]:
        if len(lev):
            for X in (rr, -rr):
                cs = axs.contour(X, zz, sgn * psi, levels=lev, colors=col, linewidths=0.6, alpha=0.7, zorder=1)
                lines.append(cs)
    for z, cur in [(zs[0], i2[k]), (zs[1], i1[k])]:
        L = 1.1 * cur / imax
        col = RED if cur >= 0 else BLUE
        if abs(L) > 0.02:
            ar = FancyArrow(0, z + 0.1 * (1 if L > 0 else -1), 0, L, width=0.12, head_width=0.38,
                            head_length=min(0.3, abs(L) * 0.5), color=col, length_includes_head=True)
            axs.add_patch(ar)
            arrows.append(ar)
    n = sum(1 for ft in flips if ft <= t[k])
    clock.set_text(f"t = {t[k]:6.1f}")
    counter.set_text(f"flips so far: {n}")
    l_fb.set_data(t[: k + 1], i1[: k + 1])
    l_nf.set_data(t[: k + 1], i1n[: k + 1])
    l_a.set_data(t[: k + 1], a[: k + 1])
    l_an.set_data(t[: k + 1], an[: k + 1])
    return []


anim = FuncAnimation(fig, draw, frames=NF, interval=60)
path = os.path.join(out, "stacked_feedback.gif")
anim.save(path, writer=PillowWriter(fps=16), dpi=80)
print("wrote", path, f"({len(flips)} flips with the coils by t = {t[-1]:.0f})")
