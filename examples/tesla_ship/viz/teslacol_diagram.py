# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Tesla transformer as the centre column, joined at the bottom to the floor's
capacitor plates: E×B with an open and a loaded top. Data from
`go run . -teslacol-json`; the drawing is not to scale."""
import json
import os
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
CE, CB, CS, CI, INK, GR = "#c0392b", "#1f5fae", "#1b8a4b", "#b87333", "#222222", "#8a949c"
here = os.path.dirname(os.path.abspath(__file__))
data = json.loads(subprocess.check_output(["go", "run", ".", "-teslacol-json"], cwd=os.path.dirname(here)))


def arrow(ax, x0, y0, x1, y1, c, lw=2.4, ms=18, z=8, st="-|>"):
    ax.annotate("", (x1, y1), (x0, y0), zorder=z,
                arrowprops=dict(arrowstyle=st, color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0))


def sym(ax, x, y, c, out, r=0.15):
    ax.add_patch(Circle((x, y), r, fc="white", ec=c, lw=2, zorder=8))
    if out:
        ax.add_patch(Circle((x, y), r * 0.35, fc=c, ec=c, zorder=9))
    else:
        d = r * 0.62
        ax.plot([x - d, x + d], [y - d, y + d], c=c, lw=2, zorder=9)
        ax.plot([x - d, x + d], [y + d, y - d], c=c, lw=2, zorder=9)


def craft(ax, loaded):
    ax.set_xlim(-4.1, 4.1); ax.set_ylim(-0.25, 4.75); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Load at the top: E and B in step" if loaded else "Open top: ordinary Tesla coil",
                 fontsize=16, weight="bold", pad=6)
    ax.add_patch(Polygon([(-3.3, 0), (3.3, 0), (2.3, 2.6), (1.6, 2.75), (1.35, 3.6), (0.75, 4.2), (0, 4.4),
                          (-0.75, 4.2), (-1.35, 3.6), (-1.6, 2.75), (-2.3, 2.6)], fc="#f7f8f9", ec=INK, lw=2.4))
    # floor plates: coil set (copper) from the column, hull set (black) from the walls
    for k in range(5):
        y = 0.12 + 0.13 * k
        w = 3.3 - y * 1.0 / 2.6
        for s in (-1, 1):
            if k % 2 == 0:
                ax.plot([s * 0.75, s * w], [y, y], c=INK, lw=2.2, zorder=4)
            else:
                ax.plot([0, s * (w - 0.3)], [y, y], c=CI, lw=2.6, zorder=4)
    ax.plot([0, 0], [0.25, 0.85], c=CI, lw=3, zorder=5)
    ax.add_patch(Rectangle((-0.2, 0.85), 0.4, 2.65, fc="white", ec=GR, lw=1, zorder=4))
    z = np.linspace(0, 1, 900)
    ax.plot(0.24 * np.sin(2 * np.pi * 19 * z), 0.85 + 2.65 * z, c=CI, lw=1.7, zorder=5)
    for s in (-1, 1):  # primary round the foot
        for y in (0.92, 1.06, 1.2):
            ax.add_patch(Circle((s * 0.45, y), 0.055, fc=CI, ec=INK, lw=0.8, zorder=6))
    if loaded:
        ax.add_patch(Rectangle((-0.3, 3.62), 0.6, 0.4, fc="#dff2e6", ec=INK, lw=1.8, zorder=6))
        ax.text(0, 3.81, "load", fontsize=11.5, weight="bold", ha="center", va="center", zorder=7)
        ax.plot([0, 0], [4.02, 4.38], c=INK, lw=2, zorder=5); ax.plot([0, 0], [3.5, 3.62], c=CI, lw=2.5, zorder=5)
    else:
        ax.add_patch(plt.matplotlib.patches.Ellipse((0, 3.62), 0.95, 0.3, fc="#f2c9c3", ec=INK, lw=1.8, zorder=6))
    for s in (-1, 1):
        for y in (1.6, 2.5):
            arrow(ax, s * 0.33, y, s * 1.2, y, CE)
        sym(ax, s * 0.75, 2.05, CB, s < 0)
        if loaded:
            arrow(ax, s * 1.62, 1.3, s * 1.62, 2.6, CS, 7, 30)
        else:
            arrow(ax, s * 1.62, 1.3, s * 1.62, 2.6, CS, 4, 24, st="<|-|>")
    ax.text(1.12, 1.4, "E", color=CE, fontsize=15, weight="bold", ha="center", va="center")
    ax.text(1.07, 2.05, "B", color=CB, fontsize=15, weight="bold", ha="center", va="center")
    ax.text(3.15, 1.05, "capacitor\nplates", fontsize=12, ha="left", va="center", color=CI, weight="bold")
    ax.plot([3.1, 2.7], [0.95, 0.54], c=GR, lw=1.3, zorder=9)
    ax.text(-3.25, 1.35, "primary", fontsize=12, ha="center", va="center", color=CI, weight="bold")
    ax.plot([-2.7, -0.53], [1.3, 1.08], c=GR, lw=1.3, zorder=7)


def graph(ax, d, note, c):
    k = len(d["v"]) // 2
    v, i = complex(*d["v"][k]), complex(*d["i"][k])
    t = np.linspace(0, 2, 801)
    ph = np.exp(2j * np.pi * t) * abs(v) / v
    p = (v * ph).real * (i * ph).real / 1e6
    ax.fill_between(t, p, 0, where=p >= 0, color=CS, alpha=0.35, lw=0)
    ax.fill_between(t, p, 0, where=p < 0, color=CE, alpha=0.35, lw=0)
    ax.plot(t, p, c=INK, lw=2); ax.axhline(0, c=INK, lw=1)
    ax.set_xlim(0, 2); ax.set_ylim(-20, 60); ax.set_yticks([0, 25, 50])
    ax.set_xlabel("time (cycles)", fontsize=12); ax.set_ylabel("E×B flow upward (MW)", fontsize=12)
    ax.set_title(note, fontsize=14, weight="bold", color=c)
    ax.spines[["top", "right"]].set_visible(False); ax.tick_params(labelsize=11)


fig = plt.figure(figsize=(16, 11))
fig.suptitle("Tesla transformer in the middle, standing on the floor's capacitor plates", fontsize=20, weight="bold", y=0.985)
craft(fig.add_axes([0.02, 0.39, 0.47, 0.53]), False); craft(fig.add_axes([0.51, 0.39, 0.47, 0.53]), True)
graph(fig.add_axes([0.09, 0.115, 0.36, 0.21]), data["open"], "up, then down: averages to almost nothing", CE)
graph(fig.add_axes([0.59, 0.115, 0.36, 0.21]), data["matched"], "always up, never below zero", CS)
for x, c, s in ((0.14, CE, "E, electric field"), (0.32, CB, "B, magnetic field"), (0.46, CS, "E×B"), (0.58, CI, "coil and its plates")):
    fig.text(x, 0.02, "▬ " + s, color=c, fontsize=13, weight="bold", ha="center")
fig.text(0.81, 0.02, "⊙ toward you   ⊗ away from you", fontsize=12.5, ha="center")
fig.savefig(os.path.join(here, "teslacol_diagram.svg")); fig.savefig(os.path.join(here, "teslacol_diagram.png"), dpi=110)


# Second figure: where the load goes, with the cabin shielded.
def shielded(ax, title, sub, foot, top_source, flow, swap=False):
    """foot: load at the bottom (else at the top); flow: 'up', 'down' or 'both'."""
    ax.set_xlim(-3.6, 3.6); ax.set_ylim(-0.25, 4.75); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=15, weight="bold", pad=26)
    ax.text(0, 4.83, sub, fontsize=12, ha="center")
    ax.add_patch(Polygon([(-3.3, 0), (3.3, 0), (2.3, 2.6), (1.6, 2.75), (1.35, 3.6), (0.75, 4.2), (0, 4.4),
                          (-0.75, 4.2), (-1.35, 3.6), (-1.6, 2.75), (-2.3, 2.6)], fc="#f7f8f9", ec=INK, lw=2.4))
    for s in (-1, 1):  # cabin, its metal floor and the sleeve round the column
        ax.add_patch(Polygon([(s * 0.55, 2.62), (s * 2.2, 2.62), (s * 1.6, 2.75), (s * 1.35, 3.6), (s * 0.75, 4.2),
                              (s * 0.55, 4.25)], fc="#fdf3d0", ec="none", zorder=3))
        ax.plot([s * 2.28, s * 0.55, s * 0.55], [2.62, 2.62, 4.25], c="#5d6d7e", lw=4.5, zorder=6, solid_joinstyle="miter")
        ax.add_patch(Circle((s * 0.98, 3.4), 0.12, fc=INK, zorder=7))
        ax.plot([s * 0.98, s * 0.98, s * 1.22], [3.25, 2.95, 2.92], c=INK, lw=5, zorder=7, solid_capstyle="round")
        for k in range(5):
            y = 0.1 + 0.11 * k
            w = 3.3 - y / 2.6
            if k % 2 == 0:
                ax.plot([s * 0.75, s * w], [y, y], c=INK, lw=2, zorder=4)
            else:
                ax.plot([0, s * (w - 0.3)], [y, y], c=CI, lw=2.4, zorder=4)
    lo, hi = 1.15, 3.55
    ax.plot([0, 0], [0.21, lo], c=CI, lw=3, zorder=5)
    z = np.linspace(0, 1, 900)
    ax.plot(0.22 * np.sin(2 * np.pi * 17 * z), lo + (hi - lo) * z, c=CI, lw=1.6, zorder=5)

    def load(y):
        ax.add_patch(Rectangle((-0.3, y - 0.14), 0.6, 0.28, fc="#dff2e6", ec=INK, lw=1.8, zorder=8))
        ax.text(0, y, "load", fontsize=11, weight="bold", ha="center", va="center", zorder=9)
    if swap:
        for y, on in ((0.83, not foot), (3.75, foot)):
            ax.add_patch(Rectangle((-0.42, y - 0.16), 0.84, 0.32, fc="#ffd9a0" if on else "#dff2e6", ec=INK, lw=1.8, zorder=8))
            ax.text(0, y, "primary" if on else "load", fontsize=12.5, weight="bold", ha="center", va="center", zorder=9)
        ax.plot([0, 0], [3.89, 4.38], c=INK, lw=2, zorder=5)
    elif foot:
        load(0.83)
        ax.add_patch(plt.matplotlib.patches.Ellipse((0, hi + 0.07), 0.7, 0.18, fc="#f2c9c3", ec=INK, lw=1.6, zorder=7))
    else:
        load(3.75)
        ax.plot([0, 0], [3.89, 4.38], c=INK, lw=2, zorder=5)
    ys = (3.05, 3.2, 3.35) if top_source else (1.2, 1.33, 1.46)
    for s in (-1, 1):
        for y in () if swap else ys:
            ax.add_patch(Circle((s * 0.4, y), 0.05, fc=CI, ec=INK, lw=0.8, zorder=7))
        for y in (1.62, 2.38):
            arrow(ax, s * 0.33, y, s * 1.1, y, CE)
        out = (s < 0) if flow != "down" else (s > 0)
        sym(ax, s * 0.75, 2.0, CB, out)
        if flow == "both":
            arrow(ax, s * 1.6, 1.0, s * 1.6, 2.4, CS, 4, 24, st="<|-|>")
        else:
            a, b = (1.0, 2.4) if flow == "up" else (2.4, 1.0)
            arrow(ax, s * 1.6, a, s * 1.6, b, CS, 7, 30)
    ax.text(1.05, 1.42, "E", color=CE, fontsize=14, weight="bold", ha="center", va="center")
    ax.text(1.06, 2.0, "B", color=CB, fontsize=14, weight="bold", ha="center", va="center")


fig = plt.figure(figsize=(19, 9.6))
fig.suptitle("Where the load goes, with the pilots shielded", fontsize=20, weight="bold", y=0.985)
for n, (key, title, sub, foot, src, flow, note, c) in enumerate((
        ("foot", "Load at the bottom", "primary at the bottom too", True, False, "both", "up, then down: averages to almost nothing", CE),
        ("down", "Load at the bottom", "primary moved to the top", True, True, "down", "always down", CE),
        ("partial", "Load at the top", "volts high at the top, amps high at the bottom", False, False, "up", "mostly up: averages 2.6 MW up", CS))):
    x = 0.005 + 0.333 * n
    shielded(fig.add_axes([x, 0.4, 0.32, 0.46]), title, sub, foot, src, flow)
    ax = fig.add_axes([x + 0.05, 0.13, 0.255, 0.2])
    graph(ax, data[key], note, c)
    ax.set_ylim(-58, 30); ax.set_yticks([-50, -25, 0, 25])
for x, c, s in ((0.1, CE, "E, electric field"), (0.23, CB, "B, magnetic field"), (0.33, CS, "E×B"),
                (0.42, CI, "coil and its plates"), (0.57, "#5d6d7e", "metal shield round the cabin")):
    fig.text(x, 0.025, "▬ " + s, color=c, fontsize=13, weight="bold", ha="center")
fig.text(0.8, 0.025, "⊙ toward you   ⊗ away from you", fontsize=12.5, ha="center")
fig.savefig(os.path.join(here, "teslacol_load.svg")); fig.savefig(os.path.join(here, "teslacol_load.png"), dpi=105)


# Third figure: drive and load interchangeable, with the change-over in time.
swap = json.loads(subprocess.check_output(["go", "run", ".", "-teslaswap-json"], cwd=os.path.dirname(here)))
fig = plt.figure(figsize=(15, 11.2))
fig.suptitle("Swap the primary and the load to choose up or down", fontsize=20, weight="bold", y=0.985)
shielded(fig.add_axes([0.02, 0.41, 0.47, 0.48]), "UP", "load at the top, primary at the bottom", False, False, "up", True)
shielded(fig.add_axes([0.51, 0.41, 0.47, 0.48]), "DOWN", "load at the bottom, primary at the top", True, True, "down", True)
ax = fig.add_axes([0.08, 0.125, 0.88, 0.235])
t, p = np.array(swap["cycles"]), np.array(swap["flow"]) / 1e6
ax.fill_between(t, p, 0, where=p >= 0, color=CS, alpha=0.4, lw=0)
ax.fill_between(t, p, 0, where=p < 0, color=CE, alpha=0.35, lw=0)
ax.plot(t, p, c=INK, lw=1.8); ax.axhline(0, c=INK, lw=1); ax.axvline(5, c=GR, lw=2, ls="--")
ax.set_xlim(0, 10); ax.set_ylim(-60, 74); ax.set_yticks([-50, -25, 0, 25, 50])
ax.text(2.5, 63, "load at the top: always up", color=CS, fontsize=14, weight="bold", ha="center", va="center")
ax.text(7.5, 63, "load at the bottom: always down", color=CE, fontsize=14, weight="bold", ha="center", va="center")
ax.text(5.06, 30, "swap", color="#5d6d7e", fontsize=13, weight="bold")
ax.set_xlabel("time (cycles)", fontsize=12); ax.set_ylabel("E×B flow upward (MW)", fontsize=12)
ax.spines[["top", "right"]].set_visible(False); ax.tick_params(labelsize=11)
for x, c, s in ((0.12, CE, "E, electric field"), (0.29, CB, "B, magnetic field"), (0.41, CS, "E×B"),
                (0.53, CI, "coil and its plates"), (0.71, "#5d6d7e", "metal shield")):
    fig.text(x, 0.025, "▬ " + s, color=c, fontsize=13, weight="bold", ha="center")
fig.text(0.88, 0.025, "⊙ toward you   ⊗ away", fontsize=12.5, ha="center")
fig.savefig(os.path.join(here, "teslaswap_diagram.svg")); fig.savefig(os.path.join(here, "teslaswap_diagram.png"), dpi=110)
