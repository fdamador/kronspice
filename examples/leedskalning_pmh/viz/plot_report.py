# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Drawing and charts of the holder, from viz/whole.csv and run_output.txt.

    python3 examples/leedskalning_pmh/viz/plot_report.py
"""
import csv
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Rectangle  # noqa: E402
from matplotlib.path import Path  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, RED = "#257de0", "#f47230", "#ec4647"
IRON, COPPER = "#b9bec4", "#c9864a"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK, "axes.labelcolor": MUTED,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": AXIS, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7,
                     "axes.axisbelow": True, "axes.titlesize": 10, "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "lines.linewidth": 1.8})


def text():
    with open(os.path.join(HERE, "..", "run_output.txt"), encoding="utf8") as f:
        return f.read()


def section(n):
    return re.search(rf"^{n}\. .*?(?=^\d\. |\Z)", text(), re.S | re.M).group(0).splitlines()[1:]


def pulls():
    """[(name, B before, B after, A, V, bulb, coil, eddy, iron, hand, stored)]"""
    rows = [ln.split() for ln in section(2)[1:] if ln.strip()]
    return [(r[0], *map(float, r[1:])) for r in rows]


def speeds():
    return [(float(m[0]), float(m[1]), float(m[2])) for m in
            re.findall(r"([\d.]+) m/s +[\d.]+ +([\d.]+) +(\d+)", "\n".join(section(4)))]


def cases():
    out = []
    for ln in section(5)[1:]:
        m = re.match(r" +(.*?) {2,}([\d.]+) +([\d.]+) +([\d.]+) +([\d.]+) +(\S+)", ln)
        if m:
            out.append(m.groups())
    return out


def save(fig, name):
    fig.savefig(os.path.join(HERE, name), dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def holder(ax, title, battery=False, bulb=False, gap=0.0):
    """One stage: the U (1.5 in bar, 12 in prongs, 3 in apart), coils in a closed series loop, bar on top. Inches."""
    ax.set_xlim(-7.4, 7.4)
    ax.set_ylim(-11, 18.2)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, loc="center")
    p = Path([(-2.25, 12), (-2.25, 0), (-2.25, -3), (2.25, -3), (2.25, 0), (2.25, 12)],
             [Path.MOVETO, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO])
    width = 1.5 * ax.get_window_extent().height / 29.2 * 72 / ax.figure.dpi
    ax.add_patch(PathPatch(p, fc="none", ec=IRON, lw=width, capstyle="butt"))
    ax.add_patch(Rectangle((-3, 12 + gap), 6, 1.5, fc=IRON, ec=MUTED, lw=0.8))
    if gap:
        ax.annotate("", (0, 16.9), (0, 15.4), arrowprops={"arrowstyle": "-|>", "color": INK, "lw": 1.6})
        ax.text(0.5, 16.1, "pulled off by hand", va="center", fontsize=8)
    for x in (-2.25, 2.25):
        ax.add_patch(Rectangle((x - 1.4, 1), 2.8, 6, fc=COPPER, ec=MUTED, lw=0.8, zorder=3))
        for k in range(1, 12):
            ax.plot([x - 1.4, x + 1.4], [1 + k * 0.5 - 0.12, 1 + k * 0.5 + 0.12], color="white", lw=0.6, zorder=4)
    wire = {"color": INK, "lw": 1.2, "zorder": 5}
    # Both spools are wound alike and joined in series in a closed loop: the end (top) of each goes to the start
    # (bottom) of the other. Battery and bulb are clipped across the two joints, at the bottoms. The current then
    # climbs one coil and descends the other, so both drive the flux the same way round the iron.
    link = {"color": RED, "lw": 2.2, "solid_capstyle": "round"}
    ax.plot([-0.85, 0.85], [6.6, 1.4], zorder=6, **link)
    ax.plot([-0.33, 0.33], [3.0, 5.0], color="white", lw=6, zorder=7)  # the wires cross without touching
    ax.plot([-0.85, 0.85], [1.4, 6.6], zorder=8, **link)
    for x in (-0.85, 0.85):
        for z in (1.4, 6.6):
            ax.add_patch(Circle((x, z), 0.2, fc=RED, ec="none", zorder=9))
    ax.text(0, 9.2, "series\nlinks", ha="center", va="center", fontsize=8, color=INK)
    y, lead = -6.6, 4.5
    for side, t in ((-1, "joint A"), (1, "joint B")):
        ax.plot([side * 3.65, side * lead, side * lead], [1.4, 1.4, y], **wire)
        ax.text(side * 4.8, -2.2, t, rotation=90, ha="right" if side < 0 else "left", va="center", fontsize=8)
    if battery or bulb:  # clip wires, joined to the leads part-way along
        ax.plot([-lead, lead], [y, y], color=BLUE, lw=1.6, zorder=5)
        for x in (-lead, lead):
            ax.add_patch(Circle((x, y), 0.24, fc=BLUE, ec="none", zorder=8))
        ax.text(0, y - 2.5, ("battery" if battery else "bulb") + " across\nthe two joints", ha="center", va="center",
                fontsize=8)
    else:
        for x in (-lead, lead):
            ax.add_patch(Circle((x, y), 0.24, fc="white", ec=INK, lw=1.2, zorder=7))
        ax.text(0, y, "battery off,\nloop stays closed", ha="center", va="center", fontsize=8)
    if battery:
        ax.add_patch(FancyBboxPatch((-2.4, y - 1.3), 4.8, 2.6, boxstyle="round,pad=0,rounding_size=0.25", fc="white",
                                    ec=INK, lw=1.2, zorder=6))
        ax.text(0, y, "9 V", ha="center", va="center", weight="bold", zorder=7)
        for x, t in ((-1.75, "−"), (1.75, "+")):
            ax.text(x, y, t, ha="center", va="center", fontsize=10, zorder=7)
    elif bulb:
        ax.add_patch(Circle((0, y), 1.35, fc="#fff3cf", ec=INK, lw=1.2, zorder=6))
        ax.plot([-1.35, -0.7, -0.35, 0, 0.35, 0.7, 1.35], [y, y, y + 0.6, y - 0.4, y + 0.6, y, y], color=ORANGE, lw=1.5,
                zorder=7)
    if not gap:  # flux loop in the iron
        arrow = {"arrowstyle": "-|>", "color": BLUE, "lw": 1.8, "mutation_scale": 11}
        for a, b in (((-2.25, 8), (-2.25, 11.4)), ((-1.6, 12.75), (1.6, 12.75)), ((2.25, 11.4), (2.25, 8)),
                     ((1.1, -2.1), (-1.1, -2.1))):
            ax.annotate("", b, a, arrowprops=arrow, zorder=7)


def stages():
    fig, axs = plt.subplots(1, 3, figsize=(10.4, 6.6))
    fig.subplots_adjust(wspace=0.02)
    fig.canvas.draw()
    holder(axs[0], "1. Charge", battery=True)
    holder(axs[1], "2. Hold")
    holder(axs[2], "3. Pull the bar", bulb=True, gap=1.8)
    p, sec = pulls()[0], "\n".join(section(1))
    on, off = re.findall(r"B ([\d.]+) T, pull on the bar +(\d+) N", sec)
    for ax, s in zip(axs, (f"Battery across the closed loop:\n{float(on[0]):.2f} T in the iron",
                           f"No supply, no current:\nthe iron keeps {float(off[0]):.2f} T, grip {off[1]} N",
                           f"The flux collapses through\nthe coils: {p[3]:.2f} A, {p[4]:.1f} V")):
        ax.text(0, -11.4, s, ha="center", va="top", fontsize=8.5, color=MUTED)
    save(fig, "stages.png")


def load():
    with open(os.path.join(HERE, "whole.csv")) as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def timeline(d):
    t = d["t_s"]
    fig, axs = plt.subplots(3, 1, figsize=(8.6, 6), sharex=True)
    for ax, key, scale, title in ((axs[0], "B_T", 1, "Flux density in the iron, T"),
                                  (axs[1], "force_N", 1e-3, "Grip on the bar, kN"),
                                  (axs[2], "i_bulb_A", 1, "Bulb current, A")):
        y = [v * scale * (-1 if key == "i_bulb_A" and min(d[key]) < -max(d[key]) else 1) for v in d[key]]
        ax.plot(t, y, color=BLUE)
        ax.set_title(title)
        ax.margins(x=0.01)
    top = axs[0]
    top.set_ylim(0, 2.1)
    for x, s in ((1, "battery"), (3.4, "holds"), (6.1, "pull 1"), (10.1, "pull 2"), (15.1, "3"), (20.1, "4"),
                 (25.1, "5"), (29, "battery"), (33.2, "pull")):
        top.text(x, 1.78, s, ha="center", fontsize=8)
    axs[2].set_xlabel("time, s")
    fig.tight_layout()
    save(fig, "timeline.png")


def flash(d):
    k = [i for i, t in enumerate(d["t_s"]) if 4.998 <= t <= 5.4]
    ms = [(d["t_s"][i] - 5) * 1e3 for i in k]
    s = -1 if min(d["i_bulb_A"]) < -max(d["i_bulb_A"]) else 1
    fig, axs = plt.subplots(1, 2, figsize=(8.6, 2.9))
    axs[0].plot(ms, [d["B_T"][i] for i in k], color=BLUE)
    axs[0].set_title("Flux density in the iron, T")
    axs[1].plot(ms, [s * d["i_bulb_A"][i] for i in k], color=BLUE)
    axs[1].set_title("Bulb current, A")
    for ax in axs:
        ax.set_xlabel("time after the pull starts, ms")
        ax.set_ylim(bottom=0)
    fig.tight_layout()
    save(fig, "flash.png")


def bars(ax, names, vals, fmt, color=BLUE):
    ax.barh(names, vals, color=color, height=0.58)
    ax.invert_yaxis()
    ax.grid(axis="y", visible=False)
    ax.spines["left"].set_color(AXIS)
    ax.tick_params(axis="y", length=0, colors=INK)
    ax.set_xlim(0, max(vals) * 1.2)
    for i, v in enumerate(vals):
        ax.text(v + max(vals) * 0.015, i, fmt.format(v), va="center", fontsize=8.5)


def energy():
    p = pulls()[0]
    fig, axs = plt.subplots(2, 1, figsize=(7.6, 3.3), height_ratios=[2, 4], sharex=True)
    bars(axs[0], ["hand", "field in the iron"], [p[9], -p[10]], "{:.3f} J")
    axs[0].set_title("In")
    bars(axs[1], ["bulb", "eddy currents", "hysteresis", "coils"], [p[5], p[7], p[8], p[6]], "{:.3f} J", ORANGE)
    axs[1].set_title("Out")
    axs[1].set_xlim(0, 0.8)
    axs[1].set_xlabel("energy in the first pull, J")
    fig.tight_layout()
    save(fig, "energy.png")


def pull_bars():
    p = pulls()
    fig, ax = plt.subplots(figsize=(7.6, 2.7))
    names = ["1, charged once"] + [f"{r[0]}, no battery" for r in p[1:-1]] + ["recharged"]
    bars(ax, names, [r[5] * 1e3 for r in p], "{:.1f} mJ")
    ax.set_title("Energy into the bulb at each pull, mJ")
    fig.tight_layout()
    save(fig, "pulls.png")


def speed():
    s = speeds()
    fig, ax = plt.subplots(figsize=(7.6, 3))
    ax.axhline(800, color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(3.6, 815, "glow becomes visible", ha="right", va="bottom", fontsize=8, color=MUTED)
    ax.semilogx([r[0] for r in s], [r[2] for r in s], color=BLUE, marker="o", ms=6)
    for v, _, T in s:
        ax.annotate(f"{T:.0f}", (v, T), (0, 8), textcoords="offset points", ha="center", fontsize=8)
    ax.set_xticks([1e-3, 1e-2, 1e-1, 1], ["1 mm/s", "1 cm/s", "10 cm/s", "1 m/s"])
    ax.set_ylim(300, 1850)
    ax.set_xlabel("speed of the pull")
    ax.set_title("Hottest filament temperature, K")
    fig.tight_layout()
    save(fig, "speed.png")


if __name__ == "__main__":
    data = load()
    stages()
    timeline(data)
    flash(data)
    energy()
    pull_bars()
    speed()
