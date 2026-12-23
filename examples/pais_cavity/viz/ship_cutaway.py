# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Cutaway of the whole ship with a plasma ball and a primary at each end of the
Tesla column (ship_cutaway), up and down side by side with the change-over
(ship_updown), and the circuit (ship_circuit).

    python examples/pais_cavity/viz/ship_cutaway.py [widefloor.json]

Our own drawing: the outline follows the proportions of the user's craft
cutaway (not in the repository), scaled so that the 5 m column fits. Column,
primary's place, deck, sleeve, ball and the widths of the floor layers are to
scale; the layers' thickness is not. Also the switches' tuning before and after
the layers were spread (ship_tuning). Sizes from run_output_widefloor.txt.
"""
import json
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, Polygon, Rectangle  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "font.size": 13, "svg.hashsalt": "k"})
INK, COPPER, GREEN, RED, BLUE = "#222222", "#b87333", "#1b8a4a", "#c0392b", "#1f5fae"
RED_D = "#b03060"
STEEL, QUARTZ, GREY = "#5d6d7e", "#a9d8c2", "#5a6168"
PLATE = "#e6c3a0"
LW = 1.0  # line-width scale
K = 0.27  # ellipse ratio of the tilted view


def P(r, phi, z):
    """Point at radius r, azimuth phi [deg, 270 = front], height z."""
    p = np.radians(phi)
    return np.array([r * np.cos(p), z + K * r * np.sin(p)])


def arc(r, a, b, z, n=80):
    return np.array([P(r, p, z) for p in np.linspace(a, b, n)])


def poly(ax, pts, z, **kw):
    ax.add_patch(Polygon(np.vstack(pts), closed=True, zorder=z, **kw))


def arrow(ax, a, b, c, lw, ms, z):
    ax.annotate("", b, a, zorder=z, arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, mutation_scale=ms, shrinkA=0, shrinkB=0))


# heights [m] above the hull's floor
FOOT, TOP = 1.72, 6.72
DECK = FOOT + 2.5
BASE, SHOULDER, DOME = 6.0, 3.75, 2.95
Z_SH = DECK - 0.15
CUTL, CUTR = 226, 314  # edges of the opening


def dome(phi, a=0.0, b=1.0, n=40):
    """Meridian of the dome from the shoulder to the sleeve's top."""
    t = np.linspace(a, b, n) * np.arccos(0.78 / DOME)
    return np.array([P(DOME * np.cos(q), phi, DECK + (TOP + 0.05 - DECK) * np.sin(q) / np.sin(np.arccos(0.78 / DOME))) for q in t])


def person(ax, s, x, z):
    """Seated passenger facing outward (s = ±1), about 1.75 m tall."""
    kw = dict(solid_capstyle="round", solid_joinstyle="round")
    f = lambda u, v: (x + s * u, z + v)  # noqa: E731
    seat = [f(-0.26, 1.02), f(-0.2, 0.42), f(0.42, 0.42)]
    ax.plot(*zip(*seat), c=STEEL, lw=LW * 6, zorder=30, **kw)
    ax.plot(*zip(f(0.05, 0.4), f(0.05, 0.0)), c=STEEL, lw=LW * 5, zorder=29, **kw)
    ax.plot(*zip(f(-0.2, 0.0), f(0.3, 0.0)), c=STEEL, lw=LW * 5, zorder=29, **kw)
    ax.plot(*zip(f(-0.08, 1.0), f(-0.02, 0.56), f(0.46, 0.58), f(0.56, 0.1), f(0.74, 0.08)), c="#2f4a6d", lw=LW * 10, zorder=31, **kw)
    ax.plot(*zip(f(-0.06, 0.98), f(0.18, 0.76), f(0.45, 0.8)), c="#47678f", lw=LW * 6, zorder=32, **kw)
    ax.add_patch(Circle(f(-0.04, 1.27), 0.135, fc="#e8b48c", ec=INK, lw=LW * 1.2, zorder=32))


def primary(ax, y, on, z):
    for k in range(4):
        ax.add_patch(Ellipse((0, y + 0.1 * k), 0.95, 0.95 * K, fc="none", ec="#ee8a10" if on else "#b9ad9d", lw=LW * (4.2 if on else 3.2), zorder=z))


def globe(ax, y, on, z):
    if on:
        for q, a in ((0.52, 0.18), (0.42, 0.25)):
            ax.add_patch(Circle((0, y), q, fc="#ffb347", ec="none", alpha=a, zorder=z - 0.6))
    for q, c in ((0.25, "#cfe3f2"), (0.21, "#ffd071" if on else "#e4eef5"), (0.126, "#ff7a1a" if on else "#d3e0ea")):
        ax.add_patch(Circle((0, y), q, fc=c, ec=INK if q == 0.25 else "none", lw=LW * 1, zorder=z))
    t = np.linspace(0, 1, 600)
    x, h = 0.34 * np.cos(2 * np.pi * 6 * t), y - 0.23 + 0.46 * t + 0.07 * np.sin(2 * np.pi * 6 * t)
    fr = np.sin(2 * np.pi * 6 * t) < 0
    ax.plot(np.where(fr, x, np.nan), h, c=COPPER, lw=LW * 1.9, zorder=z + 1)
    ax.plot(np.where(~fr, x, np.nan), h, c=COPPER, lw=LW * 1.2, zorder=z - 0.5)


def ship(ax, up=True):
    ax.set_aspect("equal")
    ax.axis("off")
    # inside of the skirt, floor
    poly(ax, [arc(BASE, 0, 180, 0), arc(SHOULDER, 180, 0, Z_SH)], 1, fc="#e3e8ed", ec=INK, lw=LW * 1.4)
    poly(ax, [arc(BASE, 0, 360, 0)], 2, fc="#eef1f4", ec=INK, lw=LW * 1.6)
    # three quartz layers between metal plates over the whole floor, the upper
    # two cut back in front so that each shows; thickness enlarged
    z = 0.05
    for r, cut, seg in ((5.85, 5.85, (0, 54, 306)), (5.75, 4.7, (0, 90, 270)), (5.65, 3.5, tuple(np.arange(7) * 360 / 7))):
        a, b = 196, 344
        for h, c in ((0.03, PLATE), (0.09, QUARTZ), (0.03, PLATE)):
            kw = dict(fc=c, ec=INK, lw=LW * 0.8)
            for q in (a, b):  # the cut's side faces
                poly(ax, [[P(cut, q, z), P(r, q, z), P(r, q, z + h), P(cut, q, z + h)]], 5, **kw)
            poly(ax, [arc(cut, a, b, z), arc(cut, b, a, z + h)], 5, **kw)
            poly(ax, [arc(cut, a, b, z + h), arc(r, b, 360 + a, z + h)], 5, **kw)
            z += h
        for q in seg:
            f = (q - 90) % 360
            ax.plot(*zip(P(0, f, z), P(cut if a < f < b else r, f, z)), c=INK, lw=LW * 1.1, zorder=5)
    zq = z
    # bottom ball, and the primary round the coil's foot
    zlo = (zq + FOOT) / 2 + 0.03
    ax.plot([0, 0], [zq, FOOT], c=COPPER, lw=LW * 3, zorder=6)
    globe(ax, zlo, not up, 8)
    primary(ax, FOOT + 0.13, up, 9.5)
    # Tesla coil: turns denser above the deck, as designed (fewer drawn)
    for a, b, n in ((FOOT, DECK, 20), (DECK, TOP, 29)):
        t = np.linspace(0, 1, 60 * n)
        y = a + (b - a) * t
        ax.plot(0.25 * np.cos(2 * np.pi * n * t), y + 0.25 * K * np.sin(2 * np.pi * n * t), c=COPPER, lw=LW * 2.1, zorder=8 if a == FOOT else 18)
    # cabin: deck, back of the dome, sleeve (its front half cut away)
    poly(ax, [arc(SHOULDER, 0, 180, Z_SH), arc(DOME, 180, 0, DECK)], 11, fc="#d5dbe1", ec=INK, lw=LW * 1.2)
    poly(ax, [dome(0), dome(180)[::-1], arc(DOME, 180, 0, DECK)], 12, fc="#fdf3d0", ec=INK, lw=LW * 1.8)
    poly(ax, [arc(DOME, 0, 360, DECK)], 13, fc="#f6e7b4", ec=STEEL, lw=LW * 4)
    poly(ax, [arc(0.75, 0, 180, DECK), arc(0.75, 180, 0, TOP + 0.05)], 14, fc="#cfd6dd", ec=STEEL, lw=LW * 1.5)
    poly(ax, [arc(0.75, 0, 360, DECK)], 14, fc="#e9edf0", ec=STEEL, lw=LW * 2.5)
    for s in (0, 180):
        a, b = P(0.75, s, DECK), P(0.75, s, TOP + 0.05)
        ax.plot([a[0], b[0]], [a[1], b[1]], c=STEEL, lw=LW * 6, zorder=19)
    # passengers
    for s in (-1, 1):
        person(ax, s, s * 1.42, DECK - 0.28)
    # top dome with the plasma ball in its coil
    zb = TOP + 0.4
    poly(ax, [arc(0.78, 0, 360, TOP + 0.05)], 20, fc="none", ec=STEEL, lw=LW * 3)
    t = np.linspace(0, np.pi, 60)
    cap = np.c_[0.78 * np.cos(t), TOP + 0.05 + 0.78 * np.sin(t)]
    ax.add_patch(Polygon(cap, fc="#eef6fb", ec=INK, lw=LW * 1.8, zorder=17))
    globe(ax, zb, up, 21)
    primary(ax, TOP - 0.55, not up, 18.5)
    ax.plot([0.34, 0.34, 0], [zb + 0.22, zb + 0.29, TOP + 0.83], c=COPPER, lw=LW * 1.6, zorder=20)
    # fields below the deck
    for s in (-1, 1):
        ends = [(s * 1.65, 1.65), (s * 1.65, 3.15)]
        arrow(ax, *(ends if up else ends[::-1]), GREEN if up else RED_D, 8 * LW, 32 * LW, 10)
        arrow(ax, (s * 0.32, 3.0), (s * 1.12, 3.0), RED, 2.6, 17, 10)
    e = arc(0.85, 205, 335, 2.62)
    ax.plot(e[:, 0], e[:, 1], c=BLUE, lw=LW * 2.8, zorder=10)
    e2 = arc(0.85, 335, 565, 2.62)
    ax.plot(e2[:, 0], e2[:, 1], c=BLUE, lw=LW * 1.4, ls=(0, (4, 3)), zorder=7)
    e = e if up else e[::-1]
    arrow(ax, e[-2], e[-1], BLUE, 2.8, 19, 10)
    ax.text(1.0, 3.12, "E", color=RED, weight="bold", fontsize=16, zorder=10)
    ax.text(0.98, 2.42, "B", color=BLUE, weight="bold", fontsize=16, zorder=10)
    # the skirt's and the dome's remaining outer panels
    for a, b in ((180, CUTL), (CUTR, 360)):
        poly(ax, [arc(BASE, a, b, 0), arc(SHOULDER, b, a, Z_SH)], 24, fc="#f7f9fa", ec=INK, lw=LW * 2)
        poly(ax, [arc(SHOULDER, a, b, Z_SH), arc(DOME, b, a, DECK)], 25, fc="#e6eaee", ec=INK, lw=LW * 1.8)
        for p in np.linspace(a, b, 5)[1:-1]:
            ax.plot(*zip(P(BASE, p, 0), P(SHOULDER, p, Z_SH)), c="#9aa4ad", lw=LW * 1.1, zorder=24)
    for p, s in ((CUTL, 1), (CUTR, -1)):  # wall thickness at the cut
        q = [P(BASE, p, 0), P(SHOULDER, p, Z_SH), P(SHOULDER, p, Z_SH) + (s * 0.1, 0.02), P(BASE, p, 0) + (s * 0.13, 0.03)]
        poly(ax, q, 25, fc=STEEL, ec=INK, lw=LW * 1)
    e = arc(BASE, CUTL, CUTR, 0)
    ax.plot(e[:, 0], e[:, 1], c=INK, lw=LW * 2.4, zorder=24)
    poly(ax, [dome(180), arc(0.78, 180, 214, TOP + 0.05), dome(214)[::-1], arc(DOME, 214, 180, DECK)], 26, fc="#f7f9fa", ec=INK, lw=LW * 1.8)
    return zlo, zb


def label(ax, xy, at, head, sub, c, ha):
    ax.annotate("", xy, (at[0], at[1]), zorder=39, arrowprops=dict(arrowstyle="-", color=c, lw=1.8, shrinkA=0, shrinkB=0))
    ax.add_patch(Circle(xy, 0.055, fc=c, ec="white", lw=0.8, zorder=40))
    d = 0.1 if ha == "left" else -0.1
    ax.text(at[0] + d, at[1] + 0.02, head, color=c, weight="bold", fontsize=15.5, ha=ha, va="bottom", zorder=40)
    ax.text(at[0] + d, at[1] - 0.04, sub, color=INK, fontsize=12.5, ha=ha, va="top", zorder=40, linespacing=1.3)


fig = plt.figure(figsize=(15.5, 10.4))
fig.suptitle("Cutaway of the ship: quartz plates over the whole underside", fontsize=24, weight="bold", y=0.975)
ax = fig.add_axes([0.0, 0.085, 1, 0.865])
zlo, zb = ship(ax)
OR = "#d2691e"
label(ax, (-0.36, zb), (-3.3, 7.6), "Top globe: lit to go up", "20 kW plasma ball, argon, 20 cm across\nits coil: 164 turns, with 0.84 nF", OR, "right")
label(ax, (-1.46, 4.84), (-5.0, 5.9), "Passengers", "in the shielded cabin,\nseats round the column", "#2f4a6d", "right")
label(ax, (-1.65, 2.5), (-5.4, 4.0), "E×B: up", "0 to 40 kW, average 20 kW\ndown when the globes swap", GREEN, "right")
label(ax, (-4.6, 0.9), (-6.9, 2.0), "Hull", "your drawing's shape\n12 m across here,\nsize not set yet", INK, "right")
label(ax, (0.46, TOP - 0.4), (3.0, 7.55), "Top primary: on to go down", "same as the bottom one, idle here", "#8a7a66", "left")
label(ax, (0.75, 5.5), (4.1, 6.4), "Metal sleeve and deck", "keep the fields out of the cabin\nsleeve 1.5 m across, open here", STEEL, "left")
label(ax, (0.25, 4.85), (4.9, 5.1), "Tesla coil: the secondary", "5 m tall, 50 cm across\n724 turns above the deck,\n415 below", COPPER, "left")
label(ax, (0.46, FOOT + 0.3), (6.1, 3.35), "Bottom primary: on to go up", "round the coil's foot\nturns not set yet", "#d2760f", "left")
label(ax, (0.34, zlo), (6.7, 1.85), "Bottom globe", "same as the top one\nlit to go down, off here", OR, "left")
label(ax, (3.1, -0.55), (6.6, 0.35), "Three quartz layers", "each covers the whole floor\n436 + 179 + 87 nF\nswitches S-4 to S-16", "#2c8a68", "left")
ax.set_xlim(-10.2, 10.2)
ax.set_ylim(-1.75, 8.35)
for y, t in ((0.078, "The two upper layers are cut back in front to show all three. The quartz is drawn thicker and the globes larger than to scale, with fewer turns."),
             (0.049, "Tanks, ring coil and landing gear of the original drawing are not part of this design and are left out."),
             (0.020, "With a 5 m coil, your drawing's proportions make the floor about 12 m across.")):
    fig.text(0.5, y, t, ha="center", fontsize=13, color=GREY)
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "ship_cutaway." + e), dpi=130)
plt.close(fig)

# up, down and the change-over
if len(sys.argv) > 1:
    doc = json.load(open(sys.argv[1]))
else:
    doc = json.loads(subprocess.check_output(["go", "run", ".", "-widefloor-json"], cwd=os.path.dirname(here)))
d = doc["swap"]
ms = np.array(d["Time"]) * 1e3
fig = plt.figure(figsize=(13, 14.2))
fig.suptitle("One globe lit at a time chooses the direction", fontsize=23, weight="bold", y=0.98)
for k, (up, t, u, c) in enumerate(((True, "UP", "top globe lit, bottom primary on", GREEN), (False, "DOWN", "bottom globe lit, top primary on", RED_D))):
    a = fig.add_axes([0.01 + 0.49 * k, 0.60, 0.48, 0.30])
    LW = 0.55
    ship(a, up)
    a.set_xlim(-6.2, 6.2)
    a.set_ylim(-1.7, 7.7)
    a.set_title(t, fontsize=21, weight="bold", color=c, y=1.07)
    a.text(0.5, 1.02, u, transform=a.transAxes, ha="center", fontsize=15)
a = fig.add_axes([0.1, 0.335, 0.86, 0.2])
g = lambda n: np.array(d[n]) / 1e3  # noqa: E731
for on, c in (("up", GREEN), ("down", RED_D)):
    m = np.array([q == on for q in d["State"]])
    lo, hi, me = (np.where(m, g(n), np.nan) for n in ("Lo", "Hi", "Mean"))
    a.fill_between(ms, lo, hi, color=c, alpha=0.25, lw=0)
    a.plot(ms, me, c=c, lw=3)
a.axhline(0, c=INK, lw=1)
a.set_ylabel("E×B flow, kW (up is +)", fontsize=14)
a.set_title("E×B through two change-overs", loc="left", fontsize=17, weight="bold")
b = fig.add_axes([0.1, 0.085, 0.86, 0.2], sharex=a)
b.plot(ms, g("TTop"), c="#d9822b", lw=3)
b.plot(ms, g("TBot"), c="#2a6fbb", lw=3)
b.axhline(6.013, c=GREY, lw=1.2, ls="--")
b.text(1095, 5.75, "goes out below this", color=GREY, ha="right", va="top", fontsize=13)
b.text(400, 5.0, "top globe", color="#d9822b", weight="bold", fontsize=15, va="top")
b.text(330, 7.6, "bottom globe", color="#2a6fbb", weight="bold", fontsize=15, va="top")
b.set_ylabel("temperature, thousand K", fontsize=14)
b.set_xlabel("time, ms", fontsize=14)
b.set_title("The globes' temperatures", loc="left", fontsize=17, weight="bold")
b.set_xlim(0, 1100)
b.set_ylim(0, 9)
for x in (a, b):
    x.tick_params(labelsize=13)
    x.spines[["top", "right"]].set_visible(False)
    q = [n == "lighting" for n in d["State"]]
    x.fill_between(ms, 0, 1, where=q, transform=x.get_xaxis_transform(), color="#f3e2a0", alpha=0.6, lw=0)
a.text(185, 41, "lighting\n169 ms", ha="center", va="top", fontsize=14)
a.text(622, 41, "45\nms", ha="center", va="top", fontsize=14)
fig.text(0.53, 0.02, "Yellow: igniter heating the next globe, both primaries off. The top globe is still warm the second time.", ha="center", fontsize=14, color=GREY)
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "ship_updown." + e), dpi=115)
plt.close(fig)


# the circuit
def coil(ax, x, y0, y1, n, r=0.3, c=COPPER, lw=2.4):
    t = np.linspace(0, 1, 80 * n)
    ax.plot(x + r * np.sin(2 * np.pi * n * t), y0 + (y1 - y0) * t, c=c, lw=lw)


def cap(ax, x, y, w, c1=COPPER, c2=INK):
    ax.add_patch(Rectangle((x - w / 2, y - 0.06), w, 0.12, fc=QUARTZ, ec="none"))
    ax.plot([x - w / 2, x + w / 2], [y + 0.08] * 2, c=c1, lw=3.5)
    ax.plot([x - w / 2, x + w / 2], [y - 0.08] * 2, c=c2, lw=3.5)


def end(ax, y, up, name, lit):
    """One end of the column: globe with its coil and capacitor (left) or primary (right).
    up: the return is above."""
    ret, col = (y + 1.35, y - 1.35) if up else (y - 1.35, y + 1.35)
    s = 1 if up else -1
    line((0, col), (0, col + s * 0.12))
    line((-2.75, y + s * 1.05), (-2.75, ret), (2.6, ret), (2.6, y + s * 0.42), c=INK if up else COPPER)
    # change-over switch: common contact at the coil's end
    line((-2.75, y - s * 1.05), (-2.75, col + s * 0.3), (-0.6, col + s * 0.3)); line((0.6, col + s * 0.3), (2.6, col + s * 0.3), (2.6, y - s * 0.42))
    for x in (-0.6, 0, 0.6):
        ax.add_patch(Circle((x, col + s * (0.12 if x == 0 else 0.3)), 0.07, fc="white", ec=RED, lw=2, zorder=9))
    line((0, col + s * 0.12), (-0.55 if lit else 0.55, col + s * 0.3), c=RED, lw=3.4)
    line((-3.5, y + 0.1), (-3.5, y + 1.05), (-2.0, y + 1.05), (-2.0, y + 0.8), c=INK if up else COPPER)
    line((-3.5, y - 0.1), (-3.5, y - 1.05), (-2.0, y - 1.05), (-2.0, y - 0.8))
    for h in (0.1, -0.1):
        ax.plot([-3.82, -3.18], [y + h] * 2, c=INK if h > 0 and up else COPPER, lw=3.5)
    ax.text(-3.95, y, "0.84\nnF", ha="right", va="center", fontsize=15)
    coil(ax, -2.0, y - 0.8, y + 0.8, 8, 0.55, lw=2)
    for q, c in ((0.46, "#dcebf6"), (0.37, "#ffd071" if lit else "#e4eef5"), (0.22, "#ff7a1a" if lit else "#d3e0ea")):
        ax.add_patch(Circle((-2.0, y), q, fc=c, ec=INK if q == 0.46 else "none", zorder=1.5))
    ax.text(-1.3, y, name + " globe\n164-turn coil" + ("" if lit else "\n(off here)"), va="center", fontsize=14.5)
    ax.add_patch(FancyBboxPatch((1.7, y - 0.38), 1.8, 0.76, boxstyle="round,pad=0.04", fc="#e9e4dc" if lit else "#ffc26e", ec=INK, lw=1.8, zorder=5))
    ax.text(2.6, y, "primary", ha="center", va="center", fontsize=16, weight="bold", zorder=6)
    ax.text(3.75, y, "turns\nnot set" + ("\n(off here)" if lit else ""), va="center", fontsize=14.5)


fig = plt.figure(figsize=(13, 16.2))
fig.suptitle("The whole circuit, set for up", fontsize=23, weight="bold", y=0.98)
ax = fig.add_axes([0.01, 0.015, 0.98, 0.945])
ax.axis("off")
ax.set_xlim(-6.6, 6.6)
ax.set_ylim(-1.05, 14.8)
line = lambda *p, c=COPPER, lw=2.4: ax.plot(*zip(*p), c=c, lw=lw, solid_joinstyle="round")  # noqa: E731
line((-6.1, -0.4), (-6.1, 14.4), (0, 14.4), c=INK, lw=4)
line((-6.1, -0.4), (6.1, -0.4), c=INK, lw=4)
line((0, 14.4), (0, 14.05), c=INK)
ax.text(-5.9, 9.1, "hull: the\nreturn path", fontsize=14, weight="bold", va="center")
end(ax, 12.7, True, "top", True)
end(ax, 5.35, False, "bottom", False)
line((0, 11.35), (0, 10.9)); line((0, 7.1), (0, 6.7))
coil(ax, 0, 7.1, 10.9, 26)
ax.text(1.0, 9.0, "Tesla coil (secondary)\n1,139 turns, 1,789 m of wire\n19.06 kΩ all along, 75.7 kHz\n27.6 kV and 1.45 A peak", va="center", fontsize=15)
ax.annotate("", (-1.3, 10.5), (-1.3, 7.5), arrowprops=dict(arrowstyle="-|>", color=GREEN, lw=7, mutation_scale=32))
ax.text(-1.65, 9.0, "E×B up\n20 kW\naverage", color=GREEN, weight="bold", fontsize=15, ha="right", va="center")
line((0, 4.0), (0, 3.45)); line((-4.9, 3.45), (0, 3.45))
rows = ((2.75, "top layer, 436 nF", ("S-7", "S-8", "S-9", "S-4", "S-10", "S-11", "S-12"), (1,) * 7, ("62",) * 7),
        (1.65, "middle layer, 179 nF", ("S-13", "S-5", "S-14"), (1, 2, 1), ("45", "90", "45")),
        (0.55, "bottom layer, 87 nF", ("S-15", "S-6", "S-16"), (0.15, 0.7, 0.15), ("13", "61", "13")))
line((-4.9, 3.45), (-4.9, 1.0))
line((5.6, 2.33), (5.6, -0.4), c=INK)
for y, name, sw, w, v in rows:
    n = len(sw)
    xs = np.linspace(-3.9, 3.9, n) if n == 7 else (-3.4, 0, 3.4)
    ax.plot([-4.9, xs[-1]], [y + 0.45] * 2, c=COPPER, lw=2.4)
    ax.plot([xs[0], 5.6], [y - 0.42] * 2, c=INK, lw=2.4)
    for i, x in enumerate(xs):
        ww = 0.8 if n == 7 else (2.6 if i == 1 else 1.3)
        line((x, y + 0.45), (x, y + 0.08))
        cap(ax, x, y, ww)
        line((x, y - 0.08), (x, y - 0.16), c=INK); line((x, y - 0.36), (x, y - 0.42), c=INK)
        line((x, y - 0.36), (x + 0.17, y - 0.17), c=RED, lw=2.6)
        ax.text(x + 0.25, y - 0.27, sw[i], fontsize=12.5, va="center", color=RED)
        ax.text(x + 0.08, y + 0.25, v[i], fontsize=12, va="center", color="#2c6e55")
ax.text(-5.95, -0.75, "Quartz layers, values in nF: top 436, middle 179, bottom 87, together 702 nF. Switches drawn open.", fontsize=14)
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "ship_circuit." + e), dpi=110)
plt.close(fig)

# tuning by the switches, before and after
fig, ax = plt.subplots(2, 1, figsize=(11, 10.5), sharex=True)
fig.suptitle("The wide plates leave the switches almost nothing to tune", fontsize=20, weight="bold", y=0.975)
fig.subplots_adjust(left=0.09, right=0.97, top=0.87, bottom=0.08, hspace=0.3)
for a, key, t in ((ax[0], "old", "Before: 1, 2 and 3 m² round the foot, 9.65 nF"), (ax[1], "wide", "Now: each layer over the whole floor, 702 nF")):
    a.set_title(t, loc="left", fontsize=16, weight="bold")
    m = doc[key]
    for k, c, name in (("all", "#2a6fbb", "all closed"), ("bottom", "#d9822b", "bottom layer only"), ("s7", GREEN, "S-7 alone"), ("s15", "#7a4fa3", "S-15 alone"), ("globe", INK, "")):
        f, v = np.array(m[k]["F"]), np.array(m[k]["Top"])
        x = 100 * (f / m["f0"] - 1)
        a.plot(x, v, c=c, lw=2.2)
        i = int(np.argmax(v))
        if key == "old" and name:
            a.text(x[i], v[i] + 6, name, color=c, weight="bold", fontsize=13, ha="center" if k != "all" else "right")
    a.set_ylim(0, 300)
    a.set_ylabel("volts at the top per volt\nfrom the primary", fontsize=13)
    a.spines[["top", "right"]].set_visible(False)
ax[1].text(12, 32, "black line at the bottom: a globe lit, no peak to tune", fontsize=13, color=INK, ha="center")
ax[1].text(1.6, 225, "all four settings,\nabout 0.5 % apart at most", fontsize=14, weight="bold", color="#7a4fa3")
ax[1].set_xlabel("frequency above the coil's own, %", fontsize=14)
ax[1].set_xlim(-2, 22)
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "ship_tuning." + e), dpi=115)
plt.close(fig)
