# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The ship built round the flux squeeze (flux_ship) and one shot of it
(flux_ship_shot), and the studied variant with the tube inside the Tesla coil
(flux_ship_column). The hull, coil, globes and cabin are drawn as in
examples/pais_cavity/viz/ship_cutaway.py; the squeeze tube is new.
   go run ./examples/flux_squeeze_ship -csv DIR; python3 flux_ship.py DIR"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, Ellipse, Polygon, Rectangle  # noqa: E402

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


OR, TUBE = "#d2691e", "#6a3fb0"
fig = plt.figure(figsize=(15.5, 11.6))
fig.suptitle("A ship built round the flux squeeze", fontsize=24, weight="bold", y=0.98)
ax = fig.add_axes([0.0, 0.2, 1, 0.76])
zlo, zb = ship(ax)
# the squeeze tube on the floor, its bank beside it (enlarged about 4 times)
ax.plot([2.0, 2.0, 0.47], [1.6, FOOT + 0.3, FOOT + 0.3], c=TUBE, lw=3, zorder=22)
ax.plot([2.2, 2.62], [0.6, 0.6], c=INK, lw=3, zorder=21)
ax.add_patch(Rectangle((1.84, 0.55), 0.32, 1.0, fc="#efe7fb", ec=TUBE, lw=2.4, zorder=22))
ax.add_patch(Ellipse((2.0, 1.55), 0.32, 0.1, fc="#ffb27a", ec=TUBE, lw=2.4, zorder=23))
ax.add_patch(Ellipse((2.0, 0.55), 0.32, 0.1, fc="#efe7fb", ec=TUBE, lw=2.4, zorder=22))
ax.add_patch(Rectangle((2.6, 0.35), 0.75, 0.6, fc="#5d6d7e", ec=INK, lw=1.8, zorder=22))
label(ax, (-0.36, zb), (-3.3, 7.6), "Top globe", "dark for the megavolt ring\nlit for one-way flow up", OR, "right")
label(ax, (-1.46, 4.84), (-5.0, 5.9), "Passengers", "in the shielded cabin, as now", "#2f4a6d", "right")
label(ax, (-1.65, 2.5), (-5.4, 4.2), "E×B: up", "with the top globe lit:\n71 J a shot, 2.5 MW for an instant,\n1.2 kW on average", GREEN, "right")
label(ax, (-4.6, 0.9), (-6.9, 2.0), "Hull, floor, globes", "unchanged", INK, "right")
label(ax, (0.46, TOP - 0.4), (3.0, 7.55), "Top primary", "takes the pulse to send the flow down", "#8a7a66", "left")
label(ax, (0.25, 5.3), (4.4, 6.1), "Tesla coil", "rings to 1.36 MV in 30 µs a shot\nneeds dry gas at 10 bar in the sleeve", COPPER, "left")
label(ax, (0.46, FOOT + 0.3), (5.4, 4.2), "Bottom primary", "4 turns, 0.237 µF\ntakes the pulse", "#d2760f", "left")
label(ax, (2.1, 1.3), (6.1, 2.75), "New: squeeze tube", "6.5 cm across, 25 cm long\npickup coil inside, 14 turns", TUBE, "left")
label(ax, (3.2, 0.65), (6.7, 1.3), "New: capacitor bank", "1.1 kJ at 40 kV, charged\nby the 20 kW supply,\n17 shots a second", STEEL, "left")
ax.set_xlim(-10.2, 10.2)
ax.set_ylim(-1.75, 8.35)

# the tube from above, before and after
d = {}
with open(os.path.join(sys.argv[1], "flux_ship.csv")) as f:
    for r in csv.DictReader(f):
        d.setdefault(r["run"], []).append(r)
tube = d["tube"]
for x, p, t in ((0.12, tube[0], "Before the spark"), (0.39, max(tube, key=lambda q: float(q["B_T"])), "Squeezed")):
    a = fig.add_axes([x - 0.065, 0.045, 0.13, 0.155])
    a.set_xlim(-37, 37)
    a.set_ylim(-37, 37)
    a.set_aspect("equal")
    a.axis("off")
    R, B = float(p["R_mm"]), float(p["B_T"])
    a.add_patch(Circle((0, 0), 34.5, fc="white", ec=STEEL, lw=3))
    a.add_patch(Circle((0, 0), R, ec="#eb6834", lw=4))
    a.patches[-1].set_facecolor((0.12, 0.37, 0.68, 0.18 if B < 1 else 0.95))
    a.add_patch(Circle((0, 0), 6.2, fc="white", ec=COPPER, lw=3))
    fig.text(x + 0.062, 0.135, t, fontsize=14, weight="bold")
    fig.text(x + 0.062, 0.095, f"field {B:.2g} T\nplasma {2 * R:.0f} mm across", fontsize=12.5, va="center")
fig.text(0.66, 0.125, "The tube from above. Blue: trapped field. Orange: plasma.\nCopper: the pickup coil. The squeeze takes 0.75 µs.\nThe tube is drawn 4 times larger than to scale in the ship.\nAll new sizes chosen by Claude.", fontsize=12.5, va="center", color=GREY)
fig.savefig(os.path.join(here, "flux_ship.png"), dpi=130)
plt.close(fig)

# one shot
GRID = "#e1e0d9"
fig = plt.figure(figsize=(12.5, 9.6))
fig.suptitle("One shot: where the energy goes, and what the coil does", fontsize=20, weight="bold", x=0.06, ha="left", y=0.97)
a = fig.add_axes([0.38, 0.53, 0.55, 0.34])
rows = (("left in the bank circuit", 474), ("heat in the plasma", 427), ("other (field, motion, gas)", 1145 - 474 - 427 - 20 - 78), ("pickup coil, to the Tesla coil", 78), ("heat in the leads", 20))
for i, (n, v) in enumerate(rows):
    a.barh(-i, v, height=0.5, color="#1baf7a" if "pickup" in n else "#2a78d6")
    a.text(-8, -i, n, ha="right", va="center", fontsize=13)
    a.text(v + 7, -i, f"{v:.0f} J", va="center", fontsize=13)
a.set_xlim(0, 560)
a.axis("off")
a.set_title("1,145 J spent a shot, of it 65 J to make the starting field", loc="left", x=-0.56, fontsize=14, weight="bold")
a = fig.add_axes([0.09, 0.085, 0.86, 0.34])
for k, c, n in (("dark", "#2a78d6", "globe dark: rings to 1.36 MV"), ("lit", "#eb6834", "globe lit: 0.22 MV, all of it goes up once")):
    q = sorted(((float(r["t_us"]), float(r["top_kV"]) / 1e3) for r in d[k]))
    q = [p for p in q if p[0] <= 200]
    a.plot(*zip(*q), c=c, lw=2, label=n, zorder=3 if k == "lit" else 2)
a.set_xlim(0, 200)
a.set_ylim(-1.5, 2.0)
a.grid(axis="y", color=GRID, lw=0.8)
a.legend(loc="upper right", frameon=False, ncol=2, fontsize=12.5)
a.set_xlabel("time after the pickup's capacitor fires into the primary, µs")
a.set_title("Voltage at the top of the Tesla coil, MV", loc="left", fontsize=14, weight="bold")
a.spines[["top", "right", "left"]].set_visible(False)
fig.savefig(os.path.join(here, "flux_ship_shot.png"), dpi=130)
plt.close(fig)

# the studied variant: a 5 m helium tube inside the coil, 20 Marx generators in
# oil round it (numbers from run_output_column.txt)
OIL = "#e9c46a"
fig = plt.figure(figsize=(15.5, 12.2))
fig.suptitle("Studied variant: helium tube inside the Tesla coil, 20 Marx generators in oil", fontsize=22, weight="bold", y=0.98)
ax = fig.add_axes([0.0, 0.235, 1, 0.73])
zlo, zb = ship(ax)
CAN_R, CAN_LO = 0.7, FOOT + 0.32
FRONT = (226, 314)  # cans left out in front so that the coil shows
for k in sorted(range(20), key=lambda k: -np.sin(np.radians(18 * k + 9))):
    phi = 18 * k + 9
    x, y = P(CAN_R, phi, CAN_LO)
    zz = 7 if np.sin(np.radians(phi)) > 0 else 10.5
    if FRONT[0] < phi < FRONT[1]:
        ax.add_patch(Ellipse((x, y), 0.2, 0.2 * K, fc="none", ec=INK, lw=1.2, ls=(0, (2, 2)), zorder=10.6))
        continue
    ax.add_patch(Rectangle((x - 0.1, y), 0.2, 2.0, fc=OIL, ec=INK, lw=1.1, zorder=zz))
    ax.add_patch(Ellipse((x, y), 0.2, 0.2 * K, fc=OIL, ec=INK, lw=1.1, zorder=zz - 0.01))
    ax.add_patch(Ellipse((x, y + 2.0), 0.2, 0.2 * K, fc="#f6e3ac", ec=INK, lw=1.1, zorder=zz + 0.01))
for a, b, zz in ((FOOT, DECK, 8.4), (DECK, TOP - 0.02, 18.4)):
    ax.add_patch(Rectangle((-0.052, a), 0.105, b - a, fc="#cdb8f0", ec=TUBE, lw=1.6, zorder=zz))
label(ax, (-0.36, zb), (-3.3, 7.6), "Top globe", "lit for one-way flow up", OR, "right")
label(ax, (-1.46, 4.84), (-5.0, 5.9), "Passengers", "in the shielded cabin, as now", "#2f4a6d", "right")
label(ax, (-1.65, 2.5), (-5.4, 4.2), "E×B: up", "with the top globe lit:\n1.8 kJ a shot, 0.87 shots a second,\n1.6 kW on average", GREEN, "right")
label(ax, (-4.6, 0.9), (-6.9, 2.0), "Hull, floor, globes", "unchanged", INK, "right")
label(ax, (0.0, TOP - 0.15), (3.0, 7.55), "New: insulated top end", "the tube must not touch the coil's top,\nor its plasma shorts the coil", RED, "left")
label(ax, (0.04, 5.3), (4.4, 6.0), "New: helium tube", "5 m tall, 6.5 cm across, on the coil's axis\npickup coil inside, held at the foot's voltage", TUBE, "left")
label(ax, (0.25, 4.6), (5.0, 4.75), "Tesla coil", "75.7 to 53 kHz with the tube inside;\n0.79 MV at the top with the globe lit", COPPER, "left")
label(ax, (0.79, 2.15), (5.4, 3.35), "New: 20 Marx generators", "one per oil can, 20 cm × 2 m, in sealed oil\n20 stages × 40 kV = 800 kV, 1,080 J", "#a07a10", "left")
label(ax, (0.46, FOOT + 0.15), (6.1, 2.0), "Bottom primary", "4 turns, takes the pulse", "#d2760f", "left")
ax.set_xlim(-10.2, 10.2)
ax.set_ylim(-1.75, 8.35)
# plan of the core
a = fig.add_axes([0.05, 0.02, 0.24, 0.235])
a.set_aspect("equal")
a.axis("off")
a.set_xlim(-0.95, 0.95)
a.set_ylim(-0.95, 0.95)
for k in range(20):
    a.add_patch(Circle(P(1, 18 * k + 9, 0) * (CAN_R, CAN_R / K), 0.1, fc=OIL, ec=INK, lw=1.2))
    a.add_patch(Circle(P(1, 18 * k + 9, 0) * (CAN_R, CAN_R / K), 0.04, fc=STEEL, ec="none"))
a.add_patch(Circle((0, 0), 0.475, fc="none", ec="#ee8a10", lw=3))
a.add_patch(Circle((0, 0), 0.25, fc="none", ec=COPPER, lw=3.5))
a.add_patch(Circle((0, 0), 0.0525, fc="#cdb8f0", ec=TUBE, lw=1.6))
fig.text(0.30, 0.135, "The core from above, to scale", fontsize=14, weight="bold", va="bottom")
fig.text(0.30, 0.125, "Yellow: oil cans, 0.7 m from the axis,\neach holding one 20-stage Marx generator.\nOrange: primary. Copper: Tesla coil.\nPurple: helium tube.", fontsize=12.5, va="top")
fig.text(0.60, 0.215, "One shot of all 20, 21.6 kJ of bank energy", fontsize=14, weight="bold")
for i, (n, v, c) in enumerate((("pickup coil, 20 together", 2059, "#1baf7a"), ("pickup coil, one Marx for all", 1566, "#2a78d6"), ("if the plasma breaks up early", 133, RED))):
    y = 0.175 - 0.034 * i
    fig.text(0.765, y, n, fontsize=12.5, ha="right", va="center")
    fig.patches.append(Rectangle((0.775, y - 0.0095), 0.13 * v / 2059, 0.019, transform=fig.transFigure, fc=c))
    fig.text(0.78 + 0.13 * v / 2059, y, f"{v:,} J", fontsize=12.5, va="center")
fig.text(0.60, 0.048, "It does not push the ship. The front cans are left out of the ship's picture.\nThe tube's place, helium and the 20 Marx generators: FDA.\nSizes and energies: Claude.", fontsize=12, va="center", color=GREY)
fig.savefig(os.path.join(here, "flux_ship_column.png"), dpi=130)
