# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The whole craft, cut open and to scale, with its parts list.

    python examples/pais_cavity/viz/craft_diagram.py [craft.json]
"""
import json
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, Ellipse, Polygon, Rectangle  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) > 1:
    d = json.load(open(sys.argv[1]))
else:
    d = json.loads(subprocess.check_output(["go", "run", ".", "-craft-json"], cwd=os.path.dirname(here)))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "svg.hashsalt": "k"})
INK, CU, CP, GREEN, BLUE, GREY, RED, STEEL = "#222222", "#b87333", "#8e3b9e", "#1b8a4a", "#2a6fbb", "#777777", "#c0392b", "#5d6d7e"
P, q, S, B, K = d["Primary"], d["Drive"], d["Secondary"], d["Ball"], d["Pick"]
s, coil = K["S"], K["Coil"]
half = s["Diameter"] / 2
FOOT, DECK = 0.5, 3.0

fig = plt.figure(figsize=(21, 15.6))
fig.suptitle("The whole craft, cut open", fontsize=26, weight="bold", y=0.982)
ax = fig.add_axes([0.01, 0.245, 0.66, 0.7])
ax.set_xlim(-5.6, 5.6)
ax.set_ylim(-0.95, 6.9)
ax.set_aspect("equal")
ax.axis("off")

# pad
ax.add_patch(Rectangle((-5.0, -0.17), 10.0, 0.07, fc="#c9d2d9", ec=INK, lw=1))
ax.add_patch(Rectangle((-5.4, -0.32), 10.8, 0.15, fc="#e9e4da", ec="none"))
# skirt with fans
for g in (-1, 1):
    ax.add_patch(Polygon([(g * 2, 2.6), (g * half, 1.75), (g * half, 0.75), (g * 2.0, 0.75)], fc="#eef1f3", ec=INK, lw=2, zorder=2))
    m = (2.05 + half) / 2
    r = K["FanWide"] / 2
    ax.add_patch(Rectangle((g * m - r, 0.75), 2 * r, 1.0, fc="white", ec=STEEL, lw=2, zorder=3))
    for u in (-1, 1):
        ax.add_patch(Ellipse((g * m + u * r * 0.48, 1.3), r * 0.84, 0.13, fc=BLUE, ec=INK, lw=1, zorder=4))
    ax.add_patch(Rectangle((g * m - 0.12, 1.02), 0.24, 0.5, fc="#a9b8c4", ec=INK, lw=1, zorder=5))
    for u in (-0.55, 0.55):
        ax.annotate("", (g * m + u, 0.2), (g * m + u, 0.92), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=3, mutation_scale=20), zorder=6)
        ax.annotate("", (g * m + u, 1.7), (g * m + u, 2.3 if u * g < 0 else 2.12), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=2, mutation_scale=15), zorder=6)
# hull
hull = [(2, 0), (2, 3.2), (1.93, 4.1), (1.55, 5.1), (0.8, 5.85), (0, 6.08)]
ax.add_patch(Polygon(hull + [(-x, y) for x, y in hull[::-1]], fc="#fbfbfc", ec=INK, lw=3, zorder=7))
# cabin
for g in (-1, 1):
    ax.add_patch(Polygon([(g * 0.75, DECK), (g * 1.97, DECK), (g * 1.97, 3.2), (g * 1.9, 4.08), (g * 1.52, 5.06), (g * 0.8, 5.79), (g * 0.75, 5.8)], fc="#fdf3d0", ec="none", zorder=8))
    ax.add_patch(Polygon([(g * 1.9, 3.75), (g * 1.97, 3.75), (g * 1.93, 4.1), (g * 1.72, 4.66), (g * 1.66, 4.6), (g * 1.86, 4.08)], fc="#9fd0ee", ec=BLUE, lw=1, zorder=9))
    ax.plot([g * 1.98, g * 0.75, g * 0.75], [DECK, DECK, 5.82], c=STEEL, lw=5, zorder=10, solid_joinstyle="miter")
    # passenger, 1.75 m tall, seated facing the window, back to the column
    x0 = g * 1.0
    ax.plot([x0 - g * 0.12, x0 - g * 0.05, x0 + g * 0.42], [4.35, 3.42, 3.42], c="#8a949c", lw=8, zorder=11, solid_capstyle="round")
    ax.plot([x0 + g * 0.15, x0 + g * 0.15], [3.4, 3.03], c="#8a949c", lw=6, zorder=11)
    ax.plot([x0 + g * 0.06, x0 + g * 0.04], [3.55, 4.05], c="#34506b", lw=17, zorder=12, solid_capstyle="round")
    ax.plot([x0 + g * 0.1, x0 + g * 0.52, x0 + g * 0.56], [3.55, 3.55, 3.12], c="#34506b", lw=9, zorder=12, solid_capstyle="round", solid_joinstyle="round")
    ax.plot([x0 + g * 0.56, x0 + g * 0.7], [3.07, 3.07], c=INK, lw=6, zorder=12, solid_capstyle="round")
    ax.plot([x0 + g * 0.08, x0 + g * 0.3, x0 + g * 0.55], [4.02, 3.8, 3.86], c="#34506b", lw=6, zorder=13, solid_capstyle="round")
    ax.add_patch(Circle((x0 + g * 0.09, 4.42), 0.12, fc="#e2b48c", ec=INK, lw=1, zorder=13))
# plates and quartz
for k, (lay, c) in enumerate(zip(d["Layers"], ("#bfe3ee", "#8fcbdf", "#5fb0cb"))):
    r0 = (0.3, 0.78, 1.28)[k]
    r1 = np.sqrt(r0 ** 2 + lay["Area"] / np.pi)
    for g in (-1, 1):
        ax.add_patch(Rectangle((min(g * r0, g * r1), 0.4), r1 - r0 - 0.03, max(lay["Thick"], 0.02), fc=c, ec=INK, lw=0.9, zorder=11))
ax.plot([-1.62, 1.62], [0.475, 0.475], c=CU, lw=2, zorder=11)
ax.add_patch(Rectangle((-1.95, 0.32), 3.9, 0.035, fc=STEEL, ec="none", zorder=11))
# pad coil
for g in (-1, 1):
    a0, a1 = coil["R"] - coil["Width"] / 2, coil["R"] + coil["Width"] / 2
    ax.add_patch(Rectangle((min(g * a0, g * a1), 0.02), a1 - a0, 0.07, fc=RED, ec=INK, lw=1, zorder=12))
    # batteries
    for j in range(3):
        for i in range(2):
            ax.add_patch(Rectangle((g * 1.36 - 0.52 + 0.53 * i, 0.68 + 0.42 * j), 0.5, 0.38, fc="#dfe9d6", ec="#6b8f4e", lw=1.3, zorder=11))
    ax.text(g * 1.36, 1.29, "battery", ha="center", va="center", fontsize=12, color="#486a2e", weight="bold", zorder=12)
    ax.add_patch(Rectangle((g * 1.36 - 0.52, 2.15), 1.03, 0.6, fc="#e3eef8" if g > 0 else "#f3e4f6", ec=INK, lw=1, zorder=11))
ax.text(1.36, 2.45, "cooling\nwater", ha="center", va="center", fontsize=11.5, zorder=12)
ax.text(-1.36, 2.45, "inverters,\ncapacitors", ha="center", va="center", fontsize=11.5, zorder=12)
# secondary
for z0, z1, n in ((FOOT, DECK, 34), (DECK, FOOT + S["Len"], 49)):
    z = np.linspace(z0, z1, 4000)
    ax.plot(S["A"] * np.sin(2 * np.pi * n * (z - z0) / (z1 - z0)), z, c=CU, lw=1.0, zorder=12)
for zz in np.linspace(FOOT + P["Bottom"], FOOT + P["Bottom"] + P["Len"], int(P["Turns"])):
    for g in (-1, 1):
        ax.add_patch(Circle((g * (P["R"] + 0.03), zz), 0.028, fc=CP, ec=INK, lw=0.6, zorder=13))
# ball
zb = 5.72
ax.add_patch(Circle((0, zb), 0.12, fc="white", ec="#5b7fa6", lw=1.5, zorder=13))
ax.add_patch(Circle((0, zb), 0.095, fc="#ff9d3c", ec="#d9822b", lw=1, zorder=14))
for zz in np.linspace(zb - 0.1, zb + 0.1, 6):
    for g in (-1, 1):
        ax.add_patch(Circle((g * 0.145, zz), 0.014, fc=CU, ec=INK, lw=0.4, zorder=14))
for zz in (2.15, 4.2):
    ax.annotate("", (0.52, zz + 0.62), (0.52, zz - 0.12), arrowprops=dict(arrowstyle="-|>", color=GREEN, lw=6, mutation_scale=26), zorder=14)
# person outside
xo = -5.0
ax.add_patch(Circle((xo, 1.53), 0.12, fc="#e2b48c", ec=INK, lw=1, zorder=9))
ax.plot([xo, xo], [1.3, 0.8], c="#34506b", lw=16, solid_capstyle="round", zorder=9)
ax.plot([xo - 0.06, xo - 0.08], [0.75, -0.05], c="#34506b", lw=7, zorder=9)
ax.plot([xo + 0.06, xo + 0.08], [0.75, -0.05], c="#34506b", lw=7, zorder=9)
ax.text(xo, 1.76, "1.75 m", ha="center", fontsize=12)


def dim(x0, y0, x1, y1, t, tx, ty, rot=0, **k):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.4, shrinkA=0, shrinkB=0), zorder=20)
    ax.text(tx, ty, t, fontsize=13, weight="bold", ha="center", va="center", rotation=rot, zorder=21, bbox=dict(fc="white", ec="none", pad=1.5), **k)


dim(-half, -0.52, half, -0.52, f"{s['Diameter']:.1f} m", 0, -0.52)
dim(-2, 6.5, 2, 6.5, "4.0 m", 0, 6.5)
for g in (-1, 1):
    ax.plot([g * 2, g * 2], [3.3, 6.6], c=GREY, lw=0.8, ls=":")
    ax.plot([g * half, g * half], [0.7, -0.6], c=GREY, lw=0.8, ls=":")
dim(5.15, 0, 5.15, 6.08, "6.1 m", 5.15, 4.9)
ax.plot([0.2, 5.25], [6.09, 6.09], c=GREY, lw=0.8, ls=":")
ax.plot([half, 5.25], [0, 0], c=GREY, lw=0.8, ls=":")


def note(t, x, y, px, py, c, ha):
    ax.plot([x + (0.05 if ha == "right" else -0.05), px], [y, py], c=c, lw=1.4, zorder=19)
    ax.add_patch(Circle((px, py), 0.035, fc=c, ec="white", lw=0.6, zorder=20))
    ax.text(x, y, t, fontsize=13.5, color=c, weight="bold", ha=ha, va="center", zorder=21)


note("20 kW plasma ball\nwith its coil", -2.2, 5.85, -0.15, zb, "#c4701c", "right")
note("metal sleeve\nand deck (shield)", -2.45, 5.0, -0.75, 4.9, STEEL, "right")
note("secondary coil", -2.45, 4.25, -0.25, 4.75, CU, "right")
ax.plot([-2.6, -2.25, -0.33], [2.75, 2.03, 2.03], c=CP, lw=1.4, zorder=19)
ax.plot([-0.33, -0.33], [2.03, 1.9], c=CP, lw=1.4, zorder=19)
ax.text(-2.65, 2.85, "primary coil", fontsize=13.5, color=CP, weight="bold", ha="right", va="center")
note("four passengers\n(two more in front\nand behind)", 2.3, 4.55, 1.35, 4.2, "#34506b", "left")
note("E×B up", 2.3, 3.55, 0.55, 2.6, GREEN, "left")
note("ducted fans", 3.0, 2.75, 3.0, 1.38, BLUE, "left")
note("floating coil", 1.5, -0.76, 1.0, 0.055, RED, "left")
note("quartz capacitor floor", -1.75, -0.76, -1.4, 0.425, "#27809c", "right")
ax.text(3.35, -0.76, "aluminium pad, 10 cm below", fontsize=13, color=STEEL, va="center")

# parts list
tb = fig.add_axes([0.675, 0.245, 0.315, 0.7])
tb.set_xlim(0, 1)
tb.set_ylim(0, 1)
tb.axis("off")
kv = lambda x: f"{x / 1e3:.1f} kV"  # noqa: E731
L = d["Layers"]
rows = [
    ("Primary coil", CP, [
        ("turns", f"{P['Turns']:.0f}"), ("diameter × height", f"{200 * P['R']:.0f} cm × {P['Len']:.2f} m"), ("copper tube", f"{P['Tube'] * 1e3:.0f} mm"),
        ("series capacitor", f"{q['Cp'] * 1e9:.1f} nF, {kv(q['VCap'])}"), ("supply", f"{q['VSource']:.0f} V, {q['Ip']:.0f} A peak, {S['Freq'] / 1e3:.1f} kHz")]),
    ("Secondary coil", CU, [
        ("turns", f"{S['Turns']:,.0f}"), ("below / above the deck", f"{S['Below'] * 2.5:.0f} / {S['Turns'] - S['Below'] * 2.5:.0f}"),
        ("diameter × height", f"{200 * S['A']:.0f} cm × {S['Len']:.0f} m"), ("top / bottom", f"{kv(q['VTop'])} / {q['VFoot']:.0f} V, {q['ISec']:.1f} A")]),
    ("Quartz capacitor floor", "#27809c", [
        (f"{x['Area']:.0f} m², {x['Thick'] * 1e3:.0f} mm thick", f"{x['C'] * 1e9:.2f} nF") for x in L] + [("all three together", f"{S['CFoot'] * 1e9:.2f} nF")]),
    ("Plasma ball", "#c4701c", [
        ("ball / bulb", "20 / 24 cm"), ("coil", f"{B['Turns']:.0f} turns, {200 * B['R']:.0f} cm × {100 * B['Len']:.0f} cm"), ("capacitor across it", f"{B['C'] * 1e9:.3f} nF, {kv(q['VTop'])}")]),
    ("Floating coil", RED, [
        ("turns", f"{s['Turns']:.0f}, aluminium"), ("mean diameter × width", f"{2 * coil['R']:.2f} m × {coil['Width'] * 100:.0f} cm"),
        ("current", f"{s['Amps']:,.0f} A, {coil['F']:.0f} Hz"), ("series capacitor", f"{s['C'] * 1e3:.2f} mF, {kv(s['VCap'])}")]),
    ("Flying", BLUE, [
        ("fans", f"{s['Fans']}, {K['FanWide'] * 0.92:.2f} m across"), ("battery", f"{K['Battery']:,.0f} kg, 800 V")]),
]
y = 0.985
for t, c, rr in rows:
    tb.text(0, y, t, fontsize=16, weight="bold", color=c, va="center")
    tb.plot([0, 1], [y - 0.017, y - 0.017], c=c, lw=1.5)
    y -= 0.036
    for a, b in rr:
        tb.text(0.02, y, a, fontsize=13.5, va="center")
        tb.text(1, y, b, fontsize=13.5, va="center", ha="right", weight="bold")
        y -= 0.0268
    y -= 0.0165

# what lifts it
bx = fig.add_axes([0.03, 0.03, 0.94, 0.185])
bx.set_xlim(0, 3)
bx.set_ylim(0, 1)
bx.axis("off")
ion = d["Own"][-1]["Force"]
W = s["Mass"] * 9.80665
cards = [
    ("E×B column alone", GREEN, "0 kg of lift", ["It pushes inside the hull,", "so up and down cancel", f"over each cycle (craft: {s['Mass'] / 1e3:.1f} t)."]),
    ("Float 10 cm over the pad", RED, f"{s['PadPower'] / 1e3:.0f} kW", ["The coil pushes on the pad.", f"{s['FloatMin']:.0f} min on the battery,", "10 min on the cooling water."]),
    ("Fly up", BLUE, f"{s['FanPower'] / 1e6:.1f} MW", [f"{s['Fans']} fans push air down.", f"{s['FlyMin']:.0f} min on the battery,", "less while climbing."]),
]
for k, (t, c, big, ls) in enumerate(cards):
    x = k + 0.02
    bx.add_patch(Rectangle((x, 0.02), 0.95, 0.96, fc="#fafafa", ec=c, lw=2.5))
    bx.text(x + 0.03, 0.82, t, fontsize=17, weight="bold", color=c, va="center")
    bx.text(x + 0.03, 0.38, big, fontsize=27, weight="bold", va="center")
    for j, l in enumerate(ls):
        bx.text(x + 0.485, 0.62 - 0.2 * j, l, fontsize=13.5, va="center")
for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "craft_diagram." + e), dpi=110, metadata={"Date": None} if e == "svg" else None)
