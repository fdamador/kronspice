# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figures and animations of flat_bifilar_exh.

go run ./examples/flat_bifilar_exh -data examples/flat_bifilar_exh/viz/data -frames DIR
python examples/flat_bifilar_exh/viz/plot.py [DIR]     (DIR: also the GIFs)
"""
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.animation import FuncAnimation, PillowWriter  # noqa: E402
from common import BLUE, CMAP, GREY, HERE, INK, MID, ORANGE, RIM, RIN, load, maps, save  # noqa: E402


def khz(ax, lo=1, hi=300):
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    t = [v for v in (1, 2, 5, 10, 20, 50, 100, 200) if lo <= v <= hi]
    ax.set_xticks(t, [str(v) for v in t])
    ax.minorticks_off()
    ax.set_xlabel("frequency [kHz]")


def coil():
    fig = plt.figure(figsize=(12, 5.6))
    ax = fig.add_axes([0.02, 0.05, 0.44, 0.86])
    ax.set_aspect("equal")
    ax.axis("off")
    n = 9  # drawn with a tenth of the turns
    for s, col in ((0, BLUE), (1, ORANGE)):
        th = np.linspace(0, 2 * math.pi * n / 2, 1500)
        step = (RIM - RIN) / (n / 2 + 0.5)
        r = RIN + step * (th / (2 * math.pi) + s / 2)
        ax.plot(r * np.cos(th), r * np.sin(th), color=col, lw=2)
        if s == 0:
            end = (r[-1] * math.cos(th[-1]), r[-1] * math.sin(th[-1]))
            a = (r[0], 0)
        else:
            b, free = (r[0], 0), (r[-1] * math.cos(th[-1]), r[-1] * math.sin(th[-1]))
    ax.plot([end[0], b[0]], [end[1] - 0.0, b[1] - 0.0], color=INK, lw=1.2, ls="--")
    ax.plot(*a, "o", color=INK)
    ax.plot(*free, "o", mfc="white", color=INK)
    ax.annotate("source", a, xytext=(-0.2, 0.75), ha="center", arrowprops=dict(arrowstyle="-", color=GREY))
    ax.annotate("free end,\nhigh voltage", free, xytext=(-5.4, -5.3), ha="center", arrowprops=dict(arrowstyle="-", color=GREY))
    ax.set(xlim=(-6.3, 5.6), ylim=(-6.1, 5.4))
    ax.set_title("Strand 1 (blue) runs out, a lead brings it back,\nstrand 2 (orange) runs out between its turns", fontsize=11)
    ax = fig.add_axes([0.54, 0.13, 0.44, 0.75])
    r = np.linspace(RIN, RIM, 90)
    for sgn in (1, -1):
        ax.scatter(sgn * r[::2], np.zeros(45), s=5, color=BLUE)
        ax.scatter(sgn * r[1::2], np.zeros(45), s=5, color=ORANGE)
    ax.axhline(-3, color=INK, lw=3)
    ax.plot([0, 0, RIN], [-3, 0, 0], color=INK, lw=1.2)
    ax.annotate("", (-5, 0.8), (5, 0.8), arrowprops=dict(arrowstyle="<->", color=GREY))
    ax.text(0, 1.0, "10 m", ha="center")
    ax.annotate("", (3, -3), (3, -0.1), arrowprops=dict(arrowstyle="<->", color=GREY))
    ax.text(3.15, -1.6, "3 m")
    ax.text(0.15, -1.6, "feed, 50 Ω source")
    ax.text(-5.9, -2.8, "ground plane")
    ax.text(0, 2.0, "90 turns of 10 AWG, 50 mm apart, 1,569 m", ha="center")
    ax.set(xlim=(-6, 6), ylim=(-3.4, 3), aspect="equal", title="Side view")
    ax.axis("off")
    ax.title.set_visible(True)
    fig.savefig(os.path.join(HERE, "coil.png"), dpi=140)
    plt.close(fig)


def step1():
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.4))
    s = {k: load("sweep_" + k) for k in ("bifilar_centre", "bifilar_rim", "ordinary_centre", "ordinary_rim")}
    for a, k, t in ((ax[0][0], "centre", "Driven at the centre"), (ax[0][1], "rim", "Driven at the rim")):
        for w, c in (("bifilar", BLUE), ("ordinary", ORANGE)):
            d = s[f"{w}_{k}"]
            a.plot(d["f"] / 1e3, d["rmag"], color=c, lw=2, label=w)
        a.axhline(MID, color=GREY, lw=1.2, ls="--")
        a.text(290, MID - 0.03, "middle of the winding", color=GREY, ha="right", va="top")
        khz(a)
        a.set(title=t + ": radius holding half the magnetic energy", ylabel="radius [m]", ylim=(2, 4.4))
        a.legend(loc="upper left" if k == "centre" else "lower left")
    ax[0][0].annotate("14.4 kHz", (14.4, MID), xytext=(6, 3.2), color=INK, arrowprops=dict(arrowstyle="-", color=GREY))
    ax[0][0].annotate("46.5 kHz", (46.5, MID), xytext=(60, 2.35), color=INK, arrowprops=dict(arrowstyle="-", color=GREY))
    a = ax[1][0]
    d = s["bifilar_centre"]
    for y, c, l in (("rel", ORANGE, "electric"), ("rtot", INK, "all"), ("rmag", BLUE, "magnetic")):
        a.plot(d["f"] / 1e3, d[y], color=c, lw=2, label=l)
    khz(a)
    a.set(title="Bifilar, centre drive: half-energy radius by kind", ylabel="radius [m]", ylim=(2, 5.2))
    a.legend(loc="lower left", bbox_to_anchor=(0, 0.22))
    a = ax[1][1]
    a.plot(d["f"] / 1e3, 400 * d["pmid"] * 100, color=BLUE, lw=2, label="far end open")
    m = load("match")
    a.plot(m["f"] / 1e3, 100 * m["share"], color=ORANGE, lw=2, label="best resistor at the rim (power in it)")
    khz(a, 5)
    a.set(title="Mean outward E×H flow, share of what the source can give", ylabel="%", ylim=(0, 100))
    a.legend(loc="upper left")
    save(fig, "step1_ac.png")


def panel(ax, r, z, m, scale, title):
    """Colour: radial E×H (orange out, blue in), signed cube root; arrows: direction."""
    sr, sz = m[0], m[1]
    v = np.cbrt(np.clip(sr / scale, -1, 1))
    v2, r2 = np.concatenate([v[:, ::-1], v], 1), np.concatenate([-r[::-1], r])
    ax.pcolormesh(r2, z, v2, cmap=CMAP, vmin=-1, vmax=1, shading="nearest", rasterized=True)
    k = 5
    mag = np.hypot(sr, sz) + 1e-30
    a = np.cbrt(np.clip(mag / scale, 0, 1))
    u, w = (sr / mag * a)[2::k, 2::k], (sz / mag * a)[2::k, 2::k]
    R, Z = np.meshgrid(r[2::k], z[2::k])
    ax.quiver(np.concatenate([-R, R]), np.concatenate([Z, Z]), np.concatenate([-u, u]), np.concatenate([w, w]),
              color=INK, scale=32, width=0.0017)
    ax.plot([-RIM, -RIN], [0, 0], color=INK, lw=2.5)
    ax.plot([RIN, RIM], [0, 0], color=INK, lw=2.5)
    ax.axhline(-3, color=INK, lw=3)
    ax.set(xlim=(-8, 8), ylim=(-3, 5), aspect="equal", ylabel="height [m]")
    ax.set_title(title, fontsize=11)
    ax.grid(False)



def fieldmaps():
    r, z, m = maps(os.path.join(HERE, "data", "maps_ac.bin"))
    fig, ax = plt.subplots(3, 1, figsize=(9, 13.6))
    for a, x, t in zip(ax, m, ("5 kHz, below resonance", "20.03 kHz, first resonance", "50 kHz, above resonance")):
        panel(a, r, z, x, np.percentile(np.abs(x[0]), 99.5), t + ": the instant of strongest outward flow")
    ax[-1].set_xlabel("distance from the axis [m]\nE×H, bifilar coil driven at the centre: orange outward, blue inward (each panel on its own scale)")
    save(fig, "exh_maps.png")


def cycle():
    d = load("cycle")
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.2))
    a = ax[0]
    a.plot(d["deg"], d["rtot"], color=INK, lw=2)
    a.axhline(MID, color=GREY, lw=1.2, ls="--")
    a.set(title="At 20.03 kHz the energy breathes in and out twice a cycle", xlabel="phase [°]", ylabel="radius holding half of all energy [m]", xlim=(0, 180), ylim=(2.6, 4))
    a = ax[1]
    for k, c, l in (("p", INK, "all"), ("pind", BLUE, "induction, turn to turn"), ("pchg", ORANGE, "charge and radial current"), ("pwire", GREY, "guided along the wires")):
        a.plot(d["deg"], 1e3 * d[k], color=c, lw=2, label=l)
    a.set(title="E×H flow through the middle radius, 1 V source", xlabel="phase [°]", ylabel="outward [mW]", xlim=(0, 180))
    a.legend(loc="best", fontsize=9)
    save(fig, "cycle.png")


def step2():
    fig, ax = plt.subplots(3, 2, figsize=(12.5, 10.5))
    for j, (n, t, stop) in enumerate((("short", "2 µs pulse", 40), ("half", "25 µs pulse (half a period of the resonance)", 150))):
        b, o = load("pulse_bifilar_" + n), load("pulse_ordinary_" + n)
        a = ax[0][j]
        a.plot(1e6 * b["t"], b["vs"] / 1e3, color=GREY, lw=1.5, label="source")
        a.plot(1e6 * b["t"], b["vend"] / 1e3, color=BLUE, lw=2, label="free end, bifilar")
        a.plot(1e6 * o["t"], o["vend"] / 1e3, color=ORANGE, lw=1.5, label="free end, ordinary")
        a.set(title=t, ylabel="voltage [kV]", ylim=(-65, 135))
        a.legend(loc="upper right", fontsize=9)
        a = ax[1][j]
        a.plot(1e6 * b["t"][1:], b["rtot"][1:], color=BLUE, lw=1.8, label="bifilar")
        a.plot(1e6 * o["t"][1:], o["rtot"][1:], color=ORANGE, lw=1.5, label="ordinary")
        a.axhline(MID, color=GREY, lw=1.2, ls="--")
        a.set(ylabel="half-energy radius [m]", ylim=(0, 5.6))
        a.legend(loc="lower right", fontsize=9)
        a = ax[2][j]
        a.plot(1e6 * b["t"], b["p"] / 1e6, color=BLUE, lw=1.8, label="bifilar")
        a.plot(1e6 * o["t"], o["p"] / 1e6, color=ORANGE, lw=1.5, label="ordinary")
        a.axhline(0, color=INK, lw=0.8)
        a.set(ylabel="outward E×H flow, middle [MW]", xlabel="time [µs]")
        a.legend(loc="upper right", fontsize=9)
        for i in range(3):
            ax[i][j].set_xlim(0, stop)
    save(fig, "step2_pulses.png")


def gravity():
    d = load("lift")
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4))
    a = ax[0]
    items = [("needed: weight of the wire", 725, ORANGE), ("image currents in the ground, 3 m", 0.138, BLUE),
             ("turning the stored field momentum\nover (mean zero)", 4.1e-3, BLUE), ("outward power / c", 371e3 / 299792458, BLUE)]
    a.barh([i[0] for i in items], [i[1] for i in items], color=[i[2] for i in items], height=0.55)
    a.set_xscale("log")
    a.set_xlim(1e-4, 1e5)
    a.invert_yaxis()
    a.grid(axis="y", visible=False)
    for i, it in enumerate(items):
        a.text(it[1] * 1.4, i, f"{it[1]:.2g} N" if it[1] < 100 else "725 N", va="center")
    a.set(title="Upper limits at corona onset against the weight", xlabel="force [N]")
    a = ax[1]
    hs = sorted(set(d["h"]))
    k = [np.argmin(np.where(d["h"] == h, d["i"] + 1e9 * (d["f"] > 101), np.inf)) for h in hs]
    a.plot(hs, d["i"][k], "o-", color=BLUE, lw=2, ms=7)
    a.axhline(55, color=GREY, lw=1.5, ls="--")
    a.text(3, 59, "10 AWG carries about 55 A", ha="right", va="bottom", color=INK)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xticks(hs, [f"{h:g}" for h in hs])
    a.set_yticks([50, 100, 200, 500, 1000], ["50", "100", "200", "500", "1000"])
    a.minorticks_off()
    a.set(title="Current to float the wire over an aluminium plate", xlabel="height [m]", ylabel="A rms, 100 Hz", ylim=(40, 1200))
    save(fig, "gravity.png")


def gif(path, name, title, fps):
    r, z, m = maps(path)
    scale = np.percentile(np.abs(m[:, 0]), 99.5)
    fig, ax = plt.subplots(figsize=(8, 4.9))

    def draw(k):
        ax.clear()
        panel(ax, r, z, m[k], scale, title(k))
        ax.set_xlabel("distance from the axis [m]   (orange: E×H outward, blue: inward)")
    draw(0)
    fig.tight_layout()
    FuncAnimation(fig, draw, frames=len(m)).save(os.path.join(HERE, name), writer=PillowWriter(fps=fps), dpi=90)
    plt.close(fig)


coil()
step1()
fieldmaps()
cycle()
step2()
gravity()
if len(sys.argv) > 1:
    gif(os.path.join(sys.argv[1], "cycle.bin"), "exh_cycle.gif", lambda k: f"E×H at 20.03 kHz, phase {5 * k}° (repeats every 180°)", 10)
    gif(os.path.join(sys.argv[1], "pulse.bin"), "exh_pulse.gif", lambda k: f"E×H after a 50 kV, 2 µs pulse at the centre: {0.25 * (k + 1):.2f} µs", 6)
