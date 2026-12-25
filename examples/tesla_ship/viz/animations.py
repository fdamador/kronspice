# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Animations of the Tesla-column ship, drawn from the simulations' own output.

    python examples/tesla_ship/viz/animations.py [name ...] [--data DIR]

    ship_changeover   up, down, up again: globes, flow (-widefloor-json)
    tesla_wave        volts, amps and E×B along the coil (-teslacol-json)
    plasma_ball       lighting the globe, then two disturbances (-plasmaball-json)
    three_coils_fail  three coils charging the hull, coils failing (-threecoils-json)
    megavolt_buildup  the open coil rising to 1 MV (-megavolt-json)

Each writes NAME.gif and NAME_frames.png, four moments of it for the PDF
reports. DIR may hold the programs' output as widefloor.json and so on;
otherwise the program is run. Several names are drawn in parallel.

What is not from the simulation: the ship's outline is schematic (radii and
heights as in ship_cutaway.py, globes enlarged), and motion within a cycle is
slowed far more than the run's own clock; each picture says so.
"""
import json
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Circle, FancyArrow, Polygon, Rectangle  # noqa: E402
from PIL import Image  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INK, COPPER, GREEN, RED, BLUE = "#222222", "#b87333", "#1b8a4a", "#b03060", "#1f5fae"
GREY, STEEL, QUARTZ, ORANGE = "#5a6168", "#5d6d7e", "#a9d8c2", "#d2760f"
COILS = [COPPER, GREEN, "#7a4fa3"]
HEAT = LinearSegmentedColormap.from_list("heat", ["#dfe9f0", "#c98b7a", "#e2552b", "#ff9a2e", "#ffd96b"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13,
                     "axes.spines.top": False, "axes.spines.right": False})
DATA = None


def load(flag):
    if DATA:
        with open(os.path.join(DATA, flag + ".json"), encoding="utf-8") as f:
            return json.load(f)
    return json.loads(subprocess.check_output(["go", "run", ".", f"-{flag}-json"], cwd=os.path.dirname(HERE)))


def save(name, fig, draw, n, ms, stills):
    """Draws frames 0..n-1 and writes the GIF and the sheet of four stills."""
    def shot(i):
        draw(i)
        fig.canvas.draw()
        return Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())

    keep = [shot(i) for i in stills]
    w, h = keep[0].size
    both = Image.new("RGB", (2 * w + 12, 2 * h + 12), "#c9ced3")
    for k, im in enumerate(keep):
        both.paste(im, ((k % 2) * (w + 12), (k // 2) * (h + 12)))
    both.save(os.path.join(HERE, name + "_frames.png"), optimize=True)
    pal = both.quantize(128, dither=Image.Dither.NONE)  # one palette, so colours do not flicker
    frames = [shot(i).quantize(palette=pal, dither=Image.Dither.NONE) for i in range(n)]
    out = os.path.join(HERE, name + ".gif")
    frames[0].save(out, save_all=True, append_images=frames[1:], duration=ms, loop=0, optimize=True)
    plt.close(fig)
    print(f"{name}: {n} frames, {n * ms / 1e3:.1f} s, {os.path.getsize(out) / 1e6:.1f} MB")


def flow_arrow(ax, x, y, v, full, length, color=None):
    """Arrow from the middle y, v/full of the length; nothing when v is small."""
    s = v / full * length
    if abs(s) < 0.06 * length:
        return []
    c = color or (GREEN if v > 0 else RED)
    w = 0.13 * length
    return [ax.add_patch(FancyArrow(x, y - s / 2, 0, s, width=w, head_width=2.4 * w, head_length=min(0.45 * abs(s), 1.8 * w),
                                    length_includes_head=True, fc=c, ec="none", zorder=9))]


def clear(old):
    for a in old:
        a.remove()
    old.clear()


FOOT, DECK, TOP = 1.72, 4.22, 6.72


def section(ax):
    """Cross-section of the ship; returns the two globes and the two primaries."""
    t = np.linspace(0, np.arccos(0.78 / 2.95), 30)
    dome = np.c_[2.95 * np.cos(t), DECK + (TOP + 0.05 - DECK) * np.sin(t) / np.sin(t[-1])]
    u = np.linspace(0, np.pi / 2, 20)
    cap = np.c_[0.78 * np.cos(u), TOP + 0.05 + 0.78 * np.sin(u)]
    half = np.vstack([[6, 0], [3.75, DECK - 0.15], dome, cap])
    ax.add_patch(Polygon(np.vstack([half, (half * [-1, 1])[::-1]]), closed=True, fc="#f4f6f8", ec=INK, lw=2.2))
    for s in (-1, 1):
        cab = np.vstack([[s * 0.75, DECK], dome * [s, 1], [s * 0.75, TOP + 0.05]])
        ax.add_patch(Polygon(cab, closed=True, fc="#fdf3d0", ec=STEEL, lw=2.5))
        ax.text(s * 1.7, 4.9, "cabin", ha="center", va="center", color=GREY, fontsize=11)
    for k in range(3):
        w = 5.8 - 0.1 * k
        ax.add_patch(Rectangle((-w, 0.08 + 0.17 * k), 2 * w, 0.1, fc=QUARTZ, ec=INK, lw=0.6))
    ax.plot([0, 0], [0.55, FOOT], c=COPPER, lw=2.5)
    z = np.linspace(0, 1, 900)
    ax.plot(0.25 * np.sin(2 * np.pi * 22 * z), FOOT + (TOP - FOOT) * z, c=COPPER, lw=1.4)
    globes = [ax.add_patch(Circle((0, y), 0.42, ec=INK, lw=1.4, zorder=6)) for y in (TOP + 0.4, 1.12)]
    prim = [[ax.add_patch(Circle((s * 0.46, y + 0.17 * k), 0.075, ec=INK, lw=0.7, zorder=7)) for s in (-1, 1) for k in range(3)]
            for y in (TOP - 0.75, FOOT + 0.05)]
    ax.set(xlim=(-6.3, 6.3), ylim=(-0.3, 7.9), aspect="equal")
    ax.axis("off")
    return globes, prim


def ship_changeover():
    d = load("widefloor")["swap"]
    t = np.array(d["Time"]) * 1e3
    top, bot, lo, hi, mean = (np.array(d[k]) for k in ("TTop", "TBot", "Lo", "Hi", "Mean"))
    lo, hi, mean = lo / 1e3, hi / 1e3, mean / 1e3
    fig = plt.figure(figsize=(9, 8.4), dpi=80)
    fig.text(0.5, 0.965, "One globe lit at a time chooses the direction", ha="center", va="center", fontsize=18, weight="bold")
    a = fig.add_axes([0.0, 0.40, 1, 0.50])
    globes, prim = section(a)
    say = fig.text(0.5, 0.915, "", ha="center", va="center", fontsize=15, weight="bold")
    lab = [a.text(0.95 if k == 0 else 0.6, (TOP + 0.75, 1.12)[k], "", va="center", fontsize=12.5, zorder=9) for k in (0, 1)]
    power = a.text(-2.1, 2.75, "", ha="right", va="center", fontsize=13, weight="bold")
    b = fig.add_axes([0.125, 0.25, 0.85, 0.13])
    c = fig.add_axes([0.125, 0.1, 0.85, 0.13])
    b.axhline(0, c=INK, lw=0.8)
    band = np.array([s != "lighting" for s in d["State"]])
    b.set(xlim=(0, 1100), ylim=(-46, 46), ylabel="E×B up\n[kW]", xticklabels=[], yticks=[-40, 0, 40])
    c.set(xlim=(0, 1100), ylim=(0, 9.5), ylabel="globe\n[1000 K]", xlabel="time [ms]", yticks=[0, 4, 8])
    c.axhline(6.5, c=GREY, lw=0.9, ls=":")
    ta, = c.plot([], [], c=ORANGE, lw=2.2, label="top globe")
    tb, = c.plot([], [], c=BLUE, lw=2.2, label="bottom globe")
    c.legend(frameon=False, ncol=2, fontsize=10.5, loc="lower right", bbox_to_anchor=(1, -0.08))
    me, = b.plot([], [], c=INK, lw=1.8)
    cur = [x.axvline(0, c=GREY, lw=1.2) for x in (b, c)]
    fig.text(0.5, 0.012, "About 7 times slower than real. Shaded: range within each cycle (75.7 kHz). Globes drawn larger than to scale.",
             ha="center", fontsize=10, color=GREY)
    old, step = [], 20
    at = lambda i: min(i * step, len(t) - 1)  # noqa: E731

    def draw(i):
        k = at(i)
        clear(old)
        s = d["State"][k]
        want = 1 if 100 <= t[k] < 600 else 0
        for g, T, x, on in ((globes[0], top[k], lab[0], want == 0), (globes[1], bot[k], lab[1], want == 1)):
            g.set_facecolor(HEAT(min((T - 300) / 7900, 1)))
            x.set_text(f"{T:,.0f} K" + (", igniter on" if s == "lighting" and on else ""))
        for j, on in ((0, s == "down"), (1, s == "up")):
            for q in prim[j]:
                q.set_facecolor("#ff9d1e" if on else "#cfcac2")
        if s == "lighting":
            say.set(text=f"Lighting the {('top', 'bottom')[want]} globe, primaries off", color=ORANGE)
            power.set_text("")
        else:
            say.set(text={"up": "UP: top globe, bottom primary", "down": "DOWN: bottom globe, top primary"}[s], color=GREEN if s == "up" else RED)
            power.set(text=f"E×B {s}\n{abs(mean[k]):.0f} kW", color=GREEN if s == "up" else RED)
            for x in (-1.65, 1.65):
                old.extend(flow_arrow(a, x, 2.75, mean[k], 20, 2.2))
        n = slice(0, k + 1)
        old.append(b.fill_between(t[n], lo[n], hi[n], where=band[n] & (mean[n] >= 0), color=GREEN, alpha=0.35, lw=0))
        old.append(b.fill_between(t[n], lo[n], hi[n], where=band[n] & (mean[n] < 0), color=RED, alpha=0.35, lw=0))
        me.set_data(t[n], np.where(band[n], mean[n], np.nan))
        ta.set_data(t[n], top[n] / 1e3)
        tb.set_data(t[n], bot[n] / 1e3)
        for q in cur:
            q.set_xdata([t[k]] * 2)

    save("ship_changeover", fig, draw, (len(t) - 1) // step + 1, 70, [4, 20, 45, 100])


def tesla_wave():
    d = load("teslacol")
    n = 48
    fig = plt.figure(figsize=(10.5, 7.6), dpi=80)
    fig.text(0.5, 0.96, "One cycle in the Tesla coil: only a matched load keeps E×B one-way", ha="center", va="center", fontsize=17, weight="bold")
    parts = []
    for m, (key, name, sub, c) in enumerate((("open", "Open top", "up, then down: averages about 0", GREY),
                                             ("matched", "Load at the top", "always up: 26 MW on average", GREEN),
                                             ("down", "Load at the bottom", "always down: 26 MW on average", RED))):
        v, i = (np.array(d[key][q]) @ [1, 1j] for q in "vi")
        z = np.linspace(0, 5, len(v))
        x0 = 0.085 + 0.31 * m
        a = fig.add_axes([x0, 0.37, 0.275, 0.45])
        a.set_title(name + "\n", fontsize=15, weight="bold")
        a.text(0.5, 1.03, sub, transform=a.transAxes, ha="center", color=c, weight="bold", fontsize=11.5)
        for s in (-1, 1):
            a.plot(s * np.abs(v) / 1e6, z, c=ORANGE, lw=0.9, ls=":")
            a.plot(s * np.abs(i) / 52.5, z, c=BLUE, lw=0.9, ls=":")
        a.axvline(0, c=COPPER, lw=4, alpha=0.5)
        a.set(xlim=(-1.95, 1.95), ylim=(0, 5), xticks=[-1, 0, 1])
        a.set_ylabel("height on the coil [m]" if m == 0 else "")
        if m:
            a.set_yticklabels([])
        lv, = a.plot([], [], c=ORANGE, lw=6)
        li, = a.plot([], [], c=BLUE, lw=2.4)
        b = fig.add_axes([x0, 0.165, 0.275, 0.13])
        ph = np.linspace(0, 1, 200)
        mid = len(v) // 2
        p = np.real(v[mid] * np.exp(2j * np.pi * ph)) * np.real(i[mid] * np.exp(2j * np.pi * ph)) / 1e6
        b.fill_between(ph, 0, p, where=p >= 0, color=GREEN, alpha=0.3, lw=0)
        b.fill_between(ph, 0, p, where=p < 0, color=RED, alpha=0.3, lw=0)
        b.axhline(0, c=INK, lw=0.8)
        b.set(xlim=(0, 1), ylim=(-58, 58), yticks=[-50, 0, 50], xlabel="cycle")
        b.set_ylabel("mid-coil\n[MW]" if m == 0 else "", labelpad=-4)
        if m:
            b.set_yticklabels([])
        dot, = b.plot([], [], "o", c=INK, ms=8, clip_on=False)
        parts.append((a, v, i, z, lv, li, dot, mid))
    for x, c, s in ((0.13, ORANGE, "volts [MV]"), (0.33, BLUE, "amps [52 A = 1]"), (0.58, GREEN, "E×B up, at each height"), (0.84, RED, "E×B down")):
        fig.text(x, 0.05, "▬ " + s if "E×B" not in s else "➤ " + s, color=c, weight="bold", ha="center", fontsize=11.5)
    fig.text(0.5, 0.015, "Without the cabin's sleeve, 98.6 kHz: one real cycle takes 10 µs. Dotted: the largest value at each height.", ha="center", fontsize=10, color=GREY)
    old = []

    def draw(k):
        clear(old)
        w = np.exp(2j * np.pi * k / n)
        for a, v, i, z, lv, li, dot, mid in parts:
            vv, ii = np.real(v * w), np.real(i * w)
            lv.set_data(vv / 1e6, z)
            li.set_data(ii / 52.5, z)
            for h in (0.6, 1.55, 2.5, 3.45, 4.4):
                j = int(h / 5 * (len(z) - 1))
                for x in (-1.6, 1.6):
                    old.extend(flow_arrow(a, x, h, vv[j] * ii[j] / 1e6, 52.5, 0.85))
            dot.set_data([k / n], [vv[mid] * ii[mid] / 1e6])

    save("tesla_wave", fig, draw, n, 70, [0, 6, 12, 18])


def plasma_ball():
    d = load("plasmaball")
    r = {k: np.array(x) for k, x in d["fixed"].items()}
    t = r["Time"] * 1e3
    lo, hi, mean = r["Lo"] / 1e3, r["Hi"] / 1e3, r["Mean"] / 1e3
    # 1 ms a frame for the first 50 ms, then 7 ms
    ks = [int(np.argmin(abs(t - x))) for x in np.r_[np.arange(0, 50, 1), np.arange(50, 600, 7)]]
    fig = plt.figure(figsize=(9.6, 7.4), dpi=80)
    fig.text(0.5, 0.96, "The globe warms up, and E×B settles to one-way", ha="center", va="center", fontsize=18, weight="bold")
    a = fig.add_axes([0.01, 0.42, 0.38, 0.47])
    a.set(xlim=(-1.25, 1.25), ylim=(-1.35, 1.35), aspect="equal")
    a.axis("off")
    glow = [a.add_patch(Circle((0, 0), q, ec="none", alpha=al, zorder=1)) for q, al in ((1.05, 0.12), (0.92, 0.2))]
    a.add_patch(Circle((0, 0), 0.78, fc="white", ec="#5b7fa6", lw=2.5, zorder=2))
    ball = [a.add_patch(Circle((0, 0), q, ec="none", zorder=3)) for q in (0.65, 0.42)]
    z = np.linspace(0, 1, 500)
    f = np.sin(2 * np.pi * 5 * z)
    x, y = 0.88 * np.cos(2 * np.pi * 5 * z), -0.62 + 1.24 * z + 0.1 * f
    a.plot(np.where(f < 0, x, np.nan), y, c=COPPER, lw=2.4, zorder=5)
    a.plot(np.where(f >= 0, x, np.nan), y, c=COPPER, lw=1, zorder=1.5)
    temp = a.text(0, -1.22, "", ha="center", fontsize=16, weight="bold")
    clock = fig.text(0.2, 0.895, "", ha="center", va="center", fontsize=14)
    b = fig.add_axes([0.5, 0.52, 0.47, 0.32])
    b.set_title("flow through two cycles, now", fontsize=13, loc="left")
    b.axhline(0, c=INK, lw=0.9)
    b.set(xlim=(0, 2), xticks=[0, 0.5, 1, 1.5, 2], ylim=(-12, 48), xlabel="cycles (14.7 µs each)", ylabel="E×B up [kW]")
    ph = np.linspace(0, 2, 300)
    note = b.text(1, 44, "", ha="center", va="center", weight="bold", fontsize=12)
    c = fig.add_axes([0.1, 0.285, 0.87, 0.11])
    e = fig.add_axes([0.1, 0.115, 0.87, 0.14])
    c.set(xlim=(0, 600), ylim=(6.2, 8.8), ylabel="globe\n[1000 K]", xticklabels=[])
    e.set(xlim=(0, 600), ylim=(-8, 48), ylabel="E×B up\n[kW]", xlabel="time after lighting [ms]")
    e.axhline(0, c=INK, lw=0.8)
    for q in (c, e):
        for s in (200, 400):
            q.axvline(s, c=GREY, ls=":", lw=1.3)
    c.text(300, 6.5, "gas takes 40% more heat", ha="center", fontsize=10.5, color=GREY)
    c.text(500, 6.5, "40% less", ha="center", fontsize=10.5, color=GREY)
    lt, = c.plot([], [], c=ORANGE, lw=2.4)
    lm, = e.plot([], [], c=GREEN, lw=2)
    fig.text(0.5, 0.012, "20 kW argon globe, primary's voltage fixed. The clock runs 7 times faster after 50 ms.", ha="center", fontsize=10, color=GREY)
    old = []

    def draw(i):
        k = ks[i]
        clear(old)
        T = r["T"][k]
        u = (T - 6300) / 2000
        for q in glow + ball[:1]:
            q.set_facecolor(HEAT(0.45 + 0.4 * u))
        ball[1].set_facecolor(HEAT(0.6 + 0.4 * u))
        glow[0].set_alpha(0.05 + 0.2 * max(u, 0))
        temp.set_text(f"{T:,.0f} K, {r['Ball'][k] / 1e3:.0f} kW")
        clock.set_text(f"{t[k]:.0f} ms after lighting")
        w = ((lo[k] + hi[k]) + (hi[k] - lo[k]) * np.cos(4 * np.pi * ph)) / 2
        old.append(b.fill_between(ph, 0, w, where=w >= 0, color=GREEN, alpha=0.4, lw=0))
        old.append(b.fill_between(ph, 0, w, where=w < 0, color=RED, alpha=0.6, lw=0))
        old.extend(b.plot(ph, w, c=INK, lw=1.8))
        back = lo[k] < -0.01 * hi[k]
        note.set(text=f"{-lo[k]:.1f} kW comes back down" if back else "one-way (under 1% back)", color=RED if back else GREEN)
        n = slice(0, k + 1)
        lt.set_data(t[n], r["T"][n] / 1e3)
        old.append(e.fill_between(t[n], lo[n], hi[n], color=GREEN, alpha=0.3, lw=0))
        lm.set_data(t[n], mean[n])

    save("plasma_ball", fig, draw, len(ks), 80, [2, 12, 40, 100])


def three_coils_fail():
    d = load("threecoils")
    t, hull, tops = np.array(d["t"]), np.array(d["hull"]), np.array(d["tops"])
    names = ["All three coils, 120° apart", "Coil 3 fails, nothing else changed", "Coils 1 and 2 shifted to 180° apart", "Coil 2 fails too: one left"]
    fig = plt.figure(figsize=(10.4, 7.4), dpi=80)
    fig.text(0.5, 0.96, "The hull stays charged when coils fail, at a lower voltage", ha="center", va="center", fontsize=18, weight="bold")
    say = fig.text(0.5, 0.905, "", ha="center", va="center", fontsize=14, weight="bold", color=BLUE)
    a = fig.add_axes([0.0, 0.14, 0.45, 0.74])
    a.set(xlim=(-7, 7), ylim=(-7.6, 7), aspect="equal")
    a.axis("off")
    shell = a.add_patch(Circle((0, 0), 6, ec=INK, lw=2.4))
    cold = LinearSegmentedColormap.from_list("q", ["#f4f6f8", "#8fb4e0"])
    pos, hands, body, txt = [], [], [], []
    for k, th in enumerate((90, 210, 330)):
        p = 2.9 * np.array([np.cos(np.radians(th)), np.sin(np.radians(th))])
        pos.append(p)
        body.append(a.add_patch(Circle(p, 1.15, ec=COILS[k], lw=3, zorder=3)))
        hands.append(a.plot([], [], c=COILS[k], lw=3.5, zorder=5, solid_capstyle="round")[0])
        txt.append(a.text(p[0], p[1] - 1.72, "", ha="center", va="center", color=COILS[k], weight="bold", fontsize=11.5, zorder=6))
    minus = [a.text(5.45 * np.cos(q), 5.45 * np.sin(q), "−", ha="center", va="center", fontsize=20, weight="bold", color=BLUE) for q in np.arange(24) * np.pi / 12]
    volts = a.text(0, -7.1, "", ha="center", va="center", fontsize=16, weight="bold", color=BLUE)
    b = fig.add_axes([0.55, 0.53, 0.42, 0.32])
    c = fig.add_axes([0.55, 0.15, 0.42, 0.30])
    b.set(xlim=(0, 24), ylim=(0, 215), ylabel="hull, negative [kV]", xticks=[0, 6, 12, 18, 24])
    c.set(xlim=(0, 24), ylim=(0, 330), ylabel="coil tops, peak [kV]", xlabel="time [ms]", xticks=[0, 6, 12, 18, 24])
    for q in (b, c):
        for s in (6, 12, 18):
            q.axvline(s, c=GREY, ls=":", lw=1.3)
        q.grid(axis="y", color="#e4e7ea")
    lh, = b.plot([], [], c=BLUE, lw=2.8)
    lt = [c.plot([], [], c=COILS[k], lw=2.2, ls=("-", "--", "-.")[k], label=f"coil {k + 1}")[0] for k in range(3)]
    c.legend(frameon=False, ncol=3, fontsize=10.5, loc="upper center")
    fig.text(0.5, 0.055, "Hands show each primary's phase, slowed about 160,000 times; the real coils run at 91.9 kHz.", ha="center", fontsize=10.5, color=GREY)
    fig.text(0.5, 0.022, "The clock is slowed about 370 times. 20 kW shared by the coils, 10 MΩ leak. A failed coil still rings, driven by its neighbours.",
             ha="center", fontsize=10.5, color=GREY)
    ks = np.arange(0, len(t), 5)

    def draw(i):
        k = ks[i]
        s = sum(t[k] >= 1e3 * q["At"] for q in d["stages"]) - 1
        g = d["stages"][s]
        say.set_text(names[s])
        shell.set_facecolor(cold(min(-hull[k] / 190, 1)))
        volts.set_text(f"hull −{-hull[k]:.0f} kV")
        for j, m in enumerate(minus):
            m.set_visible(j % 2 * 12 + j // 2 < 24 * -hull[k] / 190)
        for j in range(3):
            on = g["On"][j]
            body[j].set_facecolor("white" if on else "#d5d8db")
            w = 2 * np.pi * i / 22 - np.radians(g["Phase"][j])
            q = pos[j]
            hands[j].set_data(*(([q[0], q[0] + np.cos(w)], [q[1], q[1] + np.sin(w)]) if on else ([], [])))
            txt[j].set_text(f"coil {j + 1}: " + (f"{g['Phase'][j]:.0f}°" if on else "off"))
            lt[j].set_data(t[:k + 1], tops[j][:k + 1])
        lh.set_data(t[:k + 1], -hull[:k + 1])

    n = len(ks)
    save("three_coils_fail", fig, draw, n, 80, [int(n * q) for q in (0.23, 0.48, 0.73, 0.98)])


def megavolt_buildup():
    d = load("megavolt")
    t, top = np.array(d["t"]) * 1e3, np.array(d["top"]) / 1e6
    v = np.array(d["v"]) / 1e6
    z = np.linspace(0, 5, len(v))
    L = d["limits"]
    lim = [(L["sleeve"] / 1e6, "winding to sleeve, plain air"), (L["cap"] / 1e6, "top cap to dome, plain air")]
    n = 90
    ts = np.linspace(t[0], 6 * 0.999, n)
    vs = np.interp(ts, t, top)
    fig = plt.figure(figsize=(10, 6.8), dpi=80)
    fig.text(0.5, 0.955, "The open coil climbs to 1 MV in a few milliseconds", ha="center", va="center", fontsize=18, weight="bold")
    a = fig.add_axes([0.08, 0.14, 0.32, 0.70])
    a.axvline(0, c=COPPER, lw=5, alpha=0.5)
    a.plot(v, z, c=GREY, lw=1, ls=":")
    a.plot(-v, z, c=GREY, lw=1, ls=":")
    a.set(xlim=(-1.1, 1.1), ylim=(0, 5.05), xlabel="voltage along the coil [MV]", ylabel="height on the coil [m]")
    line, = a.plot([], [], c=BLUE, lw=3)
    b = fig.add_axes([0.51, 0.14, 0.46, 0.70])
    b.set(xlim=(0, 6), ylim=(0, 1.12), xlabel="time after switch-on [ms]", ylabel="top voltage, peak [MV]")
    b.axhline(1, c=GREY, lw=1, ls="--")
    b.text(0.1, 1.02, "1 MV", color=GREY)
    for q, s in lim:
        b.axhline(q, c=RED, lw=1.2, ls="--")
        b.text(5.95, q + 0.015, f"{s}: sparks at {q:.2f} MV", ha="right", color=RED, fontsize=11)
    b.axhline(d["lit"] / 1e6, c=GREEN, lw=1.5)
    b.text(5.95, d["lit"] / 1e6 + 0.015, "20 kW globe lit instead: 0.028 MV", ha="right", color=GREEN, fontsize=11)
    up, = b.plot([], [], c=BLUE, lw=3)
    dot, = b.plot([], [], "o", c=BLUE, ms=9)
    say = fig.text(0.5, 0.895, "", ha="center", va="center", fontsize=13.5, weight="bold")
    fig.text(0.5, 0.018, "Primary held at 67 A, globe off. Along the coil: the steady shape, scaled to the simulated top voltage. Swings slowed (real: 75.8 kHz).",
             ha="center", fontsize=9, color=GREY)
    old = []

    def draw(i):
        clear(old)
        x = vs[i]
        line.set_data(v * x * np.cos(2 * np.pi * i / 10), z)
        old.append(a.fill_betweenx(z, -v * x, v * x, color=BLUE, alpha=0.15, lw=0))
        k = t <= ts[i]
        up.set_data(np.r_[0, t[k], ts[i]], np.r_[0, top[k], x])
        dot.set_data([ts[i]], [x])
        over = sum(x > q for q, _ in lim)
        say.set(text=(f"{ts[i]:.1f} ms: {x:.2f} MV. " + ("Plain air still holds",
                "Plain air in the sleeve has sparked over: needs 10 bar",
                "Sleeve and dome both need sealed air at 10 bar")[over]), color=RED if over else INK)

    save("megavolt_buildup", fig, draw, n, 90, [3, 13, 30, 89])


ALL = [ship_changeover, tesla_wave, plasma_ball, three_coils_fail, megavolt_buildup]

if __name__ == "__main__":
    args = sys.argv[1:]
    if "--data" in args:
        k = args.index("--data")
        DATA = args[k + 1]
        del args[k:k + 2]
    names = args or [f.__name__ for f in ALL]
    bad = set(names) - {f.__name__ for f in ALL}
    if bad:
        sys.exit(f"unknown: {', '.join(sorted(bad))}")
    if len(names) == 1:
        globals()[names[0]]()
    else:
        more = ["--data", DATA] if DATA else []
        ps = [subprocess.Popen([sys.executable, os.path.abspath(__file__), n, *more]) for n in names]
        sys.exit(max([p.wait() for p in ps]))
