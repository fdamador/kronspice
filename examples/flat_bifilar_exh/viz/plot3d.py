# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Standing wave, Step 3 and lift design: figures and 3D animations.

go run ./examples/flat_bifilar_exh -data examples/flat_bifilar_exh/viz/data
python examples/flat_bifilar_exh/viz/plot3d.py [figures|wave|awg|lift|pair]
"""
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.animation import FuncAnimation, PillowWriter  # noqa: E402
from common import BLUE, CMAP, GREY, HERE, INK, ORANGE, RIM, RIN, load, save  # noqa: E402


def waves():
    """Current along the wire, and E×H by radius and time."""
    w, f = load("wave_wire"), load("wave_flow")
    names = ("open end, 20.03 kHz: standing", "open end, 265.35 kHz: standing, 3 nodes", "17.4 kΩ at the rim, 20.03 kHz: travelling")
    fig, ax = plt.subplots(2, 3, figsize=(14, 8))
    for j, (c, t) in enumerate(zip((0, 2, 3), names)):
        s = w["case"] == c
        x = w["branch"][s] / w["branch"][s].max()
        z = w["re"][s] + 1j * w["im"][s]
        z /= np.abs(z).max()
        a = ax[0][j]
        for k in range(12):
            a.plot(x, (z * np.exp(1j * math.pi * k / 6)).real, color=BLUE, lw=1, alpha=0.45)
        a.plot(x, np.abs(z), color=INK, lw=2)
        a.plot(x, -np.abs(z), color=INK, lw=2)
        a.set(title=t, xlabel="position along the wire (0 source, 1 far end)", ylim=(-1.1, 1.1), xlim=(0, 1))
        a.title.set_fontsize(11)
        s = f["case"] == c
        r, d = np.unique(f["r"][s]), np.unique(f["deg"][s])
        p = f["p"][s].reshape(len(d), len(r))
        p = np.concatenate([p, p])
        a = ax[1][j]
        top = np.abs(p).max()
        im = a.pcolormesh(r, np.concatenate([d, d + 180]), np.cbrt(p / top), cmap=CMAP, vmin=-1, vmax=1, shading="nearest", rasterized=True)
        a.axvline(RIM, color=INK, lw=1)
        a.text(5.1, 12, "rim", fontsize=9)
        a.set(xlabel="radius [m]", yticks=range(0, 361, 90))
        a.grid(False)
    ax[0][0].set_ylabel("current / largest\n(12 instants, envelope in black)")
    ax[1][0].set_ylabel("phase of the cycle [°]")
    cb = fig.colorbar(im, ax=ax[1], orientation="horizontal", fraction=0.05, pad=0.16, ticks=[-1, 0, 1])
    cb.ax.set_xticklabels(["all inward", "0", "all outward"])
    cb.set_label("E×H flow through each radius (cube-root scale)")
    fig.savefig(os.path.join(HERE, "standing_wave.png"), dpi=140, bbox_inches="tight")
    plt.close(fig)


NAMES = ["2 µs pulse", "sine 20.03 kHz", "sine 183.5 kHz", "chirp 10–300 kHz", "smooth hump", "shaped, largest net", "shaped, one way"]


def awg():
    d, t, h = load("awg_traces"), load("awg_table"), load("awg_hold")
    fig, ax = plt.subplots(2, 2, figsize=(13, 8.4))
    for k, c in ((5, GREY), (6, ORANGE)):
        s = d["signal"] == k
        ax[0][0].plot(1e6 * d["t"][s], d["vs"][s] / 1e3, color=c, lw=2, label=NAMES[k])
        ax[1][0].plot(1e6 * d["t"][s], d["p"][s] / 1e6, color=c, lw=2, label=NAMES[k])
    ax[0][0].set(title="Step 3: the signal the generator plays (250 Ω at the rim)", ylabel="kV at the corona limit", xlim=(0, 145))
    ax[1][0].set(title="E×H flow through the middle radius", ylabel="MW, outward positive", xlabel="time [µs]", xlim=(0, 145))
    ax[1][0].axhline(0, color=INK, lw=0.8)
    for a in ax[:, 0]:
        a.legend(loc="upper right")
    a = ax[0][1]
    y = np.arange(len(NAMES))
    a.barh(y - 0.19, 100 * t["net"], 0.36, color=ORANGE, label="net outward, % of what the generator offers")
    a.barh(y + 0.19, 100 * t["back"], 0.36, color=BLUE, label="flows back, % of what went out")
    for i in y:
        a.text(100 * t["net"][i] + 1, i - 0.19, f"{100 * t['net'][i]:.1f}", va="center", fontsize=9)
        a.text(100 * t["back"][i] + 1, i + 0.19, f"{100 * t['back'][i]:.1f}", va="center", fontsize=9)
    a.set_yticks(y, NAMES)
    a.invert_yaxis()
    a.set(xlim=(0, 118), title="Against ordinary signals, same load")
    a.grid(axis="y", visible=False)
    a.legend(loc="lower right", fontsize=9, bbox_to_anchor=(1, 0.36))
    a = ax[1][1]
    for r, c in ((1e-6, GREY), (10e-6, BLUE), (100e-6, ORANGE)):
        s = np.isclose(h["rise"], r)
        a.plot(1e6 * h["t"][s], h["p"][s] / 1e6, color=c, lw=2, label=f"{1e6 * r:.0f} µs rise")
    a.axhline(0, color=INK, lw=0.8)
    a.set(title="Raise it and hold: steady outward flow (210 kV, 55 A)", xlabel="time [µs]", ylabel="MW", xlim=(0, 250), ylim=(-5, 40))
    a.legend(loc="upper right")
    save(fig, "step3_awg.png")


def lift():
    c, p, t, o = load("lift_conductors"), load("lift_paths"), load("lift_turns"), load("lift_outward")
    fig, ax = plt.subplots(2, 2, figsize=(13.5, 8.6))
    a = ax[0][0]
    lab = [f"rod {1e3 * d:.1f}" if abs(w - d / 2) < 1e-9 else f"tube {1e3 * d:.0f}×{1e3 * w:.0f}\nat {1e3 * q:.0f}" for d, w, q in zip(c["od"], c["wall"], c["p"])]
    x = np.arange(len(lab))
    a.bar(x, c["wire"] / 1e3, 0.6, color=ORANGE, label="heat in the coil")
    a.bar(x, c["plate"] / 1e3, 0.6, bottom=c["wire"] / 1e3, color=BLUE, label="heat in the plate")
    for i in x:
        a.text(i, (c["wire"][i] + c["plate"][i]) / 1e3 + 12, f"{c['weight'][i] / 9.80665 / 1e3:.2f} t", ha="center", fontsize=9)
    a.set_xticks(x, lab, fontsize=8)
    a.set(title="Power to float each coil 0.25 m up at 50 Hz (mass floated on top)", ylabel="kW", ylim=(0, 1080))
    a.grid(axis="x", visible=False)
    a.legend(loc="upper left")
    a = ax[0][1]
    zs, rs = np.unique(p["z"]), np.unique(p["r"])
    g = p["share"].reshape(len(zs), len(rs))
    g[zs > -0.03] = np.nan  # between the turns the rings' own fields hide the pattern
    a.contour(rs, zs, g, levels=np.arange(0.05, 1, 0.1), colors=[BLUE], linewidths=1.4, linestyles="solid")
    a.scatter(t["r"], 0 * t["r"], s=16, color=ORANGE, zorder=3)
    a.axhline(zs[0], color=INK, lw=4)
    a.axvline(RIM, color=GREY, lw=1, ls="--")
    a.text(5.08, 0.32, "rim", color=INK)
    a.set(title="The path of the weight: a tenth of it goes down between each pair of lines", xlabel="radius [m]", ylabel="height from the coil [m]", xlim=(0, 7), ylim=(zs[0] - 0.02, 0.42))
    a.grid(False)
    a = ax[1][0]
    a.plot(t["r"], t["up"], "o-", ms=3.5, color=ORANGE, lw=2, label="up")
    a.plot(t["r"], t["out"], "o-", ms=3.5, color=BLUE, lw=2, label="sideways, outward")
    a.axhline(0, color=INK, lw=0.8)
    a.set(title="Force on every turn", xlabel="radius [m]", ylabel="N per metre of tube")
    a.legend(loc="lower left")
    a = ax[1][1]
    w = c["weight"][5]
    a.loglog(o["mean"] / 1e6, o["mean"] / 299792458, "o-", color=BLUE, lw=2, label="outward E×H momentum rate, P/c")
    a.axhline(w, color=ORANGE, lw=2, label="weight = lift from the plate")
    a.set(title="Floating while sending E×H outward", xlabel="outward flow through the middle [MW]", ylabel="N", ylim=(1e-4, 1e6))
    a.legend(loc="center right")
    save(fig, "lift_design.png")


# --- 3D ---------------------------------------------------------------

def spiral(n=9):
    out = []
    step = (RIM - RIN) / (n / 2 + 0.5)
    for s in (0, 1):
        th = np.linspace(0, 2 * math.pi * n / 2, 420)
        r = RIN + step * (th / (2 * math.pi) + s / 2)
        out.append((r * np.cos(th), r * np.sin(th)))
    return out


def scene(ax, z0, elev, azim, lim=5.6, zlim=(-3, 1.6), zoom=1.4):
    ax.clear()
    ax.set_axis_off()
    if z0 is not None:
        for (x, y), c in zip(spiral(), BROWN):
            ax.plot(x, y, z0, color=c, lw=1.6)
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), zlim=zlim)
    ax.set_box_aspect((2 * lim, 2 * lim, zlim[1] - zlim[0]), zoom=zoom)
    ax.view_init(elev=elev, azim=azim)


BROWN = ("#6b4423", "#c98d4e")
AZ = np.linspace(0, 2 * math.pi, 16, endpoint=False)
RAD = np.arange(0.7, 6.4, 0.7)


def heave(ax, turn, r, v, top):
    """The two strands, each lifted to its voltage."""
    n = len(turn) // 2
    for (x, y), c, s in zip(spiral(), BROWN, (slice(0, n), slice(n, 2 * n))):
        ax.plot(x, y, 1.5 * np.interp(np.hypot(x, y), r[s], v[s]) / top, color=c, lw=1.9)


def flow(ax, r, p, top, z=0.0):
    """E×H through each radius, spread round the circle, wires included."""
    for q in RAD:
        s = np.interp(q, r, p) / (2 * math.pi * q)
        L = 0.95 * math.copysign(np.cbrt(min(1, abs(s) / top)), s)
        if abs(L) < 0.1:
            continue
        a = q - L / 2
        ax.quiver(a * np.cos(AZ), a * np.sin(AZ), z + 0 * AZ, L * np.cos(AZ), L * np.sin(AZ), 0 * AZ,
                  color=ORANGE if L > 0 else BLUE, lw=2, arrow_length_ratio=0.45)


def movie(fig, draw, n, name, fps):
    FuncAnimation(fig, draw, frames=n).save(os.path.join(HERE, name), writer=PillowWriter(fps=fps), dpi=76)
    plt.close(fig)


def wave3d():
    V, P = load("wave_volts"), load("wave_flow")
    fig = plt.figure(figsize=(13, 6))
    ax = [fig.add_axes([-0.04 + 0.5 * j, 0.0, 0.58, 0.95], projection="3d") for j in (0, 1)]
    fig.text(0.25, 0.9, "Far end open: STANDING wave\nE×H swings out and back; 97 % returns", ha="center", fontsize=12)
    fig.text(0.75, 0.9, "17.4 kΩ at the rim: TRAVELLING wave\nE×H goes outward; 3 % returns", ha="center", fontsize=12)
    note = fig.text(0.5, 0.03, "", ha="center", fontsize=11)
    c = []
    for w in (0, 3):
        s, f = V["case"] == w, P["case"] == w
        z = V["re"][s] + 1j * V["im"][s]
        r = np.unique(P["r"][f])
        p = P["p"][f].reshape(-1, len(r))
        c.append((V["turn"][s], V["r"][s], z, r, p, np.abs(p / (2 * math.pi * r))[:, r > 0.5].max()))

    def draw(k):
        for x, (t, vr, z, r, p, top) in zip(ax, c):
            scene(x, None, 26, -60 + 0.5 * k)
            heave(x, t, vr, (z * np.exp(1j * math.pi * k / 36)).real, np.abs(z).max())
            flow(x, r, p[2 * k % 72], top, -2.8)
        note.set_text(f"20.03 kHz, phase {5 * k:3d}°     height of each strand: its voltage     arrows below: E×H through each radius, orange outward, blue inward")
    movie(fig, draw, 72, "standing_wave_3d.gif", 10)


def awg3d():
    t, V, F = load("awg_traces"), load("awg_volts"), load("awg_flow")
    s = t["signal"] == 6
    T, U, P = 1e6 * t["t"][s], t["vs"][s] / 1e3, t["p"][s] / 1e6
    nt = len(np.unique(V["turn"]))
    v, r = V["v"].reshape(-1, nt), V["r"][:nt]
    fr = np.unique(F["r"])
    p = F["p"].reshape(-1, len(fr))
    top = np.abs(p / (2 * math.pi * fr))[:, fr > 0.5].max()
    fig = plt.figure(figsize=(10, 7.4))
    ax = fig.add_axes([-0.1, 0.2, 1.2, 0.74], projection="3d")
    b = fig.add_axes([0.05, 0.08, 0.9, 0.17])
    b.plot(T, U / np.abs(U).max(), color=GREY, lw=1.6, label=f"generator (peak {np.abs(U).max():.0f} kV)")
    b.plot(T, P / P.max(), color=ORANGE, lw=2, label=f"E×H through the middle (peak {P.max():.1f} MW)")
    b.axhline(0, color=INK, lw=0.8)
    b.set(xlim=(0, 84), xlabel="time [µs]", yticks=[], ylim=(-1.1, 1.9))
    b.legend(loc="upper right", ncol=2, fontsize=9)
    cur = b.axvline(0, color=INK, lw=1.5)
    fig.text(0.5, 0.95, "Step 3: a shaped signal at the centre sends E×H outward, one way", ha="center", fontsize=13)
    fig.text(0.5, 0.915, "height of each strand: its voltage; arrows: E×H through each radius, orange outward, blue inward; 250 Ω at the rim", ha="center", fontsize=9.5)

    def draw(k):
        scene(ax, None, 26, -60 + 0.4 * k)
        heave(ax, np.arange(nt), r, v[k], np.abs(v).max())
        flow(ax, fr, p[k], top, -2.8)
        cur.set_xdata([0.6 * (k + 1)] * 2)
    movie(fig, draw, 140, "step3_awg_3d.gif", 10)


def lift3d():
    t, f, e = load("takeoff"), load("lift_turns"), load("lift_exh")
    W = load("lift_conductors")["weight"][5]
    n = 70
    ks = np.linspace(0, len(t["t"]) - 1, n).astype(int)
    imax = t["i"].max()
    up = np.interp([1.2, 2.4, 3.6, 4.8], f["r"], f["up"])
    up = up / up.max()
    X = 5.0  # vertical stretch of heights
    fig = plt.figure(figsize=(10.5, 8))
    ax = fig.add_axes([-0.12, 0.06, 1.24, 0.86], projection="3d")
    fig.text(0.5, 0.955, "Lift design: 3.2 t of water-cooled aluminium tube and frame floating over an aluminium plate", ha="center", fontsize=13)
    note = fig.text(0.5, 0.905, "", ha="center", fontsize=11)
    fig.text(0.5, 0.03, "blue up: magnetic lift     black down: weight, 31.7 kN     orange: E×H flowing outward to a 3 Ω load at the rim (0.06 N of momentum rate)\n"
             "heights drawn 5 times too large; the orange arrows are not on the force scale, there they would be invisible", ha="center", fontsize=9.5)
    th = np.linspace(0, 2 * math.pi, 80)

    def draw(j):
        k = ks[j]
        z0 = X * t["z"][k]
        i2 = (t["i"][k] / imax) ** 2
        F = t["f"][k]
        scene(ax, z0, 19, -60 + 1.5 * j, 6.4, (-0.6, 3.6), 1.22)
        rr, tt = np.meshgrid([0, 6.4], th)
        ax.plot_surface(rr * np.cos(tt), rr * np.sin(tt), 0 * rr, color="#c9d2da", alpha=0.45, linewidth=0, shade=False)
        for q, u in zip([1.2, 2.4, 3.6, 4.8], up):
            a = np.linspace(0, 2 * math.pi, 8, endpoint=False) + q
            L = 1.7 * u * F / W
            if L > 0.05:
                ax.quiver(q * np.cos(a), q * np.sin(a), z0 + 0 * a, 0 * a, 0 * a, L + 0 * a, color=BLUE, lw=1.6, arrow_length_ratio=0.25)
        ax.quiver(0, 0, z0 + 2.4, 0, 0, -2.3, color=INK, lw=4, arrow_length_ratio=0.22)
        if i2 > 0.02:
            ph = (j % 6) / 6 * 1.0  # drift, to show the direction
            for q in np.arange(0.7, 6.0, 1.0):
                x = q + ph
                s = np.cbrt(np.interp(x, e["r"], e["below"]) / e["below"].max() * i2)
                if s < 0.05 or x > 5.6:
                    continue
                a = AZ + 0.13
                ax.quiver(x * np.cos(a), x * np.sin(a), z0 / 2 + 0 * a, s * np.cos(a), s * np.sin(a), 0 * a, color=ORANGE, lw=1.8, arrow_length_ratio=0.4)
        note.set_text(f"t = {t['t'][k]:4.1f} s     {t['i'][k]:5.0f} A rms at 50 Hz     lift {F / 1e3:4.1f} kN     height {1e3 * t['z'][k]:3.0f} mm")
    movie(fig, draw, n, "lift_3d.gif", 8)


def pair3d():
    """The 10 AWG coil floating over a second bifilar coil on the ground."""
    t = load("pair_takeoff")
    n, W, X = 70, 907.0, 5.0  # frames, weight with frame [N], stretch of heights
    ks = np.linspace(0, len(t["t"]) - 1, n).astype(int)
    fig = plt.figure(figsize=(10.5, 8))
    ax = fig.add_axes([-0.12, 0.06, 1.24, 0.86], projection="3d")
    fig.text(0.5, 0.955, "No plate: the 10 AWG coil floats over a second bifilar coil, currents opposed", ha="center", fontsize=13)
    note = fig.text(0.5, 0.905, "", ha="center", fontsize=11)
    fig.text(0.5, 0.03, "blue: magnetic push, up on the floating coil and equally down on the ground coil     black: weight, 0.91 kN\n"
             "orange and green arrowheads: direction of the current in each coil     heights drawn 5 times too large", ha="center", fontsize=9.5)
    q = np.array([1.2, 2.4, 3.6, 4.8])

    def draw(j):
        k = ks[j]
        z0, F, i = X * t["z"][k], t["f"][k], t["i"][k]
        scene(ax, z0, 19, -60 + 1.5 * j, 6.0, (-1.2, 3.6), 1.3)
        for x, y in spiral():
            ax.plot(x, y, 0, color="#6f7f8c", lw=4.5, alpha=0.8)
        L = 1.5 * F / W
        for m, r in enumerate(q):
            a = np.linspace(0, 2 * math.pi, 8, endpoint=False) + m
            c, s, o = r * np.cos(a), r * np.sin(a), 0 * a
            if L > 0.08:
                ax.quiver(c, s, z0 + o, o, o, L + o, color=BLUE, lw=1.6, arrow_length_ratio=0.25)
                ax.quiver(c, s, o, o, o, -L + o, color=BLUE, lw=1.2, alpha=0.6, arrow_length_ratio=0.3)
        a = np.linspace(0, 2 * math.pi, 6, endpoint=False) + 0.06 * j
        u, v, o = -0.8 * np.sin(a), 0.8 * np.cos(a), 0 * a
        if i > 1:
            ax.quiver(4.95 * np.cos(a), 4.95 * np.sin(a), z0 + o, u, v, o, color=ORANGE, lw=3, arrow_length_ratio=0.6)
        a = np.linspace(0, 2 * math.pi, 6, endpoint=False) - 0.06 * j
        ax.quiver(4.95 * np.cos(a), 4.95 * np.sin(a), o, 0.8 * np.sin(a), -0.8 * np.cos(a), o, color="#2a8c5a", lw=3, arrow_length_ratio=0.6)
        ax.quiver(0, 0, z0 + 2.1, 0, 0, -2.0, color=INK, lw=4, arrow_length_ratio=0.22)
        note.set_text(f"t = {t['t'][k]:4.1f} s     floating coil {i:4.1f} A, ground coil 2,515 A, DC     push {F:4.0f} N     apart {1e3 * t['z'][k]:3.0f} mm")
    movie(fig, draw, n, "pair_3d.gif", 8)


def acdc():
    """Force and E×H over a cycle for the six ways of feeding the pair."""
    d = load("acdc")
    x = np.arange(360) / 360 * 20
    fig, ax = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
    pick = [(0, GREY, "both DC"), (3, "#2a8c5a", "both AC"), (1, ORANGE, "top DC, bottom AC"), (2, BLUE, "top AC, bottom DC")]
    free = [(4, ORANGE, "top DC, bottom AC"), (5, BLUE, "top AC, bottom DC")]
    for c, sets in enumerate((pick, free)):
        for j, col, lab in sets:
            m = d["case"] == j
            dash = "--" if c == 0 and j == 2 else "-"
            ax[0, c].plot(x, d["f"][m] / 1e3, color=col, ls=dash, lw=2, label=lab)
            ax[1, c].plot(x, d["p"][m] / 1e3, color=col, lw=2, label=lab)
        ax[0, c].axhline(0.907, color=INK, lw=1, ls=":")
        ax[0, c].axhline(0, color=INK, lw=0.8)
        ax[1, c].axhline(0, color=INK, lw=0.8)
        ax[1, c].set_xlabel("time in one 50 Hz cycle [ms]")
    ax[0, 0].set_title("Choke in the DC supply: no lift on average from DC × AC", fontsize=11)
    ax[0, 1].set_title("No choke: current induced in the DC coil lifts", fontsize=11)
    ax[0, 0].text(10, 0.93, "weight", ha="center", va="bottom", fontsize=9)
    ax[0, 0].set_ylabel("force on the top coil [kN], up +")
    ax[1, 0].set_ylabel("E×H at the middle radius [kW], outward +")
    ax[0, 0].set_ylim(-1.6, 3.0)
    ax[0, 0].legend(ncol=2, loc="upper center", fontsize=9)
    ax[0, 1].legend(loc="upper center", fontsize=9)
    save(fig, "acdc.png")


def acdc3d():
    """Top DC over bottom AC, and the two swapped: force and E×H both turn round."""
    d, f = load("acdc"), load("acdc_flow")
    r = np.unique(f["r"])
    P = {j: f["p"][f["case"] == j].reshape(len(r), 72) for j in (1, 2)}
    top = max((np.abs(P[1]) / (2 * math.pi * r[:, None])).max(), 1e-9)
    fig = plt.figure(figsize=(14, 6.4))
    axs = [fig.add_axes([x, 0.02, 0.56, 0.95], projection="3d") for x in (-0.03, 0.47)]
    fig.text(0.5, 0.955, "One coil on DC, the other on 50 Hz: swapping them does not change the force", ha="center", fontsize=14)
    heads = [fig.text(x, 0.87, "", ha="center", fontsize=11) for x in (0.25, 0.75)]
    fig.text(0.5, 0.03, "upright arrows: force on the top coil, which is held in place here     flat arrows: E×H, orange outward, blue inward "
             "(length ∝ cube root)\nheights drawn 5 times too large", ha="center", fontsize=10)
    names = {1: "top DC 55 A, bottom AC 2,515 A", 2: "top AC 55 A, bottom DC 2,515 A"}

    def draw(k):
        s = 2 * k
        for ax, h, j in zip(axs, heads, (1, 2)):
            F = d["f"][(d["case"] == j) & (d["deg"] == 5 * s)][0]
            scene(ax, 1.5, 22, -60, 6.0, (-1.4, 3.4), 1.6)
            for x, y in spiral():
                ax.plot(x, y, 0, color="#6f7f8c", lw=4, alpha=0.8)
            flow(ax, r, P[j][:, s], top, 0.75)
            L = 2.0 * F / 1282
            if abs(L) > 0.08:
                a = np.linspace(0, 2 * math.pi, 8, endpoint=False)
                ax.quiver(5.2 * np.cos(a), 5.2 * np.sin(a), 1.5 + 0 * a, 0 * a, 0 * a, L + 0 * a,
                          color="#2a8c5a" if L > 0 else "#c0392b", lw=3.5, arrow_length_ratio=0.3)
            h.set_text(f"{names[j]}\nforce {F:+5.0f} N {'up' if F > 1 else 'down' if F < -1 else ''}")
    movie(fig, draw, 36, "acdc_3d.gif", 8)


PET, RING, OFF, GREEN = 1.6, 7.2, 0.30, "#2a8c5a"


def petals():
    """Axes of the craft's and the ground's ring coils, and the sense of winding."""
    for k in range(12):
        p = 2 * math.pi * k / 12
        q = p + k * math.pi / 2
        c = np.array([RING * math.cos(p), RING * math.sin(p)])
        yield c, c + OFF * np.array([math.cos(q), math.sin(q)]), 1 - 2 * (k % 2)


def small(n=6):
    th = np.linspace(0, 2 * math.pi * n / 2, 200)
    return [((0.2 + 1.4 * (th / (math.pi * n) * (n - 1) / n + s / n)) * np.cos(th),
             (0.2 + 1.4 * (th / (math.pi * n) * (n - 1) / n + s / n)) * np.sin(th)) for s in (0, 1)]


def cluster():
    """Plan of the thirteen pairs with E×H, and the forces over a cycle."""
    d, f = load("cluster_flow"), load("cluster_force")
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 6.4), gridspec_kw={"width_ratios": [1.15, 1]})
    a.set_aspect("equal")
    a.axis("off")
    t = np.linspace(0, 2 * math.pi, 200)
    a.fill(5 * np.cos(t), 5 * np.sin(t), color="#eaf2fc", ec=BLUE, lw=1.5)
    a.text(0, 0, "AC / AC", ha="center", va="center", fontsize=12, color=INK, zorder=5,
           bbox={"fc": "white", "ec": "none", "alpha": 0.8})
    for c, g, s in petals():
        a.fill(c[0] + PET * np.cos(t), c[1] + PET * np.sin(t), color="#fdeee4" if s > 0 else "#e6f3ea", ec=ORANGE if s > 0 else GREEN, lw=1.5)
        a.plot(g[0] + PET * np.cos(t), g[1] + PET * np.sin(t), color=GREY, lw=0.8, ls="--")
        a.text(*(c * 1.29), "DC", ha="center", va="center", fontsize=9, color=ORANGE if s > 0 else GREEN)
    w = math.pi / 4
    S = d["e"] * math.sin(w) * (d["a"] * math.cos(w) + d["b"])
    k = (d["r"] <= 9) & (np.round(d["r"] * 2) % 2 == 0) & (np.round(d["q"] / (2 * math.pi) * 48) % 2 == 0) & (d["r"] > 0.9)
    L = 0.8 * np.cbrt(S / np.abs(S[k]).max())
    x, y = np.cos(d["q"]), np.sin(d["q"])
    a.quiver((d["r"] - L / 2)[k] * x[k], (d["r"] - L / 2)[k] * y[k], (L * x)[k], (L * y)[k], angles="xy", scale_units="xy", scale=1,
             color=np.where(L[k] > 0, ORANGE, BLUE), width=0.003, zorder=4)
    a.set_title("From above: E×H halfway between the coils, 2.5 ms into the cycle\norange outward, blue inward (length ∝ cube root); dashed: ground coils", fontsize=10.5)
    x = f["deg"] / 360 * 20
    b.plot(x, f["f0"], color=BLUE, lw=2, label="centre pair, AC / AC")
    ring = sum(f[f"f{k}"] for k in range(1, 13))
    b.plot(x, ring, color=ORANGE, lw=2, label="twelve ring pairs together, DC / DC")
    b.plot(x, f["f1"], color=GREEN, lw=2, label="one ring pair")
    b.plot(x, f["f0"] + ring, color=INK, lw=2, label="whole craft")
    W = (f["f0"] + ring).mean()
    b.axhline(W, color=INK, lw=1, ls=":")
    b.text(20, W + 25, "weight", ha="right", fontsize=9)
    b.set(xlabel="time in one 50 Hz cycle [ms]", ylabel="push [N], up +", ylim=(0, 4000))
    b.legend(loc="upper center", ncol=2, fontsize=9)
    save(fig, "cluster.png")


def cluster3d():
    """The craft: a pulsing push in the middle, a steady one all round."""
    d, f = load("cluster_flow"), load("cluster_force")
    r = np.unique(d["r"])
    e, h, b = (d[k].reshape(len(r), 48) for k in "eab")
    top = np.abs(e * h / 2).max()
    pick = [i for i, v in enumerate(r) if abs(v - round(v)) < 0.01 and v >= 1]
    rot = np.arange(0, 48, 3)
    fig = plt.figure(figsize=(12, 7.4))
    ax = fig.add_axes([-0.1, -0.45, 1.2, 1.9], projection="3d")
    fig.text(0.5, 0.955, "AC pair in the middle, twelve DC pairs round it: all thirteen push up", ha="center", fontsize=14)
    note = fig.text(0.5, 0.915, "", ha="center", fontsize=11)
    fig.text(0.5, 0.025, "upright arrows: push on the centre coil (blue, pulsing) and on each ring coil (green, steady), each scaled to its own weight\n"
             "flat arrows: E×H between the coils, orange outward, blue inward (length ∝ cube root)     heights drawn 5 times too large", ha="center", fontsize=10)

    def draw(j):
        n = 2 * j
        w = math.radians(5 * n)
        scene(ax, 1.5, 27, -60, 8.6, (-1.2, 3.8), 1.05)
        for x, y in spiral():
            ax.plot(x, y, 0, color="#8a97a3", lw=2.5, alpha=0.6)
        for c, g, s in petals():
            for (x, y), col in zip(small(), BROWN):
                ax.plot(g[0] + x, g[1] + y, 0, color="#8a97a3", lw=1.8, alpha=0.6)
                ax.plot(c[0] + x, c[1] + y, 1.5, color=col, lw=1.2)
        S = e * math.sin(w) * (h * math.cos(w) + b)
        for i in pick:
            L = 0.9 * np.cbrt(S[i, rot] / top)
            q = d["q"][:48][rot]
            for m in (L > 0.12, L < -0.12):
                if m.any():
                    a = r[i] - L[m] / 2
                    ax.quiver(a * np.cos(q[m]), a * np.sin(q[m]), 0.75 + 0 * a, L[m] * np.cos(q[m]), L[m] * np.sin(q[m]), 0 * a,
                              color=ORANGE if L[m][0] > 0 else BLUE, lw=1.3, arrow_length_ratio=0.4)
        F = f["f0"][n]
        a = np.linspace(0, 2 * math.pi, 8, endpoint=False) + 0.2
        for q in (1.5, 3.8):
            if F > 60:
                ax.quiver(q * np.cos(a), q * np.sin(a), 1.5 + 0 * a, 0 * a, 0 * a, 1.2 * F / 907 + 0 * a, color=BLUE, lw=2.4, arrow_length_ratio=0.25)
        ring = np.array([f[f"f{k}"][n] for k in range(1, 13)])
        C = np.array([c for c, _, _ in petals()])
        o = 0 * ring
        ax.quiver(C[:, 0], C[:, 1], 1.5 + o, o, o, 1.2 * ring / 94, color=GREEN, lw=4, arrow_length_ratio=0.25)
        note.set_text(f"t = {5 * n / 18:4.1f} ms     centre {F:5.0f} N     ring 12 × {ring.mean():.0f} N = {ring.sum():.0f} N")
    movie(fig, draw, 36, "cluster_3d.gif", 8)


def thick():
    """Heat and ground current against load, 10 AWG and tube in the ring."""
    d = load("thick")
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for k, col, lab in ((0, GREY, "10 AWG"), (1, "#2a8c5a", "tube 12 × 2 mm"), (3, ORANGE, "tube 20 × 3 mm"), (6, BLUE, "tube 40 × 8 mm")):
        m = d["tube"] == k
        ax[0].plot(d["load"][m], d["heat"][m] / 1e3, color=col, lw=2, marker="o", ms=4, label=lab)
        ax[1].plot(d["load"][m], d["ilow"][m] / 1e3, color=col, lw=2, marker="o", ms=4, label=lab)
    m = d["tube"] == 3
    ax[0].plot(d["load"][m], d["off"][m] / 1e3, color=ORANGE, lw=1.6, ls="--", label="20 × 3 mm, centre's AC off")
    ax[0].set(ylim=(0, 1200), xlabel="load besides the craft [kg]", ylabel="heat in all coils [kW]")
    ax[1].set(ylim=(0, 12), xlabel="load besides the craft [kg]", ylabel="ground ring current [kA]")
    ax[0].legend(loc="lower right", fontsize=9)
    ax[0].set_title("Electric power to float the craft", fontsize=11)
    ax[1].set_title("Current in the twelve ground coils", fontsize=11)
    save(fig, "thick.png")


def steer():
    """Let go, brought back, and pushed: position and ground currents."""
    d = load("steer")
    fig, ax = plt.subplots(2, 3, figsize=(13, 6.6), sharex="col")
    for c, (n, title) in enumerate(((0, "No steering, 5 mm off"), (3, "Off, turned, high and tilted at once"), (5, "400 N sideways from 0.5 to 2.5 s"))):
        m = d["case"] == n
        t = d["t"][m]
        ax[0, c].plot(t, 1e3 * d["x"][m], color=BLUE, lw=2, label="sideways, x")
        ax[0, c].plot(t, 1e3 * d["y"][m], color="#2a8c5a", lw=2, label="sideways, y")
        ax[0, c].plot(t, 7200 * d["yaw"][m], color=ORANGE, lw=2, label="turn, at the ring")
        ax[0, c].plot(t, 1e3 * d["z"][m], color=GREY, lw=1.6, label="height")
        ax[0, c].axhline(0, color=INK, lw=0.8)
        ax[0, c].set_title(title, fontsize=11)
        for g in range(1, 13):
            ax[1, c].plot(t, d[f"i{g}"][m] / 1e3, color=BLUE, lw=0.9, alpha=0.6)
        ax[1, c].set(ylim=(2, 8), xlabel="time [s]")
    ax[0, 2].axvspan(0.5, 2.5, color="#f0f0f0", zorder=0)
    ax[0, 0].set_ylabel("error [mm]")
    ax[1, 0].set_ylabel("twelve ground currents [kA]")
    ax[0, 0].legend(loc="upper left", fontsize=9)
    save(fig, "steer.png")


def steer3d():
    """The craft brought back over its ground coils, which light up by their change of current."""
    d = load("steer")
    m = d["case"] == 3
    d = {k: v[m] for k, v in d.items()}
    G = 40.0  # errors drawn larger
    n = 60
    base = np.array([d[f"i{g}"][-100:].mean() for g in range(1, 13)]).mean()
    fig = plt.figure(figsize=(12, 7.4))
    ax = fig.add_axes([-0.1, -0.45, 1.2, 1.9], projection="3d")
    fig.text(0.5, 0.955, "Steering by the twelve ground currents: 15 mm off, 15 mm turned, 20 mm high, tilted", ha="center", fontsize=13.5)
    note = fig.text(0.5, 0.915, "", ha="center", fontsize=11)
    fig.text(0.5, 0.025, f"ground coils: orange = more current than at rest, blue = less     grey outline: where the craft belongs\n"
             f"errors drawn {G:.0f} times too large (height and tilt 20 times)", ha="center", fontsize=10)

    def draw(j):
        k = min(2 * j, len(d["t"]) - 1)
        scene(ax, None, 32, -60, 8.6, (-1.2, 3.8), 0.92)
        X, Y, th = G * d["x"][k], G * d["y"][k], G * d["yaw"][k]
        h = lambda x, y: 1.5 + 20 * (d["z"][k] - d["tilt"][k] * x + d["roll"][k] * y)
        put = lambda x, y: (X + x * math.cos(th) - y * math.sin(th), Y + x * math.sin(th) + y * math.cos(th))
        a = np.linspace(0, 2 * math.pi, 80)
        ax.plot(5 * np.cos(a), 5 * np.sin(a), 1.5, color=GREY, lw=0.8, ls="--")
        for x, y in spiral():
            ax.plot(x, y, 0, color="#8a97a3", lw=1.6, alpha=0.5)
            ax.plot(*put(x, y), h(x, y), color=BROWN[0], lw=1.2)
        for g, (c, b, _) in enumerate(petals()):
            i = d[f"i{g + 1}"][k] / base - 1
            col = CMAP(0.5 + 0.5 * max(-1, min(1, i / 0.3)))
            ax.plot(c[0] + PET * np.cos(a), c[1] + PET * np.sin(a), 1.5, color=GREY, lw=0.8, ls="--")
            for (x, y), br in zip(small(), BROWN):
                ax.plot(b[0] + x, b[1] + y, 0, color="#8a97a3" if abs(i) < 0.04 else col, lw=3)
                ax.plot(*put(c[0] + x, c[1] + y), h(c[0] + x, c[1] + y), color=br, lw=1.2)
        note.set_text(f"t = {d['t'][k]:4.2f} s     sideways {1e3 * math.hypot(d['x'][k], d['y'][k]):4.1f} mm     turn {7200 * d['yaw'][k]:+5.1f} mm at the ring     "
                      f"height {1e3 * d['z'][k]:+5.1f} mm     largest current change {100 * d['trim'][k]:2.0f} %")
    movie(fig, draw, n, "steer_3d.gif", 10)


def flight():
    """Take-off, hover and landing, and how far off centre a load may be."""
    d, q = load("flight"), load("loads")
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 7.6))
    a, b, c, e = ax.flat
    names = ((0, GREY, "load centred"), (1, BLUE, "0.5 m off, 1 m up, weighed"), (2, ORANGE, "the same, not weighed"),
             (3, "#2a8c5a", "weighed, 200 N sideways"))
    for n, col, lab in names:
        m = d["case"] == n
        a.plot(d["t"][m], 1e3 * (0.3 + d["z"][m]), color=col, lw=2, label=lab)
        b.plot(d["t"][m], 1e3 * np.hypot(d["x"][m], d["y"][m]), color=col, lw=2, label=lab)
    m = d["case"] == 4
    a.plot(d["t"][m], 1e3 * (0.3 + d["z"][m]), color="#c0392b", lw=2, label="no steering")
    b.plot(d["t"][m], 1e3 * np.hypot(d["x"][m], d["y"][m]), color="#c0392b", lw=2, label="no steering: lost")
    for x in (a, b, c):
        x.axvspan(3, 8, color="#eef4fc", zorder=0)
        x.axvspan(10, 15, color="#fdf3ec", zorder=0)
        x.set(xlim=(0, 18), xlabel="time [s]")
    a.set(ylabel="height above the ground coils [mm]", ylim=(0, 400))
    a.set_title("Height: rising (blue band), landing (orange band)", fontsize=11)
    a.legend(fontsize=9, loc="upper left", ncol=2)
    b.set(ylabel="sideways error [mm]", ylim=(0, 25))
    b.set_title("Sideways error", fontsize=11)
    b.legend(fontsize=9, loc="upper right")
    m = d["case"] == 1
    for g in range(1, 13):
        c.plot(d["t"][m], d[f"i{g}"][m] / 1e3, color=BLUE, lw=0.8, alpha=0.6)
    c.set(ylabel="twelve ground currents [kA]", ylim=(0, 6.5))
    c.set_title("Currents, load 0.5 m off and weighed", fontsize=11)
    for k, col, lab in ((0, ORANGE, "jumps there, controller not told"), (1, BLUE, "90 % of it known")):
        m = (q["kind"] == k) & (q["lost"] == 0)
        e.plot(q["at"][m], 1e3 * q["tip"][m], color=col, marker="o", lw=2, label=lab)
    e.axhline(300, color=INK, lw=1, ls=":")
    e.text(0.1, 304, "gap to the ground coils", fontsize=9)
    e.set(xlabel="1,000 kg load off centre by [m]", ylabel="most the ring's edge dips [mm]", ylim=(0, 340), xlim=(0, 5.2))
    e.set_title("Off-centre load while hovering", fontsize=11)
    e.legend(fontsize=9, loc="center left")
    save(fig, "flight.png")


def flight3d():
    """The whole flight with the load off centre, heights drawn 8 times too large."""
    d = load("flight")
    m = d["case"] == 1
    d = {k: v[m] for k, v in d.items()}
    ks = np.linspace(0, len(d["t"]) - 1, 72).astype(int)
    X = 8.0
    fig = plt.figure(figsize=(12, 7.4))
    ax = fig.add_axes([-0.1, -0.45, 1.2, 1.9], projection="3d")
    fig.text(0.5, 0.955, "Take-off, hover and landing with 1,000 kg, its centre 0.5 m off the axis", ha="center", fontsize=14)
    note = fig.text(0.5, 0.915, "", ha="center", fontsize=11)
    fig.text(0.5, 0.03, "green: push on each ring coil     black: the load     ground coils: darker = more current     heights drawn 8 times too large",
             ha="center", fontsize=10)

    def draw(j):
        k = ks[j]
        z = 0.3 + d["z"][k]
        h = lambda x, y: X * (z - d["tilt"][k] * x + d["roll"][k] * y)
        scene(ax, None, 24, -60, 8.6, (-0.6, 5.2), 0.95)
        for x, y in spiral():
            ax.plot(x, y, 0, color="#8a97a3", lw=1.8, alpha=0.6)
            ax.plot(x, y, h(x, y), color=BROWN[0], lw=1.2)
        for g, (c, b, _) in enumerate(petals()):
            i = d[f"i{g + 1}"][k] / 5034
            for (x, y), br in zip(small(), BROWN):
                ax.plot(b[0] + x, b[1] + y, 0, color=plt.cm.Oranges(0.15 + 0.7 * min(1, i / 1.2)), lw=2.6)
                ax.plot(c[0] + x, c[1] + y, h(c[0] + x, c[1] + y), color=br, lw=1.2)
            if i > 0.05:
                ax.quiver(c[0], c[1], h(*c), 0, 0, 1.3 * i, color=GREEN, lw=3, arrow_length_ratio=0.3)
        u = np.linspace(0, 2 * math.pi, 30)
        for v in (0, 0.25, 0.5, 0.75, 1.0):
            ax.plot(0.5 + 1.2 * np.cos(u), 1.2 * np.sin(u), h(0.5, 0) + 0.15 + v, color=INK, lw=2)
        t = d["t"][k]
        part = ("fields coming up" if t < 3 else "rising" if t < 8 else "hovering" if t < 10 else "landing" if t < 15 else "fields going down")
        note.set_text(f"t = {t:4.1f} s   {part}     height {1e3 * z:3.0f} mm     sideways {1e3 * math.hypot(d['x'][k], d['y'][k]):4.1f} mm")
    movie(fig, draw, len(ks), "flight_3d.gif", 8)


if __name__ == "__main__":
    what = sys.argv[1:] or ["figures", "wave", "awg", "lift", "pair", "acdc", "cluster", "thick", "steer", "flight"]
    if "figures" in what:
        waves()
        awg()
        lift()
    if "lift" in what:
        lift3d()
    if "pair" in what:
        pair3d()
    if "acdc" in what:
        acdc()
        acdc3d()
    if "cluster" in what:
        cluster()
        cluster3d()
    if "thick" in what:
        thick()
    if "steer" in what:
        steer()
        steer3d()
    if "flight" in what:
        flight()
        flight3d()
    if "wave" in what:
        wave3d()
    if "awg" in what:
        awg3d()
