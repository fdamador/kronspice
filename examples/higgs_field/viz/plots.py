# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figures of examples/higgs_field from viz/data (written by main.go -data)."""
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e1e0d9"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "text.color": INK, "axes.labelcolor": MUTED,
    "axes.edgecolor": "#c3c2b7", "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False,
    "axes.axisbelow": True, "axes.titlesize": 10, "axes.titlelocation": "left", "legend.frameon": False,
    "lines.linewidth": 2,
})


def data(name):
    with open(os.path.join(HERE, "data", name)) as f:
        rows = list(csv.reader(f))
    a = np.array(rows[1:], float)
    return {h: a[:, i] for i, h in enumerate(rows[0])}


def save(fig, name):
    fig.savefig(os.path.join(HERE, name), dpi=170, facecolor="white", bbox_inches="tight")
    plt.close(fig)


# --- circuit drawing -------------------------------------------------------
def wire(ax, *pts):
    ax.plot([p[0] for p in pts], [p[1] for p in pts], color=INK, lw=1.3, solid_capstyle="round")


def part(ax, p, q, kind, label="", side=1, off=0.34, color=INK):
    """A capacitor, coil, junction or saturable coil between two points."""
    p, q = np.array(p, float), np.array(q, float)
    d = (q - p) / np.linalg.norm(q - p)
    n = np.array([-d[1], d[0]])
    m = (p + q) / 2
    half = 0.07 if kind == "C" else 0.3
    a, b = m - d * half, m + d * half
    wire(ax, p, a)
    wire(ax, b, q)
    if kind == "C":
        for c in (a, b):
            ax.plot(*zip(c - n * 0.2, c + n * 0.2), color=color, lw=2)
    elif kind == "J":
        for s in (1, -1):
            u, w = m - d * 0.16 + n * 0.16 * s, m + d * 0.16 - n * 0.16 * s
            ax.plot([u[0], w[0]], [u[1], w[1]], color=color, lw=2)
        wire(ax, a, b)
    else:
        t = np.linspace(0, 1, 121)
        pts = a[None] + (b - a)[None] * t[:, None] + n[None] * (0.11 * np.abs(np.sin(4 * np.pi * t)))[:, None]
        ax.plot(pts[:, 0], pts[:, 1], color=color, lw=1.8)
        if kind == "S":  # saturable: core bar
            ax.plot(*zip(a + n * 0.18, b + n * 0.18), color=color, lw=1.2)
    if label:
        at = m + n * off * side
        ax.text(*at, label, ha="center", va="center", fontsize=8.5, color=INK)


def ground(ax, p):
    x, y = p
    for i, w in enumerate((0.16, 0.1, 0.04)):
        ax.plot([x - w, x + w], [y - 0.07 * i] * 2, color=INK, lw=1.3)


def bare(ax, title):
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title)


def fig_hat():
    fig = plt.figure(figsize=(9.4, 4.1))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    r, t = np.meshgrid(np.linspace(0, 1.42, 50), np.radians(np.linspace(-15, 255, 90)))  # front quarter cut away
    ramp = LinearSegmentedColormap.from_list("b", ["#0d366b", "#3987e5", "#cde2fb"])
    ax.plot_surface(r * np.cos(t), r * np.sin(t), r**4 - 2 * r**2, cmap=ramp, linewidth=0, alpha=0.93, rcount=50, ccount=90)
    a = np.linspace(0, 2 * math.pi, 200)
    ax.plot(np.cos(a), np.sin(a), -1 + 0.03 + 0 * a, color=ORANGE, lw=2, zorder=9)
    ax.view_init(38, -60)
    ax.set_xticks([-1, 0, 1])
    ax.set_yticks([-1, 0, 1])
    ax.set_zticks([-1, 0])
    ax.set_zlabel("energy / depth")
    ax.set_xlabel("field, axis 1 (v)")
    ax.set_ylabel("field, axis 2 (v)")
    ax.set_title("The energy the circuit stores\n(front cut away; orange: the valley, radius v)")
    ax.set_box_aspect((1, 1, 0.62), zoom=0.92)
    ax = fig.add_subplot(1, 2, 2)
    bare(ax, "The circuit: three equal branches in a closed ring")
    c = [np.array([2.5 * math.cos(math.radians(g)), 2.5 * math.sin(math.radians(g))]) for g in (90, 210, 330)]
    for k in range(3):
        p, q = c[k], c[(k + 1) % 3]
        d = (q - p) / np.linalg.norm(q - p)
        n = np.array([d[1], -d[0]])
        p2, q2 = p + d * 1.1, q - d * 1.1
        wire(ax, p, p2)
        wire(ax, q2, q)
        for o, kind, col in ((0, "C", INK), (0.55, "S", BLUE), (1.1, "L", ORANGE)):
            u, w = p2 + n * o, q2 + n * o
            wire(ax, p2, u)
            wire(ax, q2, w)
            part(ax, u, w, kind, color=col)
        ax.plot(*p, "o", color=INK, ms=5)
    ax.plot([], [], color=INK, label="capacitor: the field's inertia")
    ax.plot([], [], color=BLUE, label="iron-core coil, i = aφ + bφ³")
    ax.plot([], [], color=ORANGE, label="negative coil: turns +a into −a")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.02), fontsize=8.5)
    save(fig, "hat.png")


def fig_fall():
    d = data("fall.csv")
    fig, ax = plt.subplots(1, 2, figsize=(9.4, 4.1))
    a = np.linspace(0, 2 * math.pi, 200)
    ax[0].plot(np.cos(a), np.sin(a), color=ORANGE, lw=2)
    for k in range(12):
        m = d["run"] == k
        ax[0].plot(d["x"][m], d["y"][m], color=BLUE, lw=1.2)
        ax[0].plot(d["x"][m][-1], d["y"][m][-1], "o", color=BLUE, ms=7, mec="white", mew=1.2)
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("field, axis 1 (v)")
    ax[0].set_ylabel("field, axis 2 (v)")
    ax[0].set_title("Twelve nudges, twelve resting places,\nall in the valley (orange)")
    m = d["run"] == 0
    ax[1].plot(d["t_us"][m], np.hypot(d["x"][m], d["y"][m]), color=BLUE)
    ax[1].axhline(1, color=ORANGE, lw=1.5)
    ax[1].set_xlim(0, 130)
    ax[1].set_ylim(0, None)
    ax[1].text(128, 1.03, "valley", ha="right", color=MUTED)
    ax[1].set_xlabel("time (µs)")
    ax[1].set_ylabel("field strength (v)")
    ax[1].set_title("One of them in time: slow off the peak,\nthen it rings and settles")
    fig.tight_layout()
    save(fig, "fall.png")


def fig_ring():
    d, p = data("ringing.csv"), data("pitch.csv")
    fig, ax = plt.subplots(1, 2, figsize=(9.4, 3.5))
    ax[0].plot(d["t_us"], d["h"], color=BLUE)
    ax[0].set_xlabel("time (µs)")
    ax[0].set_ylabel("distance from the valley (v)")
    ax[0].set_title("Released 0.1 v up the outer wall")
    ax[1].plot(p["amp"], p["law"], color=ORANGE, label="small-swing law, 1 − ¾(A/v)²")
    ax[1].plot(p["amp"], p["exact"], color=BLUE, label="exact motion in the hat")
    ax[1].plot(p["amp"], p["circuit"], "o", color=BLUE, ms=8, mec="white", mew=1.2, label="kronspice circuit")
    ax[1].set_xlabel("size of the swing A (v)")
    ax[1].set_ylabel("ringing (kHz)")
    ax[1].set_title("The bigger the swing, the lower the pitch")
    ax[1].legend(loc="lower left", fontsize=8.5)
    fig.tight_layout()
    save(fig, "ringing.png")


def fig_three():
    d = data("threephase.csv")
    fig, ax = plt.subplots(figsize=(9.4, 2.7))
    for k, c in enumerate((BLUE, ORANGE, AQUA)):
        ax.plot(d["t_us"], d[f"v{k}"], color=c, label=f"branch {k + 1}")
    ax.set_xlabel("time (µs)")
    ax.set_ylabel("voltage (V)")
    ax.set_ylim(-6.2, 6.2)
    ax.legend(ncol=3, loc="upper right", fontsize=8.5)
    ax.set_title("The field walking round the valley is a balanced three-phase voltage")
    save(fig, "threephase.png")


def fig_mass():
    d = data("dispersion.csv")
    fig = plt.figure(figsize=(9.4, 4.4))
    ax = fig.add_axes([0.0, 0.0, 0.5, 0.95])
    bare(ax, "Valley motion (top rail) and electric field (bottom rail)")
    xs = [0, 1.9, 3.8]
    for i, x in enumerate(xs):
        part(ax, (x, 1.6), (x, 0), "C", "$C_0$", off=0.42)
        if i < 2:
            part(ax, (x, 1.6), (xs[i + 1], 1.6), "L", "L", off=0.35, color=BLUE)
            part(ax, (x, 0), (xs[i + 1], 0), "C", "$C_E$", off=-0.4, color=ORANGE)
    wire(ax, (1.9, 0), (1.9, -0.5))
    ax.plot([1.9, 2.3], [-0.5, -0.85], color=INK, lw=1.8)
    ax.plot(1.9, -0.5, "o", color=INK, ms=4)
    ax.plot(1.9, -1.0, "o", color=INK, ms=4)
    wire(ax, (1.9, -1.0), (1.9, -1.2))
    ground(ax, (1.9, -1.2))
    ax.text(2.5, -0.68, "closed on every cell: no mass\nopen: the wave is heavy", va="center", fontsize=8.5)
    ax.set_xlim(-0.8, 5.4)
    ax.set_ylim(-1.6, 2.2)
    ax = fig.add_axes([0.58, 0.14, 0.41, 0.74])
    k = np.linspace(0, 1, 200)
    s = 4 * 2 * np.sin(np.pi * k / 2) / 2  # s/(2)·(1/√(LC))/m with m = 0.5/√(LC)
    ax.plot(k, s, color=BLUE, lw=1.5)
    ax.plot(k, np.sqrt(s**2 + 1), color=ORANGE, lw=1.5)
    for w, c, mk, ms, lab in ((1, BLUE, "o", 8, "light alone"), (0, "white", ".", 4, "valley motion alone"),
                              (3, ORANGE, "o", 8, "light in the settled field"),
                              (2, "white", ".", 4, "valley motion + electric field")):
        m = d["wave"] == w
        if c == "white":
            ax.plot(d["k"][m], d["circuit"][m], mk, color=INK, ms=ms, label=lab, zorder=5)
        else:
            ax.plot(d["k"][m], d["circuit"][m], mk, color=c, ms=ms, label=lab, zorder=4)
    ax.axhline(1, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.text(0.99, 1.06, "mass", ha="right", color=MUTED, fontsize=8.5)
    ax.set_ylim(0, 4.4)
    ax.set_xlim(0, 1)
    ax.set_xlabel("wave number (π per cell)")
    ax.set_ylabel("frequency (in units of the mass)")
    ax.set_title("kronspice resonances (dots), formula (lines)")
    ax.annotate("both massless waves", (0.3, 1.82), (0.42, 0.95), fontsize=8.5, color=INK, va="top",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.annotate("both heavy waves", (0.3, 2.08), (0.04, 3.1), fontsize=8.5, color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    save(fig, "mass.png")


def fig_wz():
    d = data("wz_vs_v.csv")
    fig = plt.figure(figsize=(9.4, 3.6))
    ax = fig.add_axes([0, 0, 0.52, 0.92])
    bare(ax, "One coil value, used three times")
    for x, n in ((0, "W, first"), (1.7, "W, second")):
        wire(ax, (x, 1.5), (x + 0.75, 1.5))
        part(ax, (x, 1.5), (x, 0), "C")
        part(ax, (x + 0.75, 1.5), (x + 0.75, 0), "L", color=BLUE)
        wire(ax, (x, 0), (x + 0.75, 0))
        ground(ax, (x + 0.375, 0))
        ax.text(x + 0.37, 1.78, n, ha="center", fontsize=8.5)
    part(ax, (3.6, 1.5), (3.6, 0), "C")
    part(ax, (5.5, 1.5), (5.5, 0), "C", color=ORANGE)
    part(ax, (3.6, 1.5), (5.5, 1.5), "L", color=BLUE)
    wire(ax, (3.6, 0), (5.5, 0))
    ground(ax, (4.55, 0))
    ax.text(4.55, 1.9, "Z: the two ends swing against each other\nphoton: they rise and fall together", ha="center", fontsize=8.5)
    ax.text(3.85, 0.74, "1/g²", va="center", fontsize=8.5)
    ax.text(5.25, 0.74, "1/g′²", va="center", ha="right", fontsize=8.5)
    ax.text(0.0, -0.62, "blue: 4/v², the settled field", fontsize=8.5)
    ax.set_xlim(-0.4, 6.4)
    ax.set_ylim(-0.8, 2.5)
    ax = fig.add_axes([0.6, 0.15, 0.39, 0.72])
    x = np.array([0, 320.0])
    v0, w0, z0 = d["v"][4], d["w"][4], d["z"][4]
    ax.plot(x, x * z0 / v0, color=ORANGE, lw=1.2)
    ax.plot(x, x * w0 / v0, color=BLUE, lw=1.2)
    ax.plot(d["v"], d["z"], "o", color=ORANGE, ms=8, mec="white", label="Z")
    ax.plot(d["v"], d["w"], "o", color=BLUE, ms=8, mec="white", label="W")
    ax.axvline(v0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.text(v0 - 5, 4, "our universe,\n246 GeV", ha="right", fontsize=8.5, color=MUTED)
    ax.set_xlim(0, 330)
    ax.set_ylim(0, 125)
    ax.set_xlabel("field strength (GeV)")
    ax.set_ylabel("circuit tone (kHz = GeV)")
    ax.set_title("Mass follows the field")
    ax.legend(loc="upper left", fontsize=8.5)
    save(fig, "wz.png")


def fig_atom():
    d = data("atom.csv")
    fig, ax = plt.subplots(figsize=(9.4, 3.6))
    m = np.logspace(np.log10(0.004), np.log10(0.6), 100)
    ax.loglog(m, 0.0529177 * 0.51099895 / m, color=ORANGE, label="formula, 1/mass")
    ax.loglog(d["me"], d["nm"], "o", color=BLUE, ms=8, mec="white", mew=1.2, label="Kron's network, atom in a 3.18 nm box")
    ax.annotate("real electron\n0.511 MeV, 0.0529 nm", (0.511, 0.0529), (0.2, 0.034), fontsize=8.5, ha="center",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.annotate("shown in the short\n0.192 MeV, 0.141 nm", (0.192, 0.1408), (0.33, 0.33), fontsize=8.5, ha="center",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.text(0.0045, 0.42, "cloud fills the box:\nthe nucleus no longer holds it", fontsize=8.5)
    ax.set_ylim(0.025, 8)
    ax.set_xlabel("electron mass (MeV)")
    ax.set_ylabel("atom radius (nm)")
    ax.set_title("Take the electron's mass away and the atom comes apart")
    ax.legend(loc="upper right", fontsize=8.5)
    save(fig, "atom.png")


def fig_vortex():
    d = data("vortex.csv")
    n = int(round(math.sqrt(len(d["x"]))))
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.9), gridspec_kw={"width_ratios": [1, 1.1], "wspace": 0.45})
    cm = LinearSegmentedColormap.from_list("b", ["#ffffff", "#cde2fb", BLUE])
    e = n / 2
    im = a.imshow(d["f"].reshape(n, n).T, origin="lower", extent=(-e, e, -e, e), cmap=cm, vmin=0, vmax=1)
    k = (np.round(d["x"] - 0.5) % 2 == 0) & (np.round(d["y"] - 0.5) % 2 == 0)
    a.quiver(d["x"][k], d["y"][k], d["fx"][k], d["fy"][k], pivot="mid", scale=15, width=0.006, color=INK)
    a.grid(False)
    a.set_xlabel("cells")
    a.set_ylabel("cells")
    a.set_title("400 hats; arrows: the field's direction")
    fig.colorbar(im, ax=a, label="field strength (v)", fraction=0.046)
    o = np.argsort(d["r"])
    b.plot(d["r"][o], d["round"][o], color=ORANGE, label="round vortex, exact equation")
    b.plot(d["r"], d["f"], "o", color=BLUE, ms=4, mec="white", mew=0.5, label="kronspice cells")
    b.set_xlim(0, 5.2)
    b.set_ylim(0, 1.05)
    b.set_xlabel("distance from the middle (healing lengths)")
    b.set_ylabel("field strength (v)")
    b.set_title("The void in the middle")
    b.legend(loc="lower right", fontsize=8.5)
    save(fig, "vortex.png")


if __name__ == "__main__":
    for f in (fig_hat, fig_fall, fig_ring, fig_three, fig_mass, fig_wz, fig_atom, fig_vortex):
        f()
