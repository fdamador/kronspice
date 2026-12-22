# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figures for examples/zeta_resonance from the CSVs the run writes.

python3 examples/zeta_resonance/viz/plot_zeta.py
"""
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Arc  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
COL = ["#2a6fb0", "#d0703c", "#4a9a5b", "#8a5fb0", "#b03a48", "#777777"]
SETS = {0: "zeros, t < 1000", 1: "zeros, 1000 < t < 3000", 2: "networks, L and C", 3: "networks with gyrators"}
REF = {"Poisson": 2 * math.log(2) - 1, "GOE": 0.5307, "GUE": 0.5996}


def rows(name):
    with open(os.path.join(ROOT, "data", name), newline="") as f:
        return list(csv.DictReader(f))


def col(rs, key):
    return [float(r[key]) for r in rs]


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, name), dpi=150)
    plt.close(fig)


def hardy():
    rs = rows("hardy_z.csv")
    t, z = col(rs, "t"), col(rs, "Z")
    zeros = [x for x in col(rows("zeros.csv"), "t") if x < 60]
    fig, ax = plt.subplots(figsize=(7.5, 3.2))
    ax.axhline(0, color="#999999", lw=0.8)
    ax.plot(t, z, color=COL[0], lw=1.3, label="Z(t) = e$^{i\\theta(t)}$ ζ(½ + it)")
    ax.plot(zeros, [0] * len(zeros), "o", color=COL[1], ms=5, label="zeros (sign changes)")
    for k, x in enumerate(zeros[:3]):
        ax.annotate(f"{x:.6f}", (x, 0), xytext=(x + 0.6, 1.2 + 0.4 * k), fontsize=7,
                    arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6))
    ax.set_xlabel("t (height on the critical line)")
    ax.set_ylabel("Z(t)")
    ax.set_xlim(10, 60)
    ax.legend(fontsize=8, loc="lower left")
    save(fig, "hardy_z.png")


def ladder_circuit():
    """Schematic of the ladder: three sections and the last, with the drive."""
    fig, ax = plt.subplots(figsize=(7.5, 2.8))
    ax.set_axis_off()
    y0, y1 = 0.0, 2.0  # ground rail, node rail

    def inductor_h(x0, x1, y):
        n = 4
        w = (x1 - x0) / n
        for k in range(n):
            ax.add_patch(Arc((x0 + w * (k + 0.5), y), w, w * 1.2, theta1=0, theta2=180, lw=1.2, color="k"))

    def inductor_v(x, ya, yb):
        n = 4
        h = (yb - ya) / n
        for k in range(n):
            ax.add_patch(Arc((x, ya + h * (k + 0.5)), h * 1.2, h, theta1=-90, theta2=90, lw=1.2, color="k"))

    def capacitor_v(x, ya, yb):
        ym = 0.5 * (ya + yb)
        ax.plot([x, x], [ya, ym - 0.08], "k", lw=1.2)
        ax.plot([x, x], [ym + 0.08, yb], "k", lw=1.2)
        ax.plot([x - 0.18, x + 0.18], [ym - 0.08] * 2, "k", lw=1.6)
        ax.plot([x - 0.18, x + 0.18], [ym + 0.08] * 2, "k", lw=1.6)

    def resistor_v(x, ya, yb):
        ym = 0.5 * (ya + yb)
        ax.plot([x, x], [ya, ym - 0.25], "k", lw=1.2)
        ax.plot([x, x], [ym + 0.25, yb], "k", lw=1.2)
        zx = [x, x - 0.1, x + 0.1, x - 0.1, x + 0.1, x]
        zy = [ym - 0.25 + 0.1 * k for k in range(6)]
        ax.plot(zx, zy, "k", lw=1.0)

    xs = [1.5, 4.0, 6.5, 9.8]
    labels = ["1", "2", "3", "N"]
    ax.plot([0.2, xs[-1] + 0.9], [y0, y0], "k", lw=1.2)
    for k, x in enumerate(xs):
        ax.plot(x, y1, "ko", ms=3)
        ax.text(x, y1 + 0.35, f"n{labels[k]}", ha="center", fontsize=8)
        capacitor_v(x - 0.45, y0, y1 - 0.0)
        inductor_v(x, y0 + 0.4, y1 - 0.4)
        ax.plot([x, x], [y0, y0 + 0.4], "k", lw=1.2)
        ax.plot([x, x], [y1 - 0.4, y1], "k", lw=1.2)
        resistor_v(x + 0.45, y0, y1)
        ax.plot([x - 0.45, x + 0.45], [y1, y1], "k", lw=1.2)
        if k < 2:
            ax.plot([x + 0.45, x + 0.8], [y1, y1], "k", lw=1.2)
            inductor_h(x + 0.8, xs[k + 1] - 0.8, y1)
            ax.plot([xs[k + 1] - 0.8, xs[k + 1] - 0.45], [y1, y1], "k", lw=1.2)
            ax.text(0.5 * (x + xs[k + 1]), y1 + 0.5, f"LS{k + 1}", ha="center", fontsize=8)
    ax.text(0.5 * (xs[2] + xs[3]), y1, "· · ·", ha="center", va="center", fontsize=14)
    ax.plot([xs[2] + 0.45, xs[2] + 1.0], [y1, y1], "k", lw=1.2)
    ax.plot([xs[3] - 1.0, xs[3] - 0.45], [y1, y1], "k", lw=1.2)
    ax.text(xs[0] - 0.45, y0 - 0.35, "C", ha="center", fontsize=8)
    ax.text(xs[0], y0 - 0.35, "LG", ha="center", fontsize=8)
    ax.text(xs[0] + 0.45, y0 - 0.35, "RG", ha="center", fontsize=8)
    # drive
    ax.add_patch(plt.Circle((0.5, 1.0), 0.28, fill=False, lw=1.2))
    ax.annotate("", xy=(0.5, 1.2), xytext=(0.5, 0.8), arrowprops=dict(arrowstyle="->", lw=1.0))
    ax.plot([0.5, 0.5], [y0, 0.72], "k", lw=1.2)
    ax.plot([0.5, 0.5, xs[0] - 0.45], [1.28, y1, y1], "k", lw=1.2)
    ax.text(0.05, 1.0, "1 A\nAC", ha="center", va="center", fontsize=7)
    ax.plot([5.0, 5.0], [y0, y0 - 0.15], "k", lw=1.2)
    for k, w in enumerate([0.4, 0.26, 0.12]):
        ax.plot([5.0 - w / 2, 5.0 + w / 2], [y0 - 0.15 - 0.08 * k] * 2, "k", lw=1.2)
    ax.set_xlim(-0.2, 10.8)
    ax.set_ylim(-0.6, 2.9)
    ax.set_aspect("equal")
    save(fig, "ladder_circuit.png")


def ladder_ac():
    ac = rows("ladder_ac.csv")
    f = col(ac, "f_Hz")
    zr, zi = col(ac, "Z_re"), col(ac, "Z_im")
    mag = [math.hypot(a, b) for a, b in zip(zr, zi)]
    res = rows("ladder_resonances.csv")
    fk = col(res, "f_Hz")
    fig, axs = plt.subplots(2, 1, figsize=(7.5, 5.6), gridspec_kw={"height_ratios": [1.3, 1]})
    ax = axs[0]
    ax.semilogy([x / 1e3 for x in f], mag, color=COL[0], lw=0.8)
    for x in fk:
        ax.axvline(x / 1e3, color=COL[1], lw=0.4, alpha=0.6)
    ax.set_xlabel("frequency (kHz)")
    ax.set_ylabel("|Z(n1)| (Ω), kronspice AC")
    ax.set_title("Driving-point impedance; orange lines: ω$_k$ = √(κ(t$_k$ + shift)/C) of the 50 zeros", fontsize=9)
    # Foster reactance over the first five modes
    ax = axs[1]
    lim = 0.5 * (fk[4] + fk[5])
    xs = [(x / 1e3, b) for x, b in zip(f, zi) if x < lim]
    ax.plot([a for a, _ in xs], [b for _, b in xs], color=COL[2], lw=1.0)
    for x in fk[:5]:
        ax.axvline(x / 1e3, color=COL[1], lw=0.6, alpha=0.7)
    ax.set_yscale("symlog", linthresh=1e-1)
    ax.axhline(0, color="#999999", lw=0.6)
    ax.set_xlabel("frequency (kHz)")
    ax.set_ylabel("X = Im Z (Ω)")
    ax.set_title("Foster's reactance: X rises between poles (resonances) through zeros (antiresonances)", fontsize=9)
    save(fig, "ladder_ac.png")


def ladder_errors():
    res = rows("ladder_resonances.csv")
    k = col(res, "k")
    z = col(res, "zero")
    em = [max(abs(a - b), 1e-16) for a, b in zip(col(res, "matrix"), z)]
    ea = [max(abs(a - b), 1e-16) for a, b in zip(col(res, "ac"), z)]
    fig, ax = plt.subplots(figsize=(7.5, 3.0))
    ax.semilogy(k, ea, "o", ms=3.5, color=COL[0], label="kronspice AC peak → height")
    ax.semilogy(k, em, "s", ms=3, color=COL[2], label="network matrix (Sturm bisection; exact 0 drawn at 1e-16)")
    ax.set_xlabel("zero k")
    ax.set_ylabel("|recovered − t$_k$|")
    ax.set_ylim(1e-16, 1e-7)
    ax.legend(fontsize=8)
    save(fig, "ladder_errors.png")


def ladder_values():
    el = rows("ladder_elements.csv")
    i = col(el, "i")
    fig, axs = plt.subplots(1, 2, figsize=(7.5, 3.0))
    axs[0].plot(i, col(el, "a"), "o-", ms=3, color=COL[0], label="a$_i$ (diagonal)")
    axs[0].plot(i[:-1], col(el, "b")[:-1], "s-", ms=3, color=COL[1], label="b$_i$ (off-diagonal)")
    axs[0].set_xlabel("node i")
    axs[0].set_title("Jacobi matrix from the zeros", fontsize=9)
    axs[0].legend(fontsize=8)
    axs[1].plot(i[:-1], [x * 1e6 for x in col(el, "L_series_H")[:-1]], "s-", ms=3, color=COL[1], label="series L")
    axs[1].plot(i, [x * 1e6 for x in col(el, "L_ground_H")], "o-", ms=3, color=COL[2], label="ground L")
    axs[1].set_xlabel("node i")
    axs[1].set_ylabel("µH")
    axs[1].set_title("Inductors (C = 1 µF at every node)", fontsize=9)
    axs[1].legend(fontsize=8)
    save(fig, "ladder_values.png")


def spacings():
    s = col(rows("spacings_zeros.csv"), "s")
    x = [k * 0.02 for k in range(0, 176)]
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    ax.hist(s, bins=40, range=(0, 3.5), density=True, color="#c9d9ec", edgecolor="#7f9fc4",
            label=f"zeros, {len(s)} unfolded spacings")
    ax.plot(x, [math.exp(-v) for v in x], color=COL[5], lw=1.3, label="Poisson e$^{-s}$")
    ax.plot(x, [math.pi / 2 * v * math.exp(-math.pi * v * v / 4) for v in x], color=COL[2], lw=1.3,
            label="GOE (Wigner surmise)")
    ax.plot(x, [32 / math.pi ** 2 * v * v * math.exp(-4 * v * v / math.pi) for v in x], color=COL[1], lw=1.6,
            label="GUE (Wigner surmise)")
    ax.set_xlabel("spacing s (unit mean)")
    ax.set_ylabel("P(s)")
    ax.legend(fontsize=8)
    save(fig, "spacings.png")


def p_ratio(r, beta):
    """Atas et al. 2013 surmise for r̃ = min(r, 1/r) on [0, 1]."""
    if beta == 0:
        return 2 / (1 + r) ** 2
    z = 8 / 27 if beta == 1 else 4 * math.pi / (81 * math.sqrt(3))
    return 2 / z * (r + r * r) ** beta / (1 + r + r * r) ** (1 + 1.5 * beta)


def ratio_dist():
    rs = rows("ratios.csv")
    by = {}
    for r in rs:
        by.setdefault(int(float(r["set"])), []).append(float(r["r"]))
    zeros = by.get(0, []) + by.get(1, [])
    x = [k / 200 for k in range(201)]
    fig, axs = plt.subplots(1, 3, figsize=(7.5, 2.9), sharey=True)
    for ax, (data, title) in zip(axs, [(by.get(2, []), "networks, L and C"),
                                       (by.get(3, []), "networks with gyrators"),
                                       (zeros, "zeta zeros")]):
        ax.hist(data, bins=20, range=(0, 1), density=True, color="#e3e3e3", edgecolor="#999999")
        ax.plot(x, [p_ratio(v, 0) for v in x], color=COL[5], lw=1.0, label="Poisson")
        ax.plot(x, [p_ratio(v, 1) for v in x], color=COL[2], lw=1.3, label="GOE")
        ax.plot(x, [p_ratio(v, 2) for v in x], color=COL[1], lw=1.3, label="GUE")
        ax.set_title(f"{title} ({len(data)})", fontsize=9)
        ax.set_xlabel("r̃")
    axs[0].set_ylabel("P(r̃)")
    axs[0].legend(fontsize=7)
    save(fig, "ratio_dist.png")


def ratio_summary():
    rs = rows("ratio_summary.csv")
    fig, ax = plt.subplots(figsize=(7.5, 2.8))
    for name, v in REF.items():
        ax.axvline(v, color={"Poisson": COL[5], "GOE": COL[2], "GUE": COL[1]}[name], lw=1.0, ls="--")
        ax.text(v, 4.35, name, ha="center", fontsize=8)
    for k, r in enumerate(rs):
        s = int(float(r["set"]))
        ax.errorbar(float(r["mean"]), 3 - k, xerr=float(r["sem"]), fmt="o", color=COL[0] if s < 2 else COL[3],
                    capsize=3, ms=5)
    ax.set_yticks([3 - k for k in range(len(rs))])
    ax.set_yticklabels([SETS[int(float(r["set"]))] for r in rs], fontsize=8)
    ax.set_xlabel("mean spacing ratio ⟨r̃⟩ (± standard error)")
    ax.set_xlim(0.36, 0.66)
    ax.set_ylim(-0.6, 4.7)
    save(fig, "ratio_summary.png")


def smith():
    """The driving-point locus on the Smith chart (reference z0 chosen in the
    impedance's range): a lossless one-port stays on the rim."""
    ac = rows("ladder_ac.csv")
    z0 = 1.0
    gr, gi = [], []
    for r in ac:
        z = complex(float(r["Z_re"]), float(r["Z_im"]))
        g = (z - z0) / (z + z0)
        gr.append(g.real)
        gi.append(g.imag)
    fig, ax = plt.subplots(figsize=(4.2, 4.2))
    t = [k * 2 * math.pi / 360 for k in range(361)]
    ax.plot([math.cos(a) for a in t], [math.sin(a) for a in t], color="#999999", lw=0.8)
    for rn in (0.2, 1, 5):  # constant-resistance circles
        c, rad = rn / (1 + rn), 1 / (1 + rn)
        ax.plot([c + rad * math.cos(a) for a in t], [rad * math.sin(a) for a in t], color="#dddddd", lw=0.6)
    ax.axhline(0, color="#dddddd", lw=0.6)
    # dots, not a line: consecutive sweep points can sit far apart on the
    # rim, and a line between them would cut across the chart
    ax.plot(gr, gi, ".", color=COL[0], ms=1.5)
    rmin = min(math.hypot(a, b) for a, b in zip(gr, gi))
    ax.text(0, -1.2, f"all {len(gr)} sweep points: |Γ| ≥ {rmin:.6f}", ha="center", fontsize=8)
    ax.set_aspect("equal")
    ax.set_xlim(-1.08, 1.08)
    ax.set_ylim(-1.3, 1.08)
    ax.set_title("Driving point on the Smith chart (z$_0$ = 1 Ω)", fontsize=9)
    ax.set_axis_off()
    save(fig, "smith.png")


if __name__ == "__main__":
    hardy()
    ladder_circuit()
    ladder_ac()
    ladder_errors()
    ladder_values()
    spacings()
    ratio_dist()
    ratio_summary()
    smith()
    print("figures written to", HERE)
