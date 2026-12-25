# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figures and animations for examples/double_hull.

Data: go run ./examples/double_hull -data examples/double_hull/viz/data
Then: python examples/double_hull/viz/plot_double_hull.py

Figures (viz/):
  fig1_ring.png          gap voltage around the hull, travelling and standing (1 kW)
  fig2_multipactor.png   growth per impact over (V_rf, bias), as-received copper
  fig3_ringup.png        growth along the ring-up, both coppers, three biases
  fig4_trajectories.png  the worst-phase electron, unbiased and at 500 V bias
  fig5_limits.png        Kilpatrick's limit with the designs; the GA run
Animations (viz/):
  hull_wave.gif          the gap voltage around the hull, travelling vs standing
  multipactor.gif        electrons crossing the gap, unbiased vs 500 V bias
"""
import csv
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import LogNorm, TwoSlopeNorm

here = os.path.dirname(os.path.abspath(__file__))
data = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "data")
out = sys.argv[2] if len(sys.argv) > 2 else here
TEAL, ORANGE, INK, QUIET, RED, BLUE, PURPLE = "#127b8a", "#d9772b", "#1b1b1f", "#5b5b66", "#b03a48", "#2a6fb0", "#7a4fa3"
F = 37.685e6   # mode-4 resonance of the example hull [Hz]
R_IN, GAP = 5.0, 0.1


def load(name):
    with open(os.path.join(data, name), newline="") as f:
        rd = csv.DictReader(f)
        rows = [{k: float(v) for k, v in r.items()} for r in rd]
    return {k: np.array([r[k] for r in rows]) for k in rows[0]}


ring = load("ring.csv")
mp = load("mp_map.csv")
ru = load("ringup.csv")
tr = load("trajectories.csv")
kp = load("kilpatrick.csv")
ga = load("ga.csv")
vt = ring["trav_re"] + 1j * ring["trav_im"]
vs = ring["stand_re"] + 1j * ring["stand_im"]
th = ring["theta"]


def save(fig, name):
    fig.savefig(os.path.join(out, name), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


# Figure 1: the ring.
fig = plt.figure(figsize=(11, 4.6))
ax = fig.add_subplot(1, 2, 1, projection="polar")
thc = np.append(th, th[0])
for v, col, lab in [(vt, TEAL, "travelling: |V| 1681–1683 V"), (vs, ORANGE, "standing: 0 to 2379 V")]:
    ax.plot(thc, np.append(abs(v), abs(v[0])), color=col, lw=1.6, label=lab)
for k, lab in [(0, "A1"), (6, "A2"), (48, "B1"), (54, "B2")]:
    ax.plot(th[k], 2600, "v", color=INK, ms=6)
    ax.text(th[k], 2900, lab, ha="center", va="center", fontsize=8)
ax.set_ylim(0, 3100)
ax.set_rlabel_position(112)
ax.set_title("(a) RF gap amplitude round the hull [V]", fontsize=9, loc="left")
ax.legend(loc="lower left", bbox_to_anchor=(-0.15, -0.18), fontsize=8)
ax2 = fig.add_subplot(1, 2, 2)
deg = np.degrees(th)
for ph in np.linspace(0, 2 * math.pi, 5)[:-1]:
    ax2.plot(deg, np.real(vt * np.exp(1j * ph)), color=TEAL, lw=0.9, alpha=0.35 + 0.1 * ph)
    ax2.plot(deg, np.real(vs * np.exp(1j * ph)), color=ORANGE, lw=0.9, alpha=0.35 + 0.1 * ph)
ax2.plot([], [], color=TEAL, label="travelling (moves round the hull)")
ax2.plot([], [], color=ORANGE, label="standing (8 nodes fixed)")
ax2.set_xlabel("angle round the hull [°]")
ax2.set_ylabel("gap voltage at four instants [V]")
ax2.set_xlim(0, 360)
ax2.grid(alpha=0.25)
ax2.legend(fontsize=8, loc="lower right")
ax2.set_title("(b) mode 4 at 37.685 MHz, Q 9410, 1 kW from four radiators", fontsize=9, loc="left")
save(fig, "fig1_ring.png")

# Figure 2: multipactor map.
vr = np.unique(mp["vrf"])
vb = np.unique(mp["vdc"])
G = mp["growth"].reshape(len(vr), len(vb)).T
fig, ax = plt.subplots(figsize=(8.6, 5))
Gp = np.clip(G, 1e-2, None)
pc = ax.pcolormesh(vr, vb, Gp, norm=TwoSlopeNorm(vmin=0, vcenter=1, vmax=2.1), cmap="RdBu_r", shading="nearest")
ax.contour(vr, vb, G, levels=[1], colors=INK, linewidths=1.2)
cb = fig.colorbar(pc, ax=ax)
cb.set_label("mean secondary yield per impact (> 1 grows)")
ax.axvline(1682, color=TEAL, lw=1.2, ls="--")
ax.text(1700, 1900, "1 kW travelling\n1682 V", color=TEAL, fontsize=8, va="top")
ax.axvline(2379, color=ORANGE, lw=1.2, ls="--")
ax.text(2397, 1900, "standing\nantinode\n2379 V", color=ORANGE, fontsize=8, va="top")
ax.axhline(500, color=INK, lw=0.8, ls=":")
ax.text(40, 520, "500 V: least bias that clears the ring-up", fontsize=8)
ax.set_xlabel("RF gap amplitude V$_{rf}$ [V]")
ax.set_ylabel("DC bias [V]")
ax.set_title("Two-surface multipactor in the 10 cm copper gap at 37.7 MHz (as received, Baglin et al. 2002)\n"
             "black line: growth = 1; red bands are resonant zones the ring-up passes through", fontsize=9, loc="left")
save(fig, "fig2_multipactor.png")

# Figure 3: ring-up.
fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for ax, pre, name in [(axs[0], "recv", "as received (δmax 2.03)"), (axs[1], "cond", "conditioned (δmax 1.13)")]:
    for b, col in [(0, RED), (250, PURPLE), (500, BLUE)]:
        ax.plot(ru["vrf"], ru[f"{pre}_{b}"], color=col, lw=1.2, label=f"bias {b} V")
    ax.axhline(1, color=INK, lw=0.8, ls="--")
    ax.axvline(1682, color=TEAL, lw=0.8, ls=":")
    ax.set_xlabel("RF amplitude reached during ring-up [V]")
    ax.set_title(f"copper, {name}", fontsize=9, loc="left")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
axs[0].set_ylabel("growth per impact (worst launch phase)")
save(fig, "fig3_ringup.png")

# Figure 4: trajectories.
T = 1 / F
fig, axs = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True)
for ax, c, title in [(axs[0], 0, "no bias: resonant, every crossing half a period, δ ≈ 2.03 per impact"),
                     (axs[1], 1, "500 V bias: even the worst launch strikes the outer hull twice, then its secondaries are "
                                 "pulled back at 2 eV (δ 0.05 each)")]:
    m = tr["case"] == c
    t, x, imp, pop = tr["t"][m] / T, tr["x_over_d"][m], tr["impact"][m] > 0, tr["population"][m]
    ax.plot(t, x, color=TEAL, lw=1.1)
    sc = ax.scatter(t[imp], x[imp], c=np.log2(pop[imp]), cmap="viridis", s=40, zorder=3, edgecolor=INK, lw=0.4)
    ti_, xi_, pi_ = t[imp], x[imp], pop[imp]
    keep = list(range(len(ti_))) if c == 0 else [0, 1, len(ti_) - 1]
    for j in sorted(set(keep)):
        ti, xi, pi = ti_[j], xi_[j], pi_[j]
        ax.text(ti + (0.12 if c == 1 and j == len(ti_) - 1 else 0), 1.12 if xi > 0.5 else -0.2, f"{pi:.2g}", ha="center", fontsize=7)
    ax.set_ylim(-0.35, 1.3)
    ax.set_ylabel("x / d")
    ax.set_title(title, fontsize=9, loc="left")
    ax.grid(alpha=0.25)
axs[1].set_xlabel("time after launch [RF periods]  (labels: electrons per launched electron)")
fig.suptitle(f"The worst-phase electron at V$_{{rf}}$ = {tr['vrf'][0]:.0f} V (the worst unbiased amplitude of the ring-up)", fontsize=10)
save(fig, "fig4_trajectories.png")

# Figure 5: Kilpatrick and the GA.
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
ax = axs[0]
ax.loglog(kp["f"] / 1e6, kp["E"] / 1e6, color=INK, lw=1.4, label="Kilpatrick limit")
ax.loglog([37.685], [(2500 + 2379) / 0.1 / 1e6], "o", color=ORANGE, label="example, standing + 2.5 kV")
ax.loglog([9.09], [19963 / 0.470 / 1e6], "s", color=TEAL, label="evolved 20 kV design")
ax.set_xlabel("frequency [MHz]")
ax.set_ylabel("peak gap field [MV/m]")
ax.grid(alpha=0.25, which="both")
ax.legend(fontsize=8)
ax.set_title("(a) RF sparking limit (Kilpatrick 1957, Boyd 1982)", fontsize=9, loc="left")
ax = axs[1]
_, first = np.unique(ga["gen"], return_index=True)
g = {k: v[first] for k, v in ga.items()}
ax.plot(g["gen"], g["best"], "o-", color=TEAL, label="best fitness")
ax.plot(g["gen"], g["mean"], "s-", color=QUIET, ms=4, label="population mean")
ax.set_yscale("log")
ax.set_xlabel("generation")
ax.set_ylabel("fitness (lower is better)")
ax.grid(alpha=0.25, which="both")
ax.legend(fontsize=8, loc="upper right")
b = {k: v[-1] for k, v in g.items()}
ax.text(0.03, 0.05, f"best: gap {b['gap']:.3f} m, mode {b['mode']:.0f},\nRF {b['pin']:.0f} W, bias {b['vdc']:.0f} V",
        transform=ax.transAxes, fontsize=8)
ax.set_title("(b) GA: 20 kV peak, ≥ 5 kV RF, least RF power, no multipactor", fontsize=9, loc="left")
save(fig, "fig5_limits.png")

# Animation 1: the hull wave (top view, gap drawn 10× wider).
NF = 48
fig, axs = plt.subplots(1, 2, figsize=(9, 4.6))
wid = 1.2
rr = np.array([R_IN, R_IN + wid])
thg = np.append(th, 2 * math.pi) - math.pi / float(len(th))
vmax = 2400
meshes = []
for ax, v, name in [(axs[0], vt, "travelling wave (1 kW)"), (axs[1], vs, "standing wave (1 kW)")]:
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.set_xlim(-7, 7)
    ax.set_ylim(-7, 7)
    ax.add_patch(plt.Circle((0, 0), R_IN, color="#d8d8de"))
    TH, RR = np.meshgrid(thg, rr)
    X, Y = RR * np.cos(TH), RR * np.sin(TH)
    m = ax.pcolormesh(X, Y, np.zeros((1, len(th))), cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="flat")
    meshes.append((m, v))
    for k, lab in [(0, "A1"), (6, "A2"), (48, "B1"), (54, "B2")]:
        a = th[k]
        ax.plot(6.6 * math.cos(a), 6.6 * math.sin(a), "o", color=INK, ms=4)
        ax.text(6.95 * math.cos(a), 6.95 * math.sin(a), lab, fontsize=7, ha="center", va="center")
    ax.set_title(name, fontsize=10)
    ax.text(0, 0, "inner hull\n(gap drawn 12× wide)", ha="center", va="center", fontsize=8, color=QUIET)
fig.colorbar(meshes[0][0], ax=axs, shrink=0.7, label="gap voltage [V]")
lab = fig.text(0.42, 0.04, "", ha="center", fontsize=9)


def draw_wave(fi):
    ph = 2 * math.pi * fi / NF
    for m, v in meshes:
        m.set_array(np.real(v * np.exp(1j * ph)).reshape(1, -1).ravel())
    lab.set_text(f"phase {360 * fi / NF:5.1f}°  (one RF period = {1e9 / F:.1f} ns)")
    return []


FuncAnimation(fig, draw_wave, frames=NF, interval=80).save(os.path.join(out, "hull_wave.gif"), writer=PillowWriter(fps=12), dpi=80)
plt.close(fig)
print("wrote hull_wave.gif")

# Animation 2: multipactor electrons (side view of the gap).
NF = 160
fig, axs = plt.subplots(1, 2, figsize=(9, 4.4))
cases = []
tmax = max(tr["t"][tr["case"] == c].max() for c in (0, 1))
for ax, c, name in [(axs[0], 0, "no bias"), (axs[1], 1, "500 V bias")]:
    m = tr["case"] == c
    t, x, imp, pop = tr["t"][m], tr["x_over_d"][m], tr["impact"][m] > 0, tr["population"][m]
    ax.set_xlim(-0.6, 0.6)
    ax.set_ylim(-0.12, 1.12)
    ax.axhspan(-0.12, 0, color="#b87333")
    ax.axhspan(1, 1.12, color="#b87333")
    ax.text(0, -0.06, "inner hull", ha="center", va="center", fontsize=8, color="white")
    ax.text(0, 1.06, "outer hull", ha="center", va="center", fontsize=8, color="white")
    ax.set_xticks([])
    ax.set_ylabel("x / d")
    ax.set_title(name, fontsize=10)
    sc = ax.scatter([], [], s=12, color=PURPLE)
    txt = ax.text(0.03, 0.14, "", transform=ax.transAxes, fontsize=8, bbox=dict(fc="white", ec=QUIET, lw=0.5))
    rng = np.random.default_rng(1 + c)
    cases.append(dict(t=t, x=x, imp=imp, pop=pop, sc=sc, txt=txt, jit=rng.uniform(-0.5, 0.5, 400)))
efield = fig.text(0.5, 0.02, "", ha="center", fontsize=9)


def draw_mp(fi):
    tt = tmax * fi / (NF - 1)
    for cs in cases:
        k = np.searchsorted(cs["t"], tt, side="right") - 1
        k = max(k, 0)
        tt_c = min(tt, cs["t"][-1])
        xn = np.interp(tt_c, cs["t"], cs["x"])
        p = cs["pop"][k]
        n = int(min(400, max(1, round(p * 4)))) if p >= 0.25 else (1 if p > 0.01 else 0)
        cs["sc"].set_offsets(np.c_[cs["jit"][:n], np.full(n, xn) + 0.01 * cs["jit"][:n]] if n else np.empty((0, 2)))
        nimp = int(cs["imp"][: k + 1].sum())
        cs["txt"].set_text(f"impacts {nimp}\nelectrons per launched {p:.3g}")
    efield.set_text(f"t = {tt * F:4.2f} RF periods  ·  V_rf = {tr['vrf'][0]:.0f} V at 37.7 MHz  ·  dots ∝ electrons (×4, capped)")
    return []


FuncAnimation(fig, draw_mp, frames=NF, interval=70).save(os.path.join(out, "multipactor.gif"), writer=PillowWriter(fps=14), dpi=80)
plt.close(fig)
print("wrote multipactor.gif")

# Stills for the PDF report (it cannot play a GIF).
from PIL import Image  # noqa: E402

for name, frame in [("hull_wave", 32), ("multipactor", 150)]:
    im = Image.open(os.path.join(out, name + ".gif"))
    im.seek(frame)
    im.convert("RGB").save(os.path.join(out, name + "_frame.png"))
    print("wrote", name + "_frame.png")
