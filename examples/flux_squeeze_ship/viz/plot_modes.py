# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The two travelling modes of the studied variant (charge.go), on the ship's
20 kW supply with resonant charging:

    go run ./examples/flux_squeeze_ship -marxdata examples/flux_squeeze_ship/viz/data
    python examples/flux_squeeze_ship/viz/plot_modes.py

(a) mode 1: each can fired alone as soon as it and the seed field are charged;
(b) mode 2: the 20 cans charged in turn, then the seed field, then all 20
fired together. Stems: tube current of each shot (left axis). Grey: energy
drawn from the supply since the last shot (right axis).
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "data", "travel_modes.csv")) as f:
    M = {r["mode"]: {k: float(v) for k, v in r.items() if k != "mode"} for r in csv.DictReader(f)}

T = 2.4
P = 20e3
BLUE, RED, GREY = "#1f5fa8", "#d1495b", "0.45"
fig, axes = plt.subplots(2, 1, figsize=(11, 6.4), sharex=True)
for ax, key, col, title in [
    (axes[0], "1", BLUE, "(a) mode 1: each can fired alone as soon as it is charged"),
    (axes[1], "2", RED, "(b) mode 2: the 20 cans charged in turn, then all 20 fired together"),
]:
    m = M[key]
    cyc, per = m["cycle_s"], m["per_shot_J"]
    shots = [cyc * (k + 1) for k in range(int(T / cyc))]
    ax.vlines(shots, 0, m["peak_kA"], color=col, lw=2.2 if key == "2" else 1.4)
    ax.plot(shots, [m["peak_kA"]] * len(shots), "o", color=col, ms=5 if key == "2" else 3)
    ax.set_ylim(0, 240)
    ax.set_ylabel("tube current, kA")
    ax.set_title(title, loc="left", fontsize=11)
    e = ax.twinx()
    t0 = 0.0
    while t0 < T:
        e.plot([t0, min(t0 + cyc, T)], [0, min(cyc, T - t0) * P / 1e3], color=GREY, lw=1.1)
        t0 += cyc
    e.set_ylim(0, 32)
    e.set_ylabel("drawn since last shot, kJ", color=GREY)
    e.tick_params(axis="y", colors=GREY)
    if key == "1":
        for k, s in enumerate(shots[:20]):
            ax.text(s, m["peak_kA"] + 6, f"G{k + 1}", ha="center", fontsize=6.5, color=col)
        ax.text(0.99, 0.96, f"every {cyc * 1e3:.0f} ms ({1 / cyc:.1f} shots/s): {m['peak_kA']:.0f} kA, "
                f"compression {m['cr']:.2f}, {m['pickup_J']:.2g} J to the pickup a shot\n"
                f"{per:,.0f} J a shot = {m['can_charge_s'] * P:,.0f} J can + {per - m['can_charge_s'] * P:,.0f} J seed field; "
                "the tube is at rest again before the next can fires",
                transform=ax.transAxes, ha="right", va="top", fontsize=8.5)
    else:
        can = m["can_charge_s"]
        for k in range(20):
            x = (k + 1) * can
            e.plot([x], [x * P / 1e3], "|", color=GREY, ms=6)
        e.text(12 * can, 12 * can * P / 1e3 - 3.5, "G1 … G20 charged in turn, 54 ms each (ticks)", ha="left", fontsize=8, color=GREY)
        e.text(20 * can + 0.02, 23.5, "then the seed field, 65 ms", ha="right", fontsize=8, color=GREY)
        ax.text(0.01, 0.96, f"every {cyc:.3f} s ({1 / cyc:.2f} shots/s): {m['peak_kA']:.0f} kA, "
                f"compression {m['cr']:.2f}, {m['pickup_J']:,.0f} J to the pickup a shot\n"
                f"{m['globe_up_J']:,.0f} J a shot up through the lit globe = {m['globe_up_J'] / cyc / 1e3:.2f} kW average",
                transform=ax.transAxes, ha="left", va="top", fontsize=8.5)
axes[1].set_xlim(0, T)
axes[1].set_xlabel("time, s")
fig.suptitle("Two travelling modes on the ship's 20 kW supply (resonant charging; every shot also pays the seed field)",
             fontsize=12)
fig.tight_layout()
out = os.path.join(HERE, "flux_ship_modes.png")
fig.savefig(out, dpi=160)
print(out)
