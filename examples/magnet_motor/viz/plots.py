# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Charts of the magnet motor runs: python3 examples/magnet_motor/viz/plots.py"""
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
COL = ["#2b6cb0", "#d9822b", "#7a3f9d", "#2f855a"]

def rows(name):
    p = os.path.join(RES, name)
    if not os.path.exists(p):
        return []
    with open(p) as f:
        return [r for r in csv.DictReader(f) if not r["error"]]

def F(r, k):
    return float(r[k])

def sweep():
    rs = [r for r in rows("sweeps.csv") if r["group"] == "size_gap"]
    if not rs:
        return
    off = [r for r in rs if r["case"] == "B off"][0]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for i, size in enumerate(["small (as A)", "medium", "large"]):
        s = sorted([r for r in rs if r["case"].startswith(size)], key=lambda r: F(r, "GB_mm"))
        g = [F(r, "GB_mm") for r in s]
        ax[0].plot(g, [F(r, "TB_peak_Nm") for r in s], "o-", color=COL[i], label=size)
        ax[1].plot(g, [F(r, "TB_turns_Nm") * 1e3 for r in s], "o-", color=COL[i], label=size)
        ax[2].plot(g, [F(r, "Pin_W") for r in s], "o-", color=COL[i], label=size)
    lt = abs(F(off, "TA_Nm"))
    ax[0].axhline(lt, color="#444", ls="--", lw=1)
    ax[0].text(1.05, lt * 1.15, "generator A's load torque %.2f N·m" % lt, fontsize=9)
    ax[0].set_yscale("log"); ax[0].set_title("Stage B peak torque"); ax[0].set_ylabel("N·m")
    ax[1].axhline(0, color="#444", lw=1)
    ax[1].axhline(-lt * 1e3, color="#c53030", ls="--", lw=1)
    ax[1].text(1.05, -lt * 1e3 * 0.9, "needed to cancel A's load", fontsize=9, color="#c53030")
    ax[1].set_title("Stage B mean torque over whole turns"); ax[1].set_ylabel("mN·m")
    ax[2].axhline(F(off, "Pin_W"), color="#444", ls="--", lw=1)
    ax[2].text(20, F(off, "Pin_W") - 0.06, "B removed", fontsize=9)
    ax[2].set_title("Motor input power (Meter 1)"); ax[2].set_ylabel("W")
    for a in ax:
        a.set_xscale("log"); a.set_xlabel("spacing between B's rings [mm]"); a.grid(alpha=0.3)
    ax[2].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "sweep_size_gap.png"), dpi=150)

def front():
    rs = rows("front.csv")
    if not rs:
        return
    a = [r for r in rs if r["group"] == "front"]
    b = [r for r in rs if r["group"] == "front_noB"]
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot([F(r, "Pin_W") for r in a], [F(r, "Pout_W") for r in a], "o", color=COL[0], label="evolved designs (with stage B)")
    ax.plot([F(r, "Pin_W") for r in b], [F(r, "Pout_W") for r in b], "x", color=COL[1], label="same designs, stage B removed")
    lim = max(F(r, "Pin_W") for r in a + b) * 1.05
    ax.plot([0, lim], [0, lim], color="#c53030", lw=1, ls="--", label="output = input")
    ax.set_xlim(0, lim); ax.set_ylim(0, lim)
    ax.set_xlabel("motor input power, Meter 1 [W]"); ax.set_ylabel("coil output power, Meter 3 [W]")
    ax.set_title("NSGA-II front: least input, most output"); ax.grid(alpha=0.3); ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "front.png"), dpi=150)

if __name__ == "__main__":
    sweep(); front()
    print("charts written to", HERE)
