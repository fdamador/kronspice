# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figures for examples/don_smith_mrd from viz/data (written by main -data)
and run_output.txt (the magnets-removed and magnets-aiding runs).

    python examples/don_smith_mrd/viz/plots.py
"""
import csv
import json
import math
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
RUN = os.path.join(HERE, "..", "run_output.txt")
COL = {"Terfenol-D": "#2a6fdb", "Samfenol (SmFe2)": "#d9480f", "nickel": "#5c940d", "cobalt ferrite": "#862e9c"}
VLS = {"A": (0, (1, 3)), "B": "-", "M": "--", "S": "-.", "C": ":"}
VNAME = {"A": "A, as drawn", "B": "B, + RE", "M": "M, + end magnets", "S": "S, two-half rod, bucking magnets",
         "C": "C, blocking oscillator"}
# λm and a of each rod (model.go), for the magnetostriction curve.
MAT = {"Terfenol-D": (1500e-6, 8.7e4), "Samfenol (SmFe2)": (-1560e-6, 2.5e5)}
WINDOW = 40e-3 / 3  # steady window [s] (last third of StopGA)


def rows(name):
    p = os.path.join(DATA, name + ".csv")
    if not os.path.exists(p):
        return None
    with open(p) as f:
        r = list(csv.DictReader(f))
    return {k: [float(x[k]) for x in r] for k in r[0]} if r else None


def key(s):
    return s["Material"].split()[0].lower() + "_" + s["Variant"]


def label(s):
    return f'{s["Material"]}, {s["Variant"]}'


def magnet_runs():
    """(material, variant) → {"removed": P_out, "aiding": P_out} from run_output.txt."""
    out, cur = {}, None
    if not os.path.exists(RUN):
        return out
    with open(RUN, encoding="utf-8") as f:
        for line in f:
            m = re.match(r"Evolving (.+), variant (\w)", line)
            if m:
                cur = (m.group(1), m.group(2))
                continue
            for tag, k in (("magnets turned to aiding", "aiding"), ("Earth on, magnets removed", "removed")):
                if cur and line.strip().startswith(tag):
                    v = line.strip()[len(tag):].split()
                    out.setdefault(cur, {})[k] = (float(v[0]), float(v[3]))  # (P_DC in, P_out)
    return out


def diode(w):
    """Output Schottky loss (variant C), from the balance: summary.json of the
    2026-12-01 run carries no diode row, so it is what the other rows leave."""
    if "diode" in w:
        return w["diode"]
    inflow = w["source"] + w["earth"] + w["earthE"] + w["magnets"]
    rest = sum(w[k] for k in ("load", "R4", "R6", "RE", "coil2", "coil9", "transistor", "leak", "hyst", "eddy", "mech"))
    return inflow - rest - w["dstored"] - w["residual"]


def main():
    with open(os.path.join(DATA, "summary.json")) as f:
        S = json.load(f)
    by = {(s["Material"], s["Variant"]): s for s in S}

    # 1. Waveforms of the oscillating Terfenol-D designs, one column per variant.
    cols = [by[("Terfenol-D", v)] for v in "BMSC" if ("Terfenol-D", v) in by]
    fig, ax = plt.subplots(3, len(cols), figsize=(4.6 * len(cols), 7.8), squeeze=False)
    for j, s in enumerate(cols):
        d = rows(key(s))
        if d is None:
            continue
        t = [(x - d["t"][0]) * 1e3 for x in d["t"]]
        a = ax[0][j]
        for k, lab in (("vc", "collector"), ("vo", "item 10 / output"), ("ve", "emitter"), ("vb", "base")):
            a.plot(t, d[k], lw=0.9, label=lab)
        a.set_ylabel("V")
        a.set_title("Terfenol-D, " + VNAME[s["Variant"]], fontsize=9)
        a.legend(fontsize=6, loc="upper right")
        a = ax[1][j]
        a.plot(t, d["i2"], lw=0.9, label="coil 2")
        a.plot(t, d["i9"], lw=0.9, label="coil 9")
        a.set_ylabel("A")
        a.legend(fontsize=6, loc="upper right")
        a = ax[2][j]
        a.plot(t, [x * 1e6 for x in d["eps"]], lw=1, color=COL["Terfenol-D"], label="strain ε")
        a.plot(t, [x * 1e6 for x in d["lam"]], lw=1, ls="--", color="0.3", label="magnetostriction λ(Hm)")
        a.set_ylabel("ppm")
        a.set_xlabel("time in the last cycles [ms]")
        a.legend(fontsize=6, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "waveforms.png"), dpi=150)
    plt.close(fig)

    # 2. M–H loops (M from B and H) for both main rods in every oscillating
    #    variant, and where each run sits on its λ(Hm) curve.
    mats = ["Terfenol-D", "Samfenol (SmFe2)"]
    vs = [v for v in "BMSC" if any((m, v) in by for m in mats)]
    fig, ax = plt.subplots(len(mats), len(vs) + 1, figsize=(3.5 * (len(vs) + 1), 3.2 * len(mats)), squeeze=False)
    mu0 = 4e-7 * math.pi
    for i, m in enumerate(mats):
        lm, a = MAT[m]
        hs = [k * 4 * a / 400 for k in range(401)]
        ax[i][-1].plot([h / 1e3 for h in hs], [lm * math.tanh(h / a) ** 2 * 1e6 for h in hs], color="0.6", lw=1,
                       label="λ(Hm) of the rod")
        for j, v in enumerate(vs):
            s = by.get((m, v))
            d = rows(key(s)) if s else None
            if d is None:
                ax[i][j].axis("off")
                continue
            c = COL[m]
            ax[i][j].plot([x / 1e3 for x in d["H"]], d["B"], lw=1, color=c, label="upper half" if v == "S" else None)
            if v == "S":
                ax[i][j].plot([x / 1e3 for x in d["H"]], d["B2"], lw=1, color="0.4", label="lower half")
                ax[i][j].legend(fontsize=6)
            ax[i][j].set_title(f"{m.split()[0]} {v}: peak |M|/Ms {s['Metrics']['Mpk']:.2f}, swing {s['Metrics']['MSwing']:.3f}",
                               fontsize=8)
            ax[i][j].set_xlabel("H [kA/m]", fontsize=8)
            ax[i][j].set_ylabel("B [T]", fontsize=8)
            ax[i][j].grid(alpha=0.3)
            ax[i][-1].plot([x / 1e3 for x in d["Hm"]], [x * 1e6 for x in d["lam"]], lw=3, ls=VLS[v], label=f"swept, {v}")
        ax[i][-1].set_title(m + ": operating range", fontsize=8)
        ax[i][-1].set_xlabel("Hm [kA/m]", fontsize=8)
        ax[i][-1].set_ylabel("λ [ppm]", fontsize=8)
        ax[i][-1].grid(alpha=0.3)
        ax[i][-1].legend(fontsize=6)
    del mu0
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "loops.png"), dpi=150)
    plt.close(fig)

    # 3. Window ledger of every oscillating study: where the energy that came in
    #    (DC supply, end magnets, Earth, and stored energy released while the
    #    circuit settles) went.
    parts = [("load", "load RL"), ("R4", "R4 (R1 in C)"), ("R6", "R6"), ("RE", "RE"), ("coil2", "coil 2"),
             ("coil9", "coil 9"), ("transistor", "transistor"), ("diode", "output Schottky (C)"),
             ("leak", "electrolytics"), ("hyst", "hysteresis"), ("eddy", "eddy"), ("mech", "rod mechanical"),
             ("stored+", "into storage")]
    osc = [s for s in S if s["Metrics"]["POut"] > 1e-6]
    fig, ax = plt.subplots(figsize=(11, 0.5 * len(osc) + 2.0))
    names = []
    left = [0.0] * len(osc)
    for s in osc:
        w = s["Window"]
        mag = w["magnets"] / WINDOW
        names.append(label(s) + (f"  (magnets {mag:+.2f} W)" if w["magnets"] else ""))
    cmap = plt.get_cmap("tab20")
    for k, (p, lab) in enumerate(parts):
        v = []
        for s in osc:
            w = dict(s["Window"])
            w["diode"] = diode(s["Window"])
            w["stored+"] = max(w["dstored"], 0)
            supply = w["source"] + w["earth"] + w["earthE"] + w["magnets"] + max(-w["dstored"], 0)
            v.append(w[p] / supply if supply else 0)
        ax.barh(names, v, left=left, color=cmap(k), label=lab)
        left = [a + b for a, b in zip(left, v)]
    ax.set_xlabel("share of what came in over the steady window (DC supply + magnets + Earth + stored energy released)")
    ax.invert_yaxis()
    ax.tick_params(axis="y", labelsize=8)
    ax.legend(fontsize=7, ncol=7, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    ax.set_xlim(0, 1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "ledger.png"), dpi=150)
    plt.close(fig)

    # 4. Output against input, every study, with lines of constant efficiency.
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    for e in (0.01, 0.1, 0.3, 1.0):
        ax.plot([0.3, 2000], [0.3 * e, 2000 * e], color="0.85", lw=0.8, zorder=0)
        ax.text(1200, 1200 * e * 1.08, f"η {e:g}", fontsize=7, color="0.5", ha="right")
    mk = {"B": "o", "M": "s", "S": "^", "C": "D"}
    for s in osc:
        mt = s["Metrics"]
        ax.scatter(mt["PIn"], mt["POut"], color=COL.get(s["Material"], "k"), marker=mk.get(s["Variant"], "x"), s=40,
                   label=label(s))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.5, 1500)
    ax.set_ylim(0.1, 150)
    ax.set_xlabel("DC input P_in, steady window [W]")
    ax.set_ylabel("power into RL, P_out [W]")
    ax.set_title("Evolved designs: output and input (P_in ≤ 1000 W cap)", fontsize=9)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=6, ncol=2, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "power.png"), dpi=150)
    plt.close(fig)

    # 5. The magnets: P_out with the evolved magnets, removed, and (S) turned to aiding.
    mr = magnet_runs()
    keys = [(s["Material"], s["Variant"]) for s in S if s["Variant"] in "MSC" and (s["Material"], s["Variant"]) in mr]
    if keys:
        fig, ax = plt.subplots(figsize=(8.5, 3.6))
        xs = range(len(keys))
        wdt = 0.27
        ax.bar([x - wdt for x in xs], [by[k]["Metrics"]["POut"] for k in keys], wdt, color="#2a6fdb",
               label="as evolved (S: bucking)")
        ax.bar(list(xs), [mr[k].get("removed", (0, 0))[1] for k in keys], wdt, color="0.6", label="magnets removed")
        ax.bar([x + wdt for x in xs], [mr[k]["aiding"][1] if "aiding" in mr[k] else 0 for k in keys], wdt,
               color="#d9480f", label="magnets turned to aiding (S only)")
        ax.set_xticks(list(xs))
        ax.set_xticklabels([f"{m.split()[0]} {v}" for m, v in keys], fontsize=8)
        ax.set_yscale("symlog", linthresh=0.1)
        ax.set_ylabel("P_out [W]")
        ax.set_title("Same circuit, magnets changed (each with its own DC input; see the README table)", fontsize=9)
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3, axis="y")
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, "magnets.png"), dpi=150)
        plt.close(fig)

    # 6. GA histories.
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    for s in S:
        h = s["History"] or []
        ax.plot([g["generation"] for g in h], [g["best"] for g in h], ls=VLS.get(s["Variant"], "-"),
                color=COL.get(s["Material"], "k"), label=label(s))
    ax.set_yscale("log")
    ax.set_xlabel("generation")
    ax.set_ylabel("best fitness (0 = every target met)")
    ax.legend(fontsize=6, ncol=2)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "ga.png"), dpi=150)
    plt.close(fig)

    # Diode loss check against run_output (variant C).
    for s in S:
        if s["Variant"] == "C":
            print(f'{label(s)}: output Schottky {diode(s["Window"]) / WINDOW:.4f} W (balance)')


if __name__ == "__main__":
    main()
