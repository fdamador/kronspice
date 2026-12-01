# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Figures for examples/stanley_meyer from the CSVs the runs write.

python3 examples/stanley_meyer/viz/plot_meyer.py
"""
import csv
import os
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CEIL = 0.11763  # L/kJ at 1.481 V
COL = ["#2a6fb0", "#d0703c", "#4a9a5b", "#8a5fb0", "#b03a48", "#777777"]


def rows(path):
    with open(os.path.join(ROOT, path), newline="") as f:
        return list(csv.DictReader(f))


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, name), dpi=150)
    plt.close(fig)


def hvlc():
    d = rows("us4936961_fuel_gas/data/hv_lc_sweep.csv")
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for ax, water in zip(axs, ["distilled", "tap"]):
        by = defaultdict(list)
        for r in d:
            if r["water"].startswith(water):
                by[float(r["rlim_ohm"])].append((float(r["drive_V"]), float(r["fraction_of_ceiling"])))
        for k, (rl, pts) in enumerate(sorted(by.items())):
            pts.sort()
            ax.plot([p[0] for p in pts], [p[1] for p in pts], "o-", color=COL[k % len(COL)], label=f"Rlim {rl:g} Ω")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("drive amplitude [V]")
        ax.set_title(f"{water} water")
        ax.grid(alpha=0.3, which="both")
    axs[0].set_ylabel("gas per joule / Faraday ceiling")
    axs[1].legend(fontsize=7)
    save(fig, "hvlc.png")


def front():
    d = rows("us4936961_fuel_gas/data/evolved_front.csv")
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    v = [float(r["vcell_peak_V"]) for r in d]
    fr = [float(r["fraction_of_ceiling"]) for r in d]
    ax.scatter(v, fr, color=COL[0])
    ax.axhline(1, color="k", lw=0.8, ls="--")
    ax.text(v[0], 1.03, "Faraday ceiling (1.481 V)", fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel("cell peak voltage [V]")
    ax.set_ylabel("gas per joule / ceiling")
    ax.set_ylim(0, 1.15)
    ax.grid(alpha=0.3)
    ax.set_title("NSGA-II front: the search leaves high voltage")
    save(fig, "front.png")


def catalysts():
    d = rows("expansion/data/circuit_catalysts.csv")
    groups = defaultdict(dict)
    for r in d:
        groups[(r["water"].split(" ")[0], r["electrode"].split(" ")[0])][r["candidate"][0]] = float(r["v_per_e"])
    cands = "ABCDEF"
    labels = ["DC", "pulses 50 %", "pulses 10 %", "shaped", "+ diode", "inductor"]
    fig, ax = plt.subplots(figsize=(9, 3.8))
    w = 0.2
    for k, (g, vals) in enumerate(sorted(groups.items())):
        xs = [i + (k - 1.5) * w for i in range(len(cands))]
        ax.bar(xs, [vals.get(c, float("nan")) for c in cands], w, color=COL[k], label=f"{g[0]}, {g[1]}")
    ax.axhline(1.229, color="k", lw=0.8)
    ax.axhline(1.481, color="k", lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_xticks(range(len(cands)))
    ax.set_xticklabels(labels)
    ax.set_ylabel("volts per electron at equal gas")
    ax.legend(fontsize=7)
    ax.set_title("Drive circuits as catalysts (1.229 V solid, 1.481 V dashed)")
    save(fig, "catalysts.png")


def tuning():
    d = rows("expansion/data/varactor_tuning.csv")
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    by = defaultdict(list)
    for r in d:
        by[r["water"]].append((float(r["vform_V"]), float(r["f0_Hz"]), float(r["f0_formula_Hz"])))
    for k, (w, pts) in enumerate(by.items()):
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "o-", color=COL[k], label=f"{w.split(' (')[0]} (AC peak)")
    pts = next(iter(by.values()))
    ax.plot([p[0] for p in pts], [p[2] for p in pts], "k--", lw=0.8, label="1/2π√(L·C_film)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("oxide forming voltage [V]")
    ax.set_ylabel("resonance [Hz]")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3, which="both")
    ax.set_title("Al-oxide cell with Meyer's chokes")
    save(fig, "tuning.png")


def scan():
    d = rows("wo9207861_driver_circuits/data/scan.csv")
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, cell in zip(axs, ["epoxy, distilled", "bare, tap"]):
        pts = [r for r in d if r["cell"] == cell]
        f = [float(r["f_Hz"]) for r in pts]
        ax.plot(f, [float(r["vcell_peak_V"]) for r in pts], "o-", color=COL[0], label="cell peak [V]")
        ax.set_xscale("log")
        ax.set_xlabel("drive frequency [Hz]")
        ax.set_ylabel("cell peak voltage [V]", color=COL[0])
        a2 = ax.twinx()
        a2.plot(f, [float(r["igen_rms_A"]) for r in pts], "s-", color=COL[1])
        a2.set_ylabel("generator current rms [A]", color=COL[1])
        ax.set_title(f"VIC scan, {cell}")
        ax.grid(alpha=0.3)
    save(fig, "scan.png")


if __name__ == "__main__":
    hvlc()
    front()
    catalysts()
    tuning()
    scan()
