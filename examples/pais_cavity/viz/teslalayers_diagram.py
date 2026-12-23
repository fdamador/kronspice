# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Frequency spectrum of the Tesla column on switched quartz layers.

    python examples/pais_cavity/viz/teslalayers_diagram.py [spectra.json]
"""
import json
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) > 1:
    d = json.load(open(sys.argv[1]))
else:
    d = json.loads(subprocess.check_output(["go", "run", ".", "-teslalayers-json"], cwd=os.path.dirname(here)))
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False, "svg.hashsalt": "k"})
BLUE, ORANGE, GREEN, PURPLE, GREY = "#2a6fbb", "#d9822b", "#1b8a4a", "#7a4fa3", "#777777"

fig, ax = plt.subplots(2, 2, figsize=(17, 12))
fig.suptitle("Do the plates tune the coil? Frequency spectrum", fontsize=22, weight="bold", y=0.975)
fig.subplots_adjust(left=0.065, right=0.975, top=0.86, bottom=0.07, hspace=0.42, wspace=0.18)


def head(a, t, s):
    a.set_title(t + "\n", loc="left", fontsize=16, weight="bold")
    a.text(0, 1.03, s, transform=a.transAxes, fontsize=13, color="#444444")
    a.grid(alpha=0.25)


def get(key, span):
    w = d[key][span]
    return np.array(w["F"]) / 1e3, np.array(w["Top"])


a = ax[0, 0]
head(a, "1. The whole spectrum", "all three layers connected")
f, v = get("all", "wide")
a.semilogy(f, v, color=BLUE, lw=2)
f2, v2 = get("matched", "wide")
a.semilogy(f2, v2, color=ORANGE, lw=2.4)
pk = [i for i in range(1, len(f) - 1) if v[i] > v[i - 1] and v[i] > v[i + 1]]
for i, n in zip(pk, ("¼ wave", "¾", "1¼", "1¾")):
    a.annotate(f"{n}\n{f[i]:.0f} kHz", (f[i], v[i]), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=12)
a.text(222, 30, "open top:\nsharp peaks", color=BLUE, weight="bold")
a.text(262, 0.74, "matched load at the top: no peaks", color=ORANGE, weight="bold")
a.set_ylim(0.6, 1500)
a.set_xlabel("frequency, kHz")
a.set_ylabel("volts at the top per volt from the primary")

a = ax[0, 1]
head(a, "2. The plates move the main peak", "open top, different switches closed")
for key, c, txt in (("all", BLUE, "all three\nlayers\n9.7 nF"), ("bottom", ORANGE, "bottom\nlayer only\n2.4 nF"),
                    ("s7", GREEN, "segment\nS-7 only\n0.57 nF"), ("s15", PURPLE, "segment\nS-15 only\n0.36 nF")):
    f, v = get(key, "zoom")
    a.plot(f, v, color=c, lw=2.2)
    i = int(np.argmax(v))
    right = key != "all"
    a.annotate(f"{f[i]:.1f} kHz", (f[i], v[i]), xytext=(0 if key[0] == "s" else (26 if right else -30), 5), textcoords="offset points", ha="center", color=c, weight="bold")
    a.text(f[i] + (0.45 if right else -0.75), v[i] * 0.62, txt, color=c, ha="left" if right else "right", fontsize=12.5)
a.axvline(d["f0"] / 1e3, color=GREY, ls="--", lw=1.3)
a.text(d["f0"] / 1e3 - 0.9, 70, "coil alone\n67.8 kHz", color=GREY, ha="right", fontsize=12)
a.set_xlim(64, 82)
a.set_ylim(0, 290)
a.set_xlabel("frequency, kHz")
a.set_ylabel("volts at the top per volt from the primary")

a = ax[1, 0]
head(a, "3. If the quartz is crystal, it adds its own resonance", "all three layers, open top; the middle layer vibrates near 68.3 kHz")
f, v = get("all", "zoom")
a.plot(f, v, color=BLUE, lw=2.2)
f2, v2 = get("crystal", "zoom")
a.plot(f2, v2, color=PURPLE, lw=2.2)
a.text(67.15, 60, "fused quartz\n(plain capacitor)", color=BLUE, weight="bold", ha="center")
a.text(68.95, 170, "crystal quartz:\npeak split in two", color=PURPLE, weight="bold")
a.set_xlim(66.5, 70.2)
a.set_ylim(0, 290)
a.set_xlabel("frequency, kHz")
a.set_ylabel("volts at the top per volt from the primary")

a = ax[1, 1]
head(a, "4. Keeping it tuned while running", "open top, started at 71 kHz; the coil's own frequency then drifts")
r = d["retune"]
x = np.array([p["Drift"] for p in r]) * 100
a.plot(x, [p["Follow"] for p in r], color=GREEN, lw=2.6)
a.plot(x, [p["Tuned"] for p in r], color=BLUE, lw=1.6, marker="o", ms=6)
a.plot(x, [p["Fixed"] for p in r], color=GREY, lw=2.2)
a.text(-7.9, 238, "primary follows the coil", color=GREEN, weight="bold")
a.text(0.6, 150, "plates reswitched,\nprimary held at 71 kHz", color=BLUE, weight="bold")
a.text(-7.9, 22, "nothing done", color=GREY, weight="bold")
a.set_ylim(0, 290)
a.set_xlim(-8.3, 5.2)
a.set_xlabel("drift of the coil's own frequency, %")
a.set_ylabel("volts at the top per volt from the primary")

for e in ("png", "svg"):
    fig.savefig(os.path.join(here, "teslalayers_diagram." + e), dpi=110, metadata={"Date": None} if e == "svg" else None)
