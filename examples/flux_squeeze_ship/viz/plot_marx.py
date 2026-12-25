# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The full Marx circuit of the studied variant (marx.go).

    go run ./examples/flux_squeeze_ship -marxdata examples/flux_squeeze_ship/viz/data
    python examples/flux_squeeze_ship/viz/plot_marx.py

(a) the breaking time of each of the 19 gaps; (b) one generator's current
into its share of the tube, stage by stage against the erected equivalent
(shifted by the erection time).
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")


def rows(name):
    with open(os.path.join(D, name)) as f:
        return list(csv.DictReader(f))


cur, fire = rows("marx_current.csv"), rows("marx_fire.csv")
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1, 1.5]})
style = {"1": ("#1f5fa8", "a = 1 atm·cm²/(V²·s)"), "0.5": ("#d1495b", "a = 0.5")}
for a, (col, lab) in style.items():
    g = [int(r["gap"]) for r in fire if r["a"] == a]
    t = [float(r["t_ns"]) for r in fire if r["a"] == a]
    a1.plot(g, t, "o-", color=col, label=lab, ms=4)
    tt = [float(r["t_ns"]) for r in cur if r["a"] == a]
    im = [float(r["i_marx_kA"]) for r in cur if r["a"] == a]
    ie = [float(r["i_erected_kA"]) for r in cur if r["a"] == a]
    a2.plot(tt, im, color=col, lw=1.6, label=f"stage by stage, {lab}")
    if a == "1":
        a2.plot(tt, ie, color="0.35", lw=1.2, ls="--", label="erected equivalent (FullColumn)")
a1.set_xlabel("gap (1 = triggered, bottom of the stack)")
a1.set_ylabel("breaks at [ns]")
a1.set_title("(a) erection: from both ends of the stack", fontsize=10)
a1.set_xticks(range(1, 20, 2))
a1.grid(alpha=.3)
a1.legend(fontsize=8)
a2.set_xlabel("time from the trigger [ns]")
a2.set_ylabel("current into the tube, one generator [kA]")
a2.set_title("(b) the gaps' 12–17 % loss lowers the peak by 11–15 %", fontsize=10)
a2.grid(alpha=.3)
a2.legend(fontsize=8, loc="lower right")
fig.suptitle("One of the 20 Marx generators, 20 stages of 40 kV, into its share of the 5 m helium tube", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "flux_ship_marx.png"), dpi=150)
