# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""FDA's load-matched stage B: torque against angle for each load.

python3 examples/magnet_motor/viz/loadmatch.py   (after -match)
"""
import csv, os, re
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
ang = defaultdict(lambda: defaultdict(list))
for r in csv.DictReader(open(os.path.join(RES, "loadmatch_angle.csv"))):
    for k in ("angle_deg", "TA_Nm", "TB_Nm", "TA_plus_TB_Nm"):
        ang[r["case"]][k].append(float(r[k]))
meters = {r["case"]: r for r in csv.DictReader(open(os.path.join(RES, "loadmatch.csv"))) if not r["error"]}

def find(load, kind):
    for c in ang:
        if c.startswith(f"load {load} Ω, B {kind}"):
            return c
    return None

loads = [l for l in ("3000", "2000", "1000") if find(l, "matched")]
fig, ax = plt.subplots(2, len(loads), figsize=(5.2 * len(loads), 8.4), squeeze=False)
for j, l in enumerate(loads):
    off = find(l, "off")
    for i, kind in enumerate(("matched", "maximum")):
        c = find(l, kind)
        a = ax[i][j]
        x = ang[c]["angle_deg"]
        a.axvspan(-30, 0, color="#fbe9e7", lw=0)
        a.axvspan(0, 30, color="#e6f4ea", lw=0)
        a.axhline(0, color="#555", lw=0.8)
        a.plot(x, ang[c]["TB_Nm"], color="#2b6cb0", lw=1.8, label="B (repelling stage)")
        a.plot(x, ang[c]["TA_Nm"], color="#d9822b", lw=1.8, label="A (loaded generator)")
        a.plot(x, ang[c]["TA_plus_TB_Nm"], color="#222", lw=1.2, ls="--", label="A + B")
        m, mo = meters[c], meters[off]
        ta, tb = float(m["TA_Nm"]), float(m["TB_turns_Nm"])
        gap = re.search(r"([\d.]+) mm", c).group(1)
        a.set_title(f"{l} Ω load, B {kind} ({gap} mm)", fontsize=10)
        a.text(0.02, 0.03,
               f"mean over whole turns:\nA {ta:+.4f}   B {tb:+.4f}   A+B {ta+tb:+.4f} N·m\n"
               f"motor input {float(m['Pin_W']):.2f} W  (B off {float(mo['Pin_W']):.2f} W)\n"
               f"coil output {float(m['Pout_W']):.2f} W  (B off {float(mo['Pout_W']):.2f} W)",
               transform=a.transAxes, fontsize=8, va="bottom",
               bbox=dict(boxstyle="round", fc="white", ec="#999", alpha=0.9))
        lo, hi = a.get_ylim()
        a.set_ylim(lo - 0.75 * (hi - lo), hi)
        if i == 1:
            a.set_xlabel("angle from like poles facing [deg]")
        if j == 0:
            a.set_ylabel("torque on shaft [N·m], + = forward")
ax[0][0].legend(loc="upper left", fontsize=8)
fig.suptitle("Stage B set per load: matched (B's peak push = A's drag) and maximum (1 mm). "
             "Red: like poles closing; green: parting", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(os.path.join(HERE, "loadmatch.png"), dpi=150)
