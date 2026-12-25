# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Stage B's repelling torque against shaft angle, approach and departure.

python3 examples/magnet_motor/viz/torque_angle.py

Same formula as params.go (WB, UB): U_B = W_B(g)·cos 6θ, θ = 0 where like
poles face each other, T_B = −dU_B/dθ = 6·W_B·sin 6θ (positive = helps
the motor turn the shaft forward).
"""
import math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
MU0 = 4e-7 * math.pi
BR = 1.30

def WB(R, L, t, g):
    k = 6 / R
    M1 = (4 / math.pi) * BR / MU0
    return 2 * math.pi * R * L * (MU0 * M1**2 / (2 * k)) * (1 - math.exp(-k * t))**2 * math.exp(-k * g)

R, L, t, g = 0.05, 0.04, 0.008, 0.004  # medium B at 4 mm (TestStageBNetZero)
W = WB(R, L, t, g)
deg = np.linspace(-60, 60, 1201)
th = np.radians(deg)
U = W * np.cos(6 * th)
T = 6 * W * np.sin(6 * th)
print(f"W_B = {W:.3f} J, peak torque = {6*W:.1f} N·m")

fig, ax = plt.subplots(2, 1, figsize=(10, 7.8), sharex=True)
for a in ax:
    for lo, hi, c in [(-60, -30, "#e6f4ea"), (-30, 0, "#fbe9e7"), (0, 30, "#e6f4ea"), (30, 60, "#fbe9e7")]:
        a.axvspan(lo, hi, color=c, lw=0)
    a.axhline(0, color="#555", lw=0.8)
ax[0].plot(deg, U, color="#7a3f9d", lw=2)
ax[0].set_ylabel("stored repulsion energy U_B [J]")
ax[0].set_title(f"Stage B, medium rings at 4 mm (W_B = {W:.2f} J). Like poles face at 0°, ±60°; unlike poles at ±30°")
ax[0].annotate("like poles facing\n(most squeezed)", (0, W), (12, W*0.55), fontsize=9, arrowprops=dict(arrowstyle="->"))
ax[1].plot(deg, T, color="#2b6cb0", lw=2)
ax[1].fill_between(deg, T, 0, where=(deg > -30) & (deg < 0), color="#c53030", alpha=0.35,
                   label="approach: like poles closing, B pushes back (brakes the shaft)")
ax[1].fill_between(deg, T, 0, where=(deg > 0) & (deg < 30), color="#2f855a", alpha=0.35,
                   label="departure: like poles parting, B pushes forward (drives the shaft)")
ax[1].set_ylabel("B torque on shaft [N·m]")
ax[1].set_xlabel("shaft angle from like poles facing [deg]  (one pole pitch = 60°)")
ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1, fontsize=9, frameon=False)
ax[1].text(0, 6 * W * 0.85, "red area = green area:\nmean over a pitch = 0", ha="center", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "torque_angle.png"), dpi=150)
