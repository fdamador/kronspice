# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Smith's circuit as modelled: python3 viz/schematic.py OUT.png"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

fig, ax = plt.subplots(figsize=(7.5, 6.2))
ax.set_xlim(0, 10); ax.set_ylim(0, 9); ax.axis("off")
k = dict(color="k", lw=1.4)


def wire(*pts):
    xs, ys = zip(*pts)
    ax.plot(xs, ys, **k)


def dot(x, y):
    ax.plot(x, y, "ko", ms=4)


def res(x0, y0, x1, y1, label, dashed=False):
    n = 6
    t = np.linspace(0, 1, 2 * n + 1)
    dx, dy = x1 - x0, y1 - y0
    L = np.hypot(dx, dy)
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    zz = [0] + [0.12 * (1 if i % 2 else -1) for i in range(1, 2 * n)] + [0]
    xs = x0 + dx * t + px * np.array(zz)
    ys = y0 + dy * t + py * np.array(zz)
    ax.plot(xs, ys, color="k", lw=1.4, ls="--" if dashed else "-")
    ax.text((x0 + x1) / 2 + px * 0.35, (y0 + y1) / 2 + py * 0.35, label, ha="center", va="center", fontsize=9)


def cap(x, y, horizontal, label, plus_first=True):
    if horizontal:
        ax.plot([x - 0.08, x - 0.08], [y - 0.25, y + 0.25], **k)
        ax.plot([x + 0.08, x + 0.08], [y - 0.25, y + 0.25], **k)
        ax.text(x - 0.25, y + 0.3, "+" if plus_first else "−", fontsize=9)
        ax.text(x, y - 0.55, label, ha="center", fontsize=9)
    else:
        ax.plot([x - 0.25, x + 0.25], [y + 0.08, y + 0.08], **k)
        ax.plot([x - 0.25, x + 0.25], [y - 0.08, y - 0.08], **k)
        ax.text(x + 0.3, y - 0.3, "+", fontsize=9)
        ax.text(x + 0.3, y + 0.15, "−", fontsize=9)
        ax.text(x - 0.35, y, label, ha="right", va="center", fontsize=9)


# rod
ax.add_patch(plt.Rectangle((8.3, 1.2), 0.5, 6.8, fc="#d9e3f0", ec="k"))
ax.text(9.1, 4.6, "8  rod (Terfenol-D;\nSmith: negative\nmagnetostrictive)", fontsize=8, va="center")
for yy, lab in ((6.6, "2"), (2.6, "9")):
    for i in range(5):
        ax.add_patch(matplotlib.patches.Arc((8.55, yy - 0.5 + 0.25 * i), 0.8, 0.25, theta1=200, theta2=340, color="k", lw=1.2))
    ax.text(9.05, yy + 0.35, lab, fontsize=10, weight="bold")
# DC input 1
ax.plot(0.6, 7.6, "ko", mfc="w", ms=7); ax.text(0.5, 7.95, "1  +VCC", fontsize=9)
wire((0.6, 7.6), (8.15, 7.6), (8.15, 7.1))
dot(1.4, 7.6)
# collector node
wire((8.15, 6.1), (8.15, 5.7), (4.2, 5.7))
dot(4.2, 5.7)
wire((4.2, 5.7), (4.2, 8.0))
cap(4.2, 8.15, False, "10")
wire((4.2, 8.23), (4.2, 8.6)); ax.plot(4.2, 8.6, "ko", mfc="w", ms=7)
ax.text(4.65, 8.15, "output (− pulsating DC)", fontsize=8)
res(4.2, 8.6, 6.6, 8.6, "")
wire((6.6, 8.6), (7.0, 8.6), (7.0, 8.3)); ax.text(5.4, 8.9, "RL (load, declared)", fontsize=8)
ax.plot([6.8, 7.2], [8.3, 8.3], **k); ax.plot([6.88, 7.12], [8.22, 8.22], **k)
# transistor 3: standard NPN symbol (circle, base bar, collector and
# emitter leads, arrow on the emitter pointing out)
ax.add_patch(plt.Circle((5.1, 4.0), 0.6, fill=False, lw=1.3))
ax.plot([4.85, 4.85], [3.65, 4.35], color="k", lw=2.4)          # base bar
wire((4.85, 4.15), (5.35, 4.45), (5.35, 5.7))                    # collector
dot(5.35, 5.7)
wire((4.85, 3.85), (5.35, 3.55), (5.35, 3.4))                    # emitter
ax.annotate("", xy=(5.3, 3.58), xytext=(5.0, 3.76),
            arrowprops=dict(arrowstyle="-|>", color="k", lw=1.4, mutation_scale=14))
ax.text(5.5, 4.75, "C", fontsize=7); ax.text(5.5, 3.1, "E", fontsize=7); ax.text(4.35, 4.1, "B", fontsize=7)
ax.text(4.3, 4.75, "3  NPN", ha="center", fontsize=9)
# emitter to coil 9 top
wire((5.35, 3.4), (8.15, 3.4), (8.15, 3.1))
# base node
wire((4.85, 4.0), (3.4, 4.0), (3.4, 2.4))
dot(3.4, 2.4)
res(1.4, 2.4, 3.4, 2.4, "4")
wire((1.4, 7.6), (1.4, 2.4))
res(3.4, 2.4, 3.4, 0.9, "6")
ax.plot([3.1, 3.7], [0.9, 0.9], **k); ax.plot([3.2, 3.6], [0.8, 0.8], **k); ax.plot([3.3, 3.5], [0.7, 0.7], **k)
ax.text(3.8, 0.75, "7", fontsize=9)
# C5 from base node to coil 9 bottom
wire((3.4, 2.4), (5.0, 2.4))
cap(5.1, 2.4, True, "5 (electrolytic)")
wire((5.2, 2.4), (6.6, 2.4), (6.6, 1.6), (8.15, 1.6), (8.15, 2.1))
# variant B leak
res(6.6, 1.6, 6.6, 0.6, "", dashed=True)
ax.text(6.85, 1.1, "RE (variant B)", va="center", fontsize=9)
ax.plot([6.3, 6.9], [0.6, 0.6], **k); ax.plot([6.4, 6.8], [0.5, 0.5], **k); ax.plot([6.5, 6.7], [0.4, 0.4], **k)
ax.set_title("Smith's 'Magnetic Resonance Power System' as modelled (item numbers as drawn)", fontsize=10)
fig.tight_layout()
fig.savefig(sys.argv[1], dpi=150)
