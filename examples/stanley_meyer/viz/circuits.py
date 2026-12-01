# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Schematic drawings of the circuits simulated in examples/stanley_meyer:
US 4,936,961 Fig. 1 with its cell models, the expansion drives, the E2c
varactor pump and the E3a ultrasonic chain. Values are those of the
exported netlists (export/*.cir) and of the Go sources named in each title.
Matplotlib only."""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Polygon, FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
INK = "#222222"
LW = 1.3


class Sch:
    """Two-terminal symbols drawn between two points on a horizontal or
    vertical line; leads fill the rest of the span."""

    def __init__(self, ax):
        self.ax = ax

    def line(self, *pts, color=INK, lw=LW, ls="-"):
        xs, ys = zip(*pts)
        self.ax.plot(xs, ys, color=color, lw=lw, ls=ls, solid_capstyle="round")

    def dot(self, p):
        self.ax.add_patch(Circle(p, 0.06, fc=INK, ec=INK))

    def text(self, p, s, **kw):
        kw.setdefault("fontsize", 8)
        kw.setdefault("ha", "center")
        kw.setdefault("va", "center")
        self.ax.text(p[0], p[1], s, **kw)

    def _frame(self, a, b, body=0.9):
        (x1, y1), (x2, y2) = a, b
        L = math.hypot(x2 - x1, y2 - y1)
        ux, uy = (x2 - x1) / L, (y2 - y1) / L
        nx, ny = -uy, ux
        m = ((x1 + x2) / 2, (y1 + y2) / 2)
        s = (m[0] - ux * body / 2, m[1] - uy * body / 2)
        e = (m[0] + ux * body / 2, m[1] + uy * body / 2)
        self.line(a, s)
        self.line(e, b)
        return s, e, (ux, uy), (nx, ny), m

    def _label(self, m, n, lab, side=1, off=0.38):
        if lab:
            p = (m[0] + n[0] * off * side, m[1] + n[1] * off * side)
            ha = "center"
            if abs(n[0]) > 0.5:
                ha = "left" if n[0] * side > 0 else "right"
            self.text(p, lab, ha=ha, fontsize=7.5)

    def R(self, a, b, lab="", side=1):
        s, e, u, n, m = self._frame(a, b)
        pts = [s]
        k = 6
        for i in range(k):
            t = (i + 0.5) / k * 0.9
            sg = 1 if i % 2 == 0 else -1
            pts.append((s[0] + u[0] * t + n[0] * 0.15 * sg, s[1] + u[1] * t + n[1] * 0.15 * sg))
        pts.append(e)
        self.line(*pts)
        self._label(m, n, lab, side)

    def C(self, a, b, lab="", side=1, curved=False):
        s, e, u, n, m = self._frame(a, b, body=0.18)
        for p in (s, e):
            self.line((p[0] - n[0] * 0.3, p[1] - n[1] * 0.3), (p[0] + n[0] * 0.3, p[1] + n[1] * 0.3), lw=2)
        if curved:
            self.text((e[0] + u[0] * 0.05 + n[0] * 0.45, e[1] + u[1] * 0.05 + n[1] * 0.45), "↗", fontsize=9)
        self._label(m, n, lab, side, off=0.5)

    def L(self, a, b, lab="", side=1, core=False):
        s, e, u, n, m = self._frame(a, b)
        import numpy as np
        t = np.linspace(0, 1, 120)
        k = 4
        xs = s[0] + u[0] * 0.9 * t + n[0] * 0.16 * np.abs(np.sin(math.pi * k * t))
        ys = s[1] + u[1] * 0.9 * t + n[1] * 0.16 * np.abs(np.sin(math.pi * k * t))
        self.ax.plot(xs, ys, color=INK, lw=LW)
        if core:
            for d in (-0.06, -0.12):
                self.line((s[0] - n[0] * d, s[1] - n[1] * d), (e[0] - n[0] * d, e[1] - n[1] * d), lw=1)
        self._label(m, n, lab, side)

    def D(self, a, b, lab="", side=1):
        s, e, u, n, m = self._frame(a, b, body=0.4)
        tri = [(s[0] + n[0] * 0.22, s[1] + n[1] * 0.22), (s[0] - n[0] * 0.22, s[1] - n[1] * 0.22), e]
        self.ax.add_patch(Polygon(tri, closed=True, fc="white", ec=INK, lw=LW))
        self.line((e[0] + n[0] * 0.22, e[1] + n[1] * 0.22), (e[0] - n[0] * 0.22, e[1] - n[1] * 0.22), lw=2)
        self._label(m, n, lab, side)

    def V(self, a, b, lab="", side=1, kind="dc"):
        s, e, u, n, m = self._frame(a, b, body=0.7)
        self.ax.add_patch(Circle(m, 0.35, fc="white", ec=INK, lw=LW))
        if kind == "sin":
            import numpy as np
            t = np.linspace(-0.22, 0.22, 40)
            self.ax.plot(m[0] + t, m[1] + 0.1 * np.sin(t / 0.22 * math.pi), color=INK, lw=1)
        elif kind == "pulse":
            x0, y0 = m[0] - 0.2, m[1] - 0.1
            self.line((x0, y0), (x0 + 0.08, y0), (x0 + 0.08, y0 + 0.2), (x0 + 0.2, y0 + 0.2), (x0 + 0.2, y0),
                      (x0 + 0.28, y0), (x0 + 0.28, y0 + 0.2), (x0 + 0.4, y0 + 0.2), lw=1)
        else:
            p = (m[0] - u[0] * 0.15, m[1] - u[1] * 0.15)
            q = (m[0] + u[0] * 0.15, m[1] + u[1] * 0.15)
            self.text(q, "+", fontsize=9)
            self.text(p, "−", fontsize=9)
        self._label(m, n, lab, side, off=0.55)

    def B(self, a, b, lab="", side=1):
        """Nonlinear (behavioural) current element: diamond."""
        s, e, u, n, m = self._frame(a, b, body=0.6)
        pts = [s, (m[0] + n[0] * 0.3, m[1] + n[1] * 0.3), e, (m[0] - n[0] * 0.3, m[1] - n[1] * 0.3)]
        self.ax.add_patch(Polygon(pts, closed=True, fc="white", ec=INK, lw=LW))
        self.line((m[0] - u[0] * 0.15, m[1] - u[1] * 0.15), (m[0] + u[0] * 0.15, m[1] + u[1] * 0.15), lw=1)
        self.text((m[0] + u[0] * 0.15, m[1] + u[1] * 0.15), "▸" if abs(u[0]) > 0.5 else "▾", fontsize=6)
        self._label(m, n, lab, side, off=0.5)

    def Gy(self, a, b, c, d, lab=""):
        """Gyrator box between port (a,b) and port (c,d), vertical ports."""
        x0 = a[0]
        x1 = c[0]
        y0 = min(a[1], b[1])
        y1 = max(a[1], b[1])
        self.ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc="#f6f6f6", ec=INK, lw=LW))
        self.text(((x0 + x1) / 2, (y0 + y1) / 2), lab, fontsize=7.5)

    def gnd(self, p):
        x, y = p
        self.line((x, y), (x, y - 0.2))
        for i, w in enumerate((0.3, 0.2, 0.1)):
            self.line((x - w, y - 0.2 - 0.08 * i), (x + w, y - 0.2 - 0.08 * i))

    def node(self, p, lab, dx=0.0, dy=0.25):
        self.text((p[0] + dx, p[1] + dy), lab, fontsize=7, color="#555555", style="italic")


def new(w, h, title, sub=""):
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=11, loc="left")
    if sub:
        fig.text(0.01, 0.01, sub, fontsize=7.5, color="#444444", va="bottom")
    return fig, ax, Sch(ax)


def bare_cell(s, top, bot, x, lab_side=1, prefix="WFC"):
    """Bare cell: water C ∥ R in series with double layer C ∥ (1.229 V + Faraday element). top/bot are y."""
    ym = (top + bot) / 2 + 0.4
    s.line((x, top), (x + 0.0, top))
    s.line((x - 0.6, top), (x + 0.6, top))
    s.C((x - 0.6, top), (x - 0.6, ym), "C_w", side=-1)
    s.R((x + 0.6, top), (x + 0.6, ym), "R_w", side=1)
    s.line((x - 0.6, ym), (x + 0.6, ym))
    s.dot((x, ym))
    s.node((x, ym), "m", dx=0.0, dy=-0.25)
    yb = bot
    s.line((x - 0.6, ym), (x - 1.4, ym))
    s.C((x - 1.4, ym), (x - 1.4, yb), "C_dl", side=-1)
    s.V((x + 0.6, ym), (x + 0.6, ym - 1.2), "1.229 V", side=1)
    s.B((x + 0.6, ym - 1.2), (x + 0.6, yb), "Faraday\nI(V)", side=1)
    s.line((x - 1.4, yb), (x + 0.6, yb))
    s.dot((x, top))
    s.dot((x, yb))


def coated_cell(s, top, bot, x):
    ym = (top + bot) / 2
    s.line((x - 0.6, top), (x + 0.6, top))
    s.C((x - 0.6, top), (x - 0.6, ym), "C_coat", side=-1)
    s.R((x + 0.6, top), (x + 0.6, ym), "R_coat", side=1)
    s.line((x - 0.6, ym), (x + 0.6, ym))
    s.C((x - 0.6, ym), (x - 0.6, bot), "C_w", side=-1)
    s.R((x + 0.6, ym), (x + 0.6, bot), "R_w", side=1)
    s.line((x - 0.6, bot), (x + 0.6, bot))
    s.dot((x, top))
    s.dot((x, bot))
    s.dot((x, ym))


def fig1(out):
    fig, ax, s = new(13, 4.6, "US 4,936,961 Fig. 1 as simulated (us4936961_fuel_gas, export/us4936961_fig1_*.cir)",
                     "Example I drive: 26 V pulses, 10 kHz, 50 % duty. Transformer k = 0.99, 1:3 turns (LP 3.52 mH, LS 31.7 mH). "
                     "Chokes L1 = L2 = 94.3 µH, 0.67 Ω each. Diode 1N1198. Cell: 1/4 in rod in 5/16 in tube, 4 in long.")
    ax.set_xlim(-0.5, 26.3)
    ax.set_ylim(-0.6, 7.4)
    yt, yb = 6.5, 1.0
    # pulse source
    s.V((0.6, yb), (0.6, yt - 1.5), "VP\n0–26 V\n10 kHz", side=-1, kind="pulse")
    s.line((0.6, yt - 1.5), (0.6, yt))
    s.C((0.6, yt), (2.4, yt), "CG 10 µF", side=1)
    s.R((2.4, yt), (4.2, yt), "RG 1 Ω", side=1)
    s.R((4.2, yt), (4.2, yt - 2.0), "RP 0.53 Ω", side=-1)
    s.L((4.2, yt - 2.0), (4.2, yb), "LP\n3.52 mH", side=-1)
    s.line((0.6, yb), (4.2, yb))
    s.gnd((2.4, yb))
    # transformer
    s.line((4.75, yb + 0.4), (4.75, yt - 2.4), lw=1)
    s.line((4.9, yb + 0.4), (4.9, yt - 2.4), lw=1)
    s.text((4.82, yt - 2.05), "k 0.99", fontsize=7.5)
    s.L((5.5, yb), (5.5, yt - 2.0), "LS\n31.7 mH", side=-1)
    s.R((5.5, yt - 2.0), (5.5, yt), "RS 25.9 Ω", side=-1)
    s.gnd((5.5, yb))
    s.line((5.5, yt), (6.6, yt))
    s.R((6.6, yt), (8.0, yt), "R1 0.67 Ω", side=1)
    s.L((8.0, yt), (9.8, yt), "L1 94.3 µH", side=1)
    s.D((10.0, yt), (11.6, yt), "D1 1N1198", side=1)
    s.line((9.8, yt), (10.0, yt))
    s.line((11.6, yt), (11.8, yt))
    s.line((11.8, yt), (13.0, yt))
    s.node((13.0, yt), "a")
    # cell box
    ax.add_patch(FancyBboxPatch((11.6, 0.3), 3.0, 5.6, boxstyle="round,pad=0.05", fc="none", ec="#1f5fa8", ls="--", lw=1))
    s.text((13.1, 0.5), "water fuel cell", fontsize=7.5, color="#1f5fa8")
    s.line((13.0, yt), (13.0, 5.6))
    coated_cell(s, 5.6, 1.4, 13.0)
    s.line((13.0, 1.4), (13.0, 1.0))
    s.node((13.3, 1.0), "k", dy=-0.25)
    s.line((13.0, 1.0), (15.0, 1.0))
    s.L((15.0, 1.0), (16.8, 1.0), "L2 94.3 µH", side=1)
    s.R((16.8, 1.0), (18.4, 1.0), "R2 0.67 Ω", side=1)
    s.gnd((18.4, 1.0))
    s.text((14.85, 6.1), "coated cell\n(epoxy or Al oxide)", fontsize=7, ha="left", color="#1f5fa8")
    # bare cell inset
    ax.add_patch(FancyBboxPatch((19.6, 0.0), 6.2, 6.7, boxstyle="round,pad=0.05", fc="#fbfbfb", ec="#1f5fa8", lw=1))
    s.text((22.7, 6.45), "bare cell (tap water) replaces the dashed box", fontsize=7.5, color="#1f5fa8")
    s.line((22.6, 6.0), (22.6, 5.6))
    s.node((22.6, 6.0), "a", dy=0.15)
    bare_cell(s, 5.6, 1.0, 22.6)
    s.node((22.6, 1.0), "k", dy=-0.3)
    s.text((22.7, 0.3), "C_dl ∥ (reversible 1.229 V + Butler–Volmer I(V))", fontsize=6.5)
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


def drives(out):
    fig, ax, s = new(13, 4.2, "Expansion E1: drive circuits into the same bare cell (KOH, Pt), export/expansion_*.cir",
                     "Each drive runs the cell at the same Faradaic current; the figure of merit is volts per electron at equal gas.")
    ax.set_xlim(-0.5, 25.5)
    ax.set_ylim(-1.2, 7.6)
    yt, yb = 5.6, 0.6

    def cell(x):
        s.line((x, yt), (x, 5.2))
        bare_cell(s, 5.2, yb, x)

    # A: DC
    s.text((2.6, 7.1), "A. DC source", fontsize=9, ha="center")
    s.V((0.4, yb), (0.4, yt), "VS\n1.596 V", side=-1)
    s.R((0.4, yt), (2.6, yt), "RSW 10 mΩ", side=1)
    s.line((2.6, yt), (3.6, yt))
    cell(3.6)
    s.line((0.4, yb), (3.6, yb))
    s.gnd((0.4, yb))
    # E: pulses + diode
    x0 = 8.6
    s.text((x0 + 2.8, 7.1), "E. square pulses 50 % + blocking diode", fontsize=9, ha="center")
    s.V((x0, yb), (x0, yt), "VS 0–2.42 V\n10 kHz", side=-1, kind="pulse")
    s.R((x0, yt), (x0 + 1.8, yt), "RSW", side=1)
    s.D((x0 + 1.8, yt), (x0 + 3.3, yt), "D1 1N1198", side=1)
    s.line((x0 + 3.3, yt), (x0 + 4.4, yt))
    cell(x0 + 4.4)
    s.line((x0, yb), (x0 + 4.4, yb))
    s.gnd((x0, yb))
    # F: buck
    x0 = 17.2
    s.text((x0 + 3.3, 7.1), "F. inductive recovery (synchronous buck)", fontsize=9, ha="center")
    s.V((x0, yb), (x0, yt), "VS 0–3.19 V\n100 kHz", side=-1, kind="pulse")
    s.R((x0, yt), (x0 + 1.5, yt), "RSW", side=1)
    s.R((x0 + 1.5, yt), (x0 + 3.0, yt), "RL 15 mΩ", side=1)
    s.L((x0 + 3.0, yt), (x0 + 4.8, yt), "LB 197 µH", side=1)
    s.line((x0 + 4.8, yt), (x0 + 5.6, yt))
    cell(x0 + 5.6)
    s.line((x0, yb), (x0 + 5.6, yb))
    s.gnd((x0, yb))
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


def pump(out):
    fig, ax, s = new(12, 4.6, "Expansion E2c: Al-oxide Meyer cell pumped at 2f0 through Meyer's chokes (expansion/bias.go)",
                     "Bias V_form/2 sets the oxide varactor at its steepest; pump at 2f0 on the bias, signal at f0. COX is the "
                     "oxide's charge law q(v) as a smooth monotone cubic (netlist Q=pchip(…)).")
    ax.set_xlim(-0.5, 21)
    ax.set_ylim(-1.0, 7.6)
    yt, yb = 5.8, 0.6
    s.V((0.6, yb), (0.6, 2.9), "VB\nV_form/2 + pump\nsin 2f0", side=-1, kind="sin")
    s.V((0.6, 2.9), (0.6, yt - 0.3), "VS\nsignal\nsin f0", side=-1, kind="sin")
    s.line((0.6, yt - 0.3), (0.6, yt))
    s.R((0.6, yt), (2.6, yt), "RSRC", side=1)
    s.R((2.6, yt), (4.6, yt), "R1 0.67 Ω", side=1)
    s.L((4.6, yt), (6.8, yt), "L1 94.3 µH", side=1)
    s.line((6.8, yt), (8.6, yt))
    ax.add_patch(FancyBboxPatch((7.3, 0.9), 3.0, 5.4, boxstyle="round,pad=0.05", fc="none", ec="#1f5fa8", ls="--", lw=1))
    s.text((10.5, 6.1), "coated cell\n(Al oxide)", fontsize=7.5, ha="left", color="#1f5fa8")
    ym = 3.4
    s.line((8.0, yt - 0.4), (9.2, yt - 0.4))
    s.line((8.6, yt), (8.6, yt - 0.4))
    s.C((8.0, yt - 0.4), (8.0, ym), "COX\nq(v)", side=-1, curved=True)
    s.R((9.2, yt - 0.4), (9.2, ym), "ROX", side=1)
    s.line((8.0, ym), (9.2, ym))
    s.C((8.0, ym), (8.0, 1.2), "CW", side=-1)
    s.R((9.2, ym), (9.2, 1.2), "RW", side=1)
    s.line((8.0, 1.2), (9.2, 1.2))
    s.line((8.6, 1.2), (8.6, yb))
    s.line((8.6, yb), (10.6, yb))
    s.L((10.6, yb), (12.4, yb), "L2 94.3 µH", side=1)
    s.R((12.4, yb), (14.0, yb), "R2 0.67 Ω", side=1)
    s.gnd((14.0, yb))
    s.line((0.6, yb), (0.6, yb))
    s.gnd((0.6, yb))
    s.text((17.3, 4.0), "Runs: Meyer's chokes in KOH and in distilled water;\nlow-loss chokes (Q 100, Q 395) as controls.\n"
                        "Gain 1/(1 ∓ mQ/2); Manley–Rowe books\nbetween f0 and 2f0.", fontsize=8, ha="center")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


def ultrasonic(out):
    fig, ax, s = new(16, 4.8, "Expansion E3a: ultrasonic drive of the sonoluminescing bubble (expansion/ultrasonic.go)",
                     "Electrical (V, I) → mechanical (velocity v across, force through) → acoustic (pressure p across, "
                     "volume velocity through), one kronspice netlist; gyrators pass power without loss.")
    ax.set_xlim(-0.5, 31.2)
    ax.set_ylim(-0.4, 7.2)
    yt, yb = 5.4, 1.0
    s.text((4.0, 6.8), "electrical (generator, matching coil, piezo C0)", fontsize=8, color="#555555")
    s.V((0.6, yb), (0.6, yt), "VGEN\n1.92 V\n25.02 kHz", side=-1, kind="sin")
    s.R((0.6, yt), (2.4, yt), "RGEN 50 Ω", side=1)
    s.L((2.4, yt), (4.4, yt), "LMATCH 10.1 mH", side=-1)
    s.R((4.4, yt), (6.2, yt), "RWIRE 0.5 Ω", side=1)
    s.line((6.2, yt), (8.2, yt))
    s.C((6.8, yt), (6.8, yb), "C0\n4 nF", side=1)
    s.line((8.2, yb), (0.6, yb))
    s.gnd((0.6, yb))
    s.Gy((8.2, yb), (8.2, yt), (9.8, yt), (9.8, yb), "YPZT\ngyrator\nφ 0.6 N/V")
    # mechanical
    s.text((13.5, 6.8), "mechanical (piezo ring)", fontsize=8, color="#555555")
    s.line((9.8, yt), (17.2, yt))
    s.line((9.8, yb), (17.2, yb))
    s.C((10.6, yt), (10.6, yb), "CMASS\n4 g", side=1)
    s.L((12.8, yt), (12.8, yb), "LSPRING\n1/k", side=1)
    s.R((15.0, yt), (15.0, yb), "RLOSS\n1/(3 N·s/m)", side=1)
    s.Gy((17.2, yb), (17.2, yt), (18.8, yt), (18.8, yb), "YCOUPLE\nS 2 cm²")
    # acoustic
    s.text((24.4, 6.8), "acoustic (3 cm water flask, centre pressure p)", fontsize=8, color="#555555")
    s.line((18.8, yt), (30.0, yt))
    s.line((18.8, yb), (30.0, yb))
    s.C((19.6, yt), (19.6, yb), "CMODE", side=1)
    s.L((21.8, yt), (21.8, yb), "LMODE", side=1)
    s.R((24.0, yt), (24.0, yb), "RMODE\nQ 1500", side=1)
    s.R((26.4, yt), (26.4, yb), "RBUBBLE", side=1)
    s.C((28.6, yt), (28.6, yb), "CBUBBLE", side=1)
    ax.add_patch(FancyBboxPatch((25.8, 0.6), 4.6, 5.2, boxstyle="round,pad=0.05", fc="none", ec="#b03a2e", ls="--", lw=1))
    s.text((28.1, 0.25), "argon bubble R0 4.5 µm: Y₁ = G + jB", fontsize=7, color="#b03a2e")
    s.node((30.0, yt), "p", dx=0.2, dy=0.0)
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


def _arrow(s, a, b, color="#b03a2e"):
    s.ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="->", color=color, lw=1.2))


def _core(s, x, y0, y1):
    s.line((x, y0), (x, y1), lw=1)
    s.line((x + 0.15, y0), (x + 0.15, y1), lw=1)


def _prim(s, x, y0, y1):
    s.L((x, y1), (x, y0), "LP", side=-1)
    s.line((x, y1), (x, y1 + 0.3))
    s.text((x, y1 + 0.5), "from RG", fontsize=7)
    s.gnd((x, y0))
    _core(s, x + 0.45, y0 + 0.3, y1 - 0.3)


def bifilar(out):
    fig, ax, s = new(13, 7.4, "Expansion E5: Meyer's coils wound bifilar (expansion/bifilar.go)",
                     "Strands on one former coupled 0.98 (declared); strand-to-strand capacitance of touching enamelled "
                     "wire, εr 2.0 (declared), lumped as halves at the two ends (dashed). ● = start of a strand.")
    ax.set_xlim(-0.6, 21.2)
    ax.set_ylim(-0.2, 11.4)
    red = "#b03a2e"
    y0, y1 = 6.2, 9.4
    s.text((10.3, 10.9), "Output (secondary) coil, 600 turns of 36 AWG on the toroid", fontsize=9.5)
    # plain
    s.text((2.2, 10.3), "plain (the patent)", fontsize=8.5)
    _prim(s, 0.8, y0, y1)
    s.L((2.2, y0), (2.2, y1), "LS 31.7 mH\nRS 25.9 Ω", side=-1)
    s.line((2.2, y1), (2.2, y1 + 0.3), (3.2, y1 + 0.3))
    s.node((3.4, y1 + 0.3), "s", dx=0.0, dy=0.0)
    s.gnd((2.2, y0))
    ym = (y0 + y1) / 2

    def pdot(xc, top):
        s.dot((xc - 0.3, ym + 0.62 if top else ym - 0.62))

    # series (Tesla)
    x = 7.0
    s.text((x + 1.6, 10.3), "bifilar, strands in series (Tesla 512,340)", fontsize=8.5)
    _prim(s, x, y0, y1)
    xa, xb = x + 1.5, x + 2.5
    s.L((xa, y1), (xa, y0), "A", side=-1)
    s.L((xb, y0), (xb, y1), "B", side=1)
    pdot(xa, True); pdot(xb, False)
    s.line((xa, y1), (xa, y1 + 0.45))
    s.node((xa, y1 + 0.6), "s", dx=0.0, dy=0.0)
    s.line((xa, y0), (xa, y0 - 0.35), (xb, y0 - 0.35), (xb, y0))
    s.line((xb, y1), (xb, y1 + 0.3), (xb + 0.6, y1 + 0.3), (xb + 0.6, y0 - 0.6))
    s.gnd((xb + 0.6, y0 - 0.6))
    s.text(((xa + xb) / 2, y0 - 1.15), "end of A → start of B", fontsize=7, color=red)
    s.text((xb + 0.85, 8.2), "V/2 between\nneighbouring\nturns: C_sec\n0.43 nF\nacross s", fontsize=7, ha="left", color=red)
    # parallel
    x = 14.4
    s.text((x + 1.7, 10.3), "bifilar, both ends joined (strands in parallel)", fontsize=8.5)
    _prim(s, x, y0, y1)
    xa, xb = x + 1.5, x + 2.5
    s.L((xa, y1), (xa, y0), "A", side=-1)
    s.L((xb, y1), (xb, y0), "B", side=1)
    pdot(xa, True); pdot(xb, True)
    s.line((xa, y1), (xa, y1 + 0.3), (xb, y1 + 0.3), (xb, y1))
    s.dot(((xa + xb) / 2, y1 + 0.3))
    s.line(((xa + xb) / 2, y1 + 0.3), ((xa + xb) / 2, y1 + 0.45))
    s.node(((xa + xb) / 2, y1 + 0.6), "s", dx=0.0, dy=0.0)
    s.line((xa, y0), (xa, y0 - 0.35), (xb, y0 - 0.35), (xb, y0))
    s.gnd(((xa + xb) / 2, y0 - 0.35))
    s.text((xb + 0.6, 8.0), "same turns, same L;\ncopper doubled:\nRS 13.0 Ω\n(most current)", fontsize=7, ha="left", color=red)

    # chokes
    s.text((10.3, 4.6), "Chokes L1, L2 (100 turns of 24 AWG each) as one bifilar pair on one 1 in former", fontsize=9.5)

    def pair(x0, bucking):
        ya, yb = 3.0, 1.6
        xl, xr = x0 + 1.6, x0 + 4.4
        ax.add_patch(FancyBboxPatch((xl + 0.35, yb - 0.45), xr - xl - 0.7, ya - yb + 0.9, boxstyle="round,pad=0.05",
                                    fc="#f6f6f6", ec="#888888", lw=0.8, zorder=0))
        s.L((xl, ya), (xr, ya), "L1 51.6 µH", side=1)
        s.dot((xl + 0.55, ya - 0.25))
        s.line((x0, ya), (xl, ya)); s.line((xr, ya), (x0 + 6.0, ya))
        s.text((x0 - 0.1, ya), "c1\n(from R1)", fontsize=7, ha="right")
        s.text((x0 + 6.1, ya), "d\n(to D1, cell +)", fontsize=7, ha="left")
        if not bucking:
            s.L((xl, yb), (xr, yb), "L2 51.6 µH", side=-1)
            s.dot((xl + 0.55, yb + 0.25))
            s.line((x0, yb), (xl, yb)); s.line((xr, yb), (x0 + 6.0, yb))
            s.text((x0 - 0.1, yb), "k\n(cell −)", fontsize=7, ha="right")
            s.text((x0 + 6.1, yb), "c2\n(R2 → ground)", fontsize=7, ha="left")
            _arrow(s, (xl + 0.3, ya + 0.75), (xr - 0.3, ya + 0.75))
            _arrow(s, (xl + 0.3, yb - 0.75), (xr - 0.3, yb - 0.75))
            cap_l, cap_r = ("c1–k", "d–c2")
            s.text((x0 + 3.0, yb - 1.25), "aiding: loop current runs the same way in both strands,\nfluxes add: loop L = 204 µH",
                   fontsize=7.5)
        else:
            s.L((xr, yb), (xl, yb), "L2 51.6 µH", side=1)
            s.dot((xr - 0.55, yb + 0.25))
            s.line((x0, yb), (xl, yb)); s.line((xr, yb), (x0 + 6.0, yb))
            s.text((x0 - 0.1, yb), "c2\n(R2 → ground)", fontsize=7, ha="right")
            s.text((x0 + 6.1, yb), "k\n(cell −)", fontsize=7, ha="left")
            _arrow(s, (xl + 0.3, ya + 0.75), (xr - 0.3, ya + 0.75))
            _arrow(s, (xr - 0.3, yb - 0.75), (xl + 0.3, yb - 0.75))
            cap_l, cap_r = ("c1–c2", "d–k")
            s.text((x0 + 3.0, yb - 1.25), "bucking: loop current runs opposite ways,\nfluxes cancel: loop L = 2.1 µH",
                   fontsize=7.5)
        for xc, lab in ((x0 + 0.7, cap_l), (x0 + 5.3, cap_r)):
            s.line((xc, ya), (xc, (ya + yb) / 2 + 0.09), color="#1f5fa8", ls="--", lw=1)
            s.line((xc, yb), (xc, (ya + yb) / 2 - 0.09), color="#1f5fa8", ls="--", lw=1)
            for yy in ((ya + yb) / 2 + 0.09, (ya + yb) / 2 - 0.09):
                s.line((xc - 0.25, yy), (xc + 0.25, yy), color="#1f5fa8", lw=2)
            s.dot((xc, ya)); s.dot((xc, yb))
            s.text((xc + (0.35 if xc < x0 + 3 else -0.35), (ya + yb) / 2), "1.02 nF\n" + lab, fontsize=6.5,
                   ha="left" if xc < x0 + 3 else "right", color="#1f5fa8")

    pair(1.2, False)
    pair(12.0, True)
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    for name, f in [("circuit_fig1.png", fig1), ("circuit_drives.png", drives), ("circuit_pump.png", pump),
                    ("circuit_ultrasonic.png", ultrasonic), ("circuit_bifilar.png", bifilar)]:
        f(os.path.join(HERE, name))
        print("wrote", name)
