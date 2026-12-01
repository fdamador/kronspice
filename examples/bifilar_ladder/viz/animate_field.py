# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Animated near field of each bifilar coil in its own 1/4, 1/2 and 3/4-wave modes (per strand).

Sources: the natural modes from viz/modes.py (base grounded, top open), scaled to 1 mA peak turn
current: every turn's current and every node's charge, a quarter cycle apart.
Fields are quasi-static (the coil is far smaller than a wavelength: 5-10 cm against 6-20 m):
  B lines   = contours of the flux function ψ = r·A_φ, A_φ of each current loop (Smythe 1950 §7.10)
  potential = Σ ring charges, φ = q/(4π ε0) · (2/π) K(m) / √((a+r)² + dz²), m = 4ar/((a+r)² + dz²)
The grounded surroundings (can wall at 2R for the tube, plane 5 cm below the base for the cone and spiral)
carry the opposite of each ground capacitor's charge, placed on the facing surface as in the circuit's model.
python3 examples/bifilar_ladder/viz/animate_field.py
"""
import csv, json, os, math
import numpy as np
from scipy.special import ellipk, ellipe
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.animation import FuncAnimation, PillowWriter

here = os.path.dirname(os.path.abspath(__file__))
MU0, EPS0 = 4e-7 * math.pi, 8.8541878128e-12
INK, INK2 = "#191919", "#666666"
DIV = LinearSegmentedColormap.from_list("div", ["#1757ac", "#519ced", "#efefef", "#f28b8b", "#b02626"])
FR = [("quarter", "¼ λ per strand"), ("half", "½ λ per strand"), ("three_quarter", "¾ λ per strand")]
SHAPES = [("tube", "Tube (solenoid)"), ("cone45", "Cone, 45°"), ("flat", "Flat spiral")]
FRAMES = 30


def loop_psi(a, z0, R, Z):
    r = np.abs(R) + 1e-12
    dz = Z - z0
    den = (a + r) ** 2 + dz ** 2
    m = np.clip(4 * a * r / den, 0, 1 - 1e-9)
    k = np.sqrt(m)
    aphi = MU0 / (math.pi * k) * np.sqrt(a / r) * ((1 - m / 2) * ellipk(m) - ellipe(m))
    return r * aphi  # per ampere


def ring_phi(a, z0, R, Z):
    r = np.abs(R)
    dz = Z - z0
    den = (a + r) ** 2 + dz ** 2
    m = np.clip(4 * a * r / den, 0, 1 - 1e-6)
    return 1 / (4 * math.pi * EPS0) * (2 / math.pi) * ellipk(m) / np.sqrt(den)  # per coulomb


def load(tag):
    net = json.load(open(os.path.join(here, f"network_{tag}_bifilar.json")))
    md = json.load(open(os.path.join(here, f"modes_{tag}.json")))["modes"]
    out = {}
    g_at = net["ground_at"]
    for key, m in md.items():
        d = {"f": m["f_Hz"], "I": [], "Q": [], "G": []}
        for (r, z), i in zip(net["turn_rz"], m["i"]):
            d["I"].append((r, z, complex(i, 0)))
        for (r, z), q, g in zip(net["node_rz"], m["q_node"], m["q_ground"]):
            d["Q"].append((r, z, 1j * q))   # v(t) = −v·sin ωt: charge leads the current by 90°
            d["G"].append((g_at, z, 1j * g) if net["ground"] == "can" else (r, -g_at, 1j * g))
        out[key] = d
    return out


def build(tag, title):
    data = load(tag)
    turns = data["quarter"]["I"]
    rs = [t[0] for t in turns]; zs = [t[1] for t in turns]
    g = data["quarter"]["G"]
    allr = rs + [x[0] for x in g]; allz = zs + [x[1] for x in g]
    rout = max(allr) * 1.12
    zlo, zhi = min(allz) - 0.12 * rout, max(allz) + 0.12 * rout
    if zhi - zlo < 1.4 * rout:
        c = (zhi + zlo) / 2; zlo, zhi = c - 0.7 * rout, c + 0.7 * rout
    if tag != "tube":
        zlo = -0.05 - 0.004
    rr = np.linspace(-rout, rout, 241)
    zz = np.linspace(zlo, zhi, 221)
    R, Z = np.meshgrid(rr, zz)
    fields = []
    for key, _ in FR:
        d = data[key]
        psi = sum(c * loop_psi(a, z0, R, Z) for a, z0, c in d["I"])
        phi = sum(c * ring_phi(a, z0, R, Z) for a, z0, c in d["Q"] + d["G"])
        # mask the wire neighbourhoods so the log singularity does not set the scale
        mask = np.zeros_like(R, dtype=bool)
        for a, z0, _ in d["I"]:
            mask |= (np.abs(np.abs(R) - a) < 0.0018) & (np.abs(Z - z0) < 0.0018)
        ph_amp = np.percentile(np.abs(phi[~mask]), 99)
        ps_amp = np.abs(psi[~mask]).max()
        fields.append((psi, phi, mask, ph_amp, ps_amp, d))
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 5.2))
    plt.rcParams.update({"font.size": 9})
    strandA = [(a, z) for i, (a, z, _) in enumerate(turns) if i < len(turns) // 2]
    strandB = [(a, z) for i, (a, z, _) in enumerate(turns) if i >= len(turns) // 2]

    def draw(n):
        wt = 2 * math.pi * n / FRAMES
        rot = complex(math.cos(wt), math.sin(wt))
        for ax, (key, lab), (psi, phi, mask, pa, sa, d) in zip(axs, FR, fields):
            ax.clear()
            ph = np.real(phi * rot); ph = np.ma.array(ph, mask=mask)
            ax.imshow(ph, extent=(rr[0] * 1e3, rr[-1] * 1e3, zz[0] * 1e3, zz[-1] * 1e3), origin="lower",
                      cmap=DIV, vmin=-pa, vmax=pa, aspect="equal", interpolation="bilinear")
            ps = np.real(psi * rot)
            lv = np.linspace(-sa, sa, 25)
            lv = lv[np.abs(lv) > 1e-9 * sa]
            ax.contour(rr * 1e3, zz * 1e3, ps, levels=lv, colors=INK, linewidths=0.7)
            for sgn in (1, -1):
                ax.plot([sgn * a * 1e3 for a, _ in strandA], [z * 1e3 for _, z in strandA], "o", ms=3.2, color=INK)
                ax.plot([sgn * a * 1e3 for a, _ in strandB], [z * 1e3 for _, z in strandB], "o", ms=3.2,
                        mfc="#ffffff", mec=INK, mew=0.8)
            ax.axvline(0, color=INK2, lw=0.5, ls=":")
            if tag == "tube":
                for sgn in (1, -1):
                    ax.axvline(sgn * 2 * 25, color=INK2, lw=2.5)
            else:
                ax.axhline(-50, color=INK2, lw=2.5)
            ax.set_title(f"{lab}: {d['f'] / 1e6:.1f} MHz", loc="left", color=INK, fontsize=11)
            ax.set_xlabel("r (mm), section through the axis"); ax.set_ylabel("z (mm)")
            ax.tick_params(colors=INK2, labelsize=8)
        fig.suptitle(f"{title}, 10 + 10 turn Tesla bifilar: own modes, phase {360 * n / FRAMES:3.0f}°\n"
                     "(black lines: B field;  colour: electric potential, blue − / red +;  ● strand A  ○ strand B;  grey: grounded can or plane)",
                     color=INK, fontsize=10.5)
        return []

    fig.tight_layout(rect=(0, 0, 1, 0.94))
    anim = FuncAnimation(fig, draw, frames=FRAMES, blit=False)
    out = os.path.join(here, f"field_{tag}_bifilar.gif")
    anim.save(out, writer=PillowWriter(fps=10), dpi=80)
    draw(3); fig.savefig(os.path.join(here, f"field_{tag}_bifilar.png"), dpi=130)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    for tag, title in SHAPES:
        build(tag, title)
