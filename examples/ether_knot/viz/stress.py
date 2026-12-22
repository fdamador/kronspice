# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Maps of the relaxed knot's stress on the (ρ, z) half-plane.

python examples/ether_knot/viz/stress.py examples/ether_knot/stress/stress_b10_h0.07.csv examples/ether_knot/stress/stress.png

Panels: the pressure p = tr T / 3 (positive pushes outward, negative pulls
inward), its two parts (magnetic +e4/3, stiffness −e2/3), and the shear
T_ρz. Written by `go run ./examples/ether_knot -stress DIR`.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


def main(src, out):
    d = np.genfromtxt(src, delimiter=",", names=True)
    rho, z = np.unique(d["rho"]), np.unique(d["z"])
    shape = (len(z), len(rho))

    def grid(name):
        return d[name].reshape(shape)

    p = (grid("Trr") + grid("Tpp") + grid("Tzz")) / 3
    pm, ps = grid("e4") / 3, -grid("e2") / 3
    panels = [(p, "pressure p = tr T / 3"), (pm, "magnetic part +e4/3 (pushes out)"),
              (ps, "stiffness part −e2/3 (pulls in)"), (grid("Trz"), "shear T_ρz")]
    win = 4.0
    keep_r, keep_z = rho <= win, np.abs(z) <= win
    fig, axs = plt.subplots(1, 4, figsize=(15, 4.6), constrained_layout=True)
    for ax, (f, title) in zip(axs, panels):
        f = f[np.ix_(keep_z, keep_r)]
        m = np.max(np.abs(f)) or 1
        im = ax.pcolormesh(rho[keep_r], z[keep_z], f, cmap="RdBu_r", vmin=-m, vmax=m, shading="auto")
        ax.contour(rho[keep_r], z[keep_z], p[np.ix_(keep_z, keep_r)], levels=[0], colors="k", linewidths=0.8)
        ax.set_aspect("equal")
        ax.set_xlabel("ρ (ℓ)")
        ax.set_title(title, fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.8)
    axs[0].set_ylabel("z (ℓ)")
    fig.suptitle("Ether knot stress (κ2 = κ4 = 1); black line: p = 0 (red pushes out, blue pulls in)")
    fig.savefig(out, dpi=130)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
