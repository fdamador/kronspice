# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Shared by plot.py and plot3d.py."""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, INK, GREY = "#257de0", "#f47230", "#222222", "#777777"
MID, RIM, RIN = 2.775, 5.0, 0.55
CMAP = matplotlib.colors.LinearSegmentedColormap.from_list("inout", [BLUE, "#ffffff", ORANGE])
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "axes.axisbelow": True, "legend.frameon": False})


def load(name):
    with open(os.path.join(HERE, "data", name + ".csv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def maps(path):
    raw = open(path, "rb").read()
    nf, nz, nr = np.frombuffer(raw, "<i4", 3)
    x = np.frombuffer(raw, "<f4", offset=12)
    return x[:nr], x[nr:nr + nz], x[nr + nz:].reshape(nf, 4, nz, nr)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, name), dpi=140)
    plt.close(fig)
