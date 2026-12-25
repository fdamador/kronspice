# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Independent check of stage B by forces, not energy.

python3 examples/magnet_motor/viz/dipole_check.py

Each of B's 24 magnets is a point dipole (12 on the rotor at radius R,
radially magnetized, 12 on the stator at R + s, facing them). The force
on every rotor magnet from every stator magnet is the dipole–dipole force
law (Jackson 5.69 / Yung, Landecker & Villani 1998), summed directly; the
shaft torque is Σ (r × F)_z and the repelling (radial) force Σ F·r̂.
Two pole layouts: alternating (N S N S, the model in params.go) and all
like poles facing (every pair always repels). Mean torque over a turn
is printed for both.
"""
import numpy as np

MU0 = 4e-7 * np.pi
R, s, m = 0.06, 0.016, 10.0   # rotor radius, centre spacing, moment [A·m²]

def force(m1, r1, m2, r2):
    """Force on dipole 2 at r2 from dipole 1 at r1."""
    r = r2 - r1
    d = np.linalg.norm(r)
    u = r / d
    return 3 * MU0 / (4 * np.pi * d**4) * (np.dot(m2, u) * m1 + np.dot(m1, u) * m2
                                           + np.dot(m1, m2) * u - 5 * np.dot(m1, u) * np.dot(m2, u) * u)

def run(layout, n=3600):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    T, Fr = np.zeros(n), np.zeros(n)
    a = 2 * np.pi * np.arange(12) / 12
    sign = (-1.0) ** np.arange(12) if layout == "alternating" else np.ones(12)
    st_r = np.stack([(R + s) * np.cos(a), (R + s) * np.sin(a), 0 * a], 1)
    st_m = np.stack([-sign * m * np.cos(a), -sign * m * np.sin(a), 0 * a], 1)  # pointing in
    for i, t in enumerate(th):
        b = a + t
        ro_r = np.stack([R * np.cos(b), R * np.sin(b), 0 * b], 1)
        ro_m = np.stack([-sign * m * np.cos(b), -sign * m * np.sin(b), 0 * b], 1)  # like poles face
        for j in range(12):
            F = sum(force(st_m[k], st_r[k], ro_m[j], ro_r[j]) for k in range(12))
            T[i] += ro_r[j][0] * F[1] - ro_r[j][1] * F[0]
            Fr[i] += np.dot(F, ro_r[j]) / R
    return th, T, Fr

for layout in ("alternating", "all like poles facing"):
    th, T, Fr = run(layout)
    print(f"{layout:24s} torque peak {np.abs(T).max():9.3f} N·m  mean over a turn {T.mean():+.2e} N·m  "
          f"(ratio {abs(T.mean())/np.abs(T).max():.1e});  radial push mean {Fr.mean():9.1f} N, min {Fr.min():9.1f} N")
