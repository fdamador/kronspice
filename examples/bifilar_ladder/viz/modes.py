# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Natural modes of the per-turn ladder: the bifilar's own 1/4, 1/2 and 3/4-wave resonances.

The ladder (viz/network_<shape>_bifilar.json, written by `go run ./examples/bifilar_ladder`) is
turn currents i and node voltages v with  L di/dt = Dᵀ v,  C dv/dt = −D i  (D: node × turn incidence),
so its lossless natural modes are  ω² L i = Dᵀ C⁻¹ D i.  Base grounded, top open (Tesla's secondary).
In the Tesla bifilar the two strands are a folded two-wire line: in its first three modes each strand
holds 1/4, 1/2 and 3/4 of a wavelength (the whole wire 1/2, 1 and 3/2), with the current shapes
sin(πs/2), sin(πs), sin(3πs/2) along each strand measured from its free end (s = 0 at the base for
strand A, at the top for strand B). The overlap with that shape, strand by strand, is printed; the wave speed on the
wire is v = f·λ = f·ℓ_strand/q. Writes viz/modes_<shape>.json for the field animation.
"""
import json, os, math
import numpy as np
from scipy.linalg import eigh

here = os.path.dirname(os.path.abspath(__file__))
C0 = 299792458.0
SHAPES = ["tube", "cone45", "flat"]
CASES = [("quarter", 0.25), ("half", 0.5), ("three_quarter", 0.75)]


def modes(net, grounded):
    L = np.array(net["L"]); C = np.array(net["C"]); nt = net["turns"]
    D = np.zeros((nt + 1, nt))
    for t in range(nt):
        D[t, t], D[t + 1, t] = 1, -1
    keep = list(range(1, nt + 1)) if grounded else list(range(nt + 1))
    Dk, Ck = D[keep], C[np.ix_(keep, keep)]
    K = Dk.T @ np.linalg.solve(Ck, Dk)
    w2, I = eigh(K, L)
    out = []
    for n in range(len(w2)):
        if w2[n] <= 1e-6 * w2.max():
            continue
        w = math.sqrt(w2[n])
        i = I[:, n]
        v = np.zeros(nt + 1)
        # from C dv/dt = −D i with i(t) = i·cos ωt:  v(t) = −(C⁻¹D i/ω)·sin ωt
        v[keep] = -np.linalg.solve(Ck, Dk @ i) / w
        out.append((w / (2 * math.pi), i, v))
    return out


def strand_shape(q, nt):
    """Current along the wire for q wavelengths per strand: zero at each strand's free end (base, top)."""
    n = nt // 2
    sa = (np.arange(n) + 0.5) / n
    a = np.sin(2 * math.pi * q * sa)          # strand A from the base
    b = np.sin(2 * math.pi * q * (1 - sa))    # strand B toward the top
    return np.concatenate([a, b])


def run():
    for tag in SHAPES:
        net = json.load(open(os.path.join(here, f"network_{tag}_bifilar.json")))
        nt = net["turns"]
        res = {"wire_m": net["wire_m"], "modes": {}}
        ms = modes(net, True)
        for n, (key, q) in enumerate(CASES):
            f, i, v = ms[n]
            ref = strand_shape(q, nt)
            h = nt // 2
            ov = np.mean([abs(i[k] @ ref[k]) / (np.linalg.norm(i[k]) * np.linalg.norm(ref[k]))
                          for k in (slice(0, h), slice(h, nt))])  # each strand on its own (sign free)
            if i[:h] @ ref[:h] < 0:
                i, v = -i, -v
            scale = 1e-3 / np.abs(i).max()  # 1 mA peak turn current
            i, v = i * scale, v * scale
            C = np.array(net["C"])
            vel = f * (net["wire_m"] / 2) / q
            res["modes"][key] = {"f_Hz": f, "q": q, "overlap": float(ov), "velocity_factor": vel / C0,
                                 "free_ends_f_Hz": [m[0] for m in modes(net, False)[:3]],
                                 "i": i.tolist(), "v": v.tolist(), "q_node": (C @ v).tolist(),
                                 "q_ground": (-np.array(net["cnode"]) * v).tolist()}
            print(f"{tag:7s} mode {n+1}: {q:.2f} λ per strand  f = {f/1e6:7.3f} MHz  shape overlap {ov:.3f}  "
                  f"wave speed v/c = {vel/C0:.3f}  (both ends free: {modes(net, False)[n][0]/1e6:.3f} MHz)")
        json.dump(res, open(os.path.join(here, f"modes_{tag}.json"), "w"))


if __name__ == "__main__":
    run()
