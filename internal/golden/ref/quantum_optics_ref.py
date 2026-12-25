# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Reference numbers for quantum/optics from QuTiP and Qiskit.

Run:  python3 -m venv /tmp/q && /tmp/q/bin/pip install qutip qiskit
      /tmp/q/bin/python internal/golden/ref/quantum_optics_ref.py
The printed values are pasted into quantum/optics/reference_test.go.
Tested with QuTiP 5.4.0 and Qiskit 2.6.3. Numbers only; no code from
either package enters kronspice.
"""
import numpy as np
import qutip as qt
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector

opts = {"atol": 1e-12, "rtol": 1e-10, "nsteps": 100000}

# A. Damped, detuned Jaynes–Cummings with a thermal cavity and atom dephasing.
nc, delta, g, kappa, nth, gamma, gphi = 8, 0.3, 1.0, 0.2, 0.1, 0.05, 0.1
sm = qt.tensor(qt.destroy(2), qt.qeye(nc + 1))
a = qt.tensor(qt.qeye(2), qt.destroy(nc + 1))
H = delta * sm.dag() * sm + g * (a * sm.dag() + a.dag() * sm)
c_ops = [np.sqrt(kappa * (nth + 1)) * a, np.sqrt(kappa * nth) * a.dag(),
         np.sqrt(gamma) * sm, np.sqrt(2 * gphi) * sm.dag() * sm]
psi0 = qt.tensor(qt.basis(2, 1), qt.basis(nc + 1, 0))
ts = [0, 1, 2, 5, 10]
r = qt.mesolve(H, psi0, ts, c_ops, e_ops=[a.dag() * a, sm.dag() * sm], options=opts)
print("A JC n_cav", [f"{x:.12f}" for x in r.expect[0]])
print("A JC p_exc", [f"{x:.12f}" for x in r.expect[1]])
rss = qt.steadystate(H, c_ops)
print("A JC steady n_cav %.12f p_exc %.12f" % (qt.expect(a.dag() * a, rss), qt.expect(sm.dag() * sm, rss)))

# B. Driven damped cavity: steady state and a time-dependent drive.
nc2, d2, eps, k2 = 15, 0.5, 0.3, 1.0
b = qt.destroy(nc2 + 1)
Hb = d2 * b.dag() * b + eps * (b + b.dag())
ss = qt.steadystate(Hb, [np.sqrt(k2) * b])
print("B steady n %.12f analytic %.12f" % (qt.expect(b.dag() * b, ss), eps**2 / (d2**2 + k2**2 / 4)))
Ht = [d2 * b.dag() * b, [b + b.dag(), lambda t: 0.3 * np.sin(0.5 * t)]]
r = qt.mesolve(Ht, qt.basis(nc2 + 1, 0), [0, 5, 10], [np.sqrt(k2) * b], e_ops=[b.dag() * b], options=opts)
print("B driven n", [f"{x:.12f}" for x in r.expect[0]])

# C. CHSH with a type-II SPDC pair, multi-pair emission, loss and dark counts.
K, rsq, eta, dark = 3, 0.3, 0.8, 1e-4
d = K + 1
modes = [qt.tensor(*[qt.destroy(d) if i == k else qt.qeye(d) for i in range(4)]) for k in range(4)]
aH, aV, bH, bV = modes
t = np.tanh(rsq)
psi = 0
for n in range(K + 1):
    for k in range(K + 1 - n):
        c = t ** (n + k) * (-1) ** k / np.cosh(rsq) ** 2
        psi = psi + c * qt.tensor(qt.basis(d, n), qt.basis(d, k), qt.basis(d, k), qt.basis(d, n))
lost = 1 - psi.norm() ** 2
print("C lost %.15e" % lost)

def rot(x, y, th):  # b† = U a†, U = [[c, -s], [s, c]]
    return (th * (x.dag() * y - y.dag() * x)).expm()

def clicks(state):
    dims = [d] * 4
    pops = np.abs(state.full().ravel()) ** 2
    out = np.zeros(16)
    for idx, p in enumerate(pops):
        if p == 0:
            continue
        occ = np.unravel_index(idx, dims)
        q = [(1 - dark) * (1 - eta) ** n for n in occ]
        for mask in range(16):
            v = p
            for i in range(4):
                v *= (1 - q[i]) if (mask >> i) & 1 else q[i]
            out[mask] += v
    return out

def corr(pr):  # detectors: 0 A+ (aH), 1 A- (aV), 2 B+ (bH), 3 B- (bV)
    def pick(x, y):
        s = 0
        for m, p in enumerate(pr):
            on = lambda k: (m >> k) & 1
            if on(x) and on(y) and on(0) != on(1) and on(2) != on(3):
                s += p
        return s
    pp, mm, pm, mp = pick(0, 2), pick(1, 3), pick(0, 3), pick(1, 2)
    return (pp + mm - pm - mp) / (pp + mm + pm + mp), pp + mm + pm + mp

E = {}
for ta in (0, np.pi / 4):
    for tb in (np.pi / 8, 3 * np.pi / 8):
        st = rot(bH, bV, tb) * rot(aH, aV, ta) * psi
        E[(ta, tb)] = corr(clicks(st))
        print("C E(%.6f,%.6f) = %.12f coinc %.12e" % (ta, tb, *E[(ta, tb)]))
S = E[(0, np.pi / 8)][0] - E[(0, 3 * np.pi / 8)][0] + E[(np.pi / 4, np.pi / 8)][0] + E[(np.pi / 4, 3 * np.pi / 8)][0]
print("C S = %.12f" % abs(S))

# D. Heralded single photon from a two-mode squeezed source.
K2, r2, eh = 6, 0.4, 0.5
d2m = K2 + 1
s_, i_ = qt.destroy(d2m), qt.destroy(d2m)
sig = qt.tensor(qt.destroy(d2m), qt.qeye(d2m)); idl = qt.tensor(qt.qeye(d2m), qt.destroy(d2m))
psi = sum(np.tanh(r2) ** n / np.cosh(r2) * qt.tensor(qt.basis(d2m, n), qt.basis(d2m, n)) for n in range(d2m))
rho = psi * psi.dag()
M = sum(n * eh * (1 - eh) ** (n - 1) * qt.tensor(qt.qeye(d2m), qt.fock_dm(d2m, n)) for n in range(1, d2m))
sq = M.sqrtm()
rc = sq * rho * sq
ph = rc.tr(); rc = rc / ph
ns = qt.expect(sig.dag() * sig, rc)
g2 = qt.expect(sig.dag() * sig.dag() * sig * sig, rc) / ns ** 2
print("D herald p %.12f  <n_s> %.12f  g2 %.12f" % (ph, ns, g2))

# E. Qiskit: Bell state |Psi-> analyzed at polarizer angles, and dual-rail optics.
def bell_E(ta, tb):
    qc = QuantumCircuit(2)
    qc.x(1); qc.h(0); qc.cx(0, 1); qc.z(0)       # (|01> - |10>)/sqrt2 (q0 = A)
    qc.ry(-2 * ta, 0); qc.ry(-2 * tb, 1)
    p = Statevector(qc).probabilities_dict()
    return sum(v * (1 if k.count("1") % 2 == 0 else -1) for k, v in p.items())
for ta, tb in [(0, np.pi / 8), (0, 3 * np.pi / 8), (np.pi / 4, np.pi / 8), (np.pi / 4, 3 * np.pi / 8), (0.3, 1.1)]:
    print("E qiskit E(%.6f,%.6f) = %.15f" % (ta, tb, bell_E(ta, tb)))
qc = QuantumCircuit(1)
qc.ry(2 * 0.37, 0); qc.p(1.1, 0); qc.ry(2 * 0.81, 0); qc.p(-0.4, 0); qc.ry(2 * 0.2, 0)
sv = Statevector(qc).data
print("E qiskit dual-rail amps %.15f%+.15fj %.15f%+.15fj" % (sv[0].real, sv[0].imag, sv[1].real, sv[1].imag))
