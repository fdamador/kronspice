// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Package optics is kronspice's quantum-optics layer: photons as circuit
// parts, open quantum systems, and the quantized modes of cavities and
// transmission lines built as Kron networks (doc/quantum-plan.md, Q8).
//
// It has four parts:
//
//  1. A Fock space of several modes (Space) with dense complex operators
//     (Op): ladder, number and qubit operators, tensor products, the
//     matrix exponential.
//  2. A linear optical network (Network): beam splitters, phase shifters
//     and loss written, as in Kron's method, as primitive two-port
//     elements whose composition is a change of frame U = U_n ⋯ U_1 on the
//     mode amplitudes. Photon-number states pass through it exactly by
//     permanents (Scheel, quant-ph/0406127; Aaronson & Arkhipov 2011), so
//     Hong–Ou–Mandel interference and entangled-pair analyzers are circuit
//     parts. Sources (single photons, coherent states, two-mode squeezed
//     vacuum and the type-II SPDC polarization pair) and detectors (photon
//     counters and threshold detectors with efficiency and dark counts)
//     complete it.
//  3. A Lindblad master-equation solver (Master): any Hamiltonian, any
//     jump operators, a time-dependent drive, deterministic RK4, a steady
//     state from the Liouvillian, and the energy ledger of §3c in Alicki's
//     form — the heat each jump channel exchanges, the drive's work, and
//     the stored energy close to round-off.
//  4. Quantized lines and cavities (Line, MultimodeQED): an LC ladder,
//     Kron's network of a transmission line, is quantized by
//     quantum.Quantize; its modes, zero-point voltages and the coupling of
//     an atom or qubit at any node give the multimode Jaynes–Cummings
//     Hamiltonian, solved with part 3.
//
// Hamiltonians are written as H/ħ in rad/s; energies on the ledger are
// converted to joules with quantum.HBar. Everything is standard quantum
// optics (Loudon, The Quantum Theory of Light, 3rd ed., 2000; Gerry &
// Knight, Introductory Quantum Optics, 2005; Breuer & Petruccione, The
// Theory of Open Quantum Systems, 2002) and is checked against QuTiP and
// Qiskit with the numbers in internal/golden/ref/quantum_optics_ref.py.
package optics
