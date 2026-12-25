// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

// chshSPDC runs the CHSH experiment on a type-II SPDC pair: modes 0, 1
// are beam A's H and V, modes 2, 3 beam B's; each side rotates its
// polarization (a beam splitter between its H and V modes) and puts a
// threshold detector on each output. nmax caps the total photon number.
// Settings: A at 0, π/4; B at π/8, 3π/8 (polarizer angles), the optimal
// choice for |Ψ⁻⟩. Returns E for (a,b), (a,b′), (a′,b), (a′,b′), S, the
// coincidence probability per gate, and the truncation loss.
func chshSPDC(r, eta, dark float64, nmax int) (E [4]float64, S, coinc, lost float64, err error) {
	s, err := Modes(4, nmax)
	if err != nil {
		return
	}
	src, err := PolarizationPair(s, 0, 1, 2, 3, r)
	if err != nil {
		return
	}
	lost = src.Lost
	dets := []Detector{{0, eta, dark}, {1, eta, dark}, {2, eta, dark}, {3, eta, dark}}
	const p8 = 0.39269908169872414 // π/8
	set := [4][2]float64{{0, p8}, {0, 3 * p8}, {2 * p8, p8}, {2 * p8, 3 * p8}}
	for i, ab := range set {
		net := NewNetwork(4).BeamSplitter(0, 1, ab[0], 0).BeamSplitter(2, 3, ab[1], 0)
		var out []complex128
		out, err = net.Transform(s, src.Ket)
		if err != nil {
			return
		}
		var pr []float64
		pr, err = Clicks(s, Populations(out), dets)
		if err != nil {
			return
		}
		E[i], coinc = Correlation(pr, 0, 1, 2, 3)
	}
	S = abs(E[0] - E[1] + E[2] + E[3])
	return
}

// CHSH is the exported form of the SPDC Bell test (see chshSPDC).
func CHSH(r, eta, dark float64, nmax int) (E [4]float64, S, coinc, lost float64, err error) {
	return chshSPDC(r, eta, dark, nmax)
}

func abs(x float64) float64 {
	if x < 0 {
		return -x
	}
	return x
}
