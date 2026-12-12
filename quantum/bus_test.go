// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
)

// Directly coupled transmons: the composite solver's closest approach
// equals black-box Exchange's splitting F₂ − F₁ of the same circuit with
// qubit b at the found scale. Because g grows with qubit b's E_J, the
// closest approach sits slightly below resonance (u* ≈ −g²/(f/2)²·…), and
// its half-splitting is within O(g/f)² of Exchange's resonant g.
func TestBusExchangeDirect(t *testing.T) {
	EC := 0.25 * hGHz
	Ca := capFor(EC)
	c := twoTransmons(t, Ca, Ca, 4e-15, 60*EC, 60*EC)
	r, err := BusExchange(c, "a", "b", BusOptions{})
	if err != nil {
		t.Fatal(err)
	}
	at := twoTransmons(t, Ca, Ca, 4e-15, 60*EC, 60*EC*r.Scale)
	ex, err := Exchange(at, "a", "b", CouplingOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if d := rel(2*r.G, ex.F2-ex.F1); d > 1e-5 {
		t.Errorf("composite splitting %g Hz at scale %g, black box %g Hz (%.2g)", 2*r.G, r.Scale, ex.F2-ex.F1, d)
	}
	res, err := Exchange(c, "a", "b", CouplingOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if d := rel(r.G, res.G); d > 2*math.Pow(res.G/res.Fa, 2)*4 {
		t.Errorf("closest-approach g %g Hz, resonant g %g Hz", r.G, res.G)
	}
	t.Logf("direct: composite g %.4f MHz at scale %.6f (conv %.1e, dim %d); black-box splitting there /2 %.4f MHz; resonant g %.4f MHz",
		r.G/1e6, r.Scale, r.Convergence, r.Dim, (ex.F2-ex.F1)/2e6, res.G/1e6)
}

// Two transmons coupled only through a resonator bus: the closest
// approach equals the second-order (Schrieffer–Wolff) exchange, which here
// is the bus path minus the small direct term the capacitance network
// leaves between the islands, to the next order (g/Δ)²; and g_eff grows as
// the bus approaches the qubits.
func TestBusExchangeResonator(t *testing.T) {
	EC := 0.25 * hGHz
	Cq := capFor(EC)
	Cg, Cr := 3e-15, 400e-15
	geff := func(fr float64) *BusResult {
		Lr := 1 / (math.Pow(2*math.Pi*fr, 2) * Cr)
		c := build(t, func(b *circuit.Builder) {
			b.Model("qa", "jj", map[string]float64{"icrit": icFor(50 * EC)}).
				Model("qb", "jj", map[string]float64{"icrit": icFor(55 * EC)}).
				Josephson("JA", "a", "0", "qa").Capacitor("CA", "a", "0", Cq).
				Josephson("JB", "b", "0", "qb").Capacitor("CB", "b", "0", Cq).
				Capacitor("CGA", "a", "r", Cg).Capacitor("CGB", "b", "r", Cg).
				Capacitor("CR", "r", "0", Cr).Inductor("LR", "r", "0", Lr)
		})
		r, err := BusExchange(c, "a", "b", BusOptions{})
		if err != nil {
			t.Fatal(err)
		}
		return r
	}
	far, near := geff(8e9), geff(6e9)
	for _, r := range []*BusResult{far, near} {
		ga, gb := r.Direct["a:r"], r.Direct["b:r"]
		if d := rel(r.G, r.Dispersive); d > 0.01 {
			t.Errorf("g_eff %g Hz, dispersive %g Hz (g_a %g, g_b %g)", r.G, r.Dispersive, ga, gb)
		}
		t.Logf("bus: g_eff %.4f MHz at %.4f GHz (scale %.4f), second order %.4f MHz, g_a %.2f g_b %.2f MHz, dressed fa %.4f fb %.4f GHz, conv %.1e, dim %d",
			r.G/1e6, r.F/1e9, r.Scale, r.Dispersive/1e6, ga/1e6, gb/1e6, r.Fa/1e9, r.Fb/1e9, r.Convergence, r.Dim)
	}
	if !(near.G > far.G) {
		t.Errorf("g_eff should grow as the bus approaches: %g (8 GHz) vs %g (6 GHz)", far.G, near.G)
	}
}

func TestBusExchangeErrors(t *testing.T) {
	EC := 0.25 * hGHz
	c := twoTransmons(t, capFor(EC), capFor(EC), 4e-15, 60*EC, 60*EC)
	if _, err := BusExchange(c, "a", "zz", BusOptions{}); !errors.Is(err, ErrCoupling) {
		t.Errorf("missing node: %v", err)
	}
	// Qubits too far apart to tune into resonance within ×½…×2.
	far := twoTransmons(t, capFor(EC), capFor(EC), 4e-15, 20*EC, 120*EC)
	if _, err := BusExchange(far, "a", "b", BusOptions{}); !errors.Is(err, ErrCoupling) {
		t.Errorf("no anticrossing: %v", err)
	}
}
