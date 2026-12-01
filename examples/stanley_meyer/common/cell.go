// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package common

import (
	"errors"
	"fmt"
	"math"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/exchange"
)

// Inch is one inch [m]; Meyer gives every dimension in inches.
const Inch = 0.0254

// Geometry is the shape of the electrodes. It fixes the "cell constant":
// the water between the electrodes has capacitance ε·G and resistance
// 1/(σ·G) with the same G, so the water's own RC is ε/σ whatever the shape
// (CLAUDE.md §3c: C from the displacement current ∂D/∂t, R from Ohm's law
// K = C·E, in the same field).
type Geometry interface {
	// G is the cell constant of the water layer [m]: C = ε·G, R = 1/(σ·G).
	// With a coating of thickness t on both electrodes the water layer is
	// thinner by t on each side.
	G(t float64) float64
	// CoatG is the cell constant of each of the two coating layers [m],
	// inner (or first plate) and outer (second plate).
	CoatG(t float64) (inner, outer float64)
	// Areas are the two electrode areas wetted by the water [m²].
	Areas() (inner, outer float64)
	// Gap is the electrode spacing [m].
	Gap() float64
	// InnerField is the electric field [V/m] at the surface of the inner
	// (first) electrode when a voltage v lies across a layer from radius
	// (or depth) 0 to thickness t of it; for plates it is v/t.
	InnerField(v, t float64) float64
	String() string
}

// Coaxial is a tube cell: an inner rod or tube of outside radius A inside
// an outer tube of inside radius B, wetted over length L (US 4,936,961
// Example I and WO 92/07861 use this shape).
type Coaxial struct{ A, B, L float64 }

// MeyerExampleI is the cell of US 4,936,961 Example I (and US 5,149,407):
// two concentric cylinders 4 in long, inner 0.5 in outside diameter,
// spacing 0.0625 in to the inner surface of the outer cylinder.
func MeyerExampleI() Coaxial {
	return Coaxial{A: 0.25 * Inch, B: (0.25 + 0.0625) * Inch, L: 4 * Inch}
}

func (c Coaxial) G(t float64) float64 {
	return 2 * math.Pi * c.L / math.Log((c.B-t)/(c.A+t))
}
func (c Coaxial) CoatG(t float64) (float64, float64) {
	return 2 * math.Pi * c.L / math.Log((c.A+t)/c.A), 2 * math.Pi * c.L / math.Log(c.B/(c.B-t))
}
func (c Coaxial) Areas() (float64, float64) { return 2 * math.Pi * c.A * c.L, 2 * math.Pi * c.B * c.L }
func (c Coaxial) Gap() float64              { return c.B - c.A }
func (c Coaxial) InnerField(v, t float64) float64 {
	return v / (c.A * math.Log((c.A+t)/c.A))
}
func (c Coaxial) String() string {
	return fmt.Sprintf("coaxial, inner OD %.4g mm, gap %.4g mm, length %.4g mm", 2*c.A*1e3, (c.B-c.A)*1e3, c.L*1e3)
}

// Plates is a parallel-plate cell of plate area Area and gap D (edge
// effects neglected).
type Plates struct{ Area, D float64 }

func (p Plates) G(t float64) float64                { return p.Area / (p.D - 2*t) }
func (p Plates) CoatG(t float64) (float64, float64) { return p.Area / t, p.Area / t }
func (p Plates) Areas() (float64, float64)          { return p.Area, p.Area }
func (p Plates) Gap() float64                       { return p.D }
func (p Plates) InnerField(v, t float64) float64    { return v / t }
func (p Plates) String() string {
	return fmt.Sprintf("parallel plates, %.4g cm², gap %.4g mm", p.Area*1e4, p.D*1e3)
}

// Interface is a bare metal–water interface: a double layer in parallel
// with the electrolysis (Faradaic) path (Randles; Bard & Faulkner,
// Electrochemical Methods, 2nd ed., §1.2, §3.4). The Faradaic path is the
// reversible voltage ΔG/2F, whose power is booked on the chemical channel
// (the Gibbs energy carried away by the gas), in series with Tafel
// kinetics i = A·J0·(exp(η/B) − 1), whose power is heat.
//
// The two electrodes are lumped into one interface: their double layers
// in series, and one Tafel law that holds the overpotential of both
// reactions (oxygen evolution dominates on stainless steel).
type Interface struct {
	Cdl float64 // double-layer capacitance per area [F/m²]
	J0  float64 // exchange current density of the overall reaction [A/m²]
	B   float64 // Tafel slope, natural-log form [V] (mV/decade ÷ 2.303)
}

// StainlessDefault is a declared stainless-steel (T-304, as Meyer
// specifies) interface in neutral water: double layer 20 µF/cm² (metals in
// aqueous solution, 10–40 µF/cm²); J0 = 1e-4 A/m² and Tafel 138 mV/decade,
// which put the current at 1 mA/cm² near 1.9 V cell voltage — the onset
// seen on bare steel electrodes in water (and sparkgap_diode's 2 V per
// cell). Declared, not measured: the examples sweep them.
func StainlessDefault() Interface { return Interface{Cdl: 0.2, J0: 1e-4, B: 0.06} }

// Coating is an insulating layer of thickness T on both electrodes (the
// user's second case: insulation paint). The water is still part of the
// dielectric, in series with the two coating layers.
type Coating struct {
	T, EpsR  float64
	Rho      float64 // volume resistivity [Ω·m]
	Strength float64 // dielectric strength [V/m]
	// Pinhole is the fraction of each electrode left bare (defects in the
	// paint); 0 = a perfect coating. Through it the water meets the metal
	// and electrolysis can run.
	Pinhole float64
	// OneSide coats only the inner (first) electrode; the other stays
	// bare metal against the water (its interface is then neglected next
	// to the coat in series with it).
	OneSide bool
	Name    string
}

// EpoxyPaint is a declared insulating epoxy paint: εr 3.6, volume
// resistivity 1e13 Ω·m, dielectric strength 20 MV/m (cured epoxy
// coatings: εr 3–4.5, 1e12–1e15 Ω·m, 15–25 MV/m; manufacturers' data).
func EpoxyPaint(t float64) Coating {
	return Coating{T: t, EpsR: 3.6, Rho: 1e13, Strength: 20e6, Name: fmt.Sprintf("epoxy paint %.3g µm", t*1e6)}
}

// AnodicOxide is the barrier oxide formed on an aluminium electrode at
// vform volts, the film of the repo's water-cell varactor
// (examples/sparkgap_diodebridge part E, examples/al_cell_pump): about
// 1.4 nm per forming volt, εr 9.5 (EPCOS), sparking above vform. Its
// leakage (Güntherschulze–Betz, exponential in field) is represented by
// the linear resistivity that passes the declared 0.1 A/m² at vform; it
// blocks only with the aluminium positive. Put on the inner electrode only
// (OneSide), the other electrode bare steel, it is the user's "same cell,
// different plates" variant of the Meyer cell.
func AnodicOxide(vform float64) Coating {
	t := 1.4e-9 * vform
	return Coating{T: t, EpsR: 9.5, Rho: vform / (0.1 * t), Strength: vform / t, OneSide: true,
		Name: fmt.Sprintf("Al anodic oxide formed at %.0f V (%.0f nm)", vform, t*1e9)}
}

// Cell is the "water capacitor": the electrodes, the water, and either
// bare interfaces or a coating.
type Cell struct {
	Geom  Geometry
	Water Water
	Iface Interface
	Coat  *Coating // nil: bare electrodes
	// Varactor makes the double layer (Gouy–Chapman–Stern) and the
	// water's permittivity (Booth saturation) voltage dependent
	// (varactor.go). Off: both linear.
	Varactor bool
	// DLInit is the double layers' starting voltage for a UIC transient
	// [V] (0: uncharged). Their time constant (water resistance × ~0.4 mF)
	// is seconds in pure water, thousands of drive periods; starting them
	// at their steady-state charge (OverpotentialFor) skips that wait.
	DLInit float64
}

// OverpotentialFor is the Tafel overpotential that carries current i [A]:
// a bare cell passing a mean current i sits at E_rev + η across its
// double layers.
func (c Cell) OverpotentialFor(i float64) float64 {
	if i <= 0 {
		return 0
	}
	return c.Iface.B * math.Log1p(i/(c.kineticArea()*c.Iface.J0))
}

// ErrBadCell reports a cell that cannot be built (a coating thicker than
// half the gap, non-positive values).
var ErrBadCell = errors.New("stanley_meyer: invalid cell")

// Validate checks the cell's values.
func (c Cell) Validate() error {
	if c.Geom == nil || c.Water.Sigma <= 0 || c.Water.EpsR <= 0 {
		return fmt.Errorf("%w: geometry and water required", ErrBadCell)
	}
	if c.Coat != nil {
		k := c.Coat
		if k.T <= 0 || 2*k.T >= c.Geom.Gap() || k.Strength <= 0 || k.EpsR <= 0 || k.Rho <= 0 || k.Pinhole < 0 || k.Pinhole >= 1 {
			return fmt.Errorf("%w: coating %+v on a %.3g mm gap", ErrBadCell, *k, c.Geom.Gap()*1e3)
		}
	}
	if c.bareFraction() > 0 && (c.Iface.Cdl <= 0 || c.Iface.J0 <= 0 || c.Iface.B <= 0) {
		return fmt.Errorf("%w: bare electrodes need an interface model", ErrBadCell)
	}
	return nil
}

// waterT is the coating thickness the water layer loses on each side
// (inner, outer).
func (c Cell) waterG() float64 {
	if c.Coat == nil {
		return c.Geom.G(0)
	}
	if c.Coat.OneSide {
		return oneSideG(c.Geom, c.Coat.T)
	}
	return c.Geom.G(c.Coat.T)
}

// oneSideG is the water's cell constant with a coat on the inner electrode only.
func oneSideG(g Geometry, t float64) float64 {
	switch x := g.(type) {
	case Coaxial:
		return 2 * math.Pi * x.L / math.Log(x.B/(x.A+t))
	case Plates:
		return x.Area / (x.D - t)
	}
	return g.G(t / 2)
}

func (c Cell) coatT() float64 {
	if c.Coat == nil {
		return 0
	}
	return c.Coat.T
}

// bareFraction is the fraction of electrode area that touches the water.
func (c Cell) bareFraction() float64 {
	if c.Coat == nil {
		return 1
	}
	return c.Coat.Pinhole
}

// WaterC is the water layer's capacitance [F].
func (c Cell) WaterC() float64 { return c.Water.EpsR * Eps0 * c.waterG() }

// WaterR is the water layer's resistance [Ω].
func (c Cell) WaterR() float64 { return 1 / (c.Water.Sigma * c.waterG()) }

// CoatC is the two coating layers' series capacitance [F] (0 when bare).
// Pinholes take a fraction of the area away from it.
func (c Cell) CoatC() float64 {
	if c.Coat == nil {
		return 0
	}
	gi, go_ := c.Geom.CoatG(c.Coat.T)
	k := c.Coat.EpsR * Eps0 * (1 - c.Coat.Pinhole)
	if c.Coat.OneSide {
		return k * gi
	}
	return k * gi * go_ / (gi + go_)
}

// CoatR is the coating's series leakage resistance [Ω] (0 when bare).
func (c Cell) CoatR() float64 {
	if c.Coat == nil {
		return 0
	}
	gi, go_ := c.Geom.CoatG(c.Coat.T)
	if c.Coat.OneSide {
		return c.Coat.Rho / gi / (1 - c.Coat.Pinhole)
	}
	return c.Coat.Rho * (1/gi + 1/go_) / (1 - c.Coat.Pinhole)
}

// DoubleLayerC is the bare interfaces' double layers in series [F].
func (c Cell) DoubleLayerC() float64 {
	ai, ao := c.Geom.Areas()
	f := c.bareFraction()
	ci, co := c.Iface.Cdl*ai*f, c.Iface.Cdl*ao*f
	return ci * co / (ci + co)
}

// kineticArea is the area that sets the Faradaic current: the smaller
// electrode's bare area.
func (c Cell) kineticArea() float64 {
	ai, ao := c.Geom.Areas()
	return math.Min(ai, ao) * c.bareFraction()
}

// FaradaicCurrent is the Tafel current at overpotential η [A].
func (c Cell) FaradaicCurrent(eta float64) float64 {
	if eta <= 0 {
		return eta * c.reverseG()
	}
	return c.kineticArea() * c.Iface.J0 * math.Expm1(eta/c.Iface.B)
}

// reverseG is a tiny conductance for reverse overpotential: with no
// stored gas the cell cannot run as a fuel cell, so the reverse current is
// negligible (it only keeps the curve continuous for Newton).
func (c Cell) reverseG() float64 { return c.kineticArea() * c.Iface.J0 / c.Iface.B * 1e-6 }

// kineticCurve is the Tafel law as a PWL i(η) curve, 10 mV steps up to the
// overpotential that drives 1 kA/cm² (far beyond any current here; the
// curve is extended linearly past it).
func (c Cell) kineticCurve() []float64 {
	cur := []float64{-1, c.FaradaicCurrent(-1), 0, 0}
	imax := 1e7 * c.kineticArea()
	for eta := 0.01; ; eta += 0.01 {
		i := c.FaradaicCurrent(eta)
		cur = append(cur, eta, i)
		if i > imax || eta > 5 {
			break
		}
	}
	return cur
}

// Names are the elements Add creates, for reading results.
type Names struct {
	// Rev is the reversible-voltage source of the Faradaic path: its
	// current is the electrolysis current (n+ → n−), its power the Gibbs
	// energy booked on the chemical channel. "" when the cell has no bare
	// area.
	Rev string
	// WaterC, WaterR, CoatC are the water layer's capacitor and resistor
	// and the coating capacitor ("" when bare). Mid is the node between the
	// electrode layer (coating or interface) and the water.
	WaterC, WaterR, CoatC, Mid string
}

// Add puts the cell between node a (the positive electrode, inner for a
// coaxial cell) and node k:
//
//	bare:   a ─[Cw ∥ Rw]─ mid ─[Cdl ∥ (Vrev + Tafel)]─ k
//	coated: a ─[Cc ∥ Rc ∥ pinholes]─ mid ─[Cw ∥ Rw]─ k
//
// The series layers can be taken in either order; this one keeps the
// water against node k. The water's power is heat; Vrev's is chemical.
func (c Cell) Add(b *circuit.Builder, name, a, k string) (Names, error) {
	if err := c.Validate(); err != nil {
		return Names{}, err
	}
	mid := name + "_m"
	n := Names{WaterC: "C" + name + "w", WaterR: "R" + name + "w", Mid: mid}
	iface := func(p, q string) {
		f := name + "_f"
		n.Rev = "V" + name + "rev"
		e := circuit.Element{Name: "C" + name + "dl", Kind: circuit.Capacitor, Value: c.DoubleLayerC()}
		if c.Varactor {
			e = circuit.Element{Name: e.Name, Kind: circuit.NonlinearCapacitor, Curve: c.DoubleLayerCurve()}
		}
		if c.DLInit != 0 {
			e.IC, e.HasIC = c.DLInit, true
		}
		b.Add(e, p, q)
		b.Add(circuit.Element{Name: n.Rev, Kind: circuit.VoltageSource, Value: ReversibleVoltage(), HasDC: true,
			Channel: exchange.Chemical, ChannelNote: "electrolysis: Gibbs energy ΔG = 2F·1.229 V per mole H2 carried off by the gas"}, p, f)
		b.NonlinearVC("B"+name+"k", f, q, c.kineticCurve())
	}
	water := func(p, q string) {
		if c.Varactor {
			b.NonlinearCapacitor(n.WaterC, p, q, c.waterChargeCurve(), circuit.Waveform{})
		} else {
			b.Capacitor(n.WaterC, p, q, c.WaterC())
		}
	}
	if c.Coat == nil {
		water(a, mid)
		b.Resistor(n.WaterR, a, mid, c.WaterR())
		iface(mid, k)
		return n, nil
	}
	n.CoatC = "C" + name + "c"
	b.Capacitor(n.CoatC, a, mid, c.CoatC())
	b.Resistor("R"+name+"c", a, mid, c.CoatR())
	if c.Coat.Pinhole > 0 {
		iface(a, mid)
	}
	water(mid, k)
	b.Resistor(n.WaterR, mid, k, c.WaterR())
	return n, nil
}

// Describe summarizes the cell's lumped values.
func (c Cell) Describe() string {
	s := fmt.Sprintf("%s; %s: water %.4g pF ∥ %.4g Ω", c.Geom, c.Water.Name, c.WaterC()*1e12, c.WaterR())
	if c.Coat != nil {
		s += fmt.Sprintf("; %s: %.4g pF ∥ %.3g Ω", c.Coat.Name, c.CoatC()*1e12, c.CoatR())
		if c.Coat.Pinhole > 0 {
			s += fmt.Sprintf(", pinholes %.3g %%", c.Coat.Pinhole*100)
		}
	} else {
		s += fmt.Sprintf("; double layers %.4g µF", c.DoubleLayerC()*1e6)
	}
	return s
}

// Impedance is the cell's small-signal impedance at frequency f [Ω],
// linearized about zero bias (no electrolysis current: below the reversible
// voltage the Faradaic path is open). For checking the circuit model.
func (c Cell) Impedance(f float64) complex128 {
	w := 2 * math.Pi * f
	par := func(cap, r float64) complex128 {
		y := complex(0, w*cap)
		if r > 0 {
			y += complex(1/r, 0)
		}
		return 1 / y
	}
	z := par(c.WaterC(), c.WaterR())
	if c.Coat != nil {
		z += par(c.CoatC(), c.CoatR())
	} else {
		z += par(c.DoubleLayerC(), 0)
	}
	return z
}
