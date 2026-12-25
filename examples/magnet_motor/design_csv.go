// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

// The design file (FDA, 2026-12-16): every physical dimension and setting
// of the machine in one CSV, one row per parameter, columns
//
//	name,value,unit,description
//
// in the units of the unit column (mm, µF, degrees … as a builder
// measures them; converted to SI here). Every parameter must appear
// exactly once; an unknown, repeated, missing, non-numeric or out-of-range
// row is an error naming the row, so a file never runs with a silent
// default. Lines starting with # are comments. `-template` writes the file
// filled with Default().

import (
	"encoding/csv"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"strconv"
	"strings"
)

// base is the design that -sweep, -match and -evolve start from: Default(),
// or the -design file.
var base = Default()

// ErrDesignFile marks a design file that cannot be used (exit code 2).
var ErrDesignFile = errors.New("design file")

// param is one row of the design file.
type param struct {
	Name, Unit, Group, Desc string
	Scale                   float64 // SI value = file value × Scale
	Min, Max                float64 // allowed range in file units
	MinOpen                 bool    // Min itself not allowed
	Integer                 bool
	D                       func(*Design) *float64  // field in Design
	R                       func(*RunSpec) *float64 // or in RunSpec
}

func (p param) ptr(d *Design, r *RunSpec) *float64 {
	if p.D != nil {
		return p.D(d)
	}
	return p.R(r)
}

const deg = math.Pi / 180

// diameter helpers: the file gives diameters, Design holds radii.
var params = []param{
	// motor and supply
	{Name: "supply_voltage", Unit: "V rms", Group: "supply", Desc: "mains voltage", Scale: 1, Min: 1, Max: 1000, D: func(d *Design) *float64 { return &d.Vrms }},
	{Name: "supply_frequency", Unit: "Hz", Group: "supply", Desc: "mains frequency", Scale: 1, Min: 1, Max: 1000, D: func(d *Design) *float64 { return &d.F }},
	{Name: "motor_stator_L", Unit: "H", Group: "motor", Desc: "main stator winding self-inductance (Hoffmann 1949)", Scale: 1, Min: 0, MinOpen: true, Max: 100, D: func(d *Design) *float64 { return &d.Ls }},
	{Name: "motor_mutual_M", Unit: "H", Group: "motor", Desc: "stator–rotor mutual inductance (must be < sqrt(Ls·Lr))", Scale: 1, Min: 0, MinOpen: true, Max: 100, D: func(d *Design) *float64 { return &d.M }},
	{Name: "motor_rotor_L", Unit: "H", Group: "motor", Desc: "rotor coil self-inductance", Scale: 1, Min: 0, MinOpen: true, Max: 100, D: func(d *Design) *float64 { return &d.Lr }},
	{Name: "motor_stator_R", Unit: "ohm", Group: "motor", Desc: "main stator winding resistance", Scale: 1, Min: 0, MinOpen: true, Max: 1e4, D: func(d *Design) *float64 { return &d.Rs }},
	{Name: "motor_rotor_R", Unit: "ohm", Group: "motor", Desc: "rotor coil resistance", Scale: 1, Min: 0, MinOpen: true, Max: 1e4, D: func(d *Design) *float64 { return &d.Rr }},
	{Name: "motor_aux_turns_ratio", Unit: "", Group: "motor", Desc: "auxiliary winding turns ÷ main winding turns", Scale: 1, Min: 0, MinOpen: true, Max: 10, D: func(d *Design) *float64 { return &d.A }},
	{Name: "motor_aux_R", Unit: "ohm", Group: "motor", Desc: "auxiliary winding resistance", Scale: 1, Min: 0, MinOpen: true, Max: 1e4, D: func(d *Design) *float64 { return &d.Ra }},
	{Name: "motor_run_capacitor", Unit: "uF", Group: "motor", Desc: "run capacitor in the auxiliary winding", Scale: 1e-6, Min: 0, MinOpen: true, Max: 1e4, D: func(d *Design) *float64 { return &d.Crun }},
	{Name: "motor_rotor_inertia", Unit: "kg·m²", Group: "motor", Desc: "drive motor rotor inertia", Scale: 1, Min: 0, MinOpen: true, Max: 100, D: func(d *Design) *float64 { return &d.Jmotor }},
	{Name: "shaft_friction", Unit: "N·m·s", Group: "motor", Desc: "viscous friction of the whole shaft (bearings, windage)", Scale: 1, Min: 0, Max: 10, D: func(d *Design) *float64 { return &d.Bf }},

	// generator A
	{Name: "A_rotor_diameter", Unit: "mm", Group: "generator A", Desc: "outer diameter of A's magnet ring (12 magnets)", Scale: 0.5e-3, Min: 5, MinOpen: true, Max: 5000, D: func(d *Design) *float64 { return &d.RA }},
	{Name: "A_stack_length", Unit: "mm", Group: "generator A", Desc: "axial length of A's magnets and teeth", Scale: 1e-3, Min: 0, MinOpen: true, Max: 5000, D: func(d *Design) *float64 { return &d.LA }},
	{Name: "A_magnet_thickness", Unit: "mm", Group: "generator A", Desc: "radial thickness of A's magnets", Scale: 1e-3, Min: 0, MinOpen: true, Max: 500, D: func(d *Design) *float64 { return &d.Tm }},
	{Name: "A_air_gap", Unit: "mm", Group: "generator A", Desc: "air gap between A's magnets and the stator teeth", Scale: 1e-3, Min: 0, MinOpen: true, Max: 100, D: func(d *Design) *float64 { return &d.GA }},
	{Name: "A_tooth_face_fraction", Unit: "", Group: "generator A", Desc: "tooth face width ÷ pole pitch", Scale: 1, Min: 0, MinOpen: true, Max: 1, D: func(d *Design) *float64 { return &d.ToothFr }},
	{Name: "A_cogging_factor", Unit: "", Group: "generator A", Desc: "cogging energy ÷ gap field energy (slot opening)", Scale: 1, Min: 0, Max: 1, D: func(d *Design) *float64 { return &d.Ecog }},
	{Name: "coil_turns", Unit: "turns", Group: "coils", Desc: "turns on each of the 12 coils (coils in series)", Scale: 1, Min: 1, Max: 1e5, Integer: true, D: func(d *Design) *float64 { return &d.Nc }},
	{Name: "coil_slot_area", Unit: "mm²", Group: "coils", Desc: "winding window for one coil", Scale: 1e-6, Min: 0, MinOpen: true, Max: 1e6, D: func(d *Design) *float64 { return &d.SlotArea }},
	{Name: "coil_fill_factor", Unit: "", Group: "coils", Desc: "copper ÷ winding window (wire size = area·fill ÷ turns)", Scale: 1, Min: 0, MinOpen: true, Max: 1, D: func(d *Design) *float64 { return &d.SlotFill }},
	{Name: "coil_end_turn_factor", Unit: "", Group: "coils", Desc: "mean turn length ÷ 2(tooth width + stack length)", Scale: 1, Min: 1, Max: 5, D: func(d *Design) *float64 { return &d.EndTurn }},
	{Name: "coil_inductance_swing", Unit: "", Group: "coils", Desc: "coil inductance swing with tooth alignment ÷ mean inductance", Scale: 1, Min: 0, Max: 0.9, D: func(d *Design) *float64 { return &d.Lc12Fr }},
	{Name: "wire_resistivity", Unit: "ohm·m", Group: "coils", Desc: "coil wire resistivity (copper 1.72e-8)", Scale: 1, Min: 0, MinOpen: true, Max: 1e-5, D: func(d *Design) *float64 { return &d.RhoCu }},
	{Name: "load_resistance", Unit: "ohm", Group: "coils", Desc: "resistor load on the coil string", Scale: 1, Min: 0, MinOpen: true, Max: 1e12, D: func(d *Design) *float64 { return &d.RL }},

	// stage B
	{Name: "B_fitted", Unit: "0/1", Group: "stage B", Desc: "1 = repelling stage B on the shaft, 0 = removed", Scale: 1, Min: 0, Max: 1, Integer: true, D: nil},
	{Name: "B_ring_diameter", Unit: "mm", Group: "stage B", Desc: "outer diameter of B's rotor magnet ring (12 magnets)", Scale: 0.5e-3, Min: 5, MinOpen: true, Max: 5000, D: func(d *Design) *float64 { return &d.RB }},
	{Name: "B_stack_length", Unit: "mm", Group: "stage B", Desc: "axial length of B's magnets", Scale: 1e-3, Min: 0, MinOpen: true, Max: 5000, D: func(d *Design) *float64 { return &d.LB }},
	{Name: "B_magnet_thickness", Unit: "mm", Group: "stage B", Desc: "thickness of B's magnets (rotor and stator alike)", Scale: 1e-3, Min: 0, MinOpen: true, Max: 500, D: func(d *Design) *float64 { return &d.TB }},
	{Name: "B_spacing", Unit: "mm", Group: "stage B", Desc: "spacing between B's rotor and stator magnets", Scale: 1e-3, Min: 0, MinOpen: true, Max: 1000, D: func(d *Design) *float64 { return &d.GB }},
	{Name: "B_phase", Unit: "deg", Group: "stage B", Desc: "shaft angle where B's like poles face, relative to A", Scale: deg, Min: -360, Max: 360, D: func(d *Design) *float64 { return &d.PhiB }},
	{Name: "B_cam_swing", Unit: "mm", Group: "stage B", Desc: "spacing swing by a cam on the shaft (0 = fixed spacing)", Scale: 1e-3, Min: 0, Max: 1000, D: func(d *Design) *float64 { return &d.CamDg }},
	{Name: "B_cam_phase", Unit: "deg", Group: "stage B", Desc: "shaft angle of the cam's widest spacing", Scale: deg, Min: -360, Max: 360, D: func(d *Design) *float64 { return &d.CamPsi }},

	// rotor build (A and B rings alike)
	{Name: "back_iron_fraction", Unit: "", Group: "rotor build", Desc: "steel back-iron ring thickness ÷ magnet thickness", Scale: 1, Min: 0, Max: 10, D: func(d *Design) *float64 { return &d.BackIronFr }},
	{Name: "shaft_diameter", Unit: "mm", Group: "rotor build", Desc: "shaft (hub) diameter; spokes run from here to the back iron", Scale: 0.5e-3, Min: 0, Max: 1000, D: func(d *Design) *float64 { return &d.ShaftR }},
	{Name: "spokes", Unit: "count", Group: "rotor build", Desc: "steel spokes per rotor (0 = not counted in the inertia)", Scale: 1, Min: 0, Max: 1000, Integer: true, D: func(d *Design) *float64 { return &d.Spokes }},
	{Name: "spoke_width", Unit: "mm", Group: "rotor build", Desc: "spoke width (tangential)", Scale: 1e-3, Min: 0, Max: 1000, D: func(d *Design) *float64 { return &d.SpokeW }},
	{Name: "spoke_thickness", Unit: "mm", Group: "rotor build", Desc: "spoke thickness (along the shaft)", Scale: 1e-3, Min: 0, Max: 1000, D: func(d *Design) *float64 { return &d.SpokeT }},

	// materials
	{Name: "magnet_remanence", Unit: "T", Group: "materials", Desc: "magnet remanence Br (NdFeB N42: 1.30)", Scale: 1, Min: 0, MinOpen: true, Max: 2, D: func(d *Design) *float64 { return &d.Br }},
	{Name: "magnet_recoil_permeability", Unit: "", Group: "materials", Desc: "magnet recoil permeability", Scale: 1, Min: 1, Max: 2, D: func(d *Design) *float64 { return &d.MuRec }},
	{Name: "magnet_density", Unit: "kg/m³", Group: "materials", Desc: "magnet density", Scale: 1, Min: 0, MinOpen: true, Max: 30000, D: func(d *Design) *float64 { return &d.RhoMag }},
	{Name: "steel_density", Unit: "kg/m³", Group: "materials", Desc: "steel density (back iron, spokes)", Scale: 1, Min: 0, MinOpen: true, Max: 30000, D: func(d *Design) *float64 { return &d.RhoFe }},

	// simulation
	{Name: "sim_settle", Unit: "s", Group: "simulation", Desc: "time run from the running speed before measuring", Scale: 1, Min: 0.05, Max: 100, R: func(r *RunSpec) *float64 { return &r.Settle }},
	{Name: "sim_measure", Unit: "s", Group: "simulation", Desc: "measuring window (meters are whole turns inside it)", Scale: 1, Min: 0.05, Max: 100, R: func(r *RunSpec) *float64 { return &r.Measure }},
	{Name: "sim_points_per_cycle", Unit: "count", Group: "simulation", Desc: "time points per supply cycle", Scale: 1, Min: 50, Max: 100000, Integer: true, R: nil},
}

// value reads parameter p from (d, r) in file units.
func (p param) value(d Design, r RunSpec) float64 {
	switch p.Name {
	case "B_fitted":
		if d.BOn {
			return 1
		}
		return 0
	case "sim_points_per_cycle":
		return float64(r.PerCycle)
	}
	return *p.ptr(&d, &r) / p.Scale
}

// set writes parameter p (file units) into (d, r).
func (p param) set(d *Design, r *RunSpec, v float64) {
	switch p.Name {
	case "B_fitted":
		d.BOn = v == 1
		return
	case "sim_points_per_cycle":
		r.PerCycle = int(v)
		return
	}
	*p.ptr(d, r) = v * p.Scale
}

func fmtVal(v float64) string { return strconv.FormatFloat(v, 'g', 10, 64) }

// WriteDesign writes (d, r) as a design file.
func WriteDesign(w io.Writer, d Design, r RunSpec) error {
	fmt.Fprintln(w, "# kronspice magnet_motor design file: one row per parameter, edit the value column only.")
	fmt.Fprintln(w, "# Run: go run ./examples/magnet_motor -design design.csv -results results.csv")
	cw := csv.NewWriter(w)
	_ = cw.Write([]string{"name", "value", "unit", "description"})
	for _, p := range params {
		_ = cw.Write([]string{p.Name, fmtVal(p.value(d, r)), p.Unit, p.Group + ": " + p.Desc})
	}
	cw.Flush()
	return cw.Error()
}

// ReadDesign reads a design file. Every parameter must appear once.
func ReadDesign(rd io.Reader) (Design, RunSpec, error) {
	d, r := Default(), DefaultRun()
	byName := map[string]param{}
	for _, p := range params {
		byName[p.Name] = p
	}
	cr := csv.NewReader(rd)
	cr.Comment = '#'
	cr.FieldsPerRecord = -1
	cr.TrimLeadingSpace = true
	seen := map[string]int{}
	var errs []error
	bad := func(line int, f string, a ...any) {
		errs = append(errs, fmt.Errorf("line %d: %s", line, fmt.Sprintf(f, a...)))
	}
	for {
		rec, err := cr.Read()
		if err == io.EOF {
			break
		}
		line, _ := cr.FieldPos(0)
		if err != nil {
			return d, r, fmt.Errorf("%w: %v", ErrDesignFile, err)
		}
		if len(rec) == 0 || (len(rec) == 1 && strings.TrimSpace(rec[0]) == "") {
			continue
		}
		name := strings.TrimSpace(rec[0])
		if strings.EqualFold(name, "name") {
			continue // header
		}
		p, ok := byName[name]
		if !ok {
			bad(line, "unknown parameter %q", name)
			continue
		}
		if l, dup := seen[name]; dup {
			bad(line, "%s repeated (first on line %d)", name, l)
			continue
		}
		seen[name] = line
		if len(rec) < 2 {
			bad(line, "%s has no value", name)
			continue
		}
		v, err := strconv.ParseFloat(strings.TrimSpace(rec[1]), 64)
		switch {
		case err != nil:
			bad(line, "%s: %q is not a number", name, rec[1])
		case math.IsNaN(v) || math.IsInf(v, 0):
			bad(line, "%s: %v is not finite", name, v)
		case v < p.Min || (p.MinOpen && v == p.Min) || v > p.Max:
			lo := "≥"
			if p.MinOpen {
				lo = ">"
			}
			bad(line, "%s = %g %s is outside %s %g … ≤ %g", name, v, p.Unit, lo, p.Min, p.Max)
		case p.Integer && v != math.Trunc(v):
			bad(line, "%s = %g must be a whole number", name, v)
		default:
			p.set(&d, &r, v)
		}
	}
	for _, p := range params {
		if _, ok := seen[p.Name]; !ok {
			errs = append(errs, fmt.Errorf("missing parameter %s (%s)", p.Name, p.Unit))
		}
	}
	if len(errs) == 0 {
		errs = append(errs, d.check()...)
	}
	if len(errs) > 0 {
		return d, r, fmt.Errorf("%w: %w", ErrDesignFile, errors.Join(errs...))
	}
	return d, r, nil
}

// check tests the rows against each other (the geometry must be buildable).
func (d Design) check() []error {
	var e []error
	if d.M*d.M >= d.Ls*d.Lr {
		e = append(e, fmt.Errorf("motor_mutual_M %g H must be below sqrt(Ls·Lr) = %g H", d.M, math.Sqrt(d.Ls*d.Lr)))
	}
	for _, s := range []struct {
		name string
		r, t float64
		on   bool
	}{{"A", d.RA, d.Tm, true}, {"B", d.RB, d.TB, d.BOn}} {
		inner := s.r - s.t*(1+d.BackIronFr)
		if s.on && inner <= d.ShaftR {
			e = append(e, fmt.Errorf("%s: magnets plus back iron (%.4g mm) do not fit outside the shaft: inner radius %.4g mm ≤ shaft radius %.4g mm",
				s.name, s.t*(1+d.BackIronFr)*1e3, inner*1e3, d.ShaftR*1e3))
		}
	}
	if d.BOn && d.CamDg >= d.GB {
		e = append(e, fmt.Errorf("B_cam_swing %.4g mm must be below B_spacing %.4g mm (the magnets would touch)", d.CamDg*1e3, d.GB*1e3))
	}
	return e
}

// LoadDesign reads a design file from disk.
func LoadDesign(path string) (Design, RunSpec, error) {
	f, err := os.Open(path)
	if err != nil {
		return Design{}, RunSpec{}, fmt.Errorf("%w: %v", ErrDesignFile, err)
	}
	defer f.Close()
	return ReadDesign(f)
}
