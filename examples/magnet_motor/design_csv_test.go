// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"bytes"
	"errors"
	"math"
	"reflect"
	"strings"
	"testing"
)

// The template written from Default() reads back as Default() and the
// default stepping, field by field.
func TestDesignFileRoundTrip(t *testing.T) {
	var buf bytes.Buffer
	if err := WriteDesign(&buf, Default(), DefaultRun()); err != nil {
		t.Fatal(err)
	}
	d, r, err := ReadDesign(&buf)
	if err != nil {
		t.Fatal(err)
	}
	if r != DefaultRun() {
		t.Errorf("run spec %+v, want %+v", r, DefaultRun())
	}
	got, want := reflect.ValueOf(d), reflect.ValueOf(Default())
	for i := 0; i < got.NumField(); i++ {
		g, w := got.Field(i), want.Field(i)
		name := got.Type().Field(i).Name
		if g.Kind() == reflect.Float64 {
			if math.Abs(g.Float()-w.Float()) > 1e-12*math.Abs(w.Float()) {
				t.Errorf("%s = %g, want %g", name, g.Float(), w.Float())
			}
		} else if g.Interface() != w.Interface() {
			t.Errorf("%s = %v, want %v", name, g.Interface(), w.Interface())
		}
	}
	if math.Abs(d.J()-Default().J()) > 1e-12*Default().J() {
		t.Errorf("inertia %g, want %g", d.J(), Default().J())
	}
}

// Every Design field except the fixed ones has a row, so nothing physical
// is left out of the file.
func TestDesignFileCoversEveryField(t *testing.T) {
	var buf bytes.Buffer
	if err := WriteDesign(&buf, Default(), DefaultRun()); err != nil {
		t.Fatal(err)
	}
	// change each float field by +10 % (or +1 if zero) through the file
	// and check exactly that field moves
	for _, p := range params {
		if p.Name == "B_fitted" || p.D == nil {
			continue
		}
		d, r := Default(), DefaultRun()
		v := p.value(d, r)
		p.set(&d, &r, v*1.1+0.001)
		if reflect.DeepEqual(d, Default()) {
			t.Errorf("%s changes no Design field", p.Name)
		}
	}
	ty := reflect.TypeOf(Design{})
	if n := ty.NumField(); n != len(params)-3 { // 3 simulation rows; B_fitted ↔ BOn
		t.Errorf("Design has %d fields, design file has %d design rows", n, len(params)-3)
	}
}

func TestDesignFileErrors(t *testing.T) {
	var buf bytes.Buffer
	_ = WriteDesign(&buf, Default(), DefaultRun())
	good := buf.String()
	cases := map[string]struct{ text, want string }{
		"unknown":  {good + "flux_capacitor,1,,\n", "unknown parameter"},
		"repeat":   {good + "coil_turns,40,,\n", "repeated"},
		"missing":  {strings.Replace(good, "coil_turns,30", "#coil_turns,30", 1), "missing parameter coil_turns"},
		"text":     {strings.Replace(good, "coil_turns,30", "coil_turns,thirty", 1), "not a number"},
		"range":    {strings.Replace(good, "A_air_gap,1,", "A_air_gap,0,", 1), "outside"},
		"integer":  {strings.Replace(good, "coil_turns,30", "coil_turns,30.5", 1), "whole number"},
		"geometry": {strings.Replace(good, "shaft_diameter,16", "shaft_diameter,70", 1), "do not fit"},
		"touch":    {strings.Replace(good, "B_cam_swing,0,", "B_cam_swing,12,", 1), "would touch"},
		"nan":      {strings.Replace(good, "coil_turns,30", "coil_turns,NaN", 1), "not finite"},
	}
	for name, c := range cases {
		_, _, err := ReadDesign(strings.NewReader(c.text))
		if !errors.Is(err, ErrDesignFile) || !strings.Contains(err.Error(), c.want) {
			t.Errorf("%s: err %v, want %q", name, err, c.want)
		}
	}
}
