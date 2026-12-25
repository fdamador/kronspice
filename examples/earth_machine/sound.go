// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Sound of the stacked machine (user request, 2026-12-24): the loop current
// I1(t) played as a waveform (audification), with the bucking feedback coils
// at the 4 r_o gap and without them.
//
// Time map: the model is dimensionless, so one unit of t is played as 1 ms
// (TimeScale = 1000 units per second). The dynamo's oscillation about each
// polarity, period ≈ 4.2 (the floor of the reversal intervals, layer 1),
// then sounds at about 240 Hz, and t = 20 000 lasts 20 s. A reversal moves
// the waveform's mean from one polarity to the other; a DC blocker (20 Hz
// high-pass) turns that step into a low thump, and the growing swings
// before it into a rising buzz. With the coils (1357 sign changes in
// t = 20 000) the sound is a wandering buzz, strongest near 140 Hz, broken
// by thumps at every reversal. Without the coils A drains, the field locks
// to one polarity and keeps a steady oscillation about it: one pure hum near
// 215 Hz with no thumps. Each file is normalized to its own peak. Nothing here is a claim about how a real core sounds: the ratio of
// times is kept, the absolute scale is chosen.
//
//	go run ./examples/earth_machine -sound examples/earth_machine/viz
package main

import (
	"bytes"
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"path/filepath"
)

const (
	TimeScale  = 1000.0 // model time units per second of sound
	SampleRate = 44100
	SoundT     = 20000.0 // model time played [units] → 20 s
)

// audify resamples x(t) (uniform step dt) to SampleRate at TimeScale,
// removes the DC with a one-pole 20 Hz high-pass, fades 20 ms at each end
// and normalizes the peak to 0.9.
func audify(x []float64, dt float64) []float64 {
	n := int(float64(len(x)-1) * dt / TimeScale * SampleRate)
	out := make([]float64, n)
	r := 1 - 2*math.Pi*20/SampleRate
	var prevX, prevY float64
	for i := range out {
		t := float64(i) / SampleRate * TimeScale / dt
		k := int(t)
		if k >= len(x)-1 {
			k = len(x) - 2
		}
		v := x[k] + (x[k+1]-x[k])*(t-float64(k))
		y := v - prevX + r*prevY
		if i == 0 {
			y = 0
		}
		prevX, prevY = v, y
		out[i] = y
	}
	fade := SampleRate / 50
	peak := 0.0
	for i := range out {
		g := 1.0
		if i < fade {
			g = float64(i) / float64(fade)
		} else if n-1-i < fade {
			g = float64(n-1-i) / float64(fade)
		}
		out[i] *= g
		peak = math.Max(peak, math.Abs(out[i]))
	}
	for i := range out {
		out[i] *= 0.9 / peak
	}
	return out
}

// writeWAV writes 16-bit PCM mono.
func writeWAV(path string, s []float64) error {
	var b bytes.Buffer
	data := 2 * len(s)
	b.WriteString("RIFF")
	binary.Write(&b, binary.LittleEndian, uint32(36+data))
	b.WriteString("WAVEfmt ")
	for _, v := range []any{uint32(16), uint16(1), uint16(1), uint32(SampleRate), uint32(2 * SampleRate), uint16(2), uint16(16)} {
		binary.Write(&b, binary.LittleEndian, v)
	}
	b.WriteString("data")
	binary.Write(&b, binary.LittleEndian, uint32(data))
	for _, v := range s {
		binary.Write(&b, binary.LittleEndian, int16(math.Round(32767*v)))
	}
	return os.WriteFile(path, b.Bytes(), 0o644)
}

// writeFeedbackSound writes stacked_feedback_coils.wav,
// stacked_feedback_nocoils.wav and the two soft-steel files to dir.
func writeFeedbackSound(dir string) error {
	const dt = 0.01
	for _, c := range []struct {
		name string
		k    float64
	}{{"stacked_feedback_coils.wav", -1}, {"stacked_feedback_nocoils.wav", 0}} {
		tr := StackedFeedback(FeedbackGap, c.k).RunRK4(SoundT, dt)
		flips := 0
		for i := 1; i < len(tr.I1); i++ {
			if tr.T[i] > 1 && (tr.I1[i] > 0) != (tr.I1[i-1] > 0) {
				flips++
			}
		}
		s := audify(tr.I1, dt)
		path := filepath.Join(dir, c.name)
		if err := writeWAV(path, s); err != nil {
			return err
		}
		fmt.Printf("%s: %.1f s, t 0–%.0f at 1 unit = 1 ms, %d sign changes of I1, A at end %.4f\n",
			path, float64(len(s))/SampleRate, SoundT, flips, tr.W1[len(tr.W1)-1]-tr.W2[len(tr.W2)-1])
	}
	// Soft steel cores (steel.go): the default core, and a light one
	// (saturation at 16× the steady current, eddy time 1/4000 of a period).
	for _, c := range []struct {
		name string
		st   Steel
	}{{"stacked_feedback_steel.wav", SteelDefault}, {"stacked_feedback_steel_light.wav", Steel{Is: 20, Tau0: 0.001, La: 0.2}}} {
		sub := 10
		if c.st.Tau0 < 0.01 {
			sub = 40
		}
		tr := StackedFeedback(FeedbackGap, -1).RunSteel(c.st, SoundT, dt, sub)
		flips, last := 0, 0.0
		for i := 1; i < len(tr.I1); i++ {
			if tr.T[i] > 1 && (tr.I1[i] > 0) != (tr.I1[i-1] > 0) {
				flips, last = flips+1, tr.T[i]
			}
		}
		// Time after which I1 stays within 1e-3 of its final value.
		fin, settle := tr.I1[len(tr.I1)-1], 0.0
		for i := len(tr.I1) - 1; i >= 0; i-- {
			if math.Abs(tr.I1[i]-fin) > 1e-3 {
				settle = tr.T[i]
				break
			}
		}
		s := audify(tr.I1, dt)
		path := filepath.Join(dir, c.name)
		if err := writeWAV(path, s); err != nil {
			return err
		}
		res := tr.Drive - tr.HeatR - tr.HeatEddy - (tr.Stored1 - tr.Stored0)
		fmt.Printf("%s: steel %+v: %d sign changes (last at t %.0f), settles to I1 = %.4f by t %.0f (%.2f s); eddy heat %.2f of drive %.0f, ledger residual %.1e\n",
			path, c.st, flips, last, fin, settle, settle/TimeScale, tr.HeatEddy, tr.Drive, res)
	}
	return nil
}
