// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command tesla_ship simulates the Tesla ship: a Tesla coil as the centre
// column on switched quartz floor plates, with a plasma globe and a primary
// at each end, and the studies made round it. With no flag it prints the
// design as it stands (-widefloor). README.md describes every study.
package main

import (
	"flag"
	"io"
	"log"
	"os"
)

func main() {
	log.SetFlags(0)
	studies := []struct {
		name, usage string
		text, json  func(io.Writer) error
	}{
		{"widefloor", "the design as it stands: two globes, quartz layers over the whole underside (default)", writeWideFloor, writeWideFloorJSON},
		{"teslacol", "a Tesla transformer as the centre column on the floor plates, with an open and a loaded top", writeTeslaCol, writeTeslaColJSON},
		{"teslaswap", "the load at the top (up), then at the bottom (down), cabin shielded", writeTeslaSwap, writeTeslaSwapJSON},
		{"teslafield", "where the column's magnetic field comes from and what the floor plates' electric field does", writeTeslaField, writeTeslaFieldJSON},
		{"teslalayers", "three switched quartz layers: how the plates tune the resonance", writeTeslaLayers, writeTeslaLayersJSON},
		{"plasmaball", "a 20 kW plasma globe as the load at the top", writePlasmaBall, writePlasmaBallJSON},
		{"twoballs", "a globe and a primary at each end: up, down, the change-over, shared load", writeTwoBalls, writeTwoBallsJSON},
		{"spiralfloor", "study: floor plates cut into spiral arms", writeSpiralFloor, writeSpiralFloorJSON},
		{"platedynamo", "study: the top floor plate as Tesla's unipolar dynamo", writePlateDynamo, writePlateDynamoJSON},
		{"threecoils", "study: three rectified, phased Tesla coils charging the hull", writeThreeCoils, writeThreeCoilsJSON},
		{"megavolt", "study: what the Tesla coil needs to reach a megavolt and more", writeMegavolt, writeMegavoltJSON},
	}
	text, js := make([]*bool, len(studies)), make([]*bool, len(studies))
	for k, s := range studies {
		text[k] = flag.Bool(s.name, false, s.usage)
		js[k] = flag.Bool(s.name+"-json", false, "the same as JSON, for the scripts in viz/")
	}
	flag.Parse()
	run := studies[0].text
	for k, s := range studies {
		if *js[k] {
			run = s.json
		} else if *text[k] {
			run = s.text
		}
	}
	if err := run(os.Stdout); err != nil {
		log.Fatal(err)
	}
}
