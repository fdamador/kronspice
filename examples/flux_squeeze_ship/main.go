// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command flux_squeeze_ship is a ship built round a spark-driven flux squeeze
// (user request, 2026-12-23): the design of examples/pais_cavity with a
// squeeze tube that fires its Tesla coil. A bank's spark squeezes a magnetic
// field trapped in a gas tube, a coil inside the tube turns the squeezed
// field into charge on a capacitor, and that fires the primary. The ship in
// examples/pais_cavity is not changed.
//
//	go run ./examples/flux_squeeze_ship           # the design: a short tube on the floor
//	go run ./examples/flux_squeeze_ship -column   # studied variant: a 5 m helium tube inside
//	                                              # the Tesla coil, 20 Marx generators in oil
//	go run ./examples/flux_squeeze_ship -marxdata examples/flux_squeeze_ship/viz/data
//	                                              # curves of the full Marx circuit (marx.go)
package main

import (
	"flag"
	"log"
	"os"
)

func main() {
	csv := flag.String("csv", "", "write the curves of one shot to this directory")
	column := flag.Bool("column", false, "the tube inside the Tesla coil, floor to top, with helium and Marx generators (column.go)")
	marxData := flag.String("marxdata", "", "write the full Marx circuit's curves (marx.go) to this directory for viz/plot_marx.py")
	flag.Parse()
	err := error(nil)
	if *marxData != "" {
		err = writeMarxData(*marxData)
	} else if *column {
		err = runColumn(os.Stdout)
	} else {
		err = runShip(os.Stdout, *csv)
	}
	if err != nil {
		log.Fatal(err)
	}
}
