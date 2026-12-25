# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Report on the Tesla-column craft design, as a PDF.

    python examples/tesla_ship/viz/make_tesla_report.py [out.pdf]

Numbers come from run_output_teslacol.txt, run_output_teslaswap.txt,
run_output_teslafield.txt and ../../pais_cavity/run_output_fieldpush.txt; figures from
teslacol_diagram.py and teslafield_diagram.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def fig(name):
    return os.path.join(HERE, name + ".png")


def build(out):
    r = Report("examples/tesla_ship", "The Tesla-column craft",
               "A Tesla coil as the centre column on the floor's capacitor plates, with the primary and the load "
               "interchangeable: where its magnetic field comes from, and what the plates do to E×B",
               "register entry H18", "sizes declared; 1 MV, 67.8 kHz")

    r.h1("Summary")
    r.bullets([
        "<b>The magnetic field comes from the Tesla coil.</b> It is made by the 52 A flowing in the coil's own wire. The "
        "capacitor plates and the hull only complete the current's path.",
        "<b>That one current makes two fields.</b> Going round the turns makes a strong field along the column "
        "(13 mT inside). Climbing the column makes a weak field that circles it (0.042 mT at the wire). Only the weak "
        "circling field makes E×B point up.",
        "<b>The capacitor plates hardly disturb E×B.</b> Their field stays in the 20 mm gaps between them. Above the "
        "plates it adds nothing to the total upward flow. It moves up to 0.32 MW sideways, in and out of the gaps, "
        "averaging zero, against 26 MW going up.",
        "<b>Up or down is chosen by swapping the primary and the load.</b> E×B runs from the primary to the load: 26 MW up "
        "with the load at the top, 26 MW down with it at the bottom.",
        "<b>This does not move the ship.</b> The coil, plates, hull, primary and load are all parts of the ship, so their "
        "pushes cancel and the average force is zero. A steady push needs a current that leaves the ship.",
    ])

    r.h1("The design")
    r.table([
        ["part", "what it does", "values used (declared)"],
        ["Tesla coil (secondary)", "the centre column; carries the voltage and the current", "5 m tall, 0.25 m radius, "
         "200 turns/m below the deck, 290 above it"],
        ["primary", "the driven coil and its electronics; puts the power in", "26.25 MW at 1 MV"],
        ["load", "a matching unit at the other end; takes the power out", "19,060 Ω, returns 26.02 MW"],
        ["floor plates", "every second plate on the coil, the others on the hull; close the current's path",
         "24 plates, 1 m² per gap, 20 mm apart, 10.2 nF"],
        ["deck and sleeve", "metal, joined to the hull; keep the fields out of the cabin", "deck at 2.5 m, sleeve 0.75 m radius"],
        ["hull", "carries the return current", "2 m radius"],
    ], [0.2, 0.43, 0.37])
    r.figure(fig("teslaswap_diagram"), "The craft with the load at the top (left) and at the bottom (right), and the flow of "
             "E×B up the column as the two trade places after five cycles. The metal deck and sleeve shield the pilots.",
             max_height_mm=135)
    r.p("<b>The primary.</b> The boxes in the drawing are the primary coil together with the electronics that feed it. Two "
        "identical units are fitted. The one that puts power in is the primary; the other works in reverse as the load. In "
        "the simulation each is an ideal source or absorber behind 19,060 Ω, not yet a coil with its own turns.")
    r.p("<b>The load.</b> The load has to accept all the power that arrives, or part of it reflects and E×B starts to "
        "reverse. The pilots' electronics can be part of it but are far too small to be all of it at 1 MV: 20 kW, taken as "
        "an example, is less than 0.1% of 26 MW. So the load feeds the electronics and sends the rest back to the primary. "
        "At about 28 kV instead of 1 MV, a 20 kW load would match the coil by itself, with 20 kW flowing up.")

    r.h1("Where the magnetic field comes from")
    r.p("The current in the Tesla coil's wire is the source. The wire is a spiral, so the current goes round the "
        "column and climbs it at the same time, and each motion makes its own field.")
    r.figure(fig("teslafield_magnetic"), "One current, two magnetic fields. The arrows show the half cycle in which the coil is "
             "positive. Half a cycle later E and B both flip, so E×B still points up.", max_height_mm=105)
    r.table([
        ["field (peak, below the deck)", "where", "strength", "effect on E×B"],
        ["along the column, from going round", "inside the coil", "13.2 mT", "none going up"],
        ["the same field coming back", "between coil and hull", "0.21 mT", "turns E×B round the column"],
        ["circling, from climbing", "at the wire / 1 m / hull", "0.042 / 0.010 / 0.005 mT", "<b>makes E×B point up</b>"],
    ], [0.3, 0.23, 0.22, 0.25])
    r.bullets([
        "<b>Formulas:</b> along the axis B = μ<sub>0</sub>·n·I, with n the turns per metre. Circling "
        "B = μ<sub>0</sub>·I/(2πr), the same as for a straight wire carrying 52 A.",
        "<b>The turns do not strengthen the circling field.</b> They slow the wave to 1/153 of the speed of light, so that a "
        "5 m column can be tuned, and they let 52 A run at 1 MV.",
        "<b>The power spirals.</b> The earlier drawings show only the upward part of E×B. Outside the coil it also runs "
        "round the column, 5 times as strongly at the wire, 20 times at 1 m, and 57 to 171 times inside the sleeve. The "
        "26 MW going up is the full upward total.",
        "<b>Other sources:</b> the return current in the hull keeps the fields inside the ship. The current spreading "
        "through the plates is the same 52 A. The primary's own stray field is not modeled.",
    ])
    r.p("<b>Check:</b> adding up the field of every piece of wire in a 1,000-turn coil (Biot–Savart) gives 20.59 µT circling "
        "at 0.5 m, against 20.58 µT for a straight 5 m wire with the same current, and no circling field inside.")

    r.h1("What the capacitor plates do to E×B")
    r.p("The 52 A crosses the plates and puts 12.1 kV on them. Three things keep that from interfering:")
    r.bullets([
        "<b>The field stays in the gaps.</b> It is 605,000 V/m between the plates. Level with the coil's foot, 0.6 m above the "
        "plates, it is at most 38,000 V/m, about 1/180 of the column's strongest field there; at 1.25 m it is below 1/3,000.",
        "<b>It points the wrong way.</b> The plates' field is vertical and the magnetic field circles, so their E×B is "
        "sideways: power slides into the gaps and out again, ±0.32 MW, averaging zero.",
        "<b>It is out of step.</b> The plates' voltage is a quarter cycle from the current, so what leaks out averages to "
        "zero as well. The total upward flow at any height is the current times the column-to-hull voltage at that height, "
        "and the plates do not change that voltage.",
    ])
    r.figure(fig("teslafield_plates"), "The electric field of the column alone and of the plates alone, and the average path "
             "of the power from the primary to the cabin deck.", max_height_mm=95)
    r.p("<b>The larger effect runs the other way.</b> The column's own field bends down onto the plates near the floor: "
        "halfway between the coil's foot and the top plate it points about 60° below level at 1 m from the axis. There E×B "
        "runs mostly outward along the floor, and it turns upward before the level of the coil's foot, "
        "where the full 26 MW is already going up. No power is lost by this.")

    r.h1("Up and down")
    r.table([
        ["", "load at the top", "load at the bottom"],
        ["E×B at the deck", "always up, 0 to 53 MW", "always down, 0 to 52 MW"],
        ["average", "26.2 MW up", "26.1 MW down"],
        ["power in at the primary", "26.25 MW (bottom)", "26.25 MW (top)"],
        ["power out at the load", "26.02 MW (top)", "26.02 MW (bottom)"],
        ["lost in the coil's wire", "0.21 MW", "0.21 MW"],
    ], [0.34, 0.33, 0.33])
    r.p("The flow reverses within one cycle of the swap, and the highest voltage reached is 1,009 kV. In and out agree to 0.09%.")
    r.p("<b>Volts at the top, amps at the bottom.</b> That is what a quarter-wave Tesla coil does with an open top. Its "
        "voltage and current are then a quarter cycle apart, and E×B swings ±13 MW with almost no average. For E×B to stay "
        "one-way the load must match the coil, and then the voltage and the current are the same all the way up. A load "
        "ten times larger is in between: 104 kV at the bottom, 1 MV at the top, 2.6 MW up on average, "
        "reversing for part of each cycle (figures without the sleeve).")

    r.h1("What it does to the ship")
    r.bullets([
        "<b>The average force is zero in a vacuum.</b> E×B is power moving from one part of the ship to another. The "
        "force on the ship is the rate at which the momentum in the fields changes, and that momentum is steady on average. "
        "Without the sleeve the force shakes by ±0.001 N; each swap gives one kick of about 3×10<super>−9</super> N·s.",
        "<b>A steady push needs a steady current that leaves the ship</b> and closes through the plasma in space: "
        "F = I·L×B. The force is at right angles to the current, so current through the top and bottom pushes the ship "
        "sideways. To go up or down near the equator the current must cross the ship level: west to east pushes up, "
        "east to west pushes down.",
        "<b>Size:</b> 20,000 A across 5 m gives 3 N in low Earth orbit, against a weight of 98,000 N for 10 t. That can "
        "slowly change an orbit; it cannot hold the ship up.",
    ])

    r.h1("Problems to solve before building")
    r.bullets([
        "<b>Insulation.</b> The field at the winding is 3.6 MV/m inside the sleeve, and higher at the edge of the coil's "
        "foot. Air breaks down near 3 MV/m, so these spaces need vacuum or an insulating gas, and the foot needs a "
        "rounded guard ring.",
        "<b>The primary has to put in 1 MV at the foot.</b> With a matched load the foot is at full voltage, 0.6 m above "
        "the plates. A real primary with its turns, coupling and insulation is the next thing to design.",
        "<b>The power electronics</b> must handle 26 MW each way at 67.8 kHz. At 99% efficiency per unit they would lose "
        "about 0.5 MW, more than the coil itself.",
    ])

    r.h1("How it was calculated, and what is left out")
    r.bullets([
        "<b>Column:</b> kronspice transient of a 100-section ladder; coil constants from the long-solenoid and "
        "coaxial formulas, coil Q of 200.",
        "<b>Electric fields:</b> Laplace's equation solved on a 10 mm grid for the round ship, column and plates separately. "
        "Halfway between the coil's foot and the deck it agrees with the coaxial formula to better than 3%.",
        "<b>Left out:</b> end effects in the coil's magnetic field, losses in the hull, plates and power units, the "
        "tanks and other equipment, and radiation (the hull is about 1,000 times shorter than the wavelength).",
        "<b>Assumed:</b> all sizes, the 1 MV and the 10 t. The craft's outline follows the supplied cutaway, not to scale.",
    ])
    r.code("go run ./examples/tesla_ship -teslaswap    # up and down\n"
           "go run ./examples/tesla_ship -teslafield   # magnetic field and plates\n"
           "go run ./examples/tesla_ship -teslacol     # open, matched and partial loads\n"
           "go test ./examples/tesla_ship")
    r.p("<b>Sources:</b> N. Tesla, U.S. Patent 593,138 (1897), quarter-wave secondary; J. D. Jackson, <i>Classical "
        "Electrodynamics</i>, 3rd ed., field momentum and Ampère's law.")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "tesla_column_report.pdf"))
