# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Report on ring_towers, double_hull and pais_cavity as one ring, as a PDF.

    python examples/three_rings/viz/make_report.py examples/three_rings/three_rings_report.pdf

Numbers come from examples/three_rings/run_output.txt and README.md; the figures
are viz/three_rings.py's. Layout from internal/pdfreport/kronreport.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def build(out):
    r = Report("examples/three_rings", "One ring, three examples",
               "How the ring towers, the double hull and the Pais cavity connect", "CLAUDE.md §3i, H18",
               "ring towers, double hull, Pais cavity")

    r.h1("Summary")
    r.p("The towers round the Earth (examples/ring_towers), the radiators between a craft's two hulls "
        "(examples/double_hull) and the microwave resonators round the Pais ship's edge (examples/pais_cavity) are the "
        "same circuit at three scales: a wave running round a closed ring, kept going by launchers spaced evenly along it. "
        "One program solves all three and drives them the same way.")
    r.bullets([
        "<b>One timing rule:</b> with 4 or 8 launchers the wave stands still, and with 6 it runs round the ring, on all "
        "three rings.",
        "<b>One voltage formula</b> gives all three peaks: 3.15 V, 2,379 V and 148.9 kV standing.",
        "<b>New for the Pais cavity:</b> in vacuum it would meet an electron avalanche near 6.1 kV, and about 5 kV of steady "
        "voltage between its walls stops it.",
        "<b>What does not connect:</b> each ring is solved alone, nothing joins a ship to the Earth's ring, and a wave in a "
        "closed ring gives no net push.",
    ])

    r.h1("The three rings")
    r.table([
        ["", "ring towers", "double hull", "Pais cavity"],
        ["the ring", "Earth and ionosphere, scaled to MHz", "gap between a craft's inner and outer hull",
         "cavity between the two walls of the Pais ship's edge"],
        ["launchers", "towers", "radiators in the gap", "microwave resonators"],
        ["waves round the ring", "4", "4", "16"],
        ["frequency", "1.314 MHz (scaled)", "37.7 MHz", "381 MHz"],
        ["drive", "0.031 W", "1 kW", "1 MW"],
        ["loss per lap", "0.20 Np", "0.0013 Np", "0.0034 Np"],
        ["what it adds", "the timing; a separate DC level per sector", "real size and copper walls; the electron avalanche "
         "and the steady bias that stops it", "the resonators round the edge; the patent's figures against physical limits"],
    ], [0.16, 0.26, 0.29, 0.29])
    r.figure(os.path.join(HERE, "three_rings.png"), "The three rings driven by 4, 6 and 8 launchers (gold), each marked with "
             "how far it lags the first. Animation: examples/three_rings/viz/three_rings.gif.", max_height_mm=190)

    r.h1("What carries over")
    r.h2("The timing")
    r.p("With n waves round the ring and M launchers, each launcher lags the one before by n·360°/M, so it fires as the wave "
        "arrives. A lag of 0° or 180° sends the wave both ways and it stands; any other lag sends it one way.")
    r.table([
        ["launchers", "4 waves (towers, double hull)", "16 waves (Pais cavity)", "wave"],
        ["4, 90° apart", "together", "together", "standing"],
        ["6, 60° apart", "240° each", "240° each", "travelling"],
        ["8, 45° apart", "180° each (alternate)", "together", "standing"],
    ], [0.2, 0.32, 0.28, 0.2])
    r.gif_frames(os.path.join(HERE, "three_rings.gif"),
                 [("4 radiators", (304, 129, 560, 385)), ("6 radiators", (304, 391, 560, 647))],
                 [("start", 0), ("1/8 cycle", 1 / 8), ("1/4 cycle", 1 / 4), ("3/8 cycle", 3 / 8)],
                 "Four instants of three_rings.gif, double hull. With 4 radiators the bands fade and change sign in place; "
                 "with 6 they keep their strength and move round the hull.")
    r.h2("The voltage")
    r.p("Fed with P watts at quality Q, the travelling wave is √(Z<sub>0</sub>·P·Q/(π·n)) and the standing peak √2 times it. "
        "More launchers share the power; they do not raise the voltage for the same total power.")
    r.table([
        ["peak voltage", "ring towers", "double hull", "Pais cavity"],
        ["standing (4 or 8), solved", "3.15 V", "2,379 V", "148.9 kV"],
        ["formula", "3.145 V", "2,375 V", "148.8 kV"],
        ["travelling (6), solved", "2.17 to 2.28 V", "1,682 V", "105.2 to 105.3 kV"],
        ["formula", "2.224 V", "1,680 V", "105.2 kV"],
    ], [0.31, 0.23, 0.23, 0.23])
    r.h2("The steady charge on the hull")
    r.p("The DC bias of ring_towers and double_hull is the same connection as the patent's charged outer wall. Here it has a "
        "use: in vacuum, electrons can bounce between the walls in step with the wave and multiply at each impact "
        "(multipactor), and a steady voltage stops them.")
    r.table([
        ["vacuum gap, as-received copper", "worst growth without bias", "bias that stops it"],
        ["double hull", "2.0 per impact at 773 V", "500 V"],
        ["Pais cavity", "1.94 per impact at 6.14 kV", "5 kV (3 kV does not)"],
    ], [0.4, 0.32, 0.28])
    r.p("The 5 kV puts 8.9×10<super>−7</super> C/m² on the wall, about a million times less than the patent's 1 C/m². The "
        "patent fills the cavity with xenon; a gas-filled gap breaks down in another way, which this check does not cover.")

    r.h1("What does not carry over")
    r.bullets([
        "<b>The rings are not joined.</b> Four waves round the real Earth is about 30 Hz, against 37.7 and 381 MHz in the "
        "ships.",
        "<b>ring_towers is a scaled model.</b> Its volts and watts are not those of real towers, and its loss was chosen.",
        "<b>Separate levels per sector</b> need a ring cut by capacitors. A continuous metal hull has one DC level.",
        "<b>Feeding one sector does not steer the ship.</b> The hulls lose so little per lap that the energy spreads evenly.",
        "<b>No push.</b> A wave in a closed ring puts no net force on the ship. The Pais mass-reduction claim stays register "
        "entry H18, untested.",
    ])

    r.h1("Model and checks")
    r.p("Each ring is one ladder of sections (series L and R, shunt C) closed on itself, solved by kronspice's AC analysis at "
        "the mode's resonance with equal current sources scaled to the stated power. Input power equals wall loss to "
        "1×10<super>−9</super>. The tests hold the peaks to those of the three examples and to the one formula. The Pais ring "
        "has 768 sections (640 in its example) so that 6 launchers fit. The bias figures are the smallest on a grid of trial "
        "voltages (em/multipactor.go); space charge is left out.")
    r.h1("Reproducing the results")
    r.code("go run ./examples/three_rings\n"
           "go test ./examples/three_rings\n"
           "python examples/three_rings/viz/three_rings.py\n"
           "python examples/three_rings/viz/make_report.py")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "three_rings_report.pdf"))
