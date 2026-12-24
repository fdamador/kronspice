# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The flux squeeze ship, a separate design study, as a PDF.

    python examples/plasma_flux/viz/make_ship_report.py examples/plasma_flux/flux_squeeze_ship_report.pdf

Numbers come from run_output_ship.txt and run_output.txt; figures from this folder.
Layout from internal/pdfreport/kronreport.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402

LANL = "https://sgp.fas.org/othergov/doe/lanl/docs1/00374018.pdf"
CHEN = ("https://plasmabay.engin.umich.edu/wp-content/uploads/sites/281/2024/09/Chen-2024-Helical-Striations-and-"
        "Magnetic-Flux-Compression-in-an-Axially-Premagnetized-Gas-Puff-z-Pinch-Imploding-Onto-a-Dense-Central-"
        "Target.pdf")


def link(url, text):
    return f'<link href="{url}" color="#1f5fa8">{text}</link>'


def build(out):
    r = Report("examples/plasma_flux", "The flux squeeze ship",
               "A separate design: a spark squeezes a magnetic field and fires the Tesla coil",
               "flux squeeze ship")

    r.h1("Summary")
    r.p("A spark-driven flux squeeze can fire the ship's Tesla coil to 1.36 MV, 17 times a second, on the ship's 20 kW. "
        "It costs 15 times more energy than charging the primary directly, and it does not push the ship.")
    r.p("All of this is calculation; nothing was built or measured. The present ship's design and report are unchanged. "
        "Claude chose all the new sizes, and the primary's 4 turns.")

    r.h1("The design")
    r.p("The supply charges a capacitor bank. The bank's spark squeezes a magnetic field trapped in a hydrogen tube. A "
        "pickup coil inside the tube turns the squeezed field into charge on a capacitor, and that capacitor fires into "
        "the primary. The hull, cabin, Tesla coil, globes and quartz floor stay as they are; the tube and bank are new.")
    r.figure(os.path.join(HERE, "flux_ship.png"),
             "Figure 1. The ship with the squeeze tube and its capacitor bank on the floor.", max_height_mm=104)
    r.table([
        ["part", "value"],
        ["tube", "6.5 cm across, 25 cm long, hydrogen at 1 Torr"],
        ["starting field", "0.23 T, from its own coil (65 J)"],
        ["capacitor bank", "1,080 J at 40 kV"],
        ["pickup coil, on the tube's axis", "12.4 mm across, 14 turns"],
        ["primary", "4 turns, 95 cm across, with 0.237 µF"],
        ["shots on 20 kW", "17 a second"],
    ], [0.4, 0.6])
    r.p("The pickup coil has to sit inside the tube. A winding round the outside gained at most 0.16 % of the bank in 141 "
        "trials, because the squeezed field stays inside the plasma.")

    r.h1("How the squeeze works")
    r.p("The idea comes from a 1975 Los Alamos report by Fowler, Caird and Garn. They trap a field inside a conductor and "
        "crush the conductor with explosive. The flux cannot escape in time, so the same flux ends up in less space and "
        "the field grows. Here a spark replaces the explosive. It runs down the inside of the tube as a thin plasma "
        "shell, and the magnetic field of its own current pushes the shell inward.")
    r.p("The added energy comes from the capacitor bank, never from the field itself. As a check on the method, kronspice "
        "ran the report's own worked example and multiplied the current by 54.12, against 54 in the report.")

    r.h1("One shot")
    r.p("The spark's 121 kA squeezes the plasma from 65 mm to 16 mm across in 0.75 µs, and the field rises from 0.23 T to "
        "4.6 T. Each shot spends 1,145 J and delivers 78 J, or 6.8 %, to the pickup's capacitor. A separate kronspice "
        "circuit of the pickup gives the same 78 J.")
    r.bullets([
        "<b>Globe dark:</b> the coil's top reaches 1.36 MV after 30 µs and keeps ringing. The E×B flow goes up and down "
        "in turn.",
        "<b>Globe lit and matched:</b> the top reaches 0.22 MV, and 71 J flows up once with almost nothing coming back.",
    ])
    r.figure(os.path.join(HERE, "flux_ship_shot.png"),
             "Figure 2. Where one shot's energy goes, and the voltage at the top of the Tesla coil.", max_height_mm=115)

    r.h1("Against the present ship")
    r.table([
        ["on a 20 kW supply", "present ship", "squeeze ship"],
        ["highest voltage at the top, globe dark", "0.44 MV, steady", "1.36 MV, in bursts"],
        ["average E×B flow up, globe lit", "about 20 kW", "1.2 kW"],
        ["highest E×B flow up, globe lit", "40 kW", "2.5 MW"],
        ["average push on the ship in vacuum", "zero", "zero"],
    ], [0.46, 0.27, 0.27])
    r.p("<b>Direct charging does the same for less.</b> If the supply charges the primary's capacitor to the same 78 J, the "
        "coil rings to the same 1.36 MV. That takes 1/15 of the energy, so 20 kW could do it about 257 times a second.")
    r.p("<b>The squeeze does not lift the ship.</b> The starting coil feels about 1×10<super>−8</super> N in the Earth's "
        "field. All 20 kW leaving one way as light would push with 7×10<super>−5</super> N. The ship's weight is taken as "
        "98,000 N (10 t).")

    r.h1("Weak points")
    r.p("The largest risk is the plasma breaking up before the squeeze is complete, which this model cannot predict.")
    r.table([
        ["change", "energy to the pickup"],
        ["as designed, squeeze 4.2:1", "78 J"],
        ["plasma resistance halved or doubled", "81 J or 74 J"],
        ["bank leads with twice the inductance", "58 J"],
        ["plasma breaks up at 3:1", "7 J"],
        ["argon in place of hydrogen", "0 J"],
    ], [0.62, 0.38])
    r.bullets([
        "<b>Not modelled:</b> hot plasma touching the pickup coil, which it approaches to 1.6 mm; losses at the tube's "
        "ends; clearing the tube in the 57 ms between shots; keeping a globe lit on 1.2 kW when it was designed for "
        "20 kW; losses in the rectifier.",
        "<b>Sparking:</b> at 1.36 MV the sleeve round the coil needs dry air at about 10 bar. Plain air there sparks at "
        "0.41 MV.",
        "<b>Test against an experiment:</b> for an argon plasma that squeezed 0.75 T to 2.6 ± 0.5 T (Chen et al.), the "
        "model gives 1.5 T, so it is too low for argon. No hydrogen experiment was compared.",
        "<b>Search limits:</b> the search stopped at 40 kV and 1 Torr, so a better tube may lie beyond them. A 6.8 kJ "
        "bank would deliver about 9 % of each shot, but fires less often.",
    ])

    r.h1("Sources and running it again")
    r.bullets([
        "C. M. Fowler, R. S. Caird, W. B. Garn, " + link(LANL, "An Introduction to Explosive Magnetic Flux Compression "
        "Generators") + ", LA-5890-MS, Los Alamos, 1975. Only its flux and energy physics is used.",
        link(CHEN, "Chen et al., 2024") + ", magnetic flux compression in a gas-puff pinch on the MAIZE machine.",
        "Full output: run_output_ship.txt in this folder. The plasma model is described in README.md.",
    ])
    r.code("go run ./examples/plasma_flux -ship")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "flux_squeeze_ship_report.pdf"))
