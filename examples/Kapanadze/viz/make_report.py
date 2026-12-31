# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The Kapanadze drawing, computed and evolved, as a PDF.

    python examples/Kapanadze/viz/make_report.py examples/Kapanadze/kapanadze_report.pdf

Numbers come from run_output.txt, evolve_output.txt and README.md; figures from this folder.
Layout from internal/pdfreport/kronreport.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def build(out):
    r = Report("examples/Kapanadze", "The Kapanadze generator drawing",
               "A spark pulser, two earth rods and a 50 Hz tank: what the circuit delivers, and what evolution can add",
               "Kapanadze drawing")

    r.h1("Summary")
    r.p("Built as drawn, the circuit takes 129 W from its 3 kV source and gives its 3.6 Ω load about 3 nW, "
        "which is nothing useful. With its parts re-chosen by a genetic search and a wire in place of the earth, it gives "
        "379 W for 549 W in (69 %). No design gives more than it takes.")
    r.p("All of this is calculation; nothing was built or measured. Tariel Kapanadze's devices are claimed to deliver far "
        "more than they draw. The drawing gives no equation and no measured power, so this report computes what ordinary "
        "circuit theory predicts and what a bench test would have to show to contradict it.")

    r.h1("The circuit")
    r.p("The source charges capacitor C1 through a lamp choke. Once per mains cycle a spark gap discharges C1 through a stack "
        "of five television flyback cores. The cores pass the pulse to a heavy wire that runs between two earth rods. A "
        "tank tuned to 50 Hz sits in that wire, and a transformer takes power from the tank to the load.")
    r.figure(os.path.join(HERE, "circuit.png"),
             "Figure 1. The drawing, with its Russian labels translated and the assumed values added.", max_height_mm=80)
    r.table([
        ["part", "printed on the drawing", "assumed for the calculation"],
        ["source", "1–3 kV AC", "rms, 50 Hz, 1 A short-circuit current"],
        ["choke", "from a fluorescent lamp", "1.2 H, 40 Ω"],
        ["gap", "fires at 50 Hz", "fires 6 ms into each cycle, 60 V arc"],
        ["C1", "0.1 µF", "1 µH and 0.05 Ω in its discharge loop"],
        ["pulse transformer", "five flyback cores, stacked", "1 : 3 turns, 2 cm² per core, 0.45 T"],
        ["earth", "two rods, 10 m apart", "1.5 m rods in 100 Ω·m soil, 58 Ω each"],
        ["tank", "20 µF, 1000 V, 50 Hz", "0.507 H, which follows from those values"],
        ["load transformer", "powerful, maybe a welding one", "220 : 60 turns ratio, 60 W iron loss at 220 V"],
        ["load", "R", "3.6 Ω, which takes 1 kW at 60 V"],
    ], [0.2, 0.36, 0.44])

    r.h1("As drawn, the load gets almost nothing")
    r.figure(os.path.join(HERE, "results.png"),
             "Figure 2. One cycle at 3 kV, the pulse, where the power goes, and the voltage between the rods that 1 kW "
             "would need.", max_height_mm=112)
    r.table([
        ["source", "C1 at firing", "input", "earth rods", "arc", "load"],
        ["1 kV", "1.56 kV", "24.8 W", "4.0 W", "9.5 W", "0.5 nW"],
        ["2 kV", "3.76 kV", "62.9 W", "21.3 W", "20.2 W", "1.9 nW"],
        ["3 kV", "6.24 kV", "129.4 W", "49.7 W", "40.5 W", "3.4 nW"],
    ], [0.14, 0.19, 0.17, 0.17, 0.16, 0.17])
    r.bullets([
        "<b>The pulse and the tank do not match.</b> Each pulse is over in about 15 µs and swings both ways, so it "
        "averages to zero. The tank answers only to 50 Hz, and the pulse's 50 Hz part is 0.8 mV.",
        "<b>The cores set a limit.</b> At ±0.45 T they cannot pass more than 0.54 V at 50 Hz, or 0.24 mW into this load, "
        "however hard the pulser drives.",
        "<b>C1 sets another.</b> At 3 kV it holds 1.95 J. At 50 shots a second that is 97 W, so a kilowatt cannot come "
        "through it.",
    ])

    r.h1("What the earth rods can supply")
    r.p("The tank does respond to one thing: any 50 Hz voltage already present between the rods. Earth currents from a "
        "mains network can put a small one there. The network pays for that power, and the pulser plays no part in it.")
    r.table([
        ["resistance of the earth loop", "load at 1 V", "load at 230 V", "voltage for 1 kW"],
        ["116 Ω (the rods above)", "1.9 mW", "98 W", "733 V"],
        ["20 Ω", "12 mW", "609 W", "295 V"],
        ["10 Ω", "22 mW", "1.15 kW", "214 V"],
        ["4 Ω", "44 mW", "2.3 kW", "152 V"],
        ["1 Ω", "76 mW", "4.0 kW", "115 V"],
    ], [0.37, 0.19, 0.21, 0.23])
    r.p("Each row uses the load that takes the most power. A kilowatt would need about a mains phase on the loop, through "
        "earths of about 10 Ω or less. Such a connection is dangerous, and a meter on the pulser's supply would not show it.")

    r.h1("Evolving it for more load power")
    r.p("A genetic search (NSGA-II) looked for the most power in the 3.6 Ω load from the least input. It could change the "
        "turns on the cores, the load transformer's ratio, the firing time, C1, C2 and the tank's frequency. The source, "
        "the choke, the five cores and one shot per cycle stayed fixed. Designs were rejected above 10 kV on C1, 1000 V on "
        "C2, 1.2 times the load transformer's rated flux, or 300 mm² of copper on the cores.")
    r.figure(os.path.join(HERE, "evolved.png"),
             "Figure 3. Left: the evolved designs, all below the line where load equals input. Right: where "
             "the balanced design's power goes.", max_height_mm=80)
    r.table([
        ["design, rounded to buildable values", "input", "load", "share"],
        ["as drawn", "129 W", "3.4 nW", "3×10<super>−11</super>"],
        ["evolved, earth rods kept", "711 W", "40.7 W", "6 %"],
        ["evolved, wire in place of earth, most power", "1,099 W", "596 W", "54 %"],
        ["<b>evolved, wire, balanced</b>", "<b>549 W</b>", "<b>379 W</b>", "<b>69 %</b>"],
        ["evolved, wire, small", "37 W", "30.3 W", "82 %"],
    ], [0.52, 0.16, 0.16, 0.16])
    r.p("With only the turns, ratio and firing time free, and every printed value kept, the best load was 4.6 mW. The part "
        "values have to change.")

    r.h2("The parts of each design")
    r.table([
        ["", "earth rods", "most power", "balanced", "small"],
        ["turns on the cores", "43 : 21", "51 : 21", "69 : 16", "85 : 11"],
        ["load transformer", "4.8 : 1", "0.8 : 1", "1 : 1", "1.46 : 1"],
        ["C1", "0.54 µF", "1.26 µF", "0.4 µF", "0.054 µF"],
        ["C2", "0.127 µF", "5.4 µF", "5.2 µF", "1.8 µF"],
        ["tank frequency", "4.2 kHz", "4.3 kHz", "4.85 kHz", "3.8 kHz"],
        ["gap fires at", "9.9 ms", "9.9 ms", "9.9 ms", "9.9 ms"],
    ], [0.28, 0.18, 0.18, 0.18, 0.18])

    r.h2("Which changes matter")
    r.p("Putting one thing back in the balanced design shows that three changes are needed together:")
    r.table([
        ["put back", "load"],
        ["nothing", "379 W"],
        ["the earth rods", "1.7 W"],
        ["the printed tank, 20 µF at 50 Hz", "0.2 W"],
        ["1 : 3 turns on the cores", "0.05 W"],
    ], [0.65, 0.35])
    r.p("More turns slow the pulse and match it to the wire. A tank of a few kilohertz can ring with that pulse. A wire "
        "does not waste the pulse as the earth does. A diode in the heavy wire helps the drawing as it stands (31 mW), but "
        "not a tuned design: taking it out of the best diode design raised the load from 356 W to 502 W.")

    r.h1("Before building one")
    r.bullets([
        "<b>The voltages are lethal.</b> The balanced design puts 7 kV on C1, and hundreds of volts at up to 300 A in the "
        "heavy wire. C1 can stay charged after the supply is off.",
        "<b>The load does not get 50 Hz.</b> It gets a burst of a few kilohertz 50 times a second, up to 634 V peak. A "
        "heater accepts that. Ordinary appliances would need a rectifier and an inverter.",
        "<b>The windings need litz wire or foil.</b> Skin effect is not modelled. With five times the winding resistance "
        "the balanced design falls to 319 W.",
        "<b>The load transformer needs a ferrite or thin-strip core.</b> A welding transformer is made for 50 Hz, not "
        "4 kHz.",
    ])

    r.h1("The bench test")
    r.p("With 1 V between the rods, the drawing's load takes 1.6359 mW with the pulser on and 1.6368 mW with it off. A "
        "test of the claim should therefore:")
    r.bullets([
        "measure the voltage between the rods, and the current in each earth lead, before anything else is connected;",
        "measure the load with the pulser on and off;",
        "repeat with a wire in place of the earth, on a battery supply with no connection to the mains;",
        "take true input and output power over whole cycles.",
    ])
    r.p("A load that needs the pulser and takes more than the pulser draws would contradict this report.")

    r.h1("How far to trust the numbers")
    r.bullets([
        "<b>Energy books:</b> input and losses agree to 0.03 % for the drawing. Evolved designs had to agree within 0.5 %.",
        "<b>Second solver:</b> a separate program with a different method gives 40.9, 596, 379 and 30.4 W for the four "
        "evolved designs.",
        "<b>The nanowatt figures are orders of magnitude.</b> They depend on the cores' hysteresis.",
        "<b>596 W is not a proven maximum.</b> Two searches from different random seeds trace the same curve of load "
        "against input, but one ended at 597 W and the other at 449 W.",
        "<b>Not modelled:</b> capacitance between the windings and to ground, saturation of the choke and the load "
        "transformer, a gap that fires more than once a cycle, and any voltage from different rod metals.",
        "<b>The earth as an energy source:</b> the drawing's idea comes with no equation, so it could not be computed. It "
        "is neither included nor tested here.",
    ])

    r.h1("Sources and running it again")
    r.bullets([
        "The drawing: author and date unknown.",
        "T. Kapanadze, “Independent energy device,” WO 2008/103129 A1, 2008. Seen only as a third-party copy and not "
        "checked against the WIPO record. The drawing is not taken from it.",
        "H. B. Dwight, “Calculation of resistances to ground,” <i>Electrical Engineering</i> 55, 1319, 1936.",
        "D. C. Jiles, D. L. Atherton, “Theory of ferromagnetic hysteresis,” <i>J. Magn. Magn. Mater.</i> 61, 48, 1986.",
        "Full output: run_output.txt and evolve_output.txt in this folder. Netlists and KiCad schematics: export.",
    ])
    r.code("go run ./examples/Kapanadze                 # about 20 seconds\n"
           "go run ./examples/Kapanadze -evolve all     # the genetic search, an hour or more\n"
           "python examples/Kapanadze/viz/make_report.py")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "kapanadze_report.pdf"))
