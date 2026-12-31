# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""H56 report: Leedskalnin's perpetual motion holder, as a PDF.

    go run ./examples/leedskalning_pmh -csv examples/leedskalning_pmh/viz/whole.csv > examples/leedskalning_pmh/run_output.txt
    python3 examples/leedskalning_pmh/viz/plot_report.py
    python3 examples/leedskalning_pmh/viz/make_report.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
sys.path.insert(0, HERE)
from kronreport import Report  # noqa: E402
from plot_report import cases, pulls  # noqa: E402


def fig(n):
    return os.path.join(HERE, n + ".png")


def build(out):
    r = Report("examples/leedskalning_pmh", "Leedskalnin's perpetual motion holder",
               "An iron U magnetized once by a battery, closed by an iron bar, that lights a bulb when the bar is "
               "pulled off. From Edward Leedskalnin, Magnetic Current, 1945", "register entry H56")
    r.h1("Summary")
    r.bullets([
        "<b>Two seconds on a 9 V battery magnetize it.</b> The two 1500-turn coils are joined in series in a closed "
        "loop, and the battery goes across the loop's two joints. Both coils then push the magnetism the same way "
        "round the iron.",
        "<b>The magnetism then stays, with no supply.</b> The iron keeps 0.60 T and grips the bar with 326 N. In ten "
        "simulated days neither the flux nor the stored energy changes beyond rounding, as Leedskalnin reports for "
        "six months.",
        "<b>Pulling the bar off flashes the bulb:</b> 0.41 A, 5.0 V, 0.186 J. The flash is the same after any wait.",
        "<b>Most of that energy comes from the hand.</b> The hand puts in 0.656 J against the grip, and the field in "
        "the iron gives 0.081 J. The holder stores energy indefinitely; it does not make any.",
        "<b>One charge gives one full flash.</b> Pulling the bar demagnetizes the iron. Put back without the battery, "
        "the bar gives 2 % of the light. Two more seconds on the battery restore it.",
    ])
    r.figure(fig("stages"), "The three stages. The end of each coil is joined to the start of the other (red), so the "
             "coils are in series in a closed loop. The battery, and later the bulb, is clipped (blue) across the two "
             "joints. The current climbs one coil and descends the other, so their magnetism adds round the iron "
             "(blue arrows).")

    r.h1("Why the magnetism lasts after one charge")
    r.p("<b>The battery lines up magnets that were already there.</b> Every iron atom is a tiny permanent magnet, "
        "because of the spin of its electrons. That spin never runs down and needs no supply. In plain iron the atoms "
        "are grouped in small regions, called domains, that point in different directions and cancel. The coils turn "
        "the domains to point the same way round the loop.")
    r.p("<b>The steel holds them in place.</b> Domain boundaries catch on impurities and strains in the metal. When the "
        "current stops, some domains swing back, and the field falls from 1.67 T to 0.60 T. The rest stay caught. It "
        "is like a latch: setting it takes energy once, and staying set takes none.")
    r.p("<b>The closed iron path leaves nothing pushing back.</b> An open magnet has free poles at its ends, and their "
        "field works to undo it. With the bar on, the magnetism runs round a complete ring with almost no free poles.")
    r.p("<b>Nothing is being spent.</b> Energy is lost to heat only where a current flows or the magnetism changes. A "
        "steady field drives no current, so no energy leaves. An electromagnet differs only because its wire has "
        "resistance: the battery's power heats the copper and does not feed the field.")
    r.p("So the field lasts for the reason a stretched, latched spring stays stretched. Very little is stored: the "
        "battery gave 38.5 J, nearly all of it turned to heat at once, and the pull gets 0.081 J back from the field. "
        "Lasting is not the same as supplying. While the field is steady nothing can be drawn from it, and drawing on "
        "it by opening the joint uses it up. Heat, hard knocks or an opposing field also release it.")
    r.p("Leedskalnin's words for this were magnets running in an orbit that never stop. Something in the iron does go on "
        "without stopping, the electrons' spin, but it is not a flow that can do work.")
    r.figure(fig("timeline"), "The whole test: charge, hold, five pulls with the bar put back in between and no "
             "battery, then a recharge and a last pull. The small negative currents are the bar going back on.", 0.92)

    r.h1("How the energy is booked over time")
    r.p("At every time step the ledger adds up the power that comes in and the power that becomes heat. What is left is "
        "the change in stored energy: <b>stored now = stored before + energy in − heat</b>. When both powers are zero, "
        "the stored energy stays the same however long the wait.")
    r.table([
        ["stage", "in", "heat", "change in store", "in store after"],
        ["charge, 2 s", "battery 38.29 J", "36.85 J", "+1.44 J", "1.44 J"],
        ["battery off, 3 s", "battery 0.23 J", "1.63 J", "−1.39 J", "0.05 J"],
        ["holding, up to 10 days", "0", "0", "0", "0.05 J"],
        ["pulling the bar", "hand 0.656 J", "0.735 J", "−0.081 J", "−0.03 J"],
    ], [0.24, 0.2, 0.14, 0.2, 0.22])
    r.p("The battery's 0.23 J in the second row is its last hundredth of a second before it is switched off. "
        "The store is counted from zero in unmagnetized iron. It ends slightly below zero because the steel model has "
        "to divide the iron's energy between store and hysteresis heat, and that division is good to a few hundredths "
        "of a joule. The sum of the two does not depend on it.")
    r.p("Because the iron's heat is worked out as what it absorbs less what it stores, a balanced ledger alone does not "
        "prove the model right. The hand's work is therefore checked separately as force times distance, and the "
        "whole run against a second solver.")

    r.h1("What the coils do while it holds")
    r.p("Nothing. The magnetism is in the iron, and the coils sit in a steady (DC) magnetic field. A coil gives a "
        "voltage only while the flux through it changes (Faraday's law):")
    r.p("<b>voltage = number of turns × how fast the magnetic flux changes</b>")
    r.p("The strength of the field does not matter, only how fast it changes. While the holder waits, the voltage and the "
        "current are both zero, whether the loop of coils is closed or open.")
    r.table([
        ["stage", "field in the iron", "what the coils do", "bulb voltage"],
        ["charging", "rises to 1.67 T", "carry the battery's current, which magnetizes the iron", "not connected"],
        ["holding", "steady at 0.60 T", "nothing", "0 V"],
        ["pulling the bar", "falls from 0.60 T to 0.07 T", "work as a generator and light the bulb", "peaks at 5.0 V"],
    ], [0.16, 0.25, 0.41, 0.18])
    r.bullets([
        "<b>A quick pull gives more voltage</b> because the flux changes faster.",
        "<b>Each pull gives one flash.</b> Once the field has collapsed there is nothing left to change.",
        "<b>Continuous power needs a flux that keeps changing</b>, as in a generator with a spinning rotor. Whatever turns "
        "the rotor supplies the energy, as the hand does here.",
    ])

    r.h1("The flash")
    r.p("The bar is off within 0.1 s, but the flux takes about half a second to leave. The coils and the eddy "
        "currents in the solid iron both oppose the change, and the bulb is fed by that collapse.")
    r.figure(fig("flash"), "The first pull, at 1 m/s.", 0.92)
    r.figure(fig("energy"), "Energy in and out of the first pull. The two sides agree within 0.4 % of the hand's work.",
             0.8)
    rows = [["pull", "field before", "bulb peak", "bulb", "hand"]]
    for p in pulls():
        n = "recharged with the battery" if p[0] == "recharged" else p[0] + (", charged once" if p[0] == "1" else
                                                                             ", no battery")
        rows.append([n, f"{p[1]:.3f} T", f"{p[3]:.2f} A", f"{p[5]:.4f} J", f"{p[9]:.4f} J"])
    r.table(rows, [0.36, 0.16, 0.16, 0.16, 0.16])
    r.figure(fig("pulls"), "Light from repeated pulls.", 0.8)

    r.h1("\"Do it quickly\"")
    r.p("The booklet says to pull the bar off quickly. A slow pull spreads the same change of flux over a longer time, "
        "so the filament never gets hot. Above about 0.3 m/s the iron's own eddy currents set the pace, and pulling "
        "faster gains little.")
    r.figure(fig("speed"), "Hottest point of a 6.3 V, 0.25 A bulb's filament against the speed of the pull.", 0.8)

    r.h1("Battery, wiring, fit and steel")
    rows = [["case", "field held", "grip", "bulb", "hand", "filament"]]
    for n, b, g, e, h, t in cases():
        rows.append([n, f"{float(b):.3f} T", f"{float(g):.0f} N", f"{float(e):.3f} J", f"{float(h):.3f} J",
                     "not computed" if t == "-" else t + " K"])
    r.table(rows, [0.34, 0.13, 0.12, 0.12, 0.12, 0.17], bold_rows=(1,))
    r.bullets([
        "<b>The battery hardly matters</b> once it saturates the iron: 9 V and the booklet's car battery leave the "
        "same field. The steel and the joints decide what is kept.",
        "<b>Opening the loop at one joint holds the same field.</b> With the battery across the two wires that leaves, "
        "one current goes round all 3000 turns. A fixed 12 Ω then gets more energy (0.229 J against 0.186 J), but a "
        "real filament, which changes resistance as it heats, gets about equally hot.",
        "<b>The coils must not oppose each other.</b> Joined start to start and end to end instead, the two coils "
        "would cancel and leave the iron unmagnetized.",
        "<b>A close joint is essential.</b> Half a millimetre at each prong leaves a seventh of the grip and a dark "
        "bulb.",
    ])

    r.h1("What was built and what was assumed")
    r.table([
        ["part", "from the booklet", "assumed"],
        ["U", "1.5 in round iron or soft steel, prongs 12 in long and 3 in apart",
         "Jiles–Atherton 1986 steel, 6 MS/m, solid"],
        ["coils", "two spools of 1500 turns, size 16 wire, 6 in long", "in a closed series loop, 3.63 Ω each from the winding"],
        ["bar", "1.5 in square, 6 in long, laminated if possible", "laminated; 25 µm left in each joint"],
        ["battery", "a car battery", "9 V, 1.7 Ω inside, on for 2 s; 6.3 V car battery as a case"],
        ["bulb", "6–8 V blue-bead radio bulb", "6.3 V, 0.25 A; 12 Ω in the circuit, a heating filament in the check"],
        ["pull", "\"do it quickly\"", "1 m/s, straight off"],
    ], [0.12, 0.44, 0.44])

    r.h1("How far to trust it")
    r.bullets([
        "A separately written solver agrees within 1 % on the held field, the peak current and the bulb's energy.",
        "The hand's work equals the magnetic pull times the distance within 1 %.",
        "The steel and the joint gap are assumptions, and the table shows how much they matter.",
        "The six-month hold was run to ten days. Slow magnetic creep in real iron, fringing at the opening joints and "
        "the booklet's hanging-magnet and spinning-Alnico tests are not modelled.",
        "The copies of the booklet read here are later retyped editions, not scans of the 1945 print.",
    ])
    r.h2("Bench test")
    r.p("Measure the hand's work with a load cell and a displacement sensor, and the electrical energy from the "
        "bulb's voltage and current plus the coils' I²R. The prediction is 0.21 J of electrical heat from 0.66 J of "
        "work. A gain would need more heat than the work and the stored field together.")
    r.h1("Reproducing the results")
    r.code("go run ./examples/leedskalning_pmh -csv examples/leedskalning_pmh/viz/whole.csv \\\n    > "
           "examples/leedskalning_pmh/run_output.txt\n"
           "python3 examples/leedskalning_pmh/viz/plot_report.py\n"
           "python3 examples/leedskalning_pmh/viz/make_report.py\n"
           "go test ./examples/leedskalning_pmh")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "leedskalning_pmh_report.pdf"))
