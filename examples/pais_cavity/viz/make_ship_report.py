# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Report on the whole two-globe design, as a PDF with small pages for a phone.

    python examples/pais_cavity/viz/make_ship_report.py [out.pdf]

Numbers come from run_output_twoballs.txt, run_output_plasmaball.txt,
run_output_teslalayers.txt and run_output_teslafield.txt; figures from
ship_cutaway.py, plasmaball_diagram.py and teslalayers_diagram.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
import kronreport  # noqa: E402
from reportlab.lib.pagesizes import A5  # noqa: E402

kronreport.A4 = A5  # small pages: readable on a phone without zooming


def fig(name):
    return os.path.join(HERE, name + ".png")


def build(out):
    r = kronreport.Report("examples/pais_cavity", "The Tesla ship with two plasma globes",
                          "The design as it stands: a Tesla coil on switched quartz plates, with a 20 kW plasma globe and a primary at each end",
                          "register entry H18")

    r.h1("Summary")
    r.bullets([
        "<b>One globe lit at a time chooses the direction.</b> Top globe lit and bottom primary on: 20 kW flows up on "
        "average. Bottom globe lit and top primary on: 20 kW flows down. Once the globe is hot, the flow pulses between 0 and "
        "40 kW and does not turn back.",
        "<b>Changing direction takes about 0.2 s</b> when the other globe is cold, nearly all of it to light that globe.",
        "<b>Sharing the load does not help.</b> With both globes lit and the bottom primary on, only the top globe's share climbs the "
        "column: 10 kW instead of 20 kW.",
        "<b>The magnetic field comes from the Tesla coil's own current.</b> The plates only complete the circuit.",
        "<b>It does not lift the ship.</b> The average force on the whole ship in a vacuum is still zero, because every "
        "part that E×B pushes on is inside the ship.",
        "<b>Still to be set:</b> the primaries' turns, the size of the hull, and how a globe's 20 kW of heat and light "
        "leaves the ship.",
    ])

    r.page_break()
    r.h1("The ship")
    r.figure(fig("ship_cutaway"), "Cutaway in the shape of your craft drawing, with only this design's parts inside. It is set for up.")
    r.p("To go up, the bottom primary feeds the Tesla coil, which carries the power up through the middle of the cabin to the "
        "globe in the top dome. To go down, the top primary feeds the coil and the globe at the foot takes the power. The "
        "current returns through the metal hull, and the quartz layers join the hull to the bottom of the coil. The metal "
        "deck and sleeve keep the fields away from the passengers.")

    r.page_break()
    r.h1("The circuit")
    r.figure(fig("ship_circuit"), "Every part with its value, set for up. A switch at each end of the coil connects either the globe or the primary. The three layers are connected side by side, so their values add.",
             max_height_mm=145)

    r.page_break()
    r.h1("Up, down and changing over")
    r.figure(fig("ship_updown"), "The two settings, and a simulated run: up, down after 0.1 s, up again after 0.6 s.")
    r.table([["", "up", "down"],
             ["lit globe / primary on", "top / bottom", "bottom / top"],
             ["flow", "0 to 40 kW up", "0 to 40 kW down"],
             ["average", "19.9 kW up", "19.9 kW down"],
             ["primary puts in", "20.0 kW", "20.0 kW"],
             ["the globe itself takes", "19.3 kW", "19.3 kW"]], [0.4, 0.3, 0.3])
    r.bullets([
        "<b>Lighting.</b> The coil cannot heat cold gas, so each globe needs an igniter. A 20 kW igniter (my choice) takes a "
        "cold globe to 6,500 K in 169 ms. A 50 kW one would take 66 ms, a 10 kW one 353 ms. The igniter is not designed.",
        "<b>Warming up.</b> The primary then finishes the job in about 30 ms. During that time part of the wave comes back, so "
        "the flow turns round for part of each cycle.",
        "<b>Changing back sooner is quicker.</b> After half a second off, the top globe was still at 3,070 K and relit in 45 ms. "
        "Within about 69 ms it needs no igniter at all.",
    ])

    r.h1("What if both globes share the load?")
    r.p("This was your question. The bottom primary is on in every row.")
    r.table([["20 kW goes to", "average up the column", "what happens"],
             ["top globe only", "19.9 kW", "always up"],
             ["both, 10 kW each", "10.0 kW", "always up, half as strong; coil at 19.5 kV"],
             ["bottom globe only", "0.1 kW", "swings between 35 kW up and 35 kW down; the globe goes out"]], [0.3, 0.27, 0.43])
    r.bullets([
        "<b>Why half is lost:</b> the bottom globe sits beside the primary. Its share goes straight into it and never climbs the column.",
        "<b>Why the bottom globe alone goes out:</b> with nothing on its top end, the coil resonates and is almost a short "
        "circuit at the foot, so it takes the current instead of the globe.",
        "<b>Globes for sharing are different:</b> made for 10 kW each, their coils need 152 turns and 1.18 nF. The present "
        "20 kW globes would stay lit too, but would share unevenly: 11.6 kW at the top and 7.5 kW at the bottom.",
    ])

    r.h1("Parts, sizes and values")
    r.p("The third column says who chose it. <b>You</b> means it came from you. <b>Claude</b> means I picked the number "
        "so the design could be simulated, and you can change it. <b>Not set</b> means nobody has chosen it yet.")
    Y, C, N = "you", "Claude", "<b>not set</b>"
    w = [0.33, 0.49, 0.18]
    r.h2("Tesla coil, the secondary")
    r.table([["item", "value", "chosen by"],
             ["Tesla coil as the centre column, ¼ wave", "volts at the top, amps at the bottom when the top is open", Y],
             ["size", "5 m tall, 50 cm across", C],
             ["turns", "1,224: 500 below the deck, 724 above", C],
             ["wire", "1,923 m long; thickness " + N, C],
             ["frequency", "67.8 kHz", "result"],
             ["voltage, current", "27.6 kV and 1.45 A peak", "result"]], w)
    r.h2("Primaries, two alike")
    r.table([["item", "value", "chosen by"],
             ["bottom one", "round the coil's foot; on to go up", Y],
             ["top one", "round the coil's top; on to go down", Y],
             ["job", "put 20 kW into its end of the coil at 27.6 kV", "result"],
             ["turns, wire, coupling, capacitor", N, "–"],
             ["power supply", N, "–"],
             ["switch at each end, globe or primary", "one connected at a time", C]], w)
    r.h2("Quartz layers in the floor")
    r.table([["item", "value", "chosen by"],
             ["three layers, switches S-4 to S-16", "13 switched segments", Y],
             ["top layer", "3.98 nF: 1 m², 10 mm thick; seven segments of 0.57 nF", C],
             ["middle layer", "3.28 nF: 2 m², 24.3 mm thick; 0.82, 1.64 and 0.82 nF", C],
             ["bottom layer", "2.39 nF: 3 m², 50 mm thick; 0.36, 1.67 and 0.36 nF", C],
             ["connection", "side by side, 9.65 nF together", C]], w)
    r.h2("Plasma globes, two alike")
    r.table([["item", "value", "chosen by"],
             ["one at the top, one at the bottom", "20 kW each, one lit at a time", Y],
             ["gas and ball", "argon at 1 atm, 20 cm across, about 8,200 K", C],
             ["bulb", "quartz, 24 cm across inside", C],
             ["coil round it", "168 turns, 26 cm across, 20 cm tall, 5.5 mH with the ball inside", C],
             ["capacitor across that coil", "0.99 nF, holding 27.6 kV peak", C],
             ["igniter", "20 kW assumed; design " + N, C]], w)
    r.h2("Ship")
    r.table([["item", "value", "chosen by"],
             ["hull shape", "your craft drawing", Y],
             ["hull size", N + "; the calculation uses a round hull 4 m across", C],
             ["shielded cabin", "pilots isolated from the fields", Y],
             ["shield", "metal deck 2.5 m above the coil's foot; sleeve 1.5 m across", C],
             ["passengers, seats, weight", N + "; two people are drawn", "–"]], w)

    r.h1("Where the fields come from")
    r.p("The 1.45 A in the Tesla coil goes round the column and climbs it at the same time. Each motion makes its own "
        "magnetic field:")
    r.table([["field (peak)", "strength at 20 kW", "effect"],
             ["along the column, inside the coil", "0.36 mT below the deck, 0.53 mT above", "none upward"],
             ["circling the column", "1.2 µT at the wire, 0.29 µT at 1 m", "<b>makes E×B point up</b>"],
             ["electric field at the wire", "53 kV/m below the deck, 101 kV/m in the sleeve", "the E of E×B"]], [0.34, 0.4, 0.26])
    r.bullets([
        "<b>E×B keeps one direction</b> because E and B reverse together. That needs a load that takes all the power, "
        "which is what the hot globe in its coil does.",
        "<b>The plates' own field</b> stays in the quartz and adds no net upward flow.",
        "<b>Insulation is much easier at 20 kW.</b> Air breaks down near 3,000 kV/m, about 30 times the field in "
        "the sleeve. Sharp edges will be higher, and the ends of the coil still need rounding.",
    ])

    r.page_break()
    r.h1("Inside a globe")
    r.figure(fig("plasmaball_diagram"), "The top globe alone, before the second one was added: its connection, the flow through three cycles, and 0.6 s from "
             "lighting. These runs used plain plates in the floor.")
    r.bullets([
        "<b>Its resistance changes as it heats</b>, from 52 Ω at 6,500 K to about 283 Ω at 8,180 K. The coil and capacitor are "
        "sized so that the hot ball matches the Tesla coil. Before that, part of the wave comes back down.",
        "<b>It steadies itself.</b> With 40% more or 40% less cooling, its temperature stayed between 8,110 and 8,234 K, and at "
        "most 2.7% of the wave was reflected.",
        "<b>It needs its coil.</b> Wired straight to the top, the ball is almost a short circuit: the flow swings up and down "
        "and averages only 0.3 kW.",
    ])
    r.p("<b>On your quartz layers,</b> with the top globe lit:")
    r.table([["switches", "floor", "flow up, average", "reflected"],
             ["all 13 closed", "9.65 nF, 0.35 kV", "19.9 kW", "0.5%"],
             ["only S-15 closed", "0.36 nF, 9.5 kV", "19.4 kW", "0.5%"]], [0.28, 0.28, 0.24, 0.2])
    r.p("Closing fewer switches puts more volts on the quartz, but the flow stays up in both cases.")

    r.h1("What the switches do")
    r.figure(fig("teslalayers_diagram"), "Frequency spectrum of the column on the three layers. Blue, green and purple curves are "
             "for an open top; the orange line in panel 1 is a matched load such as a hot globe.")
    r.bullets([
        "<b>With a globe lit, there is nothing to tune.</b> A matched load has no sharp peak, so from 60 to 90 kHz the coil "
        "itself behaves the same. The ball's own coil and capacitor are still set for 67.8 kHz.",
        "<b>With an open top, the switches tune the coil</b> from 68.35 kHz (all closed) to 80.03 kHz (S-15 alone), in 235 "
        "different steps.",
        "<b>While running,</b> letting the primary follow the coil's frequency holds the tuning better than switching plates.",
    ])

    r.h1("What it does to the ship")
    r.bullets([
        "<b>The average force is zero in a vacuum.</b> E×B carries energy from the primary to the globe, and both are in the "
        "ship. The force follows changes in the momentum held by the fields, and those changes cancel over each cycle. "
        "What is left is a shake of about one millionth of a newton.",
        "<b>So this design does not yet fly or float.</b> E×B always pointing one way is one-way energy flow, not a steady push.",
        "<b>A steady push from the planets' or the Sun's fields</b> needs a steady current that leaves the ship and closes "
        "through the plasma in space. This design has no such current, and none was added.",
    ])

    r.h1("What to decide next")
    r.bullets([
        "<b>The primaries:</b> their turns, wire, coupling and capacitor. This is the largest missing piece.",
        "<b>The hull size.</b> With a 5 m coil, your drawing's proportions give a floor about 12 m across, while the "
        "calculation uses 4 m. The wider hull would need about 415 turns below the deck instead of 500, and the frequency "
        "would move to about 75.7 kHz.",
        "<b>The globes' heat.</b> About 13.4 kW leaves the lit globe as light and 6 kW through the bulb's wall. It has to get out of "
        "the ship, from the top dome beside the cabin or from under the deck.",
    ])

    r.h1("How it was calculated")
    r.bullets([
        "<b>Column, plates and ball coil:</b> kronspice, with the Tesla coil as 100 sections and a coil Q of 200 (assumed).",
        "<b>Ball:</b> one uniform temperature; argon's conductivity from Saha's equation. Its light loss is the least certain "
        "number. Five times more or less light changes the coil to 145 or 182 turns, and E×B still stays up.",
        "<b>Left out:</b> the primaries as real coils, the switches' own time, losses in the hull, and the real hull's shape.",
    ])
    r.small("Commands: go run ./examples/pais_cavity with -twoballs, -plasmaball, -teslalayers or -teslafield.")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "plasma_ship_report.pdf"))
