# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Report on the whole two-globe design, as a PDF with small pages for a phone.

    python examples/pais_cavity/viz/make_ship_report.py [out.pdf]

Numbers come from run_output_widefloor.txt, those before the plates were spread
from run_output_twoballs.txt and run_output_teslalayers.txt, the dynamo's from
run_output_platedynamo.txt; figures from ship_cutaway.py, plasmaball_diagram.py,
plate_dynamo.py and dynamo_fit.py.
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
                          "The design as it stands: a Tesla coil on quartz plates over the whole underside, with a 20 kW plasma globe and a primary at each end",
                          "register entry H18")

    r.h1("Summary")
    r.bullets([
        "<b>The quartz plates now cover the whole underside.</b> Together they are 702 nF instead of 9.65 nF.",
        "<b>Two side effects:</b> the switches can hardly tune the coil any more, and the quartz weighs about 20 tonnes. "
        "Thinner quartz would fix the weight.",
        "<b>One globe lit at a time still chooses the direction.</b> Top globe and bottom primary: 20 kW flows up on "
        "average. Bottom globe and top primary: 20 kW flows down. Changing over takes about 0.2 s.",
        "<b>Sharing the load does not help.</b> With both globes lit, only 10 kW climbs the column.",
        "<b>It does not lift the ship.</b> The average force on the whole ship in a vacuum is still zero, because every "
        "part that E×B pushes on is inside the ship.",
        "<b>A possible addition:</b> two turning floor plates as Tesla's unipolar dynamo. They would add a steady magnetic field, "
        "a store of energy and a way to steer, but no lift. They are not in the design yet.",
        "<b>Still to be set:</b> the primaries, the hull size, the quartz thickness, and how a globe's heat leaves the ship.",
    ])

    r.page_break()
    r.h1("The ship")
    r.figure(fig("ship_cutaway"), "Cutaway in the shape of your craft drawing, with only this design's parts inside. It is set for up. The two upper layers are cut back in front so you can see all three.")
    r.p("To go up, the bottom primary feeds the Tesla coil, which carries the power up through the middle of the cabin to the "
        "globe in the top dome. To go down, the top primary feeds the coil and the globe at the foot takes the power. The "
        "current returns through the metal hull, and the quartz layers join the hull to the bottom of the coil. The metal "
        "deck and sleeve keep the fields away from the passengers.")

    r.page_break()
    r.h1("What the wide plates change")
    r.p("The plates now reach the hull, so the hull's size matters. I used the size your drawing has when it is scaled to the "
        "5 m coil: a floor 12 m across. Before, the calculation used a round hull 4 m across. The last column says what caused each change.")
    r.table([["", "before", "now", "because of"],
             ["top layer", "1 m², 3.98 nF", "109 m², 436 nF", "plates"],
             ["middle layer", "2 m², 3.28 nF", "109 m², 179 nF", "plates"],
             ["bottom layer", "3 m², 2.39 nF", "109 m², 87 nF", "plates"],
             ["all together", "9.65 nF", "702 nF", "plates"],
             ["weight of quartz", "0.46 t", "20.3 t", "plates"],
             ["peak volts on the plates", "352 V", "4.3 V", "plates"],
             ["tuning by the switches", "17%", "0.5%", "plates"],
             ["coil turns below the deck", "500", "415", "hull"],
             ["frequency", "67.8 kHz", "75.7 kHz", "hull"],
             ["globe's coil and capacitor", "168 turns, 0.99 nF", "164 turns, 0.84 nF", "hull"],
             ["average flow, up / down", "19.9 / 19.9 kW", "20.0 / 19.9 kW", "–"]], [0.3, 0.25, 0.26, 0.19])
    r.bullets([
        "<b>The weight has an easy fix.</b> With only a few volts on the plates while a globe is lit, the quartz does not need "
        "to be 10 to 50 mm thick. Three layers of 1 mm would weigh about 0.7 t. I kept the present thicknesses until you decide.",
        "<b>The field stays between the plates.</b> Covering the underside does not send a field out below the craft, so it "
        "adds no push against the ground.",
    ])

    r.page_break()
    r.h1("The switches with the wide plates")
    r.figure(fig("ship_tuning"), "The coil's main resonance with an open top, before and now, for four settings of the switches.", max_height_mm=105)
    r.bullets([
        "<b>Why the tuning went away:</b> a large capacitor is almost a direct connection to the hull. Opening switches moves the "
        "coil only from 75.69 kHz (all closed) to 76.09 kHz (S-15 alone). Before, it went from 68.35 to 80.03 kHz.",
        "<b>It does not matter while a globe is lit.</b> The globe takes all the power, so there is no sharp peak to tune.",
        "<b>If you want the tuning back,</b> one switch needs a small piece of its own: about 0.45 m² of the bottom layer "
        "does what S-15 did before.",
    ])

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
             ["average", "20.0 kW up", "19.9 kW down"],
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
             ["top globe only", "20.0 kW", "always up"],
             ["both, 10 kW each", "10.0 kW", "always up, half as strong; coil at 19.5 kV"],
             ["bottom globe only", "0.2 kW", "swings between 30 kW up and 29 kW down; the globe goes out"]], [0.3, 0.27, 0.43])
    r.bullets([
        "<b>Why half is lost:</b> the bottom globe sits beside the primary. Its share goes straight into it and never climbs the column.",
        "<b>Why the bottom globe alone goes out:</b> with nothing on its top end, the coil resonates and is almost a short "
        "circuit at the foot, so it takes the current instead of the globe.",
        "<b>Globes for sharing are different:</b> made for 10 kW each, their coils need 150 turns and 0.99 nF. The present "
        "20 kW globes would stay lit too, but would share unevenly: 11.4 kW at the top and 7.8 kW at the bottom.",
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
             ["turns", "1,139: 415 below the deck, 724 above", C],
             ["wire", "1,789 m long; thickness " + N, C],
             ["frequency", "75.7 kHz", "result"],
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
             ["where", "over the whole underside of the craft", Y],
             ["area of each layer", "109 m², a disc 11.8 m across; follows from my 12 m hull floor", C],
             ["top layer", "436 nF, 10 mm thick; seven segments of 62 nF", C],
             ["middle layer", "179 nF, 24.3 mm thick; 45, 90 and 45 nF", C],
             ["bottom layer", "87 nF, 50 mm thick; 13, 61 and 13 nF", C],
             ["connection", "side by side, 702 nF together", C]], w)
    r.h2("Plasma globes, two alike")
    r.table([["item", "value", "chosen by"],
             ["one at the top, one at the bottom", "20 kW each, one lit at a time", Y],
             ["gas and ball", "argon at 1 atm, 20 cm across, about 8,200 K", C],
             ["bulb", "quartz, 24 cm across inside", C],
             ["coil round it", "164 turns, 26 cm across, 20 cm tall, 5.2 mH with the ball inside", C],
             ["capacitor across that coil", "0.84 nF, holding 27.6 kV peak", C],
             ["igniter", "20 kW assumed; design " + N, C]], w)
    r.h2("Ship")
    r.table([["item", "value", "chosen by"],
             ["hull shape", "your craft drawing", Y],
             ["hull size", N + "; the calculation uses your drawing scaled to the 5 m coil, 12 m across at the floor", C],
             ["shielded cabin", "pilots isolated from the fields", Y],
             ["shield", "metal deck 2.5 m above the coil's foot; sleeve 1.5 m across", C],
             ["passengers, seats, weight", N + "; two people are drawn", "–"]], w)

    r.h1("Where the fields come from")
    r.p("The 1.45 A in the Tesla coil goes round the column and climbs it at the same time. Each motion makes its own "
        "magnetic field:")
    r.table([["field (peak)", "strength at 20 kW", "effect"],
             ["along the column, inside the coil", "0.30 mT below the deck, 0.53 mT above", "none upward"],
             ["circling the column", "1.2 µT at the wire, 0.29 µT at 1 m", "<b>makes E×B point up</b>"],
             ["electric field at the wire", "37 kV/m below the deck, 101 kV/m in the sleeve", "the E of E×B"]], [0.34, 0.4, 0.26])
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
             "lighting. These runs used the earlier 4 m hull and small plates; the numbers below are for the wide floor.")
    r.bullets([
        "<b>Its resistance changes as it heats</b>, from 61 Ω at 6,500 K to about 313 Ω at 8,180 K. The coil and capacitor are "
        "sized so that the hot ball matches the Tesla coil. Before that, part of the wave comes back down.",
        "<b>It steadies itself.</b> With 40% more or 40% less cooling, its temperature stayed between 8,111 and 8,235 K, and at "
        "most 2.8% of the wave was reflected.",
        "<b>It needs its coil.</b> Wired straight to the top, the ball is almost a short circuit: the flow swings up and down "
        "and averages only 0.3 kW.",
        "<b>The floor switches do not affect it.</b> With all 13 closed or only S-15 closed, the flow up averages 20.0 kW.",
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

    r.page_break()
    r.h1("A possible addition: Tesla's unipolar dynamo")
    r.p("This was your idea, from Tesla's 1891 article <i>Notes on a Unipolar Dynamo</i>. It is a study beside the "
        "design: nothing else in this report includes it.")
    r.p("Tesla cut the turning disc into spiral arms. The current it makes then runs round the axis as well as outward, so it "
        "strengthens the field that makes it, and the machine needs no separate field magnet. I tried this with a "
        "metal plate the size of the ship's floor.")
    r.figure(fig("plate_dynamo"), "One plate, simulated. It starts only if the arms bend the way it turns.", max_height_mm=125)

    r.page_break()
    r.h2("How it could fit in the ship")
    r.figure(fig("dynamo_fit"), "Side view of the floor; heights are not to scale. Current goes out through one plate and back through the other.", max_height_mm=88)
    r.p("Two plates turning opposite ways suit the ship better than one. Tesla joined such a pair at the rims with a belt.")
    r.table([["with 20 kW on the shaft", "one plate", "two plates"],
             ["turns a minute to start", "240", "89"],
             ["speed of the rim", "148 m/s", "55 m/s"],
             ["current", "33,600 A", "31,800 A"],
             ["steady field at the coil's foot", "2.7 mT", "3.8 mT"],
             ["loss to air at sea level", "278 kW", "35 kW"],
             ["weight of the plates", "1.5 t", "3.0 t"],
             ["twist on the ship", "796 N·m", "cancels"],
             ["way back for the current", "hull skin", "other plate"]], [0.46, 0.27, 0.27])
    r.p("The last row matters. One plate that returns its current through the hull would connect the top of the quartz to the hull "
        "and largely bypass the capacitor layers. Two plates carry the current between themselves, so the layers and "
        "their switches stay as they are.")

    r.h2("What it could add")
    r.bullets([
        "<b>A steady magnetic field.</b> At the coil's foot it is 3.8 mT, about 13 times the coil's own vertical field "
        "there (0.30 mT, alternating).",
        "<b>A store of energy.</b> The two plates hold 2.3 MJ at that speed. Slowing them to half speed gives back 1.7 MJ, enough for one "
        "globe for about 85 seconds. This is before losses and needs a motor that can also work as a generator.",
        "<b>Steering without fuel.</b> The current makes the ship a large magnet, and the Earth's field can turn it with up to "
        "63 N·m, as magnets already turn satellites. Speeding up one plate against the other would turn the ship about its "
        "own axis, if each plate has its own motor.",
    ])
    r.h2("What it does not do")
    r.bullets([
        "<b>It does not strengthen the upward E×B.</b> That needs a field that circles the column and alternates in step with the coil's "
        "voltage. The dynamo's field is steady and vertical, so its effect on E×B averages to zero.",
        "<b>It does not lift the ship.</b> The Earth's field can turn a magnet but hardly pulls it: 0.00003 N here.",
        "<b>It is not a source of energy.</b> The motor supplies the 20 kW, and all of it ends as heat in the plates and contacts.",
    ])
    r.h2("What it would need")
    r.bullets([
        "<b>A 20 kW motor and gears,</b> beyond the 20 kW for the globe.",
        "<b>Contacts for about 32,000 A.</b> The voltage is only 0.63 V, about what carbon brushes would lose, so "
        "I assumed liquid metal. The Earth's field gives 16 mV to start on.",
        "<b>A housing without air,</b> or about 35 kW more to push through it at sea level.",
        "<b>Care for the passengers.</b> At the deck the steady field is 1.2 mT. The usual limit for people with a "
        "pacemaker is 0.5 mT, so the cabin would need a magnetic shield.",
        "<b>Room and strength</b> for two plates 11.8 m across. How the cut arms hold together has not been worked out.",
    ])
    r.p("I chose the aluminium, its 5 mm thickness, the contacts (a millionth of an ohm each), the 20 kW and a "
        "nonmagnetic hull.")

    r.h1("What to decide next")
    r.bullets([
        "<b>The primaries,</b> the largest missing piece.",
        "<b>The hull size.</b> The 12 m floor is only my scaling of your drawing. The plates' area and weight follow it.",
        "<b>The quartz thickness.</b> Thinner layers would take off most of the 20 tonnes.",
        "<b>The dynamo:</b> whether to add the two turning plates to the design.",
        "<b>The globes' heat.</b> About 13.5 kW leaves the lit globe as light and 6 kW through the bulb's wall. It has to get out of "
        "the ship, from the top dome beside the cabin or from under the deck.",
    ])

    r.h1("How it was calculated")
    r.bullets([
        "<b>Column, plates and ball coil:</b> kronspice, with the Tesla coil as 100 sections and a coil Q of 200 (assumed).",
        "<b>Ball:</b> one uniform temperature; argon's conductivity from Saha's equation. Its light loss is the least certain "
        "number. Five times more or less light changes the coil to 143 or 176 turns, and E×B still stays up.",
        "<b>Dynamo:</b> the arms' field from rings of current, checked against 24 real spiral arms (within 1%). The start "
        "from rest ran in kronspice and agreed with a second calculation. Heating, bending and hull currents are left out.",
        "<b>Left out:</b> the primaries as real coils, the switches' own time, losses in the hull and plates, and the hull's slope (its average width is used).",
    ])
    r.small("Commands: go run ./examples/pais_cavity -widefloor, -twoballs, -plasmaball or -platedynamo.")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "plasma_ship_report.pdf"))
