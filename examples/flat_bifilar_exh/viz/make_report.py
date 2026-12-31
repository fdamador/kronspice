# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The study as a PDF.

    go run ./examples/flat_bifilar_exh -data examples/flat_bifilar_exh/viz/data > examples/flat_bifilar_exh/run_output.txt
    python examples/flat_bifilar_exh/viz/plot3d.py
    python examples/flat_bifilar_exh/viz/make_report.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def fig(n):
    return os.path.join(HERE, n)


def stills(r, name, size, at, caption, cols=2, frac=1.0):
    """An animation's frames, cols to a row."""
    from PIL import Image
    g = Image.open(fig(name + ".gif"))
    w, h = g.size
    rows = -(-len(at) // cols)
    o = Image.new("RGB", (cols * w, rows * h), "white")
    for k, x in enumerate(at):
        g.seek(min(g.n_frames - 1, int(x * g.n_frames)))
        o.paste(g.convert("RGB"), (k % cols * w, k // cols * h))
    p = os.path.join(size, name + "_stills.png")
    o.save(p)
    r.figure(p, caption + f" Animation: viz/{name}.gif", frac)


def build(out, tmp):
    r = Report("examples/flat_bifilar_exh", "A 10 m flat bifilar coil",
               "Where its field energy goes, what can lift it, and a craft that flies on thirteen coil pairs",
               "CLAUDE.md §3c, §3e")
    r.h1("Summary")
    r.bullets([
        "<b>E×H can be sent from the centre to the outside.</b> The magnetic energy crosses the middle radius at "
        "14.4 kHz. A signal shaped for the coil sends 43 % of what the generator offers outward, with 0.03 % "
        "coming back.",
        "<b>That flow does not lift.</b> It leaves evenly all round, so its push cancels. The strongest matched flow, "
        "371 kW, carries only 1.2 mN of momentum rate against a wire weight of 725 N.",
        "<b>Opposed currents do lift.</b> Over a second bifilar coil on the ground, the original 10 AWG coil floats "
        "0.3 m up on its own 55 A. Direct current in both gives a steady push. DC in one and AC in the other "
        "averages to nothing.",
        "<b>A craft of thirteen pairs carries 1,000 kg.</b> Twelve DC pairs with 20 × 3 mm tube stand round the 10 m "
        "AC pair. It takes 816 kW, or 641 kW with the centre's AC switched off.",
        "<b>It needs steering, and steering works.</b> Left alone it slides away in 1.4 s. Feedback on the twelve "
        "ground currents brings it back in about a second.",
        "<b>It takes off, hovers and lands</b> in simulation with its load 0.5 m off centre, touching down at 34 mm/s.",
    ])
    r.p("Everything here is computed. No such coil or craft has been built or measured.")
    stills(r, "flight_3d", tmp, (0.05, 0.5), "Figure 1. The craft with 1,000 kg, 0.5 m off centre: on its stops, and "
           "hovering at 0.3 m. Heights are drawn 8 times too large.")

    r.h1("1. The coil")
    r.table([
        ["", "value"],
        ["Diameter, wire", "10 m, 10 AWG bare copper, 1,569 m, 74 kg"],
        ["Turns", "90: two strands of 45 in series (Tesla, US 512,340)"],
        ["Spacing between wires", "50 mm, chosen for high voltage"],
        ["Voltage before corona", "70 kV at the free end, 36 kV between strands"],
        ["First resonance", "20.0 kHz, 3 m above ground"],
        ["Inductance, resistance", "32.8 mH, 5.0 Ω at DC"],
    ], [0.32, 0.68])

    r.h1("2. Sending E×H from the centre outward")
    r.p("The coil is driven at the centre. Three kinds of drive were compared: AC, high-voltage pulses and an "
        "arbitrary signal generator.")
    r.table([
        ["drive", "what the energy does"],
        ["AC, open far end", "The magnetic half-energy radius passes the middle at 14.4 kHz. At resonance the wave "
         "stands: 97 % of the outward flow comes back."],
        ["AC, 61 Ω at the rim, 183 kHz", "The largest matched outward flow: 371 kW through the middle, short bursts only"],
        ["One-sign pulse, 50 kV, 2 µs", "Half the energy is past the middle in 0.6 µs, 3 to 4 times sooner than in an "
         "ordinary spiral. Then it reflects and sloshes."],
        ["Shaped signal, 250 Ω at the rim", "43 % outward, 0.03 % back, 2.4 MW peak"],
        ["Held DC voltage, 210 kV, 3.8 kΩ", "11 MW steadily outward at the wire's 55 A"],
    ], [0.34, 0.66], bold_rows=(4,))
    r.figure(fig("standing_wave.png"), "Figure 2. With the far end open the wave stands and E×H alternates out and in. "
             "With a matched load at the rim it travels outward.", 0.95, 120)
    r.figure(fig("step3_awg.png"), "Figure 3. Signals from the generator and the flow they give. The shaped one sends "
             "energy outward and brakes itself, so almost nothing returns.", 0.95, 120)

    r.h1("3. Why the outward flow does not lift")
    r.p("A field's momentum flows along E×H. To hold the coil up, momentum has to leave <b>downward</b> at the rate "
        "of the weight. An outward flow leaves sideways, equally in all directions, and adds up to zero. Turned "
        "wholly downward, it would still take 2.2 × 10<super>11</super> W to hold 725 N.")
    r.p("Gravity cannot be pushed to the side by it either. In the version that floats over a metal plate, the path of "
        "the weight through the field runs almost straight down, and all of it arrives at the plate.")
    r.p("What lifts is the push between opposed currents. Something below has to take the equal push down.")

    r.h1("4. Lift from a second coil on the ground")
    r.p("The 10 AWG coil weighs 907 N with its frame. It floats 0.3 m above a second bifilar coil of 80 × 10 mm tube. "
        "The push depends on the product of the two currents, so the ground coil can carry most of it.")
    r.table([
        ["top / bottom", "mean push", "swings between", "peak E×H at the middle radius"],
        ["DC / DC, opposed", "907 N up", "steady", "none"],
        ["DC / AC", "0", "±1,282 N", "2,936 kW"],
        ["AC / DC", "0", "±1,282 N", "204 kW"],
        ["AC / AC, opposed", "907 N up", "0 to 1,813 N", "2,511 kW"],
    ], [0.25, 0.2, 0.25, 0.3], bold_rows=(1,))
    r.p("Currents are 55 A and 2,515 A, DC or rms at 50 Hz, with a choke in the DC supply of the mixed cases. Swapping "
        "which coil has the AC leaves the force exactly the same, because the product is the same.")
    r.figure(fig("acdc.png"), "Figure 4. Force and E×H over one 50 Hz cycle. Left: with a choke in the DC supply. "
             "Right: without one, where the lift comes from induced current that would burn the 10 AWG coil.", 0.92, 125)

    r.h1("5. Twelve DC pairs round the AC pair")
    r.p("Twelve pairs, each 3.2 m across, stand round the 10 m pair. The thirteen upper coils are one rigid craft, "
        "17.6 m across. Neighbours are wound in opposite senses, so the voltages the centre's AC induces in them "
        "cancel in series.")
    r.figure(fig("cluster.png"), "Figure 5. Left: E×H from above; dashed circles are the ground coils, set 0.3 m off "
             "for steering. Right: the centre's push pulses and the ring's is steady (10 AWG version).", 0.95, 110)
    r.h2("Conductor for the ring")
    r.p("At 55 A, 10 AWG in the ring lifts little more than itself. Water-cooled aluminium tube carries far more. "
        "Thicker is not always better, because the ring lifts its own metal: the least heat comes when it weighs "
        "about as much as its load.")
    r.table([
        ["ring coils", "ring with frame", "heat, no load", "heat, 500 kg", "heat, 1,000 kg"],
        ["10 AWG", "115 kg", "404 kW", "5,468 kW", "17,470 kW"],
        ["tube 12 × 2 mm", "537 kg", "417 kW", "619 kW", "822 kW"],
        ["tube 20 × 3 mm", "1,432 kg", "563 kW", "689 kW", "816 kW"],
        ["tube 40 × 8 mm", "4,095 kg", "784 kW", "856 kW", "927 kW"],
    ], [0.24, 0.19, 0.19, 0.19, 0.19], bold_rows=(3,))
    r.h2("The design")
    r.table([
        ["20 × 3 mm tube, 1,000 kg, 0.3 m up", ""],
        ["Craft and load", "1,524 + 1,000 kg, 24.8 kN"],
        ["Ring current, craft / ground", "897 / 5,034 A DC"],
        ["Push per ring pair", "1,987 N"],
        ["Heat, craft / ground", "326 / 491 kW"],
        ["Of which the centre's AC pair", "197 kW, to lift only its own 92 kg"],
        ["Cooling water per craft ring coil", "0.31 kg/s at 4.9 bar, 20 K rise"],
    ], [0.45, 0.55])
    r.p("For lift alone the centre's AC should be off. The ring then lifts the centre coil too, and the total falls to "
        "641 kW.")

    r.h1("6. Steering")
    r.p("Height and tilt right themselves. Sideways and in turning the craft runs away, as Earnshaw's theorem demands "
        "of steady currents. The ground ring coils therefore sit 0.3 m off their partners, and changing their "
        "currents pushes the craft sideways or turns it.")
    r.p("The simulation moves the craft in all six directions under the full force at each position. Each ground coil "
        "has its own ±60 V supply. The controller sees positions that are 0.5 mm rough and 5 ms old.")
    r.table([
        ["start or push", "outcome", "settled in", "currents move by"],
        ["5 mm off, no steering", "lost at 1.4 s", "–", "–"],
        ["20 mm sideways", "held", "1.2 s", "29 %"],
        ["30 mm of turn at the ring", "held", "1.0 s", "40 %"],
        ["off, turned, high and tilted", "held", "1.3 s", "41 %"],
        ["400 N sideways for 2 s", "held, 20 mm off meanwhile", "–", "31 %"],
    ], [0.34, 0.28, 0.16, 0.22])
    r.p("With currents free to move by ±50 % it recovers from 100 mm sideways, the most tried, and from 60 mm of turn "
        "at the ring. With ±25 % the limits are 50 and 30 mm.")
    r.figure(fig("steer.png"), "Figure 6. Position errors (top) and the twelve ground currents (bottom).", 0.95, 115)

    r.h1("7. Off-centre loads")
    r.p("The 1,000 kg load is set beside the axis while the craft hovers. The edge of the ring under it dips until the "
        "controller has learned the new balance, in about 0.6 s. The gap to the ground coils is 300 mm.")
    r.table([
        ["load off centre by", "controller told", "edge dips at most", "currents move by"],
        ["0.3 m", "no", "10 mm", "9 %"],
        ["1 m", "no", "33 mm", "17 %"],
        ["3 m", "no", "103 mm", "44 %"],
        ["1 m", "90 % of it", "3 mm", "16 %"],
        ["3 m", "90 % of it", "11 mm", "40 %"],
        ["5 m", "90 % of it", "36 mm", "50 %, the limit"],
    ], [0.25, 0.25, 0.25, 0.25])
    r.p("A tall load is no trouble. With its centre up to 15 m above the coils, the edge moves 5 mm at most after a "
        "10 mm sideways start.")

    r.h1("8. Take-off and landing")
    r.p("The craft starts on stops 0.1 m above the ground coils, 10 mm off and 10 mm turned. The fields come up by 3 s. "
        "It rises to 0.3 m by 8 s, hovers until 10 s and is back on the stops by 15 s. The ground ring current that "
        "carries it is 3,589 A at 0.1 m and 5,034 A at 0.3 m.")
    r.table([
        ["flight with 1,000 kg", "outcome", "edge dips", "currents move by"],
        ["load centred", "landed at 34 mm/s", "0 mm", "10 %"],
        ["load 0.5 m off and 1 m up, weighed", "landed at 34 mm/s", "2 mm", "14 %"],
        ["the same, not weighed", "landed at 34 mm/s", "19 mm", "14 %"],
        ["weighed, 200 N sideways for 2 s", "landed at 34 mm/s", "2 mm", "23 %"],
        ["load centred, no steering", "lost at 3.6 s, on leaving the stops", "–", "–"],
    ], [0.36, 0.3, 0.14, 0.2])
    r.p("“Weighed” means that load cells in the stops give the controller the load's position to 10 % before lift-off. "
        "They are worth having: without them the edge dips 19 mm instead of 2.")
    r.figure(fig("flight.png"), "Figure 7. Height, sideways error and ground currents through the flight, and the dip "
             "under an off-centre load.", 0.95, 140)

    r.h1("9. How far to trust it")
    r.table([
        ["check", "agreement"],
        ["Energy through every radius of the coil against source, heat and load", "1e-5"],
        ["AC solution of the coil against kronspice", "8e-10"],
        ["Push between two coils against the Lorentz force round every turn", "1e-4"],
        ["Stiffness along x, y and z adding to zero (Earnshaw)", "0.5 %"],
        ["Steering: fast force table against the exact force", "0.1 %"],
        ["Steering: half the time step", "1 %"],
        ["Off-centre load against Newton's laws for the two bodies", "1e-6 N"],
    ], [0.75, 0.25])
    r.p("<b>Left out or assumed:</b>")
    r.bullets([
        "Hoses, cables, power supplies and cooling plant have no weight here. The craft's 326 kW and its water have to "
        "reach it somehow.",
        "The craft is rigid, its ring current is held constant, and its position is measured in all six directions.",
        "The frame is taken as 25 % of the metal and water, and friction on the stops as 0.3.",
        "Air drag, a swinging load, and a failed coil or supply are not modelled. With twelve separate supplies, a "
        "failure is the case to study next.",
        "The magnetic field near people and equipment has not been assessed.",
    ])
    r.h1("Run it")
    r.code("go run ./examples/flat_bifilar_exh\ngo run ./examples/flat_bifilar_exh -part flight\ngo test ./examples/flat_bifilar_exh")
    r.p("Source: N. Tesla, “Coil for Electro-Magnets,” U.S. Patent 512,340, 1894. Method, full tables and further "
        "sources are in the example's README.")
    r.build(out)


if __name__ == "__main__":
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        build(os.path.join(HERE, "..", "flat_bifilar_exh_report.pdf"), tmp)
