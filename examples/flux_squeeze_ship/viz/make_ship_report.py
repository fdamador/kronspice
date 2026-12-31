# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The flux squeeze ship, a separate design study, as a PDF.

    python examples/flux_squeeze_ship/viz/make_ship_report.py examples/flux_squeeze_ship/flux_squeeze_ship_report.pdf

Numbers come from run_output.txt and run_output_column.txt; figures from this folder.
Layout from internal/pdfreport/kronreport.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402

LANL = "https://sgp.fas.org/othergov/doe/lanl/docs1/00374018.pdf"
WINT = "https://arxiv.org/pdf/0902.1145"
CHEN = ("https://plasmabay.engin.umich.edu/wp-content/uploads/sites/281/2024/09/Chen-2024-Helical-Striations-and-"
        "Magnetic-Flux-Compression-in-an-Axially-Premagnetized-Gas-Puff-z-Pinch-Imploding-Onto-a-Dense-Central-"
        "Target.pdf")


def link(url, text):
    return f'<link href="{url}" color="#1f5fa8">{text}</link>'


def build(out):
    r = Report("examples/flux_squeeze_ship", "The flux squeeze ship",
               "A separate design: a spark squeezes a magnetic field and fires the Tesla coil",
               "flux squeeze ship")

    r.h1("Summary")
    r.p("A spark-driven flux squeeze can fire the ship's Tesla coil to 1.36 MV, 17 times a second, on the ship's 20 kW. "
        "It costs 15 times more energy than charging the primary directly, and it does not push the ship.")
    r.p("All of this is calculation; nothing was built or measured. The present ship's design and report are unchanged. "
        "Claude chose all the new sizes, and the primary's 4 turns.")
    r.p("A second version is recorded as a studied variant, on the last pages: a helium tube standing inside the Tesla coil, "
        "driven by 20 Marx generators in oil. It is not yet decided whether it becomes the design.")

    r.h1("The design")
    r.p("The supply charges a capacitor bank. The bank's spark squeezes a magnetic field trapped in a hydrogen tube. A "
        "pickup coil inside the tube turns the squeezed field into charge on a capacitor, and that capacitor fires into "
        "the primary. The hull, cabin, Tesla coil, globes and quartz floor stay as they are; the tube and bank are new.")
    r.figure(os.path.join(HERE, "flux_ship.png"),
             "Figure 1. The ship with the squeeze tube and its capacitor bank on the floor.", max_height_mm=97)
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

    r.h1("The circuits")
    r.p("kronspice solves the shot as three circuits, shown below with the names used in the netlists in the export "
        "folder. (a) The squeeze is drawn as Kron would draw it: two loops that share one moving part, the plasma "
        "shell. The bank's current runs round the first loop. The second loop is the shell itself, acting as a "
        "one-turn coil that holds the trapped field. The values in red change as the shell moves inward; the plasma "
        "model supplies them. (b) The pickup coil and the shell are two coaxial coils, drawn as a T. A rectifier "
        "charges the pickup's capacitor. (c) That capacitor fires through a spark gap into the 4-turn primary. The "
        "primary is coupled to each of the 20 sections of the Tesla coil's secondary.")
    r.figure(os.path.join(HERE, "flux_ship_circuit.png"),
             "Figure 2. The design's three circuits: the squeeze, the pickup and the Tesla coil.", max_height_mm=150)

    r.h2("The ship's circuit that the coil belongs to")
    r.p("Panel (c) fires the coil of the present ship. Figure 3 shows that ship's whole circuit, from the "
        "examples/tesla_ship study: a globe and a primary at each end of the coil, a change-over switch at each end, and "
        "the quartz layers under the floor. The switches choose the direction. With the top globe and the bottom primary "
        "connected, as drawn, the E×B flow goes up; with both switches moved over, it goes down.")
    r.p("The voltage, current and 20 kW printed in the figure belong to the present ship's steady 75.7 kHz drive, not to "
        "a squeeze shot. The squeeze runs use only the setting drawn here: the 4-turn primary at the foot, the globe at the "
        "top as a resistance, and the coil's foot joined straight to ground, without the quartz layers. Firing the pulses "
        "downward has not been simulated.")
    r.figure(os.path.join(HERE, "..", "..", "tesla_ship", "viz", "ship_circuit.png"),
             "Figure 3. The present ship's whole circuit, set for up (from examples/tesla_ship).", max_height_mm=165)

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
             "Figure 4. Where one shot's energy goes, and the voltage at the top of the Tesla coil.", max_height_mm=115)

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

    r.h1("Studied variant: the tube inside the Tesla coil")
    r.p("Here the squeeze tube stands on the Tesla coil's axis from the ship's top to its floor, filled with helium, and "
        "20 upright Marx generators in sealed oil stand round the core. The tube's place, the helium and the 20 generators "
        "are FDA's; the voltages, energies and can sizes are Claude's.")
    r.figure(os.path.join(HERE, "flux_ship_column.png"),
             "Figure 5. The variant with the helium tube and the 20 Marx generators.", max_height_mm=128)
    r.table([
        ["part", "value"],
        ["tube", "6.5 cm across, 5 m tall, helium at 0.5 Torr, 0.23 T to start"],
        ["each Marx generator", "20 stages of 40 kV: 800 kV, 1,080 J, 8.15 kA"],
        ["each oil can", "one Marx generator, its 20 stages as one stack inside; 20 cm across, 2 m tall, at most 55 kg of oil (1.1 t for 20)"],
        ["squeeze", "163 kA in all, 5.9 T after 0.54 µs"],
        ["energy to the pickup", "2,059 J a shot, 9.0 %"],
        ["shots on 20 kW", "0.87 a second"],
        ["globe lit", "0.79 MV at the top; 1.8 kJ up a shot, 1.6 kW on average"],
    ], [0.3, 0.7])
    r.table([
        ["change", "energy to the pickup"],
        ["one Marx generator with all the energy", "1,566 J"],
        ["hydrogen in place of helium, same mass", "2,043 J"],
        ["one of the 20 fails to fire", "1,969 J"],
        ["best single 40 kV bank, helium", "106 J"],
        ["plasma breaks up at 3:1", "133 J"],
    ], [0.62, 0.38])
    r.bullets([
        "<b>A Marx generator suits the tall tube only.</b> The tall tube needs about 800 kV. In the short tube two stages "
        "already cut the pickup's energy from 78 J to 18 J, because each stage adds its own lead inductance.",
        "<b>Helium works as well as hydrogen</b> at half the pressure, which is the same mass of gas.",
        "<b>The tube must be insulated from the coil's top.</b> Joined to it, the plasma shorts the coil. Insulated, it "
        "still lowers the coil from 75.7 to 53 kHz, and the same 78 J gives 0.94 MV in place of 1.36 MV.",
        "<b>Oil suits the generators.</b> The field at a can's top end is 22 MV/m. Oil holds about 31 MV/m for so short a "
        "pulse, plain air about 3.",
        "<b>Not modelled:</b> the cans' own effect on the coil and on the E×B flow round its foot, how closely 20 "
        "generators can fire together, and the insulation between tube and coil.",
        "<b>It does not push the ship either.</b>",
    ])

    r.h2("The Marx generators stage by stage")
    r.p("The figures above take each generator as already erected: one capacitor at 800 kV with its 20 stage leads in "
        "series. Each oil can holds one generator: its 20 stages stand inside the can as one stack. One generator was then drawn in full in kronspice: 20 stages of 67.5 nF at 40 kV, each with a 50 nH lead, "
        "10 kΩ charging and grounding chains, 15 pF from every node to the can, and 19 spark gaps of 12 mm. Gap 1 is "
        "triggered; the others break at 44 kV. It drives its share of the tube. The gaps follow the Rompe–Weizel spark "
        "law, whose constant for air is quoted as 0.5 to 1; both ends were run. The gaps' losses were then put back into "
        "the tube's own run as a resistance.")
    r.figure(os.path.join(HERE, "flux_ship_marx_can.png"),
             "Figure 6. The Marx generator inside one oil can, drawn upright as it stands, stage 1 at the bottom. "
             "Stages 4 to 18 repeat stage 3.", max_height_mm=150)
    r.figure(os.path.join(HERE, "flux_ship_marx.png"),
             "Figure 7. (a) When each gap breaks. (b) One generator's current, stage by stage and erected.",
             max_height_mm=70)
    r.table([
        ["Rompe–Weizel constant", "1", "0.5"],
        ["the generator erects in", "11.2 ns", "20.5 ns"],
        ["lost in the gaps, per generator", "136 J (12.6 %)", "180 J (16.7 %)"],
        ["peak current per generator (erected 8.3 kA)", "7.37 kA", "7.11 kA"],
        ["energy to the pickup (erected 2,059 J)", "1,792 J", "1,689 J"],
    ], [0.5, 0.25, 0.25])
    r.bullets([
        "<b>The stack erects from both ends.</b> The load pulls the top gaps over while the bottom ones break, so the "
        "middle gaps break last.",
        "<b>The gaps cost 13 to 18 % of the pickup's energy.</b> The other figures on these pages use the erected "
        "generator.",
        "The energy books close to one part in a million of the bank.",
    ])

    r.h2("Proposed: charged by the Tesla coil, fired one at a time")
    r.p("FDA proposed two changes: the Tesla coil charges the Marx generators, and the 20 generators fire one at a time "
        "in sequence. Figure 8 draws the system that way. A tap near the coil's foot is rectified onto a 40 kV charging bus, "
        "and each can charges from it through its own resistor. A sequencer triggers the cans in turn. Each can reaches the "
        "shared bus to the tube through an output gap, which has to hold off the bus voltage while that can is charging. "
        "The charging of one can is simulated below; the sequence itself is drawn, not simulated.")
    r.figure(os.path.join(HERE, "flux_ship_marx_sequence.png"),
             "Figure 8. The proposed system: the coil charges the cans, and the sequencer fires them one at a time.",
             max_height_mm=110)
    r.table([
        ["into the 5 m helium tube", "current", "compression", "energy to the pickup"],
        ["all 20 cans together, 21.6 kJ", "163 kA", "4.09", "2,059 J"],
        ["one can alone, 1,080 J", "34 kA", "1.07", "0.1 J"],
    ], [0.4, 0.17, 0.18, 0.25])
    r.bullets([
        "<b>One can on its own hardly moves the shell.</b> Fired alone, a can gives the tube 34 kA, and the shell "
        "closes by only 7 %. Each shot also costs 1,292 J to make the starting field, more than the can holds. Firing the "
        "cans one shot at a time therefore needs a smaller tube, or many cans together.",
        "<b>Shots this far apart do not add up.</b> One can's shot is over in about 1 µs, and the next can fires "
        "119 ms later (mode 1 below), about 120,000 times longer. The tube is at rest again by then, so every shot is the 34 kA one-can "
        "shot. For the shots to land inside one squeeze, a can would have to recharge in about 1 µs, which takes 1.1 GW.",
        "<b>The loop does not pay for itself.</b> The runs return at most 9 % of the bank energy per shot through the "
        "pickup. The ship's 20 kW supply has to make up the rest, so it is drawn feeding the primary.",
    ])

    r.h2("How close together the cans can fire")
    r.p("FDA asked for each can to fire as soon as it is charged. Three things set how soon that is. The run charges one "
        "can's generator from the 40 kV bus, stage by stage, with every capacitor empty, the gaps open and no load "
        "(charge.go; the 50 nH leads and 15 pF strays act on nanoseconds and are left out).")
    r.bullets([
        "<b>The resistor chains.</b> The 20 stages charge in parallel through the 10 kΩ chains, so the stack is an RC "
        "ladder. The far stage waits for the near ones, with a slowest time constant of 2·R<sub>ch</sub>·C<sub>s</sub>·(2N/π)² = 219 ms. "
        "Every stage reaches 99 % in 1.01 s. A larger isolating resistor only slows this down (1.06 s at 10 kΩ, 1.57 s at 100 kΩ). "
        "Chains of 1 kΩ charge in 101 ms and chains of 0.5 kΩ in 51 ms, but they waste more of each shot while the stack erects.",
        "<b>The supply.</b> Each shot needs 1,080 J. On the 20 kW supply that is 54 ms per can if the charging is resonant or "
        "constant-current. Charging through a resistor from a fixed 40 kV costs twice what it stores: the run draws 2,170 J to "
        "store 1,067 J, which makes it 108 ms. The pickup gives back only 0.1 J from a one-can shot.",
        "<b>Gap recovery.</b> An air gap at 1 atm recovers in milliseconds, well below either figure.",
    ])
    r.table([
        ["limit", "time per can", "note"],
        ["10 kΩ chains, all stages at 99 %", "1.01 s", "τ = 219 ms, 4.6τ"],
        ["20 kW supply, resistive charging", "108 ms", "half the drawn energy is heat"],
        ["20 kW supply, resonant charging", "54 ms", "the can alone"],
        ["the same plus the 1,292 J seed field", "119 ms", "the shortest spacing between one-can shots"],
        ["one can's shot in the tube", "≈ 1 µs", "field peak at 0.48 µs"],
    ], [0.42, 0.2, 0.38])
    r.p("A can charges in 54 ms at best. But every shot also needs the 1,292 J seed field, which the study charges to "
        "the same supply (bank plus seed field per shot), so a can fired alone costs 2,372 J. That makes the shortest "
        "spacing between one-can shots <b>119 ms</b>, 8.4 shots a second. A shorter spacing needs more supply power, "
        "since the spacing is the energy per shot divided by the power.")
    r.p("Winterberg's Super Marx (" + link(WINT, "arXiv:0902.1145") + ", 2009, §3 and Figs. 2–5) works the other way round. "
        "Many ordinary Marx generators charge large capacitors slowly; then the capacitors are switched into series and "
        "discharged together in about 10<super>−7</super> s. Fuelling's variant, which he describes, puts the ordinary "
        "Marx generators inside the capacitors, insulated by transformer oil, as the cans are here. Applied to this ship, "
        "that means charging the 20 cans in turn from the Tesla coil (54 ms each, 1.08 s for all 20) and firing them "
        "together. That is the second travelling mode below.")

    r.h2("Two travelling modes")
    r.p("FDA asked for a second travelling mode: charge the cans in turn and fire all 20 together. The hardware of "
        "Figure 8 does both; only the sequencer changes. In mode 1 it fires each trigger as soon as its can and the seed "
        "field are charged. In mode 2 it charges G1 to G20 one after another, 54 ms each, then the seed field (65 ms), "
        "then fires T1 to T20 at once. Both run on the 20 kW supply with resonant charging (charge.go, TravelModes; "
        "lit-globe figures from the same coil run as above).")
    r.figure(os.path.join(HERE, "flux_ship_modes.png"),
             "Figure 9. The two modes over 2.4 s. Stems: tube current of each shot. Grey: energy drawn from the supply "
             "since the last shot.", max_height_mm=120)
    r.table([
        ["on 20 kW", "mode 1: each can alone", "mode 2: in turn, then together"],
        ["energy per shot (bank + seed field)", "2,372 J", "22,892 J"],
        ["time between shots", "119 ms", "1.145 s"],
        ["shots per second", "8.4", "0.87"],
        ["tube current, compression", "34 kA, 1.07", "163 kA, 4.09"],
        ["energy to the pickup a shot", "0.075 J", "2,059 J"],
        ["average power up through the lit globe", "0.55 W", "1.57 kW"],
    ], [0.4, 0.27, 0.33])
    r.bullets([
        "<b>Mode 2 is the one that works.</b> It moves about 2,800 times more power up through the globe than mode 1. "
        "In mode 1 each shot pays the full seed field to squeeze the shell by only 7 %, so nearly all of the supply's "
        "power goes into the seed field and the gas.",
        "<b>Mode 1 is a low-power standby.</b> It keeps every can cycling and checks each generator on its own, but it "
        "does not move energy.",
        "<b>Mode 2 is the variant's existing shot,</b> now with its charging cycle counted: 0.87 shots a second, the rate "
        "the rest of this section already uses.",
    ])

    r.h1("Sources and running it again")
    r.bullets([
        "C. M. Fowler, R. S. Caird, W. B. Garn, " + link(LANL, "An Introduction to Explosive Magnetic Flux Compression "
        "Generators") + ", LA-5890-MS, Los Alamos, 1975. Only its flux and energy physics is used.",
        link(CHEN, "Chen et al., 2024") + ", magnetic flux compression in a gas-puff pinch on the MAIZE machine.",
        "F. Winterberg, " + link(WINT, "Comparison of the recently proposed Super Marx generator approach to thermonuclear "
        "ignition with the DT laser fusion-fission hybrid concept by the Lawrence Livermore National Laboratory") +
        ", arXiv:0902.1145, 2009 (copy in reference/0902.1145v1.pdf): Marx generators charging a second-stage Marx, and "
        "Fuelling's Marx generators inside oil-insulated capacitors.",
        "Full output: run_output.txt in this folder. Variant: run_output_column.txt. The plasma model is described in examples/plasma_flux/README.md.",
    ])
    r.code("go run ./examples/flux_squeeze_ship\ngo run ./examples/flux_squeeze_ship -column\n"
           "python examples/flux_squeeze_ship/viz/plot_schematics.py\n"
           "python examples/flux_squeeze_ship/viz/plot_marx_can.py\n"
           "python examples/flux_squeeze_ship/viz/plot_marx_sequence.py\n"
           "go run ./examples/flux_squeeze_ship -marxdata examples/flux_squeeze_ship/viz/data\n"
           "python examples/flux_squeeze_ship/viz/plot_marx.py\n"
           "python examples/flux_squeeze_ship/viz/plot_modes.py")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "flux_squeeze_ship_report.pdf"))
