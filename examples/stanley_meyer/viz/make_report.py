# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""PDF report for examples/stanley_meyer (H53, Meyer's water fuel cell, Phase 1 and the expansion).

python3 examples/stanley_meyer/viz/plot_meyer.py
python3 examples/stanley_meyer/viz/make_report.py examples/stanley_meyer/stanley_meyer_report.pdf

Numbers come from the run_output.txt of each folder and the CSVs in their data/ folders.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report, esc  # noqa: E402,F401


def fig(name):
    return os.path.join(HERE, name)


def build(out):
    r = Report("examples/stanley_meyer", "Stanley Meyer's water fuel cell",
               "Phase 1 of the patents (US 4,936,961; US 4,798,661; US 5,149,407; WO 92/07861) and an "
               "expansion analysis, each beside Faraday's law", "CLAUDE.md §1, H53",
               "full runs; the NSGA-II search 24 × 12, seed fixed")

    r.h1("Summary")
    r.p("Stanley A. Meyer patented a water fuel cell: concentric stainless tubes in water, driven by unipolar pulses "
        "through a step-up toroid, two chokes and a diode. He said it split water with high voltage and low current at "
        "a fraction of the energy electrolysis needs. The cell is modelled here as a capacitor whose dielectric includes "
        "the water, bare or painted, with double-layer and water varactors. Every run reports gas per joule against "
        "Faraday's ceiling, 0.1176 L/kJ at 1.481 V per electron (no heat from outside).")
    r.bullets([
        "<b>Patent drive</b> (26 V, 10 kHz): bare cells make 0.004–0.006 L/kJ, 3–5 % of the ceiling. Painted cells "
        "make no gas.",
        "<b>High voltage, low current</b>: gas per joule falls as the voltage rises. The best point in the sweep is 9 % "
        "of the ceiling, at 13 V with no limiter.",
        "<b>Resonance</b>: the VIC's voltage is bounded by Q and the diode. The generator current is not least at the "
        "voltage peak. No frequency from 1 kHz to 1 MHz raises gas per joule above a fifth of the ceiling.",
        "<b>Molecule and cavitation</b>: the cell field stretches the O–H bond by 3×10<super>−14</super> of its energy; "
        "electrostriction reaches 2.5×10<super>−8</super> of the cavitation threshold.",
        "<b>Genetic search</b>: the best design reaches 0.85 of the ceiling, at 5.8 V. Evolution leaves high voltage.",
        "<b>Expansion</b>: electrode catalysts bring DC to 1.596 V per electron (0.93 of the ceiling). No drive circuit "
        "beats DC at equal gas; an inductor comes within 0.5 %; pulses cost 6–70× more; Meyer's diode 1.4–1.6×.",
        "<b>Varactor at its strongest bias, pumped at 2f</b>: +1.9 % gain on a signal for 139 W of pump in Meyer's tank, "
        "exactly as 1/(1 − mQ/2) predicts; threshold needs a 166 % capacitance swing or chokes under 0.041 Ω.",
        "<b>Every run is below the ceiling</b>, and every joule is in a named element of the ledger.",
    ])
    r.p("Status of H53: <b>bounded</b>. Bench test that would move it: gas volume and true input power over whole "
        "cycles, with the cell's V and I beside a 1.229 V floor.")

    r.h1("The model (common/)")
    r.bullets([
        "<b>Bare electrodes</b>: the water (C ∥ R) in series with two double layers, each a capacitance in parallel "
        "with the electrolysis path (reversible 1.229 V on the chemical channel, plus Tafel kinetics).",
        "<b>Insulating paint</b>: the coat (C ∥ R) in series with the water. No electrolysis without pinholes.",
        "<b>Aluminium anodic oxide</b>: the repo's water-cell varactor, the same cell with different plates.",
        "<b>Varactors</b>: Gouy–Chapman–Stern double layer, Booth dielectric saturation of the water.",
        "<b>Gas</b>: Faraday's law from the electrolysis current alone; V/e = input power / Faradaic current.",
    ])

    r.h1("US 4,936,961 — the fuel-gas cell")
    r.table([
        ["Part", "Question", "Result"],
        ["1", "Cell as a capacitor", "water C ≈ 2 nF; ε/σ from 126 µs (ultrapure) to 14 ns (tap); epoxy gives 0.86 nF"],
        ["2", "Patent drive 26 V, 10 kHz", "bare 0.004–0.006 L/kJ (31–47 V/e); painted and oxide cells: no gas"],
        ["3", "Voltage × limiter sweep", "falls with V and with Rlim; best 0.0931 of the ceiling at 13 V, 0 Ω, tap"],
        ["4", "Frequency 1–100 kHz", "flat 5–50 kHz; no frequency raises the yield"],
        ["5", "Hold behind the diode", "the water empties the field in ε/σ; coats hold charge but make no gas"],
        ["6", "Kron's H2O network", "bend 4.8×10<super>13</super> Hz; 1.7×10<super>−12</super> Å per V/m; 3×10<super>−14</super> of the bond"],
        ["7", "Cavitation", "electrostriction ≤ 0.76 Pa; Rmax/R0 ≤ 1.0002 (inertial needs 2)"],
        ["8", "NSGA-II", "best 0.85 of the ceiling at 5.8 V, 18 kHz; 167–190 V designs 0.3–0.8 %"],
    ], [0.07, 0.28, 0.65])
    r.figure(fig("hvlc.png"), "Figure 1. Gas per joule over the Faraday ceiling against drive amplitude, for each "
             "series limiter, in distilled and tap water. Higher voltage and more limiting both lower the yield.")
    r.figure(fig("front.png"), "Figure 2. The NSGA-II front: gas per joule over the ceiling against the cell's peak "
             "voltage. The designs above 0.2 of the ceiling run below 7 V.", width_frac=0.65)

    r.h1("US 4,798,661 — voltage control")
    r.p("Amplitude, pulse rate, duty and plate spacing each act only through the Faradaic current: always 0.6272 L "
        "per A·h. The 1 kΩ current restriction takes 72–94 % of the input in tap water. A wider gap gives less gas in "
        "distilled water, as the patent says. Best point 0.0174 L/kJ (15 % of the ceiling), at 90 % duty in tap water.")

    r.h1("US 5,149,407 — step charging, gating, thermal release")
    r.bullets([
        "<b>Step charging</b>: the coated cell peaks at 143 V on the first pulse and settles to about 78 V in 6 pulses: "
        "resonant charging, about twice the step, then held by the diode.",
        "<b>Gating</b> throttles the gas (5.7 mA → 1.2 mA at 1 pulse in 20); gas per joule stays 1–4 % of the ceiling.",
        "<b>Thermal release</b>: the whole loop's COP ≤ 1 for every laser fraction and efficiency; exactly 1 for an "
        "ideal cell and a lossless laser.",
    ])

    r.h1("WO 92/07861 — control and driver circuits")
    r.p("The voltage intensifier circuit (12 V primary, 30:1 toroid, diode, chokes) on the application's 3 in cell, "
        "scanned 1 kHz – 1 MHz, with a phase-locked loop done as a hill climb on the cell voltage.")
    r.bullets([
        "Coated cell: 260–430 V across the scan; the 613 V peak at 1 kHz is the drive's coupling tank (848 Hz), where "
        "the PLL locks (813 Hz). Generator current is least at 10 kHz (42 mA), at an ordinary 273 V.",
        "Bare cell: the voltage peak at 5.6 kHz draws the most current (2.4 A rms). Best gas per joule 0.025 L/kJ "
        "(21 %) at 133 kHz.",
        "Gating: 0.0021 → 0.0069 L/kJ as the gate closes; the double layers keep electrolysing in the off-time.",
    ])
    r.figure(fig("scan.png"), "Figure 3. VIC scan: cell peak voltage and generator rms current against drive "
             "frequency, coated cell in distilled water and bare cell in tap water.")

    r.h1("Expansion analysis (user ideas, kept apart)")
    r.p("This part merges the user's further ideas: circuits that act like a catalyst, the varactor example, and the "
        "sonoluminescence work. It is not part of the patent evaluation.")
    r.h2("E1. Circuits as catalysts")
    r.p("Electrode catalysts lower the overpotential (Butler–Volmer, declared η10 from McCrory 2013/2015). Each drive "
        "circuit is run at the same Faradaic current; the figure of merit is volts per electron at equal gas.")
    r.table([
        ["Drive", "KOH, stainless", "KOH, Pt/IrO2", "tap, stainless", "tap, Pt/IrO2"],
        ["A. DC", "2.185", "1.596", "2.273", "1.794"],
        ["B. pulses 50 %", "58.6", "30.6", "20.2", "13.0"],
        ["C. pulses 10 %", "95.6", "46.6", "160", "100"],
        ["D. shaped pulses", "30.9", "16.3", "15.6", "10.1"],
        ["E. pulses + diode", "3.02", "2.44", "3.42", "2.93"],
        ["F. inductor (buck)", "2.192", "1.602", "2.276", "1.798"],
    ], [0.28, 0.18, 0.18, 0.18, 0.18], bold_rows=(1,))
    r.figure(fig("catalysts.png"), "Figure 4. Volts per electron at equal gas for each drive circuit, electrode and "
             "water (1.229 V solid, 1.481 V dashed). Nothing goes below DC.")
    r.bullets([
        "A circuit cannot lower the reversible voltage or the kinetics; only the electrode can. The best circuit holds "
        "the current steady (the inductor), and so matches DC.",
        "Bubbles: in the declared coverage model pulsing never beats DC; ultrasound costs 4.05 W to save 0.034 W.",
    ])
    r.h2("E2. The aluminium-oxide varactor with Meyer's chokes")
    r.p("In KOH the oxide cell's resonance runs 3.0–19.6 kHz as the forming voltage rises and follows "
        "1/2π√(L·C<sub>film</sub>). In distilled water the water's resistance hides the film. No cell capacitance "
        "swings enough to reach the parametric threshold m > 2/Q.")
    r.figure(fig("tuning.png"), "Figure 5. Resonance of the Al-oxide cell with Meyer's chokes against forming voltage.",
             width_frac=0.65)
    r.h2("E2c. The varactor at its strongest bias, pumped at 2f0")
    r.p("The oxide's C is linear in V: dC/dV = 2.5×10<super>−10</super> F/V at every bias, so the largest swing is the "
        "whole film about V<sub>form</sub>/2, m ≤ κ/(2 + κ) ≈ 0.01. The bare double layer swings strongly (m up to 0.93 in "
        "distilled water) but sits in an overdamped tank (Q ≤ 0.28). The film was biased at 70 V and pumped at 2f0 through "
        "Meyer's chokes in kronspice, with a signal at f0 at eight phases and the full ledger.")
    r.table([
        ["Case", "Q", "mQ/2", "Gain best / worst", "Theory 1/(1 ∓ mQ/2)"],
        ["Meyer's chokes, KOH", "4.41", "0.017", "1.0175 / 0.9831", "1.0178 / 0.9828"],
        ["Meyer's chokes, distilled", "0.003", "1.5×10<super>−6</super>", "1.001 / 1.000", "1.000 / 1.000"],
        ["low-loss chokes, KOH", "99.7", "0.39", "1.636 / 0.718", "1.651 / 0.717"],
        ["low-loss chokes, KOH", "395", "1.56", "grows 0.00419 / period", "Mathieu 0.00448"],
    ], [0.30, 0.10, 0.14, 0.23, 0.23])
    r.bullets([
        "In KOH the pump spends 137 W, almost all as heat, to raise a 0.42 W signal by 1.8 %. Meyer's tank needs "
        "m > 0.45, which means κ = 1.66 against the 2 % declared.",
        "Chokes with under 0.041 Ω in the whole loop cross the threshold, and the tank oscillates on its own. Every joule "
        "comes from the pump: the varactor gives at f0 what it takes at 2f0 (Manley–Rowe, to 10<super>−5</super>).",
        "The control tanks match the formulas (gain within 1 %, growth within 7 % of Mathieu's first-order rate), so the "
        "null in Meyer's tank is physics, not the engine. Engine limits found, none of which makes gain: backward Euler, "
        "which fakes gain at both phases; UIC, which fails on series capacitors; and the PWL-only nonlinear capacitor "
        "(about 40× the step cap, 3–9×10<super>−4</super> spurious loss), now fixed.",
        "The fix: a smooth charge law (monotone cubic Hermite through the same points, netlist Q=pchip(…)), whose "
        "capacitance is continuous. It works on any rising law, however nonlinear (tested on q = Q0·sinh(v/V0) over a "
        "capacitance range of 22,000 and on a saturating core). On Meyer's tank it takes 250 steps per period instead of "
        "8,700, its spurious loss is 1.4×10<super>−6</super> of the film's VA and falls with the square of the step, "
        "and 40, 200 or 2000 points give the same gain to four figures. The table above uses it.",
    ])
    r.h2("E3. Sonoluminescence with an ultrasonic device")
    r.p("The rig is one kronspice netlist across three energy domains joined by gyrators (the chain of "
        "examples/acoustic_drive): a 50 Ω generator, a tuning inductor, a piezo ring (4 nF, 0.6 N/V, 4 g), a 3 cm "
        "water flask whose breathing mode rings at 25 kHz, and the argon bubble of examples/bubble_collapse "
        "(R0 4.5 µm) at the centre as its fundamental admittance.")
    r.table([
        ["Quantity", "Value"],
        ["Flask mode / loaded peak", "25.03 / 25.024 kHz"],
        ["Pressure per generator volt", "68.46 kPa/V"],
        ["Generator setting for 1.3 atm", "1.924 V, 26.54 mW"],
        ["Into the bubble", "0.358 mW (1.35 %)"],
        ["Flask mode (sound absorbed)", "6.96 mW (26.2 %)"],
        ["Generator's own 50 Ω", "19.0 mW (71.7 %)"],
        ["Switch-on (transient)", "τ 5.3 ms; 1.298 atm, bubble 356.7 µW after 1000 cycles"],
        ["Ledger", "AC residual 0; transient 1e-5 of the energy in"],
    ], [0.40, 0.60])
    r.p("Bench: hydrophone at the centre for 1.3 atm, photomultiplier for the flash, power meter on the generator; "
        "the same rig runs in D<sub>2</sub>O at 23.4 kHz. The bubble's own cycle (collapse to 15,000 K and the flash) "
        "is in examples/bubble_collapse. The Meyer cell's water itself rings at 472.9 kHz across its 1/16 in gap and "
        "7.389 kHz along its length (rigid walls): the frequencies for a transducer clamped to the cell, the gap mode "
        "in the range used for multibubble sonochemistry.")
    r.p("The same bubble from the cell's own electric field (electrostriction): 1.3 atm takes 2.25×10<super>7</super> "
        "V/m in the water, above water's pulsed breakdown at that pulse length (4.97×10<super>6</super> V/m), so the "
        "gap sparks first; the ultrasonic device is the drive that reaches the window.")
    r.figure(fig("tube_setup.png"), "Figure 6. Test setup with Meyer's concentric tubes (Example I): Langevin "
             "piezo stack under the cell, tuning inductor for 473 kHz, hydrophone in the annulus, photomultiplier "
             "through a quartz window. The water rings at 472.9 kHz across the 1/16 in gap and 7.39 kHz along the "
             "4 in column. Not to scale.")
    r.figure(fig("tube_array.png"), "Figure 7. Several tube pairs in one vessel: seven Example I pairs stand on "
             "insulating feet in one water bath, driven by three Langevin stacks in parallel under the floor (tuning "
             "inductor 9.4 µH for 3 × 4 nF). Every annulus has the same 1/16 in gap, so all share the 472.9 kHz gap "
             "mode. Not to scale.")

    r.h2("E5. Meyer's coils wound bifilar")
    r.p("Meyer later wound his output coil bifilar with its ends connected. Fig. 1 was run at Example I (26 V, 10 kHz) "
        "with the output coil wound three ways (plain; bifilar with the strands in series, Tesla's 512,340; bifilar with "
        "both ends joined, the strands in parallel) and the chokes L1, L2 either separate or wound as one bifilar pair "
        "on one former, aiding or bucking. Strand coupling 0.98 and the enamel's εr 2.0 are declared; the drawings are "
        "Figure 12. Bare cell in tap water:")
    r.table([
        ["Output coil", "Chokes", "Cell peak [V]", "Electrolysis [A]", "Input [W]", "Gas [L/kJ]", "Of ceiling"],
        ["plain", "separate", "7.66", "0.347", "10.81", "0.00560", "4.8 %"],
        ["plain", "aiding", "7.69", "0.352", "11.01", "0.00556", "4.7 %"],
        ["plain", "bucking", "7.97", "0.371", "12.54", "0.00515", "4.4 %"],
        ["series (Tesla)", "separate", "7.81", "0.350", "10.96", "0.00557", "4.7 %"],
        ["series (Tesla)", "aiding", "7.83", "0.353", "11.12", "0.00553", "4.7 %"],
        ["series (Tesla)", "bucking", "7.96", "0.371", "12.53", "0.00516", "4.4 %"],
        ["ends joined", "separate", "9.62", "0.466", "12.98", "0.00625", "5.3 %"],
        ["ends joined", "aiding", "9.61", "0.463", "12.86", "0.00627", "5.3 %"],
        ["ends joined", "bucking", "10.27", "0.519", "16.15", "0.00560", "4.8 %"],
    ], [0.17, 0.12, 0.13, 0.16, 0.12, 0.15, 0.15], bold_rows=(7,))
    r.bullets([
        "<b>Output coil with its ends joined</b> halves the winding's resistance (25.9 → 13.0 Ω) at the same turns, and "
        "carries the most current: electrolysis 0.347 → 0.466 A (+34 %), gas per kilojoule +12 %. With the chokes "
        "bucking as well it reaches 0.519 A.",
        "<b>Tesla's series bifilar</b> adds 0.43 nF across the output coil, resonating with it at 43 kHz, above the "
        "10 kHz drive: within 1 % of plain.",
        "<b>Chokes as one bifilar pair</b>: aiding keeps the loop inductance (204 µH against 189 µH separate) and the "
        "result; bucking cancels it (2.1 µH), so the current rises 7 % and gas per joule falls 8 %.",
        "<b>Painted cell, distilled water</b>: no gas in any winding; aiding chokes raise the cell's peak from 88 V to "
        "128–130 V.",
        "Every run's books close to 1.6×10<super>−3</super> or better.",
    ])

    r.h1("Circuit diagrams")
    r.p("The circuits as simulated, drawn from the netlists in export/ and the Go builders. Values are the declared ones "
        "used in the runs.")
    r.figure(fig("circuit_fig1.png"), "Figure 8. US 4,936,961 Fig. 1 as simulated: pulse source, step-up transformer, "
             "chokes L1 and L2, blocking diode and the coated cell; inset, the bare cell with its double layer and "
             "Faraday element.")
    r.figure(fig("circuit_drives.png"), "Figure 9. Expansion E1: three of the drive circuits (DC, pulses with a "
             "blocking diode, synchronous buck) into the same bare cell.")
    r.figure(fig("circuit_pump.png"), "Figure 10. Expansion E2c: the Al-oxide cell biased at V_form/2 and pumped at "
             "2f0 through Meyer's chokes, signal at f0.", width_frac=0.85)
    r.figure(fig("circuit_ultrasonic.png"), "Figure 11. Expansion E3a: the ultrasonic device as one netlist across "
             "the electrical, mechanical and acoustic domains, with the sonoluminescing bubble as the load.")
    r.figure(fig("circuit_bifilar.png"), "Figure 12. Expansion E5: the output coil plain, bifilar in series and "
             "bifilar with both ends joined; the chokes as one bifilar pair, aiding and bucking, with the "
             "strand-to-strand capacitance (dashed).")

    r.h1("Engine issue found and fixed")
    r.p("Runs stalled with \"timestep too small\" where 0.97 or 1.03 of the step ran. The stall was at a knot of the "
        "cell's piecewise-linear charge law, not at a pulse corner: a step cut to land on the knot ended about "
        "5×10⁻¹³ s short of it when another element proposed a slightly shorter step, and Newton cycled across the "
        "kink on the sliver step that followed. analysis.Tran now splits a remaining distance shorter than a tenth "
        "of a step into two equal steps (2026-12-01). Every such stall is gone and values moved by about 0.1 %. What "
        "remains is ordinary stiffness at the diode's turn-off; common.Run.Measure retries with 50 Newton "
        "iterations per step, other steps, then backward Euler, and marks the result.")

    r.h1("How to run")
    r.code("go run ./examples/stanley_meyer/us4936961_fuel_gas [-quick] [-evolve]\n"
           "go run ./examples/stanley_meyer/us4798661_voltage_control [-quick]\n"
           "go run ./examples/stanley_meyer/us5149407_enhanced_release [-quick]\n"
           "go run ./examples/stanley_meyer/wo9207861_driver_circuits [-quick]\n"
           "go run ./examples/stanley_meyer/expansion [-quick]\n"
           "go test ./examples/stanley_meyer/...")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "stanley_meyer_report.pdf"))
