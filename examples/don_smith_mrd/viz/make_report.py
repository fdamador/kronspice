# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""H54 report: Don Smith's Magnetic Resonance Power System on magnetostrictive rods, as a PDF.

    python examples/don_smith_mrd/viz/make_report.py examples/don_smith_mrd/don_smith_mrd_report.pdf

Numbers come from examples/don_smith_mrd/run_output.txt; figures from viz/ (plots.py, schematic.py).
Layout from internal/pdfreport/kronreport.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def build(out):
    r = Report("examples/don_smith_mrd",
               "Don Smith's Magnetic Resonance Power System on magnetostrictive rods",
               "Terfenol-D, Samfenol, nickel and cobalt ferrite; five circuit variants with end magnets and Earth "
               "inputs, every component evolved, full energy ledger — register entry H54",
               "register entry H54")

    r.h1("Summary")
    r.p("Donald L. Smith's circuit is a one-transistor oscillator with two coils (items 2 and 9) on one rod (item 8). "
        "He states that the rod resonates as the feedback transformer, that a <i>negative</i> magnetostrictive rod "
        "should be used, and that \"negative magnetic permeability\" pumps energy from the Earth's ambient field. "
        "Hypothesis H54: the system delivers more output than it takes in. Standard prediction: output is below "
        "input and every joule comes from a declared source, the DC supply. Surplus is never credited to the Earth, "
        "magnets or neutrinos. A genetic algorithm evolves every component, the coils and the rod for Terfenol-D "
        "(+1500 ppm) and Samfenol, SmFe<sub>2</sub> (−1560 ppm), with nickel and cobalt ferrite as variant B only.")
    r.bullets([
        "<b>Variants.</b> A as drawn (emitter without DC return); B with an emitter return RE; M with NdFeB N42 end "
        "magnets (thickness evolved, also run removed); S a two-half rod with bucking magnets (also run aiding and "
        "removed); C a blocking oscillator (also run without magnets).",
        "<b>Twin:</b> collector voltage within 0.21 % (A) and 0.46 % (B) of the swing against kronspice.",
        "<b>Variant A never oscillates</b> on either rod (fitness 31.50): the emitter has no DC path.",
        "<b>No design meets driven saturation fully</b> (peak |M| ≥ 0.9 M<sub>s</sub> and swing ≥ 0.2 M<sub>s</sub>). "
        "Closest: Terfenol-D S (peak 0.751, swing 0.209; fitness 1.646, best of the run) and Terfenol-D C (0.663, "
        "0.311; 2.03). Terfenol-D M reaches 0.902 only through the magnets' bias (swing 0.003), which the criterion "
        "refuses.",
        "<b>Efficiency</b> P<sub>out</sub>/P<sub>in</sub> runs from 0.018 (Samfenol B) to 0.318 (Terfenol-D S), "
        "never above 1.",
        "<b>Rod resonance:</b> only cobalt ferrite B (f/f<sub>rod</sub> 0.996, mechanical gain 96.7) and designs at "
        "1.01–1.05 sit on it; most run far off (Terfenol-D B 1.61, S 0.19).",
        "<b>Magnets</b> do not add power over whole cycles: their window work is energy exchanged with storage "
        "(Terfenol-D S +4.91 W against −4.67 W stored). Removing them changes the DC input too.",
        "<b>Earth inputs:</b> magnetic inflow ≤ about 10<super>−3</super> W, electric ≤ about "
        "3×10<super>−10</super> W; the changes of P<sub>out</sub> (−1.8 mW to +0.26 W) are operating-point shifts "
        "that the Earth inflow cannot pay for. Nothing is credited to the Earth.",
        "<b>Ledger</b> closes to ≤ 4.5×10<super>−4</super> of the inflow in every run. Run time 1 h 55 min.",
    ])

    r.figure(os.path.join(HERE, "schematic.png"),
             "Smith's circuit with item numbers; RL is the added load and RE (dashed) the added emitter return of variant B.",
             width_frac=0.8, max_height_mm=95)

    r.h1("Model")
    r.p("The rod's B and stress follow from one potential Φ(H<sub>m</sub>, ε) = ½E(ε − λ)² − μ<sub>0</sub>"
        "(H<sub>m</sub>²/2 + M<sub>s</sub>·a·ln cosh(H<sub>m</sub>/a)), M = M<sub>s</sub> tanh(H<sub>m</sub>/a), "
        "λ = λ<sub>m</sub> tanh²(H<sub>m</sub>/a), B = −∂Φ/∂H<sub>m</sub>, σ = ∂Φ/∂ε, so dU = H<sub>m</sub>dB + σdε. "
        "Hysteresis is a play operator (work ∫(H − H<sub>m</sub>)dB), eddy currents a field κ·dB/dt "
        "(κ = t²/12ρ for laminations). The rod is open: the return path is a gap Nd·ℓ. The Earth enters by two "
        "links, each with its own ledger column: the static 50 µT as an MMF source ℓ·H<sub>E</sub> "
        "(H<sub>E</sub> = 39.8 A/m), and an elevated collector as a Norton source (open circuit E·h, short circuit "
        "J·A, fair-weather E = 130 V/m, air–earth current 2 pA/m², Rycroft et al. 2000; at most E·h·J·A/4, about "
        "10<super>−9</super> W). One free–free mode carries the mechanics. The transistor is a Gummel–Poon subset "
        "with emitter–base breakdown; electrolytic leakage is 100 s/C. Integration is fixed-step BDF2 with a "
        "Newton solve; the ledger uses trapezoid quadrature.")
    r.p("<b>Twin.</b> With the core linear and the rod clamped, the same netlist runs in kronspice: collector "
        "voltage within 0.21 % (A) and 0.46 % (B) of the swing over 2 ms, source energy within 2×10<super>−5</super>.")
    r.table([
        ["Material (declared)", "λ<sub>m</sub>", "M<sub>s</sub>", "a", "E", "Q", "k at 0.66a"],
        ["Terfenol-D", "+1500 ppm", "800 kA/m", "87 kA/m", "30 GPa", "10", "0.77"],
        ["Samfenol (SmFe<sub>2</sub>)", "−1560 ppm", "600 kA/m", "250 kA/m", "50 GPa", "10", "0.59"],
        ["Nickel", "−33 ppm", "485 kA/m", "1.5 kA/m", "200 GPa", "100", "0.46"],
        ["Cobalt ferrite", "−200 ppm", "400 kA/m", "150 kA/m", "150 GPa", "200", "0.21"],
    ], [0.26, 0.12, 0.13, 0.13, 0.12, 0.08, 0.16])
    r.p("Samfenol's a was first set equal to Terfenol-D's; the potential then gave k = 1.22, an unstable material. "
        "The study was rerun with a = 250 kA/m; a test now holds every material to k &lt; 1.")

    r.h1("Fitness")
    r.p("Weighted sum: <b>10·(Osc + Sat) + Mech + Out + 10·Σ violations</b>.")
    r.bullets([
        "<b>Osc</b>: collector AC ≥ 0.1·VCC rms, transistor conducting, steady over the last third of 40 ms.",
        "<b>Sat</b> (driven saturation, user decision 2026-12-01): peak |M| ≥ 0.9 M<sub>s</sub> <i>and</i> an "
        "oscillation swing of M ≥ 0.2 M<sub>s</sub>, counted only while oscillating. A rod held saturated by DC or "
        "a static magnet bias earns nothing.",
        "<b>Mech</b>: strain ≥ 0.1·|λ<sub>m</sub>| and ≥ Q/2 × the magnetostrictive strain.",
        "<b>Out</b> = 10/(10 + P<sub>out</sub>).",
        "<b>Constraints</b>: Vce, Ic and transistor power within ratings; electrolytic reverse ≤ 1.5 V; winding "
        "build ≤ 20 mm; P<sub>in</sub> ≤ 1000 W (raised from 100 W); ledger residual ≤ 10<super>−3</super>.",
    ])
    r.p("Population 32, 20 generations (side rods nickel and cobalt ferrite 21 and 13; variant A 16 and 6), seeded "
        "with the first run's oscillating designs scaled ×1, ×2 and ×4 in VCC. Every study is run with the Earth "
        "off, magnetic only, and magnetic plus electric.")

    r.h1("Results")
    r.h2("Evolved designs")
    r.table([
        ["Study", "VCC", "RE", "Rod (L × Ø)", "N2 / N9", "Fitness"],
        ["Terfenol-D B", "99.96 V", "6.8 Ω", "61.0 × 5.0 mm", "862 / 10", "4.773"],
        ["Samfenol B", "99.30 V", "2.4 Ω", "53.4 × 5.0 mm", "281 / 31", "6.485 (Vce 0.0118 over)"],
        ["Nickel B", "50.51 V", "200 Ω", "150.0 × 5.7 mm", "1248 / 23", "7.890 (Vce 0.368 over)"],
        ["Cobalt ferrite B", "100.00 V", "7.5 Ω", "61.0 × 5.0 mm", "1055 / 10", "7.878"],
        ["Terfenol-D M", "71.64 V", "18 Ω", "48.6 × 5.8 mm", "751 / 10", "5.788"],
        ["Samfenol M", "24.82 V", "75 Ω", "47.8 × 5.0 mm", "618 / 21", "7.208"],
        ["Terfenol-D S", "100.00 V", "4.7 Ω", "86.4 × 7.7 mm", "683 / 34", "1.646"],
        ["Samfenol S", "100.00 V", "3.9 Ω", "80.3 × 7.5 mm", "961 / 17", "5.901"],
        ["Terfenol-D C", "22.32 V", "none", "42.8 × 5.0 mm", "513 / 1368", "2.029"],
        ["Samfenol C", "4.23 V", "none", "40.0 × 10.0 mm", "195 / 97", "7.565"],
    ], [0.19, 0.11, 0.09, 0.19, 0.14, 0.28], bold_rows=(7,))
    r.p("All designs oscillate. Two violate a constraint: Samfenol B (Vce over VCEO by 0.0118) and nickel B "
        "(136.8 V across a TIP41C, over by 0.368). Variant A on both rods stays at the fitness floor 31.50, with "
        "collector AC ≤ 3.6×10<super>−5</super> V rms and collector current ≤ 4.9×10<super>−11</super> A.")

    r.h2("Driven saturation is not fully met")
    r.p("The closest is Terfenol-D S (peak 0.751 M<sub>s</sub>, swing 0.209 M<sub>s</sub>; Sat term 0.083) and "
        "Terfenol-D C (0.663, 0.311; Sat term 0.132). Terfenol-D M reaches a peak of 0.902 M<sub>s</sub>, but only "
        "by the magnets' bias: its swing is 0.003 M<sub>s</sub>. The criterion refuses this, as intended. Samfenol "
        "M and C are similar (swing ≤ 0.001 M<sub>s</sub>).")

    r.h2("Comparison")
    r.table([
        ["Study", "f [Hz]", "f<sub>rod</sub>", "|M|/M<sub>s</sub>", "ε [ppm]", "Gain", "P<sub>in</sub> [W]",
         "P<sub>out</sub> [W]", "η", "Earth J", "Resid.", "ΔP<sub>out</sub>⊕ [W]"],
        ["Terfenol-D B", "23825", "14768", "0.457", "150.5", "2.04", "313", "67.7", "0.217", "2.2e-05", "4.5e-04", "+2.57e-01"],
        ["Samfenol B", "4794", "22698", "0.171", "31.9", "1.40", "394", "7.2", "0.018", "1.0e-06", "−4.1e-07", "−1.76e-04"],
        ["Nickel B", "4278", "15802", "0.492", "3.5", "1.48", "10.7", "0.816", "0.077", "3.2e-05", "9.5e-05", "+3.13e-02"],
        ["Cobalt ferrite B", "43455", "43635", "0.392", "26.2", "96.73", "352", "70.4", "0.200", "1.3e-05", "1.0e-06", "+2.38e-02"],
        ["Terfenol-D M", "19510", "18545", "0.902", "26.2", "5.56", "37.5", "11.6", "0.310", "4.7e-07", "5.4e-06", "+2.22e-04"],
        ["Samfenol M", "25706", "25386", "0.759", "4.9", "7.54", "1.48", "0.455", "0.308", "−8.9e-10", "1.9e-05", "+1.70e-04"],
        ["Terfenol-D S", "1981", "10427", "0.751", "86.5", "1.10", "115", "36.6", "0.318", "9.7e-06", "3.4e-07", "+1.04e-01"],
        ["Samfenol S", "4328", "15095", "0.593", "33.4", "1.07", "393", "35.2", "0.090", "1.2e-05", "4.2e-07", "+3.66e-02"],
        ["Terfenol-D C", "6861", "21018", "0.663", "238.3", "1.01", "74.7", "22.1", "0.296", "5.5e-06", "−2.0e-06", "−1.82e-03"],
        ["Samfenol C", "31359", "30286", "0.701", "3.2", "7.36", "2.15", "0.232", "0.108", "2.7e-07", "9.4e-06", "−1.58e-05"],
    ], [0.14, 0.07, 0.07, 0.07, 0.06, 0.06, 0.07, 0.07, 0.06, 0.08, 0.08, 0.10])
    r.p("Gain is the mechanical gain; ΔP<sub>out</sub>⊕ is P<sub>out</sub> with the Earth inputs on minus off. "
        "Efficiency is below 1 everywhere. Only cobalt ferrite B (f/f<sub>rod</sub> 0.996) and the designs at "
        "1.013–1.052 (Terfenol-D M, Samfenol M, Samfenol C) lock to the rod mode; the rest run far off it "
        "(Terfenol-D B at 1.61, Terfenol-D S at 0.19) with mechanical gain 1.0–2.0.")
    r.figure(os.path.join(HERE, "power.png"),
             "P<sub>out</sub> against P<sub>in</sub> for every study. All points lie below the line P<sub>out</sub> = P<sub>in</sub>.")
    r.figure(os.path.join(HERE, "waveforms.png"),
             "Last 2 ms of the Terfenol-D design: node voltages, coil currents, B, M, strain and magnetostriction.")
    r.figure(os.path.join(HERE, "loops.png"),
             "B–H loops in the steady window, each on its own scale, for Terfenol-D and Samfenol in variants B, M, S "
             "and C, and the range each rod sweeps on its λ(H<sub>m</sub>) curve.")

    r.h2("Rods swapped")
    r.table([
        ["Design of", "Rod", "f", "V<sub>c</sub> rms", "|M|/M<sub>s</sub>", "ε [ppm]", "P<sub>in</sub>", "P<sub>out</sub>", "Fitness"],
        ["Terfenol-D", "Terfenol-D", "23825 Hz", "36.73 V", "0.457", "151", "313 W", "67.7 W", "4.773"],
        ["Terfenol-D", "Samfenol", "0", "20.15 V", "0.208", "0.15", "410 W", "20.4 W", "10.070"],
        ["Samfenol", "Terfenol-D", "8982 Hz", "51.90 V", "0.387", "302", "451 W", "35.9 W", "62.900"],
        ["Samfenol", "Samfenol", "4794 Hz", "23.25 V", "0.171", "31.9", "394 W", "7.2 W", "6.485"],
    ], [0.14, 0.14, 0.12, 0.1, 0.1, 0.08, 0.1, 0.1, 0.12])
    r.p("The sign of λ does not matter to the circuit, which sees B; a negative rod contracts where a positive "
        "one stretches. Smith's \"negative rod\" is a material choice, not an energy source.")

    r.h2("End magnets")
    r.table([
        ["Study", "As evolved: P<sub>in</sub> → P<sub>out</sub>", "Magnets removed", "Magnets aiding"],
        ["Terfenol-D M", "37.2 → 11.6 W", "25.5 → 8.14 W", "not run"],
        ["Samfenol M", "1.45 → 0.455 W", "1.02 → 0.218 W", "not run"],
        ["Terfenol-D S (bucking)", "110 → 36.5 W", "375 → 1.6×10<super>−10</super> W", "201 → 74.5 W"],
        ["Samfenol S (bucking)", "394 → 35.2 W", "519 → 4.5×10<super>−11</super> W", "473 → 16.4 W"],
        ["Terfenol-D C", "74.2 → 22.1 W", "78.6 → 23.6 W", "not run"],
        ["Samfenol C", "2.21 → 0.232 W", "2.13 → 0.324 W", "not run"],
    ], [0.28, 0.26, 0.26, 0.2])
    r.p("M designs lose output without magnets (and draw less DC input); S designs stop oscillating; C designs "
        "work without them. In every case the DC input changes with the magnets. The window ledger's \"end magnets "
        "(static MMF)\" term is energy exchanged with storage: Terfenol-D S +4.91 W against −4.67 W stored, "
        "Samfenol M +0.02505 against −0.02504, Terfenol-D M +0.302 against −0.279, Samfenol C −0.0576 against "
        "+0.0578. Two designs do not match one for one: Terfenol-D C (+0.519 W against −1.768 W) and Samfenol S "
        "(−0.396 W against +0.702 W), where other stores also change over the window. Over whole cycles the "
        "magnets supply no net power; the bench test measures that.")
    r.figure(os.path.join(HERE, "magnets.png"),
             "P<sub>out</sub> as evolved, with the magnets removed and (variant S) with them aiding.", width_frac=0.85)

    r.h1("Energy ledger")
    r.figure(os.path.join(HERE, "ledger.png"),
             "Where the DC input goes over the steady window, every study.")
    r.p("Terfenol-D, variant B (312.6 W window input): RE 30.9 %, coil 2 copper 30.1 %, load 21.6 %, transistor "
        "8.5 %, R4 6.1 %, eddy currents 1.4 %, rod mechanical 1.2 %, coil 9 copper 0.18 %, hysteresis 0.04 %, "
        "Earth's field 4×10<super>−7</super>, residual 4.5×10<super>−4</super>. The largest losses are RE, "
        "coil 2 copper and the transistor (Samfenol B: transistor 177 W, coil 2 105 W, RE 77 W). Every residual "
        "is ≤ 4.5×10<super>−4</super> of the inflow.")
    r.p("<b>The Earth inputs.</b> Magnetic inflow is at most about 10<super>−3</super> W and electric at most "
        "about 3×10<super>−10</super> W. ΔP<sub>out</sub> with the Earth on ranges from −1.8 mW (Terfenol-D C) to "
        "+0.26 W (Terfenol-D B): changes of the operating point of a nonlinear oscillator. Measured from the DC "
        "side the supply draw changes by comparable amounts, and the ledgers close. The ratios "
        "ΔP<sub>out</sub>/Earth inflow (2000 for Terfenol-D B, 135 for Terfenol-D S, 141 for Samfenol M, −483 for "
        "Samfenol S) show that the Earth inflow cannot pay for the change. For Terfenol-D B the change (+0.26 W) is "
        "comparable to its ledger residual (0.14 W) and smaller than its half-step change (+1.0 W, +1.49 %). The "
        "magnetic work A·ℓ·H<sub>E</sub>·ΔB is a state function, zero over a cycle. Nothing is credited to the "
        "Earth.")
    r.p("<b>Smith's negative permeability</b> would need ∮H dB &lt; 0. Every oscillating run gives ∮H dB &gt; 0 "
        "(139 J/m³ for Terfenol-D B, 624 J/m³ for Samfenol B): the core absorbs.")
    r.p("<b>Convergence at half step.</b> Most designs change by ≤ 0.3 % in P<sub>out</sub>. Two do not: "
        "Terfenol-D B (f 23,825 → 25,816 Hz, P<sub>out</sub> +1.49 %) and nickel B (f 4,278 → 3,408 Hz, "
        "P<sub>out</sub> −10.3 %, not converged).")
    r.figure(os.path.join(HERE, "ga.png"), "GA history, best fitness per generation.", width_frac=0.7)

    r.h1("Standard prediction and bench test")
    r.p("<b>Standard prediction:</b> a DC-powered, transformer-coupled oscillator. Output is below the DC input in "
        "every run, and every joule is traced to the DC supply; magnets and Earth contribute only storage exchange "
        "or shifts of the operating point. <b>Bench test:</b> build variant B or C on a Terfenol-D rod; measure the "
        "DC input (V·I averaged over whole cycles) and the load power with a power analyser after the circuit has "
        "settled; repeat with the magnets removed (variants C and M), and for variant B with the rod in a mu-metal "
        "shield and turned end for end.")
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "don_smith_mrd_report.pdf"))
