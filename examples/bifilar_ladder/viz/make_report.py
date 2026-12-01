# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""PDF report for examples/bifilar_ladder (Tesla bifilar coil as a per-turn ladder).

go run ./examples/bifilar_ladder -out examples/bifilar_ladder/viz
python3 examples/bifilar_ladder/viz/plot_response.py
python3 examples/bifilar_ladder/viz/plot_db.py
python3 examples/bifilar_ladder/viz/plot_mutual.py
python3 examples/bifilar_ladder/viz/make_report.py examples/bifilar_ladder/bifilar_ladder_report.pdf

Numbers are from run_output.txt and viz/angle_sweep.csv, viz/k_vs_separation.csv.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def fig(name):
    return os.path.join(HERE, name)


def build(out):
    sweep = {int(x["angle_deg"]): x for x in csv.DictReader(open(fig("angle_sweep.csv")))}
    r = Report("examples/bifilar_ladder", "The Tesla bifilar coil as a per-turn ladder",
               "Each turn its own inductor, coupled to every other turn; from tube through cone to flat spiral — "
               "CLAUDE.md §3e", "CLAUDE.md §3e",
               "10 + 10 turns, 1 mm copper, 1.4 mm pitch, first turn r = 2.5 cm")

    r.h1("Summary")
    r.bullets([
        "<b>The model.</b> Each strand of the bifilar is 10 series inductors, one per turn, with a capacitor to ground at "
        "every node and a capacitor between neighbouring turns of the two strands. This is Kron's Schrödinger network "
        "(1945, Fig. 3) without its shunt inductor. Every pair of the 20 turns is coupled by its own mutual inductance "
        "(190 K elements), so a turn couples most strongly to its neighbour and less to turns 2, 3, 4 … positions away.",
        "<b>One angle sets the shape.</b> The wire positions lie a pitch apart along a cone whose surface makes angle α "
        "with the axis: α = 0° is a tube, 45° a cone, 90° a flat spiral. Every L, M and C follows from the positions.",
        "<b>Mutual inductance from tube to flat spiral.</b> Neighbour coupling barely changes (k = 0.743 tube, 0.767 flat, "
        "middle of the coil), but distant turns couple much more in flatter coils: turns 10 apart go from k = 0.199 to "
        "0.281 (+41 %). The coil's terminal inductance rises from 19.0 µH to 36.3 µH (+91 %), partly because the wire is "
        "53 % longer (the turns grow outward).",
        "<b>Resonance.</b> The bifilar's first resonance across its terminals is 4.42 MHz as a tube, 2.97 MHz at 45°, "
        "2.58 MHz flat, 6–9× below the ordinary winding on the same wire positions. This drop is the capacitance between "
        "strands, which carry half the coil voltage between neighbouring turns (Tesla, US 512,340).",
        "<b>Checks.</b> The tube's inductance is within 2.5 % of Nagaoka's solenoid formula (round-wire correction). The "
        "ordinary tube resonates at 29.2 MHz against 23.0 MHz from Medhurst's measured self-capacitance, 27 % high, "
        "because the ladder has capacitance only between neighbouring turns. No published measurement of this bifilar is "
        "known; a bench impedance sweep is the check.",
    ])

    r.page_break()
    r.h1("The circuit")
    r.figure(fig("bifilar_ladder_10turn.png"),
             "Figure 1. Ten-turn Tesla bifilar as a per-turn ladder. Strand A (a0 → a10) is joined at J to strand B "
             "(b0 → b10), both wound the same way. Black capacitors go to ground; blue ones join neighbouring turns of the "
             "two strands, whose turns alternate along the winding, hence the zigzag. Not drawn: a mutual inductance between "
             "every pair of the 20 turn inductors, and each turn's wire resistance.")
    r.table([
        ["element", "value", "source"],
        ["turn self-inductance", "L = μ<sub>0</sub>R(ln(8R/r<sub>w</sub>) − 2)", "Grover 1946, round wire, high frequency"],
        ["mutual, every pair", "M = μ<sub>0</sub>√(ab)·[(2/k − k)K(k) − (2/k)E(k)], k² = 4ab/((a+b)² + d²)",
         "Maxwell, Treatise art. 701 (em.MutualCircles)"],
        ["coupling factor", "k<sub>ij</sub> = M<sub>ij</sub>/√(L<sub>i</sub>L<sub>j</sub>)", "one K element per pair"],
        ["neighbouring wires", "π·ε<sub>0</sub>ε<sub>r</sub>·π(R<sub>1</sub>+R<sub>2</sub>)/acosh(p/2r<sub>w</sub>), half to each end-node pair",
         "two-wire formula, as pulsed_bifilar"],
        ["to ground", "tube: grounded can at 2R; cone, spiral: plane 5 cm below the base (sheet estimate)", "as pulsed_bifilar"],
        ["wire", "R<sub>dc</sub>·max(1, d/4δ) per turn at each frequency", "Terman 1943"],
    ], [0.2, 0.5, 0.3])
    r.p("In the formulas a, b are the radii of the two turns, d their axial distance, K and E the complete elliptic "
        "integrals. Two limits are handy by hand: for neighbours (d ≪ a), M ≈ μ<sub>0</sub>a(ln(8a/d) − 2); far apart "
        "(d ≫ a), M ≈ μ<sub>0</sub>πa²b²/(2d³). Declared: enamel ε<sub>r</sub> = 3, wire radius 0.5 mm, pitch 1.4 mm.")

    r.h1("Mutual inductance from tube to flat spiral")
    r.figure(fig("geometry_rz.png"), "Figure 2. The 20 wire positions for cone angles 0° (tube) to 90° (flat spiral). "
             "The first turn is fixed at r = 25 mm; each later position is 1.4 mm further along the surface.", 0.62)
    r.figure(fig("k_vs_separation.png"),
             "Figure 3. Coupling between one turn and the turns 1, 2, 3 … positions away. Left: from the first turn. "
             "Right: from the middle of the coil outward. The nearest neighbour is about 0.74–0.77 at every angle; the "
             "farther turns couple more as the coil flattens.")
    r.table([
        ["turns apart (from the middle)", "tube 0°", "cone 45°", "flat 90°"],
        ["1", "0.743", "0.762", "0.767"],
        ["2", "0.571", "0.603", "0.613"],
        ["5", "0.350", "0.401", "0.416"],
        ["10", "0.199", "0.262", "0.281"],
        ["19 (from the first turn)", "0.090", "0.124", "0.135"],
    ], [0.4, 0.2, 0.2, 0.2], bold_rows=(0,))
    r.p("Why: in a tube a turn's distant neighbours lie straight along the axis, where the field of a loop falls as 1/d³. "
        "In a flat spiral they lie in the same plane, inside or outside the loop, where a larger loop encloses much of the "
        "smaller one's flux; so the coupling falls off more slowly with separation.")
    r.figure(fig("kmatrix_bifilar.png"),
             "Figure 4. k for every pair of turns of the bifilar, in wire order (strand A, then B). The bright off-diagonal "
             "bands in the A–B blocks are turn A<sub>k</sub> next to B<sub>k</sub> and B<sub>k−1</sub>: the two strands "
             "interleave, so each turn's strongest partners belong to the other strand.")
    r.figure(fig("angle_sweep.png"),
             "Figure 5. Against cone angle: terminal inductance, mean coupling (neighbours and all pairs), and the first "
             "resonance across the terminals for the bifilar and the ordinary winding. In this sweep every angle, 0° "
             "included, faces the same ground plane, so the curves are continuous; the tube in its can (other sections) "
             "has the ordinary winding at 29.2 MHz instead of 42.2 MHz, the bifilar unchanged at 4.42 MHz.")
    rows = [["angle", "L (µH)", "mean k, neighbours", "mean k, all pairs", "f1 bifilar (MHz)", "f1 ordinary (MHz)"]]
    for a in (0, 15, 30, 45, 60, 75, 90):
        x = sweep[a]
        rows.append([f"{a}°", f"{float(x['L_uH']):.2f}", f"{float(x['k_nn_mean']):.3f}", f"{float(x['k_all_mean']):.3f}",
                     f"{float(x['f1_bifilar_MHz']):.2f}", f"{float(x['f1_ordinary_MHz']):.1f}"])
    r.table(rows, [0.1, 0.14, 0.19, 0.19, 0.19, 0.19], bold_rows=(0,))

    r.page_break()
    r.h1("Frequency response")
    r.figure(fig("frequency_response.png"),
             "Figure 6. Left: |Z| across the coil terminals (base grounded, top driven). Right: top-terminal voltage per "
             "volt at the base, top open. Blue Tesla bifilar, orange ordinary winding on the same positions.")
    r.figure(fig("gain_db.png"),
             "Figure 7. The top-terminal gain in dB. Ordinary winding: +40.4 dB at 29.2 MHz (tube), +30.6 dB at 25.1 MHz "
             "(cone), +38.1 dB at 20.4 MHz (flat). The bifilar's first resonance shows only +14.2, +3.2 and +2.5 dB at the "
             "top: most of that mode's voltage is between the two strands rather than from the top to ground.")

    r.h1("Checks against published values")
    r.bullets([
        "<b>Inductance (passes).</b> Tube ΣL<sub>ij</sub> = 19.01 µH, Nagaoka's current sheet 19.49 µH: −2.5 %, the "
        "expected round-wire correction. |Z| at 10 kHz equals |R + jωΣL| (TestLowFrequencyInductance).",
        "<b>Self-resonance of the ordinary tube (27 % high).</b> Medhurst's measured self-capacitance (Wireless Engineer "
        "24, 1947; fit in Knight 2016 §5) gives 2.52 pF and 23.0 MHz; the ladder gives 29.2 MHz. Knight (2016, §6, §13) "
        "shows that a single-layer coil's self-capacitance comes mainly from the field between distant turns and outside "
        "the coil, which the ladder's neighbour-only capacitors leave out.",
        "<b>Bifilar.</b> No published measurement of this geometry is known. The 6–9× drop of the first resonance agrees in "
        "kind with examples/pulsed_bifilar on 400 turns. A bench impedance sweep of a wound coil is the check.",
        "<b>Validity.</b> Each turn is under λ/10 up to 191 MHz (tube) and 92 MHz (flat spiral); sweeps stop there.",
    ])

    r.h1("Next steps")
    r.bullets([
        "Fill the full turn-to-turn capacitance matrix (every pair, not only neighbours, plus the outside field) from an "
        "axisymmetric field solve, and re-check the ordinary tube against Medhurst.",
        "Show the bifilar's first mode where its voltage is: the junction J and the strand-to-strand voltage.",
        "Measure a wound 10 + 10 coil (tube, cone, flat) with an impedance sweep and import the data.",
    ])
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "bifilar_ladder_report.pdf"))
