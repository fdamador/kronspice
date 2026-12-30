# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The higgs_field paper as a PDF.

    python examples/higgs_field/viz/plots.py
    python examples/higgs_field/viz/make_report.py examples/higgs_field/higgs_field_report.pdf

Numbers come from examples/higgs_field/run_output.txt; the figures are plots.py's.
Layout from internal/pdfreport/kronreport.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def fig(name):
    return os.path.join(HERE, name + ".png")


def build(out):
    r = Report("examples/higgs_field", "The Higgs field as a circuit",
               "A review of a two-minute video, rebuilt and measured in kronspice", "CLAUDE.md §3a.1",
               "standard physics; no hypothesis tested")

    r.h1("Summary")
    r.p("PiFerret's short “What the Higgs Boson Really Is (It's Not What Gives You Weight)” says that the Higgs field "
        "gives particles their mass, that the boson is that field's ringing, and that neither accounts for most of your "
        "weight. We checked its numbers against published measurements and rebuilt each step as a circuit. The account is "
        "the standard one and the circuits reproduce it.")
    r.bullets([
        "<b>The hat is a three-phase circuit.</b> Three equal branches in a closed ring (a delta) store exactly the "
        "video's “Mexican hat” energy, equal all round the valley to 1 part in 10<super>15</super>.",
        "<b>The boson is a tone.</b> Set to 125.13 GeV = 125.13 kHz, the circuit rings at 125.12 kHz across the valley. "
        "Along the valley it moves freely, as a balanced three-phase voltage.",
        "<b>W, Z and photon from three numbers.</b> Given the electric charge, the field strength and the Z mass, the "
        "circuit puts the W at 79.83 GeV, 0.66 % below the measured 80.36, and leaves the photon with no mass.",
        "<b>Without the field, no atoms.</b> As the electron's mass goes down, Kron's atom network swells as 1/mass "
        "until the nucleus no longer holds the electron.",
        "<b>One point to refine:</b> the video's “about 1 %” of your weight is the sum of the quark masses. Counted "
        "inside the proton, lattice calculations put the share tied to those masses near 9 %.",
    ])

    r.h1("The video and its numbers")
    r.p("The review used the video's captions, its description and still frames; the sound was not listened to. "
        "Measured values are from the Particle Data Group (PDG).")
    r.table([
        ["The video says", "Published value", "Verdict"],
        ["Energy V = −½μ²φ² + ¼λφ⁴, a hat with a round valley", "the Standard Model's potential",
         "right; it draws two of the field's four components"],
        ["The field settles at 246 GeV", "246.220 GeV, from the muon's decay rate", "right"],
        ["The boson is the field ringing, 125 GeV", "125.13 ± 0.11 GeV", "right"],
        ["W 80.4 GeV, Z 91.2 GeV", "80.3625 ± 0.0077 and 91.1879 ± 0.0020 GeV", "right"],
        ["Electron mass = coupling × field = 0.511 MeV", "0.510999 MeV; coupling 2.935 × 10<super>−6</super>",
         "right as a formula. The coupling is put in from the measured mass, and the electron's link to the boson has "
         "not been seen yet (decay share below 3 × 10<super>−4</super>)"],
        ["Atom size = ħ/(α c m); 0.192 MeV gives 0.141 nm", "0.1408 nm", "right"],
        ["The field gives about 1 % of your weight", "quark masses 9.02 of 938.27 MeV = 0.96 %",
         "right for the bare quark masses; see “What the field weighs”"],
    ], [0.36, 0.30, 0.34])

    r.h1("The hat")
    r.p("A field with inertia and a restoring force is a capacitor beside a coil. The video's hat needs a coil that pushes "
        "outward near zero and inward far away. We build that from an iron-core coil, whose current is i = aφ + bφ³ for "
        "flux φ, beside a negative coil that turns +a into −a.")
    r.p("One branch gives a hat with only two resting points. Three equal branches in a closed ring give the full round "
        "valley. The voltages round a ring add to zero, so the three fluxes do too, and then:")
    r.code("phi1^2 + phi2^2 + phi3^2 = (3/2) P^2        phi1^4 + phi2^4 + phi3^4 = (9/8) P^4\n"
           "energy = -(3/4) a P^2 + (9/32) b P^4        (P = field strength; the direction drops out)\n"
           "mu^2 = a/C     lambda = 3b/4C     v^2 = 4a/3b     ringing^2 = 2a/C")
    r.p("The direction of the field has disappeared from the energy, which is the symmetry the video describes. Two "
        "branches at right angles would not do it: their energy varies by 50 % round the valley.")
    r.figure(fig("hat"), "Left: energy stored by the circuit against its two field directions, in units of the valley's "
             "depth. Right: the circuit.", max_height_mm=88)
    r.p("The scale used throughout is 1 GeV of mass = 1 kHz of ringing, and 1 GeV of field = 1 µWb of flux. The "
        "measured field strength and boson mass then fix the parts: C = 10 nF, 1/a = 0.3236 mH, "
        "b = 6.80 × 10<super>10</super> A/Wb³.")

    r.h1("The fall")
    r.p("We put the circuit on the peak, nudged it by a thousandth of the field strength in twelve directions, and let "
        "resistors take the energy out. Every run settles in the valley, at 1.000000 of the field strength, in the "
        "direction of its nudge. The rule has no preferred direction, and each outcome has one. That is spontaneous "
        "symmetry breaking.")
    r.figure(fig("fall"), "Twelve falls from the peak, and one of them against time.", max_height_mm=86)
    r.p("The heat in the resistors equals the energy of the fall to 3 parts in 100,000, and the energy ledger closes to "
        "2 parts in 10,000 of that heat.")

    r.h1("Across the valley: the boson")
    r.p("Pushed up the wall and released, the circuit rings at 125.12 kHz, which stands for the boson. The hat's walls are "
        "not symmetric, so louder ringing is lower. The pitch follows 1 − ¾(A/v)² for a swing A, and the circuit agrees "
        "with the exact motion to 1 part in 100,000.")
    r.figure(fig("ringing"), "The ringing, and its pitch against the size of the swing.", max_height_mm=76)
    r.p("This drop comes from the field's pull on itself, the least tested part of the real theory. The measured "
        "strength of that pull is 3.8 (+2.1, −4.0) times the predicted one, so it is still open.")
    r.p("The video does not say how short the real ringing is. At 3.03 × 10<super>25</super> Hz with a width near 3 MeV, "
        "it lasts 2.2 × 10<super>−22</super> s, or about 42,000 radians of swing. The width is an indirect measurement.")

    r.h1("Along the valley: free motion")
    r.p("A push along the valley meets no slope. Pushed to turn at 3.128 kHz, the circuit turns at 3.128 kHz, with its "
        "radius steady to 3 parts in 10 million. A slower push gives a slower turn, so there is no lowest frequency, "
        "which is what massless means. In the three branches this motion is an ordinary balanced three-phase voltage.")
    r.figure(fig("threephase"), "The three branch voltages while the field turns round the valley.", max_height_mm=58)

    r.h1("How the free motion becomes mass")
    r.p("Nature shows no such free wave. It is absorbed by the W and Z, and this is where their mass comes from. The "
        "circuit shows how. The top rail is motion along the valley, one capacitor and coil per cell. The bottom rail is "
        "the electric field of a light-like wave.")
    r.figure(fig("mass"), "Left: the circuit. Right: resonances of a 24-cell chain. Blue is massless and starts at zero; "
             "orange is heavy and starts at the mass.", max_height_mm=92)
    r.bullets([
        "<b>Bottom rail grounded:</b> the valley motion runs alone and is massless.",
        "<b>Bottom rail free:</b> the two rails exchange charge, and no resonance lies below the mass.",
        "<b>Light in the settled field</b> gets the same mass, because every cell gains a coil to ground.",
    ])
    r.p("Both heavy waves follow one curve. Light has two directions of swing and the absorbed motion supplies a third, so "
        "together they make one heavy particle. The resonances meet the formula to 1 part in 10<super>9</super>, and "
        "Kron's node equations agree with the standard ones to 3 parts in 10<super>10</super>.")

    r.h1("W, Z and the photon")
    r.p("The electroweak force has four light-like waves and two strengths, g and g′. In the circuit, 1/g² and 1/g′² are "
        "capacitors and the settled field is a coil of 4/v². The same coil appears three times: once for each of two W "
        "waves, and once joining the third wave to the fourth.")
    r.figure(fig("wz"), "Left: the circuit. Right: the W and Z tones as the field strength changes.", max_height_mm=76)
    r.table([
        ["", "circuit", "measured"],
        ["Z", "91.188 kHz (put in)", "91.1879 ± 0.0020 GeV"],
        ["W", "79.829 kHz", "80.3625 ± 0.0077 GeV"],
        ["photon", "no ringing: both ends rise together and the coil carries nothing", "no mass"],
        ["electric charge", "the two capacitors in parallel, 1/e² = 10.180 nF", "put in, 1/α = 127.930 at the Z"],
        ["mixing, sin²θ", "0.2336, one capacitor's share of the total", "0.2233, from the measured masses"],
    ], [0.2, 0.46, 0.34])
    r.p("The W comes out 0.66 % low because this is the simplest level of the theory. Quantum corrections, "
        "mainly from the top quark, supply the rest, and a classical circuit has none.")

    r.h1("The electron and the atom")
    r.p("The electron's mass is its coupling times the field. We solved hydrogen on Kron's 1945 network for the Schrödinger "
        "equation while the field, and so the mass, was turned down.")
    r.figure(fig("atom"), "Atom radius against electron mass.", max_height_mm=76)
    r.table([
        ["electron mass", "radius, network", "radius, formula", "binding"],
        ["0.511 MeV (real)", "0.0529 nm", "0.0529 nm", "13.605 eV"],
        ["0.192 MeV (in the video)", "0.1408 nm", "0.1408 nm", "5.112 eV"],
        ["0.0511 MeV", "0.522 nm", "0.529 nm", "1.359 eV"],
        ["0.0102 MeV", "0.976 nm, held by the box", "2.646 nm", "none"],
    ], [0.3, 0.27, 0.22, 0.21])
    r.p("The network sits in a box of 3.18 nm radius. Below about a twentieth of the real mass the cloud fills the box, "
        "and the box holds it rather than the nucleus. With no mass there is no atom, as the video says.")

    r.h1("What the field weighs")
    r.p("The video's closing point is right: most of your weight is the energy of quarks and gluons moving inside protons "
        "and neutrons. “About 1 %” needs its definition beside it.")
    r.table([
        ["Way of counting", "Share of a proton"],
        ["quark masses added up, two up and one down", "0.96 %"],
        ["energy tied to the up, down and strange masses (lattice calculation)", "9 ± 2 %"],
        ["quark motion / gluon energy / quantum anomaly (same calculation)", "33 % / 37 % / 23 %"],
    ], [0.7, 0.3])
    r.p("The electron adds 0.05 % of a hydrogen atom. One more detail: without the Higgs field the W and Z would not be "
        "entirely massless. The strong force alone would give them about 28 and 32 MeV, some 3,000 times less than they "
        "have.")

    r.h1("A version for the bench")
    r.p("The negative coil is an ideal part. A Josephson junction, a thin gap between superconductors, does its job with "
        "no supply when it is held at a phase of π. Each branch is then a capacitor, a coil and a junction, all passive. "
        "The valley appears once β = 2πL·Ic/Φ0 passes 1.")
    r.table([
        ["β", "valley (flux quanta)", "across, GHz", "along, GHz", "ripple / depth"],
        ["1.05", "0.099", "2.683", "0.189", "0.2 %"],
        ["1.10", "0.138", "3.676", "0.364", "0.4 %"],
        ["1.20", "0.190", "4.897", "0.680", "0.8 %"],
        ["1.50", "0.279", "6.642", "1.424", "1.8 %"],
    ], [0.12, 0.25, 0.21, 0.21, 0.21])
    r.p("With 1 pF and 1 µA junctions the valley is round to better than 1 % up to β = 1.2. The remaining ripple "
        "gives the free motion a small frequency of its own. A test would look for two tones and watch their ratio fall "
        "toward zero as β approaches 1. These runs have no noise, no spread between junctions and no quantum effects, "
        "all of which a real chip has.")

    r.h1("Limits")
    r.bullets([
        "The circuits obey the same equations as the field. Their agreement checks the video's reasoning and our "
        "engine, and is not new evidence about the particle.",
        "The field strength, boson mass, Z mass, electric charge and electron mass are put in from measurement. The W "
        "mass and the mixing are the results that come out.",
        "The hat circuit has two of the real field's four components. The other two add two more free directions, and all "
        "three are absorbed, by the W<super>+</super>, W<super>−</super> and Z.",
        "The circuits are classical. Particle counts, decays and quantum corrections are not in them.",
        "Similar motion has been seen in superconductors, where part of the idea began: a ringing of the pairing "
        "strength in NbSe<sub>2</sub>, 1981.",
    ])

    r.h1("How to run it")
    r.code("go run ./examples/higgs_field                          # every number here, about 15 s\n"
           "go run ./examples/higgs_field -data examples/higgs_field/viz/data\n"
           "go test ./examples/higgs_field\n"
           "python examples/higgs_field/viz/plots.py")
    r.p("The folder's export directory holds the circuits as SPICE netlists and KiCad schematics.")

    r.h1("Sources")
    r.bullets([
        "PiFerret, “What the Higgs Boson Really Is (It's Not What Gives You Weight)”, YouTube short K5uEwbojO50, "
        "25 December 2026.",
        "Particle Data Group: Gauge and Higgs Boson Summary Table, 2026 (masses, widths, self-coupling, electron decay "
        "limit); Electroweak Model review, 2025 (Fermi constant, α at the Z); Quark Summary Table, 2024.",
        "Y.-B. Yang et al., “Proton mass decomposition from the QCD energy momentum tensor”, Phys. Rev. Lett. 121, "
        "212001 (2018), arXiv:1808.08677.",
        "C. Quigg, R. Shrock, “Gedanken worlds without Higgs”, Phys. Rev. D 79, 096002 (2009), arXiv:0901.3958.",
        "D. Pekker, C. M. Varma, “Amplitude/Higgs modes in condensed matter physics”, arXiv:1406.2968.",
        "P. W. Anderson, “Plasmons, gauge invariance, and mass”, Phys. Rev. 130, 439 (1963).",
        "G. Kron, “Electric circuit models of the Schrödinger equation”, Phys. Rev. 67, 39 (1945).",
    ])
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "higgs_field_report.pdf"))
