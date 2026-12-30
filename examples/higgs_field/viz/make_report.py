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
               "standard physics, compared with hypothesis H13")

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
        "<b>There are counterarguments,</b> and we list them with sources. The strongest is that a circuit with the same "
        "equations is a picture of the mechanism, not evidence for it. The hat's exact shape is also only loosely tested.",
        "<b>A wound field opens a void.</b> Turned once round a point, the field drops to zero there by itself. This is the "
        "same mechanism as in Tewari's space-vortex electron, but not evidence for his electron.",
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
        "have [31].")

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

    r.h1("A spinning field opens a void")
    r.p("Paramahamsa Tewari proposed that the electron is a whirl in a space fluid. In his model speed times distance is "
        "constant, and where the flow reaches the speed of light the fluid parts and leaves a spherical void [32]. The "
        "Higgs circuit can test the first half of that idea: does winding a field round a point open a hole by itself?")
    r.p("We joined 400 hats into a sheet, set the field to full strength everywhere, and wound its direction once round the "
        "middle. No void was put in. The circuit settled with the field at zero in the middle and full strength outside. "
        "The same sheet without the winding stayed at full strength.")
    r.figure(fig("vortex"), "Left: the settled sheet. Right: field strength against distance, circuit and exact equation.",
             max_height_mm=80)
    r.p("The cells near the middle match the exact round vortex to 0.005 of full strength. The twist follows Tewari's law, "
        "twist times distance constant, to 1 % near the middle and 7 % by the sheet's edge. This kind of vortex has been known "
        "in theory since 1973 [33], and vortices of the same family are made in stirred cold gases [34]. The "
        "sheet leaves out the W and Z fields, which in the real theory would also carry part of the twist.")
    r.table([
        ["", "Vortex in the Higgs circuit", "Tewari's electron"],
        ["What makes the hole", "the twist becomes too steep for the field to hold", "the flow reaches the speed of light"],
        ["Law outside the hole", "twist × distance constant", "speed × distance constant: the same"],
        ["Shape", "a line through space", "a sphere"],
        ["Size", "2.2 × 10<super>−18</super> m, set by the boson's mass", "4.0 × 10<super>−13</super> m, fitted to the "
         "electron's charge; 180,000 times larger"],
        ["What is inside", "space, with the Higgs field at zero and extra energy", "nothing, no space fluid"],
        ["Does it last", "no: at the measured boson mass it is unstable in the real theory [35]", "assumed stable"],
        ["Electron's magnetism, g", "not predicted", "1.875; measured 2.0023"],
    ], [0.2, 0.42, 0.38])
    r.p("<b>What this supports.</b> The general mechanism is sound: a winding with a fixed number of turns must "
        "leave a hole where the field vanishes. It does not support Tewari's electron. The size, shape and contents differ, "
        "and his model's magnetism is 6 % from a value known to better than a part in a billion. Collisions also show no "
        "electron structure down to about 10<super>−20</super> m, far below his radius. The Higgs field also differs from a fluid, "
        "because it looks the same to every moving observer and so has no state of rest to flow against. Tewari's model "
        "stays in the project's register as hypothesis H13, untested as a whole.")

    r.h1("What supports each idea")
    r.p("None of the physics in this paper is ours. Each idea has its own published source, and most have been measured. "
        "Numbers in brackets point to the list at the end.")
    r.table([
        ["Idea", "Where it comes from", "How well it is tested"],
        ["A field settled away from zero gives force carriers mass", "Anderson 1963 [1]; Englert and Brout, Higgs, and "
         "Guralnik, Hagen and Kibble 1964 [2, 3, 4]", "W and Z masses measured to about 1 part in 10,000 or better [5]"],
        ["The field's ringing is a particle", "Higgs 1964 [3]",
         "found in 2012 by two experiments, at 5.9 and 5.0 standard deviations [6, 7]"],
        ["Heavier particles couple more strongly", "the same theory",
         "agrees over three orders of magnitude of mass, to about 10 % [8]; ATLAS finds the same picture [9]"],
        ["Light matter particles get mass this way too", "the same theory",
         "muon: evidence at 3.4 standard deviations [10]. Electron, up and down quarks: not seen yet"],
        ["Superconductors ring in the same way", "review [11]",
         "seen with terahertz pulses in NbTiN in 2013 [12] and in NbN [13]"],
        ["A Higgs model can run on a circuit", "this paper, as classical circuits",
         "a small quantum version, two sites, was run on a superconducting chip in 2026 [14]"],
        ["A loop with a π junction picks a state by itself", "our bench version",
         "a spontaneous current was measured in niobium loops with one π junction [15]. Our three-branch ring has not "
         "been built"],
        ["Kron's network solves the atom", "Kron 1945 [16]", "0.0529 nm and 13.605 eV, the known values"],
        ["Most of your weight is not from the field", "lattice calculation [17]",
         "about 9 % is tied to quark masses; the split of the rest is debated, see below"],
    ], [0.29, 0.31, 0.40])

    r.h1("Counterarguments")
    r.p("There are serious ones. Some are aimed at circuit pictures like ours, some at the usual way of telling the story, "
        "and some at the theory itself.")
    r.h2("Against using a circuit")
    r.bullets([
        "<b>“Sharing equations does not make them the same thing.”</b> A 2016 study of the superconductor comparison calls it "
        "purely formal: the mathematics matches and the physics does not [18]. <b>We agree, and it applies here.</b> The "
        "circuit shows that the reasoning holds together. It cannot show that nature uses it.",
        "<b>“Nothing really falls.”</b> The same study says that symmetry breaking in the Higgs theory is not a process in "
        "time, unlike in a superconductor. Our section “The fall” is a real event in a circuit. For the Higgs field, read "
        "it only as a picture of why one direction ends up chosen.",
        "<b>“The answers were put in.”</b> Partly true. The boson, Z and electron masses are inputs, so matching them proves "
        "nothing about nature. The W mass and the mixing are outputs, and they come from the theory's own formula.",
    ])
    r.h2("Against the usual story")
    r.bullets([
        "<b>“The symmetry never breaks.”</b> A theorem by Elitzur says a local gauge symmetry cannot break by itself, and "
        "Friederich argues that the textbook wording is therefore wrong [19]. Lyre goes further and calls the mechanism a "
        "re-shuffling of variables that explains little [20]. A recent reply says that a global part of the symmetry is "
        "physical and does break [21]. The debate is about what the words mean. The predicted masses are the same on every "
        "side.",
        "<b>“About 1 %” or 9 %?</b> The answer depends on how the proton's energy is divided, and several divisions have "
        "been published [22]. One group argues that the “quantum anomaly” share is not a genuine part of the mass [23]; "
        "the author of that division defends it [24]. All agree that quark masses alone fall far short.",
        "<b>“Superconductors may be ringing for another reason.”</b> Fluctuations in the electron density could give a "
        "similar signal. Tests with polarized light in NbN favored the Higgs-type ringing [13].",
    ])
    r.h2("Against the theory itself")
    r.bullets([
        "<b>The hat's shape is not confirmed.</b> The boson's pull on itself fixes that shape. The combined ATLAS and CMS "
        "search allows anything from −0.71 to 6.1 times the predicted strength [25]. The hat is the simplest shape that "
        "fits, and others still do.",
        "<b>It does not explain the masses.</b> Each matter particle's coupling is read off from its measured mass. The "
        "theory says how the electron gets mass, and not why it is 0.511 MeV.",
        "<b>Neutrinos do not fit.</b> In the simplest theory they have exactly no mass [26], yet they are seen to change "
        "type in flight, which requires mass. Something must be added.",
        "<b>The boson looks too light.</b> Quantum corrections should push its mass up toward the highest energy in the "
        "theory. This “hierarchy problem” is the main reason to consider a boson made of smaller parts, or other "
        "replacements [27]. No sign of one has been confirmed.",
        "<b>The valley may not be the lowest point.</b> With the measured masses, calculations put our vacuum close to the "
        "edge and probably only long-lived [28]. Unknown physics at very high energy could change that answer [29].",
        "<b>One W measurement disagrees.</b> CDF reported 80,433.5 ± 9.4 MeV in 2022, well above the theory's 80,353 ± 6. "
        "CMS then found 80,360.2 ± 9.9, in agreement with the theory [30]. The reason for CDF's value is not known. Our "
        "79,829 MeV cannot settle it, because the circuit leaves out corrections far larger than the disagreement.",
    ])
    r.p("<b>Where this leaves the paper.</b> The mechanism's main predictions are well tested for the W, the Z and the heavy "
        "matter particles. The hat's exact shape, the light particles and the origin of the couplings are open. The "
        "circuits make the mechanism visible, and they are not evidence for it.")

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
    r.code("go run ./examples/higgs_field                          # every number here, about 40 s\n"
           "go run ./examples/higgs_field -data examples/higgs_field/viz/data\n"
           "go test ./examples/higgs_field\n"
           "python examples/higgs_field/viz/plots.py")
    r.p("The folder's export directory holds the circuits as SPICE netlists and KiCad schematics.")

    r.h1("Sources")
    r.p("The video: PiFerret, “What the Higgs Boson Really Is (It's Not What Gives You Weight)”, YouTube short "
        "K5uEwbojO50, 25 December 2026. References 6 to 15 and 18 to 30, 34 and 35 were checked against their "
        "abstracts or opening pages, not read in full.")
    refs = [
        "P. W. Anderson, “Plasmons, gauge invariance, and mass”, Phys. Rev. 130, 439 (1963).",
        "F. Englert, R. Brout, “Broken symmetry and the mass of gauge vector mesons”, Phys. Rev. Lett. 13, 321 (1964).",
        "P. W. Higgs, “Broken symmetries and the masses of gauge bosons”, Phys. Rev. Lett. 13, 508 (1964).",
        "G. S. Guralnik, C. R. Hagen, T. W. B. Kibble, “Global conservation laws and massless particles”, Phys. Rev. "
        "Lett. 13, 585 (1964).",
        "Particle Data Group: Gauge and Higgs Boson Summary Table, 2026 (masses, widths, self-coupling, electron decay "
        "limit); Electroweak Model review, 2025 (Fermi constant, α at the Z); Quark Summary Table, 2024.",
        "ATLAS Collaboration, “Observation of a new particle…”, Phys. Lett. B 716, 1 (2012), arXiv:1207.7214.",
        "CMS Collaboration, “Observation of a new boson at a mass of 125 GeV…”, Phys. Lett. B 716, 30 (2012), "
        "arXiv:1207.7235.",
        "CMS Collaboration, “A portrait of the Higgs boson… ten years after the discovery”, Nature 607, 60 (2022), "
        "arXiv:2207.00043.",
        "ATLAS Collaboration, “A detailed map of Higgs boson interactions… ten years after the discovery”, Nature 607, 52 "
        "(2022), arXiv:2207.00092.",
        "ATLAS Collaboration, “Evidence for the dimuon decay of the Higgs boson…”, Phys. Rev. Lett. 135, 231802 (2025), "
        "arXiv:2507.03595.",
        "D. Pekker, C. M. Varma, “Amplitude/Higgs modes in condensed matter physics”, arXiv:1406.2968.",
        "R. Matsunaga et al., “Higgs amplitude mode in BCS superconductors Nb<sub>1−x</sub>Ti<sub>x</sub>N…”, Phys. Rev. "
        "Lett. 111, 057002 (2013), arXiv:1305.0381.",
        "R. Matsunaga et al., “Polarization-resolved terahertz third-harmonic generation… NbN”, Phys. Rev. B 96, 020505 "
        "(2017), arXiv:1703.02815.",
        "M. Asaduzzaman et al., “Hybrid analog-digital simulation of the Abelian Higgs model”, arXiv:2603.12391 (2026).",
        "A. Bauer et al., “Spontaneous supercurrent induced by ferromagnetic π-junctions”, Phys. Rev. Lett. 92, 217001 "
        "(2004), arXiv:cond-mat/0312165.",
        "G. Kron, “Electric circuit models of the Schrödinger equation”, Phys. Rev. 67, 39 (1945).",
        "Y.-B. Yang et al., “Proton mass decomposition from the QCD energy momentum tensor”, Phys. Rev. Lett. 121, "
        "212001 (2018), arXiv:1808.08677.",
        "D. Fraser, A. Koberinski, “The Higgs mechanism and superconductivity: a case study of formal analogies”, Stud. "
        "Hist. Phil. Mod. Phys. 55, 72 (2016).",
        "S. Friederich, “Gauge symmetry breaking in gauge theories: in search of clarification”, arXiv:1107.4664.",
        "H. Lyre, “Does the Higgs mechanism exist?”, arXiv:0806.1359 (2008).",
        "S. G. A. Borsboom, S. De Haro, “Global gauge symmetry breaking in the Abelian Higgs mechanism”, "
        "arXiv:2504.17483.",
        "A. Metz, B. Pasquini, S. Rodini, “Revisiting the proton mass decomposition”, Phys. Rev. D 102, 114042 (2020), "
        "arXiv:2006.11171.",
        "C. Lorcé, A. Metz, B. Pasquini, S. Rodini, “Energy-momentum tensor in QCD: nucleon mass decomposition and "
        "mechanical equilibrium”, JHEP 11 (2021) 121, arXiv:2109.11785.",
        "X. Ji, “Proton mass decomposition: naturalness and interpretations”, arXiv:2102.07830.",
        "ATLAS and CMS Collaborations, “Combination of ATLAS and CMS searches for Higgs boson pair production at 13 TeV”, "
        "arXiv:2602.23991 (2026). Range at 95 % confidence.",
        "M. C. Gonzalez-Garcia, R. Wendell, “Neutrino masses, mixing, and oscillations”, Particle Data Group review, 2025.",
        "C. Csáki, C. Grojean, J. Terning, “Alternatives to an elementary Higgs”, Rev. Mod. Phys. 88, 045001 (2016), "
        "arXiv:1512.00468.",
        "D. Buttazzo et al., “Investigating the near-criticality of the Higgs boson”, JHEP 12 (2013) 089, "
        "arXiv:1307.3536.",
        "V. Branchina, E. Messina, A. Platania, “Top mass determination, Higgs inflation, and vacuum stability”, JHEP 09 "
        "(2014) 182, arXiv:1407.4112.",
        "CMS Collaboration, “High-precision measurement of the W boson mass with the CMS experiment”, Nature 652, 321 "
        "(2026); it also quotes the CDF value and the theory's prediction.",
        "C. Quigg, R. Shrock, “Gedanken worlds without Higgs”, Phys. Rev. D 79, 096002 (2009), arXiv:0901.3958 (the W and "
        "Z masses without the field).",
        "P. Tewari, “Structural relation between the vacuum space and the electron”, Physics Essays 31, 108 (2018). Checked "
        "in examples/space_vortex and doc/tewari-references.md.",
        "H. B. Nielsen, P. Olesen, “Vortex-line models for dual strings”, Nucl. Phys. B 61, 45 (1973).",
        "K. W. Madison, F. Chevy, W. Wohlleben, J. Dalibard, “Vortex formation in a stirred Bose-Einstein condensate”, Phys. "
        "Rev. Lett. 84, 806 (2000), arXiv:cond-mat/9912015.",
        "M. James, L. Perivolaropoulos, T. Vachaspati, “Detailed stability analysis of electroweak strings”, "
        "arXiv:hep-ph/9212301 (1992): unstable for a boson heavier than 23 GeV.",
    ]
    for i, t in enumerate(refs, 1):
        r.small("[%d] %s" % (i, t))
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "higgs_field_report.pdf"))
