# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The dirac_1928 report as a PDF.

    go run ./examples/dirac_1928 -viz examples/dirac_1928/viz > examples/dirac_1928/run_output.txt
    python examples/dirac_1928/viz/plots.py
    python examples/dirac_1928/viz/make_report.py examples/dirac_1928/dirac_1928_report.pdf

Numbers come from examples/dirac_1928/run_output.txt.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def build(out):
    r = Report("examples/dirac_1928", "Dirac's “The Quantum Theory of the Electron”",
               "A review of the 1928 paper, with its equations checked", "standard physics",
               "P. A. M. Dirac, Proc. R. Soc. A 117, 610–624")

    r.h1("Summary")
    r.p("In January 1928 Paul Dirac asked why an electron in an atom has twice as many states as quantum mechanics "
        "predicted. The accepted fix was to say that the electron spins, and to put in the size of the spin and of its "
        "magnetism by hand. Dirac showed that neither has to be put in. Require the wave equation to respect relativity "
        "and to be first order in time, and both appear with the right size.")
    r.bullets([
        "<b>The equations hold up.</b> We rebuilt the paper's matrices and operator equations in code. They are "
        "satisfied to rounding error.",
        "<b>g = 2 is in the paper, though Dirac never writes g.</b> It is the ratio of the magnetic moment on p. 619 to the "
        "spin on p. 620.",
        "<b>Two sign errors are printed.</b> The time term of eq. (1) needs a minus sign, and eq. (27) does not follow from "
        "eq. (26). Neither affects his conclusions.",
        "<b>His hydrogen result is a first approximation, and a good one.</b> It is within 0.3 MHz of the exact solution for "
        "every level we checked with orbital motion (l ≥ 1). The l = 0 levels need a term his final formula leaves out.",
        "<b>He left one problem open and said so.</b> Half of the solutions describe a particle of the opposite charge, and he "
        "set them aside. They turned out to be the positron.",
        "<b>His hydrogen atom is a circuit.</b> We built his two radial equations as a ladder of coils and capacitors, in the way Gabriel "
        "Kron [10] did for Schrödinger's equation. It resonates at the exact Dirac levels to within 0.004 MHz.",
    ])
    r.p("We read all 15 pages from a scan of the original. We have not read his Part II, published later that year.")

    r.h1("The problem he set out to solve")
    r.p("Atoms showed twice the number of electron states that theory gave for a point charge. Dirac calls this "
        "“duplexity”. Goudsmit and Uhlenbeck had proposed an electron with half a unit of spin and one Bohr "
        "magneton of magnetism. Pauli and Darwin fitted that into quantum mechanics in 1927, and it matched hydrogen to "
        "first order. Dirac's question was why nature should choose that model over a plain point charge.")
    r.p("There was already a relativistic wave equation, due to Gordon and Klein. He finds two difficulties with it (pp. "
        "611–612):")
    r.bullets([
        "<b>It is second order in time.</b> Quantum mechanics needs the wave function now to fix the wave function later, "
        "which requires an equation of first order. Without that, only questions about position have clear answers.",
        "<b>It describes both signs of charge.</b> Some of its solutions have negative energy and move like a particle of "
        "charge +e. A classical theory can throw them away. A quantum theory cannot, because the electron can jump to them.",
    ])
    r.p("He says plainly that the paper removes only the first difficulty, and that the theory is therefore still an "
        "approximation.")

    r.h1("The argument, step by step")
    r.p("Dirac writes h for what is now written ħ (h divided by 2π). His electron has charge −e. Page numbers are the "
        "journal's.")

    r.h2("1. Make the equation first order (pp. 613–615)")
    r.p("Relativity treats time and space alike. If the equation is first order in time it must also be first order in the "
        "three directions of space. That fixes its form, with four unknown quantities α₁, α₂, α₃ and β:")
    r.code("(p0 + α1 p1 + α2 p2 + α3 p3 + β) ψ = 0                                  (4)\n"
           "α_μ² = 1      α_μ α_ν + α_ν α_μ = 0   (μ ≠ ν)      β = α4 mc            (6)")
    r.p("The second line is the condition for the new equation to contain the old relation between energy and momentum. No "
        "ordinary numbers satisfy it, because reversing a product has to change its sign. Matrices can. Pauli's three "
        "spin matrices do it for three quantities, but four are needed, so Dirac doubles them to four rows and columns. The "
        "wave function then has four components instead of one.")
    r.code("α1 = ρ1σ1    α2 = ρ1σ2    α3 = ρ1σ3    α4 = ρ3\n"
           "[ p0 + ρ1 (σ, p) + ρ3 mc ] ψ = 0                                        (9)")
    r.p("<b>Check:</b> the printed matrices satisfy (6) exactly.")

    r.h2("2. Show that every observer gets the same equation (pp. 615–617)")
    r.p("A moving observer gets different matrices that obey the same rule. Dirac proves that any such set can be turned "
        "back into the original one, so all observers agree on the results. <b>Check:</b> for boosts up to 0.995 c, the "
        "matrices are restored to within 6 parts in 10<super>14</super>. The transformation for a moving observer does not "
        "preserve the sum of the squares of the four components. Dirac does not mention this. It is expected, because "
        "that sum is a density, and densities change with motion.")

    r.h2("3. Put it in a field: the magnetism appears (pp. 618–619)")
    r.p("He adds the electric and magnetic potentials in the usual way, then squares the equation to compare it with "
        "Gordon and Klein's. The step that matters is eq. (16), a product rule for the σ matrices:")
    r.code("(σ,B)(σ,C) = (B,C) + i (σ, B×C)                                         (16)\n"
           "(σ, p + eA/c)² = (p + eA/c)² + (eh/c)(σ, H)")
    r.p("A vector's cross product with itself is normally zero. Here the vector contains a derivative, which acts on the "
        "potential and leaves the magnetic field H. So the squared equation is the old one plus two new terms:")
    r.code("(eh/c)(σ, H)  +  (ieh/c) ρ1 (σ, E)")
    r.p("Divided by 2m, the first is the energy of a magnet of strength eh/2mc, one Bohr magneton. That is the value "
        "that had been put in by hand. The second looks like an electric moment, but it is imaginary. Dirac doubts it means "
        "anything, since it appears only because he squared the equation. <b>Check:</b> both terms are "
        "confirmed for random fields.")

    r.h2("4. Find the spin (pp. 619–620)")
    r.p("With the electron orbiting a centre, its orbital angular momentum m should stay constant. In this theory it does "
        "not. The matrices σ do not stay constant either, and the two changes cancel in one combination:")
    r.code("m F − F m = ih ρ1 σ×p        σ F − F σ = −2i ρ1 σ×p\n"
           "M = m + ½ h σ   is constant")
    r.p("So the electron carries angular momentum ½h of its own. The ½ is not chosen. It is the only value that makes the "
        "total constant.")
    r.p("<b>Where g = 2 comes from.</b> g compares magnetism with spin. It is the number in: moment = g × (e/2mc) × spin.")
    r.code("moment = eh/2mc   (p. 619)          spin = ½h   (p. 620)\n"
           "g = (eh/2mc) / [ (e/2mc)(½h) ] = 2")
    r.p("A classical spinning body whose charge and mass are spread alike has g = 1.")

    r.h2("5. Work out hydrogen (pp. 621–624)")
    r.p("Dirac defines a new quantum number j, which can be any whole number except zero, positive or negative. (Today's j is "
        "his |j| − ½.) It reduces the four components to two equations in the distance r alone, and then to one equation "
        "that is Schrödinger's plus a small term. In first approximation the small term is")
    r.code("−(e²/2mc²r³)(j + 1)      or      +(e²/2mc²r³) j                        (28), (28')")
    r.p("These are the same two corrections that Pauli and Darwin had, including the factor ½ that Thomas had "
        "explained separately in 1926. Because j has both signs, each level becomes two, which is the observed doubling. "
        "<b>Check:</b> the count is 2, 8, 18, 32 states for the first four shells, twice Schrödinger's 1, 4, 9, 16.")

    r.h1("Beside a modern textbook")
    r.p("Y. D. Chong's Quantum Mechanics III, section 5.2 [9], derives the same theory the way it is taught today. We compared "
        "it with the paper line by line.")
    r.table([
        ["Step", "Dirac 1928", "Chong"],
        ["Starting point", "Equation linear in energy and momentum, eq. (4)", "The same, as an energy operator, (5.2.4)"],
        ["Matrices", "α1, α2, α3 = ρ1σ; α4 = ρ3", "The same four. Dirac's α4 is Chong's α₀, (5.2.12)"],
        ["Finding the magnetism", "Squares the whole equation", "Removes the two small components at low speed, (5.2.24)"],
        ["Extra terms", "Magnetic term, plus an imaginary electric term he distrusts", "Only the magnetic term at this order, (5.2.29)"],
        ["Moment", "eh/2mc, size only", "−(ħe/2m)σ, with the sign for negative charge. ħe/2m in SI units is the same moment"],
        ["Spin", "Proved, by adding ½hσ to the orbital part", "Read off from the doubled states and the magnetism"],
        ["Negative energies", "Set aside as charge +e", "Filled sea, then positrons with positive energy"],
        ["Moving observers; hydrogen", "Both worked out", "Not covered"],
    ], [0.21, 0.37, 0.42])
    r.p("<b>Chong's route settles Dirac's doubt.</b> When the small components are removed, no imaginary electric moment is "
        "left. The electric field returns one step further on as two real effects: the spin–orbit energy, which is "
        "Dirac's (28), and a term that acts at the nucleus, which is the piece (28) lacks for S states. That further step is "
        "standard but is not on the page.")
    r.p("<b>g = 2 this way.</b> The energy term is +(ħe/2m) σ·B. An electron's moment is −g(e/2m) times its spin ½ħσ, and its "
        "energy in a field is minus moment times field, which is g(ħe/4m) σ·B. The two agree when g = 2.")
    r.p("<b>Two slips on the page.</b> Eqs. (5.2.15) and (5.2.16) need a factor c on the right-hand side. And (5.2.34) says that "
        "the spinors u and v with the same label k are perpendicular. By the page's own definition v belongs to "
        "momentum −k, and the two overlap by v/c (0.71 at a momentum of mc). The perpendicular partner is v with "
        "label −k. The page's later results are not affected.")

    r.h1("Two sign errors in Dirac's paper")
    r.p("We found these by redoing the algebra, and confirmed the printed signs in the Royal Society's copy. A short search turned up no published correction, but we have not "
        "searched the literature thoroughly.")
    r.table([
        ["Equation", "As printed", "Should be", "How we know"],
        ["(1), p. 611, and the lines before it and on p. 612", "+(W/c + eA₀/c)² + (p + eA/c)² + m²c²",
         "−(W/c + eA₀/c)² + (p + eA/c)² + m²c²",
         "Eq. (3) on p. 613 has the minus sign. With a plus sign no real energy satisfies the free equation."],
        ["(27), p. 623", "χ = B<super>−½</super>χ₁ and + [jV′/Bhr − ½V″/Bh + ¼(V′/Bh)²]",
         "χ = B<super>+½</super>χ₁ and − [jV′/Bhr − ½V″/Bh + ¾(V′/Bh)²]",
         "Put into eq. (26), the corrected form agrees and the printed one does not. The printed (27) is exactly what "
         "follows if the last term of (26) has a plus sign."],
    ], [0.17, 0.27, 0.27, 0.29])
    r.p("The second one could have mattered. Taken literally as part of eq. (27), the correction puts hydrogen's upper and "
        "lower n = 2 levels in the wrong order, 10.95 GHz the wrong way. Read as an addition to the energy, which is how he "
        "compares it with Pauli and Darwin, (28) is right.")

    r.page_break()
    r.h1("How good was the first approximation?")
    r.p("Gordon and Darwin solved the equation exactly within weeks. That lets us grade Dirac's short formula. The table "
        "gives hydrogen's n = 2 levels, measured from Schrödinger's value, for an infinitely heavy proton.")
    r.table([
        ["Level", "Dirac's j", "Gordon–Klein (MHz)", "Plus (28) or (28′)", "Exact Dirac", "Error"],
        ["2P, total 3/2", "−2", "−6,387.19", "−2,737.43", "−2,737.33", "−0.09"],
        ["2P, total 1/2", "+1", "−6,387.19", "−13,686.71", "−13,686.99", "+0.28"],
        ["2S, total 1/2", "−1", "−35,588.47", "−35,588.47", "−13,686.99", "−21,901.48"],
    ], [0.18, 0.12, 0.19, 0.19, 0.17, 0.15])
    r.p("The P levels are excellent. The S level is not, and the reason is a detail. For j = −1 formula (28) gives zero. "
        "The line just above it on p. 624, before he puts in V = e²/cr, still contains a term that acts only at the "
        "nucleus, and only S electrons reach the nucleus. That term is worth +21,898.57 MHz here, which removes the error to "
        "within 3 MHz. So the theory was right, and the shortened formula drops a piece.")
    r.figure(os.path.join(HERE, "levels.png"),
             "Hydrogen's n = 2 levels. Gordon–Klein spreads them 2.67 times too far. Dirac's 10.95 GHz is within 0.2 % of the "
             "modern value, 10.97 GHz. In the real atom 2S also sits 1.058 GHz above 2P, which Dirac's equation "
             "does not give. The right-hand column is drawn from Dirac's lower level.", max_height_mm=92)

    r.h1("What the paper left open")
    r.bullets([
        "<b>The other half of the solutions.</b> On p. 618 he rejects them as belonging to charge +e. His own p. 612 "
        "explains why that cannot be a final answer. We put a number on it: an electron at rest given a sudden kick of mc has a "
        "15 % chance of being found among the rejected solutions. At hydrogen's typical momentum it is 1 in 75,000, so the "
        "atom results were safe. In 1930 Dirac proposed that the negative states are all filled and that a gap would look "
        "like a proton. In 1931 he changed this to a new particle with the electron's mass, and Anderson then found "
        "the positron in cosmic rays.",
        "<b>The last 0.1 % of the magnetism.</b> The measured g is 2.00231930436. The difference from 2 comes from the electron's "
        "interaction with its own field, first calculated by Schwinger in 1948.",
        "<b>The 2S–2P gap.</b> Dirac makes these levels equal. Lamb and Retherford found otherwise in 1947. The measured gap is "
        "1,057.845 MHz.",
        "<b>What the electron is.</b> The charge and the mass are put in. The paper describes how a point charge "
        "must behave and does not explain why it has those values.",
    ])
    r.p("Kragh's history of the paper reports Dirac's later recollection that he had not been trying to explain spin and was "
        "surprised to find it. Kragh treats this with some caution, since Dirac knew the spin theory well by late 1927.")

    r.h1("What it means for this project")
    r.p("Dirac's equation is the standard every electron model in this repository is scored against (examples/dirac_qed). "
        "The paper sharpens the test. A model should produce the spin, the magnetism and the doubling of states together, from "
        "one assumption, as Dirac's does.")
    r.table([
        ["Model", "Spin ½", "g", "Hydrogen's levels"],
        ["Dirac 1928", "follows from the equation", "2, follows", "right to about 0.2 % of the splitting, no 2S–2P gap"],
        ["Tewari's space vortex (H13)", "1.67 times too large", "1.875", "orbit speed 95 times too high"],
        ["Kron ring electron (H21)", "chosen", "at most 1", "not derived"],
        ["Photon on a double loop (H23)", "from the double loop", "asserted by the authors, not found by us", "charge 0.91 e moves the lines"],
        ["Measured", "½", "2.00231930436", "—"],
    ], [0.27, 0.22, 0.24, 0.27], bold_rows=(1,))
    r.bullets([
        "<b>It is Hamilton's algebra.</b> The three quantities −iσ₁, −iσ₂, −iσ₃ multiply exactly like Hamilton's i, j, k. "
        "Eq. (16), which produces the magnetism, is therefore the quaternion product, scalar part plus vector part. "
        "This is the same product used for Maxwell's equations in em/. Dirac's four-row matrices are the next algebra up, "
        "the one hyper/ga uses for spacetime.",
        "<b>It is a Kron network.</b> The next section builds it.",
    ])

    r.h1("Dirac's hydrogen atom as a Kron circuit")
    r.p("In 1945 Gabriel Kron turned Schrödinger's equation into an electrical network, with the wave function as the voltage and "
        "each energy level as a resonance. Dirac's equation has two radial functions where Schrödinger's has one. That suits a "
        "circuit better, because a circuit already has two quantities: voltage and current.")
    r.h2("The circuit")
    r.p("Measure distance as x = r/a₀ (a₀ is the size of the hydrogen atom) and let e be the energy below mc², in hartrees "
        "(1 hartree = 27.2 eV). Write the large function as ψ<sub>β</sub> = x<super>−j</super> v and the small one as "
        "ψ<sub>α</sub> = αx<super>j</super> i, where this α is the fine-structure constant, about 1/137. Dirac's "
        "two equations on p. 622 become those of a transmission line, with v as voltage and i as current:")
    r.code("dv/dx =  [ 2 + α²(e + 1/x) ] x^(2j) i          series coils\n"
           "di/dx = −[ e + 1/x ] x^(−2j) v                 capacitors (1/x) and coils (e) to ground")
    r.figure(os.path.join(HERE, "ladder.png"),
             "The ladder. Each value is also multiplied by the cell's length and by x<super>2j</super> (series) or x<super>−2j</super> "
             "(to ground). The box stands for everything closer to the nucleus than the first node.", max_height_mm=72)
    r.bullets([
        "<b>Every part is an ordinary coil or capacitor,</b> with a positive value and no loss.",
        "<b>The nucleus is the row of capacitors.</b> Its attraction is the 1/x in their values.",
        "<b>The binding energy is the row of coils to ground.</b>",
        "<b>The spin direction is the taper.</b> The two spin directions of a P electron, j = 1 and j = −2, are two ladders whose "
        "coils grow or shrink along the line.",
        "<b>The current is Dirac's small pair of components.</b>",
    ])
    r.p("Like Kron, we drive the network at one fixed frequency and treat the energy as an adjustable part. The levels are "
        "the settings of e at which it resonates.")
    r.h2("It gives the exact levels")
    r.table([
        ["Level", "Dirac's j", "Circuit (MHz)", "Exact Dirac (MHz)", "Difference (MHz)"],
        ["1S, total 1/2", "−1", "−43,798.301", "−43,798.301", "−0.0002"],
        ["2S, total 1/2", "−1", "−13,686.988", "−13,686.987", "−0.0010"],
        ["2P, total 1/2", "+1", "−13,686.987", "−13,686.987", "−0.0001"],
        ["2P, total 3/2", "−2", "−2,737.339", "−2,737.339", "−0.0001"],
        ["3S, total 1/2", "−1", "−4,866.475", "−4,866.472", "−0.0037"],
    ], [0.2, 0.13, 0.22, 0.23, 0.22])
    r.p("These are measured from Schrödinger's value for each level, with the cell size extrapolated to zero. The other four n = 3 levels "
        "agree to 0.0014 MHz or better. The circuit is not limited to small corrections. For a single electron around a point charge of 92 "
        "(uranium) it gives 0.741134627 mc², the same as the exact formula to all nine digits.")
    r.p("The 2S and 2P levels with total 1/2 come from two different ladders, yet they resonate together. That is Dirac's "
        "famous coincidence, and the real atom breaks it by 1,057.845 MHz. This circuit cannot show that gap, because it "
        "contains only what Dirac's equation contains.")
    r.h2("The fine structure sits in the series coils")
    r.p("Leave out the α² part of the series coils and what remains is Kron's 1945 network, in this form. That part is tiny, about 1 part in "
        "40,000 at x = 1. We put its two pieces in one at a time:")
    r.figure(os.path.join(HERE, "coil_terms.png"),
             "The n = 2 resonances with different series coils. Only the 1/x piece splits them.", max_height_mm=84)
    r.table([
        ["Series coils", "2S and 2P, total 1/2 (MHz)", "2P, total 3/2 (MHz)", "Splitting (MHz)"],
        ["2 (Kron 1945)", "0.00", "0.00", "0.00"],
        ["2 + α²e", "+2,737.31", "+2,737.31", "0.00"],
        ["2 + α²/x", "−16,424.41", "−5,474.69", "10,949.72"],
        ["2 + α²(e + 1/x) (Dirac)", "−13,686.99", "−2,737.34", "10,949.65"],
    ], [0.3, 0.28, 0.23, 0.19])
    r.p("The e piece is the same in every coil. It acts like a slight change of the electron's mass and moves all the levels "
        "together. The 1/x piece is the nucleus's attraction showing up a second time, now in the coils, and it makes all of "
        "the splitting. So the circuit answers where fine structure comes from: the attraction acts on both of "
        "Dirac's functions, and Schrödinger's equation lets it act on one.")
    r.p("The energy stored in those extra coils also measures something. Its share of the total is the "
        "chance of finding the electron in the small pair of components. For the ground state the circuit gives 1.3313 in 100,000. The "
        "exact value, (1 − E/mc²)/2, is 1.3313 in 100,000.")
    r.h2("The rejected solutions are a different kind of line")
    r.p("Far from the nucleus the line is uniform, and its parts depend only on the total energy W. Its three "
        "forms are the three cases Dirac faced:")
    r.figure(os.path.join(HERE, "bands.png"),
             "Phase lag along a uniform 200-cell ladder, solved by Kron's node method, against Dirac's momentum with the sign of W. "
             "Power flows outward at every point plotted.", max_height_mm=78)
    r.p("Below −mc² the parts trade places: the series coils become capacitors and the capacitors to ground become coils. Waves "
        "travel again, but the phase now runs against the power. Engineers call this a backward-wave line. It matches the "
        "rejected solutions, whose velocity is opposite to their momentum. The network makes Dirac's difficulty plain. The "
        "second kind of line is built into the same equations, so it cannot simply be left out.")
    r.h2("Kron's methods agree")
    r.p("We solved one coarse version of the network (83 to 88 nodes, 250 to 266 branches) five ways: by reducing the ladder step by "
        "step from the nucleus, by Kron's node method, by his mesh method, by tearing, and by kronspice's ordinary circuit analysis. For four "
        "levels they agree to 6 parts in 10<super>14</super> of a hartree, which is 0.0004 MHz.")
    r.p("Tearing is the interesting one. Cutting the coil at 2.15 a₀ splits the atom into an inner and an outer circuit that are "
        "solved separately. Only one equation is needed to join them, and a level is where it balances. This is the "
        "matching method commonly used to solve Dirac's radial equations by computer, arrived at from circuit theory.")
    r.h2("What this does and does not show")
    r.bullets([
        "<b>It adds no new physics.</b> The circuit is Dirac's equation in another form, so agreement with his levels tests our "
        "construction and not his theory.",
        "<b>It is a calculation, not a bench design.</b> The splitting comes from coil changes of about 1 part in 40,000, "
        "far finer than ordinary parts allow.",
        "<b>The energy is set by changing parts.</b> It is not the frequency of the generator. We did not find a fixed set of coils "
        "and capacitors whose own resonant frequencies are the Dirac levels.",
        "<b>The coarse network is not accurate by itself.</b> Its cells shift the levels by far more than the fine structure. The "
        "results above need fine cells and the extrapolation.",
    ])

    r.h1("How the checks were done")
    r.p("The operator equations were applied to random four-component polynomials, where multiplying by x and "
        "differentiating are exact. The largest mismatch was 1 part in 10<super>14</super>. This tests the equations on "
        "examples and is not a formal proof, but a wrong sign or factor would show at once. The hydrogen levels use "
        "the exact formulas with today's constants. The three n = 2 ladders are saved as SPICE netlists and KiCad schematics in the "
        "example's export folder, with coils and capacitors exchanged so that a SPICE program can start them. The exchange leaves "
        "the resonances unchanged.")
    r.code("go run ./examples/dirac_1928        go test ./examples/dirac_1928")

    r.h1("Sources")
    for i, t in enumerate([
        "P. A. M. Dirac, “The Quantum Theory of the Electron”, Proc. R. Soc. A 117, 610–624 (1928), received 2 January 1928. "
        "Read in full from a scan. The equations in question were checked again in the Royal Society's own copy, "
        "doi:10.1098/rspa.1928.0023. Part II: Proc. R. Soc. A 118, 351–361 "
        "(1928), not read.",
        "H. Kragh, “The Genesis of Dirac's Relativistic Theory of Electrons”, Arch. Hist. Exact Sci. 24, 31–67 (1981). Pages "
        "44–67 were used through a machine-made summary, so check them before quoting.",
        "W. Gordon, Z. Phys. 48, 11–14 (1928), and C. G. Darwin, Proc. R. Soc. A 118, 654–680 (1928): the exact hydrogen "
        "solution. Cited, not read.",
        "P. A. M. Dirac, “A Theory of Electrons and Protons”, Proc. R. Soc. A 126, 360 (1930); “Quantised Singularities in the "
        "Electromagnetic Field”, Proc. R. Soc. A 133, 60 (1931). Cited, not read.",
        "A.-S. Cretu, “Diagnosing Disagreements: The Authentication of the Positron 1931–1934”, arXiv:1910.06042, for the "
        "positron's history.",
        "L. H. Thomas, Nature 117, 514 (1926); J. Schwinger, Phys. Rev. 73, 416 (1948); W. E. Lamb, R. C. Retherford, "
        "Phys. Rev. 72, 241 (1947). Cited, not read.",
        "Measured values: X. Fan et al., Phys. Rev. Lett. 130, 071801 (2023) for g; S. R. Lundeen, F. M. Pipkin, Phys. Rev. "
        "Lett. 46, 232 (1981) for the 2S–2P gap. The 10,969.05 MHz splitting is the QED value used in examples/dirac_qed.",
        "The project's model results: CLAUDE.md, register entries H13, H21 and H23; book/09-the-electron-test-bench.md.",
        "Y. D. Chong, Quantum Mechanics III, section 5.2, “Dirac's Theory of the Electron”, Physics LibreTexts (CC BY-SA "
        "4.0), version of 1 May 2021. Read in full.",
        "G. Kron, “Electric Circuit Models of the Schrödinger Equation”, Phys. Rev. 67, 39–43 (1945): the network that the "
        "Dirac ladder extends. Tearing: G. Kron, Diakoptics, Macdonald (1963).",
    ], 1):
        r.small("[%d] %s" % (i, t))
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "dirac_1928_report.pdf"))
