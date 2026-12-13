# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""PDF report for examples/zeta_resonance (the Riemann zeta zeros as circuit resonances).

python3 examples/zeta_resonance/viz/plot_zeta.py
python3 examples/zeta_resonance/viz/make_report.py examples/zeta_resonance/zeta_resonance_report.pdf

Numbers come from examples/zeta_resonance/run_output.txt and the CSVs in data/
(the summary statistics are read from data/ratio_summary.csv).
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "internal", "pdfreport"))
from kronreport import Report  # noqa: E402


def fig(name):
    return os.path.join(HERE, name)


def summary():
    with open(os.path.join(ROOT, "data", "ratio_summary.csv"), newline="") as f:
        return {int(float(r["set"])): (float(r["mean"]), float(r["sem"]), int(float(r["n"])))
                for r in csv.DictReader(f)}


def build(out):
    s = summary()

    def rr(k):
        m, e, _ = s[k]
        return f"{m:.3f} ± {e:.3f}"

    r = Report("examples/zeta_resonance", "The Riemann zeta zeros as circuit resonances",
               "The nontrivial zeros of ζ(s) computed from scratch, put on an LC ladder as resonances, and "
               "compared with circuits by their spacing statistics. Standard mathematics: no physical claim, "
               "no register entry, no test of the Riemann hypothesis.",
               "CLAUDE.md §3a.1",
               "zeros below t = 3000; ladder of 50; networks of 200 nodes")

    r.h1("Summary")
    r.p("Kron wrote eigenvalue problems as electric networks whose resonances are the eigenvalues (<i>Phys. Rev.</i> "
        "67, 39, 1945). This example applies that to the most studied list of numbers in mathematics, the heights "
        "t<sub>k</sub> of the zeros ρ = ½ + it<sub>k</sub> of the Riemann zeta function, and asks what a circuit can "
        "and cannot say about them.")
    r.bullets([
        "<b>The zeros:</b> 2,469 zeros below t = 3000 from Hardy's Z(t); the first ten match Odlyzko's tables to "
        "1.4×10<super>−14</super>, and the counts N(100) = 29 and N(1000) = 649 are exact.",
        "<b>A ladder that rings at them:</b> an LC chain built by a Lanczos inverse step has the first 50 zeros as "
        "its resonances; kronspice's AC analysis finds all 50, the worst within 4.9×10<super>−9</super> in height.",
        "<b>What that does not mean:</b> the same construction holds any list of numbers (a control list returns to "
        "2.8×10<super>−14</super>), so the ladder carries the zeros without explaining them.",
        f"<b>What a circuit does say:</b> the zeros' spacings follow GUE statistics (mean spacing ratio "
        f"&lt;r&gt; = {rr(1)} above t = 1000; GUE 0.600). Random L–C networks are reciprocal and GOE "
        f"({rr(2)}; GOE 0.531). With gyrators they become GUE ({rr(3)}). A circuit that behaved like the zeros "
        "would need non-reciprocal elements.",
    ])

    r.h1("1. The zeros")
    r.p("ζ(s) is computed by Euler–Maclaurin summation, the Riemann–Siegel θ(t) by its Stirling series, and "
        "Hardy's function Z(t) = e<super>iθ(t)</super>ζ(½ + it), which is real for real t (Edwards 1974, "
        "§6.4–6.5). The zeros on the critical line are the sign changes of Z, found on a 0.05 grid and refined by "
        "bisection to double precision.")
    r.figure(fig("hardy_z.png"), "Figure 1. Hardy's Z(t) for 10 < t < 60 with its 15 zeros; the first three heights "
             "labelled.")
    r.table([
        ["Check", "Result"],
        ["first ten zeros against Odlyzko's tables", "worst |Δt| = 1.4×10<super>−14</super> (a few units in the "
         "last place)"],
        ["N(100), N(1000) (Odlyzko)", "29 and 649, exact; no close pair skipped by the scan"],
        ["N(3000) − (θ(3000)/π + 1)", "+0.353, the S(T) term of the Riemann–von Mangoldt formula"],
    ], [0.45, 0.55])

    r.h1("2. A ladder that rings at the zeros")
    r.p("Given distinct numbers λ<sub>k</sub> and weights w<sub>k</sub>, a Lanczos recursion on diag(λ) started "
        "from w gives the tridiagonal (Jacobi) matrix with those eigenvalues (de Boor & Golub 1978). The matrix maps "
        "onto an LC chain: 1 µF from every node to ground, series inductors 1/(κb<sub>i</sub>) between neighbours, "
        "and ground inductors carrying the rest of each diagonal entry. A shift keeps every inductor positive, so "
        "the resonances are ω<sub>k</sub><super>2</super> = κ(t<sub>k</sub> + shift)/C. With equal weights every "
        "mode shows equally at node 1, where a 1 A AC source drives the chain. A conductance at every node gives "
        "Q = 10<super>6</super>, and each ground inductor has a series resistance of Q = 10<super>9</super>, "
        "which the DC operating point needs because the inductors form loops through ground.")
    r.figure(fig("ladder_circuit.png"), "Figure 2. The ladder: C, a ground inductor LG and a loss resistor RG at "
             "every node, series inductors LS between neighbours, a 1 A AC source at node 1. "
             "netlists/zeta_ladder.cir is the 50-node circuit as a SPICE netlist.")
    r.figure(fig("ladder_values.png"), "Figure 3. The Jacobi matrix built from the first 50 zeros, and the "
             "inductors it becomes (series 28–184 µH, ground 11–109 µH).")
    r.figure(fig("ladder_ac.png"), "Figure 4. Top: kronspice's AC driving-point impedance over 19–62 kHz; every "
             "peak sits on the frequency of a zero (orange). Bottom: Foster's reactance over the first five modes, "
             "rising through each antiresonance between the poles, as for any lossless one-port.")
    r.figure(fig("ladder_errors.png"), "Figure 5. How exactly the zeros come back: from the network's own matrix "
             "(Sturm bisection), and from the AC peaks found by golden-section search and mapped back to heights.")
    r.p("<b>The control.</b> The same construction applied to 50 arbitrary distinct numbers returns them to "
        "2.8×10<super>−14</super>. Any real spectrum has such a ladder, so building one for the zeros encodes them "
        "and nothing more. It says nothing about whether every zero lies on the critical line, which is what the "
        "Riemann hypothesis asserts.")

    r.h1("3. What a circuit does say: spacing statistics")
    r.p("Montgomery (1973) conjectured, and Odlyzko (1987) confirmed numerically, that the zeros are spaced like the "
        "eigenvalues of large random complex Hermitian matrices, the Gaussian Unitary Ensemble (GUE). In physics GUE "
        "is the class of systems without time-reversal symmetry; real symmetric matrices (GOE) are the class with "
        "it (Bohigas, Giannoni & Schmit 1984). A lossless network of L and C is reciprocal, so its node matrix is "
        "real symmetric. A gyrator breaks reciprocity, the circuit form of breaking time reversal.")
    r.p("With gyrators the node equation is (K − ω<super>2</super>C)v + jωΓv = 0, Γ antisymmetric. With "
        "S = (K/C)<super>½</super> its resonances are the positive eigenvalues of the Hermitian matrix "
        "[[0, S], [S, jΓ/C]], which is real when Γ = 0. On a six-node network with gyrators kronspice's AC peaks "
        "fall on that matrix's frequencies to 1.9×10<super>−9</super>, so the matrix and the circuit are the same "
        "object. The statistic is &lt;r&gt;, the mean of r = min(s<sub>n</sub>, s<sub>n+1</sub>)/max(s<sub>n</sub>, s<sub>n+1</sub>) over consecutive spacings s, which needs no unfolding "
        "(Atas et al. 2013): Poisson 0.386, GOE 0.531, GUE 0.600.")
    r.table([
        ["Spectrum", "&lt;r&gt;", "Ratios", "Nearest"],
        ["zeros, t < 1000", rr(0), str(s[0][2]), "GUE"],
        ["zeros, 1000 < t < 3000", rr(1), str(s[1][2]), "GUE"],
        ["12 random networks of 200 nodes, L and C", rr(2), str(s[2][2]), "GOE"],
        ["the same with gyrators (g up to 3·ω<sub>m</sub>C, ω<sub>m</sub> the network's mean angular frequency)", rr(3), str(s[3][2]), "GUE"],
    ], [0.50, 0.18, 0.12, 0.20])
    r.figure(fig("ratio_summary.png"), "Figure 6. &lt;r&gt; with standard errors against the three reference values "
             "(dashed).", width_frac=0.95)
    r.figure(fig("ratio_dist.png"), "Figure 7. The distributions of r against the surmises of Atas et al.: "
             "reciprocal networks follow GOE, networks with gyrators and the zeros follow GUE.")
    r.figure(fig("spacings.png"), "Figure 8. The zeros' nearest-neighbour spacings, unfolded by θ(t)/π, against "
             "the Wigner surmises. Kolmogorov–Smirnov distance: Poisson 0.315, GOE 0.108, GUE 0.040.")
    r.p("GUE is nearest but not exact at these heights: the zeros' &lt;r&gt; sits about 0.017 above 0.600, and the "
        "Kolmogorov–Smirnov distance to GUE is 0.040 rather than zero. Low zeros differ from the GUE limit by "
        "finite-height corrections that vanish only slowly (Bogomolny et al. 2006).")
    r.p("<b>Reading.</b> A circuit whose resonances behaved like the zeros would need non-reciprocal elements. "
        "This is the circuit form of a remark by Berry and Keating (1999): an operator whose eigenvalues are the "
        "zeros (the Hilbert–Pólya idea), if one exists, cannot be time-reversal invariant. It is a consistency "
        "statement, and it proves nothing about the zeros.")

    r.h1("Appendix: the Smith chart")
    r.p("The ladder is a lossless one-port, apart from the small loss added to keep the peaks finite. By Foster's "
        "reactance theorem its driving-point impedance is purely reactive, so on the Smith chart it stays on the "
        "rim, going once round per resonance–antiresonance pair. The 50 resonances give 50 laps of the same circle, "
        "which shows only that the network is lossless. The zeros are in where the resonances fall in frequency, "
        "which Figure 4 shows directly, so the report does not use the Smith chart beyond this check.")
    r.figure(fig("smith.png"), "Figure 9. The driving point of the 50-zero ladder on the Smith chart (z<sub>0</sub> "
             "= 1 Ω): all 2,062 sweep points have |Γ| ≥ 0.995, the remaining 0.5 % being the deliberate loss.",
             width_frac=0.55)

    r.h1("How to run")
    r.code("go run ./examples/zeta_resonance          # about 20 seconds\n"
           "go run ./examples/zeta_resonance -quick   # about 2 seconds\n"
           "go test ./examples/zeta_resonance\n"
           "python examples/zeta_resonance/viz/plot_zeta.py\n"
           "python examples/zeta_resonance/viz/make_report.py examples/zeta_resonance/zeta_resonance_report.pdf")

    r.h1("Sources")
    r.bullets([
        "H. M. Edwards, <i>Riemann's Zeta Function</i>, Academic Press, 1974, §6.4–6.5.",
        "A. M. Odlyzko, tables of zeros of the Riemann zeta function; <i>Math. Comp.</i> 48, 273, 1987.",
        "H. L. Montgomery, \"The pair correlation of zeros of the zeta function,\" <i>Proc. Symp. Pure Math.</i> "
        "24, 181, 1973.",
        "M. V. Berry, J. P. Keating, \"The Riemann zeros and eigenvalue asymptotics,\" <i>SIAM Rev.</i> 41, 236, 1999.",
        "E. Bogomolny, O. Bohigas, P. Leboeuf, A. G. Monastra, <i>J. Phys. A</i> 39, 10743, 2006.",
        "Y. Y. Atas, E. Bogomolny, O. Giraud, G. Roux, <i>PRL</i> 110, 084101, 2013.",
        "O. Bohigas, M.-J. Giannoni, C. Schmit, <i>PRL</i> 52, 1, 1984; T. Kottos, U. Smilansky, <i>PRL</i> 79, "
        "4794, 1997; O. Hul et al., <i>PRE</i> 69, 056205, 2004.",
        "C. de Boor, G. H. Golub, <i>Linear Algebra Appl.</i> 21, 245, 1978; G. H. Golub, C. F. Van Loan, "
        "<i>Matrix Computations</i>, §8.3–8.5, §9.1.",
        "G. Kron, \"Electric circuit models of the Schrödinger equation,\" <i>Phys. Rev.</i> 67, 39, 1945.",
    ])
    r.build(out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "zeta_resonance_report.pdf"))
