# zeta_resonance — the Riemann zeros as circuit resonances

The nontrivial zeros of the Riemann zeta function put on circuits as
resonances, and what a circuit can and cannot say about them. This is
standard mathematics: it makes no physical claim, has no entry in the
hypothesis register, and does not test the Riemann hypothesis.

```
go run ./examples/zeta_resonance          # about 20 seconds
go run ./examples/zeta_resonance -quick   # about 2 seconds
go test ./examples/zeta_resonance
```

Output: [run_output.txt](run_output.txt), `data/zeros.csv` (the 2,469 zeros
below t = 3000) and the CSVs behind the figures, `netlists/zeta_ladder.cir`
(the ladder of Part 2, which also opens in ngspice).

Report: [zeta_resonance_report.pdf](zeta_resonance_report.pdf), with nine
figures in `viz/`. To rebuild it after a run:

```
python examples/zeta_resonance/viz/plot_zeta.py
python examples/zeta_resonance/viz/make_report.py examples/zeta_resonance/zeta_resonance_report.pdf
```

## Part 1. The zeros

ζ(s) by Euler–Maclaurin summation, the Riemann–Siegel θ by its Stirling
series, and Hardy's Z(t) = e^{iθ(t)}ζ(½ + it), which is real for real t.
The zeros are the sign changes of Z on a 0.05 grid, refined by bisection
(`zeta.go`; Edwards 1974, §6.4–6.5).

| Check | Result |
|---|---|
| first ten zeros against Odlyzko's tables | worst 1.4×10⁻¹⁴ |
| N(100), N(1000) (Odlyzko) | 29, 649 (both exact; no close pair skipped by the scan) |
| N(3000) − (θ(3000)/π + 1) | +0.353, the S(T) term of Riemann–von Mangoldt |

## Part 2. A ladder that rings at the zeros

A Lanczos inverse step (de Boor & Golub 1978) turns the first 50 zeros into
a tridiagonal (Jacobi) matrix with equal weights. The matrix maps onto an LC
chain: 1 µF to ground at every node, series inductors 1/(κ·b_i) between
neighbours, and ground inductors carrying the rest of the diagonal. A shift
keeps every inductor positive, and ω_k² = κ(t_k + shift)/C (`ladder.go`).
These are Kron's eigenvalue networks (Phys. Rev. 67, 39, 1945): an
eigenvalue is a resonance.

| Check | Result |
|---|---|
| the network's own matrix, Sturm bisection | zeros back to 2.8×10⁻¹⁴ |
| kronspice AC at the driving point, golden-section peaks (Q = 10⁶) | all 50 resonances, within 4.9×10⁻⁹ in height |
| control: the same construction on an arbitrary list of 50 reals | back to 2.8×10⁻¹⁴ |

The control is the point. Any list of distinct real numbers has such a
ladder, so the ladder carries the zeros without explaining them. Building it
says nothing about whether every zero lies on the critical line.

## Part 3. What a circuit does say: spacing statistics

The zeros' spacings follow the statistics of complex Hermitian random
matrices, the Gaussian Unitary Ensemble (GUE): Montgomery's pair correlation
(1973), confirmed numerically by Odlyzko (1987). GUE is the class without
time-reversal symmetry. A lossless circuit of L and C is reciprocal: its node
matrix is real symmetric, in the GOE class. A gyrator breaks reciprocity, the
circuit form of breaking time reversal.

With gyrators the node equation is (K − ω²C)v + jωΓv = 0, Γ antisymmetric.
With S = (K/C)^½ its frequencies are the positive eigenvalues of the
Hermitian matrix [[0, S], [S, jΓ/C]], which is real when Γ = 0 (`stats.go`).
The statistic is the mean spacing ratio ⟨r̃⟩, which needs no unfolding
(Atas et al. 2013): Poisson 0.3863, GOE 0.5307, GUE 0.5996.

| Spectrum | ⟨r̃⟩ | Nearest |
|---|---|---|
| zeros, t < 1000 (649) | 0.616 ± 0.008 | GUE |
| zeros, 1000 < t < 3000 (1,820) | 0.618 ± 0.005 | GUE |
| 12 random networks of 200 nodes, L and C only | 0.519 ± 0.007 | GOE |
| the same with gyrators (g up to 3·ω̄C) | 0.614 ± 0.006 | GUE |

The zeros' unfolded spacings, by Kolmogorov–Smirnov against the Wigner
surmises, are 0.315 from Poisson, 0.108 from GOE and 0.040 from GUE.
GUE is nearest but not exact at these heights: low zeros differ from the
GUE limit by finite-height corrections that vanish only slowly (Bogomolny
et al. 2006), and the zeros' ⟨r̃⟩ sits above 0.5996 accordingly.

A twin check ties the matrix to the circuit. On a 6-node network with
gyrators, kronspice's AC peaks fall on the Hermitian matrix's frequencies to
1.9×10⁻⁹.

**Reading.** A circuit whose resonances behaved like the zeros would need
non-reciprocal elements. That is the circuit form of the Berry–Keating
remark: an operator whose eigenvalues are the zeros (Hilbert–Pólya), if one
exists, cannot be time-reversal invariant. It is a consistency statement and
proves nothing about the zeros.

## Sources

- H. M. Edwards, *Riemann's Zeta Function*, Academic Press, 1974,
  §6.4–6.5 (Euler–Maclaurin, Riemann–Siegel θ).
- A. M. Odlyzko, tables of zeros of the Riemann zeta function; "On the
  distribution of spacings between zeros of the zeta function," *Math.
  Comp.* 48, 273, 1987.
- H. L. Montgomery, "The pair correlation of zeros of the zeta function,"
  *Proc. Symp. Pure Math.* 24, 181, 1973.
- M. V. Berry, J. P. Keating, "The Riemann zeros and eigenvalue
  asymptotics," *SIAM Rev.* 41, 236, 1999.
- E. Bogomolny, O. Bohigas, P. Leboeuf, A. G. Monastra, "On the spacing
  distribution of the Riemann zeros: corrections to the asymptotic result,"
  *J. Phys. A* 39, 10743, 2006.
- Y. Y. Atas, E. Bogomolny, O. Giraud, G. Roux, "Distribution of the ratio
  of consecutive level spacings in random matrix ensembles," *PRL* 110,
  084101, 2013.
- O. Bohigas, M.-J. Giannoni, C. Schmit, *PRL* 52, 1, 1984 (chaos and GOE);
  T. Kottos, U. Smilansky, *PRL* 79, 4794, 1997, and O. Hul et al., *PRE*
  69, 056205, 2004 (networks as quantum graphs).
- C. de Boor, G. H. Golub, "The numerically stable reconstruction of a
  Jacobi matrix from spectral data," *Linear Algebra Appl.* 21, 245, 1978;
  G. H. Golub, C. F. Van Loan, *Matrix Computations*, §8.3–8.5, §9.1.
- G. Kron, "Electric circuit models of the Schrödinger equation," *Phys.
  Rev.* 67, 39, 1945.
