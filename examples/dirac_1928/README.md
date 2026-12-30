# Dirac 1928: a review of "The Quantum Theory of the Electron"

P. A. M. Dirac, *Proc. R. Soc. A* 117, 610–624 (1928), read in full and
checked equation by equation. Standard physics, not a hypothesis. The
report is [dirac_1928_report.pdf](dirac_1928_report.pdf).
[dirac_qed](../dirac_qed) computes the same electron with modern methods.

```
go run ./examples/dirac_1928 -viz examples/dirac_1928/viz   # a few seconds
go test ./examples/dirac_1928
python3 examples/dirac_1928/viz/plots.py
python3 examples/dirac_1928/viz/make_report.py examples/dirac_1928/dirac_1928_report.pdf
```

![Hydrogen's n = 2 levels](viz/levels.png)

## What was found

- **The paper's equations hold.** The matrices of p. 614 are exact, and
  all 11 operator equations hold to 1e-14 on random four-component
  polynomials (`algebra.go`). That is a test on examples, not a proof.
- **g = 2 is there, though Dirac never writes g.** The moment is eh/2mc
  (p. 619) and the spin ½h (p. 620), with his h = ħ.
- **Two sign errors are printed.** Eq. (1) lacks a minus sign on its time
  term; eq. (3) has it. Eq. (27) does not follow from (26). It should
  read χ = B^(+½)χ₁ and −[jV′/Bhr − ½V″/Bh + ¾(V′/Bh)²]. His conclusions
  do not depend on either. Both are in the Royal Society's own copy
  (doi:10.1098/rspa.1928.0023). A short search found no earlier correction.
- **His first approximation is good for l ≥ 1:** within 0.3 MHz of the
  exact levels to n = 4. For S states (28) gives zero and misses 2S by
  21,901 MHz, because putting in V = e²/cr drops a term that acts only at
  the nucleus.
- **The n = 2 splitting** is 29.20 GHz in Gordon–Klein, 10.95 in Dirac
  and 10.97 in QED.
- **The half of the solutions he set aside** cannot be ignored at high
  momentum: a sudden kick of mc leaves 15 % of the electron in them.

## Beside a modern textbook

`textbook.go` checks Y. D. Chong, *Quantum Mechanics III*, section 5.2
(Physics LibreTexts), against the paper. It reaches the same
matrices and moment by removing the two small components instead of
squaring, so Dirac's imaginary electric moment never appears. Two slips:
(5.2.15) and (5.2.16) lack a factor c, and the spinors u_k and v_k of
(5.2.34) overlap by v/c. The perpendicular partner of u_k is v_−k.

## Dirac's hydrogen atom as a Kron circuit

`ladder.go` builds the radial pair of p. 622 as a ladder, extending Kron's
1945 Schrödinger network. With x = r/a0, e the energy below mc² in Hartree,
ψβ = x^(−j) v and ψα = α x^j i:

```
dv/dx =  [2 + α²(e + 1/x)] x^(2j) i     series coils
di/dx = −[e + 1/x] x^(−2j) v            capacitors (1/x) and coils (e < 0) to ground
```

![The ladder](viz/ladder.png)

It is driven at one frequency and e is an element value, as Kron did; a
level is a setting of e at which it resonates.

- **Levels:** all nine for n = 1 to 3 agree with the exact Dirac values to
  0.004 MHz, cell size extrapolated to zero. A point charge of 92 gives
  0.741134627 mc², exact to nine digits.
- **Fine structure sits in the series coils.** Without their α² part all
  n = 2 levels coincide. The α²e piece moves them together (+2,737.31 MHz);
  the α²/x piece makes the whole splitting.
- **The current is the small pair ψα.** The energy in the α² part of the
  coils is its share of the electron, (1 − E/mc²)/2.
- **The rejected solutions are a backward-wave line:** below −mc² the
  series coils become capacitors and the capacitors to ground become coils.
- **Five solutions agree to 6e-14 Hartree** on a coarse network: ladder
  reduction, Kron's node and mesh forms, tearing at 2.15 a0 (one
  interconnection equation), and kronspice's MNA on the dual network.

It is Dirac's equation in another form, so it adds no physics, gives no
2S–2P gap, and is no bench design: the coil changes are about 1 part in
40,000. Netlists and KiCad schematics are in `export/` (dual form, coils
and capacitors exchanged; `KRONSPICE_EXPORT=1 go test` rewrites them).

## Not read

Dirac's Part II (*Proc. R. Soc. A* 118, 351, 1928), and the 1928
solutions of Gordon and Darwin, are cited only. The report's source list
says which works were read.
