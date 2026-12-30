# higgs_field: the Higgs field as a circuit

A review of PiFerret's YouTube short "What the Higgs Boson Really Is (It's Not
What Gives You Weight)" (K5uEwbojO50, 25 December 2026), with each of its steps
rebuilt as a circuit. This is standard physics. Part 10 sets the field's vortex
beside Tewari's space-vortex electron (register entry H13). The short was read through its captions, description
and still frames.

The paper is [higgs_field_report.pdf](higgs_field_report.pdf).

## Run

```bash
go run ./examples/higgs_field                                   # about 40 s; output in run_output.txt
go run ./examples/higgs_field -data examples/higgs_field/viz/data   # also writes the figures' CSV files
go test ./examples/higgs_field
python examples/higgs_field/viz/plots.py                        # figures (matplotlib)
python examples/higgs_field/viz/make_report.py examples/higgs_field/higgs_field_report.pdf   # paper (reportlab)
```

## Results

Scale: 1 GeV of mass = 1 kHz of ringing, 1 GeV of field = 1 µWb.

| Part | Circuit | Result |
|---|---|---|
| 1 Hat | three branches in delta, each C ∥ iron-core coil i = aφ + bφ³ ∥ negative coil | energy of the Mexican hat, equal round the valley to 1e-15 |
| 2 Fall | nudged off the peak in 12 directions | ends at 1.000000 v where it was nudged; heat = energy drop to 3e-5 |
| 3 Boson | ringing across the valley | 125.12 kHz (125.13 GeV); falls as 1 − ¾(A/v)² |
| 4 Free motion | along the valley | no lowest frequency; a balanced three-phase voltage |
| 5 Passive hat | C ∥ L ∥ Josephson junction at phase π | valley for β > 1, ripple below 1 % of the depth up to β = 1.2 |
| 6 Higgs mechanism | valley motion tied to an electric-field rail, 24 cells | massless alone, one shared mass when tied; formula to 1e-9 |
| 7 W, Z, photon | capacitors 1/g², 1/g′², three coils 4/v² | W 79.83 (measured 80.36, −0.66 %, tree level); Z put in; photon massless |
| 8 Atom | Kron's 1945 network with the electron's mass scaled | radius ∝ 1/mass; 0.192 MeV gives 0.141 nm; unbound below about 1/20 of the real mass |
| 9 Weight | quark masses against the proton | 0.96 % (lattice QCD puts the share tied to u, d, s masses at 9 %) |
| 10 Vortex | sheet of 20 × 20 hats, field wound once round the middle | a void opens by itself; matches the round vortex to 0.005 v; unwound, no void |

## Tewari's void (H13)

The same mechanism, a wound flow that must leave a hole, with the same law
(twist, or speed, times distance constant). It does not support his electron: the
Higgs vortex is a line 2.2 × 10⁻¹⁸ m across, not a sphere of 4.0 × 10⁻¹³ m; its
core is space with the field at zero, not a hole in space; at the measured boson
mass it is unstable (James, Perivolaropoulos & Vachaspati 1992); and his
g = 1.875 against the measured 2.0023 is untouched by it. The sheet has no W or Z
field.

## Review of the short

Its numbers are right. Four points to add:

- The real field has four components. The short, and Parts 1 to 5 here, show two.
- "About 1 %" of your weight is the sum of the quark masses. Lattice QCD (Yang
  et al. 2018) ties 9(2)(1) % of the proton's mass to the u, d and s masses.
- Without the field, the strong force alone would still give the W and Z about
  28 and 32 MeV (Quigg & Shrock 2009). The electron would have none.
- The real ringing lasts about 2.2 × 10⁻²² s.

## Counterarguments

The paper gives each with its source and our answer.

- Against the circuit: shared equations are a formal likeness, not shared physics
  (Fraser & Koberinski 2016); the Higgs field's symmetry breaking is not an event
  in time, so Part 2's fall is only a picture; the boson, Z and electron masses
  are inputs.
- Against the usual story: a local gauge symmetry cannot break by itself
  (Elitzur's theorem; Friederich 2012, Lyre 2008, reply by Borsboom & De Haro
  2026); how to divide the proton's mass is debated.
- Against the theory: the hat's shape is loosely tested (self-coupling −0.71 to
  6.1 times the prediction, ATLAS + CMS 2026); the couplings are not explained;
  neutrino masses, the hierarchy problem and vacuum stability are open; CDF's
  2022 W mass disagrees with CMS and the theory.

## Limits

- The circuits obey the same equations as the field, so agreement checks the
  reasoning and the engine. It is not new evidence about the particle.
- Inputs from measurement: field strength (from G_F), boson mass, Z mass,
  1/α(M_Z), electron mass. Outputs: the W mass and the mixing angle.
- The circuits are classical: no particle counts, decays or loop corrections.
- The negative coil of Parts 1 to 4 is an ideal active part. Part 5 replaces it
  with passive parts, without noise, junction spread or quantum effects.

## Files

- `hat.go` Parts 1 to 5, `vortex.go` Part 10, `gauge.go` Parts 6 and 7, `atom.go` Part 8, `main.go`
- `export/` netlists and KiCad schematics. The hat and vortex circuits start (the vortex
  netlist is a 2 × 2 sheet) from set
  initial conditions and have no DC operating point (coils and capacitors form a
  closed ring), so their results sheets say the operating point could not be
  computed; run them as transients.
- `viz/` figures, their data and scripts

## Sources

The paper's list has 35 numbered references. The main ones:

- PDG 2026 gauge and Higgs boson summary table; PDG 2025 electroweak review; PDG
  2024 quark summary table.
- Y.-B. Yang et al., Phys. Rev. Lett. 121, 212001 (2018), arXiv:1808.08677.
- C. Quigg, R. Shrock, Phys. Rev. D 79, 096002 (2009), arXiv:0901.3958.
- D. Pekker, C. M. Varma, arXiv:1406.2968; P. W. Anderson, Phys. Rev. 130, 439 (1963).
- G. Kron, Phys. Rev. 67, 39 (1945).
