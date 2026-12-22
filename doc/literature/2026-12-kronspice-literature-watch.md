# KronSpice literature watch — December 2026

Run: 2026-12-01 (scheduled task, unattended). Search window **2026-10-25 → 2026-12-01**
(since the October report), plus a short "Missed or background" section for
earlier items that the October run did not list and that bear on the register.

Read before searching: CLAUDE.md §1 (register H1–H53), §3f, §3k, §6, and
`doc/literature/2026-10-kronspice-literature-watch.md`.

**Nothing in CLAUDE.md or the code was changed.** Proposed edits are in the
last section, for review.

State of the project relative to the October report: H47 has taken up the
Minotti–Modanese and Iadicicco–Modanese–Verolino work (rotating gated disc,
step 4) and the energy theorem / box S-modes (step 2). §3k tier 2 still lists
only Jack, van Vlaenderen and Hively, has four gates, and the Monstein–Wesley
bullet still says "Later Comment and Reply in EPL"; §6 has none of the 2026
extended-electrodynamics papers. The October proposal of a new "H13" for the
observer-split source is obsolete (H13 is now Tewari; the content lives in H47).

---

## Summary table

| # | Item (date) | Bears on | Effect | Usable numbers |
|---|---|---|---|---|
| 1 | Rentzber, Howard, Minotti, Pinchuk, Modanese — *SL modes of extended electrodynamics in perfectly conducting **cavities** and trapped modes of divergence cleaning* (arXiv 2610.33953, Oct 2026) | H8, H47 step 2; §3k tier 2; `em/fdtd.go` divergence handling | **Extends / bounds** | Full TE/TM/SL level tables for rectangular, circular, coaxial cavities; mode-count theorem; critical cleaning damping τ* ≈ 0.092 a/v for a cube |
| 2 | *Quaternionic Maxwell Green Function* (arXiv 2611.35341, 26 Nov 2026; authors not read) | §3c quaternion form; `hyper/`; H2 | **Extends** (method) | Point-charge and oscillating-dipole fields, quaternion stress tensor — analytic checks |
| 3 | C. F. Driscoll — *Geometric electromagnetic field equations for particles with charge and dipole spin* (APS DPP 2026 poster, Chicago, 2–6 Nov 2026) | §3b `hyper/ga`; H23/H44 (spinning-particle pictures) | **Extends** (alternative algebra; weak evidence) | none usable |
| 4 | S. Carneiro — *Dual symmetry breaking and magnetic charge screening* (arXiv 2609.25324, 21 Sep 2026) — missed in October | H2, H3; `em/duality.go` | **Bounds** (a reason free magnetic charge is unseen) | none (qualitative) |
| 5 | F. Minotti, G. Modanese — *Optical and magnetic penetration depths under a modified electromagnetic coupling in charged bosonic condensates* (arXiv 2605.20499 v3; *Physics Open* 2026, DOI 10.1016/j.physo.2026.100500) — background | H47 (AB-electrodynamics in superconductors) | **Bounds** (its own test cannot discriminate) | λ_mag/λ_L = 1/√2 predicted; Nb, YBCO, MgB₂, Ba(Fe,Co)₂As₂ data |
| 6 | R. Vieira dos Santos — *Beyond the Lorenz gauge: probing a Stueckelberg scalar in the electric Aharonov–Bohm effect* (arXiv 2605.08148 v2, 1 Jun 2026) — October's "read next run" lead | H8, H47 | **Extends** (proposed discriminating test) | phase signature 1 − cos ωT vs sin ωT |
| 7 | M. E. Paulus, D. A. Gentile (US Navy) — US 12,525,711 B1, *Antennas with baluns for transmitting and receiving scalar longitudinal waves* (granted 13 Jan 2026) — background | H8, H9; §3k tier 3; `examples/` antenna models | **Claim** (no quantitative data) | geometry only: 0.1 cm gap, λ/2 sections, λ/4 sphere |
| 8 | N. Graneau — *Direct measurement of longitudinal EM forces in wires* (Cambridge Open Engage, 12 May 2026; **retracted by the author**) — background | §3k tier 1 boundary; Ampère-force claims | **Bounds** (claim withdrawn: thermal expansion) | none |

**New in window: 3 items (1–3).** Missed or background: 5 items (4–8).

Searched with **no new item in the window**: Bearden / MEG replications;
Meyl scalar/vortex waves and critiques; Monstein & Wesley replications or
critiques; Biefeld–Brown thrust in vacuum; Giardino (no new electrodynamics
paper); Jack's temporal field; van Vlaenderen; Hively (no new paper; see item 7
for a 2026 patent citing him); Kron / diakoptics / TAN (Maurice, Ravelo groups —
nothing new found; two power-systems diakoptics papers listed as leads);
multipactor; Tesla bifilar / helical-line coils; spark-gap recovery in water mist
or fog.

Search limits this run: the arXiv monthly listing for physics.class-ph
(2026-11) and the arXiv abstract pages for 2611.35341 and 2610.33953 were
rate-limited; details for those come from the arXiv HTML render (item 1) and an
index page (item 2). The APS page for the Phys. Rev. E humidity lead failed to
load.

---

## New items (in window)

### 1. SL modes in perfectly conducting cavities; trapped modes of divergence cleaning

N. Rentzber, J. Howard, F. O. Minotti, A. Pinchuk, G. Modanese, "Scalar-Longitudinal
Modes of Extended Electrodynamics in Perfectly Conducting Cavities and Trapped
Modes of Divergence Cleaning," arXiv:2610.33953 [physics.class-ph], Oct 2026
(companion to arXiv:2610.28916, the waveguide paper in the October report).
<https://arxiv.org/abs/2610.33953> · <https://arxiv.org/html/2610.33953>

*Summary.* The closed-cavity version of the October waveguide paper. With the
Lorenz condition dropped and C dynamical, a perfectly conducting cavity with
C = 0 on its wall keeps its ordinary TE/TM spectrum unchanged and adds an SL
family (B = 0, E along ∇C) whose frequencies are the Dirichlet eigenvalues of
the volume; in uniform cavities each SL level coincides with a TM level of the
same indices. A counting theorem puts at least three electromagnetic modes
below the first SL mode (exactly three in a cube). The same equations describe
the "trapped" modes of hyperbolic divergence cleaning, solved exactly for any
cleaning speed v and damping time τ, with a closed-form optimum damping.

*Critique on record (in the paper).* The authors state they do not claim the SL
sector exists in nature; with charge-conserving matter and C = 0 initially, C
stays zero, so a resonator search is in effect a test of local charge
conservation. The conserved quadratic form is not claimed to be the physical
energy. The physical-conductor condition ∂C/∂n = 0 couples the sectors and
removes separate SL modes — deferred to a later paper. Because SL and TM
frequencies coincide in uniform cavities, a frequency measurement alone cannot
reveal the scalar sector.

*Bears on.* H8; H47 step 2 (already reports "box S-modes at the TM cutoff");
§3k tier 2; `em/fdtd.go` / `em/tlm.go` divergence cleaning; §3a.1 Kron cavity network.
*Effect.* **Extends** (exact benchmark set) and **bounds** (no SL excitation
from conserved sources; frequency coincidence makes resonance spectroscopy
non-discriminating).
*Validation numbers* (ωa/c; arithmetic of the first two rows re-checked here):

| Cavity | Lowest TE | Lowest TM | Lowest SL |
|---|---|---|---|
| Rectangular (a, 0.75a, 0.5a) | 7.0248 | 5.2360 | 8.1789 |
| Circular, L = 2a | 2.4202 | 2.4048 | 2.8724 |
| Coaxial b = 2a, L = 2b (ωb/c) | 2.0743 | 6.2461 | 6.4406 |

Coax TEM levels ωb/c = pπ/2 (1.5708, 3.1416, …). Four EM modes lie below the
first SL level in the rectangular case; TM₀₁₀ and the twofold TE₁₁₁ in the
circular case. Optimal (critical) cleaning damping 1/(2τ*) = v√λ₁, i.e.
τ* ≈ 0.092 a/v for a cube of side a.

### 2. Quaternionic Maxwell Green function

"Quaternionic Maxwell Green Function," arXiv:2611.35341 [math-ph], 26 Nov 2026
(authors not read: abstract page rate-limited; information from an index page).
<https://arxiv.org/abs/2611.35341>

*Summary.* Writes Maxwell's eight real equations as one first-order equation in
complex quaternions (Pauli-matrix form, after Edmonds) and builds a retarded
source-to-field representation from its Green function; the associated scalar
Green function yields the scalar and vector potentials together. Worked cases:
a moving point charge, the full oscillating electric dipole, and the
quaternionic Maxwell stress tensor; a separate commuting phasor unit keeps the
harmonic phase apart from the field's own complex structure.

*Bears on.* §3c quaternion form (`G = ∇A = S + F`); `hyper/`; H2 (a quaternion
Green function is the natural place to add magnetic sources, though the index
summary does not mention them).
*Effect.* **Extends** (method). No new physics claim.
*Validation use.* The dipole and moving-charge solutions are analytic targets
for the quaternion path in `em/`; the "separate phasor unit" is directly
relevant to keeping AC phasors and the quaternion imaginary units apart in the
`hyper` layer (§3b ground rule: solver core real/complex).

### 3. Geometric field equations for particles with charge and dipole spin (poster)

C. F. Driscoll (UCSD), "Geometric Electro-Magnetic Field Equations for Particles
with Charge and Dipole Spin," poster, APS Division of Plasma Physics meeting,
Chicago, 2–6 Nov 2026. <https://nnp.ucsd.edu/geoloccau2/DPP26_PosterSep_GeometricMaxwell.pdf>

*Summary.* Proposes retarded "Maxwell" equations for force and torque between
moving particles carrying bound charge and dipole spin, written in a Grassmann
extension algebra (three vectors plus a point), which the author argues is
needed because Cl₃ and vector algebra cannot represent 3D particles with spin.
Reinterprets the photon as a pair of counter-propagating spherical waves and
proposes a CPH symmetry in place of CPT. Electric charge enters as a monopole;
"no monopole spin."

*Critique.* A conference poster, not peer-reviewed; extracted text is partly
garbled and units are inconsistent (lengths labelled pm that match fm values).
No published critique found.
*Bears on.* §3b (`hyper/ga` algebra choice); H23, H44 (spinning-charge electron pictures).
*Effect.* **Extends** (alternative algebra). Weak; record only.

---

## Missed or background (before the window)

### 4. Magnetic-charge screening in dual electrodynamics (H2, H3)

S. Carneiro, "Dual symmetry breaking and magnetic charge screening,"
arXiv:2609.25324 [hep-th], 21 Sep 2026. <https://arxiv.org/abs/2609.25324>

Adds electric and magnetic Higgs scalars to a Lagrangian dual electrodynamics
with Mandelstam non-local potentials. In the vacuum where only the magnetic
scalar condenses, the field equations stay local, the electric interaction is
Coulombic, and the magnetic sector is massive, so magnetic charge is screened
(Swieca sense) while electric charge is not; Dirac quantisation survives.
**Bounds** H2/H3: gives a standard-physics reason why dual-symmetric equations
can hold with no long-range magnetic charge seen — a counterpart worth stating
beside `em/duality.go`. Qualitative; only the abstract was read.

### 5. Penetration depths under modified (AB) coupling (H47)

F. Minotti, G. Modanese, "Optical and magnetic penetration depths under a
modified electromagnetic coupling in charged bosonic condensates,"
arXiv:2605.20499 (v3), *Physics Open* (2026), DOI 10.1016/j.physo.2026.100500.
<https://arxiv.org/abs/2605.20499>

The extra diamagnetic coupling of their AB-electrodynamics condensate model
doubles the inverse-square screening length and the optical weight, giving
λ_mag = λ_L/√2. Since optical and magnetic depths keep the same ratio in both
theories, the authors note the comparison checks data consistency but cannot
discriminate. Compiled data: Nb λ_opt ≈ 44 nm vs λ_mag ≈ 29 nm (different
samples), YBCO λ_mag ≈ 0.117 µm vs λ_opt 0.15–0.24 µm, Ba(Fe,Co)₂As₂ ratio
1.38 ± 0.14, MgB₂ ratio ≈ 1 (against the trend). An automated (Pith) review of
v2 calls the √2 a postulate and notes an internal frequency inconsistency
(√2 ω_c vs ω_c/√2). **Bounds** H47's superconductor route: same model family
as EPJC 86, 593, but no discriminating laboratory number yet.

### 6. Stueckelberg scalar in the electric AB effect (H8, H47)

R. Vieira dos Santos, "Beyond the Lorenz Gauge: Probing a Stueckelberg Scalar in
the Electric Aharonov–Bohm Effect," arXiv:2605.08148 (v1 3 May, v2 1 Jun 2026).
<https://arxiv.org/abs/2605.08148>

If ∂·A is a physical field coupled to matter, an electron interferometer around
a time-varying potential picks up a phase ∝ (1 − cos ωT) in addition to the
standard electric-AB term ∝ sin ωT, so a frequency sweep separates them;
proposes single-electron interferometry with picosecond timing. No numerical
bound. **Extends** H8/H47 with a test that does not require a charge-conservation
anomaly at the source — a contrast to items 1 and the October papers, worth
checking in the PDF before relying on it.

### 7. US Navy patent: scalar-longitudinal-wave antennas (H8, H9)

M. E. Paulus, D. A. Gentile (assignee: US Navy), US 12,525,711 B1, "Antennas with
baluns for transmitting and receiving scalar longitudinal waves, and methods of
use," filed 10 Apr 2024 (priority 10 Apr 2023), granted 13 Jan 2026; also
US 2026/0018783 A1. <https://patents.google.com/patent/US12525711>

Monopole with a split centre conductor (0.1 cm gap, λ/2 sections), a balun on
the shield opening toward the tip, all inside a λ/4-radius spherical
transmitter; driven by impulses (possibly a resonant spark system); claims
SLW communication through water between vehicles. Cites Hively's US 9,306,527
and Hively & Loebl, *Physics Essays* (2019). Test results are qualitative
E-field-scanner images (less radiation from the balun region than a
conventional dipole balun); no field strengths, ranges or attenuation figures.
A patent grant is not evidence the effect exists. **Bears on** H9 (ball-in-sphere
geometry close to Monstein–Wesley) and §3k tier 3: the geometry can be modelled
in `em/fdtd.go` with the standard prediction (near-field and common-mode
current on the shield) beside any tier-2 model.

### 8. Longitudinal (Ampère) force in wires — retracted

N. Graneau, "Direct Measurement of Longitudinal Electromagnetic (EM) Forces in
Wires," Cambridge Open Engage working paper, v1 12 May 2026, retracted at the
author's request. <https://www.cambridge.org/engage/coe/article-details/6a02e6454770e67d92dabc84>

Claimed axial wire expansion under DC beyond thermal, pinch and
electromigration effects; a repeat with a thinner thermocouple removed the
anomaly and the wire responded identically to current and to external heating.
**Bounds**: a recorded null on longitudinal Ampère forces, useful as a note
under tier 1 (longitudinal *forces* in conductors are a separate claim from
longitudinal *waves*).

---

## Cross-cutting observation

Item 1 closes the cavity case the October waveguide paper opened, and both
reach the same conclusion: with ideal walls and conserved charge the scalar
sector is silent, and with a real conductor (∂C/∂n = 0) it couples but no
separate SL mode exists. Item 6 is the first proposal seen that tests ∂·A
through a phase in matter rather than through an anomalous source — worth
reading in full, because if it holds it gives `em/scalar/` a discriminating
observable that does not depend on Λ ≠ 0. Item 7 is the first 2026 hardware
disclosure for SLW antennas and is close enough in geometry to Monstein–Wesley
to share a simulation.

---

## Proposed register and spec updates

None applied. For review:

1. **§1, H47 status** — add to step 2: "exact cavity benchmarks (Rentzber et al.,
   arXiv:2610.33953): SL levels = Dirichlet eigenvalues; rectangular
   (1, 0.75, 0.5)a lowest SL ωa/c = 8.1789, circular L = 2a 2.8724, coax
   b = 2a, L = 2b 6.4406; ≥ 3 EM modes below the first SL mode." Add to theory:
   "Minotti & Modanese, *Physics Open* 2026 (λ_mag = λ_L/√2; not discriminating)".
2. **§1, H8 row** — add to "Modeled / tested in": "phase test of ∂·A without an
   anomaly source (Vieira dos Santos, arXiv:2605.08148) — to read and model".
3. **§1, H9 row** — add "related hardware: US 12,525,711 B1 (US Navy, 2026),
   SLW monopole in a λ/4 sphere; no quantitative data". Carry over the October
   proposal still open: critiques Rębilas 2008, partial replication Butterworth
   et al. 2013.
4. **§1, H2/H3 rows** — add standard counterpart: "magnetic charge can be
   screened while electric is not (Carneiro, arXiv:2609.25324)".
5. **§3k tier 2** — still open from October: add Ohmura (1956), the
   Aharonov–Bohm electrodynamics family (Minotti & Modanese), Rentzber 2026
   and Sautbekov 2026; add gate 5 (declare Λ source, scalar wall condition
   C = 0 or ∂C/∂n = 0, and energy theorem per run). Add: "In uniform cavities SL
   and TM frequencies coincide; frequency alone cannot reveal the scalar sector
   (2610.33953)."
6. **§3k validation cases** — add the three-cavity TE/TM/SL table above and the
   mode-count check (cube: exactly three EM modes below SL₁).
7. **`em/fdtd.go` / §3a.1 note** — if a divergence-cleaning option is added, use
   the trapped-mode exact solution and critical damping τ* = 1/(2v√λ₁)
   (≈ 0.092 a/v, cube) as its test.
8. **§3k tier 3, Monstein–Wesley bullet** — replace "Later Comment and Reply in
   EPL" with explicit citations (Rębilas 2008; Butterworth et al. 2013) and add
   a sub-bullet: model the US 12,525,711 antenna geometry alongside the ball
   antennas, with shield common-mode current in the standard prediction.
9. **§3k tier 1** — one line: "Longitudinal Ampère forces in wires: Graneau
   2026 claim retracted (thermal expansion)."
10. **§3c / `hyper/`** — cite arXiv:2611.35341 for the retarded quaternion
    Green function; its moving-charge and oscillating-dipole fields as analytic
    checks; its separate phasor unit as the pattern for keeping AC phase and
    quaternion units apart.
11. **§6 References** — add items 1, 2, 4–7 (marked *hypothesis source*,
    *method* or *critique*), and the October items 1–5 not yet there
    (2610.28916, 2608.19405, 2608.26839, 2608.21403; GRG 58, 106 is already
    cited in H47), plus Hively & Loebl, *Physics Essays* (2019) and T. Ohmura,
    *Prog. Theor. Phys.* 16 (1956) — both citations to be verified before adding.

---

## Unverified leads (check next run)

- arXiv physics.class-ph listing for Nov 2026 — not read (rate-limited); rerun
  for EED/AB items after 2610.33953.
- "Collective modes and screening in an electric–magnetic dual plasma,"
  arXiv:2606.27404 — H2/H3; seen in search only.
- "Diakoptics Method for Calculating Generalized Parameters of Large Power
  Systems," *Eng* 7(4), 163 (MDPI, 2026) — §3a; date and content not verified.
- "Extending the Principles of Diakoptics to Power Flow Analysis,"
  *Energy Systems Research* (2026-02) — §3a; not verified.
- Carried over from October, still unverified: J. Phys. D multipactor/SEE
  adsorption paper (10.1088/1361-6463/ae8fe3); OSTI 3577308 (multipactor DMD);
  Phys. Rev. E humidity breakdown (10.1103/h4xn-4kvy, page failed to load);
  SPIE 14136 141362J (high-altitude, high-humidity gaps); J. Phys. D EAD grid
  thruster vs pressure (10.1088/1361-6463/ae251d).

## Sources

- https://arxiv.org/html/2610.33953
- https://arxiv.org/abs/2611.35341 · https://globalresearchspace.com/space?star=https%3A%2F%2Farxiv.org%2Fabs%2F2611.35341
- https://nnp.ucsd.edu/geoloccau2/DPP26_PosterSep_GeometricMaxwell.pdf
- https://arxiv.org/pdf/2609.25324 · https://pith.science/paper/2609.25324
- https://pith.science/paper/2605.20499
- https://arxiv.org/abs/2605.08148
- https://patents.google.com/patent/US12525711
- https://www.cambridge.org/engage/coe/article-details/6a02e6454770e67d92dabc84
