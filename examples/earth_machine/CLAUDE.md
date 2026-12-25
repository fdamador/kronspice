# CLAUDE.md — examples/earth_machine (Earth as an electromagnetic machine)

Notes for Claude sessions working in this example. The repo's root CLAUDE.md
rules apply here too (standard prediction alongside any hypothesis, energy
ledger closes, hypotheses register in NOMENCLATURE/register).

## Goal
Model the Earth as an electromagnetic machine with Kron's machine theory in
kronspice, and write a paper. Three layers, then the links between them:
1. **Geodynamo** — Rikitake two-disk dynamo (two cross-coupled homopolar
   machines). <- DONE, with convergence, (μ, A) and paper107 studies
2. **Global atmospheric electric circuit** — thunderstorms charging the
   ionosphere to about 250 kV through leaky fair-weather air. <- DONE, with
   two-scale profile, land/ocean columns, storm generators
3. **Earth–ionosphere cavity** — Schumann resonances on a transmission line in
   colatitude. <- DONE, with frequency-dependent (two-height) ionosphere
4. **Links** — one network for layers 2 and 3; dynamo → conductivity through
   cosmic-ray shielding; one ledger. <- DONE (first pass)
5. **Stacked design** — the two disks on one axis, each in the other's coil
   (`stacked.go`). <- DONE
6. **Dynamo networks** — N disks, ring and all-to-all (`network.go`,
   layer 8), toward superchrons and pre-reversal weakening. <- DONE (first pass)
7. **Magnets** — NdFeB magnets under the disks to start and bias the
   machine (`magnet.go`, layer 9). <- DONE

Paper (Claude Docs): "The Earth as an Electromagnetic Machine: A Kron-Network
Approach" — https://claude.ai/artifact/KVPScKu6m7MaRCTeu7VEk3. A PDF export,
the figures and a README are kept in `reference/earth_machine/` (local:
`reference/` is git-ignored); re-export there whenever the draft changes.
Sections 1–12 (§6.1 = solar wind),
Figures 0–12 placed (§9 = stacked design, §10 = dynamo networks, §11 = magnets) and a coupling diagram, references. Figure numbers in the
paper follow reading order; the repo files keep their build order:
paper Fig. 4 = `fig6_reversal_statistics.png`, Fig. 5 = `fig7_paper107_studies.png`,
Fig. 6 = `fig4_global_circuit.png`, Fig. 7 = `fig5_schumann.png`,
Fig. 8 = `fig8_layers_linked.png`, Fig. 11 = `fig11_networks.png`,
Fig. 12 = `fig12_magnets.png` (Figs. 0–3, 9, 10 match).

## Files
- `main.go` — layer 1: two machine elements N1, N2 (shafts as mechanical nodes,
  inertia C, torque G), RK4 twin, reversal statistics, trace books, four cases
  (co-rotating; disk 2 reversed; disk 2 reversed + coil 2 rewound; co-rotating
  + coil 2 rewound = Tesla's opposed fields). Params also carry K (feedback
  coil), GMod/Wd (torque modulation) and Speed (prescribed shaft speeds).
  Flags: `-layer 0–9`, `-t`, `-dt`, `-csv`, `-data DIR`, `-netdata DIR`, `-magdata DIR`.
- `kron_tensor.go` — layer 1 in Kron's tensors: `Params.Kron()` (primitive L, R,
  speed tensors G¹, G² on the circuit's six branches, connection tensor C,
  CᵀZC), `Full()` (frame (q1, q2, θ1, θ2): metric diag(L′, J), speed object
  Γ), `Rate` = rhs to 4e-15 (magnet branches as impressed currents), workless coupling, Christoffel = 0 (homopolar
  disk is non-holonomic); printed first at `-layer 1`. `kron_tensor_test.go`.
- `magnet.go` — layer 9: NdFeB magnets (Params Mag1/Mag2, MagCoRotate, MagJ,
  MagOff/MagTau): Amperian DC source through a disk sense winding + magnet
  element on shaft or frame (wf); MagnetCylinder flux (em.MutualCircles);
  magStat (start, reversals, polarity share, A); `-layer 9`, output
  `run_output_magnets.txt`. `magnet_test.go`.
- `magfig.go` — `-magdata DIR`: CSVs for Fig. 12 (mag_start, mag_sweep, mag_A,
  mag_starter; about 2 min); `viz/plot_magnets.py` draws `viz/fig12_magnets.png`.
- `studies.go` — task 2 (convergence, two-sample KS), task 3 ((μ, A), bootstrap
  KS vs exponential, precursor ratio, polarity record), task 4a–e.
- `atmosphere.go` — layer 2: 60 leaky shells (R ∥ C), storm source on the
  thermal channel, calibration σ0 = J/E0 and H, OP, switch-on vs exact ladder,
  Carnegie curve by AC at 1/day.
- `atmosphere2.go` — columns with any profile (numerical ∫dz/σ), two-scale
  profile, land/ocean, storm generators with R_up, R_down, R_cloud.
- `cavity.go` — layer 3: 181-band line in colatitude, Sturm-bisection modes vs
  Legendre, AC sweep (pole, equator), constant-height fit to mode 1.
- `cavity2.go` — two-height ionosphere: complex heights, complex mode solver,
  Nelder–Mead fit, ladder rebuilt per frequency (series R+L, shunt G+C).
- `solarwind.go` — layer 2 with the solar wind: magnetospheric generator
  (Mechanical channel, plasma flow) across dawn/dusk half-caps, Φ by Boyle
  et al. 1997 from the IMF, cap from the dipole's magnetopause
  (Chapman–Ferraro, k 0.88; sin²θc = R_E/R_mp), Pedersen R_P = 32/(9π³Σ_P);
  run with `-layer 2`, output `run_output_solarwind.txt`. `solarwind_test.go`
  (ladder round-off 1e-5: σ spans 12 decades, tolerances explained there).
- `coupled.go` — the links (Unified network, ElectricHeight, shielding chain).
- `ionosphere_nl.go` — layer 7: nonlinear (electron-heated) ionosphere, G(E) = G0/(1+(E/Ep)²),
  two transmitters at 7.8 and 14.3 Hz, four-wave products (2f2 − f1 = 20.8 Hz = mode 3);
  `-layer 7 -nldata DIR`, figure `viz/plot_ionosphere_nl.py`. <- DONE
- `stacked.go` — stacked design: StackedCouplings(gap) from em.MutualCircles /
  em.Nagaoka (homopolar geometry in disk radii), stackedCircuit (coils as
  inductors + Mutual, 1 nH sense windings along the loops, G01 = −M,
  G02 = −(K+KS)·M; loop current = +I(R), unlike side by side), gap and
  unequal-torque studies (`-layer 6`). `stacked_test.go`.
- `network.go` — layer 8: `Net` (N, ring/all-to-all, per-disk R, G, slow drive
  SlowA/SlowP), `Circuit()` (machine elements as in stacked.go: 1 nH windings,
  G[0][j] = −M·Fkj, coil L as an inductor per loop, loop current = +I(Rk)),
  RK4 twin, `Modes()` (symmetrical components of the steady state, closed
  form 2×2 per mode), `Stat` / `dipoleStats` (D = mean loop current:
  reversals, CV, longest/mean, bootstrap KS-exp, precursor, late-chron
  intensity, transition/mean, mid-chron |D| vs length, stationarity flag,
  longest chron's |D|). `network_test.go`. Output `run_output_network.txt`.
- `netfig.go` — `-netdata DIR`: CSVs for Fig. 11 (net_modes, net_traces,
  net_slow, net_chrons; same integrations as runNetwork, about 20 s);
  `viz/plot_network.py` draws `viz/fig11_networks.png`.
- `viz/plot_fluid.py` (Fig. 9, the machine as two eddies), `viz/plot_stacked.py`
  (Fig. 10, reads `viz/data/stacked_traces.csv`).
- `viz/paper_equations.py` — the paper's display equations (1)–(14) as numbered
  PNGs (ziamath + pymupdf from a scratch dir, not repo deps); the paper carries
  them as images because its PDF export prints LaTeX blocks as code. Inline
  symbols use the doc's subscript format. Output kept in `viz/eq/`, which
  `viz/make_report.py` also places in `earth_machine_report.pdf` (16 pages, solar wind in layer 2,
  with layers 8 and 9 and the Kron tensor subsection).
- `figdata.go` — CSVs for the figures (`-data viz/data`, about 7 minutes).
- `viz/plot_layers.py` — figures 4–8 from the CSVs (matplotlib; 300 dpi).
  `viz/fig0–3` are the earlier figures.
- `main_test.go`, `layers_test.go`, `studies_test.go` — tests (about 7 s).
- `run_output.txt` — output of `go run ./examples/earth_machine -t 1000`.
- `rikitake_reference.py` — the original SciPy reference.

## Model (layer 1)
`L İ1 = −R I1 + M ω1 I2 + K M ω1 I1`, `L İ2 = −R I2 + M ω2 I1 + K M ω2 I2`,
`C ω̇i = Gi(t) − M I1 I2 − K M Ii²`. All constants 1 ⇒ Rikitake, μ = 1, A = 1.
Disk i = machine element, winding 0 its radial path (L 1e-9), winding 1 the
OTHER loop's coil. The element books ω·G·i as a voltage DROP along a
winding: the cross term G[0][1] = +M reads as a source only because winding 1
runs against its loop, so the aiding self term is G[0][0] = −K·M (checked
against RK4 to 1.4e-3). Loop current = −ElementCurrent("Ri"). At the UIC
point (k = 0) the resistor currents are not yet the loop currents: skip k = 0
when comparing traces.

## Results
Layer 1
- Equilibrium I1² = golden ratio; neutral oscillation, period 4.20 = the floor
  of the intervals. Circuit, t 50–1000: 71 reversals, mean 12.17, CV 0.92.
- Convergence: RK4 t = 20 000, h 0.004 → 0.0005: 1385 → 1473 reversals; KS vs
  finest p = 0.01, 0.65, 0.88; circuit dt 0.02/0.01/0.005: p = 0.13/0.38/0.39.
- (μ, A): exponential rejected everywhere (bootstrap p ≤ 0.0025);
  longest/mean ≤ 6 (record ≳ 100); last swing before reversal 8–23 % above
  median (record: weakening); μ = 0.5, A ≥ 2 periodic.
- 4a reversal rate 0.03–0.14 (0.075 unmodulated), max near 0.8 ωn.
  4b growth (−R + M√(ω1ω2))/L exact. 4c K ≥ 0.125 locks polarity; K < 0 rare
  reversals, shafts driven by I² torque. 4d opposed fields: λ = −1 ± i, decays.
  4e machine = exact under dω/dt ≠ 0 (7e-6); inertial terms ≈ Ω/ω_c ≈ 1e-9.
Layer 2
- σ0 = 1.67e-14 S/m, H = 2.08 km; I = 1020 A, R = 244.9 Ω; Q = −5.42e5 C;
  half the balancing charge below 1.42 km; C_eff 2.17 F vs 0.076 F;
  R·C_eff = ε0/σ0 = 531 s for ANY profile; 255 MW; Carnegie lag 4.4 min.
- Two-scale: half below 0.72 km. Land/ocean: same E0 (108 V/m), J ∝ σ0.
  Storms: 23–72 % of the generator current reaches the ionosphere, 0.57–3.9 GW.
- Solar wind: global V_I unchanged (dawn/dusk ±u average out), polar J
  ±3 % quiet, ±12 % southward, ±24 % storm; Joule 2 GW (north) – 148 GW
  (south) – 1.26 TW (storm, upper estimate: Boyle does not saturate);
  wind inflow = Pedersen + 2u²/R to 2e-10; IMF north→south at the same wind ×22
  Joule (2.0 → 43.6 GW) at the same kinetic power; weaker dipole: bigger caps, less Joule.
Layer 3
- Ladder = Legendre to 4e-4, second order. Constant heights (fit n = 1):
  modes 2–5 up to 10 % low, Q ∝ f. Two-height fit: all five within 2 %,
  h_e 52.3 km, h_m 90.2 km at 8 Hz, Q2–5 = 4.7–4.2 (reported 4–6).
Links
- One network (61 bands × 40 shells): DC one ionosphere 249.6–250.3 kV;
  ELF peaks 7.2, 13.0, 18.9, 24.9, 30.9 Hz with no fitted h_e (8 % low);
  emergent h_e 45.6 km at 8 Hz.
- Shielding, q ×2 declared: V_I 250 → 177 kV, τ 531 → 376 s with no dipole.

Stacked
- KS = 0.519, KM = 0.387 at gap 0.53 r_o (= homopolar); circuit = RK4 1.2e-3.
- No gap reverses: self-coupling breaks the conservation of A = ω1 − ω2, A
  drains (gap 6: 0.005 by t = 1000) and the field locks. Unequal torques bring
  back only clock-like reversals (gap 0.53, δ 0.5: interval 3.87, CV 0.13).
  Same mechanism explains task 4c (aiding feedback coil locks).
- Bucking feedback coils (`stacked_feedback.go`, K = −KS, 2026-12-24): A held
  at 1 at every gap, but coil–coil coupling KM > ~0.035 still locks (KS = 0,
  A = 1: KM 0.03 → 318 reversals, 0.04 → 0); reversals return from gap 3 r_o
  (1307–1433 in t = 20 000, CV ≈ 1). Circuit at 4 r_o: 18 flips by t = 500,
  first at 179.07 (RK4 179.06), ledger residual −0.005 of 1247. Fig. 13
  (`viz/plot_stacked_feedback.py`, data from `writeFeedbackData`);
  animation `viz/stacked_feedback.gif` (`viz/animate_stacked_feedback.py`);
  sound `-sound DIR` (`sound.go`): I1 audified at 1 unit = 1 ms, 20 s WAVs
  with coils (1357 flips, buzz + thumps) and without (steady 215 Hz hum).
- Soft steel cores (`steel.go`, `steel_test.go`, 2026-12-24): saturating
  core Φ = Is·tanh(m/Is) + eddy shorted secondary (τe = L_c/Re), RK4 with
  ledger; air limit to 1.8e-3. Any steel locks the stacked machine (τe ≥ 0.01
  or Is ≤ 10): it settles to a steady current (default Is 2, τe 0.4: by
  t = 76); Is 20, τe 0.001: 36 reversals, settled by t ≈ 8300. Sound files
  stacked_feedback_steel(.wav, _light.wav). No circuit twin (Φ(m) coupling).

Dynamo networks (layer 8)
- N = 2 = Rikitake bit for bit (both topologies). kronspice vs RK4 3–8e-3 to
  t = 10, ledger 2e-6–2e-5 J.
- Symmetrical components: mode 0 = one Bullard disk, centre ±1.414i. Modes
  m ≠ 0 decay all-to-all (−0.50 … −0.67) → synchronize, locked for N ≥ 3;
  grow on the ring (+0.085 … +0.155) → reversals (N = 3 ring locks anyway,
  non-reversing attractor).
- Ring statistics: never exponential (p 0.003), longest/mean ≤ 12, no
  weakening (last swing ≥ 1, late 0.88–1.00), mid-chron |D| falls with
  chron length (ρ −0.4 … −0.8). Unequal drive (N = 4, δ 0.5): mean chron 39,
  transition 0.043 of a chron (Glatzmaier–Roberts/record shape).
- Slow drive Gk(1 + a sin 2πt/P) (declared): heterogeneous ring, a 0.5–0.7,
  P 10 000–30 000 → longest/mean 65–337, always at the drive minimum,
  lasting ~ the low half-cycle (set by the forcing): six superchrons per
  run, one per minimum, polarity 4 : 2 (not set by the forcing); superchron field
  0.60–0.74 of mean |D| (Tarduno 2001: strong). Rikitake 23, N = 5 ring 43.

Magnets (layer 9)
- No magnet from I = 0: never starts. Any Mag starts it (t 4.4 at 1e-4, 0.5
  at 1); magnets deliver 3e-27 J, drives pay all (ledger residual 2e-6).
- Left on: back torques M·I·Mag break A conservation, A → 0, polarity locks
  (Mag 0.01: 19 reversals then none; ≥ 0.03: none). Opposed magnets: A
  swings (±1 at 0.01, ±7 at 0.1), reversals 1.6–4× more frequent; ±0.01–0.3
  less regular (CV 1.4–1.5, fast flips down to 0.21 vs the free floor 3.45),
  ±1 clock-like (CV 0.33). Opposed starter slid away: A scrambled (−2.8 to
  +0.26), keeps reversing as a Rikitake machine of that A.
- Slid away (τ 1): reversals return only if A was not yet drained (Mag 0.01
  any t_off; 0.1 at t 5: 384); else stuck near equilibrium (plain Rikitake
  within ~0.2 of it never reverses).
- Stationary = co-rotating bit for bit; co-rotating MagJ 0.5 = C 1.5.
- N42 Ø50×10, 2 mm gap, 3000 rpm: 25 mV at the magnet edge, 14 mV at 50 mm.

## Engine issue (fixed)
At a UIC start with inconsistent winding ICs, the imposed point's powers
(currents routed through reference resistors) were integrated: −3.75e4 J
mismatch. `analysis/tran.go` now integrates the first interval at its right
end when the first point is imposed (backward-Euler start), with
`analysis/tran_uic_test.go` (fails without the fix: −3e4 J). Mismatch now
1.1e-5 J (4e-9 of the drive work). `Books` kept as an independent check.

## Declared (not measured) inputs — keep labelled
Boundary layer 1.5 km and free-air scale height 5 km; land/ocean σ0 1.0e-14 /
2.2e-14 S/m; storm resistances; unshielded ion production ×2; Q1 = 5 and the
measured Schumann frequencies 7.8, 14.3, 20.8, 27.3, 33.8 Hz (Sentman 1995).

## Next tasks
1. Layer 3: day–night asymmetry (non-zonal modes, 2-D sphere grid); lightning
   source spectrum and the H_φ spectrum a station records; fit to spectral
   peaks rather than mode frequencies; break the ζe/h_e0 trade-off of the fit.
2. Links: a measured upper-stratosphere conductivity profile in the unified
   network (does the emergent h_e reach 52 km?); latitude columns with their
   own cosmic-ray cutoff, so the shielding link acts band by band; a measured
   ion-production-vs-cutoff relation to replace the declared ×2.
3. Layer 1 (after layer 8): what makes the field weaken before a reversal
   and stay strong in a superchron — candidates: a dipole read through the
   coils' geometry (not the mean current), mutual inductance between coils,
   noise in the drive (seeded, declared), disks of unequal inertia (paper §10
   and Fig. 11 for layer 8 are done).
4. Paper: review pass by the author; the circuit diagram of the unified
   network (one band's column + series path) as a figure.

## Notes
- Layer 1 is dimensionless: no claim about reversal times in years.
- Figures at paper quality (300 dpi); matplotlib was run from a scratch venv,
  not a repo dependency.
- The full run takes several minutes (studies and the two-height sweep).
