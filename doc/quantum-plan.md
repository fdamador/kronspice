# Quantum mechanics in kronspice — plan

User question, 2026-12-11: "How can we add quantum mechanics into
kronspice?" This document is the answer as a staged plan. No code is
written yet; each stage below is a separate piece of work, done in order,
and each must pass its twin tests and close its ledger before the next
starts (CLAUDE.md §8, §9).

## Status (2026-12-12)

- **Q1 done** (`quantum/modes.go`): `quantum.Quantize` takes any lossless
  C, L, K netlist and returns its normal modes, levels ħω(n + ½), the
  zero-point and thermal ⟨Φ²⟩, ⟨V²⟩, ⟨Q²⟩ of every node, and the per-element
  energy. Nodes without capacitance are removed by Kron's reduction, and a
  node with no inductive path gives a free mode. The modal expansion
  equals the `.AC` phasors to 1e-13 away from poles and to 1e-9 within
  1e-6 of one. A single tank gives ΔΦ·ΔQ = ħ/2 exactly, and the energy
  ledger closes to 1e-16.
- **Nonlinear LC, one node** (`quantum/nonlinear.go`, a first step of Q3):
  `quantum.QuantizeNonlinear` takes kronspice's nonlinear capacitors
  q = Q(v) and inductors λ = Λ(i) (PWL or smooth). It builds H = E(Q) + U(Φ)
  from their co-energies and diagonalizes it in the oscillator basis, with
  a convergence check. Twins: the linear limit equals Q1 to 1e-10. A
  quartic inductor and its dual quartic capacitor agree with an independent
  DVR solver and with Hioe & Montroll's E₀ to 5e-11. At n = 20 the level
  spacing equals the frequency of kronspice's own transient of the same
  circuit to 5e-5 (Bohr's correspondence).
- **Q2 done** (`device/josephson.go`): the J element (`Jname n+ n- model
  [area] [IC=phase]`, `.model q jj(icrit= rn= cap=)`), RCSJ in OP, AC and
  transient. AC Josephson f = V/Φ₀ to 1e-6, RSJ ⟨V⟩ = R√(I² − I_c²) to
  1e-5, the first Shapiro step at fΦ₀ to 4e-6.
- **Q3 done** (`quantum/junction.go`): one junction in the charge basis
  (transmon against Koch et al. 2007, Cooper-pair box at degeneracy), and
  black-box quantization of many nodes on Q1's modes with exact
  displacement matrix elements of the cosine (rf SQUID equal to the
  oscillator-basis solver to 4e-15, transmon + resonator equal to an
  independent charge ⊗ Fock solver to 1.4e-8, fluxonium at Φ₀/2 against a
  DVR). Junctions on islands are detected and their basis kept in one well.
- **Q4 done in part** (`quantum/lossy.go`): `Losses` gives every mode its
  damping from each resistor (participation formula; equal to the exact
  complex frequencies of two coupled tanks to 3e-6 at Q ≈ 1000).
  `OpenNode` / `NewOpen` build the Davies–Lindblad master equation with
  each resistor as a Callen–Welton bath at its own temperature, and
  `Evolve` integrates it (RK4, deterministic) with Alicki's heat per
  resistor on the ledger (residual 4e-16). Twins: a coherent state's ⟨Φ⟩
  follows kronspice's own `.TRAN` ring-down to 1.2e-3 of Φ₀ at Q = 400
  (the O(1/2Q) term the secular approximation drops); a quartic oscillator
  relaxes to the Gibbs state of its own levels; a tank between a hot and a
  cold resistor carries ħω·κ_hκ_c/(κ_h + κ_c)·(n̄_h − n̄_c). Drives
  (2026-12-12): `OpenNode` turns the node's current sources (PULSE, SIN,
  EXP, PWL, DC) into H_d = −I(t)Φ, and the drive's work I·⟨V⟩ is its own
  ledger column. A parallel RLC (Q 50) driven at resonance from rest
  follows kronspice's `.TRAN` of the same netlist to 0.5 % of the
  amplitude, its steady drive power equals ½I₀²R to 0.03 %, and the
  ledger closes to 1e-14; a transmon driven at f01 Rabi-flops as
  sin²(Ωt/2) to 1.5e-3 (leakage 8e-4). Still to do: baths on multi-node
  nonlinear circuits.
- **Q5 done** (`quantum/tunnel.go`): layered barriers and wells with
  BenDaniel–Duke transfer matrices and a linear bias drop, Tsu–Esaki
  current, `Structure.Curve` as a kronspice N-type element, and
  `ShotNoise` (Blanter–Büttiker, Johnson to Schottky). Twins: rectangular
  barrier against the closed form to 1e-11; potential step; symmetric
  double barrier T = 1 at resonance, within 1.2 % of the finite-well level;
  Sharvin conductance to 2e-5; a 3/5/3 nm GaAs/AlGaAs RTD peaks at 0.15 V
  (where the level, pulled down by eV/2, meets the emitter) with NDR beyond,
  and the kronspice element carries the same current and only dissipates.
  Measured reference (2026-12-12): Wolak et al., *J. Appl. Phys.* 69,
  3345 (1991), three GaAs/AlAs RTDs. The coherent single-band model gives
  peaks 1.34, 1.52 and 2.07 × the measured room-temperature 140, 250 and
  200 kA/cm², with the thickest barrier lowest as measured, and misses the
  valley (model PVR 64–169 against 3.0–3.3), as expected of a model
  without scattering, well charge or Γ–X transport. Self-consistent
  Schrödinger–Poisson (`quantum/rtdsp.go`, `Device.Solve`): scattering
  states on a grid between doped contacts (Lent–Kirkner open boundaries,
  pivoted tridiagonal solve), the well's charge from them, Thomas–Fermi
  charge outside the barriers in equilibrium with each contact, Poisson by
  predictor–corrector Newton (3–11 iterations a point). Twins: the grid's
  T(E) equals the transfer matrix to 0.2 % at 0.02 nm; at zero bias no
  current, neutral contacts, net charge 2e-5 of the donors, symmetric band.
  Against Wolak (300 K, up-sweep): peaks 25, 41, 79 kA/cm² at 0.53,
  0.41, 0.55 V, i.e. 0.18, 0.16, 0.40 of the measured. (These replace the
  49, 82, 159 first recorded: the net current was counted once per
  contact; the NEGF twin below caught it.) The bias divides over the
  accumulation and depletion layers, so the peak voltage falls from
  ~1.0 V to ~0.5 V; the thin-barrier wafer comes closest.
  NEGF with scattering (`quantum/rtdnegf.go`, `Device.SolveNEGF`): Keldysh
  Green's functions on the same grid by the recursive algorithm, local
  k-summed self-energies on total-energy cells of ħω/18 in the
  self-consistent Born approximation (Anderson-mixed), with Pauli
  blocking; GaAs polar optical phonons (local coupling fitted to the
  Fröhlich emission rate at 2ħω) and acoustic phonons; the window holds
  12 nm of the emitter, whose notch states are filled by a 0.1 ps
  relaxation toward the emitter's Fermi level (Klimeck et al. 1995), and
  is self-consistent with Poisson. Twins: the recursive G^r, G^n equal
  the dense inverse to 1e-12; without scattering the current and density
  equal the scattering states' to 2e-5; at zero bias with scattering
  G^n = f·A to 1e-4 (blocking makes the Born fixed point the equilibrium
  one); with scattering the two sides' currents agree to 4e-4 and the
  heat left in the window equals the phonons' emission minus absorption
  (ħω each) to 0.5 %. Against Wolak (50 mV grid, up-sweep):

  | wafer | 300 K peak | ratio to measured | 300 K PVR | 77 K PVR (measured) |
  |---|---|---|---|---|
  | (i) 4.5/1.7 nm | 25.8 kA/cm² at 0.50 V | 0.18 | 4.6 | ≥ 7.3 (3.3) |
  | (ii) 5.1/1.4 nm | 45.4 kA/cm² at 0.40 V | 0.18 | 3.5 | 6.0 (3.1) |
  | (iii) 4.5/1.4 nm | 78.0 kA/cm² at 0.50 V | 0.39 | 4.0 | 7.6 (3.0) |

  Wafer (i) at 77 K: peak 37.7 kA/cm² at 0.55 V, current still falling
  at 0.75 V (5.15 kA/cm²), where the Born loop stops converging (600
  iterations), so its PVR is a lower bound. 77 K peaks: 37.7, 57.9,
  113.3 kA/cm². The valley is now captured to its order: phonon-assisted tunnelling
  brings the coherent PVR of 64–169 down to 3.5–4.6 at 300 K, and the
  77 K values are 2–2.5× the measured. The peaks do not move
  (scattering moves current from the peak into the valley); their 2.5–5×
  shortfall is the single-band, parabolic model's (Bowen et al. 1997
  need nonparabolicity in the AlAs barriers and the X valley to reach
  measured GaAs/AlAs peaks). Interface roughness in this local,
  momentum-randomizing form erases the negative resistance altogether
  (wafer (iii), Δ = 1 ML, Λ = 6 nm: 35, 99, 150 kA/cm² at 0.3, 0.6,
  0.9 V), because it turns transverse into longitudinal energy at no
  cost; it is off by default. Still to do: nonparabolic (two-band) barrier
  masses and the X valley for the peak, transverse-resolved roughness
  (momentum transfer q ≲ 2/Λ), and transient noise sources.
- **Q6 done** (`quantum/schrodinger.go`): the 1-D three-point lattice of
  Kron's network in time, solved natively by Crank–Nicolson and built as a
  kronspice circuit (`Lattice.Network`: capacitors for Re ψ and Im ψ,
  gyrator VCCS for H/ħ), whose stored energy ½C|ψ|² is the probability.
  Twins: free packet spreading to 1.3e-4; a harmonic coherent state over
  one period (⟨x⟩ 9e-4 of x₀, width 3e-4); a packet through a square
  barrier transmits Q5's transfer-matrix ∫|φ(k)|²T(k)dk to 4e-5; the
  kronspice `.TRAN` of the network equals the native solver (moments to
  1e-4) with probability kept to 4e-9 over 3000 steps. Two and three
  dimensions (`quantum/schrodinger3d.go`, `Grid`): Strang splitting, a
  Crank–Nicolson line solve per axis, and the same circuit form. A
  separable 2-D or 3-D run equals the product of 1-D runs to 3e-14; a
  3-D coherent state orbits an anisotropic well (ω 2, 3, 4 × 10¹⁴ s⁻¹) to
  the lattice's error; a non-separable r⁴ well's kronspice `.TRAN` equals
  the split solver to 1.5e-3 of the peak; ⟨L_z⟩ holds in a round well to
  4e-4 ħ. Still to do: drives.
- **Q7 done** (`evo/quantum.go`, `examples/transmon_topology`): the J
  element is a part kind of the topology genome (gene = junction area),
  and three objectives read the candidate's own spectrum:
  `qubit_frequency`, `qubit_anharmonicity` and `qubit_t1` (one node in the
  charge basis, otherwise black-box; T1 from `quantum.Losses`). From an
  island with a 1 GΩ environment, seed 1 grows two junctions on 86.8 fF:
  f01 5.0192 GHz, α −249.9 MHz, T1 86.8 µs. scqubits' `Transmon` with the
  same E_J, E_C, n_g gives the same f01 and α to 8e-15 and 2e-13
  (`quantum.TestScqubitsTwin`). Two-qubit coupling
  (`quantum/coupling.go`, `Exchange`; objective `qubit_coupling` with
  `node`, `node2`, `target_hz`): bare qubits keep the diagonal of C⁻¹ and
  L⁻¹, the coupled circuit is solved by black-box, and g is read from the
  avoided crossing f₂ − f₁ = √((f_a − f_b)² + 4g²). Two transmons on 4 fF
  give g = 125.107 MHz on resonance and 127.661 MHz detuned by 210 MHz,
  equal to an independent charge ⊗ charge solver to 1e-6 and within 4e-5
  of the transmon formula ½(C⁻¹)_ab/√((C⁻¹)_aa(C⁻¹)_bb)·√(f_af_b);
  inductive coupling scales as 1/L_c (halving L_c gives 1.995×). Limited to
  two single-node qubits on a three-node circuit (other circuits return
  `ErrCoupling`). Through a resonator bus or any other nodes
  (`quantum/bus.go`, `BusExchange`; objective `qubit_bus_coupling`):
  every node is solved on its own and coupled in their product space;
  g_eff is half the closest approach as qubit b's critical current is
  tuned (as measured, Majer et al. 2007). On direct coupling it equals
  black-box `Exchange`'s splitting at the same point to 1e-5; through a
  bus with no direct capacitor it equals the second-order
  (Schrieffer–Wolff) exchange, bus path plus the small direct term the
  capacitance network leaves, to 0.06 % (bus at 8 GHz, g_eff 0.334 MHz)
  and 0.26 % (6 GHz, 0.999 MHz). Charge dispersion
  (`qubit_charge_dispersion`, single-node qubits): the f01 swing with
  offset charge, approaching Koch's eq. 2.17 as E_J/E_C grows (0.78,
  0.85, 0.89 of it at 31, 62, 123).
- **Q8 done** (2026-12-18, `quantum/optics`, `examples/quantum_optics`):
  quantum optics as circuit parts. A truncated multi-mode Fock space with
  dense operators; a linear optical network (beam splitters, phase
  shifters, loss to a sink mode) composed as Kron's change of frame
  U = Uₙ⋯U₁ and applied to photon-number states exactly by permanents
  (Ryser); sources (Fock, coherent, two-mode squeezed vacuum, the type-II
  SPDC polarization pair with its multi-pair terms, heralding); detectors
  (photon counters and threshold detectors with efficiency and dark
  counts, Bell-analyzer correlation). A general Lindblad solver (`Master`:
  any H, jumps and drives, RK4, steady state from the Liouvillian, Alicki
  heat per channel and the drive's work, ledger residual ≤ 1e-13). Lines
  and cavities: Kron's λ/2 and λ/4 ladders quantized by `Quantize` (modes
  equal the closed-form ladder dispersion to 1e-10, Σ V_zpf² = ⟨V²⟩), a
  qubit at any node with ħg_k = q·V_zpf,k, and the multimode
  Jaynes–Cummings Hamiltonian. Twins against QuTiP 5.4.0 (damped detuned
  JC trajectory 6.6e-11 and steady state 1e-9; driven cavity 1e-9; SPDC
  CHSH 1e-11; heralded photon 1e-10) and Qiskit 2.6.3 (Bell correlators
  1e-13, dual-rail interferometer 1e-14), numbers from
  `internal/golden/ref/quantum_optics_ref.py`. Found on the way: with
  threshold detectors and coincidence post-selection the SPDC Bell test's
  S rises above 2√2 as multi-pair emission grows (2.85 at r = 0.3), the
  detection loophole, reproduced identically by QuTiP. Still to do:
  frequency-resolved photons (time bins, dispersion), Gaussian-state
  (covariance) methods for large squeezed networks, quantum trajectories
  for big Hilbert spaces, and losses of a line taken from its own
  resistors through `Losses`.

## 1. Where the project stands

Quantum mechanics already appears in kronspice, but only inside examples:

| Example | What it does |
|---|---|
| `kron_schrodinger`, `light_hydrogen`, `quantum_circuit_demo` | Kron 1945 time-independent Schrödinger networks: H atom, H₂⁺ bond, eigenvalues as resonances |
| `hydrogen_poles` | Kron's radial network with spin–orbit; Lyα, fine structure, 21 cm |
| `dirac_qed` | Dirac equation + QED as the standard electron (g = 2, anomaly) |
| `zpf_hydrogen`, `fdamador_neutrino` (Part 4) | Zero-point (Callen–Welton) noise of a resistor driving an LC tank, ledger closed |
| `photon_electron` (pumps) | Orthodox single-electron tunnelling master equation (Pothier 1992 pump) |
| `quantumtricity`, `kron/gauge.go` | U(1) and SU(3) lattice gauge fields on Kron's network (H22) |

None of the engine packages (`device`, `analysis`, `kron`, `evo`) knows
about ħ. The plan makes quantum mechanics an engine capability while
keeping the solver core real and complex (§3b rule 3).

## 2. Status in the register

Quantum mechanics is **standard physics**, not a hypothesis. It enters as
standard models with cited sources, on by default where used, and becomes
the computed standard prediction beside H13, H21, H23, H24, H28, H31, H32,
H44 and H45, several of which today quote it rather than compute it.

## 3. The central idea: Kron's node frame is circuit quantization

In Kron's node-pair frame (§3a, `kron/node.go`) the unknowns are node
potentials. Integrating them in time gives node fluxes Φ_n = ∫V_n dt. The
circuit's Lagrangian is then

```
L = ½ Φ̇ᵀ C Φ̇ − U(Φ),      U = ½ Φᵀ L⁻¹ Φ  (+ −E_J cos(2πΦ/Φ₀) per junction)
```

with C the node capacitance matrix and L⁻¹ the inverse-inductance matrix —
exactly Kron's Y' = Aᵀ Y A split into its ω² and ω⁰ parts. The conjugate
charges are Q = C Φ̇, and canonical quantization [Φ_n, Q_m] = iħ δ_nm gives

```
H = ½ Qᵀ C⁻¹ Q + U(Φ)
```

(Devoret, "Quantum fluctuations in electrical circuits", Les Houches 1995;
Burkard, Koch & DiVincenzo, *PRB* 69, 064503, 2004; Vool & Devoret,
*Int. J. Circ. Theor. Appl.* 45, 897, 2017). So any netlist kronspice can
read already defines its quantum Hamiltonian; no new input language is
needed. Kron's tearing carries over: a torn piece is a subsystem, the
interconnection is the coupling Hamiltonian.

## 4. Package placement

A new package `quantum/`:

```
cmd → evo → analysis → solver → device → circuit
             ↘ quantum ↗            (reads circuit, uses kron's node frame and gonum)
```

`quantum` imports `circuit`, `kron` and gonum (`mat` with `CDense` for
Hermitian work, `mat.EigenSym`), and returns results through
`output.Result` like `kron`. `solver` and `device` never import it. Every
quantum result keeps its classical twin (same circuit through MNA).

## 5. Stages

### Q1. Quantize linear LC networks

- Build C and L⁻¹ from the circuit through Kron's node frame; eliminate
  nodes without capacitance (Kron's reduction, 1939 Ch. X).
- Normal modes: generalized eigenproblem L⁻¹ x = ω² C x; levels
  Σ ħω_k (n_k + ½); zero-point fluctuations ΔΦ_n, ΔQ_n per node; thermal
  occupation at the element's temperature (thermal port).
- Report the zero-point energy per mode as stored energy, never as inflow.
- **Twins:** mode frequencies equal the `.AC` resonances to 1e-9; ΔΦ²,
  ΔQ² equal the integral of the Callen–Welton spectrum of a lightly damped
  tank (`zpf_hydrogen`); one LC gives ħω/2 and √(ħZ/2) exactly.

### Q2. Josephson junction element

- New device with phase variable φ, current I_c sin φ, voltage
  (Φ₀/2π) dφ/dt, Φ₀ = h/2e; RCSJ model (shunt R and C) for the classical
  transient; `.model` card type `JJ` (the letter `J` is SPICE's JFET, so it
  is not taken over); element syntax to follow WRspice / JoSIM where it
  does not clash.
- Full port set (§3.1); thermal port carries the shunt resistor's heat.
- **Twins:** AC Josephson f = 2eV/h (K_J = 483 597.848 4 GHz/V, H22);
  Shapiro steps at V = n f Φ₀ under RF drive; plasma frequency
  √(2πI_c/Φ₀C); Stewart–McCumber hysteresis vs β_c. Golden twin against
  JoSIM (MIT licence; check before use) since ngspice has no junction.

### Q3. Spectra of nonlinear circuits

- From Q1's Hamiltonian with junction terms: charge basis for transmon and
  Cooper-pair box, flux grid or harmonic basis for fluxonium and rf-SQUID;
  offset charge n_g as a declared input.
- **Twins:** transmon E₀₁ and anharmonicity against Koch et al., *PRA* 76,
  042319 (2007) (Mathieu closed form); spectra against scqubits (BSD-3,
  numbers only); a weak junction reduces to Q1's linear mode.

### Q4. Open systems and the quantum ledger

- Lindblad master equation dρ/dt = −i[H, ρ]/ħ + Σ D[L_k]ρ, with rates from
  the circuit itself: a resistor's Re Y(ω) at the transition frequency
  (Caldeira–Leggett; Purcell through Kron's driving-point admittance),
  temperature from the thermal port.
- Drives from the circuit's own sources (SIN, PULSE) as time-dependent H.
- Ledger: power into the system Tr(ρ ∂H/∂t), heat to each bath
  Tr(D_k[ρ] H) (Alicki, *J. Phys. A* 12, L103, 1979), stored ⟨H⟩; residual
  checked like every ledger. Deterministic integrator only (§1 goal 5).
- **Twins:** T1 of a qubit coupled to a resistor equals the
  Fermi-golden-rule value; a weakly driven oscillator's ⟨Φ⟩ equals the
  classical `.TRAN` response; thermal steady state equals Gibbs.

### Q5. Tunnelling devices

- Esaki tunnel diode and resonant-tunnelling diode: I(V) from the
  Tsu–Esaki formula with transmission by transfer matrix through a
  declared band profile; the result becomes a smooth N-type element
  (`device/behavioral.go` path) whose negative-slope power is
  model-supplied, as now.
- Quantum shot noise S_I = 2eI coth(eV/2kT) for transient noise runs.
- **Twins:** transfer-matrix T(E) against the analytic rectangular and
  double barrier; RTD peak voltage against a published device.

### Q6. Time-dependent Schrödinger on Kron's network

- Extend `kron_schrodinger`'s network to the time domain: ψ split into
  real and imaginary parts gives a lossless network with gyrator coupling;
  trapezoidal integration is Crank–Nicolson, so unitary.
- Probability is the conserved quantity on the ledger (norm to round-off);
  energy ⟨H⟩ conserved without drive.
- **Twins:** free Gaussian packet spreading √(1 + (ħt/2mσ²)²); tunnelling
  probability through a square barrier vs Q5's transfer matrix; harmonic
  coherent state stays coherent; eigen-resonances equal the 1945 network.

### Q7. Into the genetic algorithm

- Objectives: qubit frequency, anharmonicity, T1 from the circuit's own
  loss, charge-noise dispersion, coupling between two qubits.
- Genome: the existing value and topology encodings with the JJ element
  added to the part library.
- **Done when:** a transmon-like circuit with a target E₀₁ and
  anharmonicity grows from a fixture, and its spectrum matches scqubits.

## 6. Rules carried over

- Every stage ships with unit tests, a twin against the classical path or
  a published value, a benchmark, and the SPDX header (§8).
- No panics: a Hamiltonian that is unbounded below, a basis that has not
  converged, or a singular C returns a typed error the GA can penalize.
- Truncation (basis size, grid) is reported with every spectrum, and
  results are checked for convergence by doubling it.
- Zero-point energy is stored energy, not an energy source: a ledger that
  shows net energy from it is a bug (§1, H24, H25).

## 7. Open choices for later

- Element syntax for the junction (WRspice `B` clashes with kronspice's
  behavioral `B`).
- Whether Q6 couples to `em/fdtd.go` (Maxwell–Schrödinger) — out of scope
  until Q6 passes on its own.
- Whether `quantum/` uses tearing from the start or only after Q4.
