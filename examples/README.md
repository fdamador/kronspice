# Examples

Every example is a self-contained program (or an `evolve` config) that uses
the engine on one question, with the energy ledger on and the standard
prediction stated beside any hypothesis. Each folder has its own README with
the construction, the results and the sources. This file is the index.

**Rule.** When a new example is added, add a row here in the right group,
with one sentence of scope, the CLAUDE.md section or register hypothesis it
serves, and how to run it.

Run commands are given from the repository root. Config-driven experiments
run through `go run ./cmd/evolve -config examples/<name>/config.json`;
the rest through `go run ./examples/<name>`, and all have
`go test ./examples/<name>`.

## Genetic algorithm experiments

| Example | Scope | CLAUDE.md | Run |
|---|---|---|---|
| [rc_lowpass_values](rc_lowpass_values) | Fixed RC topology; evolve two E-series values for a 1 kHz cutoff. The first GA example (M5). | §4, M5 | config |
| [rectifier_filter](rectifier_filter) | Half-wave rectifier; evolve the filter for mean output voltage and ripple (M4 diode, Newton). | §4, M4 | config |
| [negative_resistance_gain](negative_resistance_gain) | A resistive divider asked for gain: evolution with signed values finds negative resistance; its power is booked as model-supplied, never as inflow. | §3c, §4 | config |
| [amplifier_gain](amplifier_gain) | 2N3904 common-emitter stage; eight standard values evolved for 30 dB gain, 100 Hz to 200 kHz, bias targets (M7). | §4, M7 | config |
| [filter_topology](filter_topology) | Low-pass filter grown from an empty embryo by the topology genome; mask objective and parsimony (M8). | §4, M8 | config |
| [amplifier_topology](amplifier_topology) | 20 dB amplifier grown from a rail, a source and a load with R, C and 2N3904 parts; active-bias objective; direct encoding, Koza's developmental encoding with MAP-Elites, and Kron's connection-tensor encoding; with ECE2 parts allowed (H48) a two-part amplifier powered by model-supplied power. | §4, M8 | config |
| [transmon_topology](transmon_topology) | A superconducting qubit grown from one island and a 1 GΩ environment with capacitors and Josephson junctions, scored on its own spectrum: f01 5.019 GHz, α −249.9 MHz, T1 86.8 µs. | quantum plan Q7 | config |
| [mos_amplifier_pareto](mos_amplifier_pareto) | NMOS common-source amplifier; NSGA-II gain / bandwidth / power front (M9). | §4, M9 | config |
| [torn_ga](torn_ga) | The same GA run by MNA, untorn Kron and Kron diakoptics torn at one resistor with cached pieces; same best design, timings (M9b). | §3a, M9b | run |
| [power_filter](power_filter) | Harmonic filters for a six-pulse rectifier, scored by geometric-algebra power (IEEE 1459 twin); PF 0.903 to 0.957 (M9f). | §3b, M9f | run |
| [pcb_layout](pcb_layout) | Microstrip pair whose L, C and K come from `em/extract` field solves; evolved for 50 Ω and low crosstalk (M9i). | §3c, M9i | run |

## Netlist features

| Example | Scope | CLAUDE.md | Run |
|---|---|---|---|
| [switch_relaxation](switch_relaxation) | Two relaxation oscillators from one `.subckt` with `params:`, `.param` expressions and a hysteretic S switch; periods against the exact value. | §2 netlist, device/switch.go | run |

## Kron's tensor analysis and machines

| Example | Scope | CLAUDE.md | Run |
|---|---|---|---|
| [kron_machine](kron_machine) | Kron's moving inductors: induction-motor start-up in frames I and II; a parametric inductance against Mathieu (M9c.1). | §3a, M9c.1 | run |
| [hoffmann_motor](hoffmann_motor) | Hoffmann 1949 on Kron's non-Riemannian electrodynamics: a single-phase squirrel-cage motor on rotating and on stationary rotor coils, the torsion term, three solutions agreeing. | §3a, M9c.1 | run |
| [kaluza_kron](kaluza_kron) | Kaluza 1921: charge as motion along a fifth dimension (exact 5-D geodesic = Lorentz force), his electron difficulty, Klein's circle; the same construction as a Kron machine with cyclic winding charges. | §3a, §3f | run |
| [einstein_teleparallel](einstein_teleparallel) | Einstein 1928 distant parallelism beside Kron: the motor's frame as a 4-bein, one torsion in three notations, φ and curvature, Einstein's linear field equations checked, and a kronspice motor built from the torsion alone. | §3a, M9c.1 | run |
| [parametric_pump](parametric_pump) | Netlist of the LC tank pumped by a capacitor modulated at twice resonance; envelope growth against Mathieu's rate, pump work on the ledger. | §3a, M9c.1 | netlist |
| [parametric_lcr](parametric_lcr) | Amador & Eckardt 2012 series R, L, C(t): every case of the paper with the capacitor pump's power on the ledger. | H16 | run |
| [plasma_flux](plasma_flux) | Fowler, Caird & Garn 1975 (LA-5890-MS): the paper's flux compression example, and the same squeeze done without explosives by a spark in a plasma tube (snowplow shell, Saha and Spitzer, two-winding kronspice twin); current against heat, short tube against full height. | §3a, §3c | run |
| [flux_squeeze_ship](flux_squeeze_ship) | A ship design whose Tesla coil is fired by that squeeze: short hydrogen tube with an inside pickup coil, 1.36 MV top ring, no push; `-column`: studied variant with a 5 m helium tube inside the coil and 20 Marx generators in oil (2.06 kJ a shot). Report PDF. | §3a, §3c | run |
| [homopolar](homopolar) | Tesla US 406,968 homopolar dynamo as machine elements from the Lorentz force; EMF, torque, shaft balance; GA on geometry (M9n). | §3f, M9n | run |
| [homopolar_bearing](homopolar_bearing) | Tesla two-disk homopolar with load current through its ball bearings: bore versus magnetic area, bearing drop and damage limit. | §3f, H13, H14 | run |
| [eckardt_homopolar](eckardt_homopolar) | Eckardt 2012 self-excited twin-disk homopolar: the paper's equations beside the machine element with its back torque. | H15 | run |
| [bearing_motor](bearing_motor) | Huber ball-bearing motor: measurement registry, κ and ω0 fits, whether bearing torque can explain the SPG. | H13, H14 | run |
| [space_power_generator](space_power_generator) | Tewari's SPG test (UPSM pp. 159–160) through the energy ledger: the unmeasured loaded-EMF assumption. | H13 | run |
| [bearden_meg](bearden_meg) | Bearden's MEG (US 6,362,718) and a bucking-magnet knife edge with a split drive coil at the null, as magnetic circuits (gyrator-capacitor), full ledger, ngspice twins, graphs and flux videos in viz/. | H10 | run |
| [magnet_motor](magnet_motor) | AC drive motor, magnet generator and a stage of repelling magnets on one axle as one Kron system: meters, full ledger, size, spacing, phase and load sweeps, NSGA-II. | H55 | run |
| [scalar_disc](scalar_disc) | H47 step 4: Iadicicco–Verolino gated rotating Al disc — observer-split source Ω∂_φρ, S from em/scalar (quasi-static), Minotti–Modanese S² gravity with their fit, controls (reversal, whole ring), bench limits, Coulomb systematic. | H47 | run |
| [kron_nmr](kron_nmr) | NMR and ESR as Kron's frame II(b): Bloch's equations as a three-winding machine, rotating frame, T1/T2, pickup coil. | §3b, H21 | run |
| [machine_spacetime](machine_spacetime) | One rotor in three gravitational fields: clocks, precession, Sagnac, burst and tidal margins; its own curvature and frame dragging. | §3l | run |
| [zeta_resonance](zeta_resonance) | The Riemann zeta zeros as circuit resonances (standard mathematics, no claim): zeros from Hardy's Z(t) against Odlyzko; an LC ladder ringing at the first 50 (any spectrum fits, so it explains nothing); spacing statistics — reciprocal networks GOE, with gyrators GUE like the zeros. | §3a.1 | run |
| [higgs_field](higgs_field) | The Higgs field as circuits (standard physics, a review of a YouTube short): three branches in delta store the Mexican hat, its ringing is the boson and its free motion a three-phase set; a passive Josephson version; the Higgs mechanism on a two-rail chain; W, Z and photon (W −0.66 %, tree level); Kron's atom as the electron's mass goes to zero. | §3a.1 | run |

## The electron test bench and the hypothesis register

| Example | Scope | CLAUDE.md | Run |
|---|---|---|---|
| [dirac_qed](dirac_qed) | The standard electron built as the electron ledger's benchmark (not a hypothesis): Dirac's spectrum and spin, Landau levels with g = 2 exactly, hydrogen n = 1, 2 by shooting, QED's g − 2 with the one- and two-loop terms computed and higher orders cited, and the Penning-trap measurement as kronspice circuits. | standard prediction (electron bench) | run |
| [dirac_1928](dirac_1928) | A review of Dirac's 1928 electron paper with its equations checked in code: spin ½ and g = 2 derived, two printed sign errors, hydrogen's first approximation graded against the exact levels, his radial equations as a Kron ladder that resonates at those levels; report PDF. | standard prediction (electron bench) | run |
| [kelvin_ring](kelvin_ring) | Kelvin's 1899 charged-ring molecule: induction (eΦ/2π, Larmor) and his Zeeman test, gyrostat against the full Lorentz force. | §6 (Kelvin) | run |
| [vortex_ring](vortex_ring) | Kelvin's 1867 vortex atoms through his ring-electromagnet analogy: ring speed from inductance, leapfrogging rings. | §6 (Kelvin) | run |
| [kron_electron](kron_electron) | A ring of circulating charge as a Kron machine: Kelvin's ring twin test, frame-I torque, electron rings against Dirac (g ≤ 1). | H21 | run |
| [space_vortex](space_vortex) | Tewari's space-vortex electron: charge, moment, g = 15/8, hydrogen orbit, against measurement. | H13 | run |
| [photon_electron](photon_electron) | Williamson & van der Mark toroidal-photon electron; light on the double loop in FDTD; three working electron pumps with ledgers; magnetron-driven multipactor arrays. | H23, §3i | run |
| [fdamador_neutrino](fdamador_neutrino) | The toroidal field inverted (E is the ring, B circles it) as a neutrino candidate: neutral, oscillating; E-ring resonator in kronspice (Q ∝ εr^1.5, ledger), SN1987A confinement bound, inverted (CL) plain and crossed ring lines; zero-point inflow balancing the radiation outflow; implosion and explosion as the time-reversed ring-down (circuit and field solver, coherent perfect absorption, pulsing ring booked); flavours as wave types on the ring line (stationary types, defect beats, band-edge 3×3 mixing tuned to NuFIT 6.0, implosion of each type); a spinning ring (Sagnac non-reciprocity gives a CP phase and T violation, but only far above the burst speed; spinning fields in the field solver); flavours as the spin states m = +1, 0, −1 (three-dimensional, mixing only through a torque from a structure, μ–τ symmetry forcing θ23 = 45°, outside rotation booked as work by the drive); two rings (two model neutrinos) as coupled resonators: splitting, beats, phase-dependent force, an antiphase pair subradiant ×22 and band-edge chains ∝ N^2.9 (circuit and field solver), cross-section 10⁹× the weak one; charts and sound. | H28, H39, H40, H41, H42 | run |
| [knotted_light](knotted_light) | Rañada's knotted light (hopfion) in the field solver against the exact solution: helicity and linking kept, energy not held. Particles as knots, step 1. Implosion then explosion fed through a Huygens surface, and a pulsing knot with inflow = outflow on the ledger. | H29, H30 | run |
| [ether_knot](ether_knot) | A Faddeev knot in a nonlinear ether whose magnetic term is knotted light: held at a fixed size (energy 547.5, virial balance 0.997, linking 1), against the controls that spread or collapse it; its stress tensor is a pushing magnetic core held by a pulling stiffness shell (von Laue balance), the shape of the proton's measured pressure. Particles as knots, step 2. | H29 | run |
| [claude_electron](claude_electron) | The toroidal photon (H23) held by the knotted ether (H29): the double loop is a charge-2 knot that unties (and could not be a fermion), the single loop can carry spin ½ only if larger than its Compton length, against size bounds below 10⁻⁴ fm from excited-electron searches, scattering and hydrogen; Hestenes twin (a charge at c on H23's loop gives g = 1); charge options. | H44 | run |
| [ether_cavitation](ether_cavitation) | Can the nonlinear ether cavitate? The ether given an amplitude (φ = a·n, quartic or sextic equation of state). Step 1 in 1-D and spherical: surface tension (⅔√λ, ½√λ, closed forms to 5e-6); tensile strength (twist tears past k_c = 1/√6 ξ: the ring slips through a = 0; an S² ether unwinds over the pole instead); binodal and spinodal; reversal slab (tears below 4.93 ξ, with hysteresis in the sextic ether); critical cavity bubble (one unstable mode, tends to thin wall); Kron ladder twin in kronspice (saddle included, ledger 0). | H47 (proposed), H29 | run |
| [ether_horizon](ether_horizon) | Can a nonlinear ether open a void and a horizon? A Gross–Pitaevskii vortex void (a line one healing length thick, never a sphere), sink and fountain flows, a horizon resistor on the photon electron's crossed ring line in kronspice, Meyl's vortex laws, g − 2 on the photon ring, the donut void and the full ether simulation: no horizon size both spares the ring and survives Hawking emission. | H49 (proposed), H13, H23 | run |
| [void_shells](void_shells) | A particle as a void in a nonlinear ether, its light pushing out and the ether pushing in: one photon makes a stable round bubble that keeps its light, but shells do not form or survive, and g = 1.31–1.37 for every state against 2. | H50 (proposed) | run |
| [void_charge](void_charge) | The void given the electron's charge and tested electrically: Tewari's charged void and the void_shells bubble against hydrogen's 2S shift, LEP2's form factor, running charge, e⁻e⁻ and e⁺e⁻ voids colliding in real time; too big by about six orders, no 1/r² force, no annihilation light. | H51 (proposed), H13 | run |
| [light_hydrogen](light_hydrogen) | Hydrogen from the light models: the toroidal-photon electron bound to the light-ring, quark-ring or Skyrme proton in Kron's radial Schrödinger network (kronspice twin), the 21 cm line as the electron's spin cloud of current loops round the proton ring, and the ether knot sized to hold the electron; every line against measured hydrogen. | H32 | run |
| [octave_magnet](octave_magnet) | Walter Russell's "a bar magnet has four pairs of poles": the bar as its exact current sheet, poles as magnetic charge, field lines as flux contours (one pair runs end to end, four pairs make a chain of lenses), and the Hall-probe/search-coil scan that decides (2 sign changes against 5 or more). | H33 | run; the octave bar bent into a ring of 12 opposite sections (radial N S N S …, or along the ring with like poles meeting at the joints): 3D field lines from surface charge σ = M·n̂ (point-dipole twin 8e-5), 12 poles round the outside vs 0 for an all-outward control, kronspice pickup coil (6 cycles per revolution, ledger), turntable GIFs |
| [hydrogen_poles](hydrogen_poles) | H34: Russell's "four pairs of poles" read as hydrogen. One atom's magnetism level by level (orbital current + spin magnetization, exact series field, proton dipole): dipole = Landé, octupole only for j = 3⁄2 (Wigner–Eckart ratio −3), four N S N S zones round 2p3⁄2 m = ±½ out to 15.6 a0, one pair for the ground state; H₂ by Heitler–London (3.16 eV): the bond pairs the electron spins (spin density 0), leaving the proton dipoles; spectral lines as kronspice resonances (Kron's radial network with spin–orbit; LC molecule) within 60 ppm of measurement, H₂ vibration 13.5 % low; figures, two GIFs, three HTML reports |
| [nucleon_circuits](nucleon_circuits) | The proton and the neutron as circuits of light rings: one ring, the neutron as its decay products' rings, and three quark rings, with Skyrme's knot computed (nucleon and helium-4, with figures) and the standard lifetime beside them. | H31 | run |
| [zpf_hydrogen](zpf_hydrogen) | Puthoff 1987: hydrogen's ground state as a balance of zero-point absorption and radiation; the oscillator in a simulated zero-point field and as a kronspice circuit in zero-point resistor noise. | H24 | run |
| [forward_casimir](forward_casimir) | Forward 1984 vacuum-fluctuation battery: Casimir cohesion of charged leaves under a servo supply, as a Kron (q, a) circuit with ledger and kronspice twin; one-shot gain, cycle is a net loss. | H25 | run |
| [plasmoid_rings](plasmoid_rings) | Nachamkin 1992 force-free plasmoids as toroidal current rings: his field and numbers checked, radiation lifetimes, a spheromak ring decaying in kronspice, and a collapsing electron ring driven by a kronspice bank. | H26 | run |
| [Force-Free_Harmonic_Plasmoids](Force-Free_Harmonic_Plasmoids) | Nachamkin 1992 studied as written over the reported range of ball lightning: the harmonic comb his resonance condition allows each size, Appendix B recomputed (an α² for α³ slip in B4), electron speed v/c = ξ·kR, free radiative lifetimes in closed form, the electron density a seconds-long plasmoid needs; kronspice spectrum (Foster chain), ring-down with ledger, and eq. 49 as a plasma-loaded line. | H26 | run |
| [silicon_ball_lightning](silicon_ball_lightning) | The chemical model of ball lightning (Abrahamson & Dinniss 2000) against the first natural ball spectrum (Cen, Yuan & Xue 2014: Si, Fe, Ca, 1.64 s, 99.4 Hz): energy stored per gram against the cost of the vapor, Deal-Grove burn times of silicon nanoparticles (seconds need about 2000-3000 K), a welding arc at the laboratory operating point in kronspice (120 A, 23 V, 2.5 kW, ledger), and the nearby 35 kV line as a 100 Hz modulator, not a source. | H26 (standard counterpart) | run |
| [shoulders_ev](shoulders_ev) | Shoulders 1987 EVs (10¹¹-electron beads) checked against Coulomb, Gauss, the Casimir force and his sources' charge and energy; his source and an EV strike as kronspice circuits with ledgers. | H27 | run |
| [rotating_efield](rotating_efield) | Can a rotating E field make a B field? Displacement current, Rowland disk, Röntgen–Eichenwald disk; the magnetic-charge prediction labelled hypothetical. | §3f, H2 | run |
| [rate_of_change](rate_of_change) | Where higher time derivatives enter: water's Debye response as a circuit twin, and Bopp–Podolsky electrodynamics beside Maxwell. | H19 | run |
| [ece_rlc](ece_rlc) | One series RLC run plain, with the ECE and with the ECE2 spin-connection terms (`.ece form=ece\|ece2`: torsion and scalar), against closed forms, ordinary-element twins and the ledger; the two forms shift Q and tuning in opposite directions; UFT 456's `k0` (capacitor leak) and `kl0` (coil gain) added to the ECE2 torsion case. | H48, §3c | run |
| [quantumtricity](quantumtricity) | Work in progress. Circuit theory as U(1) gauge theory on Kron's network (KVL zero holonomy, KCL the Gauss generator, Yee grid = FDTD to round-off), then SU(3) on the same graph: no circuit quantity composes non-abelianly so far; the matter sector (quark ↔ electron) is not yet modeled. | H22 | run |
| [quantum_circuit_demo](quantum_circuit_demo) | One Python script (numpy, matplotlib) with Kron's 1945 hydrogen ladder as an LC circuit (AC poles = 1s–3p levels to 1e-8 Ha, node voltages = wavefunctions, Lyman α 121.5684 nm) and the H22 test (two-mesh RLC as U(1) gauge theory to round-off; SU(3) loop defect 0.76 against 0 for every circuit quantity); evaluation in report.html | Kron 1945, H22 | run |
| [quantum_optics](quantum_optics) | Photons as circuit parts: Hong–Ou–Mandel dip, CHSH with an SPDC pair against pump, efficiency and dark counts, heralded single photons, a quantized λ/2 line with a qubit and its ledger. | `doc/quantum-plan.md` Q8 | run |

## Coils, pulses and discharges

| Example | Scope | CLAUDE.md | Run |
|---|---|---|---|
| [bial_bifilar](bial_bifilar) | First experiment: Bi–Al capacitor element (thermal, galvanic, thermopile) in parallel with a bifilar coil, evolved for Q against stored energy. | §3e, M5a | run |
| [pulsed_bifilar](pulsed_bifilar) | Coils as 20 coupled sections driven by one-sign pulses: ordinary, Tesla bifilar, conical and flat-spiral, and the bifilar solenoid in series and parallel with currents the same way and opposing (volts, amps, power, V and I against frequency); build-up only on a harmonic; tuned pickup. | §3e | run |
| [bifilar_ladder](bifilar_ladder) | A Tesla bifilar coil (US 512,340) as a per-turn ladder (Kron's 1945 network without the shunt inductor, on two strands): every turn an inductor with mutuals to every other turn, capacitors to ground and between strands, as a tube, a 45° cone and a flat spiral; frequency response (bifilar f1 6–8× below the ordinary winding), checks against Nagaoka and Medhurst, natural ¼, ½ and ¾-wave modes and their fields. | §3e | run |
| [b3_transformer](b3_transformer) | A transformer whose core is a 10-turn spring closed by a return leg, so the flux goes round the axis N times (the user's "B(3)" helical field): windings round n of the passes give v_s/v_p = (N_s·n_s)/(N_p·n_p), 0.2 for 10 and 2 passes; the gap leakage and how to remove it (thick return leg, high μr, thick core wire; wider gaps help least); kronspice ledger; the helix field beside Evans' B Cyclic theorem; energy ledger against core turns; use as a magnetic amplifier; PDF report. | H52, §3e, §3j | run |
| [three_coil_sync](three_coil_sync) | Three coils, one output: an HV coil wired to a resonant RLC coil, a ZVS Royer's bifilar tank coil wound over it; inductances from the winding geometry; GA (turns, spacing, capacitors, load, HV drive) for the most load power within part ratings, free-running and with the HV amplifier clocked from the Royer: 577 W beating (η 0.68) against 375 W steady (η 0.79); phase decides whether the drives add or fight; injection-lock range; trends, winding instructions, BOM; PDF report. | §3e, §3j, §4 | run |
| [leedskalning_pmh](leedskalning_pmh) | Edward Leedskalnin's "perpetual motion holder" (*Magnetic Current*, 1945): an iron U with two coils, charged by a battery and closed by an iron bar, that lights a bulb when the bar is pulled off. Two hysteretic cores and a moving gap with the hand's work on the ledger: it holds 0.60 T with no power for any time, the hand gives 0.66 J for 0.19 J of light, and a second pull without the battery gives 2 % of it; pull speed, joint gap and steel swept; separate solver with a heating filament. | H56, §3j | run |
| [coiled_tether](coiled_tether) | The 5-mile tether coiled (ordinary and bifilar) versus straight: motional EMF along the wire, solar-driven resonance, every joule from the Sun. | §3e, §3f | run |
| [water_lamp](water_lamp) | The neon flashing-lamp oscillator with water instead of neon: glow tube, liquid spark gap, misted air gap; tuned into the bifilar coil. | §3g, §3j, H5 | run |
| [sparkgap_diode](sparkgap_diode) | A water gap as a diode from its electrodes: aluminium valve cells (Pollak/Nodon) and polarity spark gaps; rectifiers, a 10 J pulse test, amps per volt vs frequency. | §3g, §3h | run |
| [sparkgap_diodebridge](sparkgap_diodebridge) | Water cells and spark gaps combined for six jobs: DC supply, surge protection, spark pulser, voltage doubler, oxide-film varactor with memory, frequency doubler. | §3g, §3h | run |
| [magnetic_gas](magnetic_gas) | Argon, with H₂, O₂ and HHO beside it, at 500 psi: Paschen breakdown from measured minima (upper bound), neutral and ionized susceptibility (Ar⁺ turns paramagnetic, O₂⁺ less so), the field to hold the fill (2.94 T cold, 26 T at 1 eV), compression heating and the HHO hazard, a 4-stage Marx with gas gaps (3.06·Vc), a plasma-varactor charge pump with the plasma supply on the ledger; ECE2 beside the standard run. | §3g, H48 | run |
| [acoustic_drive](acoustic_drive) | Electrical to mechanical to acoustic: a piezo ring driving the breathing mode of a liquid sphere in H₂O and D₂O, with the power path. | §3.1, §3h | run |
| [bubble_collapse](bubble_collapse) | The sonoluminescing bubble on that flask as an equivalent circuit (Kron inertance + pulsating-sphere radiation, Keller–Miksis twin, ledger), as a load on the drive chain, its light estimated, and its flash's helicity measured in the field solver against knotted light. | §3h, H30 | run |
| [harmonic_cavitation](harmonic_cavitation) | Cavitation heater: a dimpled metal drum at each outlet on one shaft (motor or Tesla turbine) in a fixed housing, sized from published rotational reactors (Xue 2024, Sun 2020/21, Petkovšek 2013). Calibrated reduced model of collapse energy per shaft joule, with each design's shaft as a kronspice circuit (ledger closes); NSGA-II gives η = 0.19, flat from 1.1 to 3 kW (hemispheres, housing dimple ring, 0.8 mm gap). Gap as an acoustic ring in kronspice, Rayleigh–Plesset collapse with ledger and axis focusing, motor against pump + Tesla turbine; the user's closed steam loop (steam drives the Tesla turbine on the shaft, condensed and pumped back: turbine returns 3–4 %, boiling in the drums wastes the cavitation, subcooled drums + flash keep it). A 3,000 ft² home at −10 °F (VFD-matched drum speed): 7–18 rows for 13–35 kW, COP ≈ 1 like a resistance heater, turbine efficiency cannot change it, hole size does not move the best speed. Mandelbulb cavities evolved over n (H46): 0.19, no gain from fractal detail. PDF report. | §3h, H46 | run |
| [stanley_meyer](stanley_meyer) | Stanley Meyer's water fuel cell, one folder per patent family (US 4,936,961, 4,798,661, 5,149,407, WO 92/07861) on a shared cell model (the water as a capacitor dielectric, bare or painted; double-layer and Booth varactors; cavitation), plus an expansion of further ideas (catalyst electrodes, drive circuits, the varactor pumped at 2f0); gas per joule against Faraday's law at 1.229 V and 1.481 V per electron, never above it. | H53 | run (`go run ./examples/stanley_meyer/<folder>`) |
| [don_smith_mrd](don_smith_mrd) | Don Smith's Magnetic Resonance Power System: a one-transistor oscillator on a magnetostrictive rod (Terfenol-D, Samfenol, nickel, cobalt ferrite), evolved for self-oscillation, driven saturation, rod resonance and output in five variants (as drawn, + emitter return, + end magnets, two-half rod with bucking magnets, blocking oscillator), with the Earth's magnetic and electric inputs on the ledger; output 2–32 % of the DC input, never above it. | H54 | run (`go run ./examples/don_smith_mrd`, ~2 h) |

## Fields, craft and space

| Example | Scope | CLAUDE.md | Run |
|---|---|---|---|
| [tether](tether) | Electrodynamic tether in low Earth orbit: push and pull against a planetary field, momentum ledger. | §3f | run |
| [ring_towers](ring_towers) | Towers on the Earth–ionosphere ring as an LC ladder: traveling, standing and cancelling waves, synchronized pairs, DC bias. | §3e | run |
| [earth_machine](earth_machine) | The Earth as three Kron networks: Rikitake two-disk geodynamo (field reversals), the global atmospheric circuit as leaky shells (250 kV, 1 kA, Earth's charge), the Earth–ionosphere cavity as a line in colatitude (Schumann modes vs Legendre and measurement, two-height ionosphere); then one network for circuit and cavity, the dynamo's cosmic-ray shielding, paper107 drive studies. | §3a, §3f | run |
| [double_hull](double_hull) | A craft's double wall as a ring waveguide: gap voltage per section, DC bias, vacuum multipactor and Kilpatrick checks, GA for a target voltage. | §3i | run |
| [magnetostrictive_transformer](magnetostrictive_transformer) | A transformer on a Terfenol-D or Galfenol core (rod, ring, helical spring) with two ultrasonic transducers and a DC bias: drive × sound products on the secondary, the swap test, small-signal reciprocity. | H37 | run |
| [al_cell_pump](al_cell_pump) | The negative Cockcroft–Walton ground pump with aluminium–water valve stacks as rectifiers, evolved (NSGA-II) for catalytic efficiency: power into the load over power from the source, against the e·|V| floor per electron; plate stacks and one-tank concentric pipes (parallel bus bars, graded series, seals). | H38 | run |
| [pais_cavity](pais_cavity) | Pais US 10,144,532 B2 annular cavity as a ring line by Happ two-level diakoptics; the patent's figures against physical limits; `-dyon`: the ship as an electric and magnetic charge (hypothetical); `-resonators`: 4 to 8 microwave resonators round the edge, animated. | H18 | run |
| [three_rings](three_rings) | ring_towers, double_hull and pais_cavity as one ring at three scales: the same launcher timing and voltage formula, 4, 6 and 8 launchers animated side by side, the vacuum bias check carried to the Pais cavity, and what does not carry over. | §3e, §3i, H18 | run |
| [tesla_ship](tesla_ship) | A craft with a Tesla coil as its centre column on quartz floor plates, a plasma globe and a primary at each end; dynamo, three-coil and megavolt studies; cutaway, animations and report. | H2, H18 | run |
| [barrett_osc](barrett_osc) | Barrett 1991 Tesla oscillator-shuttle-circuits (US 5,493,691), Figs. 2–5 from the drawings: the OSCs are linear (no idler); a varactor store gives the idler, Manley–Rowe and phase conjugation; spark-gap frozen-wave pulse; the coil networks as two-port matrices; bench with bifilar pancakes and a Metglas core; a spark-gap Tesla coil (ordinary vs bifilar secondary) mixing a top-load signal. | H36 | run |
| [toroidal_coherence](toroidal_coherence) | Konstapel 2025 toroidal coherence propulsion: the Tier 1 bench against the standard prediction — three coils at 120° radiate 3n ± 1 by symmetry, fiber-loop lines, balance budget, the paper's figures recomputed; Hall's FTIR lensing of galaxy images against observed lens angles. | H35 | run |
| [rodin_resonance](rodin_resonance) | The Rodin coil of Ramírez Galindo et al. 2024 ({12/5} star, a (5, 12) torus-knot path) as a counter-wound pair: centre field against Table II, sine on one winding and cosine on the other (field maps, the vector turns, the pattern stands still, power passed through M), resonant build-up, the winding as a line on a knot (crossed-ring 720° modes, as photon_electron), output coils evolved with the drive frequency charging a capacitor bank through Schottky bridges; a toroidal output winding (through the hole and over the outside) in 12 sections round the torus, evolved with the frequency and the drive phase, ledger. | H43 | run |

## Chemistry

| Example | Scope | CLAUDE.md | Run |
|---|---|---|---|
| [water_vibration](water_vibration) | H₂O bonds as a circuit: atoms as mass capacitors, bonds as spring inductors; AC peaks are the IR fundamentals; predicts D₂O and HDO. | doc/chemistry-plan.md | run |
| [kron_schrodinger](kron_schrodinger) | Kron's 1945 Schrödinger network on the (ρ, z) plane: H atom and the H₂⁺ bond; LC-circuit twin in kronspice AC. | §3a.1 | run |
| [kron_polyhedron](kron_polyhedron) | Kron's field network and 1962 polyhedron against his printed numbers: 1945 cavity, waveguide, Tables I–VI; frames as integer vectors recovered by the GA; the oscillatory frame in closed form. | §3a.1, H20 | run |
| [dna_vibration](dna_vibration) | The four DNA bases and the Watson–Crick pairs as circuits (AMBER OL15): absorption, pairing modes, stacks, sound renderings. | doc/chemistry-plan.md | run |
| [rna_vibration](rna_vibration) | The RNA twin of dna_vibration (AMBER OL3, NMR duplex 1EKA): the four bases, A·U, G·C and the G·U wobble pair as circuits; absorption, pairing modes, A-form stacks, sound renderings. | doc/chemistry-plan.md | run |

## Common conventions

- Every run keeps the energy ledger (CLAUDE.md §3c) and reports its
  residual; a surplus is a bug to find, not a result.
- Hypothesis examples (H-numbers) print the standard prediction beside
  the hypothesis, and hypothetical modes are labelled in output.
- Any example netlist can run with the ECE or ECE2 spin-connection terms
  (register entry H48; hypothetical, off by default). Add
  `.ece form=ece|ece2` with any of these parameters:
  - `w0=` for torsion;
  - `kappa=` for the scalar term;
  - `k0=`, `kl0=` for UFT 456's conductivities.

  The terms work in MNA and in Kron's frame. Their power is booked as
  model-supplied, so the ledger shows exactly what they add or take. In
  the field solver, set `em/scalar`'s `SpinConnection` (`Kappa0`,
  `Kappa`, `KappaL0`, `KappaL`). [ece_rlc](ece_rlc) is the worked
  example. Run the plain example beside it for the standard prediction.
- `export/` folders hold each circuit as a SPICE netlist, a KiCad schematic
  and a results sheet comparing MNA with Kron's torn solution, written by
  `TestExport` with `KRONSPICE_EXPORT=1`.
- `run_output.txt`, where present, is the output quoted in the README.
