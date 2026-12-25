# earth_machine — the Earth as an electromagnetic machine

The planet as three Kron networks:

1. **Geodynamo** (below): the core dynamo modeled as the **Rikitake two-disk dynamo** (T. Rikitake, Proc. Camb.
Phil. Soc. 54, 89, 1958) — two homopolar disks, each excited by the other's
field coil — built from kronspice machine elements (N) and run as a transient.

2. **Global atmospheric circuit** (Layer 2 below): thunderstorms charging
   the ionosphere through leaky air.
3. **Earth–ionosphere cavity** (Layer 3 below): Schumann resonances on a
   transmission line in colatitude.

Then the three are linked (Linking the layers, below), and the geodynamo is
put through convergence, parameter and drive studies (Layer 1 studies).
The article built from these results: "The Earth as an Electromagnetic
Machine: A Kron-Network Approach" (Claude Docs, link in CLAUDE.md).

```
go run ./examples/earth_machine                 # everything (several minutes)
go run ./examples/earth_machine -layer N        # 1 geodynamo, 2 global circuit, 3 cavity, 4 layer-1 studies, 5 the links, 6 stacked, 7 nonlinear ionosphere, 8 dynamo networks
go run ./examples/earth_machine -data viz/data  # figure data (CSV), then: python viz/plot_layers.py
go test ./examples/earth_machine
```

| File | Contents |
|---|---|
| `main.go` | layer 1: the Rikitake machine (circuit + RK4 twin), four cases, the `-layer` switch |
| `kron_tensor.go` | layer 1 in Kron's tensors: primitive network, connection tensor, transformed machine equation, twin and workless checks (printed at the start of `-layer 1`) |
| `magnet.go` | layer 9: NdFeB magnets under the disks (start, bias, starter magnets slid away, stationary vs co-rotating), NdFeB flux from Amperian loops; `-layer 9`, output `run_output_magnets.txt` |
| `studies.go` | layer-1 studies: convergence, the (μ, A) plane, and the paper107 variations |
| `atmosphere.go`, `atmosphere2.go` | layer 2 and its refinements (two-scale profile, land/ocean, storm generators) |
| `solarwind.go` | layer 2 with the solar wind: magnetospheric generator across the polar caps, IMF → Φ, dipole → magnetopause and cap (`-layer 2`, `run_output_solarwind.txt`) |
| `cavity.go`, `cavity2.go` | layer 3 and the frequency-dependent (two-height) ionosphere |
| `coupled.go` | the links: one network for layers 2 and 3, dynamo → conductivity, one ledger |
| `stacked.go` | the stacked design: couplings from the geometry, coil-inductor circuit, gap and torque studies |
| `network.go` | layer 8: N-disk dynamo networks (ring, all-to-all) in kronspice with RK4 twins, symmetrical components of the steady state, reversal statistics, unequal and slowly varying drives; output in `run_output_network.txt` |
| `ionosphere_nl.go` | layer 7: a nonlinear (electron-heated) ionosphere in the cavity, two transmitters, mixing products; figure `viz/ionosphere_nl.png` |
| `figdata.go`, `viz/plot_layers.py` | figure data and figures 4–8 (300 dpi) |
| `viz/plot_fluid.py`, `viz/plot_stacked.py` | Fig. 9 (the machine as two eddies) and Fig. 10 (the stacked design) |
| `netfig.go`, `viz/plot_network.py` | Fig. 11 (dynamo networks): `go run ./examples/earth_machine -netdata examples/earth_machine/viz/data` (about 20 s), then the script |
| `magfig.go`, `viz/plot_magnets.py` | Fig. 12 (magnets): `go run ./examples/earth_machine -magdata examples/earth_machine/viz/data` (about 2 min), then the script |

![Equivalent circuit](viz/fig0_rikitake_circuit.png)

## Model

| | |
|---|---|
| Disk *i* | machine element with two windings: its radial path and the *other* loop's field coil; speed matrix `G[0][1] = ±M` gives the speed EMF `M·ωᵢ·I_coil` and the back torque `M·I₁·I₂` |
| Shaft *i* | mechanical node, inertia `C` (capacitor), drive torque `G` (current source on the mechanical channel), as in `eckardt_homopolar` |
| Loop *i* | disk path → `R` → field coil `L` (threads the other disk) |

`L dI₁/dt = −R I₁ + M ω₁ I₂`, `L dI₂/dt = −R I₂ + M ω₂ I₁`, `C dωᵢ/dt = Gᵢ − M I₁ I₂`.
With all constants 1 this is Rikitake's dimensionless system with μ = 1, A = 1.

### Kron's tensor machine equation (`kron_tensor.go`)

Kron writes a machine as one system whose coordinates are the winding
charges and the shaft angles (Kron 1951, Epilogue eq. 9; Kron 1934):

```
e_a = R_ab·i^b + L_ab·di^b/dt + Σ_s ω_s·G^s_ab·i^b        winding rows
T_s = J_s·dω_s/dt − i^a·G^s_ab·i^b                        shaft rows
```

**Primitive network.** The six branches the circuit holds, each on its
own: disk 1 (radial path), coil 2, disk 2, coil 1, R1, R2. Inductance
`L = diag(0, L, 0, L, 0, 0)`, resistance `R = diag(0, 0, 0, 0, R, R)`.
There is one speed tensor per shaft. Each holds that machine element's
`G` at its own branches: `G¹[disk 1][coil 2] = M` and
`G²[disk 2][coil 1] = M`. With the feedback coil there is also
`−K·M` on each disk's diagonal.

**Connection tensor.** The loop currents `i′ = (I₁, I₂)` give the branch
currents `i = C·i′`. Each coil winding runs against its own loop, as in
the circuit:

```
        I₁  I₂
disk 1 [ 1   0]
coil 2 [ 0  −1]
disk 2 [ 0   1]
coil 1 [−1   0]
R1     [ 1   0]
R2     [ 0   1]
```

**Transformed machine.** The tensors transform as `L′ = CᵀLC`,
`R′ = CᵀRC` and `G′ˢ = CᵀGˢC` (Kron 1939, Ch. IV):

```
L′ = [[L, 0], [0, L]]   R′ = [[R, 0], [0, R]]
G′¹ = [[0, −M], [0, 0]]   G′² = [[0, 0], [−M, 0]]
```

Put into the machine equation (with `e = 0` on the loops and the drive
torques `Gₛ` on the shafts), these give Rikitake's equations above. They
agree with the direct equations to 4e-15, over seven machines and 50
states. The seven are the four cases, feedback `K`, the stacked couplings
`KS` and `KM`, and the modulated drive. Integrated, Kron's equation
follows the kronspice circuit to 1.4e-4 for t ≤ 10.

**Full frame `x = (q₁, q₂, θ₁, θ₂)`.** The equation becomes
`e_α = R_αβ ẋ^β + g_αβ ẍ^β + Γ_βγ,α ẋ^β ẋ^γ`, where:

- the metric is `g = diag(L′, C, C)`;
- the speed object is `Γ_{s b, a} = G′ˢ_ab` and `Γ_{a b, s} = −G′ˢ_ab`.

The metric is constant: a homopolar disk's inductances do not depend on
its angle, because its brushes stand still while the copper turns. Its
Christoffel symbols are therefore zero (`kron.Christoffel`). The disk is
Kron's non-holonomic machine: the whole electromechanical coupling sits
in the speed tensor. That coupling does no work of its own, since
`ẋ^α Γ_βγ,α ẋ^β ẋ^γ = Σₛ ωₛ i′ᵀG′ˢi′ − Σₛ ωₛ i′ᵀG′ˢi′ = 0` (4e-15). Power
only passes from the shafts to the loops, and the ledger is
`d/dt(½ẋᵀgẋ) = e·ẋ − ẋᵀRẋ`.

## Results (`run_output.txt`)

- **Equilibrium:** I₁² = k² = 1.618… (the golden ratio); the linearization is
  (λ + 2)(λ² + k² + k⁻²), a neutral oscillation of period **4.20** — the
  machine's resonance, and the floor of the reversal intervals (min 3.9).
- **Case 1, co-rotating:** 71 reversals in t = 50…1000, intervals 3.9–70,
  mean 12.2, CV 0.92 (a Poisson process has 1). The circuit tracks an
  independent RK4 integration to 4×10⁻³ for t ≤ 10; after that chaos
  separates them, so only the statistics are comparable (RK4: 49 reversals,
  mean 17.3 — the counts are sensitive to step size and need a sweep).
- **Energy:** drive work = ohmic heat + Δ(stored) to 2×10⁻⁷ relative.
- **Case 2, disk 2 driven backwards, same wiring:** the feedback is negative;
  the currents decay to 10⁻¹³ and both shafts spin up without load.
- **Case 3, disk 2 backwards with coil 2 rewound:** identical to case 1 with
  I₂ and ω₂ negated (test `TestCounterRotatingRewoundMirrors`, to 10⁻⁹): the
  sense of the feedback loop matters, not the direction of spin.

![Time series](viz/fig1_timeseries.png)
![Attractor](viz/fig2_attractor.png)
![Reversal intervals](viz/fig3_reversals.png)

## Limits

Dimensionless; no claim about reversal times in years. Rikitake does not give
superchrons or the field weakening seen before real reversals (Layer 1
studies, below); larger networks give superchrons only under a slow declared
drive, and still no weakening (Layer 8, below). The engine's ledger used to book a start-up mismatch of
−3.75×10⁴ J from the UIC point (inconsistent winding ICs routed through the
reference resistors at t = 0); `analysis/tran.go` now leaves the imposed point
out of the integral (`TestUICImposedPointNotIntegrated`), and the engine's
mismatch is 1.1×10⁻⁵ J (4×10⁻⁹ of the drive work). `Books` stays as an
independent check from the trace.

## Layer 2 — the global atmospheric circuit

`atmosphere.go`. Wilson's circuit (Rycroft, Israelsson & Price, *JASTP* 62,
1563, 2000): storms lift positive charge to the ionosphere, and the return
current flows down through fair-weather air everywhere else. The air is a
leaky dielectric, so each spherical shell is R ∥ C (total current
𝔎 + ∂𝔇/∂t). 60 shells, thin near the ground, form a ladder from the
ground to the node `ion`, and the storms are one current source across
it, booked on the thermal channel (a convective heat engine).

Conductivity σ(z) = σ0·exp(z/H) is calibrated on three measured anchors:
V_I = 250 kV, J = 2 pA/m², E0 = 120 V/m. That gives σ0 = J/E0 =
1.67×10⁻¹⁴ S/m and H = 2.08 km. A one-scale profile is an approximation:
real profiles have a low-conductivity boundary layer under a steeper
free-air rise.

| Quantity | Result |
|---|---|
| global current J·4πR² | 1,020 A |
| global resistance | 244.9 Ω |
| V_I, circuit vs exact ladder I·ΣR | 249.84 kV, rel. 9×10⁻⁶ (sphericity −0.07 % from the flat column) |
| Earth's charge, circuit vs −ε0E0·4πR² | −5.42×10⁵ C, both |
| balancing positive charge | 5.42×10⁵ C in the air, half below 1.42 km; 1.7×10⁻⁶ C at the ionosphere |
| capacitance | geometric shell to 60 km 0.076 F; effective Q/V_I 2.17 F |
| relaxation time | R·C_eff = ε0/σ0 = 531 s (8.9 min), an identity of the model |
| power | 255 MW from the storms, all to heat; ledger residual 4×10⁻⁶ |
| switch-on | 63 % of V_I in 229 s; circuit vs Σ I·R_k(1 − e^(−t/R_kC_k)) within 8×10⁻⁵ |
| Carnegie curve (±15 % daily storm current; Harrison, *Surv. Geophys.* 34, 209, 2013) | V_I follows with ratio 0.99969 and a 4.4 min lag |

The charge that balances the Earth's sits in the lowest kilometres of
air, not on the ionosphere. So the "spherical capacitor" picture
understates the capacitance about 30 times, and the ionospheric potential
tracks global storm activity within minutes.

## Layer 3 — the Earth–ionosphere cavity

`cavity.go`. The shell between the ground and the ionosphere is a line in
colatitude (Madden & Thompson, *Rev. Geophys.* 3, 211, 1965): V = E_r·h,
I = H_φ·2πa·sinθ, L' = μ0h/(2πa sinθ), C' = ε0·2πa sinθ/h. The
telegrapher's equations then become Legendre's, with f_n =
c/(2πa)·√(n(n+1)). Ladder: 181 bands of 1°, with each band's exact area
as its capacitor to ground and an inductor between neighbouring bands. A
1 A AC current source into the pole band is a vertical lightning stroke.

**Perfect cavity (twin):** ladder eigenfrequencies 10.591, 18.343, 25.939,
33.484, 41.004 Hz against Legendre's 10.591, 18.345, 25.943, 33.493,
41.020 Hz. The error is second order in the band width (test). The
engine's AC sweep at Q1 = 300 peaks at the eigenfrequencies, with an AC
ledger residual of 0.

**Lossy cavity, fitted to mode 1 only** (7.8 Hz, Q = 5; Sentman 1995):
v/c = √(h_e/h_m) = 0.740 (h_e = 49 km at h_m = 90 km), with uniform
damping α = 4.93 s⁻¹ (shunt G = 2αC).

| n | model f [Hz] | model Q | measured [Hz] | model / measured | measured v/c |
|---|---|---|---|---|---|
| 1 | 7.80 | 5.0 | 7.8 | 1.000 | 0.736 |
| 2 | 13.55 | 8.7 | 14.3 | 0.948 | 0.780 |
| 3 | 19.18 | 12.2 | 20.8 | 0.922 | 0.802 |
| 4 | 24.77 | 15.8 | 27.3 | 0.907 | 0.815 |
| 5 | 30.34 | 19.4 | 33.8 | 0.898 | 0.824 |

The Legendre spacing is right, but one constant velocity and constant
loss leave modes 2–5 up to 10 % low and make Q grow with f. The measured
spectrum implies v/c rising with frequency and Q staying near 4–6. Both
need ionospheric heights that depend on frequency (the two-height or
"knee" models, e.g. Mushtak & Williams, *JASTP* 64, 1989, 2002), which
are not built yet. A station on the equator sees only the even modes
(P_n(0) = 0 for odd n), at 13.6, 24.8 and 35.9 Hz. The pole spectrum's
first peak (7.48 Hz) sits below the mode frequency because the broad
modes overlap; measured values are spectral peaks, so a fit to the peak
rather than the mode is the next refinement.

### Layer 3 refinement — frequency-dependent heights (`cavity2.go`)

Two-scale-height ionosphere (Greifinger & Greifinger, *Radio Sci.* 13, 831,
1978; Sentman, *JATP* 52, 35, 1990): h_e(f) = h_e0 + ζe·ln(f/f0) − iπζe/2,
h_m(f) = h_m0 − ζm·ln(f/f0) + iπζm/2. Per unit arc length the line then has a
series R and L and a shunt G and C that change with frequency, so the ladder
is rebuilt at every frequency and solved by the engine's AC analysis there
(781 ladders, AC ledger residual 0). Fitted to the five measured frequencies
and Q1 = 5: h_e = 52.3 km, h_m = 90.2 km at 8 Hz (ζe = 0.55 km, ζm = 9.94 km).

| n | model f [Hz] | Q | measured [Hz] | model / measured |
|---|---|---|---|---|
| 1 | 7.96 | 5.0 | 7.8 | 1.020 |
| 2 | 14.27 | 4.7 | 14.3 | 0.998 |
| 3 | 20.64 | 4.5 | 20.8 | 0.992 |
| 4 | 27.11 | 4.3 | 27.3 | 0.993 |
| 5 | 33.68 | 4.2 | 33.8 | 0.996 |

Q2–Q5 are predictions and fall inside the reported 4–6. The fit trades ζe
against h_e0 (ζe of 0.55 km is small for a lower-ionosphere scale height);
the frequencies are well constrained, the split between the two scale
heights is not.

![Schumann resonances](viz/fig5_schumann.png)

### Layer 2 refinements (`atmosphere2.go`)

Declared, illustrative inputs; the three global anchors still calibrate.

- **Two-scale profile** (boundary layer 1.5 km, free-air scale height 5 km;
  H_BL solved = 1.09 km): V_I 249.67 kV, E0 119.8 V/m, half the space charge
  now below 0.72 km. τ = ε0/σ0 = 531 s is unchanged: Q = ε0E0A and I = JA make
  R·C_eff = ε0/σ0 for any profile.
- **Land (29 %, σ0 1.0×10⁻¹⁴ S/m) and ocean (2.2×10⁻¹⁴ S/m) in parallel,**
  same storm current: V_I 224.8 kV; land 160 A, ocean 860 A; E0 = 108 V/m over
  both (one ionosphere, J ∝ σ0).
- **Storm generators with their own paths** (up to the ionosphere, down to the
  ground, a local return between the charge centres), generator current set so
  that 1020 A still reaches the ionosphere:

| R_up [Ω] | R_down [Ω] | R_cloud [Ω] | I_s [A] | reaching ionosphere | P_gen [MW] | in storms [MW] | fair weather [MW] |
|---|---|---|---|---|---|---|---|
| 50 | 100 | 1000 | 1423 | 71.7 % | 573 | 318 | 255 |
| 100 | 100 | 500 | 1928 | 52.9 % | 875 | 620 | 255 |
| 100 | 500 | 250 | 4468 | 22.8 % | 3851 | 3596 | 255 |

![Global circuit](viz/fig4_global_circuit.png)

### Layer 2 with the solar wind (`solarwind.go`)

The solar wind is the global circuit's second generator, the
magnetospheric one (Rycroft, Israelsson & Price 2000, Fig. 1; Tinsley,
*Space Sci. Rev.* 94, 231, 2000). It is a conducting plasma flowing through
the interplanetary magnetic field (IMF). Like the copper of a homopolar
disk, it sees a motional field −v×B and drives current, and the field lines
the dipole opens to it map that potential onto the polar caps as a
dawn–dusk drop Φ. The energy is the flow's kinetic energy, so the generator
is booked on the **Mechanical** channel (plasma flow). The storms stay on
Thermal.

The two magnetic fields set the coupling:

- **Earth's dipole** sets the obstacle. The magnetopause stands at
  R_mp/R_E = (2B0²/(μ0·k·ρv²))^(1/6) (Chapman & Ferraro 1931; k = 0.88,
  Spreiter et al. 1966). The polar cap is the dipole flux beyond it,
  sin²θc = R_E/R_mp (a declared approximation: the open flux also grows with
  southward IMF).
- **The IMF** sets the potential, by the fit of Boyle, Reiff & Hairston
  (*JGR* 102, 111, 1997): Φ = 1e-4·v² + 11.7·B·sin³(θ/2) kV, with v in km/s,
  B in nT and θ the clock angle. The first term is viscous interaction, the
  second reconnection.

**Circuit.** The layer-2 ladder is split into a low-latitude column and the
dawn and dusk halves of both caps. Each half's top is held at V_I ∓ u by a
source of the generator, where u = 2Φ/(3π) is the average of a linear
dawn–dusk potential over a half-cap. The Pedersen sheet is a resistor
R_P = 32/(9π³Σ_P) between the two tops, which gives the uniform cap's Joule
heat (π/2)·Σ_P·Φ² for both hemispheres. Σ_P = 5 S, or 10 S in the storm
case, is declared.

| case (declared) | v [km/s], n [cm⁻³], B [nT], clock | R_mp [R_E] | θc | Φ [kV] | polar J dawn / dusk | Joule [GW] | ε [GW] | kinetic [GW] |
|---|---|---|---|---|---|---|---|---|
| quiet, IMF dawn–dusk | 400, 5, 5, 90° | 10.47 | 18.0° | 36.7 | 0.969 / 1.031 | 10.6 | 49.7 | 3739 |
| quiet, IMF northward | 400, 5, 5, 0° | 10.47 | 18.0° | 16.0 | 0.986 / 1.014 | 2.0 | 0 | 3739 |
| IMF southward | 450, 5, 10, 180° | 10.06 | 18.4° | 137.2 | 0.883 / 1.117 | 148 | 895 | 4922 |
| storm (CME), Σ_P 10 S | 700, 20, 20, 180° | 6.89 | 22.4° | 283.0 | 0.760 / 1.240 | 1258 | 5569 | 34775 |

- **The global V_I is unchanged**: 249.83–249.84 kV with or without the wind.
  The dawn and dusk halves shift by ±u, so the overhead potential averages
  out. What the wind changes is the polar air–earth current, by ±u/V_I
  (±3 % quiet, ±12 % southward, ±24 % in the storm), in the sense reported at
  high latitudes (Tinsley & Heelis 1993; Corney et al. 2003).
- **Every joule comes from the flow.** The Mechanical-channel inflow equals
  the Pedersen heat plus the extra fair-weather heat it causes in the caps
  (2u²/R, 0.18 MW southward), to 2e-10. The storms still supply
  V_I·I = 254.9 MW, and the engine ledger closes.
  - Joule heat is 0.05–4 % of the wind's kinetic power through the
    magnetopause.
  - With a southward IMF component, Joule heat is 0.17–0.23 of Akasofu's ε
    (Perreault & Akasofu 1978).
  - ε counts reconnection only, so it is 0 for a northward IMF, where the
    viscous term still gives 2 GW.
- **The field gates; the flow pays.** At the same quiet wind (400 km/s,
  5 cm⁻³, 5 nT), turning the IMF from north to south raises Φ from 16 to
  74.5 kV and the Joule heat from 2.0 to 43.6 GW (×22). The kinetic power on
  hand, 3.7 TW, is the same.
- **Dipole weakened** (layer 1's field during a reversal, southward case; Φ
  scaled with R_mp, declared):

  | dipole | R_mp [R_E] | θc | Φ [kV] | Joule [GW] |
  |---|---|---|---|---|
  | ×1 | 10.06 | 18.4° | 137.2 | 148 |
  | ×0.5 | 7.99 | 20.7° | 108.9 | 93 |
  | ×0.2 | 5.89 | 24.3° | 80.3 | 51 |
  | ×0.05 | 3.71 | 31.3° | 50.6 | 20 |

  The caps grow and spread the wind's potential over more of the globe, but
  a smaller obstacle intercepts less of the wind.

**Limits.**

- Boyle's fit does not saturate. Measured cross-cap potentials level off
  near 200–250 kV in strong storms (Siscoe et al., *JGR* 107, 2002), so the
  283 kV storm value is an upper estimate.
- The caps are uniform, with one conductance and the layer-2 profile; the
  real auroral oval carries most of the Pedersen current.
- The dipole scaling of Φ is declared.

Standard prediction: magnetic fields supply no energy here either. The
IMF's orientation and the dipole's strength decide how much of the wind's
flow couples in, and the ledger books it to the flow.

## Layer 1 studies (`studies.go`)

**Convergence (task 2).** Counts at a fixed time depend on the integrator;
the interval distribution does not. RK4 over t = 20 000 at h = 0.004, 0.002,
0.001, 0.0005: 1385, 1442, 1470, 1473 reversals, mean 14.35 → 13.49; two-sample
KS against the finest step p = 0.01, 0.65, 0.88. The circuit at max step 0.02,
0.01, 0.005 (t = 4000) against the finest RK4: p = 0.13, 0.38, 0.39.

**The (μ, A) plane against the polarity record (task 3).** A parametric
bootstrap KS test (mean fitted, 400 resamples) rejects exponential intervals
everywhere (p ≤ 0.0025, the floor). μ = 0.5 with A ≥ 2 is periodic (CV 0).
Longest/mean ≤ 6 (record: the Cretaceous Normal Superchron, ≈ 38 Myr, against a
Cenozoic mean of 0.2–0.3 Myr, ≳ 100); the last swing before a reversal is
8–23 % *above* the median swing where the machine is chaotic, where the
record shows the dipole weakening (Valet & Meynadier 1993).

![Reversal statistics](viz/fig6_reversal_statistics.png)

**paper107 variations (task 4;** Evans, Amador & Eckardt, `reference/paper107.pdf`**).**

| Variation | Built as | Result |
|---|---|---|
| a. modulated torque G = 1 + 0.3 sin(ωd t) | SIN current sources on the shafts | reversal rate 0.03–0.14 per unit time (0.075 unmodulated), highest near 0.8 ωn; RMS field unchanged; circuit = RK4 (7.6×10⁻³ over t ≤ 10) |
| b. each disk on its own speed drive | voltage sources on the mechanical nodes | growth (−R + M√(ω1ω2))/L, circuit = exact to 4 decimals; opposed speed modulation decays at the old threshold |
| c. feedback coil around each disk | G[0][0] = −K·M (the element books ω·G·i as a drop) | K ≥ 0.125: one polarity, no reversals; K = −0.5: 21 reversals against 1438, the coil's I² torque drives the shafts; circuit = RK4 to 1.4×10⁻³ |
| d. Tesla's opposed fields | case 4: co-rotating, coil 2 rewound | λ = −1 ± i about I = 0, the field dies; Tesla's magnets excite separately |
| e. rotating-frame terms | one disk at ω(t) = 5 sin 10t | machine = exact to 7×10⁻⁶; for a 1 T, 10 cm, 50 rev/s lab disk the Stewart–Tolman, centrifugal and Coriolis terms are 6×10⁻¹¹, 2×10⁻⁹, 4×10⁻⁹ of the motional EMF |

None adds energy; every ledger closes. The ECE reading stays in the register
(H15, H16) with this as its standard prediction.

![paper107 studies](viz/fig7_paper107_studies.png)

## Linking the layers (`coupled.go`)

1. **One network for layers 2 and 3.** Each colatitude band of the cavity
   ladder takes the band's air column (layer-2 shells, two-scale profile, to
   100 km) as its shunt; the column tops are joined by the ionosphere's series
   path (μ0·h_m, h_m = 90 km, with its loss). 61 bands × 40 shells:
   - DC: one equipotential ionosphere, 249.6–250.3 kV across all bands, 255 MW,
     ledger 2×10⁻⁹;
   - ELF, same elements: peaks 7.2, 13.0, 18.9, 24.9, 30.9 Hz (measured 7.8,
     14.3, 20.8, 27.3, 33.8), with no fitted electric height: h_e comes from
     σ(z) = ωε0 in the profile, 45.6 km at 8 Hz, 52.7 km at 33 Hz (fit: 52.3).
2. **Dynamo → atmosphere.** The dipole shields the air from galactic cosmic
   rays (cutoff rigidity ∝ dipole moment), σ ∝ √q (ion–ion recombination).
   With the unshielded ion production declared as 2× today's, V_I falls to
   177 kV (circuit: 176.7 kV) and τ to 376 s when the dipole vanishes; over a
   Rikitake run V_I dips to 177 kV at each reversal. Quasi-static: minutes
   against millennia.
3. **One ledger.** Dynamo on the mechanical channel (ohmic losses estimated
   0.2–0.5 TW, Christensen & Tilgner, *Nature* 429, 169, 2004), storms on the
   thermal channel; the cavity draws on lightning. No layer powers another.

![Layers linked](viz/fig8_layers_linked.png)

## The stacked design (`stacked.go`)

The two disks (eddies) on one axis, one above the other, each inside the coil
fed by the other, instead of side by side: in the core's terms, two eddies
stacked along the rotation axis. The couplings come from the copper machine
of [homopolar](../homopolar) (`dual.go`) scaled to the disk radius (coil
1.2 r_o, 0.4 r_o long), with `em.MutualCircles` and `em.Nagaoka`:

| gap [r_o] | KS (coil on its own disk / M) | KM (coil–coil / L) |
|---|---|---|
| 0.53 (the homopolar machine) | 0.519 | 0.387 |
| 1 | 0.263 | 0.193 |
| 2 | 0.081 | 0.062 |
| 6 | 0.0052 | 0.0042 |

In the circuit the coils are inductors with a Mutual element and the machine
elements carry sense windings; it equals the RK4 equations to 1.2×10⁻³ and the
ledger closes (3×10⁻⁶ J).

**No gap reverses** (μ = 1, A = 1, t = 20 000). Rikitake's chaos rests on a
conserved speed difference A = ω1 − ω2: side by side, both disks feel the same
back torque M·I1·I2. Stacked, each disk also feels its own coil's KS·M·Ii²,
different on the two disks, so A drains away (gap 6 r_o: 1.00 → 0.35 at
t = 200 → 0.005 at 1000) and the field locks to one polarity, however weak the
stray coupling. Holding A with unequal drives (G = 1 ± δ) only brings
reversals back at close stacking and δ = 0.5, and then like a clock (interval
3.87, the oscillation period; CV 0.13). Stacked eddies make a stable dynamo;
irregular reversals need the two loops to couple only through each other's
field. (The side-by-side feedback coil of task 4c locks the field for the same
reason.)

![Stacked design](viz/fig10_stacked.png)

### With bucking feedback coils (`stacked_feedback.go`)

Stacking locks the field for two reasons. Each coil's stray field on its own
disk (KS) drains A, and the two coils' shared flux (KM) damps the swing that
carries the field through zero. With KS removed and A held at 1, KM = 0.03
still reverses (318 times in t = 5000) and 0.04 never does.

A feedback coil round each disk, in that disk's own loop and wound against the
stray field (K = −KS), cancels the first cause: both disks feel the same back
torque M·I1·I2 and A stays at 1. It does nothing to KM, so the field reverses
only from a gap of about 3 r_o, where KM < 0.03:

| gap [r_o] | KS | KM | reversals, t = 20 000, no coils | with K = −KS | mean interval | CV |
|---|---|---|---|---|---|---|
| 0.53 | 0.519 | 0.387 | 0 | 0 | — | — |
| 2 | 0.081 | 0.062 | 0 | 0 | — | — |
| 3 | 0.033 | 0.026 | 0 | 1307 | 15.06 | 1.02 |
| 4 | 0.016 | 0.013 | 0 | 1432 | 13.81 | 1.01 |
| 6 | 0.005 | 0.004 | 0 | 1433 | 13.81 | 0.96 |

The kronspice circuit at 4 r_o flips the field 18 times by t = 500 (RK4 19).
Its first flips fall at t = 179.07, 186.42, 190.08 against RK4's 179.06,
185.34, 189.76; later ones part, as two runs of a chaotic machine do. Ledger:
drives 1247.27 = heat 1244.61 + Δstored 2.658, residual −0.005, engine
mismatch 1e-5. The coils add no input: their EMF and torque are one
speed-voltage pair, paid by the drives (`TestStackedFeedbackFlips`).

![Stacked with feedback coils](viz/fig13_stacked_feedback.png)

![Animation: the field each disk sits in reverses 18 times by t = 500 with the coils; without them A drains and the field locks](viz/stacked_feedback.gif)

`viz/animate_stacked_feedback.py` draws the animation from the same data: the
arrow on each disk is the field of the main coil around it (red up, blue down),
beside I1(t) and A = ω1 − ω2 with and without the bucking coils.

**Sound.** `go run ./examples/earth_machine -sound examples/earth_machine/viz`
(`sound.go`) plays I1(t) as a waveform, one unit of model time per
millisecond, so t = 20 000 lasts 20 s and the dynamo's oscillation (period
≈ 4.2) is heard near 240 Hz. A 20 Hz high-pass turns each reversal into a
thump. [`viz/stacked_feedback_coils.wav`](viz/stacked_feedback_coils.wav): the
bucking coils at 4 r_o, 1357 sign changes, a wandering buzz (strongest near
140 Hz) broken by thumps. [`viz/stacked_feedback_nocoils.wav`](viz/stacked_feedback_nocoils.wav):
no coils, A drained to 0, the field locked: one steady hum near 215 Hz. The
time scale is chosen for hearing; it is not a claim about real time.

**Soft steel cores** (`steel.go`, declared values). Each main coil wound on
soft steel: saturation Φ(m) = Is·tanh(m/Is) and eddy currents as a shorted
secondary (time constant τe = L_c/Re at zero field), 20 % of L in air.
With no saturation and τe → 0 it is the air-core machine (to 1.8e-3 at
τe = 1e-4, converging linearly). The steel does smooth the sound, by
stopping the dynamo: Rikitake's oscillation about each polarity is
neutral, the reversals ride on its slow growth, and any loss in the field
path (eddy currents with τe = 0.01, a 400th of a period) or saturation up
to 8× the steady current turns that growth into decay, so the field locks
and settles to a steady current. [`viz/stacked_feedback_steel.wav`](viz/stacked_feedback_steel.wav)
(Is = 2, τe = 0.4): no reversals, settled to I1 = 1.0436 by t = 76, a
0.08 s ring and then silence. [`viz/stacked_feedback_steel_light.wav`](viz/stacked_feedback_steel_light.wav)
(Is = 20, τe = 0.001): 36 reversals up to t = 1072, then the buzz fades
and is gone by 8.3 s. Ledgers close (residual 5e-8 and 1.4e-4 of about
4×10⁴, eddy heat 0.35 and 10.1). No kronspice circuit twin: the disk's
speed EMF needs the saturated flux Φ(m) as its coupling, which the machine
element (linear in its winding current) cannot carry.

The fluid view of the side-by-side machine: [viz/fig9_fluid_machine.png](viz/fig9_fluid_machine.png).

## Layer 7 — a nonlinear ionosphere (`ionosphere_nl.go`)

![nonlinear ionosphere](viz/ionosphere_nl.png)

**The model.** The cavity of layer 3 (fitted to mode 1, Q 5) with its
ionospheric loss made field-dependent by electron heating:
G(E) = G0/(1 + (E/Ep)²). In the collision-dominated steady state
Te/T = 1 + (E/Ep)² with ν ∝ Te (A. V. Gurevich, *Nonlinear Phenomena in
the Ionosphere*, 1978). This is the mechanism behind the Luxembourg effect
(Tellegen, *Nature* 131, 840, 1933) and HF heating experiments.
- **Heating field:** Ep = √(3kTmδ(ω²+ν²))/e ≈ 0.02 V/m for the night-time
  D region (T 200 K, δ 1e-3, ν 1e6 s⁻¹; declared).
- **Field at a band:** taken as the cavity's vertical field V/h_e, an upper
  bound on what reaches the plasma. So Vh = Ep·h_e ≈ 1 kV.
- **Drive:** two transmitters at the source band, at 7.8 and 14.3 Hz (the
  measured modes 1 and 2), received 30° away.

| source peak / Vh | drive | station f1, f2 | 2f1−f2 (1.3 Hz) | 2f2−f1 (20.8 Hz) | linear cavity at those lines |
|---|---|---|---|---|---|
| 0.01 | 1 A | 2.9 V | 7e-6 V | 2e-5 V | 1e-6, 8e-6 V |
| 0.1 | 10 A | 29 V | 3.6 mV | 3.2 mV | 4e-4, 3e-4 V |
| 0.5 | 49 A | 150 V | 0.48 V | 0.40 V | 1e-3, 9e-4 V |

With a linear ionosphere the two signals simply add. With heating, the
third-order (four-wave) products appear, and 2f2 − f1 = 20.8 Hz falls on the
measured third Schumann frequency. The 7.8 Hz line also changes (+3 % at
0.5 Vh) through the shared loss. Its sign follows from taking the loss
∝ σ(E), which is an assumption of this shunt model.

The ledger closes to 3e-5 in both runs.

**The scale.** Vh corresponds to about 20 mV/m over the whole cavity
height. Natural Schumann fields are far smaller, and real ELF transmitters
stay in the linear regime. At ELF the cavity is linear in practice; heating
the ionosphere takes HF power (HAARP, EISCAT).

## Layer 9 — NdFeB magnets under the disks (`magnet.go`)

The question: can permanent magnets under the disks start the dynamo and
amplify it, with the magnets turning with the disks?

**Model.** A magnet adds a fixed field through its disk. It enters exactly
as a coil carrying a fixed current `Mag` would: speed EMF `M·ωᵢ·Magᵢ` in the
loop and back torque `M·Iᵢ·Magᵢ` on the shaft. `Mag` is measured in units of
the field one unit of coil current makes at the disk.

- **Circuit.** The magnet is an Amperian current, a DC source, threading a
  sense winding of the disk's machine element. The magnet's own machine
  element sits on the disk's shaft (co-rotating) or on a frame held still.
- **Kron's tensors.** The magnets are two more primitive branches carrying
  impressed currents (Kron 1939, Ch. XVI). Their rows of the speed tensor
  are zero: an axisymmetric magnet turning about its axis changes no
  linkage.

**Laboratory magnet.** Take an N42 disc magnet (Ø50 × 10 mm, Br 1.32 T,
declared) 2 mm under a copper disk at 3000 rpm.

- The flux, summed from Amperian loops with Maxwell's coaxial-circle mutual
  inductance, matches the exact on-axis field (0.233 T) to 1e-3.
- The EMF is 25 mV with the brush at the magnet's edge (25 mm). It is
  14 mV at a 50 mm rim, because the return flux cancels part of it.

Results (`run_output_magnets.txt`, RK4 to t = 5000):

| Case | Reversals | Time in magnet's polarity | A = ω₁ − ω₂ at the end |
|---|---|---|---|
| No magnet, from I = 0 | never starts | — | 1 |
| Mag 1e-4, left on | 382 | 0.47 | 1.01 |
| Mag 0.001, left on | 331 | 0.53 | 0.88 |
| Mag 0.01, left on | 19, then none | 0.98 | 0.000 |
| Mag ≥ 0.03, left on | 0 | 1.00 | 0.000 |
| Opposed magnets ±0.01 / ±0.1 / ±1, left on | 565 / 549 / 1452 (CV 1.48 / 1.38 / 0.33) | 0.50–0.66 | swings over ±1 / ±7 / ±3 |
| Mag 0.1, slid away at t = 5 | 384 | 0.50 | 0.75 |
| Mag 0.1, slid away at t = 25 / 100 | 0 | 1.00 | 0.23 / 0.003 |
| Mag 1, slid away at t = 5 | 0 | 1.00 | 0.004 |
| Opposed ±0.1, slid away at t = 5 / 25 / 100 | 298 / 1133 / 313 | 0.50 | 0.26 / −0.48 / 0.22 |
| Opposed ±1, slid away at t = 5 / 25 / 100 | 1129 / 1439 / 1554 | 0.50 | −0.56 / −2.49 / −2.78 |

- **Starting.** At zero current Rikitake's machine is at an equilibrium and
  never starts: a real dynamo needs remanence or a stray field. Any magnet
  starts it, by t = 4.4 at Mag 1e-4 and by t = 0.5 at Mag 1. The start
  costs the magnets nothing.
- **Amplification.** The machine's own current (|I| ≈ 1) is 10–10⁴ times
  the magnet's equivalent current. That is the dynamo's gain, and the shaft
  drives pay for all of it. Over the circuit run (Mag 0.1, t = 200): drive in
  366.8 = heat 365.6 + Δstored 1.22, residual 2e-6. The magnets' sources
  deliver 3e-27 J.
- **Reversals.** Aiding magnets left in place stop the reversals.
  - The reason is not the bias as such. Their back torques `M·Iᵢ·Magᵢ`
    break the conservation of A = ω₁ − ω₂.
  - A drains to 0, and the machine locks onto the magnets' polarity. The
    stacked design (above) and the aiding feedback coil (task 4c) lock the
    same way.
  - At Mag 0.01 this takes 19 reversals; from 0.03 up there are none.
- **Opposed magnets** (one on each disk, opposite signs). Each favours a
  different polarity, so neither wins. The machine keeps reversing, left on
  or slid away, but it is no longer Rikitake's machine:
  - Their back torques push A back and forth instead of draining it. A
    swings over about ±1 at ±0.01, ±7 at ±0.1 and ±11 at ±0.3, so the disks
    speed up and slow down by large amounts.
  - Reversals come 1.6–4× more often (mean interval 8.8–3.4 against 14.4).
  - Weak and moderate opposed magnets (±0.01–0.3) make the reversals *less*
    regular: CV 1.4–1.5 against Rikitake's 1.0, longest interval up to 12×
    the mean.
    - Many of the new events are fast flips, as short as 0.21. The free
      machine's shortest interval is 3.45, set by its 4.2 oscillation
      period. These flips happen when the field is weak and the magnets pull
      I₁ through zero, so they are not full reversals.
  - A strong pair (±1) makes them clock-like: CV 0.33, longest 1.4× the
    mean, interval 3.4.
  - Slid away, an opposed starter leaves A at a scrambled value (−2.8 to
    +0.26 here, sign included), not at 0. The machine keeps reversing (298–1554
    reversals in t = 5000), but as a Rikitake machine with that new A, so its
    statistics depend on when the magnets left. A negative A means disk 2
    now runs faster than disk 1.
  - The polarity record of the Earth is irregular, with no clock and
    superchrons. Opposed magnets do not move the model toward it: weak pairs
    add fast flips, strong pairs make a clock.
- **Loosely coupled starter magnet.** Here the magnet starts the machine and
  is then slid away, its coupling falling as e^(−(t−t_off)/1).
  - After that, A is conserved again at whatever the magnet left.
  - Withdrawn before A drains (a weak magnet, or an early removal), it
    leaves Rikitake's reversals intact: Mag 0.01 at any t_off, Mag 0.1 at
    t = 5.
  - Left longer, the machine stays near its equilibrium, where even plain
    Rikitake never reverses (started within ~0.2 of it: 0 reversals; 0.3
    off: 18).
  - So the best starter is weak and brief: enough to seed the field, gone
    before it drains A.
- **Stationary vs co-rotating magnets.** The traces are identical (max
  |ΔI₁| = 0). A co-rotating magnet of inertia 0.5 equals stationary magnets
  on shafts of inertia 1.5, bit for bit. The EMF comes from the disk's motion
  relative to the circuit, not relative to the magnet (Faraday's co-rotating
  magnet, 1832; Feynman Lectures II §17-2). The magnet's rotation adds only
  inertia.
- **Twins.** kronspice vs RK4 agree to 0.0094 for t ≤ 10. Kron's tensors
  with magnet branches equal the direct equations to round-off. The magnets'
  rows do no work.

Standard prediction beside it: permanent magnets supply field, not energy.

![Magnets under the disks](viz/fig12_magnets.png)
A magnet in a self-excited dynamo is a seed (as remanence is in real
dynamos) and a polarity bias. Every joule in the loops comes from the shaft
drives.

## Layer 8 — dynamo networks (`network.go`)

Rikitake's two disks generalized to N disk dynamos, toward the two features
of the polarity record the two-disk machine misses: superchrons (the
Cretaceous Normal Superchron lasted ~40 Myr against a mean chron of a few
hundred kyr) and a weakening of the field before reversals (Valet,
Meynadier & Guyodo, *Nature* 435, 802, 2005). Glatzmaier & Roberts'
self-consistent dynamo (*Nature* 377, 203, 1995) is the benchmark for a
dynamo of many degrees of freedom: a reversal is a short transition between
long chrons, the dipole dropping through it.

```
go run ./examples/earth_machine -layer 8        # ≈ 2 minutes; output in run_output_network.txt
```

**The networks.** Disk k turns in the field of other loops' coils:

- **ring:** disk k in coil k−1;
- **all-to-all:** disk k in every other coil, each at M/(N−1).

The machine equations are L İk = −Rk·Ik + M·ωk·Bk and C ω̇k = Gk − M·Ik·Bk,
with Bk the field disk k sees. The dipole is the mean loop current D. At
N = 2 both topologies are Rikitake's machine: RK4 is bit-identical to
`main.go`'s. In kronspice each disk is a machine element (as in
`stacked.go`): its radial path and the coils it turns in are 1 nH windings
with G[0][j] = −M·Fkj, and each coil's L is an inductor in its own loop.

**Twins.** The kronspice networks follow RK4 to 3–8×10⁻³ over t ≤ 10 (the
trapezoidal error at dt = 0.01; chaos separates them later), with ledger
mismatches of 2×10⁻⁶ to 2×10⁻⁵ J (N = 2–5).

**Why some networks lock.** Both topologies are circulant, so Fortescue's
symmetrical components (Kron's tool for polyphase machines) split the
linearized network about its symmetric steady state (Ik = 1, ωk = 1) into N
blocks of 2×2. Mode 0, all disks alike, is one self-excited (Bullard) disk:
a centre at ±1.414i. The other modes make the disks differ, and decide
everything:

| | largest growth of the modes m ≠ 0 | long runs (t = 20 000) |
|---|---|---|
| all-to-all, N = 3–8 | −0.50 to −0.67 (decay) | the disks synchronize onto one Bullard disk; polarity locked |
| ring, N = 3–8 | +0.085 to +0.155 (grow) | reversals, except N = 3 (a non-reversing attractor, D rms 1.12) |

The modes are checked as eigenpairs of the finite-difference Jacobian
(`TestNetModesAreEigenpairs`). The same mechanism locks the stacked design
and the aiding feedback coil (task 4c): anything that pulls the disks
together locks the field.

**Statistics** (RK4, h = 0.005, t = 20 000; D's sign with a 5 % floor):

| network | reversals | mean chron | CV | longest / mean | transition / mean | last swing / median | mean \|D\| before / overall |
|---|---|---|---|---|---|---|---|
| N = 2 (Rikitake) | 1396 | 14.2 | 1.00 | 5.6 | 0.22 | 1.20 | 0.94 |
| ring N = 4 | 2198 | 9.1 | 0.75 | 6.0 | 0.22 | 1.19 | 0.95 |
| ring N = 5 | 1892 | 10.5 | 0.95 | 10.7 | 0.26 | 1.01 | 1.00 |
| ring N = 8 | 2996 | 6.6 | 1.03 | 11.6 | 0.25 | 0.99 | 0.98 |
| ring N = 4, Gk = 1 + 0.5 cos(2πk/4) | 507 | 38.7 | 1.27 | 8.8 | 0.043 | 1.40 | 0.88 |

The chron lengths are never exponential: the bootstrap p is 0.003, the
smallest the test can give. The one exception, ring N = 6 with δ 0.3, is a
transient that locks by t ≈ 1,200 (85 chrons of mean 13), and the run flags it. "Transition" is the time
|D| stays below half its RMS. The unequal drive brings transitions down to
4 % of a chron, the short-transition, long-chron shape of Glatzmaier &
Roberts and of the record (transitions of a few kyr, Clement, *Nature* 428,
637, 2004, against chrons of a few hundred kyr). Neither the last swing
(≥ 1) nor the mean field over the 10 time units before a reversal (0.88–1.00)
shows the record's weakening. Within a chron the field is weaker the longer
the chron (rank correlation of mid-chron |D| with length −0.4 to −0.8).

**Superchrons from a slow drive.** Glatzmaier, Coe, Hongre & Roberts
(*Nature* 401, 885, 1999) tie the reversal rate to the core–mantle boundary,
which changes over tens of Myr. Its stand-in here is a declared, not
measured, slow modulation of every drive, Gk·(1 + a·sin(2πt/P)), with P far
longer than a chron (t = 180 000):

| network | a | P | longest / mean | reversals at high / low drive | longest chron at | its mid-chron \|D\| / mean |
|---|---|---|---|---|---|---|
| N = 2 (Rikitake) | 0.5 | 30 000 | 23 | 8594 / 5790 | drive minimum | 0.91 |
| ring N = 5 | 0.5 | 30 000 | 43 | 10612 / 7058 | drive minimum | 0.53 |
| ring N = 4, δ 0.5 | 0.2 | 10 000 | 9 | 2937 / 2110 | — | 1.01 |
| ring N = 4, δ 0.5 | 0.5 | 10 000 | 65 | 4633 / 1149 | drive minimum | 0.74 |
| ring N = 4, δ 0.5 | 0.5 | 30 000 | 175 | 4865 / 1155 | drive minimum | 0.74 |
| ring N = 4, δ 0.5 | 0.7 | 30 000 | 337 | 5836 / 783 | drive minimum | 0.60 |

The heterogeneous ring under a deep, slow modulation gives chrons of
100–340 times the mean, the record's superchron ratio. It holds one
polarity through every drive minimum: each 180 000-unit run has six
superchrons, one per minimum and centred on it (163–175 mean chrons at
a = 0.5, 318–337 at a = 0.7), four of one polarity and two of the other,
and each lasts about the low-drive half-cycle (Fig. 11c, e). So the
superchron is set by the declared forcing and its period, not made by the
network. Its field is weaker than average (0.60–0.74 of the mean |D|), where
Tarduno, Cottrell & Smirnov (*Science* 291, 1779, 2001) report a strong
field in the Cretaceous superchron.

![Dynamo networks](viz/fig11_networks.png)

**Standard prediction beside it.** These are low-order models. A real
dynamo has the dipole as one mode of a turbulent field, and Glatzmaier &
Roberts' reversal comes out of the full MHD equations. The disk networks
reproduce the short transition between long chrons and, under a slow
boundary drive, the superchron. They miss the weakening before reversals
and the strong superchron field.
