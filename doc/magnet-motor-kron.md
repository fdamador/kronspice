# Magnet motor experiment: Kron's equations

Design by FDA (2026-12-16), drawn in
`examples/magnet_motor/viz/design_diagram.png`: one axle carries a drive
motor, a magnet generator A and a repelling-magnet stage B. This note
writes the whole machine as one Kron system: a list of windings, one
inductance matrix L(θ) that depends on the shaft angle, a resistance
matrix, and one mechanical coordinate θ (G. Kron, *Equivalent Circuits of
Electric Machinery*, 1951, Epilogue eqs. 2–4, pp. 254–256; B. Hoffmann,
*Rev. Mod. Phys.* 21, 535, 1949, eqs. 1–8).

## 1. Coordinates

| # | Winding | Where | Driven by |
|---|---|---|---|
| 1 | main stator winding | drive motor | mains through R_1 |
| 2 | auxiliary stator winding (90°) | drive motor | mains through C_run and R_a |
| 3, 4 | squirrel cage as two rotor coils d, q | drive motor | shorted through R_r |
| 5 | magnet ring of rotor A | generator A | constant current I_m |
| 6 … 17 | pickup coils on the 12 steel teeth | generator A | load R_L (coils in series) |
| 18 | magnet ring of rotor B | stage B | constant current I_m |
| 19 | magnet ring of stator B | stage B | constant current I_m |
| θ | shaft angle | all three | inertia J, friction b |

**Magnets as windings.** A permanent magnet is replaced by its Amperian
current sheet (J = ∇×M), which is a winding carrying a constant current
(Furlani, *Permanent Magnet and Electromechanical Devices*, 2001, §3.2).
Kron's frame then holds magnets, steel and copper in one metric. The
constant current is held by an ideal current source, so the ledger shows
exactly what the magnets give and take on every step; over whole turns in
steady running that must be zero (§5).

## 2. The metric L(θ)

All values in the example are declared in `params.go`.

**Drive motor** (Hoffmann eq. 42, two poles, plus an auxiliary winding at
90° for starting and running):

```
L_11 = L_s        L_22 = a²·L_s       L_33 = L_44 = L_r
L_13 = M cos θ    L_14 = −M sin θ
L_23 = a·M sin θ  L_24 = a·M cos θ
```

**Generator A** (12 magnets, 12 teeth; the tooth flux of coil k goes as
(−1)^k cos 6θ and the coils are wound alternately, so all add):

```
L_5,k  = Ψ_A(g_A)·cos 6θ / I_m              k = 6 … 17   (magnet to coil)
L_k,k  = L_c0 + L_c12·cos 12θ                            (coil self, tooth reluctance)
L_55   = L_m0 + (2 W_cog / I_m²)·cos 12θ                 (cogging: 12 poles on 12 teeth)
```

Ψ_A = N_c·B_g·A_t with B_g = B_r·t_m / (t_m + μ_r g_A) (magnetic circuit
of magnet and air gap g_A).

**Stage B** (like poles face at θ = φ_B):

```
L_18,19 = −(W_B(g_B) / I_m²)·cos 6(θ − φ_B)
W_B(g)  = A_B·(μ0 M1² / 2k)·(1 − e^(−k t_B))²·e^(−k g),   k = 6/R_B,  M1 = (4/π)·B_r/μ0,  A_B = 2π R_B L_B
```

the interaction energy of two facing magnet rings at their fundamental
pole harmonic (two-dimensional magnetostatics: each harmonic of a magnet
sheet decays as e^(−k·distance)). g_B is the spacing FDA wants to adjust;
φ_B is how B is turned relative to A on the shaft.

## 3. Equations of motion

Lagrange–Maxwell in Kron's frame I (all coils fixed to their own iron,
so the speed matrix G is zero and the motion is carried by L(θ)):

```
v = R·i + d/dt( L(θ)·i )                       (19 winding equations)
J·dω/dt = T_e − b·ω,     dθ/dt = ω
T_e = ½·iᵀ·(∂L/∂θ)·i                           (Kron 1951 Epilogue eq. 4)
```

T_e splits by stage, because the stages share no windings:

```
T_motor = M·i_1·(−i_3 sin θ − i_4 cos θ) + a·M·i_2·(i_3 cos θ − i_4 sin θ)
T_A     = −6·(Ψ_A/I_m)·i_5·Σ_k i_k·sin 6θ − 6·L_c12·Σ_k i_k² sin 12θ − 12·W_cog·sin 12θ
T_B     = 6·W_B(g_B)·sin 6(θ − φ_B)
```

## 4. What each meter reads

| Meter | Quantity | Formula over N whole supply cycles |
|---|---|---|
| 1 | input V, A | V_rms, I_rms of the mains source |
| 1 | input W | P_in = ⟨v_s·i_s⟩ |
| 1 | kVA, PF | S = V_rms·I_rms / 1000, PF = P_in / S |
| 2 | shaft | ⟨ω⟩, ⟨T_motor⟩, ⟨ω·T_A⟩, ⟨ω·T_B⟩ |
| 3 | coil output | V_rms, I_rms, P_out = ⟨v_L·i_L⟩ on R_L |

## 5. Energy books

Per step, Kron's frame makes the network lossless apart from the
resistors (iᵀ·v = d/dt(½iᵀLi) + ω·T_e), so

```
P_in + P_magnets = P_R(motor) + P_R(coils) + P_load + b·ω² + d/dt(½iᵀLi + ½Jω²)
```

**The standard prediction for stage B.** T_B is the derivative of an
energy W_B(θ) that repeats every 60°, so over one turn ∫T_B dθ = 0 for
every spacing g_B and every phase φ_B. Stage B can store and return
energy inside a turn, smooth or roughen the torque, and change the
speed ripple, but over whole turns it supplies nothing. The coil load
puts a mean drag P_out/ω on the shaft, and only the motor can pay it.
The magnets of A likewise add nothing over a turn. The simulation checks
both on every run: P_magnets over whole turns must be zero to round-off.

## 6. Evolution

NSGA-II (`evo`) over: stage B's size (ring radius R_B, magnet thickness t_B,
stack length L_B; FDA: B's magnets bigger and adjustable), its spacing g_B
and phase φ_B, and g_A, N_c, R_L, C_run. B's rotor inertia grows with its
size and is added to J. Two objectives,
as FDA asked: least AC input power, most coil output power. Each design
is a full transient of the three-stage machine to steady speed;
infeasible designs (motor stalls) are constrained out.
