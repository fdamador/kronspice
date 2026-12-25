# quantum_optics — photons, open systems and quantized lines as circuit parts

Stage Q8 of `doc/quantum-plan.md`. Runs the new `quantum/optics` package:

```
go run ./examples/quantum_optics            # all four parts
go run ./examples/quantum_optics -part 2    # one part
```

Output of the last run: [`run_output.txt`](run_output.txt).

| Part | Experiment | What it shows |
|---|---|---|
| 1 | Hong–Ou–Mandel dip | Two photons on a 50:50 beam splitter: coincidences (1 − V)/2 against the delay, exact to 1e-14 |
| 2 | CHSH with a type-II SPDC pair | S against pump (pairs per pulse), detector efficiency and dark counts; one pair and ideal counters give 2√2 |
| 3 | Heralded single photons | Herald probability and g⁽²⁾(0) against squeezing; g⁽²⁾ → 0 at weak pumping |
| 4 | Quantized λ/2 line + qubit | Kron's 40-section ladder quantized (modes equal the closed form to 1e-10), zero-point voltages, couplings g_k, damped vacuum Rabi oscillation with its ledger |

## The parts as circuit elements

- **Sources**: `Fock`, `Coherent`, `TwoModeSqueezed` (one SPDC beam pair),
  `PolarizationPair` (type-II SPDC, Bell state |Ψ⁻⟩ plus multi-pair terms),
  `Heralded`.
- **Network**: `NewNetwork(m).BeamSplitter(i, j, θ, φ).PhaseShift(i, φ).Loss(i, sink, η)`.
  Elements compose as Kron's change of frame U = Uₙ⋯U₁ on the mode
  amplitudes; photon-number states pass exactly by permanents.
- **Detectors**: photon counters (`CountPOVM`) and threshold detectors
  (`Clicks`) with efficiency and dark counts; `Correlation` for a Bell
  analyzer.
- **Open systems**: `Master` — any Hamiltonian, jump operators and drives,
  RK4, steady state, Alicki's heat per channel and the drive's work.
- **Lines and cavities**: `NewLine` (λ/2 or λ/4 ladder quantized by
  `quantum.Quantize`), `MultimodeQED`, `JaynesCummings`.

## Checks (quantum/optics tests)

| Twin | Agreement |
|---|---|
| Damped detuned Jaynes–Cummings (thermal cavity, atom decay and dephasing) vs `qutip.mesolve`, steady state vs `qutip.steadystate` | 6.6e-11; 1e-9 |
| Driven cavity, time-dependent drive, vs QuTiP; steady ⟨n⟩ = ε²/(Δ² + κ²/4) | 1e-9; ledger with drive work 4e-14 |
| SPDC CHSH (r = 0.3, η = 0.8, dark 1e-4) vs the same experiment in QuTiP | 1e-11 (S = 2.849879004029) |
| Heralded photon (p, ⟨n⟩, g⁽²⁾) vs QuTiP | 1e-10 |
| Ideal Bell correlators and a dual-rail interferometer vs Qiskit statevectors | 1e-13, 1e-14 |
| HOM (1 − V)/2, Mach–Zehnder, Fock unitarity and [U, N] = 0, Ryser permanent, spontaneous decay e^(−γt) with its heat, Gibbs steady state | ≤ 1e-12 |
| Line modes vs closed-form ladder dispersion; Σ_k V_zpf² vs Quantize's ⟨V²⟩ | 1e-10 |
| Multimode vacuum Rabi splitting vs 2g | 2e-4 (the far modes' dispersive pull) |

Reference numbers come from `internal/golden/ref/quantum_optics_ref.py`
(QuTiP 5.4.0, Qiskit 2.6.3; numbers only, no code).

## A note on the Bell test

With threshold detectors, counting only events with exactly one click on
each side, multi-pair emission raises the apparent S *above* Tsirelson's
2√2 (2.85 at r = 0.3, 3.04 at r = 0.6). This is not new physics: the kept
events are not a fair sample of all emissions (the detection loophole;
Pearle 1970, Garg & Mermin 1987). QuTiP gives the same numbers, so the
simulator reproduces the experiment, artifact included. Loophole-free
tests use high-efficiency detectors and count every event.
