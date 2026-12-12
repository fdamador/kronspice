# Transmon grown from an island (quantum stage Q7)

The embryo is one node, `q`, with a 1 GΩ resistor to ground standing for
the qubit's environment, and a junction model (`I_c` 30 nA, 2 fF per unit
area). The genetic algorithm may add capacitors and Josephson junctions
(the gene is the junction's area) and is scored on the circuit's own
quantum spectrum:

- `qubit_frequency`: f01 = 5 GHz,
- `qubit_anharmonicity`: α = f12 − f01 = −250 MHz,
- `qubit_t1`: T1 ≥ 50 µs from the resistor (first-order mode damping,
  `quantum.Losses`),
- `parts`: a small parsimony weight.

A single node of capacitors and junctions is solved exactly in the charge
basis at n_g = ¼; anything else by black-box quantization
(`evo.Qubit`).

```bash
go run ./cmd/evolve -config examples/transmon_topology/config.json
```

Seed 1 (120 × 60, about a minute) gives

```
C_g1 0 q 81.56f
J_g2 q 0 jjq 0.5007
J_g3 q 0 jjq 0.5368
C_g4 q 0 3.170f
```

two junctions in parallel (E_J/h 15.458 GHz) on 86.8 fF (E_C/h
0.2231 GHz): f01 5.0192 GHz, α −249.9 MHz, T1 86.8 µs. scqubits'
`Transmon` with the same E_J, E_C and n_g gives f01 = 5.019160461275 GHz
and α = −0.249898995021 GHz; kronspice agrees to 8e-15 and 2e-13
(`quantum.TestScqubitsTwin`).
