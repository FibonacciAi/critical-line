# Zeta circuit: the modular surface as an LC network

A one-port network of 320 capacitors and 689 inductors whose reflection phase reproduces φ(s), the scattering
coefficient of the cusp of SL₂(ℤ)∖ℍ (even sector). Its group delay dips at r = γ/2 for the zeta zeros 1/2 + iγ.

- `fem.py`: mesh of the triangle 0 ≤ x ≤ 1/2, |z| ≥ 1, y ≤ 3; P1 finite elements (cotangent stiffness = inductors,
  lumped mass = capacitors to ground); top row tied to one port; the horn above y = 3 is the exact zero-mode
  Dirichlet-to-Neumann map. Convergence: 320 nodes puts dips 0.02/0.05/0.09/0.13 below γ/2 (zeros 1–4); 1,149 nodes 0.002–0.03.
  |φ| = 1 to 1e-15 (lossless).
- `tol.py`: port-admittance readout, pruning of weak links, ±1/2/5 % Monte Carlo (12 boards each): all four dips on every board.
- `netlist.py`, `design.py`: SPICE export and ngspice-42 runs. Impedance scaled to ~50 Ω (L0 = 8.90 µH, C0 = 142.87 nF).
  Predicted zeros 1.000, 1.485, 1.766, 2.148 MHz; ngspice with E24 values finds 0.997, 1.482, 1.755, 2.133 MHz.
  Coil Q 30: dips deepen to about −18, same places. Coil Q 15: past critical coupling each dip becomes a peak at the same place.
- `modular_surface.cir`: build netlist (E24 values). `bom.csv`: parts with node connections. `zeta_circuit.html`: build sheet.

Not modelled: trace capacitance, coil self-resonance, mutual inductance. Not a Hilbert–Pólya system (resonances of an
open system) and not a test of RH.
