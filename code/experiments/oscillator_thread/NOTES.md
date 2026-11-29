# The oscillator thread: RH, the ETH refutation, and the quantum harmonic oscillator

Status labels: **[standard]** textbook mathematics; **[source]** read in the code or paper cited;
**[checked]** verified numerically here (`checks.py`, output in `checks.out`); **[open]** conjecture or question.

## 1. The two November 2026 results run on the same object

**The RH proof** (leanprover-community/riemann-hypothesis, readable edition of grh-lean; Alpöge with Claude):
- [source] `src/Lib/Weil/Fock/Basic.lean` builds "the Fock model of the Weil representation of U(ε) at a real place".
  Its operators are `raiseOp` (multiply by X_a), `lowerOp` (∂/∂X_a), the vacuum exp(−|x|²/2), and the
  Weil representation's derivative Σ u_ab A_a B_b, quadratic in raising and lowering operators.
- [source] "Heisenberg" appears in 110 files of `src`, "Fock" in 107, "Weil representation" in 89.
  The theta lifts, the seesaw identity and the exchange identity are all built from this representation.
- [source] `src/New/Determinant/Exchange/OneSquare.lean`: "One square: up then down against down then up …
  A transposed lift followed by a lift is a multiple, possibly zero, of a lift followed by a transposed lift."

**The ETH refutation** (Anthropic, "A 2^{o(n)} time algorithm for 3-SAT", Oct 2026):
- [source] Appendix B uses the Fock space V = Q[t₁, t₂, …] of the Heisenberg algebra with ∇₋ₖ = multiply by t_k and
  ∇ₖ = k ∂/∂t_k, and the relation ∇ₖ∇₋ₗ − ∇₋ₗ∇ₖ = k[k=l]·Id (eq. 76).
- [source] Appendix H: "the two directions are the two orders of multiplying two operators … one order goes up in
  degree and the other goes down."

**What is shared** [source]: the canonical commutation relation [a, a†] = 1, realised as (∂, multiplication) on
polynomials with a Gaussian vacuum: the quantum harmonic oscillator. Both proofs' central identities compare
"raise then lower" with "lower then raise". In the SAT algorithm it splits a crossing into cheaper pieces; in the RH
proof it moves theta lifts past each other along a chain of unitary groups.

**Why the same object** [standard]: by the Stone–von Neumann theorem the CCR has one irreducible unitary
representation (for fixed central character). Any argument that needs two orders of a product to differ by a
scalar lands in the oscillator representation, or in a tensor power of it.

## 2. How this reaches Riemann's own functional equation

- [standard, checked] The Fourier transform is the oscillator run for a quarter period: F = exp(−iπ/2 (H − ½)), so the
  Hermite functions have Fourier eigenvalues (−i)ⁿ. checks.py §1 reproduces (−i)ⁿ for n = 0..5.
- [standard, checked] Its fixed point, the Gaussian, gives Jacobi's θ(1/t) = √t θ(t) (§2, error ~1e-17), and its Mellin
  transform gives Riemann's ξ(s) = ξ(1 − s) (§3, error ~1e-31). This is Riemann's 1859 proof, and Tate's thesis
  (1950) does the same with Poisson summation on adeles.
- [standard] The same transformation in the Weil representation of SL₂ is the modular S-move τ → −1/τ. The
  character of the free-boson Fock space is 1/η(τ). Its modularity gives the partition asymptotics e^{π√(2E/3)}
  (Hardy–Ramanujan), and these set the ρ = 1/√2 rate of the SAT algorithm (`../rho_barrier/NOTES.md`).

## 3. The Hilbert–Pólya candidate lives in the same representation

- [standard, checked] With H = (x² + p²)/2 (oscillator), D = (xp + px)/2 (Berry–Keating) and E = (x² − p²)/2, the
  relations are [H, D] = 2iE, [D, E] = −2iH, [E, H] = 2iD (§5, errors ~1e-12). So these three operators span sl₂.
  The oscillator is the compact (elliptic) direction and xp the hyperbolic one, in the Lie algebra of the same
  metaplectic/Weil representation the RH proof uses.
- [checked] Berry–Keating's semiclassical count for xp, N(T) ≈ T/2π·log(T/2π) − T/2π + 7/8, matches the true zero count:
  at T = 100, 500, 1000, 2000 it gives 29.0, 269.6, 648.6, 1517.0 against 29, 269, 649, 1517 (§4). The remainder is
  S(T). This is the "formula" number in the Critical Line readout.
- [open] No self-adjoint operator with spectrum exactly the zeros is known. The RH proof is not of this kind: it
  proves a one-sided bound on prime sums by squeezing a determinant of theta lifts between p-adic divisibility (upper)
  and archimedean norms/Hecke L-values (lower).

## 4. What this does and does not support

Supported: the two biggest results of November 2026 both depend on the oscillator representation of the Heisenberg
group. Riemann's functional equation is the oscillator's quarter turn. The best-known Hilbert–Pólya candidate (xp)
is an element of the same sl₂. The ETH algorithm's √log barrier comes from the modularity of that representation's
character.

Not supported: that the zeros are energy levels of a physical system, or that the RH proof is a spectral argument.

Open questions this suggests (question 1 is now answered in `DICTIONARY.md`: no, see the verdict there):
1. Is the ETH paper's crossing decomposition (eq. 76, Lemma 9) a finite-dimensional shadow of a seesaw/exchange
   identity of the kind in `OneSquare.lean`? Both are "raise–lower vs lower–raise" identities in a Weil
   representation. A precise dictionary could transfer tools in either direction.
2. The RH proof's lower bound uses norms of theta lifts (Rallis inner product formula: L-values). The SAT algorithm
   charges the cost of a piece by intermediate dimensions. Is there a cost model in which the RH determinant
   argument is itself a "tensor-network contraction" bound?
3. Does the √log barrier of `../rho_barrier` have an analogue in the RH proof's parameter choices
   (m ≈ √x lifts, ranks ≈ x⁵)? `GUIDE.md` §3 lists the sizes.

## 5. Answer to question 1 (DICTIONARY.md)

The crossing decomposition is **not** a special or finite-dimensional case of the RH exchange/seesaw identity. The
two share the Heisenberg/Weyl-algebra layer exactly: the same commutation relation, the same jet pairing after a
standard twist, and the same "two orders = two shifts" bookkeeping. They diverge above that layer: the SAT operators
are Weyl-algebra elements with no group, dual pair or seesaw, while the RH identity is about theta integrals over
adelic quotients. No tool transfers in either direction. A side result [checked]: the eight-square operators L_x
generate exactly the 3-qubit Pauli group (the Heisenberg group of F₂³, order 128), and the crossing is their
anticommutator.

## 6. 28 November 2026: tori, lattices, loops, sound

Same labels as above. Nothing in this section is a new theorem. "[checked]" means computed here, with the script named.

**Results computed here**
- [checked] The Lean proof of RH (leanprover-community/riemann-hypothesis) builds from source here (23,621 jobs), and all
  five main theorems use only propext, Classical.choice and Quot.sound. Record: `../rh_verify/README.md`.
- [checked] Zeros from lattice energies. Brute-force Gaussian lattice sums at τ = 8i and 10i, continued with Riemann's theta
  split and separated into y^s and y^(1−s) parts, give φ(s) and its delay dips at γ/2 for the first 11 zeros (each within
  0.01), with no zeta function used. With the interaction angle at 0° only 2 of 11 come through in double precision, at 45°
  7, at 60° and above all 11. The cut-off is a precision effect: the signal is suppressed by e^(−(π/2−θ)r), and with exact
  arithmetic every angle works. `../../viz/space-of-tori/lattice_hears.py`.
- [checked] Prime geodesic theorem from reduced quadratic forms: 594,786 primitive closed geodesics of length ≤ 16 against
  Li(e^16) = 595,561. Selberg's trace formula with Gaussian test functions balances to 9e-5 (σ = 0.35) using the published
  Maass eigenvalues, an independent check on them. `../../viz/space-of-tori/loops/`.
- [checked] Closing the cusp (Colin de Verdière's pseudo-Laplacian) adds about one eigenvalue per zeta zero: 0.86 to 1.07
  across the first six.
- [checked] The chord of the 1,517 zeros below 2,000, with time = log x, peaks exactly at the primes and prime powers
  (explicit formula). `../../viz/vibration/`.

**Intuitions that pointed at established objects**

| Intuition | Established object it lands on |
|---|---|
| self-duality is the symmetry of a torus | the modular group acting on torus shapes; τ → −1/τ is the Fourier/oscillator quarter turn |
| Jacob's horn | the cusp of SL₂(ℤ)\ℍ: finite area π/3, infinite length (pseudosphere) |
| we're in a black hole / white hole | in 3D gravity τ → −1/τ swaps thermal AdS and the BTZ black hole; Lax–Phillips: cusp as past source and future sink |
| polarity | log\|ζ\| is a 2D electrostatic potential: zeros +1, the pole at s = 1 −1 (argument principle) |
| it's in flux, can't be drawn | Connes' adele class space: a noncommutative space known through its scaling flow (orbits log p) |
| trunk white, branches black, and the inverse | the pole/trivial vibration against the zeros; ξ's poles at 0 and 1 mirrored across Re s = ½ |
| tree | Bruhat–Tits trees, the p-adic counterparts of ℍ; Hecke operators; the Ramanujan bound 2√p |
| Archimedes | the Archimedean place: the Gaussian's Mellin transform Γ(s/2) gives θ(t), the screw on the critical line |
| shells and galaxies | each zero's term x^ρ in ψ(x) is a logarithmic spiral; RH = all spirals grow like √x |

**Open (worth stating as questions, not claims)**
- [open] Could a physical lattice (ultracold atoms, photonic) be measured precisely enough over its interaction range for
  the section-4 transform to recover zeros? Untested.
- [open] A hyperbolic circuit lattice (Kollár–Fitzpatrick–Houck style) with an absorbing, truncated cusp should show
  scattering-delay dips at γ/2. Not known to have been built.
