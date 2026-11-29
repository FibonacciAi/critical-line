# SAT crossing decomposition vs RH exchange/seesaw: is there a dictionary?

Question (from `NOTES.md` §4, open question 1): is the crossing decomposition of the 3-SAT paper
(Lemma 2 / eight squares, Appendix B's Q_s exchange identity, Appendix H's "directions are orders")
a special or finite-dimensional case of the RH proof's exchange/seesaw identities, or related to them by a precise dictionary?

Labels: **[source]** read in the paper or in the Lean files at the lines cited; **[standard]** textbook;
**[proved]** short argument given here; **[checked]** exact computation in `dictionary_checks.py`
(output `dictionary_checks.out`, run with `hmax = 5`, about 10 min); **[analogy]** structural parallel, not a theorem;
**[open]** conjecture or question.

Paths: `eth.txt` = `.../scratchpad/cu/eth.txt` (line numbers of the text file). RH paths are relative to
`.../scratchpad/ext_rh/src/`.

---------------------------------------------------------------------------------------------------

## 0. Verdict

**Not a special case, in either direction. There is a precise dictionary, but only at the Heisenberg (Weyl-algebra)
layer that both use. The RH-specific content and the SAT-specific content have no counterparts on the other side.**

- What matches exactly:
  - the CCR;
  - the Fock pairing;
  - the Heisenberg cocycle;
  - the eight-square identity, as commutation in the finite Heisenberg group H(F₂³).
  - The SAT grading is a torus cocharacter of the U(N) oscillator.
  - Both "two orders" identities say that two paths around a square, which pass through intermediate spaces of
    complementary grade, agree.
- What does not match:
  - The SAT operators a[r] (eq. 47) are elements of degree ℓ(µ) of the Weyl algebra. They do not lie in the Weil
    representation of any reductive group, and no dual pair, seesaw or group integration occurs in the paper.
  - The SAT identity is VOA locality. It needs a mode set that grows with h (≥ 4h modes, §3 D4), and its identity
    term is an "anomaly at infinite mode number".
  - The RH identity is a global Siegel–Weil-type identity between theta integrals over adelic quotients. Its
    constant involves L-values, and an archimedean factor κ is not shown nonzero.
- No tool transfer is supported. The closest candidate fails for a reason that `../rho_barrier/NOTES.md` §5.4
  already proves in its model: the RH shape (one product in each order, proportional) does not exist for the
  Heisenberg VOA.

---------------------------------------------------------------------------------------------------

## 1. The exact statements

### 1.1 SAT paper [source]

- **Eight squares (12), l. 456–467; R, C (30)–(31), l. 925–934.** Here x, y, u, v ∈ {0,1}³ and
  ψ_k(p,q) = [p⊕q=k]σ(p,q), with σ from (27) (l. 903).
  - R = Σ_k ψ_k(x,y)ψ_k(v,u) factors row-wise ((x,y)|(u,v)) through 3 bits.
  - C = Σ_k ψ_k(x,u)ψ_k(v,y) factors column-wise ((x,u)|(y,v)) through 3 bits.
  - R + C = 2[x=v][y=u].
- **Definition 5 / Lemma 2, l. 936–981.**
  - The A_i are the T-coefficients of ∏_{blocks} (R + T·C).
  - Σ_i A_i = 2^t·crossing.
  - c_i^row + c_i^col ≤ 11λ/3 + 8, so ρ = 11/12.
- **Definition 7, l. 1510.** Pieces satisfy Σ_{i∈I} A_i = d·[x=v][y=u] and c^row + c^col ≤ 4ρλ + c·log 2λ, with |I| ≤ (2λ)^c and effectivity conditions.
- **Appendix B, l. 1721–2015.** The objects:
  - V = Q[t₁,t₂,…] with weight E = Σ k·mult_k, so dim V_E = p(E).
  - ∇_{−k} = t_k· and ∇_k = k∂/∂t_k.
  - a[r] (47), l. 1750: a sum of products of exactly ℓ(µ) operators ∇, of degree r.
  - For b ∈ V_h and a of weight ≤ h, H = h' + h: Q_s(a,b) = Σ_{i=0}^{2h} (−1)^i a⟨i⟩[s−h+i] b[h−s−i] (48), l. 1779.
    What is summed is a window of 2h+1 products, with binomial weights from (ω₁−ω₂)^H.
- **Lemma 9, l. 1782.** On every V_E:
  - (a) Q_s is unchanged when the two factors of every product are exchanged;
  - (b) Q_s = 0 for |s| > E + h;
  - (c) Σ_s Q_s = (a[−h]b)·Id.
  - The proof (l. 1806–1912) writes generating functions as normal-ordered exponentials e^{A^±} of free fields.
    The step e^{A⁻}e^{B⁺} = e^κ e^{B⁺}e^{A⁻} is (50), l. 1854. κ is a series with two expansions (L±) of one
    rational function with a pole only at ω₁ = ω₂.
- **Lemma 10, l. 1916.** a_µ[−h]b_ν = h!·[µ=ν], with a_µ = ∏(−1)^{µ_i−1} y_{µ_i}, y_n = Σ_j C(n,j)t_j and b_µ = (h!/z_µ)t^µ.
- **Pieces (53)–(55), l. 1950–1966.**
  - A_s(x,y,u,v) = [t^{µ(u)}] Q_s(a_{µ(x)}, b_{µ(v)}) t^{µ(y)}, for s ∈ I = [−2h, 2h], and d = h!.
  - The row factorization passes through V_{s+i} (a first) and the column factorization through V_{2h−s−i} (b first).
- **Appendix H, l. 2837–3013.**
  - (73)–(74), l. 2943–2950: R = ⟨e_u, L_vᵀL_x e_y⟩ and C = ⟨e_u, L_xᵀL_v e_y⟩. These are the Hurwitz–Radon / Clifford relations L_vᵀL_x + L_xᵀL_v = 2[x=v]Id.
  - "Directions are orders" (75), l. 2952–2962.
  - (76), l. 2974: ∇_k∇_{−l} − ∇_{−l}∇_k = k[k=l]Id.
  - (77), l. 3000.
  - The VOA remark, l. 3005–3013: the a[r] are modes of the Heisenberg vertex algebra, and Lemma 9(a) is part of locality.

### 1.2 RH proof (Lean, readable edition) [source]

- **Fock model of the Weil representation of U(ε)**, `Lib/Weil/Fock/Basic.lean`:
  - `realHeisenberg` (l. 91): the bicharacter β(x,y) = exp(i Im y*εx). `realVac` (l. 107): the Gaussian.
  - `raiseOp`/`lowerOp` (l. 125/130): X_a or ∂_a, depending on the sign.
  - `glOp` (l. 135) and `weilDeriv` (l. 140): u ↦ Σ u_ab A_a B_b, the derivative of the Weil representation, quadratic in raising and lowering operators.
  - `heisenbergDeriv` (l. 147).
  - `polyVector` (l. 736): v_P = P(ζ(x))e^{−|x|²/2}. These are vectors because derivatives of the Heisenberg action on the vacuum produce all polynomials (`exists_hasDerivAt_realHeisenbergOp`, l. 656).
- **CCR** (`Lib/DiscreteSeries/Theta/FockDualPair.lean`):
  - `Fock.lowerOp_raiseOp` (l. 97): lower_a raise_b = raise_b lower_a + [a=b].
  - `Fock.canonical_commutation` (l. 106).
- **Dual pairs** (same file): `FockDualPair` (l. 120) and `.std` (l. 133). The variables are indexed by R × C, and
  gl(R) acts by `oscRowsUnit` (l. 211): E_ab = ±Σ_c glOp(a,c)(b,c) + γδ_ab. This is the (U(ε), U(ε′)) duality.
  Joint harmonics are unique (`FockJointHarmonics.lean`, `IsMatch.unique`).
- **Pairing:** `fockPairing` ⟨P,Q⟩ = P(∂)Q(0) (`Lib/GLn/SchurModule/Basic.lean`, l. 97), with ⟨x^d, x^d⟩ = d!.
- **Exchange identity** (`New/Determinant/Exchange/TheoremForPartners.lean`, l. 1031–1062, `exchange_identity`).
  - The data:
    - spaces W, V, V′ with rk W = rk V + rk V′ and rk V − rk V′ = 2e;
    - signs with q(W) = q(V) + q(V′) and 2q+2 ≤ rk W ≤ 2μ + 2q;
    - a Schwartz vector v.
  - There are C > 0 and a vector x such that every tame ν (with its χ mod 𝔪) has a c with ‖c‖² = C·L_*(e).
    Here L_*(e) = ∏_{w∈S} q_w^{e²}·∏_{z=1}^{e} |L^S(z,ν)|².
  - For matched Φ, Ψ modulo 𝔪: the theta integral of (x,Φ) over [U(V)] equals c times the theta integral of (v,Ψ) over [U(V′)], as functions on U(W).
- **One square** (`New/Determinant/Exchange/OneSquare.lean`).
  - `IsSquare` (l. 697–735) and `exists_sum_pairLift_comp_pairTransposedLift_eq_smul` (l. 743–778).
  - Corners: U₁, U₂, A (rank n′) and A′ (rank n), with n′ = n + 2t and n₁ + n₂ = n′ + n (l. 786).
  - The two paths:
    - Θ_i(x) = (transposed lift A→U₂) ∘ (lift U₁→A);
    - Θ′_i(y) = (lift A′→U₂) ∘ (transposed lift U₁→A′).
  - Then Σ_y Ψ′(y)Θ′_i(y) = (κ/c)·Σ_x Ψ(x)Θ_i(x) for matched Ψ, Ψ′. κ comes from an archimedean integral (l. 496) and **may be 0**.
  - The proof is the exchange identity for W = U₁ ⊕ U₂, restricted to U(U₁) × U(U₂): the kernel factors, so this is a seesaw.
- **Finite square law** (`New/Determinant/Chain/SquareLaw.lean`, l. 67): L on a×n and L′ on n×b matrices over a
  finite ring, both χ∘det-equivariant, with Σ_y Ψ(y)L′(y) = c·Σ_x Φ(x)L(x) for matched Φ, Ψ.
- **Seesaw identity** (`New/UpperBound/Seesaw/SeesawIdentity.lean`, l. 617–633). lowerChain ϑ (𝒫φ) = c·compositeLift ϑ Ψ φ,
  with one c ≠ 0 for all twists. This is an iterated seesaw: restricting then lifting, against lifting then restricting.
- **Grids** (`New/Determinant/AuxiliaryForms/GridPaths.lean`, `Turns.lean`). A turn replaces two sides of a square by the other two. The first path becomes the last after m² turns.

---------------------------------------------------------------------------------------------------

## 2. The four roles side by side

| Role | SAT (Appendix B; Lemma 2) | RH (exchange / seesaw) |
|---|---|---|
| Heisenberg | the Heisenberg Lie algebra with infinitely many modes, [∇_k, ∇_{−l}] = kδ (76); Lemma 2: the finite Heisenberg group H(F₂³) (D6) | the Heisenberg group of W ⊗ V (bicharacter β), with Fock model at real places and lattice model at finite places |
| Weil (metaplectic) action | **absent**. The a[r] have degree ℓ(µ) in the ∇'s; no group acts | central: U(V) × U(W) act through the Weil representation, and theta kernels are its matrix coefficients |
| Grading | weight E = eigenvalue of L₀ = Σ∇_{−k}∇_k: a cocharacter diag(1,2,…,N) of the torus of U(N) (D2) | ranks of the spaces in a chain or grid (Witt-tower–like: Y_j = X_j ⊕ hyperbolic planes); lift weights κ_j |
| Pairing | a[−h]b, the vacuum component of the OPE. Lemma 10 gives dual bases, d = h! | Petersson inner products of lifts; Rallis-type norms ‖θφ‖² ~ L-values; det(u*u) |
| Two orders | a acts first (through V_{E+r}) or b acts first (through V_{E−r}) | through A (rank n+2t) or through A′ (rank n) |
| What is summed | a binomial window i = 0..H = h'+h | matched finite data Σ_x Ψ(x) over matrices mod 𝔪 |
| Constant | exactly 1 (an identity of formal series) | κ/c, with ‖c‖² = C·L-values and κ unknown, possibly 0 |
| Identity term | Σ_s Q_s = ⟨a,b⟩·Id: the crossing needs it | none in the square (a proportionality); Id enters only through norms (Rallis), in the lower bound |

---------------------------------------------------------------------------------------------------

## 3. Dictionary entries, tested

**D1. CCR [checked; proved].** (76) is `Fock.lowerOp_raiseOp` for signs +1 after rescaling the lowering operators by D_k = ∇_k/k.
`dictionary_checks.py` D1 has 0 failures on V_{≤6}.

**D2. The grading is a torus cocharacter, not a dual-pair centre [checked; proved].**
- With ω = t₁²/2: ω[0] = Σ_k∇_{−k}∇_k = Σ k t_k∂_k = `weilDeriv`(diag(1,2,…,N)), and it acts as E on V_E.
  Also ω[−1] = L₁ = Σ∇_{−k}∇_{k+1} (0 failures, E ≤ 7). So fock.py's a[r] are the VOA modes a_(wt−1−r).
- The one-parameter group exp(iθ·diag(1..N)) ⊂ U(N) has distinct weights. So its centralizer in Sp(2N,R) is the
  torus U(1)^N, whose Howe partner is itself, a product of N trivial pairs (U(1),U(1)).
- [standard] The weight is therefore **not** the central U(1) of a dual pair (U(1),U(N)) on this Fock space; that
  centre gives the polynomial degree Σ mult_k instead. The only way to make E a central degree is the Newton picture
  V_E ≅ C[x₁..x_M]^{S_M}_E (t_k ↔ p_k). There the ∇'s are not in the Weil representation of U(M).
- [proved] The degree-0 part of `weilDeriv`(u(N)) is exactly the torus, because X_k∂_l has weight k−l. So the only
  oscillator-Lie-algebra operators that preserve the SAT grading are the diagonal ones.

**D3. Lemma 10 is the FHL contragredient form [checked h ≤ 6; standard VOA theory].**
- Let L₁ = ω[−1] and σ t^µ = (−1)^{ℓ(µ)}t^µ. Then exactly a_µ = e^{L₁}(−1)^{L₀}σ t^µ. For example,
  e^{L₁}t_n = Σ_j C(n,j)t_j = y_n.
- For all c, b ∈ V_h: (Θc)[−h]b = F(c,b), where Θ = e^{L₁}(−1)^{L₀}σ and F(P,Q) = P(D)Q(0) with D_k = k∂_k.
- F is RH's `fockPairing` for the metric diag(k): F(t^µ, t^ν) = z_µδ_{µν}, the Hall inner product.
  b_µ = (h!/z_µ)t^µ is the class size, so Lemma 10 is Frobenius orthogonality of S_h class functions.
- So the SAT pairing and the RH Fock pairing are the same pairing (the jet pairing P(∂)Q(0)), up to the standard
  twist e^{L₁}(−1)^{L₀}σ.

**D4. "Finite-dimensional case": how many modes Theorem B needs [checked h ≤ 4; proved].**
- Restrict every mode in (47) to {1..N}. The space is then C[t₁..t_N], the polynomial Fock model of compact U(N)
  that the RH proof uses (all signs +), graded by diag(1..N).
- The Theorem-B content on V_h holds **iff N ≥ 4h** (checked for h = 2, 3, 4; N ≥ 3 for h = 1). Here the
  Theorem-B content is: Lemma 9(a) for s ∈ I, and Σ_{s∈I} Q_s = ⟨a,b⟩·Id.
  - [proved] Sufficiency: for s ∈ I, every state along both orders has weight ≤ 4h, so a mode k > 4h never acts.
- The full Lemma 9 (all s, including (b)) fails for **every** N ≤ 6h+3. Truncation creates nonzero Q_s at |s| ≈ N.
  - For h = 1, the sum over all s is then exactly 0: the identity term has moved to the edge of the mode set.
  - [proved for a = b = t₁ on V₀] Q_s·1 is the second difference of c_m = m·[1 ≤ m ≤ N], so the total is (slope at +∞) − (slope at −∞), which is 0 here. It is 1 only when c_m = m for all m.
- [proved] Hence, at level λ, the SAT pieces are matrix entries of operators in the Weyl algebra of an N-mode Fock space, N = 4h = O(λ²).
  But the central term exists only because the modes continue past every intermediate weight. A Fock space with a
  fixed finite set of variables (the RH situation: ι = places × rows × columns, finite) supports Theorem B only up
  to h = N/4, that is λ ≈ c_HR·√(N/4).

**D5. Q_s is not an isotypic projection [checked; proved].**
- For a = b = t₁: Q_s = c_{s−1} − 2c_s + c_{s+1}, with c_r = t₁[r]t₁[−r] = r·N_r (r > 0) and c_{−r} = r(N_r+1) (0 failures, E ≤ 6).
  This lies in span{1, weilDeriv(torus)} and is diagonal in the monomial basis, but it is not idempotent
  (on t₁ the values are 3, −2, −2, 1, 1 for s = 0, ±1, ±2).
- For general monomial labels, Q_s is rarely torus-equivariant: diagonal in 29/55 (h=2), 63/230 (h=3) and 83/905 (h=4) of the nonzero cases.
  So Q_s is not a projection onto U(1)^N-isotypic components, and (by D2) for generic labels it is not in the image of u(N).
- The faithful "isotypic" reading [proved, a restatement of the proof at l. 1870–1905]:
  - Q_s is the s-th Fourier coefficient of the Laurent polynomial P(z) = (z−1)^H Σ_r z^{r−h'} a[r]b[−r] on V_E, where z = ω₁/ω₂.
  - The U(1) rotates the *relative insertion point*. It acts by conjugation with z^{L₀}, the grading group, not on V_E.
  - Σ_s Q_s = P(1) is evaluation at the identity.

**D6. The eight-square identity is commutation in the finite Heisenberg group H(F₂³) [checked].**
- L_x e_y = σ(x,y)e_{x⊕y}. For each x, σ(x,·) is a character y ↦ (−1)^{w(x)·y}, because (27) is linear in q.
  So L_x = (translation by x) ∘ (character w(x)), an element of the Heisenberg group of F₂³ ⊕ F₂³ in its Schrödinger model on C[F₂³].
- The eight L_x generate exactly the real 3-qubit Pauli group (order 128). (74) holds for all x, v.
- x ↦ w(x) is **not** linear: 42/64 pairs have L_xL_v ≠ ±L_{x⊕v}. This is the non-associativity of the octonions.
  The seven imaginary L_x are a maximal anticommuting set (2n+1 = 7 for n = 3), and the crossing (31) is their anticommutator.
- So Lemma 2 is "Heisenberg commutation over F₂". It has no grading, and both orders pass through C⁸.
  Appendix B is the graded bosonic (Lie-algebra) version.
- RH uses Heisenberg groups over finite rings too (`HeisenbergModel.lean`: lattice indicator × semicharacter vacua).
  But its finite-ring identity, the square law, is a proportionality between matched functionals, not an anticommutator with an identity term.

**D7. Two orders: complementary intermediate grades [proved; bookkeeping].**
- RH square: path Θ shifts rank by (n′−n₁, n₂−n′). Path Θ′ shifts by (n−n₁, n₂−n), which equals (n₂−n′, n′−n₁) because n₁+n₂ = n′+n (OneSquare l. 786).
  So the two paths apply **the same two rank shifts in opposite order**.
- SAT product i: a shifts the weight by +r and b by −r. The two orders pass through E+r and E−r, with sum 2E = E_in + E_out.
- That is the whole precise content of "one order goes up, the other goes down" on both sides.

**D8. The proof of Lemma 9 is the Heisenberg cocycle [source; standard].**
- (50) is BCH for e^{A⁻}e^{B⁺} with a central commutator κ = [A⁻,B⁺]. That is the symplectic pairing of two loop-space vectors.
- Σ_µ x^µ Y(t^µ,ω)/µ! = e^{A⁺}e^{A⁻} (l. 1836), so the vertex operators are x-jets of normal-ordered Heisenberg
  translations. RH builds `polyVector`s in the same way, as jets of the Heisenberg action on the vacuum (Basic.lean l. 656, 736).
- The difference is the decisive one:
  - **SAT:** κ is a formal series whose L± expansions are those of one rational function with a pole at ω₁ = ω₂
    (that is, c_k = k is a polynomial in k). Locality, the window and the identity term all come from this.
  - **RH:** β is a bounded function on a finite-dimensional W, with no pole and no grading.
  - With finitely many modes, κ_N = Σ_{k≤N} kA_kB_k still gives exact commutation e^{A⁻}e^{B⁺} = e^{κ_N}e^{B⁺}e^{A⁻}.
    What is lost is that κ_N and κ′_N are expansions of one function (D4).

---------------------------------------------------------------------------------------------------

## 4. Why it is not a special case (either direction)

1. **Different layers.**
   - RH's exchange and seesaw are statements about *Weil-representation matrix coefficients integrated over adelic
     quotients* (theta integrals over [U(V)]). They are invariant under the dual groups.
   - The SAT's Q_s are products of two vertex-operator modes in the Weyl algebra. They are invariant under nothing
     but the weight U(1) (D2, D5), and they involve no group, no integration and no automorphic forms.
   - A dual pair or seesaw needs an action of reductive groups through the Weil representation, and there is none in Appendix B.
2. **The shape of the identity.**
   - RH: (single product, path 1) ∝ (single product, path 2), after a matched-data sum, with an unknown factor κ that may be 0.
   - SAT: (window sum, order 1) = (window sum, order 2) exactly, plus a sum rule with an identity term.
   - In SAT terms, the RH shape is a window-1 exchange. `../rho_barrier/NOTES.md` §5.4 [proved in the model, given (S)]
     shows that a nonzero exchangeable universal piece needs a hull of length ≥ 2h−1. The RH shape does not exist in the Heisenberg VOA.
3. **The mechanism.**
   - The SAT identity is pole-clearing, (ω₁−ω₂)^H with H = wt a + wt b. It needs cofinitely many modes (D4).
   - The RH identity is a Siegel–Weil / first-term-identity phenomenon. Complementary ranks rk V + rk V′ = rk W
     play the role that s ↔ −s plays in an Eisenstein functional equation (Kudla–Rallis; GQT 2014, cited in TheoremForPartners).
   - [analogy] Both say that "two expansions of one meromorphic object agree": a rational 2-point function in one
     case, an Eisenstein series in the other. That is a theme, not a map.
4. **Effectivity.**
   - The SAT pieces must be integer tables computable in 2^{O(λ)} time (Def. 7(c)).
   - The RH constants are L-values and archimedean integrals. Spaces of automorphic forms are not integer tables
     indexed by λ-bit strings.

---------------------------------------------------------------------------------------------------

## 5. Transfer?

**RH → SAT (lowering ρ below 1/√2): no candidate survives.** Each RH tool against the barrier
(`../rho_barrier/NOTES.md`: window 2h forced, f(E) ~ c√E):
- **Seesaw / rank complementarity.** It would replace "weight" by "rank". The SAT cost would then be log dim of form spaces on A and A′.
  - For fixed degree, the Fock dimension in rank r grows like r^d: polynomial growth. That needs h ≥ 2^{Ω(λ)}
    grades, hence |I| exponential, which violates Def. 7(c) (rho_barrier §3.4).
  - Growing degree and rank together gives linear growth, so ρ = 1.
- **The RH single-product exchange** has no identity term and is unavailable in the Heisenberg VOA anyway (§4.2).
- **Rallis norms / determinant squeezing** prove *nonvanishing*. The SAT has no nonvanishing problem: d = h! (Lemma 10).
- **Finite-ring theta data (square law, Weil representation over O/𝔪).** These are computable, but they are
  proportionalities without an identity term. The eight-square identity (D6) shows that an F₂-Heisenberg group gives
  ρ = 11/12 only. **[open]** Whether a *graded* finite Weil representation (for example, rank-graded via Gurevich–Howe
  "tensor rank") has a nondegenerate pairing, local exchange and sub-√ growth was not tested here.
  Prior evidence (rho_barrier Prop. 3.2, the Cardy discussion) says that free-field structures force α = 1/2.

**SAT → RH: nothing substantive.**
- The SAT's elementary generating-function proof of locality (D8) addresses a step that RH does not need: RH's Fock
  layer is finite-variable and already elementary.
- The one Fock-level unknown in OneSquare is the archimedean factor κ (l. 496), "not computed and not shown nonzero".
  **[open]** It is a matrix coefficient between harmonic Fock vectors, so exact polynomial Fock calculus (as in
  `fock.py`) could compute it in small ranks. That is standard Kashiwara–Vergne/Howe technology, not something specific to the SAT paper.
- The SAT cost model (flattening ranks of a 4-tensor) has no counterpart in RH's determinant argument, which bounds
  det(u*u) of a single linear map. This answers `NOTES.md` open question 2 in the negative, as far as I can see.

---------------------------------------------------------------------------------------------------

## 6. Status summary

- **Proved here:**
  - D1;
  - D2 (degree-0 part of the oscillator Lie algebra = torus; the grading is a cocharacter, not a dual-pair centre);
  - sufficiency in D4 (N ≥ 4h);
  - the second-difference/anomaly statement in D4 and D5 for a = b = t₁;
  - D7;
  - the Fourier reading of Q_s in D5.
- **Checked (exact):**
  - D1, D2 (E ≤ 7);
  - D3 (h ≤ 6);
  - D4: N ≥ 4h sharp for h = 2..4, and full Lemma 9 failing for N ≤ 6h+3, h ≤ 4;
  - D5 counts (h ≤ 4);
  - D6 (all 4096/64 cases, group order 128).
- **Read from sources:** every statement in §1. The RH statements were read in Lean statements and docstrings; their proofs were not checked.
- **Analogy only:** "two expansions of one meromorphic object" (§4.3); window ↔ matched-data sum; Lemma 9(c) ↔ Rallis inner product.
- **Open:** a graded finite-field Weil representation as a source of pieces; computing κ by Fock calculus; any honest
  seesaw for the Heisenberg VOA (for example, Kac–Radul/Wang dual pairs (O(d), W) on d bosons; not examined).

Files: `dictionary_checks.py`, `dictionary_checks.out` (this directory); imports `../rho_barrier/fock.py`.
