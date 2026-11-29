# Can ρ go below 1/√2? Notes on Appendix B of "A 2^{o(n)} time algorithm for 3-SAT"

Source: `cu/eth.txt` (text extracted from the PDF; formulas are garbled, so I reconstructed them by hand).
Line numbers below refer to that file. In each place I say whether a statement is
**[paper]** (read from the text), **[proved here]** (a short argument given in these notes),
**[checked]** (exact computer arithmetic, small cases only), or **[conjecture/heuristic]**.

Files in this directory:
- `fock.py`: exact (integer) implementation of V = Q[t1,t2,...], ∇_k, a[r] (eq. 47 via recursion O2), Q_s (eq. 48), the Lemma 10 labels. It has an option to restrict the modes to a set S.
- `check_lemmas.py`: checks Lemma 9(a)(b)(c) and Lemma 10.
- `sparse_test.py` → `sparse_test.out`, `eh_check.py` → `eh_check.out`: sub-Fock spaces for sparse S.
- `ranks.py` → `ranks5.out`, `ranks8.out`: true row and column flattening ranks of the pieces A_s, compared with the dimension count.
- `count.py` → `count.out`: the exact bit count (56) as a function of λ, and the table for the E^α model.

---------------------------------------------------------------------------------------------------

## 1. What Theorem A needs, and what follows from it

### 1.1 Definition 7 (l. 1510–1525) [paper]
Let 1/2 ≤ ρ < 1 be real and c ≥ 1 an integer. *Pieces with parameters (ρ,c)* consist, for every λ ≥ 1, of an integer d ≥ 1,
a finite set I of integers, and functions A_i : ({0,1}^λ)^4 → Z (i ∈ I), such that:
- (a) Σ_{i∈I} A_i = d·[x=v][y=u]. This is the "crossing".
- (b) A_i factors through c_i^row bits as a function of ((x,y),(u,v)) and through c_i^col bits as a function of ((x,u),(y,v)).
  The requirement is **c_i^row + c_i^col ≤ 4ρλ + c·log(2λ)**. "Factors through c bits" (Definition 1, l. 757) means an
  *integer* matrix factorization F = f·f'^T with inner dimension 2^c, so rank ≤ 2^c.
- (c) |I| ≤ (2λ)^c. All of d, the elements of I, the values of A_i and the values of the factor functions are below 2^{(2λ)^c} in absolute value.
  One algorithm computes all of these, together with I, c_i^row and c_i^col, within 2^{cλ} operations.
- Free normalisation (l. 1534): one may assume c_i^row, c_i^col ≤ 2λ.

Note that ρ ≥ 1/2 is **built into the definition**. The proof of Theorem A(a) also uses it (l. 1610).

### 1.2 Theorem A (l. 1587–1607) [paper]
Let α' = log2(1/ρ). Then:
- (b) The (K_ℓ, λ)-clique is solved in 2^{e_ℓ K_ℓ² λ}·(K_ℓ(λ+B))^{C0 K_ℓ²}, where (1/2)ρ^ℓ ≤ e_ℓ ≤ 0.85ρ^ℓ and ρ^ℓ ≤ ((3x0+6)/log K_ℓ)^{α'}.
- (c) #k-CNF with m clauses runs in time **2^{O(k m/(log m)^{α'})}**, with the O depending on (ρ,c) but not on k.
  For fixed k, in terms of n, the time is 2^{O(n·loglog n/(log n)^{α'})}.
- (d) 3-SAT on n variables runs in time 2^{O(n/(log n)^{α'/10})}.

**Mapping confirmed:** ρ ↦ α' = log2(1/ρ). This gives α' = log2(12/11) ≈ 0.1255 for Lemma 2 and α' = 1/2 for Appendix B (l. 1708).

**The main-term constant can be read off [proved here from the proof of A(c)].** The proof of A(c) uses K ≥ m^{1/90}, so log K ≥ (log m)/90.
The main term is 2ekm with e ≤ 0.85·(90(3x0+6)/log m)^{α'}. Here x0 = max(18, ⌈log2(c+5)⌉), so x0 = 18 unless c is huge.
For ρ = 1/√2 the exponent is therefore about **1.7·√5400·k·m/√(log m) ≈ 125·k·m/√(log m)**, plus O(k·m^{1−1/90}).
The constant c of the pieces enters only through x0, and the lower-order terms carry C0(c).

### 1.3 Circuit lower bounds
**[paper]** §1 (l. 143) and l. 1171–1175 claim only that **E^NP ⊄ SIZE(O(n))**: linear size, any constant.
They cite Wil13 Thm 6.1, Wil14b Thm 5.8, and JMV15 Cor. 2 item (1) with Cor. 3 item (1′).

**JMV15 (checked against arXiv:1311.3171v3, pp. 2–4).** Theorem 1 says: NTIME(2^n) reduces to a 3-CNF φ of size 2^n·poly(n).
Its clause map D : {0,1}^ℓ → {0,1}^{3v+3}, with ℓ = n + O(log n) and v = Θ(ℓ), is NC0: each output bit depends on O(1) input bits, so D has size O(n).
Cor. 2(1) says that a linear-size Circuit-SAT algorithm in time 2^n/n^{ω(1)} gives E^NP ⊄ linear size. Cor. 3(1′) substitutes "ETH false" for that assumption.
JMV remark that "the proofs provide a close correspondence between the running time for satisfiability and the parameters of the circuit class".

**Quantitative version [proved here, a routine re-run of the JMV/Williams argument; not stated in the paper].**
Assume E^NP ⊆ SIZE(s(n)) for a nice s(n) ≥ n.
1. The lexicographically first satisfying assignment of φ_x is an E^NP function of (x, variable index). Its input length is O(n).
   So it has circuits W of size s(c'n) for a constant c' from JMV.
2. A nondeterministic algorithm guesses W. It then checks that the circuit C(i) = ¬[clause D(i) is satisfied by W(var1), W(var2), W(var3)] is unsatisfiable.
   C has n + O(log n) inputs and size 3·s(c'n) + O(n).
3. Tseitin turns C into a 3-CNF with m ≤ 4·size + O(1) clauses, with no sparsification.
   So the **m-bound of Theorem A(c) applies with the full α'**. There is no loglog n factor, and none of the α'/10 loss of A(d).
4. The time is 2^{C_A·3m/(log m)^{α'}}·poly. This is ≤ 2^n/n^{ω(1)} as soon as s(c'n) ≤ ε0·n(log n)^{α'}, with ε0 ≈ 1/(12·C_A·3). That contradicts the nondeterministic time hierarchy.

Hence:

> **E^NP ⊄ SIZE(ε·n·(log n)^{log2(1/ρ)})** for some ε = ε(ρ,c) > 0 (infinitely often, as usual).
> - ρ = 11/12: ε·n·(log n)^{0.125}.
> - ρ = 1/√2: **ε·n·√(log n)**. With C_A ≈ 125·3 from 1.2, a crude estimate is ε ~ 10^{-4}/c'.
> - ρ → 1/2: approaches ε·n·log n.

**Losses I can see:**
- (i) The constant ε is small but explicit up to c'. It comes from the JMV variable-index length (v = Θ(ℓ) with an unspecified constant), the factor 3 for three witness evaluations, the Tseitin factor ~4, and the 125·k main-term constant.
- (ii) Going through the n-bound (A(c) second part or A(d)) would lose loglog n or the factor 10 in the exponent. This is avoidable because the Tseitin instance already has m = O(size).
- (iii) Since Definition 7 forces ρ ≥ 1/2, and Appendix H's rank argument shows ρ ≥ 1/2 is necessary (see §4), **the Theorem-A route can never give more than 2^{O(m/log m)} or SIZE(ε n log n)**.
- (iv) Everything is asymptotic. The paper notes the bound beats 2^n only for log m > 8000 (l. 1711–1718). That is irrelevant for the lower-bound statement.

---------------------------------------------------------------------------------------------------

## 2. What Appendix B actually uses: an abstract checklist

Proof of Theorem B (l. 1944–2015). The pieces are A_s(x,y,u,v) = [t^{µ(u)}] Q_s(a_{µ(x)}, b_{µ(v)}) t^{µ(y)}, for s ∈ I = {−2h..2h}.
Only E = h is ever used. Lemma 9 is proved for all E, but Theorem B applies it on V_h only.

**[proved here, by reading the proof]** A replacement needs exactly the following.

- **(R0) Graded space.** M = ⊕_{E≥0} M_E with finite-dimensional M_E, an integer basis, and grading bounded below. Here f(E) := log2 dim M_E.
- **(R1) Labels.** For each λ there are ≥ 2^λ labels a_x and b_v. Each label gives integer operators a[r] : M_E → M_{E+r}, linear in the label.
  Labels may be inhomogeneous: a_µ in Lemma 10 is a combination of weights ≤ h, and the binomial twist a⟨i⟩ = Σ_{h'} C(h'+h, i)·ā_{h'} handles the mixed weights.
- **(R2) Two-order (exchange) identity on M_h.** This is Lemma 9(a) with E = h. For every s ∈ I:
  Σ_{i=0}^{H} (−1)^i·a⟨i⟩[s−h+i]·b[h−s−i] = (the same with the factors exchanged in every product).
  Only matrix entries between basis vectors of M_h are used.
- **(R3) Finite support.** Lemma 9(b): Q_s = 0 on M_h for s ∉ I, with |I| = poly(λ). In the paper |I| = 4h+1 and h = Θ(λ^{1/α}) = Θ(λ²).
- **(R4) Sum rule and nondegenerate pairing.** This is Lemma 9(c) with Lemma 10: Σ_{s∈I} Q_s(a_x, b_v) = d·[x=v]·Id on M_h, with 0 ≠ d ≤ 2^{poly λ}.
  Lemma 9(c) gives the form ⟨a,b⟩·Id with ⟨a,b⟩ = a[−h]b, a scalar because M_0 = Q. Lemma 10 gives dual bases with ⟨a_µ, b_ν⟩ = h!·[µ=ν].
- **(R5) Size.** dim M_h ≥ 2^λ to index y and u, and the pairing must be nondegenerate on a ≥ 2^λ-dimensional label space.
- **(R6) Bit count.** For each s: log Σ_i dim M_{s+i} (a acts first; the row factorization (54)) + log Σ_i dim M_{2h−s−i} (b acts first; (55)) ≤ 4ρλ + O(log λ).
- **(R7) Effectivity (Definition 7(c)).** dim M_{≤4h} ≤ 2^{O(λ)}, all structure constants are integers of poly(λ) bits, and everything is computable in 2^{O(λ)}.

**What is *not* needed:**
- the full vertex-algebra axioms;
- Lemma 9 for E ≠ h;
- that a[r] is defined on all of V;
- locality among the a's themselves, since only a-versus-b pairs enter.

**How the paper obtains R2–R4 [paper + standard VOA facts].**
- In the generating-function proof, Y(a,ω) is a normal-ordered exponential of the free fields J^±.
- Commuting e^{A^-} past e^{B^+} produces e^κ, where κ is a power series that is the expansion of a **rational function with a pole only at ω1 = ω2**.
  This is (50): Σ_k k·ω1^{−k−1}ω2^{k−1} = ε_+², i.e. the commutator coefficients c_k = k are a *polynomial in k*.
- The two expansions (L+ and L−) of the same rational function give R2. This is locality of order H = wt a + wt b.
- Evaluation at ω1 = ω2 gives R4: Y(a_{H−1}b, ω) with a_{H−1}b ∈ V_0 = Q·1, i.e. associativity plus "vacuum ↦ Id".
- Appendix H (l. 3005–3011) identifies the a[r] with modes of the Heisenberg vertex algebra.

**Generalisation [proved here, sketch, standard VOA theory].** Take any vertex algebra V of CFT type (V_0 = C·1, V_n = 0 for n < 0) and any bounded-below module M.
- a_n b ∈ V_{wa+wb−n−1} vanishes for n ≥ wa+wb. So the locality order is ≤ H := wa+wb, and (ω1−ω2)^H[Y(a,ω1), Y(b,ω2)] = 0. This gives R2 and R3.
- The delta-function identity Y(a_{H−1}b, ω2) = Res_{ω1}(ω1−ω2)^{H−1}[Y(a,ω1),Y(b,ω2)] gives P(ω2,ω2) = Y(a_{H−1}b, ω2) = ⟨a,b⟩·Id, where P = (ω1−ω2)^H·Y(a)Y(b). This is R4.
- Lemma 10 becomes "the invariant form on V_h is nondegenerate", which holds on the simple quotient.

So the Appendix-B construction works verbatim for **any CFT-type VOA V with module M**, and the bit count is

  **ρ ≈ max_s [ f_M(E+h+s) + f_M(E+h−s) ] / (4λ) = f_M(E+h)/(2λ)**  (f concave; worst piece s = 0),

subject to f_M(E) ≥ λ (index y) and f_V(h) ≥ λ (index x).
With f_M = f_V = f we get E = h and ρ = f(2h)/(2f(h)). For f = C·E^α this is **ρ = 2^{α−1}**, confirming Appendix H's (77).

**Where the √2 comes from [proved here].**
- In product i of Q_s, the a-first intermediate weight is s+i and the b-first one is 2h−s−i. **For each single product the two add up to 2h.** Termwise, the cost would be f(s+i) + f(2h−s−i) ≤ 2f(h), i.e. ρ = 1/2.
- The exchange identity holds only for the whole sum over the window i = 0..H. So the row factorization must pay for the largest a-first weight (s+H) and the column factorization for the largest b-first weight (2h−s).
- With a window of width H the cost is f(h + H/2) (for f = C√E: ρ = √(1+θ)/2, where H = 2θh).
- In a graded VOA, **H = wa + wb = 2h is forced**: the pairing must land in weight 0.
- So 1/√2 = √(1+1)/2 is "pole order equals the sum of the label weights", fed into √ growth.

---------------------------------------------------------------------------------------------------

## 3. Experiments (exact integer arithmetic)

### 3.0 Validation [checked]
`check_lemmas.py` reproduces the paper:
- Lemma 9(a), (b), (c) hold for all monomials a of weight ≤ h, all b, y monomials, h ≤ 4, E ≤ 5, and all s. There are no failures.
- Lemma 10 (a_µ[−h]b_ν = h!·[µ=ν]) holds for h ≤ 6.
- `ranks.py` also confirms Σ_s A_s = h!·[x=v][y=u] for h ≤ 7.

### 3.1 Sub-Fock spaces V^S = Q[t_k : k ∈ S]
Sets tested: S = squares, powers of 2, odd, even, {1,2,3}, and N∖{2}. Two versions:
- (ii) the modes inside (47)/(O2) restricted to ±S;
- (i) the full a[r] followed by projection onto V^S.
Labels were taken either from all monomials or from S-monomials.

**Results [checked]** (`sparse_test.out`, `eh_check.out`):
- **Every variant fails Lemma 9(a), (b) and (c) at the smallest possible case.** That is h = 1, E = 0, a = b = t_1 (for S = even, h = 2 with a = b = t_2, the first case available).
  The failures persist at E = h, the only case Theorem B needs: for example, powers of 2 at h = 4 violate 9(a) in 2458 of 3360 (a,b,y,s) instances.
- **The Lemma-10 pairing does not fail**: rank(a[−h]b) = dim V^S_h in every case tested. Nondegeneracy is cheap.

**What breaks first, and why [proved here, for 1 ∈ S].** On V_0 with a = b = t_1:
- Q_s·1 = c_{1−s} − 2c_{−s} + c_{−1−s}, where c_m = m·[m ∈ S] (and 0 for m ≤ 0). This is a second difference.
- Lemma 9(b) needs Q_s = 0 for s < −1, i.e. c_m is affine in m for all m ≥ 1. That forces S ⊇ {1,2,3,...}.
- Computed values for s = −6..2: squares [0, 4, −8, 4, 1, −2, 1, 0, 0]; odd [12, −10, 8, −6, 4, −2, 1, ...] (the sum over s does not even terminate). Full Fock gives Q_0 = 1 and 0 elsewhere.

In general, locality of order H says that (1−z)^H kills the two-sided commutator series Σ c_k z^k. That holds iff c_k is a polynomial in k (of degree < H).
- A polynomial c_k ≠ 0 is nonzero for all large k, so the mode set is cofinite.
- Periodic S (odd, even) is the twisted or rescaled Heisenberg. Those need a *different* binomial kernel ((ω1^d − ω2^d)-locality), and in true weight units their growth constant is unchanged (Cardy: same c).

### 3.2 Proposition: free-field locality forces √ growth [proved here]
Let M be graded and bounded below. Let J_k, k ≠ 0, be operators of degree −k with [J_k, J_l] = c_k·δ_{k+l,0}, and let T = {k > 0 : c_k ≠ 0}. Then dim M_{E0+E} ≥ p_T(E), the number of partitions of E with parts in T.

Proof: take a lowest-weight vector v. The map from the Fock module of the Heisenberg algebra on the modes in T to M, sending 1 ↦ v, is nonzero. That Fock module is irreducible because the c_k (k ∈ T) are nonzero, so the map is injective.

If the fields are local, c_k is a nonzero polynomial, T is cofinite, and log p_T(E) ~ π√(2E/3).

**So any free-field construction (normal-ordered products of finitely many free bosons or fermions, including lattice/charge sectors) has α = 1/2 exactly.**

Lattice sectors do not help. I did the bookkeeping for labels in a charge sector α pairing into e^γ, with the y-space in F_β.
- The pole order drops to H = N_a + N_b − ⟨α, γ−α⟩.
- The intermediate sector levels shift by the same amount.
- Max row level + max column level = 2E + N_a + N_b, exactly as in the vacuum case.

This bookkeeping is [heuristic; done by hand, not machine-checked].

### 3.3 Rank versus dimension count for the actual Heisenberg pieces [checked; pre-asymptotic]
`ranks.py`: all N = p(h) partitions are used as labels, and the exact ranks of the N²×N² row and column flattenings of every A_s are computed (mod a 31-bit prime, h ≤ 7; `ranks8.out` holds h = 2..7; I stopped the h = 8 run, which was too slow in pure Python and adds nothing because the cap still binds).
- For s near 0 the ranks are the full N² in both directions, so the empirical ρ = 1.
  This is because for h ≤ 14 the dimension count Σ_{i≤2h} p(i) still exceeds the trivial cap p(h)². The count only wins from **h = 15** on (p(15) = 176, matrices of size 30976²), which is out of reach in pure Python.
- Where the count is below N², the true rank equals the count or is slightly smaller. For example, at h = 7, s = −3: 182 vs 195; s = −5: 92 vs 97. That is a deficit of ≤ ~7%.
- **There is no sign of a large rank saving, but small-h data cannot decide the asymptotics.**

### 3.4 Exact bit count as a function of λ [checked] (`count.out`)
ρ_eff(λ) = max_s (c_row + c_col)/(4λ), using (54)–(55) with exact p(n):

| λ | 32 | 64 | 128 | 192 |
|---|---|---|---|---|
| ρ_eff | 0.828 | 0.777 | 0.750 | 0.737 |

It decreases to 1/√2 like O(log λ/λ).

**E^α model:** ρ = 2^{α−1} and α' = log2(1/ρ) = **1 − α**. That gives a running time of 2^{O(m/(log m)^{1−α})} and the lower bound SIZE(ε n (log n)^{1−α}).
- α = 1/3: ρ = 0.630
- α = 1/4: ρ = 0.595
- α = 0.1: ρ = 0.536

**Polynomially many pieces:**
- h ≈ (λ/C)^{1/α}, so |I| = 4h+1 = O(λ^{1/α}), d = h! = 2^{O(λ^{1/α} log λ)}, and Δ = dim V_{≤4h} = 2^{O(4^α λ)}. All fit Definition 7(c) with c ≈ 1/α + O(1).
- So any **fixed** α > 0 is admissible. α → 0 needs c → ∞, which only affects x0 = log2(c+5) in the main-term constant.
- Polynomial growth (finite modes, e.g. Q[t1,t2,t3]) needs h ≥ 2^{Ω(λ)}. That gives |I| exponential, which **violates (c)**. Locality also fails there (3.1).

---------------------------------------------------------------------------------------------------

## 4. Assessment

**Proved:**
1. *Any* pieces satisfy ρ ≥ 1/2 − O(log λ/λ).
   The crossing has row rank 2^{2λ} and rank is subadditive, so some piece has c_row ≥ 2λ − c·log 2λ (Appendix H, l. 2969–2971). Definition 7 even assumes ρ ≥ 1/2.
   So this whole route caps at time 2^{O(m/log m)} and at circuit lower bounds of ε n log n.
2. The Appendix-B construction extends to any CFT-type VOA with any module. For it, ρ = f_M(E+h)/(2λ) with f_M(E), f_V(h) ≥ λ.
3. For free-field constructions α = 1/2 is forced (Prop. 3.2), so ρ → 1/√2 and no better under the dimension count.
4. Sparse sub-Fock spaces with the same ∇'s fail locality (9a/9b/9c) at h = 1, while the pairing survives. The reason is that c_k = k·1_S(k) is not a polynomial.

**Known theorem, cited from memory and not re-verified here (the "Cardy barrier", made precise).**
For rational, C2-cofinite V, Zhu's modular invariance gives dim M_E = exp(2π√(c_eff·E/6)·(1+o(1))) for **every** irreducible module M, the vacuum included, with the same c_eff.
So f_M = f_V asymptotically, and ρ = 1/√2 exactly. Two refinements of the user's hypothesis:
- (a) The barrier needs both α = 1/2 **and** equal growth constants for labels and module. If f_V = C_V√h and f_M = C_M√E with C_M < C_V, the count gives ρ = ½·√(1 + (C_M/C_V)²) < 1/√2. Cardy rules this out for rational VOAs, and Prop. 3.2 rules it out for free fields.
- (b) Cardy needs modular invariance (rational, C2-cofinite). Non-rational VOAs are not covered. Some grow faster than √: W_{1+∞}-type characters ∏(1−q^n)^{−n} have α = 2/3, giving ρ ≈ 0.794, which is worse.
  I know of no simple, infinite-dimensional CFT-type VOA with growth slower than exp(c√E). I conjecture none exists, but I cannot cite a theorem. Commutative VAs can have polynomial growth, but their pairing a_{H−1}b is 0.

**Conjecture/heuristic.**
- Within "VOA + module + the paper's dimension count", ρ = 1/√2 is optimal.
- The three loopholes are:
  - (L1) growth exponent α < 1/2 together with a nondegenerate pairing (needs a non-VOA structure);
  - (L2) labels growing faster than the module;
  - (L3) exchange identities whose window H is o(wt a + wt b), i.e. pole order below the sum of label weights. A graded VOA cannot do this, because the pairing lands in degree 0.
- (L3) is the cleanest target. If the windows can be made of width θ·2h, then ρ = √(1+θ)/2 with no change in growth.
- (L4) True ranks well below the dimension count. Small-h data show deficits of only a few %, but that data is pre-asymptotic.

**Is there an impossibility argument?** Not one that I can see.
- The only general lower bound is ρ ≥ 1/2. The gap between 1/2 and 1/√2 is open for Definition 7 in general.
- Rank or flattening arguments fail to say more because the two large ranks can sit in *different* pieces. The 1-bit identity [x=v][y=u] = [x=u][y=v] − (…) has one piece of rank (N², 1) and one of rank (1, N²).
  It achieves ρ = 1/2 with 2^λ pieces after tensoring, so **the poly(λ) bound on |I| is the only thing separating ρ = 1/2 from the trivial construction.** Any impossibility proof must use it.
- A Cardy/modularity argument can only constrain VOA-based constructions, not Definition 7.

**Plausibility of ρ < 1/√2 by this route:**
- By the VOA/Fock route (labels and module from a vertex algebra with the paper's counting): unlikely. I would say it is essentially ruled out for rational and free-field VOAs.
- By relaxing to abstract two-order identities (R2–R4) with short windows (L3): genuinely open, and this is where any gain would come from.

**Single most promising next experiment.**
Run a *linear* feasibility search for short-window exchange identities on the Fock space:
- Fix the b-side operators to Heisenberg modes b[r] on truncated V (h ≤ 4–5).
- Treat the a-side operators in the two orders (A_x^{(s,i)} and A'_x^{(s,i)}, maps between fixed weight spaces) as unknowns.
- Impose Σ_{i∈window} c_i·A^{(s,i)}·b[·] = Σ_i c'_i·b[·]·A'^{(s,i)} on V_h, and Σ_s = d·[x=v]·Id.

Given B this is a linear system. Report the minimal window width H' for which it is solvable with a nondegenerate pairing.
- If H' < 2h is achievable in a way that scales with h, then ρ = √(1 + H'/(2h))/2 < 1/√2 would follow (under the dimension count). Whether such pieces also meet Definition 7(c) still needs checking.
- If H' = 2h is forced, that is evidence for a real barrier, and the next step would be to prove "pole order ≥ sum of weights" without VOA axioms.

Caveat: at h ≤ 14 the trivial N² cap dominates. The experiment should measure the window width H', not ranks.

---------------------------------------------------------------------------------------------------

## 5. Short-window search

Question (loophole L3 of §4): can the exchange window of width 2h+1 be replaced by windows of width θ·2h, θ<1,
using *universal* relations (coefficients independent of the labels), with the corrections paid honestly?
Short answer: **no, except for an O(1) shortening that changes ρ by O(1/h)**. Details and labels below.

### 5.0 Files (all exact; no floating point in any rank or linear-algebra step)
- `exact_la.py`: exact Q-rank (fraction-free Bareiss), exact nullspaces (mod-p row selection, then exact solve and an exact check on every row).
  A mod-p rank is used only as a lower bound and accepted only when it meets a proven upper bound.
- `swin_ops.py`: the universal operators A_m, B_m, K_j on V_h (below), built with `fock.py`, plus the two flattenings.
- `swin.py` → `swin.out` (h = 2..6, about 2 min): parts [S] structure, [P] paper pieces, [R] Borcherds-shortened decompositions, [G] exact optimum.
- `swin_model.py` → `swin_model.out` (h up to 32, about 1 min): the same optimum for larger h, assuming the structure (S) of 5.2 (mod-p, which gives a lower bound; it agrees with the exact values at h = 4, 5, 6).
- `swin_kranks.py` → `swin_kranks.out` (h = 4..7): true ranks of the correction operators.

### 5.1 Setup
VOA modes against the paper's brackets: for a of weight w, a_(n) = a[w−1−n]. Take wa = wb = E = h and H = 2h.
The degree-0 operators on V_h built from one a-mode and one b-mode are:
- A_m = a_(m) b_(2h−2−m) = a[h−1−m] b[m+1−h]. Here b acts first, the intermediate weight is m+1, so the column rank is ≤ p(m+1). A_m = 0 for m ≤ −2.
- B_m = b_(2h−2−m) a_(m). Here a acts first, the intermediate weight is 2h−1−m, so the row rank is ≤ p(2h−1−m). B_m = 0 for m ≥ 2h.
- K_j = (a_(j) b)_(2h−2−j) = o(c_j), the zero mode of c_j = a_(j)b ∈ V_{2h−1−j}, for j = 0..2h−1.
  These are exactly the "correction" operators: every correction (a_(r+i)b)_(…) that has degree 0 on V_h is some K_j.

The Borcherds identity with r = 0 is the commutator formula **A_m − B_m = Σ_j C(m,j) K_j**. Its general-r form is the shortened window

  W^(r)(p) := Σ_{i=0}^{r} (−1)^i C(r,i) A_{p+r−i} = (−1)^r Σ_i (−1)^i C(r,i) B_{p+i} + L^(r)(p),  with  L^(r)(p) = Σ_j C(p,j) K_{r+j}

(window r+1). The paper's piece is Q_s = W^(2h)(−1−s), with no correction because a_(n)b = 0 for n ≥ 2h.

Labels: a = t^µ and b = t^ν, monomial bases of V_h on both sides. Row and column ranks are unchanged by any invertible relabelling of x and of v separately.
The sum-rule target therefore becomes G(x,v)[y=u], with G the Gram matrix of a[−h]b, and det G ≠ 0 is checked.
The paper's inhomogeneous Lemma-10 labels are also run, for the paper's pieces.

[checked, h ≤ 6, `swin.out` part P/R]
- The commutator formula holds for all m ∈ [−2h−3, 4h+1].
- The Borcherds form of W^(r)(p) holds for every r and p used.
- Q_s(A-form) = Q_s(B-form), and Q_s agrees with `fock.Qs_apply`.
- Σ_s Q_s = G[y=u].
- With Lemma-10 labels, Σ_s A_s = h![x=v][y=u].

### 5.2 Structure of the universal space U = span{A_m, B_m, K_j} [checked h = 4, 5, 6; partly proved]
(S1) **The only relation among the K_j is K_{2h−2} = 0.**
- [proved] c_{2h−2} lies in V_1 = Q·t_1, and o(t_1) = α_0 = 0 on the Fock module.
- [checked] There are no other relations.

(S2) **A_{−1},…,A_{2h−1} are linearly independent modulo span K.** So dim U = (2h+1) + (2h−1) = 4h.
Every relation in U follows from the commutator formula together with A_{≤−2} = 0 and B_{≥2h} = 0.

(S3) **The elements of U of crossing shape Φ(x,v)[y=u] are exactly span{K_{2h−3}, K_{2h−1}}.**
- K_{2h−1} = G⊗Id.
- K_{2h−3} = Φ⊗Id, the zero mode of V_2 = span(t_1², t_2).
- Both Φ are invertible.

At h = 2, 3 there are extra accidental relations (for example K_0 + 2K_1 + K_2 = 0 at h = 3) and A-parts enter (S3). This is the small-N trap in miniature, so h ≤ 3 is excluded from the model results.

### 5.3 True ranks: the trap, and what the corrections cost [checked]
**Table A (true exact ranks).** ρ_eff = max over pieces of log2(rowrank·colrank)/(4 log2 N). The decompositions S_r are built as follows:
- each Q_s is split into 2h−r+1 window-(r+1) pieces, using Q_s = Σ_k (−1)^{2h−r−k} C(2h−r,k) W^(r)(−1−s+k);
- the sum rule G[y=u] is checked exactly for each r;
- "merged" adds equal W's together, and then only the pure-correction pieces p ∈ [2h, 4h−1−r] survive.

| h | N | windows 1..2h (S_r, unmerged and merged) | window 2h+1 (paper; Lemma-10 labels) | trivial N-piece baseline |
|---|---|---|---|---|
| 2..6 | 2,3,5,7,11 | 1.000 for every r | 1.000 (1.000) | 0.500 |

The number of pieces at h = 6 runs from 247 (unmerged) or 12 (merged) at window 1, down to 25 at window 13; the other h are in `swin.out`.
**This table is uninformative, as predicted.** Every central piece and every correction is capped at N², and the non-universal baseline [x=x0][v=x0][y=u] (N pieces, ranks N/N) "wins" with ρ = 1/2.

What *is* informative is the rank excess of the shortened pieces over their own window count, wherever that count is below the cap. Examples at h = 6, N² = 121:
- W^(0)(6) = A_6: the B-form count is p(5) = 7, but the true row rank is 110.
- W^(4)(4): the column rank is 85, exactly the A-window count. The B-window count is 41, but the true row rank is 121.

The correction L^(r)(p) fills the row rank up to about N² in every such case.

**Correction rank law** [checked h = 4, 5, 6, 7; the h = 7 value was predicted before it was computed]:

  rank_row(K_j) = rank_col(K_j) = N·(N − p(h−1−j)) = N·#{µ ⊢ h with no part equal to j+1}   (j ≠ 2h−2).

So even the highest-weight correction, j = 0 with c ∈ V_{2h−1}, has rank N(N − p(h−1)) ≈ N²·π/√(6h). Every correction is **crossing-like up to ½log2 h + O(1) bits**.
Random integer combinations of the K_j, the pencils K_0 + aK_1, and all corrections L^(r)(p) never drop below min_j rank K_j (`swin_kranks.out`).

**Conjecture (K).** Every C ∈ span K with C ∉ Q·K_{2h−2} has row and column rank ≥ N(N − p(h−1)).

**Mechanism.** A correction is a zero mode o(c) with c = a_(j)b. The tensor ⟨u, o(c(x,v)) y⟩ couples x with v and y with u, and both flattenings cut both couplings. For c = vacuum this is exactly the crossing, and the rank law says the higher-weight c lose only a factor of about √h.

### 5.4 The γ-model, its exact optimum, and a lower bound [proved in the model, given (S) and (K); optimum checked]
**Model.** A piece is an X ∈ U together with a column certificate X = Σ_{m∈S} α_m A_m + C and a row certificate X = Σ_{m∈S'} β_m B_m + C', with C, C' ∈ span K.
- Its cost is log2(Σ_S p(m+1) + rk_col C) + log2(Σ_{S'} p(2h−1−m) + rk_row C'). These are proven upper bounds on the true ranks.
- Pieces must sum to Φ⊗Id with Φ invertible.

If C = C' = 0 the piece is *exchangeable*. By (S1) and (S2), exchangeable pieces correspond exactly to finitely supported sequences γ on Z with jet(γ)_j := Σ_m γ_m C(m,j) ∈ Q·e_{2h−2} for j < 2h.
- Equivalently, the generating function is γ(z) = (z−1)^{2h−2} ψ(z) with ψ′(1) = Σ n ψ_n = 0.
- Its forms are Σ γ_m A_m and Σ γ_m B_m. Its hull [b0, a1] has largest column weight a1+1 and largest row weight 2h−1−b0.

**Minimal window [proved given (S); checked].**
- A nonzero exchangeable piece has hull length ≥ 2h−1, because (z−1)^{2h−2} divides γ.
- Length 2h−1 occurs only for ψ = 1, that is, the single piece W^(2h−2)(0), whose correction is K_{2h−2} = 0.
- Length 2h occurs at every position, via ψ = (n+1)z^n − n z^{n+1}.
- The paper uses 2h+1.
- No window of width θ·2h with θ < 1 exists in U.

**Theorem (model; assumes (S), and (K) for pieces with a correction).** In any decomposition of Φ⊗Id (Φ invertible) into pieces of the model, some piece has cost

  ≥ min{ log2 p(2h−2) + log2 p(2h),  2 log2 N − ½ log2 h − O(1) + log2 p(⌈0.9h⌉) }.

Hence ρ_model ≥ 1/√2 − o(1), by Hardy–Ramanujan: log p(2h)/log p(h) → √2 and 2 + √0.9 > 2√2.

*Proof.*
- **Splitting the pieces.** A piece with C ≠ 0 or C′ ≠ 0 pays ≥ 2 log2 N − ½ log2 h − O(1) on that side, by (K).
  If its other side also has weight > 0.9h, it is already above the bound. So, apart from exchangeable pieces E (γ = (z−1)^d ψ with d = 2h−2), there are only one-sided pieces:
  - L = Σ α_m A_m with α supported on [−1, 0.9h−1];
  - R = Σ β_m B_m with β supported on [1.1h, 2h−1].
- **Rewriting the sum rule.** Write Γ = Σ_E γ and J_L = jet(Γ|_{≤−2}).
  - Comparing A-coordinates modulo K, using (S2), gives Γ = −α_L − β_R on [−1, 2h−1].
  - Comparing K-parts, and using jet(γ) ≡ 0 (mod e_{2h−2}) for every exchangeable γ, gives target ≡ jet(α_L) − J_L.
  - By (S3) the target is c3·e_{2h−3} + c1·e_{2h−1}, with (c3, c1) ≠ 0 because Φ is invertible.
- **Cuts.** Take t ∈ {−2, −1, 0, 1} and suppose no ψ has support on both sides of t | t+1.
  - Split E into a left group (ψ ≤ t, so Γ_l is supported ≤ t+d) and a right group (Γ_r supported ≥ t+1). Then J_L = jet(Γ_l|_{≤−2}) ≡ −jet(Γ_l|_{[−1,t+d]}).
  - Hence target ≡ jet(σ) with σ := α_L + Γ_l|_{[−1,2h−1]} = −β_R − Γ_r|_{[−1,2h−1]}. Because σ is equal to both expressions, it is supported on [t+1, t+d], which is d = 2h−2 points.
  - Its jet components 0..2h−4 vanish (2h−3 conditions), so σ = c·(z−1)^{2h−3} z^{t+1}. Its jet is ≡ c·(e_{2h−3} + C(t+1,2)·e_{2h−1}).
  - So an uncrossed cut forces c1 = C(t+1,2)·c3. This rules out every cut when c3 = 0, and otherwise all but one pair {t0, −1−t0}.
  - Therefore either cut −1 is crossed, or both cuts −2 and 1 are crossed.
- **Weights.** A ψ crossing t has hull ⊇ [t, t+1+d], so its largest weights are (t+2h, 2h−1−t). Cut −1 gives (2h−1, 2h); cut −2 gives (2h−2, 2h+1).
  Both dominate (2h−2, 2h) up to swapping the two sides. ∎

So the model optimum is exactly min{F(2h−1, 2h), F(2h−2, 2h+1)} in any cost that depends only on the largest weights. The paper's central piece is F(2h, 2h).

This is the cut/moment form of "pole order = sum of weights": the jet at z = 1 has to be carried from the left end to the right end, and only exchangeable pieces can carry it, through the centre.

**Exact optimum over all universal decompositions** (`swin.out` [G] for h ≤ 6, exact; `swin_model.out` for h ≥ 8, a mod-p lower bound). Two cost models:
- sqrt: √min(4h, max column weight) + √min(4h, max row weight), divided by 4√h. This is the asymptotic surrogate; the cap at 4h stands for the N² cap.
- dims: log2 of the window dimension sums, the paper's (54)–(55), uncapped.

| h | paper ρ (sqrt) | optimum ρ* (sqrt) | optimum, hull ≤ 2h−1 | paper ρ (dims) | optimum ρ* (dims) |
|---|---|---|---|---|---|
| 4 | 0.7071 | 0.6812 | infeasible | 1.306 | 1.236 |
| 5 | 0.7071 | 0.6870 | infeasible | 1.268 | 1.216 |
| 6 | 0.7071 | 0.6907 | infeasible | 1.169 | 1.131 |
| 8 | 0.7071 | 0.6952 | | 1.103 | 1.078 |
| 16 | 0.7071 | 0.7014 | | 0.982 | 0.972 |
| 32 | 0.7071 | 0.7043 | | 0.904 | 0.900 |

- The sqrt optimum equals the bound F(2h−2, 2h+1) = (√(2h−2) + √(2h+1))/(4√h) = 1/√2 − √2/(16h) + O(h^{−2}) **exactly at every h computed**.
- It is attained with hull ≤ 2h. The target has a K_{2h−3} component, which leaves the cuts −1 and 0 uncrossed, so the binding piece has weights (2h−2, 2h+1).
- The paper's pieces sit at (2h, 2h).
- The Borcherds-shortened decompositions S_r (window < 2h+1) cost 0.97–0.98 in the sqrt model, because their corrections must be paid near the cap. That is worse than the paper.
- The capped dims model (true-rank upper bound) is 1.000 for h ≤ 10, which is the cap again. From h = 16 on it is within 0.001 of the dims values.

### 5.5 Verdict
- **[proved, in the model, given (S) and (K)]** No universal decomposition beats the paper by more than an O(1) weight shift. ρ_model ≥ 1/√2 − o(1), and windows of width θ·2h with θ < 1 do not exist in U.
  The only shortenings are 2h+1 → 2h, and 2h−1 at a single position. They come from K_{2h−2} = 0 and the scalar K_{2h−3}, and gain about 0.09/h in ρ.
- **[checked]**
  - (S) holds for h = 4, 5, 6, and fails at h = 2, 3 only through accidental small-N relations.
  - The exact optimum equals the lower bound for h = 4..6 (exact) and h = 8..32 (mod p).
  - The rank law for K_j holds for h = 4..7.
  - In shortened pieces the corrections raise the row rank from the window count to about N².
- **[conjecture]**
  - (S) for all h.
  - (K) for all h: no combination of zero modes is much cheaper than its cheapest member.
- **The mechanism, which is the seed of a barrier proof, has two parts.**
  1. Corrections are zero modes, and zero-mode tensors are crossing-like (the rank law).
  2. Exchangeable universal pieces are sequences divisible by (z−1)^{2h−2}. Producing the crossing requires a jet at z = 1 that only a piece straddling the centre can carry. That forces largest weights ≈ (2h, 2h), and with f = c√E this is ρ = 1/√2.
- **Not covered:**
  - non-universal pieces (label-dependent coefficients; Definition 7 allows them, and the trivial N-piece split is one);
  - products of three or more modes;
  - true ranks far below the dimension count (L4).
  The rank law suggests that for K-type terms the dimension count is pessimistic by only about ½ log h bits.
