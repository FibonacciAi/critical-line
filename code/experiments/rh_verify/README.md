# Independent build of the Lean proof of the Riemann hypothesis

Repository: https://github.com/leanprover-community/riemann-hypothesis at commit `7a0dca4ee4200e3f050c4b349a6e4b0ef88a0956`
(readable edition of grh-lean, Alpöge with Claude). Built 28 Nov 2026 in a clean cloud container.

## Toolchain
- Lean 4.37.0-rc1 built from source (`git clone --depth 1 --branch v4.37.0-rc1`), githash `0b77e12952ad39077d80d8bd6b66d601f225c321`.
- Mathlib `31ce06eaadf4a200c0e1407c5f10953cf606b8f8` (official Mathlib cache), Tau Ceti `2a9233e5be32675476ae438bef6f6dd4ba93eb64` (compiled here). Both checkouts clean.

## What was compiled here
Every module of the proof itself (`Lib.*`, `New.*`, `Main`) and of Tau Ceti was compiled locally by `lake build Main`:
23,621 jobs, `Build completed successfully`, no errors. Only Mathlib's .olean files came from its published cache.

## Axioms
`scripts/PrintAxioms.lean` (needs `vm.max_map_count` raised to about 1M, since Lean maps ~23k .olean files):

    'riemannHypothesis' depends on axioms: [propext, Classical.choice, Quot.sound]
    'riemannZeta_eq_zero_re' depends on axioms: [propext, Classical.choice, Quot.sound]
    'LFunction_ne_zero_of_half_lt_re' depends on axioms: [propext, Classical.choice, Quot.sound]
    'LFunction_eq_zero_re' depends on axioms: [propext, Classical.choice, Quot.sound]
    'LFunction_eq_zero_re_of_isPrimitive' depends on axioms: [propext, Classical.choice, Quot.sound]

No `sorryAx`, no `Lean.ofReduceBool` (so no native_decide), no new axioms.

## Statement
`example : RiemannHypothesis := riemannHypothesis` type-checks against Mathlib's definition:

    def RiemannHypothesis : Prop :=
    ∀ (s : ℂ), riemannZeta s = 0 → (¬∃ n, s = -2 * (↑n + 1)) → s ≠ 1 → s.re = 1 / 2

and the spelled-out version (`riemannZeta_eq_zero_re`) checks against the explicit formula written in a separate file.

## Not done here
- The repository's Comparator run (Challenge.lean vs Main, second kernel nanoda). Its checks of statements and
  axioms are covered above; the nanoda re-check is not.
- An independent replay of the Mathlib .olean files (e.g. lean4checker). Mathlib came from its official cache.
