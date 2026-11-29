# Combining natural + self-adjoint + exact: the ground state of Weil's quadratic form

`weil2.py L N` builds Weil's explicit-formula quadratic form on even functions supported in [−L, L] (log scale),
basis cos((k−½)πu/L), k = 1..N, from **primes ≤ e^{2L}, π and the Γ factor only**: pole term, −g(0) log π,
(1/2π)∫ h(r) Re ψ(1/4 + ir/2) dr (Simpson, exact digamma, analytic tail), −2 Σ Λ(n)/√n g(log n) with exact
autocorrelations. No zeta zeros enter. The zeros are used only to validate: the matrix equals 2 Σ_γ F(γ)Fᵀ(γ)
to 4–9 × 10⁻⁸, and all eigenvalues are ≥ 0 to rounding (as RH requires).

The ground state's Fourier transform vanishes at the first zeta zeros:

| primes | N | γ₁ error | γ₂ error | γ₃ error |
|---|---|---|---|---|
| ≤ 99 | 12 | 1.2e-9 | 2.6e-3 | 1.8e-1 |
| ≤ 99 | 16 | 5.4e-9 | 4.3e-8 | 3.5e-5 |
| ≤ 403 | 20 | 7.4e-10 | 9.1e-8 | 8.1e-6 |
| ≤ 900 | 26 | 1.7e-7 | 4.0e-8 | 1.1e-7 |

The ground state also has free zeros (spacing about π/L) that cost nothing; the forced ones sit on the γ's.
This is the phenomenon behind Connes–Consani's semilocal Weil positivity program; this script reproduces it
independently. A first attempt with interpolated digamma gave spurious negative eigenvalues: the entries are
differences of O(20) terms, so the archimedean integral must be accurate to ~1e-8.
