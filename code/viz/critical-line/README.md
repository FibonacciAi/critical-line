# Critical Line: live zeta(s) on the GPU

- `critical-line.html`: 2D domain colouring, heights up to 2000 (Euler–Maclaurin per pixel, functional equation for Re s < 1/2).
- `pro.html` ("deep"): adds 3D terrain, the prime sonar strip (−Σ (1−γ/T) cos(γ log x) over the zeros below the view, Fejér-weighted, spikes of height log p at prime powers), and flight to t = 10^6 (approximate functional equation plus the first Riemann–Siegel correction; large phases reduced mod 2π in double precision on the CPU, small offsets on the GPU).
- Both read `__ZEROS__`; build by replacing it with the contents of `zeros.json` (all 1517 zeros up to height 2000, mpmath).

Checks: `zcore.js` vs mpmath at 312 points to height 2000 (max |Δ ln|ζ|| 5e-6 at a zero, typical 1e-12); `rs.js` vs mpmath siegelz/zeta at heights 2e3 to 1e6 (Z error ≤ 1e-4, relative ζ error ≤ 2e-5); GPU colours vs double precision within 0.1% of a turn below 2000 and 0.3% at 10^6; 1517 zeros = Riemann–von Mangoldt 1516.99 = sign changes of Z found by scanning.
