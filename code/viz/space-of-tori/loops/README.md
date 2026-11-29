# Loops are primes (section 5 of the Space of Tori page)

- `classes.py T`: closed geodesics on the modular surface (hyperbolic classes of PSL2(Z)) for every trace t ≤ T, counted through SL2(Z)-classes of binary quadratic forms of discriminant (t²−4)/f² (cycles of reduced indefinite forms). Output: [t, classes, primitive classes, Σ primitive length].
- Prime geodesic theorem check: 594,786 primitive loops up to length 16 against Li(e^16) = 595,561 (ratio 0.9987).
- `tf.py classes_T.json σ`: Selberg trace formula for PSL2(Z) with a Gaussian test function of width σ centred at r0. Loop side plus identity and parabolic terms is compared with the scattering (Riemann-zero) term plus Maass cusp-form eigenvalues 9.53369526, 12.17300832, 13.77975135, 14.35850951, ... Largest gap over r0 in [4,16]: 2e-4 (σ = 0.5), 9e-5 (σ = 0.35), 1.6e-3 (σ = 0.3, truncation at t = 3000).
- `pre.py`: builds `../geo.json` for the page. `forms.py`: representative reduced forms for the shortest loops.
