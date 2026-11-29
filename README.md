# Critical Line

**Live:** https://fibonacciai.github.io/critical-line/

The zeta explorer (2D / 3D / 4D, Primes, Gaps, tap-to-explain, optional Sensor). Colour is the phase of ζ(s). The gold line is Re s = ½, where every zero you meet sits.

Zeros have been computer-checked to height 3·10¹² (Platt & Trudgian). A Lean proof for all heights is under review, not independently verified. This picture is not a proof.

## Other pages in this session

- [Critical Line Deep](https://fibonacciai.github.io/critical-line/) (this page)
- [Original explorer](https://fibonacciai.github.io/critical-line/pages/critical-line.html)
- [Space of Tori](https://fibonacciai.github.io/critical-line/pages/space-of-tori.html)
- [Vibration](https://fibonacciai.github.io/critical-line/pages/vibration.html)
- [Zeta Circuit](https://fibonacciai.github.io/critical-line/pages/zeta-circuit.html)
- [Hyperfold](https://fibonacciai.github.io/critical-line/pages/hyperfold.html)
- [GRH map](https://fibonacciai.github.io/critical-line/pages/grh-map.html)
- [Continuum](https://fibonacciai.github.io/critical-line/pages/continuum.html)

`code/` has the page sources and the experiment notes and scripts. Python cache files are not included.

## Session layout (28–29 November 2026)

## pages/ (open in any browser)
- critical-line-deep.html: the zeta explorer: 2D/3D/4D, Primes, Gaps, hold-and-drag explanations, Sensor (head tracking needs a hosted copy: fibonacciai.github.io/enter-the-tesseract/zeta.html)
- critical-line.html: the original explorer
- space-of-tori.html: modular surface, waves down the horn, the lattice that hears the zeros, loops as primes
- vibration.html: the zeros as a chord that beats at the primes; notes and echoes
- zeta-circuit.html: build sheet for the LC board that rings at the zeros
- hyperfold.html: the hypercube film
- grh-map.html: which GRH-conditional results the Lean proof settled
- continuum.html: Cantor's theorem, the continuum hypothesis, and Gödel's and Cohen's two consistent worlds

## code/
- viz/: page sources and their scripts (lattice_hears.py, loops/)
- experiments/zeta_circuit: netlist (modular_surface.cir), parts list (bom.csv), FEM and ngspice scripts
- experiments/weil_ground_state: primes-only Weil matrix whose ground state vanishes at the zeta zeros
- experiments/rh_verify: independent build and axiom check of the Lean RH proof
- experiments/oscillator_thread: notes (section 6 = this session), checks, dictionary
- experiments/rho_barrier, experiments/grh_map: earlier work
