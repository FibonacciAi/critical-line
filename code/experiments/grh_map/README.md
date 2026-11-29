# What did the Lean proof settle? A dependency map for "assuming GRH"

The November 2026 Lean proof (Alpoge; kernel-checked, human review ongoing) states RH for zeta(s) and GRH for
every Dirichlet L-function. Papers that say "assuming GRH" often mean something else: GRH for Dedekind zeta
functions of non-abelian fields, Artin L-functions, Kummer fields, or automorphic L-functions. This pilot sorts a
sample of those results by the hypothesis they actually need.

Status rule: **settled** when every needed hypothesis is RH, Dirichlet GRH, or RH for the Dedekind zeta of an
abelian field (a product of Dirichlet L-functions). "Settled" means settled *if the Lean proof stands*.

## Method
- Corpus: arXiv abstracts containing "assuming GRH", "under GRH", "conditional on GRH" or "extended Riemann
  hypothesis": 181 papers, 171 in math. Pilot: 40 sampled with seed 169 (`pilot_ids.json`).
- Full text via pdftotext; every passage within 350 characters of a GRH/ERH/RH mention (`fetch_pilot.py`).
- Two independent extractors per paper (Claude Haiku = A, Claude Sonnet = B), same prompt (`extract_prompt.md`).
  Each result needs a verbatim quote.
- Acceptance (`reconcile.py`): accepted only when both extractors' quotes occur verbatim in the paper's text and
  both derive the same status. Otherwise disputed; disputes resolved by an auditor reading the source passages.
- Accuracy without hand labels: the auditor also re-read all settled papers and a random sample of the rest.

## Pilot results (40 papers)
| status | papers |
|---|---|
| still conditional | 26 |
| settled | 4 |
| partly settled (one result settled, another still needs a further conjecture) | 2 |
| unclear (paper says only "GRH") | 3 |
| no conditional result of its own | 5 |

Of the 35 papers with a conditional result, 6 (17%) are fully or partly settled by the proof; 26 (74%) are not.
Settled examples: the least quadratic non-residue bound n_p <= 0.7615 log^2 p and least prime in progressions
(2404.08380); the GRH certificates that RSA-210/220/230/232 are not squarefull (1304.6937); the GRH shift profile
for logarithmic Chowla correlations (2608.23500); large values of derivatives of quadratic L-functions (2610.24958).

Process numbers:
- quotes verified verbatim: 121 of 121
- extractors agree on status: 36 of 40
- disputes: 4; extractor B right in all 4. The dangerous one: A marked 1812.06884 settled, but its GRH is for
  Chebotarev in Kummer fields Q(zeta_l, p^(1/l)), which are non-abelian. The two-extractor rule caught it.
- audit of 20 accepted papers (all 4 settled + 16 random): status right in 20 of 20. Attribution error in 2 of 16:
  a cited theorem (Cojocaru; Ellenberg-Venkatesh) recorded as the paper's own result.
- cost: about 1.04M subagent tokens for 40 papers (~26k per paper, both extractors).

Limits: single model family in the original run (see the cross-model check below); the auditor is also a model, not a human expert;
the corpus is arXiv abstracts only, so published-only papers and results that mention GRH only in the body are
missed; "unclear" papers need a full read.

## Full map (171 math papers: pilot 40 + 131)
`grh_map.json` is the merged map. Same method as the pilot; the 131 new papers ran as 9 batches of 15 with
two extractors each (`fetch_full.py`, `outfull/`, `reconciled_full.json`).

| status | papers |
|---|---|
| settled | 23 |
| partly settled (GRH part covered; another conjecture still assumed) | 9 |
| still conditional | 106 |
| unclear (paper says only "GRH") | 11 |
| no conditional result of its own | 22 |

Of 149 papers with a conditional result, 23 (15%) are settled and 9 (6%) partly settled; 106 (71%) still need
GRH for L-functions the proof does not cover. Hypotheses behind the still-conditional and unclear papers
(papers can need several): Dedekind zeta of general number fields 47, Artin/Chebotarev 43, modular/automorphic/
Hecke 31, a further non-GRH conjecture 23, Kummer fields 22, unspecified 17.

Process, both runs: 609/609 quotes verbatim in the papers; extractors agreed on 149/171; 22 disputes resolved by
audit (stronger extractor right in 17, weaker in 5; in one, 2004.12528, both wrongly treated quadratic Hecke
characters over Q(i) as abelian over Q). The agreement rule stopped 8 wrong or overstated "settled" calls.
Audit of the full run covered every accepted settled paper (15/15 correct) and all disputes; accepted
conditional/unclear/none entries in the full run were not sampled.

Notable results that become unconditional if the proof stands: Elkies-Schutt on weight-3 rational newforms and
singular K3 surfaces (math/0511228); the least quadratic non-residue bound (2404.08380; an appendix corollary still needs a further conjecture); Shusterman's
Goldbach-type problem for the Liouville function (2412.17199); RSA squarefullness
certificates (1304.6937); Carmichael lambda values taken twice (1010.5442); 161 imaginary quadratic fields of
Polya index 2 (2508.11125).

`page/` is the published page (open `page/grh-map.html` next to `map_data.json` through a local web server).

Files: `grh_map_pilot.json` (the map, with resolved disputes and audit notes), `reconciled.json` (both
extractions side by side), `out/` (raw extractor outputs), `corpus.json` (arXiv metadata).

## Cross-model check (non-Claude extractors, 2026-11-27)
`crossmodel.py` reran extraction on all 171 papers with GPT-6.1-terra and DeepSeek V4 Pro (one call per paper,
same prompt and snippets; $2.34 total). Status agreement with the map: GPT 132/171 (144 if a known uncovered
hypothesis outranks UNSPECIFIED), DeepSeek 120/171. GPT quotes were 490/490 verbatim; DeepSeek 359/429.
DeepSeek called 14 non-settled papers settled, mostly the known traps (Hecke/ray-class characters over number
fields, Kummer/Artin, dropped extra conjectures), which the two-extractor rule is designed to catch. GPT called 1.
Six status changes, applied 2026-11-27 after review (evidence in `out_crossmodel/RESULTS.md`; the full-map table above
includes them): 2412.17199 and 2510.14167
conditional -> settled (their "other" hypothesis is a weaker substitute for GRH, not an extra one); 1301.5663 and
2607.14515 conditional -> partly settled; 2404.08380 and 1205.5653 settled -> partly settled (an appendix corollary
or a second clause adds Conjecture 14 / Linnik L = 2).
