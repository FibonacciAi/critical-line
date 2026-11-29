# Task: what exactly does each paper assume?

You are building one piece of a dependency map. In November 2026 a Lean proof of the Riemann Hypothesis for the Riemann zeta function AND the Generalized Riemann Hypothesis for all Dirichlet L-functions was released (kernel-checked; human review ongoing). Many papers prove results "assuming GRH", but GRH means different things in different papers. Your job: for each paper in your batch, find every result that is stated conditionally on some Riemann-type hypothesis, and record exactly which hypothesis it needs.

Input: `BATCH_FILE`. It is JSON: paper key -> {id, title, abstract, snippets}. The snippets are verbatim passages from the paper's full text around every mention of GRH / ERH / RH / Riemann Hypothesis. Use only this file. Do not browse, fetch, or read any other file.

## Hypothesis codes

- `RH`: Riemann Hypothesis for zeta(s) only.
- `GRH_DIRICHLET`: GRH for Dirichlet L-functions (characters mod q). Includes "GRH for L(s, chi)", "ERH" when it refers to Dirichlet characters (as in Miller-Rabin / least non-residue / primes in progressions).
- `DEDEKIND_ABELIAN`: RH for the Dedekind zeta function of a field that is abelian over Q (quadratic, cyclotomic, subfields of cyclotomic, cyclic cubic, ...).
- `DEDEKIND_GENERAL`: RH for Dedekind zeta functions of number fields that are not stated to be abelian, or of all number fields.
- `ARTIN_CHEBOTAREV`: GRH for Artin L-functions, or for the Dedekind zeta of a non-abelian Galois extension, e.g. effective Chebotarev in a non-abelian extension.
- `KUMMER`: GRH for Dedekind zeta of Kummer fields such as Q(zeta_n, a^(1/n)) (Artin's primitive root conjecture style).
- `AUTOMORPHIC`: GRH for L-functions of modular forms, elliptic curves, symmetric powers, Rankin-Selberg, automorphic representations, Hecke L-functions with non-abelian or non-trivial infinity type, function-field analogues are NOT this (see OTHER).
- `UNSPECIFIED`: the paper says "GRH" without saying for which L-functions, and the snippets do not let you determine it.
- `OTHER`: something else (Lindelof, pair correlation, no Siegel zeros, GRH over function fields, Riemann hypothesis for curves (a theorem), etc.). Say what in `note`.

A result can need several codes; list all.

## Output

Write a JSON file to `OUT_FILE`: a list of objects, one per conditional result:

```json
{"paper": "<paper key>", "result": "<one sentence: what is proved, with theorem number if visible>",
 "codes": ["GRH_DIRICHLET"], "quote": "<verbatim text copied from a snippet, 10-40 words, that shows the hypothesis>",
 "confidence": 0.0-1.0, "note": "<optional, short>"}
```

Rules:
- `quote` must be copied character-for-character from a snippet (it will be checked automatically). Do not paraphrase inside `quote`.
- If a paper has no conditional result at all (e.g. it only mentions GRH as background, or proves things unconditionally), output one object with `"codes": []` and `"result": "no conditional result"`.
- Prefer the main results. At most 4 objects per paper.
- Be precise rather than generous: if the snippet only says "GRH" and you cannot tell which L-functions, use `UNSPECIFIED` with lower confidence rather than guessing.

When done, reply with one line: how many papers and how many result objects you wrote.
