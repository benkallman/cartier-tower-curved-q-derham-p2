# The 2^m-Power Cartier Obstruction Tower, Higher-Dimensional and Higher-Genus Curved q-de Rham Classification, and Mod-2^m Operadic Rigidity at p = 2

**Author:** Benjamin Banker Kallman (independent researcher)
**Version:** 0.6 — December 26, 2026
**Paper 3** in the integral q-de Rham at p=2 series. Continues Paper 2 (DOI: 10.5281/zenodo.25580580).

## Headline result (Theorem 5.9)

The all-automorphisms supremum in dimension two is exact: for every Q ∈ Z₂[y] with Q̄ ∉ {0,1},

  sup over f ∈ Aut_{F₂}(S_{Q,0}) of m_fail(f) = ν_nm(Q) + 2,

attained by f_Q, and infinite if and only if 1+Q̄ = y^β is a monomial. On the mixed charts A_s = (1+y)^{2^s}(1+2y) the canonical level stays m_fail(Q_s) = 3 while sup_f m_fail(f) = s+2 for every s ≥ 1. The ceiling for n ≥ 3 stays open.

Also: universal 2^m-power Cartier obstruction criterion in every dimension n ≥ 1 and Witt level m ≥ 1; exact classification m_fail(Q) = κ(1+Q) + 2 of the canonical lift; higher-genus curved classification; mod-2^m operadic rigidity hierarchy. Frontiers (1)–(3) from Paper 2 remain explicitly open.

## Files

- `Paper3_v0.6_publish_candidate.tex` — source (SHA-256 5bf6d7f3ac046d7d3515d7871208ac941a2a02ff8d6a922ce044c2413c5063c4)
- `Paper3_v0.6_publish_candidate.pdf` — 25 pages (SHA-256 98398afb2962a5e372578bc44e7b1bca9555861e5fbf2adc7e9968bad2ca3b8e)
- `p3_sup_check.py` — standalone pure-Python verification suite for the supremum theorem (220 PASS; `--perturb` 148 PASS / 72 FAIL)

## AI Disclosure Statement

AI research assistants were used extensively in the production of this preprint: for mathematical exploration, for algebraic and symbolic computation, for literature search and the checking of citations against primary sources, for proof checking and audits of earlier drafts, and for drafting and LaTeX typesetting of the manuscript. The finite algebraic checks are also reproduced by the standalone pure-Python verification suite. The author reviewed the mathematical content and takes full responsibility for all statements, proofs, computations, and citations in this paper.
