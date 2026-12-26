# Paper 3 v0.6 publish candidate — build report (2026-12-26)

NOT published/submitted/uploaded anywhere. Awaiting Frank's final order.

## Sources verified (SHA-256)
- Paper3 v0.5 `~/workspace/paper3_v0.5_draft.tex` e1ae941299f0d67c6f4fd8d5f6b5a7768e4f9e3867659550a0cf1b7bfc09f173 (99,619 B) — unedited
- Claude v2 insert `~/workspace/user/files/P3_sup_proof__1__3_3m5i.tex` 606fbea568508d1ff0ffe5ecd55e3171db176c7f896702688750d236d7d6a432 (26,870 B)
- Checker `p3_sup_check.py` 0867ffd5730f3a13fb7d1ff3f2f12e3b575ce6509f633ac7cfa5357891e85ead
- Claude report 75cb5ea1dd057a3ad605ec5f755def9192df61f36ddb146c352cd98c3957ab34

## Output
- `Paper3_v0.6_publish_candidate.tex` 5bf6d7f3ac046d7d3515d7871208ac941a2a02ff8d6a922ce044c2413c5063c4 (122,062 B, 977 lines)
- `Paper3_v0.6_publish_candidate.pdf` 98398afb2962a5e372578bc44e7b1bca9555861e5fbf2adc7e9968bad2ca3b8e (616,309 B, 25 pages)
- `diff-vs-v0.5.patch` fcc377300cfaad3f91950824d1c7c3da0a2369f6902d5bde79a904df65779d27

## Integration
Insert placed after Theorem thm:mixed-sup proof, before "Beyond Artin–Schreier" section, as new §5.1 subsection: shape lemma, Hensel lifts, lower bound, Cartier n=2 second proof (Thm 2.1(1)), ceiling, Theorem 5.9 sup = ν_nm(Q)+2 (∞ iff Ā=y^β), reconciliation table, y+2y² / inversion / n≥3 / status remarks. Audit-meta wording cleaned (replacement-text remark removed, "other agent" sentence removed); math unchanged.
Replacements applied: abstract Fourth paragraph, intro proved/open lists, mixed-sup part (4) sup=s+2 ∀s≥1, Not-claimed → n≥3 ceiling only, proof (4)/(5) stale enclosure sentences, Open Problems item 6 → n≥3 ceiling, computational summary + manifest row for p3_sup_check.py, date Dec 26 2026, version 0.6 thanks, Paper 2 bib updated to v1.1.2 DOI 10.5281/zenodo.25580580. AI disclosure aligned with Papers 1/2 wording.

## Verification
- Checker normal: 220 PASS / 0 FAIL, exit 0 (`checker-normal.txt`)
- Checker --perturb: 148 PASS / 72 FAIL, exit 1 (`checker-perturb.txt`)
- Compile: pdflatex (TinyTeX/TeX Live 2024, downloaded to /tmp; no system TeX, apt lists absent) 3 passes exit 0, 25 pages (`compile.log`). 9 overfull hboxes, cosmetic only.
- Static: 47 labels, no duplicates; no unresolved refs; no unresolved/unused citations; environments balanced. No "??" in PDF text.

## Gaps / still open (stated in paper, not blockers to publish as preprint)
Frontiers (1)–(3), n≥3 supremum ceiling, homotopy-coherent t≠0 lift. Venue choice (Zenodo/GitHub/arXiv) and final publish order are Frank's.
