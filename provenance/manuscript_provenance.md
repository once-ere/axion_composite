---
title: "Provenance of the manuscript Toward Quantum Gravity"
subtitle: "Item 8 of the task"
date: "2026-12-09"
gate: process
---

# Sources

The manuscript paper/toward_quantum_gravity.md condenses the documents of Stages 2 to 6 and Stage 5B. Every tagged
statement points to an entry of ledger/claims.csv and is checked by code/scripts/claims_gate.py. New statements made for
the manuscript are the worked examples of Section 2, checked by code/python/prd_examples_check.py and
code/wolfram/prd_examples_check.wl (PX01 to PX07, 7 of 7 in each; reports/manuscript_examples_*.txt).

# Build

code/scripts/md2revtex.py converts the Markdown source with code/scripts/md2tex.py, removes the claim tags, writes the
REVTeX 4.2 preamble required by the task (aps, prd, twocolumn, superscriptaddress, nofootinbib, floatfix,
longbibliography), the abstract and the bibliography; XeLaTeX compiles it. The package array was left out because it
conflicts with the table preamble of REVTeX here.

# Choices made without the author

- The references are standard publications; the seven compared papers are cited as the comparison document records
  them.
- The author was asked once (2026-12-09) whether to list his own papers and answered yes. Five of them are listed
  (Refs. 31 to 35), those whose subjects the manuscript uses (the Dirac algebra, spin one-half equations, spinors and
  complex vectors, the split octonions, a spinor form of gravity); their data were checked against the INSPIRE and
  Crossref records. They are cited for credit only; every result the manuscript uses is derived in it.
- The figures reuse figures already made by the programs of the repository.
- The task refers to a part F listing supplementary documents; the task text has no such part, and the submission
  information lists the stage documents instead.

# Revision 2: the one-field model (2026-12-09)

[Def] The abstract and Sections 3 to 6 were rewritten for the model with one dark spinor field: Section 3 from Stage 2,
revision 9 (claims OF-ISO, OF-ANOM, OF-NUMVIOL, OF-CHARGES, OF-J5, OF-EXCH); Sections 4 and 5 from Stage 3, revision 11
(OF-SF, OF-SFWIN, OF-PHASES, OF-CJT, OF-COOPER); Section 6 from Stage 4, revision 9 (OF-DMDE). Section 7.3 was rewritten
from Stage 5B, revision 2; in Section 7.2 the symbol of $8\pi G$ became $\kappa_G$, because $\kappa$ is now the contact
coupling. Section 7.4 calls its mass $M=3.2269\times10^4$ GeV an example, since the thermal scenario of the withdrawn model
is no longer the benchmark. Section 8, Appendices A and B and the references (36 Preskill, 37 Pagels and Stokar, 38 Rogers
and Peiris) were updated. Worked example 7 now shows the Cooper pairs of one field; the checks PX01 to PX07 of the other
worked examples are unchanged. The figures of Sections 4 to 6 are made by code/wolfram/onefield_figures.wl and
code/wolfram/onefield_dmde_figures.wl. The cover letter and the submission information were updated to match. The
manuscript compiles to 15 pages with no overfull lines.
