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
