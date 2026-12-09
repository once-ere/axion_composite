---
title: "Provenance of the note on the one dark spinor field and its pairs"
subtitle: "docs/dark_spinor_pairs.md (replaces docs/two_species.md)"
date: "2026-12-09"
gate: process
---

# Request and correction

[Def] On 2026-12-09 the author asked what "two species of the dark spinor" means and whether they come from applying
the creation operator twice. The first answer (docs/two_species, commit 11f8531) described two fields. The author
pointed out that the task has one dark spinor field, and that the second field had been introduced without his
permission (Stage 2, commit b4f633e, 2026-12-07). He chose the one-field model with different zeugon charges on the
left- and right-handed parts. The note was rewritten for that model and renamed.

# Sources of each statement

- Charges, anomalies, pair charges, Goldstone count, exchange factors, number-violating operators, phase locking:
  code/python/onefield_check.py and code/wolfram/onefield_check.wl, checks OF01 to OF06, 6 of 6 in each
  (reports/onefield_python.txt, reports/onefield_wolfram.txt); ledger OF-ANOM, OF-CHARGES, OF-GOLD, OF-EXCH, OF-NUMVIOL,
  OF-LOCK.
- Expansion and anticommutators: the standard quantization of a free Dirac field, stated as definitions.
- The contact term for the Cooper pairs and the six-field term: choices made for the one-field model on 2026-12-09
  and reported to the author; Stage 2 revision 8 states them.
