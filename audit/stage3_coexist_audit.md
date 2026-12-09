---
title: "Independent audit of Section 7.4 of the condensation document (a vacuum with both a pair condensate and a Dirac mass)"
subtitle: "The findings of one reviewer who read the section, its ledger entries, the two programs and their reports, and how each finding was resolved"
date: "2026-12-09"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit. On 2026-12-09 at about 05:43 PST one reviewer was told to read
Section 7.4 of `docs/stage3_condensation.md`, the sentences elsewhere that cite its claims, the ledger rows CX-NOCOEX,
CX-SETA, CX-RZ, CX-NUM and AS-COEXF, Section 16 of the Stage 3 provenance, the programs
`code/rust/condensate/src/bin/coexist.rs` and `code/python/coexist_check.py`, their reports and
`data/coexist/solutions.csv`, and to edit nothing. Its own account lists 19 shell commands, all of which only read files
(`grep`, `sed`, `cat`, `cut`, `head`, `wc` and `git log`); it reran no program. The section audited is that of commit
e62eeb7. The reviewer was asked to check every number against the reports, the identity of the two forms of the
determinant, the energy formula, the stability criterion, the description of the starting points, whether any sentence
claims more than was computed, whether the second program is independent, and the code for faults that could change
the conclusions.

# 2. What the reviewer confirmed

Every entry of the table matches the reports. The identity of the two forms of the fermion determinant holds (the
reviewer expanded it), the closed-form derivatives of the Rust program are right, and the energy formula follows from
the CJT functional. The starting points are the same in both programs. In every set and gauge exactly one vacuum
reached is linearly stable, and it is the lowest. The equality test for distinct vacua is sound, and a start that loses
its pair amplitude is correctly solved again with a massless zeugon. The reviewer found no fault that reverses a
conclusion.

# 3. The findings and their resolution

1. *Minor.* The agreement of the two programs in the energies was written as $3.1\times10^{-6}$; the report printed
   $3.2\times10^{-6}$. **Resolved.** After the change of finding 6 the Python report prints $1.4\times10^{-6}$ (values),
   $1.5\times10^{-6}$ (energies) and $1.5\times10^{-6}$ (zeugon mass); the section and CX-NUM give these numbers. The
   wrong figure was a misreading of the report, explained in Section 17 of the provenance.
2. *Major.* Sections 7.2 and 7.4 give different numbers for the same vacua (up to five per cent in the smallest
   energies) without saying why, and the grid study cannot show it. **Resolved.** A paragraph *Accuracy* now says that
   Section 7.2 used a simpler quadrature of the kernel near $k=p$, which this program reproduces to
   $3\times10^{-10}$, lists the differences, and says which rule is the more accurate; CX-NUM states the same.
3. *Major.* "Not only against small masses" presented a linear eigenvalue as more than a test against small changes.
   **Resolved.** The section now calls such a vacuum *linearly stable*, says that at a paired solution the operator does
   not mix the pair amplitude with the masses, and gives the evidence of the starts separately.
4. *Minor.* "A mass, once formed, does not turn into a coexistence vacuum" claimed more than linear stability.
   **Resolved.** The sentence was removed.
5. *Minor.* The stability test is made at fixed zeugon mass and within the three functions. **Resolved.** The section
   says so, and so does the header of the Rust program.
6. *Major.* The Python program took the zeugon mass from the Rust file. **Resolved.** It now finds the mass of each
   paired vacuum from the Higgs relation itself (secant method, the kernel recomputed at each mass) and compares it with
   Rust; the documents say what it shares with Rust and what it does not.
7. *Minor.* The eigenvalues of the normal vacuum depend on the infrared end of the grid (Rust $2.35$, Python $2.28$).
   **Resolved.** They are given to two figures with a sentence that says why.
8. *Minor.* AS-COEXF argued in a circle. **Resolved.** It now says that the assumption affects the search and not the
   vacua found; the section says that a coexistence vacuum with its own zeugon mass is not excluded.
9. *Minor.* The starts were described loosely, none has masses of opposite sign, and a damped iteration cannot reach a
   saddle point. **Resolved.** The section lists the eight starts exactly, says that none has masses of opposite sign,
   says which starts reached the saddle points and why, and states the result as "no start converges to a coexistence
   vacuum".
10. *Minor.* Starts whose iteration matched an earlier solution were counted as converged solves. **Resolved.** The Rust
    report now marks each such start and prints its distance from the earlier solution; CX04 says that only polished
    solves are counted.
11. *Minor.* "Loses all its digits when $k^2$ is much smaller than the masses" was too broad. **Resolved** as proposed.
12. *Minor.* Notation: $\Delta$ and $\Sigma(p)$, the units of $V$, the name mu in the reports, and the reason the mass
    phases of sets R and Z agree. **Resolved.** Each is now stated in the section.

**Verdict of the reviewer:** the computation is sound and the conclusions hold within $V_{\rm CJT}$ and the eight
starts; revise the wording. All twelve findings are resolved as stated above.
