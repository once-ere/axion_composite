---
title: "Independent audit of Section 7.3 of the condensation document (the full two-loop functional)"
subtitle: "The findings of one reviewer who read the section, its ledger entries and the reports of its programs, and how each finding was resolved"
date: "2026-12-09"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit. On 2026-12-09 at about 05:20 PST one reviewer was told to read
only Section 7.3 of `docs/stage3_condensation.md` (with the sentences elsewhere in it that cite the new claims and the
rows of its Appendix B for the new symbols), the rows of `ledger/claims.csv` whose names begin with TL- and the rows
AS-MASSONLY and AS-QUENCH, the three reports `reports/twoloop_rust.txt`, `reports/twoloop_python.txt` and
`reports/twoloop_wolfram.txt`, and `data/twoloop/energies.csv`, and to edit nothing. The record of its run shows seven
shell commands, all of which only read those files (with `grep`, `sed`, `cat` and `cut`); it also read eleven single
lines of the same document outside Section 7.3, the lines that cite the new claims. Like every reviewer of this
project, it also received the two general rule files of the author's working environment and the two-line index of
the working notes. It returned its report in about 100 seconds. The section audited is that of commit 191d344.

The reviewer was asked to check that every number matches the reports, to recompute every derived statement, to check
that every symbol is defined, that the equations are consistent, that every ledger statement is printed by a named
check, and that nothing estimated or assumed is presented as computed.

# 2. What the reviewer confirmed

Every number of the two tables of set A matches the data file and the reports. Recomputed from the data file: the pair
amplitude falls by $43.7$ per cent in the Feynman gauge and rises by $3.2$ per cent in the Landau gauge; the
condensation energy of the Feynman gauge is $15.0$ times smaller; the zeugon's own energy is $0.242$ of $V_{\rm ex}$;
the Landau ratio is $1.121$; the regulator figures ($2.8$, $2.3$ and $13$ per cent; $0.96$, $0.80$, $0.62$) are right;
the change of set A between the quadrature rules is at most $1.7\times10^{-6}$. The signs of the kernels and the index
structure of the equations agree with the checks; with the wave-function factors set to one the value reduces to that
of the CJT potential; every symbol is defined.

# 3. The findings, in the reviewer's order, and their resolution

The findings are paraphrased; the grade (major or minor) is the reviewer's.

1. *Major.* The range "$0.03$ to $0.25$" of the running for sets R and Z included two values evaluated at a pair
   amplitude that is zero to rounding (sets R and Z in the Feynman gauge, which do not pair with the full functional [C:TL-RZ]).
   **Resolved.** Check TL12 now evaluates the estimate at the two-loop pair amplitude where the functional pairs and
   at the CJT pair amplitude where it does not, and names which; the section now quotes $0.25$ for set R in the Landau
   gauge and $0.41$ and $0.24$ at the CJT amplitude for the two unpaired cases.
2. *Major.* The values $A_1(0)=2.6$ and $3.6$ came from the Dirac-mass phase with a massless zeugon, where $A_1$ grows
   with a logarithm towards zero momentum, so its value at the lowest grid point depends on the grid; and the loss of
   pairing of sets R and Z is computed with the massive zeugon, with $A_1(0)=1.52$ and $2.09$. No check printed $2.6$ or
   $3.6$. **Resolved.** The section and claim TL-RZ now give $1.52$ and $2.09$ as the cause, printed by check TL13,
   and say that the value of the mass phase depends on the grid and that the mass phase does not form on either grid.
3. *Major.* The coarse-grid repeats of TL04 and TL05 printed FAIL while the summary line of the report said
   "14 PASS, 0 FAIL". **Resolved.** The summary counted only the checks of the production grid; it now counts every
   line. The regression TL05 compares with values that the earlier program computed on the 400-node grid, so on the
   320-node grid it is now reported as not applicable, with its deviation printed. TL04 used a second-order difference
   with step $10^{-4}$; it now uses a fourth-order difference with step $10^{-3}$, whose error does not depend on the
   grid, with the criterion unchanged ($10^{-6}$). The report now reads: 14 PASS on the production grid and in the grid
   study, 11 PASS in the coarse-grid repeats, 0 FAIL. Section 15 of the provenance of the condensation document
   explains how the false summary came to be written.
4. *Major.* The ledger listed as computed that the first-order term $V_{\rm HF}$ cancels against the first order of the
   zeugon's own energy, but no check tests it. **Resolved.** The section now says that this cancellation is argued, not
   computed, and makes it part of assumption AS-MASSONLY; claim TL-HF1 no longer states it as computed.
5. *Minor.* A reader cannot see why $V_{\rm HF}$ is dropped while $V_\zeta$ is added. **Resolved.** The section now
   writes $V_\zeta$ as the integral over the zeugon momentum whose second term subtracts the self-energy times the
   propagator, and says that this is the term that replaces $V_{\rm HF}$.
6. *Minor.* No check printed the change of the Dirac-mass phase between the quadrature rules or the bound on set A.
   **Resolved.** Check TL05 now prints every such change and the largest for set A ($1.7\times10^{-6}$).
7. *Minor.* "With $A_1=A_2=1$" should be "with $\lambda_1=\lambda_2=0$". **Resolved** as proposed.
8. *Minor.* The statement that the Landau normal part stays small holds in the paired vacuum ($A_1(0)=0.975$), not in
   the normal vacuum ($0.880$). **Resolved.** Both values are now given.
9. *Minor.* "More than the whole condensation energy" is barely true in the Landau gauge and false against the CJT value
   of the Feynman gauge. **Resolved.** The section and TL-HF1 now say "comparable to or larger than the condensation
   energy of the full two-loop functional".
10. *Minor.* The reports print E1, Gamma_Z and HF1 where the document writes $V_{\rm ex}$, $V_\zeta$ and $V_{\rm HF}$.
    **Resolved** in Section 15 of the provenance, which gives the mapping.

**Verdict of the reviewer:** revise. All ten findings are resolved as stated above.
