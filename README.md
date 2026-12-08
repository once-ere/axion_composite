---
title: "PROJECT axion_composite"
subtitle: "The axion as a composite of the dark spinor: guide to the repository"
date: "2026-12-08"
gate: process
---

# 1. What this project is

This project studies one hypothesis and its consequences: that a new fermion field, the **dark spinor**, which
lives on the flat space-time M31 (three space directions and one time direction, with the Minkowski metric
$\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$), forms pairs, and that the pairs condense into a uniform state of
lowest energy whose phase is a light pseudoscalar particle, an **axion**. The words used in this paragraph are
defined below in Section 3, so that this guide can be read alone.

The work is organized in stages. Each stage produces programs (in Rust, Python and the Wolfram Language), the
reports that the programs print, figures, and documents. Every document exists in three versions: Markdown
(`.md`, the source), LaTeX (`.tex`, generated from the source) and PDF (`.pdf`, compiled from the LaTeX). Every
physics statement in a document carries the identifier of the program check that tests it, and the claims
ledger lists every such statement (Section 4).

# 2. The folders

| folder | content |
|:--|:--|
| `docs/` | the supplementary documents, each complete in itself |
| `provenance/` | the task record, the MASTER provenance of the symbols, and the provenance of each document |
| `audit/` | the records of the independent audits: how each audit was made, the findings of the reviewers in their own words, and how each finding was resolved |
| `ledger/` | the claims ledger `claims.csv`: one row per claim, with its identifier, its status (computed, cited or assumed), the statement, the checks and the programs that test it, and, for a cited claim, the reference and the page, for an assumption, where the documents state it |
| `code/rust/` | the Rust programs (the main calculations) |
| `code/python/` | the Python programs (independent checks of the Rust results) |
| `code/wolfram/` | the Wolfram Language programs (exact checks and figures) |
| `code/scripts/` | the tools that build the documents and run the build gate |
| `vendor/` | the pure-Rust translation of the SUNDIALS solvers (CVODE, IDA and others), used for every time integration |
| `reports/` | the text reports of the programs; every check prints a line `CHECK <id> PASS` or `CHECK <id> FAIL` |
| `figures/` | the figures, each made by a program of the repository |
| `data/` | data files written by the programs |
| `paper/` | the manuscript for Physical Review D, the cover letter and the submission information |

The input files of the author (papers, notebooks, private notes) stay in the working folder and are never
committed. The list of these files is kept in the working folder only: at the author's request, the exclusion file
`.gitignore` is not part of the repository.

# 3. Words used in this guide

* **Spinor field.** A field whose value at each point of space-time is a column of four components that change,
  under a change of the observer's frame (a Lorentz transformation), by the spinor matrices of the group
  SL(2,C). A *quantized* spinor field has components that are operators which anticommute (Grassmann-valued
  operators); its particles obey the exclusion principle of Pauli (Fermi-Dirac statistics).
* **Dark spinor.** The new spinor field of this project. It carries none of the charges of the Standard Model of
  particle physics (no electric charge, no weak isospin or hypercharge, no colour) and it is not a neutrino.
  It feels gravity and the new forces defined in the documents of this project.
* **Condensate.** A state of lowest energy in which pairs of particles occupy one and the same quantum state, so
  that the average of a pair operator over the state is not zero.
* **Axion.** A light particle of spin zero and negative parity (a pseudoscalar) that is the oscillation of the
  phase of a condensate which breaks a symmetry called the Peccei-Quinn symmetry.
* **Check.** A named test in a program, printed as `CHECK <id> PASS` or `CHECK <id> FAIL`.

# 4. How to build and run

Requirements: Rust (`cargo`), Python 3 (standard library only), the Wolfram Language (`wolframscript`), and
XeLaTeX from TeX Live.

```
bash code/scripts/build_docs.sh                # build every document (runs the claims gate first)
python3 code/scripts/claims_gate.py --ledger   # check the claims ledger alone
```

The commands that run each program are given in the provenance file of the document that uses it.
