---
title: "P0: the task record of PROJECT axion_composite"
subtitle: "What was asked, how the work is organized, and what has been done"
date: "2026-12-07"
gate: process
---

# 1. Purpose of this record

This record states the task of PROJECT axion_composite in plain words, the rules under which the work is done,
the decisions taken and why, and the state of each stage. It is updated at the end of every stage. It is a
process record: it contains no physics result; every physics result is stated, with the identifier of the
program check that tests it, in the document where it is derived.

# 2. The task, item by item (summary in the words of this record)

The author's task message has nine items.

1. **The dark spinor.** Define on M31 (flat space-time, three space directions and one time direction) a new
   quantized spinor field with four complex components that are anticommuting operators, with a mass that may be
   zero, with self-interactions. It is not related to any neutrino of the Standard Model. It feels gravity but
   carries no charge of the Standard Model (no electric charge, no weak charges, no colour). It carries new
   charges of new gauge interactions, which must never be confused with electric or magnetic charges or any
   charge of the Standard Model. Construct the axion explicitly as a composite pseudoscalar Nambu-Goldstone
   boson made of a pair of dark spinors (a bilinear condensate), and explain how four-fermion interactions break
   a Peccei-Quinn symmetry $\mathrm U(1)_{\rm PQ}$ spontaneously and generate a mass.
2. **The gauge group.** Choose a gauge group written $\mathrm{cg}\rtimes\mathrm{ncg}$: $\mathrm{cg}$ a compact Lie
   group (which may or may not contain $\mathrm U(1)_{\rm PQ}$), $\mathrm{ncg}$ a non-compact group that contains
   the Poincare group.
3. **The potential and its breaking.** Choose a self-interaction potential $V_{\rm ds}$ of the dark spinor
   (quadratic and quartic terms) that breaks the symmetry spontaneously, into a product that contains SL(2,C)
   (or SU(2,2)), an undetermined group named UNK, and a group $\mathrm U(1)_{\rm custodial}$ that protects the
   mass of a new massive spin-1 gauge boson obtained by a Higgs mechanism. This boson, the **zeugon**, must
   mediate the pairing of two dark spinors and their condensation into the axion field (called "the superfluid
   solution"). Analyze every viable identification of dark matter and dark energy with the new fields; if none
   is viable, change the potential or the group.
4. **Three methods.** Describe the condensation with the effective action for composite operators of
   Cornwall, Jackiw and Tomboulis (CJT), with the Hubbard-Stratonovich transformation (HS), and with the
   Kohn-Sham method of density-functional theory (KS); compute the ground state, the first excited state and
   the gap.
5. **Effective field equation and Lagrangians.** Change the potential (and the parameters of HS and KS) until
   all three methods admit the condensate; then give the effective Lagrangians $L^{\rm CJT}$, $L^{\rm HS}$,
   $L^{\rm KS}$, each split into a kinetic and a potential part, computed in the Wolfram Language, Rust and
   Python, with figures.
6. **Dark matter and dark energy.** Repeat and complete the analysis of item 3.
7. **Lord's gauge theory of gravitation.** Read E. A. Lord, "General relativity from gauge invariance",
   Proc. Camb. Phil. Soc. 69, 423 (1971) (a copyrighted paper: never committed, never copied beyond a short
   phrase); write the supplementary document "Lord's gauge theory of gravitation, read and understood";
   check every equation of Lord's Section 4 with programs; record the dictionary of symbols; derive the
   correspondence between Lord's group of changes of representation of the Dirac matrices and the SL(2,C) of
   this project; write the covariant derivative of the dark spinor with Lord's connection and the gauge fields
   of the rest of the group (called XXX, with $\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\rtimes{\rm XXX}$),
   the field equation in curved space-time, the square of the Dirac operator, the energy-momentum tensors of
   the dark spinor and of its condensate, Einstein's equations with these sources, the spatially flat
   Friedmann-Lemaitre-Robertson-Walker universe and one static example; discuss the predictions, torsion,
   whether gravity contributes to the pairing, and what is classical and what is quantum.
8. **The manuscript.** A Regular Article for Physical Review D, "Toward Quantum Gravity", by Patrick Lee Nash,
   Ph.D., in REVTeX 4.2, with a table of contents, the appendices "Definitions" and "Symbols", worked examples
   of every technical object, generous supplementary documents, figures, a Data Availability statement, a cover
   letter and a file of submission information. Never log in to the APS server and never submit anything.
9. **Comparison** with seven published constructions of composite axions from neutrino or sterile-neutrino
   condensates and from confining gauge theories (Xue 2022; Barenboim and Quigg 2003; Antusch, Kersten, Lindner
   and Ratz 2003; Chakraborty, Jung and Okui 2022; Cox, Gherghetta and Nguyen 2022; Cox, Gherghetta and Paul
   2023; Kim 1985).

# 3. The rules of the work (summary)

* Work in the folder of the project on the author's computer; push to the repository
  `https://github.com/once-ere/axion_composite.git` as soon as an object is completed.
* Use the local Wolfram Language, Rust and Python. Never use a hand-written fixed-step integrator such as the
  fourth-order Runge-Kutta method; time integrations use CVODE or IDA of SUNDIALS (in the Wolfram Language,
  NDSolve with the IDA method; in Rust, the author's pure-Rust translation of SUNDIALS 7.8.0).
* Every document is complete in itself (no reference to another document of the project for a definition, an
  equation or a step) and exists as `.md`, `.tex` and `.pdf`, with a provenance file in the same three formats.
* A MASTER provenance of the symbols resolves every case where the author's input files use one symbol for
  different objects, and fixes one meaning for every symbol of this project.
* No claim without a check: program first, verified output second, sentence third. A claims ledger lists every
  claim as computed (check and commit), cited (reference and page) or assumed (stated as an assumption). A
  build gate fails the build when a claim of a document has no ledger entry. Negative claims ("vanishes",
  "does not act", "is negligible") need a computation in two independent languages. After each document, an
  independent reviewer, who sees only the text and the ledger, looks for statements without a check.
* Any stage that runs longer than 360 seconds is stopped, recorded, and continued later from a handoff file.

The task message also refers to parts of the author's specification of a companion project. Their content, as
used here, is: (B.2) the spinor field is always called "dark spinor", and it receives a new symbol of its own;
(C.4) a previous study found that several equations of Lord's Section 4, as printed, do not follow from Lord's
own definitions, and this project must do its own checks and report its own findings; (D.13) on flat M31 the
SL(2,C) connection is a pure gauge without curvature, gravity needs a curved space-time whose tangent spaces
are identified with M31 by a tetrad, and if the connection is not fixed by the tetrad the spin of the dark
spinors produces torsion, whose elimination gives a four-fermion contact interaction proportional to Newton's
constant, which must be examined as a possible contribution to the pairing; (E.10) a handoff file, never
committed, records the state of every item so that a later session can continue from it alone; (F) the
supplementary documents to write, at least: the search for the internal group, the gauge theory of the dark
spinor, Lord's theory read and understood, the gravitational coupling of the dark spinor, the spin-zero
superfluid of the dark spinors, dark energy and dark matter from it, the graviton and the custodial symmetry,
and a final document "Programs and their reports".

# 4. Environment and tools (recorded on 2026-12-07 at 16:43 Pacific time)

| tool | version |
|:--|:--|
| operating system | macOS on Apple silicon (the author's computer) |
| Rust compiler `rustc` | 1.100.1 |
| Rust package manager `cargo` | 1.100.1 |
| Python | 3.15.2 (standard library only: the computer has no numerical Python packages) |
| Wolfram Language | 15.0.1, run with `wolframscript` 1.14.0 |
| XeTeX (TeX Live) | TeX Live 2026 |

Decisions forced by the environment:

* There is no pandoc on the computer. The project therefore has its own converter from Markdown to LaTeX,
  `code/scripts/md2tex.py` (standard library of Python), and its own build script
  `code/scripts/build_docs.sh`.
* There are no numerical Python packages (no NumPy, no Matplotlib), and no file is downloaded without the
  author's permission. The Python programs are therefore written with the standard library only (they are
  independent checks of the Rust results), and the figures are made with the Wolfram Language.
* The Wolfram kernel runs directly with `wolframscript` in a terminal of the computer; no watcher program is
  needed.

# 5. Exclusions

The author's input files in the working folder are never committed: every PDF at the top of the folder
(published papers, among them Lord's paper, and printouts of e-mails), every Wolfram notebook at the top of the
folder, the author's prompt files, the reference notes, and the context file of the author. The file
`.gitignore` lists them. The handoff folder `.git-transfer/` is never committed either. The file
"NEW HARD RULES" (`.md`, `.tex`, `.pdf`) is committed because the author asked for it to be pushed to the
repository.

# 6. Plan of the stages

| stage | content | items |
|:--|:--|:--|
| 0 | repository, exclusions, guide, this record | |
| 1 | MASTER provenance of the symbols, with its registry and its checks | C6 |
| 2 | the dark spinor, the gauge group, the potential, the breaking pattern, the zeugon | 1, 2, 3 |
| 3 | condensation by CJT, HS and KS; ground state, first excited state, gap; effective Lagrangians | 4, 5 |
| 4 | dark matter and dark energy | 3, 6 |
| 5 | Lord's theory; the gravitational coupling; FLRW and a static example | 7 |
| 6 | comparison with the seven published constructions | 9 |
| 7 | the manuscript, appendices, cover letter, submission information | 8 |

The claims ledger, the build gate, the checks in two languages and the independent audit run in every stage.

# 7. State of the stages

| stage | state | what exists |
|:--|:--|:--|
| 0 | done | repository layout, exclusions, guide, this record, document builder, claims ledger and build gate |
| 1 | done | MASTER provenance of the symbols (registry, collision table, discussion of all 35 inputs) and its provenance; survey programs and their outputs |
| 2 | programs done; document to write | exact checks of the model algebra in Wolfram, Rust and Python |
| 3 | programs done; document to write | CJT, HS and KS condensation in Rust, Python and Wolfram, seven figures; the competition of all pairing channels (spin zero against spin one) is still to be computed |
| 4 to 7 | not started | the pure-Rust CVODE and IDA solvers are wired in and validated for stage 4 |

# 8. Open questions for the author

* Whether the author's own published papers are listed in the bibliography of the manuscript for credit (the
  manuscript derives every result in full in either case). This question is asked once, when the bibliography
  is written.

# 9. Dictionary between the symbols of Lord's 1971 paper and the project

Task item 7 (part iii) asks that this dictionary be recorded here. The paper is E. A. Lord, *General relativity from
gauge invariance*, Proc. Camb. Phil. Soc. 69 (1971) 423. The first column is the symbol of the project, the second
Lord's symbol (with his equation number where it is defined), the third the meaning. Labels in upright type (Lo, BW,
em, gr, sp) are part of the project's names.

| project symbol | Lord (1971) | meaning |
|:--|:--|:--|
| $x^\mu$ | $x^\mu$ | coordinates |
| $\eta_{\mu\nu}$ | $\eta_{\mu\nu}$ | Minkowski metric, signature $(+,-,-,-)$ in both |
| $\sigma^\mu$, $\bar\sigma^\mu$ | $\sigma^\mu$, $\bar\sigma^\mu$ | Pauli matrices and partners (the same matrices) |
| $\mathsf E_{\rm LL}$ | $\epsilon$ ($2\times2$) | $i\sigma_2$ |
| $\mathsf L$ | $\Lambda_\mu{}^\nu$ | a Lorentz matrix |
| $\mathbf g\in\mathrm{SL}(2,\mathbb C)$ | $L$ | a spin transformation |
| $\gamma^\mu_{\rm LL}$ | $\gamma^\mu$ (Weyl representation) | Dirac matrices; the same block form |
| $-\gamma^{\rm ch}_{\rm LL}$ | $\gamma^5$ | chirality matrix (Lord's sign convention is the opposite one; to be verified by a program in the Lord document) |
| $C^{\rm Lo}$ | $C=\mathrm{diag}(\epsilon,-\epsilon)$ | Lord's charge-conjugation matrix (its relation to $C_{\rm LL}$ is computed in the Lord document) |
| $\gamma^{\mu\nu}$ | $\gamma^{\mu\nu}$ | $\tfrac12[\gamma^\mu,\gamma^\nu]$ |
| $\mathsf S(x)$ | $S(x)$ | a space-time dependent element of $\mathrm{SL}(2,\mathbb C)$ in its $4\times4$ form (Lord's 4.1) |
| $\sigma^a(x)$ | $\sigma^a(x)$ | space-time dependent Hermitian $2\times2$ matrices (Lord's 4.2) |
| $\gamma^a(x)$ | $\gamma^a(x)$ | the corresponding Dirac matrices (Lord's 4.5) |
| $d_a$ | $d_a$ | Lord's derivations (4.6) |
| $\Upsilon_{ab}{}^c$ | $X_{ab}{}^c$ | the commutator coefficients, $[d_a,d_b]=\Upsilon_{ab}{}^c d_c$ (4.7) |
| $\tilde\Upsilon_{\mu\nu}{}^\rho$ | $Y_{\mu\nu}{}^\rho$ | the coefficients of $[d_\mu,d_\nu]$ (4.39) |
| $\Omega^{\rm sp}_a$ | $\Gamma_a$ | the spinor connection (Lord's auxiliary fields, 4.13) |
| $g_{\rm gr}$ | $g$ (and $f$ of Section 3) | Lord's universal coupling of the auxiliary fields |
| $\omega_{abc}$ | $a_{abc}$ | the components of the spinor connection, $\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\,\omega_{abc}\gamma^{bc}$ (4.15) |
| $\Xi_{ba}{}^e$ | $C_{ba}{}^e$ | the connection acting on frame vectors (4.17 to 4.20) |
| $E_a{}^\mu$, $E^a{}_\mu$ | $h_a^\mu$ | vierbein (tetrad) and its inverse (4.33) |
| $\det E$ | $h$ | determinant of the vierbein |
| $g_{\mu\nu}$, $g^{\mu\nu}$ | $g_{\mu\nu}$, $g^{\mu\nu}$ | metric of curved space-time (4.34) |
| $\Gamma^\rho{}_{\mu\nu}$ | $\Gamma_{\mu\nu}{}^\rho$ | affine connection (4.37) |
| $\{{}^{\,\rho}_{\mu\nu}\}$ | $\{{}^{\,\rho}_{\mu\nu}\}$ | Christoffel symbol |
| $\mathbb T_{\mu\nu}{}^\rho$ | $T_{\mu\nu}{}^\rho$ | torsion (4.44) |
| $R_{\mu\nu\rho}{}^\sigma$, $R_{\mu\nu}$, $R$ | the same | Riemann tensor, Ricci tensor, scalar curvature (4.45 to 4.48) |
| $W_{\mu\nu\rho\sigma}$ | $C_{\mu\nu\rho\sigma}$ | Weyl tensor (5.29) |
| $\mathsf G^\mu{}_\nu$ | $G^\mu_\nu$ | a general coordinate (linear) transformation (4.40) |
| $\kappa_{\rm E}$ | $\kappa$ | the coupling of Einstein's equations, $\kappa_{\rm E}=8\pi G_{\rm N}$ |
| $G_{\rm N}$ | — | Newton's constant |
| $T^{\mu\nu}$ | $T_{\mu\nu}$ | energy-momentum tensor (the same object) |
| $\psi^{\rm BW}_{A_1\dots A_{2s}}$ | $\psi_{A_1\dots A_{2s}}$ | a Bargmann-Wigner spinor of rank $2s$ |
| $A^{\rm BW}_{\mu\nu\rho\sigma}$, $B^{\rm BW}_{\mu\nu\rho\sigma}$, $A^{\rm BW}_{\mu\nu}$, $B^{\rm BW}_{\mu\nu\rho}$ | $A_{\mu\nu\rho\sigma}$, $B_{\mu\nu\rho\sigma}$, $A_{\mu\nu}$, $B_{\mu\nu\rho}$ | Lord's spin-2 field tensors and potentials (Sections 2, 3, 5) |
| $a^{\rm BW}{}_a{}^\rho$ | $a_a{}^\rho$ | Lord's change of the reference vectors (5.3) |
| $j^{\rm BW}_{\nu\rho\sigma}$, $j^{\rm BW}_{\mu\nu}$ | $j_{\nu\rho\sigma}$, $j_{\mu\nu}$ | Lord's spin-2 currents (Section 3) |
| $e_{\rm em}$, $A^{\rm em}_\mu$, $f^{\rm em}_{\mu\nu}$ | $e$, $A_\mu$, $f_{\mu\nu}$ | Lord's electromagnetic charge, potential, field strength (Sections 1, 2) |
| $\mathsf S^{\rm Lo}$ | $S$ in (1.21) | a constant element of $\mathrm{SL}(4,\mathbb C)$ (a change of representation of the Dirac matrices) |
