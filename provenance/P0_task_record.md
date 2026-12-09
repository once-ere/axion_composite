---
title: "P0: the task record of PROJECT axion_composite"
subtitle: "What was asked, how the work is organized, and what has been done"
date: "2026-12-09"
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
   solution"). The symmetry breaks once and only once (the author's correction of 2026-12-08, Section 10). Analyze every viable identification of dark matter and dark energy with the new fields; if none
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
9. **Comparison** with seven published papers that the author's list (inputs I18 and I35) describes as
   constructions of the axion as a composite state from neutrino condensation, sterile-neutrino chiral dynamics
   and confining gauge theories (Xue 2022; Barenboim and Quigg 2003; Antusch, Kersten, Lindner and Ratz 2003;
   Chakraborty, Jung and Okui 2022; Cox, Gherghetta and Nguyen 2022; Cox, Gherghetta and Paul 2023; Kim 1985).
   The papers themselves are read in Stage 6, which states what each one contains. Entry 2 does not match its
   reference: Phys. Rev. D 67, 073024 (2003) is G. Barenboim and C. Quigg, "Neutrino observatories can
   characterize cosmic sources and neutrino properties" (arXiv:hep-ph/0301220), a study of the flavour ratios of
   ultrahigh-energy cosmic neutrinos, with no condensate and no axion [R:LIT-BQ2003]. For entry 7, whose full
   text is not freely available, the author placed in the folder the paper of K. S. Babu, K. Choi, J. C. Pati
   and X. Zhang, "An automatic invisible axion in the SUSY preon model", Phys. Lett. B 333 (1994) 364
   (arXiv:hep-ph/9405372, input I36), which discusses Kim's composite axion, to be read in its place
   [R:LIT-BCPZ1994].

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
* Any stage that runs longer than 360 seconds is stopped, recorded, and continued later from a handoff file. This
  was not done for the reviewers of the four rounds of the independent audit of Stages 2 to 4 and of the comparison
  with the seven papers of item 9, each of which ran for 9 to 69 minutes; the breach was found on 2026-12-08 at
  09:49 and reported to the author.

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
folder, the author's prompt files, the reference notes, and the context file of the author. The exclusion file
`.gitignore`, kept in the working folder only, lists them; at the author's request it is not part of the repository
(Section 10). The handoff folder `.git-transfer/` is never committed either. The file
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
| 6 | comparison with the seven papers of item 9 | 9 |
| 7 | the manuscript, appendices, cover letter, submission information | 8 |

The claims ledger, the build gate, the checks in two languages and the independent audit run in every stage.

# 7. State of the stages

State on 2026-12-08. The commits named here are in the public repository of the project.

| stage | state | what exists |
|:--|:--|:--|
| 0 | done | repository layout, exclusions, guide, this record, document builder, claims ledger and build gate |
| 1 | done; revised for Stage 5 and for revisions 6 to 8 of Stage 4 | MASTER provenance of the symbols (registry, collision table, discussion of all 36 inputs) and its provenance; survey programs and their outputs; the dictionary of Lord's paper as computed in Stage 5, and the local symbols of the Stage 5 document |
| 2 | revision 4 done; audit round 4: accepted with revisions; revision 5 (the errors found by the comparison with the seven papers, and the author's correction of Section 10) done; revision 5.1 (the items of Kim's paper: the scale is an input, the operators that break PQ, the gravitational anomaly of every combination with PQ, the stability tied to the assumed contact term; the bare masses of unequal species written $m_{\mho1}$, $m_{\mho2}$) done; revision 6 (the remaining findings of audit round 4: the window of couplings checked in Rust and Python, the conditions of the only unstable pair channel, one meaning of $\Delta$ and of $J$, $M_\zeta$ defined at its first use, the faithful action of the unbroken group, and the assumptions of the condensation and of its stability named in the introduction and the summary) done on 2026-12-08; every finding of audit round 4 answered | the model document (the dark spinor, the group, the potential, the breaking pattern, the zeugon, the composite axion), its provenance, the exact checks of the model algebra in Wolfram, Rust and Python |
| 3 | revision 4 done; audit round 4: accepted with minor revisions; revision 5 (the errors found by the comparison with the seven papers) done; revision 5.1 (the items of Kim's paper: every comparison of energies holds within the CJT functional, whose omitted parts are NOT COMPUTED; the stability tied to the assumed contact term) done; revision 6 (the remaining findings of audit round 4: the completeness of the lists of the pair channels and the window checked in Rust and Python, the values of the bound on the grids, one meaning of $\Delta$, $J$ and $K$, the Fierz rearrangement defined) done on 2026-12-08; every finding of audit round 4 answered; revision 7 (the full two-loop functional, Section 7.3, in Rust, Python and Wolfram) done on 2026-12-09, its independent audit done (ten findings resolved); revision 8 (a vacuum with both a pair condensate and a Dirac mass, Section 7.4, in Rust and Python) done on 2026-12-09, its independent audit done (twelve findings resolved); revision 9 (the limits on four-fermion terms of one species, Section 7.5, in Rust and Python) done on 2026-12-09, its independent audit done (twelve findings resolved); revision 10 (the vacuum in which one chirality pairs, Section 7.6, in Rust and Python) done on 2026-12-09, audited the same day (13 findings, 12 resolved by changes, one answered; provenance section 21) | the condensation document (CJT, HS and KS; the competition of all pair channels; the effective Lagrangians), its provenance, programs in Rust, Python and Wolfram, figures |
| 4 | revision 4 done; audit round 4: not accepted (the stability and relic density of the zeugon, finding A1); revision 5 (the errors found by the comparison with the seven papers: the zeugon is stable, its relic density NOT COMPUTED) done; revision 5.1 (the items of Kim's paper: the operator that the bound of the quality of PQ concerns, the bounds for suppression by the cutoff, the uncertainty of the condensation energy) done; revision 6 (the relic density of the stable zeugon at tree level, checks ZR01 to ZR13 in Rust, Python and Wolfram: with the conversion on the relic quasi-particles the zeugons alone give $\Omega h^2=0.220$ to $0.235$ (ZR07-rs, ZR07-wl), so the quasi-particles alone cannot be the dark matter; quasi-particles and zeugons together give $0.120$ at $M=3.5$ to $7.2$ TeV with the zeugons about two thirds (ZR09-rs, ZR09-wl); the assumption AS-ZEQ removed) done on 2026-12-08, commit 713271a; revision 7 (the remaining findings of audit round 4, among them one sign of the axion phase in the text, the programs, the registry and the ledger) done on 2026-12-08, commit 1bcaade; revision 7.1 (the table of symbols marks the letters that the other documents use for other quantities) done; every finding of audit round 4 answered; revision 8 (the annihilation of the quasi-particles computed at tree level in the effective theory of the condensed phase, $c_{\rm ann}=8.716548$, 12.49 times the estimate used before (ZR15-rs, ZR15-py, ZR15-wl); the width of the odd amplitude mode (ZR14 in the same three languages); the zeugons made by the annihilation added to the Boltzmann equations (ZR07-rs, ZR07-wl, ZR09-wl): the quasi-particles alone give $0.120$ at $M=21$ to $43$ TeV (DM13, DP06, WD06) and leave zeugons with $\Omega_\zeta h^2=6.9$ to $7.1$ (ZR07-rs, ZR07-wl), and quasi-particles and zeugons together give $0.120$ at $M=2.6$ to $5.3$ TeV with the zeugons about 98 per cent (ZR09-rs, ZR09-wl)) done on 2026-12-08, programs in commits ce10cb8, 7838d61 and e252a7e | the dark-matter and dark-energy document, its provenance, the pure-Rust CVODE and IDA solvers and the Wolfram IDA solutions, figures |
| 5 | parts (i) to (iv) of item 7 done, not yet audited; parts (v) and (vi) done 2026-12-09 (docs/stage5b_coupling.md; Rust 13/13, Wolfram 6/6, Python 16/16, Wolfram 17/17), not yet audited | the document "Lord's gauge theory of gravitation, read and understood" (56 pages) and its provenance; five programs in Rust, Python and Wolfram that check every equation of Lord's Section 4 and the equations of his Sections 1, 2, 3 and 5 that the project uses, and the association of his group with the unit bi-quaternions |
| 6 | the comparison document written; its independent audit, round 1, done (2026-12-08, eleven reviewers, each on one part of the text with the claims ledger: 76 findings, 65 confirmed and 11 confirmed in part, none refuted), and every finding resolved | the seven papers and input I36 read, Kim's model also from three published accounts; every possible error of Stages 2 to 5 listed against them and verified (48 items: 38 confirmed, 2 partly confirmed, 8 refuted; Kim's seven items were reviewed twice, and these are the verdicts of the second review, while the first confirmed five of them and refuted two), and the confirmed errors fixed in revisions 5 and 5.1 of Stages 2 to 4; the checks SP01 to SP11 of the comparison in Python and Wolfram (36 of 36 in each); the comparison document and its provenance; the record of the audit, with every finding verbatim and its resolution; the comparison updated to revision 6 of Stage 4 (the two-component result) |
| 7 | not started | |

# 8. Open questions for the author

* Whether the author's own published papers are listed in the bibliography of the manuscript for credit (the
  manuscript derives every result in full in either case). This question is asked once, when the bibliography
  is written.
* The reference of entry 2 of the list of item 9 (answered). Asked on 2026-12-08 whether the author has the right
  citation; the author's answer repeats the entry as given (title "Observational implications of neutrino
  condensation", Phys. Rev. D 67, 073024). An exact-title search of the INSPIRE database finds no paper with that
  title. Stage 6 keeps the entry as the author gives it, records the mismatch, and reads the paper that the
  reference identifies [R:LIT-BQ2003].
* The full text of entry 7, J. E. Kim, Phys. Rev. D 31, 1733 (1985) (answered). Asked on 2026-12-08 whether it may
  be downloaded; the author placed instead the paper of Babu, Choi, Pati and Zhang in the folder (input I36) with
  the instruction to read it in place of Kim's paper [R:LIT-BCPZ1994].
* The description of entry 7 (recorded, not asked). The author's list calls the gauge group of Kim's composite-axion
  model chiral. The three published accounts that Stage 6 read (Kim and Carosi; Dobrescu; Di Luzio, Giannotti, Nardi
  and Visinelli) describe new fermions in the representations $(N,3)+(\bar N,\bar3)+(N,1)+(\bar N,1)$ of
  $\mathrm{SU}(N)\times\mathrm{SU}(3)$, a vector-like content, and the checks of Stage 6 confirm that this content has
  no cubic anomaly [R:LIT-KC2010] [R:LIT-DOB1997] [R:LIT-DGNV2020] [C:SP-KIMANOM]. What is chiral in Kim's model is
  its global symmetry, which rotates the left-handed and the right-handed fields of the four flavours separately
  [R:LIT-DGNV2020]. Stage 6 keeps the entry as the author gives it and records the difference, as for entry 2.

# 9. Lord's 1971 paper: the conventions, the dictionary and the corrected equations

Task item 7 (part iii) asks that the understanding of the paper E. A. Lord, *General relativity from gauge
invariance*, Proc. Camb. Phil. Soc. 69 (1971) 423 to 442, be recorded here: the dictionary of symbols, the
conventions and the corrected equations. They were derived and checked by programs in Stage 5; this section repeats
them in full. Lord's equation numbers are written with a raised dot, (4·14) for his equation 14 of Section 4.

## 9.1 Conventions

* The metric is $\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$ and the Levi-Civita symbol has $\epsilon_{0123}=+1$, in Lord
  and in the project. Space-time indices are $\mu,\nu,\rho,\sigma,\tau,\alpha,\beta$ ($\tau$ stands for Lord's index
  $\lambda$), frame indices $a,\dots,f$, spatial indices $j,k,l$; Dirac-spinor indices are capital letters.
* Lord's Weyl representation is the chiral basis of the project: $\gamma^\mu=\gamma^\mu_{\rm LL}$. Lord's chirality
  matrix is $\gamma^5=-\gamma^{\rm ch}_{\rm LL}=\mathrm{diag}(1_2,-1_2)$, and his charge-conjugation matrix is the
  project's, $C=C_{\rm LL}=i\gamma^2_{\rm LL}\gamma^0_{\rm LL}=\mathrm{diag}(\mathsf E_{\rm LL},-\mathsf E_{\rm LL})$.
* A unit bi-quaternion $\mathbf g$ acts on M31 by $\mathbf x\mapsto\mathbf g\mathbf x\mathbf g^\dagger$ and on Dirac
  spinors by $\mathsf S_{\rm LL}(\mathbf g)=\mathrm{diag}(M_{\tilde{\mathbf g}},M_{\mathbf g})$. Lord's $2\times2$
  Lorentz transformation $L$ is $M_{\tilde{\mathbf g}}$, his $4\times4$ $L$ is $\mathsf S_{\rm LL}(\mathbf g)$, and
  his $2\times2$ change of representation $S$ is $M_{\tilde{\mathbf h}}$ for a unit bi-quaternion $\mathbf h$; his
  local group is the group of fields $\mathbf h(x)$.
* Lord's dual (1·6) is $Q^\star_{\mu\nu}=\tfrac12i\,\epsilon_{\mu\nu\rho\sigma}Q^{\rho\sigma}$; the real dual is $-i$
  times it.
* The spinor connection is $\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\,\omega_{abc}\gamma^{bc}(x)$ with
  $\omega_{abc}=2a_{abc}$ in Lord's components; $D_a\psi=d_a\psi-\Omega^{\rm sp}_a\psi$ on each spinor index and
  $D_av_b=d_av_b-\Xi_{ba}{}^ev_e$ on frame vectors.
* The affine connection $\Gamma^\rho{}_{\mu\nu}$ (Lord's $\Gamma_{\mu\nu}{}^\rho$) has the direction of the derivative
  as its second lower index, $D_\nu v^\rho=\partial_\nu v^\rho+\Gamma^\rho{}_{\mu\nu}v^\mu$; the torsion is
  $\mathbb T_{\mu\nu}{}^\rho=\Gamma^\rho{}_{\mu\nu}-\Gamma^\rho{}_{\nu\mu}$.
* Lord's Ricci tensor contracts the first and the fourth index of his Riemann tensor and is minus that of Landau and
  Lifshitz, $R^{\rm Lo}_{\mu\nu}=-R_{\mu\nu}$, which the project uses. With this, Lord's result (5·24) is
  $R_{\mu\nu}-\tfrac12g_{\mu\nu}R=g_{\rm gr}^2\big(j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}\big)$, Einstein's equation
  when the right-hand side is identified with $\kappa_{\rm E}T_{\mu\nu}$, $\kappa_{\rm E}=8\pi G_{\rm N}$.
* Lord sets the torsion to zero in his Section 5; the identification with Einstein's theory needs this.
* The Hermitian matrices $\sigma^a(x)$ of Lord's Section 4 must form a frame of M31 at each point (a condition his text
  does not state); then the point-dependent Dirac matrices obey the Clifford relation.

## 9.2 The dictionary

The labels Lo, BW, em, gr and LL are part of the names of the symbols of the project.

| project symbol | Lord (1971) | meaning |
|:--|:--|:--|
| $x^\mu$ | $x^\mu$ | coordinates |
| $\eta_{\mu\nu}$, $\epsilon_{\mu\nu\rho\sigma}$ | the same, (1·1), (1·6) | Minkowski metric, signature $(+,-,-,-)$, and Levi-Civita symbol with $\epsilon_{0123}=+1$, in both |
| $\sigma^\mu$, $\bar\sigma^\mu$, $\sigma^{\mu\nu}$ | the same, (1·1), (1·4) | Pauli matrices, their partners, and $\tfrac12(\sigma^\mu\bar\sigma^\nu-\sigma^\nu\bar\sigma^\mu)$ |
| $\mathsf E_{\rm LL}$ | $\epsilon$ ($2\times2$), (1·1) | $i\sigma_2$ |
| $\mathsf L^a{}_b=[\mathsf L_{\rm LL}(\mathbf g)]_{ab}$ | $\Lambda_\mu{}^\nu$, $\Lambda^a{}_b$, (1·8), (4·8) | a Lorentz matrix; Lord's $\Lambda_\nu{}^\mu$ is the entry $[\mathsf L_{\rm LL}(\mathbf g)]_{\mu\nu}$ |
| $\theta_{\mu\nu}$ | $\lambda_{\mu\nu}$, (1·8) | real antisymmetric parameters of an infinitesimal Lorentz transformation |
| $M_{\tilde{\mathbf g}}=M_{\rm LL}(\tilde{\mathbf g})$ | $L$ ($2\times2$), (1·8) | a Lorentz transformation of two-component spinors |
| $\mathsf S_{\rm LL}(\mathbf g)$ | $L$ ($4\times4$), (1·16), (4·10) | the same transformation of Dirac spinors |
| $\gamma^\mu_{\rm LL}$, $\gamma^{\mu\nu}$ | $\gamma^\mu$, $\gamma^{\mu\nu}$, (1·9), (1·15) | Dirac matrices of the chiral basis (Lord's Weyl representation) and the generators $\tfrac12[\gamma^\mu,\gamma^\nu]$ |
| $-\gamma^{\rm ch}_{\rm LL}$ | $\gamma^5$, (1·13) | chirality matrix: Lord's is minus the project's (computed in three languages) |
| $C_{\rm LL}$ | $C=\mathrm{diag}(\epsilon,-\epsilon)$, (1·14) | charge-conjugation matrix: Lord's is the project's $i\gamma^2_{\rm LL}\gamma^0_{\rm LL}$ (computed in three languages) |
| $\mathsf S^{\rm Lo}$ | $S$ ($4\times4$, constant), (1·21) | a change of representation of the Dirac matrices in $\mathrm{SL}(4,\mathbb C)$ |
| $M_{\tilde{\mathbf h}}=M_{\rm LL}(\tilde{\mathbf h})$ | $S$ ($2\times2$), (1·22), (4·1) | a change of representation in $\mathrm{SL}(2,\mathbb C)$, for a unit bi-quaternion $\mathbf h$ |
| $\mathsf S(x)=\mathsf S_{\rm LL}(\mathbf h(x))$ | $S(x)$ ($4\times4$), (4·1) | the local change of representation |
| $\psi^{\rm BW}_{A_1\dots A_{2s}}$ | $\psi_{A_1\dots A_{2s}}$, (1·18) | a Bargmann-Wigner spinor of rank $2s$ |
| $\psi_{\mu\nu}$, $\psi_{\mu\nu\rho\sigma}$ | the same, (2·1), (2·7) | the complex tensors of the massless fields of spin 1 and spin 2 |
| $\sigma^a(x)$, $\bar\sigma^a(x)$, $\gamma^a(x)$ | the same, (4·2) to (4·5) | point-dependent Pauli matrices, partners and Dirac matrices; the $\sigma^a(x)$ must form a frame of M31 at each point |
| $d_a$ | $d_a$, (4·6) | Lord's derivations |
| $\Upsilon_{ab}{}^c$ | $X_{ab}{}^c$, (4·7) | the coefficients of $[d_a,d_b]=\Upsilon_{ab}{}^c d_c$ |
| $\tilde\Upsilon_{\mu\nu}{}^\rho$ | $Y_{\mu\nu}{}^\rho$, (4·39) | the coefficients of $[d_\mu,d_\nu]=\tilde\Upsilon_{\mu\nu}{}^\rho d_\rho$ |
| $\Omega^{\rm sp}_a$ | $\Gamma_a$, (4·13) | the spinor connection (Lord's auxiliary fields) |
| $g_{\rm gr}$ | $g$ (4·15) and $f$ (3·1) | Lord's universal coupling |
| $\omega_{abc}$ | $2a_{abc}$, (4·15) | the components of the spinor connection, $\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\,\omega_{abc}\gamma^{bc}$; Lord prints $\tfrac12g\,a_{abc}\gamma^{bc}$, and his later equations hold with $\omega_{abc}=2a_{abc}$ |
| $\Xi_{ba}{}^e$ | $C_{ba}{}^e$, (4·17) | the frame connection |
| $E_a{}^\mu$, $E^a{}_\mu$, $\det E$ | $h_a^\mu$, $h_\mu^a$, $h$, (4·33), (5·8) | the reference vectors (vierbein), the inverse matrix, its determinant |
| $g_{\mu\nu}$, $g^{\mu\nu}$ | the same, (4·34) | metric of the curved space-time and its inverse |
| $\mathsf G^\mu{}_\nu$ | $G^\mu_\nu$, (4·40) | a linear change of the reference vectors (any invertible real matrix) |
| $\Gamma^\rho{}_{\mu\nu}$ | $\Gamma_{\mu\nu}{}^\rho$, (4·37) | affine connection; $\nu$ is the direction of the derivative in both |
| $\{{}^{\,\rho}_{\mu\nu}\}$ | the same | Christoffel symbol |
| $\mathbb T_{\mu\nu}{}^\rho$ | $T_{\mu\nu}{}^\rho$, (4·44) | torsion |
| $R^{\rm Lo}_{\mu\nu\rho}{}^\sigma$, $R^{\rm Lo}_{\mu\nu}$, $R^{\rm Lo}$ | $R_{\mu\nu\rho}{}^\sigma$, $R_{\mu\nu}$, $R$, (4·46), (5·17) | Lord's Riemann tensor, Ricci tensor and scalar; $R^{\rm Lo}_{\mu\nu}=-R_{\mu\nu}$ |
| $R^\rho{}_{\sigma\mu\nu}$, $R_{\mu\nu}$, $R$ | — | Riemann tensor, Ricci tensor and scalar curvature of Landau and Lifshitz, used by the project |
| $W_{\mu\nu\rho\sigma}$ | $C_{\mu\nu\rho\sigma}$, (5·29) | Weyl tensor |
| $\kappa_{\rm E}$ | $\kappa$ | the coupling of Einstein's equations, $\kappa_{\rm E}=8\pi G_{\rm N}$ |
| $G_{\rm N}$ | — | Newton's constant |
| $T^{\mu\nu}$ | $T_{\mu\nu}$ | energy-momentum tensor (the same object) |
| $e_{\rm em}$, $A^{\rm em}_\mu$, $f^{\rm em}_{\mu\nu}$, $j^{\rm em}_\nu$ | $e$, $A_\mu$, $f_{\mu\nu}$, $j_\nu$, (2·3) to (2·6) | electric charge, potential, field strength and current, in Lord's Sections 1 and 2 |
| $A^{\rm BW}_{\mu\nu\rho\sigma}$, $B^{\rm BW}_{\mu\nu\rho\sigma}$ | $A_{\mu\nu\rho\sigma}$, $B_{\mu\nu\rho\sigma}$, (2·18), (3·10) | the real spin-2 field tensors, without and with a source |
| $A^{\rm BW}_{\mu\rho\sigma}$, $A^{\rm BW}_{\mu\nu}$, $B^{\rm BW}_{\mu\nu\rho}$ | $A_{\mu\rho\sigma}$, $A_{\mu\nu}$, $B_{\mu\nu\rho}$, (2·26), (2·28), (2·35) | the primary, secondary and symmetric potentials of the spin-2 field |
| $j^{\rm BW}_{\nu\rho\sigma}$, $j^{\rm BW}_{\mu\nu}$, $j^{\rm BW}$ | $j_{\nu\rho\sigma}$, $j_{\mu\nu}$, $j$, (3·1), (3·7) | the currents of the spin-2 field |
| $a^{\rm BW}{}_a{}^\rho$, $c^{\rm BW}_{\mu\rho}$ | $a_a{}^\rho$, $C_{\mu\rho}$, (5·3), (5·16) | the change of the reference vectors in the limit of a weak coupling, and its skew part |

## 9.3 The corrected equations

Each row is an equation of Lord that, as printed, does not follow from his own definitions; the third column is the
form that does, in the symbols of the project. Each was found and confirmed by the project's own programs, in two or
three languages, under the claim of the last column. Most corrections concern a sign, an index or a factor, and none
changes Lord's conclusions. Five further points: in (4·24) the equation is right but Lord's reason holds only under
the trace; with (4·40) the law of change holds for every invertible real matrix, so the general linear group
suffices; Lord's potential in (5·10) has the sign opposite to that of (2·6); the Clifford relation needs the frame
condition of Section 9.1; and the first step of (4·26) to (4·28), written by Lord as an implication, is an
equivalence.

| Lord | as printed (Lord's symbols) | as it holds (symbols of the project) | claim |
|:--|:--|:--|:--|
| (2·26) | the potential $A_{\rho\sigma\tau}$ symmetric in $\sigma\tau$ | skew in $\sigma\tau$: $A^{\rm BW}_{\rho\sigma\tau}=-A^{\rm BW}_{\rho\tau\sigma}$ | LORD-S2POT |
| (2·30) | last term with the index $\lambda$ | last term $-A_{[\rho\sigma]\mu}$, with the index $\mu$ | LORD-S2POT |
| (2·36) | $2(\partial_\nu B_{\mu\sigma\rho}-\partial_\mu B_{\nu\sigma\rho})$ | the opposite sign: $2(\partial_\mu B^{\rm BW}_{\nu\sigma\rho}-\partial_\nu B^{\rm BW}_{\mu\sigma\rho})$ | LORD-S2POT |
| (3·19) to (3·21) | without the coupling $f$ | $g_{\rm gr}j^{\rm BW}$ in the place of $j^{\rm BW}$; as printed they hold only for a coupling equal to 1 | LORD-S3 |
| (4·14) | first term with $\Gamma_a$; second term $L\,d_aL^{-1}$, without $(\Lambda^{-1})_a{}^b$ | $\Omega'_a=(\mathsf L^{-1})_a{}^b\big[\mathsf S_{\mathbf g}\Omega^{\rm sp}_b\mathsf S_{\mathbf g}^{-1}+(d_b\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}\big]$ | LORD-S4CONN |
| (4·16) | two factors $\Lambda^{-1}$; coefficient $1/g$; trace with $L\,d_aL^{-1}$ | three factors $\mathsf L^{-1}$; trace term $-\frac1{2g_{\rm gr}}\mathrm{tr}\big[\gamma_{bc}(x)(d'_a\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}\big]$, that is $-\frac1{4g}$ for Lord's $a_{abc}$ | LORD-S4CONN |
| (4·20) | $C_{ba}{}^e=g\,a_{ab}{}^e+\tfrac12\mathrm{tr}[(d_a\gamma_b)\gamma^e]$ | $\Xi_{ba}{}^e=g_{\rm gr}\omega_{ab}{}^e+\tfrac14\mathrm{tr}[(d_a\gamma_b)\gamma^e]$; for Lord's $a_{abc}$, $2g\,a_{ab}{}^e+\tfrac14\mathrm{tr}[\dots]$ | LORD-S4XI |
| (4·21), (4·23) | coefficient $\tfrac12$ of the trace; second term of (4·23) $\tfrac12\mathrm{tr}[\gamma_b{}^eL\,d_aL^{-1}]$ | coefficient $c_{\rm tr}=\tfrac14$; second term $2c_{\rm tr}(\mathsf L^{-1})_a{}^c\,\mathrm{tr}\big[\gamma_b{}^e(d_c\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}\big]$ | LORD-S4XI |
| (4·25) | the four terms with plus signs | minus signs, by (4·17); both forms give $D_e\epsilon_{abcd}=0$, because the four terms add up to 0 | LORD-S4XI |
| (4·31) | $+S\,d_aS^{-1}$ | $+(d_a\mathsf S)\mathsf S^{-1}$ | LORD-S4GAUGE |
| (4·32) | $-\tfrac1g\mathrm{tr}[\gamma_{bc}S\,d_aS^{-1}]$ | $-\tfrac1{2g_{\rm gr}}\mathrm{tr}[\gamma'_{bc}(d_a\mathsf S)\mathsf S^{-1}]$; for Lord's $a_{abc}$ the factor is $-\tfrac1{4g}$ | LORD-S4GAUGE |
| (4·37) | $d_ah_a{}^\rho$ | $d_aE_b{}^\rho$ | LORD-S4AFF |
| (4·38) | $D_av^\mu$ on the left | $D_av^\rho$ | LORD-S4AFF |
| (4·42) | first factor $(G^{-1})^\rho{}_\nu$ | $(\mathsf G^{-1})^\beta{}_\nu$, with the summed index $\beta$ | LORD-S4AFF |
| (4·43) | the middle member, the Christoffel symbol, without condition | the middle member holds only with zero torsion; the right-hand member holds in general | LORD-S4AFF |
| (4·47), (4·48) | the factor $\tfrac12$ | $\tfrac14$: $F_{\mu\nu}=\tfrac14R^{\rm Lo}_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}(x)$ | LORD-S4CURV |
| (4·50) | the torsion without the index $\alpha$ | $D_{(\tau}R^{\rm Lo}_{\mu\nu)\rho}{}^\sigma=-\mathbb T_{(\tau\mu}{}^\alpha R^{\rm Lo}_{\nu)\alpha\rho}{}^\sigma$ | LORD-S4CURV |
| (4·51) | minus signs on both terms of the right side | plus signs: $R^{\rm Lo}_{(\tau\mu\nu)}{}^\sigma=D_{(\tau}\mathbb T_{\mu\nu)}{}^\sigma+\mathbb T_{(\tau\mu}{}^\alpha\mathbb T_{\nu)\alpha}{}^\sigma$ | LORD-S4CURV |
| (5·2) | $C_{bae}=g\,a_{abe}$ | $\Xi_{bae}=g_{\rm gr}\omega_{abe}$; for Lord's $a_{abc}$, $C_{bae}=2g\,a_{abe}$ | LORD-S5GAUGE |
| (5·3) | $h_a{}^\rho=\delta_a{}^\rho+g\,a_a{}^\rho$ | $E_a{}^\rho=\delta_a{}^\rho+\tfrac12g_{\rm gr}a^{\rm BW}{}_a{}^\rho$, the form that gives Lord's (5·4) to (5·6) | LORD-S5LIM |
| (5·7) | first term $a_{b\mu}{}^\rho$ | $g_{\rm gr}\omega_{\mu b}{}^\rho$, whose first index is the direction of the derivative; $2g\,a_{\mu b}{}^\rho$ for Lord's $a_{abc}$ | LORD-S5LIM |
| (5·14) | $\partial_\nu$ in both derivative terms | $\partial_\nu$ in the first and $\partial_\mu$ in the second | LORD-S5POT |
| (5·16) | $A_{\nu\mu\rho}=2a_{\nu\mu\rho}+\partial_\nu C_{\mu\rho}$ | $A^{\rm BW}_{\nu\mu\rho}=-2\omega_{\nu\mu\rho}-\partial_\nu c^{\rm BW}_{\mu\rho}$; for Lord's $a_{abc}$ the first term is $-4a_{\nu\mu\rho}$ | LORD-S5POT |
| (5·21) | third and fourth terms of the bracket $g_{\nu\sigma}j_{\nu\rho}-g_{\nu\sigma}j_{\nu\rho}$, which cancel | $g_{\mu\rho}j^{\rm BW}_{\nu\sigma}-g_{\nu\rho}j^{\rm BW}_{\mu\sigma}+g_{\nu\sigma}j^{\rm BW}_{\mu\rho}-g_{\mu\sigma}j^{\rm BW}_{\nu\rho}$ | LORD-S5EIN |
| (5·26) | last term $D_\rho R_{\mu\sigma}$ | $D^\mu R^{\rm Lo}_{\mu\nu\rho\sigma}=D_\sigma R^{\rm Lo}_{\rho\nu}-D_\rho R^{\rm Lo}_{\sigma\nu}$ | LORD-S5EIN |

# 10. Corrections of the task by the author

**The number of breakings (2026-12-08, 07:55 Pacific time).** In a message of the conversation that the task text
records (inputs I32, I33 and I34), the author had written that the symmetry breaks twice: at the level of the zeugon,
and again at the level of the effective potential of the superfluid. On 2026-12-08 the author wrote at the top of
I34, and repeated in the project chat, that this statement was an error in the task: the symmetry breaks once and
only once. The author asked that the error be corrected wherever it appears, with provenance. This section is that
provenance.

**What was searched.** Every text file of the repository (the documents and their LaTeX sources, the provenance files,
the claims ledger, the programs, the reports and the README), the text of every PDF file of the repository (extracted
with pdftotext), the private handoff file, the private task files I32 to I34 and the private memory of the project
were searched, in upper and lower case, for "breaks twice", "break twice", "twice" near "break", "two breakings",
"second breaking", "second Higgs mechanism", "another Higgs mechanism", "Veff level" and "breaks once"; every hit of
"twice" was read.

**What was found, and what was changed.**

* No document, LaTeX source, PDF, provenance file, ledger entry, program or report of the repository states that the
  symmetry breaks twice; every other use of the word "twice" there is a factor of two. Revision 4 of the model
  document (Stage 2) described one condensate and one breaking pattern, but did not say how many breakings there are.
  Its revision 5 (2026-12-08) states in Sections 1, 6.3 and 9 that the symmetry breaks once and only once (check
  SP-ONEBREAK, entered in the ledger on 2026-12-08 with the checks of the comparison with the seven papers of item 9),
  and that a second, zeugon-neutral condensate, a dynamical Dirac mass,
  would be a second breaking, against which the vacuum of set A is stable within the computations of its
  Section 6.2 (checks MC-STAB and MC-MASSPH); a phase with both condensates is NOT COMPUTED there.
* The private handoff file, which is never committed, repeated the withdrawn rule (one line) and an earlier plan with
  a second Higgs mechanism for further gauge bosons (one line). Both lines now state the correction.
* The private task files I32, I33 and I34, which are never committed, each contain the withdrawn sentence once and,
  once, a quoted earlier reply that describes a second Higgs mechanism for further gauge bosons. The author's words
  are kept; a note in square brackets after each of these six passages states the correction and its date. The
  three files as they were before the notes are kept unchanged in the private folder of the project.
* The private memory of the project did not mention the number of breakings; it now records the correction.
* The model has one gauge boson, the zeugon (check SP04e), and one breaking. A computation of a vacuum with a second,
  zeugon-neutral condensate, considered earlier as a possible second breaking, is no longer a goal of the project;
  the requirement of one breaking makes the stability of the paired vacuum against such a condensate a condition on
  the couplings, which set A meets within the computations named above.
* This record (Sections 2, 7 and 10), the provenance of the model document and the registry of the inputs (Section
  6.2 of the MASTER provenance of the symbols) record the correction.

**The exclusion file (2026-12-08, 13:49 Pacific time).** The author wrote in the project chat that the file
`.gitignore` should not be pushed, and asked for a fix. The file had been committed with the first commit of the
repository (Stage 0) and changed once since; the author's own version of it in the working folder, which differs from
the committed one, was never committed. The commit that adds this paragraph removes the file from the repository with
`git rm --cached .gitignore`, which leaves the author's file in the working folder unchanged, and the local file
`.git/info/exclude` of the working copy, which is never committed, now names it, so that it cannot be staged again by
accident. The earlier commits of the public repository still contain the old version: removing it from them would
rewrite the history of the repository, which the rules of the task allow only on the author's explicit request.
