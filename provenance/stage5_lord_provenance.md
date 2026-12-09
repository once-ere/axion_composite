---
title: "Provenance of the Stage 5 document (Lord's gauge theory of gravitation, read and understood)"
subtitle: "How the document on E. A. Lord's derivation of Einstein's theory from the local group of changes of representation of the Dirac matrices was made"
date: "2026-12-08"
gate: process
---

# 1. What this provenance covers

This file records how the document *Lord's gauge theory of gravitation, read and understood* (files
`docs/stage5_lord.md`, `.tex`, `.pdf`) was produced: the request it answers, the paper it studies, the programs whose
checks it cites, the commands, the order of the work, the decisions, the problems met and the limits. Every physics
statement of the document carries a tag; every computed tag names a claim of the claims ledger `ledger/claims.csv`,
and every check named by such a claim is marked PASS in a report in `reports/`. The build gate
`code/scripts/claims_gate.py` enforces this.

# 2. The request

Task item 7 asks for a study of the paper E. A. Lord, "General relativity from gauge invariance", Proceedings of the
Cambridge Philosophical Society 69, 423 to 442 (1971). This document answers its first four parts:

* (i) read the whole paper and write the supplementary document "Lord's gauge theory of gravitation, read and
  understood" in Markdown, LaTeX and PDF, with every equation that is used re-derived in the symbols of the project,
  step by step, and Lord's own equation number beside it, so that a student can follow it without the paper;
* (ii) check every equation of Lord's Section 4 against his own definitions with programs, and report the project's
  own findings (the task forbids copying the findings of an earlier study);
* (iii) record the dictionary of symbols, the conventions and the corrected equations;
* (iv) derive, object by object, the dictionary between Lord's local group of changes of representation of the Dirac
  matrices and the $\mathrm{SL}(2,\mathbb C)$ of the gauge group of the project (the unit bi-quaternions acting on
  M31 and on the spinors of the super-loop), and prove that the two groups and their actions agree.

Parts (v) and (vi) of item 7 (the coupling of the dark spinor to Lord's connection, its field equations and
energy-momentum tensor in a curved space-time, the cosmological and static examples, the role of torsion for the dark
spinor and the question whether gravity contributes to the pairing) are not part of this document.

**The paper.** The paper is one of the author's input files, a scanned copy of 20 pages, file
`General relativity from gauge invariance.pdf` at the top of the working folder, of 1092133 bytes, with the SHA-256
fingerprint beginning `c928b11e5721bb37`. It is copyrighted: it is never committed, and the document quotes at most a
short phrase of it. It was read in full, page by page, from the page images.

# 3. Programs, commands and reports

All commands are run from the top folder of the project. Three languages are used, and the programs share no code:
they build their random fields in different ways, with different seeds, and the Wolfram programs use exact arithmetic.
A field is stored by its Taylor series at the point $x=0$, truncated at a total degree ("jet"), so that products,
inverses and derivatives are exact up to rounding. An equation that, as printed, does not follow from Lord's
definitions is tested by a check that asserts both that the corrected form holds to rounding and that the printed
form fails; such a check passes when the finding is confirmed.

* `code/rust/lord/src/main.rs` (Rust, jets of total degree 4): the relations of Lord's Section 1 that the document uses
  (checks LD1.02 to LD1.23), the statements of his Section 2 on the free fields of spin 1 and spin 2 (LD2.01, LD2.02,
  LD2.04, LD2.07, LD2.17, LD2.22), every equation of his Section 4 (LD4.01 to LD4.49, among them LD4.27 and LD4.29 for
  the curved field equations (4·26) to (4·29)), and the association of Lord's group with the unit bi-quaternions (LA01
  to LA07). Command: `cargo run --release --manifest-path code/rust/Cargo.toml -p lord`. Output:
  `reports/lord_rust.txt` (69 checks PASS). Run time 0.1 seconds.
* `code/python/lord_check.py` (Python, standard library only, jets of total degree 3, another construction of the
  local changes of representation and another seed): the same relations of Sections 1, 2 and 4, with further checks of
  the equivalences of Section 2 by the ranks of the linear systems, of (4·50) and (4·51) printed and corrected, and of
  the association, among them LA08 (Lord's spinor connection as a field of pure bi-quaternions, and its law of change)
  and LA09 (the identification of each tangent space with M31 by the reference vectors). Command:
  `python3 code/python/lord_check.py`. Output: `reports/lord_python.txt` (71 checks PASS). Run time 1.4 seconds.
* `code/wolfram/lord_check.wl` (Wolfram Language, exact arithmetic): every finding on Lord's Sections 1 and 4 again,
  with polynomial fields of Gaussian-rational coefficients, symbolic derivatives and evaluation at a rational point;
  the association (LA01 to LA09) and the algebraic statements as identities in symbols. Command:
  `wolframscript -file code/wolfram/lord_check.wl`. Output: `reports/lord_wolfram.txt` (34 checks PASS). Run time 2.3
  seconds.
* `code/python/lord_s5_check.py` (Python, jets of total degree 4; limits of a weak coupling by a complex step): the
  potentials of the free spin-2 field (Lord's (2·26) to (2·37)), its interaction (Section 3), the special gauge, the
  limit of a weak coupling, the potentials from the connection, the cyclic derivative and the curl with and without
  torsion ((5·9), (5·10)), Einstein's equations and the Weyl tensor (Section 5). Command:
  `python3 code/python/lord_s5_check.py`. Output: `reports/lord_s5_python.txt` (22 checks PASS). Run time 1.9 seconds.
* `code/wolfram/lord_s5_check.wl` (Wolfram Language, exact arithmetic and symbols): the same statements of Sections 2,
  3 and 5, with the coupling as a symbol for the limits. Command: `wolframscript -file code/wolfram/lord_s5_check.wl`.
  Output: `reports/lord_s5_wolfram.txt` (22 checks PASS). Run time 6.2 seconds.
* `code/scripts/build_docs.sh` (Bash, Python, XeLaTeX): gate and build. Command:
  `bash code/scripts/build_docs.sh docs/stage5_lord.md`.

Versions: Python 3.15.2; rustc 1.100.1; WolframScript 1.14.0 with Wolfram Language 15.0.1 (Mac OS X, ARM, 64 bit);
XeTeX of TeX Live 2026. No stage came near the limit of 360 seconds.

The claims of the document are the computed claims LORD-S1ALG, LORD-S1GEN, LORD-S2BW, LORD-S2POT, LORD-S3,
LORD-S4FRAME, LORD-S4LOR, LORD-S4CONN, LORD-S4XI, LORD-S4FIELD, LORD-S4GAUGE, LORD-S4AFF, LORD-S4CURV, LORD-S5GAUGE,
LORD-S5LIM, LORD-S5CYC, LORD-S5POT, LORD-S5EIN, LORD-SIGN and LORD-ASSOC-GRP, -SIG, -CHI, -SPIN, -CONN, -TETRAD, each
checked in two or three languages, and the cited claim LORD-PAPER for what Lord states. The document makes no
assumption of its own.

# 4. Order of the work

The programs were written and run before the document; the document was written from their reports.

1. The paper was read in full, and a first list of candidate misprints was made by hand, to be tested by programs
   before any was reported.
2. Rust (commit 01a802e): every equation of Section 4, the relations of Section 1 that it uses, and the association
   (61 checks at that time).
3. Python (commit 96b9a94): an independent re-derivation of the same relations with different numerical choices, and
   the equivalences of Section 2 (67 checks at that time). Every finding of the Rust program was confirmed.
4. Wolfram Language (commit bcbd350): the findings in exact arithmetic (32 checks at that time).
5. Sections 2, 3 and 5 in Python and in the Wolfram Language (commit 6565116, 19 checks each at that time); the cyclic
   identity (3·15) (commit 6ced424); the bracket of (5·21) as printed (commit e7b1d92); the connection as a field of
   pure bi-quaternions and the identification of the tangent spaces (LA08, LA09; commit 4b16fdc). The claims ledger
   received the LORD claims.
6. The document was written, gated and built (commit 9bef88b): 56 pages, gate without problems, no overfull line.
7. Completion of the checks. The first version of the document listed as not computed the curved field equations
   (4·26) to (4·29) and the identity (5·9), and named LORD-S2BW as checked in Python only. New checks were then
   written: LD4.27 and LD4.29 in Python and in Rust test, at a point of a random configuration with the
   point-dependent Dirac matrices and the auxiliary fields, every step from the Bargmann-Wigner equations with the new
   derivative to Lord's tensor equations, by residuals and by the ranks of the linear systems (claim LORD-S4FIELD);
   LD5.09 in Python and in the Wolfram Language tests the cyclic derivative of a skew tensor and the curl of a
   covector for an arbitrary connection, with and without torsion (claim LORD-S5CYC); the statements of Section 2
   received a second language (Rust, LD2.01 to LD2.22). Section 5.6 of the document was then rewritten with the
   derivation in five steps, the sections that cite these results were updated, the list of results not computed
   was shortened, and the table of Section 9 records the languages of every claim. Gate: 156 ledger entries, 449
   checks PASS, 0 problems; build: 56 pages, no overfull line.

# 5. Decisions

* **What is checked.** Every equation of Lord's Section 4, as the task asks, and every equation of Sections 1, 2, 3
  and 5 that the document uses. The checks are the project's own; no published list of corrections was used.
* **The normalization of the spinor connection.** Lord prints $\Gamma_a=\tfrac12g\,a_{abc}\gamma^{bc}$ in (4·15), but
  several of his later equations hold only for $\tfrac14g\,a_{abc}\gamma^{bc}$. The project writes
  $\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\,\omega_{abc}\gamma^{bc}$, so that $\omega_{abc}=2a_{abc}$, and the table of
  corrected equations gives each correction for both normalizations.
* **Symbols.** Each of Lord's objects receives one symbol of the project. Where Lord's letter has another meaning in
  the project, the symbol carries a label: Lo for his curvature (his Ricci tensor is the negative of that of Landau and
  Lifshitz, which the project uses), BW for the fields of spin 2, em for electromagnetism, gr for his coupling.
  The registry of symbols of the project records the dictionary and the short forms of this document.
* **Dirac matrices.** The document works in Lord's Weyl representation, which is the chiral basis of the project. His
  chirality matrix is minus the project's, and his charge-conjugation matrix is the project's; the programs confirm
  both in three languages.
* **Torsion.** The document follows Lord, who sets the torsion to zero in his Section 5, and explains in its Section
  8.3 what depends on that choice. The choice of the connection for the dark spinor is not made here.
* **The association.** The agreement of Lord's group with the unit bi-quaternions is proved in the text, step by
  step, and confirmed by the programs in three languages; the tangent space at each point of the curved space-time is
  identified with M31 by the reference vectors (Lord's vierbein), and the identification is shown to change correctly
  under the changes of representation and the rotations of the reference vectors.

# 6. Problems met

* **Symbol collisions in the draft.** A general antisymmetric tensor was first written $f$ and $X_{\mu\nu}$, letters
  of the electromagnetic field and of a general matrix; it is now $Q_{\mu\nu}$. The components of the curvature of the
  spinor connection, first $f_{\mu\nu\alpha\beta}$, are now $F_{\mu\nu\alpha\beta}$. The entries of a $2\times2$
  matrix, first $p,q,r,s$, letters of momenta and of indices, are now $X_{11},\dots,X_{22}$. The constant components
  of a translation, first $c^\mu$, are now $\Delta^\mu$. A bare $M$ is now $M_{\tilde{\mathbf g}}$. Lord's parameters
  $\lambda_{\mu\nu}$ of an infinitesimal Lorentz transformation are now $\theta_{\mu\nu}$, because the project never
  uses $\lambda$ as an index name. A row of the dictionary for $\psi_{\mu\nu}$ was corrected.
* **Lord's special linear group of the reference vectors.** A draft placed it after (4·41); Lord names it with
  (4·40). The document now says so, and adds that the law of change holds for every invertible real matrix.
* **Electromagnetism in Lord's paper.** A draft said that Lord's construction has no internal symmetry. Lord uses
  electromagnetism, with its phase symmetry, as the model of his construction; the sentence was rewritten.
* **Equation (4·25).** Its printed and its corrected forms both give $D_e\epsilon_{abcd}=0$, because the four terms add
  up to the same total; the table of corrections says so.
* **Overfull lines.** The long displays (2·8) and (4·30) were split into two lines.
* **The new checks in Python.** The first insertion of LD4.27 and LD4.29 reused names of variables of later checks
  (the program stopped with an index error) and drew its random numbers from the generator shared with later checks,
  which changed their data. The new checks now use their own names and their own random generator; after that change
  only the new lines of the report differ from the earlier report.
* **Bold and italic text around mathematics.** While the pages of the rebuilt document were inspected, a heading of
  the form "bold text that begins with a symbol" was found printed with its asterisks. The project's converter from
  Markdown to LaTeX, `code/scripts/md2tex.py`, translated strong emphasis and emphasis only inside pieces of text
  between two pieces of mathematics, so markup that enclosed mathematics was left as it stood; quotation marks around
  mathematics had the same fault. The converter now replaces each piece of mathematics or code by a placeholder,
  translates the markup of the whole line, and puts the pieces back. The LaTeX output of every document was produced
  with the old and the new converter and compared: six documents changed (this one, the condensation document, the
  dark-matter and dark-energy document and its provenance, the registry of symbols and its provenance), and every
  change is a piece of markup now translated; the other documents are unchanged byte for byte. The six were rebuilt;
  their Markdown sources did not change.

# 7. Limits

* Four items of the document are stated without a check by a program, and the document marks them NOT COMPUTED:
  Lord's argument (1·24) to (1·26) on minimal coupling; his closing remarks (the invariance under rotations of the
  vierbein with point-dependent Lorentz matrices, and his account of Sciama's results); his remark after (5·18) on a
  massless field of spin one half; and the discussion of Sections 8.3 and 8.4 of the document, which reasons from the
  computed results.
* The floating-point checks test each identity on random fields at one point; the Wolfram checks test the findings in
  exact arithmetic, and the algebraic statements and the association as identities in symbols.
* The document has not yet been audited by an independent reviewer.

# Independent audit (2026-12-09)

[Def] An independent reviewer, working read-only on the document, the ledger rows LORD-*, the five reports and the
programs, re-derived the theorems and the corrected equations and found them consistent, and matched every number of
the document to the reports. It reported ten findings; how each was handled:

1. Two sentences said that a wrong variant of a check fails (the order of factors in Theorem 7.2(e), the matrix in
   place of k in Theorem 7.3); no program runs those variants. The two sentences were deleted.
2. The ledger row LORD-S4CURV said (4.50) holds as printed; it now says it holds with the summed index alpha on the
   torsion, which the print lacks, as the document and the Rust report state.
3. Section 4 claimed all three languages for every equation, and Section 5 claimed a check for every equation; both now
   say what is checked (at least two languages, Section 9 lists which; equations cited and not checked are named).
4. The factor by which the printed (3.19) and (3.20) fail was corrected, and the document now says that only the
   corrected (3.21) is checked.
5. The degree of the jets is now given per program.
6. Appendix B now lists the local symbols $a_{\sigma\tau}$, $a_\nu$, $c_{ab}{}^e$, $M$, $M_a{}^f$ and $\xi^\mu$ with the meaning
   they have where they occur, and gives Section 7.5 for $\mathbf k$. The spinor-index letters C, D, E are still shared
   with the matrix $C$ and the derivative $D_a$; Appendix B now lists them as indices and states that as indices they
   never stand for those symbols.
7. The group cg of the project now cites docs/stage2_model.md, Section 4; "the author defines" now reads "the project's
   author defines"; the rotation of isospin is defined where it is used.
8. The argument that the phases of cg lie outside Lord's group now uses the form of his matrices.
9. The step of the Kemmer equivalence that needs a nonzero mass was added.
10. The Wolfram check of Theorem 7.3(a) is now described as covering only part of (a); the remaining label mismatches
    were aligned (Section 9 gives LORD-S5EIN as (5·21) to (5·30), as the ledger does).
