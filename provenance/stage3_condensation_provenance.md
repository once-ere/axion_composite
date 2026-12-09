---
title: "Provenance of the Stage 3 document (condensation)"
subtitle: "How the document on the CJT, Hubbard-Stratonovich and Kohn-Sham condensation of the dark spinors was made"
date: "2026-12-08"
gate: process
---

# 1. What this provenance covers

This file records how the document *Condensation of the dark spinors: CJT, Hubbard-Stratonovich and Kohn-Sham*
(files `docs/stage3_condensation.md`, `.tex`, `.pdf`) was produced: the request it answers, the programs whose checks
it cites, the commands, the order of the work, the decisions and the limits. Every physics statement of the document
carries a tag; every computed tag names a claim of the claims ledger `ledger/claims.csv`, and every check named by
such a claim is marked PASS in a report in `reports/`. The build gate `code/scripts/claims_gate.py` enforces this.

# 2. The request

Task items 3 (the zeugon must mediate the pairing into the spin-zero singlet), 4 (for each of the CJT, HS and KS
methods: the ground state, the first excited state and the gap) and 5 (effective field equations; adjust recursively
until all three methods admit the superfluid; the Lagrangians of the three methods, each split into a kinetic and a
potential part; computation in Wolfram, pure Rust and Python, with graphs).

# 3. Programs, commands and reports

All commands are run from the top folder of the project.

* `code/rust/condensate/src/main.rs` (Rust): the CJT, HS and KS solvers, the self-consistent zeugon mass, the
  recursion, the Bogoliubov-de Gennes spectra and the axion mass.
  Command: `cargo run --release --manifest-path code/rust/Cargo.toml -p condensate`.
  Output: `reports/condensate_rust.txt` and the tables in `data/condensate/`.
* `code/python/condensate_check.py` (Python): an independent solution (Newton's method for CJT, bisection and secant
  for the zeugon mass) and comparison with Rust on a common grid.
  Command: `python3 code/python/condensate_check.py`. Output: `reports/condensate_python.txt`.
* `code/wolfram/condensate.wl` (Wolfram Language): exact checks of the loop integrals, critical lines, amplitude mode,
  Pagels-Stokar formula, stationarity of the CJT functional, equality of KS and HS, and the figures of
  `figures/condensate/`. Command: `wolframscript -file code/wolfram/condensate.wl`.
  Output: `reports/condensate_wolfram.txt`.
* `code/wolfram/eft_equations.wl` (Wolfram Language, new for this document): the Euler-Lagrange equations of the
  effective Lagrangians, the Proca form of the zeugon equation and the Higgs mass, the polar decomposition and the
  masses of the amplitude mode and of the axion (checks EF01 to EF05).
  Command: `wolframscript -file code/wolfram/eft_equations.wl`. Output: `reports/eft_equations_wolfram.txt`.
* `code/rust/condensate/src/bin/channels.rs` (Rust), `code/python/channels_check.py` (Python) and
  `code/wolfram/channels.wl` (Wolfram Language): the competition of pair channels.
  Commands: `cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin channels`,
  `python3 code/python/channels_check.py`, `wolframscript -file code/wolfram/channels.wl`.
  Outputs: `reports/channels_rust.txt`, `reports/channels_python.txt`, `reports/channels_wolfram.txt` and
  `figures/channels/fig_channel_ranking.pdf`.
* `code/scripts/build_docs.sh` (Bash, Python, XeLaTeX): gate and build.
  Command: `bash code/scripts/build_docs.sh docs/stage3_condensation.md`.

Versions: Python 3.15.2; rustc 1.100.1; WolframScript 1.14.0 with Wolfram Language 15.0.1 (Mac OS X, ARM, 64 bit);
XeTeX of TeX Live 2026. The Rust condensate program takes about 28 seconds and the Python channel check about two and
a half minutes. No program came near the limit of 360 seconds that rule A5 of the task sets for every agent and every stage. The
reviewers of the four rounds of the independent audit did not keep to it: they ran for about 9, 13, 69 and 65
minutes, and none was stopped, recorded and continued from a handoff file as the rule requires, nor was the author
told at the time. The breach was found on 2026-12-08 at 09:49 and reported to the author.

# 4. Order of the work

The programs were written and run before the document. Two items were added while the document was written:

* The effective field equations (task item 5) had not been derived by any program. The Wolfram program
  `eft_equations.wl` was written and run (five checks PASS) before the sentences of Section 6.4 were written; the
  ledger entry CS-EFT records it.
* The gauge dependence of set Z (the channel program finds the scalar channel unstable in Feynman gauge and stable in
  Landau gauge at $\lambda=0.3$) was already in the channel report; a ledger entry CH-GAUGE was added so that the
  document can state it.

Two numbers of the first draft were corrected after comparison with the report before the build: the spread of the
three gaps of set A (twenty-five per cent, not twenty) and the ratio of the CJT gaps of sets A and Z (about sixty-five,
not seventy).

# 5. Decisions

* **The KS method.** The task names a Kohn-Sham method without specifying it. The document uses the exact-exchange
  Kohn-Sham construction: a reference system of free quasi-particles in a constant pairing potential, with the CJT
  functional evaluated on its propagator. With a constant coupling it has the same stationary point as HS (check
  CW11); it differs from HS through the gap dependence of the projected zeugon coupling.
* **The zeugon in HS and KS.** The HS identity is exact only for a contact interaction; the zeugon is included by
  projecting its exchange onto constant gaps (the weighted average of the propagator). The naive alternative, a
  contact interaction with the self-consistent zeugon mass, has no gap solution (check CS06 and its partners), and the
  document says so.
* **The recursion.** The task asks for a recursive adjustment until all three methods admit the superfluid. The
  recursion fixes $\lambda=0.3$, starts from the pure zeugon and raises the contact coupling in steps of $0.05$ until
  all three gaps exceed one per cent of the cutoff; it ends at set R.
* **The first excited state.** In a relativistic superfluid there are several sectors; the document lists the lightest
  state of each (quasi-particle, axion, zeugon, amplitude mode) and says which is the lightest overall.
* **Units.** All numbers are in units of the cutoff, because the physical scale of the dark sector is fixed only in
  the later stage on dark matter and dark energy.

# 6. Limits

* The pole mass of the CJT quasi-particle, the CJT amplitude mode, the effect of the gap dependence of the projected coupling on the HS amplitude mode, the
  vertex corrections to the axion mass, corrections beyond the ladder, pair channels with $J\ge3$, the physical value
  of the cutoff and the coupling to gravity are NOT COMPUTED, and the document says so.
* The kinetic coefficient of the modulus of the pair field is an assumption at leading order (ledger entry AS-DERIV);
  the KS amplitude masses depend on it.
* Several claims rest on one language only (for example CS-KSBOUND in Rust, CS-EFT in Wolfram); none of them is a
  negative claim.
* The first independent audit (round 1) and the revision it caused are recorded in Section 7; round 2 is recorded
  when done.

# 7. Revision 2 (after the first independent audit)

**Why.** A separate reviewer, who was told to read only the two documents and the claims ledger, reported errors and warnings in
round 1 of the audit (`audit/stage2_3_audit_round1.md`, Sections 2 and 3). The ones that concern this document were:
a competing channel had been missed (the dynamical Dirac mass of one species, of ladder strength $2\lambda$); set R
had been called a reliable superfluid without a Landau-gauge computation; the scalar-versus-pseudoscalar selection had
been attributed to the channel competition; the eigenvalue $\mu_c$ had been defined inconsistently; the HS amplitude
mode had been called exact without stating that $K$ is frozen; $m_{\rm ax}\to2m_\mho$ had been stated without the
constant-gap qualification; the term $\mathrm{Tr}(S_0^{-1}S-1)$ had been called a counterterm; several tags pointed to
claims that did not contain the numbers; the document named files of the repository; and symbols were missing from
Appendix B.

**New programs, run before the revised text was written** (program, then output, then sentence):

* `code/rust/condensate/src/bin/masschannel.rs` (Rust): the Landau-gauge solutions of all three methods, the two-mass
  Nambu spectrum, the coherence factors, the normal-vacuum mass channels, the stability of every paired vacuum against
  Dirac masses, the energy of the pure mass phase, and the scan of the viable window (checks MC01 to MC09).
  Command: `cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin masschannel` (68 seconds).
  Output: `reports/masschannel_rust.txt` and `data/masschannel/*.csv`.
* `code/python/masschannel_check.py` (Python): an independent 120-node solution of the same questions, and the CJT
  axion mass $16m^2J_\Sigma/F^2$ against finite differences of $V_{\rm ax}$ (checks MP01, MP03 to MP09).
  Command: `python3 code/python/masschannel_check.py` (28 seconds). Output: `reports/masschannel_python.txt`.
* `code/wolfram/eft_equations.wl`: checks EF06 (equal decay constants of the axion and of the absorbed phase) and EF07
  (the map $\theta=\pi/2-\theta_{\rm ax}$) added. Output: `reports/eft_equations_wolfram.txt`.
* `code/wolfram/masschannel_figures.wl`: the two new figures `figures/masschannel/fig_mass_channel_stability.pdf` and
  `figures/masschannel/fig_viable_window.pdf` (Okabe-Ito colours, with hatching so that colour is not needed).
  Command: `wolframscript -file code/wolfram/masschannel_figures.wl`.

**New or extended ledger entries:** MC-LANDAU, MC-SETA-L, MC-SETR-L, MC-NAMBU2, MC-COHER, MC-NORMAL, MC-STAB,
MC-MASSPH, MC-WINDOW, AS-MASSBG, CS-XCHECK, CS-FAX, CS-ANGLE, CS-CJTAX, MA-SAMESP; the statements of CS-SETA, CS-SETR,
CS-SETZ, CS-HSAMP, CH-COMB and AS-LADDER now contain the numbers the document quotes.

**Decisions of the revision.**

* **Set A is the only benchmark.** Set R fails in the Landau gauge (HS and KS do not condense) and its paired vacuum
  is unstable towards a Dirac mass in every method; set Z fails both as well. Both are kept in the document as
  excluded sets, because they show why the requirements are needed.
* **Two gauges.** Every result is computed in the Feynman and the Landau gauge, and a conclusion is drawn only when it
  holds in both (assumption AS-LADDER, extended).
* **The recursion has two steps.** Step 1 is the original recursion at $\lambda=0.3$ (end point R). Step 2 tests every
  requirement on a grid of twelve points with $\lambda<\tfrac14$; eleven pass, and set A is one of them. Step 2 is a
  scan, not a further one-parameter recursion, and the document describes it as such.
* **Gap and pair amplitude.** The tables now list the pair amplitude; the gap is defined as $\sqrt{\Delta^2+m_\mho^2}$.
* **Threshold.** The threshold $0.01\Lambda_{\rm UV}$ of the recursion is used throughout, so the CJT gap of set Z
  ($3.58\times10^{-3}$) is no longer called a superfluid.
* **No file names in the document.** The document now describes the programs by language and method only; the files
  are named here.

**Build.** `bash code/scripts/build_docs.sh docs/stage3_condensation.md`: gate 0 problems, 22 pages, eight overfull
lines of at most 3.7 points.

# 8. Revision 3 (after the second independent audit)

**Why.** Round 2 of the independent audit (`audit/stage2_3_audit_round2.md`) accepted revision 2 of this document
with revisions. The reviewer redid the derivations by hand and found no equation error. It required the following:

* correct verbal signs of the CJT terms;
* a statement of what the ladder omits in the $R_\xi$ gauges;
* narrower wording of four negative claims and of the scope of the channel analysis;
* definitions of the pair fields and of the PQ rotation;
* new names for glyphs that had two meanings;
* a complete symbol table;
* a statement of the normalization $\rho_0^2=2v^2$;
* honest statements about the languages, the gauges, set Z and the choice of set A.

**New checks, run before the revised text was written** (program, then output, then sentence):

* CS03 (Rust, Wolfram): the amplitude-mode check extended to the total coupling $K$ from 1.05 to 3, which includes
  the value 1.149 of the HS vacuum of set A (ledger CS-HSAMP).
* CS16b-rs and CP20-py (`code/rust/condensate/src/main.rs`, `code/python/condensate_check.py`): the second stationary
  point of the KS potential, a maximum at $\Delta=0.74187\,\Lambda_{\rm UV}$ for every $K$ (new ledger entry
  CS-KSMAX).
* MC09b-rs and MP10-py (`code/rust/condensate/src/bin/masschannel.rs`, `code/python/masschannel_check.py`): the
  excluded grid point $(\kappa,\lambda)=(0.8,0.10)$ in both gauges and all three methods (new ledger entry
  MC-WINDOWX).
* CS20-rs and CP21-py: the onset of pairing in $\kappa$ at $\lambda=0.15$ in the Feynman gauge, for the three
  methods (new ledger entry CS-ONSET).
* CH09-rs, CHP5-py, CHP6-py and CHW6 (`code/rust/condensate/src/bin/channels.rs`, `code/python/channels_check.py`,
  `code/wolfram/channels.wl`): the channels outside the competition of mixed pairs. The three classes are pairs of
  one species (operators $-2\lambda\mathcal A_c$ and $-\tfrac12\lambda\mathcal A_c$), mixed particle-antiparticle
  channels ($-(\kappa\mathcal A^{\rm contact}_c+\lambda\mathcal A_c)$), and particle-antiparticle channels of one
  species other than the Dirac mass ($2\lambda\mathcal A_c$, $\tfrac12\lambda\mathcal A_c$). The Rust program now
  computes the lowest as well as the largest real eigenvalue of every operator, from one complete set of eigenvalues
  (Hessenberg reduction and shifted QR). It writes `data/channels/same_species.csv` and
  `data/channels/small_extremes.csv`, and a column of lowest eigenvalues in `data/channels/combined_sets.csv`.
* The Python program has its own general eigenvalue solver: reduction to Hessenberg form and the shifted QR
  algorithm, written from the description in Numerical Recipes (second edition, Sections 11.5 and 11.6). It compares
  sixty extreme eigenvalues on a small grid with the Rust values to a relative $10^{-9}$. Eigenvalues smaller than
  0.05 in size are compared only as small, because clusters of eigenvalues near zero are ill-conditioned.
* Precomputing the Dirac traces once per angle node reduced the run time of the Python program from 317 s to 48 s,
  with identical results. The Wolfram program reads the Rust tables and checks the same three conclusions on its own
  grid.

The three programs agree on the conclusions. The zeugon attracts a pair of one species in the channels J0-odd,
J1-odd and J2s-odd (with their $\gamma_5$ partners) and in J2a-even, which the sign argument of revision 2 had
missed. Such a pair forms only for $\lambda$ at least about 1 ($\mho_1\mho_1$) or 4 ($\mho_2\mho_2$). Set A is
stable in all three classes (ledger CH-SAMESP). The numbers differ between the languages because each uses its own
grid, and all of them lie far from the coupling 0.15 of set A. Commands:

* `cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin channels` (about 31 s);
* `python3 code/python/channels_check.py` (about 48 s);
* `wolframscript -file code/wolfram/channels.wl`.

Outputs: `reports/channels_rust.txt`, `reports/channels_python.txt`, `reports/channels_wolfram.txt`.

**The claims gate.** `code/scripts/claims_gate.py` had a fault. A display equation whose closing `$$` ended a line
that began with other text left the gate in the state "inside a display", so the sentence checks were switched off
for the rest of the document. The fault was corrected (a line with an odd number of `$$` now toggles the state). The
sentences it uncovered were tagged or reworded before the build.

**Ledger.** New entries CH-SAMESP, CS-KSMAX, CS-ONSET, MC-WINDOWX, AS-NOINST and LIT-ELITZUR. Statements made
precise: CS-HSAMP, CS-KSBOUND, CS-NAIVEHS, CS-AXMASS, CS-SETZ, CS-LOOPS, CH-ZEUGON and CH-COMB (now "mixed-species
pair channels"), and AS-LADDER (the omissions of the ladder).

**Changes of the text.** Each finding of the audit is answered; the audit file lists them one by one (its Section 3).
The main changes:

* Section 2 defines the pair fields, the PQ rotation and the word superfluid, and says which results are given in the
  Feynman gauge only.
* Section 7.2 reports the computed channels outside the competition of mixed pairs.
* Section 9 lists the results checked in one language only.
* Symbols with two meanings were renamed: $\varepsilon_c$, $\varepsilon_m$, $\int_k$, $r_c$, $\tau_m$, $\delta_m$,
  $\mathcal P$, $\mathcal W$, $\Omega_k$, $\omega_{pk}$, $\varphi_{\rm mix}$ and $y$.
* Appendices A and B were rewritten.
* The figure labels use the same symbols, with the cutoff written $\Lambda_{\rm UV}$.

**Build.** `bash code/scripts/build_docs.sh docs/stage3_condensation.md`: gate 0 problems, 27 pages, seven overfull
lines of at most 3.8 points (all in one table of numbers).

**The document converter.** This provenance contains a dollar sign inside a piece of code, which
`code/scripts/md2tex.py` passed to LaTeX unescaped, so the first build of this file stopped with a LaTeX error. The
converter now escapes a dollar sign inside code. The `.tex` files of the Stage 2, Stage 3 and Stage 4 documents and of
the symbol registry were converted again with the corrected converter and are byte for byte the same as before.

# 9. Revision 4 (after the third independent audit)

**Why.** Round 3 of the independent audit (`audit/stage2_3_4_audit_round3.md`; the reviewer was told to read only the
documents of Stages 2, 3 and 4 and the claims ledger) accepted revision 3 of this document with revisions. The reviewer reproduced
the central numbers independently: the CJT solutions of sets A, R and Z in both gauges, HS and KS, the stability
eigenvalue and the critical lines. The required changes were these:

* the word gap had been used for the pair amplitude, and the two had been called equal also for the
  momentum-dependent CJT pair amplitude, for which the gap is the pole mass, which is not computed (finding C3);
* the statement that the zeugon mass does not depend on the gauge, while the computed values differ (A6);
* an untagged item of the overview and an untagged negative statement (B13);
* a sentence which said that set R is given in the Feynman gauge only, while the document tests set R in both gauges
  (B12);
* the words *normal vacuum* for the channels that were computed without a condensate (B9);
* a tag that cited the scan of the window for the sets R and Z, which the scan does not contain (B7).

The notes of the reviewer asked for the following:

* the reason for the failure of set R in the Landau gauge (A5);
* the range of $K$ in which the second stationary point of KS is a maximum (A7);
* a clause on continuity in the stationarity of the CJT potential (A10);
* the procedure by which the KS ground state is found (A11);
* how the known critical couplings of the ladder are reproduced on a finite grid (A13);
* a symmetry argument for the equality of each channel with its $\gamma_5$ partner (B2);
* tags for the Landau-gauge critical lines (B6);
* the computed coefficient of the pair operator in the contact interaction (B8);
* references for results taken from the literature (B10);
* three statements of the ledger that did not match the text (B11);
* the angle of the PQ rotation, renamed $\beta_{\rm PQ}$ in all documents (C2);
* definitions of six words and one symbol with three meanings (D2);
* the use of $\Sigma(0)$ as an estimate of the mass of a quasi-particle (E7).

**New checks, run before the revised text was written** (program, then output, then sentence):

* CS16b-rs and CP20-py (`code/rust/condensate/src/main.rs`, `code/python/condensate_check.py`): the second
  stationary point of the KS potential at three values of $K$, namely 0.900, 1.149 and 2.826; it is a maximum for
  $K<K_*=1/\tilde I(0.74187^2)=2.3256$ and a minimum above. Both programs also evaluate the projected average
  $\langle\!\langle\bar D\rangle\!\rangle$ on a grid of pair amplitudes in $[10^{-4},1]$ and squared zeugon masses in
  $[0,0.04]$. Its largest value is 2.0012 (Rust) and 2.0122 (Python), at the smallest pair amplitude and zero mass;
  the excess over 2 is the error of the quadrature at the kink $p=k$ of the kernel. The text proves the exact bound
  $\langle\!\langle\bar D\rangle\!\rangle\le2$, which gives $K\le\kappa+2\lambda\le1.45<K_*$ at every set of couplings
  of the document (ledger entry CS-KSMAX revised).
* CS12A-rs, CS12R-rs and CS12Z-rs now print the CJT axion ratio $4\sqrt{J_\Sigma}/F$ (1.958724 for set A), so the
  claim CS-CJTAX is computed in Rust as well as in Python (MP09-py). CS13AHS-rs, CS13AKS-rs and their set-R versions
  print $F$, the projected coupling $K$ and the ratio $m_\sigma/\Delta$.
* The extrapolation of the critical couplings of the massless ladder (CH04-rs in
  `code/rust/condensate/src/bin/channels.rs`) was not changed; the revised text describes what it does. It solves the
  linearized problem on grids whose lowest node is at $\ln k^2=-30$, $-45$ and $-60$ and extrapolates linearly in
  the inverse square of that node from the two finest grids, giving 0.25002 (Feynman) and 0.33336 (Landau).
* Commands: `cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin condensate` (about 28 s)
  and `python3 code/python/condensate_check.py` (about 63 s). Output: `reports/condensate_rust.txt`,
  `reports/condensate_python.txt`. Each program writes its report itself. A second run of both programs, made while
  this revision was written, rewrote both reports; the only line that changed is the run time of the Rust program
  (27.69 s instead of 27.75 s).

**Ledger.** New entries: the cited results LIT-PAGELS (Pagels and Stokar, 1979), LIT-FUKUGO (Fukuda and Kugo, 1976),
LIT-MIRANSKY (Miransky, 1985) and LIT-THOOFT ('t Hooft, 1980), and MA-QUOT (the quotient by $\mathbb Z_2$ of the
unbroken group). Statements made precise: CS-SETA (which values are checked in Rust only), CS-CJTAX (Rust and Python),
CS-KSMAX (the range of $K$ and the bound), CS-EFT (the Higgs relation for any kinetic coefficient) and CH-GAUGE
(the symbol $r_c$ of the text).

**Changes of the text.** Each finding of the audit is answered; the audit file lists them one by one (its Section 3).
The main changes:

* Section 2 separates the pair amplitude from the gap. It states that the two are equal only for a constant pair
  amplitude at $m_\mho=0$, that the CJT gap is a pole mass which is NOT COMPUTED, and that the word gap in the names
  *gap equation*, *gap condition*, *gap function* and *constant-gap method* refers to the pair amplitude by
  convention. Every other use of the word for the pair amplitude was replaced.
* Section 2 gives the zeugon propagator in a general covariant gauge, which is correct for every value of the gauge
  parameter. The formula of revision 3 was correct only for the two values used, 0 and 1, so no computed result
  changes; the error was found while this revision was written, not by the reviewer. Section 2 also states that the contact term does not depend on the gauge, while the zeugon mass inherits the gauge
  dependence of the decay constant.
* Section 3 cites Miransky for the essential-singularity scaling and Fukuda and Kugo for the critical coupling of
  the Landau gauge, and derives the Feynman-gauge value from it.
* Section 4 tags the coefficient of the pair operator as computed and its sign as assumed. It gives the
  Landau-gauge critical lines, and proves the bound on the projected coupling.
* Section 5 restricts the statement about the second stationary point of KS to $K<K_*$ and describes how the KS
  ground state is found.
* Section 6 gives the formula of Pagels and Stokar with its reference, states which decay constant enters the axion
  mass at a nonzero bare mass, and calls $\Sigma(0)$ an estimate of the mass of a quasi-particle where it is used as
  one.
* Section 7.1 describes the extrapolation of the critical couplings and gives the symmetry argument for the equality
  of each channel with its $\gamma_5$ partner. Section 7.2 says that the other channels were computed in the normal
  vacuum, and that the stability of the paired vacuum against them is NOT COMPUTED.
* Section 8 gives both reasons for the failure of set R.
* Section 9 updates the list of results checked in one language only and the list of results not computed.
* Appendices A and B define the new words and symbols: density-functional theory, fermion determinant, hole, Nambu
  Hamiltonian, normal vacuum, two-particle-irreducible, wave-function factor, $\beta_{\rm PQ}$, $\beta$, $K_*$,
  $\alpha_c$, $W(u)$ and the three roles of $\Delta$.
* The figure labels were checked for the word gap: they use it only in the names *gap condition* and *constant gap*
  of the stated convention, so no figure was redrawn.

**Build.** `bash code/scripts/build_docs.sh docs/stage3_condensation.md`: gate 0 problems, 29 pages, seven overfull
lines of at most 3.8 points (all in one table of numbers).

# 10. Revision 5 (after the comparison with the seven papers of task item 9)

**Why.** The author asked that the seven papers named in task item 9 be read before any further work, because the
earlier work might contain errors that these papers expose. Six of the papers were read in full, from
their HTML versions on the arXiv server. The paper of J. E. Kim (1985) has no free text; it was read through its
abstract and three published accounts of Kim's model, and the paper that the author placed in the folder in its place
(input I36) was read in full. For each paper, one reviewer wrote notes on the paper; a second compared the notes with
the documents of Stages 2 to 5, the claims ledger and the task, and listed every possible error and omission; and a
third, given all the items of that paper, was asked to refute each one by reading the cited section and the paper. A
last reviewer read all the verdicts together and listed what no reviewer had checked. The corrections followed the
order: programs first, then their reports, then the sentences.

**The confirmed items that concern this document, and the changes.**

1. Worked example 1 derived the critical contact coupling without citing its origin; it now cites the models of
   Nambu and Jona-Lasinio and of Bardeen, Hill and Lindner [LIT-NJL, LIT-BHL] and says that here the condensate joins
   two fermions of different species.
2. Sections 2 and 9 now say that nothing in the model makes the corrections beyond the ladder small, because every
   loop sums one pair of species and there is no large number of internal states, and they give the spread of the
   pair amplitude of set A between the methods (up to a quarter) and the gauges (up to a third) as the only measure
   of the uncertainty [CS-SETA, MC-SETA-L].
3. Sections 6.2 and 9 add the assumption that no explicit breaking of the PQ rotation other than the bare mass is
   present [AS-PQQUAL], and Section 9 the assumption on the form of the contact term [AS-NOSAME].
4. The caption of the figure of the axion potential says that its two minima describe one vacuum, related by the
   zeugon gauge rotation by $\pi$ [SP-PERIOD].

**Programs.** `code/python/papers_check.py` (Python, standard library only: exact rational and Gaussian-rational
arithmetic, exact Grassmann algebra, Simpson quadrature) and `code/wolfram/papers_check.wl` (Wolfram Language:
exact matrices, `CharacteristicPolynomial`, `NIntegrate` at 30 digits, `FindRoot`, `Solve`) check the statements
that the comparison added, by different methods and with no shared code. Commands:
`python3 code/python/papers_check.py` (writes `reports/papers_python.txt`, 30 of 30 checks PASS, 0.5 s) and
`wolframscript -file code/wolfram/papers_check.wl` (writes `reports/papers_wolfram.txt`, 30 of 30 PASS, under one
minute). Both were run last at 07:55 PST on 2026-12-08, after their final edit. The claims ledger received the
computed claims SP-SCALARPQ, SP-ONEBREAK, SP-UNBROKEN, SP-PERIOD, SP-MASSTERM, SP-NDW, SP-QUALITY, SP-FERMI,
SP-CHANNELS, SP-VECBOUND, SP-NOQCD, SP-CPARITY, SP-CVAC, SP-LRDEC, SP-ZSTABLE, SP-ZRELIC, SP-MASSPROD and SP-ACTXI, the
cited claims LIT-NJL, LIT-BHL, LIT-CGP2023 and CI-ACTNEFF, and the assumptions AS-EQMASS, AS-PQQUAL, AS-NOKICK and
AS-NOSAME.

**Build.** `bash code/scripts/build_docs.sh docs/stage3_condensation.md`: gate 0 problems, 29 pages, seven overfull
lines of at most 3.8 points (all in the same table of numbers as in revision 4).

# 11. Revision 5.1 (after the comparison with Kim's paper)

**Why.** The seventh paper of task item 9, that of J. E. Kim (1985), was compared with the model last. Its items were
listed in the same way as those of the other papers, from notes on its abstract and on three published accounts of
Kim's model (a review of Kim and Carosi, a paper of Dobrescu and a review of Di Luzio, Giannotti, Nardi and
Visinelli); the paper that the author placed in the folder in its place (input I36) describes Kim's model only in
outline. The seven items were reviewed twice. The first reviewer, given all seven and asked to refute each, worked
while revision 5 was being written, so that the documents changed during its review; it confirmed five (KIM-E1,
KIM-E3, KIM-E4, KIM-O1, KIM-O3) and refuted two (KIM-E2, KIM-O2). Three further reviewers then checked the items
against revision 5 as committed (one took KIM-E2; one KIM-E4, KIM-O2 and KIM-O3; one KIM-E1, KIM-E3 and KIM-O1),
and confirmed five (KIM-E1, KIM-E3, KIM-E4, KIM-O1, KIM-O2) and partly confirmed two (KIM-E2, KIM-O3). Revision 5.1
follows the second review, which checked the committed text; where the first review differs on an item below, the
item says so. The order was again: programs first, then their reports, then the sentences.

**The changes in this document.**

1. KIM-E2 (partly confirmed; refuted by the first review). The CJT functional $V_{\rm CJT}$ of Section 3 keeps the logarithm of the fermion
   determinant, $-\mathrm{Tr}(S_0^{-1}S-1)$ and the pairing part of the contact interaction and of the exchange of one
   zeugon, with the wave-function factor one and the zeugon propagator fixed at the mass of the Higgs relation. It
   leaves out two parts of the two-loop functional of the same approximation: the exchange of one zeugon between the
   normal components of the propagator (whose variation gives the wave-function factor, which the ladder sets to one,
   and the Dirac mass, whose part Section 7.2 keeps for the mass phase), and the terms of the zeugon itself. The item
   had also proposed to add an energy of the paired vacuum from the zeugon mass; both reviews refuted that term,
   because it would count the exchange a second time. Section 3 now has a paragraph, *What the CJT potential leaves
   out*; Sections 1, 2, 3, 6.1 (the note to the table of set A), 6.2, 7.2 (*Energies*), 8 and 9 (the table, *The
   limits of the ladder* and *Not computed*) and the caption of the figure of the HS and KS potentials say that every
   comparison of energies holds within $V_{\rm CJT}$; Appendix A defines the normal and pairing components and says
   how the CJT potential is truncated; Appendix B qualifies $V_{\rm min}$. The claims CS-CJTSTAT, MC-MASSPH and
   MC-WINDOW of the ledger were amended in the same way (and a typing error in MC-MASSPH, "cJT", corrected). The size
   of the omitted parts is NOT COMPUTED. Both reviews estimated the omitted parts; neither estimate is a check of the
   project, and neither is used in any document. The second review found the terms of the zeugon itself small at their stationary point, about
   $+1.0\times10^{-6}$ (Feynman gauge) and $+5\times10^{-7}$ (Landau gauge) in units of $\Lambda_{\rm UV}^4$, below
   three per cent of $|V_{\rm min}|$, and the normal part of the exchange large: with the sharp cutoff of the document,
   $+1.41\times10^{-4}$ (Feynman) and $+2.27\times10^{-5}$ (Landau), that is 2.4 and 1.0 times $|V_{\rm min}|$ of set
   A. That part depends on the gauge and on the regularization (it is dominated by the polarization that the sharp
   cutoff gives the normal vacuum), and a gauge-invariant estimate in the Landau gauge, with a constant gap, put it
   between $-1.5$ and $+2.5$ times $|V_{\rm min}|$, depending on the constant with which the screening is
   subtracted. The first review found the same small terms of the zeugon itself, $+1.00\times10^{-6}$
   (Feynman) and $+5.4\times10^{-7}$ (Landau), and, at first order with the zeugon mass held fixed, the normal part of
   the exchange $+8.91\times10^{-5}$ in the Feynman gauge (1.53 times $|V_{\rm min}|$) and $-3.32\times10^{-6}$ in the
   Landau gauge; with that Feynman-gauge value the paired vacuum would lie at about $+3.1\times10^{-5}$, above the
   normal vacuum. It then left out the longitudinal part of the Feynman-gauge value, which it argued the Ward identity
   removes, added the shift that the zeugon mass gives the exchange energy of the Dirac sea, and put the paired vacuum
   at about $-2.7\times10^{-5}$ (Feynman) and $-3.1\times10^{-5}$ (Landau), below the normal vacuum; it therefore
   refuted the item, while noting that $V_{\rm min}$ of the Feynman gauge is uncertain by about 65 per cent. The two
   reviews therefore disagree on the sign once the parts that depend on the gauge and on the regularization are
   treated differently. These numbers are recorded only as the reason why the qualification matters;
   computing the full functional is a task of the next revision of this document, after the relic density of the
   zeugon.
2. KIM-E1 (confirmed). Sections 1, 7.2 (the paragraph on the competing Dirac mass and class (a) of the other
   channels), 8 and 9 tie the stability of set A against the Dirac mass, and the absence of a contact part in the
   channels of one species, to the assumed form of the contact term [AS-NOSAME]. The list *Not computed* of Section 9
   adds the stability of the paired vacuum when the quartic term also has operators of two fields of one species.
3. Section 6.2 says that the selection of the scalar pair by the zero-point energy holds within the potentials of this
   document, for the reason of item 1.
4. The subtitle says revision 5.1. No number of the document changed.

**Programs.** Six checks were added to `code/python/papers_check.py` (SP10a to SP10c and SP11a to SP11c) and,
independently, to `code/wolfram/papers_check.wl` (SW10a to SW10c and SW11a to SW11c): the coupling of naive
dimensional analysis (SP-NDA), the Landau pole of the zeugon coupling (SP-LANDAU), the tuning that a pair amplitude
far below the cutoff needs (SP-TUNE), the gravitational anomaly of every combination of PQ with A3, D3 and $\zeta$
(SP-RRMIX), the anomalies of the content of Kim's model (SP-KIMANOM), and the bounds on a PQ-violating operator
divided by the square of the cutoff (SP-QUALUV). Commands: `python3 code/python/papers_check.py` (writes
`reports/papers_python.txt`, 36 of 36 checks PASS, 0.6 s) and `wolframscript -file code/wolfram/papers_check.wl`
(writes `reports/papers_wolfram.txt`, 36 of 36 PASS, 2.4 s). Both were run last at 09:18 PST on 2026-12-08, after
their final edit; the reports were identical to those of the previous run, which was committed with the programs. The
claims ledger received the computed claims SP-NDA, SP-LANDAU, SP-TUNE, SP-RRMIX, SP-KIMANOM and SP-QUALUV and the
cited claims LIT-KC2010, LIT-DOB1997, LIT-XUE2022, LIT-AKLR2003, LIT-CJO2022, LIT-CGN2022, LIT-KIM1985, LIT-DGNV2020
and LIT-BAR2010, and the statements of AS-PQQUAL, CS-CJTSTAT, MC-MASSPH and MC-WINDOW were amended (items above).
The checks behind the claims that this document cites were not changed.

**Build.** `bash code/scripts/build_docs.sh docs/stage3_condensation.md`, run at 10:31 PST on 2026-12-08, after
revision 5.1 and the change of the ledger described below: gate 0 problems, 31 pages, seven overfull lines of at most
3.8 points (all in the same table of numbers as in revision 4).

**After revision 5.1: the audit of the comparison document.** During the corrections that followed the independent
audit of the comparison document (Stage 6), on 2026-12-08 between 10:00 and 10:17 PST, the statement of the assumption
AS-NOSM, which this document cites, was extended in the ledger: it now adds that the dark spinor is not a neutrino of
the Standard Model and is not related to the neutrinos, because no term of the model contains a field of the Standard
Model, as the task requires. Its note, which lists where the documents state the assumption, was completed at 10:29
PST with Sections 1 and 9 of this document, which state it. No sentence of this document changed, and the gate passes
it with 0 problems after the change of the ledger.

# 12. Revision 6: the remaining findings of the fourth audit

**Why.** After revisions 5 and 5.1, six findings of the fourth independent audit about this document were still
open. B3: two statements that nothing is missing rested on one language, the completeness of the lists of Dirac
structures of the pair channels (CH-CLOSURE) and the window of viable couplings (MC-WINDOW). B4: the text said that
the programs "confirm the bound" $\langle\!\langle\bar D\rangle\!\rangle\le2$, while the values on their grids are
$2.0012$ (Rust) and $2.0122$ (Python), above the bound by the error of the quadrature. B5: the extrapolated critical
couplings $0.25002$ and $0.33336$ and their tolerances were not in the ledger. C3: the document writes $\kappa$ and
$\lambda$ for the couplings that the model document writes $\kappa_{\rm 4f}$ and $\lambda_\zeta$. C4: $\Delta$ had
three meanings in the symbol table, and $J^P$ (spin and parity) and $J$ (O(4) spin) were distinct quantities with one
letter. D3: the document used the Fierz rearrangement without defining it. The work of this section was done on
2026-12-08, after the commit of revision 7 of the dark-matter document at 16:31 PST.

**The checks came first (rule E6).** The two second languages were computed before the text: CHP7 in Python
(`code/python/channels_check.py`) projects the kernel applied to every structure of each of the twelve channels onto
the structures of its list, at momenta, zeugon masses and gauges other than those of Rust, with a quadrature that is
exact in the two polar angles; the largest residual is $6.4\times10^{-16}$ of the size of the integrand, while a
control list without one structure of the channel J1-odd leaves $1.7\times10^{-2}$. MP11 in Python
(`code/python/masschannel_check.py`) recomputes the four requirements of the window at its eleven viable points and
finds all eleven viable. Both were committed at 16:04 PST; the ledger rows CH-CLOSURE and MC-WINDOW name them since the
commit of 16:15 PST, which also added the extrapolated critical couplings and the tolerances to the statement of
CH-LIMITS (finding B5). The values $2.0012$ and $2.0122$ of B4 are those of the reports of the checks CS16b-rs and
CP20-py (`reports/condensate_rust.txt` and `reports/condensate_python.txt`), both at $\Delta=10^{-4}$ and
$M_\zeta^2=0$; the grid of the Rust program spans $\Delta$ from $10^{-4}$ to $1$ and $M_\zeta^2$ from $0$ to $0.04$.
The tolerances $0.004$ and $0.005$ of B5 are those of the check CH04-rs in `code/rust/condensate/src/bin/channels.rs`.

**The text, finding by finding.**

* B3: Section 9 no longer lists the completeness of the structure lists and the window among the results checked in
  one language, and it states what the Python checks compute and find.
* B4: Section 4 tags the bound as a derivation and states the largest values of the average on the grids of the two
  programs, above the exact bound by the error of the quadrature at $p=k$, where the integrand has a kink.
* B5: no change of the text, which already quoted the numbers; the ledger now states them.
* C3: Appendix B gives the labelled forms $\kappa_{\rm 4f}$ and $\lambda_\zeta$ in the rows of $\kappa$ and $\lambda$.
* C4: the row of $\Delta$ in Appendix B gives one meaning, the pair field: the auxiliary field of the
  Hubbard-Stratonovich identity, which is also the field of the effective description, constant in the vacua of HS and
  KS, where its value is their pair amplitude. Spin and parity are written $0^+$ and $0^-$ (Sections 2 and 6 and
  Appendix B), and $J$ is only the O(4) spin. Two sentences called $K$ the total coupling; they now say projected
  coupling, the name that Section 4 defines, and the row of $K$ in Appendix B says the same.
* D3: Section 4 defines the Fierz rearrangement where it first uses it, and Appendix A has an entry for it.
* The subtitle says revision 6. Six paragraphs were re-wrapped at 120 columns after the edits; their words did not
  change.

**Gate and build.** `python3 code/scripts/claims_gate.py docs/stage3_condensation.md` passes with 0 problems (229
ledger entries, 585 checks PASS). `bash code/scripts/build_docs.sh docs/stage3_condensation.md`, run at 16:45 PST on
2026-12-08: 31 pages, seven overfull lines of at most 3.8 points, all in the table of the results of set A, the same
seven as in revision 5.1.

# 13. Correction of the descriptions of the reviewers of the four audits (2026-12-08)

**What was wrong.** The records of the four rounds of the independent audit of Stages 2 to 4
(`audit/stage2_3_audit_round1.md`, `audit/stage2_3_audit_round2.md`, `audit/stage2_3_4_audit_round3.md` and
`audit/stage2_3_4_audit_round4.md`) said in their titles that the reviewer saw only the documents and the claims
ledger, and the record of round 1 said that its reviewer had been given read access to exactly three files. Sections
7 and 9 of this provenance said that the reviewer of round 1 saw only the two documents and the claims ledger, and
that the reviewer of round 3 saw only the documents of Stages 2, 3 and 4 and the claims ledger. These statements were false: the files were all that each reviewer was told to read, not all that it
could read, and each reviewer also received general instruction files.

**What the records of the runs show.** The writer checked the stored record of each run on 2026-12-08, between
23:24 and 23:28 PST. Each reviewer received, besides the instructions of the audit, the general instruction files
that its environment gives every agent: two files of rules for writing program code, and a two-line index of the
notes kept on the project, which names the notes and their subjects but does not contain them. Only its instructions
limited each reviewer: it had the general tools of its environment, a shell among them. Each read the files that it
was told to read and no other file of the project. The reviewer of round 1 printed its three files with the shell
commands `cat` and `wc`, although it had been told not to run programs. The reviewer of round 2 wrote its report, as
instructed, into the file of its record, and wrote nothing else. The reviewer of round 3 had been told not to write
any file and to use a shell only as a calculator; it wrote seven calculator scripts of its own into a scratch folder
outside the project and ran them there. The reviewer of round 4 kept to its instructions, which allowed such scripts
in a scratch folder. The runs took about 9, 13, 69 and 65 minutes.

**Why the false statements were written.** The writer described each reviewer from the instructions that the writer
had given it, without checking the record of its run or what else the environment gives every agent. The same error
in the record of the audit of Stage 6 was found on 2026-12-08 between 22:20 and 22:30 PST, while the records of the
two audits of the document on misalignment were checked against the records of their runs; it was corrected first,
by 22:57 PST.

**What was corrected.** The titles of the records now say that the reviewer was told to read only the documents and
the claims ledger; Section 1 of each record now states what the record of the run shows, and ends with a dated note
of correction that says what was false and why it was written. Sections 7 and 9 of this provenance now say that the reviewer was told to read only the
files named there. The findings of the audits, and how they were resolved, are unchanged: the correction concerns only
the description of the reviewers.

**Gate and build.** The claims gate passes with 0 problems on the four records and on this provenance (248 ledger
entries, 646 checks PASS; the 6 checks that fail belong to an unfinished program whose report is not in the
repository and which no ledger entry cites). The four records were built with `bash code/scripts/build_docs.sh` at
23:30 PST on 2026-12-08: 8, 10, 15 and 13 pages (the record of round 2 had 9 pages before the correction), with no
overfull line and no missing character.

# 14. Revision 7: the full two-loop functional (2026-12-09)

**Why.** Sections 2, 3, 7.2 and 9 of revision 6 said that the parts of the two-loop functional that the CJT potential
$V_{\rm CJT}$ leaves out (the exchange of one zeugon between the normal components of the fermion propagator, and the
zeugon's own energy) were NOT COMPUTED, and that they could reverse the order of the vacua [C:CS-CJTSTAT]. Queue item
3 of the task record computes them. In this section the CJT potential is the functional whose stationary point gives
the gap equation of the pair amplitude $\Sigma(p)$, and the two-loop functional is the CJT functional of the contact
interaction and of the exchange of one zeugon, of second order in the couplings [Def].

**Programs, in the order of rule D, and their results.**

* Rust, `code/rust/condensate/src/bin/twoloop.rs`: checks TL01 to TL14, 14 PASS, 0 FAIL on the production grid and in the grid study, and 11 PASS, 0 FAIL in the
  repeats on the coarser grid (after the correction of Section 15), 15.8 s; output
  `reports/twoloop_rust.txt`, `data/twoloop/energies.csv` and `data/twoloop/profiles.csv`.
* Python, `code/python/twoloop_check.py`: checks TP01 to TP08, 8 PASS, 0 FAIL, 39.2 s; output
  `reports/twoloop_python.txt`.
* Wolfram Language, `code/wolfram/twoloop_kernels.wl`: checks TLW1 to TLW10, 10 PASS, 0 FAIL, 8.7 s; output
  `reports/twoloop_wolfram.txt`.

The Rust program solves the three coupled gap equations (pair amplitude and the two wave-function factors) by Newton's
method on 400 momentum nodes and repeats every check on 320 nodes (the grid study TL14). The Python program computes
every kernel by numerical integration over the angle, on 160 nodes, with damped fixed-point iteration, and compares
with the Rust values. The Wolfram program derives the identities behind the kernels, the stationary value, the zeugon's
own energy, the regulator test and the first-order term symbolically [C:TL-KERN] [C:TL-STAT] [C:TL-GAMMAZ] [C:TL-REG]
[C:TL-HF1].

**A finding about the earlier quadrature.** The kernels have a kink at $k=p$ for a massless zeugon and a peak of width
about the zeugon mass for a massive one. The plain quadrature rule of revisions 1 to 6 is accurate to $2\times10^{-6}$
for set A but not for sets with a small zeugon mass: set R in the Landau gauge changes by $2.1$ per cent in $\Sigma(0)$
and $7.4$ per cent in the energy, and the Dirac-mass phase at $\lambda=0.15$ in the Feynman gauge by $0.7$ and $2.9$
per cent, when the rows of the kernels are integrated with product integration [C:TL-GRID]. No conclusion of revision
6 changes; Section 7.3 states the finding, and every comparison in it uses the CJT values recomputed with product
integration [C:TL-GRID].

**What changed in the document.** A new Section 7.3 defines the functional with wave-function factors, the zeugon's
own energy and the decomposition of the energy into three terms, and gives the results: set A pairs in both gauges and
its paired vacuum is the lowest [C:TL-SETA-ORDER]; the condensation energy is $15$ times smaller in the Feynman gauge
and $12$ per cent larger in the Landau gauge [C:TL-SETA]; sets R and Z remain excluded, for a reason that now depends
on the gauge [C:TL-RZ]; the sharp cutoff breaks the gauge symmetry by an amount comparable with the zeugon mass
[C:TL-REG], so the first-order term is not added [C:TL-HF1]; the running of the zeugon coupling is estimated and left
out [C:TL-QUENCH] [A:AS-QUENCH]; the zeugon of the paired vacuum is held at the mass of the Higgs relation
[A:AS-MASSONLY]. Section 1 item 3, Section 2, Section 3, Section 7.2 and the tables of Section 9 now point to Section
7.3 instead of saying NOT COMPUTED. Appendices A and B define the new words and symbols, and the master registry
records them with the resolution of their collisions. The front matter says revision 7, dated 2026-12-09. The
documents of Stages 2, 4 and 6, which repeated the statement that these parts were not computed, now state the
computed result in place.

**Ledger.** Ten computed claims (TL-KERN, TL-STAT, TL-GAMMAZ, TL-SETA, TL-SETA-ORDER, TL-RZ, TL-GRID, TL-REG, TL-HF1,
TL-QUENCH) and two assumptions (AS-MASSONLY, AS-QUENCH) were added; every computed claim but TL-QUENCH has checks in at
least two languages. The claims gate passes with 0 problems on the four changed documents (260 ledger entries, 661
checks PASS, 0 FAIL).

**Commits.** 62a3988 (05:02 PST, programs in progress), dac7546 (05:10, Rust 14 of 14 and the Python check), 3269e5f
(05:13, Python 8 of 8), 191d344 (05:16, this revision of the document and the ledger), 932154e (05:17, Stages 2, 4 and
6), all on 2026-12-09 and pushed at once, as the author's rule of 05:13 PST requires.

# 15. The audit of Section 7.3, and a false summary line (2026-12-09)

**The audit.** One independent reviewer read Section 7.3, its ledger entries and the reports of its programs; its ten
findings and their resolution are recorded in `audit/stage3_twoloop_audit.md`. The changes: the estimate of the running
is evaluated at a real pair amplitude for every set [C:TL-QUENCH]; the cause of the loss of pairing of sets R and Z in
the Feynman gauge is now the wave-function factor of the paired solve with the massive zeugon, $A_1(0)=1.52$ and $2.09$
[C:TL-RZ]; the cancellation of the first-order term is stated as argued, not computed [A:AS-MASSONLY]; four sentences are
made exact.

**The false statement.** Commit dac7546 (05:10 PST) and the reply to the author that followed said that the Rust
program passes all 14 checks, and the provenance of Section 14 said "14 PASS, 0 FAIL". The report itself printed, below
the summary line, two lines "coarse-grid repeat of TL04-rs FAIL" and "coarse-grid repeat of TL05-rs FAIL". The summary
line was false. *Why it was written:* the program repeats every check on the coarser grid of the grid study, and its
summary counted only the checks of the production grid; I wrote the program that way and then read the summary line
instead of every line of the report. It was not made up deliberately, but it was a statement of a result that I had
not checked, and the author's rule B1 requires that it be explained here. *How it was corrected:* the summary now
counts every check line; TL05, a regression against values computed on the production grid, is reported as not
applicable on the coarser grid with its deviation printed; TL04 now uses a fourth-order difference whose error does
not depend on the grid, with the same criterion. The corrected run prints 14 PASS and 0 FAIL on the production grid and
in the grid study, and 11 PASS and 0 FAIL in the coarse-grid repeats [C:TL-STAT] [C:TL-GRID]. No number of the documents
changed through this correction.

**Names in the reports.** The reports of the programs write E1 for $V_{\rm ex}$, Gamma_Z for $V_\zeta$, HF1 for
$V_{\rm HF}$, W for $\mathcal Y$, t_F and t_L for $\mathcal T$ in the two gauges, and V_N2 for $V_{\rm N2}$ [Def].

# 16. Revision 8: a vacuum with both a pair condensate and a Dirac mass (2026-12-09)

**Why.** Sections 7.2 and 9 of revision 7, and Stages 2 and 6, said that a vacuum with both a pair condensate and a
Dirac mass was NOT COMPUTED. Queue item 4 of the task record asks for it. Section 7.4 solves the three gap equations of
Section 7.2 at finite size from eight starting points for each set and gauge [Def].

**Programs, in the order of rule D, and their results.**

* Rust, `code/rust/condensate/src/bin/coexist.rs`: checks CX01 to CX07, 7 PASS, 0 FAIL, 9.1 s; output
  `reports/coexist_rust.txt` and `data/coexist/solutions.csv` [C:CX-NOCOEX] [C:CX-SETA] [C:CX-RZ] [C:CX-NUM].
* Python, `code/python/coexist_check.py`: checks CC01 to CC05, 5 PASS, 0 FAIL, 10.9 s; output
  `reports/coexist_python.txt` [C:CX-NOCOEX] [C:CX-NUM].

No C or Wolfram Language program was written for this section: the Python program is the second language that rule E
requires for the negative claim. It uses a different grid, a numerical angular kernel and numerical derivatives, and
(after the audit, Section 17) finds the zeugon mass from the Higgs relation itself; it shares with Rust the eight
starts, the form of the product integration near $k=p$ and the damping of the iteration.

**Faults found while writing the programs, and their correction.** Both were found before any sentence was written.
(1) The first run of the Rust program stopped with an error: a start produced values that were not numbers. The cause
was the form $a^2-d^2/4-\Delta^2(m_1-m_2)^2$ of the fermion determinant, which loses its digits when $k^2$ and
$\Delta^2+m_1m_2$ are both far below the squared masses, so that its logarithm was taken of zero or of a negative number. The program now uses the equal form
$k^4+k^2(2\Delta^2+\tau_m)+(\Delta^2+m_1m_2)^2$, which has no cancellation, and CX01 checks that the two forms agree
where both are accurate. (2) Two vacua of set Z in the Feynman gauge were listed as distinct although they were the same
mass phase: the test of equality compared a mass of $10^{-35}$ with one of $10^{-15}$ relative to themselves. The test
now compares each value with the largest value of the solution. The first Python run left one start (set R, Landau gauge,
the slowly converging paired saddle) unconverged after 8000 iterations; with a limit of 80000 it converged after 9214,
and the check reports convergence of every start.

**New assumption.** The zeugon mass of a vacuum with Dirac masses is taken from the pair amplitude alone
[A:AS-COEXF]; it affects the search for a coexistence vacuum, not the vacua found, none of which has both
amplitudes.

**Documents changed.** Stage 3: Section 7.4 (new), the sentence of Section 7.2 that said the phase was not studied, the
list of the questions in Section 1, the table, the assumptions and the list of what is not computed in Section 9, the
definition of a coexistence vacuum in Appendix A and the symbol $\varepsilon_{\rm all}$ in Appendix B. Stage 2: the two
passages that said NOT COMPUTED. Stage 6: the passage on vacua with both condensates. The symbol registry has a new
row; the ledger has the entries CX-NOCOEX, CX-SETA, CX-RZ, CX-NUM and AS-COEXF.

# 17. The audit of Section 7.4, and a misread number (2026-12-09)

**The audit.** One reviewer read Section 7.4, the ledger rows, both programs and their reports, and edited nothing; its
twelve findings and their resolution are in `audit/stage3_coexist_audit.md` (with its .tex and .pdf). None reverses a
conclusion. The changes: the section was rewritten (linear stability named as such, the starts listed exactly, the
limits of a damped iteration, the paragraph *Accuracy* on the quadrature of Section 7.2); the Python program now finds
the zeugon mass itself; the Rust program marks the starts that reuse an earlier solution and orders the vacua with a
comparison that does not fail on a value that is not a number; the ledger rows CX-NOCOEX, CX-SETA, CX-RZ, CX-NUM and
AS-COEXF were rewritten. After the changes: Rust 7 PASS, 0 FAIL (9.2 s); Python 5 PASS, 0 FAIL (42.7 s)
[C:CX-NOCOEX] [C:CX-NUM].

**A misread number (rule B1).** Revision 8 as first pushed said that the two programs agree in the energies to
$3.1\times10^{-6}$; the report printed $3.2\times10^{-6}$. *Why it was written:* I copied the number from the report by
eye and wrote it wrong; it was not computed by any program. *How it was corrected:* the number was replaced by the
figures of the corrected run ($1.5\times10^{-6}$), copied from the report line CC04 [C:CX-NUM].

# 18. Revision 9: four-fermion terms of one species (2026-12-09)

**Why.** Queue item 4 of the task asks for the largest four-fermion terms of one species that the model tolerates
(assumption AS-NOSAME). Section 7.5 is new; Sections 1 and 9 and the table of symbols name its result.

**Programs, in the order run.**

1. `code/rust/condensate/src/bin/channels.rs`, check CH10 (11 of 11 checks pass, report `reports/channels_rust.txt`):
   the channels of one species in the normal vacuum, whose operators become $\mp2B_i$ with $B_i$ containing
   $r_i\kappa A_{\rm contact}$ (pairs $-2r_i\kappa A_{\rm contact}$, particle-antiparticle $+2r_i\kappa A_{\rm contact}$); limits by a rank
   formula, confirmed by direct eigenvalues just inside and outside each limit. Data:
   `data/channels/same_species_contact.csv`, `data/channels/small_same_species_contact.csv`.
2. `code/rust/condensate/src/bin/samesp.rs` (6 of 6 pass, `reports/samesp_rust.txt`, 28 s): the equations, quadrature
   and solvers of `coexist.rs` with the constant mass kernels added; bisection for the stability and energy limits on
   three rays, both gauges, grids of 400 and 320 nodes; the coexistence search at 0.98 of each limit. Data:
   `data/samesp/thresholds.csv`.
3. `code/python/samesp_check.py` (5 of 5 pass, `reports/samesp_python.txt`, 27 s): the channel limits by bisection on
   eigenvalues computed with the QR solver of `channels_check.py`; the stability limit by the closed rank-one form;
   the energy limit by regula falsi with the grid and zeugon mass of `coexist_check.py`; the coexistence search.

**Faults found while writing.** The first Python comparison of the channel limits failed because a channel with no
limit is infinite in Python and about $-5.7\times10^{16}$ in Rust (the rank formula divides by a number that is zero up
to rounding); both now count as no limit when above $10^6$ in size, which the header of the check states [C:CH-SAMECONTACT]. The first
draft of Section 7.5 said the transition at the energy limit would be of first order; no program computes that, and
the sentence was replaced by what is computed: the energy limit is met before the linear one [C:SS-ENFIRST].

**What was not done.** Directions in the plane of $(r_1,r_2)$ other than the three rays; the zeugon ratio in Python;
operators of one species that are not products of vector currents; the question beyond $V_{\rm CJT}$.

# 19. The audit of Section 7.5 (2026-12-09)

An independent reviewer, who read the programs, reports, data, ledger and text and ran nothing, made twelve findings.
The reviewer confirmed every other number digit by digit, and confirmed the kernel $c_i=2r_i\kappa$ by integrating out
a heavy vector. All twelve are resolved in revision 9 as published.

1. A Landau stability limit was rounded twice (0.44355 to 0.4436); it is now 0.4435, the rounding of 0.4435450.
2. The text said the channels of one species get $r_i\kappa A_{\rm contact}$; the program adds $\mp2r_i\kappa
   A_{\rm contact}$. The text now gives the operators $\mp2B_i$ and the eigenvalues $\mp\tfrac12$; §18 likewise.
3. The window was called the range in which the paired vacuum is the lowest and linearly stable vacuum. The lower ends
   test only the normal vacuum, and the paired vacuum was tested only for $r_i\ge0$ and only against the scalar mass
   and the mass phase. The Result, Section 1, Section 9 and the ledger now say what each end means.
4. The upper ends are energy limits within $V_{\rm CJT}$, which Section 7.3 shows to be the most exposed to the omitted
   parts; every statement of the window now says "within $V_{\rm CJT}$".
5. The grid study claimed $10^{-9}$ for all limits, while the energy limits are bisected only to $10^{-6}$; the text
   now gives both widths and names the difference between the programs as the better measure of the uncertainty.
6. Limit 1 was worded as if the channels were unstable inside the window; it is reworded, and the origin of the
   lower limits (zeugon mass squared 0.0064, Landau gauge) and their massless values are given.
7. The pseudoscalar Dirac mass was said to be treated in the paired vacuum; only the scalar one is. The text says so.
8. The Python report said every operator is inside $(-\tfrac12,\tfrac12)$ at $r=0$; it is inside the bounds that apply
   (the scalar Dirac mass of $\mho_1$ is above $+\tfrac12$ in the Feynman gauge, the instability of Section 7.2). The
   report line was reworded and the program rerun (5 of 5 pass).
9. A statement cited SS-NUM, which tests only $r=0$; it now cites SS-NOCOEX. The ledger rows SS-NOCOEX and SS-ENFIRST
   claimed more than their Python checks test; they were narrowed. The factor 2 of $c_i$ is now called a derivation,
   checked by no program.
10. Symbols $\lambda_k$ and $S_i$ were undefined; the text now uses $\lambda_g$ and $\tfrac14\partial_{m_i}\mathcal W$ of
    Section 7.2, and Appendix B lists $c_i$, $f_i$, the zeugon ratio and $B_i$.
11. The identity with the zeugon's own kernels needed $\kappa=\lambda/M_\zeta^2$; the derivation is now written out,
    and the text explains that $r_1=1$ describes a further vector with the zeugon's charges, not the zeugon itself.
    Writing it, I first gave the charges as $q_1q_2=-2$, which contradicts $q_1^2=2$, $q_2^2=\tfrac12$; the published
    text has $q_1q_2=-1$.
12. The lower limit $-0.7756$ was rounded outward to $-0.776$; it is now $-0.775$.

# 20. Revision 10: the vacuum in which one chirality pairs (2026-12-09)

**Why.** Queue item 4 of the task asks for the one-chirality vacuum; the comparison document (Stage 6, open item 12)
listed it as NOT COMPUTED. Section 7.6 is new; Sections 1 and 9 name its result, and Stage 6 now reports it.

**Programs, in the order run.**

1. `code/rust/condensate/src/bin/onechiral.rs` (5 of 5 checks pass, `reports/onechiral_rust.txt`, 0.5 s): the
   functions of the coexistence program with zero masses; the zeugon mass from the Higgs relation with the factor
   $h=1$ (both chiralities) or $h=\tfrac12$ (one); energies, eigenvalues of the pair block, grid study. Data:
   `data/onechiral/vacua.csv`.
2. `code/python/onechiral_check.py` (4 of 4 pass, `reports/onechiral_python.txt`, 5 s): the separation of the sectors
   with explicit Dirac matrices, and the two vacua and the eigenvalue of the unpaired sector with the grid of
   `coexist_check.py`.

**A fault found while writing.** The first run of the Python check failed its check OP01: the quadratic form used
$\Phi^\dagger$ for the conjugate pair term, which in Euclidean space must be $\gamma_4\Phi^\dagger\gamma_4^T$ (because
$\bar\psi=\psi^\dagger\gamma_4$). With the wrong form a left-handed pair dropped out of the determinant altogether. The
form was corrected in the program (its comment states it), and the check passes; the commit message records the
failed run. A draft of Section 7.6 also said the zeugon of the one-chirality vacuum is $1/\sqrt2$ of the paired one
"to within one per cent"; the ratios are $0.714$ and $0.715$, 1.0 and 1.1 per cent above $1/\sqrt2$, and the text now
gives them.

**What was not done.** The stability of the one-chirality vacuum against a Dirac mass; a bare mass; the question
beyond $V_{\rm CJT}$.

**The channel table (revision 10).** The table SP-CHANNELS at the start of Section 7 copies its first five columns
from the report line SP04c-py (`reports/papers_python.txt`, lines 16 to 23) and its last column from the claims
CH-COMB, MC-NORMAL, MC-STAB and CH-SAMESP; the same table is in Section 5 of the model document.

# 21. The audit of Section 7.6 (2026-12-09)

An independent reviewer, a separate agent that only read the files and ran nothing, audited Section 7.6, the channel
table and the passages of the model and papers documents that depend on them. It reported 13 findings. The changes
made for each:

1. The Landau eigenvalue of the unpaired sector is $1.128498$; the text had $1.129$, rounded from the already rounded
   $1.12850$. It now reads $1.128$.
2. The grid change was written "at most $7\times10^{-7}$" while the report gives $7.4\times10^{-7}$. The text now
   says $7.4\times10^{-7}$, largest for $M_\zeta^2$, for the one-chirality vacuum.
3. $C$, $P_{L,R}$, $\Delta_L$ and $\Delta_R$ were not defined, and their normalization differed from that of Section 6.3
   without saying so. They are now defined, with $\Delta_{L,R}=\sqrt2\,|\Delta_{LL,RR}|$ (the gap of each sector). The
   table column is now "gap of a paired sector at $k=0$", and "larger pair amplitude" is now "larger gap in the
   paired sector". In the normalization of Section 6.3 the one-chirality vacuum has the smaller $|\Delta_{LL}|$.
4. The halving of $F^2$ and of the energy was tagged [Def], but it is a derived statement that both programs impose
   and do not test. The text now derives it from the kinetic term of Section 6.3 and from $\mathcal W$ of one sector.
   It is entered as the assumption OC-HALF, and the text says that the programs impose it.
5. "Saddle point" needed a stable direction, which was not computed with the zeugon mass free. The text now says "a
   stationary point that is not a minimum".
6. "Parity stays unbroken" was broader than the linear tests. The text now says that no linear instability towards
   breaking parity is found, and that a vacuum with unequal gaps is not excluded by these tests alone.
7. The ladder part of OP01 holds by the block structure of the chiral basis. It is now described as a check of the
   chirality counting (Feynman vertex, massless lines). The ledger also says that the gaps were real and positive.
8. The check OC01-rs, a consistency check of shared code, was cited for the separation of the sectors. It has moved
   to OC-NUM.
9. Python computes only the eigenvalue of the unpaired sector. OC-STAB now says that the eigenvalues of the paired
   vacuum come from Rust only.
10. The Python check shares the energy formula, the Pagels-Stokar formula and the halving with Rust. The text now
    says that the agreement checks the numerics, not these inputs.
11. The summary in Section 1 lacked "within $V_{\rm CJT}$, with zero Dirac masses"; this has been added. The reviewer
    also asked for $-0.776$ instead of $-0.775$. This was NOT changed: §19 item 12 records that $-0.7756$ is rounded
    towards the inside of the window, so the stated window lies inside the computed one.
12. The Section 9 row now says $V_{\rm one}/V_{\rm paired}=0.530$ (Feynman), $0.531$ (Landau).
13. The ledger entry MA-BREAK2 gives the PQ charge of $\Delta_{LL}$ as $+2$, while Section 2 rotates by the opposite
    angle. A sentence in Section 2 now states that both conventions describe the same rotation. The papers document
    names its convention and gives the combination in the other one ($\mathrm{PQ}+2\zeta$).

Nothing was recomputed. Every number is unchanged except the rounding in item 1.

# 22. Revision 11: the superfluid of one dark spinor field (2026-12-09)

**What changed.** [Def] The document was rewritten from the beginning on the one-field model of Stage 2, revision 9.
Nothing of revisions 1 to 10, which described the withdrawn two-field model, is used; they remain in the history of the
repository.

**Programs and reports.** [Def]

- code/python/onefield_superfluid.py and code/wolfram/onefield_superfluid.wl: checks SF01 to SF08, SF10, SF11, 10 of 10
  in each (claim OF-SF); reports reports/onefield_superfluid_python.txt, reports/onefield_superfluid_wolfram.txt and the
  table reports/onefield_superfluid_table.txt.
- code/python/onefield_window.py and code/wolfram/onefield_window.wl: check SF09, 1 of 1 in each (claim OF-SFWIN);
  reports reports/onefield_window_python.txt, reports/onefield_window_wolfram.txt.
- code/python/onefield_cjt.py, code/wolfram/onefield_cjt.wl (OF-CJT) and code/python/onefield_j5.py,
  code/wolfram/onefield_j5.wl (OF-J5), from the same day.
- Figures figures/onefield/fig_potentials.pdf, fig_cjt_gaps.pdf, fig_critical_lines.pdf and fig_cjt_hat.pdf, made by
  code/wolfram/onefield_figures.wl.

**Decisions of the author.** [Def] On 2026-12-09: one dark spinor field; charges $q_{\rm L}=2$, $q_{\rm R}=1$; keep the
axion and the massive zeugon (no continuous custodial group); the contact term $J\!\cdot\!J$.

**Cited works.** [Def] Cornwall, Jackiw and Tomboulis, Phys. Rev. D 10, 2428 (1974) (LIT-CJT, added to the ledger);
Pagels and Stokar, Phys. Rev. D 20, 2947 (1979) (LIT-PAGELS); Preskill, Ann. Phys. 210, 323 (1991) (LIT-PRESKILL1991).

**Not yet done.** [Def] An independent audit of revision 11; a Rust version of the programs.

**Rust version of the one-field superfluid (2026-12-09).** [Def] `code/rust/onefield_superfluid/src/main.rs` (standard
library only) repeats SF01 to SF08, SF10 and SF11 of `code/python/onefield_superfluid.py` with the same grid, kernels and
iterations, and adds SF12, which compares the 36 entries $\Delta_{\rm L}$, $\Delta_{\rm R}$, $M_\zeta$, $F_{\rm L}$, $F_{\rm R}$,
$f_a$ of the six rows with the Python table; the largest difference is $5\times10^{-7}$, below the printed six decimals
[C:OF-SF]. In SF05 the Feynman-gauge vacuum is found with the opposite sign of $\Delta_{\rm R}$; the two signs have the same
energy because, without the six-field term, the phases of $D_{\rm L}$ and $D_{\rm R}$ are independent [Def]. Command:
`cargo run --release --manifest-path code/rust/Cargo.toml -p onefield_superfluid`; report
`reports/onefield_superfluid_rust.txt`, 11/11 PASS, run time under one second. No build warnings.

**Rust versions of the coupling window and the mean-field phases (2026-12-09).** [Def] SF09 (the window of couplings in
which HS and KS in both gauges give both gaps) is now also in `code/rust/onefield_superfluid` (12/12 PASS), and OP01 to OP03
(the mean-field phases) in `code/rust/onefield_checks` (17/17 PASS); both reproduce the Python results exactly, for example
the same eight points of the window and $16\pi^2V=-0.0446175503$ for both minima of OP03 [C:OF-SFWIN] [C:OF-PHASES].

**Rust version of the CJT phases and the current-current terms (2026-12-09).** [Def] `code/rust/onefield_cjt/src/main.rs`
repeats OC01 to OC04 of `code/python/onefield_cjt.py` and OJ01 to OJ04 of `code/python/onefield_j5.py`; the Fierz
identities are recomputed with a Grassmann algebra written in Rust. Every report line agrees with the Python one, for
example the phase boundaries at $k_D=1.40$ (Feynman) and $1.34$ (Landau) and the degenerate energy $-0.0350782334$ of OJ02
[C:OF-CJT] [C:OF-J5]. Command: `cargo run --release --manifest-path code/rust/Cargo.toml -p onefield_cjt`; report
`reports/onefield_cjt_rust.txt`, 8/8 PASS, run time under one second. With this every one-field claim has a Rust version.
