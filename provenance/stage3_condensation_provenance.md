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
a half minutes; no stage came near the limit of 360 seconds.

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

**Why.** A separate reviewer, who saw only the two documents and the claims ledger, reported errors and warnings in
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
