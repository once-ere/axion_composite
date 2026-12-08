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

* The pole mass of the CJT quasi-particle, the CJT amplitude mode, the width of the KS amplitude mode in set R, the
  vertex corrections to the axion mass, corrections beyond the ladder, pair channels with $J\ge3$, the physical value
  of the cutoff and the coupling to gravity are NOT COMPUTED, and the document says so.
* The kinetic coefficient of the modulus of the pair field is an assumption at leading order (ledger entry AS-DERIV);
  the KS amplitude masses depend on it.
* Several claims rest on one language only (for example CS-KSBOUND in Rust, CS-EFT in Wolfram); none of them is a
  negative claim.
* The independent audit of the document by a separate reviewer is recorded when done.
