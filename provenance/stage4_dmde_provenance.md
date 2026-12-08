---
title: "Provenance of the Stage 4 document (dark matter and dark energy)"
subtitle: "How the document on the dark-matter and dark-energy identifications and the cosmological constant was made"
date: "2026-12-08"
gate: process
---

# 1. What this provenance covers

This file records how the document *Dark matter and dark energy from the superfluid of dark spinors* (files
`docs/stage4_dmde.md`, `.tex`, `.pdf`) was produced: the request it answers, the programs whose checks it cites, the
commands, the order of the work, the decisions and the limits. Every physics statement of the document carries a tag;
every computed tag names a claim of the claims ledger `ledger/claims.csv`, and every check named by such a claim is
marked PASS in a report in `reports/`. The build gate `code/scripts/claims_gate.py` enforces this.

# 2. The request

Task item 3 (analyse all viable identifications of dark matter and dark energy; change the potential or the group if
none is viable) and task item 6 (dark matter and dark energy again; combine the condensation energy with the
zero-point energy of quantum field theory to estimate the cosmological constant).

# 3. Programs, commands and reports

All commands are run from the top folder of the project.

* `code/rust/dmde/src/main.rs` (Rust, CVODE backward-differentiation solver of the project's pure-Rust SUNDIALS port):
  the observed dark-energy density, the vacuum-energy budget, the shape of the axion potential, misalignment (adiabatic
  constant, anharmonic factors, required decay constant), axion quintessence with the Friedmann equation, the
  Boltzmann freeze-out of the quasi-particles, the dark radiation, the self-interaction and the width of the amplitude
  mode. Command: `cargo run --release --manifest-path code/rust/Cargo.toml -p dmde`.
  Output: `reports/dmde_rust.txt` (15 checks PASS) and the tables in `data/dmde/`. Run time about 2 seconds.
* `code/wolfram/dmde_check.wl` (Wolfram Language, NDSolve with Method -> {"IDA"}): independent integration of the
  misalignment equation, the quintessence equation and the Boltzmann equation, and the vacuum budget.
  Command: `wolframscript -file code/wolfram/dmde_check.wl`. Output: `reports/dmde_wolfram.txt` (7 checks PASS).
  Run time about 3 seconds.
* `code/python/dmde_check.py` (Python, standard library only): independent check of every result that needs no
  differential equation. Command: `python3 code/python/dmde_check.py`. Output: `reports/dmde_python.txt`
  (10 checks PASS). Run time below one second.
* `code/wolfram/dmde_figures.wl` (Wolfram Language): the five figures of `figures/dmde/` from the tables of
  `data/dmde/`, in the Okabe-Ito colours, which colour-blind readers can distinguish.
  Command: `wolframscript -file code/wolfram/dmde_figures.wl`. Run time about 5 seconds.
* `code/scripts/build_docs.sh` (Bash, Python, XeLaTeX): gate and build.
  Command: `bash code/scripts/build_docs.sh docs/stage4_dmde.md`.

Versions: Python 3.15.2; rustc 1.100.1; WolframScript 1.14.0 with Wolfram Language 15.0.1 (Mac OS X, ARM, 64 bit);
XeTeX of TeX Live 2026. No stage came near the limit of 360 seconds.

The cited numbers were read from the sources named in the ledger: the Review of Particle Physics (2024), Table 2.1;
the Planck 2018 cosmological-parameter paper, abstract; the DESI DR2 paper arXiv:2503.14738 (version 3), Eq. (28);
and the abstracts of the papers on the Lyman-alpha bound, the phase-space bound, the Bullet Cluster, the Born
cross-section and the calibration of the thermal relic.

# 4. Order of the work

The programs were written and run before the document. Changes made after a program run and before the document:

* The check of the dark radiation (DM07) was moved before the quasi-particle check (DM06), so that DM06 picks the
  largest scanned temperature ratio that the bound on $N_{\rm eff}$ allows ($\xi=0.5$) instead of a fixed value.
* The quintessence check (DE05) was extended to translate the smallest decay constant that admits dark energy,
  $0.5\,M_{\rm Pl}$, into a cutoff ($10.40\,M_{\rm Pl}$).
* The Wolfram Boltzmann integration first returned Indeterminate values (an exponential underflowed inside a
  logarithm), and an extrapolation made the check pass without a valid solution. The equation was rewritten with a
  logarithm of a sum of exponentials; the check now passes on a valid solution.
* Two Python checks (DP09, the Standard Model in the vacuum budget; DP10, the size of the vacuum energy at the cutoffs
  of the two dark-matter scenarios) were added because the document states these numbers; ledger entries DD-VACSM and
  DD-OVERSHOOT record them.

While the document was written, every quoted number was compared with the reports. The Born parameter
$\alpha_{\rm eff}M/M_\zeta=1.134$ of the self-interaction check was found to be of order one; the statement of ledger
entry DD-QP was extended with it, and the document says that the Born formula is only an estimate and that a resonant
enhancement is NOT COMPUTED. The relative deviation of the harmonic misalignment check is $2.9\times10^{-7}$ in Rust and
$2.6\times10^{-6}$ in Wolfram; the document states the common bound $3\times10^{-6}$.

# 5. Decisions

* **The scale of the dark sector.** Stage 3 gives every quantity in units of the cutoff. Stage 4 fixes the cutoff in
  each scenario by requiring one particle to be all of the dark matter; it does not fix it otherwise.
* **The zero-point energy.** It is counted for massless degrees of freedom with the same three-momentum cutoff as the
  condensation (assumption AS-ZPCUT); a covariant regularization would change the coefficient and possibly the sign.
* **Dark energy.** No identification is viable. The task says to change the potential or the group if no
  identification is viable; since two dark-matter identifications are viable, the model was kept, and the document
  states that dark energy is not explained and that the cosmological constant needs a bare term. Multi-axion
  constructions that could raise the effective decay constant are listed as NOT COMPUTED.
* **Thermal history.** The dark sector is given its own temperature (assumption AS-DARKT), because a dark sector as hot
  as the Standard Model is excluded by $N_{\rm eff}$.

# 6. Limits

* Axion production by strings and domain walls, the relic density of the axion in the quasi-particle scenario, the
  decays and relic density of the zeugon, annihilation beyond the s-wave form, non-perturbative self-interaction,
  gravitational production, the temperature of the dark phase transition and any cancellation mechanism for the
  vacuum energy are NOT COMPUTED, and the document says so.
* Four claims rest on one language only (DD-ZP1, DD-VACSM and DD-OVERSHOOT in Python; DD-ZEUGHEAVY in Rust); none
  of them is a negative claim. The negative claims
  (the vacuum energy cannot be the dark energy; the axion cannot be the dark energy; the amplitude mode cannot be the
  dark matter) rest on DD-VAC (three languages), DD-PLANCKF and DD-AMPW (two languages each).
* The document has not yet been audited independently; the audit is recorded here when done.
