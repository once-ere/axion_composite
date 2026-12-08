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

All commands are run from the top folder of the project. The numbers of checks and the run times are those of
revision 4.

* `code/rust/dmde/src/main.rs` (Rust, CVODE backward-differentiation solver of the project's pure-Rust SUNDIALS port):
  the observed dark-energy density, the vacuum-energy budget, the shape of the axion potential, misalignment (adiabatic
  constant, anharmonic factors, required decay constant), axion quintessence with the Friedmann equation, the
  Boltzmann freeze-out of the quasi-particles with a separately conserved dark entropy, the dark radiation, the
  self-interaction, the heavy quasi-particles of the axion scenario, the ranges over the scenarios and the width of
  the amplitude mode. Command: `cargo run --release --manifest-path code/rust/Cargo.toml -p dmde`.
  Output: `reports/dmde_rust.txt` (29 checks PASS) and the tables in `data/dmde/`. Run time about 10 seconds.
* `code/wolfram/dmde_check.wl` (Wolfram Language, NDSolve with Method -> {"IDA"}): independent integration of the
  misalignment equation and of two quintessence solutions; the freeze-out written again from the physics as a
  differential-algebraic system in the logarithm of the scale factor, with $\ln Y$, $\ln T$ and $\ln T_{\rm d}$ as
  unknowns and the two entropy conservation laws as algebraic equations; the free-gas thermodynamics from the series in
  Bessel functions; the vacuum budget. Command: `wolframscript -file code/wolfram/dmde_check.wl`.
  Output: `reports/dmde_wolfram.txt` (13 checks PASS). Run time about 12 seconds.
* `code/python/dmde_check.py` (Python, standard library only): independent check of every result that needs no
  differential equation, and semi-analytic limits of the others (the harmonic limit of misalignment, the equilibrium
  abundance of the heavy quasi-particles, the fit of the relic density). Command: `python3 code/python/dmde_check.py`.
  Output: `reports/dmde_python.txt` (19 checks PASS). Run time below one second.
* `code/wolfram/dmde_figures.wl` (Wolfram Language): the six figures of `figures/dmde/` from the tables of
  `data/dmde/`, in the Okabe-Ito colours and with distinct line styles, which colour-blind readers can distinguish.
  Command: `wolframscript -file code/wolfram/dmde_figures.wl`. Run time about 5 seconds.
* `code/scripts/build_docs.sh` (Bash, Python, XeLaTeX): gate and build.
  Command: `bash code/scripts/build_docs.sh docs/stage4_dmde.md`.

Versions: Python 3.15.2; rustc 1.100.1; WolframScript 1.14.0 with Wolfram Language 15.0.1 (Mac OS X, ARM, 64 bit);
XeTeX of TeX Live 2026. No stage came near the limit of 360 seconds.

The cited numbers were read from the sources named in the ledger: the Review of Particle Physics (2024), Table 2.1;
the summary entries of the top quark and the $W$, $Z$ and Higgs bosons in pdgLive (2026 release); the Planck 2018
cosmological-parameter paper, abstract and Table 2 (the redshift of last scattering, $1089.92\pm0.25$ for
TT,TE,EE+lowE+lensing); the DESI DR2 paper arXiv:2503.14738 (version 3), Eq. (28); the fit of the relic density in
G. Steigman, B. Dasgupta and J. F. Beacom, Physical Review D 86, 023506 (2012), Eq. (25); the Standard Model value
$N_{\rm eff}=3.0440\pm0.0002$ in J. J. Bennett et al., Journal of Cosmology and Astroparticle Physics 04 (2021) 073,
abstract; the plateau values of $g_*$ in Kolb and Turner, *The Early Universe*, Chapter 3; and the abstracts of the
papers on the Lyman-alpha bound, the phase-space bound, the Bullet Cluster and the Born cross-section.

# 4. Order of the work

The programs were written and run before the document. Changes made after a program run and before the document,
in revision 3 and earlier:

* The check of the dark radiation (DM07) was moved before the quasi-particle check (DM06), so that DM06 picks the
  largest scanned temperature ratio that the bound on $N_{\rm eff}$ allows instead of a fixed value.
* The quintessence check (DE05) was extended to translate the smallest decay constant that admits dark energy,
  $0.5\,M_{\rm Pl}$, into a cutoff ($10.40\,M_{\rm Pl}$).
* The Wolfram Boltzmann integration first returned Indeterminate values (an exponential underflowed inside a
  logarithm), and an extrapolation made the check pass without a valid solution. The equation was rewritten with a
  logarithm of a sum of exponentials; the check then passed on a valid solution.
* Two Python checks (DP09, the Standard Model in the vacuum budget; DP10, the size of the vacuum energy at the cutoffs
  of the two dark-matter scenarios) were added because the document states these numbers.

The order of revision 4 is recorded in Section 8.

# 5. Decisions

* **The scale of the dark sector.** Stage 3 gives every quantity in units of the cutoff. Stage 4 fixes the cutoff in
  each scenario by requiring one particle to be all of the dark matter; it does not fix it otherwise.
* **Which method is used where.** The decay constant and the zeugon mass are taken from CJT, which keeps the momentum
  dependence of the pair amplitude; the quasi-particle mass and the amplitude mode are taken from HS, whose constant
  pair amplitude gives the pole mass exactly. The spread is computed: with $\Sigma(0)$ as an estimate of the mass the
  cutoff of the quasi-particle scenario is 14 per cent lower (checks DM15 and WD09).
* **The zero-point energy.** It is counted for massless degrees of freedom with a three-momentum cutoff of the same
  numerical value as the four-momentum cutoff of the condensation (assumption AS-ZPCUT); a covariant regularization
  would change the coefficient and possibly the sign, and the document says that its statements about the sign hold
  under this assumption only.
* **Dark energy.** No identification is viable on the computed range. The task says to change the potential or the
  group if no identification is viable; since two dark-matter identifications are viable, the model was kept, and
  the document states that dark energy is not explained and that the cosmological constant needs a bare term.
  Multi-axion constructions and a hilltop start are listed as NOT COMPUTED.
* **Thermal history of the quasi-particle scenario.** The dark sector has its own temperature and its own conserved
  entropy (assumption AS-DARKT). The ratio $\xi_h=T_{\rm d}/T$ is defined at a hot epoch at which the dark sector is
  uncondensed ($g_{\rm d}=9$) and the Standard Model has $g_{*s}=106.75$; afterwards $T_{\rm d}/T$ follows from the
  entropy relation, and the Boltzmann equation carries the factor $1+\tfrac13\,d\ln g_{\rm ds}/d\ln T_{\rm d}$.
* **Thermal history of the axion scenario.** The stable quasi-particles of this scenario are so heavy that a thermal
  dark sector would overclose the universe; the scenario therefore assumes a dark sector that was never thermal above
  $T_{\rm d}=M/57$ (assumption AS-NOTHERM, revision 4), which excludes the post-inflation case. Revision 5 (Section 9)
  tightens the assumption to $T_{\rm d}\le M_\zeta/54.6=M/154$, the bound that the stable zeugon sets. The column of the post-inflation
  decay constant in `data/dmde/misalignment_F_required.csv` is still written by the Rust program, as a record, but the
  document does not use it.

# 6. Limits

* The isocurvature constraint of the pre-inflation axion, a hilltop start of axion quintessence, the relic density of
  the axion in the quasi-particle scenario, the relic density of the stable zeugon (revision 5; its decays in
  revision 4), kinetic misalignment, the dark radiation of the axion scenario, the quasi-particle mass at the bound of
  the Atacama Cosmology Telescope (revision 5), annihilation between the two
  quasi-particle species and beyond the s-wave form, a resonant enhancement of the self-interaction, the pole mass of
  the momentum-dependent CJT amplitude, thermal corrections to the masses, gravitational production and any
  cancellation mechanism for the vacuum energy are NOT COMPUTED, and the document says so.
* Every claim computed for this document is checked in at least two languages. The four claims that were checked in
  one language in revision 3 now have a second check: DD-ZP1 (DE07 in Rust), DD-VACSM (DE08 in Rust), DD-OVERSHOOT
  (DE06 in Rust) and DD-ZEUGHEAVY (DP11 in Python). Five results of the condensed phase that the document uses were
  checked in one language in Stage 3 (CS-EFT, CS-FAX and CS-ANGLE in Wolfram; CS-CJTAX in Python; MC-WINDOW in Rust);
  Section 9 of the document lists them.
* Revision 3 of the document was audited independently (round 3, verdict "not accepted"). Revision 4 answers every
  finding (Section 8); it has not yet been audited.

# 7. Revision within revision 3 of Stages 2 to 4

**Why.** Round 2 of the independent audit covered the model and the condensation documents. Its findings on the
names of the axion variables, on the anomalies of the Peccei-Quinn rotation, and on numbers without tags also apply
to this document. This document was therefore revised with them. For this document it is the first revision.

**Changes of the text.**

* The axion potential is introduced through the axion phase $\theta_{\rm ax}$ (half the difference of the phases of
  the left-handed and right-handed parts of the pair condensate). The shifted variable is
  $\theta=\pi/2-\theta_{\rm ax}$ [C:CS-ANGLE], and $\psi=\theta-\pi/2=-\theta_{\rm ax}$. The symbol table gives one
  row to each.
* The bare mass is stated to be the only source of the axion potential: instanton and Pontryagin-density effects
  through the anomalies of the PQ rotation are left out (new assumption AS-NOINST, also listed among the
  assumptions).
* "The potential is negligible at early times" was replaced by the physical reason: while the Hubble rate is much
  larger than the axion mass, the friction of the expansion holds the field at its initial value.
* Two sentences with numbers received their tags (DD-QUINT; CS-SETA and DD-QP for the decay constant at the cutoff
  of $\xi=0.5$).
* The bare $\Omega$ (relic density of one species) was added to the symbol table.
* The figure labels now use the symbols of the document: $m_{\rm ax}$, $M_{\rm Pl}$, $H_0$, $T_{\rm d}$, $w_0$,
  $w_a$, $\Delta N_{\rm eff}$, $\rho_{\rm DE}$ and the cutoff $\Lambda_{\rm UV}$. "Two standard deviations" is
  written in words, as in the text. Command: `wolframscript -file code/wolfram/dmde_figures.wl`.

No new computation was needed. The checks of this document were run again with the other programs of Stages 2 to 4,
and all passed.

**Build.** `bash code/scripts/build_docs.sh docs/stage4_dmde.md`: gate 0 problems, 12 pages, no overfull line.

# 8. Revision 4

**Why.** Round 3 of the independent audit did not accept revision 3 of this document. It found errors in the bare
mass of the axion scenario, in the count of the dark degrees of freedom behind $\Delta N_{\rm eff}$, in the use of one
temperature ratio at two epochs, and in the stated ranges of the vacuum-energy overshoot and of the cutoff; it found
the freeze-out multiplicity unstated, the dark-energy conclusion extended beyond the scan, conditions missing from
both dark-matter identifications, assumptions missing from the list, the two-language rule broken, and many notions
undefined. Revision 4 rewrites the document.

**Order of the work.** The programs were extended first, then run, then the document was written from their reports.

1. Rust: the freeze-out with a separately conserved dark entropy (hot-epoch ratio $\xi_h$, entropy relation,
   free-gas thermodynamics of the condensed phase, the factor of the Boltzmann equation), four two-state species,
   the calibration against the fit of Steigman, Dasgupta and Beacom, $\Delta N_{\rm eff}$ with $g_{\rm d}=9$, the heavy
   quasi-particles of the axion scenario, the ranges over the scenarios, the smallest initial angle, the largest
   $F/\Lambda_{\rm UV}$ of a constant pair amplitude, the free-particle $g_*$ at the oscillation temperature, the
   zero-point integral and the Standard Model vacuum energy as second languages, and the bookkeeping of the solver
   (checks DM05 to DM16, DE06 to DE09). The calibration of revision 3 printed 0.1138 and compared it with "about
   0.12", a number that the program did not compute and the document did not cite. Revision 4 compares the solver
   with the cited fit itself, which gives 0.1092 at this mass and cross-section; the solver gives 0.1092, a deviation
   of 0.04 per cent [C:DD-BOLTZCAL]. The shift from 0.1138 to 0.1092 was not traced to a single change, because the
   freeze-out solver was rewritten as a whole for revision 4.
2. Wolfram: the independent differential-algebraic formulation (checks WD06 to WD12).
3. Python: checks DP11 to DP19; DP01 now prints $\Omega_{\rm r}$.
4. The document was rewritten, the claims ledger updated (new computed claims DD-MULT, DD-XIEVOL, DD-HEAVYQP,
   DD-PSIMIN, DD-FMAX, DD-MRATIO, DD-LAMRANGE, DD-GSTAR, DD-TDREC, DD-QPCJT, DD-FREEGAS, DD-SOLVER; new cited claims
   CI-PDGMASS, CI-ZSTAR, CI-NEFFSM; new assumptions AS-SUBPL, AS-ZEQ, AS-AXREL, AS-MASST, AS-NOTHERM; corrected
   CI-WIMPCAL), and the gate and the build run.

**Problems met.**

* The first Wolfram calibration gave $\Omega h^2=0.058$: the IDA solve of the second segment failed its error test
  at $N=4.336$ with accuracy and precision goals 12 and 10, and returned a solution that stopped there. The solver
  wrapper now retries with goals 11 and 9, then 10 and 8, requires every solution to reach the end of its interval,
  and counts the solves, the loosened solves and the failures (WD12: 16 solves, 1 loosened, 0 failed). The
  calibration then agrees with Rust (0.10917 against 0.1092).
* Python check DP14 first stopped on a parse error (the Rust report prints $x=1$, not $1.0$); the pattern was
  corrected.
* While the document was written, five statements were found to rest on program output that no check asserted: the
  lowest equation of state today among the quintessence solutions with $m_{\rm ax}\ge4H_0$ and the smallest decay
  constant with a solution (new checks DE10 in Rust and WD13 in Wolfram); the location of the smallest $\chi^2$
  (added to DE04); the fraction one part in 651 of the condensation in the vacuum energy (added to DE02 and DP02);
  and the bare mass and the zeugon mass at $m_{\rm ax}=10^{-5}$ eV (added to DM10 and DP12). The programs were
  extended and run again before these sentences were written.
* The agreement of the three free-gas methods was first written as $2\times10^{-11}$, which is the agreement of the
  Bessel series with the Rust quadrature only. Simpson's rule in Python agrees with Rust to $1.6\times10^{-7}$, and the
  document now gives both.
* The Markdown converter numbered the appendices 10 and 11. It now switches LaTeX to appendix numbering at the first
  heading "Appendix A.", so the appendices print as A and B in every document of the project.

**The findings of round 3 that concern this document, and the changes.**

| finding | change | checks |
|:--|:--|:--|
| A1 bare mass | 28.6 orders of magnitude below the cutoff at $10^{-5}$ eV; 19.8 to 46.8 over the computed range | DM10, DP12 |
| A2 count of degrees of freedom | $g_{\rm d}=9$ at the hot epoch; $\Delta N_{\rm eff}=0.5012\,\xi_h^4$; $\xi_h\le0.8691$ | DM07, DP07, WD07 |
| A3 one ratio at two epochs | $\xi_h$ defined at the hot epoch; entropy relation; Boltzmann factor; $T_{\rm d}/T$ at freeze-out | DM13, DP19, WD06 to WD10 |
| A4 multiplicity | four two-state species with $g=2$; the total-yield form gives the same relic | DM14, WD06, DP15 |
| A12 steps of $g_*$ | positions stated; free particles change $F$ by $-0.882$ per cent | DM12, DP16 |
| A13 small numbers | two standard deviations above the measured value; one part in 651; $\Omega_{\rm r}h^2$ | DE02, DP02, DM00, DP01 |
| B3 two-language rule | clause for absence by argument; second languages added; list of one-language results | DE06, DE07, DE08, DP11 |
| B10, B13 | anti-de Sitter derived in the text; every statement tagged | gate |
| C1, C3, C4, C5 | sign convention of the axion field; gap and pair amplitude; set A inside a window; which method is used where | DM15, WD09 |
| C2 symbols | renames listed in the MASTER registry of symbols; symbol table with one meaning per symbol | none |
| D3 pedagogy | definitions in the text and in Appendix A; derivations of $n/s$, $\Delta N_{\rm eff}$, $\Gamma_\sigma$, the anti-de Sitter sign and the bound on $F/\Lambda_{\rm UV}$; scan values; DESY5 | DE09, DP17 |
| E1 dark-energy conclusion | "on the computed range"; analytic bound $27.39\,H_0$; hilltop start NOT COMPUTED; AS-ZPCUT named in the headline | DE09, DP17, DE10, WD13 |
| E2 axion conditions | $\psi_i$ in the headline; $\psi_i>0.0147$ at the bound; heavy quasi-particles; post-inflation excluded; isocurvature NOT COMPUTED; 101 computed masses | DM03, DM09, DP13, DM11, DP18, WD08 |
| E3 quasi-particle conditions | three conditions stated; $\mathcal Z\to aa$ excluded by an argument | none |
| E4 ranges | $2\times10^{63}$ to $2\times10^{116}$; cutoff at least $10^{13}$ GeV for $m_{\rm ax}\le1$ eV | DE06, DP12, DM10 |
| E5, E7, E8 | missing assumptions listed; "using $\Sigma(0)$ as an estimate"; $\chi^2$ an indicator only | none |

**Build.** `bash code/scripts/build_docs.sh docs/stage4_dmde.md`: gate 0 problems, 19 pages.

# 9. Revision 5 (after the comparison with the seven papers of task item 9)

**Why.** The author asked that the seven papers named in task item 9 be read before any further work, because the
earlier work might contain errors that these papers expose. The papers were read in full; the paper of J. E. Kim
(1985), which has no free text, was replaced by the paper that the author placed in the folder for it (input I36).
Every possible error of Stages 2 to 5 was then listed against the papers, and each item was verified separately by a
reviewer that saw the documents, the claims ledger and the paper, and was asked to refute the item. The order was:
programs first, then their reports, then the sentences.

**The confirmed items that concern this document, and the changes.**

1. The zeugon was left NOT COMPUTED as dark matter, and its decays into three or more axions were open. Charge
   conjugation is a symmetry of the model under which the zeugon is odd and the axion and the amplitude mode even, and
   every other odd state is heavier, so the zeugon is stable [SP-CPARITY, SP-CVAC, SP-LRDEC, SP-ZSTABLE]. Section 7
   says so; Sections 1 and 8 list the zeugon as a stable dark-matter component whose relic density is NOT COMPUTED.
2. A stable zeugon tightens the thermal bound of the axion scenario: zeugons that start at their equilibrium abundance
   and do not annihilate leave at most the observed density only for $T_{\rm d}\le M_\zeta/54.64=2.813\times10^{11}$ GeV
   $=M/153.7$, against $M/56.711$ for the quasi-particles [SP-ZRELIC]. Assumption AS-NOTHERM now reads $M/154$ in
   Sections 1, 4 and 9, and assumption AS-ZEQ of the quasi-particle scenario now requires that the stable zeugons
   annihilate.
3. The quark-mass analogy of Section 4 was misleading: the axion mass here is about twice the bare mass whatever the
   decay constant [CS-AXMASS], and the bare masses enter the potential first at second order [SP-MASSTERM]. The
   analogy was replaced by these statements.
4. Section 4 adds the quality of the Peccei-Quinn symmetry (bounds at the four benchmark masses [SP-QUALITY], the
   assumption [AS-PQQUAL], the citation of the axion quality problem [LIT-CGP2023]), the domain-wall number one
   [SP-PERIOD, SP-MASSTERM, SP-NDW], the start of the misalignment at rest as an assumption [AS-NOKICK] with kinetic
   misalignment NOT COMPUTED, and the equal masses as an assumption with the result for unequal masses [AS-EQMASS,
   SP-MASSPROD]. Section 1 states that the axion is an axion-like particle, not the axion of quantum chromodynamics
   [SP-NOQCD].
5. Section 6 adds the measurement of the Atacama Cosmology Telescope, $N_{\rm eff}=2.86\pm0.13$ [CI-ACTNEFF], which by
   the rule of the document gives $\xi_h\le0.6240$ [SP-ACTXI] and excludes the computed solutions at $\xi_h=0.8691$ and
   $0.7$; the quasi-particle mass at the new bound is NOT COMPUTED, because the Boltzmann solvers were not run again.
   It also says that the assumed annihilation cross-section is an estimate, since the quasi-particles couple to the
   axion with a strength of about $M/F$, $4.14$ in HS and $4.84$ in CJT [CS-SETA], larger than one.
6. Section 9 lists the new assumptions AS-EQMASS, AS-PQQUAL, AS-NOKICK and AS-NOSAME and the new items NOT COMPUTED;
   Appendix A defines charge conjugation, the domain-wall number, kinetic misalignment, an axion-like particle and the
   axion quality problem; Appendix B lists $m_1$, $m_2$, $\Delta_{\rm LL}$, $\Delta_{\rm RR}$, $N_{\rm DW}$ and $c_{\rm PQ}$.
   Charge conjugation is written in words, because $C$ is the adiabatic constant in this document.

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

**Build.** `bash code/scripts/build_docs.sh docs/stage4_dmde.md`: gate 0 problems, 22 pages, no overfull line.
