---
title: "Provenance of the explanation of the remark that the axion works as dark matter through misalignment"
subtitle: "The request, its pause and resumption, the programs and their checks, the order of the work, the two independent audits and their corrections, the decisions, the errors found and corrected, and the limits"
date: "2026-12-08"
gate: process
---

# 1. What this provenance covers

This file records how the document *What it means that the axion works as dark matter through misalignment* (files
`docs/misalignment.md`, `.tex`, `.pdf`) was produced: the request that it answers and the remark that it explains;
the programs whose checks it cites and the commands that ran them; the order of the work; the two independent audits
of the document and the corrections that answered them; the decisions; the errors that were found and how each was
corrected; the limits of the document; and its build and commit. It also covers the records of the two audits,
`audit/misalignment_audit_round1.md` and `audit/misalignment_audit_round2.md`, each with a `.tex` and a `.pdf`. They
give the instructions of each audit in full, every finding in the words of its reviewer, and what was done about each
finding; what matters of them for the history of the document is stated here, in Sections 5 and 7.

Every physics statement of the document carries a tag, which Section 4 explains; every tag that names a computed
claim names an entry of the claims ledger `ledger/claims.csv`, and every check named by such an entry is marked PASS
in a report in the folder `reports/`. The build gate `code/scripts/claims_gate.py` enforces this. All times are
Pacific Standard Time (PST) on 2026-12-08 unless another date is given. The document, its programs, the records of its
audits and this provenance were written by an automated assistant working for the author; it is called *the writer*
below. Appendix A lists the symbols that this provenance uses, and Appendix B states in short each entry of the claims
ledger that it names.

# 2. The remark, the request, the pause and the resumption

**The remark.** At 19:42 on 2026-12-07 the writer reported to the author the first results of the program of Stage 4
(dark matter and dark energy). One line of that report read: "Dark matter: the axion works as dark matter through
misalignment."

**The request.** At 05:46 on 2026-12-08 the author wrote, verbatim:

> NOW, explain, clearly and correctly and in detail, the meaning of your remark "Dark matter: the axion works as dark
> matter through misalignment."; create a provenance and written doc for your answer

**The pause.** At 06:09 on 2026-12-08 the author wrote, verbatim:

> pause the "NOW, explain, clearly and correctly and in detail, the meaning of your remark "Dark matter: the axion
> works as dark matter through misalignment."; create a provenance and written doc for your answer" NOW

The work on the explanation was set aside, and the reading of the seven papers of task item 9, which the author had
asked to come first, went ahead. No file of the explanation was committed before the pause.

**The resumption.** At 19:36 on 2026-12-08 the author wrote, verbatim:

> The misalignment explanation must be resumed; it is currently paused

The writer then updated its handoff notes so that they no longer called the explanation paused, put it first in its
queue of work, and wrote the programs, the figures, the document and this provenance. On disk, the crate of the Rust
program was created at 19:47 and its source at 19:59, the Wolfram Language check at 20:07, the Python check at 20:11,
the program of the figures and the figures at 20:15, the document at 20:32, this provenance at 20:52, and the records
of the two audits at 22:16 and 22:40. None of these files had been committed when this provenance was written.

**What the request asks.** The request asks for three things: an explanation that is clear, correct and detailed; a
written document; and a provenance. The project's rules add that the audience is first-year PhD students, that the
document must contain every equation, symbol and definition it uses, that every physics statement must cite a check or
say NOT COMPUTED, that every check comes from a program whose verified output precedes the sentence, that negative
claims need checks in two languages, that differential equations are integrated with CVODE or IDA and never with a
fixed-step method such as the fourth-order Runge-Kutta method, that every document has a `.md`, a `.tex` and a
`.pdf`, and that an independent reviewer who sees only the text and the claims ledger audits the document.

# 3. What the document had to establish

The remark compresses a chain of seven statements. The document derives each of them, and the programs check each of
them except the parts that are assumptions, which the document names: the field starts misaligned and at rest
[A:AS-NOTHERM] [A:AS-NOKICK]; it is frozen while the expansion rate is large [C:MS-FROZEN]; it is released when the
expansion rate falls to about the axion mass [C:MS-ONSET]; its average pressure is $0$ for a quadratic potential and a
small negative fraction of its energy for the actual potential [C:MS-PRESSURE]; it is a conserved number of axions at
rest, so its density falls as the inverse cube of the scale factor [C:MS-NUMBER]; that number gives the observed
density of dark matter for a decay constant below the reduced Planck mass [C:MS-RELIC]; and the axion is dark: it
interacts with the Standard Model only through gravity [A:AS-NOSM], it is too light to decay into two of the fermionic
quasi-particles of the superfluid or into two zeugons [C:MS-DECAY], and its scattering on itself is far too weak to be
seen [C:MS-SIDM]. The document also states the conditions under which the chain holds and lists what it does not
compute.

All the numbers of the misalignment itself were computed again by new programs written for this document, rather than
quoted from the dark-matter document of Stage 4, so that the explanation stands on its own; its other numbers come
from the computed claims of earlier stages and from the cited inputs that Section 4 lists.

# 4. Programs, commands and reports

**How the document marks its statements.** Every statement of physics in the document carries a tag in square
brackets. $[\mathrm{C}{:}\,X]$ cites the entry $X$ of the claims ledger whose status is "computed": programs produced
its numbers and checked them. $[\mathrm{R}{:}\,X]$ cites an entry whose status is "cited", taken from a publication;
$[\mathrm{A}{:}\,X]$ an entry whose status is "assumed"; and [Def] marks a definition, a convention or a standard
textbook derivation that is written out in full where it is used. The words NOT COMPUTED mark what the document does
not compute. The claims gate refuses to build a document in which a tag names no entry of the ledger or an entry of
another status, a computed entry names a check that no report marks PASS, a display equation has no tag, a sentence
with a decimal number or a power of ten has no tag, or a sentence that says that something "vanishes", "is zero" or
"is negligible" (and the like) has no tag of a computed entry with checks in at least two programming languages. A
process record such as this provenance is exempt from the rule on numbers only.

**The programs.** Three programs check the physics, in three languages, and a fourth draws the figures. Every run of
these programs was wrapped in an alarm that stops it after 340 s (`perl -e 'alarm shift; exec @ARGV' 340 <command>`),
below the limit of 360 s of the author's rule A5; the record of the work shows the alarm on every run of them.

| program | language and method | checks | runtime of the recorded run |
|:--|:--|:--|:--|
| `code/rust/misalign/src/main.rs` (crate `misalign` of the workspace `code/rust`) | Rust; the field equation integrated with the pure-Rust CVODE of the workspace (backward differentiation, variable order and step), relative tolerance $10^{-12}$, absolute tolerance $10^{-15}$, started at $\tau=10^{-3}$ from the power series | MS01 to MS13 | 0.5 s |
| `code/wolfram/misalign_check.wl` | Wolfram Language; the same equation integrated with `NDSolve` and the IDA method, precision goal 12 and accuracy goal 13, started at $\tau=10^{-3}$ from the power series; symbolic checks | MW01 to MW13 | 10.6 s |
| `code/python/misalign_check.py` | Python, standard library only; exact formulas, exact fractions, power series, complete elliptic integrals by the arithmetic-geometric mean and by quadrature, a Cauchy integral, Simpson quadrature of the exact matter-era solution; no differential equation is integrated | MY01 to MY12 | 0.13 s |
| `code/wolfram/misalign_figures.wl` | Wolfram Language; reads the data of the Rust program | the four figures | 5.2 s |

The commands, from the top folder of the project, each run under the alarm:

```
cargo run --release --manifest-path code/rust/Cargo.toml -p misalign
wolframscript -file code/wolfram/misalign_check.wl
python3 code/python/misalign_check.py
wolframscript -file code/wolfram/misalign_figures.wl
python3 code/scripts/claims_gate.py docs/misalignment.md
bash code/scripts/build_docs.sh docs/misalignment.md
bash code/scripts/build_docs.sh provenance/misalignment_provenance.md
bash code/scripts/build_docs.sh provenance/MASTER_symbols.md
bash code/scripts/build_docs.sh audit/misalignment_audit_round1.md
bash code/scripts/build_docs.sh audit/misalignment_audit_round2.md
```

The reports are `reports/misalign_rust.txt` (13 of 13 checks pass), `reports/misalign_wolfram.txt` (13 of 13) and
`reports/misalign_python.txt` (12 of 12). The recorded runs of the Rust and Wolfram Language checks are those of 21:47
and 21:48; the Python checks were run again at 23:04, in 0.13 s, and wrote the same report as their run of 21:48. The
Rust program writes the data files `data/misalign/field.csv` (the field, its energy and its equation of state up to
$\tau=40$), `halfperiods.csv` (averages over each half-period), `windows.csv` (averages over three windows of whole
oscillations), `matter.csv` (the matter era) and `relic.csv` (the decay constants at 121 masses from $10^{-24}$ eV to
$100$ eV). The figures are `figures/misalign/fig_ms_potential.pdf`, `fig_ms_field.pdf`, `fig_ms_eos.pdf` and
`fig_ms_relic.pdf`; they were last drawn at 23:04, from the data of the last run of the Rust program, and inspected.
The Rust crate was added to the members of the workspace in `code/rust/Cargo.toml`, which also changed
`code/rust/Cargo.lock`. The Rust program builds with no warning (a clean build at 22:59).

**The claims.** Fourteen computed claims were added to the ledger, each with checks in the languages named:

| claim | checks | languages |
|:--|:--|:--|
| MS-FROZEN | MS01, MW01, MY01 | Rust, Wolfram, Python |
| MS-BESSEL | MS02, MW02, MW03, MW12, MY01 | Rust, Wolfram, Python |
| MS-ONSET | MS03, MW04, MY10 | Rust, Wolfram, Python |
| MS-PRESSURE | MS04, MW06, MY03 | Rust, Wolfram, Python |
| MS-ANH | MY03, MS04, MY11, MW06 | Python, Rust, Wolfram |
| MS-NUMBER | MS05, MW05, MY02 | Rust, Wolfram, Python |
| MS-ANHFAC | MS06, MW05 | Rust, Wolfram |
| MS-MATTER | MS12, MW07, MY08 | Rust, Wolfram, Python |
| MS-EXPANSION | MS07, MW09, MY05 | Rust, Wolfram, Python |
| MS-RELIC | MS08, MS09, MW08, MY04, MY09 | Rust, Wolfram, Python |
| MS-SIDM | MS10, MW10, MY06 | Rust, Wolfram, Python |
| MS-DECAY | MS11, MW11, MY07 | Rust, Wolfram, Python |
| MS-OMEGAC | MS13, MW13, MY12 | Rust, Wolfram, Python |
| MS-GSTAR | MS13, MW13, MY12 | Rust, Wolfram, Python |

The first twelve were written with the draft of the document. After the first audit the check MW12 was added to
MS-BESSEL, and the checks MY11 and MW06 to MS-ANH, whose checks had been MY03 and MS04 only; MS-OMEGAC and MS-GSTAR,
with the checks MS13, MW13 and MY12, were added after the second audit.

**The assumptions and the changed entries.** Two assumptions were added: AS-GCONST, with the draft, and AS-ADIAB, after
the first audit. The statement of the assumption AS-NOTHERM changed twice: after the first audit it adds that the
initial angle $\psi_i$ is a random angle that the model does not predict, and after the second it adds that the
critical dark temperature at which the condensate dissolves and the symmetry $\mathrm U(1)_{\rm PQ}$ is restored is
taken to lie above $M/154$, and that this temperature is NOT COMPUTED. The statement of the cited entry CI-NEFFSM now
says how its value was calculated. The notes of AS-NOSM, AS-TINDEP, AS-NOINST, AS-PQQUAL, AS-NOKICK and AS-NOTHERM,
which list the places of the project that state each assumption, now also name the sections of the document that use
it. No entry changed its status.

**The cited entries.** The document also cites fourteen computed claims of earlier stages of the project
(DD-AXSHAPE, SP-MASSTERM, SP-ONEBREAK, SP-CHANNELS, SP-ANOMDARK, SP-PERIOD, SP-NDW, SP-NOQCD, MA-PARITY, MA-AXPAR,
MA-BREAK2, CS-SELS, CS-SETA and CS-AXMASS), six cited inputs (CI-PLANCK, CI-PDG, CI-GSTAR, CI-LYA, CI-SIDM and
CI-NEFFSM) and eight assumptions (AS-NOTHERM, AS-NOKICK, AS-NOSM, AS-NOINST, AS-PQQUAL, AS-TINDEP, AS-GCONST and
AS-ADIAB). Each ledger row was read before it was cited. MA-AXPAR, MA-BREAK2, SP-PERIOD, SP-NDW, AS-NOINST and AS-ADIAB
were first cited after the first audit, and SP-ANOMDARK after the second.

**The symbols.** The master registry of symbols, `provenance/MASTER_symbols.md`, received: a new Section 5.11 with the
local symbols of the document and the collisions they could create; rows in its Section 5.8 for the names that the
three programs use; in its Section 5.1, rows for the imaginary unit $i$ and for the average $\langle\cdot\rangle$, to
which it now gives one meaning, an average whose kind each document states; in its Section 5.9, the name of the
document in the row of $\Sigma$; in its Section 6.8, a reference to that one meaning, in place of a sentence that
reserved $\langle\ \rangle$ for expectation values; and in its Section 9, two decisions.

# 5. Order of the work

The rule of the project is that the program comes first, then its verified output, then the sentence (the author's
rule E6). The work went in this order; each time is that of a file on disk or of a record of a run.

1. The writer read the parts of the dark-matter document and of its programs that concern misalignment, to fix the
   conventions: the field $a_{\rm ax}=F\psi$, the potential $V=\tfrac14m_{\rm ax}^2F^2(1-\cos2\psi)$, the clock
   $\tau=m_{\rm ax}t$, and the relic formula.
2. The Rust program was written and run (its first report at 19:59): the frozen stage, the exact small-angle
   solutions, the onset, the average pressure, the number constant, the anharmonic factor, the share of the axion in
   the expansion, the relic decay constants, the self-interaction, the decay kinematics and the matter era.
3. The Wolfram Language program was written and run (20:07); it integrates the equation again with IDA and checks the
   Rust results and the symbolic statements.
4. The Python program was written and run (20:13); it checks with exact formulas what does not need an integration.
5. The figures were drawn from the Rust data and inspected (20:15); their layout was corrected three times (Section
   7.1).
6. The document was drafted (20:32), checked against the three reports and the ledger, corrected (Section 7.1), and
   passed through the claims gate.
7. The ledger rows and the section of the registry were written; the two Python checks MY09 and MY10, written after
   the draft (Section 7.1), were run before the sentences that cite them were finalized.
8. The document, this provenance (20:53) and the registry were built to `.tex` and `.pdf`.
9. **The first audit** (20:55:06 to 20:56:45). The document as it stood at 20:55, with 686 lines, was cut into eight
   slices at the boundaries of its sections, and each slice went to a separate reviewer: a separate run of an
   automated assistant of the same kind as the writer, with no access to the conversation in which the document was
   written. Each reviewer received the lines of its slice, each with its line number, and the ledger rows that those
   lines cite; it was allowed to read the whole numbered document and the full ledger; and it started with the
   instructions of the audit and with the general instruction files of the environment in which it ran: two files of
   rules for writing program code, and a two-line index of the notes kept on the project, which names the notes and
   their subjects but does not contain them. The instructions asked for problems of seven kinds: a statement of
   physics with no tag (*untagged*); a tag whose ledger row is missing or has another status (*bad_tag*); a sentence
   that says more than, or differs from, its ledger rows (*overclaim*); a [Def] on a statement that is a result
   (*def_misuse*); two statements that contradict each other (*contradiction*); a wrong equation, sign, factor,
   exponent, limit or step (*math*); and a symbol that the document never defines (*undefined*). The eight reviewers
   returned 51 findings, in 48.0 to 98.4 s each and 99.3 s in all.
10. **The corrections of the first round.** The writer checked each finding against the text, the ledger and, where a
    number was concerned, the reports: 45 were confirmed, 6 were confirmed in part (the problem was real but its
    description partly wrong), and none was refuted. Where a correction needed a number that no program had yet
    computed, the program was changed and run first (Section 7.3), and the sentence was written from its verified
    output. Nine ledger entries were changed and AS-ADIAB was added. The claims gate then passed on the document with
    246 ledger entries and 643 checks that pass.
11. **The second audit** (21:37:30 to 21:39:04), of the corrected document as it stood at 21:37, with 801 lines, cut
    into nine slices for nine reviewers. The instructions were those of the first round with three changes: they
    allowed only the tool that reads a file and forbade any program and any command of the shell, because the
    reviewers of the first round had run such commands (Section 7.6); and they described [Def] as the key of the
    document does, "a definition, a convention or a standard textbook derivation written out in full", both in the key
    and in the kind *def_misuse*. The reviewers were not told of the first round. They returned 28 findings, in 35.9
    to 93.3 s each and 94.2 s in all.
12. **The corrections of the second round.** Of the 28 findings, 26 were confirmed and 2 confirmed in part; none was
    refuted. The checks MS13, MW13 and MY12 were added and run (21:47 and 21:48) before the sentences that use them
    were written; three ledger entries were changed and two were added (the ledger last changed at 21:57); the registry
    was changed (last at 21:58); the claims gate then passed on the document with 248 ledger entries and 646 checks
    that pass; and the document was built (22:00, 23 pages) and inspected.
13. **The records of the audits** were written (from 22:16) and then checked line by line against the records of the
    two runs (the instructions, the slices, what each reviewer read, the times) and against the full differences
    between the versions of the document before and after each round. This check found errors in the drafts of the
    records (Section 7.5), and false statements about the reviewers in committed records of earlier audits of the
    project (Section 7.7), which were corrected by 22:57 where they concern Stage 6.
14. The Python checks were run again and the figures drawn again (23:04). This provenance was rewritten (the new text
    was written at 23:13) and then checked sentence by sentence against the findings, the records of the runs and the
    record of the work; the check found errors in it, which were corrected (item 5 of Section 7.5). Then all the
    documents were built, scanned for private data, committed and pushed (Section 9).

# 6. Decisions

* **A new document.** The request asks for a written document for the answer, so the explanation is a document of its
  own, written for first-year PhD students, rather than a section added to the dark-matter document.
* **Two integrators.** The field equation is integrated twice, with CVODE in Rust and with IDA in the Wolfram Language,
  as the rules ask; the two agree to $5.4\times10^{-9}$ in the number constant and to $3\times10^{-9}$ in the decay
  constants.
* **Python without an integrator.** The rules forbid fixed-step integrators and ask for CVODE or IDA; the Python
  standard library has neither, so the Python program checks only what follows from exact formulas: power series with
  exact fractions, the constants of the Bessel and $\sin\tau/\tau$ solutions, the complete elliptic integrals of the
  anharmonic oscillation, the relic formulas, the self-interaction, the kinematics, the first zero of $J_{1/4}$, a
  quadrature of the exact matter-era solution, and the cosmological numbers of the two claims added after the second
  audit.
* **The virial identity.** The statement that the oscillating field has no average pressure for a quadratic potential
  is proved with an exact identity that includes the expansion, rather than with the virial theorem without friction
  alone; both integrators keep the combination that the identity conserves constant to better than $4\times10^{-8}$.
* **The number constant.** The relic density is computed from the number constant $C_N$, which the oscillation
  conserves (to $1.3\times10^{-6}$ between the last two windows), and not from the energy constant $C_E$, which still
  changes by up to $8.9\times10^{-5}$ while the anharmonic part of the energy decays.
* **The start of the oscillation.** The temperature $T_{\rm osc}$ is defined by $H=m_{\rm ax}$ as a convention. The
  constant $C_N$ is computed from the full solution of the field equation, so that no approximation of the release,
  such as a sudden start of the oscillation at $T_{\rm osc}$, enters it, and the convention changes no result. (This
  provenance first said that $C_N$ "carries the exact history of the release". A reviewer of the second audit read
  similar words of the document, that $C_N$ "contains the whole history of the release exactly", as a claim about the
  numerical precision of $C_N$; the document and this provenance now say what is meant.)
* **Initial angles.** Six initial angles ($10^{-4}$, $0.3$, $0.5$, $1$, $1.3$, $1.5$) show the dynamics; three
  ($0.3$, $1$, $1.5$) are used in the relic table, as in the dark-matter document.
* **The matter era.** The matter era is computed too, for three angles, to show that the conservation of the number
  of axions and the small average pressure do not depend on the era in which the oscillation starts; the other results
  are computed for the radiation era, in which every allowed mass starts to oscillate [C:MS-EXPANSION].
* **Labels for symbols.** Every local symbol carries a label ($\gamma_{\rm H}$, $\psi_{\rm amp}$, $K_{\rm ell}$,
  $E_{\rm ell}$, $I_{\rm act}$, $r_{\rm vir}$, $\nu_{\rm B}$, $f_{\rm B}$, $C_E$, $C_N$, ...), because the bare letters
  already have meanings in the registry.
* **Two audits before the first commit.** The author's rule E5 asks for an independent audit. The first round found 51
  problems, so the corrected document was audited again before it was committed, by new reviewers who were not told
  of the first round.
* **Each finding judged by the writer.** The writer of the document judged each finding against the text, the ledger
  and the reports, and records its verdict and its reason in the record of the round; no finding was set aside without
  a change of the document.
* **One vacuum.** The angles $\psi$ and $\psi+\pi$ are the same state of the model [C:SP-PERIOD], so the potential has
  one minimum on the physical range of $\psi$ [C:SP-NDW]. The draft had spoken of two vacua in three places; all now
  speak of one vacuum, and the potential figure labels $\psi=\pm\pi$ as the same vacuum as $\psi=0$.
* **The parity of the axion.** That the axion is a pseudoscalar is derived from the entry MA-AXPAR, which concerns the
  phases of the left-handed and the right-handed parts of the condensate, rather than from MA-PARITY, which the
  reviewer of the first round proposed and which concerns the pairs of dark spinors.
* **The mass of the quasi-particles.** The decays are compared with the thresholds $2M$ and $2M_\zeta$, with $M$ taken
  as the pair amplitude at zero momentum $\Sigma(0)$ of the CJT method; the pole mass of the quasi-particle is NOT
  COMPUTED, and the document gives the values that the methods HS and KS, which have a constant pair amplitude, give
  for it.
* **The cited $g_*$ kept.** The document keeps the cited values $g_*=3.36$ and $g_{*s}=3.91$ of today, derives them for
  three species of neutrinos that decouple instantly, and computes how much $N_{\rm eff}=3.044$ would change the
  decay constants (by at most $2.514\times10^{-3}$ of their value), rather than replacing the cited values.
* **The amplitude modes.** The masses of the amplitude modes of the superfluid are NOT COMPUTED in the CJT treatment
  that the document uses; the document gives the one estimate of the Kohn-Sham construction and says that it rests on
  an assumed coefficient of the kinetic term.

# 7. Errors found and corrected

This section lists the errors found in the work on the document, apart from slips of typing corrected as they were
made: those found before the first audit (Section 7.1), those that the two audits found (Sections 7.2 and 7.4), those that the writer made or found while
correcting them or while writing the records of the audits (Sections 7.3 and 7.5), and those of the process (Section
7.6). None of them was committed: the document, its programs, its ledger entries, the records of its audits and this
provenance had not been committed when each was found and corrected. Section 7.7 lists false statements about earlier
audits of the project, which had been committed.

## 7.1 Found by the writer before the first audit

**In the programs.**

1. *A wrong expectation in the check of the average pressure.* The first version of the Rust check MS04 compared the
   computed average equation of state with an expected correction from the expansion proportional to $1/\tau^2$
   (written $(k/4)/\tau^2$ in the program, where the program's name $k$ stands for $\gamma_{\rm H}$). The computed
   averages did not follow it. The exact identity of the document shows why: averaged between two zeros of $\psi$ with
   the weight $\tau^{\gamma_{\rm H}}$, the total-derivative term drops out exactly, and the average pressure is that of
   the virial remainder alone. The check was rewritten to test the identity and its consequences.
2. *Tolerances.* With a relative tolerance of $10^{-11}$ the conserved combination of the identity drifted by
   $2.6\times10^{-7}$; with $10^{-12}$ and an absolute tolerance of $10^{-15}$ the largest drift is $3.8\times10^{-8}$.
3. *Wolfram warnings.* The first Wolfram runs printed warnings; they were removed, and the recorded run prints none.
4. *A loop that did not end.* The first version of the arithmetic-geometric mean in the Python program stopped only
   when its two sequences became exactly equal; in floating point they can stay one unit of the last place apart, so
   the loop did not end. The command ran in the foreground, reached the 120 s limit of the shell tool, continued in the
   background, and was stopped by the writer about two to three minutes after it started, before 360 s, so rule A5 did
   not apply. The loop now stops when the difference is below $10^{-16}$ of the mean, with at most 60 steps.
5. *A missing shift of the frequency.* The first Python comparison of the measured oscillation frequency with the exact
   frequency of the frictionless oscillation failed: $1-\omega_{\rm osc}$ differed by $0.22$ of its value. The spacing
   of the zeros of $J_{1/4}$ contains a shift $\tfrac{3}{32}\tau^{-2}$ from the expansion; with it, averaged over the
   window as $\tfrac{3}{32}/(\tau_<\tau_>)$, the agreement is $4.2\times10^{-3}$.
6. *A tolerance below the precision of the data.* The Python comparison of $\sigma_{\rm self}/m_{\rm ax}$ with
   `relic.csv` failed at $1.5\times10^{-12}$ against a tolerance of $10^{-12}$: the file keeps 13 significant digits
   and $\sigma_{\rm self}\propto F^{-4}$ multiplies the relative rounding by four. The tolerance is $10^{-11}$.
7. *A name already in use.* The Python checks were first named MP01 to MP08; another report of the project already
   uses MP, so they were renamed MY.
8. *Figures.* The first drafts of the figures had overlapping legends and labels, a misplaced label of the reduced
   Planck mass, a missing line at the temperature of matter-radiation equality, panels of unequal size and a dropped
   legend of the exact solution; three rounds of corrections fixed them, and the final figures were inspected.

**In the draft of the document.**

9. *Numbers written before a program printed them.* The draft of the second worked example (the relic density at
   $m_{\rm ax}=10^{-5}$ eV and $\psi_i=1$) contained intermediate numbers computed by hand, and the sentence on the
   force near the top of the potential contained $\tfrac12\sin3=0.0706$. This reversed the required order of program,
   output and sentence. Two new Python checks were written: MY09 prints every number of the worked example and
   reproduces the table of decay constants, and MY10 computes the first zero of $J_{1/4}$ from its power series and
   prints $\tfrac12\sin3$. MY09 showed that two hand-computed numbers were wrong in the fifth digit: the entropy
   density is $2.8109\times10^7$ GeV$^3$, not $2.8110\times10^7$, and the coefficient of the relic density is
   $1.5039\times10^{-27}$, not $1.5038\times10^{-27}$. The document quotes the printed values.
10. *A claim larger than the computation.* The draft called the axion "the lightest particle of the dark sector" and
    "stable". The programs compute only that the axion is far lighter than the fermionic quasi-particles and the
    zeugon; the masses of the amplitude modes and a decay into gravitons are not computed in the document. The text was
    changed to say what is computed and to list the rest as NOT COMPUTED. The changed text, and the first version of
    this provenance, compared the axion mass with half of each of those masses, which is not the threshold of a decay;
    the first audit found this (item 1 of Section 7.2).
11. *A wrong reason.* The draft said that keeping the symmetry $\mathrm U(1)_{\rm PQ}$ broken after inflation requires
    the dark sector never to have been thermal above $M/154$. The ledger row of the assumption gives the actual reason
    for that bound: above that temperature the stable zeugons of a thermal dark sector, unless they annihilate, would
    leave more than the observed density of dark matter. The text was changed to give this reason. The changed text,
    and the first version of this provenance, added that restoring the symmetry would need a much higher temperature,
    which no program computes and no entry supports; the second audit found this (item 3 of Section 7.4).
12. *An unverified detail.* The draft cited a chapter number of the book of Kolb and Turner that the writer had not
    checked; it was removed, and the citation gives the book as the ledger does.
13. *Imprecise statements.* The draft said that "the three programs agree on these values" for the table of decay
    constants, although the masses of the table are not among the 121 masses of the scan on which the Wolfram program
    compares; the text now says what each program compares. The draft said that $C_E$ "reaches its final value to a
    few parts in $10^5$"; the text now quotes the computed change between the last two windows. The Rust check MS10
    printed "more than 30 orders of magnitude" while the draft said "more than fifty"; the Rust and Python programs
    now print the value, $55.26$ orders of magnitude.
14. *The claims gate.* The gate found seven problems in the first draft (numbers without tags in two figure captions
    and two other places, and sentences that state that a quantity is $0$ without a two-language check) and one more
    after the revision; each was fixed by a tag or by rewording.
15. *Symbols.* The draft used letters that have other meanings in the registry: $x$ and $U$ in the virial theorem (the
    position and the potential energy of a particle), $c$ for the speed of light, $\nu$ and $f$ in the Bessel
    substitution (now $\nu_{\rm B}$ and $f_{\rm B}$), and $E_V$ and $\mathcal V$ (the energy in a volume, and the
    volume), $\hbar$ and $k_{\rm B}$ (the constants of Planck and of Boltzmann, all three constants set to one in the
    document). They were removed or renamed with labels (Section 6).
16. *Layout.* A table with seven columns overflowed the page and was transposed.

## 7.2 Found by the first audit

The 51 findings of the first audit were of the kinds def_misuse (22), overclaim (11), untagged (10), contradiction
(5) and math (3). Most concerned the marks of the document: a [Def] on a standard derivation whose steps were not
written out, or on a result; a statement of physics without a tag; a tag whose entry did not support the whole
sentence. Each was corrected by writing the steps out, by adding the tag of the entry that supports the statement, or
by narrowing the statement to what the entry supports. The errors of physics, of mathematics and of consistency among
them were these.

1. *The threshold of a decay* (finding 1, math). The document compared the axion mass with half the masses of the
   quasi-particles and of the zeugon. A decay into two particles of mass $M$ needs a mass of at least $2M$; the
   document now compares the axion mass with $2M$ and $2M_\zeta$, with $M$ taken as $\Sigma(0)$, gives the factor by
   which the axion is lighter, at least $5.467\times10^{18}$, with its scope [C:MS-DECAY], and says that the pole mass
   of the quasi-particle is NOT COMPUTED.
2. *The creep of the frozen field* (finding 18, math). The document said that the friction divides the force by
   $2(1+\gamma_{\rm H})=5$. The factor $2$ comes from integrating twice, not from the friction: without friction the
   field would move by $-\tfrac14\sin2\psi_i\,\tau^2$, and the friction reduces this creep by the factor
   $1+\gamma_{\rm H}=\tfrac52$ in the radiation era [C:MS-FROZEN].
3. *What is large at early times* (finding 19, math). The document said that the friction term
   $(\gamma_{\rm H}/\tau)\psi'$ is large at early times. It is of the same order as $\psi''$ and as the force; what is
   large is the friction coefficient $\gamma_{\rm H}/\tau=3H/m_{\rm ax}$, compared with the angular frequency $1$ of
   small oscillations in the clock $\tau$.
4. *The pressure of the frozen field* (finding 4, overclaim). The document said that the pressure equals minus the
   energy density; it is very nearly so, with $1+w=8.000\times10^{-4}$ at $H=10\,m_{\rm ax}$ for a small angle and
   less for the larger computed angles [C:MS-FROZEN].
5. *Two vacua* (findings 13 and 16, contradiction). The document spoke of two vacua, at $\psi=0$ and $\psi=\pi$
   (Section 6, "One vacuum").
6. *A massless axion* (finding 10, contradiction). The document called the axion massless, while it is made massive by
   the bare mass of the dark spinor; it is now massless only when the bare mass is zero [C:CS-AXMASS].
7. *The largest decay constant* (finding 39, contradiction). The text gave $4.75\times10^{-2}\,M_{\rm Pl}$ as the
   largest decay constant from the Lyman-alpha bound up, while its own table gave $4.84\times10^{-2}\,M_{\rm Pl}$ at
   the bound: the scan of 121 masses does not contain the bound itself. The programs now include it, and the text and
   MS-RELIC give both values.
8. *The scope of the share in the expansion* (finding 22). The share of the axion in the total density when
   $H=m_{\rm ax}$ was stated for every mass from $2\times10^{-20}$ eV to $100$ eV, but computed only at a scan of
   masses. It is now stated at the Lyman-alpha bound and at each of the 101 scanned masses above it, and the programs
   were extended to include the bound itself [C:MS-EXPANSION].
9. *An assumption used without being stated* (finding 41). The constancy of the ratio of the number of axions to the
   entropy needs the entropy of the plasma in a comoving volume to be conserved; this is now the assumption AS-ADIAB.
10. *The parity of the axion* (finding 11). That the axion is a pseudoscalar was asserted, not derived (Section 6, "The
    parity of the axion").
11. *The late-time form* (findings 27 and 28). The late-time form of the small-angle solution, its angular frequency
    one and the fall of its amplitude as $\tau^{-3/4}$ were marked [Def], though they are results. The checks of
    MS-BESSEL were extended to the late-time form, with its precision computed (Section 7.3), and these statements now
    carry [C:MS-BESSEL].
12. *The prime* (finding 50, contradiction). The prime was used both for the derivative with respect to $\tau$ and for
    the derivative of the potential with respect to $\psi$; the second is now written $dV_1/d\psi$.
13. *The constant in a caption* (finding 34, contradiction, confirmed in part). A caption divided by $C_N$ without
    saying why; it now says so. The reviewer's alternative, $C_E$, is not the late value in the sense meant: the two
    become equal as the amplitude of the oscillation shrinks [C:MS-ANH].

## 7.3 Made or found by the writer while answering the first audit

1. *A factor counted twice.* The extension of the Rust check MS02 (the late-time form, item 11 of Section 7.2) failed
   on its first run, because its expected value had been written with the factor $\sqrt{2/\pi}$ twice
   ($6.43\times10^{-2}$ instead of $8.06287\times10^{-2}$); the expected value was corrected, and the check passed on
   the next run.
2. *A check that would have been circular.* A first draft of the extension of the Python check MY06, which computes
   the coefficients of the odd powers of $\psi$ in $1-\cos2\psi$, had typed those coefficients in as $0$; it was
   replaced by a Cauchy integral before it was run.
3. *A letter already in use.* The complex amplitude of slow axions was first written $\Phi$, which the registry gives
   to the operator of a pair of dark spinors; it is now $\mathcal B$, in the document and in the programs.
4. *An internal name in a report.* The Wolfram Language program printed the power series of $r_{\rm vir}$ in a name
   that its kernel had given to a local variable (the letter x, a dollar sign and a number); it now prints it in the
   symbol psi.
5. *A false inequality.* The first correction of finding 4 wrote $1+w\le8\times10^{-4}$, following the fix that the
   reviewer had proposed, which is false: for a small angle the power series gives $1+w=8.0004\times10^{-4}$ at
   $H=10\,m_{\rm ax}$, which the programs print as $8.000\times10^{-4}$. The text now gives this value.
6. *The same error in other places.* While answering finding 16, on the caption of a figure, the writer found the
   phrase of two vacua in two more places of the document and corrected all three.

The changes of the programs that the corrections needed were made and run before the sentences: the check MW12 (the
error of the asymptotic form of $J_{1/4}$, at most $7.48017\times10^{-2}\,\tau^{-3/2}$, and the difference between
the integrated solution and its late-time form, at most $8.0632\times10^{-2}\,\psi_i\tau^{-7/4}$), the extension of
MS02 in the same way, the check MY11 (the power series of $r_{\rm vir}$ in exact fractions), the extensions of MW10 and
MY06 (no odd powers in the potential, and the sign of the quartic energy of slow axions), and the inclusion of the
Lyman-alpha bound in MS07, MW08, MW09 and MY04.

## 7.4 Found by the second audit

The 28 findings of the second audit were of the kinds overclaim (18), def_misuse (4), contradiction (3), bad_tag (2)
and untagged (1). The two of the kind bad_tag concern tags whose ledger rows exist and have the matching status but do
not support the statement. Again most concerned the marks and the scope of statements; the errors of substance among
them were these.

1. *Words that the cited entry does not support* (finding 8). A sentence on the observed density of matter named
   observations of galaxies and clusters, which the cited entry CI-PLANCK does not cover, and said that most matter is
   not made of atoms, which that entry does not state. The sentence now states only the Planck values of that entry,
   and the statement that most matter is not made of atoms rests on the new computed claim MS-OMEGAC [C:MS-OMEGAC].
2. *Two contents of neutrinos* (finding 20, contradiction). The cited value $g_*=3.36$ of today belongs to three
   species of neutrinos that decouple instantly, while the document used $N_{\rm eff}=3.044$ for the same radiation.
   A new paragraph derives $g_*$ and $g_{*s}$ for neutrinos that decouple instantly, and computes how much the value
   of $g_*$ that belongs to $N_{\rm eff}=3.044$ would change the decay constants [C:MS-GSTAR].
3. *A critical temperature that no entry supports* (finding 23). The document said that restoring the symmetry would
   need a dark temperature of the order of the pair amplitude (item 11 of Section 7.1). The sentence was removed; the
   assumption AS-NOTHERM now takes the critical temperature at which the condensate dissolves to lie above $M/154$,
   and that temperature is listed as NOT COMPUTED.
4. *The masses of the amplitude modes* (finding 7, contradiction, confirmed in part). The document said that these
   masses are not computed, while a computed claim gives a Kohn-Sham estimate of one of them (Section 6, "The amplitude
   modes").
5. *"Exactly"* (finding 18, confirmed in part). The reviewer read the word "exactly", said of $C_N$, as a claim about
   its numerical precision; it was meant to say that $C_N$ is computed from the full solution, with no approximation
   of the release (Section 6, "The start of the oscillation"). The sentence now says both what is meant and the
   precision, $1.3\times10^{-6}$ [C:MS-NUMBER].
6. *The anomalies of the symmetry* (finding 6). The document said that $\mathrm U(1)_{\rm PQ}$ has an anomaly with the
   zeugon; it also has one with gravity [C:SP-ANOMDARK], and both are now named and assumed to have no effect
   [A:AS-NOINST].
7. *Bounds below the computed values* (finding 12). Two bounds of the late-time form had been rounded down, so that they
   lay below the computed values, and the second had been called at most the fraction $(3/32)/\tau$ of the amplitude,
   which the computed value slightly exceeds. The bounds now have more digits and are rounded up, and the second is
   said to be close to that fraction [C:MS-BESSEL].
8. *The release in a caption* (finding 11, contradiction). A caption said that the field is released near
   $H\approx m_{\rm ax}$, while the text puts its first passage through the minimum well after that moment. The caption
   now says that the field starts to move as $H$ approaches $m_{\rm ax}$, that $H=m_{\rm ax}$ is the reference moment
   that defines $T_{\rm osc}$, and that the field first passes through the minimum later, at $H/m_{\rm ax}=0.180$,
   $0.148$ and $0.090$ for $\psi_i=10^{-4}$, $1$ and $1.5$ [C:MS-ONSET].
9. *The average pressure of a small oscillation* (finding 13). The values of $\langle w\rangle$ for $\psi_i=10^{-4}$
   in a table of the document were in no ledger entry, and the text called them of order $10^{-11}$ while two of them
   are of order $10^{-12}$. They are now in MS-PRESSURE, and the text says "of order $10^{-11}$ or smaller"
   [C:MS-PRESSURE].
10. *Symbols missing from the list of the document* (finding 28). The appendix of symbols lacked the average
    $\langle\cdot\rangle$, the transpose and the point $x$ of space-time; the writer found two more, the index $\mu$
    and the imaginary unit $i$. All five now have rows, and the registry gives $i$ and $\langle\cdot\rangle$ (Section
    4).

## 7.5 Made or found by the writer while answering the second audit and while writing the records

1. *A reservation in the registry that the documents did not keep.* The registry reserved $\langle\ \rangle$ for
   expectation values, while the dark-matter document already used it for a thermal average and for an average over
   time, and the document on misalignment for an average over time. The registry now gives it one meaning, an average,
   whose kind each document states.
2. *Quotation marks with backslashes.* An edit of the Python program at 21:47 wrote the quotation marks of a
   documentation string with backslashes in front of them; the interpreter refused the file with a syntax error, and
   nothing was computed. The marks were corrected and the program run at 21:48.
3. *Errors in the drafts of the records of the audits*, found by the writer's check of the records against the records
   of the runs and against the full differences of the document (step 13 of Section 5), before the records were
   committed: the draft of the second record said that its instructions forbade the reviewers to open any other file,
   which they no longer said in words; it described the kind bad_tag in words of the writer that did not match its
   definition; it did not name the three angles of a corrected caption or say that two bounds were rounded upward; it
   attributed the change of AS-NOTHERM to two findings rather than one, and a completed row of the appendix of symbols
   to the wrong finding; it said that the reviewer of the appendices read "nearly all" of the document, when it read
   all of it; and it dropped a row of its own appendix of symbols. The short statements of four ledger entries in the
   appendices of the records were inexact (SP-ONEBREAK, MS-NUMBER, MS-ANH and MA-BREAK2); some changes of the document
   made while answering the findings were not yet listed among the changes of either round. All were corrected.
4. *A range in an order that misleads.* The short statement of MS-PRESSURE in both records gave the range of
   $\langle w\rangle$ "from $-6.372\times10^{-4}$ to $-5.838\times10^{-7}$ for $\psi_i$ from $0.3$ to $1.5$", which
   pairs each value with the wrong end of the range of angles; it was found and corrected while this provenance was
   written.
5. *Errors in the draft of this provenance*, found by the check of step 14 of Section 5 before it was committed. It
   described three findings of the first audit (22, 27 and 28) and six of the second (8, 11, 12, 13, 18 and 20) less
   exactly than their words, which Sections 6, 7.2 and 7.4 now follow; it gave the times of the last changes of the
   ledger and of the registry as if they were the only ones; its Appendix A lacked thirteen symbols and did not write
   out the definitions of $C_E$ and $C_N$; it wrote the internal name of item 4 of Section 7.3 literally, with a
   dollar sign that the typesetting would have read as the start of a formula; it said that the matter era was
   computed to show that "the conclusion" does not depend on the era, while only the conservation of the number of
   axions and the small average pressure were computed there; it said that this section lists every error that the
   writer knows of, while slips of typing corrected at once are not listed; it listed only two of the times of item 1
   of Section 7.6; it put a slip of the correction of Stage 6 among the errors of the records of the audits (it is now
   in Section 7.7); and its short statement of CS-SELS in Appendix B did not name the two channels as the ledger does.
   All were corrected.

## 7.6 Errors of the process

1. *Times and a number written without checking them.* Between 9:14 PM and 9:34 PM the list of progress shown to
   the author gave five times (9:20, 9:25, 9:31, 9:33 and 9:45 PM) that had been written without reading the clock;
   each was 4 to 11 minutes later than the moment at which the list was sent. At 9:35 PM the list corrected two of
   them, 9:31 and 9:45 PM, to 9:26 and 9:32 PM, with an explicit line of correction; the other three were not
   corrected then, and one of them, 9:25 PM, given for the rerun of the programs, which had ended before 9:18 PM,
   stayed on the list until 9:39 PM. From 10:59 PM the list gave 10:57 PM as the time at which the records of the
   audits were completed; their writing had ended at 10:54 PM, and they were changed once more at 11:08 PM (item 4 of
   Section 7.5). At 11:13 PM the list gave the time 11:16 PM, written without reading the clock, and said that this
   provenance lists 49 errors in 7 groups, a number written without counting: Section 7 then had 56 numbered items in
   7 groups. The update of the list sent at 11:17 PM corrected the times of 11:13 PM and 10:57 PM and named the three
   earlier ones that had not been corrected, with an explicit line of correction; it gave their distance from the
   clock as 5 to 11 minutes and did not correct the number 49, and the next update corrected both. The times in this
   provenance are those of files on disk and of the records of the runs and of the work, not of the list.
2. *Commands of the shell in the first audit.* The reviewers of the first round ran 18 commands of the shell in all
   (grep, sed, head, cut, awk, sort, uniq, tr, wc and echo), although their instructions said to run no program. Each
   command searched or printed the numbered whole document, which they were allowed to read, and none opened another
   file. The instructions of the second round forbade the shell explicitly, and its record of the run shows no such
   command.
3. *The limit of 360 s in the audits.* For the first round a background timer of 355 s was started 16 s before the
   run, to warn the writer before the limit; it could not stop the run by itself. For the second round no timer was
   set, so nothing would have stopped a reviewer that ran past the limit. Both runs ended within the limit, in 99.3 s
   and 94.2 s.
4. *The first build of this provenance* was refused by the claims gate, because a sentence of its Section 3 stated
   that the average pressure is $0$ without the tag of a computed entry with checks in two languages; the tag
   [C:MS-PRESSURE] was added.
5. *Failed commands.* Some commands of the writer failed without changing any file: scripts that read the records of
   the runs met data of an unexpected form; a list of files that the shell zsh did not split into words; a pattern of
   files with no match, which stopped a chain of commands; a search pattern too complex for the search program; and an
   edit of the ledger whose own check found that the text to be replaced was not there (a misplaced quotation mark in
   the entry MS-BESSEL), so that it wrote nothing. Each was redone correctly.

## 7.7 False statements about earlier audits of the project

While checking the records of the two rounds against the records of their runs, between 22:20 and 22:30, the writer
found that committed records of earlier audits of the project describe their reviewers wrongly.

1. *Stage 6.* The record of the audit of the comparison with the seven papers, its provenance and its document said
   that a timer would have stopped the run at 360 s, while the timer, a background timer of 350 s, could only warn the
   writer; and that each reviewer started with only its two files and the instructions, while each also received the
   general instruction files of its environment (two files of rules for writing program code, and a two-line index of
   the notes kept on the project). These statements were corrected in those three files by 22:57, and the provenance
   of Stage 6 records why they were written; the corrections are part of the commit of Section 9. The entry written
   into the provenance of Stage 6 at 22:56 first gave the time at which the statements were found as "about 22:00",
   before that time was checked; it was 22:20 to 22:30, and the entry was corrected at 22:57.
2. *Stages 2 to 4.* The records of the four audits of Stages 2 to 4, and two of their provenances, say that the
   reviewers saw only the documents and the claims ledger; they also received the general instruction files. These
   statements had not been corrected when this provenance was written; they are to be corrected in the next commit,
   with an entry in the provenance of each stage.

# 8. Limits

The document lists in its Section 10 what it does not compute: the isocurvature perturbations that the quantum
fluctuations of the axion field during inflation produce, and the bound they put on the expansion rate during
inflation; the growth of perturbations of the axion field, its effective pressure on small scales and the formation of
structures; the classical effects of the attractive self-interaction, such as bound clumps of axions; kinetic
misalignment, and starts closer to the top of the potential than $\psi_i=1.5$; scattering through the exchange of
zeugons or amplitude modes; the decay into gravitons; the masses of the amplitude modes, apart from the one Kohn-Sham
estimate, and a decay into them; a population of axions from a dark sector that was thermal below $M/154$; the critical
temperature at which the condensate dissolves; the change of $g_*$ during the release; and the pole mass of the
quasi-particle of the CJT method. Its statements hold under the assumptions AS-NOTHERM, AS-NOKICK, AS-TINDEP,
AS-GCONST, AS-ADIAB, AS-NOSM, AS-NOINST and AS-PQQUAL, which its Section 9 states in full. The decay constant
$F=0.04809\,\Lambda_{\rm UV}$ and the mass ratios of the dark sector are those of the parameters called set A of the
condensation computed earlier in the project (the claims CS-SETA and MS-DECAY).

The audits have limits of their own. Each reviewer read its own slice in full and could search or read the rest of the
document, but most did not read the whole document, so a contradiction between distant parts could be missed. The
reviewers checked the text against the ledger, not against the programs, their reports or the cited publications. And
the writer of the document, not a third party, judged the findings.

# 9. Build and commit

The build ran the claims gate and LaTeX on the document, this provenance, the registry, the two records of the audits
and the three corrected files of Stage 6; the document has 23 pages. The commit and the push are recorded in the
following lines, which were written after they took place.

The build ran from 23:21 to 23:22 PST on 2026-12-08. It gave: the document 23 pages, this provenance 21, the records
of the two audits 22 and 17, the registry 43, and the three corrected files of Stage 6 17, 16 and 24; the claims gate
found 0 problems in each; no character was missing; the registry has 42 lines that overflow the margin by at most
3.3 points, as in its previous build, and the other documents have none. The 52 files of the work, listed one by one
by name, were scanned for private data (names, e-mail addresses and paths of the writer's computer, in the text, in
the text of the PDF files and in the logs of LaTeX); the scans found nothing. They were committed at 23:22:59 PST as
commit `61d4ebf`, which was pushed to the public repository of the project at 23:23 PST.

Section 7.7 says that the false statements about the reviewers of Stages 2 to 4 were to be corrected in the next
commit. They were corrected in the commit that follows `61d4ebf`, which also carries these lines, after the writer
had checked the stored record of each of the four runs (23:24 to 23:28 PST). That check confirmed that each reviewer
also received the general instruction files, and found more than Section 7.7 names: the record of round 1 said that
its reviewer had been given read access to exactly three files, while it had only been told to read them; the
provenance of the model document said that the reviewer of round 2 was restricted to the documents and the ledger;
the reviewer of round 1 printed its files with commands of the shell although it had been told not to run programs;
and the reviewer of round 3 wrote seven calculator scripts outside the project although it had been told not to write
any file. Each of these is now stated in the record of its audit, with a dated note of correction, and in a new
section of the provenance of each of the three stages.

# Appendix A. The symbols used in this provenance

| symbol | meaning |
|:--|:--|
| $a_{\rm ax}$, $F$, $\psi$ | the axion field, its decay constant, and the axion phase $\psi=a_{\rm ax}/F$, measured from the vacuum; $\psi$ and $\psi+\pi$ are the same state |
| $\psi_i$ | the initial value of $\psi$, before the field is released |
| $m_{\rm ax}$ | the mass of the axion |
| $t$, $\tau$ | the cosmic time, and the clock $\tau=m_{\rm ax}t$ |
| $a_{\rm sf}$, $H$ | the scale factor of the universe, and the expansion rate $H=\dot a_{\rm sf}/a_{\rm sf}$, where the overdot is the derivative with respect to $t$ |
| $\gamma_{\rm H}$ | $3Ht$, the coefficient of the friction that the expansion exerts on the field: $\tfrac32$ in the radiation era and $2$ in the matter era; the programs write `k` |
| $'$ | the derivative with respect to $\tau$, as in $\psi'$ and $\psi''$ |
| $V$, $V_1$ | the potential of the axion, $V=\tfrac14m_{\rm ax}^2F^2(1-\cos2\psi)$, and the potential in units of $m_{\rm ax}^2F^2$, $V_1=\tfrac12\sin^2\psi$ |
| $w$, $\langle w\rangle$ | the equation of state, the pressure divided by the energy density, and its average over whole oscillations |
| $\langle\cdot\rangle$ | an average; here the average over time of the uniform field, over one oscillation or over the whole oscillations of a window |
| $r_{\rm vir}$ | the virial remainder $\tfrac12\psi\,dV_1/d\psi-V_1$, whose average gives the average pressure |
| $\psi_{\rm amp}$ | the amplitude of the oscillation of $\psi$ |
| $\omega_{\rm osc}$ | the angular frequency of the oscillation, in units of $m_{\rm ax}$ |
| $K_{\rm ell}$, $E_{\rm ell}$, $I_{\rm act}$ | the complete elliptic integrals of the first and of the second kind, of modulus $\sin\psi_{\rm amp}$; the action $\oint\psi'\,d\psi$ of one oscillation |
| $E_{\rm ax}$, $\rho_{\rm ax}$, $n_{\rm ax}$ | the energy density of the uniform axion field in units of $m_{\rm ax}^2F^2$; the same in physical units; the number density of axions |
| $C_E$, $C_N$, $C_{\rm harm}$ | the energy constant $C_E=\langle\tau^{3/2}E_{\rm ax}\rangle$, the late value of the energy in a comoving volume in the radiation era; the number constant $C_N$, the late value of $\tau^{\gamma_{\rm H}}n_{\rm ax}/(m_{\rm ax}F^2)$, the number of axions in a comoving volume; their common value for a small angle, $C_{\rm harm}=0.3698343899\,\psi_i^2$ |
| $c_2$ | the coefficient of $\tau^2$ in the power series of $\psi$ while the field is frozen |
| $J_{1/4}$, $\nu_{\rm B}$, $f_{\rm B}$, $\Gamma(\cdot)$ | the Bessel function of the first kind of order $\nu_{\rm B}=\tfrac14$, which solves the field equation for a small angle in the radiation era; the function $\tau^{\nu_{\rm B}}\psi$ of the substitution that leads to it; Euler's Gamma function |
| $\tau_1$, $\tau_<$, $\tau_>$ | the first time at which $\psi=0$; two times at which $\psi=0$ that bound an average |
| $T$, $T_{\rm osc}$ | the temperature of the plasma of the Standard Model, and its value when $H=m_{\rm ax}$ |
| $g_*$, $g_{*s}$ | the effective numbers of relativistic degrees of freedom of the Standard Model in the energy density and in the entropy density |
| $N_{\rm eff}$ | the effective number of species of neutrinos |
| $h$, $\Omega_c$, $\Omega_{\rm m}$ | the present expansion rate in units of $100$ km/s/Mpc; the fraction of the critical density in matter that is not made of atoms, and in all matter |
| $\rho_{\rm crit}$, $\Omega_{\rm ax}$ | the critical density; the relic density of the axion as a fraction of it |
| $s$, $s_0$, $T_0$ | the entropy density of the plasma of the Standard Model; its value today; the temperature of the cosmic microwave background today |
| $M_{\rm Pl}$ | the reduced Planck mass, $2.435\times10^{18}$ GeV |
| $\sigma_{\rm self}$, $\lambda_{\rm ax}$ | the cross-section of the scattering of two axions at threshold; the quartic self-coupling of the axion, $24$ times the coefficient of $a_{\rm ax}^4$ in $V$ |
| $\mathcal B$, $\Phi$ | the slowly changing complex amplitude of the field of slow axions; $\Phi$, first chosen for it, is the operator of a pair of dark spinors in the registry |
| $M$, $M_\zeta$, $\Sigma$, $\Sigma(0)$ | the mass of the fermionic quasi-particles of the superfluid, taken as $\Sigma(0)$; the mass of the zeugon; the pair amplitude of the CJT method, a function of the momentum, and its value at zero momentum |
| $0^+$, $0^-$ | spin zero with even parity (a scalar) and with odd parity (a pseudoscalar) |
| $\Lambda_{\rm UV}$ | the cutoff of the model, the unit of $F$, $M$ and $M_\zeta$ |
| $\mathrm U(1)_{\rm PQ}$, $\mathrm U(1)_\zeta$ | the Peccei-Quinn symmetry, whose broken phase is the axion, and the gauge symmetry of the zeugon |
| $i$, $x$, $\mu$, ${}^{\mathsf T}$ | the imaginary unit; a point of space-time; a space-time index; the transpose |
| $x$, $U$, $c$, $\nu$, $f$, $E_V$, $\mathcal V$, $\hbar$, $k_{\rm B}$ | in item 15 of Section 7.1 only: letters of the draft that were removed (the position and the potential energy of a particle, the speed of light, the bare order and function of the Bessel substitution, the energy in a volume and the volume, the constants of Planck and of Boltzmann) |
| $k$ | the name of $\gamma_{\rm H}$ in the programs |
| CJT, HS, KS | the three methods of the condensation: the effective action of Cornwall, Jackiw and Tomboulis; the Hubbard-Stratonovich mean field; the Kohn-Sham construction |

# Appendix B. The ledger entries named in this provenance

Each entry of the claims ledger has a name, a status (computed, cited or assumed) and a statement. The statements are
given here in short, as they stand when this provenance was written; the computed ones are produced by the programs
whose checks they name.

| entry | status | the statement, in short |
|:--|:--|:--|
| AS-ADIAB | assumed | The entropy of the plasma of the Standard Model in a comoving volume is conserved after the release of the field: the plasma stays in thermal equilibrium and nothing produces entropy in it, so that $n_{\rm ax}/s$ is constant after the release. |
| AS-GCONST | assumed | $g_*$ and $g_{*s}$ do not change while the field is released (from $H=10\,m_{\rm ax}$ to a few oscillations), so that $a_{\rm sf}\propto t^{1/2}$ and $H=1/(2t)$ there; the relic density uses their values at $T_{\rm osc}$. |
| AS-NOINST | assumed | The effects of instantons are neglected: $\mathrm U(1)_{\rm PQ}$ has anomalies with the zeugon and with gravity, but an abelian gauge field has no instantons in flat space-time and gravitational instantons are not considered, so $\mathrm U(1)_{\rm PQ}$ is treated as exact when the bare mass is zero. |
| AS-NOKICK | assumed | The axion field starts at rest, $\psi'=0$: no Peccei-Quinn charge survives inflation, so the field does not rotate at the start (there is no kinetic misalignment). |
| AS-NOSM | assumed | The dark spinor carries no charge of the Standard Model and interacts with it only through gravity; it is not a neutrino of the Standard Model and is not related to the neutrinos. |
| AS-NOTHERM | assumed | The dark sector was never in thermal equilibrium at a dark temperature above $M_\zeta/54.6=M/154$, the bound that the stable zeugon sets; together with the assumption that the critical temperature at which the condensate dissolves lies above $M/154$ (that temperature is not computed), this excludes the case in which the symmetry breaks after inflation. The axion phase took one value $\psi_i$ in the whole observable universe before or during inflation, and $\psi_i$ is a random angle that the model does not predict. |
| AS-PQQUAL | assumed | The bare mass is the only explicit breaking of $\mathrm U(1)_{\rm PQ}$: the operators that the symmetries of the model allow and that change the Peccei-Quinn charge are absent or below the bounds that the project computes, and gravity and the completion of the model above the cutoff are assumed not to produce them. |
| AS-TINDEP | assumed | The axion mass does not depend on the temperature once the condensate has formed, and the condensate forms long before the axion starts to oscillate. |
| CI-GSTAR | cited | The plateau values of the effective numbers of relativistic degrees of freedom of the Standard Model: $3.36$ ($g_*$) and $3.91$ ($g_{*s}$) today, and $10.75$, $17.25$, $61.75$, $75.75$, $86.25$, $96.25$ and $106.75$ at higher temperatures (E. W. Kolb and M. S. Turner, *The Early Universe*, Addison-Wesley, 1990). |
| CI-LYA | cited | Ultralight axion dark matter needs a mass above $2\times10^{-20}$ eV (the Lyman-alpha forest; K. K. Rogers and H. V. Peiris, Physical Review Letters 126, 071302 (2021)). |
| CI-NEFFSM | cited | The value of the Standard Model, $N_{\rm eff}=3.0440\pm0.0002$, used as $3.044$, from a calculation that follows the decoupling of the neutrinos through their collisions, with the oscillations of their flavours and the corrections of quantum electrodynamics at finite temperature (J. J. Bennett and others, Journal of Cosmology and Astroparticle Physics 04 (2021) 073). |
| CI-PDG | cited | The reduced Planck mass $2.435\times10^{18}$ GeV, $\rho_{\rm crit}/h^2=1.05375\times10^{-5}$ GeV cm$^{-3}$, $s_0=2891.2$ cm$^{-3}$ and $T_0=2.7255$ K (Particle Data Group, *Review of Particle Physics*, 2024). |
| CI-PLANCK | cited | $h=0.674$, $\Omega_{\rm m}=0.315$ and $\Omega_ch^2=0.120\pm0.001$ (Planck Collaboration, Planck 2018 results VI, Astronomy and Astrophysics 641, A6 (2020)). |
| CI-SIDM | cited | The self-scattering of dark matter must have a cross-section per unit mass below $1$ cm$^2$/g (the Bullet Cluster; M. Markevitch and others, Astrophysical Journal 606, 819 (2004)). |
| CS-AXMASS | computed | For a constant pair amplitude the energy of the vacuum, as a function of the axion phase, is lowest at $\psi=0$, and the axion mass is about twice the bare mass of the dark spinor when that mass is small: the axion mass is zero when the bare mass is zero. |
| CS-SELS | computed | The zero-point energy is lower in the scalar channel, of spin zero and even parity ($0^+$), than in the pseudoscalar channel ($0^-$), so the scalar condensate is selected. |
| CS-SETA | computed | For set A, in units of the cutoff $\Lambda_{\rm UV}$: by CJT, $\Sigma(0)=0.2328$, $M_\zeta=0.08276$ and $F=0.04809$; by HS, a constant pair amplitude $0.1992$, $M_\zeta=0.08282$ and $F=0.04813$; by KS, a constant pair amplitude $0.1869$, $M_\zeta=0.07967$ and $F=0.04630$, and the estimate $1.961$ times that amplitude of the mass of the amplitude mode, which rests on an assumed coefficient of its kinetic term. |
| DD-AXSHAPE | computed | When the bare mass is at most one hundredth of the pair amplitude, the potential of the axion equals $\tfrac14m_{\rm ax}^2F^2(1-\cos2\psi)$ to $1.5\times10^{-5}$ of its height. |
| MA-AXPAR | computed | The axion direction, the difference of the phases of the left-handed and the right-handed pair fields, is odd under parity and is shifted only by $\mathrm U(1)_{\rm PQ}$; the sum of the two phases is even under parity and is absorbed by the zeugon. |
| MA-BREAK2 | computed | The condensate of the pair fields breaks $\mathrm U(1)_\zeta$ and $\mathrm U(1)_{\rm PQ}$ and leaves the two other symmetries of the model unbroken; the bare mass breaks $\mathrm U(1)_{\rm PQ}$ and one of the two other symmetries explicitly. |
| MA-PARITY | computed | Of the pairs of spin zero of the two species of dark spinors, one is a scalar and the other a pseudoscalar. |
| MS-ANH | computed | For $V_1=\tfrac12\sin^2\psi$, a pendulum in $2\psi$, the exact averages over an oscillation of amplitude $\psi_{\rm amp}$ follow from the complete elliptic integrals: $\omega_{\rm osc}=\pi/(2K_{\rm ell})$, the action $I_{\rm act}=4(E_{\rm ell}-\cos^2\psi_{\rm amp}\,K_{\rm ell})$, $\langle w\rangle$ and $n_{\rm ax}m_{\rm ax}/\rho_{\rm ax}$, with the leading terms $1-\psi_{\rm amp}^2/4$, $-\psi_{\rm amp}^2/8$ and $1+\psi_{\rm amp}^2/8$; the power series of $r_{\rm vir}$ is $-\psi^4/6+2\psi^6/45-\psi^8/210+\dots$. |
| MS-ANHFAC | computed | The number constants and the anharmonic factors $C_N/C_{\rm harm}$ at six angles in the radiation era: $C_N=0.544732$ and $C_N/C_{\rm harm}=1.47291$ at $\psi_i=1$, and $C_N/C_{\rm harm}$ from $1.00000$ at $\psi_i=10^{-4}$ to $4.15337$ at $\psi_i=1.5$. |
| MS-BESSEL | computed | For small angles the solution is $\psi_i\Gamma(\tfrac54)(\tau/2)^{-1/4}J_{1/4}(\tau)$ in the radiation era and $\psi_i\sin\tau/\tau$ in the matter era; the integrated solutions agree with it to $2.2\times10^{-9}$ of $\psi_i$ for $\tau\le40$ and to $3.44\times10^{-10}$ for $40\le\tau\le650$; the error of the asymptotic form of $J_{1/4}$ is at most $7.48017\times10^{-2}\,\tau^{-3/2}$ for $50\le\tau\le2000$, and the integrated solutions differ from the late-time form by at most $8.0632\times10^{-2}\,\psi_i\tau^{-7/4}$ for $50\le\tau\le650$. |
| MS-DECAY | computed | With the values of set A and $\psi_i=1$, the axion mass is below the thresholds $2M$ and $2M_\zeta$ of a decay into two quasi-particles or two zeugons by a factor of at least $5.467\times10^{18}$ for $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, so these decays cannot happen; $M$ is taken as $\Sigma(0)$, and the pole mass of the quasi-particle is not computed. |
| MS-EXPANSION | computed | When $H=m_{\rm ax}$ the axion has at most the fraction $3.41\times10^{-5}$ of the total energy density, for $\psi_i=0.3$, $1$ and $1.5$, at the Lyman-alpha bound and at the 101 scanned masses above it up to $100$ eV; every allowed mass starts to oscillate in the radiation era. |
| MS-FROZEN | computed | While $H\gg m_{\rm ax}$ the field stays near $\psi_i$: its power series, with $c_2=-\sin2\psi_i/(4(1+\gamma_{\rm H}))$, agrees with the integrated solution to $2.8\times10^{-10}$ of $\psi_i$ at $\tau=0.05$ and $0.1$; at $H=10\,m_{\rm ax}$ the field has moved by less than $5\times10^{-4}$ of $\psi_i$, and $1+w=8.000\times10^{-4}$ for $\psi_i=10^{-4}$ and less for $\psi_i=0.5$, $1$ and $1.5$. |
| MS-GSTAR | computed | After the annihilation of electrons and positrons, for photons and three species of neutrinos that decouple instantly, $g_*=3.36264$ and $g_{*s}=43/11=3.90909$, the cited values to two decimals; with $N_{\rm eff}=3.044$, $g_*=3.38263$, and with this $g_*$ the decay constants of the relic table would be lower by at most $2.514\times10^{-3}$ of their value. |
| MS-MATTER | computed | In the matter era the small-angle solution $\psi_i\sin\tau/\tau$ has its first zero at $\pi$; $C_N$ is constant to $5.2\times10^{-9}$ between the last two windows for $\psi_i=10^{-4}$, $1$ and $1.5$, and $\langle w\rangle$ in the last window is small. |
| MS-NUMBER | computed | The number constant $C_N$ changes by at most $1.3\times10^{-6}$ between the windows $300<\tau<350$ and $550<\tau<650$ for the six angles, while the energy constant $C_E$ changes by up to $8.9\times10^{-5}$; for $\psi_i=10^{-4}$, $C_E$ and $C_N$ equal $C_{\rm harm}$ to $2.6\times10^{-7}$ and $5.2\times10^{-7}$; IDA and CVODE give $C_N$ to $5.4\times10^{-9}$. |
| MS-OMEGAC | computed | With the cited $h$, $\Omega_{\rm m}$ and $\Omega_ch^2$, $\Omega_c=0.26416=0.83859\,\Omega_{\rm m}$: the matter that is not made of atoms is more than four fifths of all matter. |
| MS-ONSET | computed | The field first passes through the minimum at $\tau_1=2.780888$ for $\psi_i=10^{-4}$, the first zero of $J_{1/4}$, and later for larger angles, up to $\tau_1=5.575642$ ($H/m_{\rm ax}=0.08968$) for $\psi_i=1.5$; near the top of the potential the force is weak, $\tfrac12\sin3=0.0706$ at $\psi=1.5$. |
| MS-PRESSURE | computed | An exact identity makes the pressure, weighted by $a_{\rm sf}^3$ and averaged between two zeros of $\psi$, equal to the average of $r_{\rm vir}$, which is identically $0$ for a quadratic potential; the combination that the identity conserves drifts by less than $4\times10^{-8}$; the computed $\langle w\rangle$ is of order $10^{-11}$ or smaller for $\psi_i=10^{-4}$, and between $-5.838\times10^{-7}$ and $-6.372\times10^{-4}$ for $\psi_i$ from $0.3$ to $1.5$, equal to $-\psi_{\rm amp}^2/8$ to better than one per cent. |
| MS-RELIC | computed | With $n_{\rm ax}/s$ constant after the release and the number constant $C_N$, $\Omega_{\rm ax}h^2=0.120$ fixes the decay constant $F$ for each mass and initial angle (for example $8.9326\times10^{12}$ GeV at $m_{\rm ax}=10^{-5}$ eV and $\psi_i=1$); $F$ decreases as the mass grows and stays below $M_{\rm Pl}$: at most $4.8408\times10^{-2}\,M_{\rm Pl}$, at the Lyman-alpha bound for $\psi_i=0.3$, and $4.7516\times10^{-2}\,M_{\rm Pl}$ over the scanned masses alone. |
| MS-SIDM | computed | The potential has the quartic coupling $\lambda_{\rm ax}=-4m_{\rm ax}^2/F^2$ and no odd powers of $a_{\rm ax}$; the self-interaction of slow axions is attractive; $\sigma_{\rm self}/m_{\rm ax}$ is at most $5.49\times10^{-56}$ cm$^2$/g for $\psi_i=0.3$, $1$ and $1.5$ and $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, $55.26$ orders of magnitude below the bound of $1$ cm$^2$/g. |
| SP-ANOMDARK | computed | The anomaly coefficient of $\mathrm U(1)_{\rm PQ}$ is $10$ with two zeugons and $4$ with two gravitons; that of the gauge symmetry $\mathrm U(1)_\zeta$ is $0$ with both. |
| SP-CHANNELS | computed | The force of the zeugon attracts in the channel of spin zero of a pair of dark spinors of the two species, and repels in the pairs of one species. |
| SP-MASSTERM | computed | The lowest term of the energy that the bare masses allow is of second order in them, and it has period $\pi$ in the axion phase; no such term is linear in the bare masses. |
| SP-NDW | computed | The potential $1-\cos2\psi$ has exactly one minimum on the physical interval of $\psi$: the number of domain walls is $1$. |
| SP-NOQCD | computed | Every dark field is a singlet of the Standard Model, so the anomaly coefficients of the dark symmetries with two gluons are $0$: the axion has no coupling to gluons and is an axion-like particle rather than the axion of quantum chromodynamics. |
| SP-ONEBREAK | computed | A parity-invariant condensate of any Lorentz-scalar bilinear of dark spinors that carries the charge of $\mathrm U(1)_\zeta$ breaks $\mathrm U(1)_\zeta$ and $\mathrm U(1)_{\rm PQ}$ together: one phase is absorbed by the zeugon, and the other is a physical Nambu-Goldstone boson of $\mathrm U(1)_{\rm PQ}$, so the condensate that gives the zeugon its mass also breaks $\mathrm U(1)_{\rm PQ}$. |
| SP-PERIOD | computed | The axion phases $\psi$ and $\psi+\pi$ are related by the gauge rotation of $\mathrm U(1)_\zeta$ by the angle $\pi$, so the physical values of $\psi$ fill an interval of length $\pi$. |

# Revision 2: the axion of the one-field model (2026-12-09)

[Def] A Section 0 was added. It gives the dictionary $\psi=a/(2f_a)$, $F=2f_a$, $m_{\rm ax}=m_a$ under which the potential of
revision 1 is exactly the potential of the one-field axion, so that Sections 2 and 4 to 8 hold unchanged, and it replaces
the model-specific numbers of Sections 1, 3, 9 and 10 by those of Stage 4, revision 9 (claim OF-DMDE, programs
code/python/onefield_dmde.py and code/wolfram/onefield_dmde.wl). Sections 1, 3, 9 and 10 were left as written for the
withdrawn two-field model, and Section 0 says so.
