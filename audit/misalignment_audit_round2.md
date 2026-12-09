---
title: "Independent audit of the explanation of misalignment, round 2"
subtitle: "The findings of nine separate reviewers, each of whom saw one part of the corrected text and the claims ledger, and how each finding was resolved"
date: "2026-12-08"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit by a reviewer who sees only the text and the claims ledger. This
second round audited the document `docs/misalignment.md`, which explains what the remark "Dark matter: the axion works
as dark matter through misalignment" means, after the corrections that answered the 51 findings of the first round:
the version of 2026-12-08 at 21:37 PST, before its first commit, with 801 lines and the MD5 checksum
0010c9cd44aaa0fbbca8e697afb37e13. The claims ledger `ledger/claims.csv` then had 246 entries.

**How the document marks its statements.** Every statement of physics in the document carries a tag in square
brackets. $[\mathrm{C}{:}\,X]$ cites the entry $X$ of the claims ledger whose status is "computed": programs produced
its numbers and checked them. $[\mathrm{R}{:}\,X]$ cites an entry whose status is "cited", taken from a publication;
$[\mathrm{A}{:}\,X]$ an entry whose status is "assumed"; and [Def] marks a definition, a convention or a standard
textbook derivation that is written out in full where it is used. The words NOT COMPUTED mark what the document does
not compute. Appendix B of this record says what each ledger entry named in it states, and Appendix A lists the
symbols that the findings and the corrections use.

**The slices.** The document was cut into nine consecutive slices at the boundaries of its sections: lines 1 to 77
(Section 1), 78 to 186 (Sections 2 and 3), 187 to 286 (Sections 4 and 5), 287 to 342 (Section 6), 343 to 438 (the
opening of Section 7 and Sections 7.1 to 7.3), 439 to 520 (Sections 7.4 and 7.5), 521 to 597 (Section 8), 598 to 706
(Sections 9 to 11) and 707 to 801 (the two appendices). For each slice two files were made: the lines of the slice,
each with its line number in front, and the rows of the claims ledger that the tags of those lines cite (17, 21, 6, 5,
4, 7, 12, 20 and 12 rows). A third file held the whole document, numbered in the same way. Each slice went to a
separate reviewer: a separate run of an automated assistant of the same kind as the one that wrote the document. It
started with the instructions below and with the general instruction files of the environment in which it ran: two
files of rules for writing program code, and a two-line index of the notes kept on the project, which names the notes
and their subjects but does not contain them. It did not receive, and had no access to, the conversation in which the
document was written, and it was not told of the first round or of its findings. The instructions allowed the
reviewer to read, with the Read tool only, its two files, the numbered whole document and the full ledger, and forbade
any program or command of the shell, the web and any writing.

**The instructions.** They are those of the first round with three changes. First, the sentence of the first round
"Open no other file, run no program, use no web access, and write no file." was replaced by one that allows only the
Read tool, which opens a file, and forbids any program and any command of the shell, because the reviewers of the
first round had run such commands although they were told to run no program; the new sentence no longer says in words
that no other file may be opened, and the record of the run shows that no reviewer opened one. Second, the key of the
document in the instructions now says, as the key of the document itself does, that [Def] marks "a definition, a
convention or a standard textbook derivation written out in full". Third, the fourth kind of problem was changed to
match: a [Def] on a statement that is a result, "not a definition or a derivation written out in full". The instructions, in full, with the paths of the
files and the line numbers of the slice replaced by words in square brackets, and with long lines broken so that they
fit the page (a continuation line is indented by four spaces):

```
You are an independent auditor of one part of a physics document written for first-year PhD students.
    The rule you serve says: the auditor sees ONLY the text of the document and the claims ledger.

Read these two files with the Read tool:
- [the text file of the slice] : lines [first] to [last] of the document, each line prefixed by its line
    number. These are YOUR lines: report findings only for them.
- [the ledger file of the slice] : the rows of the claims ledger (CSV) that these lines cite.
You may also read [the numbered whole document] (the whole document, numbered the same way) to find a
    definition, an equation or a statement that your lines rely on, and [the claims ledger] for a ledger
    row that is not in the second file. Use only the Read tool: run no program and no shell command (no
    Bash, no grep, no sed), use no web access, and write no file.

How the document marks its statements: every statement of physics carries a tag. [C:ID] cites a claim
    computed by programs (ledger status "computed"); [R:ID] a claim cited from a publication (status
    "cited"); [A:ID] an assumption (status "assumed"); [Def] marks a definition, a convention or a
    standard textbook derivation written out in full. A number with a decimal point needs a tag in its
    sentence. A negative statement (something vanishes, is zero, does not couple, is negligible, is
    forbidden) needs a computed claim. "NOT COMPUTED" marks what was not computed; process text (how the
    work was done) needs no tag.

For every sentence and every equation of your lines, check and report only real problems that you have
    verified:
1. untagged: a statement of physics with no tag.
2. bad_tag: a tag whose ledger row is missing, or whose status does not match the letter of the tag.
3. overclaim: a sentence that says more than, or differs from, its ledger rows: a number, sign, range,
    unit, qualifier or scope that the rows do not support.
4. def_misuse: a [Def] on a statement that is a result, not a definition or a derivation written out in
    full.
5. contradiction: two statements that contradict each other, within your lines or between your lines and
    another part of the document that you read.
6. math: an equation, sign, factor, exponent, limit or step of a derivation in your lines that is wrong.
    Derive it yourself from what the document states before you report it, and give the correct form in
    the fix.
7. undefined: a symbol used in your lines that the document never defines. Search the whole document,
    including Appendix A, before you report it.
Do not report style or wording preferences. Be concrete: give the line, a short verbatim quote, the
    problem and the fix. Work quickly: you have at most five minutes, then you must return what you
    have.
```

Each reviewer returned, as structured data, the range of lines that it had checked and its findings: for each
finding the line, a short quotation, the kind of problem (one of the seven kinds of the instructions, or "other"), the
problem, the ledger rows that it compared and the fix.

**What the reviewers did.** The record of the run shows that the reviewers used the Read tool only and ran no
command. Each opened its two files, and each then read parts of the numbered whole document: the reviewer of slice 1
its lines 1 to 5; of slice 2 the lines 1 to 77, 480 to 679 and 680 to 769; of slice 3 the lines 1 to 186 and 560 to
679; of slice 4 the lines 150 to 286 and 342 to 401; of slice 5 the lines 200 to 342; of slice 6 the lines 340 to 439
and 225 to 339; of slice 7 the lines 440 to 519 and 1 to 140; of slice 8 the lines 120 to 239; and of slice 9, the
appendices, the lines 1 to 700 and then 1 to 706. The reviewer of slice 9 also read the first 60 lines of the full
ledger, its header and 59 entries. In all the nine reviewers made 44 calls of tools, nine of them to return their
findings.

**The limit of 360 seconds.** The author's rule A5 limits every agent and every stage to 360 seconds. The nine
reviewers ran at the same time, from 21:37:30 to 21:39:04 PST; each took between 35.9 and 93.3 seconds, and the whole
run 94.2 seconds. No timer was set for this run, so nothing would have stopped a reviewer that ran past the limit;
the run ended well within it. The times are those of the record of the run.

**What this audit cannot see.** Each reviewer read its own slice in full and some other parts of the document; only
the reviewer of the appendices read all of it, so a contradiction between distant parts could be missed. The
reviewers checked the text against the ledger, not against the programs, their reports or the cited publications.

# 2. The findings, verbatim

The 28 findings follow, numbered 1 to 28 in the order of the slices and, within a slice, in the order in which the
reviewer gave them. By the kinds of the instructions above, 18 are of the kind `overclaim`, 4 `def_misuse`, 3
`contradiction`, 2 `bad_tag` and 1 `untagged`; the two of the kind `bad_tag` concern tags whose ledger rows exist
and have the matching status but do not support the statement. Each gives the line, the
kind of problem and the ledger rows that the reviewer compared, then the quotation, the problem and the fix, in the
words of the reviewer. Long lines were broken so that they fit the page (a continuation line is indented by four more
spaces). The reviewers wrote most symbols in plain letters (psi for $\psi$, tau for $\tau$, m_ax for $m_{\rm ax}$, and
so on; Appendix A gives both forms). The line numbers refer to the version audited in this round; the corrections
described in the third part of this record have changed them since.

```
1. line 58, overclaim; rows compared: MS-DECAY
   quote: its mass is below twice the mass of the fermionic quasi-particles of the superfluid and twice
              the mass of the zeugon
   problem: MS-DECAY does not use the quasi-particle mass. It uses M = Sigma(0), the CJT pair amplitude
                at zero momentum, and says the pole mass of the quasi-particle is not computed. The
                factor 5.467e18 also holds only for 2e-20 eV <= m_ax <= 100 eV. The sentence states the
                mass comparison without the Sigma(0) qualifier and without the mass range, and draws an
                unqualified 'cannot decay'. Line 19 ('too light to decay into two of the fermionic
                quasi-particles') has the same missing qualifier.
   fix: Add the qualifiers, e.g.: 'below twice the CJT pair amplitude Sigma(0) (taken as the
            quasi-particle mass; the pole mass is NOT COMPUTED) and twice the zeugon mass, by a factor
            of at least 5.47e18 for psi_i=1 and 2e-20 eV <= m_ax <= 100 eV [C:MS-DECAY]'.

2. line 61, overclaim; rows compared: MS-SIDM
   quote: self-scattering, at most $5.49\times10^{-56}$ cm$^2$/g, is far below the observational bound
   problem: The ledger gives 5.49e-56 cm^2/g as the largest value only over psi_i = 0.3, 1, 1.5 and
                2e-20 eV <= m_ax <= 100 eV, with F taken from MS-RELIC. The sentence says 'at most' but
                gives no scope, so it reads as a general bound.
   fix: Add the scope: 'at most 5.49e-56 cm^2/g for psi_i = 0.3, 1, 1.5 and 2e-20 eV <= m_ax <= 100 eV
            (with the F that gives the observed density) [C:MS-SIDM]'.

3. line 185, overclaim; rows compared: DD-AXSHAPE; SP-MASSTERM
   quote: the points mark the three initial angles $\psi_i=0.3$, $1$ and $1.5$ used in this document
              [C:DD-AXSHAPE] [C:SP-MASSTERM]
   problem: The initial angles 0.3, 1 and 1.5 are attributed to DD-AXSHAPE and SP-MASSTERM. Neither row
                mentions any initial angle: DD-AXSHAPE covers the shape of the potential and SP-MASSTERM
                covers the lowest mass term. The decimal values 0.3 and 1.5 therefore have no supporting
                tag.
   fix: Mark the choice of angles as a convention ('used in this document [Def]'), or cite a row that
            lists them (MS-RELIC, MS-SIDM or MS-EXPANSION). Keep DD-AXSHAPE/SP-MASSTERM only for the
            potential.

4. line 134, def_misuse; rows compared: CS-SETA
   quote: and the pairs condense into a *superfluid*: a state with a nonzero expectation value ... [Def]
   problem: The [Def] defines the word 'superfluid', but it also covers the claim that the pairs
                actually condense, i.e. that a self-consistent nonzero condensate exists. That claim is
                a computed result, not a definition.
   fix: Add the computed tag for the existence of the condensate, for example '...the pairs condense
            [C:CS-SETA] into a superfluid: a state ... [Def]'.

5. line 161, overclaim; rows compared: DD-AXSHAPE
   quote: for a bare mass much smaller than the pair amplitude the energy density of a uniform axion
              field is
   problem: The text presents V(psi)=(m_ax^2F^2/4)(1-cos2psi) as exact for any bare mass 'much smaller
                than the pair amplitude'. DD-AXSHAPE supports this form only for m_mho/Delta <= 0.01,
                and only to 1.5e-5 of the potential's height (for the Stage-3 potential).
   fix: State the range and accuracy the row supports: '...for m_mho/Delta <= 0.01 the energy density of
            a uniform axion field equals, to 1.5×10^-5 of its height, V(psi)=... [C:DD-AXSHAPE]'.

6. line 159, overclaim; rows compared: AS-NOINST
   quote: (The symmetry has an anomaly with the zeugon, which is assumed to have no effect, because an
              abelian
   problem: The text says U(1)_PQ is an exact symmetry without the bare mass, and justifies this only by
                neglecting the zeugon anomaly. AS-NOINST also lists a gravitational anomaly of PQ and
                assumes gravitational instantons are not considered. The document leaves that part out,
                so the 'no potential at m_mho=0' statement rests on more than the text says.
   fix: Complete the parenthesis: '(The symmetry has anomalies with the zeugon and with gravity; their
            effects are assumed absent, because an abelian gauge field has no instantons in flat
            space-time and gravitational instantons are not considered [A:AS-NOINST].)'

7. line 151, contradiction; rows compared: CS-SETA
   quote: and the amplitude modes, oscillations of the size of the condensate, whose masses this
              document does not compute
   problem: CS-SETA, cited in this same sentence, reports an amplitude-mode mass for the KS method:
                m_sigma/Delta = 1.961, with an assumed kinetic coefficient 2 I_2. Saying flatly that the
                masses are not computed conflicts with the cited row. The statement also lacks the
                document's NOT COMPUTED marker.
   fix: Write 'whose masses are NOT COMPUTED in this document (only a KS estimate m_sigma/Delta=1.961,
            with an assumed kinetic coefficient, exists [C:CS-SETA]; Section 10)', or drop the KS
            estimate from the cited scope explicitly.

8. line 80, overclaim; rows compared: CI-PLANCK
   quote: Observations of the cosmic microwave background, of galaxies and clusters, and of
              gravitational lensing show that most
   problem: The only source cited is the Planck 2018 row, which covers CMB (plus lensing/BAO)
                parameters. It does not cover observations of galaxies and clusters. It also does not
                state that most matter is non-atomic; that only follows by combining Omega_c h^2=0.120,
                Omega_m=0.315 and h=0.674, which gives a fraction of about 0.84.
   fix: Restrict the sentence to what the row supports: 'The Planck measurements of the cosmic microwave
            background show that most of the matter (Omega_c h^2=0.120 of Omega_m h^2≈0.143) is not made
            of atoms [R:CI-PLANCK]'. Otherwise add a cited row for the galaxy and cluster evidence.

9. line 233, overclaim; rows compared: MS-EXPANSION
   quote: The axion does not drive the expansion. The expansion rate in the equation above is set by the
              radiation of the Standard Model
   problem: MS-EXPANSION supports only one thing: the axion's share of the total density when H = m_ax
                (at most 3.41e-5). The heading and the sentence after it make an unscoped claim, but
                'the equation above' also covers the matter era (gamma_H = 2, line 216). The document
                says the axion is all of the dark matter (lines 15-17, 52-56). So after matter-radiation
                equality the axion dominates the expansion. Read without a scope, the sentence
                contradicts the rest of the document.
   fix: Limit the claim to the release, as Section 9 item 7 does (line 626): 'At the release the axion
            does not drive the expansion: the expansion rate is then set by the Standard Model
            radiation, and the axion's own energy is too small to change it [C:MS-EXPANSION].'
            Optionally add that, as the dark matter, the axion dominates the expansion after equality.

10. line 243, overclaim; rows compared: MS-PRESSURE
   quote: an exact identity of Section 7 holds along both computed solutions to better than
              $4\times10^{-8}$
   problem: MS-PRESSURE says the identity is exact (symbolic). What it says is below 4e-8 is the drift
                of 'the implied conserved combination' along the CVODE and IDA solutions. The sentence
                instead puts the 4e-8 on the identity itself, which the row does not state.
   fix: Write: 'the combination conserved by the exact identity of Section 7 drifts by less than 4e-8
            along both computed solutions [C:MS-PRESSURE]'.

11. line 326, contradiction; rows compared: MS-ONSET;MS-BESSEL
   quote: The field is frozen while $H\gg m_{\rm ax}$, is released near $H\approx m_{\rm ax}$ (dashed
              line)
   problem: Lines 303-306 and 313-318 identify the release with the first zero tau_1. They put it at
                H/m_ax = 0.1798 for small angles and down to 0.0897 for psi_i = 1.5, which is a factor
                5.6 to 11 below H = m_ax. The text also calls 'H ≈ m_ax' only a rule of thumb and a
                convention. The caption, which shows psi_i = 1e-4, 1 and 1.5, says as a fact that the
                field is released near H ≈ m_ax. Neither MS-ONSET nor MS-BESSEL supports this.
   fix: Say that the dashed line marks the reference moment H = m_ax (tau = 1/2), which defines T_osc,
            and that the field first crosses the minimum later, at H/m_ax = 0.180, 0.148 and 0.090 for
            psi_i = 1e-4, 1 and 1.5 [C:MS-ONSET].

12. line 334, overclaim; rows compared: MS-BESSEL
   quote: $0.0806\,\psi_i\tau^{-7/4}$, that is, by at most the fraction $(3/32)/\tau$ of its amplitude
   problem: The ledger gives the maximum deviation as 8.0632e-2 tau^(-7/4) and A·3/32 as 8.0629e-2. The
                measured bound is therefore slightly larger than (3/32)/tau times the amplitude, so 'at
                most the fraction (3/32)/tau' is not supported. 'At most 0.0806' also falls below the
                measured 0.080632. Line 329 has the same problem: 'at most 0.0748 τ^{-3/2}' is below the
                ledger's 7.48017e-2.
   fix: Write 'by at most 0.08063 psi_i tau^{-7/4}, which is about the fraction (3/32)/tau of its
            amplitude (A·3/32 = 0.08063)'. On line 329 write 'at most 0.07480 τ^{-3/2}'.

13. line 407, overclaim; rows compared: MS-PRESSURE
   quote: | $10^{-4}$ | $-1.5\times10^{-11}$ | $-2.8\times10^{-12}$ | $-4.2\times10^{-12}$ |
   problem: For psi_i = 1e-4 the ledger row gives only 'of order 1e-11 ... (zero within the integration
                accuracy)'. It does not give the three values -1.5e-11, -2.8e-12 and -4.2e-12. Line 414
                also says the average is 'of order 10^{-11}', but two of the three table values are of
                order 1e-12.
   fix: Either add the three values to the MS-PRESSURE ledger row, or replace them in the table with
            'O(1e-11), zero within accuracy'. Change line 414 to 'of order 10^{-11} or smaller' so it
            matches the table.

14. line 357, bad_tag; rows compared: MS-PRESSURE
   quote: for a general potential the same steps give twice the average kinetic energy equal to the
              average of $\psi$ times the derivative
   problem: The general-potential virial theorem, <psi'^2> = <psi dV/dpsi>, is tagged [C:MS-PRESSURE].
                That row covers only the expanding-universe identity for V_1 = sin^2(psi)/2 and its
                numerical checks, not the general frictionless virial theorem. The statement itself is
                right: d(psi psi')/dtau = psi'^2 - psi V', averaged to zero. It is a textbook step
                written out in the same paragraph.
   fix: Tag the general-potential sentence [Def], since its derivation is written out ('the same steps
            give'), or add the general statement to the MS-PRESSURE row.

15. line 385, untagged; rows compared: none
   quote: The weight $\tau^{\gamma_{\rm H}}\propto a_{\rm sf}^3$ makes $\langle w\rangle$ the ratio of
              the pressure to the energy of the matter in a comoving volume.
   problem: This sentence is a statement of physics with no tag. The [C:MS-PRESSURE] before it belongs
                to the equation. The fact is correct and follows from Section 4 (a_sf^3 ∝ t^gamma_H,
                line 217), but the sentence needs its own tag.
   fix: Append [Def] and cite Section 4: 'The weight tau^gamma_H ∝ a_sf^3 (Section 4) makes ... [Def].'

16. line 518, overclaim; rows compared: none
   quote: So the conclusions of this section hold in the matter era too, for the three computed angles
   problem: MS-MATTER supports only three things in the matter era: C_N stays constant to 5.2e-9, the
                small-angle limits hold (first zero pi, tau^2<E_ax> -> psi_i^2/2), and <w> was measured
                in the last window for psi_i = 1 and 1.5. It does not support the other conclusions of
                Section 7. No anharmonic-factor table, no exact-formula comparison and no C_E drift was
                computed for the matter era, and <w> was measured in one window only, so the claim that
                the pressure 'tends to zero' is not shown there.
   fix: Narrow the sentence to what was computed: 'So in the matter era too the number per comoving
            volume is conserved and the average pressure in the last window is small, for the three
            computed angles psi_i = 10^-4, 1 and 1.5 [C:MS-MATTER].'

17. line 482, overclaim; rows compared: none
   quote: and it is the quantity that fixes the relic density (Section 8) [C:MS-NUMBER]
   problem: MS-NUMBER covers only the constancy of C_N and C_E, their agreement with C_harm, and
                IDA/CVODE agreement. It says nothing about C_N fixing the relic density, so the tag does
                not support this part of the sentence.
   fix: Tag the relic-density clause with the Section 8 claim that computes the relic density from C_N,
            or reword it as a pointer with no claim, e.g. 'it is used in Section 8 to compute the relic
            density'.

18. line 540, overclaim; rows compared: MS-NUMBER, AS-GCONST
   quote: the constant $C_N$ then contains the whole history of the release exactly [C:MS-NUMBER]
   problem: MS-NUMBER only shows that C_N stays constant to 1.3e-6 between the windows 300<tau<350 and
                550<tau<650, and that IDA and CVODE agree to 5.4e-9. The word 'exactly' says more than
                that. The statement also rests on the assumption AS-GCONST, not on a computation alone.
   fix: Replace 'exactly' with 'to the accuracy computed (C_N constant to 1.3e-6 between the windows)
            [C:MS-NUMBER]', and keep it under [A:AS-GCONST].

19. line 575, overclaim; rows compared: MS-RELIC, MS-ANHFAC
   quote: with $C_N=0.544732$
   problem: The sentence tags the value C_N = 0.544732 for psi_i = 1 only with [C:MS-RELIC], but the
                MS-RELIC row does not state any value of C_N. The value comes from the table of Section
                7.5 (line 502), which is tagged [C:MS-ANHFAC].
   fix: Add [C:MS-ANHFAC] after 'C_N=0.544732', or add the value of C_N to the MS-RELIC row.

20. line 542, contradiction; rows compared: CI-GSTAR, CI-NEFFSM, MS-EXPANSION
   quote: the values today, $g_*=3.36$ and $g_{*s}=3.91$
   problem: Today g_* = 2 + (7/8)(2)N_eff(4/11)^{4/3}. The value 3.36 corresponds to N_eff = 3 (2 +
                5.25*0.25956 = 3.363). Lines 583-584 use N_eff = 3.044 for the same radiation, which
                gives g_* = 3.383. The document therefore uses two different neutrino contents. The
                value g_* = 3.360 at T_osc for 2e-20 eV enters T_osc and F in the table.
   fix: Either say that g_* = 3.36 is the N_eff = 3 value (instantaneous decoupling) and that the
            difference from N_eff = 3.044 (g_* = 3.383) is neglected, or use g_* = 3.383 consistently.

21. line 587, overclaim; rows compared: MS-EXPANSION
   quote: So the axion has long been cold matter when structures start to grow, which is test 2 of
              Section 2
   problem: MS-EXPANSION only establishes that T_osc lies far above T_eq, so the oscillation starts in
                the radiation era. 'Has been cold matter' also needs the vanishing average pressure
                (MS-PRESSURE) and the conserved number (MS-NUMBER). The slow-particle part of test 2
                includes the momenta from inflationary fluctuations, which line 492 marks NOT COMPUTED.
   fix: Tag with [C:MS-EXPANSION] [C:MS-PRESSURE] [C:MS-NUMBER] and add that the small momenta from
            fluctuations during inflation are NOT COMPUTED (Section 7.5).

22. line 612, bad_tag; rows compared: AS-NOTHERM; SP-NDW
   quote: no domain walls, sheets that would separate regions in different states of the field, form
              inside the observable universe [A:AS-NOTHERM]
   problem: This is a negative statement (no domain walls form), so the rule requires a computed claim.
                It is tagged only with the assumption AS-NOTHERM, and that row never mentions domain
                walls. The conclusion follows from two things together: one value psi_i in the whole
                observable universe (AS-NOTHERM) and exactly one vacuum on the physical range, N_DW = 1
                (SP-NDW, computed).
   fix: Tag it [A:AS-NOTHERM] [C:SP-NDW], and say that no walls form because a single initial value
            relaxes into the unique vacuum (N_DW = 1).

23. line 608, overclaim; rows compared: AS-NOTHERM
   quote: restoring the Peccei-Quinn symmetry would need a much higher dark temperature, of the order of
              the pair amplitude
   problem: AS-NOTHERM states only the bound T_d <= M/154 and that it excludes the post-inflation case.
                It says nothing about the restoration temperature of the PQ symmetry being of the order
                of the pair amplitude. No ledger row supports that scale.
   fix: Remove 'of the order of the pair amplitude', or add it to the ledger as an assumption (or as a
            computed critical temperature) and cite that row.

24. line 648, def_misuse; rows compared: MS-SIDM
   quote: [Def] At tree level and at threshold, the quartic coupling gives the cross-section of the
              scattering of two axions
   problem: The formula sigma_self = lambda_ax^2/(128 pi m_ax^2) is stated without a derivation, so
                [Def] does not apply: it is neither a definition nor a derivation written out in full.
                The formula itself is correct (|M| = |lambda|, s = 4 m^2, a factor 1/2 for identical
                particles), and the end of the sentence already cites MS-SIDM, which contains it.
   fix: Remove the leading [Def] and rely on [C:MS-SIDM], or write out the short derivation (amplitude
            -lambda_ax, dsigma/dOmega = |M|^2/(64 pi^2 s), s = 4 m_ax^2, factor 1/2) before keeping
            [Def].

25. line 767, overclaim; rows compared: CS-SETA; MS-DECAY; MS-* rows
   quote: [Def] Three programs produce and check every computed number of this document.
   problem: The three programs (code/rust/misalign, code/wolfram/misalign_check.wl,
                code/python/misalign_check.py) produce only the MS-* claims. The document also cites
                computed numbers from other claims: F = 0.04809, 0.04813, 0.04630 Lambda_UV and HS/KS
                masses 0.1992, 0.1869 Lambda_UV [C:CS-SETA] (lines 177-180, 665-666), plus SP-*, MA-*,
                CS-AXMASS and DD-AXSHAPE. The ledger row CS-SETA names code/rust/condensate/src/main.rs
                and code/python/condensate_check.py, which are not among the three programs. The
                sentence is also a factual statement about the results carrying [Def].
   fix: Restrict the scope: 'Three programs produce and check every number of the claims MS-* (the
            misalignment computation); the numbers of the dark sector (CS-SETA, SP-*, MA-*, CS-AXMASS,
            DD-AXSHAPE) come from the programs named in their ledger rows.'

26. line 718, def_misuse; rows compared: SP-CHANNELS
   quote: | $S$ | the total spin of a pair ($S=0$ in the superfluid) |
   problem: 'S=0 in the superfluid' is a computed result. In the body (line 137) it carries
                [C:SP-CHANNELS]. In Appendix A it carries only the blanket [Def] of line 709.
   fix: Either drop the parenthetical, giving '| $S$ | the total spin of a pair |', or tag it: '($S=0$
            in the superfluid [C:SP-CHANNELS])'.

27. line 725, def_misuse; rows compared: SP-PERIOD
   quote: measured from the vacuum ($\psi$ and $\psi+\pi$ are the same state)
   problem: That psi and psi+pi are the same physical state is a computed result. In the body (lines
                168-169) it carries [C:SP-PERIOD]. In the symbol table it carries only the blanket
                [Def].
   fix: Add the tag inside the parenthesis: '($\psi$ and $\psi+\pi$ are the same state [C:SP-PERIOD])',
            or remove the parenthetical from the symbol table.

28. line 709, overclaim; rows compared: none
   quote: Every symbol used in this document, with its one meaning [Def].
   problem: The table claims to be complete but leaves out symbols that the document uses. (1) The
                general oscillation average $\langle\cdot\rangle$, defined at line 340 and used in
                $\langle E_{\rm ax}\rangle$, $\langle\psi'^2\rangle$, $\langle\psi^4\rangle$ and
                $\langle a_{\rm ax}^4\rangle$. Only $\langle w\rangle$ is listed, and it is a
                differently weighted average. (2) The transpose $\mathsf T$ in $\mho_1^{\mathsf
                T}\Gamma_{\rm pair}\mho_2$ (line 136). (3) The space-time point $x$ in $a_{\rm ax}(x)$
                (line 155). Only the bold comoving $\mathbf x$ is listed.
   fix: Add rows: '| $\langle\cdot\rangle$ | the average over one oscillation (unweighted); $\langle
            w\rangle$ is the $a_{\rm sf}^3$-weighted average of $w$ |', '| ${}^{\mathsf T}$ | transpose
            |', and '| $x$ | a point of space-time |'.
```

# 3. How each finding was resolved

Every finding was checked by the writer of the document against the audited text, the ledger and, where a number was
concerned, the reports of the programs. A finding is *confirmed* if the problem is real as stated, *confirmed in part*
if the problem is real but its description is partly wrong, and *refuted* if there is no problem. Of the 28 findings,
26 were confirmed and 2 confirmed in part; none was refuted. Every one led to a change of the document, and some also
to a change of the ledger or of the programs. Where a correction needed a number that no program had yet computed,
the program was changed and run first, and the sentence was written from its verified output (the author's rule E6:
program, then verified output, then sentence). After the corrections the claims gate of the project, which checks
every tag of the document against the ledger and every computed claim against the reports of the programs, passed on
the document with no problem: 248 ledger entries and 646 checks that pass. (The gate also counted the same six
failing checks as after the first round; they belong to the report of an unfinished program that is not yet part of
the project, and no ledger entry uses them.)

**Why two findings were confirmed only in part.** In finding 7 the reviewer saw a contradiction between the sentence
that the masses of the amplitude modes are not computed and the computed claim that gives a Kohn-Sham estimate of
one of them. There is an estimate, but it rests on an assumed coefficient of the kinetic term, and the CJT treatment
that the document uses does not compute these masses; the sentence was incomplete rather than contradictory, and it
now says both. In finding 18 the reviewer read "exactly" as a claim about the numerical precision of $C_N$, which the
ledger gives as $1.3\times10^{-6}$. The word was meant to say that $C_N$ is computed from the full solution, with no
approximation of the release itself, which is true; but the sentence did not say so and gave no precision, and it now
says both.

**The changes of the ledger.** Three entries were changed and two were added; none changed its status.

* AS-NOTHERM (assumed): the entry now says why the bound on the dark temperature excludes the case in which the
  symmetry breaks after inflation: the critical dark temperature at which the condensate dissolves and the symmetry
  is restored is taken to lie above $M/154$, and that temperature is NOT COMPUTED (finding 23).
* CI-NEFFSM (cited): the statement now says that the value $N_{\rm eff}=3.044$ comes from a calculation that follows
  the decoupling of the neutrinos through their collisions, with the oscillations of their flavours and the
  corrections of quantum electrodynamics at finite temperature, rather than taking the decoupling as instant (finding
  20).
* MS-PRESSURE (computed): the values of $\langle w\rangle$ for $\psi_i=10^{-4}$ in the three windows, from CVODE,
  and the value from IDA in the last window, were added (finding 13).
* MS-GSTAR (computed, new): $g_*$ and $g_{*s}$ after the annihilation of electrons and positrons for photons and
  three species of neutrinos that decouple instantly, the entropy density today that follows from them, and the effect
  of $N_{\rm eff}=3.044$ on $g_*$ and on the decay constants (finding 20).
* MS-OMEGAC (computed, new): the fraction $\Omega_c$ of the critical density in matter that is not made of atoms, and
  its share $\Omega_c/\Omega_{\rm m}$ of all matter (finding 8).

**The changes of the programs.** The Rust check MS13, the Wolfram Language check MW13 and the Python check MY12 were
added for the two new claims and were run before the sentences that use them were written. Each computes
$\Omega_c=\Omega_ch^2/h^2$ and its share of $\Omega_{\rm m}$; $g_*$ and $g_{*s}$ for three species of neutrinos that
decouple instantly, and from $g_{*s}$ the entropy density today; $g_*$ for $N_{\rm eff}=3.044$; and the change of the
decay constants of the relic table when this value of $g_*$ replaces the cited one below the first step of $g_*$.

**The findings one by one.** In the table, a section, figure or appendix is one of the audited document.

| finding | line | verdict | what was done |
|:--|:--|:--|:--|
| 1 | 58 | confirmed | The mass of the quasi-particles is now said to be taken as the pair amplitude at zero momentum, $\Sigma(0)$ (Section 10), and the factor $5.47\times10^{18}$ is given with its full scope: $\psi_i=1$, the superfluid of Section 3 and $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV [C:MS-DECAY]. |
| 2 | 61 | confirmed | Now "its self-scattering cross-section per unit mass, at most $5.49\times10^{-56}$ cm$^2$/g", with its scope, $\psi_i=0.3$, $1$ and $1.5$ and $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV [C:MS-SIDM] [R:CI-SIDM]. |
| 3 | 185 | confirmed | The tags of the potential now follow its formula [C:DD-AXSHAPE] [C:SP-MASSTERM], the harmonic approximation is marked [Def], and the three initial angles are said to be the examples that the document uses [Def]. |
| 4 | 134 | confirmed | The superfluid is now said to be "computed for one choice of the parameters of the model, called set A below" [C:CS-SETA]; [Def] stays on the description of the pair, and the transpose is defined. |
| 5 | 161 | confirmed | Now: for a bare mass "of at most one hundredth of the pair amplitude" the energy density of a uniform axion field is given by the formula "to $1.5\times10^{-5}$ of its height" [C:DD-AXSHAPE]. |
| 6 | 159 | confirmed | The parenthesis now names both anomalies of the symmetry, with the zeugon and with gravity [C:SP-ANOMDARK], says what they are (loops of the dark spinors break the symmetry in the presence of these fields) [Def], and says why both are assumed to have no effect [A:AS-NOINST]. |
| 7 | 151 | confirmed in part | The sentence now says that the masses of the amplitude modes are NOT COMPUTED in the CJT treatment used here, and that the Kohn-Sham construction gives one estimate, $1.961$ times its pair amplitude, which rests on an assumed coefficient of the kinetic term [C:CS-SETA]. |
| 8 | 80 | confirmed | The sentence now states only what the cited entry gives, the Planck values $\Omega_{\rm m}=0.315$, $\Omega_ch^2=0.120$ and $h=0.674$ [R:CI-PLANCK]; the galaxies, the clusters and gravitational lensing are no longer named. That most matter is not made of atoms now rests on the new computed claim $\Omega_c=0.2642=0.8386\,\Omega_{\rm m}$ [C:MS-OMEGAC], whose checks were run before the sentence was written. |
| 9 | 233 | confirmed | Now "At its release the axion does not drive the expansion" [C:MS-EXPANSION]; a parenthesis adds that much later, after matter-radiation equality, the axion, as the dark matter, is most of the matter that then sets the expansion [C:MS-RELIC] [C:MS-OMEGAC]. |
| 10 | 243 | confirmed | Now: "the quantity that an exact identity of Section 7 conserves stays constant along both computed solutions to better than $4\times10^{-8}$" [C:MS-PRESSURE]. |
| 11 | 326 | confirmed | The caption now says that the field starts to move as $H$ approaches $m_{\rm ax}$ [C:MS-FROZEN]; that the dashed line marks $H=m_{\rm ax}$, the reference moment that defines $T_{\rm osc}$ [Def]; and that the field first passes through the minimum later, at $H/m_{\rm ax}=0.180$, $0.148$ and $0.090$ for the three angles of the figure, $\psi_i=10^{-4}$, $1$ and $1.5$ [C:MS-ONSET]. |
| 12 | 334 | confirmed | The two bounds now have more digits and are rounded upward, so that they lie above the computed values: the error of the asymptotic form is at most $0.074802\,\tau^{-3/2}$ (the computed coefficient is $0.0748017$), and the integrated solutions differ from the late-time form by at most $0.08064\,\psi_i\tau^{-7/4}$ (computed: $0.080632\,\psi_i\tau^{-7/4}$), which is now said to be close to $0.08063\,\psi_i\tau^{-7/4}$, the fraction $(3/32)/\tau$ of the amplitude, rather than at most that fraction [C:MS-BESSEL]. |
| 13 | 407 | confirmed | The three values from CVODE that the table shows for $\psi_i=10^{-4}$, and the value from IDA in the last window, were added to the entry MS-PRESSURE with four digits; the text now says that the table was computed by the Rust program, and that these averages are "of order $10^{-11}$ or smaller" and depend on the integrator [C:MS-PRESSURE]. |
| 14 | 357 | confirmed | The general virial theorem is a standard step; it is now written out, with $\psi''$ equal to minus the derivative of the potential with respect to $\psi$, under [Def]. |
| 15 | 385 | confirmed | The weight $\tau^{\gamma_{\rm H}}\propto a_{\rm sf}^3$ now refers to Section 4, where it follows from the growth of the scale factor, and the sentence carries [Def]. |
| 16 | 518 | confirmed | Narrowed to what was computed for the matter era: for the three angles the number per comoving volume is conserved and the average pressure in the last window is small [C:MS-MATTER]; the other results of the section are said to be computed for the radiation era only. |
| 17 | 482 | confirmed | The constancy now carries [C:MS-NUMBER], and the relic density, which Section 8 computes from this quantity, carries [C:MS-RELIC]. |
| 18 | 540 | confirmed in part | Now: "the constant $C_N$, computed from the full solution, then contains the whole history of the release, with no approximation of the release itself, and its computed value is constant to $1.3\times10^{-6}$" [C:MS-NUMBER], under [A:AS-GCONST]. |
| 19 | 575 | confirmed | The value of $C_N$ now refers to Section 7.5 and carries [C:MS-ANHFAC]. |
| 20 | 542 | confirmed | A new paragraph derives $g_*=3.363$ and $g_{*s}=43/11=3.909$ for photons and three species of neutrinos that decouple instantly, the cited $3.36$ and $3.91$ to two decimals; defines $N_{\rm eff}$; and gives the effect of $N_{\rm eff}=3.044$, which makes $g_*=3.383$: the decay constants would be lower by at most $2.514\times10^{-3}$ of their value, at the Lyman-alpha bound [C:MS-GSTAR]. The new claim MS-GSTAR was computed before the paragraph was written, and the entry CI-NEFFSM now says how the cited value was calculated. The document keeps the cited values [Def]. |
| 21 | 587 | confirmed | The sentence now says that, when structures start to grow, the axion has long been cold matter, a condensate of axions at rest whose average pressure tends to zero and whose number per comoving volume is conserved [C:MS-EXPANSION] [C:MS-PRESSURE] [C:MS-NUMBER], except for the small momenta that the fluctuations of the field during inflation add, which are NOT COMPUTED. |
| 22 | 612 | confirmed | The statement on domain walls now rests on both of its supports: one value of $\psi_i$ in the observable universe [A:AS-NOTHERM], and one vacuum of the potential, into which the field settles everywhere [C:SP-NDW]. |
| 23 | 608 | confirmed | The claim that restoring the symmetry needs a dark temperature of the order of the pair amplitude was removed, because no entry supports it. The text and the entry AS-NOTHERM now say that the assumption takes the critical temperature at which the condensate dissolves to lie above $M/154$, and that this temperature is NOT COMPUTED. |
| 24 | 648 | confirmed | The cross-section is now derived step by step under [Def]: the amplitude $-\lambda_{\rm ax}$, the cross-section per unit solid angle at threshold, the integral over all directions and the factor $\tfrac12$ for identical particles; the result carries [C:MS-SIDM]. |
| 25 | 767 | confirmed | The sentence now says that the three programs produce and check the numbers of the claims whose names begin with MS. A new table lists the other 14 computed claims that the document cites, with their checks and programs, and a sentence says in which folders the programs are. |
| 26 | 718 | confirmed | The row of $S$ now carries [C:SP-CHANNELS], and the row of $M$ says that the numbers of the document take $M$ as $\Sigma(0)$. |
| 27 | 725 | confirmed | The row of $\psi$ now carries [C:SP-PERIOD] on the statement that $\psi$ and $\psi+\pi$ are the same state. |
| 28 | 709 | confirmed | Rows were added for the three symbols that the reviewer named, the average $\langle\cdot\rangle$, the transpose and the point $x$ of space-time, and for two more that the writer of the document found, the index $\mu$ and the imaginary unit $i$; the rows of $N_{\rm eff}$ and $\Omega$ were completed. |

**Further changes made while answering the findings.** Some corrections were carried to the other places of the
document that said the same thing, and the appendix of the programs was brought up to date:

* Section 1, which summarizes the results, now gives the scope of the bound on decays ($\psi_i=1$,
  $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, and the mass of the quasi-particles taken as $\Sigma(0)$) and
  says that the self-scattering was computed for the computed angles and masses (findings 1 and 2); item 7 of the
  list of Section 11 gives the same scope of the bound on decays (finding 1).
* Section 6 now says that $C_N$ is computed from the full solution, so that no approximation of the release, such as
  a sudden start of the oscillation at $T_{\rm osc}$, enters it; it said that $C_N$ "carries the exact history of the
  release" (finding 18).
* Item 6 of the list of Section 9 now names both anomalies of the symmetry, with the zeugon and with gravity
  (finding 6).
* Section 10 now says that Section 3 gives the one Kohn-Sham estimate of the mass of an amplitude mode (finding 7),
  and its list of what is not computed now includes the critical temperature at which the condensate dissolves
  (finding 23).
* Appendix B of the document now lists the checks of the two new claims, and its block of commands gives the new
  ranges of checks (MS01 to MS13, MW01 to MW13 and MY01 to MY12).

# Appendix A. The symbols used in this record

The reviewers' plain spelling of a symbol, where they used one, is given in brackets.

| symbol | meaning |
|:--|:--|
| $\mho_j$, $j=1,2$ | the two species of the dark spinor, a four-component fermion field with complex Grassmann components [mho1, mho2, mho_1, mho_2] |
| $m_\mho$; $m_{\mho1}$, $m_{\mho2}$ | the bare mass of the dark spinor (it may be zero); the bare masses of the two species where they are written apart (the model takes them equal) [m_mho; m_mho1, m_mho2] |
| $\mathrm U(1)_\zeta$, $\mathrm U(1)_{\rm PQ}$ | the dark gauge symmetry, whose gauge boson is the zeugon; the global Peccei-Quinn symmetry of the dark sector, whose Nambu-Goldstone boson is the axion [zeta, PQ] |
| $M$, $M_\zeta$ | the mass of the fermionic quasi-particles of the superfluid (in the numbers of the document taken as $\Sigma(0)$); the mass of the zeugon [M, M_zeta] |
| $\Sigma(0)$ | the pair amplitude of the CJT method at zero momentum [Sigma(0)] |
| $\Delta$ | the pair amplitude of the methods HS and KS, which does not depend on the momentum [Delta] |
| $\Delta_{\rm LL}$, $\Delta_{\rm RR}$ | the pair fields of the left-handed and of the right-handed components of the dark spinors, the two parts of the condensate; the star is the complex conjugate [Delta_LL, Delta_RR] |
| $\Gamma_{\rm pair}$ | the Dirac matrix of the spin-zero pair $\mho_1^{\mathsf T}\Gamma_{\rm pair}\mho_2$ [Gamma_pair] |
| ${}^{\mathsf T}$ | the transpose of a dark spinor [^T] |
| $0^+$, $0^-$ | spin zero with even parity (a scalar); spin zero with odd parity (a pseudoscalar) [0+, 0-] |
| $S$ | the total spin of a pair ($S=0$ in the superfluid) |
| CJT, HS, KS | the three methods of computing the superfluid: the method of Cornwall, Jackiw and Tomboulis, in which the pair amplitude depends on the momentum; the Hubbard-Stratonovich auxiliary field; and a Kohn-Sham construction; the last two have a pair amplitude that does not depend on the momentum |
| set A | one choice of the parameters of the model of the dark sector, for which the superfluid was computed |
| $\Lambda_{\rm UV}$ | the momentum cutoff of the theory of the dark sector [Lambda_UV] |
| $a_{\rm ax}$ | the axion field [a_ax; a in some findings] |
| $F$ | the axion decay constant [F] |
| $\psi$, $\psi_i$ | the axion phase $a_{\rm ax}/F$, measured from the vacuum, where $\psi=0$; its initial value [psi, psi_i] |
| $\psi_{\rm amp}$ | the amplitude of the oscillation of $\psi$ [psi_amp] |
| $m_{\rm ax}$ | the axion mass [m_ax; m or m_a in some findings] |
| $V$, $V_1$, $dV_1/d\psi$ | the axion potential, $V=\tfrac14m_{\rm ax}^2F^2(1-\cos2\psi)$; the same in units of $m_{\rm ax}^2F^2$, $V_1=\tfrac12\sin^2\psi$; the derivative of $V_1$ with respect to $\psi$ [V, V_1, dV_1/dpsi; V_1' in some findings] |
| $\lambda_{\rm ax}$ | the quartic self-coupling of the axion, $24$ times the coefficient of $a_{\rm ax}^4$ in $V$ [lambda_ax] |
| $\sigma_{\rm self}$ | the cross-section of the scattering of two axions at threshold [sigma_self, sigma] |
| $t$, $\tau$ | cosmic time; the oscillation clock $m_{\rm ax}t$ [t, tau] |
| $'$; an overdot | the derivative with respect to $\tau$; the derivative with respect to $t$, as in $\dot a_{\rm sf}$ ['] |
| $a_{\rm sf}$ | the scale factor of the universe [a_sf; a in some findings] |
| $H$, $h$ | the expansion rate $\dot a_{\rm sf}/a_{\rm sf}$; $h$, its present value in units of $100$ km/s/Mpc [H, h] |
| $\gamma_{\rm H}$ | $3Ht$: $\tfrac32$ in the radiation era, $2$ in the matter era [gamma_H; g or gamma in some findings] |
| $M_{\rm Pl}$ | the reduced Planck mass [M_Pl] |
| $\rho$, $p$, $w$ | the energy density, the pressure and the equation of state $p/\rho$ of a fluid [rho, p, w] |
| $\rho_{\rm ax}$; $E_{\rm ax}$, $P_{\rm ax}$ | the energy density of the axion field; its energy density and pressure in units of $m_{\rm ax}^2F^2$ [rho_ax; E_ax, P_ax; E and P in some findings] |
| $\langle\cdot\rangle$, $\langle w\rangle$ | an average over one oscillation, or over the whole oscillations of a window of the clock; the average of the equation of state over whole oscillations, weighted by $a_{\rm sf}^3$ [<w>] |
| $\rho_{\rm crit}$ | the critical density, the total energy density of a spatially flat universe with the present expansion rate [rho_crit] |
| $r_{\rm vir}$ | the virial remainder, $\tfrac12\psi\,dV_1/d\psi-V_1$ [r_vir] |
| $c_2$, $c_4$ | the coefficients of $\tau^2$ and $\tau^4$ in the power series of $\psi$ in $\tau$ [c2, c4, c_2, c_4] |
| $J_{1/4}$, $\nu_{\rm B}$, $\Gamma(\cdot)$ | the Bessel function of the first kind of order $\nu_{\rm B}=\tfrac14$, where $\nu_{\rm B}=(\gamma_{\rm H}-1)/2$ in the radiation era; Euler's Gamma function [J_(1/4), J_{1/4}, nu, Gamma] |
| $A$ | the constant $\Gamma(\tfrac54)2^{1/4}\sqrt{2/\pi}=0.8600399873$ of the late-time form of the small-angle solution [A] |
| $\tau_1$ | the first time at which $\psi=0$ [tau_1] |
| $n_{\rm ax}$ | the number density of axions [n_ax] |
| $C_{\rm harm}$, $C_E$, $C_N$ | the harmonic constant, the late-time value of $\tau^{3/2}\langle E_{\rm ax}\rangle$ for the small-angle solution in the radiation era; the energy constant $\langle\tau^{3/2}E_{\rm ax}\rangle$; the number constant, the late-time value of $\tau^{\gamma_{\rm H}}n_{\rm ax}/(m_{\rm ax}F^2)$ [C_harm, C_E, C_N] |
| $T$, $T_{\rm osc}$, $T_{\rm eq}$, $T_0$ | the temperature of the plasma of the Standard Model; its value when $H=m_{\rm ax}$; its value at matter-radiation equality; the temperature of the photons today [T, T_osc, T_eq, T0] |
| $T_d$ | the temperature of the dark sector [T_d] |
| $g_*$, $g_{*s}$ | the effective numbers of relativistic degrees of freedom of the Standard Model, for the energy and for the entropy [g_*, g_*s] |
| $s$, $s_0$ | the entropy density of the plasma of the Standard Model; its value today [s, s0] |
| $\Omega_{\rm ax}$, $\Omega_c$, $\Omega_{\rm m}$, $\Omega_{\rm r}$ | densities today as fractions of $\rho_{\rm crit}$: of the axion; of the matter that is not made of atoms (observed as $\Omega_ch^2$); of all matter; of radiation [Omega, Omega_c, Omega_m] |
| $a_{\rm eq}$ | the scale factor at matter-radiation equality [a_eq] |
| $N_{\rm eff}$ | the effective number of neutrino species, defined by $g_*=2+\tfrac78\cdot2N_{\rm eff}(4/11)^{4/3}$ after the annihilation of electrons and positrons [N_eff] |
| $N_{\rm DW}$ | the domain-wall number, the number of minima of the potential on the physical interval of $\psi$ [N_DW] |
| $m_\sigma$ | the mass of the amplitude mode of the pair field [m_sigma] |
| $\mathcal I_2$ | the loop integral $\mathcal I_2(\mu_2^2)=\int d^4k\,(2\pi)^{-4}(k^2+\mu_2^2)^{-2}$ over Euclidean four-momenta $k$ up to the cutoff, for a squared mass $\mu_2^2$ [I_2] |
| $x$ | a point of space-time [x] |
| $\mu$ | a space-time index, from $0$ to $3$ [mu] |
| $i$ | the imaginary unit, $i^2=-1$ [i] |
| CVODE, IDA | the two integrators of differential equations that the programs use: backward differentiation of variable order and step, for ordinary differential equations (CVODE) and for differential-algebraic equations (IDA) |
| $\pm$, $\equiv$, $\propto$, $\approx$, $\times$, $\cdot$ | plus or minus; is the same as; is proportional to; is approximately equal to; times; times [±, ≡, ∝, ≈, ×, ·] |
| $\ll$, $\gg$, $\le$, $\ge$ | is much smaller than; is much larger than; is at most; is at least [<<, >>, <=, >=] |

# Appendix B. The ledger entries named in this record

Each entry of the claims ledger has a name, a status (computed, cited or assumed) and a statement. The statements are
given here in short, as they stand after the corrections; the computed ones are produced by the programs whose checks
they name.

| entry | status | the statement, in short |
|:--|:--|:--|
| AS-GCONST | assumed | $g_*$ and $g_{*s}$ do not change while the field is released (from $H=10\,m_{\rm ax}$ to a few oscillations), so that $a_{\rm sf}\propto t^{1/2}$ and $H=1/(2t)$ there; the relic density uses their values at $T_{\rm osc}$. |
| AS-NOINST | assumed | The effects of instantons are neglected: $\mathrm U(1)_{\rm PQ}$ has anomalies with the zeugon and with gravity, but an abelian gauge field has no instantons in flat space-time and gravitational instantons are not considered, so $\mathrm U(1)_{\rm PQ}$ is treated as exact when the bare mass is zero. |
| AS-NOTHERM | assumed | The dark sector was never in thermal equilibrium at a dark temperature $T_d$ above $M_\zeta/54.6=M/154$, the bound that the stable zeugon sets; together with the assumption that the critical temperature at which the condensate dissolves lies above $M/154$ (that temperature is not computed), this excludes the case in which the symmetry breaks after inflation. The axion phase took one value $\psi_i$ in the whole observable universe before or during inflation, and $\psi_i$ is a random angle that the model does not predict. |
| CI-GSTAR | cited | The plateau values of the effective numbers of relativistic degrees of freedom of the Standard Model: $3.36$ ($g_*$) and $3.91$ ($g_{*s}$) today, and $10.75$, $17.25$, $61.75$, $75.75$, $86.25$, $96.25$ and $106.75$ at higher temperatures (E. W. Kolb and M. S. Turner, *The Early Universe*, Addison-Wesley, 1990). |
| CI-NEFFSM | cited | The value of the Standard Model, $N_{\rm eff}=3.0440\pm0.0002$, used as $3.044$, from a calculation that follows the decoupling of the neutrinos through their collisions, with the oscillations of their flavours and the corrections of quantum electrodynamics at finite temperature (J. J. Bennett and others, Journal of Cosmology and Astroparticle Physics 04 (2021) 073). |
| CI-PLANCK | cited | $h=0.674$, $\Omega_{\rm m}=0.315$ and $\Omega_ch^2=0.120\pm0.001$ (Planck Collaboration, Planck 2018 results VI, Astronomy and Astrophysics 641, A6 (2020)). |
| CI-SIDM | cited | The self-scattering of dark matter must have a cross-section per unit mass below $1$ cm$^2$/g (the Bullet Cluster; M. Markevitch and others, Astrophysical Journal 606, 819 (2004)). |
| CS-AXMASS | computed | For a constant pair amplitude $\Delta$ the energy of the vacuum, as a function of the axion phase, is lowest at $\psi=0$, and $m_{\rm ax}/m_\mho=2\sqrt{\mathcal I_2(\Delta^2+m_\mho^2)/\mathcal I_2(\Delta^2)}$, which tends to $2$ as $m_\mho$ tends to $0$: the axion mass is zero when the bare mass is zero. |
| CS-SETA | computed | For set A, in units of the cutoff $\Lambda_{\rm UV}$: by CJT, $\Sigma(0)=0.2328$, $M_\zeta=0.08276$ and $F=0.04809$; by HS, $\Delta=0.1992$, $M_\zeta=0.08282$ and $F=0.04813$; by KS, $\Delta=0.1869$, $M_\zeta=0.07967$ and $F=0.04630$, and the estimate $m_\sigma/\Delta=1.961$ of the mass of the amplitude mode, which rests on the assumed coefficient $2\mathcal I_2$ of its kinetic term. |
| DD-AXSHAPE | computed | For $m_\mho/\Delta\le0.01$ the potential of the axion equals $\tfrac14m_{\rm ax}^2F^2(1-\cos2\psi)$ to $1.5\times10^{-5}$ of its height. |
| MS-ANHFAC | computed | The number constants and the anharmonic factors $C_N/C_{\rm harm}$ at six angles in the radiation era: $C_N=0.544732$ and $C_N/C_{\rm harm}=1.47291$ at $\psi_i=1$, and $C_N/C_{\rm harm}$ from $1.00000$ at $\psi_i=10^{-4}$ to $4.15337$ at $\psi_i=1.5$. |
| MS-BESSEL | computed | For small angles the solution is $\psi_i\Gamma(\tfrac54)(\tau/2)^{-1/4}J_{1/4}(\tau)$ in the radiation era and $\psi_i\sin\tau/\tau$ in the matter era; the solutions integrated with CVODE and IDA at $\psi_i=10^{-4}$ agree with it to $2.2\times10^{-9}$ of $\psi_i$ for $\tau\le40$ and to $3.44\times10^{-10}$ for $40\le\tau\le650$. The late-time form is $\psi/\psi_i=A\tau^{-3/4}\cos(\tau-3\pi/8)$: the error of the asymptotic form of $J_{1/4}$ is at most $7.48017\times10^{-2}\,\tau^{-3/2}$ for $50\le\tau\le2000$, and the integrated solutions differ from the late-time form by at most $8.0632\times10^{-2}\,\psi_i\tau^{-7/4}$ for $50\le\tau\le650$. |
| MS-DECAY | computed | With the values of set A, $M=\Sigma(0)=0.232825\,\Lambda_{\rm UV}$, $F=0.048094\,\Lambda_{\rm UV}$ and $M_\zeta=0.082756\,\Lambda_{\rm UV}$, and with $\psi_i=1$, the ratios $m_{\rm ax}/(2M)$ and $m_{\rm ax}/(2M_\zeta)$ are at most $1.83\times10^{-19}$ for $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV: the axion mass is below the thresholds $2M$ and $2M_\zeta$ of a decay into two quasi-particles or two zeugons by a factor of at least $5.467\times10^{18}$, so these decays cannot happen; the pole mass of the quasi-particle is not computed. |
| MS-EXPANSION | computed | When $H=m_{\rm ax}$ the axion has at most the fraction $3.41\times10^{-5}$ of the total energy density, for $\psi_i=0.3$, $1$ and $1.5$, at the Lyman-alpha bound and at the 101 scanned masses above it up to $100$ eV; matter-radiation equality is at $a_{\rm eq}=2.9227\times10^{-4}$ and $T_{\rm eq}=0.80359$ eV, and at the Lyman-alpha bound $T_{\rm osc}=11146\,T_{\rm eq}$, so every allowed mass starts to oscillate in the radiation era. |
| MS-FROZEN | computed | While $H\gg m_{\rm ax}$ the field stays near $\psi_i$: its power series $\psi=\psi_i+c_2\tau^2+c_4\tau^4+\dots$, with $c_2=-\sin2\psi_i/(4(1+\gamma_{\rm H}))$, agrees with the integrated solution to $2.8\times10^{-10}$ of $\psi_i$ at $\tau=0.05$ and $0.1$; at $H=10\,m_{\rm ax}$ the field has moved by less than $5\times10^{-4}$ of $\psi_i$, and $1+w=8.000\times10^{-4}$ for $\psi_i=10^{-4}$ and less for $\psi_i=0.5$, $1$ and $1.5$. |
| MS-GSTAR | computed | After the annihilation of electrons and positrons, for photons and three species of neutrinos that decouple instantly, $g_*=3.36264$ and $g_{*s}=43/11=3.90909$, the cited values to two decimals, and the entropy density today that follows from them equals the cited $s_0$ to $3\times10^{-5}$; with $N_{\rm eff}=3.044$, $g_*=3.38263$, and with this $g_*$ below the first step of $g_*$ the decay constants of the relic table would be lower by at most $2.514\times10^{-3}$ of their value, at the Lyman-alpha bound. |
| MS-MATTER | computed | In the matter era ($\gamma_{\rm H}=2$) the small-angle solution $\psi_i\sin\tau/\tau$ has its first zero at $\pi$; $C_N$ is constant to $5.2\times10^{-9}$ between the windows $300<\tau<350$ and $550<\tau<650$ for $\psi_i=10^{-4}$, $1$ and $1.5$; and $\langle w\rangle$ in the last window is $-6.013\times10^{-7}$ ($\psi_i=1$) and $-5.388\times10^{-6}$ ($\psi_i=1.5$). |
| MS-NUMBER | computed | The number constant $C_N$ changes by at most $1.3\times10^{-6}$ between the windows $300<\tau<350$ and $550<\tau<650$ for the six angles $\psi_i=10^{-4}$, $0.3$, $0.5$, $1$, $1.3$ and $1.5$, while the energy constant $C_E$ changes by up to $8.9\times10^{-5}$; for $\psi_i=10^{-4}$, $C_E$ and $C_N$ equal $C_{\rm harm}=0.3698343899\,\psi_i^2$ to $2.6\times10^{-7}$ and $5.2\times10^{-7}$; IDA and CVODE give $C_N$ to $5.4\times10^{-9}$. |
| MS-OMEGAC | computed | With the cited $h$, $\Omega_{\rm m}$ and $\Omega_ch^2$, $\Omega_c=0.26416=0.83859\,\Omega_{\rm m}$: the matter that is not made of atoms is more than four fifths of all matter. |
| MS-ONSET | computed | The field first passes through the minimum at $\tau_1=2.780888$ for $\psi_i=10^{-4}$, the first zero of $J_{1/4}$, and later for larger angles, up to $\tau_1=5.575642$ ($H/m_{\rm ax}=0.08968$) for $\psi_i=1.5$; near the top of the potential the force is weak, $\tfrac12\sin3=0.0706$ at $\psi=1.5$. |
| MS-PRESSURE | computed | An exact identity makes the pressure, weighted by $a_{\rm sf}^3$ and averaged between two zeros of $\psi$, equal to the average of the virial remainder $r_{\rm vir}$, which is zero for a quadratic potential; the combination that the identity conserves drifts by less than $4\times10^{-8}$ along the integrated solutions. The computed $\langle w\rangle$ in three windows is of order $10^{-11}$ or smaller for $\psi_i=10^{-4}$ (zero within the accuracy of the integration), and between $-5.838\times10^{-7}$ and $-6.372\times10^{-4}$ for $\psi_i$ from $0.3$ to $1.5$, larger in size for the larger angles and the earlier windows, equal to the average of $r_{\rm vir}$ to $5\times10^{-6}$ and to $-\psi_{\rm amp}^2/8$ to better than one per cent. |
| MS-RELIC | computed | With $n_{\rm ax}/s$ constant after the release and the number constant $C_N$, $\Omega_{\rm ax}h^2=0.120$ fixes the decay constant $F$ for each mass and initial angle (for example $8.9326\times10^{12}$ GeV at $m_{\rm ax}=10^{-5}$ eV and $\psi_i=1$); $F$ decreases as the mass grows and stays below $M_{\rm Pl}$ for $\psi_i=0.3$, $1$ and $1.5$ at the Lyman-alpha bound and at the 101 scanned masses above it up to $100$ eV: at most $4.8408\times10^{-2}\,M_{\rm Pl}$, at the bound for $\psi_i=0.3$, and $4.7516\times10^{-2}\,M_{\rm Pl}$ over the scanned masses alone; between $1$ and $100$ eV it falls by the factor $100^{-1/4}=0.316228$. |
| MS-SIDM | computed | The potential has the quartic coupling $\lambda_{\rm ax}=-4m_{\rm ax}^2/F^2$ and no odd powers of $a_{\rm ax}$, so no cubic coupling; for slow axions the quartic term adds $-n_{\rm ax}^2/(4F^2)$ to the energy density, so the self-interaction is attractive; the cross-section at threshold is $\sigma_{\rm self}=\lambda_{\rm ax}^2/(128\pi m_{\rm ax}^2)$, and $\sigma_{\rm self}/m_{\rm ax}$ is at most $5.49\times10^{-56}$ cm$^2$/g for $\psi_i=0.3$, $1$ and $1.5$ and $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, $55.26$ orders of magnitude below the bound of $1$ cm$^2$/g. |
| SP-ANOMDARK | computed | The anomaly coefficient of $\mathrm U(1)_{\rm PQ}$ is $10$ with two zeugons and $4$ with two gravitons; that of the gauge symmetry $\mathrm U(1)_\zeta$ is $0$ with both. |
| SP-CHANNELS | computed | The force of the zeugon attracts in the spin-zero channel of a pair $\mho_1\mho_2$ of the two species, and repels in the pairs $\mho_1\mho_1$ and $\mho_2\mho_2$ of one species. |
| SP-MASSTERM | computed | The lowest term of the energy that the bare masses allow is of second order in them, $m_{\mho1}m_{\mho2}\Delta_{\rm LL}\Delta_{\rm RR}^*$ and its complex conjugate, and it has period $\pi$ in the axion phase; no such term is linear in the bare masses. |
| SP-NDW | computed | The potential $1-\cos2\psi$ has exactly one minimum on the physical interval of $\psi$: the domain-wall number is $N_{\rm DW}=1$. |
| SP-PERIOD | computed | The axion phases $\psi$ and $\psi+\pi$ are related by the gauge rotation of $\mathrm U(1)_\zeta$ by the angle $\pi$, so the physical values of $\psi$ fill an interval of length $\pi$. |
