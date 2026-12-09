---
title: "Independent audit of the explanation of misalignment, round 1"
subtitle: "The findings of eight separate reviewers, each of whom saw one part of the text and the claims ledger, and how each finding was resolved"
date: "2026-12-08"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit by a reviewer who sees only the text and the claims ledger. This
round audited the document `docs/misalignment.md`, which explains what the remark "Dark matter: the axion works as
dark matter through misalignment" means, as it stood on 2026-12-08 at 20:55 PST, before its first commit: 686 lines,
with the MD5 checksum 78db80de769bcbe01577cc420fb079cf. The claims ledger `ledger/claims.csv` then had 245 entries.

**How the document marks its statements.** Every statement of physics in the document carries a tag in square
brackets. $[\mathrm{C}{:}\,X]$ cites the entry $X$ of the claims ledger whose status is "computed": programs produced
its numbers and checked them. $[\mathrm{R}{:}\,X]$ cites an entry whose status is "cited", taken from a publication;
$[\mathrm{A}{:}\,X]$ an entry whose status is "assumed"; and [Def] marks a definition, a convention or a standard
textbook derivation that is written out in full where it is used. The words NOT COMPUTED mark what the document does
not compute. Appendix B of this record says what each ledger entry named in it states, and Appendix A lists the
symbols that the findings and the corrections use.

**The slices.** The document was cut into eight consecutive slices at the boundaries of its sections: lines 1 to 66
(Section 1), 67 to 151 (Sections 2 and 3), 152 to 241 (Sections 4 and 5), 242 to 334 (Section 6 and Sections 7.1 and
7.2), 335 to 444 (Sections 7.3 to 7.5), 445 to 515 (Section 8), 516 to 598 (Sections 9 to 11) and 599 to 686 (the two
appendices). For each slice two files were made: the lines of the slice, each with its line number in front, and the
rows of the claims ledger that the tags of those lines cite (13, 16, 6, 5, 5, 9, 18 and 12 rows). A third file held
the whole document, numbered in the same way. Each slice went to a separate reviewer: a separate run of an automated
assistant of the same kind as the one that wrote the document. It started with the instructions below and with the
general instruction files of the environment in which it ran: two files of rules for writing program code, and a
two-line index of the notes kept on the project, which names the notes and their subjects but does not contain them.
It did not receive, and had no access to, the conversation in which the document was written. The instructions
allowed the reviewer to read its two files, the numbered whole document and the full ledger, and forbade any other
file, any program, the web and any writing.

The instructions, in full, with the paths of the files and the line numbers of the slice replaced by words in
square brackets, and with long lines broken so that they fit the page (a continuation line is indented by four
spaces):

```
You are an independent auditor of one part of a physics document written for first-year PhD students.
    The rule you serve says: the auditor sees ONLY the text of the document and the claims ledger.

Read these two files with the Read tool:
- [the text file of the slice] : lines [first] to [last] of the document, each line prefixed by its line
    number. These are YOUR lines: report findings only for them.
- [the ledger file of the slice] : the rows of the claims ledger (CSV) that these lines cite.
You may also read [the numbered whole document] (the whole document, numbered the same way) to find a
    definition, an equation or a statement that your lines rely on, and [the claims ledger] for a ledger
    row that is not in the second file. Open no other file, run no program, use no web access, and write
    no file.

How the document marks its statements: every statement of physics carries a tag. [C:ID] cites a claim
    computed by programs (ledger status "computed"); [R:ID] a claim cited from a publication (status
    "cited"); [A:ID] an assumption (status "assumed"); [Def] marks a definition. A number with a decimal
    point needs a tag in its sentence. A negative statement (something vanishes, is zero, does not
    couple, is negligible, is forbidden) needs a computed claim. "NOT COMPUTED" marks what was not
    computed; process text (how the work was done) needs no tag.

For every sentence and every equation of your lines, check and report only real problems that you have
    verified:
1. untagged: a statement of physics with no tag.
2. bad_tag: a tag whose ledger row is missing, or whose status does not match the letter of the tag.
3. overclaim: a sentence that says more than, or differs from, its ledger rows: a number, sign, range,
    unit, qualifier or scope that the rows do not support.
4. def_misuse: a [Def] on a statement that is a result, not a definition.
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

**What the reviewers did.** The record of the run shows that each reviewer opened its two files with the Read tool,
and no other file; none opened the full ledger. Every reviewer also ran commands of the shell, although the
instructions said to run no program: one command each for the reviewers of slices 2, 4, 5 and 7, two for the reviewer
of slice 3, three each for the reviewers of slices 1 and 6, and six for the reviewer of the appendices (slice 8),
eighteen in all. The commands used the programs grep, sed, head, cut, awk, sort, uniq, tr, wc and echo (and cd, which
changes the folder). Each of them searched the numbered whole document, which the instructions allowed the reviewer to
read, or printed parts of it; none opened any other file. The instructions of the second round forbade the shell
explicitly.

**The limit of 360 seconds.** The author's rule A5 limits every agent and every stage to 360 seconds. The eight
reviewers ran at the same time, from 20:55:06 to 20:56:45 PST; each took between 48.0 and 98.4 seconds, and the whole
run 99.3 seconds. A background timer of 355 seconds was started 16 seconds before the run, to warn the writer before
the limit was reached; it could not stop the run by itself, and the run ended long before it ran out.

**What this audit cannot see.** Each reviewer read its own slice in full and could search the rest of the document,
but no reviewer read the whole document from beginning to end, so a contradiction between distant parts could be
missed. The reviewers checked the text against the ledger, not against the programs, their reports or the cited
publications. And the instructions described [Def] more narrowly than the key of the document does: they said that
[Def] marks a definition, while the document also allows it on a standard derivation that is written out in full.
The third part of this record says which findings this affected.

# 2. The findings, verbatim

The 51 findings follow, numbered 1 to 51 in the order of the slices and, within a slice, in the order in which the
reviewer gave them. By the kinds of the instructions above, 22 are of the kind `def_misuse`, 11 `overclaim`, 10
`untagged`, 5 `contradiction` and 3 `math`. Each gives the line, the kind of problem and the ledger rows that the reviewer compared, then the
quotation, the problem and the fix, in the words of the reviewer. Long lines were broken so that they fit the page (a
continuation line is indented by four more spaces). The reviewers wrote most symbols in plain letters (psi for
$\psi$, tau for $\tau$, gamma_H for $\gamma_{\rm H}$, and so on; Appendix A gives both forms). The line numbers refer
to the audited version; the corrections described in the third part of this record have changed them since.

```
1. line 48, math; rows compared: MS-DECAY
   quote: it is lighter than half the mass of the fermionic quasi-particles ... by a factor of at least
              $5\times10^{18}$
   problem: The ledger bounds m_ax/(2M) and m_ax/(2M_zeta) by 1.83e-19, so 2M/m_ax >= 5.47e18. That
                factor compares m_ax with TWICE the mass, which is the threshold for a decay into two
                particles. Compared with half the mass, m_ax/(M/2) = 4 x 1.83e-19 = 7.3e-19, which gives
                a factor of only about 1.4e18. As written the sentence is wrong. The ledger row repeats
                the same phrase, and line 560 does too. The sentence also leaves out the ledger's scope:
                psi_i = 1, set A ratios, and 2e-20 eV <= m_ax <= 100 eV.
   fix: Write: 'its mass is below twice the mass of the fermionic quasi-particles and of the zeugon (the
            threshold for a decay into two of them) by a factor of at least 5x10^18, for psi_i=1 and set
            A' [C:MS-DECAY]. Make the same correction at line 560 and in the ledger row.

2. line 29, def_misuse; rows compared: none
   quote: nothing makes $\psi_i$ equal to the value $\psi=0$ at the minimum of the potential [Def]
   problem: Only 'psi=0 at the minimum of the potential' is a definition. 'Nothing makes psi_i equal to
                0' is a physical, negative claim: that no dynamics selects the initial angle. A [Def]
                tag cannot carry it. A negative statement needs a computed claim, or here at least the
                assumption that psi_i is a random, unpredicted value (line 531).
   fix: Split the sentence. Tag 'psi=0 at the minimum' [Def], and tag 'psi_i is not predicted and need
            not be 0' with the assumption row used at line 531 ([A:AS-NOTHERM] together with
            [C:SP-MASSTERM]), or with a dedicated row.

3. line 45, untagged; rows compared: MS-RELIC
   quote: from the Lyman-alpha bound $2\times10^{-20}$ eV to $100$ eV
   problem: The value of the Lyman-alpha lower mass bound is a cited observational result. Row MS-RELIC
                only uses 2e-20 eV as the end of a computed range and does not support it as an
                observational bound. Line 92 cites it as [R:CI-LYA].
   fix: Add [R:CI-LYA] after 'the Lyman-alpha bound 2x10^-20 eV'.

4. line 32, overclaim; rows compared: MS-FROZEN
   quote: its pressure equals minus its energy density (equation of state $w=-1$)
   problem: The ledger gives 1+w = 8.000e-4 at H=10 m_ax for psi_i=1e-4 (6.2e-4, 2.3e-4 and 4.0e-6 for
                the larger angles). So w is close to -1 but not equal to it.
   fix: Write 'its pressure is nearly minus its energy density (1+w <= 8x10^-4 at H=10 m_ax, so w is
            approximately -1)'.

5. line 14, untagged; rows compared: none
   quote: it has the observed density today, it behaves as cold, pressureless matter from long before
              the epoch
   problem: Lines 14-18 list several physics results with no tag: the observed density, cold behaviour
                from before matter-radiation equality, interaction only through gravity (a negative
                statement), too light to decay (a negative statement), and negligible self-scattering.
                Pointers to sections do not count as tags.
   fix: Tag each clause: [C:MS-RELIC] [R:CI-PLANCK]; [C:MS-PRESSURE] [C:MS-EXPANSION]; [A:AS-NOSM];
            [C:MS-DECAY]; [C:MS-SIDM] [R:CI-SIDM].

6. line 13, untagged; rows compared: none
   quote: the Nambu-Goldstone boson of a superfluid made of pairs of dark spinors
   problem: This physics statement about what the axion is has no tag. Line 125 supports it with
                [C:SP-ONEBREAK].
   fix: Add [C:SP-ONEBREAK] (or the row used in Section 3).

7. line 19, untagged; rows compared: none
   quote: the axion field starts, in the whole observable universe, at a value that differs from the
              value at the minimum
   problem: The one-sentence mechanism in lines 19-23 states physics with no tag: uniform misaligned
                start, Hubble friction holding the field, oscillation after slowing, and 'oscillating
                uniform field is a crowd of axions at rest, which is cold dark matter'.
   fix: Add the tags used in the seven-step list: [A:AS-NOTHERM] [A:AS-NOKICK] [C:MS-FROZEN]
            [C:MS-ONSET] [C:MS-NUMBER] [C:MS-PRESSURE].

8. line 38, overclaim; rows compared: MS-ANH;MS-PRESSURE
   quote: for the actual potential it is only the fraction $-\psi_{\rm amp}^2/8$ of the energy density
   problem: The ledger gives -psi_amp^2/8 only as the leading term of the exact cycle average. It
                matches the integrated <w> to better than 1 per cent, not exactly.
   fix: Write 'approximately the fraction -psi_amp^2/8 (the leading term for small amplitude)'.

9. line 69, untagged; rows compared: none
   quote: show that most of the matter of the universe is not made of atoms
   problem: Statement of observational physics with no tag in its sentence (the [Def] is in the next
                sentence).
   fix: Add [R:CI-PLANCK] (Omega_m = 0.315 vs Omega_c h^2 = 0.120 supports a dominant non-baryonic
            component).

10. line 124, contradiction; rows compared: none
   quote: the other is a physical massless field, the Nambu-Goldstone boson
   problem: The axion is called massless, but lines 133-137 say the bare mass breaks U(1)_PQ explicitly
                and gives m_ax about 2 m_mho, nonzero. SP-ONEBREAK says only that one phase is a
                physical Goldstone boson. It does not say the boson is massless.
   fix: Qualify it: 'a physical field, massless when the bare mass vanishes (Nambu-Goldstone boson of
            U(1)_PQ)', and cite [C:CS-AXMASS] for the massless limit.

11. line 126, def_misuse; rows compared: none
   quote: a composite pseudoscalar, made of dark spinors, not an elementary field [Def]
   problem: That the Goldstone phase of the 0+ condensate is a pseudoscalar is a result of the parity
                analysis, not a definition.
   fix: Tag it [C:MA-PARITY] (the 0- bilinear mho1^T C mho2), or add a computed claim that the phase
            mode is 0-.

12. line 132, untagged; rows compared: none
   quote: Without the bare mass, a shift of $\psi$ by a constant is a symmetry and costs no energy.
   problem: This is a negative statement of physics (no energy cost, exact symmetry), and the next
                sentence's claim that the bare mass breaks U(1)_PQ explicitly is also physics. Both
                carry only the paragraph-heading [Def]. A negative statement needs a computed claim.
   fix: Cite [C:CS-AXMASS] (m_ax vanishes at m_mho = 0) and [C:SP-MASSTERM] (the lowest PQ-breaking term
            is m_mho1 m_mho2 Delta_LL Delta_RR^*).

13. line 137, def_misuse; rows compared: none
   quote: because without it the axion has no potential and nothing pulls the field towards a minimum
              [Def]
   problem: 'No potential without the bare mass' is a computed negative result, not a definition.
   fix: Replace [Def] with [C:CS-AXMASS] (and [C:SP-MASSTERM], since no term of the potential exists
            without the masses).

14. line 144, def_misuse; rows compared: none
   quote: the negative quartic coupling $\lambda_{\rm ax}$ makes the axions attract each other weakly
              (Section 10) [Def]
   problem: That the self-interaction is attractive and weak is a physical result, not a definition.
                MS-SIDM gives only the sign of lambda_ax and the size of the cross-section.
   fix: Tag it [C:MS-SIDM] for the sign and the weakness (sigma/m 55 orders below the bound), or add a
            computed claim for 'attractive'.

15. line 145, overclaim; rows compared: none
   quote: the decay constant is $F=0.04809\,\Lambda_{\rm UV}$
   problem: CS-SETA gives three set-A superfluids with different F: CJT 0.04809, HS 0.04813 and KS
                0.04630. The sentence presents the CJT value as 'the' F of 'the superfluid computed in
                this project'.
   fix: Write 'in the CJT computation of set A, F = 0.04809 Lambda_UV (HS 0.04813, KS 0.04630)
            [C:CS-SETA]'.

16. line 150, contradiction; rows compared: none
   quote: The two vacua of each period are $\psi=0$ and $\psi=\pm\pi$
   problem: Line 139 states that the potential has period pi in psi, so each period contains exactly one
                minimum. 'Two vacua of each period' contradicts that. The caption also lists the vacua
                as 0 and ±pi, while line 139 lists 0 and pi.
   fix: Write 'In the interval -pi <= psi < pi (two periods), the vacua are psi = 0 and psi = pi (≡
            -pi), and the maxima are psi = ±pi/2.'

17. line 98, def_misuse; rows compared: none
   quote: \frac{d\rho}{dt}=-3H(\rho+p),\qquad \rho\propto a_{\rm sf}^{-3(1+w)}
   problem: The continuity equation and its solution are derived from d(rho a^3) = -p d(a^3). They are
                results, not definitions. The same applies to the [Def] tags on lines 100-102 for
                radiation diluting as a^-4 and Lambda not diluting. The math itself is correct.
   fix: Mark these as derivations from the stated first-law relation (no [Def]), or tag them with a
            cited textbook claim; keep [Def] only for 'Cold dark matter is dark matter with w=0'.

18. line 218, math; rows compared: none
   quote: The friction divides the force by $2(1+\gamma_{\rm H})=5$
   problem: From psi''+(gamma_H/tau)psi'+(1/2)sin2psi=0 with psi=psi_i+c2 tau^2, the displacement is c2
                tau^2 = -[(1/2)sin2psi_i] tau^2/(2(1+gamma_H)). Without friction (gamma_H=0) it would be
                -[(1/2)sin2psi_i] tau^2/2. The factor 2 comes from integrating twice, not from friction.
                Friction therefore reduces the creep by 1+gamma_H=5/2, not by 5.
   fix: Write: 'The displacement is the force (1/2)sin2psi_i times tau^2/(2(1+gamma_H)) = tau^2/5;
            without friction it would be tau^2/2, so the friction slows the creep by the factor
            1+gamma_H = 5/2.'

19. line 211, math; rows compared: none
   quote: At early times $\tau\ll1$ the friction term $(\gamma_{\rm H}/\tau)\psi'$ is large.
   problem: This physics statement has no tag, and it is wrong as written. For tau<<1, psi'=2c2 tau, so
                the friction term (gamma_H/tau)psi' = 2 gamma_H c2 = 3c2. That is the same order as
                psi''=2c2 and as the force; it is not large. Only the friction coefficient gamma_H/tau =
                3H/m_ax is large compared with the oscillation frequency 1.
   fix: Write: 'At early times tau<<1 the friction coefficient gamma_H/tau=3H/m_ax is much larger than
            1' and tag it [Def], or derive the term balance and cite [C:MS-FROZEN].

20. line 214, def_misuse; rows compared: MS-FROZEN
   quote: $$c_2=-\frac{\sin2\psi_i}{4(1+\gamma_{\rm H})},\qquad c_4=\frac{\sin4\psi_i}{8(1+\gamma_{\rm
              H})(12+4\gamma_{\rm H})},$$ [Def]
   problem: The coefficients c2 and c4 are a derived result (the algebra checks out), not a definition.
                Ledger row MS-FROZEN states them as a computed claim, but the equation is followed by
                [Def].
   fix: Tag the general c2, c4 equation [C:MS-FROZEN] instead of [Def].

21. line 233, def_misuse; rows compared: MS-FROZEN
   quote: A frozen field is therefore *not* matter: its energy density stays constant while that of the
              radiation falls
   problem: Two results are tagged [Def]: the negative statement 'not matter' and the claim that rho_ax
                stays constant (w close to -1). The rules require a computed claim for a negative
                statement. MS-FROZEN supports this through its 1+w values.
   fix: Tag the sentence [C:MS-FROZEN] instead of [Def].

22. line 198, overclaim; rows compared: MS-EXPANSION
   quote: at every mass from $2\times10^{-20}$ eV to $100$ eV
   problem: The ledger says 'every scanned mass from 2e-20 eV to 100 eV', which is a discrete scan. The
                text claims the bound for every mass in the continuous range.
   fix: Write 'at every scanned mass from 2x10^-20 eV to 100 eV'.

23. line 160, def_misuse; rows compared: none
   quote: so $a_{\rm sf}\propto t^{1/2}$ and $H=1/(2t)$; when matter dominates
   problem: a_sf ∝ t^{1/2}, H=1/(2t), a_sf ∝ t^{2/3} and H=2/(3t) are derived from the Friedmann
                equation; they are results, not definitions. The derivation itself is correct.
   fix: Tag these laws with a cited textbook row [R:...] or a computed row, or rephrase them as the
            adopted model, e.g. 'we take a_sf ∝ t^{1/2} in the radiation era'. Use [A:...] if they are
            an assumption.

24. line 190, def_misuse; rows compared: none
   quote: The only scale left in the equation is the axion mass, through $\tau$; the decay constant
              drops out.
   problem: That F drops out, so the history has the same shape for every m_ax and F, is a consequence
                of the dimensionless equation. It is a result, and it contains a negative statement
                ('drops out'), but it is tagged [Def].
   fix: Present it as a consequence of the [Def] rescaling: 'Because a_ax=F psi and V ∝ F^2, F cancels
            from the equation', and back the negative statement with a computed claim such as the
            F-independence of C_N, if one exists.

25. line 262, def_misuse; rows compared: none
   quote: The convention does not affect any result, because the constant $C_N$ of Section 7 ... carries
              the exact history of the release [Def].
   problem: This is a negative statement about results (the T_osc convention does not affect any
                result), not a definition. It also holds only if g_* and g_*s stay constant during the
                release (line 461-462 relies on [A:AS-GCONST]). No computed claim supports it.
   fix: Tag it with the computed claim that shows independence from the convention (for example the
            MS-RELIC computation) and with [A:AS-GCONST]. Or weaken it to: 'C_N, computed from the full
            solution, carries the exact history of the release, provided g_* is constant then
            [A:AS-GCONST]'.

26. line 293, overclaim; rows compared: none
   quote: This section shows why the oscillating field is matter: its average pressure is zero (Section
              7.1, Section 7.2 and Section 7.3) [C:MS-PRESSURE]
   problem: MS-PRESSURE says the average pressure is zero only for a quadratic potential, or for psi_i =
                1e-4 within integration accuracy. For the actual potential (1/2) sin^2 psi, the computed
                <w> is nonzero, equal to -psi_amp^2/8 (for example -5.918e-5 at psi_i = 1.5 in the last
                window). It only tends to zero as the amplitude decays. Line 38 and line 357 of the
                document say this, so the flat 'is zero' contradicts them. Also, 'at rest' in line 294
                is not stated by MS-NUMBER.
   fix: Write: 'its average pressure is -psi_amp^2/8 of its energy density, which tends to zero as the
            amplitude decays [C:MS-PRESSURE]'. Either drop 'at rest' or cite a claim that supports it.

27. line 280, def_misuse; rows compared: none
   quote: **The late-time behaviour of the small-angle solution.** [Def] For large $\tau$,
              $J_{1/4}(\tau)\approx\sqrt{2/(\pi\tau)}\cos(\tau-3\pi/8)$
   problem: The large-tau asymptotic form of J_{1/4} and the resulting psi(tau) on line 282 are results
                (a math fact and its consequence), not definitions. The formula itself is correct: phase
                nu*pi/2 + pi/4 = 3pi/8, prefactor 2^{1/4} sqrt(2/pi) tau^{-3/4}.
   fix: Tag it with a computed claim (for example extend MS-BESSEL or MS-NUMBER to cover the asymptotic
            form) or with a cited reference for the Bessel asymptotics. Keep [Def] only for definitions.

28. line 283, def_misuse; rows compared: none
   quote: [Def] The field oscillates with angular frequency one in $\tau$ ... amplitude falls as
              $\tau^{-3/4}\propto a_{\rm sf}^{-3/2}$, because $a_{\rm sf}\propto\tau^{1/2}$ [Def].
   problem: Two physics results carry [Def]: the frequency is 1, and the amplitude falls as a_sf^{-3/2}.
                Neither is a definition.
   fix: Tag them with the computed claim that supports the late-time behaviour (MS-NUMBER / MS-BESSEL).
            a_sf ∝ tau^{1/2} can keep the reference to Section 4 (line 160).

29. line 341, untagged; rows compared: none
   quote: The pressure is slightly negative, because the potential is flatter than the parabola, and it
              disappears as $\psi_{\rm amp}^2\propto a_{\rm sf}^{-3}$.
   problem: The [C:MS-ANH] tag before this sentence closes the previous sentence, which ends with the
                displayed equation. This sentence makes a sign claim, a negative claim (the pressure
                disappears) and a scaling law, psi_amp^2 ∝ a_sf^-3, which holds only at leading harmonic
                order. It has no tag of its own, and no ledger row states the scaling.
   fix: Add a tag in the sentence, e.g. [C:MS-ANH][C:MS-PRESSURE], and say the scaling is the harmonic
            one. Or add the scaling to a computed row. The table's window ratios do agree with psi_amp^2
            ∝ tau^-3/2.

30. line 337, def_misuse; rows compared: none
   quote: the remainder is $r_{\rm vir}=-\psi^4/6+2\psi^6/45-\dots$ [Def]
   problem: r_vir is defined at line 313. This series is a derived result, a Taylor expansion of that
                definition, not a definition. The coefficients are correct: -1/6, +2/45, then -1/210.
   fix: Tag it as a result, e.g. [C:MS-PRESSURE] or [C:MS-ANH], if a ledger row covers the expansion.
            Otherwise add one.

31. line 360, def_misuse; rows compared: none
   quote: [Def] Without friction, the doubled angle obeys $(2\psi)''+\sin(2\psi)=0$, the equation of a
              pendulum. Its period is $4K_{\rm ell}$
   problem: The equation of motion, the period 4K_ell and omega_osc = pi/(2K_ell) are results that
                follow from V_1. They are not definitions, yet [Def] is the only tag that covers them
                before [C:MS-ANH] at line 370. The formulas themselves are correct.
   fix: Keep [Def] only for the definitions of K_ell and E_ell. Tag the period and frequency statements
            [C:MS-ANH], which lists omega_osc = pi/(2 K_ell).

32. line 380, def_misuse; rows compared: none
   quote: [Def] Multiply the energy by the comoving volume: from the field equation,
              $$\frac{d}{d\tau}\bigl(\tau^{\gamma_{\rm H}}E_{\rm ax}\bigr)=-\gamma_{\rm
              H}\,\tau^{\gamma_{\rm H}-1}P_{\rm ax}$$
   problem: This equation is derived from the field equation, and the text says so ('from the field
                equation'). Its identification with d(rho a^3) = -p d(a^3) at line 382 is also tagged
                [Def]. Both are results, not definitions. The equation is correct: d(tau^g E)/dtau = g
                tau^(g-1)(E - psi'^2) = -g tau^(g-1) P.
   fix: Replace both [Def] tags with a computed-claim tag that covers the identity (e.g. the row behind
            Section 5's derivation, or MS-PRESSURE), or add a ledger row for it.

33. line 382, untagged; rows compared: none
   quote: The energy in a comoving volume changes only through the work of the pressure; ... once the
              average pressure has become zero it stops changing.
   problem: This sentence is a physics statement and includes negative claims ('changes only through',
                'stops changing'), yet it has no tag. Section 7.3 also shows that the average pressure
                never becomes exactly zero; it is -psi_amp^2/8.
   fix: Add [C:MS-NUMBER] and rephrase, e.g. '...and as the average pressure tends to zero it tends to a
            constant'.

34. line 389, contradiction; rows compared: none
   quote: $\tau^{3/2}E_{\rm ax}$, divided by its late value $C_N$
   problem: The late value of tau^{3/2}E_ax is the energy constant C_E (line 384), not the number
                constant C_N. By line 406 the two differ: C_E = C_N/(1+psi_amp^2/8+...). Lines 410-411
                say C_E still changes while C_N is constant.
   fix: Write 'divided by its late value C_E', or 'divided by C_N (equal to its late value up to
            psi_amp^2/8)'.

35. line 413, untagged; rows compared: none
   quote: The number of axions per comoving volume is therefore the quantity that the oscillation
              conserves, and it is the quantity that fixes the relic density (Section 8).
   problem: This physics conclusion has no tag in its sentence. The [C:MS-NUMBER] at the start of line
                413 closes the previous sentence.
   fix: Add [C:MS-NUMBER] to this sentence. Optionally say 'conserves to 1.3e-6 in the computed
            windows'.

36. line 416, def_misuse; rows compared: none
   quote: [Def] A field that is the same everywhere has no spatial wavelength, so ... all its quanta
              have zero momentum
   problem: Several physics results sit under a single [Def]. These include the claims that the field is
                a coherent state (a Bose-Einstein condensate) of axions at rest, and the negative
                statement 'Matter made of particles at rest has no pressure and dilutes as a_sf^-3'.
                Negative statements need a computed claim, and the others are results, not definitions.
                The only nearby definitional source is lines 102-103, which state w=0 for matter at rest
                as [Def].
   fix: Keep [Def] only for the definition of cold dark matter. Tag the claim of zero pressure and a^-3
            dilution with a computed claim, e.g. [C:MS-PRESSURE][C:MS-NUMBER], or cite a source [R:...]
            for the coherent-state statement.

37. line 435, overclaim; rows compared: none
   quote: The factor grows steeply towards the top of the potential because the release comes later
              there (Section 6), so the energy ... has diluted less
   problem: MS-ANHFAC lists only the values of C_N and C_N/C_harm. It does not support the causal
                explanation that a later release means less dilution.
   fix: Cite the Section 6 row that computes the release time against psi_i next to the explanation, or
            state the explanation without a computed tag and mark it as interpretation.

38. line 442, overclaim; rows compared: none
   quote: The conclusion of this section does not depend on the era in which the oscillation starts
              [C:MS-MATTER].
   problem: MS-MATTER covers only the matter era (gamma_H = 2), with three angles (1e-4, 1, 1.5); the
                other rows cover only the radiation era. The sentence turns two eras into 'any era', and
                it is a negative statement wider than the computation.
   fix: Narrow it: 'The same conclusions hold in the matter era (gamma_H = 2) for psi_i = 1e-4, 1 and
            1.5 [C:MS-MATTER]'.

39. line 484, contradiction; rows compared: MS-RELIC, CI-PDG, CI-LYA
   quote: it stays below the reduced Planck mass, at most $4.75\times10^{-2}\,M_{\rm Pl}$
   problem: The bound is 2e-20 eV (line 91). The table at line 475 gives F = 1.1787e17 GeV for psi_i =
                0.3 at that mass, and with M_Pl = 2.435e18 GeV (line 76) this is 1.1787e17/2.435e18 =
                4.84e-2 M_Pl. That is above the stated maximum of 4.75e-2. F falls as the mass grows, so
                the largest value over the range is at the bound itself. The 4.75e-2 probably comes from
                the 121-mass scan, whose grid does not contain 2e-20 eV. The sentence claims it for
                every mass from the bound, which the table contradicts. The ledger row MS-RELIC has the
                same inconsistency.
   fix: State the maximum as 4.84e-2 M_Pl (from F = 1.1787e17 GeV at 2e-20 eV, psi_i = 0.3), or limit
            the 4.75e-2 claim to the scanned grid masses. Correct the MS-RELIC row to match.

40. line 464, overclaim; rows compared: CI-GSTAR
   quote: the plateau values $3.36$ and $3.91$ (today), $10.75$, ... and $106.75$ of $g_*$ [R:CI-GSTAR]
   problem: The sentence calls all the listed values plateaus of g_*. CI-GSTAR says 3.36 is the energy
                value (g_*) today and 3.91 is the entropy value (g_*s) today. 3.91 is not a plateau of
                g_*.
   fix: Write: 'the plateau values 3.36 of g_* and 3.91 of g_{*s} today, and 10.75, 17.25, 61.75, 75.75,
            86.25, 96.25 and 106.75 (shared by g_* and g_{*s})'.

41. line 447, def_misuse; rows compared: none
   quote: [Def] After the release, the number of axions in a comoving volume is constant (Section 7.5).
   problem: The [Def] covers physics results, not definitions. Conservation of the axion number per
                comoving volume is a computed result (MS-NUMBER, Section 7.5). Conservation of the
                Standard Model entropy per comoving volume 'because the plasma stays in thermal
                equilibrium' is a physical claim or assumption. 'Therefore n_ax/s is constant' is a
                consequence of both.
   fix: Tag the axion-number statement [C:MS-NUMBER]. Tag the constancy of comoving entropy with an
            assumption tag (an [A:...] row) or a citation. Keep [Def] only on the definitions of s, g_*,
            g_{*s} and rho_ax,0.

42. line 487, def_misuse; rows compared: MS-RELIC
   quote: since $T_{\rm osc}\propto(m_{\rm ax}M_{\rm Pl})^{1/2}$ makes $\Omega_{\rm ax}\propto m_{\rm
              ax}^{1/2}F^2C_N$ [Def]
   problem: This is a derived scaling result. The derivation itself is correct: Omega is proportional to
                m^2 F^2 C_N / T_osc^3 with T_osc proportional to m^{1/2}, which gives m^{1/2}. But it is
                not a definition, so [Def] is the wrong tag.
   fix: Tag the sentence [C:MS-RELIC], which already records the factor 100^(-1/4) between 1 and 100 eV,
            or mark it as a derivation from the equations at lines 457-459 with no [Def].

43. line 510, def_misuse; rows compared: CS-AXMASS, CS-SETA
   quote: [Def] The model does not predict $m_{\rm ax}$ and $F$ separately: $m_{\rm ax}$ is set by the
              bare mass
   problem: The [Def] covers physics results. That m_ax is set by the bare mass of the dark spinor is
                the computed claim CS-AXMASS (line 136). That F is set by the cutoff is CS-SETA. 'Does
                not predict ... separately' is a negative statement, which the tagging rule says needs a
                computed claim.
   fix: Replace the [Def] with [C:CS-AXMASS] for the mass statement and [C:CS-SETA] for the
            decay-constant statement.

44. line 531, def_misuse; rows compared: none
   quote: The value $\psi_i$ is not predicted: it is a random angle, and the decay constant needed for
              the dark matter depends on it (Section 8) [Def]
   problem: That the decay constant needed for dark matter depends on psi_i is a computed result
                (MS-RELIC gives a different F for psi_i = 0.3, 1, 1.5). It is not a definition, so [Def]
                is the wrong tag.
   fix: Tag the dependence on psi_i with [C:MS-RELIC]. Keep [Def] only on the definitional part, or tag
            'not predicted, random' with [A:AS-NOTHERM].

45. line 536, untagged; rows compared: none
   quote: (For the axion of quantum chromodynamics this is different: its mass appears only when the
              strong interaction becomes strong.)
   problem: This is a statement of physics about how the QCD axion mass depends on temperature, and it
                has no tag. No ledger row covers it.
   fix: Add a cited claim (an [R:...] row for the temperature dependence of the QCD axion mass), or
            delete the parenthesis.

46. line 548, def_misuse; rows compared: none
   quote: [Def] The quartic coupling ... gives ... $\sigma_{\rm self}=...$; the potential is even in
              $a_{\rm ax}$, so there is no cubic coupling.
   problem: The sentence carries only [Def], yet it states results: the tree-level threshold
                cross-section, and the negative statement that there is no cubic coupling. A negative
                statement needs a computed claim. MS-SIDM covers lambda_ax and sigma_self but does not
                state that the cubic coupling vanishes.
   fix: Tag the cross-section with [C:MS-SIDM]. Add 'no cubic term (V even in a_ax)' to MS-SIDM, or tag
            it with SP-MASSTERM (period pi, so V is even) as a computed claim. Drop [Def] or limit it to
            the name 'quartic coupling'.

47. line 583, overclaim; rows compared: none
   quote: means the following chain, each link of which is derived and computed above.
   problem: Link 1 rests only on assumptions [A:AS-NOTHERM] [A:AS-NOKICK], and link 7 partly on
                [A:AS-NOSM]. So not every link is computed, and this contradicts Section 9, which lists
                these as assumed conditions.
   fix: Write 'each link of which is derived above, computed or, where marked A, assumed (Section 9)'.

48. line 590, overclaim; rows compared: none
   quote: and $-\psi_{\rm amp}^2/8$ of its energy for the actual potential, which tends to zero
   problem: MS-ANH and MS-PRESSURE give -psi_amp^2/8 only as the leading term of <w> (agreement to
                better than 1 per cent, and an exact elliptic form). The sentence presents it as the
                exact average pressure. Line 340 correctly uses an approximation sign.
   fix: Write 'and about $-\psi_{\rm amp}^2/8$ of its energy (the leading term in the amplitude) for the
            actual potential'.

49. line 594, overclaim; rows compared: none
   quote: The conserved number gives $\Omega h^2=0.120$ for a decay constant below the reduced Planck
              mass at every mass from
   problem: MS-RELIC supports F < M_Pl only for psi_i = 0.3, 1 and 1.5 ('for all three angles'). Because
                F scales roughly as 1/psi_i, a small angle such as psi_i = 1e-4 (used elsewhere in the
                document) would need F far above M_Pl at the lightest masses. The summary leaves out the
                angle qualifier.
   fix: Add 'for $\psi_i=0.3$, $1$ and $1.5$' (as on line 45, which names $\psi_i=1$) before 'at every
            mass from $2\times10^{-20}$ eV to $100$ eV'.

50. line 622, contradiction; rows compared: none
   quote: | $'$ , $\dot{}$ | derivative with respect to $\tau$; derivative with respect to $t$ |
   problem: Appendix A gives the prime only one meaning, derivative with respect to tau. But line 632 of
                the same table (r_vir = 1/2 psi V_1' - V_1) and lines 312-320 of the body use V_1'(psi)
                for dV_1/dpsi. Read with the stated meaning, r_vir would contain dV_1/dtau, which gives
                the wrong identity: r_vir = psi sin2psi/4 - sin^2psi/2 holds only if V_1' = dV_1/dpsi =
                sin2psi/2. Line 601 claims every symbol has one meaning, so this breaks that claim.
   fix: Give the prime its second meaning in the table, e.g. 'derivative with respect to tau; on a
            function of psi alone (V_1'), derivative with respect to psi'. Or write dV_1/dpsi at lines
            312-320 and 632.

51. line 619, def_misuse; rows compared: none
   quote: | $\lambda_{\rm ax}$ | the quartic self-coupling of the axion, $-4m_{\rm ax}^2/F^2$ |
   problem: The table puts the value -4 m_ax^2/F^2 under the blanket [Def] of line 601. That value is
                not a definition: it is derived from the potential (24 x the a^4 coefficient of
                (m_ax^2F^2/4)(1-cos 2a/F)), and ledger row MS-SIDM records it as a computed result. The
                value itself is correct: I checked the expansion.
   fix: Keep only the definition ('the quartic self-coupling of the axion') under [Def]. Either drop the
            value or tag it [C:MS-SIDM].
```

# 3. How each finding was resolved

Every finding was checked by the writer of the document against the audited text, the ledger and, where a number was
concerned, the reports of the programs. A finding is *confirmed* if the problem is real as stated, *confirmed in part*
if the problem is real but its description is partly wrong, and *refuted* if there is no problem. Of the 51 findings,
45 were confirmed and 6 confirmed in part; none was refuted. Every one led to a change of the document, and some also
to a change of the ledger or of the programs. Where a correction needed a number that no program had yet computed,
the program was changed and run first, and the sentence was written from its verified output (the author's rule E6:
program, then verified output, then sentence). After the corrections the claims gate of the project, which checks
every tag of the document against the ledger and every computed claim against the reports of the programs, passed on
the document with no problem: 246 ledger entries and 643 checks that pass. (The gate also counted six failing checks;
they belong to the report of an unfinished program that is not yet part of the project, and no ledger entry uses
them.)

**Why six findings were confirmed only in part.** In four of them (17, 23, 24 and 32) the reviewer called a standard
derivation a result rather than a definition, and asked for a computed or a cited claim. The key of the document
allows [Def] on such a derivation if it is written out in full where it is used. The problem was real, because the
steps were not shown, and the correction was to write them out. Finding 36 is of the same kind: the quantum
description of a uniform field is a standard step, which is now written out, while the two results in the same
sentence now carry computed claims. In finding 34 the reviewer was right that the caption was unclear, but not that
the late value of the plotted quantity is the energy constant $C_E$ rather than the number constant $C_N$: the two
become equal as the amplitude of the oscillation shrinks, because $n_{\rm ax}m_{\rm ax}/\rho_{\rm ax}=1+\psi_{\rm
amp}^2/8+\dots$ tends to $1$ [C:MS-ANH].

**The changes of the ledger.** Nine entries were changed and one was added; none changed its status.

* MS-DECAY (computed): the axion mass is now compared with the thresholds $2M$ and $2M_\zeta$ of a decay into two
  quasi-particles or two zeugons, with $M$ taken as $\Sigma(0)$, and the pole mass of the quasi-particle is said to
  be not computed (finding 1).
* MS-BESSEL (computed): the late-time form of the small-angle solution and its precision were added: the error of
  the asymptotic form of $J_{1/4}$ is at most $7.48017\times10^{-2}\,\tau^{-3/2}$, and the integrated solutions
  differ from the late-time form by at most $8.0632\times10^{-2}\,\psi_i\tau^{-7/4}$; the new check MW12 was added
  (findings 27 and 28).
* MS-ANH (computed): the power series of $r_{\rm vir}$ and the leading term $-\psi_{\rm amp}^2/8$ of $\langle
  w\rangle$ were added. Its checks were MY03 and MS04, in Python and Rust; they are now MY03, MS04, MY11 and MW06, so
  that the Wolfram Language joined its languages and the Wolfram Language program of the misalignment its programs
  (findings 29 and 30).
* MS-SIDM (computed): the potential has no odd powers of $a_{\rm ax}$, so no cubic coupling, and the quartic energy
  of slow axions is negative, so that they attract each other (findings 14 and 46).
* MS-EXPANSION (computed): the share of the axion in the total density when $H=m_{\rm ax}$ is now stated at the
  Lyman-alpha bound and at the 101 scanned masses above it (finding 22).
* MS-RELIC (computed): the largest $F/M_{\rm Pl}$ is now $4.8408\times10^{-2}$, at the bound, and
  $4.7516\times10^{-2}$ over the scanned masses alone (finding 39).
* AS-NOTHERM (assumed): $\psi_i$ is a random angle that the model does not predict (findings 2 and 44).
* AS-GCONST and AS-NOINST (assumed): their notes, which say where the texts of the project state each assumption,
  now name the sections of the audited document that use it (findings 25 and 12).
* AS-ADIAB (assumed, new): the entropy of the plasma of the Standard Model in a comoving volume is conserved after the
  release of the field (finding 41).

**The changes of the programs.** They were made and run before the corrected sentences were written.

* The Wolfram Language program gained the check MW12. For $50\le\tau\le2000$ the largest value of
  $\tau^{3/2}$ times the error of the asymptotic form $\sqrt{2/(\pi\tau)}\cos(\tau-3\pi/8)$ of $J_{1/4}(\tau)$ is
  $7.48017\times10^{-2}$, against $(3/32)\sqrt{2/\pi}=7.48017\times10^{-2}$. The field integrated with IDA at
  $\psi_i=10^{-4}$ agrees with the exact small-angle solution to $3.43628\times10^{-10}$ of $\psi_i$ for
  $40\le\tau\le650$, and for $50\le\tau\le650$ it differs from the late-time form by at most
  $8.06321\times10^{-2}\,\psi_i\tau^{-7/4}$, against $A\cdot3/32=8.06287\times10^{-2}$.
* The Rust check MS02 was extended in the same way. For $50\le\tau\le650$ it gives $7.48016\times10^{-2}$ for the
  asymptotic form of $J_{1/4}$ and $8.06321\times10^{-2}$ for the field integrated with CVODE. On its first run it
  failed, because its expected value had been written with the factor $\sqrt{2/\pi}$ twice ($6.43\times10^{-2}$
  instead of $8.06287\times10^{-2}$); the expected value was corrected, and the check passed on the next run.
* The Python program gained the check MY11: the power series of $r_{\rm vir}$ in exact fractions, with the
  coefficients $-1/6$, $2/45$ and $-1/210$ of $\psi^4$, $\psi^6$ and $\psi^8$, which agrees with the function at
  $\psi=0.05$ to $2.6\times10^{-11}$ of its value, and the leading term $-\psi_{\rm amp}^2/8$ of $\langle w\rangle$.
* The Wolfram Language check MW10 and the Python check MY06 were extended. MW10 gives the coefficients of $a_{\rm ax}$
  and $a_{\rm ax}^3$ in $V$ symbolically as $0$ and $0$; MY06 computes the coefficients of the first, third and fifth
  powers of $\psi$ in $1-\cos2\psi$ by a Cauchy integral and finds $5.3\times10^{-17}$, $6.6\times10^{-17}$ and
  $3.4\times10^{-15}$ in absolute value. Both compute the sign of the quartic energy of slow axions, which is
  negative and so means attraction. A first draft of MY06 had typed in the odd coefficients as $0$, which would have
  made the check circular; it was replaced before it was run.
* The checks of the largest decay constant and of the largest share of the axion in the density (Rust MS07, Wolfram
  Language MW08 and MW09, Python MY04) include the Lyman-alpha bound itself as well as the 101 scanned masses above it.
* In their comments and output the programs name the complex amplitude of slow axions $\mathcal B$. The name $\Phi$,
  first chosen, already has another meaning in the project: the operator of a pair of dark spinors.
* The Wolfram Language program prints the power series of $r_{\rm vir}$ in the symbol psi, in place of an internal
  name that the kernel of the Wolfram Language had given to the variable.

**The findings one by one.** In the table, a section, figure or appendix is one of the audited document.

| finding | line | verdict | what was done |
|:--|:--|:--|:--|
| 1 | 48 | confirmed | The sentence compared the axion mass with half the masses of the quasi-particles and of the zeugon. It now compares it with twice each mass, the thresholds of a decay into two of them, and gives the factor $5.47\times10^{18}$ with its scope, $\psi_i=1$ and the superfluid of Section 3 [C:MS-DECAY]. Section 10, which had the same phrase, now gives the two thresholds, takes $M$ as $\Sigma(0)$, and says that the pole mass of the quasi-particle is NOT COMPUTED, with the values that the two other methods give for it [C:CS-SETA]. The entry MS-DECAY was corrected in the same way. |
| 2 | 29 | confirmed | The sentence was split: the vacuum, the minimum of the potential, is at $\psi=0$ [Def]; $\psi_i$ is a random angle that the model does not predict, so in general it differs from $0$ [A:AS-NOTHERM]. The entry AS-NOTHERM now says that $\psi_i$ is random and not predicted. |
| 3 | 45 | confirmed | [R:CI-LYA] was added after the Lyman-alpha bound, which is now named apart from the computed masses above it [C:MS-RELIC]. |
| 4 | 32 | confirmed | Now: the pressure is very nearly minus the energy density, $1+w=8.000\times10^{-4}$ for a small angle and less for the larger computed angles, so $w\approx-1$ [C:MS-FROZEN]. The same correction was made in item 2 of Section 11 and in the caption of Figure 3. (The first correction wrote an inequality that is false; the last part of this section describes it.) |
| 5 | 14 | confirmed | Each clause now has its tags: the density today [C:MS-RELIC] [R:CI-PLANCK]; cold and nearly pressureless matter from long before the epoch of equal densities [C:MS-PRESSURE] [C:MS-EXPANSION]; interaction with ordinary matter only through gravity [A:AS-NOSM]; too light to decay, with the decays named (into two quasi-particles or two zeugons, computed for $\psi_i=1$) in place of "the heavier particles of the dark sector" [C:MS-DECAY]; and self-scattering far too weak to be seen [C:MS-SIDM] [R:CI-SIDM]. |
| 6 | 13 | confirmed | The sentence now ends "made slightly massive by the bare mass of the dark spinor (Section 3)" and carries [C:SP-ONEBREAK] [C:CS-AXMASS]. |
| 7 | 19 | confirmed | The one-sentence summary now carries the tags of the steps that it summarizes: [A:AS-NOTHERM] [A:AS-NOKICK] [C:MS-FROZEN] [C:MS-ONSET] [C:MS-NUMBER] [C:MS-PRESSURE]. |
| 8 | 38 | confirmed | Now "about the fraction $-\psi_{\rm amp}^2/8$ of the energy density (the leading term for a small amplitude)" [C:MS-PRESSURE] [C:MS-ANH]. |
| 9 | 69 | confirmed | [R:CI-PLANCK] was added at the end of the sentence. The second round of the audit rewrote the paragraph with the values of the cited entry. |
| 10 | 124 | confirmed | The axion is now "a physical field", which is massless when the bare mass of the dark spinor is zero [C:SP-ONEBREAK] [C:MA-BREAK2] [C:CS-AXMASS]. |
| 11 | 126 | confirmed | That the axion is a pseudoscalar is now derived: the condensate has a left-handed and a right-handed part, each with its own phase, which parity exchanges; the zeugon absorbs the sum of the two phases, and the axion is their difference, which changes sign under parity [C:MA-AXPAR]. The entry MA-AXPAR, which states this, was used rather than MA-PARITY, which the reviewer proposed and which concerns the pairs. [Def] stays only on "composite": the model has no elementary scalar field, and the axion is a phase of a bilinear of dark spinors. |
| 12 | 132 | confirmed | Now: without the bare mass, $\mathrm U(1)_{\rm PQ}$ is a symmetry, the axion has no potential, and its mass is zero [C:MA-BREAK2] [C:CS-AXMASS]; the bare mass breaks the symmetry explicitly [C:MA-BREAK2], and the lowest term that it allows in the energy is of second order in the bare mass and has period $\pi$ in $\psi$ [C:SP-MASSTERM]. A parenthesis adds that the anomaly of the symmetry with the zeugon is assumed to have no effect [A:AS-NOINST]. |
| 13 | 137 | confirmed | [Def] was replaced by [C:CS-AXMASS] [C:SP-MASSTERM]. The same passage called $\psi=0$ and $\psi=\pi$ two vacua; it now says that they are one vacuum, because $\psi$ and $\psi+\pi$ are the same state [C:SP-PERIOD], and that the potential has one minimum on the physical range of $\psi$ [C:SP-NDW]. |
| 14 | 144 | confirmed | Now: the quartic coupling is negative, which makes the axions attract each other, weakly (derived in Section 10) [C:MS-SIDM]. The entry MS-SIDM now states the attraction, which the programs compute from the sign of the quartic energy of slow axions. |
| 15 | 145 | confirmed | The three values of set A are given, $0.04809$ (CJT), $0.04813$ (HS) and $0.04630$ (KS) in units of $\Lambda_{\rm UV}$, and the three methods are described [C:CS-SETA]; the document uses the CJT values [Def]. |
| 16 | 150 | confirmed | The caption now says that the minima at $\psi=0$ and $\psi=\pm\pi$ are one and the same vacuum, because $\psi$ and $\psi+\pi$ are related by a gauge rotation [C:SP-PERIOD] [C:SP-NDW]. |
| 17 | 98 | confirmed in part | The derivation was correct, but its steps were not shown, and the key of the document allows [Def] on a standard derivation only if it is written out in full. The steps from the law of the work done by the pressure to the two equations are now written out. |
| 18 | 218 | confirmed | The factor was wrong. Now: without friction the field would move by $-\tfrac14\sin2\psi_i\,\tau^2$, and the friction reduces this creep by the factor $1+\gamma_{\rm H}=\tfrac52$ in the radiation era [C:MS-FROZEN]; the equation for $c_2$ is derived in two lines [Def]. |
| 19 | 211 | confirmed | Now: the friction coefficient $\gamma_{\rm H}/\tau=3H/m_{\rm ax}$ is much larger than $1$, the angular frequency of small oscillations in the clock $\tau$ [Def]. |
| 20 | 214 | confirmed | [C:MS-FROZEN] now follows the equation of $c_2$ and $c_4$, in place of [Def]. |
| 21 | 233 | confirmed | [C:MS-FROZEN] replaced [Def], and the energy density now "stays nearly constant ($w\approx-1$)". |
| 22 | 198 | confirmed | Now: at the Lyman-alpha bound and at each of the 101 computed masses above it up to $100$ eV [C:MS-EXPANSION]. The programs were extended to include the bound itself, and the entry MS-EXPANSION was corrected. |
| 23 | 160 | confirmed in part | The laws are standard consequences of the Friedmann equation, and the key of the document allows [Def] on a standard derivation written out in full; the derivation is now written out step by step. |
| 24 | 190 | confirmed in part | The statement follows from the rescaling of the field equation, which is a standard step; the steps are now written out: both terms of the field equation that contain the field are proportional to $F$, which therefore divides out [Def]. |
| 25 | 262 | confirmed | Rewritten: the results are the same for any other choice of the reference moment, because the relic density uses the ratio of the number of axions to the entropy, and after the release both densities fall as $T^3$, the number density by [C:MS-NUMBER] and the entropy density as long as $g_*$ and $g_{*s}$ do not change [A:AS-GCONST]. The note of AS-GCONST now names Section 6 among the places that use the assumption. |
| 26 | 293 | confirmed | Now: averaged over an oscillation, the pressure is zero for a quadratic potential and, for the actual potential, about the fraction $-\psi_{\rm amp}^2/8$ of the energy density, which tends to zero as the amplitude shrinks [C:MS-PRESSURE] [C:MS-ANH]; the axions are at rest because the field is uniform [Def]. |
| 27 | 280 | confirmed | The precision of the late-time form is now computed (new check MW12, extended check MS02): the error of the asymptotic form of $J_{1/4}$ is at most $0.0748\,\tau^{-3/2}$ for $50\le\tau\le2000$, and the integrated solutions differ from the late-time form by at most $0.0806\,\psi_i\tau^{-7/4}$ for $50\le\tau\le650$ [C:MS-BESSEL]. |
| 28 | 283 | confirmed | The frequency and the fall of the amplitude as $\tau^{-3/4}$ now carry [C:MS-BESSEL]; $a_{\rm sf}\propto\tau^{1/2}$ refers to its derivation in Section 4 [Def]. |
| 29 | 341 | confirmed | The sign now carries [C:MS-ANH] [C:MS-PRESSURE]; the scaling $\psi_{\rm amp}^2\propto a_{\rm sf}^{-3}$ is said to hold at leading order in the amplitude and carries [C:MS-BESSEL] [C:MS-NUMBER]. |
| 30 | 337 | confirmed | The series is now derived from the series of its two terms, carried to the term $-\psi^8/210$, and tagged [C:MS-ANH]; the new check MY11 computes it in exact fractions, and MW06 symbolically. |
| 31 | 360 | confirmed | [Def] stays on the equation of the pendulum, which follows when the field equation is multiplied by $2$; the period and the frequency now carry [C:MS-ANH]. |
| 32 | 380 | confirmed in part | The identity is a standard step that follows from the field equation, and the key of the document allows [Def] on it if it is written out in full; it is now derived step by step, by the product rule and the field equation. |
| 33 | 382 | confirmed | Now: while the field is frozen the energy in a comoving volume grows [C:MS-FROZEN], and as the average pressure tends to zero it tends to a constant [C:MS-PRESSURE] [C:MS-NUMBER]. |
| 34 | 389 | confirmed in part | The caption divided by $C_N$ without saying why; it now says that $C_N$ is "the value that it approaches at late times (Section 7.5)". The reviewer's alternative, $C_E$, is not the late value in the sense meant: the two become equal as the amplitude shrinks, which Section 7.4 now states [C:MS-ANH]. |
| 35 | 413 | confirmed | [C:MS-NUMBER] was added, with the precision $1.3\times10^{-6}$ of the computed windows. |
| 36 | 416 | confirmed in part | The quantum description of a uniform field is a standard step, now written out under [Def]: the uniform field contains only the mode of zero wave vector, whose quanta are axions at rest, and its classical oscillation is a coherent state of them. The two results of the paragraph now carry [C:MS-PRESSURE] [C:MS-NUMBER]. |
| 37 | 435 | confirmed | The computed growth of the factor carries [C:MS-ANHFAC]. The two effects that act in its favour are named with their support: the later release [C:MS-ONSET], before which the energy in a comoving volume keeps growing [C:MS-FROZEN], and the slower oscillation near the top [Def] [C:MS-ANH]; how the factor divides between them is NOT COMPUTED. |
| 38 | 442 | confirmed | Narrowed to the matter era and the three computed angles [C:MS-MATTER]. |
| 39 | 484 | confirmed | The programs that find the largest decay constant now include the bound itself and were run again: the largest value is $4.84\times10^{-2}\,M_{\rm Pl}$, at the bound for $\psi_i=0.3$, and $4.75\times10^{-2}\,M_{\rm Pl}$ over the scanned masses alone [C:MS-RELIC]. The entry MS-RELIC was corrected. |
| 40 | 464 | confirmed | Now: the values $g_*=3.36$ and $g_{*s}=3.91$ today, and the plateaus shared by $g_*$ and $g_{*s}$ at higher temperatures [R:CI-GSTAR]; the places of the smooth steps between them are said to be chosen [Def]. |
| 41 | 447 | confirmed | The constant number of axions carries [C:MS-NUMBER]; the conservation of the entropy is the new assumption [A:AS-ADIAB]; [Def] stays only on the definitions. |
| 42 | 487 | confirmed | The scaling is now derived step by step from the formulas above it [Def], and the factor $0.3162$ of the table carries [C:MS-RELIC]. |
| 43 | 510 | confirmed | Now: the bare mass and the cutoff are free parameters of the model [Def]; the axion mass is set by the bare mass [C:CS-AXMASS] and the decay constant by the cutoff [C:CS-SETA], and the density of the dark matter fixes one combination of the two for each initial angle [C:MS-RELIC]. |
| 44 | 531 | confirmed | That $\psi_i$ is random and not predicted carries [A:AS-NOTHERM], and the dependence of the decay constant on $\psi_i$ carries [C:MS-RELIC]; the statement on domain walls now rests on the one vacuum [C:SP-NDW]. |
| 45 | 536 | confirmed | The parenthesis on the axion of quantum chromodynamics was deleted; the document does not need it. |
| 46 | 548 | confirmed | The expansion of the potential carries [C:MS-SIDM]. The coefficients of the odd powers are now computed (MW10 symbolically, MY06 by a Cauchy integral), and the absence of a cubic coupling carries [C:MS-SIDM]. Why a negative quartic coupling means attraction is derived under [Def], and the entry MS-SIDM now includes the computed sign of the quartic energy. |
| 47 | 583 | confirmed | Now: "each link of which is derived above, and computed or, where it is marked A, assumed (Section 9)". |
| 48 | 590 | confirmed | Now: "about $-\psi_{\rm amp}^2/8$ of its energy (the leading term in the amplitude)". |
| 49 | 594 | confirmed | Item 6 now names the angles $\psi_i=0.3$, $1$ and $1.5$, the bound and the computed masses above it [C:MS-RELIC]; item 7 says that the decays were computed for $\psi_i=1$ [C:MS-DECAY]. |
| 50 | 622 | confirmed | The derivative of $V_1$ with respect to $\psi$ is now written $dV_1/d\psi$ in the body and in Appendix A, so that the prime keeps its one meaning, the derivative with respect to $\tau$. |
| 51 | 619 | confirmed | The row of $\lambda_{\rm ax}$ now gives only its definition, $24$ times the coefficient of $a_{\rm ax}^4$ in $V$; its value $-4m_{\rm ax}^2/F^2$ is stated in the body with [C:MS-SIDM]. The row of $C_{\rm harm}$ was treated in the same way, and a row for $\mathcal B$ was added. |

**Further changes made while answering the findings.**

* Finding 16 concerned the caption of Figure 1 of the audited document, which spoke of "two vacua of each period",
  $\psi=0$ and $\psi=\pm\pi$. While answering it the writer found the same error in two more places: Section 3 called
  $\psi=0$ and $\psi=\pi$ "two minima, the two *vacua*" (line 139), and Section 9 said that the field settles into
  "one of the two vacua everywhere" (line 530). All three contradicted the computed claims that $\psi$ and $\psi+\pi$
  are the same state and that the potential has one minimum on the physical range of $\psi$. All three now speak of
  one vacuum [C:SP-PERIOD] [C:SP-NDW]. The row of $\psi$ in Appendix A, which said that $\psi$ is measured from "a
  minimum of the potential", now says that it is measured from the vacuum and that $\psi$ and $\psi+\pi$ are the same
  state.
* The first correction of finding 4 wrote $1+w\le8\times10^{-4}$, which is false. For a small angle the power series
  of the frozen stage gives, at $H=10\,m_{\rm ax}$, $1+w=8.0004\times10^{-4}$, slightly more than $8\times10^{-4}$,
  which the programs print with four digits as $8.000\times10^{-4}$. The text now gives this value for a small angle
  and says that the larger computed angles have smaller values [C:MS-FROZEN].
* Section 3 of the audited document did not describe the massive particles of the superfluid, to which the corrected
  Section 1 now refers. It now names them: the fermionic quasi-particles of mass $M$ and the zeugon of mass $M_\zeta$
  [C:CS-SETA], and the amplitude modes, oscillations of the size of the condensate, whose masses it said were not
  computed (the second round of the audit made this sentence more precise).
* Item 2 of the list of Section 11, which finding 4 corrected, now also says why the field stays frozen: the universe
  is too young for it to move far, and the Hubble friction slows it further, as Section 5 says after the corrections of
  findings 18 and 19.
* Two sentences that relied on a computed claim without citing it now cite it: in Section 7.5, the statement that the
  adiabatic invariant $\tau^{\gamma_{\rm H}}I_{\rm act}$ is constant here, which the checks of that section compute
  [C:MS-NUMBER]; and in Section 8, the statement that $C_N$ contains the whole history of the release [C:MS-NUMBER]
  (the second round of the audit made that sentence more precise).
* In item 6 of Section 9 of the audited document, the statement that the bare mass is the only explicit breaking of
  $\mathrm U(1)_{\rm PQ}$ now adds that the anomaly of the symmetry with the zeugon is assumed to have no effect
  [A:AS-NOINST] (the second round added the anomaly with gravity). The parenthesis of Section 3 that says the same was
  part of the correction of finding 12.
* Appendix A of the audited document gained rows for $\Sigma(0)$, for the three methods CJT, HS and KS and for the
  amplitude $\mathcal B$. Appendix B gained the new checks MW12 and MY11; its row of MS-SIDM now names what the checks of that claim compute,
  among them the absence of a cubic term and the sign of the energy of slow axions (finding 46); the columns of its
  table were given fixed widths, a change of layout only; and the comments of its block of commands now stand on lines
  of their own, each before the command that it describes.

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
| $\theta_{\rm L}$, $\theta_{\rm R}$ | the phases of $\Delta_{\rm LL}$ and $\Delta_{\rm RR}$ |
| $C$ | the charge-conjugation matrix, in the pseudoscalar pair $\mho_1^{\mathsf T}C\mho_2$ [C] |
| ${}^{\mathsf T}$ | the transpose of a dark spinor [^T] |
| $0^+$, $0^-$ | spin zero with even parity (a scalar); spin zero with odd parity (a pseudoscalar) [0+, 0-] |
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
| $\mathcal B$ | the slowly changing complex amplitude of the field of slow axions, whose squared modulus is $n_{\rm ax}$ [B] |
| $\Phi$ | in this project, the operator of a pair of dark spinors (a name first chosen for $\mathcal B$ and then replaced) |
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
| $K_{\rm ell}$, $E_{\rm ell}$ | the complete elliptic integrals of the first and of the second kind with modulus $\sin\psi_{\rm amp}$ [K_ell, E_ell] |
| $\omega_{\rm osc}$ | the angular frequency of the oscillation in units of $m_{\rm ax}$ [omega_osc] |
| $I_{\rm act}$ | the action of one oscillation, the integral of $\psi'$ over $\psi$ around it [I_act] |
| $n_{\rm ax}$ | the number density of axions [n_ax] |
| $C_{\rm harm}$, $C_E$, $C_N$ | the harmonic constant, the late-time value of $\tau^{3/2}\langle E_{\rm ax}\rangle$ for the small-angle solution in the radiation era; the energy constant $\langle\tau^{3/2}E_{\rm ax}\rangle$; the number constant, the late-time value of $\tau^{\gamma_{\rm H}}n_{\rm ax}/(m_{\rm ax}F^2)$ [C_harm, C_E, C_N] |
| $T$, $T_{\rm osc}$, $T_{\rm eq}$, $T_0$ | the temperature of the plasma of the Standard Model; its value when $H=m_{\rm ax}$; its value at matter-radiation equality; the temperature of the photons today [T, T_osc, T_eq, T0] |
| $T_d$ | the temperature of the dark sector [T_d] |
| $g_*$, $g_{*s}$ | the effective numbers of relativistic degrees of freedom of the Standard Model, for the energy and for the entropy [g_*, g_*s] |
| $s$, $s_0$ | the entropy density of the plasma of the Standard Model; its value today [s, s0] |
| $\Omega_{\rm ax}$, $\Omega_c$, $\Omega_{\rm m}$, $\Omega_{\rm r}$ | densities today as fractions of $\rho_{\rm crit}$: of the axion; of the matter that is not made of atoms (observed as $\Omega_ch^2$); of all matter; of radiation [Omega, Omega_c, Omega_m] |
| $a_{\rm eq}$ | the scale factor at matter-radiation equality [a_eq] |
| $N_{\rm DW}$ | the domain-wall number, the number of minima of the potential on the physical interval of $\psi$ [N_DW] |
| $m_\sigma$ | the mass of the amplitude mode of the pair field [m_sigma] |
| $\mathcal I_2$ | the loop integral $\mathcal I_2(\mu_2^2)=\int d^4k\,(2\pi)^{-4}(k^2+\mu_2^2)^{-2}$ over Euclidean four-momenta $k$ up to the cutoff, for a squared mass $\mu_2^2$ [I_2] |
| CVODE, IDA | the two integrators of differential equations that the programs use: backward differentiation of variable order and step, for ordinary differential equations (CVODE) and for differential-algebraic equations (IDA) |
| $\pm$, $\equiv$, $\propto$, $\approx$, $\times$, $\cdot$ | plus or minus; is the same as; is proportional to; is approximately equal to; times; times [±, ≡, ∝, ≈, ×, ·] |
| $\ll$, $\gg$, $\le$, $\ge$ | is much smaller than; is much larger than; is at most; is at least [<<, >>, <=, >=] |

# Appendix B. The ledger entries named in this record

Each entry of the claims ledger has a name, a status (computed, cited or assumed) and a statement. The statements are
given here in short, as they stand now, after the corrections of this round and of the second round of the audit; the
computed ones are produced by the programs whose checks they name.

| entry | status | the statement, in short |
|:--|:--|:--|
| AS-ADIAB | assumed | The entropy of the plasma of the Standard Model in a comoving volume is conserved after the release of the field: the plasma stays in thermal equilibrium and nothing produces entropy in it, so that $n_{\rm ax}/s$ is constant after the release. |
| AS-GCONST | assumed | $g_*$ and $g_{*s}$ do not change while the field is released (from $H=10\,m_{\rm ax}$ to a few oscillations), so that $a_{\rm sf}\propto t^{1/2}$ and $H=1/(2t)$ there; the relic density uses their values at $T_{\rm osc}$. |
| AS-NOINST | assumed | The effects of instantons are neglected: $\mathrm U(1)_{\rm PQ}$ has anomalies with the zeugon and with gravity, but an abelian gauge field has no instantons in flat space-time and gravitational instantons are not considered, so $\mathrm U(1)_{\rm PQ}$ is treated as exact when the bare mass is zero. |
| AS-NOKICK | assumed | The axion field starts at rest, $\psi'=0$: no Peccei-Quinn charge survives inflation, so the field does not rotate at the start (there is no kinetic misalignment). |
| AS-NOSM | assumed | The dark spinor carries no charge of the Standard Model and couples to it only through gravity; it is not a neutrino of the Standard Model and is not related to the neutrinos. |
| AS-NOTHERM | assumed | The dark sector was never in thermal equilibrium at a dark temperature $T_d$ above $M_\zeta/54.6=M/154$, the bound that the stable zeugon sets; together with the assumption that the critical temperature at which the condensate dissolves lies above $M/154$ (that temperature is not computed), this excludes the case in which the symmetry breaks after inflation. The axion phase took one value $\psi_i$ in the whole observable universe before or during inflation, and $\psi_i$ is a random angle that the model does not predict. |
| CI-GSTAR | cited | The plateau values of the effective numbers of relativistic degrees of freedom of the Standard Model: $3.36$ ($g_*$) and $3.91$ ($g_{*s}$) today, and $10.75$, $17.25$, $61.75$, $75.75$, $86.25$, $96.25$ and $106.75$ at higher temperatures (E. W. Kolb and M. S. Turner, *The Early Universe*, Addison-Wesley, 1990). |
| CI-LYA | cited | Ultralight axion dark matter needs a mass above $2\times10^{-20}$ eV (the Lyman-alpha forest; K. K. Rogers and H. V. Peiris, Physical Review Letters 126, 071302 (2021)). |
| CI-PDG | cited | The reduced Planck mass $2.435\times10^{18}$ GeV, $\rho_{\rm crit}/h^2=1.05375\times10^{-5}$ GeV cm$^{-3}$, $s_0=2891.2$ cm$^{-3}$ and $T_0=2.7255$ K (Particle Data Group, *Review of Particle Physics*, 2024). |
| CI-PLANCK | cited | $h=0.674$, $\Omega_{\rm m}=0.315$ and $\Omega_ch^2=0.120\pm0.001$ (Planck Collaboration, Planck 2018 results VI, Astronomy and Astrophysics 641, A6 (2020)). |
| CI-SIDM | cited | The self-scattering of dark matter must have a cross-section per unit mass below $1$ cm$^2$/g (the Bullet Cluster; M. Markevitch and others, Astrophysical Journal 606, 819 (2004)). |
| CS-AXMASS | computed | For a constant pair amplitude $\Delta$ the energy of the vacuum, as a function of the axion phase, is lowest at $\psi=0$, and $m_{\rm ax}/m_\mho=2\sqrt{\mathcal I_2(\Delta^2+m_\mho^2)/\mathcal I_2(\Delta^2)}$, which tends to $2$ as $m_\mho$ tends to $0$: the axion mass is zero when the bare mass is zero. |
| CS-SETA | computed | For set A, in units of the cutoff $\Lambda_{\rm UV}$: by CJT, $\Sigma(0)=0.2328$, $M_\zeta=0.08276$ and $F=0.04809$; by HS, $\Delta=0.1992$, $M_\zeta=0.08282$ and $F=0.04813$; by KS, $\Delta=0.1869$, $M_\zeta=0.07967$ and $F=0.04630$, and the estimate $m_\sigma/\Delta=1.961$ of the mass of the amplitude mode, which rests on the assumed coefficient $2\mathcal I_2$ of its kinetic term. |
| MA-AXPAR | computed | The axion direction $\theta_{\rm L}-\theta_{\rm R}$, the difference of the phases of the left-handed and the right-handed pair fields, is odd under parity and is shifted only by $\mathrm U(1)_{\rm PQ}$; the sum $\theta_{\rm L}+\theta_{\rm R}$ is even under parity and is absorbed by the zeugon. |
| MA-BREAK2 | computed | The pair fields $\Delta_{\rm LL}$ and $\Delta_{\rm RR}$ carry charges of $\mathrm U(1)_\zeta$ and of $\mathrm U(1)_{\rm PQ}$, so their condensate breaks both and leaves the two other symmetries of the model unbroken; the bare mass breaks $\mathrm U(1)_{\rm PQ}$ and one of the two other symmetries explicitly. |
| MA-PARITY | computed | Of the spin-zero pairs of the two species, one is a scalar, $0^+$, and the pair $\mho_1^{\mathsf T}C\mho_2$, with the charge-conjugation matrix $C$, is a pseudoscalar, $0^-$. |
| MS-ANH | computed | For $V_1=\tfrac12\sin^2\psi$, a pendulum in $2\psi$, the exact averages over an oscillation of amplitude $\psi_{\rm amp}$ follow from the complete elliptic integrals: $\omega_{\rm osc}=\pi/(2K_{\rm ell})$, the action $I_{\rm act}=4(E_{\rm ell}-\cos^2\psi_{\rm amp}\,K_{\rm ell})$, $\langle w\rangle$ and $n_{\rm ax}m_{\rm ax}/\rho_{\rm ax}$, with the leading terms $1-\psi_{\rm amp}^2/4$, $-\psi_{\rm amp}^2/8$ and $1+\psi_{\rm amp}^2/8$; the power series of $r_{\rm vir}$ is $-\psi^4/6+2\psi^6/45-\psi^8/210+\dots$. |
| MS-ANHFAC | computed | The number constants and the anharmonic factors $C_N/C_{\rm harm}$ at six angles in the radiation era: $C_N=0.544732$ and $C_N/C_{\rm harm}=1.47291$ at $\psi_i=1$, and $C_N/C_{\rm harm}$ from $1.00000$ at $\psi_i=10^{-4}$ to $4.15337$ at $\psi_i=1.5$. |
| MS-BESSEL | computed | For small angles the solution is $\psi_i\Gamma(\tfrac54)(\tau/2)^{-1/4}J_{1/4}(\tau)$ in the radiation era and $\psi_i\sin\tau/\tau$ in the matter era; the solutions integrated with CVODE and IDA at $\psi_i=10^{-4}$ agree with it to $2.2\times10^{-9}$ of $\psi_i$ for $\tau\le40$ and to $3.44\times10^{-10}$ for $40\le\tau\le650$. The late-time form is $\psi/\psi_i=A\tau^{-3/4}\cos(\tau-3\pi/8)$: the error of the asymptotic form of $J_{1/4}$ is at most $7.48017\times10^{-2}\,\tau^{-3/2}$ for $50\le\tau\le2000$, and the integrated solutions differ from the late-time form by at most $8.0632\times10^{-2}\,\psi_i\tau^{-7/4}$ for $50\le\tau\le650$. |
| MS-DECAY | computed | With the values of set A, $M=\Sigma(0)=0.232825\,\Lambda_{\rm UV}$, $F=0.048094\,\Lambda_{\rm UV}$ and $M_\zeta=0.082756\,\Lambda_{\rm UV}$, and with $\psi_i=1$, the ratios $m_{\rm ax}/(2M)$ and $m_{\rm ax}/(2M_\zeta)$ are at most $1.83\times10^{-19}$ for $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV: the axion mass is below the thresholds $2M$ and $2M_\zeta$ of a decay into two quasi-particles or two zeugons by a factor of at least $5.467\times10^{18}$, so these decays cannot happen; the pole mass of the quasi-particle is not computed. |
| MS-EXPANSION | computed | When $H=m_{\rm ax}$ the axion has at most the fraction $3.41\times10^{-5}$ of the total energy density, for $\psi_i=0.3$, $1$ and $1.5$, at the Lyman-alpha bound and at the 101 scanned masses above it up to $100$ eV; matter-radiation equality is at $a_{\rm eq}=2.9227\times10^{-4}$ and $T_{\rm eq}=0.80359$ eV, and at the Lyman-alpha bound $T_{\rm osc}=11146\,T_{\rm eq}$, so every allowed mass starts to oscillate in the radiation era. |
| MS-FROZEN | computed | While $H\gg m_{\rm ax}$ the field stays near $\psi_i$: its power series $\psi=\psi_i+c_2\tau^2+c_4\tau^4+\dots$, with $c_2=-\sin2\psi_i/(4(1+\gamma_{\rm H}))$, agrees with the integrated solution to $2.8\times10^{-10}$ of $\psi_i$ at $\tau=0.05$ and $0.1$; at $H=10\,m_{\rm ax}$ the field has moved by less than $5\times10^{-4}$ of $\psi_i$, and $1+w=8.000\times10^{-4}$ for $\psi_i=10^{-4}$ and less for $\psi_i=0.5$, $1$ and $1.5$. |
| MS-MATTER | computed | In the matter era ($\gamma_{\rm H}=2$) the small-angle solution $\psi_i\sin\tau/\tau$ has its first zero at $\pi$; $C_N$ is constant to $5.2\times10^{-9}$ between the windows $300<\tau<350$ and $550<\tau<650$ for $\psi_i=10^{-4}$, $1$ and $1.5$; and $\langle w\rangle$ in the last window is $-6.013\times10^{-7}$ ($\psi_i=1$) and $-5.388\times10^{-6}$ ($\psi_i=1.5$). |
| MS-NUMBER | computed | The number constant $C_N$ changes by at most $1.3\times10^{-6}$ between the windows $300<\tau<350$ and $550<\tau<650$ for the six angles $\psi_i=10^{-4}$, $0.3$, $0.5$, $1$, $1.3$ and $1.5$, while the energy constant $C_E$ changes by up to $8.9\times10^{-5}$; for $\psi_i=10^{-4}$, $C_E$ and $C_N$ equal $C_{\rm harm}=0.3698343899\,\psi_i^2$ to $2.6\times10^{-7}$ and $5.2\times10^{-7}$; IDA and CVODE give $C_N$ to $5.4\times10^{-9}$. |
| MS-ONSET | computed | The field first passes through the minimum at $\tau_1=2.780888$ for $\psi_i=10^{-4}$, the first zero of $J_{1/4}$, and later for larger angles, up to $\tau_1=5.575642$ ($H/m_{\rm ax}=0.08968$) for $\psi_i=1.5$; near the top of the potential the force is weak, $\tfrac12\sin3=0.0706$ at $\psi=1.5$. |
| MS-PRESSURE | computed | An exact identity makes the pressure, weighted by $a_{\rm sf}^3$ and averaged between two zeros of $\psi$, equal to the average of the virial remainder $r_{\rm vir}$, which is zero for a quadratic potential; the combination that the identity conserves drifts by less than $4\times10^{-8}$ along the integrated solutions. The computed $\langle w\rangle$ in three windows is of order $10^{-11}$ or smaller for $\psi_i=10^{-4}$ (zero within the accuracy of the integration), and between $-5.838\times10^{-7}$ and $-6.372\times10^{-4}$ for $\psi_i$ from $0.3$ to $1.5$, larger in size for the larger angles and the earlier windows, equal to the average of $r_{\rm vir}$ to $5\times10^{-6}$ and to $-\psi_{\rm amp}^2/8$ to better than one per cent. |
| MS-RELIC | computed | With $n_{\rm ax}/s$ constant after the release and the number constant $C_N$, $\Omega_{\rm ax}h^2=0.120$ fixes the decay constant $F$ for each mass and initial angle (for example $8.9326\times10^{12}$ GeV at $m_{\rm ax}=10^{-5}$ eV and $\psi_i=1$); $F$ decreases as the mass grows and stays below $M_{\rm Pl}$ for $\psi_i=0.3$, $1$ and $1.5$ at the Lyman-alpha bound and at the 101 scanned masses above it up to $100$ eV: at most $4.8408\times10^{-2}\,M_{\rm Pl}$, at the bound for $\psi_i=0.3$, and $4.7516\times10^{-2}\,M_{\rm Pl}$ over the scanned masses alone; between $1$ and $100$ eV it falls by the factor $100^{-1/4}=0.316228$. |
| MS-SIDM | computed | The potential has the quartic coupling $\lambda_{\rm ax}=-4m_{\rm ax}^2/F^2$ and no odd powers of $a_{\rm ax}$, so no cubic coupling; for slow axions the quartic term adds $-n_{\rm ax}^2/(4F^2)$ to the energy density, so the self-interaction is attractive; the cross-section at threshold is $\sigma_{\rm self}=\lambda_{\rm ax}^2/(128\pi m_{\rm ax}^2)$, and $\sigma_{\rm self}/m_{\rm ax}$ is at most $5.49\times10^{-56}$ cm$^2$/g for $\psi_i=0.3$, $1$ and $1.5$ and $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, $55.26$ orders of magnitude below the bound of $1$ cm$^2$/g. |
| SP-MASSTERM | computed | The lowest term of the energy that the bare masses allow is of second order in them, $m_{\mho1}m_{\mho2}\Delta_{\rm LL}\Delta_{\rm RR}^*$ and its complex conjugate, and it has period $\pi$ in the axion phase; no such term is linear in the bare masses. |
| SP-NDW | computed | The potential $1-\cos2\psi$ has exactly one minimum on the physical interval of $\psi$: the domain-wall number is $N_{\rm DW}=1$. |
| SP-ONEBREAK | computed | A parity-invariant condensate of any Lorentz-scalar bilinear of dark spinors that carries the charge of $\mathrm U(1)_\zeta$ breaks $\mathrm U(1)_\zeta$ and $\mathrm U(1)_{\rm PQ}$ together: one phase is absorbed by the zeugon, and the other is a physical Nambu-Goldstone boson of $\mathrm U(1)_{\rm PQ}$, so the condensate that gives the zeugon its mass also breaks $\mathrm U(1)_{\rm PQ}$. |
| SP-PERIOD | computed | The axion phases $\psi$ and $\psi+\pi$ are related by the gauge rotation of $\mathrm U(1)_\zeta$ by the angle $\pi$, so the physical values of $\psi$ fill an interval of length $\pi$. |
