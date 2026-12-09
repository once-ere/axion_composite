---
title: "Independent audit of the Stage 6 document, round 1"
subtitle: "The findings of eleven separate reviewers, each of whom saw one part of the text and the claims ledger, and how each finding was resolved"
date: "2026-12-08"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit by a reviewer who sees only the text and the claims ledger. This
round audited the document `docs/stage6_papers.md`, the comparison of the model with the seven papers of the author's
list, as it stood on 2026-12-08 at 09:57 PST, before its first commit: 831 lines, with the MD5 checksum
f643008e348118fe83b9be7705e8b757. The claims ledger `ledger/claims.csv` then had 207 rows.

The document was cut into eleven consecutive slices at the boundaries of its sections: lines 1 to 55, 56 to 113, 114
to 198, 199 to 300, 301 to 367, 368 to 442, 443 to 511, 512 to 608, 609 to 690, 691 to 752 and 753 to 831 (the program
that cut the slices also numbered an empty line 832 after the last line break, so the last reviewer was told lines 753
to 832). For each slice two files were made: the lines of the slice, each with its line number in front, and the rows
of the claims ledger that the tags of those lines cite (2, 27, 9, 20, 16, 20, 20, 17, 40, 30 and 2 rows). Each slice
went to a separate reviewer: a separate run of an automated assistant of the same kind as the one that wrote the
document. It started with the two files, the instructions below and the general instruction files of the environment
in which it ran: two files of rules for writing program code, and a two-line index of the notes kept on the project,
which names the notes and their subjects but does not contain them. It had no access to the conversation in which the
document was written. (The first version of this record said that each reviewer started with only the two files and
the instructions; that was not true.) The instructions allowed the reviewer to read the full ledger as well, and forbade any other
file, any program, the web and any writing. The record of the run shows that each reviewer opened its two files and
nothing else.

The instructions, in full, with the paths of the two files of the slice replaced by words in square brackets:

```
You are an independent auditor of one part of a physics document. The rule you serve says: the
    auditor sees ONLY the text of the document and the claims ledger.

Read exactly these two files with the Read tool:
- [the text file of the slice] : lines [first] to [last] of the document, each line prefixed by its
    line number.
- [the ledger file of the slice] : the rows of the claims ledger (CSV) that these lines cite.
If you need a ledger row that is not in the second file, you may read ledger/claims.csv. Open no other
    file, run no program, use no web access, and write no file.

How the document marks its statements: every statement of physics carries a tag. [C:ID] cites a claim
    computed by programs (ledger status "computed"); [R:ID] a claim cited from a publication (status
    "cited"); [A:ID] an assumption (status "assumed"); [Def] marks a definition. A number with a
    decimal point needs a tag in its sentence. A negative statement (something vanishes, is zero,
    does not couple, is negligible, is forbidden) needs a computed claim. "NOT COMPUTED" marks what
    was not computed; process text (how the work was done) needs no tag.

For every sentence of your lines, check and report only real problems that you have verified against
    the text and the rows:
1. untagged: a statement of physics with no tag.
2. bad_tag: a tag whose ledger row is missing, or whose status does not match the letter of the tag.
3. overclaim: a sentence that says more than, or differs from, its ledger rows: a number, sign, range,
    unit, qualifier (for example "within the CJT functional") or scope that the rows do not support.
4. def_misuse: a [Def] on a statement that is a result, not a definition.
5. contradiction: two statements within your lines that contradict each other.
Do not report style or wording preferences. Be concrete: give the line, a short verbatim quote, the
    problem and the fix. Work quickly: you have at most five minutes, then you must return what you
    have.
```

Each reviewer returned its findings as structured data: the line, a short quotation, the kind of problem (one of the
five above), the problem, the ledger rows that it compared and the fix.

**The limit of 360 seconds.** The author's rule A5 limits every agent and every stage to 360 seconds. The eleven
reviewers ran at the same time, from 09:58:22 to 09:59:09 PST; each took between 12.3 and 45.5 seconds, and the whole
run 46.2 seconds. A background timer of 350 seconds was started at 09:58:25, 3 seconds after the run, to warn the
writer before the limit was reached; it could not stop the run by itself, and it was stopped at 09:59:30, after the
run had ended. (The first version of this record said that a timer that would have stopped the run at 360 seconds was
set; that was not true, because the timer could only warn.)

**What this audit cannot see.** No reviewer saw the whole document, so a contradiction between two slices, or a
statement whose support is given in another slice, could be missed or reported wrongly. The reviewers checked the text
against the ledger rows, not against the programs or the papers. And each reviewer saw only the rows that its slice
cites; it could have opened the full ledger, but none did.

# 2. The findings, verbatim

The 76 findings follow in the order of the lines, numbered 1 to 76. Each gives the line, the kind of problem and the
ledger rows that the reviewer compared, then the quotation, the problem and the fix, in the words of the reviewer.
Long lines were broken so that they fit the page (a continuation line is indented by four more spaces). The line
numbers refer to the audited version; the corrections of Section 3 have changed them since.

```
1. line 23, untagged; rows compared: CS-CJTSTAT
   quote: the energy functional with which the vacua are compared (it keeps only the pairing part of the
              exchange of one zeugon)
   problem: This statement about what the functional contains has no tag. CS-CJTSTAT supports it, but
                the row also lists the contact term and the fermion determinant, and it also leaves out
                the zeugon's own two-loop terms. The word 'only' therefore needs the row's exact scope.
   fix: Append [C:CS-CJTSTAT] and phrase it as the row does: 'it keeps of the one-zeugon exchange only
            the pairing (anomalous) part, and omits the zeugon's own terms'.

2. line 24, untagged; rows compared: none
   quote: the fate of the zeugon (it is stable)
   problem: This is a physics statement (the zeugon is stable) and it has no tag. It is also a negative
                statement (no decay), so it needs a computed claim.
   fix: Add the [C:ID] of the computed claim that the zeugon is stable. If no such claim exists, rewrite
            it as an assumption or argument with the matching tag.

3. line 28, overclaim; rows compared: MC-MASSPH, CS-CJTSTAT
   quote: the paired vacuum lies below the normal vacuum and below the phase with a Dirac mass hold for
              the energy functional used there
   problem: MC-MASSPH supports 'paired lower' only for set A (Feynman gauge). For lambda 0.3 it records
                the opposite: in Feynman gauge the mass phase has V -2.930e-5, below set R (-3.852e-6)
                and set Z (-2.56e-12), and in Landau gauge V -1.603e-6, 'below the paired vacua'. So the
                general claim is not supported by its own cited row, even within V_CJT. Also, the row
                names the 'pure mho_1 mass phase (zeugon massless)', not a 'Dirac mass' phase.
   fix: Limit the claim to set A: 'for parameter set A the paired vacuum lies below ... [C:MC-MASSPH];
            at lambda 0.3 the mho_1 mass phase lies below the paired vacua of sets R and Z
            [C:MC-MASSPH]'. Name the phase as the row does, or add a ledger row that ties 'Dirac mass'
            to mho_1.

4. line 61, overclaim; rows compared: AS-NOSM
   quote: it is not a neutrino and is not related to the neutrinos [A:AS-NOSM]
   problem: AS-NOSM covers only 'no SM charge, flavour or colour, couples only through gravity'. It says
                nothing about neutrinos.
   fix: Drop the neutrino clause or add it to the AS-NOSM row.

5. line 93, overclaim; rows compared: MA-BREAK2;SP-UNBROKEN
   quote: Their condensate breaks $\mathrm U(1)_\zeta$ and PQ together, in one step, and leaves D3 and
              A3 unbroken
   problem: MA-BREAK2 also says that the bare mass breaks PQ and A3 explicitly, so only D3 is exact when
                m is not zero. The text (here and at line 98, 'The bare mass breaks PQ explicitly')
                leaves out the explicit breaking of A3. A reader would take A3 for an exact symmetry,
                and line 67 already calls it a global symmetry.
   fix: At line 98 write 'The bare mass breaks PQ and A3 explicitly, leaving only D3 exact
            [C:MA-BREAK2]'.

6. line 97, overclaim; rows compared: CS-SETA;CS-FAX;CS-EFT
   quote: Its decay constant $F$ is the Pagels-Stokar decay constant of the condensate
   problem: None of the cited rows mention Pagels-Stokar. CS-EFT defines F by the phase term (2 Zd
                rho0^2 = F^2), and CS-FAX only says that the axion and the eaten phase have the same
                decay constant. The 'Pagels-Stokar' label has no support in the ledger.
   fix: Drop 'Pagels-Stokar' or cite a row that computes F with the Pagels-Stokar formula. For example:
            'Its decay constant F, defined by the phase term of the effective Lagrangian, is F=0.04809
            Λ_UV in CJT'.

7. line 99, overclaim; rows compared: CS-CJTAX
   quote: $m_{\rm ax}=1.959\,m_\mho$ for the CJT amplitude [C:CS-CJTAX]
   problem: CS-CJTAX gives m_ax^2 = 16 m^2 J/F^2 only to leading order in m, at set A. The sentence
                states the ratio without either qualifier.
   fix: Write 'm_ax=1.959 m_mho for the CJT amplitude at set A, to leading order in m_mho'.

8. line 99, overclaim; rows compared: CS-AXMASS
   quote: the mass $m_{\rm ax}\to2m_\mho$ for a constant pair amplitude [C:CS-AXMASS]
   problem: CS-AXMASS says the ratio is 2 sqrt(I_2(Delta^2+m^2)/I_2(Delta^2)), which tends to 2 only as
                m_mho -> 0. The text gives the limit without saying which limit it is.
   fix: Write 'm_ax/m_mho -> 2 as m_mho -> 0 for a constant pair amplitude'.

9. line 103, overclaim; rows compared: SP-ZSTABLE
   quote: and the zeugon is the lightest odd state, so it is stable
   problem: SP-ZSTABLE finds the zeugon lightest among the C-odd states only in set A. The comparison
                with the relative amplitude mode also relies on the assumption AS-DERIV. The text states
                it as a general property of the model and leaves out the assumption.
   fix: Write 'in set A the zeugon is the lightest C-odd state (under [A:AS-DERIV] for the amplitude
            mode), so it is stable [C:SP-ZSTABLE]'.

10. line 107, overclaim; rows compared: DD-LAMRANGE;DD-MRATIO
   quote: the observed density fixes the cutoff: $\Lambda_{\rm UV}=6.149\times10^{17}$
   problem: DD-LAMRANGE fixes the cutoffs through Lambda_UV = F/0.04809, the CJT set A ratio. The
                sentence does not say that the values hold for set A.
   fix: Add 'at set A (Λ_UV = F/0.04809)'.

11. line 110, def_misuse; rows compared: DD-MRATIO
   quote: the model does not explain this ratio [Def]
   problem: This is an assessment (a negative statement about the model), not a definition, so [Def] is
                the wrong tag.
   fix: Remove [Def]. Either recast it as process/assessment text or tag it as an assumption, e.g. 'the
            ratio is an input, not a prediction'.

12. line 116, def_misuse; rows compared: none
   quote: [Def] The author's list (task item 9) names seven papers. Six were read in full
   problem: [Def] is attached to an account of what the papers are and how they were read. That is
                process text, not a definition of a term.
   fix: Remove the [Def] tag; process text needs no tag.

13. line 175, overclaim; rows compared: none
   quote: from couplings to the Standard Model induced by the four-fermion operators
   problem: The LIT-XUE2022 row says the axion mass comes from 'explicit breaking and induced
                anomalies'. The text says 'couplings to the Standard Model induced by the four-fermion
                operators', which is a different mechanism from what the row records.
   fix: Rephrase to 'from explicit breaking and from induced anomalies' to match the row, or update the
            row with page support for the text's wording.

14. line 178, overclaim; rows compared: none
   quote: In both, a four-fermion interaction near its critical coupling forms a pair condensate
   problem: No cited row mentions a critical coupling, for either Xue or the project. LIT-XUE2022,
                MA-BREAK2 and CS-AXMASS support the condensate, the charge-2 phase and the mass from
                explicit breaking, but not 'near its critical coupling'. CS-SETA gives kappa 0.9 but
                says nothing about where it sits relative to a critical value.
   fix: Drop 'near its critical coupling', or cite a row that establishes it for both models (for
            example, add it to LIT-XUE2022 and cite a computed row on the critical coupling of the
            project).

15. line 179, overclaim; rows compared: none
   quote: whose phase is a pseudoscalar Goldstone boson carrying two units of the broken charge
   problem: 'Two units of the broken charge' is supported for the project by MA-BREAK2 (PQ charge 2).
                The 'In both' scope also applies it to Xue's Majorana condensate, and LIT-XUE2022 gives
                no charge for Xue's condensate.
   fix: Add the charge of Xue's Majorana condensate to the LIT-XUE2022 row, or restrict the 'two units'
            statement to the project's model.

16. line 187, overclaim; rows compared: none
   quote: The decay constant is computed here from the condensate (Pagels-Stokar), not set by analogy
   problem: CS-SETA gives F values for CJT, HS and KS but does not say they were computed with the
                Pagels-Stokar formula. LIT-PAGELS only cites the formula. No row links the computed F to
                Pagels-Stokar.
   fix: Add to CS-SETA (or cite another computed row) that F is evaluated with the Pagels-Stokar
            integral, or drop '(Pagels-Stokar)'.

17. line 188, overclaim; rows compared: none
   quote: Xue's axion is meant to be the axion of quantum chromodynamics; ours has no coupling to the
              gluons
   problem: The first half is a claim about Xue's paper, but it is tagged only with [C:SP-NOQCD], which
                covers the project's axion. The LIT-XUE2022 row says Xue has a 'global PQ U(1)' and an
                axion mass from 'induced anomalies'. It never says the axion is meant to be the QCD
                axion, so no row supports this half.
   fix: Add [R:LIT-XUE2022] to the Xue half and extend the LIT-XUE2022 statement to say that Xue's axion
            is intended as the QCD axion (with page). Otherwise soften to 'Xue identifies the U(1) with
            a Peccei-Quinn symmetry'.

18. line 213, def_misuse; rows compared: none
   quote: the answer repeated the entry as given [Def].
   problem: [Def] is attached to a report of what the author answered. That is process text, not a
                definition.
   fix: Remove the [Def] tag. Process text needs no tag.

19. line 231, untagged; rows compared: none
   quote: The condensate is a composite Higgs doublet: its three Goldstone bosons are eaten by the W and
              Z bosons
   problem: This sentence (lines 231-233) states physics, including the negative claims 'no physical
                pseudo-Goldstone boson and no axion remains', but has no tag in the sentence. The next
                sentence (lines 233-234, 'Compositeness conditions ... fix the mass ... gives small
                neutrino masses') is also untagged.
   fix: Add [R:LIT-AKLR2003] to both sentences.

20. line 234, overclaim; rows compared: none
   quote: and the heavy Majorana mass gives small neutrino masses.
   problem: LIT-AKLR2003 says compositeness conditions and running give the Higgs mass. It says nothing
                about the Majorana mass giving small neutrino masses.
   fix: Either remove the clause or extend the LIT-AKLR2003 row, with a page reference, to cover the
            seesaw neutrino masses.

21. line 245, untagged; rows compared: none
   quote: A heavy vector boson cannot be the whole origin of our four-fermion term.
   problem: A negative physics statement with no tag in its sentence. The support (SP-FERMI,
                SP-VECBOUND) comes only in the later sentences.
   fix: Add [C:SP-FERMI] [C:SP-VECBOUND] to this sentence.

22. line 257, untagged; rows compared: none
   quote: inaccurate, because all its Goldstone bosons are eaten (AKLR-E2)
   problem: A physics statement about the paper's Goldstone bosons with no claim tag. The item label
                AKLR-E2 is not a ledger claim.
   fix: Add [R:LIT-AKLR2003].

23. line 271, untagged; rows compared: none
   quote: Nothing condenses. The axion of the paper is an elementary field added to the model
   problem: Two physics sentences about the paper, one of them negative, have no tag. The tags come only
                on the neighbouring sentences.
   fix: Add [R:LIT-CJO2022] to both sentences.

24. line 278, overclaim; rows compared: none
   quote: Here the unbroken symmetries D3 and A3 have no anomalies among themselves or with gravity
   problem: MA-ANOM2 gives Tr A3 zeta^2 = 6 and Tr zeta D3 A3 = 2, both nonzero, so A3 has a mixed
                anomaly with the gauged zeta. The sentence calls A3 an 'unbroken symmetry' and draws the
                conclusion of 't Hooft matching without mentioning this. Its scope ('among themselves or
                with gravity') is literally supported, but it leaves out the anomalies the row lists.
   fix: State that A3 has a nonzero zeta^2 anomaly (Tr A3 zeta^2 = 6) and that Tr zeta D3 A3 = 2.
            Restrict the matching statement to the pure A3 x D3 and gravitational anomalies, or explain
            why the mixed traces do not matter.

25. line 286, overclaim; rows compared: none
   quote: charge conjugation shows that it is stable [C:SP-ZSTABLE]
   problem: SP-ZSTABLE shows stability only for parameter set A (C-odd states heavier than the zeugon,
                M_zeta = 0.08276 against 0.3984/0.4656). C-parity alone does not give it. The sentence
                states it in general.
   fix: Write 'charge conjugation, together with the spectrum of set A, shows that it is stable
            [C:SP-ZSTABLE]'.

26. line 289, overclaim; rows compared: none
   quote: hotter than $T_{\rm d}=M_\zeta/54.64=2.813\times10^{11}$ GeV at $m_{\rm ax}=10^{-5}$ eV
   problem: SP-ZRELIC holds for xi_h = 1 (dark and visible temperatures equal) with three zeugon states.
                The sentence leaves out the xi_h = 1 condition.
   fix: Add 'with xi_h = 1' (and, optionally, 'three states') to the condition.

27. line 311, untagged; rows compared: LIT-CGN2022
   quote: The PQ charges are chosen so that the axion does not mix with the Goldstone boson that the Z
              boson eats.
   problem: A negative statement about the cited paper with no tag in its sentence. The tags on lines
                310 and 313 belong to other sentences.
   fix: Append [R:LIT-CGN2022]; that row states this.

28. line 315, untagged; rows compared: MA-AXPAR;CS-FAX
   quote: The physical axion must be orthogonal to the Goldstone boson eaten by a massive gauge boson.
   problem: A general physics statement with no tag.
   fix: Tag it, for example with [C:CS-FAX] or [C:MA-AXPAR], or cite a publication with [R:...].

29. line 317, contradiction; rows compared: LIT-CGN2022
   quote: In both models the scale of the composite sector is an input rather than a prediction (Section
              5.3).
   problem: The sentence has no tag. It also conflicts with lines 331-332, which say the item 'the scale
                of the condensate is an input (CGN-O2)' was refuted as an error. If the condensate scale
                differs from the cutoff, the text does not say so.
   fix: Add a tag for each model's half of the claim (LIT-CGN2022 does not mention the scale being an
            input). Either say how the composite-sector scale relates to the condensate scale, or remove
            the statement that contradicts the refuted item.

30. line 320, untagged; rows compared: LIT-CGN2022;AS-PQQUAL
   quote: Their PQ is protected by a gauge symmetry in five dimensions; nothing protects ours.
   problem: The negative statement 'nothing protects ours' has no computed claim and no tag. The first
                half (theirs) also has no tag.
   fix: Tag the first half [R:LIT-CGN2022]. Tag the second half with a computed claim, or state it as
            [A:AS-PQQUAL].

31. line 321, overclaim; rows compared: AS-PQQUAL
   quote: Gauge and Lorentz invariance allow operators that break PQ at mass dimensions 3 (the bare
              mass), 5 and 6
   problem: AS-PQQUAL counts operators allowed by U(1)_zeta, D3 and Lorentz invariance, and it includes
                the powers of the dimension-6 operator (dimensions 12, 18, ...). The text leaves out D3
                and the higher powers. Line 351 ('ours allows it at dimensions 3, 5 and 6') repeats this
                and reads as an exhaustive list.
   fix: Write 'U(1)_zeta, D3 and Lorentz invariance allow ... at dimensions 3, 5, 6 and the multiples of
            6'. Make the same change on line 351.

32. line 326, untagged; rows compared: AS-PQQUAL;SP-QUALITY
   quote: both now cite AS-PQQUAL and SP-QUALITY
   problem: The physics statement that PQ and A3 are exact at m=0 only if gravity and the UV completion
                add no PQ-violating operators has no tag in the document's format. Bare IDs are not
                tags.
   fix: Add [A:AS-PQQUAL] [C:SP-QUALITY] to the sentence.

33. line 329, overclaim; rows compared: SP-NDA
   quote: The quasi-particles couple to the axion with a strength of about the ratio of their mass to
              the decay constant
   problem: SP-NDA computes only the ratio of the pair amplitude to the decay constant (g_NDA). It says
                nothing about the strength of the axion coupling to the quasi-particles. Also, 4.841
                rounded is reported as 'between 4.0 and 4.8'.
   fix: Tag the identification of this ratio with the coupling (for example [A:...] or a computed
            claim), or say only that the ratio Delta/F lies between 4.04 and 4.84 at set A.

34. line 342, overclaim; rows compared: LIT-CGP2023
   quote: and solves it by a gauge symmetry that allows PQ to be broken only by operators of high
              dimension
   problem: LIT-CGP2023 says 'a symmetry that protects PQ up to operators of very high dimension'. It
                does not say the symmetry is a gauge symmetry. Line 350 ('Their gauge symmetry allows
                PQ...') has no tag and makes the same claim.
   fix: Write 'a symmetry', or extend LIT-CGP2023 to state that it is a gauge symmetry. Tag line 350
            [R:LIT-CGP2023].

35. line 344, untagged; rows compared: SP-NDA
   quote: the decay constant is expected to be the strong scale divided by a coupling $g_{\rm NDA}$
              between 1 and $4\pi$
   problem: This general statement of the NDA expectation has no tag in its sentence. The [C:SP-NDA]
                belongs to the next sentence.
   fix: Add a tag, for example [R:...] for naive dimensional analysis, or [C:SP-NDA], which gives the
            definition f = Lambda_NDA/g_NDA.

36. line 351, untagged; rows compared: LIT-CGP2023
   quote: Their strong scale arises from a confining non-abelian force; ours is the cutoff $\Lambda_{\rm
              UV}$, an input
   problem: Neither physics statement in this clause is tagged. LIT-CGP2023 mentions SU(5) strong
                dynamics but not confinement.
   fix: Tag the first half [R:LIT-CGP2023], with the row extended to cover confinement if needed. Tag
            the second half with the relevant assumption or definition.

37. line 352, overclaim; rows compared: SP-LANDAU
   quote: the zeugon coupling grows with energy until it diverges at $e^4\Lambda_{\rm
              UV}=54.598\,\Lambda_{\rm UV}$
   problem: SP-LANDAU is a one-loop result. The text states the divergence without the 'at one loop'
                qualifier.
   fix: Insert 'at one loop'.

38. line 357, overclaim; rows compared: CS-AXMASS
   quote: $m_{\rm ax}\approx2m_\mho$ whatever the decay constant [C:CS-AXMASS]
   problem: CS-AXMASS gives m_ax/m_mho = 2 sqrt(I_2(Delta^2+m^2)/I_2(Delta^2)) for a constant gap; it
                tends to 2 only as m_mho -> 0. The row has no statement about independence of the decay
                constant, and the text drops the qualifiers 'constant gap' and 'small m_mho'.
   fix: Write 'for a constant gap, m_ax -> 2 m_mho as m_mho -> 0'. Remove 'whatever the decay constant',
            or support it with a computed claim.

39. line 358, def_misuse; rows compared: none
   quote: not for the axion of quantum chromodynamics, whose mass is the ratio of a fixed scale to its
              decay constant [Def]
   problem: The QCD axion mass relation (m_a ~ m_pi f_pi / f_a) is a physical result, not a definition.
                The quark-mass and pion analogy in the same sentence is also physics.
   fix: Replace [Def] with an [R:...] citation to a publication that gives the QCD axion mass.

40. line 398, overclaim; rows compared: LIT-BCPZ1994
   quote: so domain walls form unless inflation removes them [R:LIT-BCPZ1994]
   problem: The LIT-BCPZ1994 row says only that the vacuum has three degenerate minima. Neither
                domain-wall formation nor inflation removing the walls is in the row's statement.
   fix: Add the domain-wall and inflation content from the closing remarks to the LIT-BCPZ1994
            statement, or cut the sentence back to 'the vacuum has three degenerate minima'.

41. line 405, overclaim; rows compared: SP-KIMANOM
   quote: is closed under conjugation and free of the cubic anomalies of SU(N) and SU(3) [C:SP-KIMANOM]
   problem: SP-KIMANOM checked the cubic anomalies only for finite N (Python N = 2 to 10; Wolfram N = 3
                to 10). The sentence states it for general N without saying so.
   fix: Add the scope '(checked for N = 2 to 10)'. Or note that it follows for all N from
            vector-likeness, citing a claim that covers general N.

42. line 412, overclaim; rows compared: LIT-CGP2023
   quote: Composite axions bound by chiral gauge groups came later; the paper of Cox, Gherghetta and
              Paul in entry 6
   problem: LIT-CGP2023 supports only that CGP built a composite axion from an SU(5) chiral gauge
                theory. The general historical claim that such models 'came later' is not in any row.
   fix: Narrow it to 'Composite axions bound by chiral gauge groups have also been built; one is the
            paper of Cox, Gherghetta and Paul [R:LIT-CGP2023]', or cite a source for the history.

43. line 415, overclaim; rows compared: SP-ONEBREAK, LIT-KC2010, LIT-BCPZ1994
   quote: All three are composite axions with no elementary scalar field [R:LIT-KC2010] [R:LIT-BCPZ1994]
              [C:SP-ONEBREAK]
   problem: This negative statement ('no elementary scalar field') needs a computed claim. SP-ONEBREAK
                only says a condensate of a zeta-charged bilinear breaks zeta and PQ together. It does
                not say the model has no elementary scalar. The KC2010 and BCPZ1994 rows also do not
                state that no elementary scalar exists.
   fix: Cite a computed claim that the model has no elementary scalar field. Otherwise say what the rows
            support: each axion is a Goldstone boson of a fermion condensate.

44. line 424, overclaim; rows compared: LIT-KIM1985
   quote: it comes from the running of the coupling (dimensional transmutation) and is not put in by
              hand [R:LIT-KIM1985]
   problem: LIT-KIM1985 rests on the abstract alone. It says only that the new group becomes strong at
                1e8 to 1e12 GeV. Dimensional transmutation and 'not put in by hand' are inferences that
                the row does not state.
   fix: Mark the dimensional-transmutation reading as an inference, or cite a row (for example from
            KC2010) that states it. Otherwise keep only 'the scale at which the axicolour coupling
            becomes strong'.

45. line 427, overclaim; rows compared: SP-LANDAU
   quote: its coupling grows with the energy up to a Landau pole at $e^4\Lambda_{\rm UV}$ in set A
   problem: SP-LANDAU gives the Landau pole only at one loop. The sentence states it with no loop-order
                qualifier.
   fix: Insert 'at one loop': '...grows with the energy and, at one loop, reaches a Landau pole at e^4
            Lambda_UV in set A [C:SP-LANDAU]'.

46. line 429, def_misuse; rows compared: none
   quote: This is a difference of aim, not an error [Def].
   problem: This is an evaluative judgement comparing the two models. It defines nothing, so [Def] is
                the wrong tag.
   fix: Remove [Def] and present the sentence as the authors' comment, or drop the sentence.

47. line 447, overclaim; rows compared: none
   quote: a ratio that the model does not explain [C:DD-MRATIO]
   problem: DD-MRATIO gives only the values of m_mho/Lambda_UV. It does not establish the negative
                statement that the model cannot explain the ratio.
   fix: Cite DD-MRATIO only for the numbers, and tag 'the model does not explain it' as an assumption
            (the bare mass is a free input) or mark it as such.

48. line 462, overclaim; rows compared: none
   quote: so set A pairs only under that assumption
   problem: MC-STAB gives the stability of the paired vacuum against a Dirac mass. 'Pairs only under
                that assumption' can be read as a claim that set A does not pair without AS-NOSAME, and
                that was not computed.
   fix: Reword to: 'so the stability of set A's paired vacuum is established only under that
            assumption'.

49. line 472, def_misuse; rows compared: none
   quote: The normal part is of the same order in the zeugon coupling as the pairing part, because both
              come from the exchange of one zeugon [Def]
   problem: This sentence states a result about the power counting of the two-loop functional, with a
                reason attached, so it is not a definition. No ledger row supports it: CS-CJTSTAT only
                says that the normal-normal part is not included.
   fix: Back it with a computed claim, or mark it as an argument that was not checked (NOT COMPUTED),
            instead of tagging it [Def].

50. line 476, untagged; rows compared: none
   quote: the normal part exceeds the energy difference between the paired and the normal vacuum and
              would put the paired vacuum above
   problem: This is a physics statement (the sign and size of the normal part relative to the
                condensation energy) with no tag. The text says the reviews' estimates are not checks of
                the project, but the sentence itself carries no NOT COMPUTED marker.
   fix: Mark this sentence explicitly as an external estimate that is NOT COMPUTED in the project, or
            drop the quantitative claim.

51. line 481, overclaim; rows compared: none
   quote: at $-5.833\times10^{-5}$ in units of $\Lambda_{\rm UV}^4$, lies below the normal vacuum
   problem: MC-MASSPH compares the paired CJT vacuum (-5.833e-5) only with the pure mass phase
                (-2.89e-12). It says nothing about the normal vacuum and does not give the unit
                Lambda_UV^4.
   fix: Add the comparison with the normal vacuum (V = 0) and the unit to MC-MASSPH or to CS-CJTSTAT, or
            cite a row that already contains them.

52. line 500, overclaim; rows compared: none
   quote: the model has no dynamical origin for its cutoff and that its gauge coupling is not
              asymptotically free [C:SP-LANDAU] [C:SP-TUNE]
   problem: SP-LANDAU supports 'not asymptotically free'. Neither row supports the negative claim 'no
                dynamical origin for its cutoff': SP-TUNE only gives how far the coupling must be tuned
                above its critical value.
   fix: Present 'no dynamical origin for the cutoff' as a statement of how the model is built (an
            assumption or input, for example an [A:] row), or add a computed claim. Cite SP-TUNE only
            for the fine-tuning.

53. line 527, overclaim; rows compared: SP-NDA
   quote: The same ratio is the coupling of the axion to the quasi-particles (Goldberger-Treiman
              relation), and it explains why
   problem: SP-NDA only gives the values of Sigma(0)/F and Delta/F, that they lie between 1 and 4 pi,
                and the closed form. It says nothing about the Goldberger-Treiman relation, the
                axion-quasi-particle coupling, or the Stage 4 annihilation cross-section, so the
                [C:SP-NDA] tag does not support this sentence.
   fix: Cite a ledger row that contains the GT identification and the link to the Section 4.5 estimate,
            or extend SP-NDA to cover them, or mark the sentence as interpretation (NOT COMPUTED).

54. line 545, def_misuse; rows compared: none
   quote: because its four-fermion term is not renormalizable [Def]
   problem: That the four-fermion term is non-renormalizable is a statement of physics (a negative one,
                about its dimension being greater than 4). It is not a definition.
   fix: Replace [Def] with a computed or cited claim (for example the dimension-6 count), or rephrase it
            as the definition of the model's operator content.

55. line 564, overclaim; rows compared: LIT-KIM1985
   quote: scale of the axion is far below the scale of gravity, which was Kim's motivation
              [R:LIT-KIM1985]
   problem: In LIT-KIM1985, Kim's motivation is to explain why the axion scale lies between the
                grand-unification scale and the electroweak scale. The row does not mention the scale of
                gravity.
   fix: Rephrase to match the row: 'why the scale of the axion lies between the scale of grand
            unification and the electroweak scale, which was Kim's motivation'.

56. line 591, overclaim; rows compared: SP-QUALITY;SP-QUALUV
   quote: leaves the axion masses of the dark-matter benchmarks unchanged only if
              $|c|<9.95\times10^{-91}$
   problem: The bounds in SP-QUALITY and SP-QUALUV are stated for psi_i = 1. The text drops this
                qualifier, both here and for the cutoff-suppressed bounds at lines 597-600.
   fix: Add '(psi_i = 1)' to both sets of bounds.

57. line 603, bad_tag; rows compared: AS-PQQUAL;SP-QUALITY
   quote: The dark-matter axion of Stage 4 exists only if PQ is of very high quality
   problem: That the axion needs very high PQ quality is the computed result of SP-QUALITY/SP-QUALUV
                (tiny bounds on |c|). Here it carries only the assumption tag [A:AS-PQQUAL].
   fix: Add [C:SP-QUALITY] [C:SP-QUALUV] to the first clause, and keep [A:AS-PQQUAL] for 'the model
            gives no reason why it should be'.

58. line 605, overclaim; rows compared: LIT-CGN2022;LIT-CGP2023
   quote: a gauged discrete subgroup of PQ, or a larger gauge group whose first PQ-violating
   problem: Neither cited row mentions a gauged discrete subgroup of PQ as a remedy. CGN2022 gives a 5D
                bulk gauge origin, and CGP2023 gives a symmetry that protects PQ up to high-dimension
                operators. 'Gauged discrete subgroup' is not supported by the cited rows.
   fix: Remove the discrete-subgroup remedy, or cite a ledger row (a new cited claim) that supports it.

59. line 611, def_misuse; rows compared: none
   quote: [Def] In the papers of Xue and of Antusch et al., and in the model of Bardeen, Hill and
              Lindner
   problem: The paragraph reports what the cited papers contain, which is a set of cited results and not
                a definition. The [R:] tags are correct, but the [Def] tag is wrong.
   fix: Remove the leading [Def] and keep the [R:LIT-...] tags.

60. line 620, overclaim; rows compared: none
   quote: The condensate that gives the zeugon its mass is the one that produces the axion, and the
              symmetry breaks once, and only once.
   problem: This sentence has no tag. The words "only once" are a negative statement: they say no second
                breaking happens. SP-ONEBREAK supports only that the zeugon-mass condensate also breaks
                PQ. The rows do not exclude a second breaking. MC-STAB excludes it only for set A, and
                the text itself marks the mixed vacuum and the one-chirality vacuum as NOT COMPUTED
                (lines 627-628). Sets R and Z are unstable to a Dirac mass (MC-STAB).
   fix: Tag the first clause [C:SP-ONEBREAK]. Limit "only once" to what was computed, e.g. "in set A,
            under [A:AS-NOSAME], no second breaking by a Dirac mass occurs [C:MC-STAB]", or remove "and
            only once".

61. line 624, overclaim; rows compared: none
   quote: Within the CJT functional of Stage 3, the pure Dirac-mass phase, where it exists (in the
              Feynman gauge; the Landau gauge has none), lies far above
   problem: This sentence does not restrict itself to set A, but MC-MASSPH supports it only for set A.
                For lambda 0.3, the mass phase exists in the Landau gauge (m(0) 0.1435). In both gauges
                it lies below the paired vacua (Feynman V -2.930e-5, below set R and set Z). So "the
                Landau gauge has none" and "lies far above" are false outside set A.
   fix: Add the scope: "In set A, within the CJT functional of Stage 3, ... [C:MC-MASSPH]". Optionally
            add that for lambda 0.3 the mass phase lies below the paired vacua.

62. line 630, def_misuse; rows compared: none
   quote: and have no axion, because its only phase would be eaten [C:MA-BREAK2] [Def]
   problem: The claims that the one-chirality vacuum breaks parity, leaves PQ-2zeta unbroken and has no
                axion are derived results, so [Def] is wrong here. MA-BREAK2 supplies only the charges
                of Delta_LL (zeta 1, PQ 2). It does not state the parity breaking, the count of phases,
                or that the phase is eaten.
   fix: Remove [Def]. Either cite a computed claim for the counting of the unbroken generator and the
            eaten phase, or present it as following from the charges in MA-BREAK2 [C:MA-BREAK2] and mark
            parity breaking and the absence of an axion as NOT COMPUTED.

63. line 654, untagged; rows compared: none
   quote: the list calls the paper a construction of pseudo-Goldstone bosons; all are eaten
   problem: "all are eaten" is a statement of physics about the paper of Antusch et al. and carries no
                tag in this row.
   fix: Add [R:LIT-AKLR2003] after "all are eaten".

64. line 698, untagged; rows compared: AS-PQQUAL
   quote: The bound on the dipole coupling of the zeugon (dimension 5), which breaks PQ and A3.
   problem: States physics (the operator has dimension 5 and changes the PQ and A3 charges) with no tag.
                AS-PQQUAL contains exactly this content.
   fix: Append [A:AS-PQQUAL], or move the physics into a computed claim.

65. line 707, untagged; rows compared: SP-ZRELIC;AS-ZEQ
   quote: suggests that the annihilation may be too weak, and then the zeugons would exceed the observed
              density
   problem: A physics statement from an off-ledger rough estimate, with no tag. Related support exists:
                SP-ZRELIC gives Omega h^2 = 2.69e13 without annihilation at the quasi-particle
                threshold.
   fix: Cite [C:SP-ZRELIC] for the no-annihilation density and mark the annihilation estimate explicitly
            NOT COMPUTED.

66. line 711, untagged; rows compared: none
   quote: whether the four-fermion term that gravity with torsion produces attracts pairs of one species
   problem: Asserts as fact that gravity with torsion produces a four-fermion term. This is a physics
                statement with no tag, and no ledger row supports it.
   fix: Add an [R:] citation (e.g. an Einstein-Cartan reference) or mark the statement as NOT COMPUTED.

67. line 716, overclaim; rows compared: MC-MASSPH;CS-CJTSTAT
   quote: the paired vacuum lies below the normal vacuum and below the Dirac-mass phase hold within
              $V_{\rm CJT}$ only
   problem: The claim has no scope. MC-MASSPH supports 'paired below the mass phase' only for set A
                (Feynman gauge; in Landau gauge there is no mass phase). At lambda 0.3 the mass phase
                lies BELOW the paired vacua (Feynman -2.930e-5 vs set R -3.852e-6; Landau -1.603e-6
                below the paired vacua). Line 747 correctly says 'of set A'.
   fix: Write 'the paired vacuum of set A lies below ...'.

68. line 720, untagged; rows compared: none
   quote: A rough calculation made during the comparison, which is not a check of the project, found it
              higher.
   problem: States a physics result (the one-chirality vacuum lies higher) with no tag and no ledger
                row.
   fix: Mark it NOT COMPUTED, or drop the result and leave only the open question.

69. line 727, overclaim; rows compared: SP-ZSTABLE
   quote: an exact charge conjugation of the dark sector makes the zeugon stable [C:SP-ZSTABLE]
   problem: SP-ZSTABLE shows stability only for set A, where every other C-odd state is heavier (0.08276
                vs 0.3984/0.4656). It also relies on AS-DERIV for the amplitude mode. The sentence
                states it for the general case.
   fix: Add 'in set A' (and the assumption AS-DERIV), e.g. 'makes the zeugon of set A stable'.

70. line 728, overclaim; rows compared: SP-CPARITY
   quote: it also excludes a kinetic mixing of the zeugon with the hypercharge gauge field
              [C:SP-CPARITY] [Def]
   problem: This is a negative statement and needs a computed claim. SP-CPARITY only shows that the
                model Lagrangian is C-invariant when the zeugon is C-odd. It says nothing about the
                hypercharge field or about excluding kinetic mixing.
   fix: Add a computed claim covering the exclusion of Z-B kinetic mixing under C, or reword to what
            SP-CPARITY states.

71. line 728, def_misuse; rows compared: SP-CPARITY
   quote: excludes a kinetic mixing of the zeugon with the hypercharge gauge field [C:SP-CPARITY] [Def]
   problem: [Def] is attached to a derived result (C-oddness excludes kinetic mixing). This is not a
                definition.
   fix: Remove [Def]. If needed, keep [Def] only on a separate clause that defines the C transformation
            of the SM fields.

72. line 741, overclaim; rows compared: SP-NDA
   quote: the coupling of naive dimensional analysis is 4.0 to 4.8 at set A: a strongly coupled
              composite axion
   problem: SP-NDA says only that the values (4.037-4.841) lie between 1 and 4 pi. The label 'strongly
                coupled' is not in the row, and the values are well below the NDA strong-coupling limit
                4 pi.
   fix: Write 'between 1 and 4 pi' as in the row, or add a claim that supports 'strongly coupled'.

73. line 742, overclaim; rows compared: SP-LANDAU
   quote: the zeugon coupling has a Landau pole at 54.6 times the cutoff
   problem: SP-LANDAU gives this at one loop, starting from the set-A value alpha_zeta = 3 pi/40. The
                row drops both qualifiers.
   fix: Write 'at one loop, from set A, the zeugon coupling has a Landau pole at 54.6 times the cutoff'.

74. line 744, overclaim; rows compared: SP-ZSTABLE
   quote: the zeugon is stable; a stable zeugon tightens the thermal history
   problem: The table states stability without conditions. SP-ZSTABLE requires exact C and is shown for
                set A. Line 726-729 itself makes stability depend on an exact C whose quality is an open
                question. As written, the table row conflicts with item 16.
   fix: Write 'if charge conjugation is exact, the zeugon of set A is stable; ...'.

75. line 757, def_misuse; rows compared: none
   quote: abelian gauge theories with charged fermions do not have it [Def]
   problem: The clause saying abelian theories with charged fermions are not asymptotically free is a
                physics result, and a negative one. It is tagged only [Def], but a negative statement
                needs a computed claim, or at least a cited one.
   fix: Keep [Def] on the first clause (the decrease of a gauge coupling at high energies). Either drop
            the second clause or give it its own tag: a computed claim on the sign of the one-loop
            coefficient b, or a cited claim.

76. line 778, def_misuse; rows compared: none
   quote: its coefficient is the sum of the charges of the left-handed Weyl fields, and it makes the
              divergence
   problem: The entry says the coefficient equals the sum of the left-handed U(1) charges and that the
                divergence is proportional to the Pontryagin density. Both are results of the anomaly
                calculation, not definitions, yet the entry carries only [Def].
   fix: Keep [Def] for 'the anomaly of a U(1) current with two gravitons'. Give the formula for the
            coefficient and the statement about the divergence a [R:...] tag (for example a
            gravitational-anomaly reference) or a [C:...] tag.
```

# 3. How each finding was resolved

Every finding was checked by the writer of the document against the audited text, the ledger and, where a cited paper
was concerned, the text of the paper. A finding is *confirmed* if the problem is real as stated, *confirmed in part* if
the problem is real but its description is partly wrong, and *refuted* if there is no problem. Of the 76 findings, 65
were confirmed and 11 confirmed in part; none was refuted. Every one led to a change of the document, of the ledger, or
of both. The claims gate of the project passes on the corrected document and ledger: 208 ledger entries, 547 checks
that pass, no problem.

**The changes of the ledger.** Four entries were extended and one was added; none of their status changed.

* AS-NOSM (assumed): the clause that the dark spinor is not a neutrino of the Standard Model and is not related to the
  neutrinos, which the task requires and which the model document already states under this assumption (finding 4).
* LIT-XUE2022 (cited): from the abstract and Section 7 of Xue's paper, that the axion is meant to be the axion of
  quantum chromodynamics, that the four-fermion operators induce its couplings to the quarks and so its anomaly with
  the gluons, and that its mass comes from that anomaly and from the explicit breaking of the symmetry by the Majorana
  masses of the two other sterile neutrinos, which Xue compares with the contribution of the quark masses to the pion
  mass (findings 13, 17, 39).
* LIT-CGP2023 (cited): from Sections I and II and Appendix C of the paper of Cox, Gherghetta and Paul, that their SU(5)
  gauge theory is assumed to confine without bilinear condensates, that it generates the scale of PQ by dimensional
  transmutation, that their decay constant is the mass scale of the bound states divided by a coupling between 1 and
  $4\pi$, that the axion mass is the standard one, inversely proportional to the decay constant, and that their gauge
  symmetry and Lorentz symmetry allow operators that break PQ only from mass dimension 9 (findings 34, 35, 36, 39).
* LIT-BCPZ1994 (cited): from the closing remarks of the paper of Babu, Choi, Pati and Zhang, that its three degenerate
  vacua are disconnected and give domain walls that inflation would have to remove (finding 40).
* LIT-DS1972 (cited, new): R. Delbourgo and A. Salam, "The gravitational correction to PCAC", Phys. Lett. B 40, 381
  (1972), from its abstract: the fermion loop with two gravitons adds to the divergence of the axial current of a Dirac
  fermion a term proportional to the gravitational Pontryagin density (finding 76). The full text was not read.

**The findings one by one.**

| finding | line | verdict | what was done |
|:--|:--|:--|:--|
| 1 | 23 | confirmed | The parenthesis now says what the functional keeps and what it omits, with [C:CS-CJTSTAT]. |
| 2 | 24 | confirmed | Now: for set A the zeugon is stable if charge conjugation is exact, with [C:SP-ZSTABLE] and [A:AS-DERIV]. |
| 3 | 28 | confirmed | Limited to set A, and the phase named as the row names it (only the first species has a Dirac mass); added that for the doubled zeugon coupling of the sets R and Z the mass phase lies below the paired vacua [C:MC-MASSPH]; the sets R and Z are now defined in Section 2. |
| 4 | 61 | confirmed | The ledger entry AS-NOSM was extended with the clause on the neutrinos, which the task requires and which the model document already states under this assumption. |
| 5 | 93 | confirmed | Now: the bare mass breaks PQ and A3 explicitly, so that only D3 is exact when the bare mass is not zero [C:MA-BREAK2]. |
| 6 | 97 | confirmed in part | The tag was missing, but the name is supported: the project defines the decay constant by the formula of Pagels and Stokar with one internal state (cited claim LIT-PAGELS, computed claim CS-PS, the definition in the model document), and the program of the condensation stage computes it with that formula. The sentence now says so, with [R:LIT-PAGELS] and [Def]. |
| 7 | 99 | confirmed | Now: for the CJT amplitude of set A, to leading order in the bare mass. |
| 8 | 99 | confirmed | Now: the ratio of the axion mass to the bare mass tends to 2 as the bare mass tends to zero, for a constant pair amplitude. |
| 9 | 103 | confirmed | Limited to set A, with the assumption [A:AS-DERIV]. |
| 10 | 107 | confirmed | Now: the density fixes the cutoff through the ratio of the decay constant to the cutoff of set A. |
| 11 | 110 | confirmed | Now: the bare mass is a parameter of the Lagrangian, so the ratio is an input of the model, not a prediction [Def]. |
| 12 | 116 | confirmed | [Def] removed from the process text. |
| 13 | 175 | confirmed in part | The text agreed with the paper better than the ledger entry did: Section 7 of Xue's paper obtains the coupling to the gluons from the four-fermion operators and adds the explicit breaking by the Majorana masses of the other sterile neutrinos. The entry LIT-XUE2022 was extended from the paper and the sentence rewritten to match it. |
| 14 | 178 | confirmed | 'Near its critical coupling' removed. The sentence also said that a four-fermion interaction forms our condensate, while here the contact term alone does not condense; it now names the attraction of the model, the contact term together with the exchange of the zeugon [C:CS-MEDIATE]. |
| 15 | 179 | confirmed | The two units of charge are now said of the condensate of the model only [C:MA-BREAK2]. |
| 16 | 187 | confirmed in part | As finding 6: the tags [R:LIT-PAGELS] and [C:CS-PS] were added. |
| 17 | 188 | confirmed | The abstract and Section 7 of Xue's paper say that its axion solves the strong CP problem as an axion of quantum chromodynamics; the entry LIT-XUE2022 was extended and the tag added. |
| 18 | 213 | confirmed | [Def] removed. |
| 19 | 231 | confirmed | [R:LIT-AKLR2003] added to both sentences. |
| 20 | 234 | confirmed | The clause on neutrino masses was removed; the comparison does not need it. |
| 21 | 245 | confirmed | [C:SP-FERMI] and [C:SP-VECBOUND] added. |
| 22 | 257 | confirmed | [R:LIT-AKLR2003] added. |
| 23 | 271 | confirmed | The two sentences were joined and tagged [R:LIT-CJO2022]. |
| 24 | 278 | confirmed in part | The statement was correct as worded but left out that A3 has an anomaly with two zeugons and that the mixed trace of the zeugon charge, D3 and A3 is 2; the text now states both [C:MA-ANOM2] and says that how the paired vacuum reproduces them is NOT COMPUTED. The summary table of Section 10 was corrected in the same way. |
| 25 | 286 | confirmed | Now: charge conjugation, together with the spectrum of set A, shows that the zeugon of set A is stable, with [A:AS-DERIV]. |
| 26 | 289 | confirmed | Added: a dark sector as hot as the visible one, and the three spin states of the zeugon. |
| 27 | 311 | confirmed | [R:LIT-CGN2022] added. |
| 28 | 315 | confirmed | The general sentence was replaced by what each model does, with tags. |
| 29 | 317 | confirmed in part | The sentence had no tag, and its half on Cox, Gherghetta and Nguyen is not in their ledger entry; it was removed. It did not contradict the refuted item CGN-O2, which concerned whether the project had made an error. |
| 30 | 320 | confirmed | Their half tagged [R:LIT-CGN2022]; ours now stated with [C:MA-BREAK2] and [A:AS-PQQUAL]. |
| 31 | 321 | confirmed | D3 added; the dimensions are now a selection ('among them'), with the powers of the operator of dimension 6; the same in Section 4.6. |
| 32 | 326 | confirmed | [A:AS-PQQUAL], [A:AS-NOINST] and [C:SP-QUALITY] added in the format of the document. |
| 33 | 329 | confirmed | The coupling of the quasi-particles to the axion is now an expectation and NOT COMPUTED; the ratio is given as 4.04 to 4.84. |
| 34 | 342 | confirmed in part | The paper does protect PQ by its SU(5) gauge symmetry together with Lorentz symmetry (operators from dimension 9; Section II.C and Appendix C), but the ledger entry did not say so; the entry LIT-CGP2023 was extended from the paper and the sentence gives the dimension. |
| 35 | 344 | confirmed | Now cited to Cox, Gherghetta and Paul, who take the decay constant to be the scale of the bound states divided by a coupling between 1 and 4 pi, and marked as the estimate of naive dimensional analysis [Def]. |
| 36 | 351 | confirmed | The entry LIT-CGP2023 was extended (an SU(5) force assumed to confine; the scale of PQ from dimensional transmutation); our cutoff is tagged as a parameter of the model [Def]. |
| 37 | 352 | confirmed | 'At one loop' added. |
| 38 | 357 | confirmed | Now: for a constant gap the ratio tends to 2 as the bare mass tends to zero, whatever the size of the gap and so of the decay constant; that the limit does not depend on the gap follows from the formula of the entry. |
| 39 | 358 | confirmed | The mass of the axion of quantum chromodynamics is now cited from Eq. (5) of Cox, Gherghetta and Paul; the comparison with the mass of the pion is cited to Xue, who makes it. |
| 40 | 398 | confirmed | The entry LIT-BCPZ1994 was extended from the closing remarks of the paper (disconnected degenerate vacua, domain walls, inflation). |
| 41 | 405 | confirmed | Added: for the values of N checked, 2 to 10; the reason that it holds for every N is shown as a step of reasoning [Def]. |
| 42 | 412 | confirmed | 'Came later' replaced by 'have also been built'. |
| 43 | 415 | confirmed | Now: in all three the axion is a Goldstone boson of condensates of the constituents of the model. The removed phrase was also wrong for the preon model, whose preons are chiral superfields, which contain scalar fields. |
| 44 | 424 | confirmed | Now: Kim's scale is the one at which the coupling becomes strong [R:LIT-KIM1985], in a theory whose fermions have no mass terms [R:LIT-KC2010]; that this is dimensional transmutation is the definition of Appendix A [Def]. |
| 45 | 427 | confirmed | 'At one loop' added. |
| 46 | 429 | confirmed | Now process text: the comparison counts this as a difference of aim, not as an error of the project. |
| 47 | 447 | confirmed | [C:DD-MRATIO] cited for the numbers; that the ratio is an input is a definition of the model [Def]. |
| 48 | 462 | confirmed | Now: the stability of the paired vacuum of set A is established only under that assumption. |
| 49 | 472 | confirmed in part | [Def] covers a step of reasoning shown in the text, but the step was not shown; it is now: both parts come from the same two-loop term with one zeugon propagator, so both carry one factor of the squared coupling. |
| 50 | 476 | confirmed | The two estimates are now marked NOT COMPUTED in the project. |
| 51 | 481 | confirmed | The energy of the paired vacuum is cited to [C:CS-SETA] with its unit, the fourth power of the cutoff; the normal vacuum (zero pair amplitude and zero energy) to [C:CS-CJTSTAT]; the phase is named as in [C:MC-MASSPH]. |
| 52 | 500 | confirmed | Rewritten to what the model document says: the cutoff and the bare mass are inputs [Def]; the gauge coupling grows, at one loop up to a pole, and does not become strong at a scale of its own [C:SP-LANDAU]; a small pair amplitude would need tuning [C:SP-TUNE]. |
| 53 | 527 | confirmed | The Goldberger-Treiman identification was removed; the coupling of the quasi-particles to the axion is an expectation and NOT COMPUTED. |
| 54 | 545 | confirmed in part | The step is now shown: the term has mass dimension 6, so its coupling has mass dimension -2, and such a term is not renormalizable by power counting [Def]. |
| 55 | 564 | confirmed | Kim's motivation is now stated as in the entry: the scale of the axion between the scale of grand unification and the electroweak scale. |
| 56 | 591 | confirmed | Added: initial angle one radian; and, for the bounds suppressed by the cutoff, 'for the same benchmarks'. |
| 57 | 603 | confirmed | [C:SP-QUALITY] and [C:SP-QUALUV] added. |
| 58 | 605 | confirmed | The remedy that no entry supports was removed; the remedies of the two papers are stated as their entries say. |
| 59 | 611 | confirmed | [Def] removed. |
| 60 | 620 | confirmed | Now: the symmetry breaks once [C:SP-ONEBREAK]; 'only once' is limited to what [C:MC-STAB] computes: in set A, under [A:AS-NOSAME], no second breaking by a Dirac mass; the sets R and Z are unstable against it; the other vacua are NOT COMPUTED. |
| 61 | 624 | confirmed | Limited to set A, and the result of [C:MC-MASSPH] at the zeugon coupling 0.3 added. |
| 62 | 630 | confirmed in part | The steps are now shown: parity exchanges the two pair fields; PQ minus twice the zeugon charge has charge 0 on the left-handed pair field [C:MA-BREAK2]; its one phase carries the zeugon charge and is eaten. The conclusion stays a step of reasoning [Def], and the vacuum itself is NOT COMPUTED. |
| 63 | 654 | confirmed | [R:LIT-AKLR2003] added in the table. |
| 64 | 698 | confirmed | [A:AS-PQQUAL] added. |
| 65 | 707 | confirmed | The estimate is marked NOT COMPUTED. [C:SP-ZRELIC] is not cited here, because it concerns the axion scenario, not the quasi-particle scenario of this item. Later, revision 6 of the dark-matter document computed the zeugon relic at tree level; the item now states that result with [C:ZR-QPONLY] and [C:ZR-TWOCOMP], and the assumption AS-ZEQ was removed from the ledger. |
| 66 | 711 | confirmed | [R:LIT-XUE2022] added (Xue's operators are of the Einstein-Cartan type); the same in Section 4.1. |
| 67 | 716 | confirmed | Now: the paired vacuum of set A, and the phase named as in the entry. |
| 68 | 720 | confirmed | The rough calculation is reported as a suggestion, and the answer is NOT COMPUTED. |
| 69 | 727 | confirmed | Now: the zeugon of set A, with [A:AS-DERIV]. |
| 70 | 728 | confirmed in part | That an exact charge conjugation excludes the kinetic mixing follows from the odd C-parity of the zeugon by a symmetry argument, which the document allows where the text says so; the text now gives the argument and says that the statement rests on it, not on a check. |
| 71 | 728 | confirmed in part | As finding 70. |
| 72 | 741 | confirmed | 'Strongly coupled' removed; now 4.04 to 4.84, between 1 and 4 pi; the same in Section 5.1. |
| 73 | 742 | confirmed | Now: at one loop, from the coupling of set A. |
| 74 | 744 | confirmed | Now: if charge conjugation is exact, the zeugon of set A is stable. |
| 75 | 757 | confirmed | The general clause was replaced by the statement about the zeugon coupling [C:SP-LANDAU]; the same in Section 5.2. |
| 76 | 778 | confirmed | The anomalous term is now cited to Delbourgo and Salam (new entry LIT-DS1972, from the abstract), and the step to the sum of the charges is shown as reasoning [Def]. |

**Further changes made while answering the findings.** The same corrections were carried to the places that the
slices did not show together: Section 2 now defines the benchmark sets R and Z, which the corrected Sections 1 and 7
and the table of Section 10 use; the sentence of Section 4.1 on gravity with torsion and item 9 of Section 9 cite
Xue's paper; Section 5.2 says that $\mathrm U(1)_\zeta$, not every abelian theory, is not asymptotically free; the
sentence of Section 5.3 on the hierarchy carries its tag; the paragraph before the table of Section 8 lost a [Def] on
process text; and three more rows of the summary table of Section 10 (the single breaking, the mass of the axion and
the order of the vacua) were brought into line with the corrected text, besides the four rows that findings 24, 72,
73 and 74 concern.
