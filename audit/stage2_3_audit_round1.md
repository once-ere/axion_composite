---
title: "Independent audit of the Stage 2 and Stage 3 documents, round 1"
subtitle: "The report of a separate reviewer, who was told to read only the two documents and the claims ledger, and how each finding is handled"
date: "2026-12-08"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit by a reviewer who sees only the text and the claims ledger. The
reviewer was a separate agent with no access to the conversation in which the documents were written. It was told
that it may read only three files, `docs/stage2_model.md`, `docs/stage3_condensation.md` and `ledger/claims.csv`, and
nothing else: not to open programs, reports, figures or any other file, not to run programs and not to use the web.
It was asked to re-derive the equations, to test every tag against the ledger, to compare the two documents, to judge
self-containment and pedagogy, and to flag overstatements and any link of the dark spinor to Standard Model
neutrinos. The documents audited are those of commits b4f633e (Stage 2) and a432ba5 (Stage 3).

Only these instructions limited the reviewer: it had the general tools of its environment, a shell among them. The
record of its run shows that it read the three files and no other, printing them with the shell commands `cat` and
`wc` (three commands in all), although it had been told not to run programs, and reading the condensation document
again with the tool that reads a file; and that it wrote no file. Like every agent of its environment, it also received, besides the instructions of the audit, the general
instruction files of that environment: two files of rules for writing program code, and a two-line index of the
notes kept on the project, which names the notes and their subjects but does not contain them.
It ran for about 9 minutes.

*Correction of 2026-12-08.* Until this correction, this record said that the reviewer saw only the two documents and
the claims ledger, and that it had been given read access to exactly three files. Both statements were false: the
three files were all that it was told to read, not all that it could read, and it also received the general
instruction files. The writer had described the reviewer from the instructions that the writer gave it, without checking the record
of its run or what else the environment gives every agent.

# 2. The reviewer's report, verbatim

```
I re-derived the stage 2 and stage 3 equations by hand. Most closed forms, the CJT stationarity,
    the HS gap condition, 2Δ, the Proca mass, the axion-mass formula, the charge sums and the
    anomaly traces are correct. The set A and set R table numbers are also mutually consistent.
    I found four substantive physics errors: two group-theory errors in stage 2, and a missed
    competing channel plus an overclaimed parity selection in both documents. Several tags also
    overreach their ledger statements, and the symbol and angle conventions differ between the
    two documents.

Scope. I read only the three files. I did no numerics beyond hand and calculator arithmetic, ran
    no code and opened no reports.

A. PHYSICS AND MATHEMATICS

Verified correct
- Matrices and pair forms (stage 2 §3). γ²γ⁰ = diag(σ₂, −σ₂), C = diag(E, −E), Sing = diag(−E,
    −E). The block forms of the pair bilinears are right. S = diag((M†)⁻¹, M) leaves both pair
    matrices invariant, since det M = 1.
- Parity and PQ rotation. γ⁰ᵀ Sing γ⁰ = +Sing and γ⁰ᵀ C γ⁰ = −C. UᵀSing U = cos2a Sing − i sin2a
    C.
- Fierz. The Weyl decomposition of J₁·J₂ gives only LL·LL and RR·RR terms in the spin-zero
    pairs, so c_S = c_P and there is no S–P cross term. The structure of the tensor-zero result
    is also consistent.
- Sign of the contact term. Integrating out a heavy zeugon gives +2g²/M² J₁·J₂, so G_4f > 0 is
    "heavy-zeugon-like". In the gap kernel the heavy limit λD̄ → 2α/(πM²) equals κ_eff. So the
    relative normalisation of κ and λ is consistent.
- Anomaly traces. Tr Q³ = Tr Q = 0. |Tr PQ| = 4 and |Tr PQ Q²| = 10.
- ρ_ζ example. 116/101 is correct.
- Loop integrals (stage 3 §2). Ĩ, Ĩ₂, Loop, dμ, Loop′ = 4I and I′ = −I₂ are correct. The angular
    average D̄ is correct, and its M = 0 limit is 1/max.
- Critical couplings. G_c = 4π²/Λ², so κ_c = 1.
- CJT functional (§3). The functional derivative is exactly 8(k²−Σ²)/(k²+Σ²)²·[Σ − 𝒦s]. The
    value at the stationary point and its positivity are also correct.
- Critical lines. The CJT line ¼(1+√(1−4λ))² is the known gauged-NJL result. The constant-gap
    average is ⟨⟨D̄⟩⟩ → 2, giving κ_c = 1 − 2λ. The constant-gap line lies above the CJT line by
    (1−u)²/4 with u = √(1−4λ). At λ = 0.15 the two lines give 0.666 and 0.70.
- HS and KS potentials. dV_HS/dΔ is correct. V″ = 16Δ²I₂ and m_σ = 2Δ hold for constant K. The
    KS potential follows from CJT with Σ = Δ. Its derivative factorises as (Ĩ + 2xĨ′)(1 − KĨ),
    and V_KS = V_HS at the root.
- KS unboundedness (CS-KSBOUND). V_KS(0.5) ≈ +8.2e-4 and V_KS(5) ≈ −0.023. V_KS → −ln(Δ²)/(8π²)
    as Δ → ∞, so the potential is indeed unbounded below.
- Naive HS (CS-NAIVEHS). KĨ → 2(1 + 2/(3x)) > 2 at large x and → ∞ as Δ → 0, consistent with the
    claim.
- Field equations (§6.4). The Euler–Lagrange equations are correct, including the sign of the
    current. The unitary-gauge term is −2g²q²Z_Δρ₀²𝒵^ν. M² = 2g²q²Z_Δρ₀² = g²q²F² when Z_Δ = 2I₂
    and F² = 4ρ₀²I₂. m_σ² = V″/(2Z_Δ).
- Axion mass. V_ax″(π/2) = 4B²I₂(A) with B = 2Δm, so m_ax/m = 2√(I₂(Δ²+m²)/I₂(Δ²)). The CJT
    formula 16J/F² reduces to 4 for a constant gap. By concavity of Loop, the minimum of V_ax is
    at θ = π/2.
- Tables. M_ζ² = 2π²λF² holds in all six rows. HS F = 0.04812 at Δ = 0.1992. HS V_min ≈
    −5.54e-5. The set Z scaling 3.58e-3·e^{π/√0.2} = 4.03. The ratio 0.2328/3.58e-3 = 65. "25%"
    and "4%" are correct. α_ζ = 0.236.

Errors
1. ERROR – stage 2 §4 and §6, "UNK = U(1)_{D−2ζ}" and "two-dimensional space spanned by D3 and
    D−2ζ". On the fields, Q_ζ = ½Q_D + (3/2)Q_D3: for ψ₁, ½ + 3/2 = 2; for ψ₂, ½ − 3/2 = −1. So
    D − 2ζ = −3·D3 acting on every field. UNK and U(1)_cust are the same transformation. cg as
    written is not a faithful product of four U(1) factors; one combination acts trivially. MA-
    BREAK is correct linear algebra in the abstract four-dimensional space, but its physical
    conclusion is wrong. The unbroken internal group is U(1)_D3 alone, times the extra axial
    group in the next item. Fix: write the global symmetry as U(1)_{N1} × U(1)_{N2} × U(1)_PQ (×
    U(1)_{A3}), with the gauged generator 2N₁ − N₂. Re-derive the pattern as SL(2,C) × U(1)_cust
    (× U(1)_{A3} when m = 0). Drop UNK or state that it is trivial.
2. ERROR / WARNING – stage 2 §4, an incomplete symmetry group. At m = 0 the Lagrangian is also
    invariant under the species-odd axial rotation A3: ψ₁ → e^{−iaγch}ψ₁, ψ₂ → e^{+iaγch}ψ₂.
    Vector currents and vector-like gauge couplings are invariant under any chiral rotation of
    each species separately. Δ_LL and Δ_RR are neutral under A3, so A3 stays unbroken. Its mixed
    anomaly with ζ is Tr A3 Q² = 6 by my count. Fix: include A3, or explain why it is omitted,
    then update the breaking pattern.
3. ERROR – a competing channel is missed (stage 3 §7, "Which pair condenses"; stage 2 §5).
    Zeugon exchange in the same-species particle–antiparticle channel ψ̄₁ψ₁ (a dynamical Dirac
    mass, breaking chiral symmetry) has charge factor q₁² = 4 instead of |q₁q₂| = 2. Its ladder
    coupling is therefore 2λ. Set A: 2λ = 0.30 > ¼, so the channel is supercritical in Feynman
    gauge. Sets R and Z: 2λ = 0.6 exceeds both ¼ and ⅓, so it is supercritical in both gauges.
    In set Z it is far more supercritical than the pair channel (λ = 0.3). Section 7 compares
    only ψ₁–ψ₂ᶜ pair channels. The ledger even holds MA-FIERZPA (particle–antiparticle Fierz),
    but neither document uses it. Fix: add the ψ̄ᵢψᵢ and ψ̄₁ψ₂ channels to the competition, or
    narrow every "which pair condenses / the scalar is the only unstable channel" statement to
    "among pair channels". Otherwise the conclusion that the S = 0 pair condenses is
    unsupported.
4. ERROR – the scalar versus pseudoscalar selection is misattributed. Stage 3 §7, line ~352,
    says "The pair that condenses has J=0 and even parity [C:CH-COMB]". Stage 2 §5, line ~150,
    and the stage 2 summary say "the Lorentz-scalar pair … only unstable channel". By CH-G5,
    each channel and its γ5 partner have the same critical coupling, and by MA-FIERZSP c_S =
    c_P. So the 0⁺ (Cγ5) and 0⁻ (C) pairs are degenerate in the competition; at m = 0 they are
    related by PQ. The parity is selected only by the mass term (CS-SELS / CS-AXMASS). Fix: say
    that the channel competition selects the J = 0 doublet {Cγ5, C}, and that m_℧ selects 0⁺
    [C:CS-SELS].
5. ERROR – stage 3 §6.1, line ~236, "sets A and R are [reliable superfluids], in all three
    methods". For constant-gap methods, Landau gauge multiplies the zeugon kernel by ¾ (as in
    the stated limits ¼ → ⅓). Set R in Landau gauge: K → κ + 2·(¾λ) = 0.45 + 0.45 = 0.90 < 1, so
    HS and KS would not condense. CJT in Landau gauge: κ_c ≈ ¼(1+√0.1)² ≈ 0.433. That is only
    marginally below 0.45. No ledger claim covers set R in Landau gauge. CH-COMB ranks the
    channels but does not say s_c < 1; CH-GAUGE covers set Z only. Fix: compute set R in Landau
    gauge, or restrict the robustness claim to set A, where 0.9 + 0.225 = 1.125 > 1.
6. ERROR (minor maths) – stage 3 §7, line ~330. "Largest eigenvalue μ_c of λ𝒜_c … so λ_c =
    1/μ_c." If μ_c is the eigenvalue of λ𝒜_c, then λ_c = λ/μ_c. Fix: define μ_c as the
    eigenvalue of 𝒜_c.

Warnings
7. Circular custodial argument – stage 2 §6, "The unbroken custodial group forbids the same-
    species condensates". D3 is unbroken only if v₁₁ = v₂₂ = 0, so the argument assumes its
    conclusion. ψᵢᵀSing ψᵢ is a nonzero Lorentz scalar operator; its absence is dynamical,
    because same-species zeugon exchange (qᵢ² > 0) is repulsive and the contact term couples
    only 1–2. With only one gauge boson, "custodial" (in the Standard Model, a ratio of two
    gauge-boson masses) is a stretch. "The value that the mixed condensate alone would give"
    also misdescribes the denominator, which uses the total norm. Fix: state the dynamical
    reason, and present ρ_ζ = 1 as a consequence, not a protection.
8. "m_ax → 2m_℧" stated generally. Stage 2 §7 and summary, and stage 3 §6.2 item 2, say this
    without qualification. The CJT values are 1.959 (set A) and 1.912 (set R) at leading order
    in m. The limit 2 holds only for a constant gap. Fix: qualify it.
9. HS amplitude mode "exactly 2Δ" (stage 3 §4 Worked example 3; §6.2 item 4). The ledger CS-
    HSAMP says "in the derivative expansion", which rests on Z_Δ = 2I₂ for the modulus, and the
    document itself (§6.3, line ~294) calls that an assumption [A:AS-DERIV]. HS also uses a
    Δ-dependent projected K(Δ). The 2Δ derivation is for constant K, and the K(Δ) dependence is
    exactly what moves KS to 1.96 and 3.05. Explain why the HS entry is 2.000; presumably K is
    frozen at its solution.
10. Feynman gauge as the primary gauge with wave-function factor 1 (AS-LADDER). Landau gauge is
    the one in which A = 1 is consistent at one loop. Set Z relies on Feynman gauge. Fix:
    justify the choice or swap the primary and check gauges.
11. Stage 3 §3, line ~119, "For λ>¼ … a paired solution for every κ≥0 … essential singularity
    [C:CS-SETZ]". CS-SETZ covers only (κ, λ) = (0, 0.3). The general statement is the massless-
    ladder analytic result. Fix: tag it as derived, or narrow it.
12. Stage 2 §4, "cg⋊ncg = SL(2,C)⋊XXX". In A⋊B, A is the normal subgroup. Here T₄ (inside XXX)
    is normal and SL(2,C) is not. Fix: write XXX⋊SL(2,C) or SL(2,C)⋉XXX.
13. Stage 2 summary row "gauge group | cg⋊ncg". Only U(1)_ζ is gauged; this row is the symmetry
    group.
14. PQ charge sign convention (stage 2 Worked example 2, §6, §7). The table uses ψ → e^{−iqα}ψ
    for charge q, so ψ_L (phase e^{+ia}) has PQ charge −1 in that convention. Then Δ_LL has −2,
    Tr PQ = −4 and Tr PQ Q² = −10. The text uses +2, +4, +10. Physics is unaffected, but fix the
    convention.
15. Stage 2 §8, "One species is not enough" [MA-SINGLE]. Requirement (ii), attraction, can be
    met for a single species by a contact term of suitable sign (AS-ATTR is a free choice). The
    statement holds only if attraction must come from gauge exchange. Fix: say so.
16. Stage 2 §1 item 1, "consistent as a quantum field theory". The model has a non-
    renormalisable contact term and a cutoff Λ_UV; it is an effective theory. Fix: say "free of
    gauge anomalies".
17. NOTE. Stage 2 §5: the vector-pair coefficient −½η_μμ has opposite signs for time and space
    components. "Attracts … with half the weight in the spin-one channels" holds only for the
    spatial (physical spin-one) components.

Notes
18. Stage 3 §3: the 8Σ²/(k²+Σ²) term is the Tr(S₀⁻¹S − 1) term, not a "counterterm".
19. Stage 3 §6.1: the CJT ground state is the lowest stationary value, not "the lowest minimum".
20. A charged condensate is not gauge invariant (Elitzur's theorem), and "superfluid" for the
    Higgs phase of a gauged U(1) deserves a sentence for students.

B. CLAIM–LEDGER CONSISTENCY
- WARNING – stage 3 §2, D̄ → 1/max(p²,k²) [C:CH-LIMITS]. CH-LIMITS is about the critical limits
    ¼ and ⅓. This is an exact identity: give the derivation and tag it [Def].
- WARNING – stage 3 §3, "Newton's method … agrees to at most 1.1×10⁻⁷" [C:CS-SETR]. CS-SETR
    contains neither the method nor the number.
- WARNING – stage 3 §7, "leading eigenvalue 1.197 … at most 0.327" [C:CH-COMB]. These numbers
    are not in the ledger statement.
- WARNING – stage 3 §6.4, the CJT formula m_ax² = 16J/F² [C:CS-SETA]. The formula is not a
    ledger claim; CS-SETA only points to report values.
- WARNING – stage 3 §6.3: Z_Δ^HS = 2I₂ is tagged [C:CS-EFT] at line ~281 and [A:AS-DERIV] at
    line ~294. CS-EFT states the Proca mass when Z_Δ = 2I₂, i.e. as a premise. So the same
    statement is tagged both computed and assumed. Fix: tag it [A:AS-DERIV] (with [C:CS-PS] for
    F).
- WARNING – Higgs mass tagged [Def]. Stage 2 §6, "[Def] In the Higgs mechanism … M_ζ² =
    g_ζ²q_Δ²F_PS²", and stage 3 §6.1, "[Def] the Higgs mechanism gives M² = …", are derived
    results. Use [C:CS-EFT].
- WARNING – stage 2 §8, "the exchange attracts because q₁q₂<0 [C:MA-FIERZSP]". The ledger claim
    is about the Fierz coefficients of the contact operator, not about the sign of zeugon
    exchange.
- WARNING – stage 2 §6, "together with the unbroken translations [C:MA-BREAK]". MA-BREAK does
    not mention translations.
- WARNING – the "two languages for negative claims" rule. Stage 2 §6 says θ_L−θ_R is "shifted by
    PQ only" [C:MA-AXPAR]. That statement contains a negative, but MA-AXPAR is Wolfram only.
- WARNING – untagged negative claim, stage 2 §7. "When m_℧ = 0 … the axion is massless at that
    point." Tag it [C:CS-AXMASS].
- WARNING – untagged physics statements: stage 3 §7, "contact … attracts also in the spin-one
    pair channels, with half the weight" (cite MA-FIERZALL); stage 3 §6.2, "When 2m_℧ < M_ζ it
    is the lightest excitation …"; stage 3 §4, "a momentum-dependent gap gains more energy …
    than a constant one"; stage 2 §7, f_ax = F_PS (the decay constant of the parity-odd phase
    equals that of the eaten phase); stage 2 §6, "equal moduli, by parity".
- NOTE – ledger AS-ATTR. Its note says "stage2_model.md, Section 4", but the assumption sits in
    Section 5.
- NOTE – numbers I could not check against the ledger. CS-SETA, CS-SETR and CS-SETZ contain no
    numbers, so I could only check the table values for internal consistency (they pass), not
    against the ledger. This includes Σ(0) = 3.58e-3, 4.03 and "65×".
- NOTE – ledger CH-GAUGE. Its s_c = 0.861 and 1.148 imply numerical λ_c ≈ 0.258 and 0.344, which
    is 3.3% above the exact ¼ and ⅓. This is consistent with the finite IR range but worth one
    sentence.
- NOTE – stage 3 §8 versus §6.1. The recursion accepts a gap only if it is ≥ 0.01, yet set Z's
    CJT gap of 3.6e-3 is called "a superfluid" in §6.1.
- NOTE – stage 3 Figure 7 caption. It says "the two lines of Section 4"; the CJT line is in
    Section 3.

C. INTERNAL CONSISTENCY BETWEEN THE DOCUMENTS
- Agree: q₁ = 2, q₂ = −1, q_Δ = 1; λ = 2α_ζ/π (|q₁q₂| = 2); κ = GΛ²/(4π²); the sign of the
    contact term (L ⊃ +G J₁·J₂); D_μ = ∂ + igq𝒵; M² = 2π²λF²; the I₂ closed form.
- WARNING – two different axion angles. In stage 2, θ_ax = ½(θ_L−θ_R) and the scalar vacuum is
    at θ_ax = 0. In stage 3, θ is the "angle between the pair phase and the mass phase" and the
    scalar vacuum is at θ = π/2. From the BdG blocks I find θ = π/2 + θ_ax (up to sign), with
    the same F normalisation. Fix: state this map in both documents.
- NOTE – symbol mismatches: λ_ζ / λ, κ_4f / κ, F_PS / F / f_ax, Δ_gap / Δ / Σ(0), Q_ζ (undefined
    in stage 2).
- WARNING – "Gap" defined differently. Stage 2 calls it "the off-diagonal self-energy"; stage 3
    calls it "the least energy to create one excitation", which is √(Δ²+m²). The stage 3 tables
    quote Δ.
- NOTE – "Condensate" defined differently. Stage 2 says an operator "that carries a charge";
    stage 3 says "a product of fields".

D. SELF-CONTAINMENT AND PEDAGOGY
- WARNING – stage 2 depends on stage 3 content. It uses CJT, HS, KS, "benchmark set A", "the
    condensation programs", "ladder" and "the formula of Pagels and Stokar" without defining
    them or giving the formula.
- WARNING – external references. Both documents point to ledger/claims.csv, and stage 3 also to
    code paths and "reports" for PASS status. Stage 2 relies on an unseen "task" for cg, ncg,
    XXX and UNK; stage 3 §8 relies on "The task requires".
- NOTE – stage 3 line ~63. "Its limits are discussed in Section 9", but Section 9 only lists
    what is not computed.
- NOTE – stage 2 symbols missing from Appendix B: M31, T₄, Q_ζ, v, θ_L, θ_R, v₁₁/v₂₂/v₁₂, the
    parameters α, β, β₃, a (a also clashes with a_ax), U, M, 𝐠, J^P, S, ψᶜ, 𝒵̃, c_X/c_S/c_P,
    Γ_X. The 𝒵 gauge transformation is never stated.
- NOTE – stage 3 symbols missing from Appendix B: α_eff, a (in D̄), w(k), Δ_s, M_±, V_ax, ρ₀,
    χ(p), 𝒜_c / 𝒜^contact, G_c, ξ (and the propagator form), F_X, Z_Δ^X, V_min, t.
- NOTE – confusing labels. "O(4) spin J" and "parity versus γ5 behaviour" need defining; J is
    also reused for an integral. The S-labelled pair contains γch while Γ = 1 gives the P pair,
    which confuses students. The HS identity line uses an unspecified "|℧₁℧₂|²". "Ground state
    is minimum" for CJT should be "stationary".
- NOTE – "finite-dimensional representations are not unitary". Exclude the trivial
    representation. Groups are not "non-unitary"; representations are.

E. HONESTY
- WARNING – stage 2 §1 item 2, "We show … both attract". The attraction of the contact term is
    assumed [A:AS-ATTR], not shown.
- WARNING – MA-DARK. The mixing sum vanishes by AS-NOSM, so presenting it as a computed result
    adds nothing independent. A tree-level kinetic mixing −(ε/2)F_{μν}𝒵^{μν} is gauge-allowed.
    Its absence is part of the assumption and should be said so.
- WARNING – presentation, not ledger, issues. The HS 2Δ "exactly", Z_Δ^HS presented as computed,
    "scalar leads the competition / only unstable channel", "sets A and R reliable" and "m_ax →
    2m" in general all overstate (see A4, A5, A8, A9, B). None of them is a claim the ledger
    lists as assumed.
- No suggested connection to Standard Model neutrinos. Stage 2 §2 explicitly denies any
    relation, and AS-NOSM is consistently cited. Stage 3 never mentions neutrinos.

VERDICTS
stage2_model.md: The explicit matrix algebra, Fierz structure, anomaly traces, Higgs-mass
    relation and axion-mass formula are correct. The group theory of the symmetry group is
    wrong: Q_ζ = ½Q_D + (3/2)Q_D3 on the fields, so U(1)_{D−2ζ} and U(1)_cust coincide, and the
    breaking pattern double-counts; the A3 axial symmetry is missing; the custodial argument is
    circular; the selection of the 0⁺ pair is wrongly credited to the channel competition, where
    0⁺ and 0⁻ are degenerate (it actually comes from the mass term); and the
    particle–antiparticle (dynamical mass) channel, which has twice the zeugon coupling, is
    never considered. It also leans on stage 3 concepts (CJT, HS, KS, Pagels–Stokar, the
    benchmarks) without defining them, and it uses [Def] for a derived result. Not acceptable
    without revising §4, §6 and the channel claims.

stage3_condensation.md: Technically strong. Every closed form, the CJT stationarity and value,
    both critical lines, the HS and KS potentials, m_σ = 2Δ (for constant K), the field
    equations, the Proca mass and the axion-mass formula check out by hand, and the tables are
    mutually consistent. The main problems: the channel competition omits the same-species
    particle–antiparticle channel (in sets R and Z, and in set A in Feynman gauge, that channel
    is more supercritical than the pair channel); the parity of the condensate is credited to
    CH-COMB instead of CS-SELS; "set R is a reliable superfluid in all three methods" is likely
    false in Landau gauge for HS and KS (K ≈ 0.90 < 1) and is not in the ledger; Z_Δ = 2I₂ and
    "m_σ = 2Δ exactly" are presented as computed although they rest on AS-DERIV and on a frozen
    K; several tags cite ledger entries that do not contain the quoted numbers or statement (CH-
    LIMITS, CS-SETR's 1.1e-7, CH-COMB's 1.197 and 0.327, 16J/F²). Acceptable after those fixes,
    a stated map θ = π/2 + θ_ax to stage 2, and the missing symbols added to Appendix B.

```

# 3. Disposition

Every finding is accepted as stated, except where a program shows otherwise; each is resolved by a program first
and then by a revision of the text. The disposition of each finding is recorded in Section 4 when the revision is
made. The four errors that change physics conclusions are:

1. the symmetry group (findings 1, 2 and 7): the charge of the zeugon is a combination of dark-spinor number and
   relative number on the fields, so the group must be rewritten, the species-odd axial group A3 added, and the
   custodial argument made dynamical;
2. the missed particle-antiparticle channel (finding 3): the dynamical-mass channel of each species must be computed
   and compared with the pair channel, including in the background of the pair condensate;
3. the parity selection (finding 4): the channel competition selects the spin-zero doublet; the mass term selects
   even parity;
4. set R in Landau gauge (finding 5): to be computed.

# 4. Resolution

The revision is revision 2 of both documents. Each item was resolved by a program first where it needed a number,
then by the text. Item numbers refer to Section 3 A, and letters to Sections 3 B to 3 E.

| finding | resolution |
|:--|:--|
| A1 UNK = D-2ζ | corrected group cg = (U(1)ζ × U(1)D3 × U(1)PQ × U(1)A3)/K8 (checks MA13a, three languages); D is not independent; UNK = A3 |
| A2 missing A3 | A3 added, with charges, anomaly traces (Tr A3 ζ² = 6, MA13c) and breaking pattern (MA-BREAK2) |
| A3 missed mass channel | new programs (masschannel, Rust; masschannel_check, Python): normal-vacuum mass channels, stability of every paired vacuum against Dirac masses with coherence factors, energy of the mass phase; set A stable, R and Z unstable (MC-NORMAL, MC-STAB, MC-MASSPH); Stage 3 Section 7.2 |
| A4 scalar vs pseudoscalar | channel competition now selects the J = 0 doublet; the mass term selects 0+ [CS-SELS] |
| A5 set R in Landau gauge | computed (MC-SETR-L): HS and KS do not condense, CJT gap about 5e-3; set R excluded; set A computed in Landau gauge (MC-SETA-L) |
| A6 μ_c definition | μ_c defined as eigenvalue of $\mathcal{A}_c$, λ_c = 1/μ_c |
| A7 circular custodial | dynamical reason stated (same-species zeugon repulsion, contact couples 1-2 only, MA-SAMESP); ρζ = 1 a consequence |
| A8 m_ax → 2m | qualified: constant gap only; CJT 1.959 at leading order (CS-CJTAX, Python finite differences) |
| A9 HS 2Δ | stated for K frozen at the solution and with AS-DERIV; CS-HSAMP statement says so |
| A10 Feynman gauge | both gauges computed throughout; a conclusion is drawn only when it holds in both (AS-LADDER) |
| A11 λ > 1/4 statement | narrowed to the Feynman-gauge ladder, with set Z as the computed instance and the Landau-gauge counterexample |
| A12 semidirect product | written SL(2,C) $\ltimes$ XXX with XXX normal |
| A13 summary row | renamed "symmetry group"; only U(1)ζ is gauged |
| A14 PQ sign | convention ψ → e^{+iaγch}ψ stated; table charges consistent (MA13) |
| A15 one species | MA-SINGLE restated: the requirement is attraction by the gauge exchange |
| A16 consistency | "consistent effective field theory below the cutoff" |
| A17 spin-one weight | stated for the spatial components |
| A18 counterterm | renamed the Tr(S0⁻¹S − 1) term |
| A19 CJT minimum | ground state defined as the lowest stationary point |
| A20 Elitzur | a paragraph in Stage 2 Section 6.3 |
| B D̄ limit | derived in the text and tagged [Def] |
| B 1.1e-7 | new claim CS-XCHECK |
| B CH-COMB numbers | added to the ledger statement |
| B 16J/F² | new claim CS-CJTAX (Python) |
| B Z_Δ tags | tagged [A:AS-DERIV] only |
| B Higgs mass [Def] | tagged [C:CS-EFT] with AS-DERIV |
| B q1q2 < 0 tag | tagged MA-SAMESP |
| B translations | tagged [Def] (a constant condensate does not break translations) |
| B MA-AXPAR negative | the "PQ alone" statement now also cites MA-BREAK2 (three languages) |
| B untagged statements | tagged (MA-FIERZALL, CS-FAX, CS-AXMASS, CS-CJTCRIT); "lightest excitation" rewritten in symbols as [Def] |
| B ledger numbers | CS-SETA, CS-SETR, CS-SETZ, MC-SETA-L, MC-STAB, MC-MASSPH now contain the numbers quoted |
| B CH-GAUGE grid offset | one sentence in Stage 3 Section 7.1 |
| B threshold vs set Z | set Z no longer called a superfluid (gap below 0.01) |
| B Figure 7 caption | corrected (CJT line Section 3, constant-gap line Section 4) |
| C axion angles | map θ = π/2 − θ_ax computed (EF07, CS-ANGLE) and stated in both documents; f_ax = F computed (EF06, CS-FAX) |
| C symbols | short forms resolved in the MASTER registry, Section 5.9 |
| C gap / condensate definitions | Stage 3 distinguishes pair amplitude and gap; definitions aligned |
| D self-containment | file paths and "the task" removed; Stage 2 defines CJT, HS, KS, ladder and the Pagels-Stokar formula itself |
| D missing symbols | Appendix B of both documents extended |
| D labels | O(4) spin, parity, γ5 partner defined; the integral renamed J_Σ; HS identity written out |
| E contact attraction | stated as assumed [A:AS-ATTR] |
| E MA-DARK / kinetic mixing | absence of kinetic mixing stated as assumption AS-NOMIX |
| E overstatements | removed (items A4, A5, A8, A9) |

Round 2 of the audit is run on the revised documents and recorded in a separate file.

