---
title: "Independent audit of the Stage 2, Stage 3 and Stage 4 documents, round 3"
subtitle: "The report of a separate reviewer, who was told to read only the three documents and the claims ledger, and how each finding was resolved"
date: "2026-12-08"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit by a reviewer who sees only the text and the claims ledger.
Round 3 audited revision 3 of the documents `docs/stage2_model.md` (S2), `docs/stage3_condensation.md` (S3) and
`docs/stage4_dmde.md` (S4), as last changed in commit 786a7e3 and unchanged in 5ae986b, together with the claims
ledger `ledger/claims.csv` (105 claims). The reviewer was a separate agent with no access to the conversation in
which the documents were written, and it was told not to read the reports of rounds 1 and 2. As Section 1 of its
report states, it read only those four files, redid the derivations by hand, and opened no program, report, figure,
provenance or earlier audit. It did use small calculator scripts of its own, outside the project, which contain only
formulas printed in S3 and S4; one of them integrates the misalignment equation with a Runge-Kutta method of order
four. That script is the reviewer's private calculator; the project's own programs use the IDA and CVODE solvers.

Only its instructions limited the reviewer: it had the general tools of its environment, a shell among them. Those
instructions told it to read only the four files, not to list directories, not to run programs, not to write or
modify any file, and to use a shell only as a calculator, for example with one-line commands of python3. The record
of its run shows that it read the four files and no other file of the project, searching and printing them with the
shell commands grep, sed, head and wc, as its report says; and that, although it had been told not to write any
file, it wrote seven calculator scripts into a scratch folder outside the project and ran them there. Like every agent of its environment, it also received, besides the instructions of the audit, the general
instruction files of that environment: two files of rules for writing program code, and a two-line index of the
notes kept on the project, which names the notes and their subjects but does not contain them.
It ran for about 69 minutes.

The report follows in Section 2. Its words are unchanged, with three exceptions: the title line ("Round-3 referee report: Stage 2 (model), Stage 3 (condensation), Stage 4 (dark matter and dark energy) and the claims ledger")
was replaced by the heading of Section 2; the absolute paths of the four files on the author's computer were shortened
to paths relative to the repository, and the path of the reviewer's temporary scratch directory was replaced by the
words "[temporary scratch directory]"; and long lines were broken so that they fit the page (a continuation line is
indented by four more spaces). Line numbers in the report refer to the audited files. Section 3 records how each
finding was resolved.

*Correction of 2026-12-08.* Until this correction, the title of this record said that the reviewer saw only the three
documents and the claims ledger, and this section did not say that the reviewer had written its scripts although it
had been told not to write any file. The reviewer also received the general instruction files of its environment.
The writer had described the reviewer from the instructions that the writer gave it, without checking the record
of its run or what else the environment gives every agent.

# 2. The reviewer's report, verbatim

```
## 1 Scope

**Files read.** I read these four files and no others:
- `docs/stage2_model.md` (S2, 595 lines)
- `docs/stage3_condensation.md` (S3, 854 lines)
- `docs/stage4_dmde.md` (S4, 378 lines)
- `ledger/claims.csv` (L, 105 claims)

Line numbers refer to the current files.

**What I did not open or do.**
- I opened no program, report, figure, provenance or audit file, symbol registry, `.tex` or `.pdf`
    file, and no earlier review.
- I listed no directory, used no web access, ran no project program, and wrote or changed no project
    file.
- I used `grep`, `sed`, `head` and `wc` only on the four files. I used them to get line numbers and
    to check automatically that every tag exists in L with the right status.

**How I calculated.** The work was hand derivation, with python3 used as a calculator. Some of it
    went beyond one-line `python3 -c` evaluations, and the editor should know this. I wrote small
    calculator scripts of my own in the session's temporary scratchpad [temporary scratch
    directory], which is outside the project. They contain only formulas printed in S3 and S4:
- quadrature of the projected coupling and of the HS and KS potentials;
- an independent CJT ladder solver: 200 Gauss-Legendre nodes in ln k² on [-40, 0], Picard iteration,
    the Pagels-Stokar F with its derivative term, and the Higgs condition solved self-consistently;
- an RK4 integration of the misalignment equation;
- a power iteration for the Dirac-mass operator.

The editor may judge whether this goes beyond "calculator level".

## 2 What I checked and found correct

### Tags
- All distinct tags exist in L with the matching status (C = computed, A = assumed, R = cited): 44
    in S2, 61 in S3, 42 in S4, including tags written in table cells.
- Only one ledger claim is cited nowhere: MA-BREAK, which MA-BREAK2 and MA-GROUP2 replace. This is
    harmless.

### S2
- **Dirac and pair matrices:**
  - the Clifford relation, and γ^ch = diag(−1,−1,1,1);
  - γ²γ⁰ = diag(σ2, −σ2), so C = diag(E, −E) and Sing = diag(−E, −E);
  - Δ_S = −(Δ_LL + Δ_RR) and Δ_P = Δ_LL − Δ_RR;
  - SL(2,C) invariance, from MᵀEM = det(M)·E;
  - the parity signs of Sing and C;
  - Uᵀ Sing U = cos2a Sing + i sin2a C.
- **Charges:**
  - the charge table, and 2Q_ζ = Q_D + 3Q_D3;
  - the determinant of the charge matrix is −8, and a = b = π acts as the identity;
  - the pair charges are (1, 0, ±2, 0) and the Dirac-mass charges are (0, 0, +2, ±2).
- The heavy-zeugon term +(2g²/M_h²)J1·J2, with the attractive sign.
- c_S = c_P, and the cross-term cancellation of worked example 3.
- **Anomaly traces:**
  - Tr ζ³ = Tr ζ = 0;
  - Tr PQζ² = 10, Tr A3ζ² = 6, Tr D3ζ² = 0, Tr PQ = 4, Tr A3 = Tr D3 = 0;
  - Tr ζ·D3·PQ = 6 and Tr ζ·D3·A3 = 2; the other traces with one ζ vanish;
  - the A3/D3 cubic traces are 0;
  - 3PQ − 5A3 is free of the ζ² anomaly (30 − 30 = 0).
- The MA-SINGLE logic: anomaly freedom alone forces q_L = q_R.
- The charge factors −4, −1, +2 (particle-particle) and +4, +1, −2 (particle-antiparticle), and ρ_ζ
    = 116/101.
- **Zeugon mass:**
  - the Proca derivation M_ζ² = 2g²q²Zρ0² = g²q²F² = 2π²λF²;
  - M_ζ = 1.7207 F = 0.08275 in set A.
- **Axion:**
  - f_ax = F;
  - Δ_S = −2v cos θ_ax and Δ_P = 2iv sin θ_ax;
  - m_ax/m = 2·sqrt(I_2(Δ²+m²)/I_2(Δ²)) from V_ax''(π/2), which tends to 2.

### S3
- **Basics:**
  - the Euclidean γ matrices;
  - the factor 4 versus 3 in γ_μγ_ν D_μν, so the Landau kernel is 3/4 of the Feynman kernel;
  - the closed forms of Ĩ, Ĩ_2 and Loop and their derivatives;
  - the angle average D̄ and its limit at M = 0;
  - G_c = 4π².
- **CJT functional:** the stationarity condition and the stationary value, and the argument that the
    bracket is positive.
- **Critical lines:**
  - κ_c = (1+√(1−4λ))²/4 = 0.66623 at λ = 0.15;
  - ⟨⟨D̄⟩⟩ → 2, which gives 1 − 2λ;
  - the ordering of the two lines: their difference is (1−√(1−4λ))²/4 ≥ 0;
  - the Landau versions, 0.7583 and 0.775.
- **HS and KS potentials:**
  - the HS identity;
  - V_HS'' = 16Δ²I_2 at a root, so m_σ = 2Δ when Z = 2I_2;
  - the factorization of dV_KS/dΔ², and KS = HS at the HS root;
  - the second KS stationary point at Δ = 0.741869;
  - V_KS(0.5) = 8.151e-4 and V_KS(5) = −2.297e-2, and the logarithmic unboundedness.
- **Formulas:**
  - the reduction of the Pagels-Stokar formula for a constant gap;
  - the Higgs relation;
  - the CJT axion-mass formula, which reduces to 2m for a constant gap;
  - E± with two masses, 𝒫, and the linearized responses (MC-COHER);
  - the normalizations ⅛∂_Δ𝒲 and ¼∂_m𝒲.
- **Independent numerics** (my own solver and potentials):

| quantity | document | mine |
|:--|:--|:--|
| CJT set A, Feynman: Σ(0), M_ζ, F, V_min, m_ax/m | 0.2328, 0.08276, 0.04809, −5.833e-5, 1.959 |
    0.23282, 0.082756, 0.048094, −5.8326e-5, 1.9587 |
| CJT set A, Landau: Σ(0), M_ζ, V | 0.1743, 0.06959, −2.309e-5 | 0.17425, 0.06959, −2.3088e-5 |
| HS set A, Feynman: K, V, F, M_ζ | 1.149, −5.545e-5, 0.04813, 0.08282 | 1.14893, −5.545e-5,
    0.048123, 0.082806 |
| HS set A, Landau: K, V | 1.0945, −2.160e-5 | 1.09453, −2.1595e-5 |
| KS set A: V (Feynman, at M_ζ = 0.07967), V (Landau) | −5.661e-5, −2.207e-5 | −5.661e-5 (Δ =
    0.1869), −2.2068e-5 |
| CJT set R: Σ(0), M_ζ, F, V, m_ax/m | 0.1261, 0.06446, 0.02649, −3.852e-6, 1.912 | 0.12615,
    0.064455, 0.026487, −3.8523e-6, 1.9115 |
| HS set R / KS set R: M_ζ, V | 0.04540, −5.401e-7 / 0.03997, −7.889e-7 | 0.045395, −5.400e-7 /
    0.039974, −7.887e-7 |
| CJT set Z: Σ(0); Σ(0)e^{π/√(4λ−1)}; ratio A/Z | 3.58e-3; 4.03; about 65 | 3.591e-3; 4.025; 65 (V =
    −2.59e-12 against −2.56e-12) |
| ε_m, set A, CJT, Feynman | 0.400 | 0.4002 |
| d²V at the KS maximum, K = 0.9 and K = 1.149 | −1.16e-2, −9.59e-3 | −1.1618e-2, −9.589e-3 |

### S4
- **Vacuum energy:**
  - ρ_DE = 2.5185e-11 eV⁴ = (2.2402 meV)⁴;
  - ±Λ⁴/(16π²) per degree of freedom;
  - −6/(16π²) = −3.7995e-2, and the total is −3.8054e-2;
  - the cutoffs 5.072 and 25.64 meV;
  - the overshoot factors 1.80e102 and 3.46e64;
  - the Standard Model coefficient −68/(16π²) = −0.43067, and 6.0e119.
- **Axion potential:** the second-order expansion of the constant-gap V_ax gives 4I_2Δ²m²(1 − cos2ψ)
    = (m_ax²F²/4)(1 − cos2ψ), consistent with S3.
- **Misalignment:**
  - the equation, its Bessel solution, and C = ψ_i²Γ(5/4)²√2/π;
  - the anharmonic factors by RK4: 1.0303, 1.4729, 4.153;
  - the uniform average is about 0.787 by a coarse quadrature (document: 0.7836).
- **Relic density:** with n/s = 2^{3/2}·m·F²·C/s(T_osc) and the plateau values of g*, I reproduce:
  - F = 2.958e16 GeV (T_osc = 8.96 keV);
  - F = 8.933e12 GeV (T_osc = 84.4 GeV);
  - F = 5.02e11 GeV;
  - F = 1.17e16 GeV for ψ_i = 1.5.
- **At m_ax = 1e-5 eV:** Λ = 1.858e14 GeV, m_mho = 5.105e-6 eV and M_ζ = 1.537e13 GeV.
- **Quintessence:** the condition √(6Ω_DE) = 2.027, and the cutoffs 10.40 and 20.79 M_Pl.
- **ΔN_eff:** the coefficient 1.263 is reproduced with g_dark = 18, as are the bound 0.286 and ξ ≤
    0.690.
- **Quasi-particles:**
  - Λ = 6.92e4 GeV and M_ζ = 5.73e3 GeV;
  - the Born parameter 1.134;
  - σ_T/M = 7.78e-15 cm²/g; in the small-R limit σ_T ≈ 4πα_eff²M²/M_ζ⁴;
  - F = 3.33e3 GeV;
  - ⟨σv⟩ = 9.2e-26 cm³/s at M = 9.405 TeV.
- **Amplitude-mode width:** Γ/m_σ = 0.6816.

### Across the documents
- The couplings, charges and set-A values are the same in S2, S3 and S4.
- The definitions θ_ax = (θ_L − θ_R)/2 ("axion phase") and θ = π/2 − θ_ax ("shifted variable") are
    used identically in all three.
- No document relates the dark spinor to any Standard Model neutrino: S2 l.49–53, S3 l.11 and S4
    l.16–17 exclude it explicitly. N_eff appears in S4 only as a unit.

## 3 Findings

S2, S3, S4 = documents; L = ledger.

### A Derivations and numbers

**A1 ERROR. S4 l.189.**
- **Problem.** The text says the bare mass is "about twenty orders of magnitude below the cutoff".
    With l.186–187, m_mho/Λ = 5.11e-6 eV / 1.857e23 eV = 2.75e-29, which is 28.6 orders. Over the
    computed range of axion masses the gap is 22.3 orders (at 1 eV) to 46.8 orders (at 2e-20 eV).
- **Fix.** Write "about 29 orders (22 to 47 over the computed range)".

**A2 ERROR. S4 l.249–250, with consequences at l.27, 251–253, 265, 293; L DD-NEFF ("g_dark = 18").**
- **Problem.** The document counts n_F = 8 and n_B = 2 (l.101–102). The effective number of entropy
    degrees of freedom of the hot dark sector is then:
  - above the condensation: 2 + (7/8)·8 = 9;
  - in the condensed phase with every species relativistic: 7 + 3 + 1 + 1 = 12.

  No reading of S4 gives 18. The coefficient 1.263 is exactly ΔN_eff = (4/7)[g_d·10.75/106.75]^{4/3}
      ξ⁴ with g_d = 18. With the document's own count:
  - g_d = 9 gives 0.501 ξ⁴, so ξ ≤ 0.869;
  - g_d = 12 gives 0.736 ξ⁴, so ξ ≤ 0.790.
- **Fix.** State the count and the formula, including the g*s values, and recompute DD-NEFF. ξ = 1
    stays excluded at the hot epoch (0.50 or 0.74 > 0.286), but the bound changes. See also A3.

**A3 ERROR. S4 l.230–236 against l.243 and l.249–253 (and l.265, 293; L AS-DARKT).**
- **The inconsistency.** The text writes T_d = ξT and uses dY/dx = −s⟨σv⟩/(xH)(Y² − Y_eq²) with x =
    M/T_d. That form needs T_d ∝ 1/a, that is, a constant ξ. But AS-DARKT conserves the two
    entropies separately, and then ξ cannot stay constant. Two epochs matter:
  - The ΔN_eff formula defines ξ when all the dark degrees of freedom are relativistic and the
      Standard Model has g*s = 106.75.
  - At quasi-particle freeze-out (x_f ≈ 20–25), M_ζ/T_d ≈ 0.42·x_f ≈ 10 and m_σ ≈ 2M, so only the
      axion is relativistic and g_d ≈ 1. The Standard Model still has 106.75 at T ≈ 1 TeV.

  Between these epochs T_d/T grows by (g_hot/g_fo)^{1/3} ≈ 2.1 (for 9), 2.3 (for 12) or 2.6 (for
      18).
- **Consequences.**
  - If the ξ of l.243 is the freeze-out ratio, which is what the equation as written uses, then
      ΔN_eff ≈ 0.027 ξ_fo⁴, because all the dark entropy ends in the axion. The bound becomes ξ_fo ≲
      1.8. ξ = 1 (M = 9.4 TeV) is then allowed, and "a dark sector as hot as the Standard Model is
      excluded" and "viable for ξ ≤ 0.690" do not apply to these masses.
  - If ξ is instead the hot-epoch ratio, the masses of l.243 must be recomputed with T_d at
      freeze-out ≈ (2–2.6)·ξT. Since Ω ∝ ξ_fo·x_f, the masses become smaller.
  - Either way the stated viability window is not supported.
- **Fix.** Define ξ at a stated epoch. Evolve T_d(T) through g_d,s(T_d)T_d³/(g*s(T)T³) = const,
    which changes dx/dt in the Boltzmann equation. Quote the ΔN_eff bound in the same ξ.

**A4 WARNING. S4 l.233–236 and l.243; L DD-QP. The relic multiplicity is not stated.**
- **Problem.** ⟨σv⟩ = πα_eff²/M² = 8.15e-18 (GeV/M)² cm³/s, which is 9.2e-26 cm³/s at M = 9.405 TeV.
    That is 4.2 times the calibration value 2.2e-26 for one two-state species (l.239–240).
  - Read literally ("a non-relativistic particle with two spin states"), the result would need M ≈
      19 TeV at ξ = 1.
  - My semi-analytic freeze-out gives Ωh² ≈ 0.029 per two-state species at 9.405 TeV, and ≈ 0.116
      when summed over four. So the quoted masses correspond to summing over all 8 fermionic degrees
      of freedom.
- **Fix.** State which quasi-particles annihilate with which, the g used in Y_eq, and the summation.
    For relics whose particle differs from the antiparticle, the equation for the total yield
    carries a factor 1/2.

**A5 NOTE. S3 l.614–616.**
- **Problem.** "Both failures come from the large zeugon coupling: the mass channel … grows like 2λ"
    explains only the Dirac-mass failure. In the Landau gauge set R fails because κ = 0.45 lies
    below the Landau constant-gap line 1 − 1.5λ = 0.55, while it lies above the Feynman line 0.40.
    The distance between the two lines, λ/2, grows with λ.
- **Fix.** Say so.

**A6 WARNING. S3 l.124–125: "the Higgs mass of the zeugon … do[es] not depend on the gauge".**
- **Problem.** The statement is untagged. The relation M² = 2π²λF² holds in both gauges, but the
    computed values do not agree: CJT 0.08276 in Feynman against 0.06959 in Landau, HS 0.08282
    against 0.06939. The difference comes from F and is a truncation effect.
- **Fix.** "The Higgs relation holds in both gauges; the value of M_ζ inherits the gauge dependence
    of F in the ladder."

**A7 NOTE. S3 l.278–280; L CS-KSMAX.**
- **Problem.** The second stationary point of KS is at Δ = 0.74187 for every K, but it is a maximum
    only when K < 1/Ĩ(0.74187²) = 2.326. This does not matter for the K ≤ 1.15 used.
- **Fix.** Restrict "is a maximum" accordingly.

**A8 NOTE. S2 l.307–310 and l.471.**
- **Problem.** The map U(1)_A3 × U(1)_D3 → cg is not injective: A3(π) = D3(π) = (−1)^F on all four
    Weyl fields. I checked that there is no further discrete unbroken element; for example
    ζ(π)PQ(π/2) = A3(π/2). The unbroken group is therefore (U(1)_A3 × U(1)_D3)/Z_2, which is still a
    2-torus.
- **Fix.** Say so.

**A9 NOTE. S2 l.403–404, S3 l.451.**
- **Problem.** The finite-m factor sqrt(I_2(Δ²+m²)/I_2(Δ²)) comes from evaluating F at m = 0. If the
    Pagels-Stokar constant of the massive quasi-particles, 4Δ²I_2(Δ²+m²), were used instead, m_ax =
    2m would follow exactly. The O(m²) correction is therefore a matter of convention.
- **Fix.** State which F is meant, or quote only the limit.

**A10 NOTE. S3 l.182–183.**
- **Problem.** The prefactor 8(k²−Σ²)/(k²+Σ²)² vanishes where k² = Σ(k)², so "stationary exactly on
    the gap equation" needs continuity at that point.
- **Fix.** Add one clause.

**A11 NOTE. S3 l.295–304 and the table at l.315.**
- **Problem.** The KS self-consistency procedure is not stated, and it matters at the 4 % level.
    Minimizing V_KS at fixed M_ζ and then iterating reproduces Δ = 0.1869, V = −5.661e-5. Minimizing
    V_KS(Δ, M_ζ(Δ)) with the Higgs relation inserted gives Δ ≈ 0.18, V ≈ −5.667e-5.
- **Fix.** State the procedure.

**A12 NOTE. S4 l.173–179.**
- **Problem.** T_osc = 84.4 GeV is reproduced only with g* = 106.75. At 84 GeV the top quark, and
    partly W, Z and H, are non-relativistic. The effect on F is about 1 % (F ∝ g*^{1/8}).
- **Fix.** State where the steps of g* are placed.

**A13 NOTE. Small numerical statements.**
- S4 l.250–251: 0.286 = 2.99 + 2·0.17 − 3.044, that is, two standard deviations above the *measured*
    value. It is not "two standard deviations above the Standard Model value".
- S4 l.109: "one part in seven hundred" should be 1/651 (1.54e-3, as l.127 says).
- S4 l.88–91: Ω_r, which enters Ω_DE = 0.68491, is not given; the implied value is Ω_r h² ≈ 4.1e-5.
- S3 l.488–493: "reproduces 1/4 and 1/3" [C:CH-LIMITS] sits next to "about three per cent above" on
    the grid. State how the reproduction is established (extrapolation, tolerance).

### B Claim-ledger consistency

**B1 ERROR. S2 l.256: "Same-species pairs are excluded by an argument (Section 6.4), not by a
    computation."**
- **Problem.** This sentence is stale. Section 6.4 (l.358–362) now rests on the computed claim
    CH-SAMESP, and the ledger note of CH-SAMESP says it replaces the sign argument of revision 2.
- **Fix.** Replace the sentence with "excluded in set A by the computation of Section 6.4
    [C:CH-SAMESP]".

**B2 NOTE. S2 l.256–257, S3 l.382–384 and l.489–490.**
- **Problem.** The degeneracy of each channel with its γ5 partner is tagged CH-G5, which is Rust
    only (S3 l.652–653 says so). The equality is a symmetry statement. The axial rotation of one
    species, (PQ + A3)/2, commutes with the massless vector ladder kernel (zeugon and contact) and
    maps each channel onto its γ5 partner. S2's pointer to worked example 3 covers only the contact
    term.
- **Fix.** Give this argument with [Def], and call CH-G5 a one-language numerical confirmation.

**B3 WARNING. S4 l.38–47: the document's own two-language rule is not met.**
- **Problem.**
  1. The rule has no clause for absence statements that rest on an argument, unlike S2 l.36–38 and
      S3 l.48–50. Yet l.78 states that the lightest quasi-particle is stable with [Def].
  2. l.187–189, "kinematically stable against decay into zeugons", rests on DD-ZEUGHEAVY, which is
      Rust only.
  3. l.45–47 says Python "checks every result that needs no differential equation". DD-ZEUGHEAVY has
      no Python check. DD-ZP1, DD-VACSM and DD-OVERSHOOT (used at l.101, 117–122, 187) exist only in
      Python. The "does not change the sign" at l.120–121 is Python only.
  4. There is no list of results checked in one language only, as S3 l.650–658 has.
- **Fix.** Add the exception clause. Give the trivial inequality m_ax < 2M_ζ a [Def] or a second
    language. Correct l.45–47. Add the list.

**B4 NOTE. S2 l.243–249; S3 l.32–35 and l.624.**
- **Problem.**
  - The window's stability and energy-ordering requirements at eleven points are checked in Rust
      only (MC-WINDOW).
  - S2 also cites MC-WINDOW alone for the excluded point (0.8, 0.10), although MC-WINDOWX (Rust and
      Python) exists and S3 l.623 cites it.
  - S2 lists none of its single-language claims: MA-EXPLICIT (Python); MA-AXPAR, CS-EFT, CS-FAX,
      CS-ANGLE, CS-PS (Wolfram); CH-G5, MC-WINDOW (Rust); CS-CJTAX (Python).
- **Fix.** Cite MC-WINDOWX and add the list.

**B5 NOTE. S2 l.162–164 and l.181–182.**
- **Problem.** The charges of the mass term (0, 0, +2, ±2) and the breaking of PQ by the mass are
    attributed to MA-BREAK2, but L's statement records only the condensate charges and "the Dirac
    mass also breaks A3". The charges are correct; I checked them by hand.
- **Fix.** Tag [Def] (it is arithmetic from the table) or extend L.

**B6 NOTE. S3 l.236–237 and the caption at l.630.**
- **Problem.** The Landau constant-gap line 1 − 1.5λ is in no ledger claim; CS-CONSTCRIT has only 1
    − 2λ. Its CJT counterpart (1+√(1−3λ))²/4 is not stated.
- **Fix.** Tag [Def] (MC-LANDAU together with CS-CONSTCRIT) or add it to L.

**B7 NOTE. S3 l.96–98.**
- **Problem.** "The only one of the three sets that survives [C:MC-WINDOW]" — the MC-WINDOW grid
    contains neither R nor Z.
- **Fix.** Cite MC-STAB, MC-SETR-L and CS-SETZ, as l.341 and l.347 do.

**B8 NOTE. S3 l.219–220.**
- **Problem.** The positive coefficient of Φ†Φ is computed (MA-FIERZSP, c_S = 1). The assumption is
    only G_4f > 0.
- **Fix.** Tag [C:MA-FIERZSP] together with [A:AS-ATTR].

**B9 NOTE. S2 l.358–362; S3 l.21–23, 542–550, 639.**
- **Problem.** CH-SAMESP is a test in the normal vacuum (L says "normal vacuum"). The text says "in
    set A no pair of one species forms". The stability of the *paired* vacuum against same-species
    pairs, the analogue of MC-STAB, is not computed.
- **Fix.** Add "in the normal vacuum", or compute it.

**B10 NOTE. Literature results without an R tag or reference.**
- The general Pagels-Stokar formula (S2 l.229–233, S3 l.304–305).
- The ladder limits 1/4 and 1/3, and Miransky scaling (S3 l.191–195, 488–489, 707–708).
- 't Hooft anomaly matching, tagged [Def] (S2 l.416–417).
- The absence of instantons of an abelian field in flat space (S2 l.426).
- "The standard first approximation" (S3 l.111–112).
- "Corrections beyond the ladder would reduce the gauge dependence", an untested prediction (S3
    l.672–673).
- The contraction of a universe with negative vacuum energy, anti-de Sitter (S4 l.110–111).

**B11 NOTE. Mismatches between the ledger and the text.**
- CS-EFT in L states M² = g²q²F² "when Zd = 2I_2". S2 l.339–345 and S3 l.442–445 rightly claim more
    generality, since only Zρ0² enters. Align L with the text.
- CH-GAUGE uses s_c; the text uses r_c (S3 l.196, 346, 482, 849).
- L lists m_ax/m = 1.959 under CS-SETA (Rust and Python), while CS-CJTAX and S3 l.655 say Python
    only. One of the two is inaccurate.

**B12 NOTE. S3 l.106–107.**
- **Problem.** "Set R … given in the Feynman gauge only" contradicts l.338–339, 583, 614–615 and
    670, which give results for set R in the Landau gauge (MC-SETR-L, MC-STAB).
- **Fix.** Write "the derived quantities of set R …".

**B13 WARNING. Untagged statements of physics, against the rule of every document.**
- S2 l.16–17 (overview item 2; the other items are tagged).
- S3 l.19–23 (overview item 2). It includes the negative claim "none of them is unstable except the
    Dirac-mass channel".
- S3 l.152–153, an untagged negative. Tag it CS-HSGC, CS-CJTCRIT or CS-NOZEUGON.
- S4 l.110–111; l.206–207 (physics under [Def], see E1); l.219–221.

### C Consistency between the documents

**C1 NOTE.**
- **Problem.** S2 l.376 has a_ax = f_ax·θ_ax; S4 l.139 has a = Fψ = −F·θ_ax. The two signs are
    opposite. This is harmless because V is even.
- **Fix.** Say so in S4.

**C2 NOTE. The same symbol means different things across the documents.**
- ξ: gauge parameter (S3 l.118–120, 799) and temperature ratio (S4 l.231, 374).
- v: pair modulus (S2, S3) and velocity (S4 l.259).
- E: iσ2 (S2 l.69) and axion energy (S4 l.162).
- C: charge conjugation and adiabatic constant.
- M: SL(2,C) matrix (S2 l.92), the mass in the loop integrals (S3 l.131), and the quasi-particle
    mass (S4 l.77).
- s: s(k) (S3 l.164) and entropy density (S4 l.172).
- w: weight (S3 l.233) and equation of state (S4 l.199).
- a: PQ angle, axion field, and scale factor.
- x: space-time point and M/T_d.
- R: set R, right-handed, and Mv/M_ζ.
- σ: Pauli matrix, amplitude mode, and cross-section.
- Γ: Dirac matrix, Gamma function, and width.
- λ_ζ/λ, κ_4f/κ and F_PS/F are aliased only in S2's Appendix B.

**Fix.** Add a shared table of notation, or rename (for example ξ_T, v_rel, E_ax).

**C3 WARNING. "Pair amplitude" against "gap".**
- **Problem.**
  - S3 l.98–100, l.356, App A l.714–715 and S2 App A l.504–505 assert that the pair amplitude equals
      the gap at m = 0. This is true only for a constant amplitude. For the momentum-dependent CJT
      Σ(p) the gap is the pole mass, which S3 l.360–362 itself says is NOT COMPUTED, and which is
      below Σ(0) for a decreasing Σ.
  - "Gap" is used for the pair amplitude in S2 l.405 and S3 l.197, 268, 333, 339, 343, 365, 610, and
      in the methods named "constant-gap".
  - S3 l.234 calls the weight w "the pair amplitude".
  - S4 l.142 says "small compared with the gap", while S4's Appendix B calls Σ(0) and Δ "pair
      amplitude".
  - S4 l.283 uses 2Σ(0) as the two-particle threshold.
- **Fix.** Reserve "gap" for the excitation energy. Use "gap function" or "pair amplitude" for Σ and
    Δ. Change "equal when m = 0" to "equal for a constant pair amplitude at m = 0". Add one sentence
    saying that in "gap equation" and "constant-gap" the word means the amplitude.

**C4 NOTE. S4 l.56–59.**
- **Problem.** "is the point at which …" suggests that set A is unique. S2 l.243–249 and S3 l.32–35
    describe a window of eleven points.
- **Fix.** Rephrase to match.

**C5 NOTE. S4 mixes CJT and HS without saying why.**
- **Problem.**
  - CJT is used for the table (l.61–69), for F/Λ (l.185, 218) and for M_ζ/F.
  - HS is used for Λ in the quasi-particle scenario (l.244, from M = Δ) and for Γ (l.279–280).
  - With CJT's Σ(0) instead, Λ = 5.92e4 GeV and M_ζ = 4.90e3 GeV, and Λ⁴ changes by a factor 0.54.
- **Fix.** State the convention and the spread between methods.

### D Self-containment and pedagogy

**D1 NOTE (S2). Notions used but not defined:**
- O(4) spin (l.254, 359; Appendix B l.562 gives no definition);
- the Feynman and Landau gauges (l.240–241, 359);
- the wave-function factor (l.216);
- Euclidean momenta (l.216–217);
- self-energy and gap equation (l.215, 220–221);
- quasi-particle (l.287), zero-point energy (l.288), superfluid (l.289, 326).

Other gaps in S2:
- V_ds^(4) is missing from Appendix B.
- The momentum-dependent Pagels-Stokar formula, behind M_ζ = 0.0828 at l.347, is not given.
- Circular definitions: l.299 sends Δ to §6.4; l.332 sends q_Δ back to §6.3; q_Δ is defined only at
    l.343.
- X has three meanings (l.193, 205, 408), and so does c (l.65, 125, 194).

**D2 NOTE (S3).**
- **Not defined:**
  - Nambu Hamiltonian (l.560);
  - two-particle-irreducible (l.16, 176);
  - fermion determinant (l.174);
  - wave-function factor (l.104, 667);
  - hole (l.359, 755);
  - density-functional theory (l.264).
- **Δ** has three meanings (App B l.822–823).
- **l.404–405** states as a fact what is tagged as an assumption ("as it is at leading order of the
    derivative expansion"). Give the one-line reason with [Def]: the p² coefficients of the σ and
    phase bubbles are both I_2 at leading order. Then say that what is assumed is that leading order
    suffices.

**D3 WARNING (S4).** Many notions and steps are missing for a first-year student.
- **Undefined in the document:**
  - K (l.72), ρ_zp (l.127), γ^μ and ψ̄ (l.52);
  - pair amplitude (l.65), gap (l.142), decay constant (l.66);
  - PQ symmetry and Nambu-Goldstone boson (l.79), superfluid (l.10);
  - Lyman-alpha forest (l.24), Majorana fermion (l.239), s-wave (l.235), χ² (l.213), anti-de Sitter
      (l.111);
  - inflation (l.168), strings and domain walls (l.314);
  - instantons, Pontryagin densities and anomalies (l.140–141);
  - Born approximation and Yukawa potential (l.255–256).
- **Outside references:** "the task" (l.124, 297) points outside the document.
- **Unspecified inputs:**
  - the 7×7 scan values of the quintessence grid (l.212);
  - the supernova sample of the DESI combination (L: DESY5; l.200 says only "type Ia supernovae").
- **Key formulas not derived:**
  - n/s = 2^{3/2}·m·F²·C/s(T_osc) (l.171–173);
  - the ΔN_eff formula (l.249);
  - Γ = m_σ³/(32πF²) (l.280).
- **Appendix B** gives Γ, σ, x, R and s two meanings each.

### E Honesty

**E1 WARNING. The no-go for dark energy is overstated (S4 l.28–29, 206–207, 212–215, 221, 292,
    298–302, 103).**
1. **The scan edge.**
   - The smallest decay constant with a solution, 0.5 M_Pl, is the lower edge of the scan.
   - With the model's F/Λ (0.048 in set A; at most ≈ 0.074 for any constant gap Δ ≤ Λ, the maximum
       of 4Δ²I_2, reached at Δ ≈ 0.68), a sub-Planckian cutoff gives F ≤ 0.074 M_Pl. Condition l.205
       then needs m_ax/H0 ≥ 27 (42 for set A).
   - The untagged l.206–207 dismisses this region. But a start exponentially close to the maximum
       (hilltop), which stays frozen for a time of order ln(1/δψ)/m_ax, is excluded by no
       computation. It would probably give w ≈ −1 rather than the DESI evolution.
   - Fix: write "on the scanned range, and analytically for m_ax ≲ 27 H0; a hilltop start is NOT
       COMPUTED".
2. **l.298–301** extends the conclusion to "every model of a composite axion …", which nothing
    computes. Delete it or mark it NOT COMPUTED.
3. **The sign of the vacuum energy** (l.28, 111–112, 291) holds only under AS-ZPCUT, a cutoff count
    of the zero-point energy. With dimensional regularization massless fields contribute nothing.
    Name the assumption in the headline.
4. **l.103.** "the same cutoff as the condensation" is misleading: AS-ZPCUT uses a three-momentum
    cutoff here and a four-momentum cutoff for the condensation. Write "the same numerical value".

**E2 WARNING. The headline for axion dark matter omits conditions (S4 l.23–24, 168–169, 177–183,
    193, 292, 304–318).**
1. **Initial angle.** ψ_i = 1 is assumed (l.177) but appears in neither the headline nor the summary
    table. At 2e-20 eV, F < M_Pl needs ψ_i ≳ 0.015 (F ≈ 3.6e16 GeV/ψ_i).
2. **Stable heavy quasi-particles.** The stable quasi-particles (l.78) have mass ≈ 0.2Λ ≈ 4e13 GeV
    at m_ax = 1e-5 eV. If the dark sector was ever in equilibrium at T_d ≳ M/x_f, scaling §6 gives
    Ωh² ~ 0.12·(M/10 TeV)² ~ 1e18.
   - This scenario therefore needs a dark sector that was never thermal at such temperatures. That
       assumption is stated nowhere; AS-DARKT is used only in §6.
   - It also rules out the post-inflation case, because restoring PQ needs T_d above the
       condensation temperature. Yet ⟨C⟩ = 0.7836 is quoted for that case (l.168–169) and plotted
       (l.193).
3. **Isocurvature.** In the pre-inflation case the isocurvature constraint on the Hubble rate during
    inflation is neither computed nor listed as NOT COMPUTED.
4. **Mass range.** "For every axion mass above the Lyman-alpha bound" rests on three masses between
    2e-20 and 1 eV (DD-MISF). The Lyman-alpha bound is the only observational constraint considered.
    Say so.

**E3 WARNING. Quasi-particle dark matter is declared viable while it depends on uncomputed items (S4
    l.25–27, 247–253, 264–265, 270–271, 284–285, 293).**
1. **The zeugon.** ΔN_eff assumes that "the quasi-particles and the zeugons have annihilated", but
    the fate of the zeugon is NOT COMPUTED (l.284–285). The zeugon may be long-lived:
   - Z → aa is forbidden, because a spin-1 particle cannot decay into two identical spin-0 bosons;
   - Z → aσ and Z → two quasi-particles are kinematically closed.

   A relic population of zeugons would add to Ω_DM and to the entropy bookkeeping.
2. **The axion mass.** ΔN_eff assumes the axion is relativistic at recombination, but m_ax = 1.959
    m_mho is unspecified in this scenario.
3. **The axion relic.** The axion's relic density is NOT COMPUTED (l.271).

The bold "viable" (l.264–265) and the "yes" in the table (l.293) must be stated with these
    conditions, and with A2–A4.

**E4 ERROR. S4 l.30–32 and l.267: the stated ranges are false.**
- **l.30–32.** "Between 10^64 and 10^102" gives the values at two benchmarks (l.116–119), not over
    "the cutoffs that the dark-matter scenarios require". |ρ_vac|/ρ_DE is:
  - 2.2e116 at 2e-20 eV, where Λ = 6.15e17 GeV (with F from l.177–178), in a scenario S4 itself
      calls viable;
  - 1.8e97 at 1 eV;
  - 7.5e63 (ξ = 1) to 1.1e65 (ξ = 0.3) for the quasi-particles.
- **l.267.** "Λ of order 10^14 GeV or more" fails for m_ax ≳ 1.2e-4 eV: Λ = 1.04e13 GeV at 1 eV, and
    3.3e12 GeV at 100 eV, where the DD-ZEUGHEAVY scan ends.
- **Fix.** Write "10^64 to 10^116 (benchmarks 3.5e64 and 1.8e102)" and "Λ ≳ 10^13 GeV for m_ax ≤ 1
    eV".

**E5 WARNING. S4 l.304–312 omit assumptions the document uses.**
- **AS-DERIV** is used for m_σ = 2Δ (l.71–72, 82), for Γ (l.279–281), and so for "cannot be dark
    matter". Γ presupposes the coupling σ(∂a)²/F, which holds when the modulus and the phase share
    one kinetic coefficient.
- **AS-ATTR** (sign of G_4f) underlies set A itself.
- **AS-JMAX and AS-MASSBG** underlie MC-STAB, which S4 cites at l.59.

**Fix.** List them.

**E6 NOTE. S2.**
- **l.281–284.** The text concludes "So the condensate … is the spin-zero pair" just after declaring
    the mixed phase NOT COMPUTED. Write "within these two computations".
- **l.16 and Appendix A l.494** say "bound pair". The ladder shows a condensate of pair operators,
    not a two-body bound state.

**E7 NOTE. Thresholds use Σ(0) (S3 l.368–369, 375–376; S4 l.283–284).**
- **Problem.** The threshold statements take Σ(0) as the mass of the quasi-particle. "The
    quasi-particle has at least the pair amplitude" is not established for CJT (see C3). The
    conclusions are safe by a large margin: 2Σ(0)/M_ζ = 5.6, and 2Δ/M_ζ = 4.8 for HS.
- **Fix.** Write "using Σ(0) as an estimate".

**E8 NOTE. S4 l.213–215.**
- **Problem.** The diagonal χ² ignores the strong correlation between w0 and wa in the DESI
    posterior. "χ² = 4.04" does not measure agreement, and "can mimic" is too strong.
- **Fix.** Use the covariance, or call the diagonal χ² an indicator only.

## 4 Verdict per document

**S2 (model): ACCEPTED WITH REVISIONS.**
- Every equation I could re-derive is correct: the algebra, the charges, the group, the anomalies,
    the Higgs relation and the axion formulas.
- Required changes:
  - remove the stale and contradictory sentence at l.256 (B1);
  - tag overview item 2 (B13);
  - correct the claim "pair amplitude = gap" (C3);
  - cite MC-WINDOWX and list the single-language claims (B4).
- The rest are notes.

**S3 (condensation): ACCEPTED WITH REVISIONS.**
- I reproduced the central numerical results independently: CJT sets A, R and Z in both gauges, HS
    and KS, the stability eigenvalue, and the critical lines. They agree to the quoted digits.
- Required changes:
  - the gap / pair-amplitude conflation, including the claimed equality for CJT (C3);
  - the statement that the Higgs mass does not depend on the gauge (A6);
  - the untagged overview item and l.152–153 (B13);
  - the contradiction about set R and the gauge (B12);
  - the label "normal vacuum" (B9);
  - the misplaced MC-WINDOW tag (B7).
- The rest are notes.

**S4 (dark matter and dark energy): NOT ACCEPTED.**
- The arithmetic of the vacuum energy, the misalignment numbers, the quintessence condition and the
    cross-section σ_T are correct.
- But several stated conclusions rest on errors:
  - the bare mass is off by nine orders of magnitude in the text (A1);
  - the ΔN_eff bound uses a degree-of-freedom count, 18, that contradicts the document's own n_F = 8
      and n_B = 2 (A2);
  - one constant ξ is used for two epochs whose ratio differs by a factor of about 2–2.6 under the
      document's own assumption AS-DARKT, which undermines the viability window ξ ≤ 0.690 and the
      claim that a dark sector as hot as the Standard Model is excluded (A3);
  - the headline overshoot range and the cutoff of the axion scenario are false as stated (E4).
- In addition:
  - the dark-energy no-go is extrapolated beyond the scan (E1);
  - both dark-matter identifications omit essential conditions: the initial angle, stable
      quasi-particles of about 4e13 GeV in the axion scenario, and the fate of the zeugon and the
      axion in the quasi-particle scenario (E2, E3);
  - the freeze-out multiplicity is unstated (A4);
  - assumptions in use are missing from the list (E5);
  - the document breaks its own two-language rule (B3);
  - many notions are undefined (D3).
- Fixing A1–A4, E1–E5, B3 and D3 is required before resubmission.
```

# 3. Resolution of the findings

Revision 4 of the documents of Stages 2 to 4 answers every finding. The dark-matter and dark-energy document was
revised in commits 5a461a4 and f355849. The new checks of the model and condensation documents are in commit 1da9e50,
and their revised text, their provenances and the registry of symbols in commit eab2b38. New checks were run before
the text that uses them was written. "Model document" is `docs/stage2_model.md`, "condensation document" is
`docs/stage3_condensation.md` and "dark-matter document" is `docs/stage4_dmde.md`.

| item | resolution |
|:--|:--|
| A1 | Dark-matter document: the bare mass lies 28.6 orders of magnitude below the cutoff at $m_{\rm ax}=10^{-5}$ eV, and 19.8 to 46.8 orders over the computed range from 100 eV to $2\times10^{-20}$ eV. Checks DM10 (Rust) and DP12 (Python). |
| A2 | Dark-matter document: the count of the hot dark sector ($n_B=2$, $n_F=8$, so $g_{\rm d}=9$) and the formula with the values of $g_{*s}$ are stated; $\Delta N_{\rm eff}=0.5012\,\xi_h^4$, so $\xi_h\le0.8691$. Ledger DD-NEFF recomputed; checks DM07, DP07, WD07. |
| A3 | Dark-matter document: the temperature ratio $\xi_h$ is defined at the hot epoch; the dark and the Standard-Model entropies are conserved separately, $T_{\rm d}/T$ at freeze-out follows from their ratio, and the Boltzmann equation carries the factor that this evolution adds. The relic masses were recomputed with it: 6.7 to 12.4 TeV for $0.3\le\xi_h\le0.8691$. Checks DM13, DP19, WD06 to WD10. |
| A4 | Dark-matter document: four two-state species annihilate, and the relic is their sum; the equation for the total yield, with its factor $1/2$, gives the same relic. Checks DM14, WD06, DP15. |
| A5 | Condensation document, Section 8: set R fails in the Landau gauge because $\kappa=0.45$ lies below the Landau-gauge constant-gap line $0.55$, although it lies above the Feynman-gauge line $0.40$; the lines are $\lambda/2$ apart. Tagged [Def] with CS-CONSTCRIT and MC-LANDAU. |
| A6 | Condensation document, Section 2: the contact term contains no zeugon propagator and does not depend on the gauge [Def]; the Higgs relation holds in both gauges (CS-EFT), and $M_\zeta$ inherits the gauge dependence of $F$: $0.08276$ (Feynman) and $0.06959$ (Landau) for CJT in set A (CS-SETA, MC-SETA-L). |
| A7 | Condensation document, Section 5: the curvature of the second stationary point is proportional to $1-K\tilde I(0.74187^2)$, so it is a maximum for $K<K_*=2.326$ and a minimum above. Section 4 proves $\langle\!\langle\bar D\rangle\!\rangle\le2$, hence $K\le\kappa+2\lambda\le1.45<K_*$ at every set of couplings of the document. Checks CS16b-rs and CP20-py, extended to $K=0.900$, $1.149$, $2.826$ and to a grid of pair amplitudes and zeugon masses; ledger CS-KSMAX revised. |
| A8 | Model document, Section 6.3, overview and summary: the unbroken group is $(\mathrm U(1)_{\rm A3}\times\mathrm U(1)_{\rm D3})/\mathbb Z_2$, with the reason. New checks MA13f-rs and MA13f-py; new ledger entry MA-QUOT (Rust and Python). |
| A9 | Model and condensation documents: $F$ is the decay constant at $m_\mho=0$, so $m_{\rm ax}^2F^2=16m_\mho^2\Delta^2\mathcal I_2(\Delta^2+m_\mho^2)$ [Def]; with the decay constant of the massive quasi-particles the ratio would be exactly $2$, and only the limit $2$ is free of this choice. |
| A10 | Condensation document, Section 3: at an isolated momentum where $k^2=\Sigma(k)^2$ the prefactor gives no condition, and there the gap equation holds by the continuity of $\Sigma$. |
| A11 | Condensation document, Section 5, new paragraph "How KS is solved": 201 points equally spaced in $\ln\Delta$, the lowest interior local minimum with $V_{\rm KS}<0$, golden-section refinement, and regula falsi on the zeugon mass until the Higgs relation holds. The point obtained by inserting the Higgs relation before minimizing is NOT COMPUTED. |
| A12 | Dark-matter document: the positions of the steps of $g_*$ are stated; the free-particle $g_*$ at the oscillation temperature changes $F$ by $-0.882$ per cent. Checks DM12, DP16. |
| A13 | Dark-matter document: two standard deviations above the measured value; one part in 651; $\Omega_{\rm r}h^2$ printed (DE02, DP02, DM00, DP01). Condensation document, Section 7.1: the critical coupling $\tfrac13$ of the Landau gauge is cited (Fukuda and Kugo, LIT-FUKUGO), and $\tfrac14$ of the Feynman gauge follows from it (MC-LANDAU); on the production grid the computed values lie about three per cent above them (CH-GAUGE); the program repeats the computation on grids whose lowest node is at $\ln k^2=-30$, $-45$, $-60$ and extrapolates linearly in the inverse square of that node from the two finest grids, which gives $0.25002$ and $0.33336$, within the tolerances $0.004$ and $0.005$ of check CH04-rs (CH-LIMITS). |
| B1 | Model document: the stale sentence was removed. Section 6.2 reports the computation CH-SAMESP and says that it was made in the normal vacuum. |
| B2 | Model document, Section 6.2, and condensation document, Section 7.1: the axial rotation of species 1 alone leaves the Lagrangian invariant at $m_\mho=0$, the massless ladder kernel commutes with it, and it maps each channel onto its partner [Def]; CH-G5 is called a confirmation in one language. |
| B3 | Dark-matter document: a clause for absence statements that rest on an argument; second languages for DD-ZEUGHEAVY and the other results named by the reviewer; the sentence on what Python checks corrected; a list of the results checked in one language only. Checks DE06, DE07, DE08, DP11. |
| B4 | Model document: the excluded point of the window cites MC-WINDOWX; Section 9 lists the results checked in one language only (MA-EXPLICIT; CH-G5 and MC-WINDOW; MA-AXPAR, CS-EFT, CS-FAX, CS-ANGLE and CS-PS). The CJT axion ratio CS-CJTAX is now computed in Rust (CS12A-rs) as well as in Python (MP09-py). |
| B5 | Ledger MA-BREAK2 extended with the charges of the Dirac mass term; check MA13b in Rust and Python prints and asserts them. |
| B6 | Condensation document, Section 4: the Landau-gauge constant-gap line $1-\tfrac32\lambda$ and the CJT line $\tfrac14(1+\sqrt{1-3\lambda})^2$ for $\lambda\le\tfrac13$, tagged [Def] with CS-CONSTCRIT, CS-CJTCRIT and MC-LANDAU. |
| B7 | Condensation document, Section 2: "the only one of the three sets that survives" cites MC-SETR-L, MC-STAB and CS-SETZ, with the reason for each set. |
| B8 | Condensation document, Section 4: the coefficient $+G_{\rm 4f}$ of $\Phi^\dagger\Phi$ is tagged MA-FIERZSP; only the sign $G_{\rm 4f}>0$ is the assumption AS-ATTR. |
| B9 | Both documents say "in the normal vacuum" wherever they cite CH-SAMESP, and both state that the stability of the paired vacuum against pairs of one species is NOT COMPUTED; the condensation document also lists it among the results not computed. |
| B10 | References added: Pagels and Stokar (LIT-PAGELS) in both documents, 't Hooft (LIT-THOOFT) in the model document, Fukuda and Kugo (LIT-FUKUGO) and Miransky (LIT-MIRANSKY) in the condensation document. The model document derives the absence of finite-action instantons of an abelian field in flat space [Def]. "The standard first approximation" was removed; the sentence on corrections beyond the ladder now says that they are NOT COMPUTED and that the document does not tell whether they would reduce the gauge dependence. The dark-matter document derives the anti-de Sitter sign. |
| B11 | CS-EFT states the Higgs relation for any kinetic coefficient; CH-GAUGE uses $r_c$; CS-SETA and CS-CJTAX agree that the CJT axion ratio $1.959$ is computed in Rust and in Python. |
| B12 | Condensation document, Section 2: the derived quantities of every set and the first step of the recursion are given in the Feynman gauge only, while the existence and the stability of the superfluid of set R are tested in both gauges. |
| B13 | Model document: the second item of the overview is tagged. Condensation document: the second item of the overview is tagged (CH-COMB, CS-SELS, CH-SAMESP, MC-NORMAL, MC-STAB) and limited to the normal vacuum; the statement that the contact interaction alone does not condense cites CS-HSGC, CS-CJTCRIT and CS-NOZEUGON. Dark-matter document: every statement is tagged. |
| C1 | Dark-matter document: the axion field is $a_{\rm ax}=F\psi$ with $\psi=-\theta_{\rm ax}$, and the text says that this sign is opposite to the convention of the model document and harmless because the potential is even. |
| C2 | Renames in all three documents, recorded in the registry of symbols (Sections 5.9, 7 and 9 of `provenance/MASTER_symbols.md`). Dark-matter document: $\xi_h$, $v_{\rm rel}$, $\sigma_{\rm ann}$, $a_{\rm ax}$ (bare $a$ is the scale factor), $E_{\rm ax}$, $U(r)$, $\beta_{\rm PQ}$, the species label $j$, $\Sigma(k_E)$, $s_{\rm amp}$, $\Phi_{\rm pair}$, $\gamma^{\rm ch}$, $T_{\rm step}$. Model document: $\mathsf E$, $\mathcal O_1$, $\mathcal O_2$, $\mathcal O$, the charge $q$, and $\beta_{\rm PQ}$, $\beta_{\rm A3}$, $\beta_{\rm D3}$. Condensation document: $\beta_{\rm PQ}$. Each document defines its symbols in its own Appendix B, and the registry records every meaning that differs between documents. |
| C3 | All three documents: the gap is the least excitation energy; $\Sigma(p)$ and $\Delta$ are pair amplitudes; the two are equal only for a constant pair amplitude at $m_\mho=0$; the CJT pole mass is NOT COMPUTED; one sentence states that the word gap in *gap equation*, *gap function* and *constant-gap method* refers to the pair amplitude. The weight $w(k)$ is no longer called a pair amplitude, and the two-particle threshold is written with $\Sigma(0)$ as an estimate. |
| C4 | Dark-matter document: set A is described as an interior point of a window of eleven viable points. |
| C5 | Dark-matter document, new paragraph "Which method is used where", with the spread between CJT and HS. Checks DM15, WD09. |
| D1 | Model document, Section 6.1, Section 6.2 and Appendix A: definitions of $O(4)$ spin, the Feynman and Landau gauges, the wave-function factor, Euclidean momenta, the self-energy, the gap equation, the quasi-particle, the zero-point energy and the superfluid; the momentum-dependent formula of Pagels and Stokar; the pair field $\Delta$ and its charge $q_\Delta$ are defined in Section 6.3, before Section 6.4 uses them; $X$ and $c$ have one meaning each (the charge is now $q$); $V_{\rm ds}^{(4)}$ and the other new symbols are in Appendix B. |
| D2 | Condensation document: definitions of the Nambu Hamiltonian, two-particle-irreducible, the fermion determinant, the wave-function factor, the hole and density-functional theory, in the text and in Appendix A; Appendix B gives the three roles of $\Delta$. The kinetic coefficient of the pair field now follows from the definition of $F$, $Z_\Delta^{\rm HS}=F_{\rm HS}^2/(2\Delta^2)=2\mathcal I_2(\Delta^2)$ [Def], and only the equality of the coefficient of the modulus is the assumption AS-DERIV. The one-line reason that the reviewer proposed (both bubbles have the coefficient $\mathcal I_2$ at leading order) was not added, because no program of the project computes the momentum dependence of the bubble of the amplitude mode. |
| D3 | Dark-matter document: definitions in the text and in Appendix A; the values of the scan; the supernova sample (DESY5); derivations of $n/s$, $\Delta N_{\rm eff}$, $\Gamma_\sigma$, the anti-de Sitter sign and the bound on $F/\Lambda_{\rm UV}$; no reference to the task. Checks DE09, DP17. |
| E1 | Dark-matter document: "on the computed range"; the analytic bound $m_{\rm ax}\ge27.39\,H_0$ for any constant pair amplitude with a cutoff below the Planck mass; the hilltop start NOT COMPUTED; the extension to every model of a composite axion removed; AS-ZPCUT named in the headline; "a three-momentum cutoff of the same numerical value". Checks DE09, DP17, DE10, WD13. |
| E2 | Dark-matter document: $\psi_i=1$ in the headline, and any $\psi_i>0.0147$ at the Lyman-alpha bound; the heavy stable quasi-particles require a dark sector that was never thermal above $M/57$ (AS-NOTHERM), which excludes the post-inflation case; the isocurvature constraint NOT COMPUTED; 101 computed masses; the Lyman-alpha bound named as the only observational constraint considered. Checks DM03, DM09, DP13, DM11, DP18, WD08. |
| E3 | Dark-matter document: the quasi-particle identification is stated with three conditions (no zeugon relic, a relativistic axion, a small axion relic); the decay of a zeugon into two axions is excluded by an argument [Def]: two identical spin-zero bosons are in a state of even orbital angular momentum, which a spin-one parent cannot produce. |
| E4 | Dark-matter document: the overshoot ranges from $2\times10^{63}$ to $2\times10^{116}$ over the scenarios; the cutoff is at least $10^{13}$ GeV for $m_{\rm ax}\le1$ eV. Checks DE06, DP12, DM10. |
| E5 | Dark-matter document: AS-DERIV, AS-ATTR, AS-JMAX and AS-MASSBG added to the list of assumptions. |
| E6 | Model document: "Within these two computations"; a Cooper pair is defined as a pair whose operator has a nonzero expectation value, and whether a two-body bound state exists is NOT COMPUTED. |
| E7 | Condensation document, Section 6.2, and dark-matter document: "using the pair amplitude ($\Sigma(0)$ for CJT) as an estimate of the mass of a quasi-particle"; for HS and KS the quasi-particle mass $\sqrt{\Delta^2+m_\mho^2}$ is at least $\Delta$. |
| E8 | Dark-matter document: the diagonal $\chi^2$ is called an indicator only, because it ignores the correlation of $w_0$ and $w_a$. |

The revised documents have not yet been audited again; the next round of the independent audit is recorded in a
separate file.

