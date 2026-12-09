---
title: "Independent audit of the Stage 2, Stage 3 and Stage 4 documents, round 4"
subtitle: "The report of a separate reviewer, who was told to read only the three documents and the claims ledger, and how its findings are being resolved"
date: "2026-12-08"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit by a reviewer who sees only the text and the claims ledger.
Round 4 audited revision 4 of the documents `docs/stage2_model.md` (S2), `docs/stage3_condensation.md` (S3) and
`docs/stage4_dmde.md` (S4). S2 and S3 were last changed in commit eab2b38 and S4 in commit f355849; none of the
three changed in the later commits 99588fa and 6565116. The reviewer also read the claims ledger
`ledger/claims.csv` (130 claims), as last changed in commit 1da9e50. The reviewer was a separate agent with no access
to the conversation in which the documents were written, and it was told not to read the reports of rounds 1 to 3. As
Section 1 of its report states, it read only those four files and opened no program, report, figure, provenance or
earlier audit. It redid the derivations by hand and used calculator scripts of its own, outside the project, which
contain only formulas printed in the documents and input values cited in the ledger. Two of these scripts (for the
misalignment equation and for the axion quintessence) integrate with a Runge-Kutta method of order four, and one (for
the freeze-out) uses the backward Euler method. These scripts are the reviewer's private calculator; the project's own
programs use the IDA and CVODE solvers.

Only its instructions limited the reviewer: it had the general tools of its environment, a shell among them. Those
instructions told it to read only the four files and not to modify, create or delete any file of the repository, and
allowed it to write calculator scripts of its own in a scratch folder outside the project. The record of its run
shows that it kept to them: it read the four files and no other file of the project, and it wrote only in that
scratch folder. Like every agent of its environment, it also received, besides the instructions of the audit, the general
instruction files of that environment: two files of rules for writing program code, and a two-line index of the
notes kept on the project, which names the notes and their subjects but does not contain them. It ran for about 65 minutes.

The reviewer delivered its report as a message, not as a file. The message began with a covering note of three
sentences: that it had not been able to write the report to a file in its scratch directory, that its scripts and
their logs are in that directory, and that it had changed nothing in the repository. The covering note is not part of
the report and is omitted. The report follows in Section 2. Its words are unchanged, with three exceptions: the title
line ("Referee report on Stages 2, 3 and 4 of the composite-axion project") was replaced by the heading of Section 2;
the absolute paths of the four files on the author's computer were shortened to paths relative to the repository, and
the path of the reviewer's temporary scratch directory was replaced by the words "[temporary scratch directory]"; and
long lines were broken so that they fit the page (a continuation line is indented by four more spaces). Line numbers
in the report refer to the audited files. Section 3 records how the findings were resolved, and which are still open.

*Correction of 2026-12-08.* Until this correction, the title of this record said that the reviewer saw only the three
documents and the claims ledger; it also received the general instruction files of its environment. The writer had described the reviewer from the instructions that the writer gave it, without checking the record
of its run or what else the environment gives every agent.

# 2. The reviewer's report, verbatim

```
Date: 2026-12-08. Independent referee (fourth audit). I did not read any earlier audit report.

## 1. Scope

**Documents refereed.** These are the only repository files I opened:

| short name | file | lines |
|:--|:--|:--|
| S2 | docs/stage2_model.md | 710 |
| S3 | docs/stage3_condensation.md | 965 |
| S4 | docs/stage4_dmde.md | 679 |
| L | ledger/claims.csv | 130 claim rows |

Line numbers refer to the files as I read them on 2026-12-08.

**Independent calculations.** All scripts are in [temporary scratch directory]. They use the Python
    standard library only, the formulas printed in the documents, and the input values cited in the
    ledger.

- **fierz.py.** Dirac algebra in the chiral basis, the Fierz coefficients, and the action of dark
    charge conjugation on the pair operators.
- **group.py.** Charge lattice, kernel, unbroken subgroup and anomaly traces.
- **loops.py.** Closed-form loop integrals checked against quadrature, the KS and HS potentials, the
    critical lines, and the largest decay constant F_max.
- **cjt.py.** The CJT, HS and KS solutions of set A in both gauges.
  - Grid: trapezoid rule in t = ln k² on [−40, 0], with up to N = 2400 nodes.
  - CJT: Picard iteration of the gap equation, inside an outer fixed point on M_ζ² = 2π²λF².
  - HS: the root of KĨ = 1.
  - KS: golden-section minimization.
- **masschan.py.** The largest eigenvalue of the linearized Dirac-mass operator of S3 Section 7.2,
    by power iteration (N = 600).
- **misalign.py.** The equation ψ'' + (3/2τ)ψ' + ½ sin 2ψ = 0.
  - Classical fourth-order Runge-Kutta with step 0.002.
  - Started from the series solution at τ = 10⁻³ and run to τ = 3000.
  - The period-averaged τ^{3/2}E is extrapolated in 1/τ.
- **cosmo.py and gstar.py.** Cosmological inputs, vacuum energy, the misalignment relic, and g* with
    massive t, W, Z and H (Simpson's rule).
- **quint.py.** Axion quintessence with the Friedmann equation.
  - Fourth-order Runge-Kutta in N = ln a from a = 10⁻⁶.
  - Step 0.02 for a < e⁻³ and 0.002 after.
  - The initial angle ψ_i is found by bisection.
- **freeze.py.** The Boltzmann equation of S4 Section 6, with the dark entropy conserved separately.
  - Backward Euler in x on log-spaced steps, with the quadratic solved exactly at each step.
  - Runs with 4000, 8000 and 16000 steps, then Richardson extrapolation.
  - Free-gas integrals and the Bessel function K₂ by Simpson's rule.

**Not checked.**
- The project's own programs, figures and logs, which I did not open.
- Literature values, beyond plausibility.
- The multi-channel O(4) eigenvalue computations (CH-COMB, CH-SAMESP), apart from the scalar-channel
    limits.
- The solver statistics (DD-SOLVER).
- The heavy-quasi-particle relic curve (DD-HEAVYQP), beyond plausibility.

## 2. What I checked and found correct

### S2

- **Dirac algebra (MA-EXPLICIT, MA-PAIRLOR, MA-PARITY).**
  - The Clifford algebra in the chiral basis, C = iγ²γ⁰ and the pair matrix Cγ^ch.
  - The antisymmetry of the Lorentz-scalar pair and its SL(2,C) invariance.
  - The parity exchange of Δ_LL and Δ_RR, and the action of the Peccei-Quinn (PQ) rotation.
- **Fierz rearrangement (lines 196-204; MA-FIERZSP, MA-FIERZALL).**
  - Scalar and pseudoscalar coefficients are +1.
  - Vector and axial-vector coefficients are −½η_μμ.
  - Tensor coefficients are 0, and there are no off-diagonal terms.
  - The reconstruction is exact.
- **Torus and breaking pattern (MA-BREAK2, MA-QUOT).**
  - The determinant of the charge matrix is −8, and the kernel has order 8.
  - 2ζ = D + 3D3.
  - The condensate charges are (1,1) under ζ, (2,−2) under PQ, and zero under D3 and A3.
  - The unbroken group is (A3×D3)/Z₂, with common element (π, π).
- **Anomalies (MA-ANOM, MA-ANOM2).**
  - Tr Q_ζ³ = Tr Q_ζ = 0.
  - Tr PQ Q_ζ² = 10, Tr A3 Q_ζ² = 6, Tr PQ = 4, Tr Q_ζ D3 PQ = 6 and Tr Q_ζ D3 A3 = 2.
  - The vanishing mixed traces are zero.
  - 3PQ − 5A3 is free of the ζ² anomaly.
- **Other claims.**
  - MA-SINGLE: one species is not enough.
  - The charge factors of MA-SAMESP.
  - The custodial example ρ_ζ = 116/101 (MA-CUST).
  - The constant-amplitude Pagels-Stokar formula F² = 4Δ²I₂ (CS-PS).
  - The limit m_ax/m_ʊ → 2 (CS-AXMASS).

### S3

- **Loop integrals and KS potential.**
  - The closed forms Ĩ, Ĩ₂ and the loop function agree with quadrature.
  - CS-KSBOUND: V(0.5) = 8.1511×10⁻⁴ and V(5) = −2.2975×10⁻².
- **CS-KSMAX.**
  - Second stationary point at Δ = 0.74187, with K* = 2.3256.
  - Curvatures −1.162×10⁻², −9.589×10⁻³ and +4.079×10⁻³.
  - The proof that ⟨⟨D̄⟩⟩ ≤ 2 (lines 272-283) is correct.
- **CS-NAIVEHS.** KĨ > 2 on [10⁻⁶, 10]. Its smallest value is at the edge Δ = 10: 2.0133 at κ = 0
    (the ledger's value), and 2.0178 at κ = 0.9.
- **Set A, Feynman gauge (CS-SETA), N = 2400.** Every quoted digit is reproduced:

| method | amplitude | K | M_ζ | F | V_min | other |
|:--|:--|:--|:--|:--|:--|:--|
| CJT | Σ(0) = 0.23284 | – | 0.08276 | 0.04810 | −5.834×10⁻⁵ (extrapolated −5.833×10⁻⁵) | m_ax/m_ʊ =
    1.9587 |
| HS | Δ = 0.19924 | 1.1489 | 0.08281 | 0.04813 | −5.544×10⁻⁵ | ⟨⟨D̄⟩⟩ = 1.6595 |
| KS | Δ = 0.18691 | 1.1514 | 0.07967 | – | −5.660×10⁻⁵ | m_σ/Δ = 1.9606 |

- **Set A, Landau gauge (MC-SETA-L).**

| method | amplitude | K | M_ζ | V_min |
|:--|:--|:--|:--|:--|
| CJT | Σ(0) = 0.17427 | – | 0.06960 | −2.3096×10⁻⁵ |
| HS | Δ = 0.15058 | 1.0945 | 0.06939 | −2.159×10⁻⁵ |
| KS | Δ = 0.14166 | – | 0.06661 | −2.206×10⁻⁵ |

- **Sets R and Z.**
  - CS-SETR: V_HS = −5.401×10⁻⁷.
  - CS-SETZ: Σ(0)·exp(π/√(4λ−1)) = 4.025, against 4.03 quoted. Σ(0) is 65 times smaller than in set
      A.
- **Critical lines.**
  - Feynman-gauge CJT, κ_c = (1+√(1−4λ))²/4: 0.6662 at λ = 0.15 and 0.7873 at λ = 0.10.
  - Landau-gauge CJT, (1+√(1−3λ))²/4: 0.8433 at λ = 0.10 and 0.4331 at λ = 0.3.
  - Constant-gap lines: 1−2λ and 1−(3/2)λ.
- **Massless ladder (CH-GAUGE, CH-LIMITS).**
  - The limits 1/4 and 1/3 are correct.
  - r_c = 0.861 and 1.148 are consistent with a 3 per cent grid offset.
  - The extrapolation is consistent with λ_c(L) ≈ ¼ + π²/L².
- **Dirac-mass channel.**
  - MC-NORMAL (normal vacuum): ε_m = 1.1761 (Feynman) and 0.8821 (Landau).
  - MC-STAB (paired vacuum, CJT/HS/KS): 0.3999/0.4095/0.4256 (Feynman) and 0.3507/0.3589/0.3698
      (Landau).

### S4

- **Inputs.**
  - 3H₀²M_Pl² reproduces the cited ρ_crit/h² to 2.6×10⁻⁴.
  - Ω_r h² = 4.183×10⁻⁵ and Ω_DE = 0.684908.
  - ρ_DE = 2.5185×10⁻¹¹ eV⁴ = (2.2402 meV)⁴.
- **Vacuum energy (DD-VAC, DD-VACSM).**
  - −3.7995×10⁻² and −3.8054×10⁻²; the ratio is 1.5352×10⁻³, about 1 part in 651.
  - Λ_UV = 5.0721 meV and 25.634 meV.
  - Standard Model plus dark sector: −0.4306 (quoted −0.4307), 2.765 meV, and an overshoot of
      6.0×10¹¹⁹.
- **Misalignment.**
  - DD-MISBES: my integrator reproduces the harmonic limit to 3×10⁻⁵.
  - DD-ANH: C/C_harm = 1.0302, 1.0884, 1.4729, 2.2002 and 4.1533, against 1.0303, 1.0884, 1.4729,
      2.2002 and 4.1531 quoted (agreement to 10⁻⁴).
- **DD-GSTAR.**
  - The step model gives g* = 106.682 at 84.37 GeV.
  - With massive t, W, Z and H: 102.449 and 101.673 (quoted 102.450 and 101.674).
  - The decay constant changes by −0.882 per cent, as stated.
- **DD-MISF, DD-PSIMIN, DD-LAMRANGE, DD-MRATIO, DD-ZEUGHEAVY.**
  - F = 2.9575×10¹⁶ and 1.1742×10¹⁶ GeV at 2×10⁻²⁰ eV.
  - F = 8.9326×10¹² GeV at 10⁻⁵ eV (T_osc = 84.37 GeV) and 5.0236×10¹¹ GeV at 1 eV.
  - ψ_min = 1.4740×10⁻².
  - Λ_UV = 6.149×10¹⁷ (using F_CJT = 0.048095), 1.857×10¹⁴, 1.045×10¹³ and 3.303×10¹² GeV.
  - m_ʊ = 5.11×10⁻⁶ eV, M_ζ = 1.54×10¹³ GeV and Σ(0)Λ_UV = 4.324×10¹³ GeV.
  - m_ʊ/Λ_UV: 28.6 orders of magnitude, and 19.8 to 46.8 orders across the scan.
  - m_ax/(2M_ζ) ≤ 1.83×10⁻¹⁹.
- **Vacuum-energy overshoot.** 7.24×10⁶³ at the benchmark, 1.98×10⁶³ to 2.24×10⁶⁴ across the
    quasi-particle cases, and 2.16×10¹¹⁶ and 1.80×10¹⁰² in the axion cases.
- **Dark radiation (DD-NEFF, DD-TDREC, DD-XIEVOL).**
  - ΔN_eff = 0.5012ξ_h⁴, or 0.7355ξ_h⁴ in the other counting.
  - ξ_h ≤ 0.8691, T_d = 0.1770ξ_h eV, and T_d/T = 2.08ξ_h.
- **Freeze-out (DD-QP, DD-BOLTZCAL, DD-MULT).** My own solver gives:
  - Ωh² = 0.1201 at M = 9322.4 GeV and ξ_h = 0.5, with ⟨σv⟩ = 9.3707×10⁻²⁶ cm³/s;
  - T_d/T = 1.040;
  - a calibration value of 0.1092, as quoted;
  - a Steigman fit of 0.10921 and a ratio of 4.259.
- **Cross-sections and couplings at the benchmark.**
  - σ_T/M = 2.520×10⁻¹⁴ cm²/g, with Born parameter 1.1337.
  - Λ_UV = 46 790 GeV, M_ζ(HS) = 3875 GeV and F(CJT) = 2250 GeV.
  - DD-QPCJT: 0.3554 and 0.539.
  - DD-AMPW: Γ = 0.2720 and Γ/m_σ = 0.6827 (but see A2).
- **Quintessence (DD-QUINT, DD-PLANCKF, DD-FMAX).**
  - The threshold is √(6Ω_DE) = 2.0272.
  - 34 of the 49 scan points have a solution, each with a unique crossing.
  - The smallest w(today) for m_ax ≥ 4H₀ is −0.2252, at F = 0.5M_Pl and m_ax = 5H₀.
  - F_max = 0.07401 at Δ = 0.680, giving 27.39H₀ and 42.15H₀.
  - The required cutoffs are 10.40M_Pl and 20.79M_Pl.
- **Arguments.** The (−1)^F argument for quasi-particle stability (lines 125-127) and the argument
    that the zeugon cannot decay into two axions (lines 496-498) are correct.

### Tags across all three documents

- Every C, R and A tag names an existing ledger row with the matching status.
- Every cited row has a reference in the text.
- Every computed row checked in only one language, and cited by a document, appears in that
    document's list of one-language results. The exceptions are partial and are covered in B1 and
    B2.

## 3. Findings

### A. Derivations and numbers

**A1. ERROR. The zeugon is absolutely stable, and its relic is not small.**

Location: S4 lines 32-37, 465-469, 493-500, 507-510, 536, 551-552 and 296-301; ledger rows AS-ZEQ
    and AS-NOTHERM; S2 lines 357-360 and 548.

*Problem.* S4 leaves open whether the zeugon decays into three or more axions (lines 498-500). It
    rests the quasi-particle result on [A:AS-ZEQ], that "the zeugons and amplitude modes leave no
    relic population". The model itself decides both questions.

*(i) Symmetry.*
- The Lagrangian of S4 (lines 70-73) has three parts: a vector-like gauge coupling, a Dirac mass,
    and a current-current contact term. It has no Standard-Model coupling [A:AS-NOSM] and no kinetic
    mixing [A:AS-NOMIX].
- This Lagrangian is invariant under dark charge conjugation, C: ψ_j → ψ_j^c, 𝒵 → −𝒵.
  - The vector currents are C-odd, so their product is C-even.
  - ψ̄ψ and ψ̄iγ^chψ are C-even.
- My chiral-basis computation (fierz.py) gives Δ_S → −Δ_S† and Δ_P → +Δ_P†. Hence Δ_LL → −Δ_RR† and
    Δ_RR → −Δ_LL†, that is θ₊ → π − θ₊ and θ₋ → θ₋.
- Combine C with a constant U(1)_ζ rotation, which shifts only θ₊. The resulting C' leaves the
    condensate invariant for every value of the axion phase.
- Under C':
  - the zeugon is odd;
  - the axion (θ₋) and the amplitude mode are even.
- The zeugon is the lightest C'-odd state: two quasi-particles need 4.8 to 5.6 times its mass (line
    495).
- Therefore the decay ζ → n axions is forbidden for every n.
- This is an argument of the same kind as the (−1)^F argument that S4 uses for the quasi-particle.
    The S2 breaking pattern (lines 357-360 and 548) lists only continuous symmetries and never
    mentions C.

*(ii) Relic estimate.*
- S4 already uses an effective Lagrangian (lines 483-486). With M_ζ² = g_ζ²F² (CS-EFT, CS-FAX), that
    Lagrangian contains (M_ζ²/F) s 𝒵_μ𝒵^μ. So ζζ → σ* → aa occurs at tree level. In the s-wave at
    threshold:
  ⟨σv⟩_ζ = M_ζ⁶ / [3π F⁴ (m_σ² − 4M_ζ²)²].
- With the HS ratios of S4 Section 6 (M_ζ = 0.08282, F = 0.04813, m_σ = 2Δ = 0.3985):
  - ⟨σv⟩_ζ = 0.370/Λ_UV², which is 47.5 times smaller than the quasi-particle value πα_eff²/M² =
      17.6/Λ_UV²;
  - at the benchmark this is 1.97×10⁻²⁷ cm³/s.
- I solved the S4 Boltzmann equation for the zeugon with the same dark-entropy history, a
    self-conjugate species with g = 3, and M_ζ = 0.4157M.
  - Result: Ω_ζh² ≈ 1.2 (1.2231 with 4000 steps, 1.2186 with 8000), with freeze-out at x ≈ 25.
  - That is ten times the observed density.
- Other channels can only add to this rate: the a𝒵𝒵̃ coupling implied by Tr PQ Q_ζ² = 10, and
    multi-axion final states. To make the zeugon relic negligible they would have to add about an
    order of magnitude.

*Consequences.*
- Result 2 (lines 32-37), the Viability paragraph (465-469) and the summary row (508) are not
    supported within the model. Their first condition is contradicted by the model's own symmetry
    and, on this estimate, by its own couplings.
- At the benchmark, the total density including zeugons is about 1.3.
- The zeugon is itself a stable dark-matter candidate, so line 510 ("NOT COMPUTED") should say so.
- In the axion scenario, apply the DD-HEAVYQP criterion (Ωh² ∝ g·mass·x^{3/2}e^{−x}) with g = 3 and
    M_ζ/M = 0.3554.
  - Stable zeugons then need M_ζ/T_d ≥ 54.6, that is T_d ≤ M/154 ≈ 2.8×10¹¹ GeV at m_ax = 10⁻⁵ eV.
  - This replaces M/57 = 7.6×10¹¹ GeV at lines 27-30, 296-301, 507 and 536.

*Fix.*
- State C' in S2 Section 6.3 and in S4 Section 7, and replace the NOT COMPUTED statement on decays
    with the stability argument.
- Compute the zeugon relic, or state the estimate above as an estimate.
- Rewrite result 2, the Viability paragraph, the Section 8 table, AS-ZEQ and AS-NOTHERM. Two
    possible directions:
  - a two-component dark matter of quasi-particles and zeugons, at a lower Λ_UV;
  - a model change such as ε_mix ≠ 0, which would let the zeugon decay.

**A2. NOTE. The amplitude mode can also decay into two zeugons, so 0.272 is only a partial width.**

Location: S4 lines 483-491 and 644; ledger row DD-AMPW.
- The decay σ → ζζ is open, because m_σ = 0.3985 > 2M_ζ = 0.1656.
- Its width is Γ = (m_σ³/32πF²)·√(1−4r)·(1−4r+12r²), with r = 0.0432. That gives 0.773 Γ(σ→aa) =
    0.210.
- The total width is about 0.482, so Γ/m_σ ≈ 1.21.
- The conclusion is unchanged, and stronger.
- *Fix:* call 0.272 the partial width into two axions, and add the zeugon channel.

**A3. NOTE. "Starts to oscillate at a redshift of a few" understates the redshift.**

Location: S4 lines 346-347.
- With H = H₀√Ω_m (1+z)^{3/2}, the condition H = m_ax gives 1+z = 13.4 (at 27.39H₀) and 17.8 (at
    42.15H₀).
- The condition 3H = m_ax gives 6.4 and 8.6.
- *Fix:* write "of order ten".

**A4. NOTE (constructive). The self-interaction caveat can be closed with a unitarity bound.**

Location: S4 lines 460-462 and 554.
- At 1000 km/s, k = 15.5 GeV and k/M_ζ = 0.004, so only the s-wave contributes.
- Then σ_T ≤ 4π/k², so σ_T/M ≤ 1.2×10⁻⁹ cm²/g, nine orders of magnitude below 1 cm²/g.
- *Fix:* replace "resonant enhancement NOT COMPUTED" with this argument.

### B. Tags against the ledger

**B1. ERROR. S4 says CS-CJTAX was checked in Python only.**

Location: S4 lines 544-548.
- The ledger lists Rust (the closed form) and Python (finite differences of V(θ), agreeing to
    2×10⁻⁵).
- S3 lines 748-749 also says Rust and Python.
- So "Five results" is wrong.
- My own value is 1.9587. The Python check runs on the Rust gap function; my own gap function
    confirms the result.
- *Fix:* remove CS-CJTAX from the list and correct the count.

**B2. WARNING. S4 omits V_min of set A from its one-language list.**

Location: S4 lines 544-549, compared with line 107, lines 166-171 and DD-VAC.
- CS-SETA and S3 lines 747-748 both say that V_min was checked in Rust only.
- S4 uses V_min centrally but does not list it.
- My value is −5.834×10⁻⁵ (extrapolated −5.833×10⁻⁵), so the number is right. The disclosure is what
    is incomplete.
- *Fix:* add V_min to the list.

**B3. WARNING. The window of viable couplings (MC-WINDOW) relies on one language for negative
    statements.**

Location: S2 lines 270-279; S3 lines 35-38, 712-717 and 741; S4 lines 91-94.
- MC-WINDOW is computed in Rust only.
- It asserts absence at ten grid points besides set A: no Dirac-mass instability, and no pairing
    from the contact term alone. No argument is given.
- That breaks the brief's rule and the documents' own rule (S2 lines 39-42; S4 lines 61-63), even
    though the documents disclose it.
- For set A itself, MC-STAB (two languages) and my own computation confirm stability.
- CH-CLOSURE in S3 (completeness of the structure lists, Rust only) is a similar "nothing missing"
    statement.
- *Fix:* add a second language, at least for the four neighbours of set A, or reword these as
    one-language observations.

**B4. NOTE. S3 says the programs "confirm the bound" ⟨⟨D̄⟩⟩ ≤ 2.**

Location: S3 lines 281-283; ledger row CS-KSMAX.
- According to the ledger, the grid values are 2.0012 (Rust) and 2.0122 (Python). Both exceed the
    exact bound 2, and the excess is attributed to quadrature error.
- *Fix:* say so.

**B5. NOTE. The extrapolated critical couplings are not in the ledger.**

Location: S3 lines 567-569; ledger row CH-LIMITS.
- The text quotes 0.25002 and 0.33336, with tolerances 0.004 and 0.005. The ledger statement does
    not contain these numbers.
- *Fix:* add them to the ledger.

**B6. NOTE. A table row has the wrong tag.**

Location: S4 line 108.
- The value 1.959 m_ʊ is tagged CS-SETA, but the ledger says it is claim CS-CJTAX.
- *Fix:* change the tag to CS-CJTAX.

**B7. NOTE. The positivity of ρ_DE is not in the row it cites.**

Location: S4 line 171.
- "ρ_DE positive [R:CI-PLANCK]": the CI-PLANCK row does not state this. It follows from Ω_DE = 1 −
    Ω_m − Ω_r together with flatness.
- *Fix:* tag it [Def] and show the derivation, or add Ω_Λ (or flatness) to the cited row.

**B8. NOTE. "The only unstable pair channel" drops its condition.**

Location: S2 lines 283-285; ledger row CH-COMB.
- The ledger supports this statement only in the Feynman gauge with M_ζ² = 0.0064.
- S3 lines 586-588 states that condition.
- *Fix:* add the condition to S2.

### C. Consistency between documents

**C1. NOTE. S4 mixes CJT and HS values in the quasi-particle scenario.**

Location: S4 lines 115-117, compared with lines 379 and 428-431.
- S4 says that F and M_ζ are taken from CJT.
- The quasi-particle scenario uses M_ζ from HS (3875 GeV = 0.08282Λ_UV) but F from CJT (2250 GeV).
- The stated rule would give M_ζ = 1.721F = 3872 GeV, a difference of 0.07 per cent.
- *Fix:* state which ratios Section 6 uses.

**C2. NOTE. The sign of the axion field differs between documents.**

Location: S2 line 436 and S4 lines 208-210.
- S2 writes a_ax = f_ax θ_ax. S4 writes a_ax = Fψ with ψ = −θ_ax.
- S4 acknowledges this, but the sign flip is unnecessary.
- *Fix:* use one sign throughout.

**C3. NOTE. Symbols silently change meaning across documents.**

| symbol | meaning in S2 or S3 | meaning in S4 |
|:--|:--|:--|
| C | charge-conjugation matrix (S2 line 666) | adiabatic constant (line 648) |
| p | Euclidean momentum (S3 line 912) | pressure (line 663) |
| ρ | modulus of the pair field (S2 line 351, S3 line 950) | energy density (line 663) |
| s | s(k) (S3 line 924) | entropy density (line 671) |
| w | weight w(k) (S3 line 264) | equation of state (line 661) |
| M | a generic mass (S3 line 917) | quasi-particle mass (line 637) |
| t | ln k² (S3 line 922) | time (line 647) |
| U | PQ rotation matrix (S2 line 685) | Yukawa potential (line 677) |
| J | O(4) spin (S3 line 958) | Bessel function J_{1/4} (line 649) |
| Γ | Dirac matrix (S2 line 688) | Gamma function and decay width (lines 644, 649) |

In addition, κ_4f and λ_ζ in S2 become κ and λ in S3 and S4.

*Fix:* use one meaning per symbol across the series, or flag each change in the symbol tables.

**C4. NOTE. Some symbols have several meanings within one document.**

These are declared in the symbol tables, but the brief requires one meaning per symbol per document:
- S2: Δ has two meanings (line 702), and so does J (line 671).
- S3: Δ has three meanings (line 933); J^P and J are distinct quantities (lines 937 and 958).

**C5. NOTE. S4 lacks the Higgs-phase caveat for "superfluid".**

Location: S4 lines 82 and 607.
- S2 (lines 380-385 and 635) and S3 (lines 86-89) note that the phase is strictly a Higgs phase. S4
    does not.

### D. Self-containment and pedagogy

**D1. WARNING. S4 Section 2 uses terms it never defines.**

Location: S4 lines 81-98 and 110-117. None of the following is defined in S4 or in its Appendix A
    (lines 558-612):
- what the CJT, HS and KS methods are (lines 84-85);
- the Feynman and Landau gauges (line 93);
- the dynamical Dirac mass (line 94);
- the O(4) spin meant by "spin three" (line 95);
- the constant-gap vacua and the momentum-dependent kernel (line 96);
- the gap equation and the ladder truncation (line 97);
- the projected coupling K (line 111).

*Fix:* add short definitions. S2 lines 219-245 and 265-268 have suitable text.

**D2. NOTE. The CPL fit is not specified.**

Location: S4 lines 331-336.
- The text does not give the fit range in a, the sampling, or the convention for the asymmetric
    error on w_a.
- My fits give different minima depending on the range:

| fit range | smallest diagonal χ² | at (F/M_Pl, m_ax/H₀) | other values |
|:--|:--|:--|:--|
| a ∈ [0.5, 1] | 3.02 | (1.5, 2) | – |
| a ∈ [1/3, 1] | 4.13 | (5, 1.5) | 4.16 at (1.5, 2); 5.23 for F ≤ M_Pl |
| a ∈ [0.25, 1] | 4.61 | (5, 1.5) | – |

- At (2, 2) the ledger gives (w₀, w_a) = (−0.639, −0.552). My a ∈ [1/3, 1] fit gives (−0.643,
    −0.543).
- So the quoted 4.04 and 4.95, and even where the minimum lies, depend on an unstated choice.
- *Fix:* state the fit range, sampling and error convention.

**D3. NOTE. S3 does not define "Fierz rearrangement".**

Location: S3 lines 249-250 and 606-610. S2 defines it at lines 196-197.

**D4. NOTE. The phase of the pair field is called "a massless field".**

Location: S4 line 88.
- One phase is eaten by the zeugon, and the other gets a mass from m_ʊ.
- *Fix:* reword.

**D5. NOTE. M_ζ is used before it is defined.**

Location: S2 line 265 uses M_ζ; Section 6.4 (lines 389-402) defines it.

**D6. NOTE. The breaking-pattern formula omits one identification.**

Location: S2 lines 357-369 and 548.
- The formula does not show that −1₂ ∈ SL(2,C) is identified with the element (π, π) of A3 and D3.
    Only the text describes this.
- *Fix:* show the extra quotient in the formula, or state that the displayed group does not act
    faithfully on the fields.

### E. Honesty

**E1. WARNING. The S2 introduction and summary leave out the assumptions behind condensation and
    stability.**

Location: S2 lines 15-26 and 547.
- These lines state condensation and stability without:
  - the ladder truncation [A:AS-LADDER], which appears only at line 234;
  - the restriction to J ≤ 2 [A:AS-JMAX], which appears only at line 301;
  - [A:AS-MASSBG], which S2 never mentions, although MC-STAB depends on it for HS and KS.
- Row 547 also omits "J ≤ 2", which CH-COMB requires.
- S3 is adequate here, because its lines 752-758 list the assumptions.
- *Fix:* add the three assumption tags at these places in S2.

**E2. NOTE. The bound m_ax > 27.4H₀ is stated without its condition.**

Location: S4 lines 41-43 and 507.
- The text omits "for a constant pair amplitude", which DD-FMAX and lines 342-346 include.
- The term −½p²ΣΣ' in the Pagels-Stokar formula (S2 lines 247-252) is positive for a decreasing
    Σ(p). So for a momentum-dependent amplitude, F is not bounded by 0.07401 in general.
- For set A the bound is 42.15H₀, so the benchmark conclusion holds. The general statement does not
    follow.
- *Fix:* add the qualifier.

## 4. Verdicts

**S2: ACCEPTED WITH REVISIONS.**
- Required: E1, B3 (lines 270-279) and B8.
- Recommended: state the dark charge conjugation C' (A1), and fix D5, D6, C3 and C4.

**S3: ACCEPTED WITH REVISIONS (minor).**
- Required: B3 (lines 35-38, 712-717 and 741), B4 and B5.
- Recommended: D3, C3 and C4.

**S4: NOT ACCEPTED in its present form.**

The numerical work is sound. I independently reproduced the quasi-particle freeze-out, which gives
    Ωh² = 0.1201 at the benchmark, and the vacuum energy, misalignment, g*, dark radiation and the
    quintessence scan.

The verdict is driven by A1. Headline result 2 rests on AS-ZEQ, which the model's own exact charge
    conjugation and its couplings appear to violate: the zeugon is stable, and on my estimate its
    relic is about ten times the observed density at the benchmark.

- Required: A1, B1, B2, B3 (lines 91-94), D1 and E2.
- Recommended: A2, A3, A4, B6, B7, C1, C2, C5, D2 and D4.

Once A1 is resolved and these changes are made, I expect S4 to be acceptable.
```

# 3. Resolution of the findings

Revision 6 of the dark-matter document `docs/stage4_dmde.md` (S4) answers findings A1, A2, A4, B1, B2 and C1; revision 5
of the three documents had answered the first part of A1. New checks were run before the text that uses them was
written: the checks ZR01 to ZR13 of the programs of the zeugon relic, in Rust (with CVODE), in the Wolfram Language
(with IDA) and in Python, whose results are the ledger entries with names that begin with ZR. Revision 7 of S4 answers
findings A3, B3 (for S4), B6, B7, C2, C5, D1, D2, D4 and E2. Its new checks were also run before the text: the window of
couplings recomputed in Python (MP11-py), the onset of oscillation (DE11 in Rust, WD14 in the Wolfram Language), the
range of the CPL fit (DE12, WD15) and the whole quintessence scan repeated in the Wolfram Language (WD16). Revision 6
of the model document (S2) answers its findings B3, B8, C4, D5, D6 and E1, and revision 6 of the condensation
document (S3) its findings B3, B4, C3, C4 and D3; finding B5 was answered in the ledger, and finding C3 for S2 and S4
by revision 7.1 of S4. With these, every finding of the audit is answered.

| item | resolution |
|:--|:--|
| A1 (i) | Revision 5: S2 (Section 6) and S4 (now Section 7) state the dark charge conjugation. It is a symmetry of the Lagrangian with the zeugon odd [C:SP-CPARITY]; followed by a zeugon gauge rotation it leaves the paired vacuum invariant, with the axion even [C:SP-CVAC]; and the zeugon is the lightest odd state, so it is stable [C:SP-ZSTABLE]. The bound on the thermal history of the axion scenario became $T_{\rm d}\le M/154$, as the reviewer computed [C:SP-ZRELIC] [A:AS-NOTHERM]. |
| A1 (ii) | Revision 6, S4 Section 7: the zeugon relic is computed at tree level in the effective theory of the condensed phase [A:AS-TREE]. With the reviewer's input, the s-channel cross-section at threshold, $1.97\times10^{-27}$ cm$^3$/s, taken as a constant, the Rust program gives $\Omega_\zeta h^2=1.2147$ at the benchmark, against the reviewer's $1.22$ (check ZR06-rs). The full tree-level annihilation, with the exchange of the odd amplitude mode in the t- and u-channels and the temperature dependence of the thermal average, gives $0.6736$ [C:ZR-NOCONV], and the conversion of zeugons into axions on the relic quasi-particles lowers it to $0.2260$ [C:ZR-CONV]. At every mass at which the quasi-particles alone give the observed density the zeugons add $0.22$ to $0.24$, so at tree level the quasi-particles alone cannot be the dark matter [C:ZR-QPONLY]. Result 2, the Viability paragraph and the table of Section 8 now state the first direction that the reviewer named, a two-component dark matter of quasi-particles and zeugons at a lower cutoff: quasi-particles of $3.86$ to $7.24$ TeV, with zeugons about two thirds of the density [C:ZR-TWOCOMP]. The assumption AS-ZEQ was removed from the ledger. The reactions through the anomaly of the Peccei-Quinn symmetry with two zeugons [C:SP-ANOMDARK] are NOT COMPUTED, and S4 says so. |
| A2 | Revision 6, S4 Section 7: the widths of the amplitude mode $s_{\rm amp}$ into two axions and into two zeugons are $0.2717$ and $0.2100$ in units of the cutoff, and the total width is $1.209$ times the mass, as the reviewer found [C:ZR-WIDTHS]; the two partial widths have their own symbols, $\Gamma_{\sigma,\rm ax}$ and $\Gamma_{\sigma,\zeta}$. |
| A4 | Revision 6, S4 Section 6, new paragraph "A bound from unitarity": at 1000 km/s the s-wave allows at most $6.2611\times10^{-9}$ cm$^2$/g for two quasi-particles at the two-component benchmark ($1.218\times10^{-9}$ cm$^2$/g at the mass of the quasi-particles alone, the reviewer's case), and $3.4876\times10^{-7}$ and $4.3683\times10^{-8}$ cm$^2$/g per unit zeugon mass for two zeugons and for a zeugon on a quasi-particle, with $k_{\rm cm}/M_\zeta$ between $1.67\times10^{-3}$ and $4.0\times10^{-3}$ [C:ZR-UNIT]. The paragraph states why the s-wave dominates for an interaction of short range; the exchange of the massless axion between two quasi-particles has an infinite range, and its contribution beyond the s-wave is NOT COMPUTED. The sentence on a resonant enhancement is gone. |
| B1 | Revision 6, S4 Section 9: the axion mass of the momentum-dependent CJT amplitude is stated as checked in Rust and in Python, and it is no longer counted among the results checked in one language only [C:CS-CJTAX]. |
| B2 | Revision 6, S4 Section 9: the condensation energy $V_{\rm min}$ of set A and the total coupling $K$ of HS, which the ledger entry CS-SETA records as checked in Rust only, are added to that list, which now counts six results [C:CS-SETA]. |
| A3 | Revision 7, S4 result 3 and Section 5: in flat $\Lambda$CDM with radiation an axion of mass $27.39\,H_0$ ($42.15\,H_0$) has $H=m_{\rm ax}$ at $1+z=13.33$ ($17.77$) and $3H=m_{\rm ax}$ at $6.40$ ($8.54$); released at rest it first passes the minimum at $1+z=4.73$ ($6.32$) and passes it 8 (12) times before today [C:DD-OSC]. The reviewer's $13.4$ assumed matter alone. |
| B3 (S4) | Revision 7, S4 Section 9: the window of couplings around set A is computed in Rust and recomputed in Python, and all eleven viable points agree [C:MC-WINDOW]; the list of results checked in one language now has five entries. |
| B6 | Revision 7, S4 Section 2: the axion mass $1.959\,m_\mho$ in the table carries the tag CS-CJTAX [C:CS-CJTAX]. |
| B7 | Revision 7, S4 Section 3: the cited claim now states that the data agree with a spatially flat universe [R:CI-PLANCK], and the positivity follows, $\Omega_{\rm DE}=1-\Omega_{\rm m}-\Omega_{\rm r}=0.68491>0$ [C:DD-RHODE]. |
| C2 | Revision 7: S4 adopts the sign of S2, $a_{\rm ax}=f_{\rm ax}\theta_{\rm ax}$, so $\psi=\theta_{\rm ax}=\pi/2-\theta$. Its Section 7 was brought to the same sign, which also removed a second inconsistency: the eaten phase was defined as $F$ times the common phase of the pair fields but entered the formulas with the opposite sign. The factor of the Ward identity is $+i$ per longitudinal zeugon for the zeugon field of S4 and $-i$ in the programs, whose zeugon field is its negative [C:ZR-EQUIV]. No rate changes. |
| C5 | Revision 7, S4 Section 2 and Appendix A: the pair carries the zeugon charge, a gauge symmetry cannot be broken spontaneously in the strict sense [R:LIT-ELITZUR], and the paired phase is strictly a Higgs phase, called a superfluid by common usage. |
| D1 | Revision 7, S4 Section 2, new paragraph "How the condensate is computed", and Appendix A: the self-energy, the gap equation, Euclidean momenta, the CJT, HS and KS methods, the momentum-dependent kernel, the projection onto a constant pair amplitude and the projected coupling $K$, the constant-gap vacua, the ladder truncation [A:AS-LADDER], the Feynman and Landau gauges, the dynamical Dirac mass and the O(4) spin. |
| D2 | Revision 7, S4 Section 5: unweighted least squares on the 32 of 400 output points with $a\ge1/3$; the upper error of $w_a$ when the fitted $w_a$ lies above $-0.86$. The smallest indicator is $3.00$, $4.04$ and $4.59$ for the ranges $a\ge1/2$, $1/3$ and $1/4$ ($3.14$, $4.95$ and $6.24$ for $F\le M_{\rm Pl}$), and its position moves with the range, as the reviewer found [C:DD-CPLFIT]. |
| D4 | Revision 7, S4 Section 2: the common phase of the two pair fields is absorbed by the zeugon, and half their difference is the axion phase, which $m_\mho$ makes light. |
| E2 | Revision 7, S4 result 3, Section 5 and Section 8: the bound $27.39\,H_0$ holds for a constant pair amplitude, and $42.15\,H_0$ for set A [C:DD-FMAX]; Section 5 gives the Pagels-Stokar formula [R:LIT-PAGELS] and lists the bound for every momentum-dependent amplitude under NOT COMPUTED. |
| B3 (S2, S3) | Revision 6 of S2 (Section 9) and of S3 (Section 9): the window of couplings and, in S3, the completeness of the lists of Dirac structures are no longer counted among the results checked in one language. Python recomputes the four requirements of the window at its eleven viable points and finds all eleven viable [C:MC-WINDOW]; it projects the kernel applied to every structure of each of the twelve channels onto the structures of its list, with the largest residual $6.4\times10^{-16}$ of the size of the integrand, against $1.7\times10^{-2}$ for a control list without one structure [C:CH-CLOSURE]. |
| B4 | Revision 6, S3 Section 4: the bound $\langle\!\langle\bar D\rangle\!\rangle\le2$ is tagged as a derivation, and the text states the largest values on the grids, $2.0012$ (Rust) and $2.0122$ (Python) at $\Delta=10^{-4}$, $M_\zeta=0$, above the exact bound by the error of the quadrature at $p=k$ [C:CS-KSMAX]. |
| B5 | Ledger: the statement of CH-LIMITS contains the extrapolated critical couplings $0.25002$ (Feynman) and $0.33336$ (Landau) and the tolerances $0.004$ and $0.005$ of the check [C:CH-LIMITS]; S3 already quoted them. |
| B8 | Revision 6, S2 Section 6.2: the spin-zero doublet needs the smallest coupling in both gauges, and in set A, in the Feynman gauge with $M_\zeta^2=0.0064$, it is the only mixed-species channel of O(4) spin up to two in which the vacuum without a condensate is unstable, with the leading eigenvalue $1.197$ against at most $0.327$ [C:CH-COMB]. |
| C3 | Revision 7.1 of S4, Appendix B: the rows of $C$, $p$, $\rho$, $s$, $w$, $M$, $t$, $U(r)$, $J_{1/4}$ and $\Gamma(\cdot)$ say which of the meanings of the other documents the letter does not have in S4, and the row of $\kappa$, $\lambda$ gives the labelled forms; revision 6 of S3, Appendix B, gives $\kappa_{\rm 4f}$ and $\lambda_\zeta$. No letter was renamed: each has one meaning within each document. |
| C4 | Revision 6 of S2 and S3, Appendix B and the text: $\Delta$ has one meaning, the pair field, constant in the vacua of HS and KS, where its value is their pair amplitude; spin and parity are written $0^+$ and $0^-$ without a letter, so $J$ is only the O(4) spin; S3 calls $K$ the projected coupling everywhere. |
| D3 | Revision 6, S3 Section 4 and Appendix A: the Fierz rearrangement is defined where it is first used. |
| D5 | Revision 6, S2 Section 6.1: $M_\zeta$ is defined where it is first used, as the mass that the zeugon acquires in the paired vacuum by the Higgs mechanism (Section 6.4), determined by the programs together with the pair amplitude [C:CS-EFT] [C:CS-SETA]. |
| D6 | Revision 6, S2 Section 6.3 and Section 9: the formula displays the group before the identification of $-1_2$ with the rotation by $\pi$ of A3; the group that acts faithfully on the fields is its quotient by the $\mathbb Z_2$ that this element generates. |
| E1 | Revision 6, S2 items 2 and 4 of Section 1, Section 6.2 and the summary of Section 9: the condensation and its stability are stated with their assumptions, the ladder truncation [A:AS-LADDER], the neglect of channels of O(4) spin three and more [A:AS-JMAX], and the momentum-dependent kernel in the background of HS and KS for their stability against a Dirac mass [A:AS-MASSBG]. |
| C1 | Revision 6, S4 Section 2, paragraph "Which method is used where": the axion scenario takes $F$ and $M_\zeta$ from CJT; the scenario of quasi-particles and zeugons (Sections 6 and 7) takes every quantity from the HS vacuum of set A, with $M_\zeta/F=1.720721$ and $M/F=4.139804$ [C:ZR-COUPL], so that its decay constant is $F=M/4.1398$ [C:ZR-BENCH]. |

**All findings answered.** Every finding of the reviewer's report has a row in the table above, which names the
revision and the place of the answer.
