---
title: "Independent audit of the Stage 2 and Stage 3 documents, round 2"
subtitle: "The report of a separate reviewer, who was told to read only the two documents and the claims ledger, and how each finding was resolved"
date: "2026-12-07"
gate: process
---

# 1. How the audit was made

The author's rule E5 requires an independent audit by a reviewer who sees only the text and the claims ledger.
Round 2 audited revision 2 of the two documents, as committed in 336f59f. The reviewer was a separate agent with no
access to the conversation in which the documents were written. As Section 1 of its report states, it read only
`docs/stage2_model.md`, `docs/stage3_condensation.md` and `ledger/claims.csv`, redid every derivation by hand, and
opened no program, figure or other report. Its report follows in Section 2. The words are unchanged; only the title
line was replaced by the heading of Section 2, and long lines were broken so that they fit the page. Line numbers in
the report refer to the audited files. Section 3 records how each finding was resolved.

The reviewer had been told that it may read exactly these three files and nothing else, and that the only file it
may write was the file of this record, into which it wrote its report; the writer then built this record around that
report. Only these instructions limited the reviewer: it had the general tools of its environment. The record of its
run shows that it read the three files and no other, ran no command of the shell and wrote no other file. Like every agent of its environment, it also received, besides the instructions of the audit, the general
instruction files of that environment: two files of rules for writing program code, and a two-line index of the
notes kept on the project, which names the notes and their subjects but does not contain them.
It ran for about 13 minutes.

*Correction of 2026-12-08.* Until this correction, the title of this record said that the reviewer saw only the two
documents and the claims ledger; it also received the general instruction files of its environment. The writer had described the reviewer from the instructions that the writer gave it, without checking the record
of its run or what else the environment gives every agent.

# 2. The reviewer's report, verbatim

```
## 1 Scope

Files read (and no others): `docs/stage2_model.md` (477 lines), `docs/stage3_condensation.md` (657
    lines),
`ledger/claims.csv` (71 claims). Every derivation below was redone by hand. Line numbers refer to
    the files as read.
No program, figure or other report was opened. Labels: ERROR = wrong statement or tag that does not
    support its
sentence on a substantive point; WARNING = misleading, overstated, unsupported or rule-violating;
    NOTE = minor.

## 2 What I checked and found correct

- **Measure and loop integrals** (S3 l.86-93): $d\mu=k^2dk^2/16\pi^2$ (after the angular integral);
    closed forms of
  $\tilde I$, $\tilde I_2$, $\mathrm{Loop}$ re-derived exactly, including
      $\int_0^1x\ln(1+a/x)dx=\tfrac12[\ln(1+a)+a-a^2\ln(1+1/a)]$;
  $\mathrm{Loop}'=4\mathcal I$, $\tilde I'=-\tilde I_2$; S2 l.223 form of $\mathcal I_2$ agrees with
      S3.
- **Angle average** (S3 l.95-101):
    $\tfrac2\pi\int\sin^2\vartheta/(a-b\cos\vartheta)=2/(a+\sqrt{a^2-b^2})$ with $b^2=4p^2k^2$; massless
    limit $1/\max(p^2,k^2)$; weight normalized.
- **Critical contact coupling** $G_c=4\pi^2/\Lambda^2$, $\kappa_c=1$. I also checked the
    normalization independently:
  the scalar pair forms two Dirac-like fermions (1L,2L) and (1R,2R) of mass $\Delta$, giving
      $\Delta=G\cdot4\Delta\mathcal I$
  and the factor 4 in Loop, consistent with $c_S=c_P=1$.
- **CJT stationarity** (S3 l.134-143): all three derivatives, the combined factor
  $8(k^2-\Sigma^2)(k^2+\Sigma^2)^{-2}[\Sigma-\mathcal Ks]$, the value on shell, and its sign.
- **HS identity** (S3 l.168-171): completing the square with $\Delta\to\Delta+G\Phi$ gives
    $+G\Phi^\dagger\Phi$. $dV_{\rm HS}/d\Delta$ and
  $V''_{\rm HS}=16\Delta^2\mathcal I_2$ at the root are correct, and so is $m_\sigma=2\Delta$ with
      $Z_\Delta=2\mathcal I_2$.
- **KS potential**: rebuilt from $V_{\rm CJT}$ at $\Sigma=\Delta$ (all three terms, including the
    $\langle\!\langle\bar D\rangle\!\rangle$ normalization);
  $dV_{\rm KS}/d\Delta^2=(\tilde I+2\Delta^2\tilde I')(1-K\tilde I)/4\pi^2$; $V_{\rm KS}=V_{\rm HS}$
      at $K\tilde I=1$. The KSBOUND numbers are
  correct: $V_{\rm KS}(0.5)=+8.2\times10^{-4}$ and $V_{\rm KS}(5)=-2.3\times10^{-2}$.
- **Critical lines**: CJT, by solving the Euler equation $(x^2f')'=-\lambda f$ with the UV boundary
    condition:
  $\kappa_c=(s_++1)^2=\tfrac14(1+\sqrt{1-4\lambda})^2$, which gives 0.666 at $\lambda=0.15$.
      Constant gap:
  $\langle\!\langle\bar D\rangle\!\rangle\to\int\!\!\int dx\,dy/\max=2$, so $\kappa_c=1-2\lambda$
      (Feynman) and $1-\tfrac32\lambda$ (Landau). The difference between
  the two lines is $(1-\sqrt{1-4\lambda})^2/4\ge0$. Landau factor:
      $\gamma_\mu\gamma_\nu(\delta_{\mu\nu}-\hat q_\mu\hat q_\nu)=4-1=3$, so the factor is $\tfrac34$.
  The massless limits $\tfrac14$ and $\tfrac13$ hold. On the grid, $0.861\times0.3=0.258$ and
      $1.148\times0.3=0.344$, which is the stated
  "3 per cent". Sets R and Z and the excluded point (0.8,0.10) agree with the lines: $0.45+0.45<1$
      (R, Landau), $0.6<1$ (Z), and $1-2(0.1)=0.8$.
- **Set Z scaling**: $3.58\times10^{-3}\,e^{\pi/\sqrt{0.2}}=4.03$. The ratio $0.2328/0.00358=65$.
- **Numbers from closed forms**: HS set A gives $F=0.04812$ from $\Delta=0.1992$ and $V_{\rm
    min}=-5.54\times10^{-5}$; KS gives $F=0.04630$; Landau HS gives
  $K=1/\tilde I(0.1506^2)=1.0945$; every $M_\zeta=\pi\sqrt{2\lambda}\,F$ in the tables (A: 0.08276,
      0.08282, 0.07967; R CJT: 0.06446);
  $\alpha_\zeta=\pi\lambda/2=0.236$. "A quarter smaller" (0.75), "25 %" and "4 %" also check out.
- **Nambu two-mass spectrum** (S3 l.470): rebuilt from
    $H=\begin{pmatrix}m_1\sigma_z&\Delta\sigma_x\\\Delta\sigma_x&m_2\sigma_z\end{pmatrix}$, with the
    correct limits; the expression for $P$;
  the linearized $\tfrac14\partial_{m_{1,2}}L$ including the signs of $\Delta^2(m_1-m_2)/A^2$; the
      normalizations $\tfrac18\partial_\Delta L$ and $\tfrac14\partial_mL$ at $\Delta=0$ or $m=0$.
- **Higgs mass**: the Euler-Lagrange equation for $\mathcal Z_\nu$ with its sign, the right side
    $-2g^2q^2Z\rho_0^2\mathcal Z^\nu$, $M^2=g^2q_\Delta^2F^2$, and
  $g^2=4\pi\alpha_\zeta=2\pi^2\lambda$. This is consistent with a vector/axial decomposition of the
      ζ charge on the
  (1L,2L) pair: the axial part is ½, and the pair charge is 1.
- **Axion**: $V''_{\rm ax}(\pi/2)=16\Delta^2m^2\mathcal I_2(\Delta^2+m^2)$, giving $m_{\rm
    ax}/m=2\sqrt{\mathcal I_2(\Delta^2+m^2)/\mathcal I_2(\Delta^2)}$. $\theta=\pi/2$ is a minimum, and
  $\theta=0$ gives $|\Delta\mp m|$ (the same as BDGP). For a constant gap,
      $16m^2J_\Sigma/F^2=16m^2\Delta^2\mathcal I_2/(4\Delta^2\mathcal I_2)=4m^2$, so $m_{\rm ax}=2m$.
  The identification $\varphi=\pm\theta_{\rm ax}$ was checked with an explicit PQ rotation (the mass
      phase becomes $e^{-i\theta_{\rm ax}}$, and
  $E^2=(\Delta\pm m\sin\theta_{\rm ax})^2+m^2\cos^2\theta_{\rm ax}$). Also
      $\Delta_S=-2v\cos\theta_{\rm ax}$, $\Delta_P=2iv\sin\theta_{\rm ax}$, and $f_{\rm ax}=F$ given
      $\rho^2=2v^2$ (see D4).
- **Pagels-Stokar formula**: it reduces to $4\Delta^2\mathcal I_2$ for a constant gap ($N_c=1$).
- **Stage 2 algebra**: $\gamma^{\rm ch}=\mathrm{diag}(-1,-1,1,1)$;
    $\gamma^2\gamma^0=\mathrm{diag}(\sigma_2,-\sigma_2)$; $C=\mathrm{diag}(E,-E)$;
    $\mathsf{Sing}=\mathrm{diag}(-E,-E)$; the
  pair-operator expansions; $M^{\mathsf T}EM=E$, which gives Lorentz invariance; parity, with
      $\Delta_{\rm LL}\leftrightarrow\Delta_{\rm RR}$ (sign +);
  $|\Delta_S|^2+|\Delta_P|^2=2(|\Delta_{\rm LL}|^2+|\Delta_{\rm RR}|^2)$; the spin-zero part of the
      Fierz identity in Weyl form (coefficient 2 on each LL and RR piece).
- **Charge table** (all four rows from the stated actions); $2Q_\zeta=Q_D+3Q_{D3}$; $\det=-8$
    (computed explicitly); $a=b=\pi$ is the identity.
  Pair charges (1,0,±2,0); mass-term charges. The heavy-zeugon contact term is
      $+(2g^2/M^2)J_1\!\cdot\!J_2$ (sign checked).
- **Anomaly traces** over $(\psi_{1L},\psi_{1R}^c,\psi_{2L},\psi_{2R}^c)$: ζ=(2,−2,−1,1),
    PQ=(1,1,1,1), A3=(1,1,−1,−1), D3=(1,−1,−1,1). These give
  $\mathrm{Tr}\zeta^3=\mathrm{Tr}\zeta=0$, $\mathrm{Tr\,PQ}\zeta^2=10$, $\mathrm{Tr\,A3}\zeta^2=6$,
      $\mathrm{Tr\,D3}\zeta^2=0$, $\mathrm{Tr\,PQ}=4$, $\mathrm{Tr\,A3}=0$, and $3\cdot10-5\cdot6=0$.
      The unbroken A3 and D3 have no
  pure 't Hooft anomalies (Tr A3³, Tr A3 D3², Tr A3² D3, Tr D3³ are all 0), which is consistent with
      a fully gapped spectrum. But see A1.
- **Particle-particle / particle-antiparticle strengths**: (−4, −1, +2) and (+4, +1, −2). The ratio
    of the mass channels is $2\lambda$ and $\lambda/2$.
  ρ_ζ = 116/101.
- **No suggested connection to Standard Model neutrinos.** Stage 2 l.47-49 mentions them only to
    deny any relation. Stage 3 does not mention them.

## 3 Findings

### A. Derivations

- **A1 ERROR — false anomaly statement** (S2 l.368-369; ledger MA-ANOM2). "the traces linear in
    $Q_\zeta$ with two
  global generators" vanish is false. Over the Weyl fields above,
      $\mathrm{Tr}\,\zeta\,\mathrm{D3}\,\mathrm{PQ}=2+2+1+1=6$ and
  $\mathrm{Tr}\,\zeta\,\mathrm{D3}\,\mathrm{A3}=2+2-1-1=2$. These are vector-vector-axial triangles,
      $2v_1v_2a$ per Dirac field. Only $\mathrm{Tr}\,\zeta X Y$ with
  $X,Y\in\{\mathrm{PQ},\mathrm{A3}\}$ and $\mathrm{Tr}\,\zeta\,\mathrm{D3}^2$ vanish. Gauge
      consistency is not affected, because these are not gauge
  anomalies, but the sentence and the ledger statement are wrong.
  Fix: "Tr ζX² = 0 for X = D3, PQ, A3 and Tr ζ PQ A3 = 0; Tr ζ D3 PQ = 6, Tr ζ D3 A3 = 2". Correct
      MA-ANOM2 and its checks to match.
- **A2 WARNING — verbal signs of the CJT terms** (S3 l.130-132). The formula is right, but the words
    have the wrong signs. With
  $S_0^{-1}=i\slashed k$ and $S^{-1}=i\slashed k+\Sigma$:
      $-\mathrm{Tr}\ln(S_0^{-1}S)=+\mathrm{Tr}\ln(S^{-1}S_0)>0$, while the written first term is
      negative; and
  $\mathrm{tr}(S_0^{-1}S-1)=-4\Sigma^2/(k^2+\Sigma^2)<0$, while the written second term is positive.
      The words match the formula only if "Tr" carries the
  fermion-loop minus sign, and that is not stated. Fix: "first term $-\mathrm{Tr}\ln(S^{-1}S_0)$,
      second term
  $-\mathrm{Tr}(S_0^{-1}S-1)$ (fermionic signs)", or define Tr as including the fermion sign.
- **A3 WARNING — the gauge comparison is not a consistent $R_\xi$ comparison** (S3 l.77-84, 558-563;
    S2 l.229-231). For a
  Higgsed zeugon the propagator $[\delta-(1-\xi)\hat q\hat q]/(q^2+M_\zeta^2)$ with ξ = 0 or 1 comes
      with a would-be Goldstone (θ₊) of mass²
  $\xi M_\zeta^2$, which couples to the fermions. The ladder drops it. In addition, $A(p)=1$ is
      self-consistent in the rainbow only in the Landau gauge;
  in the Feynman gauge it is an extra approximation. Fix: state both omissions inside AS-LADDER and
      in Section 9, so the reader
  knows that "holds in both gauges" is a test within a truncation, not a gauge-invariance check.
- **A4 NOTE** (S3 l.229-231). "It has the same stationary point as the HS potential": for constant
    $K$, $V_{\rm KS}$ has a second stationary
  point where $\tilde I+2\Delta^2\tilde I'=0$, at $\Delta\approx0.74\Lambda_{\rm UV}$ (by hand:
      $\tilde I-2x\tilde I_2\approx0$ at $x=\Delta^2\approx0.55$). Fix: "the HS stationary point is also
      stationary
  for KS; KS has a further (maximum) point near $0.74\Lambda$, inside the search range".
- **A5 NOTE** (S3 l.86). "$d^4k/(2\pi)^4=k^2dk^2/(16\pi^2)$" holds only for an integrand that does
    not depend on angle. Fix: add "for angle-independent integrands".
- **A6 NOTE** (S2 l.302, S3 l.252-253, 385). The Higgs mass needs only the phase part of the kinetic
    term ($\tfrac12F^2(\partial\phi-gq\mathcal Z)^2$), which
  the Pagels-Stokar formula fixes. AS-DERIV (the coefficient of the modulus) is not needed for
      $M_\zeta$; it is needed only for $m_\sigma$. Fix: move the AS-DERIV tag to the $m_\sigma$
      statements.
- **A7 NOTE** (S3 l.413). The definition "symmetric traceless tensor of rank J" contradicts the
    antisymmetric set J2a in the same sentence. Fix: "irreducible
  O(4) tensor of rank J (for J = 2, symmetric traceless J2s and antisymmetric J2a)".

### B. Claim-ledger consistency

- **B1 ERROR — MA-PQROT sign** (S2 l.158-159). The text has $U^{\mathsf T}\mathsf{Sing}\,U=\cos
    2a\,\mathsf{Sing}+i\sin 2a\,C$, the ledger has $-i\sin 2a\,C$.
  By hand with the document's $U=e^{+ia\gamma^{\rm
      ch}}=\mathrm{diag}(e^{-ia},e^{-ia},e^{ia},e^{ia})$ and $C=\mathrm{diag}(E,-E)$, the upper block is
      $-e^{-2ia}E$, which equals
  $(-\cos 2a+i\sin 2a)E$. So the text is right and the ledger statement (or the convention of its
      checks) is wrong.
  Fix: correct MA-PQROT and check that the checks MA04 use $U=e^{+ia\gamma^{\rm ch}}$.
- **B2 ERROR — MA-SAMESP cited for the contact term** (S2 l.311-312: "and the contact term couples
    only the mixed pair
  [C:MA-SAMESP]"). MA-SAMESP covers only zeugon charge products. Fix: tag the clause [Def] with its
      one-line
  argument (the operator contains one $\mho_1$ and one $\mho_2$ field and their conjugates), or cite
      MA-FIERZSP/FIERZALL.
- **B3 ERROR — MA-ANOM2 is itself false** (see A1). Both S2 l.359 and l.369 cite it.
- **B4 WARNING** (S2 l.249-251). "in all three methods and in both gauges, and its energy lies far
    below that of a vacuum
  with a dynamical mass … [C:MC-STAB][C:MC-MASSPH]". MC-MASSPH compares energies for CJT only. Fix:
      "…; in the CJT method its
  energy lies far below …".
- **B5 WARNING** (S2 l.252-253). "for the larger zeugon coupling λ_ζ = 0.3 … such couplings do not
    give a superfluid
  [C:MC-STAB][C:MC-MASSPH]". MC-STAB covers only κ = 0.45 and κ = 0 at λ = 0.3. The sentence is a
      negative claim about all κ. Fix: "for
  sets R (κ = 0.45) and Z (κ = 0) at λ = 0.3 …". The same applies to S2 l.23 ("but not for larger
      zeugon couplings").
- **B6 WARNING** (S2 l.196). "$|\Delta_S|^2+|\Delta_P|^2=2(\dots)$ [C:MA-EXPLICIT]": the ledger
    states only the block forms. Fix: retag [Def].
- **B7 WARNING** (S3 l.296). "in the Landau gauge there is no CJT gap either [C:CH-GAUGE]": CH-GAUGE
    is a linear-stability result
  on a grid ($s_c=1.148$). It does not rule out a nonlinear solution. Fix: "the normal vacuum is
      linearly stable in the Landau gauge
  ($s_c=1.148$), so no CJT gap bifurcates".
- **B8 WARNING** (S3 l.524-527). The negative claim "HS and KS do not condense there" rests on
    MC-WINDOW, which is Rust only and violates the
  two-language rule, plus CS-CONSTCRIT. The point lies exactly on the line $\kappa_c=0.8$, so
      non-condensation also needs $M_\zeta>0$ (which lowers $K$). This is not stated.
  In the Landau gauge even the CJT method fails there ($\kappa_c^{\rm
      CJT,L}=(1+\sqrt{0.7})^2/4=0.843>0.8$), which is not mentioned. Fix: add a second-language
  check to MC-WINDOW or rephrase as "lies on the constant-gap critical line".
- **B9 WARNING** (S3 l.458-460, S2 l.244-245). "The contact term contributes to no diagonal mass
    channel" is a negative claim
  tagged [Def]. The rule requires a two-language computed claim. MA-FIERZPA (three languages) exists
      but is not cited, and its statement does not say
  "mixed only". Fix: extend MA-FIERZPA to state that the particle-antiparticle Fierz contains only
      $\bar\mho_1\Gamma\mho_2$, and cite it.
- **B10 WARNING** (S2 l.235-237, S3 l.19, 433-444). CH-COMB / CH-ZEUGON describe "all pair
    channels", but S3 l.409 defines the
  channels as $\mho_1$-$\mho_2^c$ pairs only. Same-species pair channels were not computed; they are
      excluded only by the sign argument of MA-SAMESP.
  Fix: "all mixed-species pair channels of $J\le2$", and tag the exclusion of same-species pairs as
      an argument, not a computation
  (S2 l.310 "They do not form" is a dynamical negative claim with no computation behind it).
- **B11 NOTE** (S2 l.139-141). "determinant −8", "a = b = π acts as identity": the ledger MA-GROUP2
    states only "kernel of order 8".
  Both are correct by hand. Add them to the ledger statement.
- **B12 NOTE** (S2 l.92-93). "nonzero Lorentz scalar [C:MA-PAIRLOR]": "nonzero" is not in the claim.
- **B13 NOTE** (S2 l.341, S3 l.314). "massless at $m_\mho=0$ [C:CS-AXMASS]": the claim gives only
    the ratio formula. Masslessness follows from it, but add it to the
  statement.
- **B14 NOTE** (S2 l.230). Set A paired "in the Feynman gauge and in the Landau gauge …
    [C:MC-SETA-L]": the Feynman part is CS-SETA. Add the tag.
- **B15 NOTE** (S3 l.234-236). The numbers 0.5 and 5 are not in CS-KSBOUND (correct by hand). S3
    l.197 "between $10^{-6}$ and 10" is not in
  CS-NAIVEHS (consistent with the large-Δ limit $K\tilde I\to2^+$, by hand). Put them in the ledger.
- **B16 NOTE** (S3 l.204-210, table l.264). CS-HSAMP was checked for $K\in[1.2,3]$; set A HS has
    $K=1/\tilde I=1.149$, outside that range
  (the result is analytic, so it is still true). Extend the check range.
- **B17 NOTE** (S3 l.271). "n.c. means NOT COMPUTED [C:CS-SETA]": a computed tag on a not-computed
    entry. Remove the tag.
- **B18 NOTE** (S3 l.531). The figure caption cites CS-CJTCRIT for the gap curves; the claim
    contains only the critical line.
- **B19 NOTE** (ledger MA-SINGLE). The parenthetical "attracted … (qL qR > 0)" is inconsistent with
    the sign convention of MA-SAMESP
  (particle-particle attraction needs $q_aq_b<0$). Clarify which Weyl charges and which channel are
      meant.

### C. Consistency between the documents

- **C1 WARNING — "gap" means different things.** S2 Appendix A (l.422-423) and Appendix B (l.469,
    "$\Delta_{\rm gap}$: the gap in general") make the gap the
  off-diagonal self-energy (the pair amplitude). S3 (l.302-304, Appendix A l.589) makes it
      $\sqrt{\Delta^2+m_\mho^2}$ and calls the former
  "pair amplitude". With the S3 definition, the S2 axion formula (l.349) written in $\Delta_{\rm
      gap}$ would be wrong. Fix: adopt the S3
  terminology in S2, and write the axion formula with the pair amplitude.
- **C2 WARNING — "axion angle" names different variables.** S2 l.331 and Appendix B call
    $\theta_{\rm ax}$ the axion angle and $\theta$ "the angle between
  the phase of the pair and the phase of the mass". S3 Appendix B (l.649) and l.339 call $\theta$
      the "axion angle" and $\theta_{\rm ax}$ the
  "axion phase". The relation $\theta=\pi/2-\theta_{\rm ax}$ is the same in both. Fix: one name per
      symbol in both documents.
- **C3 NOTE — symbols differ:** $\kappa_{\rm 4f},\lambda_\zeta,F_{\rm PS}$ (S2) against
    $\kappa,\lambda,F$ (S3); $\gamma^{\rm ch}$ (S2) against $\gamma_5$ (S3, l.414-415,
  undefined there); "spin J" (S2) against "O(4) spin J" (S3); $\mathcal I$ (S3) against "I_1"
      (ledger CS-LOOPS). Fix: unify, or give the equivalences
  in both Appendix B tables.
- **C4 NOTE.** S2 l.286-290 explains that the "superfluid" is a Higgs phase (Elitzur). S3 uses
    "superfluid" throughout with no such remark.
  Add one sentence to S3.

### D. Self-containment and pedagogy

- **D1 WARNING — Stage 3 does not define its pair fields.**
    $\Delta_{LL},\Delta_{RR},\Delta_S,\Delta_P$ (l.357-362) and "Peccei-Quinn rotation"
  (l.330) are used without a definition in terms of $\mho_1,\mho_2$, Sing, C or $\gamma^{\rm ch}$.
      "Peccei-Quinn", "axion" and "Nambu-Goldstone" are not in
  Appendix A. Fix: a short paragraph in S3 Section 2 with the definitions $\Delta_{\rm
      LL}=\mho_{1L}^{\mathsf T}E\mho_{2L}$ etc. and the PQ rotation.
- **D2 WARNING — symbol clashes.** Stage 3: $\mu$ is a Lorentz index, the measure $d\mu$, $\mu_c$
    (channel eigenvalue) and $\mu$ (eigenvalue in other
  units, l.462); $q$ is a charge and also the momentum transfer in $D_{\mu\nu}(q)$; $S$ is the
      propagator and also the spin $S=0$; $s$ is $s(k)$, $s=m_1^2+m_2^2$ and $s_c$;
  $A$ is $k^2+\Delta^2$, the set A and $\mathcal A_c$; $L=2\ln P$ clashes with the chirality label
      L; $P$ is the determinant and the pseudoscalar. Stage 2: $M$ is the
  SL(2,C) matrix and the heavy-zeugon mass (l.177); $a$ is the spinor index (l.40), the PQ parameter
      and the species index in $q_aq_b$ (l.243).
  Fix: rename (for example $\mu_{\rm m}$ for the mass-channel eigenvalue, $Q$ for the momentum
      transfer, $\Sigma_m$ for $s$, $\mathcal P$ for the determinant).
- **D3 WARNING — Appendix B is incomplete** (both documents claim "every symbol is listed"). Missing
    from S3: $\gamma_\mu$ (Euclidean, with
  $\{\gamma_\mu,\gamma_\nu\}=2\delta_{\mu\nu}$), $\gamma_5$, $\hat q$, $q$, $p$, $k$, $t$, $G$,
      $\mathcal N$, $\kappa_c$, $\eta$, $D_\mu$, $\mathcal L^X$, $F_X$, $Z_\Delta^X$, $V^X$, $V^X_{\rm
      ax}$,
  $\chi$, $c$, $\mathcal A^{\rm contact}_c$, $J^P$, $S$ (spin), and $M$ (the argument of the loop
      integrals). Missing from S2: $D_\mu$, $\mathcal L$, $M$ (heavy zeugon),
  $\epsilon^{\mu\nu\rho\sigma}$, $Q_{\rm em}$, $q_\zeta(f)$, $c$ (charge), $X$, $\mathrm{Tr}$,
      $q_{\rm L},q_{\rm R}$ (Section 8), $\Gamma$, $V(|\Delta|)$, $a$ (spinor index).
- **D4 WARNING — normalization of the pair fields not stated.** S3 l.341 uses one field $\Delta=\rho
    e^{i\phi}$ with $Z_\Delta$, and l.364 uses
  $Z_\Delta(|\partial\Delta_{LL}|^2+|\partial\Delta_{RR}|^2)$ with the same $Z_\Delta$. Both give
      $F^2$ only if $\rho^2=|\Delta_{LL}|^2+|\Delta_{RR}|^2=2v^2$, so $v=\Delta/\sqrt2$, and
  $\Delta_S=-\sqrt2\rho\cos\theta_{\rm ax}$. This relation is not stated anywhere, and the same gap
      exists between S2 l.265 and l.300. Fix: state it.
- **D5 NOTE** (S2 l.347-348). "the angle between the phase of the pair and the phase of the mass" is
    given no formula. By hand the relative chiral phase of
  the mass, after the pair phase is rotated away, is $\theta_{\rm ax}$, not $\pi/2-\theta_{\rm ax}$.
      Fix: define $\theta$ only through $\theta=\pi/2-\theta_{\rm ax}$, or give the formula.
- **D6 NOTE.** S2 l.102 and l.455: the placeholder names "XXX" and "UNK" are kept from the project
    specification. Say so in one sentence, or
  give descriptive names. S2 l.405: "κ, λ in units of the cutoff" — both are dimensionless. S3
      l.222: "exact-exchange approximation" is not
  defined. S3 l.523-524: "lowered λ below ¼", but the grid contains λ = 0.25. Figures are external
      files (`../figures/...`); the text
  must not depend on them (it currently does not).
- **D7 NOTE** (S3 l.322). "Which excitation is lightest" is tagged [Def] but is a physics comparison
    of computed numbers. Tag it with
  CS-SETA, MC-SETA-L and CS-AXMASS.

### E. Honesty

- **E1 WARNING — the anomalies of PQ and A3 are not taken into account.**
    $\mathrm{Tr\,PQ}\zeta^2=10$ and $\mathrm{Tr\,A3}\zeta^2=6$ (S2 l.357), yet S2 l.277
  calls UNK = A3 "exact in the limit $m_\mho\to0$", and S2 l.340-341 / S3 l.313-314 call the axion
      "exact Nambu-Goldstone, massless" at $m_\mho=0$.
  Both currents have $\mathcal Z\tilde{\mathcal Z}$ divergences. The conclusions survive in flat
      space only because an abelian gauge field has no
  instantons there. That must be stated as an assumption, with an [A:] tag. Note also that
      $3\mathrm{PQ}-5\mathrm{A3}$ is ζ-anomaly-free and acts on
  the condensates as 3PQ; the stated $a\,\mathcal Z\tilde{\mathcal Z}$ coupling (S2 l.360) should be
      qualified accordingly.
- **E2 WARNING — overstated independence of the checks** (S3 l.43-44). "The equations are solved by
    programs in Rust and checked independently by
  programs in Python and in the Wolfram Language." Single-language claims: CS-KSBOUND, CS-GRID,
      CH-CLOSURE, CH-CONTACT,
  CH-G5, MC-WINDOW (Rust only); CS-CJTAX (Python only); CS-PS, CS-KSHS, CS-EFT, CS-FAX, CS-ANGLE
      (Wolfram only); MA-AXPAR
  (Wolfram only); MA-EXPLICIT (Python only). MC-WINDOW is the result that defines the viable window.
      Fix: "most results"
  plus a list of the single-language ones, or add the checks.
- **E3 WARNING — overstated gauge coverage** (S3 l.72-73). "Every result is computed in two gauges".
    Feynman gauge only: $F$, $m_\sigma$ (KS),
  $m_{\rm ax}$ (CJT 1.959), set R CJT/HS/KS values, recursion step 1, the critical-line figures.
      Fix: "every conclusion about the existence and stability
  of the superfluid is tested in both gauges; the derived quantities ($F$, $m_\sigma$, $m_{\rm ax}$)
      are given in the Feynman gauge".
- **E4 WARNING** (S3 l.297-298). "Set Z is excluded: the zeugon alone does not produce a superfluid
    in this model." Only λ = 0.3 was
  computed. In the Feynman ladder the gap grows like $e^{-\pi/\sqrt{4\lambda-1}}$ and exceeds 0.01
      for larger λ, and the Landau gauge pairs for λ > 1/3. Fix:
  "at λ = 0.3 the zeugon alone gives no superfluid in the sense of Section 6.1".
- **E5 WARNING** (S3 l.29, 525-526). "The answer to the last question is the benchmark set A" and
    "set A … is the end point of the recursion".
  MC-WINDOW finds 11 viable grid points, and the text does not say why (0.9, 0.15) was chosen among
      them. Fix: state that set A is one representative
  point of the window, chosen by convention, and give the reason.
- **E6 NOTE** (S3 l.498-503; S2 l.22-23). Stability against the Dirac mass is shown by linear
    stability of the paired vacuum plus a comparison with the
  pure mass phase. A coexistence phase (pair plus mass) reached through a first-order transition is
      not excluded. Say so.
- **E7 NOTE** (S3 l.149-150). "whose gap scales as an essential singularity": a single value of λ
    cannot establish a scaling law. Say "is consistent with the
  Miransky scaling, $\Sigma(0)e^{\pi/\sqrt{4\lambda-1}}=4.03$ at λ = 0.3", or add more λ values to
      CS-SETZ.
- **E8 NOTE.** Assumption AS-NOSM is honestly tagged. Gauge invariance under U(1)_ζ already forbids
    the renormalizable portal terms that would
  involve $\mho$ alone, but dimension-5/6 portals ($\bar\mho_i\mho_iH^\dagger H$, $J_i\cdot\bar
      L\gamma L$) are allowed. The assumption is therefore needed and correctly
  labelled. No connection to Standard Model neutrinos is suggested.

## 4 Verdict per document

- **stage2_model.md: NOT ACCEPTED in this revision.** Three ERRORs: A1/B3 (false statement that all
    traces linear in $Q_\zeta$
  with two global generators vanish; Tr ζ D3 PQ = 6, Tr ζ D3 A3 = 2), B1 (MA-PQROT ledger sign
      opposite to the text) and B2 (MA-SAMESP cited for
  a contact-term statement it does not contain). After those, the main items are C1 ("gap"), C2
      ("axion angle"), E1 (anomalous
  PQ/A3 called exact) and B5 (λ = 0.3 generalization). The core algebra (Dirac matrices, pair
      matrices, charge table, kernel of
  order 8, the ζ² and gravitational anomaly traces, the Higgs mass, the axion formula) is correct.
- **stage3_condensation.md: ACCEPTED WITH REVISIONS.** No equation errors were found. The loop
    integrals, angle average, CJT
  stationarity, HS identity, KS = HS, both critical lines, the Landau 3/4, the Nambu spectrum and
      linear response, the Higgs mass, the
  constant-gap and CJT axion formulas and every closed-form table number reproduce by hand.
      Required: A2 (signs in the description of the CJT terms),
  A3 (state the $R_\xi$ Goldstone and $A=1$ omissions), B7-B10 (negative claims and the scope of the
      channel analysis), D1-D4
  (self-containment, symbol clashes, missing symbols, the normalization $\rho^2=2v^2$), and E2-E5
      (overstatements about languages, gauges, set Z and the
  choice of set A).
```

# 3. Resolution

Revision 3 of the documents of Stages 2 to 4 (commits 57d8cee, 8ff8a33 and 786a7e3) answers every finding. New
checks were run before the text that uses them was written. "Model document" is `docs/stage2_model.md`, "condensation
document" is `docs/stage3_condensation.md`.

| item | resolution |
|:--|:--|
| A1 | The anomaly paragraph of the model document gives every trace linear in the zeugon charge: $\mathrm{Tr}\,Q_\zeta X^2=0$ for $X=$ D3, PQ, A3, $\mathrm{Tr}\,Q_\zeta\,\mathrm{PQ}\,\mathrm{A3}=0$, $\mathrm{Tr}\,Q_\zeta\,\mathrm{D3}\,\mathrm{PQ}=6$, $\mathrm{Tr}\,Q_\zeta\,\mathrm{D3}\,\mathrm{A3}=2$. New check MA13e in Rust, Python and Wolfram; MA-ANOM2 corrected. |
| A2 | The first term of the CJT potential is written $-\mathrm{Tr}\ln(S^{-1}S_0)$ and the second $-\mathrm{Tr}(S_0^{-1}S-1)$, each with the sign of a closed fermion loop. |
| A3 | Both omissions of the ladder, the would-be Goldstone boson of the $R_\xi$ gauges and the wave-function factor one, are stated in AS-LADDER and in Sections 2 and 9 of the condensation document; agreement of the two gauges is described as a test inside the truncation. |
| A4 | The second stationary point of $V_{\rm KS}$, a maximum at $\Delta=0.74187\,\Lambda_{\rm UV}$ for every $K$, is stated. New checks CS16b-rs and CP20-py, ledger entry CS-KSMAX. |
| A5 | "for an integrand that does not depend on the direction of $k$" added. |
| A6 | AS-DERIV now tags only statements about the amplitude-mode mass $m_\sigma$; the zeugon mass uses only the phase part of the kinetic term, fixed by the Pagels-Stokar formula. |
| A7 | A pair channel of $O(4)$ spin $J$ is an irreducible tensor of rank $J$; for $J=2$ there are the symmetric traceless set J2s and the antisymmetric set J2a. |
| B1 | The text was right. MA-PQROT now states both conventions of the rotation, and check MA04 tests both in Rust, Python and Wolfram. |
| B2 | The clause on the contact term is tagged [Def] with its argument and cites MA-FIERZPA; MA-SAMESP is no longer cited for it. |
| B3 | See A1. |
| B4 | "in the CJT method, the only one used for this comparison, its energy lies far below ...". |
| B5 | Limited to the two computed sets R ($\kappa_{\rm 4f}=0.45$) and Z ($\kappa_{\rm 4f}=0$) at $\lambda_\zeta=0.3$. |
| B6 | Retagged [Def]. |
| B7 | "the normal vacuum of set Z is linearly stable ... ($r_c=1.148>1$), so no CJT gap bifurcates from it". |
| B8 | New checks MC09b-rs and MP10-py (ledger MC-WINDOWX, two languages) for the excluded grid point. The text states that it lies on the Feynman-gauge constant-gap critical line and gives the Landau-gauge result. MC-WINDOW is still checked in Rust only and is listed among the one-language results. |
| B9 | MA-FIERZPA states that the particle-antiparticle form of the contact term contains only the mixed bilinears $\bar\mho_1\Gamma\mho_2$ and $\bar\mho_2\Gamma\mho_1$, and it is cited. |
| B10 | Pairs of one species and the particle-antiparticle channels are now computed with the same linearized operators, in Rust, Python and Wolfram (checks CH09-rs, CHP5-py, CHP6-py, CHW6; ledger CH-SAMESP). The sign argument of revision 2 was incomplete: in some channels the zeugon attracts a pair of one species. Such a pair forms only for $\lambda\ge1.006$ ($\mho_1\mho_1$) or $\lambda\ge4.03$ ($\mho_2\mho_2$) on the computed grid, and set A is stable in all classes. CH-ZEUGON and CH-COMB now say "mixed-species pair channels of $O(4)$ spin $J\le2$". |
| B11 | MA-GROUP2 states the determinant $-8$ and that the kernel contains the rotation by $\pi$ in both PQ and A3. |
| B12 | "nonzero" removed; the pair operator is "not identically zero", a [Def] statement with its argument. |
| B13 | CS-AXMASS states that $m_{\rm ax}$ vanishes at $m_\mho=0$. |
| B14 | [C:CS-SETA] added for the Feynman gauge. |
| B15 | CS-KSBOUND contains $V(0.5)$ and $V(5)$; CS-NAIVEHS contains the range from $10^{-6}$ to $10$. |
| B16 | Check CS03 extended to $K$ from $1.05$ to $3$, including $K=1.149$ of set A. |
| B17 | The tag removed from "n.c. means NOT COMPUTED". |
| B18 | The curves of the pair amplitude against $\kappa$ are supported by the new claim CS-ONSET (checks CS20-rs and CP21-py); CS-CJTCRIT is cited only for the critical value. |
| B19 | MA-SINGLE names the Weyl charges $q_{\rm L}$ and $-q_{\rm R}$ and the sign condition $q_{\rm L}q_{\rm R}>0$ for attraction. |
| C1 | Both documents call $\Sigma(p)$ and $\Delta$ the pair amplitude and define the gap as $\sqrt{\Delta^2+m_\mho^2}$; the axion formula of the model document is written with the pair amplitude. The registry renamed $\Delta_{\rm gap}$ to $\Delta_{\rm pair}$. |
| C2 | $\theta_{\rm ax}$ is the axion phase in every document, and $\theta=\pi/2-\theta_{\rm ax}$ the shifted variable. |
| C3 | Appendix B of both documents gives the equivalences $\kappa=\kappa_{\rm 4f}$, $\lambda=\lambda_\zeta$, $F=F_{\rm PS}$; $\gamma_5$ is defined in the condensation document; CS-LOOPS writes $\mathcal I$ (I1 in the programs). |
| C4 | A paragraph on the word superfluid (Elitzur's theorem, Higgs phase) added to Section 2 of the condensation document. |
| D1 | Section 2 of the condensation document defines $\Delta_{LL}$, $\Delta_{RR}$, $\Delta_S$, $\Delta_P$ and the Peccei-Quinn rotation; Appendix A defines axion, Peccei-Quinn rotation and Nambu-Goldstone boson. |
| D2 | Renamed in the condensation document: $\varepsilon_c$, $\varepsilon_m$ (eigenvalues), $\int_k$ (loop integral), $r_c$, $\tau_m$, $\delta_m$, $\mathcal P$, $\mathcal W$, $\Omega_k$, $\omega_{pk}$; in the model document: $M_h$ (heavy zeugon), $n$, $n'$ (spinor components), $i$, $j$ (species). Recorded in the MASTER registry of symbols. |
| D3 | Appendix B of both documents rewritten and checked against every symbol used. |
| D4 | $\lvert\Delta_{LL}\rvert^2+\lvert\Delta_{RR}\rvert^2=\lvert\Delta\rvert^2=\rho^2$, hence $\rho_0^2=2v^2$, is stated in both documents. |
| D5 | $\theta$ is defined only by $\theta=\pi/2-\theta_{\rm ax}$. |
| D6 | XXX and UNK are explained as placeholder names kept from the statement of the problem; both couplings are called dimensionless; the exact-exchange approximation is defined; the recursion lowers $\lambda$ "to at most $\tfrac14$". The text does not depend on the figures. |
| D7 | Tagged CS-SETA, MC-SETA-L and CS-AXMASS. |
| E1 | New assumption AS-NOINST: instanton and Pontryagin-density effects are left out (an abelian gauge field has no instantons in flat space). It is cited wherever PQ or A3 is called exact; the combination $3\,\mathrm{PQ}-5\,\mathrm{A3}$ is discussed. |
| E2 | "Most results ..." and a list of the results checked in one language only (Section 9 of the condensation document). |
| E3 | Section 2 of the condensation document names the quantities given in the Feynman gauge only. |
| E4 | "at $\lambda=0.3$ the zeugon alone gives no superfluid in the sense of Section 6.1". |
| E5 | Set A is called an interior point of the viable window, chosen by convention; its four grid neighbours are also viable. |
| E6 | Both documents state that a phase with both a pair amplitude and a Dirac mass, which a first-order transition could reach, was not studied (NOT COMPUTED). |
| E7 | "consistent with the essential-singularity (Miransky) scaling ...; a single value of $\lambda$ cannot test it". |
| E8 | No change needed. |

Round 3 of the audit is run on the revised documents and recorded in a separate file.
