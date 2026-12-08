---
title: "The dark spinor, its symmetry group, its potential and the zeugon"
subtitle: "Stage 2 of PROJECT axion_composite: the model, its symmetries, the pattern of their breaking, and the composite axion"
date: "2026-12-08"
---

# 1. What this document does, and how to read it

This document defines a model of a *dark sector*: fields that feel gravity but none of the forces of the Standard
Model of particle physics. The model has one kind of matter field, the **dark spinor**, in two species, and one force
field of its own, the **zeugon**. We show, step by step, that

1. the model is consistent as a quantum field theory (its gauge symmetry has no anomaly);
2. its four-fermion self-interaction and the exchange of the zeugon both attract two dark spinors of different species
   into a bound pair that is a Lorentz scalar ($J^P=0^+$, spin zero, even parity), a *Cooper pair*;
3. when such pairs condense in the vacuum, the symmetries break in a definite pattern: the Lorentz group
   $\mathrm{SL}(2,\mathbb C)$ survives, a *custodial* group survives, the zeugon becomes massive by the Higgs mechanism,
   and one massless or light pseudoscalar remains: the **axion**, a composite Nambu-Goldstone boson.

The reader is assumed to know the Dirac equation, the Lagrangian formulation of field theory and what a gauge symmetry
is, at the level of a first course in quantum field theory. Every other notion is defined where it is first used and
again in Appendix A; every symbol is listed in Appendix B.

**How the statements are checked.** Every statement of physics in this document carries a tag in square brackets.
[Def] A tag of the form C:ID means that the statement was *computed* by programs of the project: the claims ledger of
the project (the file `ledger/claims.csv` of the repository) lists, under the identifier ID, the checks that test the
statement, the programming languages of those checks and the programs that run them. A tag A:ID marks an *assumption*
of the model, and the tag Def marks a definition or a convention, which can be chosen but cannot be wrong. Every
statement that something is absent or equal to nought was computed in at least two independent programming languages.

# 2. The dark spinor

**Definition.** [Def] The *dark spinor* $\mho$ (the glyph is read "mho") is a four-component quantized fermion field
on M31, the flat space-time with one time and three space dimensions. Its four components $\mho_a(x)$, $a=1,\dots,4$,
are complex Grassmann (anticommuting) operator-valued fields: at equal times
$\{\mho_a(t,\mathbf x),\mho_b^\dagger(t,\mathbf y)\}=\delta_{ab}\,\delta^3(\mathbf x-\mathbf y)$ and
$\{\mho_a,\mho_b\}=0$. It is a Dirac field: under a Lorentz transformation it transforms with the matrix
$\mathsf S_{\rm LL}$ of the group $\mathrm{SL}(2,\mathbb C)$ given in Section 3.

**What it is not.** The dark spinor carries no electric charge, no weak isospin or hypercharge, no colour and no
lepton or quark flavour, and it couples to the Standard Model only through gravity [A:AS-NOSM]. In particular it is
not any of the neutrinos of the Standard Model and it is not related to them: no term of the model contains a field of
the Standard Model [A:AS-NOSM]. The charges it does carry belong to new interactions defined in Section 4 and have
nothing to do with electric or magnetic charges.

**Species.** [Def] The model has two species of dark spinor, $\mho_1$ and $\mho_2$. They have the same Lorentz
transformation and differ in their charges under the new gauge group (Section 4). Section 8 explains why one species
is not enough. The mass parameter $m_\mho$ of the dark spinor in the Lagrangian may be zero; it is the same for the two
species.

**Gravity.** The dark spinor couples to gravity through the spin connection of a curved space-time; that coupling is
not needed for the flat-space analysis of this document and is NOT COMPUTED here.

# 3. Conventions: metric, Dirac matrices, pair matrices

Units: $c=\hbar=1$. Space-time indices $\mu,\nu,\rho,\sigma$ take the values $0,1,2,3$ and are summed when repeated.
[Def] The metric is $\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$. [Def] The Pauli matrices are
$\sigma_0=1_2$, $\sigma_1=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, $\sigma_2=\begin{pmatrix}0&-i\\i&0\end{pmatrix}$,
$\sigma_3=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$, with $\sigma^\mu=\sigma_\mu$ and
$\bar\sigma^\mu=(\sigma_0,-\sigma_1,-\sigma_2,-\sigma_3)$. We write $E=i\sigma_2=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$.

[Def] The Dirac matrices of the chiral basis (suffix LL), the chirality matrix, the charge-conjugation matrix and the
pairing matrix are
$$\begin{gathered}\gamma^\mu_{\rm LL}=\begin{pmatrix}0&\sigma^\mu\\ \bar\sigma^\mu&0\end{pmatrix},\qquad
\gamma^{\rm ch}_{\rm LL}=i\gamma^0_{\rm LL}\gamma^1_{\rm LL}\gamma^2_{\rm LL}\gamma^3_{\rm LL},\\
C_{\rm LL}=i\gamma^2_{\rm LL}\gamma^0_{\rm LL},\qquad \mathsf{Sing}=C_{\rm LL}\gamma^{\rm ch}_{\rm LL}.\end{gathered}$$
From here on the suffix LL is dropped on $\gamma^\mu$, $\gamma^{\rm ch}$ and $C$. They obey the Clifford relation
$\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}1_4$ and $\gamma^{\rm ch}=\mathrm{diag}(-1,-1,1,1)$ [C:MA-CLIFF]. The upper two
components of a Dirac spinor are therefore its left-handed part ($\gamma^{\rm ch}=-1$), written $\mho_{\rm L}$, and the
lower two its right-handed part $\mho_{\rm R}$. [Def] The Dirac adjoint is $\bar\mho=\mho^\dagger\gamma^0$.

**Worked example 1 (the pair matrices in blocks).** Multiplying the blocks gives $\gamma^2\gamma^0=\mathrm{diag}(\sigma_2,-\sigma_2)$,
so $C=\mathrm{diag}(E,-E)$ and $\mathsf{Sing}=C\gamma^{\rm ch}=\mathrm{diag}(-E,-E)$ [C:MA-EXPLICIT]. Consequently
$$\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2=-\big(\mho_{1\rm L}^{\mathsf T}E\,\mho_{2\rm L}+\mho_{1\rm R}^{\mathsf T}E\,\mho_{2\rm R}\big),\qquad
\mho_1^{\mathsf T}C\,\mho_2=\mho_{1\rm L}^{\mathsf T}E\,\mho_{2\rm L}-\mho_{1\rm R}^{\mathsf T}E\,\mho_{2\rm R}.$$
The two expressions follow from the block forms [C:MA-EXPLICIT]. [Def] We call
$\Delta_{\rm LL}=\mho_{1\rm L}^{\mathsf T}E\,\mho_{2\rm L}$ and $\Delta_{\rm RR}=\mho_{1\rm R}^{\mathsf T}E\,\mho_{2\rm R}$ the left and
right pair operators.

**Lorentz transformations.** [Def] An element $\mathbf g$ of $\mathrm{SL}(2,\mathbb C)$ (a complex $2\times2$ matrix
$M$ of determinant one) acts on a Dirac spinor through $\mathsf S_{\rm LL}(\mathbf g)=\mathrm{diag}\big((M^\dagger)^{-1},M\big)$.
Both pair matrices are antisymmetric and Lorentz invariant, $\mathsf S^{\mathsf T}\mathsf{Sing}\,\mathsf S=\mathsf{Sing}$ and
$\mathsf S^{\mathsf T}C\,\mathsf S=C$ [C:MA-PAIRLOR]. Under parity, $\gamma^{0\mathsf T}\mathsf{Sing}\,\gamma^0=+\mathsf{Sing}$ and
$\gamma^{0\mathsf T}C\gamma^0=-C$, so $\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2$ is a scalar ($0^+$) and $\mho_1^{\mathsf T}C\,\mho_2$
a pseudoscalar ($0^-$) [C:MA-PARITY].

# 4. The symmetry group $\mathrm{cg}\rtimes\mathrm{ncg}$

The task of the project asks for a symmetry group of the form $\mathrm{cg}\rtimes\mathrm{ncg}$, with a compact factor
cg that may contain the Peccei-Quinn group and a non-compact, non-unitary factor ncg that contains the Poincare group.

**The non-compact factor.** [Def] $\mathrm{ncg}$ is the Poincare group of M31, the semidirect product
$\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4$ of the Lorentz spin group and the group $\mathrm T_4$ of translations. It is
non-compact, and its finite-dimensional representations (for example $\mathsf S_{\rm LL}$, which acts on the spinor
index) are not unitary: $\mathsf S_{\rm LL}^\dagger\mathsf S_{\rm LL}\neq1_4$ for a boost.

**The compact factor.** [Def] $\mathrm{cg}=\mathrm U(1)_\zeta\times\mathrm U(1)_{\rm D}\times\mathrm U(1)_{\rm D3}\times\mathrm U(1)_{\rm PQ}$,
acting on the two species by the phases in the table. $\mathrm U(1)_\zeta$ is *gauged*: its parameter may depend on
the point of space-time, and its gauge field is the zeugon $\mathcal Z_\mu$. The other three factors are global
symmetries. $\mathrm U(1)_{\rm D}$ counts dark spinors, $\mathrm U(1)_{\rm D3}$ counts the difference of the two species
(it is the **custodial** group $\mathrm U(1)_{\rm cust}$ of Section 6), and $\mathrm U(1)_{\rm PQ}$ is the Peccei-Quinn
group: opposite phases on the two chiralities.

| group | parameter | $\mho_1$ | $\mho_2$ |
|:--|:--|:--|:--|
| $\mathrm U(1)_\zeta$ (gauged) | $\alpha(x)$ | $e^{-iq_1\alpha}\mho_1$, $q_1=+2$ | $e^{-iq_2\alpha}\mho_2$, $q_2=-1$ |
| $\mathrm U(1)_{\rm D}$ | $\beta$ | $e^{-i\beta}\mho_1$ | $e^{-i\beta}\mho_2$ |
| $\mathrm U(1)_{\rm D3}$ (custodial) | $\beta_3$ | $e^{-i\beta_3}\mho_1$ | $e^{+i\beta_3}\mho_2$ |
| $\mathrm U(1)_{\rm PQ}$ | $a$ | $e^{-ia\gamma^{\rm ch}}\mho_1$ | $e^{-ia\gamma^{\rm ch}}\mho_2$ |

The internal factor commutes with the Poincare group, so the semidirect product $\mathrm{cg}\rtimes\mathrm{ncg}$ is here
the special case in which the action of ncg on cg is trivial. [Def] The task calls XXX the factor that remains when the
Lorentz group is taken out, $\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\rtimes\mathrm{XXX}$; here
$\mathrm{XXX}=\mathrm{cg}\times\mathrm T_4$.

**Worked example 2 (charges of a pair).** A product of fields carries the sum of their charges. The pair
$\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2$ therefore has $\zeta$ charge $q_1+q_2=1$, D charge $2$ and D3 charge $0$. Under
PQ, $\mho_{\rm L}\to e^{+ia}\mho_{\rm L}$ and $\mho_{\rm R}\to e^{-ia}\mho_{\rm R}$, so $\Delta_{\rm LL}$ has PQ charge $+2$
and $\Delta_{\rm RR}$ has $-2$. The PQ rotation turns the scalar pair matrix into a mixture of scalar and pseudoscalar,
$U^{\mathsf T}\mathsf{Sing}\,U=\cos(2a)\,\mathsf{Sing}-i\sin(2a)\,C$ with $U=e^{-ia\gamma^{\rm ch}}$ [C:MA-PQROT].

# 5. The Lagrangian and the potential $V_{\rm ds}$

[Def] The Lagrangian density of the model is
$$\mathcal L=\sum_{i=1,2}\bar\mho_i\big(i\gamma^\mu D_\mu-m_\mho\big)\mho_i-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}
-V_{\rm ds}^{(4)},\qquad D_\mu\mho_i=(\partial_\mu+ig_\zeta q_i\mathcal Z_\mu)\mho_i,$$
with $\mathcal Z_{\mu\nu}=\partial_\mu\mathcal Z_\nu-\partial_\nu\mathcal Z_\mu$, the gauge coupling $g_\zeta$ and
$\alpha_\zeta=g_\zeta^2/(4\pi)$. [Def] The self-interaction potential of the dark spinor is the sum of a quadratic and a
quartic term in the fields,
$$V_{\rm ds}=\underbrace{m_\mho\sum_i\bar\mho_i\mho_i}_{\text{quadratic}}\;
\underbrace{-\,G_{\rm 4f}\,\big(\bar\mho_1\gamma^\mu\mho_1\big)\big(\bar\mho_2\gamma_\mu\mho_2\big)}_{\text{quartic, }V_{\rm ds}^{(4)}},$$
where the quadratic part is the mass term written in the Dirac operator of $\mathcal L$. The quartic part is the
product of the two vector currents; it has the same Lorentz and internal structure as the exchange of a heavy zeugon,
and it is invariant under all of cg, including PQ, because a vector current $\bar\mho\gamma^\mu\mho$ contains only
products $\mho_{\rm L}^\dagger\mho_{\rm L}$ and $\mho_{\rm R}^\dagger\mho_{\rm R}$. The mass term is invariant under
$\mathrm U(1)_\zeta$, D and D3 but breaks PQ, because $\bar\mho\mho$ joins L and R; it is the explicit breaking that gives
the axion its mass (Section 7). The sign of $G_{\rm 4f}$ is chosen positive, the sign that attracts in the scalar pair
channel [A:AS-ATTR]. [Def] Its dimensionless form is $\kappa_{\rm 4f}=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$, where
$\Lambda_{\rm UV}$ is the momentum cutoff of the dark sector.

**The potential in the language of pairs (Fierz rearrangement).** Rewriting the product of currents as a sum of
products of pair operators (a Fierz rearrangement, which reorders the four Grassmann fields) gives, for every pair
matrix $\Gamma_X C$ with $\Gamma_X$ one of the sixteen matrices $1_4$, $\gamma^{\rm ch}$, $\gamma^\mu$,
$\gamma^\mu\gamma^{\rm ch}$, $\tfrac i2[\gamma^\mu,\gamma^\nu]$, a coefficient $c_X$ of the product
$(\text{pair }X)^\dagger(\text{pair }X)$. The scalar and pseudoscalar coefficients are equal, $c_S=c_P=1$, and there
is no scalar-pseudoscalar cross term [C:MA-FIERZSP]. The vector and axial-vector pair coefficients are
$-\tfrac12\eta_{\mu\mu}$ and the tensor coefficients are zero, with no off-diagonal terms [C:MA-FIERZALL]. So the quartic
potential attracts in the spin-zero pair channel and also, with half the weight, in the spin-one pair channels; which
of them pairs first is a question of dynamics. The answer, computed with the full momentum dependence and with the
zeugon included, is that the Lorentz-scalar pair needs the smallest coupling in every benchmark case, and in benchmark
set A it is the only unstable channel [C:CH-COMB].

**Worked example 3 (equal scalar and pseudoscalar weights).** Because $c_S=c_P$ [C:MA-FIERZSP], the quartic term
depends on the spin-zero pairs only through $|\Delta_S|^2+|\Delta_P|^2$, where $\Delta_S=\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2$ and
$\Delta_P=\mho_1^{\mathsf T}C\,\mho_2$. By worked example 1, $\Delta_S=-(\Delta_{\rm LL}+\Delta_{\rm RR})$ and
$\Delta_P=\Delta_{\rm LL}-\Delta_{\rm RR}$, so $|\Delta_S|^2+|\Delta_P|^2=2(|\Delta_{\rm LL}|^2+|\Delta_{\rm RR}|^2)$ [C:MA-EXPLICIT]. This
form is invariant under PQ, which only changes the phases of $\Delta_{\rm LL}$ and $\Delta_{\rm RR}$: the quartic
potential respects PQ, as stated above.

# 6. Breaking pattern, the zeugon and the custodial group

When the attraction is strong enough, the vacuum carries a condensate of pairs: the vacuum expectation values
$\langle\Delta_{\rm LL}\rangle$ and $\langle\Delta_{\rm RR}\rangle$ are not zero. Write
$\langle\Delta_{\rm LL}\rangle=v\,e^{i\theta_{\rm L}}$ and $\langle\Delta_{\rm RR}\rangle=v\,e^{i\theta_{\rm R}}$ (equal moduli,
by parity).

**Which symmetries survive.** The charges of $(\Delta_{\rm LL},\Delta_{\rm RR})$ under $(\zeta,\mathrm D,\mathrm D3,\mathrm{PQ})$
are $(1,2,0,+2)$ and $(1,2,0,-2)$ (worked example 2). A combination of the four generators is unbroken if it leaves
both condensates invariant. The unbroken combinations form a two-dimensional space spanned by D3 and $\mathrm D-2\zeta$;
the other two directions are broken [C:MA-BREAK]. The pair is a Lorentz scalar, so $\mathrm{SL}(2,\mathbb C)$ is unbroken
[C:MA-PAIRLOR]. [Def] The breaking pattern is therefore
$$\begin{gathered}\mathrm{SL}(2,\mathbb C)\times\mathrm U(1)_\zeta\times\mathrm U(1)_{\rm D}\times\mathrm U(1)_{\rm D3}\times\mathrm U(1)_{\rm PQ}
\;\longrightarrow\;\mathrm{SL}(2,\mathbb C)\times\mathrm{UNK}\times\mathrm U(1)_{\rm cust},\\
\mathrm{UNK}=\mathrm U(1)_{\mathrm D-2\zeta},\qquad \mathrm U(1)_{\rm cust}=\mathrm U(1)_{\rm D3},\end{gathered}$$
together with the unbroken translations [C:MA-BREAK]. The name UNK is the one the task uses for an unbroken factor that
is not known in advance; here it is the global combination $\mathrm D-2\zeta$ of dark-spinor number and zeugon charge.

**The two Goldstone directions.** Two broken directions give two phase modes. The combination
$\theta_{\rm L}+\theta_{\rm R}$ is even under parity and is shifted by $\mathrm U(1)_\zeta$; the combination
$\theta_{\rm L}-\theta_{\rm R}$ is odd under parity and is shifted by PQ only [C:MA-AXPAR]. Because $\mathrm U(1)_\zeta$ is
gauged, the first combination is absorbed by the zeugon (the Higgs mechanism): it becomes the longitudinal state of a
massive spin-one particle. The second remains a physical pseudoscalar: the axion.

**The zeugon mass.** [Def] In the Higgs mechanism the mass of the zeugon is
$$M_\zeta^2=g_\zeta^2\,q_\Delta^2\,F_{\rm PS}^2,\qquad q_\Delta=q_1+q_2=1,$$
where $F_{\rm PS}$ is the decay constant of the composite Goldstone mode (Section 7). [Def] The ladder coupling
$\lambda_\zeta=2\alpha_\zeta/\pi$ contains the product $q_1(-q_2)=2$ of the charges of the two species, and with it the
zeugon mass reads $M_\zeta^2=2\pi^2\lambda_\zeta F_{\rm PS}^2$; the condensation programs solve this condition
self-consistently together with the gap equations [C:CS-SETA]. The zeugon is a spin-one particle; its mass comes from
the condensate of the pairs that it binds.

**The custodial group protects the zeugon mass.** [Def] Let $v_{11}$, $v_{22}$, $v_{12}$ be the condensates of the
pairs $\mho_1\mho_1$, $\mho_2\mho_2$, $\mho_1\mho_2$; define
$$\rho_\zeta=\frac{(2q_1)^2v_{11}^2+(2q_2)^2v_{22}^2+(q_1+q_2)^2v_{12}^2}{(q_1+q_2)^2\big(v_{11}^2+v_{22}^2+v_{12}^2\big)},$$
the ratio of the zeugon mass squared to the value that the mixed condensate alone would give. The unbroken custodial
group $\mathrm U(1)_{\rm D3}$ forbids the same-species condensates (their D3 charges are $+2$ and $-2$), so only
$v_{12}$ is allowed and $\rho_\zeta=1$ exactly; an admixture $v_{11}=v_{12}/10$ would give $\rho_\zeta=116/101$
[C:MA-CUST]. This is the sense in which $\mathrm U(1)_{\rm cust}$ protects the zeugon mass: it fixes the ratio of
$M_\zeta$ to $F_{\rm PS}$ to the single-condensate value.

**The zeugon mediates the pairing.** In the benchmark set A of the condensation programs ($\kappa_{\rm 4f}=0.9$,
$\lambda_\zeta=0.15$) all three methods (CJT, HS, KS) find a superfluid, while the same contact coupling without the
zeugon gives none [C:CS-MEDIATE]. The attraction of one-zeugon exchange in the scalar channel follows from
$q_1q_2<0$ and the Fierz coefficients [C:MA-FIERZSP]. The pairs it binds are Lorentz scalars, $S=0$: the superfluid
solution required by the task.

# 7. The composite axion

[Def] The axion field $a_{\rm ax}(x)$ is the parity-odd phase of the condensate,
$$\theta_{\rm ax}=\tfrac12(\theta_{\rm L}-\theta_{\rm R}),\qquad a_{\rm ax}=f_{\rm ax}\,\theta_{\rm ax},\qquad
\Delta_{\rm LL}\to v\,e^{i\theta_{\rm ax}},\ \ \Delta_{\rm RR}\to v\,e^{-i\theta_{\rm ax}}$$
(the even phase being absorbed by the zeugon), with decay constant $f_{\rm ax}$; in the condensation programs
$f_{\rm ax}=F_{\rm PS}$, the decay constant computed with the formula of Pagels and Stokar from the momentum-dependent
gap. It is a composite pseudoscalar Nambu-Goldstone boson: composite, because it is a phase of a bilinear of dark
spinors and has no elementary field of its own; pseudoscalar, by its parity [C:MA-AXPAR]; Nambu-Goldstone, because a
global symmetry (PQ) is broken spontaneously by the condensate.

**How four-fermion interactions trigger the spontaneous breaking of PQ.** The quartic potential is PQ invariant
(Section 5). It produces, through the gap equation, a condensate $\langle\Delta_{\rm LL}\rangle$ with PQ charge $+2$. A
vacuum with a nonzero condensate of nonzero charge is not invariant: the symmetry of the Lagrangian is not a symmetry
of the vacuum. This is the spontaneous breaking. When $m_\mho=0$ the energy of the vacuum does not depend on the phase
$\theta_{\rm ax}$, so the axion is massless at that point.

**How the axion gets its mass.** The mass term $m_\mho\bar\mho\mho$ joins L and R and breaks PQ explicitly; it makes the
vacuum energy depend on $\theta_{\rm ax}$. In the mean-field (Bogoliubov-de Gennes) description of the paired vacuum,
with a scalar pair and a mass, every quasi-particle has the mass $\sqrt{\Delta_{\rm gap}^2+m_\mho^2}$ [C:CS-BDGS]. The vacuum
energy is lowest when the pair is the scalar one, and the axion mass obeys
$m_{\rm ax}/m_\mho=2\sqrt{\mathcal I_2(\Delta_{\rm gap}^2+m_\mho^2)/\mathcal I_2(\Delta_{\rm gap}^2)}$, which tends to $2$ as
$m_\mho\to0$ [C:CS-AXMASS]. [Def] Here $\mathcal I_2(M^2)=\frac1{16\pi^2}\big[\ln(1+\Lambda_{\rm UV}^2/M^2)-\Lambda_{\rm UV}^2/(\Lambda_{\rm UV}^2+M^2)\big]$
is the basic logarithmic loop integral of the condensation. With a pseudoscalar pair instead, the quasi-particle masses
would be $|\Delta_{\rm gap}-m_\mho|$ and $\Delta_{\rm gap}+m_\mho$ [C:CS-BDGP], and the zero-point energy of that vacuum is
higher than that of the scalar one [C:CS-SELS]: the scalar ($0^+$) condensate is selected, and the axion is its
pseudoscalar ($0^-$) phase partner.

**Anomalies of PQ.** The global PQ group has mixed anomalies with the gauged $\mathrm U(1)_\zeta$ and with gravity,
$\mathrm{Tr}\,\mathrm{PQ}\,Q_\zeta^2=10$ and $\mathrm{Tr}\,\mathrm{PQ}=4$ summed over the left-handed Weyl fields
[C:MA-ANOM]. These anomalies mean that the axion couples to $\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}$ and to the
gravitational Pontryagin density; their consequences are NOT COMPUTED in this document.

# 8. Consistency of the gauge symmetry, and why two species

**The gauge symmetry is anomaly-free.** Both species couple to the zeugon with the same charge on both chiralities
(the couplings are *vector-like*). Summed over the left-handed Weyl fields $\mho_{1\rm L}$, $(\mho_{1\rm R})^c$,
$\mho_{2\rm L}$, $(\mho_{2\rm R})^c$ with zeugon charges $2,-2,-1,1$, the cubic and the gravitational anomalies of
$\mathrm U(1)_\zeta$ cancel, $\mathrm{Tr}\,Q_\zeta^3=\mathrm{Tr}\,Q_\zeta=0$ [C:MA-ANOM].

**One species is not enough.** For one Dirac field with chiral charges $(q_{\rm L},q_{\rm R})$ under one $\mathrm U(1)$,
the three requirements (i) no anomaly, (ii) attraction in the pair channel, (iii) a charged condensate (needed for the
Higgs mechanism of the zeugon) have no common solution [C:MA-SINGLE]. With two species of opposite-sign charges, all
three hold: the anomaly cancels (above), the exchange attracts because $q_1q_2<0$ [C:MA-FIERZSP], and the condensate has
charge $q_1+q_2=1$.

**Darkness.** At one loop the zeugon could mix with the photon through a loop of fermions that carry both charges; the
mixing is proportional to $\sum_fq_\zeta(f)Q_{\rm em}(f)$, and this sum vanishes because the dark spinors have no
electric charge and the fermions of the Standard Model have no zeugon charge [C:MA-DARK].

# 9. Summary

| question of the task | answer in this model | tag |
|:--|:--|:--|
| field content | two species of a four-component Grassmann Dirac field, zeugon charges $+2$, $-1$; no Standard Model charge | [Def] [A:AS-NOSM] |
| gauge group | $\mathrm{cg}\rtimes\mathrm{ncg}$, $\mathrm{cg}=\mathrm U(1)_\zeta\times\mathrm U(1)_{\rm D}\times\mathrm U(1)_{\rm D3}\times\mathrm U(1)_{\rm PQ}$, ncg the Poincare group | [Def] |
| potential | $V_{\rm ds}$: mass term plus attractive current-current quartic term | [Def] [A:AS-ATTR] |
| attraction into $S=0$ | Fierz $c_S=c_P=1$; the scalar pair leads the channel competition | [C:MA-FIERZSP] [C:CH-COMB] |
| breaking pattern | $\to\mathrm{SL}(2,\mathbb C)\times\mathrm U(1)_{\mathrm D-2\zeta}\times\mathrm U(1)_{\rm cust}$ | [C:MA-BREAK] |
| zeugon | spin one, mass by the Higgs mechanism, $\rho_\zeta=1$ protected by the custodial group | [C:MA-CUST] |
| axion | parity-odd phase of the condensate, $m_{\rm ax}\to2m_\mho$ | [C:MA-AXPAR] [C:CS-AXMASS] |
| consistency | anomaly-free gauge group; one species is not enough; no zeugon-photon mixing | [C:MA-ANOM] [C:MA-SINGLE] [C:MA-DARK] |

The dark-matter and dark-energy interpretation of the axion and of the condensate is NOT COMPUTED in this document.

# Appendix A. Definitions

* **Anomaly.** The failure of a classical symmetry to survive quantization, measured by traces of products of charges
  over the left-handed Weyl fields; a gauge symmetry must be free of anomalies.
* **Bogoliubov-de Gennes (BdG) description.** The mean-field description of a paired vacuum, in which the pair
  condensate appears as an off-diagonal mass between a field and the charge conjugate of its partner.
* **Composite field.** A field that is a product of more elementary fields (here, of two dark spinors).
* **Condensate.** A nonzero vacuum expectation value of an operator that carries a charge.
* **Cooper pair.** A bound pair of fermions whose condensate makes the vacuum a superfluid.
* **Custodial symmetry.** An unbroken symmetry that fixes a ratio of masses (here $\rho_\zeta=1$).
* **Dark spinor.** The field $\mho$ of Section 2.
* **Decay constant.** The normalization $F$ of a Goldstone field, defined by its kinetic term $\tfrac12F^2(\partial\theta)^2$.
* **Fierz rearrangement.** The identity that rewrites a product of two fermion bilinears as a sum of products of
  other bilinears with the fields in another order.
* **Gap.** The off-diagonal self-energy of the paired fermions; it is the mass of the quasi-particles when $m_\mho=0$.
* **Gauge symmetry.** A symmetry whose parameter may depend on the point of space-time; it requires a gauge field.
* **Goldstone (Nambu-Goldstone) boson.** The massless spin-zero mode that appears when a continuous global symmetry
  is broken spontaneously.
* **Higgs mechanism.** The absorption of a Goldstone mode by a gauge field, which thereby becomes massive.
* **Peccei-Quinn group.** The chiral phase rotation $\mho\to e^{-ia\gamma^{\rm ch}}\mho$.
* **Spontaneous breaking.** A symmetry of the Lagrangian that is not a symmetry of the vacuum.
* **Vector-like coupling.** A gauge coupling with equal charges on the two chiralities of a Dirac field.
* **Zeugon.** The gauge boson of $\mathrm U(1)_\zeta$, named from the Greek for "pairing".

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $\mho$, $\mho_1$, $\mho_2$ | the dark spinor and its two species |
| $\mho_{\rm L}$, $\mho_{\rm R}$ | left- and right-handed parts ($\gamma^{\rm ch}=-1$, $+1$) |
| $\bar\mho$ | Dirac adjoint $\mho^\dagger\gamma^0$ |
| $m_\mho$ | mass parameter of the dark spinor |
| $\eta_{\mu\nu}$ | metric $\mathrm{diag}(1,-1,-1,-1)$ |
| $\sigma_\mu$, $\bar\sigma^\mu$, $E$ | Pauli matrices, $\bar\sigma^\mu=(\sigma_0,-\sigma_j)$, $E=i\sigma_2$ |
| $\gamma^\mu$, $\gamma^{\rm ch}$, $C$ | Dirac matrices, chirality matrix, charge-conjugation matrix (chiral basis) |
| $\mathsf{Sing}$ | pairing matrix $C\gamma^{\rm ch}$ |
| $\Delta_{\rm LL}$, $\Delta_{\rm RR}$, $\Delta_S$, $\Delta_P$ | left, right, scalar and pseudoscalar pair operators |
| $\mathsf S_{\rm LL}$ | spinor matrix of an element of $\mathrm{SL}(2,\mathbb C)$ |
| cg, ncg, XXX, UNK | the compact and non-compact factors, $\mathrm{cg}\times\mathrm T_4$, and $\mathrm U(1)_{\mathrm D-2\zeta}$ |
| $\mathrm U(1)_\zeta$, $\mathrm U(1)_{\rm D}$, $\mathrm U(1)_{\rm D3}=\mathrm U(1)_{\rm cust}$, $\mathrm U(1)_{\rm PQ}$ | the four abelian factors of cg |
| $q_1$, $q_2$, $q_\Delta$ | zeugon charges $+2$, $-1$; charge $1$ of the pair |
| $\mathcal Z_\mu$, $\mathcal Z_{\mu\nu}$, $M_\zeta$ | zeugon field, field strength, mass |
| $g_\zeta$, $\alpha_\zeta$, $\lambda_\zeta$ | zeugon coupling, $g_\zeta^2/4\pi$, $2\alpha_\zeta/\pi$ |
| $V_{\rm ds}$, $G_{\rm 4f}$, $\kappa_{\rm 4f}$ | potential of the dark spinor, contact coupling, $G_{\rm 4f}\Lambda_{\rm UV}^2/4\pi^2$ |
| $\Lambda_{\rm UV}$ | momentum cutoff of the dark sector |
| $\rho_\zeta$ | custodial ratio of zeugon masses |
| $a_{\rm ax}$, $\theta_{\rm ax}$, $f_{\rm ax}$, $m_{\rm ax}$ | axion field, angle, decay constant, mass |
| $F_{\rm PS}$ | decay constant from the formula of Pagels and Stokar |
| $\Delta_{\rm gap}$ | the pairing gap |
| $\mathcal I_2$ | the logarithmic loop integral defined in Section 7 |
