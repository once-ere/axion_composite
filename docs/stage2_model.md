---
title: "The dark spinor, its symmetry group, its potential and the zeugon"
subtitle: "Stage 2 of PROJECT axion_composite: the model, its symmetries, the pattern of their breaking, and the composite axion (revision 7, which adds the channel table SP-CHANNELS in Section 5 and the results of the condensation document on a vacuum with a pair and masses, on terms of one species and on a vacuum in which one chirality pairs; revision 6 answered the remaining findings of the fourth audit; revision 5.1 followed the comparison with seven published papers)"
date: "2026-12-09"
---

# 1. What this document does, and how to read it

This document defines a model of a *dark sector*: fields that feel gravity but none of the forces of the Standard
Model of particle physics. The model has one kind of matter field, the **dark spinor**, in two species, and one force
field of its own, the **zeugon**. We show, step by step, that

1. the gauge symmetry of the model is free of anomalies, so the model is a consistent *effective* field theory below
   a momentum cutoff $\Lambda_{\rm UV}$ (its four-fermion term is not renormalizable, so the cutoff is part of the
   model) [C:MA-ANOM]; the cutoff and the bare mass of the dark spinor are inputs of the model, not outputs: its only
   gauge coupling grows with the energy, up to a pole at $e^4\Lambda_{\rm UV}$ at one loop for the couplings of
   benchmark set A, so it does not become strong at a scale of its own [C:SP-LANDAU], and a pair amplitude far below
   the cutoff would need couplings tuned close to their critical values [C:SP-TUNE];
2. the exchange of the zeugon attracts two dark spinors of different species in the Lorentz-scalar pair channel
   [C:MA-SAMESP]; for the couplings of benchmark set A (Section 6.1) this attraction, together with the four-fermion
   term, whose form (one field of each species) and attractive sign we *assume* [A:AS-NOSAME] [A:AS-ATTR], gives the
   operator of such a pair, of spin zero,
   a nonzero vacuum expectation value [C:CS-SETA] [C:CH-COMB]: the vacuum becomes a condensate of pairs (*Cooper
   pairs*). This is found with the gap equations in the ladder truncation (Section 6.1) [A:AS-LADDER], among the
   pair channels whose O(4) spin, the spin defined after the rotation to Euclidean momenta (Section 6.2), is at most
   two; channels of higher spin are assumed to bind more weakly [A:AS-JMAX];
3. when such pairs condense in the vacuum, the symmetries break in a definite pattern: the Lorentz group
   $\mathrm{SL}(2,\mathbb C)$ survives, two abelian groups survive (one of them only when the bare mass of the dark
   spinor vanishes) [C:MA-BREAK2] [C:MA-QUOT], the zeugon becomes massive by the Higgs mechanism [C:CS-EFT], and one
   light pseudoscalar remains: the **axion**, a composite Nambu-Goldstone boson [C:MA-AXPAR] [C:CS-AXMASS];
4. the paired vacuum is stable against the competing *dynamical Dirac mass* of a single species, for the couplings
   used below (benchmark set A) and with the four-fermion term of the assumed form [A:AS-NOSAME], but not for the
   two sets with the larger zeugon coupling $\lambda_\zeta=0.3$ that were also computed (Section 6.2) [C:MC-STAB];
   this stability is computed in the ladder truncation [A:AS-LADDER] and, for the two methods whose pair amplitude
   does not depend on momentum, with the momentum-dependent kernel in their own background (Section 6.2)
   [A:AS-MASSBG];
5. the symmetry breaks once, and only once: one condensate both gives the zeugon its mass and produces the axion
   [C:SP-ONEBREAK];
   charge conjugation is an exact symmetry under which the zeugon is odd and the axion even, and the zeugon is the
   lightest state that is odd, so it is stable [C:SP-CPARITY] [C:SP-ZSTABLE]; and the axion does not couple to the
   gluons of the Standard Model: it is an axion-like particle of a dark Peccei-Quinn symmetry [C:SP-NOQCD].

The reader is assumed to know the Dirac equation, the Lagrangian formulation of field theory and what a gauge symmetry
is, at the level of a first course in quantum field theory. Every other notion is defined where it is first used and
again in Appendix A; every symbol is listed in Appendix B.

**How the statements are checked.** Every statement of physics in this document carries a tag in square brackets.
[Def] A tag of the form C:ID means that the statement was *computed* by programs of the project, and ID is the name of
the claim in the project's claims ledger, which records the checks that test it, the programming languages of those
checks and the programs that run them; the statement itself is always written out in full here, so the reader never
needs the ledger to follow the argument. A tag A:ID marks an *assumption* of the model, a tag R:ID a result cited
from the literature, whose reference is given in the text, and the tag Def marks a definition, a convention or a step
of algebra or of reasoning shown in the text. Every statement that something is absent or equal to nought was
computed in at least two independent programming languages, except where the text says that it rests on an argument,
on a cited theorem or on an assumption. The results that were checked in one programming language only are listed at
the end of Section 9.

# 2. The dark spinor

**Definition.** [Def] The *dark spinor* $\mho$ (the glyph is read "mho") is a four-component quantized fermion field
on M31, the flat space-time with one time and three space dimensions. Its four components $\mho_n(x)$, $n=1,\dots,4$,
are complex Grassmann (anticommuting) operator-valued fields: at equal times
$\{\mho_n(t,\mathbf x),\mho_{n'}^\dagger(t,\mathbf y)\}=\delta_{nn'}\,\delta^3(\mathbf x-\mathbf y)$ and
$\{\mho_n,\mho_{n'}\}=0$. It is a Dirac field: under a Lorentz transformation it transforms with the matrix
$\mathsf S_{\rm LL}$ of the group $\mathrm{SL}(2,\mathbb C)$ given in Section 3.

**What it is not.** The dark spinor carries no electric charge, no weak isospin or hypercharge, no colour and no
lepton or quark flavour, and it couples to the Standard Model only through gravity [A:AS-NOSM]. In particular it is
not any of the neutrinos of the Standard Model and it is not related to them: no term of the model contains a field of
the Standard Model [A:AS-NOSM]. The charges it does carry belong to new interactions defined in Section 4 and have
nothing to do with electric or magnetic charges.

**Species.** [Def] The model has two species of dark spinor, $\mho_1$ and $\mho_2$. They have the same Lorentz
transformation and differ in their charges under the new gauge group (Section 4). Section 8 explains why one species
is not enough. The mass parameter $m_\mho$ of the dark spinor in the Lagrangian may be zero; the model takes it to be
the same for the two species, a choice that no symmetry of the model requires [A:AS-EQMASS]. With unequal masses $m_{\mho1}$
and $m_{\mho2}$ the axion potential is proportional to the product $m_{\mho1}m_{\mho2}$, so the axion stays massless if either species is
massless, and for small masses its mass tends to $2\sqrt{m_{\mho1}m_{\mho2}}$ (Section 7) [C:SP-MASSPROD].

**Gravity.** The dark spinor couples to gravity through the spin connection of a curved space-time; that coupling is
not needed for the flat-space analysis of this document and is NOT COMPUTED here.

# 3. Conventions: metric, Dirac matrices, pair matrices

Units: the speed of light and the reduced Planck constant are set to one. Space-time indices $\mu,\nu,\rho,\sigma$ take the values $0,1,2,3$ and are summed when repeated.
[Def] The metric is $\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$. [Def] The Pauli matrices are
$\sigma_0=1_2$, $\sigma_1=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, $\sigma_2=\begin{pmatrix}0&-i\\i&0\end{pmatrix}$,
$\sigma_3=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$, with $\sigma^\mu=\sigma_\mu$ and
$\bar\sigma^\mu=(\sigma_0,-\sigma_1,-\sigma_2,-\sigma_3)$. We write $\mathsf E=i\sigma_2=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$.

[Def] The Dirac matrices of the chiral basis (suffix LL), the chirality matrix, the charge-conjugation matrix and the
pairing matrix are
$$\begin{gathered}\gamma^\mu_{\rm LL}=\begin{pmatrix}0&\sigma^\mu\\ \bar\sigma^\mu&0\end{pmatrix},\qquad
\gamma^{\rm ch}_{\rm LL}=i\gamma^0_{\rm LL}\gamma^1_{\rm LL}\gamma^2_{\rm LL}\gamma^3_{\rm LL},\\
C_{\rm LL}=i\gamma^2_{\rm LL}\gamma^0_{\rm LL},\qquad \mathsf{Sing}=C_{\rm LL}\gamma^{\rm ch}_{\rm LL}.\end{gathered}$$
From here on the suffix LL is dropped on $\gamma^\mu$, $\gamma^{\rm ch}$ and $C$. They obey the Clifford relation
$\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}1_4$ and $\gamma^{\rm ch}=\mathrm{diag}(-1,-1,1,1)$ [C:MA-CLIFF]. The upper two
components of a Dirac spinor are therefore its left-handed part ($\gamma^{\rm ch}=-1$), written $\mho_{\rm L}$, and the
lower two its right-handed part $\mho_{\rm R}$. [Def] The Dirac adjoint is $\bar\mho=\mho^\dagger\gamma^0$, and the
charge conjugate of a field is $\mho^c=C\bar\mho^{\mathsf T}$.

**Worked example 1 (the pair matrices in blocks).** Multiplying the blocks gives $\gamma^2\gamma^0=\mathrm{diag}(\sigma_2,-\sigma_2)$,
so $C=\mathrm{diag}(\mathsf E,-\mathsf E)$ and $\mathsf{Sing}=C\gamma^{\rm ch}=\mathrm{diag}(-\mathsf E,-\mathsf E)$ [C:MA-EXPLICIT]. Consequently
$$\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2=-\big(\mho_{1\rm L}^{\mathsf T}\mathsf E\,\mho_{2\rm L}+\mho_{1\rm R}^{\mathsf T}\mathsf E\,\mho_{2\rm R}\big),\qquad
\mho_1^{\mathsf T}C\,\mho_2=\mho_{1\rm L}^{\mathsf T}\mathsf E\,\mho_{2\rm L}-\mho_{1\rm R}^{\mathsf T}\mathsf E\,\mho_{2\rm R}.$$
The two expressions follow from the block forms [C:MA-EXPLICIT]. [Def] We call
$\Delta_{\rm LL}=\mho_{1\rm L}^{\mathsf T}\mathsf E\,\mho_{2\rm L}$ and $\Delta_{\rm RR}=\mho_{1\rm R}^{\mathsf T}\mathsf E\,\mho_{2\rm R}$ the left and
right pair operators, and $\Delta_S=\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2=-(\Delta_{\rm LL}+\Delta_{\rm RR})$,
$\Delta_P=\mho_1^{\mathsf T}C\,\mho_2=\Delta_{\rm LL}-\Delta_{\rm RR}$ the scalar and pseudoscalar pair operators.

**Lorentz transformations.** [Def] An element $\mathbf g$ of $\mathrm{SL}(2,\mathbb C)$ (a complex $2\times2$ matrix $M$
of determinant one) acts on a Dirac spinor through
$\mathsf S_{\rm LL}(\mathbf g)=\mathrm{diag}\big((M^\dagger)^{-1},M\big)$. Both pair matrices are antisymmetric and
Lorentz invariant, $\mathsf S^{\mathsf T}\mathsf{Sing}\,\mathsf S=\mathsf{Sing}$ and
$\mathsf S^{\mathsf T}C\,\mathsf S=C$ [C:MA-PAIRLOR]. Because they are antisymmetric, the pair operators of
anticommuting fields do not cancel: for example
$\mho^{\mathsf T}\mathsf{Sing}\,\mho=\sum_{n,n'}\mathsf{Sing}_{nn'}\mho_n\mho_{n'}$ of a single species pairs an
antisymmetric matrix with antisymmetric products of fields, so it is not identically zero [Def], and it is a Lorentz
scalar [C:MA-PAIRLOR]. Under parity, $\gamma^{0\mathsf T}\mathsf{Sing}\,\gamma^0=+\mathsf{Sing}$ and
$\gamma^{0\mathsf T}C\gamma^0=-C$, so $\Delta_S$ is a scalar (spin zero and even parity, $0^+$) and $\Delta_P$ a
pseudoscalar ($0^-$) [C:MA-PARITY]. Note the labels: the *scalar* pair contains the matrix $\gamma^{\rm ch}$, and the
pair without it is the *pseudoscalar* one, because $C$ itself is odd under parity [C:MA-PARITY].

# 4. The symmetry group $\mathrm{cg}\rtimes\mathrm{ncg}$

**The names.** [Def] The project describes the symmetry of the dark sector as a group $\mathrm{cg}\rtimes\mathrm{ncg}$:
a compact factor cg of internal (phase) symmetries, which contains the Peccei-Quinn group, and a non-compact factor
ncg that contains the Poincare group. It also names XXX the part that remains when the Lorentz group is split off,
and UNK an unbroken factor not known in advance. XXX and UNK are placeholder names, kept from the statement of the
problem: they label groups that the analysis has to identify. This section defines each of these groups for the
present model, except UNK, which is identified in Section 6.3.

**The non-compact factor.** [Def] $\mathrm{ncg}$ is the Poincare group of M31, the semidirect product
$\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4$ of the Lorentz spin group and the group $\mathrm T_4$ of translations; in
this notation the group on the side of the open bracket, $\mathrm T_4$, is the normal subgroup. It is non-compact, and
its finite-dimensional representations other than the trivial one are not unitary: for example
$\mathsf S_{\rm LL}^\dagger\mathsf S_{\rm LL}\neq1_4$ for a boost.

**The compact factor: what the Lagrangian allows.** The Lagrangian of Section 5 contains the dark spinors only through
the vector currents $\bar\mho_i\gamma^\mu\mho_i$, through the gauge coupling (which has the same charge on both
chiralities of a species) and through the mass term. [Def] A vector current contains only the products
$\mho_{i\rm L}^\dagger\mho_{i\rm L}$ and $\mho_{i\rm R}^\dagger\mho_{i\rm R}$, so when $m_\mho=0$ the Lagrangian is
invariant under an independent phase rotation of each of the four chiral fields $\mho_{1\rm L}$, $\mho_{1\rm R}$,
$\mho_{2\rm L}$, $\mho_{2\rm R}$: the internal symmetry is a four-dimensional torus $\mathrm U(1)^4$.

**Charges.** [Def] A field of charge $q$ under a $\mathrm U(1)$ with parameter $\alpha$ transforms as
$\mho\to e^{-iq\alpha}\mho$; this is the convention of the gauge transformation of the zeugon,
$\mho_i\to e^{-iq_i\alpha(x)}\mho_i$ with $\mathcal Z_\mu\to\mathcal Z_\mu+\partial_\mu\alpha/g_\zeta$. [Def] We choose
the four generators of the torus as follows:

| group | parameter | action | $\mho_{1\rm L}$ | $\mho_{1\rm R}$ | $\mho_{2\rm L}$ | $\mho_{2\rm R}$ |
|:--|:--|:--|:--|:--|:--|:--|
| $\mathrm U(1)_\zeta$ (gauged) | $\alpha(x)$ | $\mho_i\to e^{-iq_i\alpha}\mho_i$, $q_1=2$, $q_2=-1$ | $2$ | $2$ | $-1$ | $-1$ |
| $\mathrm U(1)_{\rm D3}$ | $\beta_{\rm D3}$ | $\mho_1\to e^{-i\beta_{\rm D3}}\mho_1$, $\mho_2\to e^{+i\beta_{\rm D3}}\mho_2$ | $1$ | $1$ | $-1$ | $-1$ |
| $\mathrm U(1)_{\rm PQ}$ | $\beta_{\rm PQ}$ | $\mho_i\to e^{+i\beta_{\rm PQ}\gamma^{\rm ch}}\mho_i$ | $1$ | $-1$ | $1$ | $-1$ |
| $\mathrm U(1)_{\rm A3}$ | $\beta_{\rm A3}$ | $\mho_1\to e^{+i\beta_{\rm A3}\gamma^{\rm ch}}\mho_1$, $\mho_2\to e^{-i\beta_{\rm A3}\gamma^{\rm ch}}\mho_2$ | $1$ | $-1$ | $-1$ | $1$ |

$\mathrm U(1)_\zeta$ is *gauged*: its parameter may depend on the point of space-time, and its gauge field is the
zeugon $\mathcal Z_\mu$. The other three are global. $\mathrm U(1)_{\rm D3}$ counts the difference of the numbers of
the two species; $\mathrm U(1)_{\rm PQ}$, the Peccei-Quinn group, rotates the two chiralities of both species in
opposite directions; $\mathrm U(1)_{\rm A3}$, the *species-odd axial* group, does the same with opposite signs for the
two species.

**Why not the dark-spinor number.** The total number of dark spinors, $\mathrm U(1)_{\rm D}$ with charges $1,1,1,1$, is
not an independent generator: on every field $2\,Q_\zeta=Q_{\rm D}+3\,Q_{\rm D3}$, so D is a combination of the gauged
charge and D3, and in particular $\mathrm D-2\zeta=-3\,\mathrm{D3}$ acts on the fields exactly as a multiple of D3
[C:MA-GROUP2]. The four generators of the table, in contrast, are linearly independent: the determinant of their
charge matrix is $-8$, so they generate the whole torus of chiral phases, and a finite set of eight choices of the
four parameters (for example $\beta_{\rm PQ}=\beta_{\rm A3}=\pi$) acts as the identity [C:MA-GROUP2]. [Def] Therefore
$$\mathrm{cg}=\big(\mathrm U(1)_\zeta\times\mathrm U(1)_{\rm D3}\times\mathrm U(1)_{\rm PQ}\times\mathrm U(1)_{\rm A3}\big)/K_8,$$
where $K_8$ is that finite subgroup of order eight; as a group cg is the torus $\mathrm U(1)^4$ of the four chiral
phases [C:MA-GROUP2].

**The full group and XXX.** [Def] The internal group commutes with the Poincare group, so in
$\mathrm{cg}\rtimes\mathrm{ncg}$ the action of ncg on cg is trivial and the semidirect product is a direct product.
Splitting off the Lorentz group,
$$\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes\mathrm{XXX},\qquad \mathrm{XXX}=\mathrm{cg}\times\mathrm T_4 ,$$
where XXX is the normal subgroup (translations and internal phases) and $\mathrm{SL}(2,\mathbb C)$ acts on it by
rotating the translations [Def].

**Worked example 2 (charges of a pair).** A product of fields carries the sum of their charges. Reading the table,
$\Delta_{\rm LL}=\mho_{1\rm L}^{\mathsf T}\mathsf E\mho_{2\rm L}$ has charges $(\zeta,\mathrm{D3},\mathrm{PQ},\mathrm{A3})=(1,0,2,0)$ and
$\Delta_{\rm RR}$ has $(1,0,-2,0)$ [C:MA-BREAK2]. The Dirac mass term $\bar\mho_{i\rm R}\mho_{i\rm L}$ has charge
$q(\mho_{i\rm L})-q(\mho_{i\rm R})$: zero under $\zeta$ and D3, $+2$ under PQ for both species, and $+2$ or $-2$ under
A3 for species 1 or 2 [C:MA-BREAK2]. A PQ rotation by $\beta_{\rm PQ}$ acts on the spinors with $U=e^{+i\beta_{\rm PQ}\gamma^{\rm ch}}$, and it
turns the scalar pair matrix into a mixture,
$U^{\mathsf T}\mathsf{Sing}\,U=\cos(2\beta_{\rm PQ})\,\mathsf{Sing}+i\sin(2\beta_{\rm PQ})\,C$
[C:MA-PQROT].

# 5. The Lagrangian and the potential $V_{\rm ds}$

[Def] The Lagrangian density of the model is
$$\mathcal L=\sum_{i=1,2}\bar\mho_i\big(i\gamma^\mu D_\mu-m_\mho\big)\mho_i-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}
-V_{\rm ds}^{(4)},\qquad D_\mu\mho_i=(\partial_\mu+ig_\zeta q_i\mathcal Z_\mu)\mho_i,$$
with $\mathcal Z_{\mu\nu}=\partial_\mu\mathcal Z_\nu-\partial_\nu\mathcal Z_\mu$, the gauge coupling $g_\zeta$ and
$\alpha_\zeta=g_\zeta^2/(4\pi)$. [Def] The self-interaction potential of the dark spinor is the sum of a quadratic and a
quartic term in the fields,
$$V_{\rm ds}=\underbrace{m_\mho\sum_i\bar\mho_i\mho_i}_{\text{quadratic}}\;
\underbrace{-\,G_{\rm 4f}\,\big(\bar\mho_1\gamma^\mu\mho_1\big)\big(\bar\mho_2\gamma_\mu\mho_2\big)}_{\text{quartic, }V_{\rm ds}^{(4)}},$$
where the quadratic part is the mass term written in the Dirac operator of $\mathcal L$.

**Symmetries of the two terms.** The quartic part is a product of vector currents, so it is invariant under all of
cg [Def]. The mass term joins L and R; it is invariant under $\mathrm U(1)_\zeta$ and D3 but breaks PQ and A3
explicitly [C:MA-BREAK2]; this explicit breaking gives the axion its mass (Section 7).

**The form and the sign of the quartic term are assumptions.** [Def] Write $J_i^\mu=\bar\mho_i\gamma^\mu\mho_i$ for the
current of species $i$. Integrating out a zeugon of large mass $M_h$ (the low-energy, or Fermi, limit of one-zeugon
exchange) gives $-(g_\zeta^2/2M_h^2)\,J_\zeta\!\cdot\!J_\zeta$ with $J_\zeta=2J_1-J_2$, that is
$+(2g_\zeta^2/M_h^2)\,J_1\!\cdot\!J_2-(2g_\zeta^2/M_h^2)\,J_1\!\cdot\!J_1-(g_\zeta^2/2M_h^2)\,J_2\!\cdot\!J_2$ in $\mathcal L$
[C:SP-FERMI]. The quartic term with $G_{\rm 4f}>0$ has the sign of the first, inter-species term, so in the mixed pair
channel it acts like the exchange of a heavy zeugon. The analogy stops there. The same exchange also contains terms
with two fields of one species, and these attract the particle-antiparticle (Dirac-type) channel of $\mho_1$ twice as
strongly as the pair channel [C:SP-CHANNELS]; for any set of massive neutral vectors the pair channel is never more
attractive than the stronger Dirac-type channel [C:SP-VECBOUND]. The quartic term of $V_{\rm ds}$, which has no
same-species part, is therefore not the low-energy limit of the exchange of massive vectors: that it contains only the
product $J_1\!\cdot\!J_2$ is an assumption of the model [A:AS-NOSAME], and so is the sign $G_{\rm 4f}>0$ [A:AS-ATTR].
**The channel table SP-CHANNELS.** [Def] The zeugon couples to $J_\zeta=2J_1-J_2$, so in the units of
[C:SP-FERMI] $\mho_1$ carries the zeugon charge $2$ and $\mho_2$ the charge $-1$, and an antiparticle carries the opposite
charge. In the spin-zero channels, the exchange of one zeugon attracts two constituents whose charges have a negative
product and repels them when the product is positive [C:SP-CHANNELS]. The table lists the six spin-zero channels with
the product of the charges, the sign, the ladder coupling (the coupling of the momentum-dependent exchange, in units
of the coupling $\lambda$ of the mixed pair) and, for orientation only, the strength of the zeugon's Fermi limit at set
A in units of the critical contact coupling (one) [C:SP-CHANNELS]; the last column gives what the ladder computation
of the condensation document (Stage 3) finds in set A.

| channel | charge product | zeugon force | ladder coupling | Fermi-limit strength | ladder computation, set A |
|:--|:--|:--|:--|:--|:--|
| pair $\mho_1\mho_2$ | $-2$ | attractive | $\lambda$ | $21.9$ | condenses: the spin-zero doublet leads every mixed pair channel of spin $J\le2$ [C:CH-COMB] |
| Dirac $\bar\mho_1\mho_1$ | $-4$ | attractive | $2\lambda$ | $43.8$ | unstable in the normal vacuum in the Feynman gauge, stable in the Landau gauge [C:MC-NORMAL]; stable in the paired vacuum [C:MC-STAB] |
| Dirac $\bar\mho_2\mho_2$ | $-1$ | attractive | $\lambda/2$ | $10.95$ | stable in the paired vacuum [C:MC-STAB] |
| pair $\mho_1\mho_1$ | $+4$ | repulsive | $2\lambda$ | $43.8$ | stable; the ladder attracts it in some channels of odd parity, but it would pair only for $\lambda\ge1.006$ [C:CH-SAMESP] |
| pair $\mho_2\mho_2$ | $+1$ | repulsive | $\lambda/2$ | $10.95$ | stable; it would pair only for $\lambda\ge4.03$ [C:CH-SAMESP] |
| Dirac $\bar\mho_1\mho_2$ | $+2$ | repulsive | $\lambda$ | $21.9$ | stable [C:CH-SAMESP] |

The strongest attraction of the zeugon is in the Dirac channel of $\mho_1$, not in the pair; the pair wins in set A
because the contact term $G_{\rm 4f}J_1\!\cdot\!J_2$ acts in the pair channel and not in the Dirac channels
[C:MA-FIERZPA] [C:MC-STAB], and because the contact term has no part of one species [A:AS-NOSAME], whose size the
condensation document bounds [C:SS-WINDOW].

Contact interactions of four fermions that condense above a critical coupling are the mechanism of the model of Nambu
and Jona-Lasinio [R:LIT-NJL] (Y. Nambu and G. Jona-Lasinio, Physical Review 122, 345 (1961)) and of the composite
Higgs boson of Bardeen, Hill and Lindner [R:LIT-BHL] (W. A. Bardeen, C. T. Hill and M. Lindner, Physical Review D 41,
1647 (1990)), where they join a fermion and an antifermion; here the contact term joins two fermions of different
species. [Def] Its dimensionless form is $\kappa_{\rm 4f}=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$, where
$\Lambda_{\rm UV}$ is the momentum cutoff of the dark sector.

**The potential in the language of pairs (Fierz rearrangement).** Rewriting the product of currents as a sum of
products of pair operators (a Fierz rearrangement, which reorders the four Grassmann fields) gives, for every pair
matrix $\Gamma_X C$ with $\Gamma_X$ one of the sixteen matrices $1_4$, $\gamma^{\rm ch}$, $\gamma^\mu$,
$\gamma^\mu\gamma^{\rm ch}$, $\tfrac i2[\gamma^\mu,\gamma^\nu]$, a coefficient $c_X$ of the product
$(\text{pair }X)^\dagger(\text{pair }X)$. The scalar and pseudoscalar coefficients are equal, $c_S=c_P=1$, and there
is no scalar-pseudoscalar cross term [C:MA-FIERZSP]. The vector and axial-vector pair coefficients are
$-\tfrac12\eta_{\mu\mu}$ and the tensor coefficients are zero, with no off-diagonal terms [C:MA-FIERZALL]. So the quartic
potential attracts in the two spin-zero pair channels with equal weight, and in the spatial components $\mu=1,2,3$ of
the vector and axial-vector pair channels (the physical spin-one states) with half that weight [C:MA-FIERZALL].

**Worked example 3 (equal scalar and pseudoscalar weights).** Because $c_S=c_P$ [C:MA-FIERZSP], the quartic term
depends on the spin-zero pairs only through $|\Delta_S|^2+|\Delta_P|^2$. By worked example 1,
$\Delta_S=-(\Delta_{\rm LL}+\Delta_{\rm RR})$ and $\Delta_P=\Delta_{\rm LL}-\Delta_{\rm RR}$; for any two operators $\mathcal O_1$ and $\mathcal O_2$,
$(\mathcal O_1+\mathcal O_2)^\dagger(\mathcal O_1+\mathcal O_2)+(\mathcal O_1-\mathcal O_2)^\dagger(\mathcal O_1-\mathcal O_2)
=2(\mathcal O_1^\dagger\mathcal O_1+\mathcal O_2^\dagger\mathcal O_2)$, because the cross terms cancel; hence
$|\Delta_S|^2+|\Delta_P|^2=2(|\Delta_{\rm LL}|^2+|\Delta_{\rm RR}|^2)$, where $|\mathcal O|^2$ stands for
$\mathcal O^\dagger\mathcal O$ for an operator $\mathcal O$ [Def]. This form is invariant under
PQ, which only changes the phases of $\Delta_{\rm LL}$ and $\Delta_{\rm RR}$; at $m_\mho=0$ the scalar and the
pseudoscalar pair are therefore equivalent, and only the mass term distinguishes them (Section 7).

# 6. Condensation, breaking pattern, the zeugon and the custodial group

## 6.1 How the condensate is computed

[Def] A *condensate* is a nonzero vacuum expectation value of a product of fields, here of a pair operator. Whether
the attraction of Section 5 produces one is a question of dynamics. [Def] Some words first. The *self-energy* of the
dark spinor is the part of its inverse propagator that the interaction adds to the free one. In the inverse propagator
the coefficient of $\gamma^\mu p_\mu$, which is one for a free field, is the *wave-function factor*; the part without
Dirac matrices is a momentum-dependent mass or, in a paired vacuum, a *pair amplitude*: the pairing (off-diagonal)
part of the self-energy, which joins a dark spinor with the charge conjugate of its partner. The loop integrals are
evaluated after the energy variable has been rotated to the imaginary axis, $p^0=ip_4$; the momenta are then
*Euclidean*, $p^2=p_1^2+p_2^2+p_3^2+p_4^2\ge0$, and a cutoff $p^2\le\Lambda_{\rm UV}^2$ is a sphere in four
dimensions. A *gap equation* is the condition that the self-energy equal the loop built from the propagator that
contains it. The word *gap* in this name, and in *gap function*, refers to the pair amplitude, by a convention of the
literature; the pair amplitude equals the energy gap (Appendix A) only when it does not depend on momentum and
$m_\mho=0$. The project answers the question of dynamics with three methods, all in the *ladder* (rainbow)
approximation, in which the self-energy of the dark spinor is the one-loop diagram with the full propagator and the
bare interaction, the wave-function factor is one and the Euclidean momenta are cut off at $\Lambda_{\rm UV}$
[A:AS-LADDER]:

* **CJT** (Cornwall, Jackiw and Tomboulis): the effective potential as a functional of the full propagator; it is
  stationary when the momentum-dependent *gap function* $\Sigma(p)$, the pairing part of the self-energy, obeys the
  gap equation.
* **HS** (Hubbard and Stratonovich): an auxiliary boson field $\Delta$ for the pair turns the four-fermion term into
  a fermion bilinear; integrating out the fermions gives a potential for a constant $\Delta$.
* **KS** (Kohn and Sham): the CJT potential evaluated on the propagator of free quasi-particles with a constant
  pair amplitude $\Delta$, minimized over $\Delta$.

[Def] The zeugon exchange enters each method with the coupling $\lambda_\zeta=\alpha_{\rm eff}/\pi$, where
$\alpha_{\rm eff}=q_1(-q_2)\,\alpha_\zeta=2\alpha_\zeta$ contains the product of the charges that the zeugon couples in
the pair channel; the contact term enters with $\kappa_{\rm 4f}$. [Def] The *decay constant* $F_{\rm PS}$ of the phase of
the pair, the constant that normalizes its kinetic term (Section 6.4), is given by the formula of Pagels and Stokar
[R:LIT-PAGELS] (H. Pagels and S. Stokar, Physical Review D 20, 2947 (1979)). For a pair amplitude $\Sigma(p)$ that
depends on the Euclidean momentum $p$ it reads
$$F_{\rm PS}^2=\frac{d_{\rm PS}}{4\pi^2}\int_0^{\Lambda_{\rm UV}^2}dp^2\,p^2\,
\frac{\Sigma(p)^2-\tfrac12p^2\,\Sigma(p)\,d\Sigma(p)/dp^2}{\big(p^2+\Sigma(p)^2\big)^2}$$
[R:LIT-PAGELS], where $d_{\rm PS}$ is the number of internal states summed in the fermion loop; for the quarks of
quantum chromodynamics it is the number of colours, three. The dark spinor has no such internal index, so
$d_{\rm PS}=1$ here [Def]. For a constant pair amplitude $\Sigma(p)=\Delta$ the formula then reduces to
$F_{\rm PS}^2=4\Delta^2\mathcal I_2(\Delta^2)$, with the loop integral
$\mathcal I_2(u)=\frac1{16\pi^2}\big[\ln(1+\Lambda_{\rm UV}^2/u)-\Lambda_{\rm UV}^2/(\Lambda_{\rm UV}^2+u)\big]$ of a squared
mass $u>0$ [C:CS-PS]. [Def] The *benchmark set A* is the choice $\kappa_{\rm 4f}=0.9$, $\lambda_\zeta=0.15$ (so
$\alpha_\zeta=0.236$); both couplings are dimensionless, and every dimensionful number below is given in units of the
cutoff, $\Lambda_{\rm UV}=1$.

**Result.** In set A all three methods find a paired vacuum, with pair amplitudes (the pairing part of the
self-energy) $0.2328$ (CJT, at zero momentum), $0.1992$ (HS) and $0.1869$ (KS) in units of the cutoff [C:CS-SETA]; with
the same $\kappa_{\rm 4f}$ and no zeugon none of the three methods finds one [C:CS-NOZEUGON], so in set A the zeugon
mediates the pairing [C:CS-MEDIATE]. The ladder depends on the gauge chosen for the zeugon propagator. [Def] Two gauges are used: the
*Feynman gauge*, in which the Euclidean propagator of a zeugon of momentum $\ell$ is $\delta_{\mu\nu}/(\ell^2+M_\zeta^2)$,
and the *Landau gauge*, in which it is $(\delta_{\mu\nu}-\ell_\mu\ell_\nu/\ell^2)/(\ell^2+M_\zeta^2)$, with
$\delta_{\mu\nu}$ the Kronecker symbol and $M_\zeta$ the mass of the zeugon, which it acquires in the paired vacuum by
the Higgs mechanism (Section 6.4) [C:CS-EFT] and which the programs determine together with the pair amplitude
[C:CS-SETA]. Set A is paired in all three methods in the Feynman gauge [C:CS-SETA] and in the Landau gauge [C:MC-SETA-L].

**Why set A.** Set A is one representative point of a window of couplings. On the grid
$\kappa_{\rm 4f}\in\{0.8,0.9,0.95\}$, $\lambda_\zeta\in\{0.10,0.15,0.20,0.25\}$ every point except $(0.8,0.10)$ meets every
requirement of this document: pairing in all three methods and in both gauges, stability against a dynamical mass, a
paired vacuum below the vacuum with a dynamical mass, and $\kappa_{\rm 4f}<1$, so that the contact term alone does not
pair [C:MC-WINDOW]. The excluded point lies on the line $\kappa_{\rm 4f}=1-2\lambda_\zeta$ on which, in the
Feynman gauge, the HS and KS methods begin to pair [C:CS-CONSTCRIT]; there the Landau gauge gives no pair amplitude
in any of the three methods [C:MC-WINDOWX]. Set A was chosen by convention among these points as an interior point of
the window: its four
neighbours on the grid, $(0.8,0.15)$, $(0.95,0.15)$, $(0.9,0.10)$ and $(0.9,0.20)$, also meet every requirement
[C:MC-WINDOW], so its conclusions do not hinge on a fine adjustment of the couplings.

## 6.2 Which channel condenses

**Pair channels.** Among the pair channels of one $\mho_1$ and one $\mho_2$ (the *mixed-species* channels) of spin
$J\le2$, computed with the full momentum dependence, the contact term and the zeugon, the two spin-zero pairs
$\{\Delta_S,\Delta_P\}$ need the smallest coupling, in both gauges [C:CH-COMB]. In set A, in the Feynman gauge and with
the zeugon mass $M_\zeta^2=0.0064$ (in units of the cutoff) used for this comparison, they form the only one of these
channels in which the vacuum without a condensate is unstable towards pairing: the leading eigenvalue of the ladder
kernel of a channel, linearized about that vacuum, is $1.197$ for them and at most $0.327$ for every other channel
[C:CH-COMB]. [Def] A channel is unstable when this eigenvalue exceeds one: a small pair amplitude in it then grows when
the linearized gap equation is iterated.
[Def] Here the *O(4) spin* $J$ of a channel is defined after the rotation to Euclidean momenta, which turns the Lorentz
group into the rotation group $O(4)$ of four-dimensional Euclidean space: it is the rank of the irreducible $O(4)$
tensor, built from Dirac matrices and the direction of the momentum, by which the pair amplitude of the channel
transforms. Pairs of one species are excluded in set A by the computation of Section 6.4, done in the *normal
vacuum*, the vacuum without a condensate [C:CH-SAMESP]. The scalar and the pseudoscalar pair are degenerate in this
competition, and so is every channel with its partner, whose Dirac matrix is multiplied by $\gamma^{\rm ch}$; the
reason is a symmetry [Def]. At $m_\mho=0$ the axial rotation of species 1 alone,
$\mho_1\to e^{i\beta\gamma^{\rm ch}}\mho_1$ with $\mho_2$ unchanged, is the combination $\tfrac12(\mathrm{PQ}+\mathrm{A3})$
of Section 4 (charges $1,-1,0,0$ on $\mho_{1\rm L},\mho_{1\rm R},\mho_{2\rm L},\mho_{2\rm R}$), and it leaves the
Lagrangian invariant. It turns the matrix $\Gamma_{\rm pair}$ of a pair $\mho_1^{\mathsf T}\Gamma_{\rm pair}\mho_2$ into
$e^{i\beta\gamma^{\rm ch}}\Gamma_{\rm pair}=\cos\beta\,\Gamma_{\rm pair}+i\sin\beta\,\gamma^{\rm ch}\Gamma_{\rm pair}$,
and the ladder kernel commutes with it: zeugon exchange and the contact term couple vector currents, so along the line
of species 1 the kernel contains the Dirac matrices of one vertex and of one massless propagator, a product of two,
which commutes with $\gamma^{\rm ch}$. A channel and its partner therefore have the same eigenvalues; for the scalar
pair the partner is the pseudoscalar one, because $\gamma^{\rm ch}\mathsf{Sing}=C$. The programs confirm the equality
numerically, in one language [C:CH-G5]. Channels of spin $J\ge3$ are assumed to bind more weakly [A:AS-JMAX].

**Particle-antiparticle channels (a dynamical Dirac mass).** The zeugon also attracts a dark spinor and its own
antiparticle, which would give the species a dynamical Dirac mass $\bar\mho_i\mho_i$ and break PQ and A3 without
breaking $\mathrm U(1)_\zeta$. The strength of zeugon exchange in the particle-antiparticle channel
$\bar\mho_i\mho_j$ is $q_iq_j$: it is $4$ for species 1 and $1$ for species 2, attractive, which is twice and half the
strength $2$ of the pair channel, and $-2$, repulsive, for the mixed channel [C:MA-SAMESP]. The contact term contains
each species once, because the model assumes that the quartic term is the product of the currents of the two species,
with no operator of two fields of one species [A:AS-NOSAME]. Its direct (Hartree) term could give species $i$ a diagonal self-energy only through the expectation
value $\langle\bar\mho_j\gamma^\mu\mho_j\rangle$ of the vector current of the other species, which a Lorentz-invariant
vacuum does not have, because it would single out a direction of space-time [Def]. Its exchange (Fock) terms in the
particle-antiparticle channels are read off from its exact Fierz rearrangement, which contains only the mixed
bilinears $\bar\mho_1\Gamma\mho_2$ and $\bar\mho_2\Gamma\mho_1$, with $\Gamma$ running over the sixteen Dirac matrices,
so they can produce only a mixed self-energy [C:MA-FIERZPA]. The contact term therefore does not contribute to the
diagonal mass channels [C:MA-FIERZPA]. The mass channel of species 1 is the dangerous competitor, with twice the
zeugon coupling of the pair. The
computation gives:

* in set A the paired vacuum is stable against small Dirac masses of both species, in all three methods and in both
  gauges [C:MC-STAB]; for HS and KS, whose pair amplitude does not depend on momentum, the stability is computed with
  the momentum-dependent ladder kernel, in the background of their constant pair amplitude and with their own zeugon
  mass [A:AS-MASSBG]; in the CJT method, the only one used for this comparison, its energy lies far below that of a
  vacuum with a dynamical mass of species 1 alone, within the CJT energy functional, which leaves out parts of the
  two-loop functional of the same approximation [C:MC-MASSPH] [C:CS-CJTSTAT]. The full two-loop functional of the same approximation, which adds the exchange of one zeugon between the normal components of the propagator (it gives each species a wave-function factor, the factor that multiplies $\gamma^\mu k_\mu$ in its inverse propagator) and the one-loop energy of the zeugon itself, has since been computed with the zeugon held at the mass of its Higgs relation [A:AS-MASSONLY] and without the running of the zeugon coupling [A:AS-QUENCH]: the paired vacuum of set A remains below the normal vacuum and below the phase with a Dirac mass of species 1 in both gauges [C:TL-SETA-ORDER], and its energy relative to the normal vacuum becomes $-3.890\times10^{-6}$ in the Feynman gauge, fifteen times smaller in magnitude than the CJT value, and $-2.589\times10^{-5}$ in the Landau gauge, in units of the fourth power of the cutoff [C:TL-SETA].;
* for the two sets computed with the larger zeugon coupling $\lambda_\zeta=0.3$, set R ($\kappa_{\rm 4f}=0.45$) and
  set Z ($\kappa_{\rm 4f}=0$), the paired vacuum is unstable towards a dynamical mass of species 1, and within the
  CJT functional the mass phase lies lower: these two sets give no superfluid [C:MC-STAB] [C:MC-MASSPH].

The stability of set A rests on two computations, the linear stability of the paired vacuum against small masses and
the comparison with the pure mass phase, and on the assumed form of the contact term [A:AS-NOSAME]. A phase with both a pair condensate and a mass, which could be reached through
a first-order transition, was searched for within the CJT functional from eight starting points in each set and gauge
(Section 7.4 of the condensation document): no start converges to one, and the paired vacuum of set A is the only
linearly stable vacuum reached, also against small changes of the pair amplitude and both masses together
[C:CX-NOCOEX] [C:CX-SETA]. The assumed form of the contact term can be weakened: within the CJT functional and with
one term at a time, terms of one species $G_{ii}J_i\!\cdot\!J_i$ up to $r_1=-G_{11}/G_{\rm 4f}<0.385$ and
$r_2<0.576$ leave the paired vacuum below the mass phase, and down to $r_1>-0.775$, $r_2>-0.613$ leave the channels
of one species of the normal vacuum stable (Section 7.5 of the condensation document) [C:SS-WINDOW]. A vacuum in which
only one chirality pairs lies above the paired vacuum and is unstable (Section 7.6) [C:OC-ORDER] [C:OC-STAB]. Within
these computations, the
condensate of the model, for the couplings of set A, is the spin-zero pair of the two species [C:MC-STAB]
[C:MC-MASSPH].

**Which parity.** [Def] A *quasi-particle* is a one-fermion excitation of the paired vacuum. Because the condensate
joins a dark spinor with the charge conjugate of its partner, a quasi-particle is a superposition of a dark spinor of
one species and an antiparticle of the other, which in the language of many-body physics is called a *hole* (a
particle missing from a filled vacuum). The *zero-point energy* is the energy of the vacuum written as a sum over the
modes of the quasi-particles, to which each fermionic mode contributes minus half its energy. The scalar and the
pseudoscalar pair are equivalent at $m_\mho=0$ (worked example 3). With a mass,
the scalar pair gives every quasi-particle the mass $\sqrt{\Delta^2+m_\mho^2}$ [C:CS-BDGS], the pseudoscalar pair gives
$|\Delta-m_\mho|$ and $\Delta+m_\mho$ [C:CS-BDGP], and the zero-point energy is lower for the scalar pair
[C:CS-SELS]. The mass term therefore selects the condensate $0^+$, of spin $S=0$ and even parity: this is the
*superfluid* solution of the model, a vacuum with a condensate of charged pairs (Section 6.3 explains the name).

## 6.3 Which symmetries survive

[Def] In the effective description of the condensed phase the pair operators are represented by *pair fields*,
with the charges and the parity of the operators, which we denote by the same letters. Write their vacuum values as
$\langle\Delta_{\rm LL}\rangle=v\,e^{i\theta_{\rm L}}$ and $\langle\Delta_{\rm RR}\rangle=v\,e^{i\theta_{\rm R}}$; parity
exchanges $\Delta_{\rm LL}$ and $\Delta_{\rm RR}$ up to sign [C:MA-PARITY], and the selected condensate is parity even
[C:CS-SELS], so the two moduli are equal. [Def] When the two phases are equal, $\theta_{\rm L}=\theta_{\rm R}=\phi$, the two pair fields combine into a single
*pair field* $\Delta=|\Delta|\,e^{i\phi}$, normalized so that $|\Delta_{\rm LL}|^2+|\Delta_{\rm RR}|^2=|\Delta|^2$; it
carries the zeugon charge $q_\Delta=q_1+q_2=1$ of both condensates (worked example 2), and it is the field of the
effective Lagrangian of Section 6.4. Its modulus in the vacuum, $\rho_0$, is the pair amplitude of Section 6.1 (for a
pair amplitude that does not depend on momentum), and $\rho_0^2=2v^2$. A combination of the generators of cg is unbroken if it leaves both
condensates invariant. By worked example 2 the condensates are charged under $\zeta$ and PQ and neutral under D3 and
A3, so $\mathrm U(1)_\zeta$ and $\mathrm U(1)_{\rm PQ}$ are broken and $\mathrm U(1)_{\rm D3}$ and $\mathrm U(1)_{\rm A3}$
are not [C:MA-BREAK2]. The pair is a Lorentz scalar, so $\mathrm{SL}(2,\mathbb C)$ is unbroken [C:MA-PAIRLOR], and a
constant condensate does not break the translations [Def]. [Def] With the names of Section 4, the breaking pattern at
$m_\mho=0$ is
$$\begin{gathered}\mathrm{SL}(2,\mathbb C)\ltimes\big(\mathrm{cg}\times\mathrm T_4\big)
\;\longrightarrow\;\mathrm{SL}(2,\mathbb C)\ltimes\big((\mathrm{UNK}\times\mathrm U(1)_{\rm cust})/\mathbb Z_2\times\mathrm T_4\big),\\
\mathrm{UNK}=\mathrm U(1)_{\rm A3},\qquad \mathrm U(1)_{\rm cust}=\mathrm U(1)_{\rm D3},\end{gathered}$$
[C:MA-BREAK2] [C:MA-QUOT]. The quotient by the group $\mathbb Z_2$ of order two records that the two unbroken groups
share one element: the rotation by $\pi$ of A3 and the rotation by $\pi$ of D3 both multiply every chiral field by
$-1$, so the pair of parameters $(\pi,\pi)$ acts as the identity, and the subgroup of cg that the two groups generate
is $(\mathrm U(1)_{\rm A3}\times\mathrm U(1)_{\rm D3})/\mathbb Z_2$, still a torus of dimension two; no other element
of cg leaves both condensates invariant [C:MA-QUOT]. [Def] The element $-1_2$ of $\mathrm{SL}(2,\mathbb C)$, a
rotation by $2\pi$, also multiplies every spinor by $-1$, since $\mathsf S_{\rm LL}(-1_2)=-1_4$, and it leaves every
boson invariant; on the fields of the model it therefore acts like the common element of A3 and D3. This fixes how
the factors of the unbroken group are glued together and changes none of the statements about which symmetries are
broken. The formula above displays the group before this last identification: the element made of $-1_2$ and the
rotation by $\pi$ of A3 acts on every field as the identity, so the group that acts faithfully on the fields is the
quotient of the displayed group by the group $\mathbb Z_2$ that this element generates [Def]. When $m_\mho\neq0$ the
mass term breaks A3 explicitly, and only $\mathrm U(1)_{\rm D3}$ remains exact [C:MA-BREAK2]: UNK is an approximate
symmetry, exact in the limit $m_\mho\to0$ provided that the effects of its anomaly (Section 7) are neglected, as this
document assumes [A:AS-NOINST], and that no other explicit breaking is present (Section 7) [A:AS-PQQUAL].

**The two phase modes.** Two generators are broken, so there are two phase modes. Write
$\theta_\pm=\tfrac12(\theta_{\rm L}\pm\theta_{\rm R})$. The even combination $\theta_+$ is shifted by $\mathrm U(1)_\zeta$,
and the odd combination $\theta_-$ is odd under parity and is shifted by PQ alone among the four generators, because the
condensates have charges $(1,1)$ under $\zeta$, $(2,-2)$ under PQ and none under D3 and A3 [C:MA-AXPAR] [C:MA-BREAK2].
Because $\mathrm U(1)_\zeta$ is gauged, $\theta_+$ is absorbed by the zeugon (the Higgs mechanism): it becomes the
longitudinal state of a massive spin-one particle. The odd combination remains a physical pseudoscalar: the axion.

**The symmetry breaks once, and only once.** Every Lorentz-scalar bilinear of two dark spinor fields carries the PQ
charge $+2$ or $-2$, and none carries a zeugon charge without a PQ charge [C:SP-SCALARPQ]. A parity-invariant condensate
of any zeugon-charged Lorentz-scalar bilinear therefore breaks $\mathrm U(1)_\zeta$ and PQ together: one phase is eaten
by the zeugon and one is a Nambu-Goldstone boson of PQ [C:SP-ONEBREAK]. In this model a single condensate, the
spin-zero pair, gives the zeugon its mass by the Higgs mechanism and produces the axion: the symmetry breaks once, and
the superfluid is the phase of this one breaking. A second condensate that carries no zeugon charge, such as a
dynamical Dirac mass $\langle\bar\mho_1\mho_1\rangle$ of species 1, would be a second breaking: it would break A3 as
well and leave only D3 [C:SP-UNBROKEN], and it would give the zeugon no mass. For the couplings of set A the paired
vacuum is stable against small Dirac masses and lies far below the pure mass phase (Section 6.2) [C:MC-STAB]
[C:MC-MASSPH], so within these computations no second breaking occurs; a phase with both condensates is not reached within the CJT
functional from eight starts [C:CX-NOCOEX], as Section 6.2 states.

**A remark on gauge invariance.** A gauge symmetry cannot be broken spontaneously in the strict sense (Elitzur's
theorem): without a fixed gauge only gauge-invariant operators can have nonzero expectation values [R:LIT-ELITZUR]
(S. Elitzur, Physical Review D 12, 3978 (1975)). The statements above are made
in a fixed gauge (the unitary gauge, in which the condensate is real), and the physical content, the massive zeugon
and the gap of the fermions, is gauge invariant. In this sense the paired phase of a gauged $\mathrm U(1)$ is a
*Higgs phase*; we follow the common usage and also call it a superfluid.

**The gauge-invariant order parameter and the number of vacua.** [Def] The product $\Delta_{\rm LL}\Delta_{\rm RR}^\dagger$
carries the charges $(0,0,4,0)$ under $(\zeta,\mathrm{D3},\mathrm{PQ},\mathrm{A3})$ (worked example 2): it is gauge
invariant. In the unitary gauge ($\theta_+=0$) the two condensates are $\Delta_{\rm LL}=v\,e^{i\theta_{\rm ax}}$ and
$\Delta_{\rm RR}=v\,e^{-i\theta_{\rm ax}}$, with the common modulus $v$ and the axion phase $\theta_{\rm ax}=\theta_-$
(Section 7), so the vacuum value of the order parameter is $v^2e^{2i\theta_{\rm ax}}$ [Def]. The zeugon gauge rotation
by $\pi$ multiplies both condensates by $-1$ and so maps $\theta_{\rm ax}$ to $\theta_{\rm ax}+\pi$: the physical values
of the axion phase are $0\le\theta_{\rm ax}<\pi$ [C:SP-PERIOD]. The lowest term of the bare masses in the vacuum energy that depends on the
phases of the condensates and that the four U(1) allow is $m_{\mho1}m_{\mho2}\Delta_{\rm LL}\Delta_{\rm RR}^*$ and its conjugate, of
period $\pi$ in $\theta_{\rm ax}$ [C:SP-MASSTERM], and
the resulting potential, proportional to $1-\cos2\theta_{\rm ax}$, has one minimum on the physical range: the number of
degenerate vacua, the *domain-wall number*, is $N_{\rm DW}=1$ [C:SP-NDW].

## 6.4 The zeugon and the custodial group

**The zeugon mass.** [Def] At low momentum the condensed phase is described by the effective Lagrangian
$\mathcal L=Z_\Delta(D_\mu\Delta)^*(D^\mu\Delta)-V(|\Delta|)-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}$ of the pair field
$\Delta=|\Delta|\,e^{i\phi}$ of charge $q_\Delta$ (Section 6.3), with
$D_\mu\Delta=(\partial_\mu+ig_\zeta q_\Delta\mathcal Z_\mu)\Delta$, kinetic coefficient $Z_\Delta$ and potential $V(|\Delta|)$.
Its Euler-Lagrange equation for $\mathcal Z_\nu$ is
$\partial_\mu\mathcal Z^{\mu\nu}=ig_\zeta q_\Delta Z_\Delta[\Delta^*D^\nu\Delta-\Delta(D^\nu\Delta)^*]$ [C:CS-EFT]. In the
ground state, in the gauge where $\Delta=\rho_0$ is real and constant, the right side is
$-2g_\zeta^2q_\Delta^2Z_\Delta\rho_0^2\mathcal Z^\nu$, so the zeugon obeys the Proca equation
$\partial_\mu\mathcal Z^{\mu\nu}+M_\zeta^2\mathcal Z^\nu=0$ of a massive spin-one field with
$M_\zeta^2=2g_\zeta^2q_\Delta^2Z_\Delta\rho_0^2$ [C:CS-EFT]. Only the product $Z_\Delta\rho_0^2$ enters, and the phase alone fixes
it: at $|\Delta|=\rho_0$ the kinetic term is $Z_\Delta\rho_0^2(\partial_\mu\phi)(\partial^\mu\phi)$, and the decay constant is
defined by writing this as $\tfrac12F_{\rm PS}^2(\partial_\mu\phi)(\partial^\mu\phi)$, so $2Z_\Delta\rho_0^2=F_{\rm PS}^2$ [Def].
The mass is therefore
$$M_\zeta^2=g_\zeta^2\,q_\Delta^2\,F_{\rm PS}^2,\qquad q_\Delta=q_1+q_2=1,$$
with $F_{\rm PS}$ from the formula of Pagels and Stokar [C:CS-PS] [C:CS-EFT]; the kinetic coefficient of the modulus
$|\Delta|$, which would need an assumption of its own, does not enter. With $\lambda_\zeta=2\alpha_\zeta/\pi$ this reads $M_\zeta^2=2\pi^2\lambda_\zeta F_{\rm PS}^2$, and the
condensation programs solve it self-consistently together with the gap equations; in set A they find
$M_\zeta=0.0828$ (CJT) in units of the cutoff [C:CS-SETA]. The zeugon is a spin-one particle; its mass comes from the
condensate of the pairs that it binds.

**Why there are no same-species pairs, and the custodial group.** Pairs of one species, $\mho_1\mho_1$ and
$\mho_2\mho_2$, are also Lorentz scalars [C:MA-PAIRLOR]. Zeugon exchange in the particle-particle channel
$\mho_i\mho_j$ carries the charge factor $-q_iq_j$, which is $-4$ and $-1$ for the same-species pairs and $+2$ for the
mixed pair [C:MA-SAMESP]. The contact term contains one field and one conjugate field of each species, so it scatters
a mixed pair only into a mixed pair and has no matrix element between pairs of one species [Def]. In a channel of
given Dirac structure the zeugon kernel of a pair of one species is therefore $-2$ times ($\mho_1\mho_1$) or
$-\tfrac12$ times ($\mho_2\mho_2$) that of the mixed pair [Def]. Where the zeugon attracts the mixed pair, as in its
Lorentz-scalar channel, it repels a pair of one species; but in the channels where the Dirac structure makes it repel
the mixed pair, it attracts a pair of one species. These channels were computed in the ladder approximation for all
pair channels of $O(4)$ spin $J\le2$, in the normal vacuum, in the Feynman and the Landau gauge, for the zeugon masses
$M_\zeta^2=0$, $0.0064$ and $0.04$ in units of the cutoff: a pair $\mho_1\mho_1$ would form only for a zeugon coupling
$\lambda_\zeta\ge1.006$, and a pair $\mho_2\mho_2$ only for $\lambda_\zeta\ge4.03$ [C:CH-SAMESP]. Set A has
$\lambda_\zeta=0.15$, so in set A no pair of one species forms in the normal vacuum [C:CH-SAMESP]; whether the
*paired* vacuum is stable against such pairs, the analogue of the stability test of Section 6.2, is NOT COMPUTED. Without same-species pairs the condensate carries no D3
charge (the same-species pairs have D3 charges $+2$ and $-2$) and $\mathrm U(1)_{\rm D3}$ remains unbroken [C:MA-CUST]. [Def] Let $v_{11}$, $v_{22}$, $v_{12}$ be the condensates of the pairs $\mho_1\mho_1$,
$\mho_2\mho_2$, $\mho_1\mho_2$ and define
$$\rho_\zeta=\frac{(2q_1)^2v_{11}^2+(2q_2)^2v_{22}^2+(q_1+q_2)^2v_{12}^2}{(q_1+q_2)^2\big(v_{11}^2+v_{22}^2+v_{12}^2\big)},$$
the ratio of the zeugon mass squared to the value $g_\zeta^2q_\Delta^2$ times the total condensate norm. With only the
mixed pair, $\rho_\zeta=1$; an admixture $v_{11}=v_{12}/10$ would give $\rho_\zeta=116/101$ [C:MA-CUST]. The unbroken
D3 is the reason we call it the *custodial* group: as long as it is unbroken, the zeugon mass is fixed by the single
mixed condensate, $\rho_\zeta=1$ [C:MA-CUST]. (In the Standard Model the custodial symmetry fixes the ratio of two
gauge-boson masses; here there is only one gauge boson, and the word is used in the narrower sense just defined.)

**Charge conjugation, and why the zeugon is stable.** [Def] *Charge conjugation* exchanges every particle with its
antiparticle; on the dark spinor it is the map $\mho_i\to\mho_i^c=C\bar\mho_i^{\mathsf T}$ of Section 3, which in the
chiral basis is $i\gamma^2\mho_i^*$, with $\mho_i^*$ the complex conjugate field. A state that it maps into itself is
*even* or *odd* under it. Under charge conjugation the scalar and pseudoscalar densities and the axial currents of each
species are even and the vector currents are odd, so the bare mass, the contact term $J_1\!\cdot\!J_2$ and the zeugon
coupling $-g_\zeta q_i\mathcal Z_\mu J_i^\mu$ are invariant if the zeugon field is odd: charge conjugation is a symmetry
of the Lagrangian [C:SP-CPARITY]. It maps $\Delta_{\rm LL}$ to $\Delta_{\rm RR}^\dagger$ and $\Delta_{\rm RR}$ to
$\Delta_{\rm LL}^\dagger$, both multiplied by the same complex number of modulus one, so the paired vacuum is invariant
under charge conjugation followed by a zeugon gauge rotation, the axion (the phase of $\Delta_{\rm LL}\Delta_{\rm RR}^\dagger$)
is even and the eaten phase $\theta_+$ is odd [C:SP-CVAC]. A state made of any number of axions and amplitude modes
(the oscillations of the modulus of the condensate) is therefore even, and the zeugon, which is odd, cannot decay into
it [C:SP-ZSTABLE]. Its decay would need an odd particle lighter than itself. The other odd states are the relative
amplitude mode $|\Delta_{\rm LL}|-|\Delta_{\rm RR}|$, which at $m_\mho=0$ has the mass of the amplitude mode [C:SP-LRDEC],
and pairs of quasi-particles (the fermionic excitations of the condensed phase); in set A both are more than four
times heavier than the zeugon, so the zeugon is stable [C:SP-ZSTABLE].

# 7. The composite axion

[Def] The axion field $a_{\rm ax}(x)$ is the parity-odd phase of the condensate, measured by the *axion phase*
$\theta_{\rm ax}$,
$$\theta_{\rm ax}=\theta_-=\tfrac12(\theta_{\rm L}-\theta_{\rm R}),\qquad a_{\rm ax}=f_{\rm ax}\,\theta_{\rm ax},\qquad
\Delta_{\rm LL}\to v\,e^{i\theta_{\rm ax}},\ \ \Delta_{\rm RR}\to v\,e^{-i\theta_{\rm ax}}$$
(in the unitary gauge, $\theta_+=0$). The kinetic term of the pair fields is
$Z_\Delta\big(|D_\mu\Delta_{\rm LL}|^2+|D_\mu\Delta_{\rm RR}|^2\big)$, which equals $Z_\Delta|D_\mu\Delta|^2$ of Section 6.4 when the
two phases are equal, by the normalization of Section 6.3 [Def]; it gives the even and the odd phase the same
coefficient $2Z_\Delta v^2$, so the decay constant of the axion equals that of the eaten phase, $f_{\rm ax}=F_{\rm PS}$
[C:CS-FAX]. In this gauge $\Delta_S=-2v\cos\theta_{\rm ax}$ and $\Delta_P=2iv\sin\theta_{\rm ax}$ [C:CS-ANGLE]: the axion
phase measures how much of the pseudoscalar pair the vacuum contains. The axion is a composite pseudoscalar Nambu-Goldstone
boson: composite, because it is a phase of a bilinear of dark spinors and has no elementary field of its own;
pseudoscalar, by its parity [C:MA-AXPAR]; Nambu-Goldstone, because a global symmetry (PQ) is broken spontaneously by
the condensate. The dark spinors carry no colour, so PQ has no anomaly with the gluons of quantum chromodynamics: the
axion of this model does not couple to gluons and does not relax the strong CP angle of quantum chromodynamics; it is an
*axion-like particle* of a dark Peccei-Quinn symmetry, not the axion of quantum chromodynamics [C:SP-NOQCD].

**How four-fermion interactions trigger the spontaneous breaking of PQ.** The quartic potential is PQ invariant
(Section 5). Together with zeugon exchange it produces, through the gap equation, a condensate
$\langle\Delta_{\rm LL}\rangle$ of PQ charge $+2$ [C:MA-BREAK2]; in set A the contact term alone is too weak and the zeugon
is needed [C:CS-MEDIATE]. A vacuum with a nonzero condensate of nonzero charge is not invariant: the symmetry of the
Lagrangian is not a symmetry of the vacuum. This is the spontaneous breaking. When $m_\mho=0$ the energy of the vacuum
does not depend on $\theta_{\rm ax}$, and the axion is massless at that point [C:CS-AXMASS], provided that the effects of
the anomaly of PQ (below) are neglected [A:AS-NOINST] and that no other explicit breaking of PQ is present (below)
[A:AS-PQQUAL].

**How the axion gets its mass.** The mass term $m_\mho\bar\mho\mho$ joins L and R and breaks PQ explicitly; it makes the
vacuum energy depend on $\theta_{\rm ax}$. For a pair amplitude that is a mixture of the scalar and the pseudoscalar
pair the quasi-particle masses are $\sqrt{\Delta^2+m_\mho^2\mp2\Delta m_\mho|\sin\theta_{\rm ax}|}$ [C:CS-BDGMIX]
[C:CS-ANGLE], and the vacuum energy is lowest at $\theta_{\rm ax}=0$, the scalar pair [C:CS-AXMASS]. [Def] It is
also convenient to use the shifted variable $\theta=\pi/2-\theta_{\rm ax}$, defined by this relation alone; in it the
quasi-particle masses read $\sqrt{\Delta^2+m_\mho^2\mp2\Delta m_\mho\cos\theta}$ and the minimum is at $\theta=\pi/2$
[C:CS-ANGLE]. For a pair amplitude $\Delta$ that does not depend on momentum the axion mass is
$$\frac{m_{\rm ax}}{m_\mho}=2\sqrt{\frac{\mathcal I_2(\Delta^2+m_\mho^2)}{\mathcal I_2(\Delta^2)}}
\;\xrightarrow{\;m_\mho\to0\;}\;2$$
[C:CS-AXMASS]. In this formula the decay constant is taken at $m_\mho=0$, $F_{\rm PS}^2=4\Delta^2\mathcal I_2(\Delta^2)$,
while the curvature of the vacuum energy is that of quasi-particles of squared mass $\Delta^2+m_\mho^2$: multiplied
by $F_{\rm PS}^2$, the formula reads $m_{\rm ax}^2F_{\rm PS}^2=16\,m_\mho^2\Delta^2\mathcal I_2(\Delta^2+m_\mho^2)$ [Def].
Had the decay constant of the massive quasi-particles, $4\Delta^2\mathcal I_2(\Delta^2+m_\mho^2)$, been used instead,
the ratio would be exactly $2$ [Def]; the correction of order $m_\mho^2$ therefore depends on this choice, and only the
limit $2$ is free of it. For the momentum-dependent CJT pair amplitude of set A the ratio at leading order in
$m_\mho$ is $1.959$ instead of $2$ [C:CS-CJTAX]. If the two species had different bare masses $m_{\mho1}$ and $m_{\mho2}$, the
spectrum of the quasi-particles would depend on $\theta_{\rm ax}$ only if both masses were nonzero, and for masses small
compared with the pair amplitude the height of the axion potential would be proportional to $m_{\mho1}m_{\mho2}$, so that
$m_{\rm ax}\to2\sqrt{m_{\mho1}m_{\mho2}}$ [C:SP-MASSPROD] [C:CS-AXMASS]; the model takes $m_{\mho1}=m_{\mho2}=m_\mho$ [A:AS-EQMASS].

**Anomalies of the global groups.** [Def] The anomaly of a global group with the gauged $\mathrm U(1)_\zeta$ is the
sum, over the left-handed Weyl fields $\mho_{1\rm L}$, $(\mho_{1\rm R})^c$, $\mho_{2\rm L}$, $(\mho_{2\rm R})^c$, of the
charge of the global group times the square of the zeugon charge; the charges of these Weyl fields are those of the
table for the L fields and minus those of the table for the R fields. For PQ it is written
$\mathrm{Tr}\,\mathrm{PQ}\,Q_\zeta^2$, and similarly for the other groups: here and below Tr is the sum over these four
Weyl fields of the product of the charges named after it. The results are
$\mathrm{Tr}\,\mathrm{PQ}\,Q_\zeta^2=10$, $\mathrm{Tr}\,\mathrm{A3}\,Q_\zeta^2=6$ and $\mathrm{Tr}\,\mathrm{D3}\,Q_\zeta^2=0$; with
gravity, $\mathrm{Tr}\,\mathrm{PQ}=4$ and $\mathrm{Tr}\,\mathrm{A3}=\mathrm{Tr}\,\mathrm{D3}=0$ [C:MA-ANOM2]. The unbroken groups
A3 and D3 have no anomaly among themselves,
$\mathrm{Tr}\,\mathrm{A3}^3=\mathrm{Tr}\,\mathrm{A3}^2\mathrm{D3}=\mathrm{Tr}\,\mathrm{A3}\,\mathrm{D3}^2=\mathrm{Tr}\,\mathrm{D3}^3=0$
[C:MA-ANOM2], and their anomalies with gravity, $\mathrm{Tr}\,\mathrm{A3}$ and $\mathrm{Tr}\,\mathrm{D3}$, are zero as well
[C:MA-ANOM2]. This is what the anomaly-matching condition of 't Hooft requires of a vacuum in which every fermion has a
gap and no massless particle carries these charges: the anomalies of an unbroken global symmetry must be reproduced
by the massless states [R:LIT-THOOFT] (G. 't Hooft, in *Recent Developments in Gauge Theories*, Cargese 1979, Plenum
Press, New York (1980), p. 135). Of the traces with one $Q_\zeta$ and two global generators, $\mathrm{Tr}\,Q_\zeta\mathrm{PQ}^2$,
$\mathrm{Tr}\,Q_\zeta\mathrm{A3}^2$, $\mathrm{Tr}\,Q_\zeta\mathrm{D3}^2$ and $\mathrm{Tr}\,Q_\zeta\mathrm{PQ}\,\mathrm{A3}$ are zero, but
$\mathrm{Tr}\,Q_\zeta\mathrm{D3}\,\mathrm{PQ}=6$ and $\mathrm{Tr}\,Q_\zeta\mathrm{D3}\,\mathrm{A3}=2$ [C:MA-ANOM2]; these are
vector-vector-axial traces with a single gauged generator, not anomalies of the gauge symmetry [Def].

**What the anomalies of PQ and A3 mean.** Because $\mathrm{Tr}\,\mathrm{PQ}\,Q_\zeta^2$ and
$\mathrm{Tr}\,\mathrm{A3}\,Q_\zeta^2$ are nonzero [C:MA-ANOM2], the currents of PQ and A3 are not conserved in a zeugon field:
their divergences contain $\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}$, with
$\tilde{\mathcal Z}^{\mu\nu}=\tfrac12\epsilon^{\mu\nu\rho\sigma}\mathcal Z_{\rho\sigma}$, and that of PQ also contains the
gravitational Pontryagin density [Def]. An abelian gauge field in flat space has no instantons, by an argument rather
than a computation [Def]: the density is a total divergence,
$\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}=\partial_\mu K^\mu_{\rm CS}$ with
$K^\mu_{\rm CS}=2\epsilon^{\mu\nu\rho\sigma}\mathcal Z_\nu\partial_\rho\mathcal Z_\sigma$, so its integral over Euclidean
space-time is the flux of $K^\mu_{\rm CS}$ through a large sphere. For a configuration of finite action the field
strength falls off faster than the inverse square of the distance, and the field approaches a pure gauge
$\partial_\mu\alpha/g_\zeta$ with $\alpha$ smooth on the whole sphere, because every map from a three-dimensional sphere
into the circle $\mathrm U(1)$ can be deformed into a constant one; the flux then tends to nought as the radius grows.
Gravitational instantons are not considered here; this document assumes that instanton and Pontryagin-density effects
can be neglected [A:AS-NOINST]. The gauge symmetry also allows local operators that break PQ explicitly: a
coupling $\bar\mho_{i\rm R}\sigma^{\mu\nu}\mho_{i\rm L}\mathcal Z_{\mu\nu}$ of the zeugon field strength, of mass dimension
five, which has the charges of the mass term and so breaks A3 as well, and the operator
$(\bar\mho_{1\rm R}\mho_{1\rm L})(\bar\mho_{2\rm R}\mho_{2\rm L})$ plus its conjugate, of dimension six, whose two factors
have the charges $(0,0,2,2)$ and $(0,0,2,-2)$, so that it changes PQ by four units, leaves A3 and D3 unchanged and
contains $\Delta_{\rm LL}\Delta_{\rm RR}^\dagger$ [Def]. With a coefficient $c_{\rm PQ}$ divided by the
square of the reduced Planck mass, the latter would dominate an axion mass of $10^{-5}$ eV unless
$|c_{\rm PQ}|<2.985\times10^{-47}$ [C:SP-QUALITY]; divided by the square of the cutoff instead, as it would be if the
completion of the model at the cutoff produced it, it needs $|c_{\rm PQ}|<1.738\times10^{-55}$ [C:SP-QUALUV]. The bound
on the dipole coupling is NOT COMPUTED. This document assumes that gravity and the completion of the model above the
cutoff add no such operators, so that PQ and A3 are exact symmetries at $m_\mho=0$ [A:AS-PQQUAL]. The axion is the
Nambu-Goldstone boson of PQ. Because the unbroken A3 leaves the condensates invariant [C:MA-BREAK2], the rotation that defines the axion is
fixed only up to the addition of a multiple of A3; the combination $3\,\mathrm{PQ}-5\,\mathrm{A3}$, which acts on the
condensates as $3\,\mathrm{PQ}$, has no anomaly with $\mathrm U(1)_\zeta$ [C:MA-ANOM2]. The coefficient of a term
$a_{\rm ax}\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}$ in an effective Lagrangian therefore depends on that choice, and
only the complete amplitude, the anomaly term together with the derivative couplings of the axion to the fermion
currents, is physical. The coupling to the gravitational Pontryagin density behaves differently. Adding a multiple of
A3, D3 or $\zeta$ to PQ leaves its anomaly with gravity, $\mathrm{Tr}\,\mathrm{PQ}=4$, unchanged, because the anomalies
of those three with gravity are nought; the combination $3\,\mathrm{PQ}-5\,\mathrm{A3}$, which acts on the condensates
as $3\,\mathrm{PQ}$, has the coefficient $12=3\times4$ [C:SP-RRMIX]. No choice of the rotation that defines the axion
therefore removes its coupling to the gravitational Pontryagin density [C:SP-RRMIX]. That amplitude, the complete
amplitude with the zeugons, and the size of the effects of the gravitational coupling are NOT COMPUTED in this
document.

# 8. Consistency of the gauge symmetry, and why two species

**The gauge symmetry is anomaly-free.** Both species couple to the zeugon with the same charge on both chiralities
(the couplings are *vector-like*). Summed over the left-handed Weyl fields with zeugon charges $2,-2,-1,1$, the cubic
and the gravitational anomalies of $\mathrm U(1)_\zeta$ cancel, $\mathrm{Tr}\,Q_\zeta^3=\mathrm{Tr}\,Q_\zeta=0$ [C:MA-ANOM]. These
are the only anomalies of the gauged group alone, so the gauge symmetry is consistent; the traces with one $Q_\zeta$ and
two global generators are not gauge anomalies, and two of them are nonzero (Section 7) [C:MA-ANOM2].

**One species is not enough.** Consider one Dirac field whose left-handed Weyl fields $\mho_{\rm L}$ and
$(\mho_{\rm R})^c$ carry the charges $q_{\rm L}$ and $-q_{\rm R}$ under one $\mathrm U(1)$. The only Lorentz-scalar pair
that its own gauge boson can attract is $\mho_{\rm L}(\mho_{\rm R})^c$, because a pair of one Weyl field with itself has
the repulsive strength $-q_{\rm L}^2$ or $-q_{\rm R}^2$ [Def]. The three requirements (i) no anomaly, (ii) attraction of
that pair, which needs Weyl charges of opposite sign, $q_{\rm L}q_{\rm R}>0$, and (iii) a charged condensate,
$q_{\rm L}-q_{\rm R}\neq0$ (needed for the Higgs mechanism of the zeugon), have no common solution [C:MA-SINGLE]. Requirement
(ii) could be met by a contact term of suitable sign alone, but then the gauge boson would play no role in the
pairing. With two species of opposite-sign charges all three hold: the anomaly cancels (above), zeugon exchange
attracts the mixed pair with strength $-q_1q_2=2$ [C:MA-SAMESP], and the condensate has charge $q_1+q_2=1$.

**Darkness.** At one loop the zeugon could mix with the photon through a loop of fermions that carry both charges; the
mixing is proportional to $\sum_fq_\zeta(f)Q_{\rm em}(f)$, and this sum vanishes because the dark spinors have no
electric charge and the fermions of the Standard Model have no zeugon charge [C:MA-DARK]. The gauge symmetries would
also allow a mixing term $-\tfrac{\epsilon_{\rm mix}}2F^{\rm em}_{\mu\nu}\mathcal Z^{\mu\nu}$ at tree level, with $F^{\rm em}_{\mu\nu}$ the
field strength of the photon; the model assumes $\epsilon_{\rm mix}=0$ [A:AS-NOMIX], so the darkness of the zeugon is an assumption, and
the one-loop statement only says that the assumption is stable at that order.

# 9. Summary

| question | answer in this model | tag |
|:--|:--|:--|
| field content | two species of a four-component Grassmann Dirac field, zeugon charges $+2$, $-1$; no Standard Model charge | [Def] [A:AS-NOSM] |
| symmetry group | $\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes(\mathrm{cg}\times\mathrm T_4)$, cg the torus of chiral phases generated by $\zeta$ (gauged), D3, PQ, A3 | [C:MA-GROUP2] |
| potential | $V_{\rm ds}$: mass term (equal for the two species) plus the current-current quartic term $J_1\cdot J_2$ of assumed form and attractive sign; it is not the low-energy limit of vector exchange | [Def] [A:AS-EQMASS] [A:AS-NOSAME] [A:AS-ATTR] [C:SP-VECBOUND] |
| attraction into $S=0$ | the spin-zero pair doublet leads the mixed-species pair channels of O(4) spin $J\le2$, higher spins being assumed weaker; set A is stable against a dynamical mass, with the contact term of assumed form and, for HS and KS, the momentum-dependent kernel in their own background; all in the ladder truncation | [C:CH-COMB] [C:MC-STAB] [A:AS-NOSAME] [A:AS-JMAX] [A:AS-MASSBG] [A:AS-LADDER] |
| parity of the condensate | $0^+$, selected by the mass term | [C:CS-SELS] |
| breaking pattern | $\to\mathrm{SL}(2,\mathbb C)\ltimes\big((\mathrm U(1)_{\rm A3}\times\mathrm U(1)_{\rm D3})/\mathbb Z_2\times\mathrm T_4\big)$, which acts faithfully on the fields only after $-1_2$ is identified with the rotation by $\pi$ of A3; A3 exact only at $m_\mho=0$, if instanton effects and other explicit breaking are neglected | [C:MA-BREAK2] [C:MA-QUOT] [A:AS-NOINST] [A:AS-PQQUAL] |
| number of breakings | one, and only one: the pair condensate gives the zeugon its mass and produces the axion; set A is stable against a second, zeugon-neutral condensate (a dynamical Dirac mass) and lies below it within the CJT functional, and a phase with both condensates is NOT COMPUTED | [C:SP-ONEBREAK] [C:MC-STAB] [C:MC-MASSPH] [A:AS-NOSAME] |
| charge conjugation | exact; zeugon odd, axion even; the zeugon is the lightest odd state and is stable | [C:SP-CPARITY] [C:SP-CVAC] [C:SP-ZSTABLE] |
| zeugon | spin one, mass by the Higgs mechanism, $\rho_\zeta=1$ while D3 is unbroken | [C:CS-EFT] [C:MA-CUST] |
| axion | parity-odd phase of the condensate, $f_{\rm ax}=F_{\rm PS}$, $m_{\rm ax}/m_\mho\to2$ for a constant pair amplitude ($2\sqrt{m_{\mho1}m_{\mho2}}$ for unequal masses); one vacuum, $N_{\rm DW}=1$; an axion-like particle with no coupling to gluons | [C:CS-FAX] [C:CS-AXMASS] [C:SP-MASSPROD] [C:SP-NDW] [C:SP-NOQCD] |
| anomalies of PQ and A3 | $\mathrm{Tr}\,\mathrm{PQ}\,Q_\zeta^2=10$, $\mathrm{Tr}\,\mathrm{A3}\,Q_\zeta^2=6$, $\mathrm{Tr}\,\mathrm{PQ}=4$, the same for every combination of PQ with A3, D3 and $\zeta$; their instanton effects are neglected; the coupling of the axion to $\mathcal Z\tilde{\mathcal Z}$ is NOT COMPUTED | [C:MA-ANOM2] [C:SP-RRMIX] [A:AS-NOINST] |
| scale | the cutoff and the bare mass are inputs; the zeugon coupling grows with the energy, up to a pole at $e^4\Lambda_{\rm UV}$ in set A | [C:SP-LANDAU] [C:SP-TUNE] |
| consistency | anomaly-free gauge group; one species is not enough; no zeugon-photon mixing at one loop | [C:MA-ANOM] [C:MA-SINGLE] [C:MA-DARK] |

**Results checked in one language only.** The following computed results were checked in one programming language
only: the block forms of the charge-conjugation matrix and of the pair matrix [C:MA-EXPLICIT], in Python; the equality
of each pair channel with its $\gamma^{\rm ch}$ partner, which Section 6.2 also derives from a symmetry [C:CH-G5], in
Rust; and the symbolic results on the axion, namely its parity and its
PQ charge [C:MA-AXPAR], the effective field equations and the Higgs relation of the zeugon [C:CS-EFT], the equality of
the decay constants of the axion phase and of the eaten phase [C:CS-FAX], the relation between the mixing angle and the
axion phase [C:CS-ANGLE] and the Pagels-Stokar formula for a constant pair amplitude [C:CS-PS], in the Wolfram
Language. The window of viable couplings was computed in Rust; Python recomputes the four requirements at its eleven
viable points with its own solvers and finds all eleven viable [C:MC-WINDOW].

The dark-matter and dark-energy interpretation of the axion and of the condensate is NOT COMPUTED in this document.

# Appendix A. Definitions

* **Anomaly.** The failure of a classical symmetry to survive quantization, measured by traces of products of charges
  over the left-handed Weyl fields; a gauge symmetry must be free of anomalies.
* **Anomaly matching ('t Hooft).** The condition that the anomalies of an unbroken global symmetry be reproduced by
  the massless states of the vacuum; a vacuum in which every fermion has a gap can meet it only if those anomalies
  are absent.
* **Axion phase.** The parity-odd phase $\theta_{\rm ax}$ of the pair condensate (Section 7).
* **Benchmark set A.** The dimensionless couplings $\kappa_{\rm 4f}=0.9$, $\lambda_\zeta=0.15$ (Section 6.1) [Def].
* **Bogoliubov-de Gennes (BdG) description.** The mean-field description of a paired vacuum, in which the pair
  condensate appears as an off-diagonal mass between a field and the charge conjugate of its partner.
* **CJT, HS, KS.** The three methods of Section 6.1: the effective potential of Cornwall, Jackiw and Tomboulis; the
  Hubbard-Stratonovich auxiliary field; the Kohn-Sham construction.
* **Composite field.** A field that is a product of more elementary fields (here, of two dark spinors).
* **Condensate.** A nonzero vacuum expectation value of a product of fields (here of a pair operator).
* **Cooper pair.** A pair of fermions whose operator has a nonzero vacuum expectation value, which makes the vacuum a
  superfluid. The name does not imply a two-body bound state; whether one exists is NOT COMPUTED in this document.
* **Custodial group.** Here the unbroken $\mathrm U(1)_{\rm D3}$, which keeps $\rho_\zeta=1$ (Section 6.4).
* **Dark spinor.** The field $\mho$ of Section 2.
* **Decay constant.** The normalization $F$ of a Goldstone field, defined by its kinetic term $\tfrac12F^2(\partial\theta)^2$.
* **Dynamical Dirac mass.** A mass $\bar\mho_i\mho_i$ generated by the interaction, the condensate of a particle and its
  own antiparticle.
* **Effective field theory.** A field theory valid below a cutoff, whose non-renormalizable terms are suppressed by
  powers of the cutoff.
* **Euclidean momentum.** A four-momentum after the rotation $p^0=ip_4$ of the energy variable to the imaginary axis;
  its square $p^2=p_1^2+p_2^2+p_3^2+p_4^2$ is not negative.
* **Feynman and Landau gauges.** The two gauges of the zeugon propagator used by the programs, with Euclidean
  propagators $\delta_{\mu\nu}/(\ell^2+M_\zeta^2)$ and $(\delta_{\mu\nu}-\ell_\mu\ell_\nu/\ell^2)/(\ell^2+M_\zeta^2)$.
* **Fierz rearrangement.** The identity that rewrites a product of two fermion bilinears as a sum of products of
  other bilinears with the fields in another order.
* **Gap.** The least energy needed to create one fermionic excitation at rest in the paired vacuum. For a pair
  amplitude $\Delta$ that does not depend on momentum it is $\sqrt{\Delta^2+m_\mho^2}$ for the scalar pair, which equals
  $\Delta$ when $m_\mho=0$; for the momentum-dependent CJT pair amplitude $\Sigma(p)$ it is the mass at the pole of the
  propagator, which is NOT COMPUTED in this document. In the names *gap equation* and *gap function* the word refers
  to the pair amplitude.
* **Gap equation.** The condition that the self-energy equal the loop built from the propagator that contains it; it
  determines the pair amplitude.
* **Gauge symmetry.** A symmetry whose parameter may depend on the point of space-time; it requires a gauge field.
* **Goldstone (Nambu-Goldstone) boson.** The massless spin-zero mode that appears when a continuous global symmetry
  is broken spontaneously.
* **Higgs mechanism.** The absorption of a Goldstone mode by a gauge field, which thereby becomes massive.
* **Hartree and Fock terms.** The two ways of contracting one pair of fields of a four-fermion term in the mean-field
  approximation: the direct (Hartree) term contracts the two fields of one bilinear, the exchange (Fock) term one field
  of each bilinear.
* **Higgs phase.** The phase of a gauge theory with a charged condensate (in a fixed gauge) and a massive gauge boson.
* **Hole.** A particle missing from a filled vacuum; in a relativistic theory it is an antiparticle.
* **Instanton.** A configuration of a gauge or gravitational field of finite action with a nonzero integral of the
  Pontryagin density; through an anomaly it can change the charge of a symmetry.
* **Ladder (rainbow) approximation.** The self-energy is the one-loop diagram with the full propagator and the bare
  interaction.
* **Pagels-Stokar formula.** The expression of the decay constant of a composite Goldstone boson in terms of the gap
  function.
* **Mixed-species channel.** A pair channel of one $\mho_1$ and one $\mho_2$, or a particle-antiparticle channel
  $\bar\mho_1\Gamma\mho_2$.
* **Normal vacuum.** The vacuum without any condensate.
* **O(4) spin.** The rank of the irreducible tensor of the rotation group $O(4)$ of Euclidean four-vectors by which the
  pair amplitude of a channel transforms.
* **Pair amplitude.** The off-diagonal (pairing) part of the self-energy of the paired fermions: the constant $\Delta$ of
  the HS and KS methods, or the function $\Sigma(p)$ of the CJT method.
* **Pair field.** A field of the effective description that represents a pair operator, with its charges and parity
  (Section 6.3).
* **Peccei-Quinn group.** The chiral phase rotation $\mho\to e^{+i\beta_{\rm PQ}\gamma^{\rm ch}}\mho$ of both species.
  It acts on the dark sector only and has no anomaly with the gluons, so its Nambu-Goldstone boson is an axion-like
  particle, not the axion of quantum chromodynamics [C:SP-NOQCD].
* **Pontryagin density.** The density $\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}$ of a gauge field, or its analogue
  built from the curvature of space-time; its integral is a topological number.
* **Proca equation.** The field equation $\partial_\mu\mathcal Z^{\mu\nu}+M_\zeta^2\mathcal Z^\nu=0$ of a massive spin-one
  field.
* **Quasi-particle.** A one-fermion excitation of the paired vacuum: a superposition of a dark spinor of one species and
  a hole (an antiparticle) of the other.
* **Self-energy.** The part of the inverse propagator that the interaction adds to the free one.
* **Spontaneous breaking.** A symmetry of the Lagrangian that is not a symmetry of the vacuum.
* **Superfluid.** Here a vacuum with a condensate of charged pairs; in a gauge theory it is strictly a Higgs phase
  (Section 6.3).
* **Unitary gauge.** The gauge in which the condensate is real.
* **Vector and axial charges.** A charge is vector-like on a Dirac field if it is equal on the two chiralities and axial
  if it is opposite; a vector-vector-axial trace contains two vector-like charges and one axial charge.
* **Vector-like coupling.** A gauge coupling with equal charges on the two chiralities of a Dirac field.
* **Wave-function factor.** The coefficient of $\gamma^\mu p_\mu$ in the inverse propagator; it is one for a free
  field.
* **Zero-point energy.** The energy of the vacuum written as a sum over the modes of the quasi-particles, each
  fermionic mode contributing minus half its energy.
* **Zeugon.** The gauge boson of $\mathrm U(1)_\zeta$, named from the Greek for "pairing".

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| M31 | flat space-time with one time and three space dimensions |
| $\mho$, $\mho_1$, $\mho_2$ | the dark spinor and its two species |
| $\mho_n$; $n$, $n'$ | components of the dark spinor; component indices, $1,\dots,4$ |
| $i$, $j$ | species labels, $1$ or $2$ |
| $t$, $\mathbf x$, $\mathbf y$ | time and positions in the anticommutators of Section 2 |
| $\delta_{nn'}$, $\delta^3$ | Kronecker symbol; three-dimensional Dirac delta function |
| $\mho_{\rm L}$, $\mho_{\rm R}$ | left- and right-handed parts ($\gamma^{\rm ch}=-1$, $+1$) |
| $\bar\mho$, $\mho^c$ | Dirac adjoint $\mho^\dagger\gamma^0$, charge conjugate $C\bar\mho^{\mathsf T}$ |
| ${}^{\mathsf T}$, ${}^\dagger$, ${}^*$ | transpose, Hermitian conjugate, complex conjugate |
| $1_2$, $1_4$ | unit matrices of size two and four |
| $m_\mho$ | mass parameter (bare mass) of the dark spinor |
| $m_{\mho1}$, $m_{\mho2}$ | bare masses of the two species, if they were different (Sections 2 and 7) |
| $\mu$, $\nu$, $\rho$, $\sigma$ | space-time indices, $0,\dots,3$ |
| $\eta_{\mu\nu}$ | metric $\mathrm{diag}(1,-1,-1,-1)$ |
| $\epsilon^{\mu\nu\rho\sigma}$ | totally antisymmetric Levi-Civita symbol |
| $\sigma_\mu$, $\bar\sigma^\mu$, $\mathsf E$ | Pauli matrices, $\bar\sigma^\mu=(\sigma_0,-\sigma_j)$, $\mathsf E=i\sigma_2$ |
| $\gamma^\mu$, $\gamma^{\rm ch}$, $C$ | Dirac matrices, chirality matrix, charge-conjugation matrix (chiral basis) |
| $\sigma^{\mu\nu}$ | $\tfrac i2[\gamma^\mu,\gamma^\nu]$ (two upper indices; not the index $\sigma$ or the Pauli matrices $\sigma_\mu$) |
| $e$ | the base of the natural logarithm, in $e^4\Lambda_{\rm UV}$ (Sections 1 and 9) |
| $\mathsf{Sing}$ | pairing matrix $C\gamma^{\rm ch}$ |
| $\Delta_{\rm LL}$, $\Delta_{\rm RR}$, $\Delta_S$, $\Delta_P$ | left, right, scalar and pseudoscalar pair operators; from Section 6.3 on also the pair fields that represent them |
| $\lvert\mathcal O\rvert^2$, $\mathcal O_1$, $\mathcal O_2$ | $\mathcal O^\dagger\mathcal O$ for an operator $\mathcal O$; any two operators (worked example 3) |
| $\mathbf g$, $M$, $\mathsf S_{\rm LL}$ | element of $\mathrm{SL}(2,\mathbb C)$, its $2\times2$ matrix, its spinor matrix |
| $0^+$, $0^-$; $S$; $J$ | spin zero with even and with odd parity; spin of a pair; $O(4)$ spin of a pair channel (Section 6.2), the only meaning of $J$ |
| $\mathrm T_4$ | group of space-time translations |
| cg, ncg, XXX, UNK, $K_8$ | compact factor, Poincare group, $\mathrm{cg}\times\mathrm T_4$, $\mathrm U(1)_{\rm A3}$, the order-eight kernel |
| $\mathbb Z_2$ | group of order two; in Section 6.3 the common element of $\mathrm U(1)_{\rm A3}$ and $\mathrm U(1)_{\rm D3}$ |
| $\mathrm U(1)_\zeta$, $\mathrm U(1)_{\rm D3}=\mathrm U(1)_{\rm cust}$, $\mathrm U(1)_{\rm PQ}$, $\mathrm U(1)_{\rm A3}$ | generators of cg |
| $\mathrm U(1)_{\rm D}$ | dark-spinor number, not independent ($2Q_\zeta=Q_{\rm D}+3Q_{\rm D3}$) |
| $\alpha$, $\beta_{\rm D3}$, $\beta_{\rm PQ}$, $\beta_{\rm A3}$ | parameters of $\zeta$, D3, PQ, A3 |
| $\beta$ | parameter of the axial rotation of species 1 alone (Section 6.2) |
| $q$ | charge of a field under a $\mathrm U(1)$ (Section 4) |
| $Q_\zeta$, $Q_{\rm D}$, $Q_{\rm D3}$ | charge operators of $\zeta$, D, D3 |
| $q_1$, $q_2$, $q_\Delta$ | zeugon charges $+2$, $-1$; charge $1$ of the pair |
| $q_{\rm L}$, $q_{\rm R}$ | charges of the two chiralities of the single Dirac field of Section 8 |
| $X$ | label of a pair channel (Section 5) |
| $\mathrm{Tr}$ | sum over the Weyl fields $\mho_{1\rm L}$, $(\mho_{1\rm R})^c$, $\mho_{2\rm L}$, $(\mho_{2\rm R})^c$ of a product of charges |
| $U$ | PQ rotation matrix $e^{+i\beta_{\rm PQ}\gamma^{\rm ch}}$ |
| $\mathcal L$, $D_\mu$ | Lagrangian density; covariant derivative |
| $J_i^\mu$ | vector current $\bar\mho_i\gamma^\mu\mho_i$ |
| $\Gamma$, $\Gamma_X$, $c_X$, $c_S$, $c_P$ | any of the sixteen Dirac matrices; Dirac matrix of channel $X$, its Fierz coefficient, scalar and pseudoscalar values |
| $\Gamma_{\rm pair}$ | matrix of a pair operator $\mho_1^{\mathsf T}\Gamma_{\rm pair}\mho_2$ (Section 6.2) |
| $M_h$ | mass of a heavy zeugon (Section 5) |
| $J_\zeta^\mu$ | the current $2J_1^\mu-J_2^\mu$ to which the zeugon couples (Section 5) |
| $\mathcal Z_\mu$, $\mathcal Z_{\mu\nu}$, $\tilde{\mathcal Z}^{\mu\nu}$, $M_\zeta$ | zeugon field, field strength, dual field strength, mass |
| $K^\mu_{\rm CS}$ | the current $2\epsilon^{\mu\nu\rho\sigma}\mathcal Z_\nu\partial_\rho\mathcal Z_\sigma$, whose divergence is $\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}$ (Section 7) |
| $F^{\rm em}_{\mu\nu}$, $\epsilon_{\rm mix}$ | photon field strength, kinetic-mixing parameter (the label mix distinguishes it from the Levi-Civita symbol) |
| $f$, $q_\zeta(f)$, $Q_{\rm em}(f)$ | a fermion field (of the dark sector or of the Standard Model); its zeugon charge; its electric charge |
| $g_\zeta$, $\alpha_\zeta$, $\alpha_{\rm eff}$, $\lambda_\zeta$ | zeugon coupling, $g_\zeta^2/4\pi$, $2\alpha_\zeta$, $\alpha_{\rm eff}/\pi$ (also written $\lambda$) |
| $V_{\rm ds}$, $V_{\rm ds}^{(4)}$, $G_{\rm 4f}$, $\kappa_{\rm 4f}$ | potential of the dark spinor, its quartic (four-fermion) part, contact coupling, $G_{\rm 4f}\Lambda_{\rm UV}^2/4\pi^2$ (also written $\kappa$) |
| $\Lambda_{\rm UV}$ | momentum cutoff of the dark sector |
| $\Sigma(p)$, $p$ | CJT pair amplitude (gap function), a function of the Euclidean momentum $p$ |
| $p^0$; $p_1,\dots,p_4$ | energy component of a momentum; components of a Euclidean momentum, $p^0=ip_4$ |
| $\ell$, $\delta_{\mu\nu}$ | Euclidean momentum of the zeugon; Kronecker symbol |
| $d_{\rm PS}$ | number of internal states summed in the formula of Pagels and Stokar; $1$ here |
| $\Delta$ | the pair field: the auxiliary field of HS, which is also the field of the effective Lagrangian of Sections 6.3 and 6.4; in the vacua of HS and KS it is constant, and its value there is the pair amplitude of these methods |
| $\lvert\Delta\rvert$, $\phi$, $\rho_0$ | modulus and phase of the pair field; modulus in the vacuum (the pair amplitude) |
| $V(\lvert\Delta\rvert)$, $Z_\Delta$ | potential and kinetic coefficient of the pair field |
| $v$, $\theta_{\rm L}$, $\theta_{\rm R}$, $\theta_\pm$ | modulus ($\rho_0^2=2v^2$) and phases of the pair fields in the vacuum, $\theta_\pm=\tfrac12(\theta_{\rm L}\pm\theta_{\rm R})$ |
| $v_{11}$, $v_{22}$, $v_{12}$, $\rho_\zeta$ | same-species and mixed condensates, custodial ratio |
| $a_{\rm ax}$, $\theta_{\rm ax}$, $f_{\rm ax}$, $m_{\rm ax}$ | axion field, axion phase, decay constant, mass |
| $\theta$ | the shifted variable $\pi/2-\theta_{\rm ax}$ |
| $N_{\rm DW}$ | domain-wall number: the number of degenerate vacua of the axion potential (Section 6.3) |
| $c_{\rm PQ}$ | coefficient of an operator that breaks PQ explicitly, in units of the squared reduced Planck mass (Section 7) |
| $F_{\rm PS}$ | decay constant from the formula of Pagels and Stokar (also written $F$) |
| $\mathcal I_2$, $u$ | the logarithmic loop integral of Section 6.1; its argument, a squared mass |
