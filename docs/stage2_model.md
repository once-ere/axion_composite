---
title: "The dark spinor, its symmetry group, its potential and the zeugon"
subtitle: "Stage 2 of PROJECT axion_composite, revision 8: the model rebuilt on one dark spinor field"
date: "2026-12-09"
---

# 1. What this document does, and how to read it

This document defines a model of a *dark sector*: fields that feel gravity but none of the forces of the Standard
Model of particle physics. The model has **one** matter field, the **dark spinor** $\mho$, and one force field of its
own, the **zeugon**.

**Revision 8 and why it was made.** [Def] Revisions 1 to 7 of this document used two dark spinor fields, $\mho_1$ and
$\mho_2$, with zeugon charges $2$ and $-1$. The task asks for one dark spinor field, and the second field was added
without the author's permission. On 2026-12-09 the author required the model to be rebuilt on one field. He chose,
among the options put to him, a zeugon that couples with different charges to the left-handed and right-handed parts of
the field. This revision does that. The results of revisions 1 to 7 hold only for the withdrawn two-field model and are
not used here. The later stage documents are rebuilt on this revision.

The document shows, step by step, that

1. with one field and one abelian zeugon, an attractive pair that can give the zeugon a mass requires different charges
   on the two chiral parts; the charges $q_{\rm L}=2$, $q_{\rm R}=1$ are used [C:OF-EXCH] [C:OF-CHARGES];
2. such charges leave the gauge symmetry anomalous, $\mathrm{Tr}\,Q^3=7$ and $\mathrm{Tr}\,Q=1$ [C:OF-ANOM]; the model is
   then an effective theory whose cutoff is bounded by a multiple of the zeugon mass (Section 8);
3. three Lorentz-scalar pairs can form, and the zeugon attracts one of them, $\Phi$ [C:OF-EXCH]; with $\Phi$ alone the
   zeugon would eat the only phase and leave no axion, so the potential also attracts the two Cooper pairs
   $D_{\rm L}$, $D_{\rm R}$ [C:OF-GOLD];
4. when the three pairs condense, the internal phase symmetry breaks completely, down to fermion parity $\mathbb Z_2$
   [C:OF-UNBROKEN]; the zeugon becomes massive, and one light boson remains, the **axion**, whose mass comes from the
   smallest term that changes the number of dark spinors, a term of six fields [C:OF-NUMVIOL];
5. no continuous custodial $\mathrm U(1)$ survives (Section 7.3): one field has only two phase symmetries, and the
   zeugon and the axion use both [C:OF-GOLD].

Whether the pairs actually condense, and with which sizes, is a question of dynamics. It is computed in the
condensation document (Stage 3), which is being rebuilt on this revision. This document states the model, its
symmetries and what follows from the symmetries alone. Statements that depend on the dynamics are marked NOT COMPUTED.

The reader is assumed to know the Dirac equation, the Lagrangian formulation of field theory and what a gauge symmetry
is, at the level of a first course in quantum field theory. Every other notion is defined where it is first used and
again in Appendix A; every symbol is listed in Appendix B.

**How the statements are checked.** [Def] Every statement of physics carries a tag. A tag C:ID means the statement was
computed by programs of the project; ID names the claim in the ledger ledger/claims.csv, which records its checks,
their languages and programs. A tag A:ID marks an assumption of the model, R:ID a cited result, and Def a definition,
a convention or a step of reasoning shown in the text. The new claims of this revision, OF-*, are checked in Python
(code/python/onefield_check.py) and in the Wolfram Language (code/wolfram/onefield_check.wl), 9 of 9 checks in each.

# 2. The dark spinor

**Definition.** [Def] The *dark spinor* $\mho$ (the glyph is read "mho") is **one** four-component quantized fermion
field on M31, the flat space-time with one time and three space dimensions. Its four components $\mho_n(x)$,
$n=1,\dots,4$, are complex anticommuting operator-valued fields: at equal times
$\{\mho_n(t,\mathbf x),\mho_{n'}^\dagger(t,\mathbf y)\}=\delta_{nn'}\,\delta^3(\mathbf x-\mathbf y)$ and $\{\mho_n,\mho_{n'}\}=0$.
It is a Dirac field: under a Lorentz transformation it transforms with the matrix $\mathsf S_{\rm LL}$ of Section 3. Its
upper two components form the left-handed part $\mho_{\rm L}$ and its lower two the right-handed part $\mho_{\rm R}$.

**Its quanta.** [Def] The field has one set of creation and annihilation operators: $\hat c^{\,\dagger}(\mathbf p,s)$
creates a dark spinor particle of momentum $\mathbf p$ and spin label $s$, and $\hat d^{\,\dagger}(\mathbf p,s)$ creates its
antiparticle. A *pair* of dark spinors means two excitations of this one field: two particles
($\hat c^{\,\dagger}\hat c^{\,\dagger}$), two antiparticles, or a particle and an antiparticle
($\hat c^{\,\dagger}\hat d^{\,\dagger}$). The note docs/dark_spinor_pairs.md writes out the expansion of the field and the
anticommutation relations.

**What it is not.** The dark spinor carries no electric charge, no weak isospin or hypercharge, no colour and no lepton
or quark flavour, and it couples to the Standard Model only through gravity [A:AS-NOSM]. It is not any of the neutrinos
of the Standard Model and is not related to them. The charges it does carry belong to the new interaction of Section 4
and have nothing to do with electric or magnetic charges.

**Mass.** [Def] A bare Dirac mass $m\bar\mho\mho$ would join $\mho_{\rm L}$ and $\mho_{\rm R}$, whose zeugon charges
differ. It carries charge $q_{\rm L}-q_{\rm R}=1$ and is forbidden by the gauge symmetry, and so are the Majorana
masses $\mho_{\rm L}^{\mathsf T}\mathsf E\,\mho_{\rm L}$ and $\mho_{\rm R}^{\mathsf T}\mathsf E\,\mho_{\rm R}$, of charges 4 and 2
[C:OF-NUMVIOL]. The dark spinor is massless in the Lagrangian; its mass comes from the condensate (Section 7).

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
so $C=\mathrm{diag}(\mathsf E,-\mathsf E)$ and $\mathsf{Sing}=C\gamma^{\rm ch}=\mathrm{diag}(-\mathsf E,-\mathsf E)$ [C:MA-EXPLICIT]. Consequently, for the one field,
$$\mho^{\mathsf T}\mathsf{Sing}\,\mho=-\big(D_{\rm L}+D_{\rm R}\big),\qquad \mho^{\mathsf T}C\,\mho=D_{\rm L}-D_{\rm R},$$
[C:MA-EXPLICIT] with the Cooper pairs $D_{\rm L}=\mho_{\rm L}^{\mathsf T}\mathsf E\,\mho_{\rm L}$ and
$D_{\rm R}=\mho_{\rm R}^{\mathsf T}\mathsf E\,\mho_{\rm R}$ of Section 5; the two expressions follow from the block forms
[C:MA-EXPLICIT].

**Lorentz transformations.** [Def] An element $\mathbf g$ of $\mathrm{SL}(2,\mathbb C)$ (a complex $2\times2$ matrix $M$
of determinant one) acts on a Dirac spinor through
$\mathsf S_{\rm LL}(\mathbf g)=\mathrm{diag}\big((M^\dagger)^{-1},M\big)$. Both pair matrices are antisymmetric and
Lorentz invariant, $\mathsf S^{\mathsf T}\mathsf{Sing}\,\mathsf S=\mathsf{Sing}$ and
$\mathsf S^{\mathsf T}C\,\mathsf S=C$ [C:MA-PAIRLOR]. Because they are antisymmetric, the pair operators of
anticommuting fields do not cancel: for example
$\mho^{\mathsf T}\mathsf{Sing}\,\mho=\sum_{n,n'}\mathsf{Sing}_{nn'}\mho_n\mho_{n'}$ of a single field pairs an
antisymmetric matrix with antisymmetric products of fields, so it is not identically zero [Def], and it is a Lorentz
scalar [C:MA-PAIRLOR]. Under parity, $\gamma^{0\mathsf T}\mathsf{Sing}\,\gamma^0=+\mathsf{Sing}$ and
$\gamma^{0\mathsf T}C\gamma^0=-C$, so $\mho^{\mathsf T}\mathsf{Sing}\,\mho$ would be a scalar ($0^+$) and $\mho^{\mathsf T}C\,\mho$ a pseudoscalar ($0^-$) if parity
were a symmetry [C:MA-PARITY]; Section 7.4 explains why the zeugon coupling breaks parity in this model.


# 4. The symmetry group $\mathrm{cg}\rtimes\mathrm{ncg}$

**The names.** [Def] The task describes the symmetry of the dark sector as a group $\mathrm{cg}\rtimes\mathrm{ncg}$: a
compact factor cg of internal phase symmetries and a non-compact factor ncg that contains the Poincare group. XXX
names the part that remains when the Lorentz group is split off, and UNK an unbroken factor that the analysis must
identify.

**The non-compact factor.** [Def] $\mathrm{ncg}$ is the Poincare group of M31, $\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4$,
the Lorentz spin group together with the group $\mathrm T_4$ of translations, which is the normal subgroup.

**The compact factor.** [Def] The Lagrangian of Section 5 is unchanged when the two chiral parts of the one field are
multiplied by independent constant phases,
$$\mho_{\rm L}\to e^{i\alpha_{\rm L}}\mho_{\rm L},\qquad \mho_{\rm R}\to e^{i\alpha_{\rm R}}\mho_{\rm R}.$$
[Def] These rotations form the torus $\mathrm{cg}=\mathrm U(1)_{\rm L}\times\mathrm U(1)_{\rm R}$. A *compact* group is one
whose parameters range over a bounded, closed set, here the angles $\alpha_{\rm L},\alpha_{\rm R}$ modulo $2\pi$. Two
one-parameter subgroups matter:

- the **zeugon group** $\mathrm U(1)_\zeta$: $\alpha_{\rm L}=q_{\rm L}\alpha$, $\alpha_{\rm R}=q_{\rm R}\alpha$ with $q_{\rm L}=2$,
  $q_{\rm R}=1$. It is *gauged*: $\alpha$ may depend on the point, and the zeugon is its gauge field;
- the **dark-fermion number** $\mathrm U(1)_{\rm V}$: $\alpha_{\rm L}=\alpha_{\rm R}=\beta$. It stays a *global* symmetry
  ($\beta$ constant). It plays the role of the Peccei-Quinn group: its spontaneous breaking gives the axion.

[C:OF-ISO] Every element of cg is exactly one product of an element of $\mathrm U(1)_\zeta$ and one of $\mathrm U(1)_{\rm V}$,
because the map $(\alpha,\beta)\mapsto(2\alpha+\beta,\alpha+\beta)$ has determinant 1 [C:OF-ISO]. Hence
$\mathrm{cg}=\mathrm U(1)_\zeta\times\mathrm U(1)_{\rm V}$.

[Def] The phases commute with the Lorentz transformations, so $\mathrm{cg}\rtimes\mathrm{ncg}$ is here a direct product,
$\mathrm{cg}\times\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes\mathrm{XXX}$ with $\mathrm{XXX}=\mathrm{cg}\times\mathrm T_4$.

# 5. The Lagrangian and the potential $V_{\rm ds}$

[Def] The Lagrangian density of the dark sector is
$$\mathcal L=\bar\mho\,i\gamma^\mu D_\mu\mho-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}-V_{\rm ds},\qquad
D_\mu=\partial_\mu+ig_\zeta\,\mathcal Q\,\mathcal Z_\mu,\qquad \mathcal Q=\mathrm{diag}(q_{\rm L}1_2,\,q_{\rm R}1_2),$$
[Def] with $\mathcal Z_\mu$ the zeugon field, $\mathcal Z_{\mu\nu}=\partial_\mu\mathcal Z_\nu-\partial_\nu\mathcal Z_\mu$ and
$g_\zeta$ its coupling. In the chiral basis $\gamma^0\gamma^\mu$ is block diagonal, so the kinetic term splits into a
left-handed and a right-handed part, $\mho_{\rm L}^\dagger\bar\sigma^\mu iD_\mu\mho_{\rm L}+\mho_{\rm R}^\dagger\sigma^\mu iD_\mu\mho_{\rm R}$,
and each part is invariant under its own phase. The charge matrix $\mathcal Q$ is therefore allowed to differ on the
two parts. A *gauge-covariant derivative* is a derivative, like $D_\mu$, that transforms like the field it acts on.

**The pair fields.** [Def] Three products of two components of $\mho$ are Lorentz scalars:
$$\Phi=\mho_{\rm R}^\dagger\mho_{\rm L},\qquad D_{\rm L}=\mho_{\rm L}^{\mathsf T}\mathsf E\,\mho_{\rm L},\qquad
D_{\rm R}=\mho_{\rm R}^{\mathsf T}\mathsf E\,\mho_{\rm R}.$$
[Def] $\Phi$ joins the two chiral parts; its real part is the Dirac bilinear and it pairs a particle with an
antiparticle. $D_{\rm L}$ and $D_{\rm R}$ join a chiral part with itself; they pair two particles (or two
antiparticles), with total spin 0: they are *Cooper pairs*. Because $\mathsf E$ is antisymmetric and the components
anticommute, $D_{\rm L}=2\,\mho_{{\rm L}1}\mho_{{\rm L}2}$ is not identically 0, and it is invariant under Lorentz
transformations because $M^{\mathsf T}\mathsf EM=\mathsf E$ for every $2\times2$ matrix of determinant 1.

**The potential.** [A:AF-VDS] The self-interaction of the field is
$$V_{\rm ds}=-G_\Phi\,\Phi^\dagger\Phi-G_D\big(D_{\rm L}^\dagger D_{\rm L}+D_{\rm R}^\dagger D_{\rm R}\big)
-G_6\big(D_{\rm L}(D_{\rm R}^\dagger)^2+\text{h.c.}\big)$$
[A:AF-VDS] with no other term, and $G_\Phi>0$, $G_D>0$ [A:AF-ATTR]. Each term is invariant under $\mathrm U(1)_\zeta$,
because the zeugon charges of $\Phi$, $D_{\rm L}$, $D_{\rm R}$ are $1$, $4$, $2$ and the last term has charge
$4-2\cdot2=0$ [C:OF-CHARGES] [C:OF-NUMVIOL]. The first two terms are also invariant under $\mathrm U(1)_{\rm V}$. The last
term changes the dark-fermion number by two units; it is the smallest gauge-invariant term that does so (six fields)
[C:OF-NUMVIOL], and it gives the axion its mass (Section 7.2). Its coefficient is taken real [A:AF-CP].

[Def] **The Mexican hat.** The task asks for a potential with quadratic and quartic terms, like the Higgs potential.
In terms of the dark spinor itself no quadratic term is allowed (Section 2). The Mexican hat appears in terms of the
pair fields: introducing auxiliary fields for $\Phi$, $D_{\rm L}$, $D_{\rm R}$ (the Hubbard-Stratonovich transformation,
Stage 3) turns each contact term into a quadratic term $\lvert\phi\rvert^2/G$ in the pair field, and the loop of the dark
spinor adds the term that makes the potential bend down at small $\lvert\phi\rvert$ when $G$ is large enough. Whether this
happens for given couplings is computed in Stage 3 (NOT COMPUTED here).

# 6. Which pairs attract

[Def] One zeugon exchanged between two quanta multiplies their interaction by a charge factor. For the three channels:

| pair field | quanta | zeugon charge | factor of one-zeugon exchange | contact term |
|:--|:--|:--|:--|:--|
| $\Phi$ | particle and antiparticle | $1$ | $+q_{\rm L}q_{\rm R}=2$, attractive | $G_\Phi$, attractive |
| $D_{\rm L}$ | two particles | $4$ | $-q_{\rm L}^2=-4$, repulsive | $G_D$, attractive |
| $D_{\rm R}$ | two particles | $2$ | $-q_{\rm R}^2=-1$, repulsive | $G_D$, attractive |

[C:OF-EXCH] The factors are checked in two languages [C:OF-EXCH] [C:OF-CHARGES]. The zeugon therefore mediates the
pairing of $\Phi$, the charged pair whose condensate gives the zeugon its mass. The Cooper pairs $D_{\rm L}$, $D_{\rm R}$ are
bound by the contact term against the zeugon's repulsion. Whether $G_D$ overcomes it, and whether all three condense
together, is computed in Stage 3 (NOT COMPUTED here).

[Def] **Why the zeugon alone cannot do everything.** An abelian vector boson attracts a particle and an antiparticle
of opposite charges and repels two particles of the same sign. With one field and equal charges on both chiral parts, the
attracted pair would be neutral and could not give the zeugon a mass. With different charges the attracted pair $\Phi$
is charged, but it has a single phase, which the zeugon absorbs; the axion needs a second broken phase, which only the
Cooper pairs provide [C:OF-GOLD].

# 7. The breaking of the symmetry

## 7.1 The condensates and what survives

[Def] Suppose the vacuum has the expectation values $\langle\Phi\rangle=v_\Phi e^{i\theta_\Phi}$,
$\langle D_{\rm L}\rangle=v_{\rm L}e^{i\theta_{\rm L}}$, $\langle D_{\rm R}\rangle=v_{\rm R}e^{i\theta_{\rm R}}$, with $v_\Phi,v_{\rm L},v_{\rm R}>0$.
A rotation $(\alpha_{\rm L},\alpha_{\rm R})$ of cg shifts the phases by $\alpha_{\rm L}-\alpha_{\rm R}$, $2\alpha_{\rm L}$ and
$2\alpha_{\rm R}$. The rotations that leave all three unchanged are the identity and $(\pi,\pi)$, the sign change of the
whole field [C:OF-UNBROKEN]. This $\mathbb Z_2$ is *fermion parity*; it is part of every Lorentz-invariant theory of
fermions. The breaking pattern is therefore
$$\mathrm{cg}\times\mathrm{ncg}\;\longrightarrow\;\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4\times\mathrm{UNK},\qquad \mathrm{UNK}=\mathbb Z_2 .$$
[Def] Both $\mathrm U(1)_\zeta$ and $\mathrm U(1)_{\rm V}$ are broken. If only $\Phi$ condensed, $\mathrm U(1)_{\rm V}$ would
survive and $\mathrm U(1)_\zeta$ alone would break [C:OF-GOLD].

## 7.2 The zeugon mass and the axion

[Def] **The Higgs mechanism.** Each condensate carries zeugon charge, so its kinetic term gives the zeugon a mass. If
the phase $\theta_k$ of condensate $k$ has the kinetic term $\tfrac12F_k^2(\partial\theta_k)^2$ ($F_k$ its *decay constant*),
gauge covariance replaces $\partial_\mu\theta_k$ by $\partial_\mu\theta_k+g_\zeta Q_k\mathcal Z_\mu$, with $Q_k=1,4,2$, and the
zeugon mass is
$$M_\zeta^2=g_\zeta^2\big(F_\Phi^2+16F_{\rm L}^2+4F_{\rm R}^2\big).$$
[Def] The values of the $F_k$ are NOT COMPUTED here (Stage 3).

[Def] **The phases.** The three phases depend on two angles of cg, so one combination of them is fixed by the vacuum,
and the term $\bar\Phi^2D_{\rm L}\bar D_{\rm R}$, which is invariant [C:OF-LOCK] and is generated by the loop of the dark
spinor, fixes it to $2\theta_\Phi=\theta_{\rm L}-\theta_{\rm R}$ (or its opposite, depending on its sign, NOT COMPUTED).
Two phases remain: the combination along $\mathrm U(1)_\zeta$ is absorbed by the zeugon, and the combination along
$\mathrm U(1)_{\rm V}$, $\theta_{\rm V}$, is a Nambu-Goldstone boson [C:OF-GOLD]. The term with $G_6$ depends on
$\theta_{\rm L}-2\theta_{\rm R}$, which changes under $\mathrm U(1)_{\rm V}$ by $-2\beta$, so it gives the Goldstone boson the
potential $-2G_6v_{\rm L}v_{\rm R}^2\cos(\theta_{\rm L}-2\theta_{\rm R})$ and a mass: it is the **axion**, a light composite
pseudo-Nambu-Goldstone boson. Its mass in terms of the couplings is NOT COMPUTED here (Stage 3).

## 7.3 No continuous custodial group

[Def] The task asks for a custodial $\mathrm U(1)$, an unbroken symmetry that protects the zeugon mass. With one field
the internal symmetry is the two-dimensional torus cg. The zeugon absorbs one direction, the axion needs a second
broken one, and none is left for an unbroken $\mathrm U(1)$ [C:OF-GOLD] [C:OF-UNBROKEN]. The author was told this on
2026-12-09, with the options of keeping the custodial group and losing the axion, or keeping the axion; this revision
keeps the axion and uses the task's clause allowing "some other product" for the unbroken group,
$\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4\times\mathbb Z_2$.

## 7.4 Parity and charge conjugation

[Def] Parity exchanges $\mho_{\rm L}$ and $\mho_{\rm R}$. Because their zeugon charges differ, parity is broken by the
zeugon coupling, and the words *scalar* and *pseudoscalar* (even or odd under parity) do not apply exactly. The
combination CP of charge conjugation and parity maps each chiral part to the conjugate of the same part and reverses the
zeugon, so it is a symmetry when the couplings are real [A:AF-CP]. Under CP a phase changes sign, $\theta\to-\theta$, so
the axion is CP-odd. In this sense, the one available, the axion is a pseudoscalar.

# 8. Consistency: the anomaly and the cutoff

[C:OF-ANOM] Summed over the left-handed Weyl fields $\mho_{\rm L}$ (charge 2) and $(\mho_{\rm R})^c$ (charge $-1$), the
gauge anomaly is $\mathrm{Tr}\,Q^3=7$ and the mixed gravitational anomaly $\mathrm{Tr}\,Q=1$ [C:OF-ANOM]. A gauge theory
with such anomalies is inconsistent as a fundamental theory. When the gauge boson is massive, it is consistent as an
*effective field theory* below a cutoff of order $64\pi^3M_\zeta/(g_\zeta^3\lvert\mathrm{Tr}\,Q^3\rvert)$ [R:LIT-PRESKILL1991]
(J. Preskill, Ann. Phys. 210, 323 (1991)). The model already has a momentum cutoff $\Lambda_{\rm UV}$, because its contact
terms are not renormalizable; it is consistent if $\Lambda_{\rm UV}$ lies below that bound. Whether it does depends on
$M_\zeta$ and $g_\zeta$ and is computed in Stage 3 (NOT COMPUTED here). The mixed gravitational anomaly is NOT COMPUTED.

[C:OF-VANOM] The global group $\mathrm U(1)_{\rm V}$ has the mixed anomaly $\mathrm{Tr}\,V\,Q^2=3$ with the zeugon
[C:OF-VANOM]. It gives the axion a coupling to $\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}$, the dark analogue of the
axion-photon coupling. An abelian gauge field has no instantons in flat space, so this anomaly does not add to the axion
mass. The dark spinor has no electric charge, so the axion has no anomalous coupling to the photon [A:AS-NOSM].

# 9. Summary and what remains

[Def] The model has one dark spinor field $\mho$ with zeugon charges $2$ and $1$ on its chiral parts, one zeugon, and the
contact potential of Section 5. The zeugon attracts the charged particle-antiparticle pair $\Phi$, and the contact term
the Cooper pairs $D_{\rm L}$, $D_{\rm R}$. If all three condense, cg breaks to fermion parity, the zeugon becomes massive,
and the phase of the dark-fermion number is the axion, whose mass comes from the six-field term.

[Def] NOT COMPUTED in this revision, and to be computed in Stage 3 on one field: whether and where the three pairs
condense; the gap; the decay constants; the zeugon and axion masses; the anomaly cutoff in numbers; the stability of
the vacuum. The dark-matter, Lord, coupling-to-gravity and comparison documents and the manuscript are rebuilt after
Stage 3.

# Appendix A. Definitions

- **Dark spinor**: the one quantized, massive (through its condensate), self-interacting four-component fermion field $\mho$
  of the model, with no Standard Model charge.
- **Species**: a kind of particle, as electron and muon are two kinds. This model has one.
- **Chirality; left- and right-handed parts**: the eigenvalue $\mp1$ of $\gamma^{\rm ch}$; the upper and lower two components
  of $\mho$ in the chiral basis.
- **Zeugon**: the gauge boson of $\mathrm U(1)_\zeta$; it couples with charge $2$ to $\mho_{\rm L}$ and $1$ to $\mho_{\rm R}$.
- **Gauge anomaly**: the breaking of a gauge symmetry by quantum effects (the fermion loop), measured by $\mathrm{Tr}\,Q^3$.
- **Effective field theory**: a theory valid below a cutoff energy, beyond which new physics is needed.
- **Cooper pair**: two fermions bound with opposite momenta and total spin 0; here $D_{\rm L}$, $D_{\rm R}$.
- **Condensate**: a nonzero vacuum expectation value of a field that a symmetry would rotate.
- **Decay constant**: the coefficient $F$ of the kinetic term $\tfrac12F^2(\partial\theta)^2$ of a phase.
- **Higgs mechanism**: the absorption of the phase of a charged condensate by a gauge boson, which becomes massive.
- **Nambu-Goldstone boson; pseudo-Goldstone boson**: the massless boson of a broken continuous global symmetry; light when
  a small term breaks the symmetry explicitly.
- **Axion**: here the pseudo-Goldstone boson of the dark-fermion number $\mathrm U(1)_{\rm V}$, CP-odd.
- **Custodial symmetry**: an unbroken global symmetry that protects a mass relation; absent here (Section 7.3).
- **Fermion parity**: the sign change of all fermion fields, $\mathbb Z_2$.
- **CP**: charge conjugation combined with parity.

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $\mho$, $\mho_{\rm L}$, $\mho_{\rm R}$ | the dark spinor field and its left- and right-handed parts |
| $\hat c,\hat c^{\,\dagger}$; $\hat d,\hat d^{\,\dagger}$ | operators of the particle and the antiparticle |
| $q_{\rm L}$, $q_{\rm R}$, $\mathcal Q$ | zeugon charges $2$ and $1$, the charge matrix |
| $\mathcal Z_\mu$, $g_\zeta$, $M_\zeta$ | zeugon field, coupling and mass |
| $\Phi$, $D_{\rm L}$, $D_{\rm R}$ | the pair fields |
| $G_\Phi$, $G_D$, $G_6$ | couplings of $V_{\rm ds}$ |
| $\mathrm U(1)_{\rm L}$, $\mathrm U(1)_{\rm R}$, $\mathrm U(1)_\zeta$, $\mathrm U(1)_{\rm V}$ | phase rotations of the parts; zeugon group; dark-fermion number |
| $v_k$, $\theta_k$, $F_k$ | size, phase and decay constant of condensate $k$ |
| $\theta_{\rm V}$ | the axion phase |
| cg, ncg, XXX, UNK, $\mathrm T_4$ | as defined in Section 4 and 7.1 |
| $\mathsf E$ | $\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ |
| $\Lambda_{\rm UV}$ | momentum cutoff of the dark sector |
