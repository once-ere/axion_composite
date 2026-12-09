---
title: "Toward Quantum Gravity"
subtitle: "A self-interacting dark spinor, its spin-zero superfluid, a composite axion, and their coupling to gravity"
date: "2026-12-09"
---

# Abstract

[Def] We study a massive, self-interacting, quantized four-component fermion field, the dark spinor, which carries no
charge of the Standard Model of particle physics and interacts with ordinary matter only through gravity. Two species
of the dark spinor carry charges of a new gauge interaction whose spin-one boson, the zeugon, attracts them into pairs
of spin zero. We derive the pairing with three methods, the effective action for composite operators of Cornwall,
Jackiw and Tomboulis, the Hubbard-Stratonovich transformation and the Kohn-Sham method, and find in all three, and in
two gauges, a superfluid ground state whose pair condensate gives the zeugon a mass and breaks a Peccei-Quinn symmetry
once. The broken symmetry leaves a light composite pseudoscalar, an axion-like particle whose mass is set by the bare
mass of the dark spinor. We examine the condensate, the axion and the zeugon as dark matter and dark energy. The
axion can be all of the dark matter by vacuum misalignment, and the fermionic quasi-particles together with the
zeugons can be all of it as thermal relics; none of the candidates is a viable dark energy on the computed range. We
then couple the dark spinor to gravity through Lord's gauge theory, whose group of local changes of representation of
the Dirac matrices we prove to be the Lorentz spin group of the model. Torsion leaves an attractive four-fermion
interaction that is far too weak to drive the pairing, and in an expanding universe and in a static star the coupling
gives the gravitational production of dark spinors and an upper mass of dark-spinor stars. Every algebraic statement
is checked in two programming languages, and every prediction is shown in a figure made by a program of the public
repository.

# 1. Introduction

## 1.1 The question

[Def] Ordinary matter, the matter of the Standard Model, makes up about a sixth of the matter of the universe; the
rest is dark matter, and the expansion of the universe accelerates because of a further component, dark energy
[1]. This paper asks a narrow question about the dark sector. Suppose that it contains a fermion field that
interacts with itself through a new gauge boson and couples to ordinary matter only through gravity. Can the
fermions pair into a superfluid, as electrons do in a superconductor? If they do, what particles does the superfluid
contain, can any of them be the dark matter or the dark energy, and how does the whole system behave once gravity is
included?

[Def] The title states where the work points. A theory of quantum gravity must say how quantized matter acts as a
source of the geometry of space-time and how that geometry acts back on quantized matter. Here the matter is a
quantized fermion with a condensate, and the geometry is classical; the paper derives the coupling from a gauge
principle and computes its consequences. It does not quantize the metric.

## 1.2 What the paper does

[Def] The paper is complete in itself. Every term that a first-year graduate student might not know is defined where
it is first used and again in Appendix A, every symbol is listed in Appendix B, and every object is shown in a worked
example. The steps of the argument are:

1. the mathematical objects: the space-time M31, the bi-quaternions, the Lorentz spin group, Dirac spinors, Moufang
   loops, the Lorentz super-loop and its spinor charges (Section 2);
2. the model: two species of dark spinor, their charges, the symmetry group, the Lagrangian and the
   self-interaction potential (Section 3);
3. the pairing, derived with three methods, and the ground state, the excited states and the gap (Section 4);
4. the breaking of the symmetry, the particles of the superfluid, among them the composite axion, and their
   effective Lagrangian (Section 5);
5. the dark matter and the dark energy (Section 6);
6. gravity: Lord's gauge theory, the coupling of the dark spinor to it, torsion, an expanding universe and a static
   star (Section 7);
7. a discussion of what is computed, what is assumed, and what is classical and what is quantum (Section 8).

**How the statements are checked.** [Def] Every algebraic identity of the paper has been checked by two programs in
different languages (Rust, Python or the Wolfram Language), and every numerical result by at least one solver and an
independent check. Differential equations are integrated with the implicit, variable-order methods of the SUNDIALS
library (CVODE for ordinary differential equations, IDA for differential-algebraic ones). The programs, their
reports and the figures are public (Data Availability).

**Units.** [Def] We use natural units, $\hbar=c=k_B=1$. The metric has the signature $(+,-,-,-)$. The reduced Planck
mass is $\bar M_{\rm Pl}=(8\pi G)^{-1/2}=2.435\times10^{18}$ GeV [R:CI-PDG] [2].

# 2. The mathematical objects, with worked examples

## 2.1 Bi-quaternions and the space-time M31

[Def] A *quaternion* is a number $\mathbf b=\xi_0\mathbf e_0+\xi_1\mathbf e_1+\xi_2\mathbf e_2+\xi_3\mathbf e_3$ built
from a unit $\mathbf e_0=1$ and three imaginary units that obey $\mathbf e_j^2=-1$ and
$\mathbf e_1\mathbf e_2=-\mathbf e_2\mathbf e_1=\mathbf e_3$ (and cyclically). With real coefficients $\xi_p$ these are
Hamilton's quaternions. A *bi-quaternion* has complex coefficients; the complex unit $i$ commutes with every
$\mathbf e_p$. Three conjugations are used:
- the *conjugate* $\bar{\mathbf b}$ changes the signs of $\xi_1,\xi_2,\xi_3$;
- the *complex conjugate* $\mathbf b^*$ conjugates each coefficient;
- the *Hermitian conjugate* is $\mathbf b^\dagger=(\bar{\mathbf b})^*$.

The *complex norm* is $N(\mathbf b)=\xi_0^2+\xi_1^2+\xi_2^2+\xi_3^2$: squares, not squared moduli, so it is a complex
number.

**The matrix of a bi-quaternion.** [Def] With the Pauli matrices $\sigma_1,\sigma_2,\sigma_3$ and $\sigma_0=1_2$,
the map
$$M(\mathbf b)=\xi_0\sigma_0-i\big(\xi_1\sigma_1+\xi_2\sigma_2+\xi_3\sigma_3\big)$$
[Def] is one-to-one onto the complex $2\times2$ matrices and keeps products, $M(\mathbf b\mathbf c)=M(\mathbf b)M(\mathbf c)$,
because $-\sigma_j\sigma_k=M(\mathbf e_j\mathbf e_k)$ reproduces the products of the units. Its determinant is the
complex norm, $\det M(\mathbf b)=N(\mathbf b)$, and $M(\bar{\mathbf b})$ is the adjugate matrix of $M(\mathbf b)$
[Def].

**Worked example 1 (a unit bi-quaternion and a boost).** [Def] A *unit* bi-quaternion has $N(\mathbf g)=1$; then
$\bar{\mathbf g}=\mathbf g^{-1}$, and $M$ maps the unit bi-quaternions one-to-one onto $\mathrm{SL}(2,\mathbb C)$, the
complex $2\times2$ matrices of determinant one. Take $\mathbf g=\tfrac53\mathbf e_0+\tfrac{4i}3\mathbf e_3$. Its norm
is $\tfrac{25}9-\tfrac{16}9=1$, and
$M(\mathbf g)=\mathrm{diag}\big(\tfrac53+\tfrac43,\ \tfrac53-\tfrac43\big)=\mathrm{diag}(3,\tfrac13)$, a matrix of determinant one. Below
we see that it is a boost along the third axis with rapidity $\ln 9$ [Def].

**The space-time M31.** [Def] M31 is the real four-dimensional space of the Hermitian bi-quaternions
$\mathbf x=x^0\mathbf e_0+i(x^1\mathbf e_1+x^2\mathbf e_2+x^3\mathbf e_3)$ with real coordinates $x^\mu$. Its matrix is
$M(\mathbf x)=x^\mu\sigma_\mu$, and its complex norm is the Minkowski interval,
$N(\mathbf x)=(x^0)^2-(x^1)^2-(x^2)^2-(x^3)^2$. The name records the signature: three dimensions of one sign and one of
the other. A unit bi-quaternion acts on M31 by $\mathbf x\mapsto\mathbf g\mathbf x\mathbf g^\dagger$; the image is
again Hermitian and has the same norm, so the map is a Lorentz transformation. Each Lorentz transformation of the
proper orthochronous Lorentz group comes from exactly two unit bi-quaternions, $\pm\mathbf g$ [Def]. In Worked
example 1, $x^0\pm x^3$ are multiplied by $9$ and $1/9$, which is a boost of rapidity $\ln 9$ along the third axis [Def].

## 2.2 Spinors, chirality and Dirac spinors

[Def] A *two-component spinor* is a column of two complex numbers that changes under a Lorentz transformation by a
$2\times2$ matrix rather than by the $4\times4$ Lorentz matrix of a vector. There are two kinds. A *right-handed*
spinor $\chi$ changes into $M(\mathbf g)\chi$; a *left-handed* one changes into $M(\mathbf g^*)\chi$, and
$M(\mathbf g^*)=(M(\mathbf g)^\dagger)^{-1}$. For a rotation the two matrices agree; for a boost they differ, which is
why the two kinds cannot be turned into each other by any Lorentz transformation [Def].

[Def] A *Dirac spinor* is a column of four complex numbers: a left-handed spinor on top and a right-handed one below.
The Lorentz transformation $\mathbf g$ acts on it by the *spinor matrix*
$$\mathsf S(\mathbf g)=\begin{pmatrix}M(\mathbf g^*)&0\\0&M(\mathbf g)\end{pmatrix}.$$
[Def] The Dirac matrices in this *chiral basis* are
$$\gamma^\mu=\begin{pmatrix}0&\sigma^\mu\\ \bar\sigma^\mu&0\end{pmatrix},\qquad \bar\sigma^\mu=(\sigma_0,-\sigma_1,-\sigma_2,-\sigma_3),$$
[C:MA-CLIFF] and they obey the *Clifford relation* $\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}1_4$ with
$\eta=\mathrm{diag}(1,-1,-1,-1)$ [C:MA-CLIFF]. A *Clifford algebra* is the algebra generated by matrices with this
property. The *chirality matrix* $\gamma^{\rm ch}=i\gamma^0\gamma^1\gamma^2\gamma^3=\mathrm{diag}(-1,-1,1,1)$ tells the
two halves apart: the *left chiral* part $\psi_{\rm L}$ of a Dirac spinor has $\gamma^{\rm ch}=-1$ and the *right
chiral* part $\psi_{\rm R}$ has $\gamma^{\rm ch}=+1$ [C:MA-CLIFF]. *Chirality* is this property of the representation;
*helicity*, the projection of the spin on the direction of motion, is a property of a particle state, and the two
agree only for massless particles [Def].

[Def] A *change of representation* of the Dirac matrices is a matrix $T$ with $\gamma'^\mu=T\gamma^\mu T^{-1}$; the
new matrices obey the same Clifford relation. Section 7 shows that the local changes of representation that keep the
chiral form are the local Lorentz transformations of the dark spinor.

**Worked example 2 (a Dirac spinor and its boost).** [Def] The column $\psi=(1,0,1,0)^{\mathsf T}$ has a left-handed
part $(1,0)^{\mathsf T}$ and a right-handed part $(1,0)^{\mathsf T}$. Under the boost of Worked example 1,
$M(\mathbf g)=\mathrm{diag}(3,\tfrac13)$ and $M(\mathbf g^*)=\mathrm{diag}(\tfrac13,3)$, so $\mathsf S(\mathbf g)\psi=(\tfrac13,0,3,0)^{\mathsf T}$:
the two chiral parts are scaled in opposite ways. The Lorentz scalar $\bar\psi\psi=\psi^\dagger\gamma^0\psi$ equals
$2\,\mathrm{Re}(\psi_{\rm L}^\dagger\psi_{\rm R})$, which is $2$ before and $2\cdot\tfrac13\cdot3=2$ after the boost
[Def].

## 2.3 Loops, Moufang loops and the Lorentz super-loop

[Def] A *group* is a set with an associative product, a unit and inverses. A *loop* is a set with a product, a
two-sided unit, and the property that the equations $ax=b$ and $ya=b$ have unique solutions $x$ and $y$ for all $a$,
$b$; the product need not be associative. A *Moufang loop* is a loop in which the three Moufang identities hold for
all elements:
$$\begin{gathered}z\big(x(zy)\big)=\big((zx)z\big)y,\qquad \big((xz)y\big)z=x\big(z(yz)\big),\\ (zx)(yz)=\big(z(xy)\big)z .\end{gathered}$$
[Def] Every group is a Moufang loop. The standard example of a Moufang loop that is not a group is the set of unit
octonions [3].

[Def] **The bi-octonions.** A *bi-octonion* is a pair $\mathbf a+\mathbf b\,\mathbf e_4$ of bi-quaternions with a new
unit $\mathbf e_4$ and the product rule of Cayley and Dickson,
$$\begin{aligned}(\mathbf a+\mathbf b\,\mathbf e_4)&(\mathbf c+\mathbf d\,\mathbf e_4)\\&=(\mathbf a\mathbf c-\bar{\mathbf d}\mathbf b)+(\mathbf d\mathbf a+\mathbf b\bar{\mathbf c})\,\mathbf e_4 ,\end{aligned}$$
[Def] with the complex norm $N(\mathbf a+\mathbf b\mathbf e_4)=N(\mathbf a)+N(\mathbf b)$ and the conjugate
$\overline{\mathbf a+\mathbf b\mathbf e_4}=\bar{\mathbf a}-\mathbf b\mathbf e_4$.

**Worked example 3 (a product that is not associative).** [Def] Take $\mathbf e_1$, $\mathbf e_2$ (pairs with
$\mathbf b=0$) and $\mathbf e_4$ (the pair $0+\mathbf e_0\mathbf e_4$). The rule gives $\mathbf e_1\mathbf e_2=\mathbf e_3$
and then $(\mathbf e_1\mathbf e_2)\mathbf e_4=\mathbf e_3\mathbf e_4$. In the other order, $\mathbf e_2\mathbf e_4$ is the
pair $0+\mathbf e_2\mathbf e_4$, and $\mathbf e_1(\mathbf e_2\mathbf e_4)=(\mathbf e_2\mathbf e_1)\mathbf e_4=-\mathbf e_3\mathbf e_4$.
So $(\mathbf e_1\mathbf e_2)\mathbf e_4=-\mathbf e_1(\mathbf e_2\mathbf e_4)$: the bi-octonions are not associative,
while the bi-quaternions inside them are [C:PX-NONASSOC].

**Worked example 4 (the Moufang identities).** [Def] Although the product is not associative, it obeys the three
Moufang identities and the *alternative laws* $(xx)y=x(xy)$ and $(yx)x=y(xx)$ for all bi-octonions $x,y,z$; one
program proves this as an identity between polynomials in 24 complex variables and another tests it with 200 random
triples [C:PX-MOUFANG]. The complex norm is multiplicative, $N(xy)=N(x)N(y)$, and every element of nonzero norm has
the two-sided inverse $\bar x/N(x)$ [C:PX-LOOP]. Hence the bi-octonions of complex norm one are closed under the
product, contain the unit $\mathbf e_0$ and inverses, and form a Moufang loop [C:PX-LOOP].

[Def] **The Lorentz super-loop.** We call this Moufang loop, the bi-octonions of complex norm one with the product of
Cayley and Dickson, the *Lorentz super-loop*. The word *super-loop* signals that it contains a group, the unit
bi-quaternions (the elements with $\mathbf b=0$), and more: directions that are not bi-quaternions. The word
*Lorentz* signals that the group it contains is the Lorentz spin group $\mathrm{SL}(2,\mathbb C)$ of Section 2.1.

## 2.4 Spinor charges, isospin and isodoublets

[Def] The algebra of the Dirac matrices, the equivalence of Dirac spinors and complex vectors, spin one-half wave
equations and the split octonions have been studied before [31, 32, 33, 34]; every result that this paper uses is
derived here in full.

[Def] **Spinor charges.** The elements $\mathbf b\,\mathbf e_4$ of the bi-octonions, one for each bi-quaternion
$\mathbf b$, are the directions at the unit that do not lie in the bi-quaternions. We call them the *spinor charges*.
As a real vector space they have dimension eight, with the basis $\mathbf e_p\mathbf e_4$ and $i\mathbf e_p\mathbf e_4$
($p=0,\dots,3$); these are the *eight spinor charges* [C:PX-CHARGES]. A unit bi-quaternion $\mathbf g$ acts on the
super-loop by
$$\varphi_{\mathbf g}(\mathbf a+\mathbf b\,\mathbf e_4)=\mathbf g\mathbf a\bar{\mathbf g}+(\mathbf b\bar{\mathbf g})\,\mathbf e_4 ,$$
[C:PX-CHARGES] and this map keeps the product of any two bi-octonions [C:PX-CHARGES]. On the bi-quaternions it is
conjugation by $\mathbf g$; it changes a spinor charge $\mathbf b\,\mathbf e_4$ into $(\mathbf b\bar{\mathbf g})\,\mathbf e_4$.

[Def] **Isospin.** *Isospin* is a symmetry under the group $\mathrm{SU}(2)$ that mixes states of the same spin. In
nuclear physics the proton and the neutron are the two states of an *isodoublet*: a column of two states on which
$\mathrm{SU}(2)$ acts by its $2\times2$ matrices. An *isovector*, or *isospin triplet*, is a set of three states on
which $\mathrm{SU}(2)$ acts by $3\times3$ rotation matrices, as on the three pions. An *isodoublet of Dirac spinors* is
a pair $(\psi_a,\psi_b)$ of Dirac spinors on which $\mathrm{SU}(2)$ acts by mixing the two members, while the Lorentz
group acts on each member by its spinor matrix.

**Worked example 5 (an isovector).** [Def] The unit real quaternions $\mathbf v$ (real coefficients, $N(\mathbf v)=1$)
form the group $\mathrm{SU}(2)$, because $M(\mathbf v)$ is then a unitary matrix of determinant one. The map
$\mathbf u\mapsto\mathbf v\mathbf u\bar{\mathbf v}$ of the pure real quaternions $\mathbf u=u_1\mathbf e_1+u_2\mathbf e_2+u_3\mathbf e_3$
is a rotation of the three components $(u_1,u_2,u_3)$, the same for $\mathbf v$ and $-\mathbf v$ [C:PX-ISOVECTOR]. The
column $(u_1,u_2,u_3)$ is therefore an isovector. For $\mathbf v=\cos\tfrac\theta2\,\mathbf e_0+\sin\tfrac\theta2\,\mathbf e_3$
it is the rotation by the angle $\theta$ about the third axis [Def].

**Worked example 6 (the Weyl isodoublet of a spinor charge).** [Def] To the spinor charge $\mathbf b\,\mathbf e_4$ we
assign the complex $2\times2$ matrix
$$\psi'(\mathbf b)=\mathsf E^{-1}M(\mathbf b)^{\mathsf T},\qquad \mathsf E=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.$$
[C:PX-ISODOUBLET] Under the Lorentz action $\mathbf b\mapsto\mathbf b\bar{\mathbf g}$ it changes into
$M(\mathbf g)\,\psi'(\mathbf b)$, so each of its two columns is a right-handed two-component spinor. Under the isospin
rotation $\mathbf b\mapsto\mathbf v\mathbf b$ it changes into $\psi'(\mathbf b)M(\mathbf v)^{\mathsf T}$, which mixes the two
columns by an $\mathrm{SU}(2)$ matrix [C:PX-ISODOUBLET]. The two columns are therefore an isodoublet of two-component
(Weyl) spinors, the *Weyl isodoublet* of the spinor charge [C:PX-ISODOUBLET]. For example $\mathbf b=\mathbf e_0$ gives
$M(\mathbf e_0)=1_2$ and $\psi'=\mathsf E^{-1}$, whose columns are $(0,1)^{\mathsf T}$ and $(-1,0)^{\mathsf T}$ [Def].

[Def] The dark spinor of this paper is a quantum field, not an element of the super-loop. What the super-loop
contributes is the group: Section 7 proves that its Lorentz part, acting on Dirac spinors, on frames of M31 and on the
spinor charges, is one and the same action as Lord's gauge group. We do not identify the spinor charges with particular
components of the dark spinor field.

# 3. The model

## 3.1 The dark spinor

[Def] The *dark spinor* $\mho$ (read "mho") is a quantized Dirac field on M31: four complex components $\mho_n(x)$ that
are anticommuting operators, with
$\{\mho_n(t,\mathbf x),\mho_{n'}^\dagger(t,\mathbf y)\}=\delta_{nn'}\delta^3(\mathbf x-\mathbf y)$. It is massive and
self-interacting. It carries no electric charge, no weak isospin or hypercharge, no colour and no lepton or quark
number, and it is unrelated to the neutrinos: no term of the model contains a field of the Standard Model, and the dark
spinor meets ordinary matter only through gravity [A:AS-NOSM]. The charges that it does carry belong to the new
interaction defined below, and have nothing to do with electric or magnetic charge.

[Def] There are two species, $\mho_1$ and $\mho_2$, with the same Lorentz transformation and a common mass parameter
$m_\mho$, which may be zero [A:AS-EQMASS]. Their Dirac adjoint is $\bar\mho=\mho^\dagger\gamma^0$, and
$J_i^\mu=\bar\mho_i\gamma^\mu\mho_i$ is the current of species $i$.

## 3.2 The symmetry group

[Def] A *gauge group* is a group of transformations whose parameters may depend on the point of space-time; keeping
the Lagrangian invariant then requires a *gauge field*, which enters through the *gauge-covariant derivative*
$D_\mu=\partial_\mu+ig\,q\,A_\mu$ of a field of charge $q$. A *compact group* is one whose parameters range over a
bounded closed set, such as the angle of a phase; the Lorentz group, whose boosts have unbounded rapidities, is not
compact.

[Def] The four chiral fields $\mho_{1\rm L},\mho_{1\rm R},\mho_{2\rm L},\mho_{2\rm R}$ can be rotated by four
independent phases when $m_\mho=0$. We choose four generators of these rotations; a field of charge $q$ changes by
$e^{-iq\alpha}$:

| group | $\mho_{1\rm L}$ | $\mho_{1\rm R}$ | $\mho_{2\rm L}$ | $\mho_{2\rm R}$ |
|:--|:--|:--|:--|:--|
| $\mathrm U(1)_\zeta$ (gauged) | $2$ | $2$ | $-1$ | $-1$ |
| $\mathrm U(1)_{\rm D3}$ | $1$ | $1$ | $-1$ | $-1$ |
| $\mathrm U(1)_{\rm PQ}$ | $1$ | $-1$ | $1$ | $-1$ |
| $\mathrm U(1)_{\rm A3}$ | $1$ | $-1$ | $-1$ | $1$ |

[Def] Only $\mathrm U(1)_\zeta$ is gauged; its gauge boson is the *zeugon* $\mathcal Z_\mu$ (from the Greek for
"yoke"). D3 counts the difference of the numbers of the two species; PQ, the *Peccei-Quinn* rotation [4], turns the two
chiralities of both species in opposite directions; A3 does the same with opposite signs for the two species. The
charge matrix of the four generators has determinant $-8$, so they generate all the chiral phase rotations, the torus
$\mathrm{cg}=\mathrm U(1)^4$, up to a finite group of order eight [C:MA-GROUP2]. The gauged charges $+2$ and $-1$ are
the same on both chiralities, which makes $\mathrm U(1)_\zeta$ free of gauge and gravitational anomalies, while PQ has
the anomaly coefficients $\mathrm{Tr}\,\mathrm{PQ}\,Q_\zeta^2=10$ and $\mathrm{Tr}\,\mathrm{PQ}=4$ [C:MA-ANOM].

[Def] The full symmetry group is
$$\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes\mathrm{XXX},\qquad \mathrm{XXX}=\mathrm{cg}\times\mathrm T_4 ,$$
[C:MA-GROUP2] where ncg is the Poincare group $\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4$, $\mathrm T_4$ is the group of
translations of M31, and $\ltimes$ marks a semidirect product, in which the group on the side of the open bracket acts
on the normal subgroup on the other side. The internal phases commute with the Poincare group.

**Why two species.** [Def] One Dirac field with one $\mathrm U(1)$ cannot at the same time be free of anomalies, have
its pair attracted by the exchange of its own gauge boson, and have a condensate that carries the gauge charge, so
that the gauge boson becomes massive [C:MA-SINGLE]. Two species with the charges $+2$ and $-1$ satisfy all three requirements [C:MA-SINGLE].

## 3.3 The Lagrangian and the self-interaction potential

[Def] The Lagrangian density is
$$\begin{aligned}\mathcal L&=\sum_{i=1,2}\bar\mho_i\big(i\gamma^\mu D_\mu-m_\mho\big)\mho_i-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}
+G_{\rm 4f}\,J_1\!\cdot\!J_2,\\ D_\mu\mho_i&=(\partial_\mu+ig_\zeta q_i\mathcal Z_\mu)\mho_i ,\end{aligned}$$
[Def] with $q_1=2$, $q_2=-1$, $\mathcal Z_{\mu\nu}=\partial_\mu\mathcal Z_\nu-\partial_\nu\mathcal Z_\mu$ and
$\alpha_\zeta=g_\zeta^2/4\pi$. The *self-interaction potential* of the dark spinor is
$V_{\rm ds}=m_\mho\sum_i\bar\mho_i\mho_i-G_{\rm 4f}J_1\!\cdot\!J_2$: a quadratic part, the mass term, and a quartic
part, a contact interaction of the currents of the two species. The quartic part is invariant under all of cg; the
mass term breaks PQ and A3 explicitly [C:MA-BREAK2]. That the quartic term contains only the product of the two
species, with no term of one species, is an assumption of the model [A:AS-NOSAME], and so is its attractive sign,
$G_{\rm 4f}>0$ [A:AS-ATTR]. The model is used below a momentum cutoff $\Lambda_{\rm UV}$, and the couplings are measured
by the dimensionless numbers $\kappa_{\rm 4f}=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$ and $\lambda=2\alpha_\zeta/\pi$
[Def].

**Fierz rearrangement.** [Def] A *Fierz rearrangement* rewrites a product of two bilinears of fermion fields as a sum
of products of other bilinears, with the four fields in another order. Applied to $J_1\!\cdot\!J_2$ it gives products
of *pair operators* $\mho_1^{\mathsf T}\Gamma\mho_2$. The two spin-zero pair channels, the scalar and the pseudoscalar,
have equal positive coefficients and no cross term [C:MA-FIERZSP]. So the contact term attracts two dark spinors of
different species into a pair of spin zero.

## 3.4 Pairs of spin zero

[Def] A *Cooper pair* is a bound pair of fermions in a many-body state, named after the pairs of electrons that carry
the current in a superconductor. A pair of spin zero ($S=0$) is a *singlet*: it has one state, which no rotation
changes. With the charge-conjugation matrix $C=i\gamma^2\gamma^0$ and the pair matrix
$\mathsf{Sing}=C\gamma^{\rm ch}$, the scalar pair operator of the two species is
$$\Delta_S=\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2 ,$$
[C:MA-PARITY] and the pseudoscalar one is $\Delta_P=\mho_1^{\mathsf T}C\mho_2$. $\Delta_S$ is a Lorentz scalar of even
parity ($0^+$) and $\Delta_P$ a pseudoscalar ($0^-$) [C:MA-PARITY].

**Worked example 7 (the spin-zero pair in components).** [Def] The two species together have eight complex field
components, $\mho_{1,n}$ and $\mho_{2,n}$ with $n=1,\dots,4$. In the chiral basis $\mathsf{Sing}=\mathrm{diag}(-\mathsf E,-\mathsf E)$, and
$$\Delta_S=-\big(\mho_{1,1}\mho_{2,2}-\mho_{1,2}\mho_{2,1}\big)-\big(\mho_{1,3}\mho_{2,4}-\mho_{1,4}\mho_{2,3}\big) .$$
[C:PX-PAIRCOMP] The first bracket joins the left-handed components of the two species and the second the right-handed
ones; each bracket is antisymmetric in the two spin states, which is what makes the pair a singlet of spin. The matrix
$\mathsf{Sing}$ is antisymmetric and keeps its form under every Lorentz transformation, $\mathsf S^{\mathsf T}\mathsf{Sing}\,\mathsf S=\mathsf{Sing}$
[C:PX-PAIRCOMP]. The *spin-zero superfluid* of the model is the state in which this operator has a nonzero expectation
value, $\langle\Delta_S\rangle\neq0$ [Def].

**Charges of the pair.** [Def] A product of fields carries the sum of their charges. The left pair
$\Delta_{\rm LL}=\mho_{1\rm L}^{\mathsf T}\mathsf E\mho_{2\rm L}$ has the charges $(\zeta,\mathrm{D3},\mathrm{PQ},\mathrm{A3})=(1,0,2,0)$ and
the right pair $\Delta_{\rm RR}$ has $(1,0,-2,0)$ [C:MA-BREAK2]. A condensate of pairs therefore breaks the gauged
$\mathrm U(1)_\zeta$ and PQ, and leaves D3 and A3 unbroken [C:MA-BREAK2].

# 4. Pairing: three methods

## 4.1 The common setting

[Def] A *condensate* is a state in which an operator that changes the number of particles, or that is not invariant
under a symmetry, has a nonzero expectation value; Bose-Einstein condensation of atoms and the pairing of electrons in
a superconductor are examples. *Fermi-Dirac condensation*, in this paper, is the formation of a condensate of pairs of
fermions: fermions cannot occupy one state together, but their pairs, which are bosons, can. A *superfluid* is a
condensate that flows without friction, like liquid helium below about two kelvin. The *order parameter* is the
expectation value that equals 0 in the symmetric phase and differs from 0 in the condensed one, here the pair amplitude. A
*mean-field* method replaces the interaction of each particle with all the others by its interaction with their
average, the mean field, which is then fixed self-consistently.

[Def] We compute in *Euclidean* momenta: after the rotation $k^0=ik_4$ of the energy to the imaginary axis the square of
a four-momentum is a sum of four squares and is not negative. Loop integrals are cut off at $k^2\le\Lambda_{\rm UV}^2$,
and $\Lambda_{\rm UV}=1$ is the unit of every number in this section. The *self-energy* is the part of the inverse
propagator that the interaction adds to the free one; its pairing part, which joins a dark spinor to the charge
conjugate of its partner, is the *pair amplitude*. A *gap equation* is the condition that the self-energy equal the
loop diagram built with the propagator that contains it. The *gap* is the least energy needed to make one fermionic
excitation at rest.

[Def] All three methods use the *ladder* (rainbow) truncation: the self-energy is the one-loop diagram with the full
propagator and the bare interaction, the exchange of one zeugon or of the contact term, and the factor that multiplies
$\gamma\cdot k$ in the inverse propagator is kept at one [A:AS-LADDER]. The zeugon propagator depends on a choice of
gauge; a truncated calculation can depend on it, so a conclusion is drawn only when it holds both in the *Feynman
gauge*, propagator $\delta_{\mu\nu}/(\ell^2+M_\zeta^2)$, and in the *Landau gauge*,
$(\delta_{\mu\nu}-\ell_\mu\ell_\nu/\ell^2)/(\ell^2+M_\zeta^2)$, for a momentum transfer $\ell$ [A:AS-LADDER]. In the
gap equation of a scalar self-energy the Dirac traces give $4$ and $3$ in the two gauges, so the Landau kernel of the
zeugon is the Feynman kernel with $\lambda$ replaced by $\tfrac34\lambda$ [C:MC-LANDAU].

**The loop integrals.** [Def] With $\int_k=\int d^4k/(2\pi)^4$, the integrals
$\mathcal I(m^2)=\int_k(k^2+m^2)^{-1}$ and $\mathcal I_2(m^2)=\int_k(k^2+m^2)^{-2}$ have the closed forms
$$\begin{aligned}16\pi^2\mathcal I&=1-m^2\ln\!\big(1+m^{-2}\big),\\ 16\pi^2\mathcal I_2&=\ln\!\big(1+m^{-2}\big)-\frac{1}{1+m^2},\end{aligned}$$
[C:CS-LOOPS] and the angle average of the zeugon propagator between Euclidean momenta $p$ and $k$ is
$$\bar D(p,k)=\frac{2}{\omega+\sqrt{\omega^2-4p^2k^2}},\qquad \omega=p^2+k^2+M_\zeta^2 .$$
[Def]

## 4.2 Method 1: the effective action for composite operators (CJT)

[Def] The method of Cornwall, Jackiw and Tomboulis [5] treats the full propagator of the fermions, not only the
expectation value of a field, as the variable of an effective potential. The vacuum is a propagator at which this
potential is stationary, and that condition is the gap equation. For the scalar pair, with a pair amplitude
$\Sigma(p)$ that depends on the Euclidean momentum,
$$\Sigma(p)=\int_0^{1}\!dk^2\,k^2\Big[\kappa_{\rm 4f}+\lambda_g\bar D(p,k)\Big]\frac{\Sigma(k)}{k^2+\Sigma(k)^2},$$
[Def] where $\lambda_g=\lambda$ in the Feynman and $\tfrac34\lambda$ in the Landau gauge. The first term in the bracket is
the contact interaction and the second the exchange of one zeugon. The equation always has the solution $\Sigma=0$, the
normal vacuum; a superfluid is a solution with $\Sigma\neq0$. Linearized about $\Sigma=0$, it condenses when the
contact coupling exceeds
$$\kappa_c=\tfrac14\big(1+\sqrt{1-4\lambda}\big)^2$$
[C:CS-CJTCRIT] in the Feynman gauge. The CJT potential measured from the normal vacuum is
$$\begin{aligned}V_{\rm CJT}[\Sigma]&=\int_k\Big[-4\ln\!\Big(1+\frac{\Sigma^2}{k^2}\Big)+\frac{8\Sigma^2}{k^2+\Sigma^2}\Big]\\&\quad-4\int_k s\,(\mathcal Ks),\qquad s=\frac{\Sigma}{k^2+\Sigma^2},\end{aligned}$$
[Def] where $\mathcal K$ is the kernel of the gap equation. The first term is the energy of the fermions in the presence
of the pair amplitude (the logarithm of the fermion determinant), the second removes the double counting, and the third
is the interaction.

## 4.3 Method 2: the Hubbard-Stratonovich transformation (HS)

[Def] The Hubbard-Stratonovich transformation [6,7] introduces an auxiliary boson field $\Delta(x)$ for the pair. For a
coupling $G>0$ and a pair operator $\Phi$ the Gaussian integral over $\Delta$ of
$\exp\{i\int[-\lvert\Delta\rvert^2/G+\Delta^*\Phi+\Phi^\dagger\Delta]\}$ equals, up to a constant,
$\exp\{i\int G\,\Phi^\dagger\Phi\}$, as completing the square $\Delta\to\Delta+G\Phi$ shows. The four-fermion term is
traded for a term with two fermion fields; integrating out the fermions gives a potential for a constant $\Delta$,
$$\begin{aligned}V_{\rm HS}(\Delta)&=\frac{\Delta^2}{4\pi^2K}-\mathrm{Loop}(\Delta^2),\\ \mathrm{Loop}(\Delta^2)&=\frac{\ln(1+\Delta^2)+\Delta^2-\Delta^4\ln\!\big(1+\Delta^{-2}\big)}{8\pi^2},\end{aligned}$$
[C:CS-LOOPS] whose stationary points obey the gap condition $K\cdot16\pi^2\mathcal I(\Delta^2)=1$ [C:CS-HSGC]. The
transformation is exact only for a contact interaction; the zeugon enters through the *projected coupling*
$K=\kappa_{\rm 4f}+\lambda_g\langle\!\langle\bar D\rangle\!\rangle$, the zeugon propagator averaged with the weight
$k^2/(k^2+\Delta^2)$ that a constant pair amplitude gives it in the gap equation [Def]. For a small pair amplitude and
a light zeugon the average tends to $2$, and the constant-gap methods condense when $\kappa_{\rm 4f}>1-2\lambda$
[C:CS-CONSTCRIT]. The zeugon cannot be replaced by a contact term of strength $2g_\zeta^2/M_\zeta^2$, because its mass
comes from the condensate itself and the strength would grow without bound as the pair amplitude shrinks; with that
replacement the gap condition has no root [C:CS-NAIVEHS].

## 4.4 Method 3: Kohn-Sham (KS)

[Def] In the Kohn-Sham method of density-functional theory [8] an interacting system is replaced by a reference system
of non-interacting particles in an effective potential, chosen so that the reference system minimizes the energy
functional of the interacting one. Here the reference system is a gas of free quasi-particles in a constant pairing
potential $\Delta$, and the energy functional is the CJT potential evaluated on its propagator:
$$V_{\rm KS}(\Delta)=-\mathrm{Loop}(\Delta^2)+\frac{\Delta^2\tilde I}{2\pi^2}-\frac{K\Delta^2\tilde I^2}{4\pi^2},$$
[Def] Here $\tilde I=16\pi^2\mathcal I(\Delta^2)$. At a stationary point the KS and HS conditions agree [C:CS-KSHS].

## 4.5 The recursion and the benchmark set A

[Def] The task was to change the potential of the dark spinor until all three methods admit the superfluid. The
recursion started with the zeugon alone, which in the ladder fails in the constant-gap methods and against a dynamical
mass, added the contact term, and stopped at a window of couplings. On the grid
$\kappa_{\rm 4f}\in\{0.8,0.9,0.95\}$, $\lambda\in\{0.10,0.15,0.20,0.25\}$, eleven of twelve points have a superfluid in all
three methods, in both gauges, stable against a dynamical Dirac mass [C:MC-WINDOW]. We use the interior point
$(\kappa_{\rm 4f},\lambda)=(0.9,0.15)$, *set A* [C:MC-WINDOW]. Its contact coupling alone is below the critical value one,
and without the zeugon none of the methods condenses there; the zeugon mediates the pairing [C:CS-MEDIATE].

The results of set A in the Feynman gauge, in units of the cutoff, are [C:CS-SETA]:

| method | pair amplitude | decay constant $F$ | zeugon mass $M_\zeta$ | condensation energy |
|:--|:--|:--|:--|:--|
| CJT | $\Sigma(0)=0.2328$ | $0.04809$ | $0.08276$ | $-5.833\times10^{-5}$ |
| HS | $\Delta=0.1992$ | $0.04813$ | $0.08282$ | $-5.545\times10^{-5}$ |
| KS | $\Delta=0.1869$ | $0.04630$ | $0.07967$ | $-5.661\times10^{-5}$ |

[Def] In the Landau gauge the pair amplitudes are $0.1743$, $0.1506$ and $0.1417$ [C:MC-SETA-L]. The methods differ by up
to a quarter and the gauges by up to a third, which is the only measure here of the error of the truncation
[C:CS-SETA] [C:MC-SETA-L].

![Critical lines in the plane of the contact coupling and the zeugon coupling, Feynman gauge: CJT (solid) and the constant-gap methods HS and KS (dashed); above a line the method finds a superfluid; the benchmark sets are marked.](../figures/condensate/fig_critical_lines.pdf)

## 4.6 Which pair forms, and stability

[Def] Among the pair channels of the two species with O(4) spin up to two (the spin of the Euclidean rotation group,
which replaces the Lorentz group after the rotation to Euclidean momenta), the spin-zero doublet needs the smallest
coupling: in set A its leading eigenvalue is $1.197$, and every other mixed channel has at most $0.327$ [C:CH-COMB].
Channels of higher spin are assumed to bind more weakly [A:AS-JMAX]. Of the scalar and the pseudoscalar pair, the mass
term selects the scalar one, $0^+$ [C:CS-SELS].

[Def] The same attraction could instead bind a dark spinor to its own antiparticle and produce a *dynamical Dirac mass*.
The paired vacuum is stable against it when the largest eigenvalue of the linearized mass equation in the paired vacuum
is below one. In set A it is $0.400$, $0.410$ and $0.426$ for CJT, HS and KS in the Feynman gauge and $0.351$, $0.359$ and
$0.370$ in the Landau gauge [C:MC-STAB]. Starting from eight different points, with and without masses, the CJT
equations always end in a vacuum with only the pair condensate [C:CX-NOCOEX].

[Def] The CJT potential keeps only the pairing part of the interaction. The full two-loop functional of the same
approximation adds the exchange of one zeugon between the normal components of the propagator and the energy of the
zeugon itself; with them set A still pairs in both gauges and is the lowest vacuum, with a condensation energy fifteen
times smaller in the Feynman gauge and twelve per cent larger in the Landau gauge [C:TL-SETA].

# 5. The superfluid: symmetry breaking and its particles

## 5.1 Ground state, gap and quasi-particles

[Def] The *ground state* is the vacuum of lowest energy, here the paired vacuum of set A. A *quasi-particle* is an
excitation of a many-body state that behaves like a particle; in a superfluid of pairs it is a mixture of a particle and
a *hole*, the absence of a particle of the partner species in the filled sea of pairs. For a constant pair amplitude
$\Delta$ every quasi-particle has the mass
$$M=\sqrt{\Delta^2+m_\mho^2},$$
[C:CS-BDGS] so the gap, the least energy of one fermionic excitation at rest, equals $\Delta$ when $m_\mho=0$
[C:CS-BDGS]. The quasi-particles carry an odd number of fermions, which every interaction conserves modulo two; the
lightest of them is therefore stable [Def]. The *excited states* of the superfluid are the quasi-particles above the
gap and the bosons of Section 5.3.

## 5.2 The breaking of the symmetry

[Def] *Spontaneous symmetry breaking* is the situation in which the Lagrangian has a symmetry that its ground state
lacks. When a continuous global symmetry is broken this way, a massless spin-zero particle appears for each broken
generator, the *Goldstone mode* or Nambu-Goldstone boson [9]. When the broken symmetry is a gauge symmetry, the would-be
Goldstone mode becomes the longitudinal state of the gauge boson, which acquires a mass; this is the *Higgs mechanism*
[10,11]. Strictly, a gauge symmetry cannot be broken spontaneously: without a fixed gauge only gauge-invariant
operators have nonzero expectation values (Elitzur's theorem) [12]. A nonzero pair amplitude is a statement in a fixed
gauge, and the paired phase is, strictly, a *Higgs phase*; following common usage we call it a superfluid [Def].

[Def] Write the two pair fields as $\Delta_{\rm LL}=v\,e^{i\theta_{\rm L}}$ and $\Delta_{\rm RR}=v\,e^{i\theta_{\rm R}}$.
The common phase $\theta_+=\tfrac12(\theta_{\rm L}+\theta_{\rm R})$ is even under parity and is absorbed by the zeugon;
the difference $\theta_{\rm ax}=\tfrac12(\theta_{\rm L}-\theta_{\rm R})$ is odd under parity and is shifted only by PQ
[C:MA-AXPAR]. Because the pair carries both the gauged charge and the PQ charge, one condensate breaks both groups at
once [C:SP-ONEBREAK]. The symmetry is broken once, and only once: the same condensate gives the zeugon its mass and
produces the axion [C:SP-ONEBREAK]. What survives is
$$\mathrm{SL}(2,\mathbb C)\ltimes\Big(\big(\mathrm U(1)_{\rm A3}\times\mathrm U(1)_{\rm D3}\big)/\mathbb Z_2\times\mathrm T_4\Big),$$
[C:MA-QUOT] where the quotient by $\mathbb Z_2$ records that the rotations by $\pi$ of A3 and of D3 both act as $-1$ on
every field [C:MA-QUOT]. The unbroken internal group is the two-torus of A3 and D3; A3 is exact only at $m_\mho=0$
[C:MA-BREAK2]. No massless gauge boson remains in the dark sector, because the only gauge boson, the zeugon, is massive
[Def].

**Custodial symmetry.** [Def] A *custodial symmetry* is an unbroken global symmetry that protects a relation between
masses or couplings after a breaking; in the Standard Model it keeps the ratio of the masses of the W and Z bosons close
to its tree-level value. Here the unbroken D3 plays this role for the zeugon: while D3 is unbroken, the parameter
$\rho_\zeta$ that compares the mass of the zeugon with its coupling to the condensate equals one [C:MA-CUST]. We do not use
the phrase "custodial superfluid".

## 5.3 The bosons of the superfluid and their effective Lagrangian

[Def] A *composite scalar* is a spin-zero particle that is a bound state of more elementary fields, here of two dark
spinors. The *effective Lagrangian* of the singlet pair field $\Delta$ is
$$\begin{aligned}\mathcal L_{\rm eff}&=Z_\Delta\,\lvert D_\mu\Delta\rvert^2-V(\lvert\Delta\rvert)-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu},\\ D_\mu\Delta&=(\partial_\mu+ig_\zeta q_\Delta\mathcal Z_\mu)\Delta ,\end{aligned}$$
[C:CS-EFT] with the pair charge $q_\Delta=q_1+q_2=1$. Its field equations are
$Z_\Delta D_\mu D^\mu\Delta+\Delta\,\partial V/\partial\lvert\Delta\rvert^2=0$ and
$\partial_\mu\mathcal Z^{\mu\nu}=ig_\zeta q_\Delta Z_\Delta(\Delta^*D^\nu\Delta-\text{c.c.})$, and in the unitary gauge
the zeugon obeys the Proca equation of a massive vector [C:CS-EFT]. The *decay constant* $F$ of a phase $\phi$ is
defined by its kinetic term $\tfrac12F^2(\partial\phi)^2$; the axion phase and the eaten phase have the same decay
constant [C:CS-FAX]. For a constant pair amplitude it is given by the formula of Pagels and Stokar,
$F^2=4\Delta^2\mathcal I_2(\Delta^2)$ [C:CS-PS].

The particles are:

- **The zeugon**, of spin one, with the Higgs mass $M_\zeta^2=g_\zeta^2q_\Delta^2F^2$, which is $M_\zeta=1.721\,F$ in set
  A [C:CS-EFT] [C:CS-SETA]. It is odd under charge conjugation, which is an exact symmetry, and it is the lightest odd
  state, so it is stable [C:SP-CPARITY] [C:SP-ZSTABLE].
- **The amplitude modes**, the oscillations of the moduli of the pair fields, their sum $s_{\rm amp}$ and their
  difference $s_{\rm rel}$. An *amplitude mode* is the oscillation of the size of an order parameter, as opposed to its
  phase. If the modulus shares the kinetic coefficient of the phases [A:AS-DERIV], both have the mass $2\Delta$ in the HS
  method, exactly at the threshold for breaking a pair [C:CS-HSAMP] [C:SP-LRDEC]. They decay into two axions and into two
  zeugons with widths larger than their masses, so they are broad resonances rather than particles [C:ZR-WIDTHS].
- **The axion**, the pseudo-Goldstone boson of PQ. Its mass comes from the bare mass of the dark spinor: for a constant
  pair amplitude $m_{\rm ax}/m_\mho\to2$ as $m_\mho\to0$ [C:CS-AXMASS], and with the momentum-dependent CJT amplitude of
  set A $m_{\rm ax}=1.959\,m_\mho$ [C:CS-CJTAX]. Its potential $1-\cos2\theta_{\rm ax}$ has one minimum, so the domain-wall
  number is one [C:SP-NDW]. The dark spinors carry no colour, so the axion has no coupling to gluons: it is an axion-like
  particle of the dark sector, not the axion of quantum chromodynamics [C:SP-NOQCD].

![The axion potential as a function of the angle theta = pi/2 - theta_ax, for a constant pair amplitude Delta = 0.2 and a bare mass m = 0.02 in units of the cutoff [C:CS-AXMASS]: the minima are the scalar pair of either sign, the maxima the pseudoscalar pair.](../figures/condensate/fig_axion_potential.pdf)

# 6. Dark matter and dark energy

[Def] *Dark matter* is the non-luminous matter that makes up about 84 per cent of the matter of the universe and
clusters under gravity; its present density is $\Omega h^2=0.120$ in units of the critical density [R:CI-PLANCK] [1].
*Dark energy* is the component with negative pressure that drives the accelerated expansion; the simplest form is a
*cosmological constant*, an energy density of the vacuum that is the same everywhere and at all times. The
*equation of state* of a component is the ratio $w=p/\rho$ of its pressure to its energy density: $w=0$ for cold
matter, $\tfrac13$ for radiation, $-1$ for a cosmological constant. *Vacuum energy* is the energy density of the ground
state of the fields, from their zero-point oscillations and from condensates. An *effective potential* is the energy
density of a constant field configuration once the quantum fluctuations have been integrated out.

## 6.1 The vacuum energy is not the dark energy

[Def] In set A the zero-point energy of the dark sector, counted with a three-momentum cutoff of the same value as the
cutoff of the condensation [A:AS-ZPCUT], is $-3.7995\times10^{-2}\Lambda_{\rm UV}^4$, because the eight fermionic degrees of
freedom outweigh the two bosonic ones, and the condensation adds $-5.833\times10^{-5}\Lambda_{\rm UV}^4$ [C:DD-VAC]. The
total has the opposite sign of the observed dark energy, and for the cutoffs fixed by the dark-matter scenarios its
size is wrong by a factor between $6\times10^{61}$ and $2\times10^{116}$ [C:DD-VAC] [C:DD-LAMRANGE]. A cosmological
constant therefore needs a bare term that cancels the computed vacuum energy [Def].

![The vacuum energy of the dark sector against the cutoff: condensation energy alone and zero-point plus condensation, both negative, compared with the observed, positive dark-energy density.](../figures/dmde/fig_vacuum_energy.pdf)

## 6.2 The axion as dark matter

[Def] In *vacuum misalignment* [13,14,15] the axion field starts, after inflation, at rest at an angle $\psi_i$ away from
the minimum of its potential; it stays frozen while the expansion rate exceeds its mass, then oscillates, and the
oscillations behave as cold matter. With $\psi_i=1$ the axion is all of the dark matter for a decay constant
$F=2.958\times10^{16}$ GeV at the smallest mass that the Lyman-alpha forest allows, $2\times10^{-20}$ eV, falling to
$8.933\times10^{12}$ GeV at $10^{-5}$ eV and $5.024\times10^{11}$ GeV at $1$ eV [C:DD-MISF]. These decay constants are below the
Planck mass on the whole computed range of masses [C:DD-MISF]. This needs the axion to start at rest [A:AS-NOKICK], an
axion mass independent of temperature once the condensate exists [A:AS-TINDEP], a dark sector that was never thermal
above $M/154$ [A:AS-NOTHERM], and no other explicit breaking of PQ above a bound [A:AS-PQQUAL]. The constraint from
isocurvature fluctuations is not computed.

![Decay constant that makes the axion all of the dark matter against the axion mass, for three initial angles; the vertical line is the Lyman-alpha bound and the horizontal line the reduced Planck mass.](../figures/dmde/fig_misalignment.pdf)

## 6.3 Quasi-particles and zeugons as thermal relics

[Def] A *thermal relic* is a particle that was in equilibrium in the hot early universe and whose annihilations stopped
(froze out) when the expansion outran them, leaving a fixed number per unit entropy. The quasi-particles alone cannot
be the dark matter: at every mass where they give the observed density, the stable zeugons left over give
$\Omega_\zeta h^2$ between $6.9$ and $7.1$, more than fifty times too much [C:ZR-FULL]. Together they can: with a dark
sector at the temperature $T_{\rm d}=\xi_hT$ at the hot epoch, quasi-particles and zeugons give $\Omega h^2=0.120$ at
quasi-particle masses from $2.59313\times10^3$ GeV ($\xi_h=1$) to $5.31547\times10^3$ GeV ($\xi_h=0.3$), with zeugons
about 98 per cent of the density [C:ZR-TWOCOMP]. The extra radiation carried by the axion,
$\Delta N_{\rm eff}=0.5012\,\xi_h^4$, requires $\xi_h\le0.8691$ [C:DD-NEFF]. These rates are at tree level in the effective
theory [A:AS-TREE], whose Yukawa couplings are strong, $y^2/4\pi=1.3638$ [C:ZR-COUPL], so higher orders may change them.

![Extra radiation carried by the axion against the temperature ratio of the dark sector at the hot epoch, with the two-standard-deviation Planck bound.](../figures/dmde/fig_delta_neff.pdf)

## 6.4 Dark energy

[Def] An axion whose field still rolls today could act as *quintessence*, a slowly varying dark energy. A solution
needs $(m_{\rm ax}/H_0)(F/M_{\rm Pl})\ge2.027$; with a cutoff below the Planck mass this requires $m_{\rm ax}\ge27.39\,H_0$ for
any constant pair amplitude and $m_{\rm ax}\ge42.15\,H_0$ for set A [C:DD-FMAX]. An axion of that mass has already oscillated
eight or twelve times by today [C:DD-OSC], and every computed solution with $m_{\rm ax}\ge4H_0$ has an equation of state
today above $-0.2252$ [C:DD-QUINT]. A decay constant at or above the Planck mass needs a cutoff above twenty times the
Planck mass [C:DD-PLANCKF]. So none of the candidates is a viable dark energy on the computed range [C:DD-FMAX]
[C:DD-PLANCKF]. Several axions, or a start near the top of the potential, are not computed.

# 7. Gravity

## 7.1 Tetrad, spin connection and Lord's gauge theory

[Def] Gravitational interactions built from spinor degrees of freedom have also been proposed in another form [35].

[Def] In a curved space-time a spinor cannot be attached to the coordinates directly, because spinors transform under
the Lorentz group and not under general changes of coordinates. One attaches at each point a *tetrad* (vierbein)
$E^a{}_\mu(x)$, four vectors that are orthonormal in the metric, $g_{\mu\nu}=\eta_{ab}E^a{}_\mu E^b{}_\nu$; Latin
indices label the four vectors (frame indices) and Greek indices the coordinates. The tetrad can be rotated by a
Lorentz transformation at each point independently. The *connection* that makes derivatives covariant under these
local rotations is the *spin connection* $w_{\mu ab}$, and the covariant derivative of a spinor is
$\nabla_\mu=\partial_\mu+\tfrac14w_{\mu ab}\gamma^{ab}$ with $\gamma^{ab}=\tfrac12[\gamma^a,\gamma^b]$ [Def].

[Def] Lord [16] built general relativity as a gauge theory of the changes of representation of the Dirac matrices: he
kept those that preserve the chiral block form, the unimodular $2\times2$ matrices $S$, let them depend on the point,
and introduced a connection to make the derivative covariant. We reread his paper equation by equation in the symbols of
this paper. The result is that his gauge group and its actions are those of $\mathrm{SL}(2,\mathbb C)$ of Section 2:
- the map $\mathbf g\mapsto M(\mathbf g^*)$ is an isomorphism of the unit bi-quaternions onto his group, his
  $4\times4$ matrix $\mathrm{diag}(S,(S^\dagger)^{-1})$ is the spinor matrix $\mathsf S(\mathbf g)$, and his Lorentz
  matrix is the one of M31 [C:LORD-ASSOC-GRP];
- his Pauli matrices are the matrices of the canonical frame of M31, and his change of them is the turning of the frame
  [C:LORD-ASSOC-SIG];
- his Dirac matrices are those of Section 2.2, his $\gamma^5$ is $-\gamma^{\rm ch}$, and his charge-conjugation matrix
  is ours [C:LORD-ASSOC-CHI];
- the spinor charges of the super-loop change as his lower two-component spinors [C:LORD-ASSOC-SPIN];
- his spinor connection is a field of pure bi-quaternions, that is, a connection of $\mathrm{SL}(2,\mathbb C)$
  [C:LORD-ASSOC-CONN];
- the tangent space at each point of a curved space-time is a copy of M31, by a map that turns the tetrad into a frame
  of M31 [C:LORD-ASSOC-TETRAD].

In his notation the gauge transformation of his connection carries the inhomogeneous term $(\partial_aS)S^{-1}$; the
form printed in his paper, with $S\,\partial_aS^{-1}$, fails the check [C:LORD-S4GAUGE].

## 7.2 The coupling of the dark spinor

[Def] Making $\mathrm{SL}(2,\mathbb C)$ local gives the spin connection, making the translations $\mathrm T_4$ local gives
the tetrad, and of the phases of cg only $\mathrm U(1)_\zeta$ is gauged. Lord's connection $\omega_{abc}$ with coupling
$g$ is the spin connection $w_{abc}=-g\,\omega_{abc}$ [C:GC-DERIV], and the full covariant derivative of the dark spinor
is
$$D_\mu\mho_i=\Big(\partial_\mu+\tfrac14w_{\mu ab}\gamma^{ab}+ig_\zeta q_i\mathcal Z_\mu\Big)\mho_i .$$
[C:GC-DERIV] The generators $\gamma^{ab}$ commute with $\gamma^{\rm ch}$, so the chiral phases commute with
$\mathrm{SL}(2,\mathbb C)$ [C:GC-DERIV]. Under $\mho\to S\mho$ with $w\to SwS^{-1}-(\partial S)S^{-1}$, and under a gauge
transformation of the zeugon, $D(U\mho)=U\,D\mho$, so the action is invariant under local Lorentz transformations and
changes of coordinates [C:GC-COV]. The vector current is conserved, $\nabla_\mu J^\mu=0$ [C:GC-CURRENT].

**The square of the Dirac operator.** [Def]
$$(i\gamma^\mu D_\mu)^2=-g^{\mu\nu}D_\mu D_\nu+\tfrac R4-\tfrac{ig_\zeta q}2\gamma^{\mu\nu}\mathcal Z_{\mu\nu},$$
[C:GC-SQUARE] with $R$ the scalar curvature. The term $R/4$ is the conformal coupling: a massless spinor is conformal, and
with $\mho=a^{-3/2}\chi$ in conformal time its equation in an expanding universe is the flat one [C:GC-FLRWDIRAC].

**Energy-momentum tensor and Einstein's equations.** [Def] The source of gravity is the symmetric tensor
$$\begin{aligned}T_{\mu\nu}=\tfrac i4\big[&\bar\mho\gamma_\mu\nabla_\nu\mho+\bar\mho\gamma_\nu\nabla_\mu\mho\\&-(\nabla_\mu\bar\mho)\gamma_\nu\mho-(\nabla_\nu\bar\mho)\gamma_\mu\mho\big]-g_{\mu\nu}\mathcal L ,\end{aligned}$$
[C:GC-TMUNU] which, for a free field on its mass shell, is conserved and has the trace $m\bar\mho\mho$ [C:GC-TMUNU]. The
pair field contributes $Z_\Delta(\partial_\mu\Delta^*\partial_\nu\Delta+\partial_\nu\Delta^*\partial_\mu\Delta)-g_{\mu\nu}\mathcal L_\Delta$
[C:GC-TMUNU]. Einstein's equations $G_{\mu\nu}=\kappa T_{\mu\nu}$, $\kappa=8\pi G$, take the sum of the tensors of the dark
spinors, the pair field, the zeugon and the torsion term as their source [Def]. In the flat FLRW universe they are
$3H^2=\kappa\rho$ and $2\ddot a/a+H^2=-\kappa p$, and for a static star they give the equations of Tolman, Oppenheimer
and Volkoff [C:GC-EINSTEIN] [17,18].

## 7.3 Torsion

[Def] Lord's connection is an independent field. If it is not required to be the Levi-Civita connection of the metric,
it differs from it by a *contortion*, and space-time has *torsion*; this is the theory of Einstein and Cartan, Sciama
and Kibble [19]. The action is quadratic in the contortion, so the contortion can be eliminated exactly and does not
propagate [C:GC-HD]. What it leaves is a contact interaction of the axial currents [20],
$$\mathcal L_{\rm HD}=+\tfrac{3\kappa}{16}J_5\!\cdot\!J_5,\qquad J_5^a=\sum_j\bar\mho_j\gamma^a\gamma^{\rm ch}\mho_j .$$
[C:GC-HD] Its spin-zero Fierz coefficient has the sign of the contact term of the model, so torsion attracts in the
pair channel [C:GC-FIERZ]. But its strength is a fraction $0.01055\,(\Lambda_{\rm UV}/\bar M_{\rm Pl})^2$ of the contact
coupling of set A, $4.669\times10^{-29}$ at the benchmark of Section 7.4, and gravity alone would reach the critical
coupling only for $\Lambda_{\rm UV}\ge10.26\,\bar M_{\rm Pl}$ [C:GC-STRENGTH]. Gravity therefore cannot drive the pairing;
the contact term with the exchange of the zeugon does [C:GC-STRENGTH].

## 7.4 An expanding universe

[Def] We solve the flat FLRW universe with two temperatures, $T$ for the Standard Model and $T_{\rm d}$ for the dark
sector, each sector conserving its entropy, as a differential-algebraic system in $N=\ln a$, at the benchmark mass
$M=3.2269\times10^4$ GeV of the thermal scenario [C:GC-FLRW]. The second Friedmann equation, which the system does not
impose, holds to $4.3\times10^{-7}$ [C:GC-FLRW]. At freeze-out the dark sector is slightly hotter than the Standard Model,
$T_{\rm d}/T=1.03949$ [C:GC-FLRW]. In a normal gas the torsion energy is at most $1.008\times10^{-34}$ of the total energy
density [C:GC-TORFLRW].

[Def] The expansion also creates massive dark spinors, because their mass breaks conformal invariance [21]. In the
radiation era, with each mode starting in the conformal vacuum at the onset $\eta=0$ [A:AS-GRAVPROD], the occupation of
a mode of momentum $\kappa_k$ in units of $\sqrt{a_1M}$ tends to $\tfrac12-\sqrt{\pi/8}\,\kappa_k$ for small and to
$1/(16\kappa_k^4)$ for large $\kappa_k$, and the number of particles is set by
$C_1=\int\kappa_k^2\lvert\beta_k\rvert^2d\kappa_k=0.1137786$ [C:GC-PROD]. The equations are solved with CVODE and checked
against the exact solution in parabolic cylinder functions [C:GC-PROD]. In a dark sector that was never heated, this
alone would give $\Omega h^2=8.418\times10^{-11}$ at the benchmark mass, and all the dark matter only for
$M=1.4804\times10^8$ GeV [C:GC-RELICGRAV].

![The flat FLRW universe at the benchmark: (a) dark over Standard Model temperature against x = M/T_d, with the freeze-out; (b) the logarithm of the torsion energy over the total energy density.](../figures/coupling/fig_gc_flrw.pdf)

![Omega h^2 of gravitational production alone against the quasi-particle mass, with the observed density and the benchmark mass.](../figures/coupling/fig_gc_relic.pdf)

## 7.5 A static star

[Def] A cold gas of one species of dark spinor, a free degenerate Fermi gas, can form a star held up by the pressure of
the Fermi sea. Integrating the equations of Tolman, Oppenheimer and Volkoff, we find the largest mass
$0.384264\,M_{\rm Pl}^3/M^2$ at a central Fermi momentum $0.8339\,M$, the value of Oppenheimer and Volkoff for free
fermions [C:GC-STAR] [18]. At the benchmark mass this is $1.2\times10^{24}$ g [Def]. Torsion lowers the largest mass by
$d\ln M_{\rm max}/d\epsilon=-0.0241$ per unit $\epsilon=(M/\bar M_{\rm Pl})^2$, a change of $-4.2\times10^{-30}$ at the
benchmark [C:GC-STARTOR].

![(a) Mass against radius of stars of the free degenerate gas of one dark spinor species; (b) the relative change of the mass per unit epsilon caused by torsion.](../figures/coupling/fig_gc_star.pdf)

# 8. Discussion

**What is classical and what is quantum.** [Def] The dark spinor and its condensate are quantum fields; the three
methods of Section 4 are mean-field approximations to their ground state. The metric and the tetrad are classical, and
Einstein's equations are solved with expectation values as their source. Torsion is classical in origin, a contortion
field eliminated from the action, but quantum in its effect, through the expectation value of a four-fermion operator
[C:GC-HF]. Gravitational production is the quantum response of the spinor field to a classical expanding background
[C:GC-PROD]. The quantization of the metric is not attempted here; this is the step that the title points to.

**What is assumed.** [Def] The main assumptions are: no coupling to the Standard Model except gravity [A:AS-NOSM]; a
contact term of the two species only, of attractive sign [A:AS-NOSAME] [A:AS-ATTR]; equal bare masses [A:AS-EQMASS]; the
ladder truncation [A:AS-LADDER]; channels of O(4) spin three or more bind more weakly [A:AS-JMAX]; a common kinetic
coefficient of modulus and phase [A:AS-DERIV]; no explicit breaking of PQ other than the mass [A:AS-PQQUAL]; and, for
each dark-matter scenario and for gravitational production, its cosmological history [A:AS-NOTHERM] [A:AS-DARKT]
[A:AS-GRAVPROD].

**What is not computed.** [Def] Corrections beyond the ladder; the pole mass of the quasi-particle for the
momentum-dependent CJT amplitude; the isocurvature constraint and kinetic misalignment of the axion; rates beyond tree
level in the strongly coupled effective theory; thermal corrections and the temperature of the transition; the anomalous
contraction of the pairs in the torsion energy; pairing in the equation of state of a star; and the quantization of the
metric.

**Relation to other work.** [Def] Composite axions from fermion condensates go back to Kim [22] and were built since from
neutrino condensates and from confining gauge theories [23,24,25,26,27,28]. In those models the condensate joins a fermion
and an antifermion, as in the model of Nambu and Jona-Lasinio [29] and the composite Higgs boson of Bardeen, Hill and
Lindner [30]. Here it joins two fermions of different species, carries a gauge charge, and gives the gauge boson its
mass while it produces the axion.

# Supplemental Material and Data Availability

[Def] See Supplemental Material at [URL will be inserted by publisher] for the full derivations of the model, of the
three pairing methods, of the dark-matter and dark-energy scenarios, of the reading of Lord's paper and of the coupling
to gravity, with every program and its report. The data, programs and figures that support the findings of this
article are openly available in the public repository axion_composite of the author on GitHub
(https://github.com/once-ere/axion_composite).

# Appendix A. Definitions

[Def] Each term is defined in words, with an example where one helps.

- **Amplitude mode**: the oscillation of the size (modulus) of an order parameter, as opposed to its phase; in a
  superconductor it is the Higgs mode of the gap. Here the sum and the difference of the moduli of the left and right pair
  fields, of mass $2\Delta$ (Section 5.3).
- **Bi-quaternion**: a quaternion with complex coefficients (Section 2.1). Example: $\tfrac53\mathbf e_0+\tfrac{4i}3\mathbf e_3$.
- **Bi-octonion**: a pair $\mathbf a+\mathbf b\,\mathbf e_4$ of bi-quaternions with the product of Cayley and Dickson
  (Section 2.3).
- **Change of representation**: a matrix $T$ that maps Dirac matrices to $T\gamma^\mu T^{-1}$, which obey the same
  Clifford relation (Section 2.2).
- **Chirality, left and right chiral**: the eigenvalue $\mp1$ of the chirality matrix $\gamma^{\rm ch}$; the upper two
  components of a Dirac spinor in the chiral basis are left chiral, the lower two right chiral.
- **Clifford algebra**: the algebra generated by matrices $\gamma^\mu$ with $\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}$.
- **Compact group**: a group whose parameters range over a bounded closed set, such as the phases of cg; the Lorentz
  group is not compact.
- **Composite scalar**: a spin-zero particle that is a bound state of more elementary fields; here the pair of two dark
  spinors.
- **Condensate**: a state in which an operator that is not invariant under a symmetry has a nonzero expectation value.
- **Connection**: the field that makes a derivative covariant under a local symmetry, such as the zeugon for
  $\mathrm U(1)_\zeta$ or the spin connection for local Lorentz transformations.
- **Cooper pair**: a bound pair of fermions in a many-body state; here a pair of dark spinors of the two species.
- **Cosmological constant**: an energy density of the vacuum, the same everywhere and at all times, with $w=-1$.
- **Cornwall-Jackiw-Tomboulis (CJT) method**: an effective potential that depends on the full propagator; its
  stationarity condition is the gap equation (Section 4.2).
- **Custodial symmetry**: an unbroken global symmetry that protects a mass relation after a breaking; here D3, which
  keeps $\rho_\zeta=1$. The phrase "custodial superfluid" is not used.
- **Dark energy**: the component of the universe with negative pressure that drives the accelerated expansion.
- **Dark matter**: the non-luminous, clustering matter that makes up most of the matter of the universe.
- **Dark spinor**: the quantized, massive, self-interacting four-component fermion field $\mho$ of this paper, with no
  charge of the Standard Model (Section 3.1).
- **Decay constant**: the coefficient $F$ in the kinetic term $\tfrac12F^2(\partial\phi)^2$ of a phase $\phi$.
- **Dirac spinor**: a column of four complex numbers, a left-handed and a right-handed two-component spinor (Section
  2.2). Example: $(1,0,1,0)^{\mathsf T}$.
- **Effective potential**: the energy density of a constant field configuration after the quantum fluctuations have been
  integrated out.
- **Equation of state**: the ratio $w=p/\rho$; $0$ for cold matter, $\tfrac13$ for radiation, $-1$ for a cosmological
  constant.
- **Fermi-Dirac condensation**: the formation of a condensate of pairs of fermions.
- **Fierz rearrangement**: the identity that rewrites a product of two fermion bilinears as a sum of products of other
  bilinears, with the four fields in another order.
- **Gap**: the least energy needed to create one fermionic excitation at rest; $\Delta$ for a constant pair amplitude at
  $m_\mho=0$.
- **Gauge group**: a group of transformations whose parameters may depend on the point; it requires a gauge field.
- **Gauge-covariant derivative**: $D_\mu=\partial_\mu+igqA_\mu$, which transforms like the field it acts on.
- **Goldstone mode**: the massless spin-zero particle that appears for each generator of a spontaneously broken
  continuous global symmetry; a small explicit breaking makes it light (a pseudo-Goldstone boson), as for the axion.
- **Graviton**: the quantum of the gravitational field, a massless particle of spin two; the metric is not quantized in
  this paper, so gravitons do not appear in its computations.
- **Helicity**: the projection of the spin of a particle on its direction of motion; it agrees with chirality only for
  massless particles.
- **Higgs mechanism**: the absorption of the would-be Goldstone mode of a broken gauge symmetry by the gauge boson, which
  becomes massive.
- **Hubbard-Stratonovich (HS) transformation**: the exact rewriting of a four-fermion interaction with an auxiliary boson
  field (Section 4.3).
- **Isodoublet, isovector (isospin triplet), isodoublet of Dirac spinors**: states on which $\mathrm{SU}(2)$ acts by its
  $2\times2$ matrices, by $3\times3$ rotations, and a pair of Dirac spinors mixed by $\mathrm{SU}(2)$ (Section 2.4).
  Example of the last: $(\psi_a,\psi_b)\mapsto(u_{11}\psi_a+u_{12}\psi_b,\ u_{21}\psi_a+u_{22}\psi_b)$ for $u\in\mathrm{SU}(2)$, with
  the Lorentz group acting on each member by $\mathsf S(\mathbf g)$. The two dark spinor species do not form an isodoublet,
  because their zeugon charges differ [Def].
- **Kohn-Sham (KS) method**: the replacement of an interacting system by non-interacting quasi-particles in an effective
  potential that minimizes the energy functional (Section 4.4).
- **Lorentz super-loop**: the bi-octonions of complex norm one, a Moufang loop that contains $\mathrm{SL}(2,\mathbb C)$
  (Section 2.3).
- **M31**: the flat space-time of one time and three space dimensions, realized as the Hermitian bi-quaternions.
- **Mean field**: the average of the interaction of a particle with all the others, fixed self-consistently.
- **Moufang loop**: a loop in which the three Moufang identities hold (Section 2.3).
- **Order parameter**: the expectation value that equals 0 in the symmetric phase and differs from 0 in the broken one; here
  the pair amplitude.
- **Quasi-particle**: an excitation of a many-body state that behaves like a particle; here a mixture of a dark spinor
  and a hole, of mass $\sqrt{\Delta^2+m_\mho^2}$.
- **Singlet; spin-zero (S = 0) pair**: a state with one component, unchanged by rotations; a pair whose spins combine to
  zero, $\Delta_S$ of Worked example 7.
- **Spin connection**: the connection of local Lorentz transformations, $w_{\mu ab}$ (Section 7.1).
- **Spinor charge**: an element $\mathbf b\,\mathbf e_4$ of the bi-octonions; the eight spinor charges are the real basis
  $\mathbf e_p\mathbf e_4$, $i\mathbf e_p\mathbf e_4$ (Section 2.4).
- **Spontaneous symmetry breaking**: a ground state with less symmetry than the Lagrangian.
- **Super-loop**: a loop that contains a group and directions outside it; here the Lorentz super-loop.
- **Superfluid**: a condensate that flows without friction; here, strictly, a Higgs phase.
- **Tetrad (vierbein)**: four orthonormal vectors $E^a{}_\mu$ at each point of space-time (Section 7.1).
- **Torsion, contortion**: the antisymmetric part of a connection that is not the Levi-Civita connection, and the
  difference of the two connections (Section 7.3).
- **Vacuum energy**: the energy density of the ground state of the fields.
- **Weyl isodoublet**: the matrix $\psi'(\mathbf b)$ of a spinor charge, whose two columns are two-component spinors
  mixed by isospin (Worked example 6).
- **Zeugon**: the gauge boson of $\mathrm U(1)_\zeta$, massive in the superfluid.

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $\mho_i$, $i=1,2$ | the two species of dark spinor |
| $\mho_{i\rm L}$, $\mho_{i\rm R}$ | their left and right chiral parts |
| $\mathbf e_0,\dots,\mathbf e_3$; $\mathbf e_4$ | units of the bi-quaternions; the new unit of the bi-octonions |
| $\bar{\mathbf b}$, $\mathbf b^*$, $\mathbf b^\dagger$ | conjugate, complex conjugate, Hermitian conjugate of a bi-quaternion |
| $N(\mathbf b)$ | complex norm, sum of the squares of the coefficients |
| $M(\mathbf b)$ | the $2\times2$ matrix of a bi-quaternion |
| $\mathbf g$; $\mathbf v$ | a unit bi-quaternion; a unit real quaternion (isospin) |
| $\mathsf S(\mathbf g)$ | the spinor matrix $\mathrm{diag}(M(\mathbf g^*),M(\mathbf g))$ |
| $\varphi_{\mathbf g}$ | the action of $\mathbf g$ on the super-loop |
| $\psi'(\mathbf b)$; $\mathsf E$ | Weyl isodoublet of a spinor charge; $\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ |
| $\gamma^\mu$, $\gamma^{\rm ch}$, $\gamma^{ab}$ | Dirac matrices, chirality matrix, Lorentz generators |
| $C$, $\mathsf{Sing}$ | charge-conjugation matrix, pair matrix $C\gamma^{\rm ch}$ |
| $\Delta_S$, $\Delta_P$, $\Delta_{\rm LL}$, $\Delta_{\rm RR}$ | scalar, pseudoscalar, left and right pair operators |
| $\mathcal Z_\mu$, $g_\zeta$, $q_i$, $\alpha_\zeta$ | zeugon, its coupling, the charges $2$ and $-1$, $g_\zeta^2/4\pi$ |
| $G_{\rm 4f}$, $\kappa_{\rm 4f}$, $\lambda$ | contact coupling and its dimensionless forms |
| $\Lambda_{\rm UV}$ | momentum cutoff of the dark sector |
| $\Sigma(p)$, $\Delta$ | pair amplitude (CJT); constant pair amplitude (HS, KS) |
| $K$ | projected coupling of the zeugon |
| $F$, $M_\zeta$, $M$ | decay constant, zeugon mass, quasi-particle mass |
| $m_\mho$, $m_{\rm ax}$ | bare mass of the dark spinor, axion mass |
| $\theta_+$, $\theta_{\rm ax}$ | eaten phase, axion phase |
| cg, ncg, XXX, $\mathrm T_4$ | torus of chiral phases, Poincare group, $\mathrm{cg}\times\mathrm T_4$, translations |
| $E^a{}_\mu$, $w_{\mu ab}$ | tetrad, spin connection |
| $\kappa$, $\bar M_{\rm Pl}$ | $8\pi G$, reduced Planck mass |
| $J_5^a$, $\mathcal L_{\rm HD}$ | axial current, contact term of torsion |
| $T_{\rm d}$, $\xi_h$ | dark temperature, its ratio to the Standard Model temperature at the hot epoch |
| $\kappa_k$, $\beta_k$, $C_1$ | mode momentum of gravitational production, Bogoliubov coefficient, $\int\kappa_k^2\lvert\beta_k\rvert^2d\kappa_k$ |
| $\epsilon$ | $(M/\bar M_{\rm Pl})^2$ |

# References

1. Planck Collaboration, N. Aghanim et al., Planck 2018 results. VI. Cosmological parameters, Astron. Astrophys. 641, A6 (2020).
2. S. Navas et al. (Particle Data Group), Review of Particle Physics, Phys. Rev. D 110, 030001 (2024).
3. R. Moufang, Zur Struktur von Alternativkörpern, Math. Ann. 110, 416 (1935).
4. R. D. Peccei and H. R. Quinn, CP conservation in the presence of pseudoparticles, Phys. Rev. Lett. 38, 1440 (1977).
5. J. M. Cornwall, R. Jackiw and E. Tomboulis, Effective action for composite operators, Phys. Rev. D 10, 2428 (1974).
6. J. Hubbard, Calculation of partition functions, Phys. Rev. Lett. 3, 77 (1959).
7. R. L. Stratonovich, On a method of calculating quantum distribution functions, Sov. Phys. Dokl. 2, 416 (1957).
8. W. Kohn and L. J. Sham, Self-consistent equations including exchange and correlation effects, Phys. Rev. 140, A1133 (1965).
9. J. Goldstone, Field theories with superconductor solutions, Nuovo Cimento 19, 154 (1961).
10. P. W. Higgs, Broken symmetries and the masses of gauge bosons, Phys. Rev. Lett. 13, 508 (1964).
11. F. Englert and R. Brout, Broken symmetry and the mass of gauge vector mesons, Phys. Rev. Lett. 13, 321 (1964).
12. S. Elitzur, Impossibility of spontaneously breaking local symmetries, Phys. Rev. D 12, 3978 (1975).
13. J. Preskill, M. B. Wise and F. Wilczek, Cosmology of the invisible axion, Phys. Lett. B 120, 127 (1983).
14. L. F. Abbott and P. Sikivie, A cosmological bound on the invisible axion, Phys. Lett. B 120, 133 (1983).
15. M. Dine and W. Fischler, The not-so-harmless axion, Phys. Lett. B 120, 137 (1983).
16. E. A. Lord, General relativity from gauge invariance, Proc. Camb. Phil. Soc. 69, 423 (1971).
17. R. C. Tolman, Static solutions of Einstein's field equations for spheres of fluid, Phys. Rev. 55, 364 (1939).
18. J. R. Oppenheimer and G. M. Volkoff, On massive neutron cores, Phys. Rev. 55, 374 (1939).
19. T. W. B. Kibble, Lorentz invariance and the gravitational field, J. Math. Phys. 2, 212 (1961); D. W. Sciama, The physical structure of general relativity, Rev. Mod. Phys. 36, 463 (1964); F. W. Hehl, P. von der Heyde, G. D. Kerlick and J. M. Nester, General relativity with spin and torsion, Rev. Mod. Phys. 48, 393 (1976).
20. F. W. Hehl and B. K. Datta, Nonlinear spinor equation and asymmetric connection in general relativity, J. Math. Phys. 12, 1334 (1971).
21. L. Parker, Quantized fields and particle creation in expanding universes. I, Phys. Rev. 183, 1057 (1969).
22. J. E. Kim, Composite invisible axion, Phys. Rev. D 31, 1733 (1985).
23. S.-S. Xue, Spontaneous Peccei-Quinn symmetry breaking renders sterile neutrino, axion and chi boson to be candidates for dark matter particles, Nucl. Phys. B 980, 115817 (2022).
24. G. Barenboim and C. Quigg, Neutrino observatories can characterize cosmic sources and neutrino properties, Phys. Rev. D 67, 073024 (2003).
25. S. Antusch, J. Kersten, M. Lindner and M. Ratz, Dynamical electroweak symmetry breaking by a neutrino condensate, Nucl. Phys. B 658, 203 (2003).
26. S. Chakraborty, T. H. Jung and T. Okui, Composite neutrinos and the QCD axion, Phys. Rev. D 105, 015024 (2022).
27. P. Cox, T. Gherghetta and M. D. Nguyen, Light sterile neutrinos and a high-quality axion from a holographic Peccei-Quinn mechanism, Phys. Rev. D 105, 055011 (2022).
28. P. Cox, T. Gherghetta and A. Paul, A common origin for the QCD axion and sterile neutrinos from SU(5) strong dynamics, J. High Energy Phys. 12 (2023) 180.
29. Y. Nambu and G. Jona-Lasinio, Dynamical model of elementary particles based on an analogy with superconductivity. I, Phys. Rev. 122, 345 (1961).
30. W. A. Bardeen, C. T. Hill and M. Lindner, Minimal dynamical symmetry breaking of the standard model, Phys. Rev. D 41, 1647 (1990).
31. P. L. Nash, Identities satisfied by the generators of the Dirac algebra, J. Math. Phys. 25, 204 (1984).
32. P. L. Nash, A new spin 1/2 wave equation, J. Math. Phys. 26, 1363 (1985).
33. P. L. Nash, On the exceptional equivalence of complex Dirac spinors and complex space-time vectors, J. Math. Phys. 27, 1185 (1986).
34. P. L. Nash, On the structure of the split octonion algebra, Nuovo Cimento B 105, 31 (1990).
35. P. L. Nash, Second gravity, J. Math. Phys. 51, 042501 (2010).
