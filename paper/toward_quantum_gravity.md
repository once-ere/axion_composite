---
title: "Toward Quantum Gravity"
subtitle: "A self-interacting dark spinor, its spin-zero superfluid, a composite axion, and their coupling to gravity"
date: "2026-12-09"
---

# Abstract

[Def] We study a self-interacting, quantized four-component fermion field, the dark spinor, which carries no charge of
the Standard Model of particle physics and interacts with ordinary matter only through gravity. Its left- and
right-handed parts carry the charges 2 and 1 of a new abelian gauge interaction, whose spin-one boson we call the zeugon,
and it has a contact interaction of its vector current with itself. The contact interaction binds pairs of spin zero of
each chirality; the zeugon repels them and is given its mass by them. We derive the pairing with three methods, the
effective action for composite operators of Cornwall, Jackiw and Tomboulis, the Hubbard-Stratonovich transformation and
the Kohn-Sham method, and find in all three, and in two gauges, a superfluid ground state in which both pairs condense
and the particle-antiparticle pair does not. The two condensates break the gauge symmetry and the number of dark fermions
together; one of their phases becomes the longitudinal zeugon, and the other is a light composite pseudoscalar, an axion
whose mass comes from a six-fermion term. We give the effective Lagrangians of the three methods, their Mexican-hat
potentials, the expansion about the vacuum, the masses and the unbroken group. The axion can be all of the dark matter
by vacuum misalignment, which fixes the cutoff of the dark sector between $10^{13}$ and $2\times10^{18}$ GeV, below the Planck
mass, at the price of a very weak six-fermion term [C:OF-DMDE]; nothing in the model is a viable dark energy without fine tuning. We
then couple the dark spinor to gravity through Lord's gauge theory, whose group of local changes of representation of the
Dirac matrices we prove to be the Lorentz spin group of the model. Torsion strengthens the pairing by a fraction below
half a per cent [C:OF-TORS]. Every algebraic statement and every numerical result is checked in two programming languages, and the
figures are made by programs of the public repository.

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
2. the model: one dark spinor field, its chiral charges, the symmetry group, the Lagrangian and the
   self-interaction potential (Section 3);
3. the pairing, derived with three methods, and the ground state, the excited states and the gap (Section 4);
4. the breaking of the symmetry, the particles of the superfluid, among them the composite axion, and their
   effective Lagrangian (Section 5);
5. the dark matter and the dark energy (Section 6);
6. gravity: Lord's gauge theory, the coupling of the dark spinor to it, torsion, an expanding universe and a static
   star (Section 7);
7. a discussion of what is computed, what is assumed, and what is classical and what is quantum (Section 8).

**How the statements are checked.** [Def] Every algebraic identity and every numerical result of Sections 3 to 6 has been
checked by two programs, one in Python and one in the Wolfram Language, which compute the same checks independently, and
those of Section 6 also by a third in Rust;
those of Section 7 by programs in Rust, Python and the Wolfram Language. Differential equations are integrated with
adaptive methods with error control: an embedded Dormand-Prince method and the methods of NDSolve for Sections 4 to 6, and
the implicit, variable-order methods of the SUNDIALS library (CVODE, IDA) for Section 7. The programs, their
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
$\{\mho_n(t,\mathbf x),\mho_{n'}^\dagger(t,\mathbf y)\}=\delta_{nn'}\delta^3(\mathbf x-\mathbf y)$. It carries no electric charge,
no weak isospin or hypercharge, no colour and no lepton or quark number, and it is unrelated to the neutrinos: no term of
the model contains a field of the Standard Model, and the dark spinor meets ordinary matter only through gravity
[A:AS-NOSM]. The charges that it does carry belong to the new interaction defined below, and have nothing to do with
electric or magnetic charge.

[Def] In the chiral basis the chirality matrix is $\gamma^{\rm ch}=i\gamma^0\gamma^1\gamma^2\gamma^3=\mathrm{diag}(-1,-1,1,1)$.
The upper two components form the left-handed part $\mho_{\rm L}$ ($\gamma^{\rm ch}=-1$) and the lower two the
right-handed part $\mho_{\rm R}$; for example $\mho=(a,b,c,d)^{\mathsf T}$ has $\mho_{\rm L}=(a,b)$ and $\mho_{\rm R}=(c,d)$. The
Dirac adjoint is $\bar\mho=\mho^\dagger\gamma^0$ and $J^\mu=\bar\mho\gamma^\mu\mho$ is the vector current.

## 3.2 The symmetry group

[Def] A *gauge group* is a group of transformations whose parameters may depend on the point of space-time; keeping
the Lagrangian invariant then requires a *gauge field*, which enters through the *gauge-covariant derivative*
$D_\mu=\partial_\mu+ig\,q\,A_\mu$ of a field of charge $q$. A *compact group* is one whose parameters range over a
bounded closed set, such as the angle of a phase; the Lorentz group, whose boosts have unbounded rapidities, is not
compact.

[Def] Without a mass term the two chiral parts can be rotated by independent phases, $\mho_{\rm L}\to e^{-i\alpha_{\rm L}}\mho_{\rm L}$
and $\mho_{\rm R}\to e^{-i\alpha_{\rm R}}\mho_{\rm R}$: the torus $\mathrm{cg}=\mathrm U(1)_{\rm L}\times\mathrm U(1)_{\rm R}$. We
gauge the combination with the charges $q_{\rm L}=2$, $q_{\rm R}=1$, the group $\mathrm U(1)_\zeta$, whose gauge boson is the
*zeugon* $\mathcal Z_\mu$ (from the Greek for "yoke"). The *dark-fermion number* $\mathrm U(1)_{\rm V}$, with charge 1 on both
parts, is global; it plays the role of the Peccei-Quinn symmetry [4]. The map
$(\alpha,\beta)\mapsto(2\alpha+\beta,\alpha+\beta)$ from $\mathrm U(1)_\zeta\times\mathrm U(1)_{\rm V}$ to cg has determinant one, so the
two groups together are exactly cg [C:OF-ISO]. Because the charges differ on the two chiralities, $\mathrm U(1)_\zeta$ has the
anomalies $\mathrm{Tr}\,Q^3=7$ and $\mathrm{Tr}\,Q=1$, summed over the left-handed Weyl fields $\mho_{\rm L}$ and $(\mho_{\rm R})^c$
[C:OF-ANOM], where $Q$ is the zeugon charge of each Weyl field (2 for $\mho_{\rm L}$, $-1$ for $(\mho_{\rm R})^c$). An
abelian gauge theory with an anomaly and a massive gauge boson is a consistent effective theory below a cutoff of order
$64\pi^3M_\zeta/(g_\zeta^3\lvert\mathrm{Tr}\,Q^3\rvert)$, with $g_\zeta$ the gauge coupling (Section 3.3) and $M_\zeta$ the mass that the
zeugon acquires in the superfluid (Section 5) [R:LIT-PRESKILL1991] [36]; Section 5 shows that this bound lies
far above the cutoff of the model.

[Def] Without the six-field term of Section 3.3 the full symmetry group is
$$\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes\mathrm{XXX},\qquad \mathrm{XXX}=\mathrm{cg}\times\mathrm T_4 ,$$
[Def] where ncg is the Poincare group $\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4$, $\mathrm T_4$ is the group of translations of M31,
and $\ltimes$ marks a semidirect product, in which the group on the side of the open bracket acts on the normal subgroup on
the other side; here the internal phases commute with the Poincare group, so the products are direct. The element
$(\alpha_{\rm L},\alpha_{\rm R})=(\pi,\pi)$ of cg, the fermion parity $(-1)^F$, is also the element $-1$ of $\mathrm{SL}(2,\mathbb C)$, so the
group that acts faithfully is the quotient by this common $\mathbb Z_2$ [Def]. The six-field term changes by the phase
$e^{i(4\alpha_{\rm R}-2\alpha_{\rm L})}$; in the coordinates of $\mathrm U(1)_\zeta\times\mathrm U(1)_{\rm V}$ above this is $e^{2i\beta}$, so the
term keeps $\mathrm U(1)_\zeta$ and breaks $\mathrm U(1)_{\rm V}$ explicitly to its subgroup $\beta\in\{0,\pi\}$, the fermion parity
[Def]. This small explicit breaking gives the axion its mass (Section 5.3).

## 3.3 The Lagrangian and the self-interaction potential

[Def] The Lagrangian density is
$$\begin{aligned}\mathcal L&=\bar\mho\,i\gamma^\mu D_\mu\mho-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}-V_{\rm ds},\\
V_{\rm ds}&=-G_V\,J_\mu J^\mu-G_6\big(D_{\rm L}(D_{\rm R}^\dagger)^2+\text{h.c.}\big),\end{aligned}$$
[A:AF-VDS] with the pair fields $D_{\rm L}$, $D_{\rm R}$ of Section 3.4, the gauge coupling $g_\zeta$, $D_\mu=\partial_\mu+ig_\zeta\mathcal Q\mathcal Z_\mu$, $\mathcal Q=\mathrm{diag}(2,2,1,1)$,
$\mathcal Z_{\mu\nu}=\partial_\mu\mathcal Z_\nu-\partial_\nu\mathcal Z_\mu$ and $\alpha_\zeta=g_\zeta^2/4\pi$. Every mass term of the dark spinor
carries zeugon charge, so the gauge symmetry excludes it; the smallest gauge-invariant term that changes the
dark-fermion number has six fields, the term of $G_6$ [C:OF-NUMVIOL]. The *self-interaction potential* $V_{\rm ds}$ is
therefore a quartic contact term of the vector currents and this six-field term; its signs, $G_V>0$, and the reality of
$G_6$ are assumptions [A:AF-ATTR] [A:AF-CP]. The model is used below a momentum cutoff $\Lambda_{\rm UV}$, and the couplings
are measured by $\kappa=G_V\Lambda_{\rm UV}^2/(2\pi^2)$, $\lambda=2\alpha_\zeta/\pi$ and $g6=G_6\Lambda_{\rm UV}^5$ [Def].

## 3.4 Pairs of spin zero

[Def] A *Cooper pair* is a bound pair of fermions in a many-body state, named after the pairs of electrons that carry
the current in a superconductor. With $\mathsf E=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ the three Lorentz-scalar pair fields of one
Dirac field are
$$D_{\rm L}=\mho_{\rm L}^{\mathsf T}\mathsf E\mho_{\rm L},\qquad D_{\rm R}=\mho_{\rm R}^{\mathsf T}\mathsf E\mho_{\rm R},\qquad \Phi=\mho_{\rm R}^\dagger\mho_{\rm L},$$
[Def] with zeugon charges 4, 2 and 1 [C:OF-CHARGES]. $D_{\rm L}$ and $D_{\rm R}$ join two fermions (Cooper pairs);
$\Phi$ joins a fermion and an antifermion, and its condensate would be a Dirac mass.

**Worked example 7 (the Cooper pairs in components).** [Def] With $\mho_{\rm L}=(\mho_1,\mho_2)$,
$D_{\rm L}=\mho_1\mho_2-\mho_2\mho_1=2\mho_1\mho_2$, which is not zero because the components anticommute; likewise
$D_{\rm R}=2\mho_3\mho_4$. Each is antisymmetric in the two spin states, which makes the pair a singlet of spin.

**Fierz rearrangement.** [Def] A *Fierz rearrangement* rewrites a product of two bilinears of fermion fields as a sum of
products of other bilinears, with the fields in another order. Computed exactly in the algebra of the anticommuting
components,
$$J_\mu J^\mu=2D_{\rm L}^\dagger D_{\rm L}+2D_{\rm R}^\dagger D_{\rm R}-4\,\Phi^\dagger\Phi$$
[C:OF-J5] exactly. In the Lagrangian a positive coefficient attracts, so the contact term attracts
each Cooper pair with strength $G_D=2G_V$ and repels $\Phi$ [C:OF-J5]. One zeugon exchanged within a pair multiplies the
interaction by $+q_{\rm L}q_{\rm R}=2$ in the channel $\Phi$ and by $-q_{\rm L}^2=-4$ and $-q_{\rm R}^2=-1$ in the Cooper channels: the
zeugon attracts $\Phi$ and repels the Cooper pairs [C:OF-EXCH]. The axial-axial product, which torsion produces
(Section 7.3), attracts all three channels; with it in place of $J\!\cdot\!J$ the vacuum condenses $\Phi$ and has no axion
[C:OF-J5].

# 4. Pairing: three methods

## 4.1 The common setting

[Def] A *condensate* is a state in which an operator that changes the number of particles, or that is not invariant
under a symmetry, has a nonzero expectation value. *Fermi-Dirac condensation*, in this paper, is the formation of a
condensate of pairs of fermions: fermions cannot occupy one state together, but their pairs, which are bosons, can. A
*superfluid* is a condensate that flows without friction, like liquid helium below about two kelvin. The *order
parameter* is the expectation value that is nonzero only in the condensed phase, here the gaps. A *mean-field* method
replaces the interaction of each particle with all the others by its interaction with their average.

[Def] We compute in *Euclidean* momenta, after the rotation $k^0=ik_4$, with loop integrals cut off at
$k^2\le\Lambda_{\rm UV}^2$; $\Lambda_{\rm UV}=1$ is the unit of every number in Sections 4 and 5. With $\langle\Phi\rangle=0$ the Weyl
fields $\mho_{\rm L}$ and $(\mho_{\rm R})^c$ do not mix, and the condensates $\langle D_{\rm L}\rangle$, $\langle D_{\rm R}\rangle$ give each a
*Majorana mass*, a mass term that joins a Weyl field with itself: the *gaps* $\Delta_{\rm L}$, $\Delta_{\rm R}$, or $\Sigma_{\rm L}(k)$,
$\Sigma_{\rm R}(k)$ when they depend on momentum. The *gap* of the superfluid is the least energy needed to make one
fermionic excitation at rest.

[Def] All three methods use the *ladder* (rainbow) truncation: the self-energy is the one-loop diagram with the full
propagator and the bare interaction [A:AS-LADDER]. A conclusion is drawn only when it holds both in the *Feynman gauge*
and in the *Landau gauge* of the zeugon propagator [A:AS-LADDER]; in the gap equation of a scalar self-energy the Dirac
traces give $4$ and $3$, so we write $\lambda_g=\lambda$ in the Feynman gauge and $\lambda_g=\tfrac34\lambda$ in the Landau gauge [Def].
The channel kernels are
$$\begin{gathered}K_\Phi=-\kappa+\lambda_g\bar D,\\ K_{\rm L}=\kappa-2\lambda_g\bar D,\qquad K_{\rm R}=\kappa-\tfrac12\lambda_g\bar D ,\end{gathered}$$
[Def] with the angle-averaged zeugon propagator $\bar D(p,k)=2/(\omega+\sqrt{\omega^2-4p^2k^2})$, $\omega=p^2+k^2+M_\zeta^2$.
The loop integrals are $\tilde I(m^2)=1-m^2\ln(1+m^{-2})$ and $\tilde I_2(m^2)=\ln(1+m^{-2})-1/(1+m^2)$, $16\pi^2$ times the
Euclidean integrals of $(k^2+m^2)^{-1}$ and $(k^2+m^2)^{-2}$ [Def].

## 4.2 Method 1: the effective action for composite operators (CJT)

[Def] The method of Cornwall, Jackiw and Tomboulis [5] treats the full propagator of the fermions as the variable of an
effective potential; its stationary points are the gap equations and its value there is the energy of the vacuum
[R:LIT-CJT]. With the real symmetric matrix $\mathcal M(k)$ of the two Majorana gaps and the Dirac self-energy $M(k)$,
and $s=\mathcal M(k^2+\mathcal M^2)^{-1}$, the gap equations of the three channels are
$$\Sigma_X(p)=\int_0^1dk^2\,k^2\,K_X(p,k)\,s_X(k),\qquad X={\rm L},{\rm R},\Phi ,$$
[Def] solved on 64 points in $\ln k^2$, together with the zeugon mass; at that mass, solutions from seven starting points
end in the same vacuum, the one of lowest energy [C:OF-SF]. For one Cooper channel with a massless zeugon a gap appears above
$\kappa_{c,{\rm L}}=\tfrac14(1+\sqrt{1+8\lambda_g})^2$ and $\kappa_{c,{\rm R}}=\tfrac14(1+\sqrt{1+2\lambda_g})^2$; at $\lambda=0.05$ in the
Feynman gauge these are $1.1916$ and $1.0494$ [C:OF-SF]. The zeugon raises the critical coupling above the value one of the
contact term alone.

## 4.3 Method 2: the Hubbard-Stratonovich transformation (HS)

[Def] The Hubbard-Stratonovich transformation [6,7] introduces an auxiliary boson field $\phi$ for each attractive pair
channel: the Gaussian integral over $\phi$ of $\exp\{i\int[-\lvert\phi\rvert^2/G+\phi^*D+D^\dagger\phi]\}$ equals, up to a constant,
$\exp\{i\int G\,D^\dagger D\}$, as completing the square shows. The repulsive channel $\Phi$ has none. For constant gaps
the potential is
$$\begin{aligned}V_{\rm HS}&=\sum_{X={\rm L},{\rm R}}\tfrac12\Big[\frac{\Delta_X^2}{4\pi^2K_X}-\mathrm{Loop}(\Delta_X^2)\Big],\\
\mathrm{Loop}(m^2)&=\frac{\ln(1+m^2)+m^2-m^4\ln(1+m^{-2})}{8\pi^2},\end{aligned}$$
[Def] half the Dirac expression because each gapped Weyl field is one Majorana fermion; its minimum obeys
$K_X\tilde I(\Delta_X^2)=1$. The zeugon enters through the projected coupling $K_X=\kappa+f_X\lambda_g\langle\!\langle\bar D\rangle\!\rangle$,
$f_{\rm L}=-2$, $f_{\rm R}=-\tfrac12$, the propagator averaged with the weight $k^2/(k^2+\Delta^2)$ that a constant gap gives it
[Def]. The average tends to $2$ for small gaps and a light zeugon, so the constant-gap critical lines are $1+4\lambda_g$ and
$1+\lambda_g$ [C:OF-SF].

## 4.4 Method 3: Kohn-Sham (KS)

[Def] In the Kohn-Sham method of density-functional theory [8] an interacting system is replaced by a reference system
of non-interacting particles in an effective potential, chosen so that the reference system minimizes the energy
functional of the interacting one. Here the reference system is two free Majorana fermions with constant masses, and the
functional is the CJT potential on their propagators:
$$\begin{aligned}V_{\rm KS}=\sum_{X={\rm L},{\rm R}}\tfrac12\Big[&-\mathrm{Loop}(\Delta_X^2)+\frac{\Delta_X^2\tilde I}{2\pi^2}\\&-\frac{K_X\Delta_X^2\tilde I^2}{4\pi^2}\Big],\end{aligned}$$
[Def] with $\tilde I=\tilde I(\Delta_X^2)$. At fixed $K_X$ it is stationary where HS is; its second stationary point, at
$\Delta_*=0.74187$, is a maximum for every coupling used here [C:OF-SF].

## 4.5 The recursion and the benchmark set C

[Def] The potential of Section 3.3 was found by asking which contact term lets all three methods admit the superfluid. The
steps were:
independent contact couplings of $\Phi$ and of the Cooper pairs, which with the zeugon give either the $\Phi$ phase or the
Cooper phase but not both [C:OF-PHASES] [C:OF-CJT]; the axial-axial term of torsion, which gives the $\Phi$ phase and no axion
[C:OF-J5]; and the vector-vector term $J\!\cdot\!J$, which gives the Cooper phase [C:OF-J5]. On the grid
$\kappa\in\{1.1,1.2,1.3,1.4\}$, $\lambda\in\{0.02,0.05,0.1\}$ the constant-gap methods, in both gauges and with the
self-consistent zeugon mass, find both gaps at eight points; at the other four the repulsion of the zeugon keeps
$\Delta_{\rm L}$ at zero [C:OF-SFWIN]. We use $(\kappa,\lambda)=(1.3,0.05)$, *set C*, at which all three methods, CJT included,
admit the superfluid in both gauges [C:OF-SF].

The results of set C, with the zeugon mass solved together with the gaps, in units of the cutoff, are [C:OF-SF]:

| method, gauge | $\Delta_{\rm L}$ | $\Delta_{\rm R}$ | $M_\zeta$ | $f_a$ | condensation energy |
|:--|:--|:--|:--|:--|:--|
| CJT, Feynman | $0.1809$ | $0.2778$ | $0.1577$ | $0.01762$ | $-1.134\times10^{-4}$ |
| HS, Feynman | $0.1967$ | $0.2829$ | $0.1572$ | $0.01759$ | $-1.128\times10^{-4}$ |
| KS, Feynman | $0.2063$ | $0.2852$ | $0.1607$ | $0.01778$ | $-1.133\times10^{-4}$ |
| CJT, Landau | $0.2168$ | $0.2855$ | $0.1688$ | $0.01816$ | $-1.371\times10^{-4}$ |

[C:OF-SF] For CJT the gaps are $\Sigma_X$ at the smallest momentum. The HS and KS rows of the Landau gauge lie within 10 per
cent of the CJT row [C:OF-SF]. The methods differ by up to 14 per cent and the gauges by up to 20 per cent in the gaps, the
only measure here of the error of the truncation [C:OF-SF].

![Critical lines of the two Cooper channels, Feynman gauge: CJT (solid) and constant gap (dashed), channel L (black) and R (grey); both gaps form above the black lines; set C is marked.](../figures/onefield/fig_critical_lines.pdf)

## 4.6 Which pair forms, and stability

[Def] The same interactions could instead condense $\Phi$, a dynamical Dirac mass. In the CJT method at set C the gap
equations of all three channels, solved from seven starting points including large $\Phi$, end in a vacuum with $M=0$ in
both gauges [C:OF-SF]; in the constant-gap methods the projected coupling of $\Phi$ is negative [Def]. The superfluid is
stable against a Dirac mass within the ladder [C:OF-SF].

![The CJT gaps of set C, Feynman gauge, at the self-consistent zeugon mass.](../figures/onefield/fig_cjt_gaps.pdf)

# 5. The superfluid: symmetry breaking and its particles

## 5.1 Ground state, gap and quasi-particles

[Def] The *ground state* is the vacuum of lowest energy, here the vacuum of set C with both Cooper condensates. A
*quasi-particle* is an excitation of a many-body state that behaves like a particle. Here the quasi-particles are two
Majorana fermions of masses $\Delta_{\rm L}$ and $\Delta_{\rm R}$, and the gap of the superfluid is the smaller, $\Delta_{\rm L}$ [C:OF-SF];
the pole mass of the CJT propagator is not computed. The *excited states* are the quasi-particles above the gap and the
bosons of Section 5.3.

## 5.2 The breaking of the symmetry

[Def] *Spontaneous symmetry breaking* is the situation in which the Lagrangian has a symmetry that its ground state lacks.
When a continuous global symmetry is broken this way, a massless spin-zero particle appears for each broken generator, the
*Goldstone mode* [9]. When the broken symmetry is a gauge symmetry, the would-be Goldstone mode becomes the longitudinal
state of the gauge boson, which acquires a mass: the *Higgs mechanism* [10,11]. Strictly, a gauge symmetry cannot be broken
spontaneously (Elitzur's theorem) [12]; the paired phase is a *Higgs phase*, which we call a superfluid by common usage
[Def].

[Def] Write the condensates as $\langle\phi_X\rangle=\Delta_Xe^{i\theta_X}$. A zeugon rotation by $\alpha$ shifts $\theta_{\rm L}$ by
$2q_{\rm L}\alpha=4\alpha$ and $\theta_{\rm R}$ by $2\alpha$; the charge matrix of the two condensates has rank two, so both phase
symmetries are broken, in one step: one combination is eaten by the zeugon and the other is a physical Goldstone boson,
the axion [C:OF-COOPER]. The rotations that leave both condensates unchanged are $(\alpha_{\rm L},\alpha_{\rm R})\in\{0,\pi\}^2$
[C:OF-COOPER], so what survives is
$$\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4\times\mathbb Z_2\times\mathbb Z_2 .$$
[C:OF-COOPER] No continuous internal symmetry and no massless gauge boson remain [C:OF-COOPER]. An unbroken $\mathrm U(1)$
with a massless gauge boson would need a third phase symmetry: the field has two, and this vacuum uses one for the zeugon
mass and one for the axion [Def].

## 5.3 The effective Lagrangians and the bosons of the superfluid

[Def] At low momentum the superfluid is described by two complex pair fields $\phi_{\rm L}$, $\phi_{\rm R}$ and the zeugon. For each
method $m\in\{{\rm CJT},{\rm HS},{\rm KS}\}$ the derivative expansion gives the *effective Lagrangian*, a kinetic part and a potential
part:
$$\begin{aligned}\mathcal L^m&=\sum_XZ_X\lvert D_\mu\phi_X\rvert^2-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}\\&\quad-V^m(\lvert\phi_{\rm L}\rvert,\lvert\phi_{\rm R}\rvert)-V_a,\\
V_a&=-2G_6v_{\rm L}v_{\rm R}^2\cos(\theta_{\rm L}-2\theta_{\rm R}),\end{aligned}$$
[Def] with $D_\mu\phi_X=(\partial_\mu+2iq_Xg_\zeta\mathcal Z_\mu)\phi_X$ and $Z_X=F_X^2/(2\Delta_X^2)$, where the *decay constant* $F_X$ of a
phase is defined by its kinetic term $\tfrac12F_X^2(\partial\theta_X)^2$ and computed with the formula of Pagels and Stokar [37]
for one Majorana fermion [R:LIT-PAGELS]; using the same coefficient for the modulus is an assumption [A:AS-DERIV]. $V^{\rm HS}$ and
$V^{\rm KS}$ are those of Section 4; $V^{\rm CJT}$ is the CJT potential on the scaled solution $\Sigma_X=r\,\Sigma^{\rm sol}_X$, $r\ge0$. Each
depends only on the moduli, is zero at the origin and has a negative minimum on a ring: a *Mexican hat* in each channel
[C:OF-SF]. $V_a$ is the mean value of the six-field term, with the condensate sizes $v_X$, $v_X=\lvert\langle D_X\rangle\rvert$ [Def].

![The CJT potential along the scaled family, set C, Feynman gauge: the Mexican hat of each channel.](../figures/onefield/fig_cjt_hat.pdf)

[Def] Expanding about the vacuum, $\phi_X=(\Delta_X+\sigma_X/\sqrt{2Z_X})e^{i\theta_X}$, with canonical phases $\varphi_X=F_X\theta_X$, the
zeugon absorbs $4F_{\rm L}\varphi_{\rm L}+2F_{\rm R}\varphi_{\rm R}$, and the orthogonal combination is the *axion*,
$$\begin{gathered}\theta_{\rm L}-2\theta_{\rm R}=\frac a{f_a},\qquad f_a=\frac{F_{\rm L}F_{\rm R}}{\sqrt{F_{\rm R}^2+4F_{\rm L}^2}},\\ m_a^2=\frac{2G_6v_{\rm L}v_{\rm R}^2}{f_a^2},\end{gathered}$$
[Def] so the mass matrix is diagonal at this order. The particles are:

- **The zeugon**, of spin one, with the Higgs mass $M_\zeta^2=g_\zeta^2(16F_{\rm L}^2+4F_{\rm R}^2)$, solved together with the gaps:
  $M_\zeta=0.1577$ in the CJT Feynman row [C:OF-SF]. It is lighter than two quasi-particles [C:OF-SF].
- **The amplitude modes** $\sigma_{\rm L}$, $\sigma_{\rm R}$, the oscillations of the moduli: $2\Delta_X$ in HS at frozen coupling,
  $0.3460$ and $0.4585$ in KS and $0.3602$ and $0.4624$ in CJT in the Feynman gauge [C:OF-SF].
- **The axion**, CP odd, with $f_a=0.01762$ and $m_a^2=1.1805\times10^{-4}\,g6$ in the CJT Feynman row, to first order in $g6$
  [C:OF-SF]. The dark spinor carries no colour, so this is an axion-like particle of the dark sector, not the axion of
  quantum chromodynamics [Def].

[Def] With $m_{\sigma X}$ the masses of the amplitude modes, the field equations are, in the unitary gauge,
$\Box\sigma_X+m_{\sigma X}^2\sigma_X=0$, the sine-Gordon equation
$\Box a+(2G_6v_{\rm L}v_{\rm R}^2/f_a)\sin(a/f_a)=0$ and the Proca equation $\partial_\mu\mathcal Z^{\mu\nu}+M_\zeta^2\mathcal Z^\nu=0$.
At set C the Preskill bound of Section 3.2 is $\Lambda_P=45.6\,\Lambda_{\rm UV}$ in the CJT Feynman row [C:OF-SF].

# 6. Dark matter and dark energy

[Def] *Dark matter* is the non-luminous matter that makes up about 84 per cent of the matter of the universe and clusters
under gravity; its present density is $\Omega h^2=0.120$ in units of the critical density [R:CI-PLANCK] [1]. *Dark energy* is
the component with negative pressure that drives the accelerated expansion; the simplest form is a *cosmological constant*.
The *equation of state* of a component is the ratio $w=p/\rho$: $w=0$ for cold matter, $-1$ for a cosmological constant.

## 6.1 The axion as dark matter

[Def] In *vacuum misalignment* [13,14,15] the axion field starts at rest at an angle $\theta_i$ [A:AS-NOKICK]; it stays frozen
while the expansion rate exceeds its mass, then oscillates, and the oscillations behave as cold matter. With
$x=m_at$ in the radiation era the number of axions obeys $n_at^{3/2}\to f_a^2m_a^{-1/2}C(\theta_i)$, where $C$ is computed from
$\theta''+\tfrac{3}{2x}\theta'+\sin\theta=0$; $C(1)=0.4025$ [C:OF-DMDE]. Requiring $\Omega_ah^2=0.120$ fixes $f_a$, and set C then fixes
the cutoff, $\Lambda_{\rm UV}=f_a/0.017616$: at $\theta_i=1$ it is $1.953\times10^{18}$, $5.899\times10^{14}$, $3.317\times10^{13}$ and
$1.049\times10^{13}$ GeV at $m_a=2\times10^{-20}$ eV, $10^{-5}$ eV, 1 eV and 100 eV [C:OF-DMDE]. At the Lyman-alpha bound [38] it is
$0.802$ reduced Planck masses, so the whole range is below the Planck mass; at that bound this holds for $\theta_i\ge0.814$
[C:OF-DMDE]. If $\mathrm U(1)_{\rm V}$ is broken during inflation, the fluctuation $H_I/(2\pi f_a)$ of the initial angle, $H_I$
the Hubble rate during inflation, gives the axion density an isocurvature fluctuation; the bound
$\beta_{\rm iso}<0.038$ [R:CI-ISO] [39] then requires $H_I<9\times10^{11}$ GeV at the lightest mass and $H_I<5\times10^6$ GeV at
100 eV, a tensor-to-scalar ratio below $1.3\times10^{-5}$ [C:OF-ISOCURV].

![The cutoff that makes the axion all of the dark matter against the axion mass, for three initial angles; vertical line, the Lyman-alpha bound; horizontal line, the reduced Planck mass.](../figures/onefield/fig_dm_cutoff.pdf)

[Def] The price is the six-field term. The axion mass then needs $g6$ between $8.9\times10^{-91}$ and $7.7\times10^{-37}$, and a
term of natural size would come from a scale $\Lambda_{\rm UV}g6^{-1/5}$ between $72$ and $8.2\times10^{17}$ reduced Planck masses
[C:OF-DMDE]. The gauge symmetry keeps out every explicit breaking of the dark-fermion number below dimension 9
[C:OF-NUMVIOL], but a term suppressed only by the Planck mass would still be far too large; the model assumes that
nothing else breaks the symmetry [A:AS-PQQUAL]. This is the quality problem of the axion.

## 6.2 The heavy particles

[Def] The vacuum keeps $\mathbb Z_2\times\mathbb Z_2$, the separate sign changes of $\mho_{\rm L}$ and $\mho_{\rm R}$ [C:OF-COOPER], under
which every boson is even and each type of quasi-particle odd under one factor; so both quasi-particles are stable [Def]. At
the cutoffs of Section 6.1 the lighter weighs between $1.9\times10^{12}$ and $3.5\times10^{17}$ GeV [C:OF-DMDE], and the other
$\Delta_{\rm R}/\Delta_{\rm L}=1.54$ times more [C:OF-SF]. The zeugon has no vertex with two axions; it decays
into three through a virtual amplitude mode, with $\Gamma/M_\zeta$ between $3\times10^{-10}$ and $3\times10^{-8}$ for the
three methods and two gauges, the two amplitude modes nearly cancelling [C:OF-ZDECAY]. Its lifetime is below $10^{-26}$ s
at every cutoff of Section 6.1 [C:OF-ZDECAY], so it is not dark matter. The amplitude modes decay into two axions, a
zeugon and an axion, or two zeugons, with widths between $0.39$ and $1.7$ times their masses: they are broad resonances and
leave no relic [C:OF-SIGDECAY]. The mixing of the two modes, which would open $\sigma_{\rm R}\to\Psi_{\rm L}\Psi_{\rm L}$,
is not computed. The axion scenario therefore assumes a dark sector that was never hot enough to make these
particles [A:AS-NOTHERM]. If instead the dark sector was once hot, at a temperature $\xi_h$ times that of the Standard Model
[A:AS-DARKEQ], the two quasi-particles freeze out by annihilating into axions and zeugons and make all the dark matter at
$\Lambda_{\rm UV}=4.1\times10^4$ GeV for $\xi_h=1$ and $8.4\times10^4$ GeV for $\xi_h=0.3$, with $\Delta N_{\rm eff}=0.26\,\xi_h^4$
[C:OF-THERMAL], for an axion much lighter than 0.1 eV; the couplings are large and final states with an amplitude mode are
left out, so this lowest-order result fixes the cutoff only to within a factor of a few. The isocurvature bound of Section 6.1 keeps the Hubble rate of inflation below $2.6\times10^{-6}$ of
the lighter mass [C:OF-ISOCURV], so gravity makes them during inflation only with a suppression of order
$e^{-2\pi\Delta_{\rm L}/H_I}$ [Def]; after inflation the Standard Model plasma makes them through a virtual graviton. For an
instantaneous reheating at $T_{\rm rh}$ followed by radiation domination [A:AS-INSTRH] the computed yield of each species
is $Y=(M/\bar M)^3J(T_{\rm rh}/M)$, with $J=1.7\times10^{-5}$ at $T_{\rm rh}=M$ [C:OF-GRAVPROD]; our rate is $1.47$
times below the published one [40], a factor $1.48$ from the published count of 45 fermions, each with the amplitude of a
Dirac pair (we count 22.5 Dirac pairs), and $0.99$ from quantum statistics with that counting (with ours, quantum
statistics raises our rate by 4 per cent, so the published rate is 1.41 times ours); with both our program gives the published
coefficient exactly, and scaling to it moves the limits below by at most 8 per cent [C:OF-GRAVPROD]. The isocurvature bound caps the reheating temperature at $T_{\rm max}=(90/\pi^2g_*)^{1/4}(\bar MH_I)^{1/2}$
[Def]; at $T_{\rm rh}=T_{\rm max}$ the two quasi-particles give $\Omega h^2=0.0099$, $0.051$ and $0.0075$ at
$m_a=10^{-5}$, $1$ and $100$ eV and nothing at the lightest mass [C:OF-GRAVPROD]. They never exceed the observed density,
and staying below 1 per cent of it needs $T_{\rm rh}$ below $1.2\times10^{13}$, $1.8\times10^{12}$ and $1.2\times10^{12}$ GeV
[C:OF-GRAVPROD]. If the plasma is made instead by the decay of the inflaton at a constant rate $\Gamma_\phi\le H_I$
[A:AS-PERTDECAY], it never gets hotter than $0.58\,T_{\rm max}$, and the 1 per cent limit remains only at $m_a=1$ eV, as
$T_{\rm rh}\le1.7\times10^{12}$ GeV, with $T_{\rm rh}$ the temperature at which radiation and inflaton have equal energy
[C:OF-REHEAT].

## 6.3 Dark energy

[Def] Counted with the cutoff and, as an assumption, with the states of the unbroken phase [A:AS-ZPCUT], the zero-point
energy of the two states of the massless zeugon and the four of the Dirac field is $-1.2665\times10^{-2}\Lambda_{\rm UV}^4$, and the condensation adds $-1.134\times10^{-4}\Lambda_{\rm UV}^4$ [C:OF-DMDE]: the
vacuum energy has the opposite sign of the observed dark energy, and at the cutoffs of Section 6.1 it is too large by
factors from $6\times10^{96}$ to $7\times10^{117}$ [C:OF-DMDE]. An axion that is still near the top of its potential today could
act as dark energy. With $H_0$ the present Hubble rate and $\Lambda_{\rm UV}\le\bar M_{\rm Pl}$ this needs $m_a\ge57.54\,H_0$ [C:OF-DMDE], and the potential is then so
steep at the top that the field must start within about $10^{-22}$ of it; an equation of state $w_0\le-0.9$ today ($w_0$ the value of $w$ today) holds only for
$57.54\le m_a/H_0\le57.62$ [C:OF-DMDE]. Nothing in the model is a viable dark energy without this fine tuning [C:OF-DMDE].

![The equation of state today of the hilltop axion that is all of the dark energy, against its mass in units of the present Hubble rate; dashed, w0 = -0.9 and the least mass [C:OF-DMDE].](../figures/onefield/fig_de_hilltop.pdf)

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
$$D_\mu\mho=\Big(\partial_\mu+\tfrac14w_{\mu ab}\gamma^{ab}+ig_\zeta\mathcal Q\mathcal Z_\mu\Big)\mho .$$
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
[C:GC-TMUNU]. Einstein's equations $G_{\mu\nu}=\kappa_G T_{\mu\nu}$, $\kappa_G=8\pi G$, take the sum of the tensors of the dark
spinors, the pair field, the zeugon and the torsion term as their source [Def]. In the flat FLRW universe they are
$3H^2=\kappa_G\rho$ and $2\ddot a/a+H^2=-\kappa_G p$, and for a static star they give the equations of Tolman, Oppenheimer
and Volkoff [C:GC-EINSTEIN] [17,18].

## 7.3 Torsion

[Def] Lord's connection is an independent field. If it is not required to be the Levi-Civita connection of the metric,
it differs from it by a *contortion*, and space-time has *torsion*; this is the theory of Einstein and Cartan, Sciama
and Kibble [19]. The action is quadratic in the contortion, so the contortion can be eliminated exactly and does not
propagate [C:GC-HD]. What it leaves is a contact interaction of the axial currents [20],
$$\mathcal L_{\rm HD}=+\tfrac{3}{16\bar M_{\rm Pl}^2}J_5\!\cdot\!J_5,\qquad J_5^a=\bar\mho\gamma^a\gamma^{\rm ch}\mho .$$
[C:GC-HD] For one field $J_5\!\cdot\!J_5=2D_{\rm L}^\dagger D_{\rm L}+2D_{\rm R}^\dagger D_{\rm R}+4\Phi^\dagger\Phi$ [C:OF-J5], so torsion attracts both
Cooper channels and the channel $\Phi$ [C:OF-J5]. Relative to the contact term of Section 3.3 it strengthens each Cooper
coupling, and weakens the repulsion of $\Phi$, by the fraction $3(\Lambda_{\rm UV}/\bar M_{\rm Pl})^2/(32\pi^2\kappa)$ [C:OF-TORS], which is
$0.00731\,(\Lambda_{\rm UV}/\bar M_{\rm Pl})^2$ at set C, $\kappa=1.3$, and at most $0.0047$ at the cutoffs of Section 6.1 [C:OF-TORS].
The vacuum of Section 4 is unchanged; $\Phi$ would be attracted only for $\Lambda_{\rm UV}>11.70\,\bar M_{\rm Pl}$, and gravity alone
would bind a Cooper pair only for $\Lambda_{\rm UV}\ge10.26\,\bar M_{\rm Pl}$, above the Planck scale [C:OF-TORS].

## 7.4 An expanding universe

[Def] We solve the flat FLRW universe with two temperatures, $T$ for the Standard Model and $T_{\rm d}$ for the dark
sector, each sector conserving its entropy, as a differential-algebraic system in $N=\ln a$, at the mass
$M=3.2269\times10^4$ GeV of a thermal relic, chosen as an example [C:GC-FLRW]. The second Friedmann equation, which the system does not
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

**What is assumed.** [Def] The main assumptions are: no coupling to the Standard Model except gravity [A:AS-NOSM]; the
self-interaction potential, its signs and the reality of its couplings [A:AF-VDS] [A:AF-ATTR] [A:AF-CP]; the ladder
truncation [A:AS-LADDER]; a common kinetic coefficient of modulus and phase [A:AS-DERIV]; no explicit breaking of the
dark-fermion number other than the six-field term [A:AS-PQQUAL]; and, for the dark matter, an axion field at rest at a
common initial angle and a dark sector never hot enough to make its heavy particles [A:AS-NOKICK] [A:AS-NOTHERM].

**What is not computed.** [Def] Corrections beyond the ladder; the pole masses of the quasi-particles for the
momentum-dependent CJT gaps; the production of the heavy particles during preheating; the anomalous contraction of the pairs in the torsion energy; pairing in the
equation of state of a star; and the quantization of the metric.

**Relation to other work.** [Def] Composite axions from fermion condensates go back to Kim [22] and were built since from
neutrino condensates and from confining gauge theories [23,24,25,26,27,28]. In those models the condensate joins a fermion
and an antifermion, as in the model of Nambu and Jona-Lasinio [29] and the composite Higgs boson of Bardeen, Hill and
Lindner [30]. Here two condensates of pairs of fermions, one of each chirality, carry a gauge charge, give the gauge boson
its mass and produce the axion; the gauge symmetry protects the axion up to operators of dimension 9, as in the model of
Cox, Gherghetta and Paul [28], which is not enough for the axion to be the dark matter without a further reason.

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
- **Cooper pair**: a bound pair of fermions in a many-body state; here $D_{\rm L}$ or $D_{\rm R}$, two dark spinors of the same
  chirality.
- **Cosmological constant**: an energy density of the vacuum, the same everywhere and at all times, with $w=-1$.
- **Cornwall-Jackiw-Tomboulis (CJT) method**: an effective potential that depends on the full propagator; its
  stationarity condition is the gap equation (Section 4.2).
- **Dark energy**: the component of the universe with negative pressure that drives the accelerated expansion.
- **Dark matter**: the non-luminous, clustering matter that makes up most of the matter of the universe.
- **Dark spinor**: the quantized, self-interacting four-component fermion field $\mho$ of this paper, with no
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
- **Gap**: the least energy needed to create one fermionic excitation at rest; here the smaller Majorana mass $\Delta_{\rm L}$.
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
  the Lorentz group acting on each member by $\mathsf S(\mathbf g)$. The two chiral parts of the dark spinor do not form an isodoublet,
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
- **Majorana mass**: a mass term that joins a Weyl field with itself; here the gaps $\Delta_{\rm L}$, $\Delta_{\rm R}$.
- **Mexican hat**: a potential that is unchanged by phase rotations, with a maximum at the origin and a ring of minima.
- **Quasi-particle**: an excitation of a many-body state that behaves like a particle; here a Majorana fermion of mass
  $\Delta_{\rm L}$ or $\Delta_{\rm R}$.
- **Singlet; spin-zero (S = 0) pair**: a state with one component, unchanged by rotations; a pair whose spins combine to
  zero, $D_{\rm L}$ and $D_{\rm R}$ of Worked example 7.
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
| $\mho$ | the dark spinor |
| $\mho_{\rm L}$, $\mho_{\rm R}$ | its left and right chiral parts |
| $\mathbf e_0,\dots,\mathbf e_3$; $\mathbf e_4$ | units of the bi-quaternions; the new unit of the bi-octonions |
| $\bar{\mathbf b}$, $\mathbf b^*$, $\mathbf b^\dagger$ | conjugate, complex conjugate, Hermitian conjugate of a bi-quaternion |
| $N(\mathbf b)$ | complex norm, sum of the squares of the coefficients |
| $M(\mathbf b)$ | the $2\times2$ matrix of a bi-quaternion |
| $\mathbf g$; $\mathbf v$ | a unit bi-quaternion; a unit real quaternion (isospin) |
| $\mathsf S(\mathbf g)$ | the spinor matrix $\mathrm{diag}(M(\mathbf g^*),M(\mathbf g))$ |
| $\varphi_{\mathbf g}$ | the action of $\mathbf g$ on the super-loop |
| $\psi'(\mathbf b)$; $\mathsf E$ | Weyl isodoublet of a spinor charge; $\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ |
| $\gamma^\mu$, $\gamma^{\rm ch}$, $\gamma^{ab}$ | Dirac matrices, chirality matrix, Lorentz generators |
| $D_{\rm L}$, $D_{\rm R}$, $\Phi$ | Cooper pair fields and the particle-antiparticle pair field |
| $J^\mu$ | vector current |
| $\mathcal Z_\mu$, $g_\zeta$, $q_{\rm L}$, $q_{\rm R}$, $\mathcal Q$, $\alpha_\zeta$ | zeugon, its coupling, the charges $2$ and $1$, the charge matrix, $g_\zeta^2/4\pi$ |
| $G_V$, $G_D$, $G_6$; $\kappa$, $\lambda$, $\lambda_g$, $g6$ | contact coupling, Cooper-channel coupling $2G_V$, six-field coupling; dimensionless couplings |
| $\Lambda_{\rm UV}$, $\Lambda_P$ | momentum cutoff of the dark sector, Preskill bound |
| $\Sigma_X(p)$, $\Delta_X$, $M(p)$ | Majorana gaps (CJT; HS, KS), Dirac self-energy |
| $K_X$, $f_X$, $\bar D$ | channel kernels, zeugon factors, angle-averaged zeugon propagator |
| $\tilde I$, $\tilde I_2$, Loop | loop integrals |
| $\phi_X$, $\sigma_X$, $\theta_X$, $\varphi_X$, $Z_X$, $F_X$, $v_X$ | pair fields, amplitude modes, phases, canonical phases, kinetic coefficients, decay constants, condensate sizes |
| $a$, $f_a$, $m_a$, $V_a$, $\theta_i$, $C(\theta_i)$ | axion, decay constant, mass, potential, initial angle, misalignment factor |
| $M_\zeta$, $m_{\sigma X}$ | zeugon mass, amplitude-mode masses |
| $w_0$, $H_0$ | equation of state today, present Hubble rate |
| cg, ncg, XXX, $\mathrm T_4$ | torus $\mathrm U(1)_{\rm L}\times\mathrm U(1)_{\rm R}$ of chiral phases, Poincare group, $\mathrm{cg}\times\mathrm T_4$, translations |
| $E^a{}_\mu$, $w_{\mu ab}$ | tetrad, spin connection |
| $\kappa_G$, $\bar M_{\rm Pl}$ | $8\pi G$, reduced Planck mass $\kappa_G^{-1/2}$ |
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
36. J. Preskill, Gauge anomalies in an effective field theory, Ann. Phys. 210, 323 (1991).
37. H. Pagels and S. Stokar, Pion decay constant, electromagnetic form factor, and quark electromagnetic self-energy in quantum chromodynamics, Phys. Rev. D 20, 2947 (1979).
38. K. K. Rogers and H. V. Peiris, Strong bound on canonical ultralight axion dark matter from the Lyman-alpha forest, Phys. Rev. Lett. 126, 071302 (2021).
39. Planck Collaboration, Y. Akrami et al., Planck 2018 results. X. Constraints on inflation, Astron. Astrophys. 641, A10 (2020).
40. S. Clery, Y. Mambrini, K. A. Olive and S. Verner, Gravitational portals in the early Universe, arXiv:2112.15214 (2021) [R:CI-GRAVRATE].
