---
title: "Lord's gauge theory of gravitation, read and understood"
subtitle: "Stage 5 of PROJECT axion_composite: E. A. Lord's derivation of Einstein's theory from the local group of changes of representation of the Dirac matrices (1971), every equation used re-derived in the symbols of the project and checked by programs, and the proof that Lord's group is the SL(2,C) of the project"
date: "2026-12-08"
---

# 1. What this document does, and how to read it

In 1971 E. A. Lord showed how Einstein's theory of gravitation can be reached from a symmetry of the free field
equations of particles with spin [R:LORD-PAPER]. The Dirac matrices can be written in many equivalent ways, and the
changes from one way to another form a group; for the matrices written in two-component (Weyl) form this group is
$\mathrm{SL}(2,\mathbb C)$ [R:LORD-PAPER]. Lord lets the change of representation depend on the point of space-time, as
Yang and Mills did for the phase of a charged field [R:LORD-PAPER]. To keep the field equations unchanged he must
introduce auxiliary fields; these become a connection, the reference vectors become a vierbein, the vierbein defines a
metric, and when the torsion is set to zero the equations of a massless spin-2 field become Einstein's equations
[R:LORD-PAPER].

This document is the supplementary document asked for by item 7 of the task. It does four things.

1. It re-derives, step by step and in the symbols of the project, every equation of Lord's paper that the project
   uses, with Lord's equation number beside it, so that a reader can follow the argument without the paper. Lord's
   numbers are written as he prints them, with a raised dot: (4·14) is his equation 14 of Section 4.
2. It checks every equation of Lord's Section 4, and the equations of Sections 1, 2, 3 and 5 that the project uses,
   against Lord's own definitions with programs in three languages (Rust, Python and the Wolfram Language). The
   checks are this project's own; no published list of corrections was used.
3. It records the dictionary between Lord's symbols and the symbols of the project, the conventions, and the
   corrected equations (Section 2 and Appendix B; the corrected equations are collected in Section 2.4).
4. It proves that Lord's local group of changes of representation and the $\mathrm{SL}(2,\mathbb C)$ of the gauge group
   of the project, the unit bi-quaternions acting on the space-time M31 and on spinors, are the same group with the
   same actions (Section 7).

The results are these.

1. **Lord's construction holds, with corrections of detail.** Every step of Section 4 follows from Lord's definitions
   once a few misprints are corrected [C:LORD-S4CONN] [C:LORD-S4XI] [C:LORD-S4FIELD] [C:LORD-S4GAUGE] [C:LORD-S4AFF]
   [C:LORD-S4CURV]. The corrected equations are (4·14), (4·16), (4·20), (4·21), (4·23), (4·25), (4·31), (4·32), (4·37), (4·38), (4·42),
   (4·47), (4·48), (4·50) and (4·51); in (4·43) Lord's middle expression is right only when the torsion is absent,
   while his right-hand side is right in general. None of the corrections changes Lord's conclusions, and all of them
   are collected in Section 2.4.
2. **Lord's Section 5 holds with corrections of the same kind** in (5·2), (5·3), (5·7), (5·14), (5·16), (5·21) and (5·26), and
   in his Section 2 the potential printed after (2·25) must be skew-symmetric, (2·30) has a wrong index and (2·36) a
   wrong sign [C:LORD-S5GAUGE] [C:LORD-S5LIM] [C:LORD-S5POT] [C:LORD-S5EIN] [C:LORD-S2POT]. In his Section 3 the
   equations (3·19) to (3·21) hold with the coupling multiplying the current [C:LORD-S3].
3. **Einstein's equations come out with the usual sign.** Lord's Ricci tensor is the negative of the Ricci tensor of
   Landau and Lifshitz, which the project uses; with that dictionary his result (5·24) reads
   $R_{\mu\nu}-\tfrac12g_{\mu\nu}R=g_{\rm gr}^2\big(j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}\big)$, which is Einstein's
   equation when $g_{\rm gr}^2(j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW})$ is identified with $\kappa_{\rm E}T_{\mu\nu}$
   [C:LORD-SIGN] [C:LORD-S5EIN].
4. **Lord's group is the $\mathrm{SL}(2,\mathbb C)$ of the project.** A unimodular $2\times2$ matrix $S$ of Lord is
   $M_{\rm LL}(\tilde{\mathbf h})$ for exactly one unit bi-quaternion $\mathbf h$; his $4\times4$ matrix is the spinor
   matrix $\mathsf S_{\rm LL}(\mathbf h)$ of the project; his Pauli matrices are the matrices of the canonical frame of
   M31, and his change of representation turns that frame; his Lorentz matrix is the Lorentz matrix
   $\mathsf L_{\rm LL}$ of the project; his chirality matrix is minus the project's, and his charge-conjugation matrix
   is the project's (Section 7) [C:LORD-ASSOC-GRP] [C:LORD-ASSOC-SIG] [C:LORD-ASSOC-CHI] [C:LORD-ASSOC-SPIN].
5. **What the construction needs.** Besides Lord's stated assumptions, the Clifford relation of the space-time
   dependent Dirac matrices holds only when Lord's Hermitian matrices form a frame of M31 at each point, which his text
   does not say [C:LORD-S4FRAME]; and the identification with Einstein's theory needs the torsion to be absent, which
   Lord assumes (Section 8) [R:LORD-PAPER].

The reader is assumed to know linear algebra, the special theory of relativity and the Dirac equation at the level of
a first course in quantum field theory, and the elements of tensor calculus. The bi-quaternions, the matrices of the
project and the space-time M31 are defined in Section 2. Every other notion is defined where it is first used and
again in Appendix A; every symbol is listed in Appendix B, where each symbol has one meaning.

**How the statements are checked.** Every statement of physics or mathematics carries a tag in square brackets. [Def]
A tag of the form C:ID means that the statement was *computed* by programs of the project, and ID is the name of the
claim in the project's claims ledger, which records the checks that test it, the programming languages of those
checks and the programs that run them; every such check passes. A tag R:ID marks a statement *cited* from the
literature, with the reference given in the text: here R:LORD-PAPER marks what Lord wrote, in E. A. Lord, "General
relativity from gauge invariance", Proc. Camb. Phil. Soc. 69, 423 to 442 (1971). A tag A:ID marks an *assumption*;
and the tag Def marks a definition, a convention, or a step of algebra or of reasoning shown in the text. The
statement itself is always written out in full here, so the reader never needs the ledger to follow the argument.
Every statement that something is absent was computed in at least two independent programming languages, except where
the text says that it rests on an argument or on an assumption. How the programs test an equation is explained in
Section 2.3. Every computed result of this document was checked in at least two languages; Section 9 lists the
languages of each.

# 2. Symbols, conventions and the dictionary

## 2.1 The conventions of the project used here

[Def] **Indices and metric.** Greek indices $\mu,\nu,\rho,\sigma,\tau,\alpha,\beta$ run over $0,1,2,3$; Latin
indices $a,b,c,d,e,f$ that stand on a frame quantity also run over $0,1,2,3$; Latin $j,k,l$ run over $1,2,3$. An index
that appears twice in one term, once up and once down, is summed. The project never uses $\kappa$ or $\lambda$ as an
index, so Lord's index $\lambda$ is written $\tau$ here, and his frame indices $g$ and $h$ are written with the letters
above, because $g$ and $h$ have other meanings in this document. The Minkowski metric is
$\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$, the same as Lord's. The Levi-Civita symbol $\epsilon_{\mu\nu\rho\sigma}$ is
totally antisymmetric with $\epsilon_{0123}=+1$, as in Lord; $\mathrm{sgn}(j,k,l)$ is the three-dimensional symbol.
$\delta^\mu_\nu$ is the Kronecker symbol, $1_n$ the unit matrix of size $n$, and $[X,Y]=XY-YX$, $\{X,Y\}=XY+YX$.

[Def] **Pauli matrices.** $\sigma_0=1_2$, $\sigma_1=\begin{pmatrix}0&1\\1&0\end{pmatrix}$,
$\sigma_2=\begin{pmatrix}0&-i\\i&0\end{pmatrix}$, $\sigma_3=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$. The index of
$\sigma_\mu$ is a label: $\sigma^\mu=\sigma_\mu$ as matrices, and $\bar\sigma^\mu=(\sigma_0,-\sigma_1,-\sigma_2,-\sigma_3)$.
The $2\times2$ matrix $\mathsf E_{\rm LL}=i\sigma_2=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ obeys
$\mathsf E_{\rm LL}^2=-1_2$ and $\mathsf E_{\rm LL}^{\mathsf T}=-\mathsf E_{\rm LL}$.

[Def] **The adjugate.** The adjugate of a $2\times2$ matrix
$X=\begin{pmatrix}X_{11}&X_{12}\\X_{21}&X_{22}\end{pmatrix}$ is
$\mathrm{adj}X=\begin{pmatrix}X_{22}&-X_{12}\\-X_{21}&X_{11}\end{pmatrix}$. Four facts are used
throughout, each checked by multiplying out: (i) $X\,\mathrm{adj}X=\mathrm{adj}X\,X=(\det X)1_2$; (ii)
$\mathrm{adj}X=\mathsf E_{\rm LL}X^{\mathsf T}\mathsf E_{\rm LL}^{-1}=-\mathsf E_{\rm LL}X^{\mathsf T}\mathsf E_{\rm LL}$, so the adjugate is linear
and $\mathrm{adj}(\mathrm{adj}X)=X$; (iii) $\mathrm{adj}(XY)=\mathrm{adj}Y\,\mathrm{adj}X$; (iv) for $\det X=1$,
$X^{-1}=\mathrm{adj}X$, and $\mathrm{adj}(X^\dagger)=(\mathrm{adj}X)^\dagger$. Polarizing (i), that is, applying it
to $X+Y$ and subtracting it for $X$ and for $Y$,
$$X\,\mathrm{adj}Y+Y\,\mathrm{adj}X=\mathrm{adj}Y\,X+\mathrm{adj}X\,Y=2N(X,Y)\,1_2,\qquad
N(X,Y)=\tfrac12\big(\det(X+Y)-\det X-\det Y\big),$$
where $N(X,Y)$ is the **polarized determinant**; $N(X,X)=\det X$ [Def].

[Def] **Bi-quaternions.** The bi-quaternions $\mathbb H_{\mathbb C}$ are the quaternions with complex coefficients:
$\mathbf b=\sum_{p=0}^3\xi_p\mathbf e_p$ with complex $\xi_p$, $\mathbf e_0=1$, $\mathbf e_j^2=-1$,
$\mathbf e_j\mathbf e_k=\mathrm{sgn}(j,k,l)\mathbf e_l$ for $j\ne k$, and $i$ commuting with every $\mathbf e_p$. The
*conjugate* $\bar{\mathbf b}$ changes the signs of $\xi_1,\xi_2,\xi_3$; the *complex conjugate* $\mathbf b^*$
conjugates every coefficient; the *Hermitian conjugate* is $\mathbf b^\dagger=(\bar{\mathbf b})^*$. The *complex norm*
is $N_{\rm LL}(\mathbf b)=\sum_p\xi_p^2$ (squares, not moduli squared). The **matrix of a bi-quaternion** is
$M_{\rm LL}(\mathbf e_0)=\sigma_0$, $M_{\rm LL}(\mathbf e_j)=-i\sigma_j$, extended linearly:
$M_{\rm LL}(\mathbf b)=\xi_0\sigma_0-i\xi_j\sigma_j$.

[Def] **Theorem 2.1.** (a) $M_{\rm LL}$ is a one-to-one map of $\mathbb H_{\mathbb C}$ onto the complex $2\times2$
matrices with $M_{\rm LL}(\mathbf b\mathbf c)=M_{\rm LL}(\mathbf b)M_{\rm LL}(\mathbf c)$. (b)
$\det M_{\rm LL}(\mathbf b)=N_{\rm LL}(\mathbf b)$, $M_{\rm LL}(\bar{\mathbf b})=\mathrm{adj}\,M_{\rm LL}(\mathbf b)$ and
$M_{\rm LL}(\mathbf b^\dagger)=M_{\rm LL}(\mathbf b)^\dagger$. (c) $(\mathbf b\mathbf c)^*=\mathbf b^*\mathbf c^*$ and
$N_{\rm LL}(\mathbf b^*)=N_{\rm LL}(\mathbf b)^*$. *Proof.* (a) The products of the units are reproduced:
$M_{\rm LL}(\mathbf e_j)M_{\rm LL}(\mathbf e_k)=-\sigma_j\sigma_k=-\delta_{jk}\sigma_0-i\,\mathrm{sgn}(j,k,l)\sigma_l
=M_{\rm LL}(\mathbf e_j\mathbf e_k)$; the four $\sigma_\mu$ are a basis of the complex $2\times2$ matrices. (b) The
determinant of $\xi_0\sigma_0-i\xi_j\sigma_j=\begin{pmatrix}\xi_0-i\xi_3&-i\xi_1-\xi_2\\-i\xi_1+\xi_2&\xi_0+i\xi_3\end{pmatrix}$
is $\xi_0^2+\xi_3^2+\xi_1^2+\xi_2^2$; the adjugate of $\xi_0\sigma_0-i\xi_j\sigma_j$ is $\xi_0\sigma_0+i\xi_j\sigma_j$;
and $(-i\xi_j\sigma_j)^\dagger=i\xi_j^*\sigma_j$. (c) The products of the units are real. $\blacksquare$

[Def] **Unit bi-quaternions and SL(2,C).** A *unit bi-quaternion* is a $\mathbf g$ with $N_{\rm LL}(\mathbf g)=1$; the
bold letters $\mathbf g$ and $\mathbf h$ always denote unit bi-quaternions, and for them the complex conjugate is also
written $\tilde{\mathbf g}=\mathbf g^*$. By Theorem 2.1 they form a group that $M_{\rm LL}$ maps one-to-one onto
$\mathrm{SL}(2,\mathbb C)$, the complex $2\times2$ matrices of determinant 1; $\bar{\mathbf g}=\mathbf g^{-1}$; and
$$M_{\rm LL}(\tilde{\mathbf g})=\big(M_{\rm LL}(\mathbf g)^\dagger\big)^{-1},$$
because $M_{\rm LL}(\mathbf g)^\dagger M_{\rm LL}(\tilde{\mathbf g})=M_{\rm LL}(\mathbf g^\dagger\mathbf g^*)
=M_{\rm LL}(\overline{\mathbf g^*}\,\mathbf g^*)=\sigma_0$ [Def]. In this document
$M_{\mathbf g}=M_{\rm LL}(\mathbf g)$ and $M_{\tilde{\mathbf g}}=M_{\rm LL}(\tilde{\mathbf g})$ are short forms.

[Def] **The space-time M31.** M31 is the real vector space of the Hermitian bi-quaternions
$\mathbf x=x^0\mathbf e_0+i(x^1\mathbf e_1+x^2\mathbf e_2+x^3\mathbf e_3)$ with real coordinates $x^\mu$; then
$M_{\rm LL}(\mathbf x)=x^\mu\sigma_\mu$ and $N_{\rm LL}(\mathbf x)=\det(x^\mu\sigma_\mu)=\eta_{\mu\nu}x^\mu x^\nu$, the
Minkowski interval. A unit bi-quaternion acts on M31 by $\mathbf x\mapsto\mathbf g\mathbf x\mathbf g^\dagger$, that is
$x^\mu\sigma_\mu\mapsto M_{\mathbf g}x^\mu\sigma_\mu M_{\mathbf g}^\dagger$; the image is again Hermitian and has the
same determinant. In the coordinates this is the real $4\times4$ matrix
$$\big[\mathsf L_{\rm LL}(\mathbf g)\big]_{\mu\nu}=\tfrac12\mathrm{tr}\big(\sigma_\mu M_{\mathbf g}\sigma_\nu M_{\mathbf g}^\dagger\big),\qquad
M_{\mathbf g}\sigma_\nu M_{\mathbf g}^\dagger=\textstyle\sum_\mu\big[\mathsf L_{\rm LL}(\mathbf g)\big]_{\mu\nu}\sigma_\mu ,$$
the entry in row $\mu$ and column $\nu$ (square brackets mark an entry; its indices are not moved by $\eta$). It keeps
the interval, $\mathsf L_{\rm LL}(\mathbf g)^{\mathsf T}\eta\,\mathsf L_{\rm LL}(\mathbf g)=\eta$, and
$\mathsf L_{\rm LL}(\mathbf g\mathbf h)=\mathsf L_{\rm LL}(\mathbf g)\mathsf L_{\rm LL}(\mathbf h)$ [Def]. The map
$\mathbf g\mapsto\mathsf L_{\rm LL}(\mathbf g)$ is two-to-one onto the proper orthochronous Lorentz group
$\mathrm{SO}_0(3,1)$: if $\mathsf L_{\rm LL}(\mathbf g)=\mathsf L_{\rm LL}(\mathbf h)$, then
$Y=M_{\mathbf h}^{-1}M_{\mathbf g}$ obeys $YXY^\dagger=X$ for every Hermitian $X$; $X=\sigma_0$ gives $Y^\dagger=Y^{-1}$,
so $Y$ commutes with every Hermitian matrix and hence with every matrix, $Y=z1_2$ with $z^2=\det Y=1$, and
$\mathbf g=\pm\mathbf h$ [Def].

[Def] **Frames.** A *frame* of M31 is a set of four points $\mathbf f_0,\dots,\mathbf f_3$ with
$N_{\rm LL}(\mathbf f_\mu,\mathbf f_\nu)=\eta_{\mu\nu}$, where $N_{\rm LL}(\mathbf b,\mathbf c)$ is the polarization of
the norm; by Theorem 2.1(b) this is the polarized determinant $N(M_{\rm LL}(\mathbf f_\mu),M_{\rm LL}(\mathbf f_\nu))$.
The *canonical frame* is $\mathbf f_0=\mathbf e_0$, $\mathbf f_j=i\mathbf e_j$, with
$M_{\rm LL}(\mathbf f_\mu)=\sigma_\mu$. A unit bi-quaternion turns a frame by
$\mathbf f_\mu\mapsto\tilde{\mathbf g}\mathbf f_\mu\tilde{\mathbf g}^\dagger$; the points stay where they are and the
frame of an observer turns.

[Def] **Spinors and Dirac matrices.** A *right-handed* two-component spinor is a column $\chi$ that $\mathbf g$
changes into $M_{\mathbf g}\chi$; a *left-handed* one changes into $M_{\tilde{\mathbf g}}\chi$. A *Dirac spinor* is a
column of four complex numbers, the upper two a left-handed and the lower two a right-handed spinor; $\mathbf g$
changes it by the **spinor matrix**
$$\mathsf S_{\rm LL}(\mathbf g)=\begin{pmatrix}M_{\tilde{\mathbf g}}&0\\0&M_{\mathbf g}\end{pmatrix}.$$
The **Dirac matrices** of the chiral basis, the **chirality matrix** and the **charge-conjugation matrix** are
$$\gamma^\mu_{\rm LL}=\begin{pmatrix}0&\sigma^\mu\\ \bar\sigma^\mu&0\end{pmatrix},\qquad
\gamma^{\rm ch}_{\rm LL}=i\gamma^0_{\rm LL}\gamma^1_{\rm LL}\gamma^2_{\rm LL}\gamma^3_{\rm LL}=\mathrm{diag}(-1,-1,1,1),\qquad
C_{\rm LL}=i\gamma^2_{\rm LL}\gamma^0_{\rm LL},$$
and the generators used with gravity are $\gamma^{\mu\nu}=\tfrac12(\gamma^\mu_{\rm LL}\gamma^\nu_{\rm LL}-\gamma^\nu_{\rm LL}\gamma^\mu_{\rm LL})$
[Def]. The project proves $\{\gamma^\mu_{\rm LL},\gamma^\nu_{\rm LL}\}=2\eta^{\mu\nu}1_4$ and
$\mathsf S_{\rm LL}(\mathbf g)^{-1}\gamma^\mu_{\rm LL}\mathsf S_{\rm LL}(\mathbf g)=\sum_\nu[\mathsf L_{\rm LL}(\mathbf g)]_{\mu\nu}\gamma^\nu_{\rm LL}$;
both are re-derived in Section 3 in Lord's form [Def].

## 2.2 The dictionary, object by object

Lord uses one letter for several objects, and several of his letters are used by the project for other things. The
project therefore gives each of Lord's objects its own symbol; a label written upright (Lo, BW, em, gr, LL) is part of
the name of the symbol. The table lists every object of the paper that this document uses, with the place where Lord
defines it [R:LORD-PAPER]. The objects of Section 4 that depend on the point are written in Section 5 with the
argument $(x)$ where it helps.

| Lord | this document (project) | meaning | Lord's equation |
|:--|:--|:--|:--|
| $\eta_{\mu\nu}$, $\epsilon_{\mu\nu\rho\sigma}$ | $\eta_{\mu\nu}$, $\epsilon_{\mu\nu\rho\sigma}$ | metric, Levi-Civita symbol (the same) | (1·1), (1·6) |
| $\sigma^\mu$, $\bar\sigma^\mu$ | $\sigma^\mu$, $\bar\sigma^\mu$ | Pauli matrices and partners (the same) | (1·1) |
| $\epsilon$ ($2\times2$) | $\mathsf E_{\rm LL}$ | $i\sigma_2$ | (1·1) |
| $\sigma^{\mu\nu}$ | $\sigma^{\mu\nu}$ | $\tfrac12(\sigma^\mu\bar\sigma^\nu-\sigma^\nu\bar\sigma^\mu)$ (the same) | (1·4) |
| $\Lambda_\mu{}^\nu$, $\Lambda^a{}_b$ | $\mathsf L^a{}_b=[\mathsf L_{\rm LL}(\mathbf g)]_{ab}$ | a Lorentz matrix | (1·8), (4·8) |
| $\lambda_{\mu\nu}$ | $\theta_{\mu\nu}$ | parameters of an infinitesimal Lorentz matrix | (1·8) |
| $L$ ($2\times2$) | $M_{\tilde{\mathbf g}}=M_{\rm LL}(\tilde{\mathbf g})$ | a Lorentz transformation of spinors | (1·8) |
| $L$ ($4\times4$) | $\mathsf S_{\rm LL}(\mathbf g)$ | the same, on Dirac spinors | (1·16), (4·10) |
| $\gamma^\mu$, $\gamma^{\mu\nu}$ | $\gamma^\mu_{\rm LL}$, $\gamma^{\mu\nu}$ | Dirac matrices (Weyl = chiral basis), generators | (1·9), (1·15) |
| $\gamma^5$ | $-\gamma^{\rm ch}_{\rm LL}$ | chirality matrix (opposite sign convention) | (1·13) |
| $C$ | $C_{\rm LL}$ | charge-conjugation matrix | (1·14) |
| $S$ ($4\times4$, constant) | $\mathsf S^{\rm Lo}$ | a change of representation in $\mathrm{SL}(4,\mathbb C)$ | (1·21) |
| $S$ ($2\times2$) | $M_{\tilde{\mathbf h}}=M_{\rm LL}(\tilde{\mathbf h})$ | a change of representation in $\mathrm{SL}(2,\mathbb C)$ | (1·22), (4·1) |
| $S(x)$ ($4\times4$) | $\mathsf S(x)=\mathsf S_{\rm LL}(\mathbf h(x))$ | the local change of representation | (4·1) |
| $\psi_{A_1\dots A_{2s}}$ | $\psi^{\rm BW}_{A_1\dots A_{2s}}$ | Bargmann-Wigner spinor of rank $2s$ | (1·18) |
| $\sigma^a(x)$, $\bar\sigma^a(x)$, $\gamma^a(x)$ | $\sigma^a(x)$, $\bar\sigma^a(x)$, $\gamma^a(x)$ | point-dependent Pauli and Dirac matrices | (4·2) to (4·5) |
| $d_a$ | $d_a$ | Lord's derivations | (4·6) |
| $X_{ab}{}^c$ | $\Upsilon_{ab}{}^c$ | $[d_a,d_b]=\Upsilon_{ab}{}^cd_c$ | (4·7) |
| $\Gamma_a$ | $\Omega^{\rm sp}_a$ | the spinor connection (Lord's auxiliary fields) | (4·13) |
| $g$ (and $f$ of Section 3) | $g_{\rm gr}$ | Lord's universal coupling | (4·15), (3·1) |
| $a_{abc}$ | $\tfrac12\omega_{abc}$ | components of the spinor connection | (4·15) |
| $C_{ba}{}^e$ | $\Xi_{ba}{}^e$ | the frame connection | (4·17) |
| $h_a^\mu$, $h_\mu^a$, $h$ | $E_a{}^\mu$, $E^a{}_\mu$, $\det E$ | vierbein, its inverse, $\det(E^a{}_\mu)$ | (4·33), (5·8) |
| $g_{\mu\nu}$, $g^{\mu\nu}$ | $g_{\mu\nu}$, $g^{\mu\nu}$ | metric of the curved space-time | (4·34) |
| $Y_{\mu\nu}{}^\rho$ | $\tilde\Upsilon_{\mu\nu}{}^\rho$ | $[d_\mu,d_\nu]=\tilde\Upsilon_{\mu\nu}{}^\rho d_\rho$ | (4·39) |
| $G^\mu_\nu$ | $\mathsf G^\mu{}_\nu$ | a linear change of the reference vectors | (4·40) |
| $\Gamma_{\mu\nu}{}^\rho$ | $\Gamma^\rho{}_{\mu\nu}$ | affine connection ($\nu$ = direction of the derivative) | (4·37) |
| $T_{\mu\nu}{}^\rho$ | $\mathbb T_{\mu\nu}{}^\rho$ | torsion | (4·44) |
| $R_{\mu\nu\rho}{}^\sigma$, $R_{\mu\nu}$, $R$ | $R^{\rm Lo}_{\mu\nu\rho}{}^\sigma$, $R^{\rm Lo}_{\mu\nu}$, $R^{\rm Lo}$ | Lord's Riemann tensor, Ricci tensor, scalar | (4·46), (5·17) |
| $C_{\mu\nu\rho\sigma}$ | $W_{\mu\nu\rho\sigma}$ | Weyl tensor | (5·29) |
| $\psi_{\mu\nu}$, $\psi_{\mu\nu\rho\sigma}$ | $\psi_{\mu\nu}$, $\psi_{\mu\nu\rho\sigma}$ | complex tensors of spin 1 and spin 2 (the same) | (2·1), (2·7) |
| $f_{\mu\nu}$, $A_\mu$, $e$, $j_\nu$ | $f^{\rm em}_{\mu\nu}$, $A^{\rm em}_\mu$, $e_{\rm em}$, $j^{\rm em}_\nu$ | electromagnetic field, potential, charge, current | (2·3) to (2·6) |
| $A_{\mu\nu\rho\sigma}$, $B_{\mu\nu\rho\sigma}$ | $A^{\rm BW}_{\mu\nu\rho\sigma}$, $B^{\rm BW}_{\mu\nu\rho\sigma}$ | real spin-2 field tensors | (2·18), (3·10) |
| $A_{\mu\rho\sigma}$, $A_{\mu\nu}$, $B_{\mu\nu\rho}$ | $A^{\rm BW}_{\mu\rho\sigma}$, $A^{\rm BW}_{\mu\nu}$, $B^{\rm BW}_{\mu\nu\rho}$ | primary, secondary and symmetric potentials | (2·26), (2·28), (2·35) |
| $j_{\nu\rho\sigma}$, $j_{\mu\nu}$, $j$ | $j^{\rm BW}_{\nu\rho\sigma}$, $j^{\rm BW}_{\mu\nu}$, $j^{\rm BW}$ | spin-2 currents | (3·1), (3·7) |
| $a_a{}^\rho$, $C_{\mu\rho}$ | $a^{\rm BW}{}_a{}^\rho$, $c^{\rm BW}_{\mu\rho}$ | change of the reference vectors; its skew part | (5·3), (5·16) |
| $\kappa$, $T_{\mu\nu}$ | $\kappa_{\rm E}=8\pi G_{\rm N}$, $T_{\mu\nu}$ | Einstein's coupling, energy-momentum tensor | Section 3 |

[Def] Three entries need a word. (i) The project normalizes the spinor connection as
$\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\,\omega_{abc}\gamma^{bc}$, while Lord prints $\Gamma_a=\tfrac12g\,a_{abc}\gamma^{bc}$
in (4·15); so $\omega_{abc}=2a_{abc}$. Several of Lord's later equations hold for the first normalization and not
for the second (Section 5.4, Section 5.5 and Section 6.1); Lord himself calls $2a_{\nu\mu\rho}$ the basic Yang-Mills fields after
(5·16). (ii) Lord writes $\Gamma_{\mu\nu}{}^\rho$ with the direction of the derivative as the *second* lower index:
$D_\nu v^\rho=\partial_\nu v^\rho+\Gamma_{\mu\nu}{}^\rho v^\mu$; the project writes the same number as
$\Gamma^\rho{}_{\mu\nu}$, keeping the order of the lower indices. (iii) Lord's Ricci tensor contracts the first and
the fourth index of his Riemann tensor; it is the negative of the Ricci tensor $R_{\mu\nu}$ of Landau and Lifshitz,
which the other documents of the project use (Section 6.5). The labels Lo on Lord's curvature keep the two apart.

[Def] **Short forms of this document.** The constant matrices keep their label LL; the letters $\gamma^a(x)$,
$\gamma^\mu(x)$ without the label are the point-dependent Dirac matrices of Lord's Section 4. Indices on $\gamma^a(x)$
are moved with $\eta$, and $\gamma^{ab}(x)=\tfrac12(\gamma^a\gamma^b-\gamma^b\gamma^a)$ for these matrices; for constant
matrices $\gamma^{ab}$ is the generator above. For a unit bi-quaternion field $\mathbf h(x)$,
$\mathsf S(x)=\mathsf S_{\rm LL}(\mathbf h(x))$.

## 2.3 How the programs test an equation

[Def] Each equation of Lord is an identity that should hold for *all* fields obeying his definitions. The programs
build such fields at random and test the identity on them. A field is stored by its Taylor series at the point $x=0$,
truncated at total degree 3 (code/python/lord_check.py) or 4 (code/python/lord_s5_check.py, Rust and Wolfram); products, inverses and derivatives of
these truncated series ("jets") are exact up to rounding, except that each derivative makes the coefficients of the
highest remaining degree unreliable, so a relation with derivatives is compared on the coefficients that are still
exact. A relation that holds is reported with its largest residual, which is at the level of rounding (about
$10^{-15}$) in Rust and Python and exactly zero in the Wolfram Language, which uses exact rational numbers and symbols
[C:LORD-S1ALG]. For an equation that, as printed, does not follow from Lord's definitions, a check asserts both that
the corrected form has a residual at the level of rounding and that the printed form has a residual above $10^{-3}$;
the check then passes when the finding is confirmed [C:LORD-S4CONN]. The three programs share no code and make
different random choices: the Python program is `code/python/lord_check.py` (Sections 1, 2 and 4) with
`code/python/lord_s5_check.py` (Sections 2, 3 and 5); the Rust program is `code/rust/lord/src/main.rs` (Sections 1, 2
and 4); the Wolfram programs are `code/wolfram/lord_check.wl` and `code/wolfram/lord_s5_check.wl`. The derivations
$d_a$ of Section 4 are realized as $d_a=H_a{}^\mu(x)\partial_\mu$ with a random invertible matrix field $H$, so that
they do not commute; the space-time dependent matrices $S(x)$ are random unimodular jets [C:LORD-S4FRAME].

## 2.4 The corrected equations

[Def] The table collects every equation of Lord's paper that, as printed, does not follow from his definitions,
together with the form that does. Most of the corrections concern a sign, an index or a numerical factor, and none of
them changes Lord's conclusions. The second column is written in Lord's own symbols, which the table of Section 2.2
translates; the third is written in the symbols of this document, unless it says otherwise. Each corrected form is
derived in the section named in the fourth column and confirmed by the checks of the claim in the last column; where
the printed form is itself a meaningful equation, the checks of the claim say whether they also test the printed form
(Section 9), and where it is not, because a
free index on one side has no partner on the other, as in (2·30), (4·38), (4·50) and (5·26), the correction restores
the one index that makes the two sides agree [C:LORD-S2POT] [C:LORD-S3] [C:LORD-S4CONN] [C:LORD-S4XI]
[C:LORD-S4GAUGE] [C:LORD-S4AFF] [C:LORD-S4CURV] [C:LORD-S5GAUGE] [C:LORD-S5LIM] [C:LORD-S5POT] [C:LORD-S5EIN].

| Lord | as printed (Lord's symbols) | as it holds (this document) | derived in | claim |
|:--|:--|:--|:--|:--|
| (2·26) | the potential $A_{\rho\sigma\tau}$ symmetric in $\sigma\tau$ | skew in $\sigma\tau$: $A^{\rm BW}_{\rho\sigma\tau}=-A^{\rm BW}_{\rho\tau\sigma}$ | Section 4.4 | LORD-S2POT |
| (2·30) | last term with the index $\lambda$ | last term $-A_{[\rho\sigma]\mu}$, with the index $\mu$ | Section 4.4 | LORD-S2POT |
| (2·36) | $2(\partial_\nu B_{\mu\sigma\rho}-\partial_\mu B_{\nu\sigma\rho})$ | the opposite sign: $2(\partial_\mu B^{\rm BW}_{\nu\sigma\rho}-\partial_\nu B^{\rm BW}_{\mu\sigma\rho})$ | Section 4.4 | LORD-S2POT |
| (3·19) to (3·21) | without the coupling $f$ | $g_{\rm gr}j^{\rm BW}$ in the place of $j^{\rm BW}$; as printed they hold only for a coupling equal to 1 | Section 4.5 | LORD-S3 |
| (4·14) | first term with $\Gamma_a$; second term $L\,d_aL^{-1}$, without $(\Lambda^{-1})_a{}^b$ | $\Omega'_a=(\mathsf L^{-1})_a{}^b\big[\mathsf S_{\mathbf g}\Omega^{\rm sp}_b\mathsf S_{\mathbf g}^{-1}+(d_b\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}\big]$ | Section 5.4 | LORD-S4CONN |
| (4·16) | two factors $\Lambda^{-1}$; coefficient $1/g$; trace with $L\,d_aL^{-1}$ | three factors $\mathsf L^{-1}$; trace term $-\frac1{2g_{\rm gr}}\mathrm{tr}\big[\gamma_{bc}(x)(d'_a\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}\big]$, that is $-\frac1{4g}$ for Lord's $a_{abc}$ | Section 5.4 | LORD-S4CONN |
| (4·20) | $C_{ba}{}^e=g\,a_{ab}{}^e+\tfrac12\mathrm{tr}[(d_a\gamma_b)\gamma^e]$ | $\Xi_{ba}{}^e=g_{\rm gr}\omega_{ab}{}^e+\tfrac14\mathrm{tr}[(d_a\gamma_b)\gamma^e]$; for Lord's $a_{abc}$, $2g\,a_{ab}{}^e+\tfrac14\mathrm{tr}[\dots]$ | Section 5.5 | LORD-S4XI |
| (4·21), (4·23) | coefficient $\tfrac12$ of the trace; second term of (4·23) $\tfrac12\mathrm{tr}[\gamma_b{}^eL\,d_aL^{-1}]$ | coefficient $c_{\rm tr}=\tfrac14$; second term $2c_{\rm tr}(\mathsf L^{-1})_a{}^c\,\mathrm{tr}\big[\gamma_b{}^e(d_c\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}\big]$ | Section 5.5 | LORD-S4XI |
| (4·25) | the four terms with plus signs | minus signs, by (4·17); both forms give $D_e\epsilon_{abcd}=0$, because the four terms add up to 0 | Section 5.5 | LORD-S4XI |
| (4·31) | $+S\,d_aS^{-1}$ | $+(d_a\mathsf S)\mathsf S^{-1}$ | Section 5.7 | LORD-S4GAUGE |
| (4·32) | $-\tfrac1g\mathrm{tr}[\gamma_{bc}S\,d_aS^{-1}]$ | $-\tfrac1{2g_{\rm gr}}\mathrm{tr}[\gamma'_{bc}(d_a\mathsf S)\mathsf S^{-1}]$; for Lord's $a_{abc}$ the factor is $-\tfrac1{4g}$ | Section 5.7 | LORD-S4GAUGE |
| (4·37) | $d_ah_a{}^\rho$ | $d_aE_b{}^\rho$ | Section 5.8 | LORD-S4AFF |
| (4·38) | $D_av^\mu$ on the left | $D_av^\rho$ | Section 5.8 | LORD-S4AFF |
| (4·42) | first factor $(G^{-1})^\rho{}_\nu$ | $(\mathsf G^{-1})^\beta{}_\nu$, with the summed index $\beta$ | Section 5.8 | LORD-S4AFF |
| (4·43) | the middle member, the Christoffel symbol, without condition | the middle member holds only with zero torsion; the right-hand member holds in general | Section 5.8 | LORD-S4AFF |
| (4·47), (4·48) | the factor $\tfrac12$ | $\tfrac14$: $F_{\mu\nu}=\tfrac14R^{\rm Lo}_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}(x)$ | Section 5.9 | LORD-S4CURV |
| (4·50) | the torsion without the index $\alpha$ | $D_{(\tau}R^{\rm Lo}_{\mu\nu)\rho}{}^\sigma=-\mathbb T_{(\tau\mu}{}^\alpha R^{\rm Lo}_{\nu)\alpha\rho}{}^\sigma$ | Section 5.9 | LORD-S4CURV |
| (4·51) | minus signs on both terms of the right side | plus signs: $R^{\rm Lo}_{(\tau\mu\nu)}{}^\sigma=D_{(\tau}\mathbb T_{\mu\nu)}{}^\sigma+\mathbb T_{(\tau\mu}{}^\alpha\mathbb T_{\nu)\alpha}{}^\sigma$ | Section 5.9 | LORD-S4CURV |
| (5·2) | $C_{bae}=g\,a_{abe}$ | $\Xi_{bae}=g_{\rm gr}\omega_{abe}$; for Lord's $a_{abc}$, $C_{bae}=2g\,a_{abe}$ | Section 6.1 | LORD-S5GAUGE |
| (5·3) | $h_a{}^\rho=\delta_a{}^\rho+g\,a_a{}^\rho$ | $E_a{}^\rho=\delta_a{}^\rho+\tfrac12g_{\rm gr}a^{\rm BW}{}_a{}^\rho$, the form that gives Lord's (5·4) to (5·6) | Section 6.2 | LORD-S5LIM |
| (5·7) | first term $a_{b\mu}{}^\rho$ | $g_{\rm gr}\omega_{\mu b}{}^\rho$, whose first index is the direction of the derivative; $2g\,a_{\mu b}{}^\rho$ for Lord's $a_{abc}$ | Section 6.2 | LORD-S5LIM |
| (5·14) | $\partial_\nu$ in both derivative terms | $\partial_\nu$ in the first and $\partial_\mu$ in the second | Section 6.3 | LORD-S5POT |
| (5·16) | $A_{\nu\mu\rho}=2a_{\nu\mu\rho}+\partial_\nu C_{\mu\rho}$ | $A^{\rm BW}_{\nu\mu\rho}=-2\omega_{\nu\mu\rho}-\partial_\nu c^{\rm BW}_{\mu\rho}$; for Lord's $a_{abc}$ the first term is $-4a_{\nu\mu\rho}$ | Section 6.3 | LORD-S5POT |
| (5·21) | third and fourth terms of the bracket $g_{\nu\sigma}j_{\nu\rho}-g_{\nu\sigma}j_{\nu\rho}$, which cancel | $g_{\mu\rho}j^{\rm BW}_{\nu\sigma}-g_{\nu\rho}j^{\rm BW}_{\mu\sigma}+g_{\nu\sigma}j^{\rm BW}_{\mu\rho}-g_{\mu\sigma}j^{\rm BW}_{\nu\rho}$ | Section 6.5 | LORD-S5EIN |
| (5·26) | last term $D_\rho R_{\mu\sigma}$ | $D^\mu R^{\rm Lo}_{\mu\nu\rho\sigma}=D_\sigma R^{\rm Lo}_{\rho\nu}-D_\rho R^{\rm Lo}_{\sigma\nu}$ | Section 6.6 | LORD-S5EIN |

[Def] Five further points are not corrections of printed equations. (i) In (4·24) the equation is right, but Lord's
reason, $(d_a\gamma_b)\gamma_e=-\gamma_b\,d_a\gamma_e$, holds only under the trace, as shown in Section 5.5
[C:LORD-S4XI]. (ii) With (4·40) Lord takes the changes of the reference vectors in $\mathrm{SL}(4,\mathbb R)$; the law
of change holds for every invertible real matrix, so the general linear group suffices, as shown in Section 5.8
[C:LORD-S4AFF]. (iii) Lord's potential in (5·10) has the sign opposite to that of (2·6), a convention without
consequence [Def]. (iv) The Clifford relation of the point-dependent Dirac matrices needs Lord's Hermitian matrices
$\sigma^a(x)$ to form a frame of M31 at each point, while his text allows any linearly independent set; Section 3.5
proves this and Section 5.1 uses it [C:LORD-S4FRAME]. (v) Lord writes the first step of (4·26) to (4·28) as an
implication; it is an equivalence, as shown in Section 5.6 [C:LORD-S4FIELD].

# 3. Lord's Section 1: spinors, the Weyl representation and the changes of representation

Lord's first section collects the algebra of two-component spinors that the rest of the paper uses, and it names the
symmetry that Section 4 makes local: the group of changes of representation of the Dirac matrices [R:LORD-PAPER]. Each
equation is restated here in the symbols of the project and derived.

## 3.1 The Pauli matrices and their partners: (1·1) to (1·7)

[Def] Lord's equation (1·1) defines $\sigma^\mu=(1_2,\boldsymbol\sigma)$, $\bar\sigma^\mu=(1_2,-\boldsymbol\sigma)$ and
the matrix $\epsilon=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$; these are the matrices $\sigma^\mu$, $\bar\sigma^\mu$ and
$\mathsf E_{\rm LL}$ of Section 2.1, as the programs confirm [C:LORD-ASSOC-CHI].

$$\bar\sigma^\mu=-\mathsf E_{\rm LL}\,\sigma^{\mu\mathsf T}\,\mathsf E_{\rm LL}\tag*{(1·2)}$$

[C:LORD-S1ALG] *Derivation.* By fact (ii) of Section 2.1 the right-hand side is $\mathrm{adj}\,\sigma^\mu$. For any
$2\times2$ matrix, $\mathrm{adj}X=(\mathrm{tr}X)1_2-X$; so $\mathrm{adj}\,\sigma_0=\sigma_0$ and, the $\sigma_j$ being
traceless, $\mathrm{adj}\,\sigma_j=-\sigma_j$. Hence $\mathrm{adj}\,\sigma^\mu=\bar\sigma^\mu$ [Def]. Equation (1·2) thus
says that $\bar\sigma^\mu$ is the adjugate of $\sigma^\mu$; Section 5.1 uses it in this form, which, unlike the list
(1·1), makes sense for any Hermitian matrix.

$$\tfrac12\big(\sigma^\mu\bar\sigma^\nu+\sigma^\nu\bar\sigma^\mu\big)=\eta^{\mu\nu}1_2,\qquad
\tfrac12\big(\bar\sigma^\mu\sigma^\nu+\bar\sigma^\nu\sigma^\mu\big)=\eta^{\mu\nu}1_2\tag*{(1·3)}$$

[C:LORD-S1ALG] *Derivation.* Lord prints the first relation. Put $X=\sigma^\mu$ and $Y=\sigma^\nu$ in the polarized
identity $X\,\mathrm{adj}Y+Y\,\mathrm{adj}X=\mathrm{adj}Y\,X+\mathrm{adj}X\,Y=2N(X,Y)1_2$ of Section 2.1. Because
$\det(x^\mu\sigma_\mu)=\eta_{\mu\nu}x^\mu x^\nu$, the polarized determinant is $N(\sigma^\mu,\sigma^\nu)=\eta_{\mu\nu}$, whose
entries are those of $\eta^{\mu\nu}$; both relations follow [Def].

$$\sigma^{\mu\nu}=\tfrac12\big(\sigma^\mu\bar\sigma^\nu-\sigma^\nu\bar\sigma^\mu\big):\qquad
\sigma^{0j}=-\sigma_j,\qquad \sigma^{jk}=-i\,\mathrm{sgn}(j,k,l)\,\sigma_l\tag*{(1·4)}$$

[Def] The explicit forms follow from $\sigma_j\sigma_k=\delta_{jk}1_2+i\,\mathrm{sgn}(j,k,l)\sigma_l$; for example
$\sigma^{01}=\tfrac12(\sigma_0(-\sigma_1)-\sigma_1\sigma_0)=-\sigma_1$. The six matrices $\sigma^{\mu\nu}$ ($\mu<\nu$) are
traceless, and over the real numbers they span the traceless complex $2\times2$ matrices.

$$\big[\sigma^{\mu\nu},\sigma^{\rho\sigma}\big]=2\big(\eta^{\nu\sigma}\sigma^{\rho\mu}-\eta^{\mu\sigma}\sigma^{\rho\nu}
+\eta^{\mu\rho}\sigma^{\sigma\nu}-\eta^{\nu\rho}\sigma^{\sigma\mu}\big)\tag*{(1·5)}$$

[C:LORD-S1ALG] *Derivation.* Both sides are antisymmetric in $\mu\nu$ and in $\rho\sigma$, so it suffices to compare
them for $\mu<\nu$ and $\rho<\sigma$ with the explicit forms of (1·4) and $[\sigma_j,\sigma_k]=2i\,\mathrm{sgn}(j,k,l)\sigma_l$.
For example, for $(\mu\nu\rho\sigma)=(0102)$ the left side is $[-\sigma_1,-\sigma_2]=2i\sigma_3$ and the right side is
$2\eta^{00}\sigma^{21}=2\,(i\sigma_3)$ [Def]. The programs compare all 256 index combinations [C:LORD-S1ALG]. Lord concludes
that the matrices $\tfrac12\sigma^{\mu\nu}$ obey the commutation relations of the generators of the Lorentz group
[R:LORD-PAPER]; Section 3.2 shows which representation they generate.

[Def] **The dual.** For an antisymmetric tensor $Q_{\mu\nu}$ Lord defines the *dual* (1·6)
$$Q^\star_{\mu\nu}=\tfrac12\,i\,\epsilon_{\mu\nu\rho\sigma}Q^{\rho\sigma}\tag*{(1·6)}$$
[Def] which he writes with a bar over the pair of indices; the star is used here because the bar already marks
$\bar\sigma^\mu$ and the conjugate of a bi-quaternion. Because of the factor $i$ the dual of the dual is the tensor itself:
$\epsilon_{\mu\nu\rho\sigma}\epsilon^{\rho\sigma\alpha\beta}=-2(\delta^\alpha_\mu\delta^\beta_\nu-\delta^\beta_\mu\delta^\alpha_\nu)$ in
Minkowski space, so $(Q^\star)^\star_{\mu\nu}=-\tfrac14(-2)(2Q_{\mu\nu})=Q_{\mu\nu}$. A tensor with $Q^\star=Q$ is called
*self-dual* and one with $Q^\star=-Q$ *anti-self-dual* [Def].

$$\sigma_{\mu\nu}=\sigma^\star_{\mu\nu}\tag*{(1·7)}$$

[C:LORD-S1ALG] *Derivation.* With the indices lowered by $\eta$, $\sigma_{01}=\eta_{00}\eta_{11}\sigma^{01}=\sigma_1$, while
$\sigma^\star_{01}=\tfrac12i(\epsilon_{0123}\sigma^{23}+\epsilon_{0132}\sigma^{32})=i\sigma^{23}=i(-i\sigma_1)=\sigma_1$; the other
components are alike [Def]. The programs find the residual of (1·7) to be exactly zero, and that of the anti-self-dual
alternative $\sigma_{\mu\nu}=-\sigma^\star_{\mu\nu}$ to be $2.00$ [C:LORD-S1ALG].

## 3.2 Lorentz transformations of two-component spinors: (1·8)

Lord takes a Lorentz matrix $\Lambda_\mu{}^\nu$, with $\Lambda_\mu{}^\rho\Lambda_\tau{}^\sigma\eta_{\rho\sigma}=\eta_{\mu\tau}$,
and calls $L$ the unimodular $2\times2$ matrix that obeys $\Lambda_\nu{}^\mu L\sigma^\nu L^\dagger=\sigma^\mu$; a
two-component spinor $\phi$ changes into $L\phi$, and a spinor $\chi$ of the other kind into $(L^\dagger)^{-1}\chi$; he
notes that $-L$ is also a solution [R:LORD-PAPER]. In the symbols of the project the statement is the following.

[Def] **Proposition 3.1.** Let $\mathbf g$ be a unit bi-quaternion. Put $L=M_{\tilde{\mathbf g}}$ and
$\Lambda_\nu{}^\mu=[\mathsf L_{\rm LL}(\mathbf g)]_{\mu\nu}$ (Lord's upper index is the row). Then
$$\sum_\nu\big[\mathsf L_{\rm LL}(\mathbf g)\big]_{\mu\nu}\,M_{\tilde{\mathbf g}}\,\sigma^\nu M_{\tilde{\mathbf g}}^\dagger=\sigma^\mu ,\tag*{(1·8)}$$
[Def] Lord's $(L^\dagger)^{-1}$ is $M_{\mathbf g}$, so his $\phi$ is a left-handed and his $\chi$ a right-handed spinor of the
project, and $\Lambda_\mu{}^\rho\Lambda_\tau{}^\sigma\eta_{\rho\sigma}=\eta_{\mu\tau}$ is the statement
$\mathsf L_{\rm LL}(\mathbf g)^{\mathsf T}\eta\,\mathsf L_{\rm LL}(\mathbf g)=\eta$ of Section 2.1.

*Proof.* [Def] Write $\mathsf L=\mathsf L_{\rm LL}(\mathbf g)$. By facts (iii) and (iv) of Section 2.1,
$\mathrm{adj}(M_{\mathbf g}\sigma_\nu M_{\mathbf g}^\dagger)=\mathrm{adj}(M_{\mathbf g}^\dagger)\,\mathrm{adj}(\sigma_\nu)\,\mathrm{adj}(M_{\mathbf g})
=(M_{\mathbf g}^\dagger)^{-1}\eta_{\nu\nu}\sigma_\nu M_{\mathbf g}^{-1}=\eta_{\nu\nu}M_{\tilde{\mathbf g}}\sigma_\nu M_{\tilde{\mathbf g}}^\dagger$
(no sum over $\nu$), because $(M_{\mathbf g}^\dagger)^{-1}=M_{\tilde{\mathbf g}}$ and $M_{\mathbf g}^{-1}=M_{\tilde{\mathbf g}}^\dagger$. The same
adjugate, computed from $M_{\mathbf g}\sigma_\nu M_{\mathbf g}^\dagger=\sum_\rho[\mathsf L]_{\rho\nu}\sigma_\rho$, is
$\sum_\rho[\mathsf L]_{\rho\nu}\eta_{\rho\rho}\sigma_\rho$. Hence
$$M_{\tilde{\mathbf g}}\sigma_\nu M_{\tilde{\mathbf g}}^\dagger=\sum_\rho[\eta\mathsf L\eta]_{\rho\nu}\,\sigma_\rho,\qquad
\mathsf L_{\rm LL}(\tilde{\mathbf g})=\eta\,\mathsf L_{\rm LL}(\mathbf g)\,\eta=\big(\mathsf L_{\rm LL}(\mathbf g)^{\mathsf T}\big)^{-1},$$
[Def] the last equality because $\mathsf L^{\mathsf T}(\eta\mathsf L\eta)=(\mathsf L^{\mathsf T}\eta\mathsf L)\eta=\eta^2=1_4$. Multiplying
by $[\mathsf L]_{\mu\nu}$, summing over $\nu$ and using $[(\mathsf L^{\mathsf T})^{-1}]_{\rho\nu}=[\mathsf L^{-1}]_{\nu\rho}$ gives
$\sum_\rho[\mathsf L\mathsf L^{-1}]_{\mu\rho}\sigma_\rho=\sigma_\mu$, which is (1·8) since $\sigma^\mu=\sigma_\mu$. $\blacksquare$

The programs confirm that Lord's Lorentz matrix for $L=M_{\tilde{\mathbf g}}$ is $\mathsf L_{\rm LL}(\mathbf g)$
[C:LORD-ASSOC-GRP]. Since $-\mathbf g$ has the same Lorentz matrix as $\mathbf g$, Lord's remark that $-L$ is also a
solution is the statement that $\mathbf g\mapsto\mathsf L_{\rm LL}(\mathbf g)$ is two-to-one (Section 2.1) [Def].

**The generators.** Lord writes an infinitesimal Lorentz matrix as $\Lambda_\mu{}^\nu=\delta_\mu^\nu+\eta^{\nu\rho}\lambda_{\rho\mu}$
with $\lambda_{\rho\mu}=-\lambda_{\mu\rho}$ small, and finds $L=1_2+\tfrac14\lambda_{\mu\nu}\sigma^{\mu\nu}$ [R:LORD-PAPER]. The
project never writes $\lambda$ with indices, so these parameters are written $\theta_{\mu\nu}$ here.

$$L=1_2+\tfrac14\,\theta_{\mu\nu}\,\sigma^{\mu\nu}\quad\text{solves (1·8) to first order in }\theta\tag*{(1·8)}$$

[C:LORD-S1GEN] *Derivation.* [Def] First, from (1·3) in the forms $\bar\sigma^\beta\sigma^\mu=2\eta^{\beta\mu}1_2-\bar\sigma^\mu\sigma^\beta$
and $\sigma^\mu\bar\sigma^\beta=2\eta^{\mu\beta}1_2-\sigma^\beta\bar\sigma^\mu$, and from
$(\sigma^{\alpha\beta})^\dagger=\tfrac12(\bar\sigma^\beta\sigma^\alpha-\bar\sigma^\alpha\sigma^\beta)$, one finds
$$\sigma^{\alpha\beta}\sigma^\mu+\sigma^\mu(\sigma^{\alpha\beta})^\dagger=2\big(\eta^{\beta\mu}\sigma^\alpha-\eta^{\alpha\mu}\sigma^\beta\big):$$
[Def] the four products of three matrices that remain after the substitutions cancel in pairs. Now put $L=1_2+X$ with
$X$ small. To first order, (1·8) reads $X\sigma^\mu+\sigma^\mu X^\dagger=-\eta^{\mu\rho}\theta_{\rho\nu}\sigma^\nu$. For
$X=\tfrac14\theta_{\alpha\beta}\sigma^{\alpha\beta}$ the identity gives
$X\sigma^\mu+\sigma^\mu X^\dagger=\tfrac12\theta_{\alpha\beta}(\eta^{\beta\mu}\sigma^\alpha-\eta^{\alpha\mu}\sigma^\beta)
=\theta_{\alpha\beta}\eta^{\beta\mu}\sigma^\alpha$, and the antisymmetry of $\theta$ turns the right-hand side into the
same expression, $-\eta^{\mu\rho}\theta_{\rho\nu}\sigma^\nu=\theta_{\nu\rho}\eta^{\rho\mu}\sigma^\nu$ [Def]. The programs
confirm the coefficient $+\tfrac14$: with $-\tfrac14$ the first-order residual is of order one [C:LORD-S1GEN]. In the
project's language: for a *pure* bi-quaternion $\mathbf u$ (one with $\xi_0=0$) the unit bi-quaternions
$\mathbf g=\mathbf e_0+t\mathbf u+O(t^2)$ have $M_{\rm LL}(\tilde{\mathbf u})=\tfrac14\theta_{\mu\nu}\sigma^{\mu\nu}$ with
$\theta_{\rho\nu}=\eta_{\rho\rho}\,d[\mathsf L_{\rm LL}(\mathbf g)]_{\rho\nu}/dt$ at $t=0$ [C:LORD-ASSOC-GRP]. Lord's
$\tfrac12\sigma^{\mu\nu}$ are therefore the generators of the left-handed representation [Def].

## 3.3 Dirac spinors in the Weyl representation: (1·9) to (1·17)

A Dirac spinor of Lord has the four components $\psi=\begin{pmatrix}\phi\\ \chi\end{pmatrix}$, with indices
written as capital Latin letters, $\psi_A$ [R:LORD-PAPER]. His Dirac matrices are

$$\gamma^\mu=\begin{pmatrix}0&\sigma^\mu\\ \bar\sigma^\mu&0\end{pmatrix}=\gamma^\mu_{\rm LL},\qquad
\gamma^5=\begin{pmatrix}1_2&0\\0&-1_2\end{pmatrix}=-\gamma^{\rm ch}_{\rm LL}\tag*{(1·9)}$$

[C:LORD-ASSOC-CHI] The Dirac matrices are the same as the project's, and Lord's chirality matrix has the opposite sign;
an upper component ($\phi$) has $\gamma^5=+1$ in Lord's convention and $\gamma^{\rm ch}_{\rm LL}=-1$ in the project's.

$$\tfrac12\{\gamma^\mu,\gamma^\nu\}=\eta^{\mu\nu}1_4,\qquad \gamma^\mu\gamma^5+\gamma^5\gamma^\mu=0,\qquad (\gamma^5)^2=1_4
\tag*{(1·10)--(1·12)}$$

[C:LORD-S1ALG] *Derivation.* Multiplying the blocks, $\gamma^\mu\gamma^\nu=\mathrm{diag}(\sigma^\mu\bar\sigma^\nu,\bar\sigma^\mu\sigma^\nu)$,
and (1·3) gives (1·10). The matrix $\gamma^5$ is block diagonal with blocks $\pm1_2$ and each $\gamma^\mu$ has only
off-diagonal blocks, which gives (1·11) and (1·12) [Def].

$$\gamma^5=-i\gamma^0\gamma^1\gamma^2\gamma^3=-\tfrac1{24}\,i\,\epsilon_{\mu\nu\rho\sigma}\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma\tag*{(1·13)}$$

[C:LORD-S1ALG] *Derivation.* The first form is $-\gamma^{\rm ch}_{\rm LL}$ by the definition of $\gamma^{\rm ch}_{\rm LL}$.
In the sum, only terms with four different indices survive; if $(\mu\nu\rho\sigma)$ is a permutation of $(0123)$ with
sign $s$, then $\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma=s\,\gamma^0\gamma^1\gamma^2\gamma^3$ (distinct Dirac matrices
anticommute) and $\epsilon_{\mu\nu\rho\sigma}=s$; the 24 permutations give $24\gamma^0\gamma^1\gamma^2\gamma^3$ [Def].

$$C\gamma^\mu C^{-1}=-\gamma^{\mu\mathsf T},\qquad C=\begin{pmatrix}\mathsf E_{\rm LL}&0\\0&-\mathsf E_{\rm LL}\end{pmatrix}=C_{\rm LL}=i\gamma^2_{\rm LL}\gamma^0_{\rm LL}\tag*{(1·14)}$$

[C:LORD-S1ALG] [C:LORD-ASSOC-CHI] *Derivation.* Since $\mathsf E_{\rm LL}^{-1}=-\mathsf E_{\rm LL}$, the upper-right block of
$C\gamma^\mu C^{-1}$ is $\mathsf E_{\rm LL}\sigma^\mu\mathsf E_{\rm LL}$ and the lower-left block is
$\mathsf E_{\rm LL}\bar\sigma^\mu\mathsf E_{\rm LL}$. The transpose of (1·2) gives
$\bar\sigma^{\mu\mathsf T}=-\mathsf E_{\rm LL}\sigma^\mu\mathsf E_{\rm LL}$, and solving (1·2) for $\sigma^{\mu\mathsf T}$ gives
$\sigma^{\mu\mathsf T}=-\mathsf E_{\rm LL}\bar\sigma^\mu\mathsf E_{\rm LL}$; these are the blocks of $-\gamma^{\mu\mathsf T}$. Finally
$\gamma^2_{\rm LL}\gamma^0_{\rm LL}=\mathrm{diag}(\sigma_2,-\sigma_2)$, so $i\gamma^2_{\rm LL}\gamma^0_{\rm LL}=\mathrm{diag}(\mathsf E_{\rm LL},-\mathsf E_{\rm LL})$
[Def]. Lord's charge-conjugation matrix is therefore the matrix $C_{\rm LL}$ of the project, with no change of sign.

$$\gamma^{\mu\nu}=\tfrac12\big(\gamma^\mu\gamma^\nu-\gamma^\nu\gamma^\mu\big)=\begin{pmatrix}\sigma^{\mu\nu}&0\\0&-(\sigma^{\mu\nu})^\dagger\end{pmatrix}\tag*{(1·15)}$$

[C:LORD-S1ALG] *Derivation.* From the block product above, the lower block of $\gamma^{\mu\nu}$ is
$\tfrac12(\bar\sigma^\mu\sigma^\nu-\bar\sigma^\nu\sigma^\mu)$, and the Hermitian conjugate of (1·4) is
$(\sigma^{\mu\nu})^\dagger=\tfrac12(\bar\sigma^\nu\sigma^\mu-\bar\sigma^\mu\sigma^\nu)$ [Def]. Consequently the matrices
$\tfrac12\gamma^{\mu\nu}$ generate the transformation of Dirac spinors, and the $4\times4$ form of $L$ is
$\mathrm{diag}(L,(L^\dagger)^{-1})$ [R:LORD-PAPER]. For $L=M_{\tilde{\mathbf g}}$ this matrix is
$\mathrm{diag}(M_{\tilde{\mathbf g}},M_{\mathbf g})=\mathsf S_{\rm LL}(\mathbf g)$, the spinor matrix of the project
[C:LORD-ASSOC-GRP].

$$\sum_\nu\Lambda_\nu{}^\mu\,\mathsf S_{\rm LL}(\mathbf g)\,\gamma^\nu\,\mathsf S_{\rm LL}(\mathbf g)^{-1}=\gamma^\mu,
\quad\text{that is}\quad \mathsf S_{\rm LL}(\mathbf g)^{-1}\gamma^\mu\mathsf S_{\rm LL}(\mathbf g)=\sum_\nu[\mathsf L_{\rm LL}(\mathbf g)]_{\mu\nu}\gamma^\nu\tag*{(1·16)}$$

[Def] *Derivation.* The upper-right block of $\mathsf S_{\rm LL}(\mathbf g)\gamma^\nu\mathsf S_{\rm LL}(\mathbf g)^{-1}$ is
$X^\nu=M_{\tilde{\mathbf g}}\sigma^\nu M_{\mathbf g}^{-1}=M_{\tilde{\mathbf g}}\sigma^\nu M_{\tilde{\mathbf g}}^\dagger$, and the
lower-left block is $M_{\mathbf g}\bar\sigma^\nu M_{\tilde{\mathbf g}}^{-1}=\mathrm{adj}(M_{\tilde{\mathbf g}}^\dagger)\,\mathrm{adj}(\sigma^\nu)\,\mathrm{adj}(M_{\tilde{\mathbf g}})=\mathrm{adj}\,X^\nu$.
In the proof of Proposition 3.1, $X^\nu=\sum_\rho[\mathsf L_{\rm LL}(\tilde{\mathbf g})]_{\rho\nu}\sigma^\rho$, and the
adjugate is linear, so $\mathsf S_{\rm LL}(\mathbf g)\gamma^\nu\mathsf S_{\rm LL}(\mathbf g)^{-1}=\sum_\rho[(\mathsf L^{\mathsf T})^{-1}]_{\rho\nu}\gamma^\rho
=\sum_\rho[\mathsf L^{-1}]_{\nu\rho}\gamma^\rho$, with $\mathsf L=\mathsf L_{\rm LL}(\mathbf g)$; both forms of (1·16) follow [Def].
The second form is the theorem of the project that the spinor matrix turns the Dirac matrices by the Lorentz matrix.

$$\gamma^5\gamma_{\mu\nu}=\gamma_{\mu\nu}\gamma^5=\gamma^\star_{\mu\nu}\tag*{(1·17)}$$

[C:LORD-S1ALG] *Derivation.* By (1·15) with lowered indices, $\gamma_{\mu\nu}=\mathrm{diag}(\sigma_{\mu\nu},-\sigma_{\mu\nu}^\dagger)$.
Taking the dual block by block and using (1·7) together with $(\tfrac12i\epsilon_{\mu\nu\rho\sigma}\sigma^{\rho\sigma})^\dagger=-\tfrac12i\epsilon_{\mu\nu\rho\sigma}\sigma^{\rho\sigma\dagger}$
gives $\gamma^\star_{\mu\nu}=\mathrm{diag}(\sigma_{\mu\nu},\sigma_{\mu\nu}^\dagger)$, which is also $\gamma^5\gamma_{\mu\nu}$ and
$\gamma_{\mu\nu}\gamma^5$ [Def]. (Lord writes $\gamma_5$ and $\gamma^5$ for the same matrix.)

## 3.4 The Bargmann-Wigner equations: (1·18) to (1·20)

[Def] The *Bargmann-Wigner (BW) equations* describe a free field of spin $s$ and mass $m$ by a Dirac spinor of rank
$2s$, $\psi^{\rm BW}_{A_1A_2\dots A_{2s}}$, completely symmetric in its indices, which obeys in each index the Dirac
equation [R:LORD-PAPER]:
$$\gamma^{\mu}{}_{A_1}{}^{E}\,\partial_\mu\psi^{\rm BW}_{EA_2\dots A_{2s}}=m\,\psi^{\rm BW}_{A_1A_2\dots A_{2s}},\tag*{(1·18)}$$
[Def] where $\gamma^{\mu}{}_{A}{}^{E}$ is the entry of $\gamma^\mu$ in row $A$ and column $E$, and the repeated index $E$
is summed. When $m=0$ Lord adds the condition
$$\gamma^5{}_{A_1}{}^{E}\,\psi^{\rm BW}_{EA_2\dots A_{2s}}=\psi^{\rm BW}_{A_1A_2\dots A_{2s}},\tag*{(1·19)}$$
[Def] so that every index of a massless BW spinor is an upper (left-handed) index: the field is a symmetric
two-component spinor of rank $2s$ [R:LORD-PAPER]. For spin zero Lord uses a skew-symmetric spinor of rank 2 with the
equation of spin 1, and remarks that the massless spin-0 equation does not fit the scheme [R:LORD-PAPER].

[Def] **Lorentz invariance (1·20).** Under $\psi^{\rm BW}\to L\cdots L\,\psi^{\rm BW}$ (one factor on each index),
$\gamma^\mu\to\gamma^\mu$ and $\partial_\mu\to(\Lambda^{-1})_\mu{}^\nu\partial_\nu$ the equations keep their form
[R:LORD-PAPER]. In the project's symbols the factor is $\mathsf S_{\rm LL}(\mathbf g)$, and
$(\Lambda^{-1})_\mu{}^\nu=[\mathsf L^{-1}]_{\nu\mu}$ is the entry in row $\nu$ and column $\mu$ of the inverse matrix; this
reading of Lord's inverse is used throughout. The proof: in the first index,
$\gamma^\mu[\mathsf L^{-1}]_{\nu\mu}\partial_\nu(\mathsf S\psi)=\mathsf S\,(\mathsf S^{-1}\gamma^\mu\mathsf S)[\mathsf L^{-1}]_{\nu\mu}\partial_\nu\psi
=\mathsf S\,[\mathsf L]_{\mu\rho}[\mathsf L^{-1}]_{\nu\mu}\gamma^\rho\partial_\nu\psi=\mathsf S\gamma^\nu\partial_\nu\psi$ by the
second form of (1·16) [Def].

## 3.5 The group of changes of representation: (1·21) to (1·23)

[Def] Lord's second group of invariance (1·21) changes the representation of the Dirac matrices: for an invertible
constant $4\times4$ matrix $\mathsf S^{\rm Lo}$,
$$\psi^{\rm BW}\to\mathsf S^{\rm Lo}\cdots\mathsf S^{\rm Lo}\psi^{\rm BW},\qquad \gamma_\mu\to\mathsf S^{\rm Lo}\gamma_\mu(\mathsf S^{\rm Lo})^{-1},\qquad
\gamma^5\to\mathsf S^{\rm Lo}\gamma^5(\mathsf S^{\rm Lo})^{-1},\qquad \partial_\mu\to\partial_\mu .\tag*{(1·21)}$$
[Def] The equations (1·18) and (1·19) keep their form, because
$\mathsf S^{\rm Lo}\gamma^\mu(\mathsf S^{\rm Lo})^{-1}\partial_\mu\mathsf S^{\rm Lo}\psi=\mathsf S^{\rm Lo}\gamma^\mu\partial_\mu\psi$. Lord calls
the group $\mathrm{SL}(4,\mathbb C)$; the scale of $\mathsf S^{\rm Lo}$ cancels in these relations [R:LORD-PAPER]. Unlike
(1·20), this change leaves the coordinates alone: it changes only the *matrices* used to write the equations.

Lord keeps only the subgroup that preserves the block form of the Weyl representation: for a unimodular $2\times2$
matrix $S$, $\sigma^\mu\to S\sigma^\mu S^\dagger$, $\phi\to S\phi$, $\chi\to(S^\dagger)^{-1}\chi$ (1·22); the
relation $\epsilon S=(S^{\mathsf T})^{-1}\epsilon$; and the resulting change of $\bar\sigma^\mu$ (1·23)
[R:LORD-PAPER]. [Def] By Theorem 2.1, and because $\mathbf h\mapsto\tilde{\mathbf h}$ maps the unit bi-quaternions
one-to-one onto themselves, every unimodular $S$ is $M_{\tilde{\mathbf h}}$ for exactly one unit bi-quaternion
$\mathbf h$, and then $(S^\dagger)^{-1}=M_{\mathbf h}$ and $S^{-1}=M_{\mathbf h}^\dagger$. In the project's symbols:
$$\sigma^\mu\to M_{\tilde{\mathbf h}}\,\sigma^\mu M_{\tilde{\mathbf h}}^\dagger,\qquad \phi\to M_{\tilde{\mathbf h}}\,\phi,\qquad
\chi\to M_{\mathbf h}\,\chi ,\tag*{(1·22)}$$
$$\mathsf E_{\rm LL}S=(S^{\mathsf T})^{-1}\mathsf E_{\rm LL}\ \text{ for }\det S=1,\qquad
\bar\sigma^\mu\to M_{\mathbf h}\,\bar\sigma^\mu M_{\mathbf h}^\dagger .\tag*{(1·23)}$$

[C:LORD-S1ALG] *Derivation.* For $\det S=1$, fact (iv) and fact (ii) of Section 2.1 give
$S^{-1}=\mathrm{adj}S=-\mathsf E_{\rm LL}S^{\mathsf T}\mathsf E_{\rm LL}$; the transpose of this relation is
$(S^{-1})^{\mathsf T}=-\mathsf E_{\rm LL}S\,\mathsf E_{\rm LL}$, and multiplying on the right by $\mathsf E_{\rm LL}$, with
$\mathsf E_{\rm LL}^2=-1_2$, gives the first relation of (1·23) [Def]. Lord keeps (1·2) as the *definition* of
$\bar\sigma^\mu$ for the new matrices, so $\bar\sigma^\mu=\mathrm{adj}\,\sigma^\mu$ changes into
$\mathrm{adj}(S\sigma^\mu S^\dagger)=\mathrm{adj}(S^\dagger)\,\mathrm{adj}(\sigma^\mu)\,\mathrm{adj}(S)=(S^\dagger)^{-1}\bar\sigma^\mu S^{-1}
=M_{\mathbf h}\bar\sigma^\mu M_{\mathbf h}^\dagger$ [Def]. The matrices $\sigma^\mu$ thus change like the points of M31 under
$\tilde{\mathbf h}$, and the matrices $\bar\sigma^\mu$ like the points of M31 under $\mathbf h$. In $4\times4$ form the change is $\mathrm{diag}(S,(S^\dagger)^{-1})$, it maps $\gamma^\mu$ to
$\mathrm{diag}(S,(S^\dagger)^{-1})\,\gamma^\mu\,\mathrm{diag}(S^{-1},S^\dagger)$, and it leaves $\gamma^5$ unchanged
[C:LORD-S4GAUGE]. With $S=M_{\tilde{\mathbf h}}$ for a unit bi-quaternion $\mathbf h$ it is the spinor matrix
$\mathsf S_{\rm LL}(\mathbf h)$, and the new $\sigma^\mu$ are the matrices of the frame $\tilde{\mathbf h}\mathbf f_\mu\tilde{\mathbf h}^\dagger$
of M31 (Section 7) [C:LORD-ASSOC-SIG].

**A condition that Lord leaves implicit.** Lord writes that after the change the $\sigma^\mu$ "can be any linearly
independent set" of four Hermitian matrices, and that all the properties discussed are unaltered [R:LORD-PAPER]. The
properties hold for the images $S\sigma^\mu S^\dagger$, but not for an arbitrary set.

[Def] **Proposition 3.2.** Let $\sigma^a$, $a=0,\dots,3$, be any four Hermitian $2\times2$ matrices, let
$\bar\sigma^a=\mathrm{adj}\,\sigma^a$ as in (1·2), and let $\gamma^a$ be built from them by the block form (1·9). Then
$$\{\gamma^a,\gamma^b\}=2N(\sigma^a,\sigma^b)\,1_4 ,$$
[Def] so the Clifford relation (1·10) holds exactly when $N(\sigma^a,\sigma^b)=\eta^{ab}$, that is when the points of M31
with matrices $\sigma^a$ form a frame. *Proof.* The block product gives
$\gamma^a\gamma^b+\gamma^b\gamma^a=\mathrm{diag}(\sigma^a\mathrm{adj}\sigma^b+\sigma^b\mathrm{adj}\sigma^a,\ \mathrm{adj}\sigma^a\sigma^b+\mathrm{adj}\sigma^b\sigma^a)$,
and the polarized identity of Section 2.1 turns both blocks into $2N(\sigma^a,\sigma^b)1_2$. $\blacksquare$

The programs confirm both halves: for the images $S\sigma^aS^\dagger$ the anticommutator is $2\eta^{ab}$ to rounding,
while for four random Hermitian matrices it equals $2N(\sigma^a,\sigma^b)$, which differs from $2\eta^{ab}$ by an amount
of order one [C:LORD-S4FRAME]. A unimodular $S$ keeps the determinant, hence $N$, so the images of a frame are a frame
[Def]. Every later step of Lord's Section 4 that uses the constant metric $\eta_{ab}$ (for example (4·24)) needs this
condition; it is satisfied by Lord's construction (4·2), where the $\sigma^a(x)$ are images of the matrices (1·1).

Lord adds that the generators of this $4\times4$ change can be taken to be $\tfrac12\gamma^{\mu\nu}$, but that these
matrices themselves change under the group, so that a *fixed* representation of the Dirac algebra would be better for
them [R:LORD-PAPER]. The project follows this advice: its generators are the constant matrices $\gamma^{\mu\nu}$ built
from $\gamma^\mu_{\rm LL}$ (Section 2.1).

## 3.6 The difficulty with minimal coupling: (1·24) to (1·26)

Lord recalls a known difficulty [R:LORD-PAPER]. For a massive field of spin $s\ge1$ one may write (1·18) with the
derivative acting on any of the $2s$ indices; these forms are equivalent for free fields. If the derivative
$\partial_\mu$ is replaced in all of them by the gauge-covariant derivative $D_\mu=\partial_\mu-ie_{\rm em}A^{\rm em}_\mu$, whose
components do not commute, the set of equations implies (1·24)
$$e_{\rm em}f^{\rm em}_{\mu\nu}\,\gamma^{\mu}{}_{C}{}^{A_1}\gamma^{\nu}{}_{C'}{}^{A_2}\,\psi^{\rm BW}_{A_1A_2\dots A_{2s}}=0,\qquad
f^{\rm em}_{\mu\nu}=\partial_\mu A^{\rm em}_\nu-\partial_\nu A^{\rm em}_\mu ,\tag*{(1·24)}$$
[R:LORD-PAPER] a relation between the electromagnetic field and the spin-$s$ field that holds whatever the strength of
the coupling, which Lord regards as unphysical. He avoids it by applying minimal coupling not to the individual
equations but to their sum over the positions of the derivative; for spin 0 and spin 1 this is the Kemmer form (1·25)
$$\tfrac12\big(\gamma^{\mu}{}_{A}{}^{E}D_\mu\psi^{\rm BW}_{EB}+\gamma^{\mu}{}_{B}{}^{E}D_\mu\psi^{\rm BW}_{AE}\big)=m\,\psi^{\rm BW}_{AB},\tag*{(1·25)}$$
[R:LORD-PAPER] which for free fields ($D_\mu\to\partial_\mu$) is equivalent to (1·18) because
$(\gamma^\mu\otimes1_4-1_4\otimes\gamma^\mu)(\gamma^\nu\otimes1_4+1_4\otimes\gamma^\nu)\partial_\mu\partial_\nu=0$: the product
of the two brackets is $\gamma^\mu\gamma^\nu\otimes1_4-1_4\otimes\gamma^\mu\gamma^\nu+\gamma^\mu\otimes\gamma^\nu-\gamma^\nu\otimes\gamma^\mu$,
and each pair of terms gives zero against the symmetric $\partial_\mu\partial_\nu$ by (1·10) [Def]. Applying
$(\gamma^\mu\otimes1_4-1_4\otimes\gamma^\mu)\partial_\mu$ to (1·25) then gives $m$ times the difference of the two equations
with one index each, so the equivalence needs $m\neq0$ [Def]. For massless fields he
uses (1·26), the derivative of the sum of the permuted equations together with (1·19), and notes that it implies the
BW equation $\gamma^{\mu}{}_{A_1}{}^{E}D_\mu\psi^{\rm BW}_{EA_2\dots A_{2s}}=0$ because $\gamma_\mu\gamma^5=-\gamma^5\gamma_\mu$
and the indices are symmetric [R:LORD-PAPER]. This is the prescription used in Section 4 with the more general
derivatives $D_a$; the project quotes (1·24) to (1·26) without checking them by a program, because the argument of
Section 4 does not depend on them (NOT COMPUTED).

# 4. Lord's Sections 2 and 3: the massless spin-2 field, its potentials and its source

Sections 2 and 3 of the paper prepare the ground. They write the massless Bargmann-Wigner equations of spin 1 and spin
2 as equations for tensors, introduce potentials for the spin-2 field, and show which form a source (a "current") must
have for potentials to exist when the field interacts [R:LORD-PAPER]. Section 5 of the paper (Section 6 here) shows
that the curvature of Section 4 has exactly this form. In this part matrices act on Dirac spinors in Lord's Weyl
representation, that is with $\gamma^\mu=\gamma^\mu_{\rm LL}$, $C=C_{\rm LL}$ and $\gamma^5=-\gamma^{\rm ch}_{\rm LL}$
(Section 3.3); the suffix LL is dropped. The checks of Lord's Section 2 that concern the spinor-tensor correspondence
(Sections 4.1 to 4.3 here) were made in Python and Rust; those of the potentials (Section 4.4) in Python and in the
Wolfram Language [C:LORD-S2BW] [C:LORD-S2POT].

## 4.1 Spin 1 and Maxwell's equations: (2·1) to (2·6)

[Def] A $4\times4$ matrix $\psi^{\rm BW}$ with entries $\psi^{\rm BW}_{AB}$ represents a massless BW field of spin 1: it
is symmetric, and $\gamma^5\psi^{\rm BW}=\psi^{\rm BW}$ by (1·19). Lord writes it with a complex antisymmetric tensor
$\psi_{\mu\nu}$ [R:LORD-PAPER]:
$$\psi^{\rm BW}=\tfrac12\,\psi^{\mu\nu}\gamma_{\mu\nu}C^{-1},\qquad
\psi_{\mu\nu}=-\tfrac14\,\mathrm{tr}\big(C\gamma_{\mu\nu}\psi^{\rm BW}\big),\tag*{(2·1)}$$
[C:LORD-S2BW] where $\psi^{\mu\nu}$ is self-dual, $\psi^\star=\psi$. *Derivation.* [Def] From (1·14),
$C^{\mathsf T}=-C=C^{-1}$ and $\gamma_{\mu\nu}^{\mathsf T}=-C\gamma_{\mu\nu}C^{-1}$, so $(\gamma_{\mu\nu}C^{-1})^{\mathsf T}=\gamma_{\mu\nu}C^{-1}$:
each $\gamma_{\mu\nu}C^{-1}$ is a symmetric matrix. By (1·17), $\gamma^5\gamma_{\mu\nu}C^{-1}=\gamma^\star_{\mu\nu}C^{-1}$, and
$\psi^{\mu\nu}\gamma^\star_{\mu\nu}=(\psi^\star)^{\mu\nu}\gamma_{\mu\nu}$, so $\gamma^5\psi^{\rm BW}=\psi^{\rm BW}$ exactly when
$\psi^{\mu\nu}$ is self-dual. The inverse formula follows from
$\mathrm{tr}(\gamma_{\mu\nu}\gamma_{\alpha\beta})=-4(\eta_{\mu\alpha}\eta_{\nu\beta}-\eta_{\mu\beta}\eta_{\nu\alpha})$. Self-dual
tensors have three complex components, the number of components of a symmetric two-component spinor of rank 2 [Def].
The programs confirm the symmetry, the chirality, the inversion and the dimension 3 [C:LORD-S2BW].

[Def] The BW equation of spin 1, $\gamma^\mu{}_A{}^E\partial_\mu\psi^{\rm BW}_{EB}=0$, then reads
$$\partial^\mu\psi_{\mu\nu}=0 ,\tag*{(2·2)}$$
[C:LORD-S2BW] and the programs confirm that the two systems of equations have the same solutions (their matrices of
coefficients have the same rank, and so has the matrix of both together). [Def] Writing
$\psi_{\mu\nu}=f^{\rm em}_{\mu\nu}+f^{{\rm em}\star}_{\mu\nu}$ with a real antisymmetric $f^{\rm em}_{\mu\nu}$ (the dual of a
real tensor is imaginary, because of the factor $i$ in (1·6)), the real and imaginary parts of (2·2) are Maxwell's
equations without sources [R:LORD-PAPER]:
$$\partial^\mu f^{\rm em}_{\mu\nu}=0,\qquad
\partial_\mu f^{\rm em}_{\rho\sigma}+\partial_\rho f^{\rm em}_{\sigma\mu}+\partial_\sigma f^{\rm em}_{\mu\rho}=0 .\tag*{(2·3), (2·4)}$$
[C:LORD-S2BW] The second form is the imaginary part because, for any tensor $Q_{\mu\nu}$ antisymmetric in its two
indices, $\partial^\mu Q^\star_{\mu\nu}=\tfrac12i\epsilon_{\mu\nu\alpha\beta}\partial^\mu Q^{\alpha\beta}$ is, up to a nonzero
factor and the contraction with $\epsilon$, the sum of the three cyclic derivatives of $Q$ [Def]. In the presence of
charged matter only the first equation changes, $\partial^\mu f^{\rm em}_{\mu\nu}=e_{\rm em}j^{\rm em}_\nu$ (2·5); the
second still holds and implies potentials, $f^{\rm em}_{\mu\nu}=\partial_\mu A^{\rm em}_\nu-\partial_\nu A^{\rm em}_\mu$ (2·6)
[R:LORD-PAPER]. Lord's point is that for spin 2 the two halves are the *same* equation, so that both change under an
interaction, and potentials are harder to define [R:LORD-PAPER].

## 4.2 Spin 2: (2·7) to (2·17)

[Def] A completely symmetric BW spinor of rank 4 with (1·19) in each index is represented by a complex tensor
$\psi_{\mu\nu\rho\sigma}$ [R:LORD-PAPER]:
$$\psi^{\rm BW}_{ABCD}=\tfrac14\,\psi_{\mu\nu\rho\sigma}(\gamma^{\mu\nu}C^{-1})_{AB}(\gamma^{\rho\sigma}C^{-1})_{CD},\qquad
\psi_{\mu\nu\rho\sigma}=\tfrac1{16}\,\psi^{\rm BW}_{ABCD}(C\gamma_{\mu\nu})_{AB}(C\gamma_{\rho\sigma})_{CD},\tag*{(2·7)}$$
[C:LORD-S2BW] where repeated capital indices are summed. The tensor has the following symmetries:
$$\begin{gathered}\psi_{\mu\nu\rho\sigma}=\psi_{\rho\sigma\mu\nu}=-\psi_{\mu\nu\sigma\rho},\qquad
\psi_{\mu\nu\rho\sigma}=\psi^\star_{\mu\nu\rho\sigma}=\psi_{\mu\nu}{}^\star{}_{\rho\sigma},\\
\psi^\mu{}_{\nu\rho\mu}=0,\qquad \psi_{\mu\nu\rho\sigma}+\psi_{\nu\rho\mu\sigma}+\psi_{\rho\mu\nu\sigma}=0 ,\end{gathered}
\tag*{(2·8), (2·9), (2·13), (2·14)}$$
[C:LORD-S2BW] where $\psi^\star$ dualizes the first pair of indices and $\psi_{\mu\nu}{}^\star{}_{\rho\sigma}$ the second.
*Derivation.* [Def] The pair symmetry comes from the symmetry of $\psi^{\rm BW}_{ABCD}$ under the exchange of the pair
$AB$ with $CD$; self-duality in each pair, from (1·19) and (1·17), as for spin 1. The trace (2·13) is Lord's (2·10) to
(2·12): using the symmetry of $\psi^{\rm BW}$ and (1·19), the trace becomes a multiple of
$\gamma^\mu\gamma_{\alpha\beta}\gamma_\mu$, which is identically zero, because $\gamma^\mu\gamma^\alpha\gamma^\beta\gamma_\mu=4\eta^{\alpha\beta}1_4$ in four
dimensions. Given (2·9), the trace condition is equivalent to the cyclic symmetry (2·14), and because of (2·8) the
cyclic symmetry is a single condition, Lord's (2·15): $\psi_{0123}+\psi_{0231}+\psi_{0312}=0$. A self-dual pair has 3
components, so (2·8) and (2·9) leave the 6 components of a symmetric $3\times3$ matrix, and (2·15) leaves 5, the
number of components of a symmetric two-component spinor of rank 4 [R:LORD-PAPER]. The programs confirm each symmetry,
the inversion of (2·7) and the count of 5 independent components [C:LORD-S2BW].

[Def] The BW equation of spin 2, $\gamma^\mu{}_A{}^E\partial_\mu\psi^{\rm BW}_{EBCD}=0$ (2·16), becomes
$$\partial^\mu\psi_{\mu\nu\rho\sigma}=0 ,\tag*{(2·17)}$$
[C:LORD-S2BW] and the programs confirm that (2·16) and (2·17) have the same solutions.

## 4.3 The real spin-2 tensor: (2·18) to (2·25)

[Def] Lord expresses the complex tensor by a *real* tensor $A^{\rm BW}_{\mu\nu\rho\sigma}$, the analogue of
$f^{\rm em}_{\mu\nu}$ [R:LORD-PAPER]:
$$\psi_{\mu\nu\rho\sigma}=\tfrac12\big(A^{\rm BW}_{\mu\nu\rho\sigma}+A^{{\rm BW}\star\star}_{\mu\nu\rho\sigma}\big)
+\tfrac12\big(A^{{\rm BW}\star}_{\mu\nu\rho\sigma}+A^{\rm BW}_{\mu\nu}{}^\star{}_{\rho\sigma}\big),\qquad
A^{\rm BW}_{\mu\nu\rho\sigma}=A^{\rm BW}_{\rho\sigma\mu\nu}=-A^{\rm BW}_{\mu\nu\sigma\rho},\tag*{(2·18), (2·19)}$$
[C:LORD-S2BW] where the double star dualizes both pairs. The tensor is traceless and has the cyclic symmetry,
$$A^{{\rm BW}\mu}{}_{\nu\rho\mu}=0,\qquad A^{\rm BW}_{\mu\nu\rho\sigma}+A^{\rm BW}_{\nu\rho\mu\sigma}+A^{\rm BW}_{\rho\mu\nu\sigma}=0,
\tag*{(2·20), (2·21)}$$
[C:LORD-S2BW] and these imply that its double dual is itself, so that $\psi$ is simply the tensor plus its dual:
$$A^{{\rm BW}\star\star}_{\mu\nu\rho\sigma}=A^{\rm BW}_{\mu\nu\rho\sigma},\qquad
\psi_{\mu\nu\rho\sigma}=A^{\rm BW}_{\mu\nu\rho\sigma}+A^{{\rm BW}\star}_{\mu\nu\rho\sigma}.\tag*{(2·22), (2·23)}$$
[C:LORD-S2BW] Because the dual of a real tensor is imaginary, $A^{\rm BW}$ is the real part of $\psi$ [Def]. Lord counts
the components: (2·19) allows 21 (a symmetric $6\times6$ matrix), (2·20) imposes 10 conditions and (2·21) one more,
leaving 10 real components, which match the 5 complex components of $\psi$ [R:LORD-PAPER]; the programs find 10
[C:LORD-S2BW]. Lord proves (2·22) component by component from the trace conditions [R:LORD-PAPER]. The field equation
becomes
$$\partial^\mu A^{\rm BW}_{\mu\nu\rho\sigma}=0,\qquad \partial^\mu A^{{\rm BW}\star}_{\mu\nu\rho\sigma}=0,\tag*{(2·24), (2·25)}$$
[C:LORD-S2BW] two forms of one equation, by (2·22); unlike Maxwell's equations they are not independent. By the remark
after (2·4), (2·25) is the cyclic identity
$\partial_\mu A^{\rm BW}_{\nu\rho\sigma\tau}+\partial_\nu A^{\rm BW}_{\rho\mu\sigma\tau}+\partial_\rho A^{\rm BW}_{\mu\nu\sigma\tau}=0$,
and the programs confirm that (2·24), (2·25) and this cyclic form have the same solutions [C:LORD-S2BW].

## 4.4 The potentials of the spin-2 field: (2·26) to (2·37)

[Def] As the cyclic identity of $f^{\rm em}$ gave potentials in (2·6), the cyclic identity of $A^{\rm BW}$ gives a
*primary potential* $A^{\rm BW}_{\rho\sigma\tau}$:
$$A^{\rm BW}_{\nu\rho\sigma\tau}=\partial_\nu A^{\rm BW}_{\rho\sigma\tau}-\partial_\rho A^{\rm BW}_{\nu\sigma\tau},\qquad
A^{\rm BW}_{\rho\sigma\tau}=-A^{\rm BW}_{\rho\tau\sigma}.\tag*{(2·26)}$$
[C:LORD-S2POT] **Correction.** Lord prints the condition on the potential as a symmetry in its last two indices. It
must be the *skew*-symmetry: a potential symmetric in $\sigma\tau$ would give, by the first relation, a tensor symmetric
in its last pair, contrary to (2·19); conversely the part of a potential that is symmetric in $\sigma\tau$ contributes
nothing to the tensor once the tensor is skew, and may be dropped [Def]. The programs confirm that with a symmetric
potential the skew-symmetry (2·19) fails by an amount of order one, and that the skew potential (2·32) below gives a
tensor with all the symmetries (2·19) and (2·21) [C:LORD-S2POT].

[Def] The cyclic symmetry (2·21) of the tensor, written with (2·26), reads
$$\partial_\nu A^{\rm BW}_{[\rho\sigma]\tau}+\partial_\rho A^{\rm BW}_{[\sigma\nu]\tau}+\partial_\sigma A^{\rm BW}_{[\nu\rho]\tau}=0,\qquad
A^{\rm BW}_{[\rho\sigma]\tau}=A^{\rm BW}_{\rho\sigma\tau}-A^{\rm BW}_{\sigma\rho\tau},\tag*{(2·27)}$$
[Def] (the bracket here is Lord's notation for this difference, without a factor one half), so for each $\tau$ the
antisymmetric $A^{\rm BW}_{[\rho\sigma]\tau}$ has the cyclic identity of $f^{\rm em}$, and Lord concludes that it comes from
*secondary potentials* $A^{\rm BW}_{\sigma\tau}$ [R:LORD-PAPER]:
$$A^{\rm BW}_{[\rho\sigma]\tau}=\partial_\rho A^{\rm BW}_{\sigma\tau}-\partial_\sigma A^{\rm BW}_{\rho\tau}.\tag*{(2·28)}$$
[Def] **Gauge freedom.** Adding $\partial_\rho a_{\sigma\tau}$ with $a_{\sigma\tau}=-a_{\tau\sigma}$ to the primary potential
leaves (2·26) unchanged and adds $a_{\sigma\tau}$ to the secondary potential. The choice
$a_{\sigma\tau}=\tfrac12(A^{\rm BW}_{\tau\sigma}-A^{\rm BW}_{\sigma\tau})$ makes the secondary potential symmetric,
$$A^{\rm BW}_{\sigma\tau}=A^{\rm BW}_{\tau\sigma},\tag*{(2·29)}$$
[Def] as Lord does; this is the analogue of a choice of gauge in electromagnetism [R:LORD-PAPER].

[Def] **An identity.** For every tensor $A_{\mu\rho\sigma}$ antisymmetric in $\rho\sigma$,
$$A_{\mu\rho\sigma}=\tfrac12\big(A_{[\sigma\mu]\rho}+A_{[\mu\rho]\sigma}-A_{[\rho\sigma]\mu}\big).\tag*{(2·30)}$$
[C:LORD-S2POT] **Correction.** Lord prints the last term with the index $\lambda$, which is not one of the free
indices; it must be $\mu$. *Derivation.* Expanding the brackets gives six terms; the skew-symmetry in the last two
indices cancels $A_{\sigma\mu\rho}$ against $A_{\sigma\rho\mu}$ and $A_{\rho\mu\sigma}$ against $A_{\rho\sigma\mu}$, and leaves
$A_{\mu\rho\sigma}-A_{\mu\sigma\rho}=2A_{\mu\rho\sigma}$ [Def]. The programs confirm the corrected identity [C:LORD-S2POT].

[Def] In the gauge (2·29), (2·28) inserted in (2·30) gives Lord's (2·31) and (2·32), and from them (2·33) and (2·34):
$$A^{\rm BW}_{\mu\rho\sigma}=A^{\rm BW}_{[\sigma\rho]\mu}=\partial_\sigma A^{\rm BW}_{\rho\mu}-\partial_\rho A^{\rm BW}_{\sigma\mu},\qquad
A^{\rm BW}_{\mu\rho\sigma}+A^{\rm BW}_{\rho\sigma\mu}+A^{\rm BW}_{\sigma\mu\rho}=0,\qquad
\partial_\tau A^{\rm BW}_{\mu\rho\sigma}+\partial_\rho A^{\rm BW}_{\mu\sigma\tau}+\partial_\sigma A^{\rm BW}_{\mu\tau\rho}=0 .
\tag*{(2·31)--(2·34)}$$
[C:LORD-S2POT] *Derivation.* [Def] With a symmetric secondary potential, the three brackets of (2·30) give
$\tfrac12\big(2\partial_\sigma A^{\rm BW}_{\rho\mu}-2\partial_\rho A^{\rm BW}_{\sigma\mu}\big)$, since the terms
$\partial_\mu A^{\rm BW}_{\sigma\rho}$ and $\partial_\mu A^{\rm BW}_{\rho\sigma}$ cancel. In the cyclic sums each term of
(2·32) appears twice with opposite signs.

[Def] Lord then defines a field symmetric in its first two indices (2·35) and expresses the tensor through it (2·36):
$$B^{\rm BW}_{\mu\sigma\rho}=\tfrac12\big(A^{\rm BW}_{\mu\rho\sigma}+\partial_\mu A^{\rm BW}_{\rho\sigma}\big)
=\tfrac12\big(\partial_\sigma A^{\rm BW}_{\rho\mu}+\partial_\mu A^{\rm BW}_{\rho\sigma}-\partial_\rho A^{\rm BW}_{\mu\sigma}\big),\qquad
A^{\rm BW}_{\mu\nu\rho\sigma}=2\big(\partial_\mu B^{\rm BW}_{\nu\sigma\rho}-\partial_\nu B^{\rm BW}_{\mu\sigma\rho}\big).
\tag*{(2·35), (2·36)}$$
[C:LORD-S2POT] **Correction.** Lord prints (2·36) with the opposite sign,
$2(\partial_\nu B_{\mu\sigma\rho}-\partial_\mu B_{\nu\sigma\rho})$. *Derivation.* [Def] By (2·35),
$A^{\rm BW}_{\nu\rho\sigma}=2B^{\rm BW}_{\nu\sigma\rho}-\partial_\nu A^{\rm BW}_{\rho\sigma}$; inserting this and the same
relation with $\mu$ into (2·26), the second derivatives of the secondary potential cancel and leave
$2(\partial_\mu B^{\rm BW}_{\nu\sigma\rho}-\partial_\nu B^{\rm BW}_{\mu\sigma\rho})$. The programs find the printed form to be
exactly minus the tensor [C:LORD-S2POT]. The field $B^{\rm BW}_{\mu\sigma\rho}$ has the form of a Christoffel symbol of
the first kind, built from $A^{\rm BW}_{\mu\nu}$ in place of a metric (Section 6.3).

[Def] Finally, the tensor (2·26) built from the secondary potentials is traceless, as (2·20) requires, exactly when
$$\Box A^{\rm BW}_{\mu\nu}-\partial^\rho\partial_\nu A^{\rm BW}_{\mu\rho}-\partial^\rho\partial_\mu A^{\rm BW}_{\nu\rho}
+\partial_\mu\partial_\nu A^{\rm BW}=0,\qquad A^{\rm BW}=\eta^{\mu\nu}A^{\rm BW}_{\mu\nu},\tag*{(2·37)}$$
[C:LORD-S2POT] where $\Box=\partial^\mu\partial_\mu$. *Derivation.* [Def] Inserting (2·32) into (2·26) gives
$A^{\rm BW}_{\mu\nu\rho\sigma}=\partial_\mu\partial_\sigma A^{\rm BW}_{\rho\nu}-\partial_\mu\partial_\rho A^{\rm BW}_{\sigma\nu}
-\partial_\nu\partial_\sigma A^{\rm BW}_{\rho\mu}+\partial_\nu\partial_\rho A^{\rm BW}_{\sigma\mu}$, whose trace over $\mu$ and $\sigma$
is the left side of (2·37) with $(\nu,\rho)$ in place of $(\mu,\nu)$. The programs confirm the identity exactly in
the Wolfram Language and to rounding in Python [C:LORD-S2POT].

Lord remarks that (2·37) is the linearized form of Einstein's equations without sources, but that here it is an
*exact* equation of a linear theory in flat space-time, with the metric $\eta_{\mu\nu}$ [R:LORD-PAPER]. In Einstein's
theory with a metric $\eta_{\mu\nu}+\varepsilon_{\rm w}A^{\rm BW}_{\mu\nu}$, for a small number $\varepsilon_{\rm w}$, the
Christoffel symbols would be $\varepsilon_{\rm w}B^{\rm BW}$ up to terms of order $\varepsilon_{\rm w}^2$, and the Riemann tensor
would be $\tfrac12\varepsilon_{\rm w}A^{\rm BW}_{\mu\nu\rho\sigma}$ up to such terms; there it is the Riemann tensor that is
exactly traceless in empty space, and (2·25) corresponds to the Bianchi identity [R:LORD-PAPER]. Section 6 shows how
the nonlinear theory turns this resemblance into an identity.

## 4.5 The interacting spin-2 field: (3·1) to (3·22)

[Def] Lord now puts a source $j^{\rm BW}_{\nu\rho\sigma}$, built from the other fields and possibly from the spin-2 field
itself, on the right-hand side of (2·24) [R:LORD-PAPER]:
$$\partial^\mu A^{\rm BW}_{\mu\nu\rho\sigma}=g_{\rm gr}\,j^{\rm BW}_{\nu\rho\sigma}.\tag*{(3·1)}$$
[Def] Lord writes the coupling as $f$, an analogue of the charge $e_{\rm em}$, and identifies it with the coupling $g$
of his Section 4 in (5·19); this document writes $g_{\rm gr}$ for both. The tensor keeps the algebraic symmetries
(2·19) to (2·22), and these give (3·2) to (3·5) [R:LORD-PAPER]:
$$j^{\rm BW}_{\nu\rho\sigma}=-j^{\rm BW}_{\nu\sigma\rho},\qquad \eta^{\nu\rho}j^{\rm BW}_{\nu\rho\sigma}=0,\qquad
j^{\rm BW}_{\mu\rho\sigma}+j^{\rm BW}_{\rho\sigma\mu}+j^{\rm BW}_{\sigma\mu\rho}=0,\qquad
\partial^\nu j^{\rm BW}_{\nu\rho\sigma}=0 .\tag*{(3·2)--(3·5)}$$
[Def] *Derivation.* The first follows from the skew-symmetry of the last pair; the second from the trace condition
(2·20) and the pair symmetry; the third from the cyclic symmetry; the fourth because $\partial^\nu\partial^\mu$ is
symmetric and $A^{\rm BW}_{\mu\nu\rho\sigma}$ antisymmetric in $\mu\nu$. Since (2·25) no longer holds, potentials cannot be
defined by (2·26). Lord therefore *assumes* that the source obeys [R:LORD-PAPER]
$$\partial_\mu j^{\rm BW}_{\nu\rho\sigma}+\partial_\rho j^{\rm BW}_{\nu\sigma\mu}+\partial_\sigma j^{\rm BW}_{\nu\mu\rho}=0 ,\tag*{(3·6)}$$
[Def] which, by the reasoning of (2·27) and (2·28), means that
$$j^{\rm BW}_{\nu\rho\sigma}=\partial_\rho j^{\rm BW}_{\sigma\nu}-\partial_\sigma j^{\rm BW}_{\rho\nu}\tag*{(3·7)}$$
[Def] for some tensor $j^{\rm BW}_{\sigma\nu}$. Inserting (3·7) into the cyclic property of (3·2) to (3·5) shows that the
antisymmetric part $j^{\rm BW}_{\sigma\nu}-j^{\rm BW}_{\nu\sigma}$ has the cyclic identity of an electromagnetic field, so
it is $\partial_\sigma j^{\rm BW}_\nu-\partial_\nu j^{\rm BW}_\sigma$ for a vector $j^{\rm BW}_\nu$ (3·8). Adding
$\partial_\sigma a_\nu$ to $j^{\rm BW}_{\sigma\nu}$ leaves (3·7) unchanged, and the choice $a_\nu=-j^{\rm BW}_\nu$ makes the
tensor symmetric [R:LORD-PAPER]:
$$j^{\rm BW}_{\mu\nu}=j^{\rm BW}_{\nu\mu}.\tag*{(3·9)}$$
[Def] Two consequences are used below. The trace condition (3·3) with (3·7) gives
$\partial^\nu j^{\rm BW}_{\nu\sigma}=\partial_\sigma j^{\rm BW}$, where $j^{\rm BW}=\eta^{\mu\nu}j^{\rm BW}_{\mu\nu}$; hence
$\partial^\mu(\eta_{\mu\nu}j^{\rm BW}-j^{\rm BW}_{\mu\nu})=0$, as Lord notes [R:LORD-PAPER].

[Def] **The modified tensor.** Lord defines
$$B^{\rm BW}_{\mu\nu\rho\sigma}=A^{\rm BW}_{\mu\nu\rho\sigma}+g_{\rm gr}\big(\eta_{\mu\rho}j^{\rm BW}_{\nu\sigma}-\eta_{\nu\rho}j^{\rm BW}_{\mu\sigma}
+\eta_{\nu\sigma}j^{\rm BW}_{\mu\rho}-\eta_{\mu\sigma}j^{\rm BW}_{\nu\rho}\big),\tag*{(3·10)}$$
[Def] which has the pair symmetry, the skew-symmetry and the cyclic symmetry of $A^{\rm BW}$ (3·11), (3·12), because the
bracket has them when $j^{\rm BW}_{\mu\nu}$ is symmetric, but which is not traceless [R:LORD-PAPER]:
$$B^{\rm BW}_{\mu\nu}=\eta^{\rho\sigma}B^{\rm BW}_{\rho\mu\nu\sigma}=-g_{\rm gr}\big(2j^{\rm BW}_{\mu\nu}+\eta_{\mu\nu}j^{\rm BW}\big),\qquad
B^{\rm BW}=\eta^{\mu\nu}B^{\rm BW}_{\mu\nu}=-6g_{\rm gr}j^{\rm BW}.\tag*{(3·13)}$$
[C:LORD-S3] *Derivation.* [Def] The trace of $A^{\rm BW}$ is zero by (2·20), and the trace of the bracket over its first
and last index is $j^{\rm BW}_{\mu\nu}-\eta_{\mu\nu}j^{\rm BW}+j^{\rm BW}_{\nu\mu}-4j^{\rm BW}_{\mu\nu}$. The programs confirm
(3·13) for any coupling [C:LORD-S3]. With $\partial^\nu j^{\rm BW}_{\nu\sigma}=\partial_\sigma j^{\rm BW}$ and (3·7), the field
equation (3·1) becomes [R:LORD-PAPER]
$$\partial^\mu B^{\rm BW}_{\mu\nu\rho\sigma}=g_{\rm gr}\big[\partial_\rho\big(2j^{\rm BW}_{\sigma\nu}+\eta_{\sigma\nu}j^{\rm BW}\big)
-\partial_\sigma\big(2j^{\rm BW}_{\rho\nu}+\eta_{\rho\nu}j^{\rm BW}\big)\big].\tag*{(3·14)}$$
[Def] *Derivation.* The divergence of the bracket of (3·10) is
$\partial_\rho j^{\rm BW}_{\nu\sigma}-\eta_{\nu\rho}\partial_\sigma j^{\rm BW}+\eta_{\nu\sigma}\partial_\rho j^{\rm BW}-\partial_\sigma j^{\rm BW}_{\nu\rho}$,
and $j^{\rm BW}_{\nu\rho\sigma}$ of (3·7) adds $\partial_\rho j^{\rm BW}_{\sigma\nu}-\partial_\sigma j^{\rm BW}_{\rho\nu}$.

[Def] **The modified tensor has the cyclic identity.** The point of the construction is
$$\partial_\tau B^{\rm BW}_{\mu\nu\rho\sigma}+\partial_\mu B^{\rm BW}_{\nu\tau\rho\sigma}+\partial_\nu B^{\rm BW}_{\tau\mu\rho\sigma}=0 ,\tag*{(3·15)}$$
[C:LORD-S3] so that potentials exist again. *Derivation* (Lord's, with the steps written out). [Def] By the remark
after (2·4), (3·15) is equivalent to $\partial^\mu B^{{\rm BW}\star}_{\mu\nu\rho\sigma}=0$, where the star dualizes the first
pair; and because the dual of the second pair can be undone, it is also equivalent to the equation
$\partial^\mu B^{{\rm BW}\star\star}_{\mu\nu\rho\sigma}=0$ for the double dual, whose left side is what we compute. For
the first part of (3·10), (2·22) gives $A^{{\rm BW}\star\star}=A^{\rm BW}$, so its divergence is
$g_{\rm gr}j^{\rm BW}_{\nu\rho\sigma}$ by (3·1). For the bracket, the dual of the first pair is
$i\big(\epsilon_{\mu\nu\rho\beta}j^{{\rm BW}\beta}{}_\sigma-\epsilon_{\mu\nu\sigma\beta}j^{{\rm BW}\beta}{}_\rho\big)$; the dual of the
second pair, the divergence and the identity
$\epsilon_{\gamma\rho\sigma\delta}\epsilon^{\gamma\mu\nu\beta}=-\det\big[\delta^{(\mu,\nu,\beta)}_{(\rho,\sigma,\delta)}\big]$ (the
determinant of the $3\times3$ matrix of Kronecker symbols; the minus sign is that of Minkowski space) give, after the
six terms are collected with $\partial^\nu j^{\rm BW}_{\nu\sigma}=\partial_\sigma j^{\rm BW}$,
$-\partial_\rho j^{\rm BW}_{\sigma\nu}+\partial_\sigma j^{\rm BW}_{\rho\nu}$. The total is
$g_{\rm gr}\big(j^{\rm BW}_{\nu\rho\sigma}-\partial_\rho j^{\rm BW}_{\sigma\nu}+\partial_\sigma j^{\rm BW}_{\rho\nu}\big)$, which
is zero by (3·7); this is (3·15), and the programs confirm it in Python and exactly in the Wolfram Language
[C:LORD-S3]. The programs test (3·15) at a point, where the first derivatives of $A^{\rm BW}$ (in the ten-dimensional
space of tensors with the symmetries (2·19) to (2·21)) and of the symmetric $j^{\rm BW}_{\mu\nu}$ are free numbers: on
every solution of (3·1) with (3·7) the cyclic sum (3·15) is zero, while without the terms of (3·10) that contain the
current it is not [C:LORD-S3]. Since every step of Lord's argument involves only first derivatives at one point, this
test covers the argument completely [Def].

[Def] By (3·15), as in Section 4.4, there are potentials, with symmetric secondary potentials, and (2·32) to (2·34)
keep their form [R:LORD-PAPER]:
$$B^{\rm BW}_{\tau\nu\rho\sigma}=\partial_\tau A^{\rm BW}_{\nu\rho\sigma}-\partial_\nu A^{\rm BW}_{\tau\rho\sigma},\qquad
A^{\rm BW}_{\mu\rho\sigma}=\partial_\sigma A^{\rm BW}_{\rho\mu}-\partial_\rho A^{\rm BW}_{\sigma\mu}.\tag*{(3·16), (3·17)}$$
[Def] The trace of (3·16) is the left side of (2·37) (the computation of Section 4.4 with $B^{\rm BW}$ in place of
$A^{\rm BW}$), and the trace is now given by (3·13), so (2·37) becomes
$$\Box A^{\rm BW}_{\mu\nu}-\partial^\rho\partial_\nu A^{\rm BW}_{\mu\rho}-\partial^\rho\partial_\mu A^{\rm BW}_{\nu\rho}
+\partial_\mu\partial_\nu A^{\rm BW}=-g_{\rm gr}\big(2j^{\rm BW}_{\mu\nu}+\eta_{\mu\nu}j^{\rm BW}\big).\tag*{(3·18)}$$
[C:LORD-S2POT] [C:LORD-S3] Lord compares with Einstein's theory to first order in $\varepsilon_{\rm w}$: with his sign of
the Ricci tensor (Section 6.5) the Ricci tensor would be $\tfrac12\varepsilon_{\rm w}B^{\rm BW}_{\mu\nu}$, the Einstein
tensor $\tfrac12\varepsilon_{\rm w}(B^{\rm BW}_{\mu\nu}-\tfrac12\eta_{\mu\nu}B^{\rm BW})$, and the two theories agree in form if
$\eta_{\mu\nu}j^{\rm BW}-j^{\rm BW}_{\mu\nu}=\kappa_{\rm E}T_{\mu\nu}/(g_{\rm gr}\varepsilon_{\rm w})$ up to terms of order
$\varepsilon_{\rm w}$, a tensor whose divergence is zero, as noted after (3·9) [R:LORD-PAPER]. Indeed, by (3·13),
$\tfrac12(B^{\rm BW}_{\mu\nu}-\tfrac12\eta_{\mu\nu}B^{\rm BW})=g_{\rm gr}(\eta_{\mu\nu}j^{\rm BW}-j^{\rm BW}_{\mu\nu})$ [Def]. Lord
stresses that this is only a formal similarity of a flat-space theory [R:LORD-PAPER].

[Def] Lord ends the section by expressing the tensor through $B^{\rm BW}$ alone. The trace (3·13) and its trace give
$j^{\rm BW}_{\mu\nu}$ in terms of $B^{\rm BW}_{\mu\nu}$, and (3·10) then gives $A^{\rm BW}$:
$$B^{\rm BW}_{\mu\nu}=-g_{\rm gr}\big(2j^{\rm BW}_{\mu\nu}+\eta_{\mu\nu}j^{\rm BW}\big),\qquad B^{\rm BW}=-6g_{\rm gr}j^{\rm BW},\qquad
g_{\rm gr}\,j^{\rm BW}_{\mu\nu}=\tfrac12\Big(\eta_{\mu\nu}\frac{B^{\rm BW}}6-B^{\rm BW}_{\mu\nu}\Big),\tag*{(3·19)--(3·21)}$$
$$A^{\rm BW}_{\mu\nu\rho\sigma}=B^{\rm BW}_{\mu\nu\rho\sigma}+\tfrac12\big(\eta_{\mu\rho}B^{\rm BW}_{\nu\sigma}-\eta_{\mu\sigma}B^{\rm BW}_{\nu\rho}
+\eta_{\nu\sigma}B^{\rm BW}_{\mu\rho}-\eta_{\nu\rho}B^{\rm BW}_{\mu\sigma}\big)-\tfrac16B^{\rm BW}\big(\eta_{\mu\rho}\eta_{\nu\sigma}-\eta_{\mu\sigma}\eta_{\nu\rho}\big).
\tag*{(3·22)}$$
[C:LORD-S3] **Correction.** Lord prints (3·19) to (3·21) without the coupling. For (3·19) and (3·20) the programs find the
printed forms off by $(1-g_{\rm gr})$ times the right-hand sides written without the coupling, that is by
$-(1-g_{\rm gr})/g_{\rm gr}$ times the corrected ones, so they hold only when the coupling equals one [C:LORD-S3]. For
(3·21) only the corrected form is checked [C:LORD-S3]. Equation (3·22) is correct as printed: it holds for every value of the coupling, it gives a traceless
tensor when applied to any tensor with the symmetries of a Riemann tensor, and it is the operation that removes the
traces of such a tensor [C:LORD-S3]. Section 6.6 meets it again: applied to the curvature it gives the Weyl tensor.

# 5. Lord's Section 4: the change of representation as a gauge group

This section of the paper is its heart. Lord lets the change of representation of Section 3.5 depend on the point of
space-time, finds the auxiliary fields that keep the free field equations unchanged, and shows that they bring with
them a vierbein, a metric, an affine connection, its torsion and its curvature [R:LORD-PAPER]. Every equation of the
section is restated below in the symbols of the project and derived, and every one was checked by the programs in at
least two of the three languages Python, Rust and the Wolfram Language (Section 9 lists which); where the printed equation does not follow from Lord's definitions, the
corrected form is given, and the programs confirm both that it holds and that the printed form fails
[C:LORD-S4FRAME] [C:LORD-S4LOR] [C:LORD-S4CONN] [C:LORD-S4XI] [C:LORD-S4GAUGE] [C:LORD-S4AFF] [C:LORD-S4CURV].

[Def] **Conventions of this section.** The Latin letters $a,b,c,d,e,f$ are frame indices; they are raised and lowered
with $\eta$, and a repeated index is summed. Lord's round brackets around three indices denote the sum over their three
cyclic orders, for example $Q_{(abc)}=Q_{abc}+Q_{bca}+Q_{cab}$; this is his notation and it is kept. As in Section 3.2,
Lord's constant Lorentz matrix is $\Lambda^a{}_b=\mathsf L^a{}_b=[\mathsf L]_{ab}$ with $\mathsf L=\mathsf L_{\rm LL}(\mathbf g_0)$
for a constant unit bi-quaternion $\mathbf g_0$, the row being the upper index, and his inverse is
$(\Lambda^{-1})_a{}^b=(\mathsf L^{-1})_a{}^b=[\mathsf L^{-1}]_{ba}$. Lord uses the letter $S$ for a local change of
representation and the letter $L$ for a Lorentz transformation, each as a $2\times2$ and as a $4\times4$ matrix; here
they are $M_{\tilde{\mathbf h}(x)}$ and $\mathsf S(x)=\mathsf S_{\rm LL}(\mathbf h(x))$, and $M_{\tilde{\mathbf g}(x)}$ and
$\mathsf S_{\mathbf g}(x)=\mathsf S_{\rm LL}(\mathbf g(x))$, where $\mathbf h(x)$ and $\mathbf g(x)$ are fields of unit
bi-quaternions.

## 5.1 Frames that depend on the point: (4·1) to (4·5)

[Def] Lord's local change of representation is a field $S(x)$ of unimodular $2\times2$ matrices. By Theorem 2.1,
$S(x)=M_{\tilde{\mathbf h}(x)}$ for exactly one unit bi-quaternion $\mathbf h(x)$ at each point, and Lord's $4\times4$
matrix is the spinor matrix of $\mathbf h(x)$:
$$\begin{pmatrix}S(x)&0\\0&[S^\dagger(x)]^{-1}\end{pmatrix}=\begin{pmatrix}M_{\tilde{\mathbf h}(x)}&0\\0&M_{\mathbf h(x)}\end{pmatrix}=\mathsf S_{\rm LL}(\mathbf h(x))=\mathsf S(x).\tag*{(4·1)}$$
[C:LORD-ASSOC-GRP] Lord then lets the Pauli matrices depend on the point: $\sigma^a(x)$, $a=0,\dots,3$, are four linearly
independent Hermitian matrix fields, which a local change of representation changes by
$$\sigma^a(x)\to S(x)\,\sigma^a(x)\,S^\dagger(x),\qquad \bar\sigma^a(x)=-\mathsf E_{\rm LL}\,[\sigma^a(x)]^{\mathsf T}\,\mathsf E_{\rm LL}=\mathrm{adj}\,\sigma^a(x)\to[S^\dagger(x)]^{-1}\,\bar\sigma^a(x)\,S^{-1}(x),\tag*{(4·2)--(4·4)}$$
[C:LORD-S4FRAME] and he builds the Dirac matrices from them by the block form of (1·9):
$$\gamma^a(x)=\begin{pmatrix}0&\sigma^a(x)\\ \bar\sigma^a(x)&0\end{pmatrix}\ \to\ \mathsf S(x)\,\gamma^a(x)\,\mathsf S(x)^{-1}.\tag*{(4·5)}$$
[C:LORD-S4FRAME] *Derivation.* The middle member of (4·3) is the adjugate by fact (ii) of Section 2.1. By facts (iii)
and (iv), $\mathrm{adj}(S\sigma^aS^\dagger)=\mathrm{adj}(S^\dagger)\,\mathrm{adj}(\sigma^a)\,\mathrm{adj}(S)=(S^\dagger)^{-1}\bar\sigma^aS^{-1}$,
which is (4·4); in the project's symbols the new $\bar\sigma^a$ is $M_{\mathbf h}\bar\sigma^aM_{\mathbf h}^\dagger$. Multiplying
the blocks, $\mathrm{diag}(S,(S^\dagger)^{-1})\,\gamma^a\,\mathrm{diag}(S^{-1},S^\dagger)$ has the blocks $S\sigma^aS^\dagger$ and
$(S^\dagger)^{-1}\bar\sigma^aS^{-1}$, which is (4·5) [Def]. The programs confirm (4·1) to (4·5) with random unimodular
fields $S(x)$ [C:LORD-S4FRAME].

[Def] **The frame condition.** By Proposition 3.2, $\{\gamma^a(x),\gamma^b(x)\}=2N(\sigma^a(x),\sigma^b(x))\,1_4$. Lord
uses the Clifford relation $\{\gamma^a(x),\gamma^b(x)\}=2\eta^{ab}1_4$ in what follows (in (4·19) to (4·24)), so the
matrices $\sigma^a(x)$ must be the matrices of a *frame* of M31 at every point, $N(\sigma^a(x),\sigma^b(x))=\eta^{ab}$; his
words "an arbitrary set" do not say so [R:LORD-PAPER]. His construction does supply frames: starting from the matrices
(1·1), which belong to the canonical frame, a local change (4·2) gives
$$\sigma^a(x)=M_{\tilde{\mathbf h}(x)}\,\sigma^a M_{\tilde{\mathbf h}(x)}^\dagger,\qquad \bar\sigma^a(x)=M_{\mathbf h(x)}\,\bar\sigma^a M_{\mathbf h(x)}^\dagger,\qquad
\gamma^a(x)=\mathsf S(x)\,\gamma^a_{\rm LL}\,\mathsf S(x)^{-1},$$
[Def] the matrices of the frame $\tilde{\mathbf h}(x)\mathbf f_a\tilde{\mathbf h}(x)^\dagger$ obtained by turning the canonical frame
(Section 2.1), and a unimodular matrix keeps the polarized determinant. Conversely, a frame field with the orientation
and the time orientation of the canonical frame is of this form, because the map from unit bi-quaternions to the proper
orthochronous Lorentz group is onto (Section 2.1) [Def]. The programs confirm that the frame fields give
$\{\gamma^a,\gamma^b\}=2\eta^{ab}$ to rounding, while four random Hermitian matrix fields give $2N(\sigma^a,\sigma^b)$, which
differs from $2\eta^{ab}$ by 0.45 (Python) and 0.57 (Rust) at the point tested, and identically in the sixteen entries in
the Wolfram Language [C:LORD-S4FRAME]. From here on, $\sigma^a(x)$ and $\gamma^a(x)$ are the frame fields above, and
indices on them are moved with $\eta$ [Def].

Lord now writes Latin indices $a,b,\dots$ for the labels of the $\sigma^a(x)$ and says that the reason will appear
later [R:LORD-PAPER]: they are *frame* indices, which refer to the frame $\sigma^a(x)$ at the point, while Greek indices
will refer to coordinates (Section 5.8) [Def].

## 5.2 Derivations that need not commute: (4·6) to (4·7a)

[Def] The operator $\partial_\mu$ appears in the free equations only in the combination $\gamma^\mu\partial_\mu$. Lord
replaces it by $\gamma^a(x)d_a$, where the $d_a$ are four operators on fields that obey
$$d_a(AB)=(d_aA)B+A\,d_aB,\qquad d_aC=0\ \text{ for a constant }C,\qquad [d_a,d_b]=\Upsilon_{ab}{}^c(x)\,d_c ,\tag*{(4·6), (4·7)}$$
[R:LORD-PAPER] where Lord's $X_{ab}{}^c$ is written $\Upsilon_{ab}{}^c$. He notes that one could put $\Upsilon=0$ and
$d_a=\partial/\partial x^a$, and that even with $\Upsilon\neq0$ the $d_a$ may be thought of as combinations of the
$\partial/\partial x^a$ with real coefficients; but he uses only (4·6) and (4·7) [R:LORD-PAPER]. Two consequences are used
below [Def]: (i) $d_a$ acts entry by entry on a matrix, so $d_a(X^{\mathsf T})=(d_aX)^{\mathsf T}$, and with
$d_a\mathsf E_{\rm LL}=0$ it commutes with the adjugate, $d_a(\mathrm{adj}X)=\mathrm{adj}(d_aX)$; (ii) the Jacobi
identity of commutators gives a condition on $\Upsilon$:
$$d_{(a}\Upsilon_{bc)}{}^f+\Upsilon_{(bc}{}^e\,\Upsilon_{a)e}{}^f=0 .\tag*{(4·7a)}$$
[C:LORD-S4FRAME] *Derivation.* By (4·6) and (4·7),
$[d_a,[d_b,d_c]]=[d_a,\Upsilon_{bc}{}^ed_e]=(d_a\Upsilon_{bc}{}^f)d_f+\Upsilon_{bc}{}^e\Upsilon_{ae}{}^fd_f$. For any three
operators the sum of $[d_a,[d_b,d_c]]$ over the three cyclic orders of $abc$ equals 0, and the $d_f$ are linearly
independent, so the coefficient of each $d_f$ in the sum equals 0; that is (4·7a) [Def]. The programs realize the
$d_a$ as $H_a{}^\mu(x)\partial_\mu$ with a random invertible matrix field $H$, for which
$\Upsilon_{ab}{}^c=(d_aH_b{}^\mu-d_bH_a{}^\mu)(H^{-1})_\mu{}^c$, and confirm (4·6), (4·7) and (4·7a) [C:LORD-S4FRAME].

## 5.3 Lorentz transformations with point-dependent matrices: (4·8) to (4·12)

A Lorentz transformation of a spinor is still given by (1·8), but because the $\sigma^a(x)$ depend on the point, so does
the matrix $L$, while the Lorentz matrix stays constant [R:LORD-PAPER]:
$$\sigma^a(x)=\Lambda^a{}_b\,L(x)\,\sigma^b(x)\,L^\dagger(x).\tag*{(4·8)}$$
[C:LORD-S4LOR] [Def] **Proposition 5.1.** Let $\mathbf g_0$ be a constant unit bi-quaternion and put
$\mathbf g(x)=\mathbf h(x)\,\mathbf g_0\,\bar{\mathbf h}(x)$. Then $L(x)=M_{\tilde{\mathbf g}(x)}=M_{\tilde{\mathbf h}}M_{\tilde{\mathbf g}_0}M_{\tilde{\mathbf h}}^{-1}$
solves (4·8) with the constant matrix $\Lambda^a{}_b=[\mathsf L_{\rm LL}(\mathbf g_0)]_{ab}$. *Proof.* [Def] Complex
conjugation of bi-quaternions is multiplicative and $\bar{\mathbf h}=\mathbf h^{-1}$, so
$\tilde{\mathbf g}=\tilde{\mathbf h}\tilde{\mathbf g}_0\tilde{\mathbf h}^{-1}$ and $M_{\tilde{\mathbf g}}=M_{\tilde{\mathbf h}}M_{\tilde{\mathbf g}_0}M_{\tilde{\mathbf h}}^{-1}$.
With $\sigma^b(x)=M_{\tilde{\mathbf h}}\sigma^bM_{\tilde{\mathbf h}}^\dagger$,
$L\sigma^b(x)L^\dagger=M_{\tilde{\mathbf h}}\big(M_{\tilde{\mathbf g}_0}\sigma^bM_{\tilde{\mathbf g}_0}^\dagger\big)M_{\tilde{\mathbf h}}^\dagger$, and
Proposition 3.1 for $\mathbf g_0$ gives $\Lambda^a{}_bM_{\tilde{\mathbf g}_0}\sigma^bM_{\tilde{\mathbf g}_0}^\dagger=\sigma^a$; hence
$\Lambda^a{}_bL\sigma^b(x)L^\dagger=M_{\tilde{\mathbf h}}\sigma^aM_{\tilde{\mathbf h}}^\dagger=\sigma^a(x)$. $\blacksquare$ The programs
confirm (4·8) with $L(x)=S(x)L_0S(x)^{-1}$ and the constant Lorentz matrix of $L_0$ [C:LORD-S4LOR]. In words: a
*constant* Lorentz transformation, written in a representation that varies from point to point, acts on spinors by a
matrix that varies from point to point [Def].

$$\tfrac12\sigma^{ab}(x)=\tfrac14\big(\sigma^a(x)\bar\sigma^b(x)-\sigma^b(x)\bar\sigma^a(x)\big)=M_{\tilde{\mathbf h}(x)}\,\tfrac12\sigma^{ab}\,M_{\tilde{\mathbf h}(x)}^{-1}\tag*{(4·9)}$$
[C:LORD-S4LOR] These are the generators of $L(x)$: for the infinitesimal Lorentz matrix with constant parameters
$\theta_{ab}$, $L(x)=1_2+\tfrac14\theta_{ab}\sigma^{ab}(x)$ to first order. *Derivation.* [Def] Because
$M_{\tilde{\mathbf h}}^\dagger M_{\mathbf h}=1_2$ and $M_{\mathbf h}^\dagger=M_{\tilde{\mathbf h}}^{-1}$,
$\sigma^a(x)\bar\sigma^b(x)=M_{\tilde{\mathbf h}}\sigma^aM_{\tilde{\mathbf h}}^\dagger M_{\mathbf h}\bar\sigma^bM_{\mathbf h}^\dagger=M_{\tilde{\mathbf h}}\sigma^a\bar\sigma^bM_{\tilde{\mathbf h}}^{-1}$,
which gives the last member of (4·9); Proposition 5.1 with $\mathbf g_0$ near $\mathbf e_0$ and the generators of
Section 3.2 give the first-order form. The programs confirm the coefficient $+\tfrac14$; with $-\tfrac14$ the first-order
residual is 4.07 (Python) and 3.82 (Rust), and the Wolfram Language finds the identity exact for $+\tfrac14$ and not for
$-\tfrac14$ [C:LORD-S4LOR]. So $L(x)$ depends on the point through its generators, while the parameters of the Lorentz
group stay constant. Lord remarks that the Lorentz group thereby becomes a Yang-Mills group "in a sense", though not in
the usual way, in which the parameters depend on the point; for that usual treatment, with Lagrangians, he refers to
Utiyama (Phys. Rev. 101, 1597 (1956)) and Kibble (J. Math. Phys. 2, 212 (1961)), and he adds that his group is not yet
a Yang-Mills group, because the $\Lambda^a{}_b$ in (4·8) are constants [R:LORD-PAPER].

[Def] In $4\times4$ form the Lorentz transformation of a Dirac spinor is
$$\begin{pmatrix}L(x)&0\\0&[L^\dagger(x)]^{-1}\end{pmatrix}=\mathsf S_{\rm LL}(\mathbf g(x))=\mathsf S_{\mathbf g}(x)=\mathsf S(x)\,\mathsf S_{\rm LL}(\mathbf g_0)\,\mathsf S(x)^{-1},\tag*{(4·10)}$$
[C:LORD-ASSOC-GRP] where the last equality holds because $\mathsf S_{\rm LL}$ is multiplicative,
$\mathsf S_{\rm LL}(\mathbf g\mathbf k)=\mathrm{diag}(M_{\tilde{\mathbf g}}M_{\tilde{\mathbf k}},M_{\mathbf g}M_{\mathbf k})=\mathsf S_{\rm LL}(\mathbf g)\mathsf S_{\rm LL}(\mathbf k)$
for unit bi-quaternions $\mathbf g$ and $\mathbf k$ [Def]. Lord's field equations with the new operators,
$$\gamma^{a}{}_{A_1}{}^{E}(x)\,d_a\,\psi^{\rm BW}_{EA_2\dots A_{2s}}=m\,\psi^{\rm BW}_{A_1\dots A_{2s}},\tag*{(4·11)}$$
[R:LORD-PAPER] are not invariant under the Lorentz transformation [C:LORD-S4LOR]
$$\psi^{\rm BW}\to\mathsf S_{\mathbf g}\cdots\mathsf S_{\mathbf g}\,\psi^{\rm BW},\qquad
\gamma^a\to\gamma^a\ \big(=\mathsf L^a{}_b\,\mathsf S_{\mathbf g}\gamma^b\mathsf S_{\mathbf g}^{-1}\big),\qquad d_a\to(\mathsf L^{-1})_a{}^b\,d_b .\tag*{(4·12)}$$
[C:LORD-S4LOR] *Derivation.* The bracket says why the $\gamma^a(x)$ do not change: the upper-right block of
$\mathsf S_{\mathbf g}\gamma^b\mathsf S_{\mathbf g}^{-1}$ is $L\sigma^b(x)L^\dagger$, the lower-left block is
$(L^\dagger)^{-1}\bar\sigma^b(x)L^{-1}=\mathrm{adj}(L\sigma^b(x)L^\dagger)$, and (4·8) with the linearity of the adjugate
gives $\mathsf L^a{}_b\mathsf S_{\mathbf g}\gamma^b\mathsf S_{\mathbf g}^{-1}=\gamma^a$ [Def]. Since
$\mathsf L^a{}_c(\mathsf L^{-1})_a{}^b=[\mathsf L^{-1}\mathsf L]_{bc}=\delta_{bc}$, it follows that
$\gamma^a(\mathsf L^{-1})_a{}^b=\mathsf S_{\mathbf g}\gamma^b\mathsf S_{\mathbf g}^{-1}$, and for a Dirac spinor
$$\gamma^a\,(\mathsf L^{-1})_a{}^b\,d_b\big(\mathsf S_{\mathbf g}\psi\big)=\mathsf S_{\mathbf g}\,\gamma^b d_b\psi+\mathsf S_{\mathbf g}\gamma^b\mathsf S_{\mathbf g}^{-1}\big(d_b\mathsf S_{\mathbf g}\big)\psi .$$
[C:LORD-S4LOR] The last term is the obstruction: it is present because $\mathsf S_{\mathbf g}$ depends on the point through
$\mathbf h(x)$, and for a spinor of higher rank each index contributes a term of this kind [Def]. At the point tested the
programs find it of size 0.481 (Python) and 1.076 (Rust), and the Wolfram Language finds it different from 0 exactly
[C:LORD-S4LOR].

## 5.4 The spinor connection: (4·13) to (4·16)

[Def] To restore invariance Lord replaces $d_a$ by a derivative with auxiliary fields $\Omega^{\rm sp}_a$ (his $\Gamma_a$),
$4\times4$ matrices that act on each spinor index [R:LORD-PAPER]:
$$D_a\psi^{\rm BW}_{A_1\dots A_{2s}}=d_a\psi^{\rm BW}_{A_1\dots A_{2s}}-\Omega^{\rm sp}_{a\,A_1}{}^{E}\psi^{\rm BW}_{EA_2\dots A_{2s}}-\dots-\Omega^{\rm sp}_{a\,A_{2s}}{}^{E}\psi^{\rm BW}_{A_1\dots E},\tag*{(4·13)}$$
[R:LORD-PAPER] that is $D_a\psi=d_a\psi-\Omega^{\rm sp}_a\psi$ for a Dirac spinor. For a spinor $\chi^A$ with an upper index,
which changes so that $\chi^A\psi_A$ is invariant, Lord requires $D_a(\chi^A\psi_A)=d_a(\chi^A\psi_A)$, which gives
$D_a\chi^A=d_a\chi^A+\chi^B\Omega^{\rm sp}_{a\,B}{}^A$ [R:LORD-PAPER]; the programs confirm that the two rules together
keep $D_a$ of an invariant equal to $d_a$ of it [C:LORD-S4CONN].

[Def] **The law of change of the connection.** The derivative is *covariant* if $D_a\psi$ changes like $d_a$ in its
index $a$ and like $\psi$ in its spinor index, $D'_a\psi'=(\mathsf L^{-1})_a{}^b\,\mathsf S_{\mathbf g}D_b\psi$. With
$\psi'=\mathsf S_{\mathbf g}\psi$ and $d'_a=(\mathsf L^{-1})_a{}^bd_b$ the left side is
$(\mathsf L^{-1})_a{}^b\big[(d_b\mathsf S_{\mathbf g})\psi+\mathsf S_{\mathbf g}d_b\psi\big]-\Omega'_a\mathsf S_{\mathbf g}\psi$, and
equating it with $(\mathsf L^{-1})_a{}^b\mathsf S_{\mathbf g}(d_b\psi-\Omega^{\rm sp}_b\psi)$ for every $\psi$ gives
$$\Omega^{\rm sp}_a\ \to\ \Omega'_a=(\mathsf L^{-1})_a{}^b\Big[\mathsf S_{\mathbf g}\,\Omega^{\rm sp}_b\,\mathsf S_{\mathbf g}^{-1}+\big(d_b\mathsf S_{\mathbf g}\big)\mathsf S_{\mathbf g}^{-1}\Big].\tag*{(4·14)}$$
[C:LORD-S4CONN] **Correction.** Lord prints the first term with $\Gamma_a$, which must be the summed $\Gamma_b$, and the
second term as $L\,d_aL^{-1}$ without the factor $(\Lambda^{-1})_a{}^b$ [R:LORD-PAPER]. Read as $L(d_aL^{-1})$, which equals
$-(d_aL)L^{-1}$ because $d_a(LL^{-1})=0$, the printed second term has the wrong sign and the wrong index [Def]. The
programs confirm (4·14) and find that the printed second term fails both without the factor and with it (residuals
0.298 and 0.392 in Python, 0.687 and 1.066 in Rust, 12.875 and 15.250 in the Wolfram Language), and that the correct
sign without the factor also fails [C:LORD-S4CONN].

[Def] **The connection is a combination of the generators.** Lord takes [R:LORD-PAPER]
$$\Omega^{\rm sp}_a=\tfrac14\,g_{\rm gr}\,\omega_{abc}\,\gamma^{bc}(x),\qquad \omega_{abc}=-\omega_{acb},\qquad
\mathrm{tr}\big(\gamma_{bc}(x)\,\Omega^{\rm sp}_a\big)=-2g_{\rm gr}\,\omega_{abc},\tag*{(4·15)}$$
[C:LORD-S4CONN] where $g_{\rm gr}$ is a universal coupling constant. Lord prints $\Gamma_a=\tfrac12g\,a_{abc}\gamma^{bc}$, so
$\omega_{abc}=2a_{abc}$ (Section 2.2); the programs confirm $\mathrm{tr}(\gamma_{bc}\Gamma_a)=-4g\,a_{abc}$ for his
normalization, which is the last relation of (4·15) [C:LORD-S4CONN]. *Derivation of the trace.* [Def] Since
$\gamma^a(x)=\mathsf S\gamma^a_{\rm LL}\mathsf S^{-1}$ and the trace is unchanged by a similarity,
$\mathrm{tr}(\gamma_{bc}\gamma^{de})=-4(\delta_b^d\delta_c^e-\delta_b^e\delta_c^d)$ as for the constant matrices (Section 4.1);
then $\mathrm{tr}(\gamma_{bc}\Omega^{\rm sp}_a)=\tfrac14g_{\rm gr}\omega_{ade}\,\mathrm{tr}(\gamma_{bc}\gamma^{de})=-g_{\rm gr}(\omega_{abc}-\omega_{acb})=-2g_{\rm gr}\omega_{abc}$.
*Why the choice is consistent.* [Def] $\mathsf S_{\mathbf g}=\mathrm{diag}(M_{\tilde{\mathbf g}},(M_{\tilde{\mathbf g}}^\dagger)^{-1})$ with $\det M_{\tilde{\mathbf g}}=1$, so
$(d_b\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}=\mathrm{diag}(X,-X^\dagger)$ with $X=(d_bM_{\tilde{\mathbf g}})M_{\tilde{\mathbf g}}^{-1}$, and
$\mathrm{tr}X=d_b\ln\det M_{\tilde{\mathbf g}}=0$ (Jacobi's formula for the derivative of a determinant). The matrices
$\mathrm{diag}(X,-X^\dagger)$ with traceless $X$ form a real vector space of dimension 6, spanned by the
$\gamma^{bc}_{\rm LL}$ by (1·15) and Section 3.1; the matrix $\mathrm{diag}(M_{\tilde{\mathbf g}},(M_{\tilde{\mathbf g}}^\dagger)^{-1})$ maps this space onto itself
by similarity, because $(M_{\tilde{\mathbf g}}^\dagger)^{-1}X^\dagger M_{\tilde{\mathbf g}}^\dagger=(M_{\tilde{\mathbf g}}XM_{\tilde{\mathbf g}}^{-1})^\dagger$; so the space is also spanned by the
$\gamma^{bc}(x)$, and (4·14) maps a connection of the form (4·15) to another one.

[Def] **The law of change of the components.** Under (4·12) the $\gamma^a(x)$ are unchanged, so by (4·15)
$\omega'_{abc}=-\mathrm{tr}(\gamma_{bc}\Omega'_a)/(2g_{\rm gr})$. Lowering the index in the bracket of (4·12) gives
$\mathsf S_{\mathbf g}^{-1}\gamma_b\mathsf S_{\mathbf g}=(\mathsf L^{-1})_b{}^e\gamma_e$, because
$\eta\mathsf L\eta=(\mathsf L^{\mathsf T})^{-1}$; hence
$\mathrm{tr}(\gamma_{bc}\mathsf S_{\mathbf g}\Omega_d\mathsf S_{\mathbf g}^{-1})=(\mathsf L^{-1})_b{}^e(\mathsf L^{-1})_c{}^f\mathrm{tr}(\gamma_{ef}\Omega_d)$,
and (4·14) gives
$$\omega_{abc}\ \to\ (\mathsf L^{-1})_a{}^d(\mathsf L^{-1})_b{}^e(\mathsf L^{-1})_c{}^f\,\omega_{def}-\frac{1}{2g_{\rm gr}}\,\mathrm{tr}\Big[\gamma_{bc}(x)\,\big(d'_a\mathsf S_{\mathbf g}\big)\mathsf S_{\mathbf g}^{-1}\Big],\qquad d'_a=(\mathsf L^{-1})_a{}^bd_b .\tag*{(4·16)}$$
[C:LORD-S4CONN] **Correction.** In Lord's normalization the coefficient of the trace is $1/(4g)$ and the three indices of
$a_{abc}$ each carry a factor $\Lambda^{-1}$; Lord prints two factors $\Lambda^{-1}$, the coefficient $1/g$, and the
trace with $L\,d_aL^{-1}$ [R:LORD-PAPER]. The programs confirm the corrected law and find that the printed one fails
(residual 1.665 in Python, 2.663 in Rust, 24.628 in the Wolfram Language), as do the variants with two factors only
or with the coefficient $1/g$ [C:LORD-S4CONN].

## 5.5 The frame connection: (4·17) to (4·25)

[Def] For vectors and tensors with frame indices the Lorentz matrices are constants, so no connection is needed; but
Lord introduces one for convenience, with a law of change that has no extra term (a *tensor* law) [R:LORD-PAPER]:
$$D_av_b=d_av_b-\Xi_{ba}{}^e\,v_e,\qquad D_av^b=d_av^b+\Xi_{ea}{}^b\,v^e .\tag*{(4·17), (4·18)}$$
[C:LORD-S4XI] Lord's $C_{ba}{}^e$ is written $\Xi_{ba}{}^e$. The second rule follows from the first and the requirement
$D_a(v_bw^b)=d_a(v_bw^b)$, which the programs confirm [C:LORD-S4XI]. Lord fixes $\Xi$ by requiring that the Dirac
matrices, which carry two spinor indices and one frame index, have zero derivative [R:LORD-PAPER]:
$$D_a\gamma_b=d_a\gamma_b-\big[\Omega^{\rm sp}_a,\gamma_b\big]-\Xi_{ba}{}^e\,\gamma_e=0 .\tag*{(4·19)}$$
[C:LORD-S4XI] *Why a solution exists.* [Def] (i) $d_a\sigma_b(x)$ is a $2\times2$ matrix, and the four $\sigma_e(x)$ are a
basis, so $d_a\sigma_b=c_{ab}{}^e\sigma_e$; by consequence (i) of Section 5.2, $d_a\bar\sigma_b=\mathrm{adj}(d_a\sigma_b)=c_{ab}{}^e\bar\sigma_e$;
so $d_a\gamma_b=c_{ab}{}^e\gamma_e$. This is Lord's reason, "due to (4·6)" [R:LORD-PAPER]. (ii) From the Clifford relation,
$[\gamma^{cd},\gamma_b]=2(\delta^d_b\gamma^c-\delta^c_b\gamma^d)$; so by (4·15) $[\Omega^{\rm sp}_a,\gamma_b]$ is also a combination
of the $\gamma_e$ [Def]. Both terms of (4·19) are therefore combinations of the $\gamma_e$, and $\Xi$ is fixed by taking the
trace with $\gamma^f$, using $\mathrm{tr}(\gamma_e\gamma^f)=4\delta_e^f$. The programs confirm that $\Xi$ read off one
block of (4·19) also solves the other block [C:LORD-S4XI].

$$\Xi_{ba}{}^e=g_{\rm gr}\,\omega_{ab}{}^e+\tfrac14\,\mathrm{tr}\big[(d_a\gamma_b)\,\gamma^e\big]\tag*{(4·20)}$$
[C:LORD-S4XI] *Derivation.* [Def] By (ii) above and (4·15),
$[\Omega^{\rm sp}_a,\gamma_b]=\tfrac14g_{\rm gr}\omega_{acd}\cdot2(\delta^d_b\gamma^c-\delta^c_b\gamma^d)=\tfrac12g_{\rm gr}(\omega_{acb}\gamma^c-\omega_{abd}\gamma^d)=-g_{\rm gr}\omega_{abc}\gamma^c$.
The trace of (4·19) with $\gamma^e$ then gives
$4\Xi_{ba}{}^e=\mathrm{tr}[(d_a\gamma_b)\gamma^e]+4g_{\rm gr}\omega_{ab}{}^e$. **Correction.** Lord prints
$C_{ba}{}^e=g\,a_{ab}{}^e+\tfrac12\mathrm{tr}[(d_a\gamma_b)\gamma^e]$ [R:LORD-PAPER]; with his normalization (4·15) the
correct form is $2g\,a_{ab}{}^e+\tfrac14\mathrm{tr}[\dots]$, and with the normalization $\Gamma_a=\tfrac14g\,a_{abc}\gamma^{bc}$
it is $g\,a_{ab}{}^e+\tfrac14\mathrm{tr}[\dots]$, so that in either normalization the coefficient $\tfrac12$ of the trace is
wrong. The programs confirm both correct forms and find that the printed one fails (residual 0.676 in Python, 1.310 in
Rust, 4.697 in the Wolfram Language) [C:LORD-S4XI].

[Def] **$\Xi$ is a tensor.** Under (4·12) the $\gamma^a(x)$ are unchanged and $d_a\to(\mathsf L^{-1})_a{}^cd_c$, so the trace
term of (4·20), with $c_{\rm tr}$ for its coefficient, becomes
$$c_{\rm tr}\,(\mathsf L^{-1})_a{}^c\,\mathrm{tr}\big[(d_c\gamma_b)\,\gamma^e\big].\tag*{(4·21)}$$
[Def] With the bracket of (4·12), $\gamma^a=\mathsf L^a{}_b\,\mathsf S_{\mathbf g}\gamma^b\mathsf S_{\mathbf g}^{-1}$ (Lord's (4·22)), this is
$$c_{\rm tr}\,(\mathsf L^{-1})_a{}^c(\mathsf L^{-1})_b{}^d\,\mathsf L^e{}_f\,\mathrm{tr}\big[(d_c\gamma_d)\gamma^f\big]
+2c_{\rm tr}\,(\mathsf L^{-1})_a{}^c\,\mathrm{tr}\big[\gamma_b{}^e\,(d_c\mathsf S_{\mathbf g})\,\mathsf S_{\mathbf g}^{-1}\big].\tag*{(4·23)}$$
[C:LORD-S4XI] *Derivation.* [Def] Put $\gamma'_d=\mathsf S_{\mathbf g}\gamma_d\mathsf S_{\mathbf g}^{-1}$ and
$K_c=(d_c\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}$. Then $\gamma_b=(\mathsf L^{-1})_b{}^d\gamma'_d$, $\gamma^e=\mathsf L^e{}_f\gamma'^f$,
and $d_c\gamma'_d=\mathsf S_{\mathbf g}(d_c\gamma_d)\mathsf S_{\mathbf g}^{-1}+[K_c,\gamma'_d]$, because
$d_c\mathsf S_{\mathbf g}^{-1}=-\mathsf S_{\mathbf g}^{-1}(d_c\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}$. The first part gives the
first term of (4·23); the second gives $\mathrm{tr}([K_c,\gamma'_d]\gamma'^f)=\mathrm{tr}(K_c[\gamma'_d,\gamma'^f])=2\,\mathrm{tr}(K_c\gamma'_d{}^f)$,
and $(\mathsf L^{-1})_b{}^d\mathsf L^e{}_f\gamma'_d{}^f=\gamma_b{}^e$. The first term of (4·23) is the tensor law of the trace
term. With the corrected coefficient $c_{\rm tr}=\tfrac14$ the second term is
$\tfrac12\mathrm{tr}[\gamma_b{}^e(d'_a\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}]$, while by (4·16) the term
$g_{\rm gr}\omega_{ab}{}^e$ acquires $-\tfrac12\mathrm{tr}[\gamma_b{}^e(d'_a\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}]$; the two
cancel, and $\Xi_{ba}{}^e\to(\mathsf L^{-1})_b{}^d(\mathsf L^{-1})_a{}^c\mathsf L^e{}_f\,\Xi_{dc}{}^f$. **Correction.** Lord prints
(4·21) with his coefficient $\tfrac12$ and the second term of (4·23) as $\tfrac12\mathrm{tr}[\gamma_b{}^eL\,d_aL^{-1}]$
[R:LORD-PAPER]; for the coefficient $c_{\rm tr}=\tfrac12$ the correct second term is
$(\mathsf L^{-1})_a{}^c\,\mathrm{tr}[\gamma_b{}^e(d_c\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}]$, which the programs confirm, while the printed one fails
(residual 1.555 in Python, 2.784 in Rust, 25.967 in the Wolfram Language) [C:LORD-S4XI]. Lord's conclusion stands:
the programs confirm that $\Xi$ defined by (4·19) changes as a tensor [C:LORD-S4XI].

$$\Xi_{bae}=-\Xi_{eab}\tag*{(4·24)}$$
[C:LORD-S4XI] *Derivation.* [Def] The matrices $\gamma_b\gamma_e+\gamma_e\gamma_b=2\eta_{be}1_4$ are constant, so $d_a$ of
them is 0; taking the trace, $\mathrm{tr}[(d_a\gamma_b)\gamma_e]=-\mathrm{tr}[(d_a\gamma_e)\gamma_b]$, so the trace term of (4·20)
is skew in $b$ and $e$, and so is $\omega_{abe}$. Lord's reason, $(d_a\gamma_b)\gamma_e=-\gamma_bd_a\gamma_e$, holds under the
trace but not as an identity of matrices: $(d_a\gamma_b)\gamma_e+\gamma_bd_a\gamma_e=d_a(\gamma_b\gamma_e)=d_a\gamma_{be}$,
which is traceless but in general not 0. The programs confirm (4·24), the zero trace, and that the matrix itself is
not zero, with size 0.492 (Python), 0.841 (Rust) and 6.892 (Wolfram Language) [C:LORD-S4XI].

[Def] **The Levi-Civita symbol is constant.** For any $4\times4$ array $M_a{}^f$,
$M_a{}^f\epsilon_{fbcd}+M_b{}^f\epsilon_{afcd}+M_c{}^f\epsilon_{abfd}+M_d{}^f\epsilon_{abcf}=M_f{}^f\epsilon_{abcd}$: the left side is
totally antisymmetric in $abcd$, hence a multiple of $\epsilon_{abcd}$, and for $abcd=0123$ it is
$M_0{}^0+M_1{}^1+M_2{}^2+M_3{}^3$ (Lord's "assigning specific values"). With $M_a{}^f=\Xi_{ae}{}^f$ and (4·17),
$$D_e\epsilon_{abcd}=-\big(\Xi_{ae}{}^f\epsilon_{fbcd}+\Xi_{be}{}^f\epsilon_{afcd}+\Xi_{ce}{}^f\epsilon_{abfd}+\Xi_{de}{}^f\epsilon_{abcf}\big)=-\Xi_{fe}{}^f\,\epsilon_{abcd}=0,\tag*{(4·25)}$$
[C:LORD-S4XI] because $\Xi_{fe}{}^f=\eta^{fd}\Xi_{fed}=-\eta^{fd}\Xi_{def}=-\Xi_{de}{}^d$ by (4·24). Lord prints the four terms
with plus signs; by (4·17) they carry minus signs, which does not change his conclusion [C:LORD-S4XI]. In the same way
$D_a\eta_{bc}=-\Xi_{bac}-\Xi_{cab}=0$ by (4·24) [Def].

## 5.6 The field equations with the new derivative: (4·26) to (4·29)

[Def] By (4·19) and (4·25), and by $D_a\eta_{bc}=0$, the derivative $D_a$ commutes with every algebraic operation of
Lord's Section 2: raising and lowering frame indices, taking duals, and the maps (2·1) and (2·7) between spinors and
tensors. For the last, the programs confirm that the charge-conjugation matrix keeps its form at every point,
$C\gamma^a(x)C^{-1}=-\gamma^a(x)^{\mathsf T}$, that $\mathsf SC^{-1}\mathsf S^{\mathsf T}=C^{-1}$ for every local change,
that $\Omega^{\rm sp}_aC^{-1}+C^{-1}\Omega^{\rm sp\,\mathsf T}_a=0$, and hence that $D_a(\gamma_{bc}C^{-1})=0$
[C:LORD-S4XI]. Lord concludes that the generalized BW equations can be turned into tensor equations simply by
replacing $\partial$ by $D$ in the tensor equations of his Section 2 [R:LORD-PAPER]. For spin 2,
$$\gamma^{a}{}_{A}{}^{E}\,D_a\psi^{\rm BW}_{EBCD}=0\quad\Longrightarrow\quad D^aA^{\rm BW}_{abcd}=0\quad\Longleftrightarrow\quad
D_{(a}A^{\rm BW}_{bc)de}=0,\tag*{(4·26)--(4·28)}$$
[C:LORD-S4FIELD] where $D_{(a}A^{\rm BW}_{bc)de}$ is the sum over the three cyclic orders of $a,b,c$, and for spin 1
the second Maxwell equation (2·4) becomes
$$D_{(a}f^{\rm em}_{bc)}=0 .\tag*{(4·29)}$$
[C:LORD-S4FIELD] *Derivation.* [Def] Fix a point, and let the star denote Lord's dual (1·6) on the first pair of
indices, as in Section 4.2. The steps are those of Sections 4.1 to 4.3, with $D$ in the place of $\partial$
[Def].

1. Because $D_e$ commutes with the map (2·7), the derivative $D_e\psi^{\rm BW}_{abcd}$ of the tensor is the tensor of the
   spinor $D_e\psi^{\rm BW}_{ABCD}$, and this spinor is again totally symmetric with $\gamma^5=+1$, because $\Omega^{\rm sp}_e$
   is a combination of the matrices $\gamma^{bc}(x)$, which commute with $\gamma^5$ by (1·17) and (4·30)
   [C:LORD-S4FIELD].
2. At the point, the four spinors $D_e\psi^{\rm BW}$ can take any values in this space, and both (4·26) and
   $D^a\psi^{\rm BW}_{abcd}=0$ are linear equations in them. Written for the spinors
   $\mathsf S^{-1}\cdots\mathsf S^{-1}D_e\psi^{\rm BW}$, with $\mathsf S=\mathsf S(x)$ the change of representation of the point,
   they are the flat equations (2·16) and (2·17), which have the same solutions (Section 4.2). So (4·26) holds exactly
   when $D^a\psi^{\rm BW}_{abcd}=0$ [C:LORD-S4FIELD].
3. The frame connection $\Xi$ is real, so $D_e$ commutes with taking the real part, and it commutes with the dual by
   (4·25). With (2·23), $D_e\psi^{\rm BW}_{abcd}=D_eA^{\rm BW}_{abcd}+D_eA^{{\rm BW}\star}_{abcd}$, the first term real and the
   second imaginary. So $D^a\psi^{\rm BW}_{abcd}=0$ holds exactly when $D^aA^{\rm BW}_{abcd}=0$ and
   $D^aA^{{\rm BW}\star}_{abcd}=0$ [C:LORD-S4FIELD].
4. The duals of $A^{\rm BW}$ on its first and on its second pair agree, by (2·22). So $D^aA^{{\rm BW}\star}_{abcd}$ is the dual
   on the pair $cd$ of $D^aA^{\rm BW}_{abcd}$, and the second equation of step 3 follows from the first: (4·26) is
   equivalent to (4·27) alone [C:LORD-S4FIELD].
5. For any tensor skew in its first pair, the contraction with $\epsilon$ turns the divergence of the dual into the cyclic
   sum and back:
   $$D^aA^{{\rm BW}\star}_{abcd}=\tfrac{i}{6}\,\epsilon^{e}{}_{b}{}^{pq}\,D_{(e}A^{\rm BW}_{pq)cd},\qquad
   D_{(e}A^{\rm BW}_{pq)cd}=i\,\epsilon_{epq}{}^{r}\,D^aA^{{\rm BW}\star}_{arcd}.$$
   [C:LORD-S4FIELD] So (4·27) is equivalent to (4·28).

For spin 1 the same steps give that the BW equation of spin 1 with $D$ holds exactly when $D^af^{\rm em}_{ab}=0$ and
$D^af^{{\rm em}\star}_{ab}=\tfrac{i}{6}\epsilon^{e}{}_{b}{}^{pq}D_{(e}f^{\rm em}_{pq)}=0$, that is, exactly when $D^af^{\rm em}_{ab}=0$ and
(4·29) hold; unlike the two equations of spin 2, these two are independent [C:LORD-S4FIELD]. The programs confirm
each step at one point of a random configuration, with the point-dependent Dirac matrices, the spinor connection and
$\Xi$: steps 1, 3, 4 and 5 to the level of rounding, step 2 by ranks (8 for each system and for the two together, for
spin 2; 4 for spin 1), while the divergence and the cyclic sum themselves are not small, 0.567 and 0.567 in Python and
0.939 and 0.939 in Rust for spin 2 [C:LORD-S4FIELD]. Lord writes the first step of (4·26)--(4·28) as an implication; it
is an equivalence [C:LORD-S4FIELD].

*The potentials.* [Def] In flat space the cyclic equation (2·25) allows one to write the field through
potentials, (2·26), because the $\partial_a$ commute (the lemma of Poincare); the $D_a$ do not commute, so (4·28) no
longer allows it, and the same holds for (4·29) in place of (2·4) [R:LORD-PAPER]. Lord announces the way out: the
auxiliary fields $\omega_{abc}$ themselves will be the potentials of the spin-2 field (Section 6.3) [R:LORD-PAPER].

## 5.7 The gauge group: (4·30) to (4·32)

[Def] The equations with $D_a$ are invariant under a second group, the local changes of representation themselves
[R:LORD-PAPER]:
$$\begin{gathered}\psi^{\rm BW}\to\mathsf S\cdots\mathsf S\,\psi^{\rm BW},\qquad \gamma^a\to\mathsf S\gamma^a\mathsf S^{-1},\qquad \gamma^5\to\gamma^5,\qquad
d_a\to d_a,\\ \mathsf S=\mathsf S(x)=\mathsf S_{\rm LL}(\mathbf h(x))\ \text{ for any field }\mathbf h(x),\end{gathered}\tag*{(4·30)}$$
[C:LORD-S4GAUGE] provided the connection changes as
$$\Omega^{\rm sp}_a\ \to\ \mathsf S\,\Omega^{\rm sp}_a\,\mathsf S^{-1}+\big(d_a\mathsf S\big)\mathsf S^{-1},\tag*{(4·31)}$$
[C:LORD-S4GAUGE] that is
$$\omega_{abc}\ \to\ \omega_{abc}-\frac1{2g_{\rm gr}}\,\mathrm{tr}\Big[\gamma'_{bc}\,\big(d_a\mathsf S\big)\mathsf S^{-1}\Big],\qquad \gamma'_{bc}=\mathsf S\gamma_{bc}\mathsf S^{-1}.\tag*{(4·32)}$$
[C:LORD-S4GAUGE] *Derivation.* [Def] $\gamma^5=-\gamma^{\rm ch}_{\rm LL}$ is $\mathrm{diag}(1_2,-1_2)$, which commutes with the
block-diagonal $\mathsf S$. With $\psi'=\mathsf S\psi$ and $d'_a=d_a$, the requirement $D'_a\psi'=\mathsf SD_a\psi$ gives
(4·31) by the computation that gave (4·14), without the Lorentz matrix. Then
$\omega'_{abc}=-\mathrm{tr}(\gamma'_{bc}\Omega'_a)/(2g_{\rm gr})$, and
$\mathrm{tr}(\gamma'_{bc}\mathsf S\Omega_a\mathsf S^{-1})=\mathrm{tr}(\gamma_{bc}\Omega_a)$ gives (4·32). Finally, (4·19) in the new
representation reads $\mathsf S\big(d_a\gamma_b-[\Omega_a,\gamma_b]-\Xi'_{ba}{}^e\gamma_e\big)\mathsf S^{-1}=0$, because the terms
$\pm[(d_a\mathsf S)\mathsf S^{-1},\gamma'_b]$ cancel; so $\Xi'=\Xi$: the frame connection does not change. **Correction.**
Lord prints (4·31) with $+S\,d_aS^{-1}$ and (4·32) with $-(1/g)\,\mathrm{tr}[\gamma_{bc}S\,d_aS^{-1}]$ [R:LORD-PAPER]; the
sign of the inhomogeneous term is wrong in both, as in (4·14), and in his normalization the coefficient in (4·32) is
$1/(4g)$. The programs confirm (4·30) to (4·32) as written here, that $\Xi$ is invariant, and that the printed (4·31)
fails (residual 0.548 in Python, 0.657 in Rust, 1.177 in the Wolfram Language), as does the printed (4·32) with the old
or the new $\gamma_{bc}$ [C:LORD-S4GAUGE].

[Def] The two groups differ in what they move. A Lorentz transformation (4·12) leaves the matrices $\gamma^a(x)$ alone
and turns the derivations, $d_a\to(\mathsf L^{-1})_a{}^bd_b$; a gauge transformation (4·30) changes the matrices and leaves
the derivations alone. Section 7 shows that the gauge group is the local $\mathrm{SL}(2,\mathbb C)$ of the project.

## 5.8 Reference vectors, metric, affine connection and torsion: (4·33) to (4·44)

[Def] Lord introduces at each point four real, linearly independent *reference vectors*, labelled by $\mu=0,\dots,3$,
with frame components $E_a{}^\mu(x)$ (his $h_a^\mu$), smooth in $x$ [R:LORD-PAPER]. Their scalar products and the inverse
matrices are
$$g^{\mu\nu}=E_a{}^\mu\,E^{a\nu}=\eta^{ab}E_a{}^\mu E_b{}^\nu,\qquad g_{\mu\nu}=[g^{-1}]_{\mu\nu},\qquad
v_a=E_a{}^\mu v_\mu,\qquad \eta_{ab}=E_a{}^\mu E_{b\mu},\tag*{(4·33)--(4·36)}$$
[C:LORD-S4AFF] where Greek indices are raised and lowered with $g$, the Greek components of any frame quantity are
defined by the projection (4·35), and $E^a{}_\mu$ is the inverse matrix of $E_a{}^\mu$, so that
$v_\mu=E^a{}_\mu v_a$ [R:LORD-PAPER]. *Derivation of (4·36).* [Def] Write $H$ for the matrix with entries $E_a{}^\mu$
(row $a$). Then (4·34) is $g^{-1}=H^{\mathsf T}\eta H$, so $g=H^{-1}\eta(H^{\mathsf T})^{-1}$; the matrix of the
$E_{b\mu}=g_{\mu\nu}E_b{}^\nu$ is $Hg=\eta(H^{\mathsf T})^{-1}$, and $E_a{}^\mu E_{b\mu}=[H(Hg)^{\mathsf T}]_{ab}=[HH^{-1}\eta]_{ab}=\eta_{ab}$.
The programs confirm it [C:LORD-S4AFF].

[Def] **The affine connection.** Lord extends $D_a$ to Greek indices by requiring that the reference vectors have zero
derivative [R:LORD-PAPER]:
$$D_aE_b{}^\rho=d_aE_b{}^\rho-\Xi_{ba}{}^\rho+\Gamma^\rho{}_{ba}=0,\qquad D_av^\rho=d_av^\rho+\Gamma^\rho{}_{\mu a}\,v^\mu,\tag*{(4·37), (4·38)}$$
[C:LORD-S4AFF] where $\Xi_{ba}{}^\rho=\Xi_{ba}{}^eE_e{}^\rho$, $\Gamma^\rho{}_{ba}=E_b{}^\mu E_a{}^\nu\Gamma^\rho{}_{\mu\nu}$ and
$\Gamma^\rho{}_{\mu a}=E_a{}^\nu\Gamma^\rho{}_{\mu\nu}$; Lord's $\Gamma_{\mu\nu}{}^\rho$ is the project's $\Gamma^\rho{}_{\mu\nu}$, with
$\nu$ the direction of the derivative (Section 2.2). The first relation defines $\Gamma$:
$\Gamma^\rho{}_{\mu\nu}=E^b{}_\mu E^a{}_\nu\big(\Xi_{ba}{}^eE_e{}^\rho-d_aE_b{}^\rho\big)$ [Def]. **Correction.** Lord prints
$d_aE_a{}^\rho$ (his $d_ah_a^\rho$) in (4·37), where the index must be $b$, and $D_av^\mu$ on the left of (4·38), where it
must be $D_av^\rho$ [R:LORD-PAPER]. *Derivation of the agreement with (4·18).* [Def] For $v^\rho=E_e{}^\rho v^e$,
$d_av^\rho+\Gamma^\rho{}_{\mu a}v^\mu=(d_aE_e{}^\rho+\Gamma^\rho{}_{ea})v^e+E_e{}^\rho d_av^e=E_f{}^\rho\big(d_av^f+\Xi_{ea}{}^fv^e\big)=E_f{}^\rho D_av^f$
by (4·37) and (4·18). With $D_aE=0$ and $D_a\eta=0$ the metric $g_{\mu\nu}=E^a{}_\mu E^b{}_\nu\eta_{ab}$ has zero derivative,
$D_\mu g_{\rho\sigma}=0$, where $D_\mu=E^a{}_\mu D_a$. The programs confirm both, and find that the printed $d_aE_a{}^\rho$,
taken literally, gives a connection that does not keep the metric (residual 0.575 in Python, 0.896 in Rust, 1.107 in
the Wolfram Language) [C:LORD-S4AFF].

[Def] **Commuting derivations and coordinates.** With $d_\mu=E^a{}_\mu d_a$ (Lord: "taking note of the fact that
$d_\mu h_b^\nu$ is not zero"),
$$[d_\mu,d_\nu]=\tilde\Upsilon_{\mu\nu}{}^\rho\,d_\rho,\qquad \tilde\Upsilon_{\mu\nu}{}^\rho=\Upsilon_{\mu\nu}{}^\rho+\big(d_\mu E^a{}_\nu-d_\nu E^a{}_\mu\big)E_a{}^\rho ,\tag*{(4·39)}$$
[C:LORD-S4AFF] where $\Upsilon_{\mu\nu}{}^\rho=E^a{}_\mu E^b{}_\nu\Upsilon_{ab}{}^cE_c{}^\rho$ and Lord's $Y$ is written $\tilde\Upsilon$.
*Derivation.* [Def] $[E^a{}_\mu d_a,E^b{}_\nu d_b]=E^a{}_\mu(d_aE^c{}_\nu)d_c-E^b{}_\nu(d_bE^c{}_\mu)d_c+E^a{}_\mu E^b{}_\nu\Upsilon_{ab}{}^cd_c$,
and $d_c=E_c{}^\rho d_\rho$. Since the reference vectors are arbitrary apart from independence and smoothness, the
formalism is invariant under the point-dependent linear changes [R:LORD-PAPER]
$$E_a{}^\mu\to\mathsf G^\mu{}_\nu\,E_a{}^\nu ,\tag*{(4·40)}$$
[R:LORD-PAPER] (Lord's $G^\mu_\nu$, a field of invertible real matrices). Under (4·40), $d_\mu\to(\mathsf G^{-1})^\alpha{}_\mu d_\alpha$,
and the computation of (4·39) gives
$\tilde\Upsilon'_{\mu\nu}{}^\rho=(\mathsf G^{-1})^\alpha{}_\mu(\mathsf G^{-1})^\beta{}_\nu\big[\mathsf G^\rho{}_\sigma\tilde\Upsilon_{\alpha\beta}{}^\sigma-\big(d_\alpha\mathsf G^\rho{}_\beta-d_\beta\mathsf G^\rho{}_\alpha\big)\big]$,
using $d_\alpha(\mathsf G^{-1})=-\mathsf G^{-1}(d_\alpha\mathsf G)\mathsf G^{-1}$ [Def]. So $\tilde\Upsilon$ changes as a tensor exactly when
$$d_\rho\mathsf G^\mu{}_\nu-d_\nu\mathsf G^\mu{}_\rho=0 .\tag*{(4·41)}$$
[C:LORD-S4AFF] The programs confirm the law of change with matrices $\mathsf G$ whose determinant is not 1 (for example
$594/625$ in the Wolfram Language), so the real general linear group suffices where Lord writes
$\mathrm{SL}(4,\mathbb R)$ [C:LORD-S4AFF].

[Def] If the changes are restricted by (4·41), one may choose the derivations so that $\tilde\Upsilon=0$, and this choice
is kept by the restricted group [R:LORD-PAPER]. Then the $d_\mu$ commute, and four commuting, linearly independent
derivations are the partial derivatives $\partial_\mu$ of a coordinate system; (4·41) becomes
$\partial_\rho\mathsf G^\mu{}_\nu=\partial_\nu\mathsf G^\mu{}_\rho$, so $\mathsf G^\mu{}_\nu=\partial_\nu y^\mu$ for four functions $y^\mu$
(the lemma of Poincare), and (4·40) is the general change of coordinates $x\to y$ [R:LORD-PAPER]. In particular
$d_a=E_a{}^\mu\partial_\mu$: the reference vectors are the vierbein, and $g_{\mu\nu}$ is the metric in these coordinates
[Def]. The connection of (4·37) then changes as an affine connection:
$$\Gamma^\rho{}_{\mu\nu}\ \to\ (\mathsf G^{-1})^\beta{}_\nu\Big[(\mathsf G^{-1})^\alpha{}_\mu\,\Gamma^\sigma{}_{\alpha\beta}\,\mathsf G^\rho{}_\sigma+\mathsf G^\rho{}_\alpha\,\partial_\beta(\mathsf G^{-1})^\alpha{}_\mu\Big].\tag*{(4·42)}$$
[C:LORD-S4AFF] *Derivation.* [Def] With $\mathsf G^\rho{}_\sigma=\partial y^\rho/\partial x^\sigma$ and
$(\mathsf G^{-1})^\alpha{}_\mu=\partial x^\alpha/\partial y^\mu$, (4·42) is the usual law
$\Gamma'^\rho{}_{\mu\nu}=\frac{\partial y^\rho}{\partial x^\sigma}\frac{\partial x^\alpha}{\partial y^\mu}\frac{\partial x^\beta}{\partial y^\nu}\Gamma^\sigma{}_{\alpha\beta}
+\frac{\partial y^\rho}{\partial x^\alpha}\frac{\partial^2x^\alpha}{\partial y^\nu\partial y^\mu}$, which follows from (4·37) because
$E_a{}^\mu$ changes into $\mathsf G^\mu{}_\nu E_a{}^\nu$ while $\Xi_{ba}{}^e$ and $d_a$ are unchanged. **Correction.** Lord
prints the first factor as $(G^{-1})^\rho_\nu$; the upper index must be the summed $\beta$, which the programs confirm, for
changes with determinants 1.801 (Python) and 2.837 (Rust) at the point tested and exactly in the Wolfram Language
[C:LORD-S4AFF]. Lord notes that $\Gamma$ is thus an affine connection, or equivalently the auxiliary field of the
"Yang-Mills" group of the changes (4·40) [R:LORD-PAPER].

[Def] **Symmetric part and torsion.** Write $\Gamma_{\tau\mu\nu}=g_{\tau\rho}\Gamma^\rho{}_{\mu\nu}$ and define the torsion
(Lord's $T$) and its lowered form by
$$\tfrac12\big(\Gamma^\rho{}_{\mu\nu}-\Gamma^\rho{}_{\nu\mu}\big)=\tfrac12\,\mathbb T_{\mu\nu}{}^\rho,\qquad \mathbb T_{\mu\nu\tau}=g_{\tau\rho}\mathbb T_{\mu\nu}{}^\rho .\tag*{(4·44)}$$
[C:LORD-S4AFF] The inhomogeneous term of (4·42) is symmetric in $\mu$ and $\nu$, because
$\partial^2x^\alpha/\partial y^\nu\partial y^\mu$ is; so it cancels in $\mathbb T$, and the torsion is a tensor, as the programs
confirm [C:LORD-S4AFF]. From $D_\nu g_{\mu\tau}=0$, that is $\partial_\nu g_{\mu\tau}=\Gamma_{\tau\mu\nu}+\Gamma_{\mu\tau\nu}$, Lord finds
the symmetric part:
$$\tfrac12\big(\Gamma^\rho{}_{\mu\nu}+\Gamma^\rho{}_{\nu\mu}\big)=\tfrac12g^{\rho\sigma}\big(\partial_\nu g_{\sigma\mu}+\partial_\mu g_{\nu\sigma}-\partial_\sigma g_{\mu\nu}
+\mathbb T_{\nu\sigma\mu}+\mathbb T_{\mu\sigma\nu}\big).\tag*{(4·43)}$$
[C:LORD-S4AFF] *Derivation.* [Def] Writing $\partial_\nu g_{\sigma\mu}$, $\partial_\mu g_{\nu\sigma}$ and $\partial_\sigma g_{\mu\nu}$ by the
relation above and using $\Gamma_{\mu\sigma\nu}-\Gamma_{\mu\nu\sigma}=\mathbb T_{\sigma\nu\mu}$ and
$\Gamma_{\nu\sigma\mu}-\Gamma_{\nu\mu\sigma}=\mathbb T_{\sigma\mu\nu}$, the combination
$\partial_\nu g_{\sigma\mu}+\partial_\mu g_{\nu\sigma}-\partial_\sigma g_{\mu\nu}$ equals
$\Gamma_{\sigma\mu\nu}+\Gamma_{\sigma\nu\mu}+\mathbb T_{\sigma\nu\mu}+\mathbb T_{\sigma\mu\nu}$, and the antisymmetry
$\mathbb T_{\sigma\nu\mu}=-\mathbb T_{\nu\sigma\mu}$ gives (4·43). **Correction.** Lord writes a middle member,
$\{{}^{\,\rho}_{\mu\nu}\}$, the Christoffel symbol $\tfrac12g^{\rho\sigma}(\partial_\nu g_{\sigma\mu}+\partial_\mu g_{\nu\sigma}-\partial_\sigma g_{\mu\nu})$;
the equality with it holds only when the torsion is absent, while the right-hand member holds in general. The programs
confirm the right-hand member and find the Christoffel symbol alone off by 1.117 (Python), 1.115 (Rust) and exactly in
the Wolfram Language [C:LORD-S4AFF].

## 5.9 Curvature and the Bianchi identities: (4·45) to (4·51)

[Def] With the coordinates of Section 5.8, a covector has $D_\nu v_\rho=\partial_\nu v_\rho-\Gamma^\tau{}_{\rho\nu}v_\tau$ (so that
$D_\nu$ of an invariant is $\partial_\nu$ of it), and the commutator of two derivatives is [R:LORD-PAPER]
$$[D_\mu,D_\nu]\,v_\rho=R^{\rm Lo}_{\mu\nu\rho}{}^\sigma\,v_\sigma+\mathbb T_{\mu\nu}{}^\sigma D_\sigma v_\rho ,\qquad
R^{\rm Lo}_{\mu\nu\rho}{}^\sigma=\partial_\nu\Gamma^\sigma{}_{\rho\mu}-\partial_\mu\Gamma^\sigma{}_{\rho\nu}+\Gamma^\tau{}_{\rho\mu}\Gamma^\sigma{}_{\tau\nu}-\Gamma^\tau{}_{\rho\nu}\Gamma^\sigma{}_{\tau\mu}.\tag*{(4·45), (4·46)}$$
[C:LORD-S4CURV] *Derivation.* [Def] $D_\mu D_\nu v_\rho=\partial_\mu(D_\nu v_\rho)-\Gamma^\tau{}_{\nu\mu}D_\tau v_\rho-\Gamma^\tau{}_{\rho\mu}D_\nu v_\tau$.
In the difference of the two orders the second derivatives of $v$ cancel, and so do the terms with one derivative of
$v$ that come from the first and the last term, which are symmetric in $\mu\nu$; the terms $-(\Gamma^\tau{}_{\nu\mu}-\Gamma^\tau{}_{\mu\nu})D_\tau v_\rho$ give the torsion term, and
the terms without derivatives of $v$ give (4·46). For a scalar, $[D_\mu,D_\nu]f=\mathbb T_{\mu\nu}{}^\sigma\partial_\sigma f$
[Def].

[Def] For a Dirac spinor, $D_\mu\psi=\partial_\mu\psi-\Omega^{\rm sp}_\mu\psi$ with $\Omega^{\rm sp}_\mu=E^a{}_\mu\Omega^{\rm sp}_a$, and the
same computation gives
$$[D_\mu,D_\nu]\,\psi=F_{\mu\nu}\,\psi+\mathbb T_{\mu\nu}{}^\sigma D_\sigma\psi ,\qquad
F_{\mu\nu}=\partial_\nu\Omega^{\rm sp}_\mu-\partial_\mu\Omega^{\rm sp}_\nu+\big[\Omega^{\rm sp}_\mu,\Omega^{\rm sp}_\nu\big]=\tfrac14R^{\rm Lo}_{\mu\nu\alpha\beta}\,\gamma^{\alpha\beta}(x),\tag*{(4·47), (4·48)}$$
[C:LORD-S4CURV] where $\gamma^\alpha(x)=E_a{}^\alpha\gamma^a(x)$. *Derivation of the factor.* [Def] By (4·19),
$D_\mu\gamma_\rho=0$, so $[D_\mu,D_\nu]\gamma_\rho=0$; for $\gamma_\rho$, which carries two spinor indices and one covector
index, the commutator is $[F_{\mu\nu},\gamma_\rho]+R^{\rm Lo}_{\mu\nu\rho}{}^\sigma\gamma_\sigma$ (the torsion term drops out
because $D_\sigma\gamma_\rho=0$). The matrix $F_{\mu\nu}$ lies in the six-dimensional space of Section 5.4, which does
not depend on the point and is closed under commutators, so $F_{\mu\nu}=F_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}(x)$ with
$F_{\mu\nu\alpha\beta}=-F_{\mu\nu\beta\alpha}$. By (ii) of Section 5.5,
$[F_{\mu\nu},\gamma_\rho]=2(F_{\mu\nu\alpha\rho}-F_{\mu\nu\rho\alpha})\gamma^\alpha=-4F_{\mu\nu\rho}{}^\sigma\gamma_\sigma$, and comparing with
$-R^{\rm Lo}_{\mu\nu\rho}{}^\sigma\gamma_\sigma$ gives $F_{\mu\nu\alpha\beta}=\tfrac14R^{\rm Lo}_{\mu\nu\alpha\beta}$, because the $\gamma_\sigma$ are linearly independent;
$R^{\rm Lo}_{\mu\nu\rho\sigma}$ is indeed antisymmetric in $\rho\sigma$, by (4·45) applied to $g_{\rho\sigma}$, since
$D_\mu g_{\rho\sigma}=0$ (Section 5.8).
**Correction.** Lord prints $\tfrac12$ in (4·47) and (4·48) [R:LORD-PAPER]; the coefficient does not depend on the
normalization of $\Omega^{\rm sp}$. The programs confirm $\tfrac14$ and find that $\tfrac12$ fails (residual 2.015 in
Python, 1.334 in Rust, 23.609 in the Wolfram Language) [C:LORD-S4CURV].

[Def] **The Bianchi identities.** For any three operators, the sum over the cyclic orders of $\tau\mu\nu$ of
$[D_\tau,[D_\mu,D_\nu]]$ equals 0 (the Jacobi identity (4·49)); for the covariant derivatives it holds as an identity
between the third derivatives $D_\tau D_\mu D_\nu v_\rho$, which the programs confirm [C:LORD-S4CURV]. Lord's index
$\lambda$ is written $\tau$ here. Expanding each commutator by (4·45) gives [R:LORD-PAPER]
$$D_{(\tau}R^{\rm Lo}_{\mu\nu)\rho}{}^\sigma=-\mathbb T_{(\tau\mu}{}^\alpha R^{\rm Lo}_{\nu)\alpha\rho}{}^\sigma,\qquad
R^{\rm Lo}_{(\tau\mu\nu)}{}^\sigma=+D_{(\tau}\mathbb T_{\mu\nu)}{}^\sigma+\mathbb T_{(\tau\mu}{}^\alpha\,\mathbb T_{\nu)\alpha}{}^\sigma .\tag*{(4·50), (4·51)}$$
[C:LORD-S4CURV] *Derivation.* [Def] Apply the identity to a covector: the sum over cyclic orders of
$D_\tau([D_\mu,D_\nu]v_\rho)-[D_\mu,D_\nu](D_\tau v_\rho)$ equals 0. By (4·45) the first part is
$(D_\tau R^{\rm Lo}_{\mu\nu\rho}{}^\sigma)v_\sigma+R^{\rm Lo}_{\mu\nu\rho}{}^\sigma D_\tau v_\sigma+(D_\tau\mathbb T_{\mu\nu}{}^\sigma)D_\sigma v_\rho+\mathbb T_{\mu\nu}{}^\sigma D_\tau D_\sigma v_\rho$,
and the second, the commutator acting on the tensor $D_\tau v_\rho$, is
$R^{\rm Lo}_{\mu\nu\tau}{}^\sigma D_\sigma v_\rho+R^{\rm Lo}_{\mu\nu\rho}{}^\sigma D_\tau v_\sigma+\mathbb T_{\mu\nu}{}^\sigma D_\sigma D_\tau v_\rho$.
The terms $R\,D_\tau v_\sigma$ cancel, and $\mathbb T_{\mu\nu}{}^\sigma(D_\tau D_\sigma-D_\sigma D_\tau)v_\rho$ is given by (4·45) once more.
At a point, $v_\sigma$ and $D_\sigma v_\rho$ can be chosen independently, so their coefficients give separately, after cyclic
relabelling, the two identities (4·50) and (4·51). With zero torsion they are the familiar
$D_{(\tau}R^{\rm Lo}_{\mu\nu)\rho}{}^\sigma=0$ and $R^{\rm Lo}_{(\tau\mu\nu)}{}^\sigma=0$. **Correction.** Lord prints (4·50) without
the index $\alpha$ on the torsion, and (4·51) with minus signs on both terms of the right side [R:LORD-PAPER]. The
programs confirm (4·50) as written here, for a general connection and for the connection (4·37), and confirm the plus
signs of (4·51), the printed signs failing with residuals 1.253 and 5.802 (Python), 1.417 and 5.420 (Rust), 5.145 and
64.713 (Wolfram Language) for the two connections [C:LORD-S4CURV].

**The conclusion of Lord's Section 4.** Once the changes (4·40) are the changes of coordinates and $\Gamma$ is an affine
connection, the $g_{\mu\nu}$ are the components of a metric. Any field equation for the fields $\omega_{\mu\nu\rho}$
becomes an equation for the metric, which must therefore be treated as a physical field, as in general relativity
[R:LORD-PAPER]. Lord's summary is that the coupling (4·13), together with the requirement that the $d_a$ be
combinations of the $\partial_\mu$, makes a curved space-time necessary [R:LORD-PAPER]. The corrections of this section
are listed together in Section 2.4; none of them changes this conclusion [C:LORD-S4CONN] [C:LORD-S4XI]
[C:LORD-S4GAUGE] [C:LORD-S4AFF] [C:LORD-S4CURV].

# 6. Lord's Section 5: from the gauge theory to Einstein's equations

Lord's last section shows in what sense the generalized Bargmann-Wigner theory of his Section 4 is the flat theory of
his Sections 1 and 2 when the coupling goes to 0, how the auxiliary fields become the potentials of the spin-2 field,
and how the trace condition of that field becomes Einstein's equations, first in empty space and then with a source
[R:LORD-PAPER]. Every equation of the section that this document uses is restated below in the symbols of the project
and derived. The programs check in Python and in the Wolfram Language each equation that is tagged with a computed claim (equations
(5·1), (5·8) and (5·17) to (5·20) are cited, not checked), and where the printed equation does
not follow from Lord's definitions they confirm the corrected form and that the printed form fails [C:LORD-S5GAUGE]
[C:LORD-S5LIM] [C:LORD-S5POT] [C:LORD-S5EIN] [C:LORD-SIGN].

[Def] **Conventions of this section.** Greek indices refer to the coordinates of Section 5.8 and are raised and lowered
with the metric $g_{\mu\nu}$; $\partial_\mu$ is the coordinate derivative, and $D_\mu=E^a{}_\mu D_a$ is the covariant
derivative of Section 5.9, which acts on Greek indices through the affine connection $\Gamma^\rho{}_{\mu\nu}$ ($\nu$ is
the direction of the derivative, Section 2.2) and on spinor indices through $\Omega^{\rm sp}_\mu=E^a{}_\mu\Omega^{\rm sp}_a$.
From Section 6.3 on, the torsion (4·44) is taken to be absent, as Lord assumes [R:LORD-PAPER]; then $\Gamma^\rho{}_{\mu\nu}$
is the Christoffel symbol (4·43). Lord uses the letter $g$ both for his coupling and for the metric; here the coupling
is $g_{\rm gr}$. His summed index $\lambda$ is written $\tau$, and the fields of the spin-2 theory carry the label BW, as
in Section 4. The orders $O(g_{\rm gr}^2)$ refer to the limit of Section 6.2, in which the fields $a^{\rm BW}{}_a{}^\rho$ and
$\omega_{abc}$ are held fixed.

## 6.1 The generalized theory and the special gauge: (5·1), (5·2)

[Def] In the curved space-time of Section 5.8 the Bargmann-Wigner equations (1·18) become, with the derivative (4·13) and
the matrices $\gamma^\mu(x)=E_a{}^\mu\gamma^a(x)$ [R:LORD-PAPER],
$$\gamma^{\mu}(x){}_{A_1}{}^{E}\,D_\mu\psi^{\rm BW}_{EA_2\dots A_{2s}}=m\,\psi^{\rm BW}_{A_1A_2\dots A_{2s}},\qquad \gamma^\mu(x)\,D_\mu=\gamma^a(x)\,D_a ,\tag*{(5·1)}$$
[Def] where the second relation holds because $E_a{}^\mu E^b{}_\mu=\delta_a^b$. Lord asks in what sense (5·1) gives back
the flat theory when the coupling $g_{\rm gr}$ of (4·15) goes to 0 [R:LORD-PAPER]. In that limit space-time should become
flat, the coordinates Cartesian ($g_{\mu\nu}\to\eta_{\mu\nu}$), the reference vectors aligned with them, and the matrices
$\gamma^a(x)$ constant; to make the last possible, he first removes the freedom (4·30) by a choice of gauge
[R:LORD-PAPER].

[Def] **The special gauge.** By Section 5.1, $\gamma^a(x)=\mathsf S(x)\,\gamma^a_{\rm LL}\,\mathsf S(x)^{-1}$ with
$\mathsf S(x)=\mathsf S_{\rm LL}(\mathbf h(x))$. The transformation (4·30) with the matrix field
$\mathsf S(x)^{-1}=\mathsf S_{\rm LL}(\mathbf h(x)^{-1})$ (the map $\mathsf S_{\rm LL}$ is multiplicative) makes the Dirac
matrices constant, $\gamma^a(x)=\gamma^a_{\rm LL}$ and $\sigma^a(x)=\sigma^a$. This is Lord's *special gauge*, and it freezes
the group (4·30) [R:LORD-PAPER]: a matrix $\mathsf S_{\rm LL}(\mathbf k)=\mathrm{diag}(M,(M^\dagger)^{-1})$ that keeps every
$\gamma^a_{\rm LL}$ has $M\sigma^aM^\dagger=\sigma^a$ for every $a$; the case $a=0$ gives $MM^\dagger=1_2$, so $M$ commutes with
the three Pauli matrices and is a multiple of $1_2$, and $\det M=1$ leaves $M=\pm1_2$ [Def]. In this gauge
$d_a\gamma_b=0$, and the frame connection (4·20) becomes
$$\Xi_{bae}=g_{\rm gr}\,\omega_{abe}.\tag*{(5·2)}$$
[C:LORD-S5GAUGE] **Correction.** Lord prints $C_{bae}=g\,a_{abe}$ [R:LORD-PAPER]. This is the form written here, with his
$a_{abc}$ in the place of the project's $\omega_{abc}$: it holds when the spinor connection is normalized as
$\Gamma_a=\tfrac14g\,a_{abc}\gamma^{bc}$, while with his own normalization (4·15), $\omega_{abc}=2a_{abc}$, the correct form is
$C_{bae}=2g\,a_{abe}$; the printed form comes from Lord's printed (4·20), whose misprint is discussed in Section 5.5.
The programs confirm (5·2) in both normalizations and find that the printed form, with (4·15) as printed, fails by
0.826 in Python and as an identity in the 24 symbols $a_{abc}$ in the Wolfram Language [C:LORD-S5GAUGE]. With $\omega_{abc}$ held fixed, $\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\omega_{abc}\gamma^{bc}_{\rm LL}$
and $\Xi_{ba}{}^e$ go to 0 with $g_{\rm gr}$, so $D_a\to d_a$ on quantities with spinor indices and frame indices
[R:LORD-PAPER].

## 6.2 The limit of a weak coupling: (5·3) to (5·7)

[Def] Lord lets the reference vectors change with the coupling so that a field $a^{\rm BW}{}_a{}^\rho$, defined by the
first relation below, stays fixed; a small change $\delta g_{\rm gr}$ of the coupling then changes the reference vectors by
the second [R:LORD-PAPER]:
$$E_a{}^\rho=\delta_a{}^\rho+\tfrac12\,g_{\rm gr}\,a^{\rm BW}{}_a{}^\rho,\qquad \delta E_a{}^\rho=\tfrac12\,\delta g_{\rm gr}\,a^{\rm BW}{}_a{}^\rho .\tag*{(5·3), (5·4)}$$
[C:LORD-S5LIM] **Correction.** Lord prints (5·3) as $h_a{}^\rho=\delta_a{}^\rho+g\,a_a{}^\rho$ [R:LORD-PAPER]; with $a$ fixed this
would give $\delta h=\delta g\,a$, twice the change (5·4) that he states next. His (5·4), (5·5) and the limit of (5·6) all
follow from the form written here, and the printed form fails them: it leaves residuals of 5.761 in (5·5) and 0.937 in
the limit of (5·6) in Python, and coefficients up to 0.688 and 0.500 in the Wolfram Language [C:LORD-S5LIM].

[Def] For convenience Lord writes $a^{\rm BW}_{\mu\sigma}=E^a{}_\mu\,a^{\rm BW}{}_a{}^\rho g_{\rho\sigma}$ as if it were a tensor
[R:LORD-PAPER]. The relation $\eta_{ab}=E_a{}^\mu E_b{}^\nu g_{\mu\nu}$ must be kept by (5·4), so the metric changes by
$$\delta g_{\rho\sigma}=-\tfrac12\,\delta g_{\rm gr}\,\big(a^{\rm BW}_{\rho\sigma}+a^{\rm BW}_{\sigma\rho}\big).\tag*{(5·5)}$$
[C:LORD-S5LIM] *Derivation.* [Def] By (4·34), $\delta g^{\mu\nu}=\eta^{ab}\big(\delta E_a{}^\mu E_b{}^\nu+E_a{}^\mu\delta E_b{}^\nu\big)$,
and $g_{\rho\mu}g^{\mu\nu}=\delta_\rho^\nu$ gives $\delta g_{\rho\sigma}=-g_{\rho\mu}g_{\sigma\nu}\,\delta g^{\mu\nu}$. With (5·4) and
$\eta^{ab}E_{b\sigma}=E^a{}_\sigma$ (which is (4·36)), the first term becomes
$-\tfrac12\delta g_{\rm gr}\,E^a{}_\sigma\,a^{\rm BW}{}_a{}^\mu g_{\mu\rho}=-\tfrac12\delta g_{\rm gr}\,a^{\rm BW}_{\sigma\rho}$, and the second,
in the same way, $-\tfrac12\delta g_{\rm gr}\,a^{\rm BW}_{\rho\sigma}$. The programs confirm (5·5) for a random field
$a^{\rm BW}$, to rounding in Python at the coupling 0.3 and identically in the coupling in the Wolfram Language
[C:LORD-S5LIM].

[Def] **A change of shape, not of coordinates.** A change of coordinates $y^\mu=x^\mu+\xi^\mu(x)$ with small $\xi$ changes the
reference vectors by $\delta E_a{}^\mu=E_a{}^\nu\partial_\nu\xi^\mu$, which has the form (5·4) only if $E^a{}_\nu a^{\rm BW}{}_a{}^\mu$
is proportional to $\partial_\nu\xi^\mu$; that requires $\partial_\mu a^{\rm BW}{}_\nu{}^\rho=\partial_\nu a^{\rm BW}{}_\mu{}^\rho$, with
$a^{\rm BW}{}_\nu{}^\rho=E^a{}_\nu a^{\rm BW}{}_a{}^\rho$ [R:LORD-PAPER]. In general, therefore, (5·5) changes the geometry of
space-time and not only its coordinates; and when the coupling is taken to 0 by a sequence of changes (5·4),
$E_a{}^\rho\to\delta_a{}^\rho$ and the metric becomes $\eta_{\mu\nu}$ [R:LORD-PAPER].

[Def] **The secondary potentials.** Lord defines $A^{\rm BW}_{\mu\nu}$ by the deviation of the metric from $\eta$:
$$g_{\mu\nu}=\eta_{\mu\nu}+g_{\rm gr}\,A^{\rm BW}_{\mu\nu},\qquad A^{\rm BW}_{\mu\nu}\ \to\ -\tfrac12\big(a^{\rm BW}_{\mu\nu}+a^{\rm BW}_{\nu\mu}\big)\quad\text{as } g_{\rm gr}\to0 .\tag*{(5·6)}$$
[C:LORD-S5LIM] *Derivation of the limit.* [Def] By (4·34) and (5·3),
$g^{\mu\nu}=\eta^{\mu\nu}+\tfrac12g_{\rm gr}\big(a^{{\rm BW}\mu\nu}+a^{{\rm BW}\nu\mu}\big)+O(g_{\rm gr}^2)$, with the indices of $a^{\rm BW}$
moved by $\eta$ at this order, and the inverse matrix is
$g_{\mu\nu}=\eta_{\mu\nu}-\tfrac12g_{\rm gr}\big(a^{\rm BW}_{\mu\nu}+a^{\rm BW}_{\nu\mu}\big)+O(g_{\rm gr}^2)$. The field $A^{\rm BW}_{\mu\nu}$
is not a tensor under changes of coordinates, but it stays finite in the limit [R:LORD-PAPER]. Lord announces that the
limit uncouples the gravitational field from the other fields and from itself while leaving it finite, so that a
linear spin-2 theory in flat space-time remains, the Bargmann-Wigner theory of spin 2 [R:LORD-PAPER].

[Def] In the limit (5·1) becomes the flat equations (1·18): the metric becomes $\eta_{\mu\nu}$, the matrices $\gamma^\mu(x)$
become the constant $\gamma^a_{\rm LL}$ (special gauge, $E_a{}^\mu\to\delta_a{}^\mu$), and $D_\mu$ becomes $\partial_\mu$ on spinors
because $\Omega^{\rm sp}_\mu\to0$ [R:LORD-PAPER]. For Greek indices the connection (4·37) is needed; write
$\Gamma^\rho{}_{b\mu}=E_b{}^\nu\,\Gamma^\rho{}_{\nu\mu}$. In the special gauge, with (5·2) and (5·3),
$$\Gamma^\rho{}_{b\mu}=g_{\rm gr}\Big[\omega_{\mu b}{}^\rho-\tfrac12\,\partial_\mu a^{\rm BW}{}_b{}^\rho\Big]+O(g_{\rm gr}^2),\tag*{(5·7)}$$
[C:LORD-S5LIM] so the connection goes to 0 with the coupling, and $D_\mu\to\partial_\mu$ for all quantities: spinors, frame
tensors and coordinate tensors [R:LORD-PAPER]. *Derivation.* [Def] Solving (4·37) for the connection,
$\Gamma^\rho{}_{ba}=\Xi_{ba}{}^eE_e{}^\rho-d_aE_b{}^\rho$. By (5·2), $\Xi_{ba}{}^eE_e{}^\rho=g_{\rm gr}\,\omega_{ab}{}^\rho+O(g_{\rm gr}^2)$;
by (5·3) and $d_a=E_a{}^\nu\partial_\nu$, $d_aE_b{}^\rho=\tfrac12g_{\rm gr}\,\partial_aa^{\rm BW}{}_b{}^\rho+O(g_{\rm gr}^2)$; and the frame
index $a$ of the direction becomes the coordinate index $\mu$ through $E^a{}_\mu=\delta^a{}_\mu+O(g_{\rm gr})$. **Correction.**
Lord prints the first term as $a_{b\mu}{}^\rho$ [R:LORD-PAPER]; the first index of the auxiliary field must be the
direction of the derivative, $\mu$, as in (4·15), and with his normalization (4·15) the term is $2g\,a_{\mu b}{}^\rho$. The
programs confirm (5·7) in both normalizations and find the printed form wrong in either, with residuals 2.565 and 1.650
in Python and coefficients up to 4.667 and 3.000 in the Wolfram Language [C:LORD-S5LIM].

## 6.3 The potentials of the spin-2 field: (5·8) to (5·16)

[Def] In curved space-time the spinor $\psi^{\rm BW}_{ABCD}$ is again expressed by a real tensor $A^{\rm BW}_{\mu\nu\rho\sigma}$ with
the symmetries (2·19) to (2·22); the only change is that the dual of a skew pair of indices is taken with
$(\det E)\,\epsilon_{\mu\nu\rho\sigma}=E^a{}_\mu E^b{}_\nu E^c{}_\rho E^d{}_\sigma\,\epsilon_{abcd}$ in the place of $\epsilon_{\mu\nu\rho\sigma}$
[R:LORD-PAPER]. For $m=0$, (5·1) gives, as (4·28) did with frame indices,
$$D_{(\mu}A^{\rm BW}_{\nu\rho)\sigma\tau}=0,\tag*{(5·8)}$$
[R:LORD-PAPER] which does not allow potentials to be defined by (2·26), because the $D_\mu$ do not commute (Section 5.6)
[R:LORD-PAPER]. The potentials must be defined so that (2·26) is recovered in the limit, and Lord's answer is that the
auxiliary fields themselves are the potentials of the spin-2 field [R:LORD-PAPER].

[Def] **The curvature has the symmetries of the spin-2 field.** With zero torsion, the identities (4·50) and (4·51) become
$$D_{(\tau}R^{\rm Lo}_{\mu\nu)\rho\sigma}=0,\qquad R^{\rm Lo}_{(\mu\nu\rho)\sigma}=0,$$
[C:LORD-S4CURV] which are (5·8) and the cyclic symmetry (2·21) for $R^{\rm Lo}$ in the place of $A^{\rm BW}$ [R:LORD-PAPER]. The
tensor $R^{\rm Lo}_{\mu\nu\rho\sigma}=R^{\rm Lo}_{\mu\nu\rho}{}^\tau g_{\tau\sigma}$ is skew in $\mu\nu$ by its definition as a commutator and
in $\rho\sigma$ because $D_\mu g_{\rho\sigma}=0$ (Section 5.9), and the pair symmetry follows from these and the cyclic
symmetry by the classical argument, which adds the four cyclic identities that begin with each of the four indices
[Def]. So the curvature has every property of the spin-2 tensor except the trace condition (2·20), which will be a
field equation (Section 6.4) [Def].

[Def] **Spin 1 as a model.** For a skew tensor, $D_\mu f^{\rm em}_{\rho\sigma}=\partial_\mu f^{\rm em}_{\rho\sigma}-\Gamma^\tau{}_{\rho\mu}f^{\rm em}_{\tau\sigma}-\Gamma^\tau{}_{\sigma\mu}f^{\rm em}_{\rho\tau}$,
and in the sum over the cyclic orders of $\mu\rho\sigma$ the six connection terms pair into torsion,
$D_{(\mu}f^{\rm em}_{\rho\sigma)}=\partial_{(\mu}f^{\rm em}_{\rho\sigma)}-\mathbb T_{\rho\mu}{}^\tau f^{\rm em}_{\tau\sigma}-\mathbb T_{\sigma\rho}{}^\tau f^{\rm em}_{\tau\mu}-\mathbb T_{\mu\sigma}{}^\tau f^{\rm em}_{\tau\rho}$,
so that with zero torsion [C:LORD-S5CYC]
$$D_{(\mu}f^{\rm em}_{\rho\sigma)}=\partial_{(\mu}f^{\rm em}_{\rho\sigma)},\qquad f^{\rm em}_{\mu\nu}=\partial_\nu A^{\rm em}_\mu-\partial_\mu A^{\rm em}_\nu .\tag*{(5·9), (5·10)}$$
[C:LORD-S5CYC] The curved second Maxwell equation (4·29) is then the flat cyclic identity, and the potentials (5·10)
exist by the lemma of Poincare [R:LORD-PAPER]. Lord's (5·10) is (2·6) with the opposite sign of the potential, a convention without
consequence [Def]. For a covector, $D_\mu A_\nu-D_\nu A_\mu=\partial_\mu A_\nu-\partial_\nu A_\mu-\mathbb T_{\nu\mu}{}^\tau A_\tau$, so with
zero torsion the curl needs no connection, as Lord notes [R:LORD-PAPER]. The programs confirm the two formulas with
torsion for an arbitrary connection, and that without torsion the connection drops out [C:LORD-S5CYC].

[Def] **The symmetric potentials.** Lord defines a field $B^{\rm BW}$ by the connection itself (his $\Gamma_{\mu\nu\rho}=gB_{\mu\nu\rho}$,
written here in the project's order of indices), and finds it from the metric:
$$B^{\rm BW}_{\mu\nu\rho}=\frac1{g_{\rm gr}}\,g_{\rho\sigma}\,\Gamma^\sigma{}_{\mu\nu},\qquad
B^{\rm BW}_{\mu\nu\rho}=\tfrac12\big(\partial_\nu A^{\rm BW}_{\rho\mu}+\partial_\mu A^{\rm BW}_{\nu\rho}-\partial_\rho A^{\rm BW}_{\mu\nu}\big).\tag*{(5·11), (5·12)}$$
[C:LORD-S5POT] The field $B^{\rm BW}$ stays finite as $g_{\rm gr}\to0$, and with zero torsion it is symmetric in $\mu\nu$
[R:LORD-PAPER]. *Derivation of (5·12).* [Def] With zero torsion (4·43) gives
$\Gamma^\sigma{}_{\mu\nu}=\tfrac12g^{\sigma\tau}\big(\partial_\nu g_{\tau\mu}+\partial_\mu g_{\nu\tau}-\partial_\tau g_{\mu\nu}\big)$, so
$g_{\rho\sigma}\Gamma^\sigma{}_{\mu\nu}=\tfrac12\big(\partial_\nu g_{\rho\mu}+\partial_\mu g_{\nu\rho}-\partial_\rho g_{\mu\nu}\big)$; by (5·6) the derivatives
of $g_{\mu\nu}$ are $g_{\rm gr}$ times those of $A^{\rm BW}_{\mu\nu}$, because $\eta_{\mu\nu}$ is constant. The relation is exact at
every coupling, and it has the form of (2·35) [Def]. The programs confirm it to rounding in Python at the coupling 0.83
and exactly in the Wolfram Language [C:LORD-S5POT].

[Def] **The field tensor.** Lord defines the spin-2 tensor by the curvature,
$$A^{\rm BW}_{\mu\nu\rho\sigma}=\frac2{g_{\rm gr}}\,R^{\rm Lo}_{\mu\nu\rho\sigma},\tag*{(5·13)}$$
[R:LORD-PAPER] which has a finite limit, and (4·46) with $\Gamma^\sigma{}_{\rho\mu}=g_{\rm gr}B^{\rm BW}_{\rho\mu}{}^\sigma$, where
$B^{\rm BW}_{\rho\mu}{}^\sigma=g^{\sigma\tau}B^{\rm BW}_{\rho\mu\tau}$, gives exactly
$$A^{\rm BW}_{\mu\nu\rho}{}^\sigma=2\big(\partial_\nu B^{\rm BW}_{\rho\mu}{}^\sigma-\partial_\mu B^{\rm BW}_{\rho\nu}{}^\sigma\big)+2g_{\rm gr}\big(B^{\rm BW}_{\rho\mu}{}^\tau B^{\rm BW}_{\tau\nu}{}^\sigma-B^{\rm BW}_{\rho\nu}{}^\tau B^{\rm BW}_{\tau\mu}{}^\sigma\big).\tag*{(5·14)}$$
[C:LORD-S5POT] **Correction.** Lord prints $\partial_\nu$ in both derivative terms [R:LORD-PAPER]; the second must be $\partial_\mu$,
as (4·46) shows, and the programs find the printed form off by 2.465 in Python and by coefficients up to 11.333 in the
Wolfram Language [C:LORD-S5POT]. *The limit.* [Def] As $g_{\rm gr}\to0$ the quadratic term drops out and the indices are
moved with $\eta$. By (5·12), $B^{\rm BW}_{\mu\rho\sigma}+B^{\rm BW}_{\mu\sigma\rho}=\partial_\mu A^{\rm BW}_{\rho\sigma}$, because the other four
terms cancel in pairs when $A^{\rm BW}_{\rho\sigma}$ is symmetric. With the symmetry of $B^{\rm BW}$ in its first two indices
this gives $\partial_\nu B^{\rm BW}_{\rho\mu\sigma}=\partial_\nu\partial_\mu A^{\rm BW}_{\rho\sigma}-\partial_\nu B^{\rm BW}_{\mu\sigma\rho}$, and the same with $\mu$
and $\nu$ exchanged; in the difference the second derivatives of $A^{\rm BW}$ cancel, and
$$\lim_{g_{\rm gr}\to0}A^{\rm BW}_{\mu\nu\rho\sigma}=2\big(\partial_\mu B^{\rm BW}_{\nu\sigma\rho}-\partial_\nu B^{\rm BW}_{\mu\sigma\rho}\big),$$
[C:LORD-S5POT] which is (2·36) as corrected in Section 4.4. Lord says that the limit gives his (2·36), whose printed sign
is the opposite one [R:LORD-PAPER]; the programs confirm the limit and find that the printed (2·36) fails, by 7.121 in
Python and by coefficients up to 9.419 in the Wolfram Language [C:LORD-S5POT].

[Def] **The primary potentials.** If (5·13) is identified with the tensor of the Bargmann-Wigner theory (5·8), the
$B^{\rm BW}_{\mu\nu\rho}$ generalize the symmetric potentials (2·35), the secondary potentials are the $A^{\rm BW}_{\mu\nu}$ of (5·6),
and the primary potentials of Section 4.4 are [R:LORD-PAPER]
$$A^{\rm BW}_{\mu\rho\sigma}=\partial_\sigma A^{\rm BW}_{\rho\mu}-\partial_\rho A^{\rm BW}_{\sigma\mu},\tag*{(5·15)}$$
[C:LORD-S5POT] the form (2·32). In the limit the tensor (2·26) built from them is the limit of (5·13), as the programs
confirm [C:LORD-S5POT]. In the limit, with zero torsion and in the special gauge, these potentials are the auxiliary
fields up to a change of gauge:
$$A^{\rm BW}_{\nu\mu\rho}=-2\,\omega_{\nu\mu\rho}-\partial_\nu c^{\rm BW}_{\mu\rho},\qquad c^{\rm BW}_{\mu\rho}=\tfrac12\big(a^{\rm BW}_{\rho\mu}-a^{\rm BW}_{\mu\rho}\big).\tag*{(5·16)}$$
[C:LORD-S5POT] *Derivation.* [Def] With zero torsion $\Gamma^\rho{}_{\nu\mu}=\Gamma^\rho{}_{\mu\nu}$, so by (5·7), lowered with $\eta$ and
at the first order in $g_{\rm gr}$,
$\omega_{\mu\nu\rho}-\omega_{\nu\mu\rho}=\tfrac12\big(\partial_\mu a^{\rm BW}_{\nu\rho}-\partial_\nu a^{\rm BW}_{\mu\rho}\big)$. Together with the skew
symmetry $\omega_{\nu\mu\rho}=-\omega_{\nu\rho\mu}$ this fixes $\omega$:
$$\omega_{\nu\mu\rho}=\tfrac14\Big[\partial_\rho\big(a^{\rm BW}_{\mu\nu}+a^{\rm BW}_{\nu\mu}\big)-\partial_\mu\big(a^{\rm BW}_{\rho\nu}+a^{\rm BW}_{\nu\rho}\big)+\partial_\nu\big(a^{\rm BW}_{\mu\rho}-a^{\rm BW}_{\rho\mu}\big)\Big],$$
[Def] as one checks by inserting it into both conditions (it is the unique solution, because a tensor skew in its last
two indices and symmetric in its first two is identically 0). Inserting the limit of (5·6) into (5·15) gives
$A^{\rm BW}_{\nu\mu\rho}=\partial_\rho A^{\rm BW}_{\mu\nu}-\partial_\mu A^{\rm BW}_{\rho\nu}=-\tfrac12\partial_\rho\big(a^{\rm BW}_{\mu\nu}+a^{\rm BW}_{\nu\mu}\big)+\tfrac12\partial_\mu\big(a^{\rm BW}_{\rho\nu}+a^{\rm BW}_{\nu\rho}\big)$,
which is $-2\omega_{\nu\mu\rho}-\partial_\nu c^{\rm BW}_{\mu\rho}$ by the formula for $\omega$. **Correction.** Lord prints (5·16) as
$A_{\nu\mu\rho}=2a_{\nu\mu\rho}+\partial_\nu C_{\mu\rho}$ [R:LORD-PAPER]: the sign of the right side is the opposite one, and with his
normalization (4·15) the first term is $-4a_{\nu\mu\rho}$. The programs confirm (5·16) and find the printed form wrong with
either normalization, by 1.397 and 1.868 in Python and by coefficients up to 6.009 and 7.857 in the Wolfram Language
[C:LORD-S5POT].

[Def] **The auxiliary fields are the potentials.** The term $-\partial_\nu c^{\rm BW}_{\mu\rho}$ with a skew $c^{\rm BW}$ is a change of
gauge of the kind described after (2·28): it leaves the tensor (2·26) unchanged. So $-2\omega_{\nu\mu\rho}$ is itself a
primary potential of the limit of (5·13): in the limit
$A^{\rm BW}_{\mu\nu\rho\sigma}=-2\big(\partial_\mu\omega_{\nu\rho\sigma}-\partial_\nu\omega_{\mu\rho\sigma}\big)$ [C:LORD-S5POT]. Lord concludes that the
Yang-Mills fields of (4·15) differ from the potentials of the spin-2 field only by such a change of gauge
[R:LORD-PAPER]; this holds with the factor and the sign written here [C:LORD-S5POT]. The same result follows from the
curvature of the spinor connection, which gives an independent check of the sign: at the first order in $g_{\rm gr}$,
(4·48) reads $\tfrac14g_{\rm gr}\big(\partial_\nu\omega_{\mu\alpha\beta}-\partial_\mu\omega_{\nu\alpha\beta}\big)\gamma^{\alpha\beta}_{\rm LL}=\tfrac14R^{\rm Lo}_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}_{\rm LL}$,
and since the six matrices $\gamma^{\alpha\beta}_{\rm LL}$ with $\alpha<\beta$ are linearly independent,
$(2/g_{\rm gr})R^{\rm Lo}_{\mu\nu\rho\sigma}=-2\big(\partial_\mu\omega_{\nu\rho\sigma}-\partial_\nu\omega_{\mu\rho\sigma}\big)$ at this order [Def].

## 6.4 Empty space: (5·17), (5·18)

[Def] The one property of the spin-2 tensor that the curvature does not have of itself is the trace condition (2·20).
Imposed on (5·13), it is Einstein's equation for empty space [R:LORD-PAPER]:
$$R^{\rm Lo}_{\mu\nu}=g^{\rho\sigma}R^{\rm Lo}_{\rho\mu\nu\sigma}=0,\qquad\text{that is}\qquad R_{\mu\nu}=0,\tag*{(5·17)}$$
[C:LORD-SIGN] where $R_{\mu\nu}=-R^{\rm Lo}_{\mu\nu}$ is the Ricci tensor of Landau and Lifshitz (Section 6.5). Lord finds it
remarkable that Einstein's equations arise here from the subsidiary condition on the massless spin-2 field
[R:LORD-PAPER],
$$\gamma^5{}_A{}^E\,\psi^{\rm BW}_{EBCD}=\psi^{\rm BW}_{ABCD},\tag*{(5·18)}$$
[R:LORD-PAPER] the condition (1·19), which makes every index of $\psi^{\rm BW}$ a left-handed (upper) index and so gives the
tensor its trace condition (Sections 3.4 and 4.3) [Def]. Here $\gamma^5=-\gamma^{\rm ch}_{\rm LL}=\mathrm{diag}(1_2,-1_2)$, which is
the same in every representation (4·30) [Def]. Lord adds a remark on the analogous condition for a massless field of
spin $\tfrac12$, which selects one handedness; it plays no part in this document [R:LORD-PAPER].

## 6.5 The source and Einstein's equations: (5·19) to (5·25)

[Def] With other fields present Lord writes the curved form of (3·1), and he identifies the coupling of his Section 3
with $g_{\rm gr}$, because both measure how strongly the spin-2 field is coupled to other fields [R:LORD-PAPER]:
$$D^\mu A^{\rm BW}_{\mu\nu\rho\sigma}=g_{\rm gr}\,j^{\rm BW}_{\nu\rho\sigma}.\tag*{(5·19)}$$
[R:LORD-PAPER] The tensor $A^{\rm BW}$ can then no longer be proportional to the curvature: a tensor with a source fails the
cyclic equation (5·8), which the curvature obeys [R:LORD-PAPER]. Instead, as in his Section 3, Lord gives the curvature
the name $B^{\rm BW}$ and takes it to be the tensor (3·10) written in curved space-time, with $j^{\rm BW}_{\mu\nu}$ a symmetric
tensor built from the other fields [R:LORD-PAPER]:
$$B^{\rm BW}_{\mu\nu\rho\sigma}=\frac2{g_{\rm gr}}\,R^{\rm Lo}_{\mu\nu\rho\sigma},\qquad
B^{\rm BW}_{\mu\nu\rho\sigma}=A^{\rm BW}_{\mu\nu\rho\sigma}+g_{\rm gr}\big(g_{\mu\rho}j^{\rm BW}_{\nu\sigma}-g_{\nu\rho}j^{\rm BW}_{\mu\sigma}+g_{\nu\sigma}j^{\rm BW}_{\mu\rho}-g_{\mu\sigma}j^{\rm BW}_{\nu\rho}\big).\tag*{(5·20), (5·21)}$$
[C:LORD-S5EIN] **Correction.** Lord prints the bracket of (5·21) with the third and fourth terms
$g_{\nu\sigma}j_{\nu\rho}-g_{\nu\sigma}j_{\nu\rho}$, which cancel [R:LORD-PAPER]. The bracket must be that of (3·10) with $g_{\mu\nu}$ in
the place of $\eta_{\mu\nu}$, which has the symmetries of the Riemann tensor when $j^{\rm BW}_{\mu\nu}$ is symmetric. The programs
confirm this, and find that the printed bracket is not skew in $\rho\sigma$ (by 0.862 in Python and by coefficients up to
3.720 in the Wolfram Language) and that its trace misses (5·22) (by 1.550 and 3.486) [C:LORD-S5EIN].

[Def] **The trace.** With a traceless $A^{\rm BW}$ the trace of (5·21) gives, as (3·13) did in flat space-time,
$$B^{\rm BW}_{\mu\nu}=g^{\rho\sigma}B^{\rm BW}_{\rho\mu\nu\sigma}=-g_{\rm gr}\big(2j^{\rm BW}_{\mu\nu}+g_{\mu\nu}j^{\rm BW}\big),\qquad j^{\rm BW}=g^{\mu\nu}j^{\rm BW}_{\mu\nu}.\tag*{(5·22)}$$
[C:LORD-S5EIN] *Derivation.* [Def] The trace of the bracket over its first and last index is
$j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}+j^{\rm BW}_{\nu\mu}-4j^{\rm BW}_{\mu\nu}$. By (5·20), $B^{\rm BW}_{\mu\nu}=(2/g_{\rm gr})R^{\rm Lo}_{\mu\nu}$,
and the trace of (5·22) gives $R^{\rm Lo}=g^{\mu\nu}R^{\rm Lo}_{\mu\nu}=-3g_{\rm gr}^2j^{\rm BW}$; so (5·22) is equivalent to
$$R^{\rm Lo}_{\mu\nu}=-g_{\rm gr}^2\big(j^{\rm BW}_{\mu\nu}+\tfrac12g_{\mu\nu}j^{\rm BW}\big),\qquad
R^{\rm Lo}_{\mu\nu}-\tfrac12g_{\mu\nu}R^{\rm Lo}=-g_{\rm gr}^2\big(j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}\big),\tag*{(5·23), (5·24)}$$
[C:LORD-S5EIN] and, conversely, $j^{\rm BW}_{\mu\nu}=-\big(R^{\rm Lo}_{\mu\nu}-\tfrac16g_{\mu\nu}R^{\rm Lo}\big)/g_{\rm gr}^2$ for any metric. The
programs confirm (5·22) to (5·24) for a random metric whose Ricci tensor has entries up to 1.140 in Python and
coefficients up to 9.123 in the Wolfram Language [C:LORD-S5EIN]. By the contracted Bianchi identity of Section 6.6 the
left side of (5·24) has zero divergence, so the current must obey [R:LORD-PAPER]
$$D^\mu\big(j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}\big)=0 .\tag*{(5·25)}$$
[C:LORD-S5EIN] If $j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}$ is identified with a multiple of the energy-momentum tensor of the matter
fields, Lord concludes, (5·24) is Einstein's equation for the gravitational field in interaction [R:LORD-PAPER].

[Def] **The sign of Einstein's equations.** Lord's Ricci tensor contracts the first and the fourth index of his curvature.
The Ricci tensor of Landau and Lifshitz, which the project uses, is $R_{\sigma\nu}=R^\rho{}_{\sigma\rho\nu}$ with
$R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho{}_{\sigma\nu}-\partial_\nu\Gamma^\rho{}_{\sigma\mu}+\Gamma^\rho{}_{\mu\tau}\Gamma^\tau{}_{\sigma\nu}-\Gamma^\rho{}_{\nu\tau}\Gamma^\tau{}_{\sigma\mu}$,
and it contracts the first and the third. For the symmetric connection of this section, comparing with (4·46) term by
term gives $R^{\rm Lo}_{\mu\nu\rho}{}^\sigma=-R^\sigma{}_{\rho\mu\nu}$,
so the tensors with four lower indices agree, $R^{\rm Lo}_{\mu\nu\rho\sigma}=R_{\mu\nu\rho\sigma}$, by the skew symmetry in the first
pair and the pair symmetry; the difference lies only in the contraction, and
$$R^{\rm Lo}_{\mu\nu}=-R_{\mu\nu},\qquad R^{\rm Lo}=-R ,$$
[C:LORD-SIGN] as the programs confirm, with the difference of the two tensors of size 2.280 in Python and coefficients up to
18.246 in the Wolfram Language for a random metric, while their sum is at the rounding level or exactly 0
[C:LORD-SIGN]. In the project's convention (5·24) therefore reads
$$R_{\mu\nu}-\tfrac12g_{\mu\nu}R=g_{\rm gr}^2\big(j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}\big),$$
[C:LORD-SIGN] [C:LORD-S5EIN] which is Einstein's equation $R_{\mu\nu}-\tfrac12g_{\mu\nu}R=\kappa_{\rm E}T_{\mu\nu}$, with the signs of
Landau and Lifshitz for the metric of signature $(+,-,-,-)$ and $\kappa_{\rm E}=8\pi G_{\rm N}$, when
$g_{\rm gr}^2\big(j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}\big)=\kappa_{\rm E}T_{\mu\nu}$ [Def]. Taking the trace of this identification,
$-3g_{\rm gr}^2j^{\rm BW}=\kappa_{\rm E}T$ with $T=g^{\mu\nu}T_{\mu\nu}$, so that
$j^{\rm BW}_{\mu\nu}=(\kappa_{\rm E}/g_{\rm gr}^2)\big(T_{\mu\nu}-\tfrac13g_{\mu\nu}T\big)$, and (5·25) is the conservation law
$D^\mu T_{\mu\nu}=0$ [Def].

## 6.6 The Weyl tensor and the conservation of the currents: (5·26) to (5·30)

[Def] Contracting the Bianchi identity $D_{(\tau}R^{\rm Lo}_{\mu\nu)\rho\sigma}=0$ of Section 6.3 once gives
$$D^\mu R^{\rm Lo}_{\mu\nu\rho\sigma}=D_\sigma R^{\rm Lo}_{\rho\nu}-D_\rho R^{\rm Lo}_{\sigma\nu}.\tag*{(5·26)}$$
[C:LORD-S5EIN] *Derivation.* [Def] Contract
$D_\tau R^{\rm Lo}_{\mu\nu\rho\sigma}+D_\mu R^{\rm Lo}_{\nu\tau\rho\sigma}+D_\nu R^{\rm Lo}_{\tau\mu\rho\sigma}=0$ with $g^{\tau\sigma}$. Since
$g^{\tau\sigma}R^{\rm Lo}_{\nu\tau\rho\sigma}=-R^{\rm Lo}_{\nu\rho}$ and $g^{\tau\sigma}R^{\rm Lo}_{\tau\mu\rho\sigma}=R^{\rm Lo}_{\mu\rho}$, this gives
$D^\sigma R^{\rm Lo}_{\mu\nu\rho\sigma}=D_\mu R^{\rm Lo}_{\nu\rho}-D_\nu R^{\rm Lo}_{\mu\rho}$. By the pair symmetry and the skew symmetry,
$D^\mu R^{\rm Lo}_{\mu\nu\rho\sigma}=-D^\mu R^{\rm Lo}_{\rho\sigma\nu\mu}$, and the last relation applied to the right side gives (5·26).
**Correction.** Lord prints the last term as $D_\rho R_{\mu\sigma}$, which contains the summed index $\mu$ [R:LORD-PAPER]. The
programs confirm (5·26) as written here and find the opposite sign wrong, by 1.987 in Python and by 5.501 in the
Wolfram Language [C:LORD-S5EIN]. Contracting (5·26) with $g^{\nu\sigma}$ gives $2D^\mu R^{\rm Lo}_{\mu\rho}=D_\rho R^{\rm Lo}$, the
twice-contracted identity $D^\mu\big(R^{\rm Lo}_{\mu\nu}-\tfrac12g_{\mu\nu}R^{\rm Lo}\big)=0$ behind (5·25), which the programs also
confirm [C:LORD-S5EIN].

[Def] **The currents.** The divergence of (5·21), with (5·19), (5·23), (5·25) and (5·26), identifies the currents
[R:LORD-PAPER]:
$$j^{\rm BW}_{\nu\rho\sigma}=D_\rho j^{\rm BW}_{\sigma\nu}-D_\sigma j^{\rm BW}_{\rho\nu},\tag*{(5·27)}$$
[C:LORD-S5EIN] which generalizes (3·7). *Derivation.* [Def] Write $j_{\mu\nu}$ for $j^{\rm BW}_{\mu\nu}$ and $j$ for $j^{\rm BW}$. By
(5·20), (5·26) and (5·23),
$D^\mu B^{\rm BW}_{\mu\nu\rho\sigma}=-2g_{\rm gr}\big[D_\sigma\big(j_{\rho\nu}+\tfrac12g_{\rho\nu}j\big)-D_\rho\big(j_{\sigma\nu}+\tfrac12g_{\sigma\nu}j\big)\big]$. By
(5·25) in the form $D^\mu j_{\mu\sigma}=D_\sigma j$, the divergence of the bracket of (5·21) is
$g_{\rm gr}\big(D_\rho j_{\nu\sigma}-D_\sigma j_{\nu\rho}-g_{\nu\rho}D_\sigma j+g_{\nu\sigma}D_\rho j\big)$. The difference of the two is
$D^\mu A^{\rm BW}_{\mu\nu\rho\sigma}=g_{\rm gr}\big(D_\rho j_{\sigma\nu}-D_\sigma j_{\rho\nu}\big)$, and (5·19) gives (5·27). The programs
confirm (5·27) and (5·25) for the tensor $j^{\rm BW}_{\mu\nu}$ of (5·23) built from a random metric [C:LORD-S5EIN].

[Def] **The Weyl tensor.** Eliminating $j^{\rm BW}_{\mu\nu}$ from (5·21) by (5·23) gives the generalization of (3·22)
[R:LORD-PAPER]:
$$A^{\rm BW}_{\mu\nu\rho\sigma}=\frac2{g_{\rm gr}}\Big[R^{\rm Lo}_{\mu\nu\rho\sigma}+\tfrac12\big(g_{\mu\rho}R^{\rm Lo}_{\nu\sigma}-g_{\mu\sigma}R^{\rm Lo}_{\nu\rho}+g_{\nu\sigma}R^{\rm Lo}_{\mu\rho}-g_{\nu\rho}R^{\rm Lo}_{\mu\sigma}\big)-\tfrac16R^{\rm Lo}\big(g_{\mu\rho}g_{\nu\sigma}-g_{\mu\sigma}g_{\nu\rho}\big)\Big]=\frac2{g_{\rm gr}}\,W_{\mu\nu\rho\sigma}.\tag*{(5·28), (5·29)}$$
[C:LORD-S5EIN] *Derivation.* [Def] By (5·23), $g_{\rm gr}j^{\rm BW}_{\mu\nu}=-\big(R^{\rm Lo}_{\mu\nu}-\tfrac16g_{\mu\nu}R^{\rm Lo}\big)/g_{\rm gr}$.
Inserted into the bracket of (5·21), the four terms with $R^{\rm Lo}_{\mu\nu}$ give the round bracket of (5·28) and the four
terms with $R^{\rm Lo}$ combine into its last term. The bracket of (5·28) is traceless and has the symmetries of the Riemann
tensor: it is the Weyl tensor $W_{\mu\nu\rho\sigma}$, the curvature with all its traces removed (Lord's $C_{\mu\nu\rho\sigma}$)
[C:LORD-S5EIN]. With $R^{\rm Lo}_{\mu\nu\rho\sigma}=R_{\mu\nu\rho\sigma}$ and the Ricci tensor of Landau and Lifshitz it takes the familiar
form $W_{\mu\nu\rho\sigma}=R_{\mu\nu\rho\sigma}-\tfrac12\big(g_{\mu\rho}R_{\nu\sigma}-g_{\mu\sigma}R_{\nu\rho}+g_{\nu\sigma}R_{\mu\rho}-g_{\nu\rho}R_{\mu\sigma}\big)+\tfrac16R\big(g_{\mu\rho}g_{\nu\sigma}-g_{\mu\sigma}g_{\nu\rho}\big)$
[Def]. The programs find the bracket traceless and with the symmetries of the Riemann tensor, to rounding in Python,
where the bracket has entries up to 0.202 while the trace of the curvature reaches 1.140, and exactly in the Wolfram
Language, with coefficients up to 3.161 and 9.123 [C:LORD-S5EIN].

[Def] **The conservation of the currents.** The Weyl tensor obeys $D^\nu D^\mu W_{\mu\nu\rho\sigma}=0$ identically, so (5·19)
and (5·29) give [R:LORD-PAPER]
$$D^\nu j^{\rm BW}_{\nu\rho\sigma}=0,\tag*{(5·30)}$$
[C:LORD-S5EIN] which generalizes (3·5) and completes the curved form of Lord's Section 3 [R:LORD-PAPER]. *Derivation.*
[Def] Since $W_{\mu\nu\rho\sigma}$ is skew in $\mu\nu$, $D^\nu D^\mu W_{\mu\nu\rho\sigma}=\tfrac12g^{\nu\alpha}g^{\mu\beta}[D_\alpha,D_\beta]W_{\mu\nu\rho\sigma}$, and by
(4·45) with zero torsion the commutator is a sum of four products of the curvature with $W$, one for each index of $W$.
In the products for the first pair of $W$ the curvature is contracted to the Ricci tensor, which is symmetric, against
the skew pair of $W$, so they cancel. The other two products are $\mathcal X_{\rho\sigma}-\mathcal X_{\sigma\rho}$ with
$\mathcal X_{\rho\sigma}=R^{\rm Lo}{}^{\nu\mu}{}_{\rho}{}^{\tau}\,W_{\mu\nu\tau\sigma}$. Writing the curvature by (5·28) as $W$ plus terms with the metric
and the Ricci tensor, $\mathcal X_{\rho\sigma}$ becomes $W_{\rho\tau\mu\nu}W_\sigma{}^{\tau\mu\nu}$, plus multiples of
$R^{\rm Lo}{}^{\mu\tau}W_{\mu\rho\tau\sigma}$, plus traces of $W$; the first two are symmetric in $\rho\sigma$ by the pair symmetry of $W$,
and $W$ is traceless, so $\mathcal X_{\rho\sigma}=\mathcal X_{\sigma\rho}$. The programs confirm $D^\nu D^\mu W_{\mu\nu\rho\sigma}=0$ and (5·30)
at a point, where the single terms $D_\alpha D^\mu W_{\mu\nu\rho\sigma}$ reach 0.450 in Python and 5.588 in the Wolfram Language
[C:LORD-S5EIN].

## 6.7 Lord's closing remarks

[Def] Lord notes that his reference vectors are the vierbein fields often used in general relativity, and that the
formalism is also invariant under the Lorentz rotations of the vierbein, $v^a\to\mathsf L^a{}_b(x)\,v^b$ with Lorentz matrices
that depend on the point, provided the $\omega_{abc}$ are taken as auxiliary fields of this group as well; the
$\Xi_{abc}$ are not tensors under this larger group [R:LORD-PAPER]. He compares his work with that of Sciama (D. W. Sciama,
in *Recent developments in general relativity*, p. 415, Pergamon, 1963), who takes the vierbein rotations as the
Yang-Mills group and works in a curved space-time from the start: Sciama varies the Lagrangian density
$(\det E)\,R$ with respect to the vierbein and to the connection independently, and obtains Einstein's equations from the
first variation and, from the second, for matter with spin, a relation that makes the torsion different from 0
[R:LORD-PAPER]. Lord, by contrast, gives up the Lagrangian approach, relies on the Bargmann-Wigner equations, takes the
auxiliary fields to be the gravitational field itself rather than independent fields, and regards the absence of
torsion as an essential part of his formulation; a Lagrangian form of his ideas, he expects, would be complicated by
their reliance on the Bargmann-Wigner theory [R:LORD-PAPER]. Section 8 sets out what the construction establishes and
what it assumes.

# 7. The association: Lord's group and the SL(2,C) of the project

Item 4 of Section 1 announced that Lord's group of changes of representation, made local, is the group
$\mathrm{SL}(2,\mathbb C)$ of the gauge group of the project, with the same actions. This section proves it. Most entries
of the dictionary were met where Lord introduces the object (Sections 3 and 5); here they are collected, the remaining
ones are derived, and three theorems state what agrees: the groups (Theorem 7.1), their actions on spinors, on the
frames of M31, on the spinor charges of the super-loop and on the gauge field (Theorem 7.2), and the identification of
the tangent space at each point of a curved space-time with M31 (Theorem 7.3) [Def].

## 7.1 The two groups

[Def] **Lord's group.** Lord keeps, of all the changes of representation of the Dirac matrices, those that keep the
block form of the Weyl representation; they are the unimodular $2\times2$ matrices $S$, acting by (1·22) on the Pauli
matrices and on the two kinds of two-component spinors [R:LORD-PAPER]. Made local, the group consists of the smooth
fields $S(x)$ of unimodular matrices with the product taken point by point, acting by (4·1) to (4·5) on the matrices
and the spinors and by (4·30) to (4·32) on the auxiliary fields; this is Lord's gauge group [R:LORD-PAPER].

[Def] **The SL(2,C) of the project.** The project describes the symmetries of its dark sector by a group written
$\mathrm{cg}\rtimes\mathrm{ncg}$ (defined in docs/stage2_model.md, Section 4). Here cg is a compact group of internal phase rotations of the fields: a torus $\mathrm U(1)^4$ whose elements
multiply the left-handed and the right-handed part of each field of the dark sector by phases. The factor
$\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4$ is the Poincare group of M31, built from the Lorentz spin group
$\mathrm{SL}(2,\mathbb C)$ and the group $\mathrm T_4$ of the translations of M31, which is a normal subgroup. Splitting
off the Lorentz group, $\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes\mathrm{XXX}$, with the normal
subgroup $\mathrm{XXX}=\mathrm{cg}\times\mathrm T_4$ of the internal phases and the translations. The
$\mathrm{SL}(2,\mathbb C)$ of this decomposition is realized by the unit bi-quaternions $\mathbf g$ of Section 2.1. They
act on the points of M31 by $\mathbf x\mapsto\mathbf g\mathbf x\mathbf g^\dagger$, on the frames of M31 by
$\mathbf f_\mu\mapsto\tilde{\mathbf g}\mathbf f_\mu\tilde{\mathbf g}^\dagger$, on Dirac spinors by the spinor matrix
$\mathsf S_{\rm LL}(\mathbf g)$, and on the spinor charges of the super-loop as described next. Made local, the group
consists of the smooth fields $\mathbf g(x)$ of unit bi-quaternions with the product taken point by point.

[Def] **The super-loop and its spinor charges.** The *bi-octonions* are the pairs $\mathbf a+\mathbf b\,\mathbf e_4$ of
bi-quaternions $\mathbf a$, $\mathbf b$, where $\mathbf e_4$ is a new unit, with the product rule of Cayley and Dickson
$$(\mathbf a+\mathbf b\,\mathbf e_4)(\mathbf c+\mathbf d\,\mathbf e_4)=(\mathbf a\mathbf c-\bar{\mathbf d}\mathbf b)+(\mathbf d\mathbf a+\mathbf b\bar{\mathbf c})\,\mathbf e_4$$
[Def] and the complex norm $N_{\rm LL}(\mathbf a+\mathbf b\,\mathbf e_4)=N_{\rm LL}(\mathbf a)+N_{\rm LL}(\mathbf b)$. The
project calls the bi-octonions of complex norm 1, with this product, the *Lorentz super-loop*. It contains the unit
bi-quaternions (those with $\mathbf b=0$), whose products are the products of Section 2.1. The elements
$\mathbf b\,\mathbf e_4$, one for each bi-quaternion $\mathbf b$, are the *spinor charges*: they are the directions at
the unit element $\mathbf e_0$ that are not bi-quaternions. For a unit bi-quaternion $\mathbf g$ and a unit real
quaternion $\mathbf v$ (a quaternion with real coefficients and norm 1) the project's author defines the map
$$\varphi^{\rm LL}_{\mathbf g,\mathbf v}(\mathbf a+\mathbf b\,\mathbf e_4)=\mathbf g\mathbf a\bar{\mathbf g}+(\mathbf v\mathbf b\bar{\mathbf g})\,\mathbf e_4 .$$
[Def] It keeps the product. To see this, write the images of two bi-octonions as $\mathbf a'+\mathbf b'\mathbf e_4$ and
$\mathbf c'+\mathbf d'\mathbf e_4$ with $\mathbf a'=\mathbf g\mathbf a\bar{\mathbf g}$, $\mathbf b'=\mathbf v\mathbf b\bar{\mathbf g}$,
$\mathbf c'=\mathbf g\mathbf c\bar{\mathbf g}$, $\mathbf d'=\mathbf v\mathbf d\bar{\mathbf g}$. With $\bar{\mathbf g}\mathbf g=\bar{\mathbf v}\mathbf v=\mathbf e_0$,
$\overline{\mathbf v\mathbf d\bar{\mathbf g}}=\mathbf g\bar{\mathbf d}\bar{\mathbf v}$ and
$\overline{\mathbf g\mathbf c\bar{\mathbf g}}=\mathbf g\bar{\mathbf c}\bar{\mathbf g}$, the product rule gives
$\mathbf a'\mathbf c'-\bar{\mathbf d}'\mathbf b'=\mathbf g(\mathbf a\mathbf c-\bar{\mathbf d}\mathbf b)\bar{\mathbf g}$ and
$\mathbf d'\mathbf a'+\mathbf b'\bar{\mathbf c}'=\mathbf v(\mathbf d\mathbf a+\mathbf b\bar{\mathbf c})\bar{\mathbf g}$, which are the two
parts of the image of the product; only products of bi-quaternions occur, and these are associative [Def]. The map
also keeps the complex norm, because $N_{\rm LL}$ is multiplicative on bi-quaternions and
$N_{\rm LL}(\mathbf g)=N_{\rm LL}(\mathbf v)=1$ [Def]. With $\mathbf v=\mathbf e_0$ the map is the action of the unit
bi-quaternion $\mathbf g$ on the super-loop: on the bi-quaternions it is the conjugation
$\mathbf a\mapsto\mathbf g\mathbf a\mathbf g^{-1}$, and it changes the spinor charges by
$\mathbf b\,\mathbf e_4\mapsto(\mathbf b\bar{\mathbf g})\,\mathbf e_4$; the factor $\mathbf v$ is a rotation of isospin (it mixes the two columns of the Weyl isodoublet by the $\mathrm{SU}(2)$ matrix $M(\mathbf v)$, and acts on no index of space-time) and plays
no part in what follows [Def]. The author's *Weyl isodoublet* of a spinor charge is the complex $2\times2$ matrix
$$\psi'(\mathbf b)=\mathsf E_{\rm LL}^{-1}M_{\rm LL}(\mathbf b)^{\mathsf T},$$
[Def] whose two columns are two-component spinors (Theorem 7.2(d) shows of which kind).

## 7.2 The dictionary of the association

The table lists each object of Lord's construction that belongs to the group or to its actions, with its counterpart
in the project, the place where the correspondence is proved, and the claim of the ledger that the programs check
[Def]. In the first column, $S$ is a unimodular matrix and $\mathbf h$ the unit bi-quaternion with
$S=M_{\rm LL}(\tilde{\mathbf h})$; $\mathbf g$ is the unit bi-quaternion of a Lorentz transformation [Def].

| Lord | the project | proved in | claim |
|:--|:--|:--|:--|
| a change of representation $S$, (1·22) | $M_{\rm LL}(\tilde{\mathbf h})$ for one unit bi-quaternion $\mathbf h$ | Theorem 7.1 | LORD-ASSOC-GRP |
| a local change $S(x)$, (4·1), (4·30) | a field $\mathbf h(x)$ of unit bi-quaternions | Theorem 7.1 | LORD-ASSOC-GRP |
| $\mathrm{diag}(S,(S^\dagger)^{-1})$, (1·22), (4·1) | the spinor matrix $\mathsf S_{\rm LL}(\mathbf h)=\mathrm{diag}(M_{\tilde{\mathbf h}},M_{\mathbf h})$ | Theorem 7.1 | LORD-ASSOC-GRP |
| upper components $\phi$, changed by $S$ | a left-handed spinor, changed by $M_{\tilde{\mathbf h}}$ | Theorem 7.2(a) | LORD-ASSOC-GRP |
| lower components $\chi$, changed by $(S^\dagger)^{-1}$ | a right-handed spinor, changed by $M_{\mathbf h}$ | Theorem 7.2(a) | LORD-ASSOC-GRP |
| the Pauli matrices $\sigma^\mu$, (1·1) | the matrices $M_{\rm LL}(\mathbf f_\mu)$ of the canonical frame of M31 | Section 2.1 | LORD-ASSOC-SIG |
| $\sigma^\mu\to S\sigma^\mu S^\dagger$, (1·22), (4·2) | the turning $\mathbf f_\mu\to\tilde{\mathbf h}\mathbf f_\mu\tilde{\mathbf h}^\dagger$ of the frame | Theorem 7.2(b) | LORD-ASSOC-SIG |
| $\bar\sigma^\mu\to(S^\dagger)^{-1}\bar\sigma^\mu S^{-1}$, (1·23), (4·4) | $\bar{\mathbf f}_\mu\to\mathbf h\bar{\mathbf f}_\mu\mathbf h^\dagger$ | Theorem 7.2(b) | LORD-S1ALG |
| the Dirac matrices $\gamma^\mu$, (1·9) | $\gamma^\mu_{\rm LL}$ | Section 3.3 | LORD-ASSOC-CHI |
| $\gamma^5$, (1·13) | $-\gamma^{\rm ch}_{\rm LL}$ | Section 3.3 | LORD-ASSOC-CHI |
| $C$ and $\epsilon$, (1·14), (1·1) | $C_{\rm LL}$ and $\mathsf E_{\rm LL}$ | Section 3.3 | LORD-ASSOC-CHI |
| a Lorentz transformation $L$ and its $\Lambda$, (1·8) | $M_{\rm LL}(\tilde{\mathbf g})$ and $\mathsf L_{\rm LL}(\mathbf g)$ | Proposition 3.1 | LORD-ASSOC-GRP |
| a generator $\tfrac14\theta_{\mu\nu}\sigma^{\mu\nu}$, (1·8) | $M_{\rm LL}(\tilde{\mathbf u})$ for a pure bi-quaternion $\mathbf u$ | Section 3.2 | LORD-ASSOC-GRP |
| (no counterpart in Lord) | the columns of $\psi'(\mathbf b)$, the spinor charges of the super-loop | Theorem 7.2(d) | LORD-ASSOC-SPIN |
| the auxiliary fields $\Gamma_a$, (4·13), (4·15) | $\Omega^{\rm sp}_a=\mathrm{diag}(M_{\rm LL}(\tilde{\mathbf u}_a),M_{\rm LL}(\mathbf u_a))$, $\mathbf u_a$ pure | Theorem 7.2(e) | LORD-ASSOC-CONN |
| the gauge law (4·31) | $\mathbf u_a\to\mathbf h\mathbf u_a\bar{\mathbf h}+(d_a\mathbf h)\bar{\mathbf h}$ | Theorem 7.2(e) | LORD-ASSOC-CONN |
| the reference vectors $h_a{}^\mu$, (4·33) | $E_a{}^\mu$, which identify each tangent space with M31 | Theorem 7.3 | LORD-ASSOC-TETRAD |

## 7.3 The groups agree

[Def] **Theorem 7.1.** (a) The map $\Phi:\mathbf h\mapsto M_{\rm LL}(\tilde{\mathbf h})$ is an isomorphism of the group of
the unit bi-quaternions onto the group $\mathrm{SL}(2,\mathbb C)$ of Lord's changes of representation (1·22). (b)
Applied at each point, $\mathbf h(x)\mapsto S(x)=M_{\rm LL}(\tilde{\mathbf h}(x))$ is an isomorphism of the group of the
smooth fields of unit bi-quaternions onto Lord's gauge group. (c) Lord's $4\times4$ matrix is the spinor matrix,
$\mathrm{diag}(S,(S^\dagger)^{-1})=\mathsf S_{\rm LL}(\mathbf h)$, and
$\mathsf S_{\rm LL}(\mathbf h\mathbf k)=\mathsf S_{\rm LL}(\mathbf h)\mathsf S_{\rm LL}(\mathbf k)$ for unit bi-quaternions
$\mathbf h$ and $\mathbf k$.

*Proof.* [Def] (a) Complex conjugation of the coefficients is multiplicative, $(\mathbf h\mathbf k)^*=\mathbf h^*\mathbf k^*$,
because the products of the units $\mathbf e_p$ have real coefficients (Theorem 2.1(c)); it maps unit bi-quaternions to
unit bi-quaternions, because $N_{\rm LL}(\mathbf h^*)=N_{\rm LL}(\mathbf h)^*$; and it is its own inverse. The map
$M_{\rm LL}$ is multiplicative and one-to-one, with $\det M_{\rm LL}(\mathbf b)=N_{\rm LL}(\mathbf b)$ (Theorem 2.1).
Hence $\Phi(\mathbf h\mathbf k)=M_{\rm LL}(\tilde{\mathbf h}\tilde{\mathbf k})=\Phi(\mathbf h)\Phi(\mathbf k)$, $\Phi$ is
one-to-one, and $\det\Phi(\mathbf h)=N_{\rm LL}(\tilde{\mathbf h})=1$. It is onto: a unimodular $S$ is
$M_{\rm LL}(\mathbf b)$ for exactly one bi-quaternion $\mathbf b$, whose norm is $N_{\rm LL}(\mathbf b)=\det S=1$, and then
$S=\Phi(\tilde{\mathbf b})$. (b) The group operations are taken point by point, so (a) applies at each point. The
coefficients of $\mathbf b$ are linear in the entries of $S$, $\xi_0=\tfrac12\mathrm{tr}\,S$ and
$\xi_j=\tfrac i2\mathrm{tr}(\sigma_jS)$, and those of $\tilde{\mathbf b}$ are their complex conjugates; so the field
$\mathbf h(x)$ is smooth exactly when $S(x)$ is. (c) Section 2.1 gives
$M_{\rm LL}(\tilde{\mathbf g})=(M_{\rm LL}(\mathbf g)^\dagger)^{-1}$ for every unit $\mathbf g$; for
$\mathbf g=\tilde{\mathbf h}$, whose complex conjugate is $\mathbf h$, it reads
$M_{\mathbf h}=(M_{\tilde{\mathbf h}}^\dagger)^{-1}=(S^\dagger)^{-1}$. So
$\mathrm{diag}(S,(S^\dagger)^{-1})=\mathrm{diag}(M_{\tilde{\mathbf h}},M_{\mathbf h})=\mathsf S_{\rm LL}(\mathbf h)$, and the
product rule holds block by block. $\blacksquare$

The programs confirm, in symbols in the Wolfram Language and at random unit bi-quaternions in Python and Rust, that
$M_{\rm LL}$ and complex conjugation are multiplicative, that $\det\Phi(\mathbf h)=1$, and that Lord's
$\mathrm{diag}(S,(S^\dagger)^{-1})$ is $\mathsf S_{\rm LL}(\mathbf h)$ [C:LORD-ASSOC-GRP].

[Def] The other group of Lord's Section 4, the Lorentz transformations (4·8) to (4·12), is also built from unit
bi-quaternions: by Proposition 5.1 its $2\times2$ matrix is $L(x)=M_{\rm LL}(\tilde{\mathbf g}(x))$ with
$\mathbf g(x)=\mathbf h(x)\mathbf g_0\bar{\mathbf h}(x)$ for a *constant* $\mathbf g_0$, and its Lorentz matrix is the
constant $\mathsf L_{\rm LL}(\mathbf g_0)$ [C:LORD-S4LOR] [C:LORD-ASSOC-GRP]. Its parameters do not depend on the point,
as Lord stresses, so it is not a gauge group in the usual sense [R:LORD-PAPER]. The local $\mathrm{SL}(2,\mathbb C)$ of
the project is therefore Lord's gauge group (4·30), and not his Lorentz group (4·12) [Def].

## 7.4 The actions agree

[Def] **Theorem 7.2.** Let $\mathbf h(x)$ be a field of unit bi-quaternions and $S(x)=M_{\rm LL}(\tilde{\mathbf h}(x))$
the corresponding local change of representation.

(a) *Dirac spinors.* Lord's change $\psi\to\mathrm{diag}(S,(S^\dagger)^{-1})\,\psi$ is $\psi\to\mathsf S_{\rm LL}(\mathbf h)\psi$:
his upper components $\phi$ change as the left-handed spinors of the project, by $M_{\tilde{\mathbf h}}$, and his lower
components $\chi$ as the right-handed ones, by $M_{\mathbf h}$. A Bargmann-Wigner spinor of rank $2s$ changes by
$\mathsf S_{\rm LL}(\mathbf h)$ on each of its indices.

(b) *The frames of M31.* Starting from the Pauli matrices, Lord's local matrices are
$\sigma^a(x)=S(x)\sigma^aS(x)^\dagger=M_{\rm LL}(\mathbf f_a(x))$, the matrices of the frame
$\mathbf f_a(x)=\tilde{\mathbf h}(x)\mathbf f_a\tilde{\mathbf h}(x)^\dagger$ obtained by turning the canonical frame. A
further change $S'(x)=M_{\rm LL}(\tilde{\mathbf h}'(x))$ turns this frame by $\tilde{\mathbf h}'(x)$. The partners are
$\bar\sigma^a(x)=M_{\rm LL}(\bar{\mathbf f}_a(x))$ with $\bar{\mathbf f}_a(x)=\mathbf h(x)\bar{\mathbf f}_a\mathbf h(x)^\dagger$.

(c) *The Dirac matrices and the invariant matrices.* $\gamma^a(x)=\mathsf S_{\rm LL}(\mathbf h)\gamma^a_{\rm LL}\mathsf S_{\rm LL}(\mathbf h)^{-1}$;
Lord's $\gamma^5=-\gamma^{\rm ch}_{\rm LL}$ commutes with $\mathsf S_{\rm LL}(\mathbf h)$; and
$\mathsf S_{\rm LL}(\mathbf h)\,C_{\rm LL}^{-1}\,\mathsf S_{\rm LL}(\mathbf h)^{\mathsf T}=C_{\rm LL}^{-1}$.

(d) *The spinor charges of the super-loop.* The action $\varphi^{\rm LL}_{\mathbf h,\mathbf e_0}$ changes the spinor charge
$\mathbf b\,\mathbf e_4$ into $(\mathbf b\bar{\mathbf h})\,\mathbf e_4$, and its Weyl isodoublet changes by
$$\psi'(\mathbf b\bar{\mathbf h})=M_{\mathbf h}\,\psi'(\mathbf b)=(S^\dagger)^{-1}\psi'(\mathbf b):$$
[Def] each column of $\psi'(\mathbf b)$ changes exactly as Lord's lower components $\chi$, that is as a right-handed
spinor.

(e) *The gauge field.* For a pure bi-quaternion $\mathbf u$ (one with $\xi_0=0$) put
$\Omega(\mathbf u)=\mathrm{diag}\big(M_{\rm LL}(\tilde{\mathbf u}),M_{\rm LL}(\mathbf u)\big)$. Every real combination
$\tfrac14\theta_{bc}\gamma^{bc}$ of the generators, with $\theta_{bc}=-\theta_{cb}$ real, is $\Omega(\mathbf u)$ for exactly
one pure $\mathbf u$, and conversely. Lord's auxiliary fields are therefore
$\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\omega_{abc}\gamma^{bc}=\Omega(\mathbf u_a)$ for one field $\mathbf u_a(x)$ of pure
bi-quaternions for each frame index $a$, and the gauge law (4·31) is
$$\mathbf u_a\ \to\ \mathbf h\,\mathbf u_a\,\bar{\mathbf h}+\big(d_a\mathbf h\big)\bar{\mathbf h},$$
[Def] whose right-hand side is again pure.

*Proof.* [Def] (a) The blocks of $\mathrm{diag}(S,(S^\dagger)^{-1})$ are $M_{\tilde{\mathbf h}}$ and $M_{\mathbf h}$
(Theorem 7.1(c)), and Section 2.1 defines a left-handed spinor as one that $\mathbf h$ changes by $M_{\tilde{\mathbf h}}$
and a right-handed one as one that it changes by $M_{\mathbf h}$. For a Bargmann-Wigner spinor, Lord's (1·21) and
(4·30) apply the same matrix to each index.

(b) By Theorem 2.1(b), $M_{\rm LL}$ is multiplicative and $M_{\rm LL}(\mathbf b^\dagger)=M_{\rm LL}(\mathbf b)^\dagger$, so
$M_{\rm LL}(\tilde{\mathbf h}\mathbf f_a\tilde{\mathbf h}^\dagger)=M_{\tilde{\mathbf h}}\sigma^aM_{\tilde{\mathbf h}}^\dagger=S\sigma^aS^\dagger$.
A further change gives $S'S\sigma^aS^\dagger S'^\dagger=M_{\rm LL}(\tilde{\mathbf h}'\mathbf f_a(x)\tilde{\mathbf h}'^\dagger)$ in
the same way. The turned set is again a frame, because $N_{\rm LL}(\tilde{\mathbf h}\mathbf x\tilde{\mathbf h}^\dagger)=
N_{\rm LL}(\tilde{\mathbf h})N_{\rm LL}(\mathbf x)N_{\rm LL}(\tilde{\mathbf h}^\dagger)=N_{\rm LL}(\mathbf x)$ for every
$\mathbf x$, and polarizing this identity gives
$N_{\rm LL}(\tilde{\mathbf h}\mathbf x\tilde{\mathbf h}^\dagger,\tilde{\mathbf h}\mathbf y\tilde{\mathbf h}^\dagger)=N_{\rm LL}(\mathbf x,\mathbf y)$.
For the partners, $M_{\rm LL}(\bar{\mathbf b})=\mathrm{adj}\,M_{\rm LL}(\mathbf b)$ by Theorem 2.1(b), so
$\bar\sigma^a=\mathrm{adj}\,\sigma^a=M_{\rm LL}(\bar{\mathbf f}_a)$; and the conjugate of a product is the product of the
conjugates in the opposite order, with $\overline{\tilde{\mathbf h}^\dagger}=\mathbf h$ and
$\overline{\tilde{\mathbf h}}=\mathbf h^\dagger$, so $\overline{\tilde{\mathbf h}\mathbf f_a\tilde{\mathbf h}^\dagger}=\mathbf h\bar{\mathbf f}_a\mathbf h^\dagger$.

(c) The first relation is (4·5) with (b). The matrix $\gamma^5=\mathrm{diag}(1_2,-1_2)$ commutes with every
block-diagonal matrix. For the last, $C_{\rm LL}^{-1}=\mathrm{diag}(-\mathsf E_{\rm LL},\mathsf E_{\rm LL})$, and every
$2\times2$ matrix $Y$ obeys $Y\mathsf E_{\rm LL}Y^{\mathsf T}=(\det Y)\,\mathsf E_{\rm LL}$, as one sees by multiplying out;
both blocks of $\mathsf S_{\rm LL}(\mathbf h)$ have determinant 1.

(d) The definition of $\varphi^{\rm LL}_{\mathbf g,\mathbf v}$ with $\mathbf a=0$, $\mathbf g=\mathbf h$ and $\mathbf v=\mathbf e_0$ gives
$\varphi^{\rm LL}_{\mathbf h,\mathbf e_0}(\mathbf b\,\mathbf e_4)=(\mathbf b\bar{\mathbf h})\,\mathbf e_4$. Then
$\psi'(\mathbf b\bar{\mathbf h})=\mathsf E_{\rm LL}^{-1}M_{\rm LL}(\bar{\mathbf h})^{\mathsf T}M_{\rm LL}(\mathbf b)^{\mathsf T}=
\big(\mathsf E_{\rm LL}^{-1}Y^{\mathsf T}\mathsf E_{\rm LL}\big)\,\psi'(\mathbf b)$ with $Y=M_{\rm LL}(\bar{\mathbf h})=M_{\mathbf h}^{-1}$.
Because $\mathsf E_{\rm LL}^{-1}=-\mathsf E_{\rm LL}$, fact (ii) of Section 2.1 gives
$\mathsf E_{\rm LL}^{-1}Y^{\mathsf T}\mathsf E_{\rm LL}=\mathsf E_{\rm LL}Y^{\mathsf T}\mathsf E_{\rm LL}^{-1}=\mathrm{adj}\,Y=Y^{-1}=M_{\mathbf h}$,
and $M_{\mathbf h}=(S^\dagger)^{-1}$ by Theorem 7.1(c).

(e) Let $\mathbf u$ be pure. Section 3.2 gives $M_{\rm LL}(\tilde{\mathbf u})=\tfrac14\theta_{\mu\nu}\sigma^{\mu\nu}$ with real
$\theta_{\mu\nu}=-\theta_{\nu\mu}$. Since $\bar{\mathbf u}=-\mathbf u$, the bi-quaternion $\tilde{\mathbf u}^\dagger$, the
conjugate of $\mathbf u$, is $-\mathbf u$, so $M_{\rm LL}(\mathbf u)=-M_{\rm LL}(\tilde{\mathbf u})^\dagger=
-\tfrac14\theta_{\mu\nu}(\sigma^{\mu\nu})^\dagger=\tfrac14\theta_{\mu\nu}\bar\sigma^{\mu\nu}$, where
$\bar\sigma^{\mu\nu}=\tfrac12(\bar\sigma^\mu\sigma^\nu-\bar\sigma^\nu\sigma^\mu)=-(\sigma^{\mu\nu})^\dagger$. Multiplying the
blocks of the Dirac matrices gives $\gamma^{\mu\nu}=\mathrm{diag}(\sigma^{\mu\nu},\bar\sigma^{\mu\nu})$, hence
$\Omega(\mathbf u)=\tfrac14\theta_{\mu\nu}\gamma^{\mu\nu}$. The map $\mathbf u\mapsto\Omega(\mathbf u)$ is real-linear and
one-to-one, since its upper block determines $\tilde{\mathbf u}$; the pure bi-quaternions form a real vector space of
dimension 6, and so do the real combinations of the six $\gamma^{\mu\nu}$ with $\mu<\nu$; so the map is onto them. The
coefficients $\omega_{abc}$ are real fields, so for each $a$ there is one field $\mathbf u_a(x)$ with
$\Omega^{\rm sp}_a=\Omega(\mathbf u_a)$, and its parameters are $\theta_{bc}=g_{\rm gr}\omega_{abc}$. For the gauge law, write
$\mathsf S=\mathsf S_{\rm LL}(\mathbf h)=\mathrm{diag}(M_{\tilde{\mathbf h}},M_{\mathbf h})$, whose inverse is
$\mathrm{diag}(M_{\tilde{\bar{\mathbf h}}},M_{\bar{\mathbf h}})$. Block by block, with the multiplicativity of $M_{\rm LL}$
and of complex conjugation,
$\mathsf S\,\Omega(\mathbf u_a)\,\mathsf S^{-1}=\Omega(\mathbf h\mathbf u_a\bar{\mathbf h})$ and
$(d_a\mathsf S)\mathsf S^{-1}=\Omega\big((d_a\mathbf h)\bar{\mathbf h}\big)$, because $d_a$ commutes with complex conjugation
(the coordinates are real). Adding the two gives the gauge law. The bi-quaternion $\mathbf h\mathbf u_a\bar{\mathbf h}$ is
pure, since its conjugate $\mathbf h\bar{\mathbf u}_a\bar{\mathbf h}$ is its negative; the scalar part of
$(d_a\mathbf h)\bar{\mathbf h}$ is the polarized norm $N_{\rm LL}(d_a\mathbf h,\mathbf h)=\tfrac12d_aN_{\rm LL}(\mathbf h)$,
and $N_{\rm LL}(\mathbf h)=1$ at every point. $\blacksquare$

The programs confirm (a) and (b) for random unit bi-quaternions in Python and Rust and in symbols in the Wolfram
Language [C:LORD-ASSOC-GRP] [C:LORD-ASSOC-SIG]; (c) with the matrices (1·9), (1·13) and (1·14) and random local
changes [C:LORD-ASSOC-CHI] [C:LORD-S4XI]; (d) in the three languages [C:LORD-ASSOC-SPIN]; and (e) in Python, with
random fields $\mathbf h(x)$ and $\mathbf u_a(x)$ and Lord's derivations $d_a$, and in symbols in the Wolfram Language
[C:LORD-ASSOC-CONN].

[Def] **In words.** Lord's change of representation, the project's turning of the frames of M31, and the action of the
Lorentz spin group of the project on its Dirac spinors and on the spinor charges of the super-loop are one action of one
group. The change of representation is *passive*: it changes the matrices with which the equations are written, that
is the frame of M31 attached to each point, and leaves the points and the coordinates alone. Lord's auxiliary fields
are the gauge field of this group, one pure bi-quaternion $\mathbf u_a(x)$ for each direction $a$, changing by the
familiar law of a Yang-Mills potential, written with bi-quaternions.

## 7.5 Each tangent space is a copy of M31

[Def] On the flat space-time M31 of the project the frames of all points can be compared directly. In Lord's Section 4
the space-time is curved (Section 5.8 and Section 5.9), and M31 enters at each point separately: the reference vectors
identify the tangent space at the point with M31. This subsection defines the identification and proves its
properties.

[Def] **Definition.** Let $P$ be a point of the curved space-time with coordinates $x^\mu$, let $E_a{}^\mu(P)$ be the
reference vectors there and $E^a{}_\mu(P)$ the inverse matrix (Section 5.8), and let
$\mathbf f_a(P)=\tilde{\mathbf h}(P)\mathbf f_a\tilde{\mathbf h}(P)^\dagger$ be the frame of M31 whose matrices are Lord's
$\sigma^a(P)$ (Theorem 7.2(b)). A tangent vector at $P$ is $V=V^\mu\partial_\mu$, with real components $V^\mu$. The
*identification* of the tangent space at $P$ with M31 is the linear map
$$\iota_P(V)=E^a{}_\mu(P)\,V^\mu\,\mathbf f_a(P),$$
[Def] which sends $V$ to the point of M31 whose coordinates in the frame $\mathbf f_a(P)$ are the frame components
$V^a=E^a{}_\mu V^\mu$ of $V$.

[Def] **Theorem 7.3.** (a) $\iota_P$ is a one-to-one linear map of the tangent space at $P$ onto M31, it sends the
reference vector $E_b$ (the tangent vector with components $E_b{}^\mu$) to the point $\mathbf f_b(P)$, and for any two
tangent vectors $V$ and $U$
$$N_{\rm LL}\big(\iota_P(V),\iota_P(U)\big)=g_{\mu\nu}(P)\,V^\mu U^\nu :$$
[Def] it carries the metric of the curved space-time at $P$ to the Minkowski interval of M31, and in particular the
light cone at $P$ onto the light cone of M31. (b) A local change of representation (4·30) by a field $\mathbf h'(x)$
leaves the reference vectors alone, replaces $\mathbf f_a(P)$ by $\tilde{\mathbf h}'(P)\mathbf f_a(P)\tilde{\mathbf h}'(P)^\dagger$,
and so turns the identification: $\iota_P\to\tilde{\mathbf h}'(P)\,\iota_P\,\tilde{\mathbf h}'(P)^\dagger$. (c) A Lorentz
rotation of the reference vectors, $E_a{}^\mu\to(\mathsf L^{-1})_a{}^bE_b{}^\mu$ with $\mathsf L=\mathsf L_{\rm LL}(\mathbf g_0)$ as
in (4·12), leaves the frame alone and turns the identification by the unit bi-quaternion
$\mathbf k=\tilde{\mathbf h}(P)\,\mathbf g_0\,\tilde{\mathbf h}(P)^{-1}$: $\iota_P\to\mathbf k\,\iota_P\,\mathbf k^\dagger$. (d) Two
identifications that both carry $g_{\mu\nu}(P)$ to the interval differ by a linear map of M31 that keeps the interval;
when that map is proper and orthochronous, it is $\mathbf x\mapsto\mathbf k'\mathbf x\mathbf k'^\dagger$ for a unit
bi-quaternion $\mathbf k'$, unique up to its sign.

*Proof.* [Def] (a) The map is linear. It is one-to-one and onto because the matrix $E^a{}_\mu(P)$ is invertible and the
four points of a frame are linearly independent (their polarized norms form the invertible matrix $\eta$). Since
$E^a{}_\mu E_b{}^\mu=\delta^a_b$, $\iota_P(E_b)=\mathbf f_b(P)$. By the bilinearity of $N_{\rm LL}$ and the frame property
$N_{\rm LL}(\mathbf f_a(P),\mathbf f_b(P))=\eta_{ab}$ (Theorem 7.2(b)),
$N_{\rm LL}(\iota_PV,\iota_PU)=\eta_{ab}E^a{}_\mu E^b{}_\nu V^\mu U^\nu$, and
$\eta_{ab}E^a{}_\mu E^b{}_\nu=g_{\mu\nu}$ by (4·33) to (4·36). (b) In (4·30) the derivations $d_a=E_a{}^\mu\partial_\mu$
do not change, so neither do the reference vectors; the frame turns by Theorem 7.2(b); and $\iota_P$ is linear in the
frame. (c) The inverse matrix changes the other way, $E^a{}_\mu\to\mathsf L^a{}_bE^b{}_\mu$, so the frame components
change by $V^a\to\mathsf L^a{}_bV^b$. By the definition of $\mathsf L_{\rm LL}$ in Section 2.1, written for the points
of the canonical frame, $\sum_a\mathsf L^a{}_b\mathbf f_a=\mathbf g_0\mathbf f_b\mathbf g_0^\dagger$. Hence the new image is
$\tilde{\mathbf h}\,\mathbf g_0\big(V^b\mathbf f_b\big)\mathbf g_0^\dagger\,\tilde{\mathbf h}^\dagger$, while
$\iota_P(V)=\tilde{\mathbf h}\big(V^b\mathbf f_b\big)\tilde{\mathbf h}^\dagger$; inserting
$V^b\mathbf f_b=\tilde{\mathbf h}^{-1}\iota_P(V)(\tilde{\mathbf h}^\dagger)^{-1}$ gives $\mathbf k\,\iota_P(V)\,\mathbf k^\dagger$,
because $\mathbf k^\dagger=(\tilde{\mathbf h}^\dagger)^{-1}\mathbf g_0^\dagger\tilde{\mathbf h}^\dagger$. (d) The composition of
one identification with the inverse of the other is a linear map of M31 that keeps $N_{\rm LL}$; the proper
orthochronous ones are the maps $\mathbf x\mapsto\mathbf k'\mathbf x\mathbf k'^\dagger$, and $\mathbf k'$ is unique up to
sign, by Section 2.1. $\blacksquare$

The programs confirm (a), (b) and (c) in Python for random reference vectors, frames and Lorentz rotations, and in the
Wolfram Language as identities in the sixteen components $E^a{}_\mu$ and the components of $V$ and $U$; the Wolfram
program does not test the statement $\iota_P(E_b)=\mathbf f_b(P)$ of (a), which Python tests [C:LORD-ASSOC-TETRAD].

[Def] **Flat M31 and curved space-time.** Every tangent space is thus a copy of M31, with its interval, its frames and
its spinors; the unit bi-quaternions act on each copy separately, and Lord's gauge group is the freedom to turn the
frame of each copy independently. The curvature does not live in any single copy, all of which are flat: it measures
how the parallel transport of a vector or a spinor from the copy at one point to the copy at another, along a path
of space-time, depends on the path. Around a small closed path the transported vector or spinor comes back changed,
to first order in the area enclosed, by the curvature $R^{\rm Lo}$ of (4·46) for a vector and by $F_{\mu\nu}$ of (4·48)
for a spinor (Section 5.9). On M31 itself, where one global identification exists, the
reference vectors can be chosen equal to $\delta_a{}^\mu$ everywhere.

## 7.6 What the association gives the project

[Def] 1. **The group.** Lord's gauge group is the Lorentz spin group $\mathrm{SL}(2,\mathbb C)$ of
$\mathrm{cg}\rtimes\mathrm{ncg}$ made local: the fields of unit bi-quaternions (Theorem 7.1) [C:LORD-ASSOC-GRP].

2. **The actions.** It acts on Dirac spinors, on the frames of M31, on the Dirac matrices and on the spinor charges of
the super-loop exactly as the project's $\mathrm{SL}(2,\mathbb C)$ does (Theorem 7.2) [C:LORD-ASSOC-SIG]
[C:LORD-ASSOC-SPIN] [C:LORD-ASSOC-CHI].

3. **The gauge field.** Lord's auxiliary fields, from which the curvature (Section 5.9) and his gravitational
potentials (5·15) (Section 6.3) are built, are a gauge field of this group: a field $\mathbf u_a(x)$ of pure bi-quaternions with the gauge law of
Theorem 7.2(e) [C:LORD-ASSOC-CONN].

4. **The space-time.** The reference vectors attach a copy of M31 to each point of the curved space-time (Theorem 7.3)
[C:LORD-ASSOC-TETRAD].

5. **The rest of the group of the project.** The translations of M31, the factor $\mathrm T_4$ of ncg, are the changes
of coordinates $y^\mu=x^\mu+\Delta^\mu$ with constant $\Delta^\mu$; in Lord's construction the changes (4·40) restricted by
(4·41) are all the smooth changes of coordinates, which contain them [Def]. The internal phase rotations of cg are not part of Lord's
group. They act on a Dirac spinor by a matrix $\mathrm{diag}(e^{i\alpha_{\rm L}}1_2,e^{i\alpha_{\rm R}}1_2)$ with real
$\alpha_{\rm L}$ and $\alpha_{\rm R}$; this has Lord's form $\mathrm{diag}(S,(S^\dagger)^{-1})$ with $\det S=1$ only when
$e^{2i\alpha_{\rm L}}=1$ and $e^{i\alpha_{\rm R}}=e^{i\alpha_{\rm L}}$, that is for the two matrices $\pm1_4$. The phases commute
with the block-diagonal $\mathsf S_{\rm LL}(\mathbf h)$, so the two groups together form a direct product [Def]. A phase rotation that depends on the point, like
the gauged factor $\mathrm U(1)_\zeta$ of cg, needs a gauge field of its own, as the phase of a charged field needs the
electromagnetic potential in Lord's Section 2; adding that gauge field to Lord's connection gives the covariant
derivative of a charged spinor in a curved space-time, a step that lies beyond Lord's paper [Def].

# 8. What Lord establishes and what he assumes

[Def] This section separates what Lord's argument proves from what it takes as given, describes the part that the
torsion plays in it, and says what in it is classical. Each statement of Section 8.1 is a result of Sections 3 to 7,
derived there and checked by the programs; each statement of Section 8.2 is a hypothesis or a definition of Lord.

## 8.1 What is established

[Def] Given Lord's definitions, the following hold.

1. **The algebra of the Weyl representation.** The relations (1·2) to (1·17) among the Pauli matrices, their partners,
   the generators and the Dirac matrices hold, the generators of (1·8) carry the coefficient $+\tfrac14$, and the
   matrix $\epsilon$ is invariant under every unimodular change, (1·23) (Section 3) [C:LORD-S1ALG] [C:LORD-S1GEN].
2. **The free fields of spin 1 and spin 2.** The maps between Bargmann-Wigner spinors and tensors and the equivalent
   forms of the free field equations, (2·1) to (2·25), hold (Sections 4.1 to 4.3) [C:LORD-S2BW], and so do the
   potentials of the spin-2 field, (2·26) to (2·37), with three corrections (Section 4.4) [C:LORD-S2POT]. With the new
   derivative the same equivalences hold at every point of a curved space-time, (4·26) to (4·29) (Section 5.6)
   [C:LORD-S4FIELD].
3. **The interacting spin-2 field in flat space-time.** The trace relations (3·13) and (3·15), the relations (3·19) to
   (3·21) with the coupling restored, and the inversion (3·22) hold (Section 4.5) [C:LORD-S3].
4. **The gauge structure.** The derivative (4·13) is covariant under the Lorentz transformations (4·12) when the
   connection changes by (4·14), and under the local changes of representation (4·30) when it changes by (4·31). The
   frame connection $\Xi$ defined by (4·19) is a tensor under the first group, invariant under the second, and skew in
   its first and last index, (4·24) (Sections 5.3 to 5.7) [C:LORD-S4LOR] [C:LORD-S4CONN] [C:LORD-S4XI]
   [C:LORD-S4GAUGE].
5. **The geometry.** When the derivations commute they are the partial derivatives of a coordinate system; the
   reference vectors are then a vierbein, $g_{\mu\nu}$ is a metric whose covariant derivative is 0, $\Gamma$ is an affine
   connection, its antisymmetric part is the torsion tensor, and (4·43) expresses $\Gamma$ by the Christoffel symbol and
   the torsion (Section 5.8) [C:LORD-S4AFF].
6. **The curvature.** The commutator of two covariant derivatives gives Lord's Riemann tensor (4·46) on vectors and
   $F_{\mu\nu}=\tfrac14R^{\rm Lo}_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}(x)$ on spinors, and the Bianchi identities with
   torsion are (4·50) and (4·51) (Section 5.9) [C:LORD-S4CURV].
7. **Einstein's theory.** In the limit of a weak coupling the auxiliary fields become, up to a change of gauge, the
   potentials of the free spin-2 field (Sections 6.1 to 6.3) [C:LORD-S5GAUGE] [C:LORD-S5LIM] [C:LORD-S5POT]. With
   Lord's identifications, the trace condition of the spin-2 field gives Einstein's equations for empty space, the
   source gives Einstein's equations with the usual sign once Lord's Ricci tensor is translated, and the contracted
   Bianchi identity gives the conservation of the source (Sections 6.4 to 6.6) [C:LORD-S5EIN] [C:LORD-SIGN].
8. **The association.** Lord's gauge group is the $\mathrm{SL}(2,\mathbb C)$ of the project made local, with the same
   actions on spinors, frames, Dirac matrices and spinor charges; his auxiliary fields are a gauge field of this group;
   and his reference vectors identify each tangent space with M31 (Section 7) [C:LORD-ASSOC-GRP] [C:LORD-ASSOC-SIG]
   [C:LORD-ASSOC-CHI] [C:LORD-ASSOC-SPIN] [C:LORD-ASSOC-CONN] [C:LORD-ASSOC-TETRAD].

## 8.2 What is assumed

[Def] Lord's construction rests on the following hypotheses and definitions. This document states them and follows
them; they are choices of the theory, not consequences, and the programs do not test them [R:LORD-PAPER].

1. **The Bargmann-Wigner description of free fields.** A free field of spin $s$ is a totally symmetric spinor of rank
   $2s$ that obeys the Dirac equation in each index, (1·18), with the condition (1·19) when it is massless; the
   gravitational field is to be the massless field of spin 2 of this description (Sections 3.4 and 4.2) [R:LORD-PAPER].
2. **The coupling prescription.** For spin $s\ge1$, putting a covariant derivative with non-commuting components into
   each of the equivalent forms of (1·18) imposes the relation (1·24) between the field strength of the covariant
   derivative and the field of spin $s$, which Lord regards as unphysical; he therefore applies the covariant derivative
   to the sum of the forms, (1·25) and (1·26), and his Section 4 uses this prescription (Section 3.6). The document
   quotes (1·24) to (1·26) without a check by a program (NOT COMPUTED) [R:LORD-PAPER].
3. **The form of the new derivative.** The new derivative acts on each spinor index by an auxiliary matrix field,
   (4·13), which is a real combination of the generators, (4·15) (Section 5.4) [R:LORD-PAPER].
4. **Derivations and coordinates.** The derivations $d_a$ are combinations of the partial derivatives, and the changes
   (4·40) of the reference vectors are restricted by (4·41), so that a coordinate system exists in which
   $d_a=E_a{}^\mu\partial_\mu$ (Section 5.8) [R:LORD-PAPER].
5. **Frames.** The Hermitian matrices $\sigma^a(x)$ form a frame of M31 at each point. Lord leaves this condition
   implicit, and the Clifford relation of the matrices $\gamma^a(x)$ needs it (Sections 3.5 and 5.1) [C:LORD-S4FRAME].
6. **The torsion is absent.** In his Section 5 Lord sets the torsion to 0; Section 8.3 describes what depends on this
   [R:LORD-PAPER].
7. **The identifications of Section 5.** The curvature is identified with the spin-2 tensor, by (5·13) in empty space
   and by (5·20) and (5·21) with a source; the source is the curved form (5·19) of the field equation of his Section 3,
   with a current built from the other fields; and the coupling of his Section 3 is identified with the coupling
   $g_{\rm gr}$ of his Section 4 (Sections 6.3 to 6.5) [R:LORD-PAPER].
8. **The weak-coupling limit.** The reference vectors depend on the coupling in such a way that the field
   $a^{\rm BW}{}_a{}^\rho$ of (5·3) stays fixed as $g_{\rm gr}\to0$ (Section 6.2) [R:LORD-PAPER].
9. **No Lagrangian.** Lord uses no Lagrangian: the field equations of the gravitational field come from the
   Bargmann-Wigner equations of spin 2 through the identifications of item 7 [R:LORD-PAPER].

## 8.3 The part played by the torsion

[Def] In Lord's Section 4 the affine connection is defined by (4·37) from the frame connection and the reference
vectors. It keeps the metric, but nothing in Section 4 makes it symmetric: its antisymmetric part is the torsion (4·44),
a tensor, and the programs test every equation of Section 4 with connections whose torsion is different from 0
[C:LORD-S4AFF] [C:LORD-S4CURV]. In Section 5 Lord sets the torsion to 0, and four of his steps need this
[R:LORD-PAPER].

1. **The curvature as a spin-2 tensor.** With torsion, the cyclic sum of the curvature over its first three indices is
   $D_{(\tau}\mathbb T_{\mu\nu)}{}^\sigma+\mathbb T_{(\tau\mu}{}^\alpha\mathbb T_{\nu)\alpha}{}^\sigma$ by (4·51), and the cyclic sum of
   its derivatives is $-\mathbb T_{(\tau\mu}{}^\alpha R^{\rm Lo}_{\nu)\alpha\rho}{}^\sigma$ by (4·50). Only when the torsion is absent
   does the curvature have the cyclic symmetry (2·21) and obey the field equation (5·8) of the massless spin-2 tensor,
   which the identification (5·13) requires (Sections 5.9 and 6.3) [C:LORD-S4CURV].
2. **The symmetric potentials.** Only with zero torsion is the field $B^{\rm BW}$ of (5·11) symmetric in its first two
   indices and given by the derivatives of the metric, (5·12), which is the curved form of (2·35) (Section 6.3)
   [C:LORD-S5POT].
3. **The connection of the metric.** By (4·43) the connection is the Christoffel symbol of the metric plus terms
   linear in the torsion; only with zero torsion is it the Christoffel symbol, the connection of the general theory of
   relativity (Section 5.8) [C:LORD-S4AFF].
4. **The potentials of spin 1.** With zero torsion the curved second Maxwell equation (4·29) is the flat cyclic
   identity, so that the electromagnetic field has potentials, (5·9) and (5·10), and the curl of a covector needs no
   connection (Section 6.3) [C:LORD-S5CYC].

[Def] **What the absence of torsion fixes.** A connection that keeps the metric is determined by the metric and the
torsion, by (4·43); with zero torsion it is the Christoffel symbol, built from $g_{\mu\nu}=\eta_{ab}E^a{}_\mu E^b{}_\nu$
[C:LORD-S4AFF]. Then (4·37) gives the frame connection, $\Xi_{ba}{}^e=E^e{}_\rho\big(d_aE_b{}^\rho+\Gamma^\rho{}_{ba}\big)$, and
(4·20) gives the auxiliary fields, $g_{\rm gr}\,\omega_{ab}{}^e=\Xi_{ba}{}^e-\tfrac14\mathrm{tr}\big[(d_a\gamma_b)\gamma^e\big]$ [Def].
With zero torsion, therefore, the auxiliary fields are determined by the reference vectors and the matrices
$\gamma^a(x)$; in the special gauge of Section 6.1, where the $\gamma^a$ are constant, they are determined by the
reference vectors alone, and the gravitational field has the reference vectors as its only independent variables
[Def]. This is the sense in which Lord calls the auxiliary fields the gravitational field itself rather than fields of
their own [R:LORD-PAPER].

[Def] **Where torsion comes from in other theories.** Lord contrasts his construction with that of D. W. Sciama
(*Recent developments in general relativity*, p. 415, Pergamon, 1963), who takes the rotations of the vierbein as the
Yang-Mills group, works in a curved space-time from the start, and varies a Lagrangian with respect to the vierbein
and to the connection independently. The first variation gives Einstein's equations; the second gives, for matter
with spin, a relation by which the torsion differs from 0 [R:LORD-PAPER]. In Lord's construction the connection is
determined by the reference vectors, no Lagrangian is used, and the absence of torsion is an essential part of the
formulation [R:LORD-PAPER]. For the Lorentz group treated as a Yang-Mills group in the usual sense, with parameters
that depend on the point and with a Lagrangian, Lord refers to R. Utiyama, Phys. Rev. 101, 1597 (1956), and to
T. W. B. Kibble, J. Math. Phys. 2, 212 (1961); there a suitable simple Lagrangian for the auxiliary fields identifies
them with Einstein's gravitational field [R:LORD-PAPER].

[Def] **For a field with spin.** Lord's derivation thus concerns the theory in which the connection is fixed by the
reference vectors and the torsion is absent. It leaves open the other possibility, in which the connection is a field
of its own and the spin density of matter produces torsion, as in Sciama's work. For a field of spin $\tfrac12$ with a
spin density, such as the dark spinor of the project, the choice between the two is a choice of theory that Lord's
paper does not make.

## 8.4 What is classical and what is quantum

[Def] All of Lord's fields are classical: the Bargmann-Wigner spinors and the tensors built from them are fields of
complex numbers, the currents $j^{\rm BW}$ are built from them, and the reference vectors, the connection, the metric
and the curvature are classical fields; the paper does not discuss quantization [R:LORD-PAPER].

[Def] The constructions of Lord's Sections 4 and 5 are identities between fields and their derivatives at each point,
and each is linear in the matter field wherever a matter field appears: the covariant derivative (4·13), its laws of
change (4·14) and (4·31), and the commutator (4·47). They therefore hold unchanged for a quantized matter field, whose
components are operators that anticommute, provided the geometry (the reference vectors, the connection and the
metric) stays a classical field: $D_\mu\psi$ is then built from the operator $\psi$ with classical coefficients, and it
changes under (4·30) as the classical expression does, because the change acts on the spinor index and not on the
operator character of the components.

[Def] What needs a further prescription is the source of the gravitational field. Einstein's equation sets a
classical tensor equal to $\kappa_{\rm E}T_{\mu\nu}$, so a quantized matter field must supply a classical
$T_{\mu\nu}$; the usual prescription, which this document only names, is the expectation value of the
energy-momentum operator in the state of the matter field. Lord's identification,
$g_{\rm gr}^2\big(j^{\rm BW}_{\mu\nu}-g_{\mu\nu}j^{\rm BW}\big)=\kappa_{\rm E}T_{\mu\nu}$, fixes only the product of the square of
the coupling with the current, so it leaves the value of $g_{\rm gr}$ itself open. In Lord's construction the
gravitational field is the classical field of the reference vectors; whether it, too, should be quantized is a
question that the paper does not raise.

# 9. Computed, assumed, not computed

[Def] Every statement of this document is computed by the programs, cited from Lord's paper, a definition or a step
shown in the text, or marked NOT COMPUTED. The table lists the computed claims with the languages of their checks and
the sections that derive what they test; every check of every claim passes [C:LORD-S1ALG] [C:LORD-S1GEN]
[C:LORD-S2BW] [C:LORD-S2POT] [C:LORD-S3] [C:LORD-S4FRAME] [C:LORD-S4LOR] [C:LORD-S4CONN] [C:LORD-S4XI]
[C:LORD-S4FIELD] [C:LORD-S4GAUGE] [C:LORD-S4AFF] [C:LORD-S4CURV] [C:LORD-S5GAUGE] [C:LORD-S5LIM] [C:LORD-S5CYC]
[C:LORD-S5POT] [C:LORD-S5EIN]
[C:LORD-SIGN] [C:LORD-ASSOC-GRP] [C:LORD-ASSOC-SIG] [C:LORD-ASSOC-CHI] [C:LORD-ASSOC-SPIN] [C:LORD-ASSOC-CONN]
[C:LORD-ASSOC-TETRAD].

| claim | what its checks confirm | languages | sections |
|:--|:--|:--|:--|
| LORD-S1ALG | the algebra (1·2) to (1·17) of the Weyl representation, and (1·23) | Python, Rust, Wolfram Language | 3.1, 3.3, 3.5 |
| LORD-S1GEN | the generators $\tfrac14\theta_{\mu\nu}\sigma^{\mu\nu}$ of (1·8) | Python, Rust, Wolfram Language | 3.2 |
| LORD-S2BW | the free massless fields of spin 1 and spin 2, (2·1) to (2·25) | Python, Rust | 4.1 to 4.3 |
| LORD-S2POT | the potentials of the spin-2 field, (2·26) to (2·37), and the corrections of (2·26), (2·30), (2·36) | Python, Wolfram Language | 4.4, 4.5 |
| LORD-S3 | the interacting spin-2 field: (3·13), (3·15), (3·19) to (3·22) | Python, Wolfram Language | 4.5 |
| LORD-S4FRAME | the point-dependent matrices (4·1) to (4·7a) and the frame condition | Python, Rust, Wolfram Language | 3.5, 5.1, 5.2 |
| LORD-S4LOR | the Lorentz transformations with point-dependent matrices, (4·8) to (4·12) | Python, Rust, Wolfram Language | 5.3, 7.3 |
| LORD-S4CONN | the spinor connection, (4·13) to (4·16) | Python, Rust, Wolfram Language | 5.4 |
| LORD-S4XI | the frame connection, (4·17) to (4·26) | Python, Rust, Wolfram Language | 5.5, 5.6 |
| LORD-S4FIELD | the curved field equations (4·26) to (4·29) and their equivalences | Python, Rust | 5.6 |
| LORD-S4GAUGE | the gauge group, (4·30) to (4·32) | Python, Rust, Wolfram Language | 5.7 |
| LORD-S4AFF | reference vectors, metric, affine connection and torsion, (4·33) to (4·44) | Python, Rust, Wolfram Language | 5.8 |
| LORD-S4CURV | curvature and the Bianchi identities, (4·45) to (4·51) | Python, Rust, Wolfram Language | 5.9, 6.3 |
| LORD-S5GAUGE | the special gauge, (5·2) | Python, Wolfram Language | 6.1 |
| LORD-S5LIM | the limit of a weak coupling, (5·3) to (5·7) | Python, Wolfram Language | 6.2 |
| LORD-S5CYC | the cyclic derivative and the curl with and without torsion, (5·9), (5·10) | Python, Wolfram Language | 6.3, 8.3 |
| LORD-S5POT | the potentials of the spin-2 field from the connection, (5·11) to (5·16) | Python, Wolfram Language | 6.3 |
| LORD-S5EIN | the source, Einstein's equations and the Weyl tensor, (5·21) to (5·30) | Python, Wolfram Language | 6.5, 6.6 |
| LORD-SIGN | Lord's Ricci tensor is minus the Ricci tensor of Landau and Lifshitz | Python, Wolfram Language | 6.4, 6.5 |
| LORD-ASSOC-GRP | Lord's group of changes of representation is the group of unit bi-quaternions | Python, Rust, Wolfram Language | 3.2, 5.1, 7.3, 7.4 |
| LORD-ASSOC-SIG | the Pauli matrices are the matrices of the canonical frame of M31, and the change turns the frame | Python, Rust, Wolfram Language | 3.5, 7.4 |
| LORD-ASSOC-CHI | Lord's Dirac, chirality and charge-conjugation matrices in the project's symbols | Python, Rust, Wolfram Language | 3.1, 3.3, 7.4 |
| LORD-ASSOC-SPIN | the spinor charges of the super-loop change as Lord's lower components | Python, Rust, Wolfram Language | 7.4 |
| LORD-ASSOC-CONN | the auxiliary fields as a gauge field of pure bi-quaternions | Python, Wolfram Language | 7.4 |
| LORD-ASSOC-TETRAD | the identification of each tangent space with M31 | Python, Wolfram Language | 7.5 |

[Def] **Languages.** Every computed claim was checked in two or three languages, as the table shows.

[Def] **Cited.** The claim LORD-PAPER marks what Lord states: his definitions, his hypotheses (Section 8.2), his
identifications in his Section 5, and his remarks [R:LORD-PAPER].

[Def] **Assumed.** The document makes no assumption of its own. The assumptions are Lord's; they are listed in
Section 8.2 and marked as cited.

[Def] **NOT COMPUTED.** The following are stated or followed without a check by a program.

1. Lord's argument (1·24) to (1·26) on minimal coupling (Section 3.6) [R:LORD-PAPER].
2. Lord's closing remarks of Section 6.7: the invariance of the formalism under rotations of the vierbein with
   point-dependent Lorentz matrices, and his account of Sciama's results [R:LORD-PAPER].
3. Lord's remark after (5·18) on a massless field of spin $\tfrac12$ [R:LORD-PAPER].
4. The discussion of Sections 8.3 and 8.4, which reasons from the results above [Def].

# Appendix A. Definitions

[Def] The notions of this document, in alphabetical order, with the section where each is introduced.

- **Adjugate** of a $2\times2$ matrix $X$: the matrix $\mathrm{adj}X$ of Section 2.1, with $X\,\mathrm{adj}X=(\det X)1_2$.
- **Affine connection**: the coefficients $\Gamma^\rho{}_{\mu\nu}$ of the covariant derivative of a vector in coordinates,
  $D_\nu v^\rho=\partial_\nu v^\rho+\Gamma^\rho{}_{\mu\nu}v^\mu$; under a change of coordinates they change by (4·42) (Section 5.8).
- **Anti-self-dual**: an antisymmetric tensor equal to minus its dual (Section 3.1).
- **Auxiliary fields**: the fields that Lord adds to the derivations so that the field equations keep their form under
  a local change of representation; here the spinor connection $\Omega^{\rm sp}_a$ or its components $\omega_{abc}$
  (Section 5.4).
- **Bargmann-Wigner spinor**: a spinor $\psi^{\rm BW}$ with $2s$ Dirac indices, totally symmetric, that obeys the Dirac
  equation (1·18) in each index; it describes a free field of spin $s$ (Section 3.4).
- **Bianchi identities**: the identities (4·50) and (4·51) between the curvature, the torsion and their derivatives
  (Section 5.9).
- **Bi-octonion**: a pair $\mathbf a+\mathbf b\,\mathbf e_4$ of bi-quaternions, multiplied by the rule of Cayley and
  Dickson (Section 7.1).
- **Bi-quaternion**: a quaternion with complex coefficients (Section 2.1). It is a *unit* bi-quaternion when its
  complex norm is 1, *pure* when $\xi_0=0$, and *Hermitian* when it equals its Hermitian conjugate.
- **Canonical frame**: the frame $\mathbf f_0=\mathbf e_0$, $\mathbf f_j=i\mathbf e_j$ of M31, whose matrices are the
  Pauli matrices (Section 2.1).
- **Change of representation**: a change $\gamma^\mu\to\mathsf S\gamma^\mu\mathsf S^{-1}$ of the Dirac matrices,
  together with $\psi\to\mathsf S\psi$; Lord's group consists of the changes that keep the block form of the Weyl
  representation (Section 3.5). A *local* change depends on the point (Section 5.1).
- **Charge-conjugation matrix**: $C_{\rm LL}=i\gamma^2_{\rm LL}\gamma^0_{\rm LL}$, Lord's $C$ (Section 2.1).
- **Chirality matrix**: $\gamma^{\rm ch}_{\rm LL}=i\gamma^0_{\rm LL}\gamma^1_{\rm LL}\gamma^2_{\rm LL}\gamma^3_{\rm LL}$; Lord's
  $\gamma^5$ is its negative (Section 2.1).
- **Christoffel symbol**: $\tfrac12g^{\rho\sigma}(\partial_\nu g_{\sigma\mu}+\partial_\mu g_{\nu\sigma}-\partial_\sigma g_{\mu\nu})$, the
  symmetric connection built from a metric (Section 5.8).
- **Clifford relation**: $\{\gamma^a,\gamma^b\}=2\eta^{ab}1_4$ (Section 2.1).
- **Complex norm**: $N_{\rm LL}(\mathbf b)=\sum_p\xi_p^2$; its polarization is $N_{\rm LL}(\mathbf b,\mathbf c)$
  (Section 2.1).
- **Conjugate, complex conjugate, Hermitian conjugate** of a bi-quaternion: $\bar{\mathbf b}$, $\mathbf b^*$ and
  $\mathbf b^\dagger$ of Section 2.1.
- **Covariant derivative**: a derivative of a field that changes under a group as the field itself does. Lord's
  covariant derivative $D_a$ is defined in Section 5.4 for spinors and in Section 5.5 for frame tensors; in Section 3.6
  it is the derivative $\partial_\mu-ie_{\rm em}A^{\rm em}_\mu$ of electromagnetism.
- **Curvature**: the commutator of two covariant derivatives: Lord's Riemann tensor $R^{\rm Lo}$ on vectors, (4·45), and
  $F_{\mu\nu}$ on spinors, (4·47) (Section 5.9).
- **Dark spinor**: the field of the dark sector of the project: a quantized four-component spinor field with complex
  Grassmann components, massive (the mass may be 0) and self-interacting, which carries no charge, flavour or colour of
  the Standard Model (Section 8.3).
- **Derivations**: Lord's four first-order differential operators $d_a$, combinations of the partial derivatives with
  coefficients that depend on the point; they need not commute (Section 5.2).
- **Dirac spinor**: a column of four components, the upper two a left-handed and the lower two a right-handed spinor
  (Section 2.1).
- **Dual** of an antisymmetric tensor $Q_{\mu\nu}$: $Q^\star_{\mu\nu}$ of (1·6) (Section 3.1).
- **Frame of M31**: four points $\mathbf f_0,\dots,\mathbf f_3$ of M31 with $N_{\rm LL}(\mathbf f_\mu,\mathbf f_\nu)=\eta_{\mu\nu}$
  (Section 2.1).
- **Frame connection**: the coefficients $\Xi_{ba}{}^e$ of the covariant derivative of frame vectors, (4·17)
  (Section 5.5).
- **Gauge group of Lord**: the local changes of representation (4·30) (Section 5.7).
- **Generators**: the matrices whose real combinations give the infinitesimal transformations of a group, here
  $\tfrac12\sigma^{\mu\nu}$ on two-component spinors and $\tfrac12\gamma^{\mu\nu}$ on Dirac spinors (Section 3.2).
- **Identification of a tangent space with M31**: the map $\iota_P$ of Section 7.5.
- **Jet**: a Taylor polynomial of a field at a point, truncated at a fixed total degree (Section 2.3).
- **Kemmer form**: the symmetrized Bargmann-Wigner equation (1·25) (Section 3.6).
- **Left-handed and right-handed spinors**: two-component spinors that a unit bi-quaternion $\mathbf g$ changes by
  $M_{\tilde{\mathbf g}}$ and by $M_{\mathbf g}$ (Section 2.1).
- **Lorentz super-loop**: the bi-octonions of complex norm 1 with the product of Cayley and Dickson (Section 7.1).
- **Lorentz transformation of Lord's Section 4**: the transformation (4·8) to (4·12), with constant parameters,
  written with matrices that depend on the point (Section 5.3).
- **M31**: the real vector space of the Hermitian bi-quaternions with the Minkowski interval $N_{\rm LL}(\mathbf x)$, the
  space-time of the project (Section 2.1).
- **Metric**: $g_{\mu\nu}=\eta_{ab}E^a{}_\mu E^b{}_\nu$ (Section 5.8).
- **Parallel transport**: carrying a vector or a spinor along a path so that its covariant derivative along the path is
  0 (Section 7.5).
- **Polarized determinant**: $N(X,Y)=\tfrac12(\det(X+Y)-\det X-\det Y)$ (Section 2.1).
- **Potentials of the spin-2 field**: the primary potential $A^{\rm BW}_{\rho\sigma\tau}$, the secondary potential
  $A^{\rm BW}_{\mu\nu}$ and the symmetric potential $B^{\rm BW}_{\mu\nu\rho}$ (Section 4.4).
- **Proper orthochronous Lorentz group** $\mathrm{SO}_0(3,1)$: the Lorentz matrices of determinant 1 that keep the
  direction of time (Section 2.1).
- **Reference vectors**: the coefficients $E_a{}^\mu$ of the derivations, $d_a=E_a{}^\mu\partial_\mu$, Lord's $h_a{}^\mu$;
  they are the vierbein (Section 5.8).
- **Ricci tensor**: Lord's $R^{\rm Lo}_{\mu\nu}$ contracts the first and the fourth index of his curvature; the Ricci
  tensor of Landau and Lifshitz is $R_{\mu\nu}=-R^{\rm Lo}_{\mu\nu}$ (Section 6.5).
- **Self-dual**: an antisymmetric tensor equal to its dual (Section 3.1).
- **Special gauge**: the choice of the local change of representation for which the matrices $\gamma^a(x)$ are constant
  (Section 6.1).
- **Spinor charges**: the elements $\mathbf b\,\mathbf e_4$ of the bi-octonions (Section 7.1).
- **Spinor connection**: $\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\omega_{abc}\gamma^{bc}$, Lord's $\Gamma_a$ (Section 5.4).
- **Spinor matrix**: $\mathsf S_{\rm LL}(\mathbf g)=\mathrm{diag}(M_{\tilde{\mathbf g}},M_{\mathbf g})$ (Section 2.1).
- **Tangent space** at a point $P$: the vector space of the tangent vectors $V=V^\mu\partial_\mu$ at $P$ (Section 7.5).
- **Torsion**: $\mathbb T_{\mu\nu}{}^\rho=\Gamma^\rho{}_{\mu\nu}-\Gamma^\rho{}_{\nu\mu}$, a tensor (Section 5.8).
- **Unimodular matrix**: a square matrix of determinant 1.
- **Vierbein**: the reference vectors, once the derivations are the partial derivatives of coordinates (Section 5.8).
- **Weak coupling, limit of**: the limit $g_{\rm gr}\to0$ with the field $a^{\rm BW}{}_a{}^\rho$ held fixed
  (Section 6.2).
- **Weyl isodoublet**: the matrix $\psi'(\mathbf b)$ of a spinor charge (Section 7.1).
- **Weyl representation**: the block form (1·9) of the Dirac matrices, the chiral basis (Section 3.3).
- **Weyl tensor**: the part of the curvature without traces, (5·29) (Section 6.6).
- **Yang-Mills potential**: a gauge field whose law of change has the form (4·31) (Section 7.4).

# Appendix B. Symbols

[Def] Every symbol of the document, with its one meaning and the section where it is introduced. An upright label
(Lo, BW, em, gr, LL, sp, ch, E, N, w, tr) is part of the name of a symbol, so that, for example, $R^{\rm Lo}_{\mu\nu}$ and
$R_{\mu\nu}$ are different symbols. Where a printed equation of Lord is quoted, in a correction or in the first column
of a dictionary, it keeps Lord's own letters, which the table of Section 2.2 translates; those letters are not listed
again here. A prime marks either the value of a quantity after a change of representation or a Lorentz
transformation, or a second quantity of the same kind, as the text says; the one exception is $\psi'(\mathbf b)$
below. A small $\delta$ in front of a symbol, as in $\delta g_{\rm gr}$, denotes a small change of it.

## Indices, labels and general notation

| symbol | meaning | introduced in |
|:--|:--|:--|
| $A,B,C,D,E$ as indices | spinor indices, running over 1 to 4; as indices they never stand for the matrix $C$, the derivative $D_a$ or the frame $E_a{}^\mu$, which are always written as full symbols | Section 3.6 |
| $\mu,\nu,\rho,\sigma,\tau,\alpha,\beta$ (as indices) | space-time indices, 0 to 3; Lord's index $\lambda$ is written $\tau$ | Section 2.1 |
| $a,b,c,d,e,f$ (as indices) | frame indices, 0 to 3, moved with $\eta$ | Section 2.1 |
| $j,k,l$ (as indices) | spatial indices, 1 to 3 | Section 2.1 |
| $p$ (as an index) | index of the units $\mathbf e_p$ and coefficients $\xi_p$ of a bi-quaternion, 0 to 3 | Section 2.1 |
| $A,B,C,C',D,E$ and $A_1,\dots,A_{2s}$ (as indices) | indices of Dirac spinors, 1 to 4 | Section 3.3 |
| $Q_{(abc)}$ | the sum $Q_{abc}+Q_{bca}+Q_{cab}$ over the three cyclic orders of the indices | Section 5 |
| $[X,Y]$, $\{X,Y\}$ | commutator $XY-YX$, anticommutator $XY+YX$ | Section 2.1 |
| $\delta^\mu_\nu$, $\delta_a{}^\rho$ | Kronecker symbol | Section 2.1 |
| $\eta_{\mu\nu}$, $\eta^{\mu\nu}$, $\eta_{ab}$ | Minkowski metric $\mathrm{diag}(1,-1,-1,-1)$ | Section 2.1 |
| $\epsilon_{\mu\nu\rho\sigma}$ | Levi-Civita symbol, $\epsilon_{0123}=+1$ | Section 2.1 |
| $\mathrm{sgn}(j,k,l)$ | three-dimensional Levi-Civita symbol | Section 2.1 |
| $1_n$, $n$ | unit matrix of size $n$ | Section 2.1 |
| $\mathrm{tr}$, $\det$ | trace, determinant | Section 2.1 |
| $\mathrm{diag}(\dots)$ | a diagonal or block-diagonal matrix with the entries or blocks listed | Section 2.1 |
| $X^{\mathsf T}$, $X^\dagger$ | transpose, Hermitian conjugate of a matrix | Section 2.1 |
| $\mathrm{adj}\,X$ | adjugate of a $2\times2$ matrix | Section 2.1 |
| $X$, $Y$; $X_{11},\dots,X_{22}$ | general $2\times2$ matrices; the entries of $X$ | Section 2.1 |
| $z$ | a complex number, in the proof that $\mathbf g\mapsto\mathsf L_{\rm LL}(\mathbf g)$ is two-to-one | Section 2.1 |
| $t$ | a real parameter of a family of unit bi-quaternions | Section 3.2 |
| $Q_{\mu\nu}$, $Q^\star_{\mu\nu}$ | an antisymmetric tensor and its dual (1·6) | Section 3.1 |
| $\star$ | the dual, applied to a pair of antisymmetric indices | Section 3.1 |
| $A_{\mu\rho\sigma}$ (no label) | any tensor antisymmetric in its last two indices, in the identity (2·30) | Section 4.4 |
| $O(\cdot)$ | terms of the order shown | Section 3.2 |
| $\partial_\mu$, $\Box=\partial^\mu\partial_\mu$ | partial derivative, wave operator | Section 4.4 |
| $\ln$, $\lim$, $\sum$ | natural logarithm, limit, sum | Section 5.4 |
| $\pi$ | the number pi | Section 2.2 |

## Bi-quaternions, M31 and the groups

| symbol | meaning | introduced in |
|:--|:--|:--|
| $\mathbb H_{\mathbb C}$ | the bi-quaternions | Section 2.1 |
| $\mathbf e_0,\dots,\mathbf e_3$ | the units of the bi-quaternions | Section 2.1 |
| $\mathbf e_4$ | the new unit of the bi-octonions | Section 7.1 |
| $\xi_p$ | the complex coefficients of a bi-quaternion | Section 2.1 |
| $\mathbf a,\mathbf b,\mathbf c,\mathbf d$ | bi-quaternions | Section 2.1 |
| $\bar{\mathbf b}$, $\mathbf b^*$, $\mathbf b^\dagger$ | conjugate, complex conjugate, Hermitian conjugate of a bi-quaternion | Section 2.1 |
| $N_{\rm LL}(\mathbf b)$, $N_{\rm LL}(\mathbf b,\mathbf c)$ | complex norm of a bi-quaternion or a bi-octonion, and its polarization | Section 2.1 |
| $N(X,Y)$ | polarized determinant of two $2\times2$ matrices | Section 2.1 |
| $M_{\rm LL}(\mathbf b)$ | the $2\times2$ matrix of a bi-quaternion, $\xi_0\sigma_0-i\xi_j\sigma_j$ | Section 2.1 |
| $\mathbf g$, $\mathbf h$ | unit bi-quaternions; $\mathbf g(x)$, $\mathbf h(x)$ fields of them | Section 2.1 |
| $\mathbf k$ | a unit bi-quaternion; in Theorem 7.3 the one by which a Lorentz rotation of the reference vectors turns the identification | Section 7.5 |
| $\mathbf g_0$ | a constant unit bi-quaternion, the Lorentz transformation of Lord's Section 4 | Section 5 |
| $\mathbf h'$ | a second field of unit bi-quaternions, a further change of representation | Section 7.4 |
| $\mathbf k'$ | the unit bi-quaternion that relates two identifications | Section 7.5 |
| $\tilde{\mathbf g}$ | complex conjugate of a unit bi-quaternion, $\tilde{\mathbf g}=\mathbf g^*$ | Section 2.1 |
| $M_{\mathbf g}$, $M_{\tilde{\mathbf g}}$ | short forms of $M_{\rm LL}(\mathbf g)$, $M_{\rm LL}(\tilde{\mathbf g})$ | Section 2.1 |
| $\mathbf u$, $\mathbf u_a(x)$ | a pure bi-quaternion; a field of them for each frame index | Section 3.2 |
| $\mathbf x$, $x^\mu$ | a point of M31 and its coordinates; the coordinates of a point of space-time | Section 2.1 |
| $\mathsf L_{\rm LL}(\mathbf g)$ | the real $4\times4$ Lorentz matrix of $\mathbf g$ | Section 2.1 |
| $\mathsf L$, $\mathsf L^a{}_b$ | short form of the Lorentz matrix $\mathsf L_{\rm LL}(\mathbf g)$ of the transformation at hand ($\mathbf g=\mathbf g_0$ from Section 5 on), and its entries, the row being the upper index | Section 3.2 |
| $\mathsf L^a{}_b(x)$ | a Lorentz matrix that depends on the point, in Lord's closing remarks | Section 6.7 |
| $\mathrm{SO}_0(3,1)$ | the proper orthochronous Lorentz group | Section 2.1 |
| $\mathrm{SL}(2,\mathbb C)$, $\mathrm{SL}(4,\mathbb C)$, $\mathrm{SL}(4,\mathbb R)$ | groups of complex or real matrices of determinant 1 | Section 2.1 |
| $\mathbf f_\mu$, $\mathbf f_a$ | a frame of M31; the canonical frame $\mathbf f_0=\mathbf e_0$, $\mathbf f_j=i\mathbf e_j$ | Section 2.1 |
| $\bar{\mathbf f}_\mu$ | the conjugates of the points of a frame, the partners | Section 7.4 |
| $\mathbf f_a(x)$, $\mathbf f_a(P)$ | the turned frame $\tilde{\mathbf h}\mathbf f_a\tilde{\mathbf h}^\dagger$ at a point | Section 7.4 |
| $\mathbf v$ | a unit real quaternion, a rotation of isospin | Section 7.1 |
| $\varphi^{\rm LL}_{\mathbf g,\mathbf v}$ | the map of the super-loop that keeps the product | Section 7.1 |
| $\psi'(\mathbf b)$ | the Weyl isodoublet $\mathsf E_{\rm LL}^{-1}M_{\rm LL}(\mathbf b)^{\mathsf T}$ of a spinor charge | Section 7.1 |
| $\Phi$ | the isomorphism $\mathbf h\mapsto M_{\rm LL}(\tilde{\mathbf h})$ | Section 7.3 |
| $\Omega(\mathbf u)$ | $\mathrm{diag}(M_{\rm LL}(\tilde{\mathbf u}),M_{\rm LL}(\mathbf u))$ for a pure $\mathbf u$ | Section 7.4 |
| $P$ | a point of the curved space-time | Section 7.5 |
| $V$, $U$; $V^\mu$, $V^a$ | tangent vectors at $P$; the coordinate and frame components of $V$ | Section 7.5 |
| $\iota_P$ | the identification of the tangent space at $P$ with M31 | Section 7.5 |
| $\mathrm{cg}$, $\mathrm{ncg}$ | the compact factor (internal phases) and the Poincare group of the project's group | Section 7.1 |
| $\mathrm T_4$ | the group of the translations of M31 | Section 7.1 |
| $\mathrm{XXX}$ | the normal subgroup $\mathrm{cg}\times\mathrm T_4$ | Section 7.1 |
| $\mathrm U(1)^4$ | the torus of the internal phases | Section 7.1 |
| $\mathrm U(1)_\zeta$ | the factor of cg that is a gauge group | Section 7.6 |
| $\alpha_{\rm L}$, $\alpha_{\rm R}$ | the phases of a left-handed and of a right-handed part | Section 7.6 |
| $\Delta^\mu$ | the constant components of a translation | Section 7.6 |

## Matrices and spinors

| symbol | meaning | introduced in |
|:--|:--|:--|
| $\sigma_\mu$, $\sigma^\mu$ | Pauli matrices, with $\sigma_0=1_2$; $\sigma^\mu=\sigma_\mu$ as matrices | Section 2.1 |
| $\boldsymbol\sigma$ | the triple $(\sigma_1,\sigma_2,\sigma_3)$, in Lord's (1·1) | Section 3.1 |
| $\bar\sigma^\mu$ | the partners $(\sigma_0,-\sigma_1,-\sigma_2,-\sigma_3)$ | Section 2.1 |
| $\sigma^{\mu\nu}$ | $\tfrac12(\sigma^\mu\bar\sigma^\nu-\sigma^\nu\bar\sigma^\mu)$ | Section 3.1 |
| $\bar\sigma^{\mu\nu}$ | $\tfrac12(\bar\sigma^\mu\sigma^\nu-\bar\sigma^\nu\sigma^\mu)$ | Section 7.4 |
| $\mathsf E_{\rm LL}$ | $i\sigma_2$, Lord's $2\times2$ matrix $\epsilon$ | Section 2.1 |
| $\gamma^\mu_{\rm LL}$ | Dirac matrices of the chiral basis, Lord's $\gamma^\mu$ | Section 2.1 |
| $\gamma^{\mu\nu}$, $\gamma_{\mu\nu}$ | the generators $\tfrac12(\gamma^\mu_{\rm LL}\gamma^\nu_{\rm LL}-\gamma^\nu_{\rm LL}\gamma^\mu_{\rm LL})$, indices moved with $\eta$ | Section 2.1 |
| $\gamma^\star_{\mu\nu}$ | the dual of $\gamma_{\mu\nu}$ | Section 3.3 |
| $\gamma^{\rm ch}_{\rm LL}$ | chirality matrix of the project, $\mathrm{diag}(-1,-1,1,1)$ | Section 2.1 |
| $\gamma^5$ | Lord's chirality matrix, $-\gamma^{\rm ch}_{\rm LL}=\mathrm{diag}(1_2,-1_2)$ | Section 3.3 |
| $C_{\rm LL}$, $C$ | the charge-conjugation matrix $i\gamma^2_{\rm LL}\gamma^0_{\rm LL}=\mathrm{diag}(\mathsf E_{\rm LL},-\mathsf E_{\rm LL})$; $C$ is Lord's name for it | Section 2.1 |
| $\mathsf S_{\rm LL}(\mathbf g)$ | the spinor matrix $\mathrm{diag}(M_{\tilde{\mathbf g}},M_{\mathbf g})$ | Section 2.1 |
| $\mathsf S^{\rm Lo}$ | a constant $4\times4$ change of representation in $\mathrm{SL}(4,\mathbb C)$ | Section 3.5 |
| $S$, $S(x)$ | Lord's $2\times2$ change of representation, $M_{\tilde{\mathbf h}}$; at each point, $M_{\tilde{\mathbf h}(x)}$ | Section 3.5 |
| $\mathsf S(x)$, $\mathsf S$ | the local change of representation $\mathsf S_{\rm LL}(\mathbf h(x))$ | Section 2.2 |
| $\mathsf S_{\mathbf g}(x)$ | the $4\times4$ Lorentz transformation of Lord's Section 4, $\mathsf S_{\rm LL}(\mathbf g(x))$ | Section 5 |
| $L$, $L(x)$, $L_0$ | Lord's $2\times2$ Lorentz transformation of spinors, $M_{\tilde{\mathbf g}}$; at each point; the constant $M_{\tilde{\mathbf g}_0}$ | Section 3.2 |
| $\Lambda_\mu{}^\nu$, $\Lambda^a{}_b$ | Lord's Lorentz matrix; $\Lambda_\nu{}^\mu=[\mathsf L_{\rm LL}(\mathbf g)]_{\mu\nu}$ | Section 3.2 |
| $\theta_{\mu\nu}$, $\theta_{bc}$ | real antisymmetric parameters of an infinitesimal Lorentz transformation, Lord's $\lambda_{\mu\nu}$ | Section 3.2 |
| $\phi$, $\chi$ | Lord's upper (left-handed) and lower (right-handed) two-component spinors | Section 3.2 |
| $\psi$ | a Dirac spinor | Section 3.3 |
| $\psi^{\rm BW}$, $\psi^{\rm BW}_{A_1\dots A_{2s}}$ | a Bargmann-Wigner spinor of rank $2s$; for spin 1 the $4\times4$ matrix of its entries | Section 3.4 |
| $K_c$ | the abbreviation $(d_c\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}$ | Section 5.5 |
| $c_{\rm tr}$ | the coefficient of the trace term of (4·20) | Section 5.5 |

## The fields of Lord's Sections 2 and 3

| symbol | meaning | introduced in |
|:--|:--|:--|
| $m$, $s$ | mass and spin of a Bargmann-Wigner field | Section 3.4 |
| $\psi_{\mu\nu}$, $\psi^{\mu\nu}$ | the complex self-dual tensor of a massless spin-1 field | Section 4.1 |
| $\psi_{\mu\nu\rho\sigma}$ | the complex tensor of a massless spin-2 field | Section 4.2 |
| $f^{\rm em}_{\mu\nu}$, $A^{\rm em}_\mu$ | electromagnetic field and potential | Section 4.1 |
| $e_{\rm em}$, $j^{\rm em}_\nu$ | electric charge and current | Section 4.1 |
| $A^{\rm BW}_{\mu\nu\rho\sigma}$ | the real spin-2 tensor | Section 4.3 |
| $A^{{\rm BW}\star}$, $A^{{\rm BW}\star\star}$ | its duals on the first pair and on both pairs of indices | Section 4.3 |
| $A^{\rm BW}_{\rho\sigma\tau}$ | the primary potential of the spin-2 field | Section 4.4 |
| $A^{\rm BW}_{\mu\nu}$ | the secondary potential, symmetric | Section 4.4 |
| $B^{\rm BW}_{\mu\nu\rho}$ | the symmetric potential, symmetric in its first two indices | Section 4.4 |
| $\varepsilon_{\rm w}$ | a small number in the comparison with a weak gravitational field | Section 4.4 |
| $B^{\rm BW}_{\mu\nu\rho\sigma}$, $B^{\rm BW}_{\mu\nu}$, $B^{\rm BW}$ | the spin-2 tensor with a source, (3·10) and (5·21), and its traces | Section 4.5 |
| $j^{\rm BW}_{\nu\rho\sigma}$, $j^{\rm BW}_{\mu\nu}$, $j^{\rm BW}$ | the currents of the spin-2 field and the trace of the second | Section 4.5 |
| $g_{\rm gr}$ | Lord's universal coupling ($f$ in his Section 3, $g$ in his Section 4) | Section 2.2 |

## The objects of Lord's Sections 4 and 5

| symbol | meaning | introduced in |
|:--|:--|:--|
| $\sigma^a(x)$, $\bar\sigma^a(x)$ | the point-dependent Pauli matrices and their partners | Section 5.1 |
| $\sigma^{ab}(x)$ | $\tfrac12(\sigma^a(x)\bar\sigma^b(x)-\sigma^b(x)\bar\sigma^a(x))$ | Section 5.3 |
| $\gamma^a(x)$ | the point-dependent Dirac matrices | Section 5.1 |
| $\gamma^{ab}(x)$, $\gamma_{bc}(x)$ | $\tfrac12(\gamma^a(x)\gamma^b(x)-\gamma^b(x)\gamma^a(x))$, indices moved with $\eta$ | Section 2.2 |
| $\gamma^\mu(x)$ | $E_a{}^\mu\gamma^a(x)$ | Section 5.9 |
| $d_a$, $d_\mu$ | Lord's derivations, and their combinations $E^a{}_\mu d_a$ | Section 5.2 |
| $H$, $H_a{}^\mu$ | the matrix of the coefficients of the derivations, $d_a=H_a{}^\mu\partial_\mu$; in Section 5.8 it has the entries $E_a{}^\mu$ | Section 2.3 |
| $\Upsilon_{ab}{}^c$ | the coefficients of $[d_a,d_b]=\Upsilon_{ab}{}^cd_c$ | Section 5.2 |
| $\tilde\Upsilon_{\mu\nu}{}^\rho$ | the coefficients of $[d_\mu,d_\nu]=\tilde\Upsilon_{\mu\nu}{}^\rho d_\rho$ | Section 5.8 |
| $\Omega^{\rm sp}_a$, $\Omega^{\rm sp}_\mu$ | the spinor connection, Lord's auxiliary fields $\Gamma_a$; $\Omega^{\rm sp}_\mu=E^a{}_\mu\Omega^{\rm sp}_a$ | Section 5.4 |
| $\omega_{abc}$, $\omega_{\mu\nu\rho}$ | the components of the spinor connection, $\omega_{abc}=2a_{abc}$ in Lord's normalization | Section 5.4 |
| $\Xi_{ba}{}^e$ | the frame connection, Lord's $C_{ba}{}^e$ | Section 5.5 |
| $D_a$, $D_\mu$ | the covariant derivative; $D_\mu=E^a{}_\mu D_a$; in Section 3.6 the derivative of electromagnetism | Section 5.4 |
| $E_a{}^\mu$, $E_b$ | the reference vectors (the vierbein), Lord's $h_a{}^\mu$; $E_b$ is the tangent vector with components $E_b{}^\mu$ | Section 5.8 |
| $E^a{}_\mu$, $\det E$ | the inverse matrix, and its determinant | Section 5.8 |
| $g_{\mu\nu}$, $g^{\mu\nu}$ | the metric of the curved space-time and its inverse | Section 5.8 |
| $v^\rho$, $v_\rho$, $v^a$, $v_a$ | the components of a vector or a covector | Section 2.2 |
| $\Gamma^\rho{}_{\mu\nu}$, $\Gamma_{\tau\mu\nu}$ | the affine connection, $\nu$ the direction of the derivative; its lowered form | Section 5.8 |
| $\{{}^{\,\rho}_{\mu\nu}\}$ | the Christoffel symbol | Section 5.8 |
| $\mathsf G^\mu{}_\nu$ | a linear change of the reference vectors, (4·40) | Section 5.8 |
| $y^\mu$ | new coordinates | Section 5.8 |
| $\mathbb T_{\mu\nu}{}^\rho$, $\mathbb T_{\mu\nu\tau}$ | the torsion and its lowered form | Section 5.8 |
| $R^{\rm Lo}_{\mu\nu\rho}{}^\sigma$, $R^{\rm Lo}_{\mu\nu\rho\sigma}$ | Lord's Riemann tensor | Section 5.9 |
| $R^{\rm Lo}_{\mu\nu}$, $R^{\rm Lo}$ | Lord's Ricci tensor and scalar | Section 6.4 |
| $F_{\mu\nu}$, $F_{\mu\nu\alpha\beta}$ | the curvature of the spinor connection and its components, $F_{\mu\nu}=F_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}(x)$ | Section 5.9 |
| $a^{\rm BW}{}_a{}^\rho$, $a^{\rm BW}_{\mu\sigma}$ | the change of the reference vectors in the limit of a weak coupling | Section 6.2 |
| $c^{\rm BW}_{\mu\rho}$ | the skew part of $a^{\rm BW}_{\mu\rho}$ | Section 6.3 |
| $R^\rho{}_{\sigma\mu\nu}$, $R_{\mu\nu\rho\sigma}$, $R_{\mu\nu}$, $R$ | Riemann tensor, Ricci tensor and scalar of Landau and Lifshitz | Section 6.5 |
| $\kappa_{\rm E}$, $G_{\rm N}$ | Einstein's coupling $8\pi G_{\rm N}$ and Newton's constant | Section 6.5 |
| $T_{\mu\nu}$, $T$ | the energy-momentum tensor of the matter fields and its trace | Section 6.5 |
| $W_{\mu\nu\rho\sigma}$ | the Weyl tensor, Lord's $C_{\mu\nu\rho\sigma}$ | Section 6.6 |
| $\mathcal X_{\rho\sigma}$ | a product of the curvature with the Weyl tensor, in the proof of (5·30) | Section 6.6 |
| $a_{\sigma\tau}$, $a_\nu$ | local gauge functions of the spin-2 potentials, unrelated to Lord's $a_{abc}$ and to $a^{\rm BW}$ | Sections 4.4, 4.5 |
| $c_{ab}{}^e$ | local expansion coefficients of a product of Pauli matrices | Section 5.5 |
| $M$, $M_a{}^f$ | local matrices in the derivations of Sections 5.5 and 6.1 (not the matrix $M(\mathbf b)$ of a bi-quaternion) | Sections 5.5, 6.1 |
| $\xi^\mu$ | the shift of the coordinates in Section 6.2 (not the coefficients $\xi_p$ of a bi-quaternion) | Section 6.2 |
