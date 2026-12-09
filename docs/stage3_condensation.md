---
title: "Condensation of the dark spinor: CJT, Hubbard-Stratonovich and Kohn-Sham"
subtitle: "Stage 3 of PROJECT axion_composite, revision 11: the superfluid of one dark spinor field, its ground state, excitations, gap, effective Lagrangians and field equations"
date: "2026-12-09"
---

# 1. What this document does, and how to read it

The dark sector of this project has one quantized four-component fermion field, the **dark spinor** $\mho$, and one
abelian gauge field of its own, the **zeugon** $\mathcal Z_\mu$ (Stage 2, revision 9). The dark spinor carries no charge of
the Standard Model and couples to it only through gravity [A:AS-NOSM]. This document answers the questions of items 4
and 5 of the task.

1. **Does the dark spinor condense into a superfluid of spin-zero pairs?** We compute the answer with the three methods
   the task names: the effective action of Cornwall, Jackiw and Tomboulis (CJT), the Hubbard-Stratonovich auxiliary field
   (HS) and a Kohn-Sham construction (KS). For each we give the ground state, the first excited states and the gap.
2. **Which pairs condense?** The Cooper pairs $D_{\rm L}$ and $D_{\rm R}$; the particle-antiparticle pair $\Phi$ does not
   [C:OF-J5] [C:OF-SF].
3. **What are the effective Lagrangians** $\mathcal L^{\rm CJT}$, $\mathcal L^{\rm HS}$, $\mathcal L^{\rm KS}$, their kinetic and
   potential parts, the expansion about the vacuum, the masses of the bosons and the surviving symmetry group?
4. **For which couplings do all three methods admit the superfluid?** The task asks that the potential be changed step by
   step until they do (a *recursion*); Section 8 gives the steps and the window of couplings that results.

**Revision 11 and why it was made.** [Def] Revisions 1 to 10 described a model with two dark spinor fields. That second
field was never part of the task and was withdrawn on 2026-12-09; the model now has one field (Stage 2, revision 8). On
the same day the full momentum-dependent gap equations showed that one field and one abelian zeugon cannot have both an
axion and a zeugon that attracts the pairs [C:OF-CJT] [C:OF-J5], and the author chose the contact term $G_V\,J\!\cdot\!J$,
which gives the axion (Stage 2, revision 9). This revision computes the superfluid of that model. Nothing of revisions 1
to 10 is used.

The reader is assumed to know the Dirac equation, Feynman diagrams at one loop and the idea of spontaneous symmetry
breaking, at the level of a first course in quantum field theory. Every other notion is defined where it is first used
and again in Appendix A; every symbol is listed in Appendix B.

**How the statements are checked.** [Def] Every statement of physics carries a tag. A tag C:ID means the statement was
computed by programs of the project; ID names the claim in the ledger ledger/claims.csv, which records its checks, their
languages and programs, and every such check passes. A tag A:ID marks an assumption, R:ID a cited result and Def a
definition, a convention or a step of reasoning shown in the text. The claims of this revision are checked in Python
(code/python/onefield_superfluid.py, onefield_window.py, onefield_cjt.py, onefield_j5.py) and in the Wolfram Language
(the files of the same names in code/wolfram), with the same checks in both: SF01 to SF11, OC01 to OC04 and OJ01 to OJ04.

# 2. The setting

**The model.** [Def] In Minkowski space with metric $\eta=\mathrm{diag}(1,-1,-1,-1)$ and natural units ($\hbar=c=1$),
$$\mathcal L=\bar\mho\,i\gamma^\mu D_\mu\mho-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}+G_V\,J_\mu J^\mu
+G_6\big(D_{\rm L}(D_{\rm R}^\dagger)^2+\text{h.c.}\big),\qquad D_\mu=\partial_\mu+ig_\zeta\mathcal Q\mathcal Z_\mu .$$
[Def] Here:

- $\gamma^\mu$ are the Dirac matrices in the chiral basis, $\gamma^\mu=\begin{pmatrix}0&\sigma^\mu\\\bar\sigma^\mu&0\end{pmatrix}$
  with $\sigma^\mu=(1_2,\sigma_1,\sigma_2,\sigma_3)$ and $\bar\sigma^\mu=(1_2,-\sigma_1,-\sigma_2,-\sigma_3)$, $\sigma_i$ the Pauli
  matrices. Example: $\gamma^0=\begin{pmatrix}0&1_2\\1_2&0\end{pmatrix}$.
- $\gamma^{\rm ch}=i\gamma^0\gamma^1\gamma^2\gamma^3=\mathrm{diag}(-1,-1,1,1)$ is the chirality matrix (often called
  $\gamma_5$). The upper two components of $\mho$ form its left-handed part $\mho_{\rm L}$ ($\gamma^{\rm ch}=-1$), the lower
  two its right-handed part $\mho_{\rm R}$. Example: $\mho=(a,b,c,d)^{\mathsf T}$ has $\mho_{\rm L}=(a,b)$, $\mho_{\rm R}=(c,d)$.
- $\mathcal Q=\mathrm{diag}(q_{\rm L}1_2,q_{\rm R}1_2)$ with $q_{\rm L}=2$, $q_{\rm R}=1$ is the zeugon charge, $g_\zeta$ the
  zeugon coupling and $\mathcal Z_{\mu\nu}=\partial_\mu\mathcal Z_\nu-\partial_\nu\mathcal Z_\mu$.
- $J^\mu=\bar\mho\gamma^\mu\mho$, $\bar\mho=\mho^\dagger\gamma^0$, is the vector current; $J^0=\mho^\dagger\mho$ is the number
  density.
- $D_{\rm L}=\mho_{\rm L}^{\mathsf T}\mathsf E\mho_{\rm L}$, $D_{\rm R}=\mho_{\rm R}^{\mathsf T}\mathsf E\mho_{\rm R}$ and
  $\Phi=\mho_{\rm R}^\dagger\mho_{\rm L}$ are the three Lorentz-scalar pair fields, with
  $\mathsf E=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$. Example: $D_{\rm L}=\mho_1\mho_2-\mho_2\mho_1=2\mho_1\mho_2$, which is not
  identically 0 because the components anticommute.

[Def] The dark spinor has no mass term: every mass term carries zeugon charge and is excluded by the gauge symmetry
(Stage 2). The sign $G_V>0$ [A:AF-ATTR] and the real $G_6$ [A:AF-CP] are assumptions; the whole potential is assumption
AF-VDS [A:AF-VDS].

**The contact term in the pair channels.** [C:OF-J5] The Fierz rearrangement of the contact term, computed exactly in
the algebra of the anticommuting components, is
$$J_\mu J^\mu=2D_{\rm L}^\dagger D_{\rm L}+2D_{\rm R}^\dagger D_{\rm R}-4\,\Phi^\dagger\Phi$$
[C:OF-J5] up to terms with two fields. In $\mathcal L$ a positive coefficient attracts: the contact term attracts each
Cooper pair with strength $G_D=2G_V$ and repels $\Phi$ [C:OF-J5].

**The zeugon in the pair channels.** [C:OF-EXCH] One zeugon exchanged between the two members of a pair multiplies the
interaction by a factor: $+q_{\rm L}q_{\rm R}=2$ for $\Phi$ (attractive), $-q_{\rm L}^2=-4$ for $D_{\rm L}$ and
$-q_{\rm R}^2=-1$ for $D_{\rm R}$ (repulsive) [C:OF-EXCH]. The zeugon therefore works against the Cooper pairs, four times
more strongly against $D_{\rm L}$ than against $D_{\rm R}$.

**Units and dimensionless couplings.** [Def] All momenta are Euclidean (after $k^0=ik_4$) and bounded by a sharp cutoff,
$k^2\le\Lambda_{\rm UV}^2$; the cutoff is the unit of every number in this document, $\Lambda_{\rm UV}=1$. The couplings are
$$\kappa=\frac{G_D\Lambda_{\rm UV}^2}{4\pi^2}=\frac{G_V\Lambda_{\rm UV}^2}{2\pi^2},\qquad
\lambda=\frac{2\alpha_\zeta}{\pi},\qquad \alpha_\zeta=\frac{g_\zeta^2}{4\pi},\qquad g6=G_6\Lambda_{\rm UV}^5 .$$
[Def] With this $\kappa$ the contact term alone condenses a Cooper pair exactly when $\kappa>1$ (Section 4), and with this
$\lambda$ the one-zeugon kernel of the $\Phi$ channel in the Feynman gauge is $\lambda\bar D$ (below). The kernels of the
channels are
$$K_\Phi=-\kappa+\lambda_g\bar D,\qquad K_{\rm L}=\kappa-2\lambda_g\bar D,\qquad K_{\rm R}=\kappa-\tfrac12\lambda_g\bar D,$$
[Def] with $\lambda_g=\lambda$ in the Feynman gauge and $\lambda_g=\tfrac34\lambda$ in the Landau gauge. The factor
$\tfrac34$: in the gap equation of a Lorentz-scalar self-energy the zeugon propagator enters as
$\gamma_\mu\gamma_\nu D_{\mu\nu}$, which is $4/(\ell^2+M_\zeta^2)$ in the Feynman gauge and $3/(\ell^2+M_\zeta^2)$ in the
Landau gauge, $\ell$ the momentum transfer [Def].

**The zeugon propagator averaged over angles.** [Def] With $\omega=p^2+k^2+M_\zeta^2$,
$$\bar D(p,k;M_\zeta^2)=\frac{2}{\omega+\sqrt{\omega^2-4p^2k^2}},$$
[Def] the average of $1/((p-k)^2+M_\zeta^2)$ over the angle between the Euclidean four-vectors $p$ and $k$. Example: for
$M_\zeta=0$, $\bar D=1/\max(p^2,k^2)$.

**Loop integrals.** [Def] With $\Lambda_{\rm UV}=1$ and a squared mass $m^2\ge0$,
$$\begin{gathered}\tilde I(m^2)=1-m^2\ln(1+m^{-2}),\qquad \tilde I_2(m^2)=\ln(1+m^{-2})-\frac1{1+m^2},\\
\mathrm{Loop}(m^2)=\frac{\ln(1+m^2)+m^2-m^4\ln(1+m^{-2})}{8\pi^2}.\end{gathered}$$
[Def] $\tilde I=16\pi^2\int d^4k/(2\pi)^4\,(k^2+m^2)^{-1}$, $\tilde I_2=16\pi^2\int d^4k/(2\pi)^4\,(k^2+m^2)^{-2}$ and
$\mathrm{Loop}=4\int d^4k/(2\pi)^4\ln(1+m^2/k^2)$, the energy one Dirac fermion gains when it gets the mass $m$. Example:
$\tilde I(0)=1$. One Majorana fermion, which has half the states of a Dirac fermion, gains $\tfrac12\mathrm{Loop}$.

**The gaps are Majorana masses.** [Def] With $\langle\Phi\rangle=0$ the two Weyl fields $\mho_{\rm L}$ and $(\mho_{\rm R})^c$
(the conjugate of $\mho_{\rm R}$, which is left-handed and has zeugon charge $-1$) do not mix. The condensates
$\langle D_{\rm L}\rangle$, $\langle D_{\rm R}\rangle$ give each of them a Majorana mass, a mass term that joins a Weyl field
with itself. We write $\Delta_{\rm L}$, $\Delta_{\rm R}$ for these masses (constant gaps) and $\Sigma_{\rm L}(k)$,
$\Sigma_{\rm R}(k)$ when they depend on momentum.

**The truncation.** [A:AS-LADDER] All three methods are solved in the ladder (rainbow) truncation: the self-energy is the
one-loop diagram with the full (paired) propagator and the bare interaction, the factor of $\gamma^\mu k_\mu$ in the inverse
propagator is set to one, and the cutoff is sharp. Every conclusion about the existence and the stability of the
superfluid is drawn only when it holds in both gauges [A:AS-LADDER]. The corrections beyond the ladder are NOT COMPUTED.

# 3. Method 1: the CJT effective action

**The idea.** [R:LIT-CJT] Cornwall, Jackiw and Tomboulis (Physical Review D 10, 2428 (1974)) write the effective action as
a functional of the full propagator of the fermion. Its stationary points are the solutions of the Schwinger-Dyson
equation for the propagator; its value there is the energy density of the vacuum [R:LIT-CJT].

**The functional for the one field.** [Def] For a Lorentz-scalar self-energy of the two Weyl fields the propagator is
fixed by the real symmetric matrix
$$\mathcal M(k)=\begin{pmatrix}\Sigma_{\rm L}(k)&M(k)\\M(k)&\Sigma_{\rm R}(k)\end{pmatrix},\qquad s(k)=\mathcal M(k)\big(k^2+\mathcal M(k)^2\big)^{-1},$$
[Def] where $M(k)$ is the Dirac (that is, $\Phi$) self-energy. In the ladder, the CJT potential measured from the normal
vacuum is
$$\begin{aligned}16\pi^2V_{\rm CJT}&=\int_0^1dk^2\,k^2\Big[-2\,\mathrm{tr}\ln\Big(1+\frac{\mathcal M^2}{k^2}\Big)+4\,\mathrm{tr}(\mathcal Ms)\Big]\\
&\quad-2\sum_{X}c_X\int_0^1dp^2\,p^2\,s_X(p)\int_0^1dk^2\,k^2K_X(p,k)\,s_X(k),\end{aligned}$$
[Def] with $X={\rm L},{\rm R},\Phi$, $s_{\rm L}=s_{11}$, $s_{\rm R}=s_{22}$, $s_\Phi=s_{12}$, $c_{\rm L}=c_{\rm R}=1$, $c_\Phi=2$, and the
kernels $K_X(p,k)$ of Section 2. It is stationary exactly when
$$\Sigma_X(p)=\int_0^1dk^2\,k^2K_X(p,k)\,s_X(k),\qquad X={\rm L},{\rm R},\Phi,$$
[Def] the gap equations ($\Sigma_\Phi\equiv M$). The programs solve them on 64 Gauss-Legendre points in $\ln k^2$ between
$10^{-6}$ and $1$, by damped iteration from seven starting points, and keep the solution of lowest $V_{\rm CJT}$
[C:OF-CJT] [C:OF-SF].

**Critical lines.** [C:OF-SF] For one Cooper channel alone, with the massless zeugon, a gap bifurcates from zero at
$$\kappa_{c,{\rm L}}=\tfrac14\big(1+\sqrt{1+8\lambda_g}\big)^2,\qquad \kappa_{c,{\rm R}}=\tfrac14\big(1+\sqrt{1+2\lambda_g}\big)^2 .$$
[C:OF-SF] This is the critical line $\tfrac14(1+\sqrt{1-4c})^2$ of a contact term with the ladder kernel $c\bar D$ [Def],
evaluated at the repulsive kernels $c=-2\lambda_g$ and $c=-\lambda_g/2$; the programs confirm it at $\lambda=0.05$ and $0.1$ in
both channels, with a gap present at $\kappa_c+0.02$ and absent at $\kappa_c-0.02$ [C:OF-SF]. Example: at $\lambda=0.05$ in
the Feynman gauge $\kappa_{c,{\rm L}}=1.1916$ and $\kappa_{c,{\rm R}}=1.0494$ [C:OF-SF]. The zeugon raises the critical coupling
above the value $1$ of the contact term alone.

# 4. Method 2: the Hubbard-Stratonovich auxiliary field

**The identity.** [Def] For $G>0$ and a pair operator $D$,
$$\int\mathcal D\phi\,\mathcal D\phi^*\exp\Big\{i\!\int\!d^4x\Big[-\frac{\lvert\phi\rvert^2}{G}+\phi^*D+D^\dagger\phi\Big]\Big\}
=\mathcal N\exp\Big\{i\!\int\!d^4x\;G\,D^\dagger D\Big\},$$
[Def] with a constant $\mathcal N$, by completing the square, $\phi\to\phi+GD$. The quartic term $G_DD_X^\dagger D_X$ is traded
for a term quadratic in the fermions, $\phi_X^*D_X+\text{h.c.}$, a Majorana mass for the Weyl field of channel $X$. The
repulsive $\Phi$ channel has no such auxiliary field: a repulsive term does not condense in mean field.

**The HS potential.** [Def] For constant gaps, after integrating out the fermions, the potential measured from the normal
vacuum is
$$V_{\rm HS}=\sum_{X={\rm L},{\rm R}}\tfrac12\Big[\frac{\Delta_X^2}{4\pi^2K_X}-\mathrm{Loop}(\Delta_X^2)\Big],$$
[Def] half the expression for a Dirac fermion, because each Weyl field with a Majorana mass is one Majorana fermion. Since
$d\,\mathrm{Loop}/dm^2=\tilde I/(4\pi^2)$, its minimum obeys the gap condition $K_X\tilde I(\Delta_X^2)=1$. For the contact term
alone, $K_X=\kappa$, and since $\tilde I\le1$ a solution exists exactly when $\kappa>1$ [Def].

**Including the zeugon.** [Def] The HS identity is exact only for a contact term. The zeugon is included by projecting its
exchange onto constant gaps:
$$\begin{gathered}K_X(\Delta,M_\zeta)=\kappa+f_X\lambda_g\langle\!\langle\bar D\rangle\!\rangle,\qquad f_{\rm L}=-2,\ f_{\rm R}=-\tfrac12,\\
\langle\!\langle\bar D\rangle\!\rangle=\frac{\int dp^2\int dk^2\,w(p)\bar D(p,k;M_\zeta^2)w(k)}{\big(\int dk^2\,w(k)\big)^2},\qquad w(k)=\frac{k^2}{k^2+\Delta^2},\end{gathered}$$
[Def] the average of $\bar D$ with the weight with which the gap equation integrates the kernel. As $\Delta\to0$ and
$M_\zeta\to0$ the average tends to $2$ [C:OF-SF]; the constant-gap critical lines are therefore
$\kappa_{c,{\rm L}}=1+4\lambda_g$ and $\kappa_{c,{\rm R}}=1+\lambda_g$, above the CJT lines [C:OF-SF] (figure in Section 8). The
average never exceeds $2$, because $\bar D$ decreases as $M_\zeta^2$ grows and $w$ increases with $k^2$ (the argument of the
earlier revisions, which does not depend on the model) [Def]. So $K_{\rm L},K_{\rm R}\le\kappa$ and the $\Phi$ coupling obeys
$K_\Phi\le-\kappa+2\lambda_g<0$ at every coupling used here [Def]: $\Phi$ does not condense in the constant-gap methods.

**Worked example (the gap condition).** [Def] At set C ($\kappa=1.3$, $\lambda=0.05$, defined in Section 8), Feynman gauge
and the self-consistent zeugon mass, the HS gap of channel R is $\Delta_{\rm R}=0.2829$ [C:OF-SF]. Check by hand:
$\tilde I(0.2829^2)=1-0.08002\ln(13.497)=0.7918$ [C:OF-SF], so the gap condition requires $K_{\rm R}=1/0.7918=1.263$
[C:OF-SF], that is $\langle\!\langle\bar D\rangle\!\rangle=(1.3-1.263)/0.025=1.48$, below the bound $2$ [C:OF-SF].

**The amplitude mode at frozen coupling.** [C:OF-SF] Holding $K_X$ at its value at the solution, the second derivative of
$V_{\rm HS}$ is $8\Delta_X^2\mathcal I_2$, $\mathcal I_2=\tilde I_2/(16\pi^2)$; with the kinetic coefficient of Section 6.3,
$Z_X=\mathcal I_2(\Delta_X^2)$, the mass of the modulus is $m_{\sigma X}=2\Delta_X$, exactly at the threshold for breaking a
pair [C:OF-SF].

![HS (solid) and KS (dashed) potentials of the two Cooper channels as functions of a constant gap, set C, Feynman gauge, at the self-consistent zeugon mass. Each has a minimum below the normal vacuum at a nonzero gap [C:OF-SF].](../figures/onefield/fig_potentials.pdf)

# 5. Method 3: Kohn-Sham

**The idea.** [Def] In the Kohn-Sham method of density-functional theory an interacting system is replaced by a reference
system of non-interacting particles in an effective potential, chosen so that the reference system minimizes the energy
functional of the interacting one. Here the reference system is two free Majorana fermions with constant masses
$\Delta_{\rm L}$, $\Delta_{\rm R}$ (the Kohn-Sham potentials), and the energy functional is the CJT potential of Section 3
evaluated on their propagators (the exact-exchange approximation).

**The KS potential.** [Def] Inserting $\Sigma_X(k)=\Delta_X$ and $M=0$ into $V_{\rm CJT}$, with the zeugon projected as in
Section 4,
$$V_{\rm KS}=\sum_{X={\rm L},{\rm R}}\tfrac12\Big[-\mathrm{Loop}(\Delta_X^2)+\frac{\Delta_X^2\tilde I(\Delta_X^2)}{2\pi^2}
-\frac{K_X\Delta_X^2\tilde I(\Delta_X^2)^2}{4\pi^2}\Big].$$
[Def] For a constant $K_X$ its derivative is proportional to $(1-K_X\tilde I)$, so it is stationary where HS is, with the
same value. A second stationary point lies where $\tilde I=2\Delta^2\tilde I_2$, at $\Delta_*=0.74187$, for every $K$; it is a
maximum for $K<K_*=1/\tilde I(\Delta_*^2)=2.326$ [C:OF-SF]. Every projected coupling used here is at most $1.273$ [C:OF-SF], so
this point does not compete. The two constant-gap methods differ only through the way the $\Delta$-dependence of $K_X$ enters
them.

**How KS is solved.** [Def] At a fixed zeugon mass $V_{\rm KS}$ is evaluated at 201 points equally spaced in $\ln\Delta$
between $10^{-7}$ and $1$; the lowest interior local minimum with $V_{\rm KS}<0$ is refined by a golden-section search. The
zeugon mass is then updated from the Higgs relation of Section 6.1 until it no longer changes.

# 6. Ground state, excitations, gap, effective Lagrangians and field equations

## 6.1 The ground state

[Def] The *ground state* of each method is its superfluid vacuum: for HS and KS the lowest minimum of the potential at
nonzero gaps; for CJT the solution of the gap equations at which the CJT potential is stationary and lowest. A method
*admits the superfluid* when both Cooper gaps are at least $10^{-4}$; both are needed, because the axion exists only when
both condensates form (Stage 2) [C:OF-COOPER].

**The decay constants.** [Def] A phase $\theta_X$ of condensate $X$ has the kinetic term $\tfrac12F_X^2(\partial\theta_X)^2$.
For a momentum-dependent Majorana mass, the formula of Pagels and Stokar [R:LIT-PAGELS] (H. Pagels and S. Stokar, Physical
Review D 20, 2947 (1979)), written for one Majorana fermion, which has half the states of the Dirac fermion of that paper,
is
$$F_X^2=\frac1{8\pi^2}\int_0^1dk^2\,k^2\,\frac{\Sigma_X^2-\tfrac{k^2}{2}\Sigma_X\,d\Sigma_X/dk^2}{(k^2+\Sigma_X^2)^2},$$
[Def] which for a constant gap is $F_X^2=\Delta_X^2\tilde I_2(\Delta_X^2)/(8\pi^2)$. The halving: a Dirac mass $m$ is, after a
rotation of the two Weyl fields, two Majorana masses $m$ and $-m$, and a rotation of the phase of the Dirac mass rotates
both; the Dirac $F^2$ is therefore the sum of two equal Majorana terms [Def].

**The zeugon mass.** [Def] The phases shift under a zeugon gauge rotation by $2q_{\rm L}\alpha=4\alpha$ and
$2q_{\rm R}\alpha=2\alpha$, so (Stage 2, Section 7.2)
$$M_\zeta^2=g_\zeta^2\big(16F_{\rm L}^2+4F_{\rm R}^2\big)=2\pi^2\lambda\big(16F_{\rm L}^2+4F_{\rm R}^2\big),$$
[Def] since $g_\zeta^2=4\pi\alpha_\zeta=2\pi^2\lambda$. The programs solve this condition together with the gap equations.

**Set C, all methods, both gauges.** [C:OF-SF] At $\kappa=1.3$, $\lambda=0.05$ every method admits the superfluid in both
gauges [C:OF-SF]:

| method, gauge | $\Delta_{\rm L}$ | $\Delta_{\rm R}$ | $M_\zeta$ | $F_{\rm L}$ | $F_{\rm R}$ | $V_{\rm min}$ |
|:--|:--|:--|:--|:--|:--|:--|
| CJT, Feynman | $0.1809$ | $0.2778$ | $0.1577$ | $0.03391$ | $0.04123$ | $-1.134\times10^{-4}$ |
| HS, Feynman | $0.1967$ | $0.2829$ | $0.1572$ | $0.03377$ | $0.04122$ | $-1.128\times10^{-4}$ |
| KS, Feynman | $0.2063$ | $0.2852$ | $0.1607$ | $0.03474$ | $0.04139$ | $-1.133\times10^{-4}$ |
| CJT, Landau | $0.2168$ | $0.2855$ | $0.1688$ | $0.03703$ | $0.04167$ | $-1.371\times10^{-4}$ |
| HS, Landau | $0.2298$ | $0.2892$ | $0.1686$ | $0.03697$ | $0.04167$ | $-1.368\times10^{-4}$ |
| KS, Landau | $0.2367$ | $0.2909$ | $0.1708$ | $0.03757$ | $0.04178$ | $-1.371\times10^{-4}$ |

[C:OF-SF] For CJT the gap columns give $\Sigma_X(0)$, the value at the smallest momentum node. All entries are in units of
$\Lambda_{\rm UV}$ and $V_{\rm min}$ in $\Lambda_{\rm UV}^4$ [C:OF-SF]. In every method and gauge $\Delta_{\rm L}<\Delta_{\rm R}$, because
the zeugon repels $D_{\rm L}$ four times more strongly [C:OF-SF]. The three methods agree to within 14 per cent in the gaps
and 3 per cent in $M_\zeta$, and the two gauges to within 20 per cent [C:OF-SF].

**Stability against $\Phi$.** [C:OF-SF] In the CJT method, at the self-consistent zeugon mass of set C, the gap equations
for all three channels were solved from seven starting points, including points with a large $\Phi$; the lowest
stationary point has $M=0$ in both gauges [C:OF-SF]. In the constant-gap methods $K_\Phi<0$ (Section 4) [Def]. The superfluid
vacuum is therefore stable against a Dirac mass within the ladder [C:OF-SF].

![The CJT gaps $\Sigma_{\rm L}(k)$ and $\Sigma_{\rm R}(k)$ of set C, Feynman gauge, at the self-consistent zeugon mass [C:OF-SF].](../figures/onefield/fig_cjt_gaps.pdf)

## 6.2 The excitations and the gap

[Def] The *gap* is the least energy needed to create one fermionic excitation at rest; the *first excited states* are the
lightest states above the ground state in each sector. There are five kinds of excitation.

1. **The fermionic quasi-particles.** They are two Majorana fermions, of masses $\Delta_{\rm L}$ and $\Delta_{\rm R}$ for constant
   gaps [Def]. The gap of the superfluid is the smaller, $\Delta_{\rm L}$ [C:OF-SF]. For CJT the tables quote $\Sigma_X(0)$; the pole
   mass of the CJT propagator is NOT COMPUTED.
2. **The amplitude modes** $\sigma_{\rm L}$, $\sigma_{\rm R}$, oscillations of the moduli of the two condensates. HS at frozen
   coupling: $2\Delta_X$ [C:OF-SF]. KS, with the $\Delta$-dependent coupling: $m_{\sigma{\rm L}}=0.3460$ and $m_{\sigma{\rm R}}=0.4585$
   in the Feynman gauge, below $2\Delta_{\rm L}=0.4125$ and $2\Delta_{\rm R}=0.5705$ [C:OF-SF]. CJT, from the curvature of
   $V_{\rm CJT}$ along the scaled family of Section 6.3: $0.3602$ and $0.4624$ (Feynman), $0.4034$ and $0.4685$ (Landau)
   [C:OF-SF].
3. **The zeugon**, massive, of spin one, with the mass of the table [C:OF-SF]. It is lighter than $2\Delta_{\rm L}$ in every row
   of the table [C:OF-SF], so it does not decay into two quasi-particles.
4. **The eaten phase**: the combination $(4,2)$ of the two phases is the longitudinal part of the zeugon, not a separate
   particle [C:OF-COOPER].
5. **The axion** $a$, the remaining phase (Section 6.3). Its mass comes from the six-field term,
   $m_a^2=1.1805\times10^{-4}\,g6$ (CJT, Feynman) [C:OF-SF], to first order in $g6$. For $g6<210$ the axion is lighter than
   the zeugon of the CJT Feynman row [C:OF-SF], and the one-axion state at rest is then the first excited state of the theory.

## 6.3 The effective Lagrangians: kinetic plus potential

[Def] At low momentum the superfluid is described by the fields of its light modes: two complex pair fields $\phi_{\rm L}$,
$\phi_{\rm R}$, normalized so that $\langle\phi_X\rangle=\Delta_X e^{i\theta_X}$, and the zeugon. For each method $m$ the
derivative expansion gives
$$\mathcal L^{m}=\underbrace{\sum_{X}Z_X\,(D_\mu\phi_X)^*(D^\mu\phi_X)-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}}_{\mathcal L^m_{\rm kin}}
-\underbrace{\Big[V^m(\lvert\phi_{\rm L}\rvert,\lvert\phi_{\rm R}\rvert)-2G_6v_{\rm L}v_{\rm R}^2\cos(\theta_{\rm L}-2\theta_{\rm R})\Big]}_{-\mathcal L^m_{\rm pot}},$$
[Def] with $D_\mu\phi_X=(\partial_\mu+2iq_Xg_\zeta\mathcal Z_\mu)\phi_X$, $Z_X=F_X^2/(2\Delta_X^2)$, $V^{\rm HS}$ and $V^{\rm KS}$ of
Sections 4 and 5, and $V^{\rm CJT}$ defined below. The kinetic coefficient is fixed so that the phase has the kinetic term
$\tfrac12F_X^2(\partial\theta_X)^2$; for constant gaps $Z_X=\mathcal I_2(\Delta_X^2)$ [Def]. Using the same $Z_X$ for the modulus
is an approximation [A:AS-DERIV]. The last term is the mean value of the six-field term, with
$v_X=\lvert\langle D_X\rangle\rvert=\frac1{8\pi^2}\int dk^2\,k^2\Sigma_X/(k^2+\Sigma_X^2)$ the size of the condensate; at set C
(CJT, Feynman) $v_{\rm L}=2.253\times10^{-3}$ and $v_{\rm R}=2.852\times10^{-3}$ [C:OF-SF].

**The CJT potential as a function of the pair fields.** [Def] The CJT potential is a functional of the whole function
$\Sigma_X(k)$. To obtain a function of $\lvert\phi_X\rvert$ we evaluate it on the family $\Sigma_X(k)=t_X\Sigma^{\rm sol}_X(k)$,
the solution scaled by $t_X=\lvert\phi_X\rvert/\Sigma^{\rm sol}_X(0)$. Along this family $V^{\rm CJT}$ vanishes at $t=0$, is
negative and lowest at $t=1$ and rises beyond [C:OF-SF]: it is a Mexican hat in each channel. The amplitude-mode masses of
Section 6.2 are $m_{\sigma X}^2=\partial_t^2V^{\rm CJT}/F_X^2$ [Def].

**The Mexican hat.** [Def] Each $V^m$ depends only on the moduli $\lvert\phi_X\rvert$, so it is unchanged by the phases; it is
zero at $\phi_X=0$, has a negative minimum at $\lvert\phi_X\rvert=\Delta_X$ and a maximum at the origin [C:OF-SF]: in each channel
it has the shape of the Higgs potential, as the task requires.

![The CJT potential along the scaled family $\Sigma_X=t\,\Sigma_X^{\rm sol}$, set C, Feynman gauge, scaling one channel at a time: the Mexican hat of the CJT method [C:OF-SF].](../figures/onefield/fig_cjt_hat.pdf)

**Expansion about the vacuum (SFBSv).** [Def] The task calls the expansion of each superfluid solution about its vacuum
$\mathrm{SFBSv}^m$. Write
$$\phi_X=\Big(\Delta_X+\frac{\sigma_X}{\sqrt{2Z_X}}\Big)e^{i\theta_X},\qquad X={\rm L},{\rm R}.$$
[Def] Substituting into $\mathcal L^m$ and expanding to second order gives
$$\begin{gathered}\mathcal L^m=\sum_X\Big[\tfrac12(\partial\sigma_X)^2-\tfrac12m_{\sigma X}^2\sigma_X^2+\tfrac12F_X^2\big(\partial_\mu\theta_X+2q_Xg_\zeta\mathcal Z_\mu\big)^2\Big]
-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}-V_a+\dots,\\ V_a=-2G_6v_{\rm L}v_{\rm R}^2\cos(\theta_{\rm L}-2\theta_{\rm R}).\end{gathered}$$
[Def] **The masses.** The phase terms contain $\tfrac12M_\zeta^2\mathcal Z^2$ with $M_\zeta^2=g_\zeta^2(16F_{\rm L}^2+4F_{\rm R}^2)$.
Write the phases as canonical fields $\varphi_X=F_X\theta_X$. The zeugon couples to the combination
$4F_{\rm L}\varphi_{\rm L}+2F_{\rm R}\varphi_{\rm R}$, which is removed by the gauge choice that sets it to zero (the unitary
gauge): it is eaten [C:OF-COOPER]. The orthogonal combination is the axion,
$$a=\frac{F_{\rm R}\varphi_{\rm L}-2F_{\rm L}\varphi_{\rm R}}{\sqrt{F_{\rm R}^2+4F_{\rm L}^2}},\qquad
\theta_{\rm L}-2\theta_{\rm R}=\frac a{f_a},\qquad f_a=\frac{F_{\rm L}F_{\rm R}}{\sqrt{F_{\rm R}^2+4F_{\rm L}^2}},\qquad
m_a^2=\frac{2G_6v_{\rm L}v_{\rm R}^2}{f_a^2}.$$
[Def] Check: along the eaten direction $\theta_{\rm L}-2\theta_{\rm R}$ changes by $4-2\cdot2$, which is 0, so $V_a$ depends on
$a$ alone. The mass matrix of the bosons is therefore diagonal in $(\sigma_{\rm L},\sigma_{\rm R},a,\mathcal Z_\mu)$ at this
order, with the masses $m_{\sigma{\rm L}}$, $m_{\sigma{\rm R}}$, $m_a$, $M_\zeta$ [Def]. Mixing of $\sigma_{\rm L}$ and $\sigma_{\rm R}$
through the zeugon and through the six-field term is of higher order and NOT COMPUTED. At set C (CJT, Feynman)
$f_a=0.01762$ [C:OF-SF].

**The surviving symmetry group.** [C:OF-COOPER] The vacuum is invariant under the rotations $(\alpha_{\rm L},\alpha_{\rm R})$
with $2\alpha_{\rm L},2\alpha_{\rm R}\in2\pi\mathbb Z$, that is $\mathbb Z_2\times\mathbb Z_2$, and under the Poincare group:
$\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4\times\mathbb Z_2\times\mathbb Z_2$ [C:OF-COOPER]. The task asks to show that this group is
related to a $\mathrm U(1)$ with a massless gauge boson. With one field this is not possible together with an axion: the two
phase symmetries of the field are both broken, one giving the zeugon its mass and one giving the axion, and no continuous
symmetry and no massless gauge boson remain [C:OF-COOPER]. The author chose the axion (Stage 2, Section 7.3).

## 6.4 The effective field equations

[Def] The Euler-Lagrange equations of $\mathcal L^m$ are, for each method $m$ and with $X={\rm L},{\rm R}$,
$$Z_X\,D_\mu D^\mu\phi_X+\frac{\partial\big(V^m+V_a\big)}{\partial\phi_X^*}=0,\qquad
\partial_\mu\mathcal Z^{\mu\nu}=-\sum_X2q_Xg_\zeta\,2Z_X\,\mathrm{Im}\big(\phi_X^*D^\nu\phi_X\big),$$
[Def] and, after the expansion of Section 6.3 in the unitary gauge,
$$\Box\sigma_X+m_{\sigma X}^2\sigma_X=0,\qquad \Box a+\frac{2G_6v_{\rm L}v_{\rm R}^2}{f_a}\sin\frac a{f_a}=0,\qquad
\partial_\mu\mathcal Z^{\mu\nu}+M_\zeta^2\mathcal Z^\nu=0 .$$
[Def] The axion equation is the sine-Gordon equation; for small $a$ it is the Klein-Gordon equation with mass $m_a$. The
zeugon equation is the Proca equation; its divergence gives $\partial_\nu\mathcal Z^\nu=0$. These are the equations used in
Stages 4 and 5.

# 7. The anomaly and the cutoff

[C:OF-ANOM] The zeugon symmetry is anomalous, $\mathrm{Tr}\,Q^3=7$ [C:OF-ANOM]. The model is consistent as an effective theory
below the cutoff $\Lambda_P=64\pi^3M_\zeta/(g_\zeta^3\lvert\mathrm{Tr}\,Q^3\rvert)$ [R:LIT-PRESKILL1991] (J. Preskill, Annals of Physics
210, 323 (1991)). At set C, Feynman gauge, $\Lambda_P=45.6\,\Lambda_{\rm UV}$ (CJT), $45.5\,\Lambda_{\rm UV}$ (HS) and
$46.5\,\Lambda_{\rm UV}$ (KS) [C:OF-SF], and in the Landau gauge between $48.8\,\Lambda_{\rm UV}$ and $49.4\,\Lambda_{\rm UV}$
[C:OF-SF]: the cutoff of the contact term lies well below the bound.

# 8. The recursion: changing the potential until all three methods admit the superfluid

[Def] The task asks that the potential be changed step by step until CJT, HS and KS all admit the superfluid. The steps
taken on 2026-12-09 were:

1. **Revision 8 potential, independent couplings $G_\Phi$, $G_D$.** With the zeugon attracting $\Phi$ and repelling the
   Cooper pairs, the vacuum is the $\Phi$ phase or the Cooper phase, never both stably [C:OF-PHASES] [C:OF-CJT].
2. **The axial-axial term $J_5\!\cdot\!J_5$ of torsion.** It attracts all three channels equally; with the zeugon the
   vacuum is the $\Phi$ phase at every coupling tested, which has no axion [C:OF-J5]. Rejected.
3. **The vector-vector term $J\!\cdot\!J$** (chosen by the author). It attracts the Cooper pairs and repels $\Phi$; with
   the zeugon the vacuum has both Cooper pairs and no $\Phi$ [C:OF-J5].
4. **The couplings.** The contact coupling must exceed the critical lines of Sections 3 and 4 in both channels, raised by
   the zeugon. On the grid $\kappa\in\{1.1,1.2,1.3,1.4\}$, $\lambda\in\{0.02,0.05,0.1\}$, HS and KS in both gauges, with the
   self-consistent zeugon mass, admit both gaps at eight points [C:OF-SFWIN]: $(1.1,0.02)$, $(1.2,0.02)$, $(1.2,0.05)$,
   $(1.3,0.02)$, $(1.3,0.05)$, $(1.4,0.02)$, $(1.4,0.05)$, $(1.4,0.1)$ [C:OF-SFWIN]. At the other four the zeugon's repulsion
   keeps $\Delta_{\rm L}$ at zero [C:OF-SFWIN]. The benchmark **set C**, $(\kappa,\lambda)=(1.3,0.05)$, is chosen in this window
   by convention; there all three methods, CJT included, admit the superfluid in both gauges [C:OF-SF]. Its neighbours in
   $\kappa$ and its smaller-$\lambda$ neighbour are in the window, while $(1.3,0.1)$ is not [C:OF-SFWIN].

![Critical lines of the two Cooper channels in the plane of the zeugon coupling and the contact coupling, Feynman gauge: CJT (solid) and constant gap (dashed), channel L (black) and R (grey). Both gaps form above the black lines. Set C is marked [C:OF-SF].](../figures/onefield/fig_critical_lines.pdf)

# 9. What is computed, what is assumed, and what is not computed

**Computed** (Python and Wolfram Language, the same checks in both): the Fierz form of the contact term [C:OF-J5]; the
phases of the full gap equations [C:OF-CJT] [C:OF-J5]; the critical lines [C:OF-SF]; the ground state of set C in three
methods and two gauges with the self-consistent zeugon mass, the decay constants, the condensates, the axion decay constant
and the coefficient of the axion mass, the amplitude modes, the Mexican-hat shape of the three potentials, the stability
against $\Phi$, the anomaly bound [C:OF-SF]; the window of couplings [C:OF-SFWIN]; the unbroken group [C:OF-COOPER].

**Assumed**: the potential and its signs [A:AF-VDS] [A:AF-ATTR] [A:AF-CP]; the ladder truncation and the sharp cutoff
[A:AS-LADDER]; the kinetic coefficient of the modulus [A:AS-DERIV]; no coupling to the Standard Model [A:AS-NOSM].

**NOT COMPUTED**: corrections beyond the ladder; the pole masses of the CJT quasi-particles; the shift of the gaps by the
six-field term (only its first-order effect on the axion is kept); the mixing of the amplitude modes; the value of $g6$,
which Stage 4 fixes from the dark matter; a Rust version of these programs (the language order of the project puts Rust
first; the two languages used here are Python and the Wolfram Language).

**What the task asks and what this model gives.** [Def] The task asks for a condensation mediated by the zeugon. In this
model the zeugon does not mediate the pairing: it repels the Cooper pairs, and the contact term binds them [C:OF-SF]. The
zeugon is given its mass by the pairs and couples to both members of each pair. A zeugon that attracts the pairs would give
the $\Phi$ vacuum, without an axion [C:OF-J5]. The author chose the axion.

# Appendix A. Definitions

- **Dark spinor**: the one quantized four-component fermion field $\mho$ of the model.
- **Weyl field; Majorana mass**: a two-component chiral field; a mass term joining a Weyl field with itself.
- **Cooper pair**: two fermions bound with total spin 0; here $D_{\rm L}$, $D_{\rm R}$.
- **Superfluid**: the phase in which the Cooper pairs condense; strictly a Higgs phase, since the pairs carry zeugon charge.
- **Gap**: the least energy to create one fermionic excitation at rest.
- **CJT effective action**: the effective action as a functional of the full propagator.
- **Hubbard-Stratonovich transformation**: the exact rewriting of an attractive four-fermion term with an auxiliary boson.
- **Kohn-Sham method**: the replacement of an interacting system by non-interacting particles in an effective potential.
- **Ladder (rainbow) truncation**: the self-energy as one loop with the full propagator and the bare interaction.
- **Feynman and Landau gauges**: the covariant gauges with parameter $\xi=1$ and $\xi=0$.
- **Decay constant**: the coefficient $F$ of the kinetic term $\tfrac12F^2(\partial\theta)^2$ of a phase.
- **Amplitude mode**: the oscillation of the modulus of a condensate.
- **Mexican hat**: a potential invariant under phase rotations with a maximum at the origin and a ring of minima.
- **Higgs mechanism; unitary gauge**: the absorption of a phase by a gauge boson, which becomes massive; the gauge in which
  that phase is removed from the fields.
- **Axion**: the pseudo-Nambu-Goldstone boson of the dark-fermion number, CP-odd.
- **Window of couplings**: the couplings at which every method admits the superfluid.

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $\mho$, $\mho_{\rm L}$, $\mho_{\rm R}$ | the dark spinor and its chiral parts |
| $\gamma^\mu$, $\gamma^{\rm ch}$, $\sigma^\mu$, $\bar\sigma^\mu$, $\mathsf E$ | Dirac matrices, chirality matrix, Pauli four-vectors, the antisymmetric $2\times2$ matrix |
| $q_{\rm L}$, $q_{\rm R}$, $\mathcal Q$ | zeugon charges $2$, $1$ and the charge matrix |
| $\mathcal Z_\mu$, $g_\zeta$, $\alpha_\zeta$, $M_\zeta$ | zeugon field, coupling, fine-structure constant, mass |
| $J^\mu$ | vector current |
| $D_{\rm L}$, $D_{\rm R}$, $\Phi$ | pair fields |
| $G_V$, $G_D$, $G_6$ | contact coupling, Cooper-channel coupling $2G_V$, six-field coupling |
| $\kappa$, $\lambda$, $\lambda_g$, $g6$ | dimensionless couplings |
| $\Lambda_{\rm UV}$ | cutoff, the unit |
| $\Delta_X$, $\Sigma_X(k)$, $M(k)$ | constant and momentum-dependent gaps, Dirac self-energy |
| $\mathcal M$, $s$ | mass matrix and its propagator function |
| $\bar D$, $\langle\!\langle\bar D\rangle\!\rangle$ | angle-averaged zeugon propagator and its projection |
| $K_X$, $f_X$ | channel kernels and their zeugon factors |
| $\tilde I$, $\tilde I_2$, $\mathcal I_2$, Loop | loop integrals |
| $V_{\rm CJT}$, $V_{\rm HS}$, $V_{\rm KS}$, $V^m$ | potentials of the three methods |
| $F_X$, $v_X$, $Z_X$ | decay constants, condensate sizes, kinetic coefficients |
| $\phi_X$, $\sigma_X$, $\theta_X$, $\varphi_X$ | pair fields, amplitude modes, phases, canonical phases |
| $a$, $f_a$, $m_a$, $V_a$ | axion, its decay constant, mass and potential |
| $m_{\sigma X}$ | amplitude-mode masses |
| $\Lambda_P$ | Preskill bound on the cutoff |
| $t_X$ | scale of the CJT family |
