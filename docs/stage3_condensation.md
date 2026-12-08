---
title: "Condensation of the dark spinors: CJT, Hubbard-Stratonovich and Kohn-Sham"
subtitle: "Stage 3 of PROJECT axion_composite: ground state, excitations, gap, effective Lagrangians and field equations of the spin-zero superfluid"
date: "2026-12-08"
---

# 1. What this document does, and how to read it

The dark sector of this project contains two species of a four-component fermion field, the **dark spinor**
$\mho_1,\mho_2$, and one abelian gauge field of its own, the **zeugon** $\mathcal Z_\mu$. The dark spinor carries no
charge of the Standard Model and couples to the Standard Model only through gravity [A:AS-NOSM]. Two dark spinors of
different species attract each other in two ways: by a four-fermion contact interaction (the quartic part of the
potential of the model) and by the exchange of a zeugon. This document answers four questions.

1. **Does the attraction produce a condensate of pairs (a superfluid)?** We compute the answer with three different
   methods: the two-particle-irreducible effective potential of Cornwall, Jackiw and Tomboulis (CJT), the
   Hubbard-Stratonovich auxiliary field (HS), and a Kohn-Sham construction (KS). For each we give the ground state,
   the first excited states and the gap.
2. **Which pair condenses?** We compare all pair channels of total angular momentum $J\le2$ and find that the
   Lorentz-scalar pair, of spin $S=0$, is the one that condenses.
3. **What are the effective Lagrangians?** For each method we write $\mathcal L=\mathcal L_{\rm kin}-V$, a kinetic
   part plus a potential part, and derive the field equations of the condensate, the zeugon and the axion.
4. **For which couplings do all three methods agree that there is a superfluid?** We adjust the couplings step by
   step (a recursion) until all three methods admit the superfluid.

The reader is assumed to know the Dirac equation, Feynman diagrams at one loop, and the idea of spontaneous symmetry
breaking, at the level of a first course in quantum field theory. Every other notion is defined where it is first
used and again in Appendix A; every symbol is listed in Appendix B.

**How the statements are checked.** Every statement of physics carries a tag in square brackets. [Def] A tag C:ID
means that the statement was *computed*: the claims ledger of the project (the file `ledger/claims.csv` of the
repository) lists, under the identifier ID, the checks that test it, the programming languages of those checks and
the programs that run them; every such check is marked PASS in the reports of the project. A tag A:ID marks an
*assumption*, and Def marks a definition or convention. Every statement that something is absent was computed in at
least two independent programming languages. The programs are written in Rust (`code/rust/condensate`), Python
(`code/python/condensate_check.py`, `code/python/channels_check.py`) and the Wolfram Language
(`code/wolfram/condensate.wl`, `code/wolfram/channels.wl`, `code/wolfram/eft_equations.wl`); the Rust programs
solve the equations, and the other two languages check them independently.

# 2. The setting: couplings, units, loop integrals and the truncation

**The model in one paragraph.** [Def] The Lagrangian density of the two species of dark spinor, of common mass
parameter $m_\mho$, coupled to the zeugon with charges $q_1,q_2$ and gauge coupling $g_\zeta$, is
$$\mathcal L=\sum_{i=1,2}\bar\mho_i\big(i\gamma^\mu D_\mu-m_\mho\big)\mho_i-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}
+G_{\rm 4f}\big(\bar\mho_1\gamma^\mu\mho_1\big)\big(\bar\mho_2\gamma_\mu\mho_2\big),\qquad
D_\mu=\partial_\mu+ig_\zeta q_i\mathcal Z_\mu ,$$
with $\mathcal Z_{\mu\nu}=\partial_\mu\mathcal Z_\nu-\partial_\nu\mathcal Z_\mu$, metric $\eta=\mathrm{diag}(1,-1,-1,-1)$
and units $c=\hbar=1$. The charges are $q_1=2$ and $q_2=-1$, so the pair $\mho_1\mho_2$ has charge
$q_\Delta=q_1+q_2=1$ and the product that enters one-zeugon exchange between the two species is $q_1q_2=-2$. The
positive sign of $G_{\rm 4f}$ is the one that attracts in the scalar pair channel [A:AS-ATTR]. The mass term is the
quadratic part and the current-current term the quartic part of the self-interaction potential of the dark spinor.

**Dimensionless couplings.** [Def] All momenta are Euclidean (after the rotation $k^0=ik_4$) and bounded by a sharp
cutoff, $k^2\le\Lambda_{\rm UV}^2$; the cutoff is the unit of every number in this document, $\Lambda_{\rm UV}=1$. The
contact coupling is measured by $\kappa=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$ and the zeugon coupling by
$\lambda=\alpha_{\rm eff}/\pi$ with $\alpha_{\rm eff}=|q_1q_2|\,\alpha_\zeta=2\alpha_\zeta$ and
$\alpha_\zeta=g_\zeta^2/(4\pi)$.

**The truncation.** All three methods are solved in the ladder (rainbow) truncation: the fermion self-energy is the
one-loop diagram with the full (gapped) fermion propagator and the bare interaction, the wave-function factor of the
fermion is set to one, the cutoff is sharp, and the zeugon propagator is taken in Feynman gauge, with Landau gauge as a
check of the gauge dependence [A:AS-LADDER]. This is the standard first approximation of the theory of dynamical
symmetry breaking; its limits are discussed in Section 9.

**Loop integrals.** [Def] With the Euclidean measure $d\mu=d^4k/(2\pi)^4=k^2\,dk^2/(16\pi^2)$ define
$$\mathcal I(M^2)=\int d\mu\,\frac1{k^2+M^2},\qquad \mathcal I_2(M^2)=\int d\mu\,\frac1{(k^2+M^2)^2},\qquad
\mathrm{Loop}(M^2)=4\int d\mu\,\ln\!\Big(1+\frac{M^2}{k^2}\Big).$$
With $\Lambda_{\rm UV}=1$ their closed forms are
$$16\pi^2\,\mathcal I=\tilde I(M^2)=1-M^2\ln\!\big(1+M^{-2}\big),\qquad
16\pi^2\,\mathcal I_2=\tilde I_2(M^2)=\ln\!\big(1+M^{-2}\big)-\frac1{1+M^2},$$
$$\mathrm{Loop}(M^2)=\frac1{8\pi^2}\Big[\ln(1+M^2)+M^2-M^4\ln\!\big(1+M^{-2}\big)\Big]$$
[C:CS-LOOPS].

**The zeugon propagator, averaged over angles.** [Def] In Euclidean space the zeugon propagator of mass $M_\zeta$ is
$1/((p-k)^2+M_\zeta^2)$; the gap equations below need its average over the angle between $p$ and $k$, which is
$$\bar D(p,k;M_\zeta^2)=\frac{2}{a+\sqrt{a^2-4p^2k^2}},\qquad a=p^2+k^2+M_\zeta^2 .$$
For $M_\zeta=0$ this is $1/\max(p^2,k^2)$ [C:CH-LIMITS].

**Worked example 1 (the critical contact coupling).** Differentiating under the integral sign,
$\frac{d}{dM^2}\mathrm{Loop}(M^2)=4\int d\mu\,\frac1{k^2+M^2}=4\,\mathcal I(M^2)$, and differentiating once more,
$\frac{d\mathcal I}{dM^2}=-\mathcal I_2$, that is $\tilde I\,'=-\tilde I_2$. At $M=0$ the closed form gives
$\tilde I(0)=1$, so $\mathcal I(0)=1/(16\pi^2)$. In Section 4 the gap condition of the contact interaction alone is
$G_{\rm 4f}\cdot4\mathcal I(\Delta^2)=1$; it has a solution $\Delta>0$ exactly when $G_{\rm 4f}$ exceeds
$G_c=1/(4\mathcal I(0))=4\pi^2/\Lambda_{\rm UV}^2$, that is when $\kappa>1$ [C:CS-HSGC]. This is why $\kappa$ is
defined with the factor $4\pi^2$: the contact interaction alone condenses for $\kappa>1$.

# 3. Method 1: the CJT effective potential

**The idea.** The effective potential of Cornwall, Jackiw and Tomboulis is a function of the full fermion propagator,
not only of the expectation values of fields. In the paired phase the propagator contains an anomalous
(particle-particle) part, the *pairing gap function* $\Sigma(p)$, which depends on the Euclidean momentum $p$. The
vacuum is the propagator at which the CJT potential is stationary; this condition is the gap equation.

**The gap equation.** [Def] In the ladder truncation [A:AS-LADDER] the gap function of the Lorentz-scalar pair obeys
$$\Sigma(p)=\int_0^{\Lambda_{\rm UV}^2}dk^2\,k^2\,\big[\kappa+\lambda\,\bar D(p,k;M_\zeta^2)\big]\,
\frac{\Sigma(k)}{k^2+\Sigma(k)^2}\equiv(\mathcal K s)(p),\qquad s(k)=\frac{\Sigma(k)}{k^2+\Sigma(k)^2}.$$
The first term in the bracket is the contact interaction, which gives a constant contribution, and the second is the
exchange of one zeugon, which falls off for large momentum. The equation always has the solution $\Sigma=0$, the
normal (unpaired) vacuum; a superfluid is a solution with $\Sigma\ne0$.

**The CJT potential.** [Def] The CJT potential, measured from the normal vacuum, is the functional
$$V_{\rm CJT}[\Sigma]=\int d\mu\Big[-4\ln\!\Big(1+\frac{\Sigma^2}{k^2}\Big)+\frac{8\Sigma^2}{k^2+\Sigma^2}\Big]
-4\int d\mu\;s(k)\,(\mathcal K s)(k).$$
The first term is the energy of the fermion modes in the presence of the gap (the logarithm of the fermion
determinant); the other two terms are the two-particle-irreducible ladder interaction and its counterterm.

**Worked example 2 (stationarity and the value at the minimum).** Vary $\Sigma$ at one momentum $k$. The derivative of
the first term is $-8s$; that of the second is $16\Sigma k^2/(k^2+\Sigma^2)^2$; the kernel of the third term is
symmetric, so its derivative is $-8(\mathcal K s)\,ds/d\Sigma$ with $ds/d\Sigma=(k^2-\Sigma^2)/(k^2+\Sigma^2)^2$.
Adding the three gives
$$\frac{\delta V_{\rm CJT}}{\delta\Sigma(k)}\propto\frac{8(k^2-\Sigma^2)}{(k^2+\Sigma^2)^2}\big[\Sigma(k)-(\mathcal K s)(k)\big],$$
so the potential is stationary exactly on the gap equation [C:CS-CJTSTAT]; on a solution $s\,\mathcal K s=s\Sigma=\Sigma^2/(k^2+\Sigma^2)$
and the value of the potential reduces to
$$V_{\rm CJT}\big|_{\rm stat}=-4\int d\mu\Big[\ln\!\Big(1+\frac{\Sigma^2}{k^2}\Big)-\frac{\Sigma^2}{k^2+\Sigma^2}\Big]$$
[C:CS-CJTSTAT]. The bracket is positive for every $\Sigma\ne0$, so a nonzero solution lies below the normal vacuum.

**The critical line.** Linearizing the gap equation in $\Sigma$ gives the boundary between the normal and the paired
phases. In the ladder it is the line $\kappa_c(\lambda)=\tfrac14\big(1+\sqrt{1-4\lambda}\big)^2$ for $\lambda\le\tfrac14$
[C:CS-CJTCRIT]. For $\lambda>\tfrac14$ the zeugon alone is strong enough: the CJT gap equation has a paired solution for
every $\kappa\ge0$, with a gap that depends on $\lambda$ through an essential singularity [C:CS-SETZ].

**How it is solved.** [Def] The Rust program discretizes $t=\ln k^2$ on $[-40,0]$ with 400 Gauss-Legendre nodes and
solves the gap equation by Picard iteration at a fixed zeugon mass; the zeugon mass is then made self-consistent
(Section 6). The Python program solves the same discretized equation by Newton's method, independently, and agrees
with the Rust values to a relative difference of at most $1.1\times10^{-7}$ on a common grid [C:CS-SETR]. Doubling
the number of nodes changes the values of set A by at most $1.6\times10^{-7}$ (relative) [C:CS-GRID].

![CJT gap functions $\Sigma(p)$ of the three benchmark sets A, R and Z, in units of the cutoff. The gap is nearly constant at low momentum and falls off near the cutoff; in set Z (zeugon only) it is about sixty-five times smaller than in set A [C:CS-SETZ].](../figures/condensate/fig_cjt_gap_profiles.pdf)

# 4. Method 2: the Hubbard-Stratonovich auxiliary field

**The idea.** [Def] A four-fermion interaction can be rewritten exactly by introducing an auxiliary boson field
$\Delta(x)$ for the pair: $G\,|\mho_1\mho_2|^2$ is replaced by $-|\Delta|^2/G+(\Delta^*\mho_1\mho_2+{\rm h.c.})$, and the
integral over $\Delta$ gives back the original interaction (this is the Hubbard-Stratonovich identity). The fermions
then appear quadratically and can be integrated out, which gives an effective potential for $\Delta$ alone. At its
minimum $\Delta$ is the pair condensate, and it is the gap of the fermions.

**The HS potential.** [Def] For a constant pair field and a constant total coupling $K$ (in the units of $\kappa$) the
HS potential, measured from the normal vacuum, is
$$V_{\rm HS}(\Delta)=\frac{\Delta^2}{4\pi^2K}-\mathrm{Loop}(\Delta^2).$$
The first term is the cost of the auxiliary field, the second the energy gained by the fermions when they acquire the
gap. By Worked example 1, $dV_{\rm HS}/d\Delta=2\Delta\big[1-K\tilde I(\Delta^2)\big]/(4\pi^2K)$, so the gap condition is
$K\,\tilde I(\Delta^2)=1$ [C:CS-HSGC].

**Including the zeugon.** The HS identity is exact only for a contact interaction. The zeugon is included by projecting
its exchange onto constant gaps. [Def] The projected coupling is
$$K(\Delta,M_\zeta)=\kappa+\lambda\,\langle\!\langle\bar D\rangle\!\rangle,\qquad
\langle\!\langle\bar D\rangle\!\rangle=\frac{\int\!\!\int w(p)\,\bar D(p,k;M_\zeta^2)\,w(k)}{\big(\int w\big)^2},\qquad
w(k)\,dk^2=\frac{k^2\,dk^2}{k^2+\Delta^2},$$
the average of the angle-averaged zeugon propagator weighted with the pair amplitude of a constant gap. As $\Delta\to0$
and $M_\zeta\to0$ the average tends to $2$, so the constant-gap methods condense when $\kappa>1-2\lambda$
[C:CS-CONSTCRIT]. This line lies above the CJT line of Section 3 (compare the two curves of the figure below): a
momentum-dependent gap gains more energy from the zeugon than a constant one [C:CS-CJTCRIT].

**Why the zeugon cannot simply be replaced by a contact interaction.** One might try to treat the zeugon as heavy and
replace its exchange by a contact interaction of strength $2g_\zeta^2/M_\zeta^2$. But the zeugon gets its mass from the
condensate itself, $M_\zeta^2=g_\zeta^2F^2$ with $F^2\propto\Delta^2$ (Section 6), so this strength grows without
bound as $\Delta\to0$. The resulting gap function $K\tilde I$ exceeds $2$ for every $\Delta$ between $10^{-6}$ and $10$
[C:CS-NAIVEHS]: the local gap equation has no root and the "solution" runs away. The momentum dependence of zeugon
exchange must be kept, which is what the projection above does.

**Worked example 3 (the amplitude mode is at twice the gap).** Differentiate the gap condition once more. At a root of
$K\tilde I=1$, and with $\tilde I\,'=-\tilde I_2$ from Worked example 1,
$V_{\rm HS}''(\Delta)=4\Delta^2\tilde I_2(\Delta^2)/(4\pi^2)=16\,\Delta^2\,\mathcal I_2(\Delta^2)$. Section 6 shows that
the kinetic coefficient of the modulus of the pair field gives $m_\sigma^2=V''/(4\mathcal I_2)$; hence
$m_\sigma^2=4\Delta^2$, $m_\sigma=2\Delta$ [C:CS-HSAMP]. The amplitude (radial) mode sits exactly at the threshold for
breaking a pair into two fermions of mass $\Delta$.

![Critical lines in the plane of the contact coupling $\kappa$ and the zeugon coupling $\lambda$. Solid: CJT ladder, $\kappa_c=(1+\sqrt{1-4\lambda})^2/4$, with the numerical points; dashed: constant gap (HS and KS), $\kappa_c=1-2\lambda$. Above a line the corresponding method finds a superfluid. The three benchmark sets A, R and Z are marked [C:CS-CJTCRIT] [C:CS-CONSTCRIT].](../figures/condensate/fig_critical_lines.pdf)

![The gap function of the naive local HS treatment (zeugon replaced by a contact interaction of strength fixed by its self-consistent mass) stays above $2$, so it never reaches the value $1$ that a gap requires [C:CS-NAIVEHS].](../figures/condensate/fig_naive_hs.pdf)

# 5. Method 3: Kohn-Sham

**The idea.** In the Kohn-Sham method of density-functional theory an interacting system is replaced by a reference
system of non-interacting particles in an effective potential, chosen so that the reference system minimizes the
energy functional of the interacting one. [Def] Here the reference system is a set of free quasi-particles in a
constant pairing potential $\Delta_s$, and the energy functional is the CJT potential of Section 3 evaluated on the
propagator of the reference system (the exact-exchange approximation). The KS gap is the value of $\Delta_s$ that
minimizes it.

**The KS potential.** [Def] Inserting $\Sigma(k)=\Delta$ into the CJT potential, with the zeugon projected as in
Section 4, gives
$$V_{\rm KS}(\Delta)=-\mathrm{Loop}(\Delta^2)+\frac{\Delta^2\,\tilde I(\Delta^2)}{2\pi^2}
-\frac{K(\Delta,M_\zeta)\,\Delta^2\,\tilde I(\Delta^2)^2}{4\pi^2}.$$
For a constant coupling $K$ its derivative is
$dV_{\rm KS}/d\Delta^2=\big(\tilde I+2\Delta^2\tilde I\,'\big)\big(1-K\tilde I\big)/(4\pi^2)$, so it has the same
stationary point as the HS potential, and there the two potentials are equal [C:CS-KSHS]. The two methods differ only
through the dependence of the projected coupling $K$ on $\Delta$, which enters them differently.

**A limit of the KS method.** The constant-gap CJT functional is unbounded below for $\Delta>\Lambda_{\rm UV}$: with
$\kappa=0.9$ and $\lambda=0$ it is positive at $\Delta=0.5$ but negative at $\Delta=5$ [C:CS-KSBOUND]. This is an artifact
of the sharp cutoff (a gap larger than the cutoff has no meaning), and the KS minimum is therefore searched for in
$0<\Delta\le\Lambda_{\rm UV}$ only.

![HS (solid) and KS (dashed) potentials as functions of a constant gap $\Delta$, for benchmark sets A and R, at the self-consistent zeugon mass. Both have a minimum below the normal vacuum at a nonzero gap [C:CS-SETA] [C:CS-SETR].](../figures/condensate/fig_hs_ks_potentials.pdf)

# 6. Ground state, excitations, gap, effective Lagrangians and field equations

## 6.1 The ground states

[Def] The *ground state* of each method is the vacuum at the lowest minimum of its potential; it is a superfluid if
the gap there is not zero. The zeugon mass in the ground state is fixed self-consistently: [Def] the Higgs mechanism
gives $M_\zeta^2=g_\zeta^2q_\Delta^2F^2=2\pi^2\lambda F^2$, where $F$ is the decay constant of the pair phase, and the
programs solve this condition together with the gap equation. [Def] For a momentum-dependent gap $F$ is given by the
formula of Pagels and Stokar,
$$F^2=\frac1{4\pi^2}\int_0^{\Lambda_{\rm UV}^2}dk^2\,k^2\,\frac{\Sigma^2-\tfrac{k^2}{4}\,d\Sigma^2/dk^2}{(k^2+\Sigma^2)^2},$$
which for a constant gap reduces to $F^2=4\Delta^2\mathcal I_2(\Delta^2)$ [C:CS-PS].

**Benchmark set A** ($\kappa=0.9$, $\lambda=0.15$, that is $\alpha_\zeta=0.236$). All three methods find a
self-consistent superfluid [C:CS-SETA]:

| method | gap | $M_\zeta$ | $F$ | $V_{\rm min}$ | $m_\sigma/\Delta$ | $m_{\rm ax}/m_\mho$ |
|:--|:--|:--|:--|:--|:--|:--|
| CJT | $0.2328$ | $0.08276$ | $0.04809$ | $-5.833\times10^{-5}$ | n.c. | $1.959$ |
| HS | $0.1992$ | $0.08282$ | $0.04813$ | $-5.545\times10^{-5}$ | $2.000$ | $2.000$ |
| KS | $0.1869$ | $0.07967$ | $0.04630$ | $-5.661\times10^{-5}$ | $1.961$ | $2.000$ |

The three gaps agree to within twenty-five per cent and the zeugon masses to within four per cent [C:CS-SETA]. Without the
zeugon ($\lambda=0$, same $\kappa=0.9<1$) none of the three methods finds a superfluid [C:CS-NOZEUGON]: in set A the
zeugon mediates the pairing [C:CS-MEDIATE].

**Benchmark set R** ($\kappa=0.45$, $\lambda=0.3$), the end point of the recursion of Section 8 [C:CS-SETR]:

| method | gap | $M_\zeta$ | $F$ | $V_{\rm min}$ | $m_\sigma/\Delta$ | $m_{\rm ax}/m_\mho$ |
|:--|:--|:--|:--|:--|:--|:--|
| CJT | $0.1261$ | $0.06446$ | $0.02649$ | $-3.852\times10^{-6}$ | n.c. | $1.912$ |
| HS | $0.05307$ | $0.04540$ | $0.01865$ | $-5.401\times10^{-7}$ | $2.000$ | $2.000$ |
| KS | $0.04529$ | $0.03997$ | $0.01643$ | $-7.889\times10^{-7}$ | $3.049$ | $2.000$ |

**Benchmark set Z** ($\kappa=0$, $\lambda=0.3$: zeugon only). The CJT method finds a superfluid with
$\Sigma(0)=3.58\times10^{-3}$, and $\Sigma(0)\,e^{\pi/\sqrt{4\lambda-1}}=4.03$, the scaling of an essential singularity
at $\lambda=\tfrac14$; the constant-gap methods HS and KS find none, because $\kappa+2\lambda=0.6<1$ [C:CS-SETZ]. In the
ladder this result also depends on the gauge of the zeugon: the massless critical coupling of the scalar channel is
$\tfrac14$ in Feynman gauge but $\tfrac13$ in Landau gauge, so $\lambda=0.3$ pairs in the first and not in the second
[C:CH-GAUGE]. Set Z is therefore not a reliable superfluid; sets A and R are, in all three methods.

In the tables the gap is $\Sigma(0)$ for CJT and $\Delta$ for HS and KS; the gap, $M_\zeta$ and $F$ are in units of $\Lambda_{\rm UV}$ and $V_{\rm min}$ in units of
$\Lambda_{\rm UV}^4$; $m_{\rm ax}/m_\mho$ is given for HS and KS at $m_\mho=0.01\Delta$; the entry n.c. means NOT COMPUTED [C:CS-SETA].

## 6.2 The excitations and the gap

[Def] The *first excited states* are the lightest states above the ground state in each sector of the theory. There are
four kinds.

1. **The fermionic quasi-particle.** In the paired vacuum with a scalar pair and a bare mass $m_\mho$, every
   quasi-particle (a mixture of particle and hole of the two species) has the mass $\sqrt{\Delta^2+m_\mho^2}$
   [C:CS-BDGS]. [Def] This is the **gap**: the least energy needed to create one fermionic excitation at rest. The
   least energy needed to break a pair is twice that. For the CJT method, whose gap depends on momentum, we quote
   $\Sigma(0)$; the pole mass of the CJT quasi-particle is NOT COMPUTED.
2. **The axion.** It is the pseudoscalar phase of the pair (Section 6.4). Its mass is proportional to $m_\mho$ and
   tends to $2m_\mho$ as $m_\mho\to0$ [C:CS-AXMASS]; when $m_\mho=0$ it is massless. When $2m_\mho<M_\zeta$ it is the
   lightest excitation of the superfluid, and the one-axion state at rest is the first excited state of the whole
   theory.
3. **The zeugon.** It is a massive spin-one particle of mass $M_\zeta$ (Section 6.4). In set A its mass is below twice
   the gap in every method [C:CS-SETA], so it cannot decay into two quasi-particles.
4. **The amplitude mode.** It is the oscillation of the modulus of the pair field. In HS its mass is exactly $2\Delta$
   [C:CS-HSAMP]. In KS the same kinetic coefficient is used, an approximation [A:AS-DERIV], and gives
   $m_\sigma=1.96\Delta$ in set A [C:CS-SETA] but $3.05\Delta$ in set R [C:CS-SETR]; in set R this lies above the
   pair-breaking threshold $2\Delta$, so there the KS amplitude mode would be a resonance, whose width is NOT COMPUTED.
   For CJT the amplitude mode is NOT COMPUTED.

**Why the scalar pair and not the pseudoscalar.** With a pseudoscalar pair instead of the scalar, the quasi-particle
masses would be $|\Delta-m_\mho|$ and $\Delta+m_\mho$ [C:CS-BDGP], and for a mixture of the two they are
$\sqrt{\Delta^2+m_\mho^2\mp2\Delta m_\mho\sin\varphi}$ [C:CS-BDGMIX]. The zero-point energy of the vacuum is lower for
the scalar pair than for the pseudoscalar pair [C:CS-SELS]: the $J^P=0^+$ condensate is selected, and the axion is its
$0^-$ partner.

## 6.3 The effective Lagrangians: kinetic plus potential

At low momentum the condensed phase is described by a field theory of its light modes: the pair field
$\Delta(x)=\rho(x)\,e^{i\phi(x)}$, which carries zeugon charge $q_\Delta=1$, the axion angle $\theta(x)$, and the zeugon.
[Def] The derivative expansion of each method gives, in Minkowski space,
$$\mathcal L^{X}=\underbrace{Z_\Delta^X\,(D_\mu\Delta)^*(D^\mu\Delta)+\tfrac12F_X^2\,\partial_\mu\theta\,\partial^\mu\theta
-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}}_{\mathcal L^X_{\rm kin}}
\;-\;\underbrace{\Big[V^X(|\Delta|)+V^X_{\rm ax}(\theta)\Big]}_{\text{potential}},$$
for each method $X\in\{\mathrm{CJT},\mathrm{HS},\mathrm{KS}\}$, with $D_\mu\Delta=(\partial_\mu+ig_\zeta q_\Delta\mathcal Z_\mu)\Delta$. The three methods differ in the potential and
in the decay constant:

* **HS:** $V^{\rm HS}=V_{\rm HS}(\Delta)$ of Section 4 with the projected coupling, $F_{\rm HS}^2=4\Delta^2\mathcal I_2$
  [C:CS-PS], and $Z_\Delta^{\rm HS}=2\mathcal I_2(\Delta^2)$ [C:CS-EFT].
* **KS:** $V^{\rm KS}=V_{\rm KS}(\Delta)$ of Section 5, with the same $F$ and $Z_\Delta$ as HS evaluated at the KS gap
  [A:AS-DERIV].
* **CJT:** the potential is the functional $V_{\rm CJT}[\Sigma]$ of Section 3, and $F_{\rm CJT}$ is the Pagels-Stokar
  constant of the momentum-dependent gap [C:CS-SETA]. The kinetic coefficient of the modulus of a momentum-dependent
  gap is NOT COMPUTED; only the phase part of $\mathcal L^{\rm CJT}_{\rm kin}$ is.

[Def] In each method the axion potential is the vacuum energy as a function of the angle $\theta$ between the phase of
the pair and that of the bare mass. For a constant gap the two pair sectors then have the masses
$M_\pm^2=\Delta^2+m_\mho^2\mp2\Delta m_\mho\cos\theta$, and
$$V_{\rm ax}(\theta)=-\tfrac12\big[\mathrm{Loop}(M_+^2)+\mathrm{Loop}(M_-^2)\big]+\text{const},$$
whose minimum is at $\theta=\pi/2$, the scalar pair [C:CS-AXMASS]. The kinetic coefficient of the phase is
$\tfrac12F^2$ by the definition of $F$; the statement that the modulus has the kinetic coefficient implied by the same
derivative expansion, $Z_\Delta=2\mathcal I_2$, is an assumption at leading order [A:AS-DERIV].

## 6.4 The effective field equations

**Worked example 4 (field equations and the Higgs mass of the zeugon).** The Euler-Lagrange equations of
$\mathcal L^X$ for $\Delta^*$, for $\mathcal Z_\nu$ and for $\theta$ are
$$Z_\Delta\,D_\mu D^\mu\Delta+\Delta\,\frac{\partial V^X}{\partial|\Delta|^2}=0,\qquad
\partial_\mu\mathcal Z^{\mu\nu}=ig_\zeta q_\Delta Z_\Delta\big[\Delta^*D^\nu\Delta-\Delta\,(D^\nu\Delta)^*\big],\qquad
F^2\,\partial_\mu\partial^\mu\theta+\frac{dV^X_{\rm ax}}{d\theta}=0$$
[C:CS-EFT]. In the ground state $\Delta=\rho_0$ is constant; choose the gauge in which it is real (the unitary gauge,
where the phase $\phi$ has been absorbed into $\mathcal Z_\mu$). The right side of the zeugon equation becomes
$-2g_\zeta^2q_\Delta^2Z_\Delta\rho_0^2\,\mathcal Z^\nu$, so the zeugon obeys the Proca equation of a massive spin-one
field,
$$\partial_\mu\mathcal Z^{\mu\nu}+M_\zeta^2\,\mathcal Z^\nu=0,\qquad M_\zeta^2=2g_\zeta^2q_\Delta^2Z_\Delta\rho_0^2=g_\zeta^2q_\Delta^2F^2$$
for $Z_\Delta=2\mathcal I_2$ and $F^2=4\rho_0^2\mathcal I_2$ [C:CS-EFT]. This is the Higgs mechanism, and it is the
self-consistency condition that the programs solve. Writing $\Delta=\rho e^{i\phi}$ shows that
$Z_\Delta|\partial\Delta|^2=Z_\Delta(\partial\rho)^2+Z_\Delta\rho^2(\partial\phi)^2$: the phase term is
$\tfrac12F^2(\partial\phi)^2$, and small oscillations of $\rho$ about $\rho_0$ have
$m_\sigma^2=V''(\rho_0)/(2Z_\Delta)=V''(\rho_0)/(4\mathcal I_2)$ [C:CS-EFT]. Small oscillations of $\theta$ about the
minimum have $m_{\rm ax}^2=V_{\rm ax}''(\pi/2)/F^2$ [C:CS-EFT], which for a constant gap gives
$$\frac{m_{\rm ax}}{m_\mho}=2\sqrt{\frac{\mathcal I_2(\Delta^2+m_\mho^2)}{\mathcal I_2(\Delta^2)}}\;\xrightarrow{\;m_\mho\to0\;}\;2$$
[C:CS-AXMASS]. For the momentum-dependent CJT gap the same procedure gives, to leading order in $m_\mho$,
$m_{\rm ax}^2/m_\mho^2=16J/F^2$ with $J=\int d\mu\,\Sigma^2/(k^2+\Sigma^2)^2$, which is $1.959$ for $m_{\rm ax}/m_\mho$ in set
A [C:CS-SETA]; vertex corrections to this mass are NOT COMPUTED.

![Axion potential $V_{\rm ax}(\theta)-V_{\rm ax}(\pi/2)$ for a constant gap $\Delta=0.2\Lambda_{\rm UV}$ and bare mass $m_\mho=0.02\Lambda_{\rm UV}$. The minima at $\theta=\pi/2$ and $3\pi/2$ are the scalar pair of either sign; the maxima are the pseudoscalar pair [C:CS-AXMASS] [C:CS-SELS].](../figures/condensate/fig_axion_potential.pdf)

# 7. Which pair condenses: the competition of channels

The gap equations of Sections 3 to 5 assume that the pair that condenses is the Lorentz scalar. This section tests
that assumption by computing every other pair channel with the same interaction.

**The method.** [Def] A pair of $\mho_1$ and the charge conjugate of $\mho_2$ is described by a $4\times4$ matrix
amplitude $\chi(p)$. In Euclidean space it is expanded in the independent Dirac structures of a given $O(4)$ spin $J$
and parity, each multiplied by a function of $|p|$. Linearizing the gap equation in $\chi$ gives, for each channel,
an integral operator $\mathcal A_c$ acting on these functions; the channel becomes unstable (pairs) when the largest
eigenvalue $\mu_c$ of $\lambda\mathcal A_c$ exceeds one, so its critical zeugon coupling is $\lambda_c=1/\mu_c$. With
the contact interaction included the operator is $\kappa\mathcal A^{\rm contact}_c+\lambda\mathcal A_c$, and a set of
couplings is unstable in channel $c$ when the factor $s_c$ by which both couplings must be scaled to reach the
threshold is below one. The twelve channels with $J=0,1,2$, both parities and both behaviours under $\gamma_5$, were
computed. Channels with $J\ge3$ are not computed and are assumed to bind more weakly [A:AS-JMAX].

**Checks.** The lists of structures are closed under the ladder kernel [C:CH-CLOSURE]; the operators agree element by
element between Rust and an independent Python evaluation [C:CH-KERNEL]; the leading eigenvalues agree between the
Rust eigen-solver and Wolfram [C:CH-EIG]; the scalar channel reproduces the known massless ladder limits $\tfrac14$
(Feynman gauge) and $\tfrac13$ (Landau gauge) [C:CH-LIMITS]; each channel and its $\gamma_5$ partner have the same
critical coupling [C:CH-G5]; and the contact operator is normalized so that its scalar channel has $\kappa_c=1$ at
$\lambda=0$ [C:CH-CONTACT], the same normalization as in Worked example 1.

**Result with the zeugon alone.** The Lorentz-scalar channel has the smallest critical coupling in Feynman and in
Landau gauge for $M_\zeta^2=0$, $0.0064$ and $0.04$; the next channel needs a coupling $3.2$ to $4.1$ times larger
[C:CH-ZEUGON].

**Result with the contact interaction and the zeugon.** The contact interaction attracts also in the spin-one pair
channels, with half the weight of the scalar channel, so it must be included. With both, for sets A, R and Z, both
gauges and $M_\zeta^2=0$ and $0.0064$, the scalar channel needs the smallest scaling of the couplings; in set A
(Feynman gauge, $M_\zeta^2=0.0064$) its leading eigenvalue is $1.197$, above one, and every other channel has an
eigenvalue at most $0.327$, below one, so the scalar is the only unstable channel [C:CH-COMB]. The pair that condenses
has $J=0$ and even parity, and its spin is $S=0$: it is the superfluid solution of the model.

![Leading eigenvalue of each pair channel, for zeugon exchange alone (left) and for set A with the contact interaction (right). The scalar channel J0-even is first in every case; the dashed line marks $\lambda=0.15$ of set A [C:CH-ZEUGON] [C:CH-COMB].](../figures/channels/fig_channel_ranking.pdf)

# 8. The recursion: adjusting the couplings until all three methods admit the superfluid

The task requires that all three methods admit the superfluid. The three methods do not agree for every coupling,
because the constant-gap methods have the higher critical line $\kappa_c=1-2\lambda$ (Section 4). [Def] The recursion
fixes $\lambda=0.3$ and starts from the pure zeugon ($\kappa=0$); at each step it solves all three methods
self-consistently, accepts a method as superfluid if its gap is at least $0.01\Lambda_{\rm UV}$, and, if any method
fails, raises $\kappa$ by $0.05$. The recursion stops at $\kappa=0.45$, where all three methods are superfluid; at the
previous step $\kappa=0.40$ the HS and KS gaps are still below $0.01\Lambda_{\rm UV}$ [C:CS-RECUR]. The end point is
benchmark set R. Benchmark set A, with $\lambda<\tfrac14$, is a second point at which all three methods are superfluid
[C:CS-SETA].

![Gap of each method along the recursion at $\lambda=0.3$. The CJT gap is nonzero at every step; the HS and KS gaps appear between $\kappa=0.40$ and $\kappa=0.45$ [C:CS-RECUR].](../figures/condensate/fig_recursion.pdf)

![Gap of each method as a function of the contact coupling at $\lambda=0.15$. The CJT gap appears near $\kappa=0.67$ and the HS and KS gaps near $\kappa=0.70$, the critical values of the two lines of Section 4 [C:CS-CJTCRIT] [C:CS-CONSTCRIT].](../figures/condensate/fig_gap_vs_kappa.pdf)

# 9. What is computed, what is assumed, and what is not computed

| question | answer | tag |
|:--|:--|:--|
| ground state of CJT, HS, KS | superfluid in sets A and R | C:CS-SETA, C:CS-SETR |
| pair that condenses | Lorentz scalar, $J^P=0^+$, $S=0$ | C:CH-COMB, C:CS-SELS |
| gap (one quasi-particle) | $\sqrt{\Delta^2+m_\mho^2}$ | C:CS-BDGS |
| amplitude mode | $2\Delta$ (HS) | C:CS-HSAMP |
| axion mass | $\to2m_\mho$ | C:CS-AXMASS |
| zeugon mass | $M_\zeta^2=g_\zeta^2q_\Delta^2F^2$ | C:CS-EFT |
| field equations | Section 6.4 | C:CS-EFT |
| who mediates | the zeugon (set A) | C:CS-MEDIATE |

**Assumptions.** The ladder truncation with a sharp cutoff and Feynman gauge [A:AS-LADDER]; the attractive sign of the
contact interaction [A:AS-ATTR]; the kinetic coefficient of the modulus of the pair field [A:AS-DERIV]; that channels
with $J\ge3$ bind more weakly [A:AS-JMAX]; and that the dark spinor couples to the Standard Model only through gravity
[A:AS-NOSM].

**Not computed.** The pole mass of the CJT quasi-particle, the CJT amplitude mode, the width of the KS amplitude mode
in set R, the vertex corrections to the axion mass, the corrections beyond the ladder (which would reduce its gauge
dependence), channels with $J\ge3$, the physical value of the cutoff $\Lambda_{\rm UV}$, and the coupling to gravity are
NOT COMPUTED in this document. The identification of the condensate, the axion and the zeugon with dark matter or dark
energy is also NOT COMPUTED here.

# Appendix A. Definitions

* **Amplitude mode**: the oscillation of the modulus $|\Delta|$ of the pair field about its value in the ground state.
* **Benchmark set**: a choice of the couplings $(\kappa,\lambda)$ at which the programs report full results: A
  $(0.9,0.15)$, R $(0.45,0.3)$, Z $(0,0.3)$.
* **CJT potential**: the effective potential of Cornwall, Jackiw and Tomboulis, a functional of the full propagator
  that is stationary at the physical propagator.
* **Condensate**: a nonzero vacuum expectation value of a product of fields, here of a pair of dark spinors.
* **Critical coupling**: the value of a coupling above which a nonzero gap exists.
* **Derivative expansion**: the expansion of an effective action in powers of derivatives of the fields; its leading
  terms are the potential and the kinetic terms.
* **Feynman and Landau gauges**: the choices $\xi=1$ and $\xi=0$ of the gauge parameter in the zeugon propagator.
* **Gap**: the least energy needed to create one fermionic excitation at rest in the paired vacuum.
* **Gap equation**: the condition that the effective potential be stationary; it determines the gap.
* **Higgs mechanism**: a gauge boson becomes massive by absorbing the phase of a charged condensate.
* **Hubbard-Stratonovich identity**: the rewriting of a four-fermion interaction with an auxiliary boson field.
* **Kohn-Sham method**: the replacement of an interacting system by a reference system of free (quasi-)particles in an
  effective potential chosen to minimize the energy functional.
* **Ladder (rainbow) truncation**: the approximation in which the fermion self-energy is the one-loop diagram with the
  full fermion propagator and the bare interaction.
* **Pagels-Stokar formula**: the expression of the decay constant of a composite Goldstone boson in terms of the gap
  function.
* **Pair channel**: the set of pair states of given $O(4)$ spin $J$, parity and behaviour under $\gamma_5$.
* **Proca equation**: the field equation $\partial_\mu\mathcal Z^{\mu\nu}+M^2\mathcal Z^\nu=0$ of a massive spin-one
  field.
* **Quasi-particle**: the elementary fermionic excitation of the paired vacuum, a mixture of a particle and a hole.
* **Superfluid**: a phase with a pair condensate; here the vacuum with $\Delta\ne0$.
* **Unitary gauge**: the gauge in which the condensate is real.

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $\mho_1,\mho_2$ | the two species of dark spinor |
| $\mathcal Z_\mu$, $\mathcal Z_{\mu\nu}$ | zeugon field and its field strength |
| $g_\zeta$, $\alpha_\zeta$ | zeugon gauge coupling, $\alpha_\zeta=g_\zeta^2/(4\pi)$ |
| $q_1,q_2$, $q_\Delta$ | zeugon charges of the species, $2$ and $-1$; charge of the pair, $1$ |
| $m_\mho$ | mass parameter of the dark spinor |
| $G_{\rm 4f}$ | strength of the four-fermion contact interaction |
| $\Lambda_{\rm UV}$ | momentum cutoff, the unit of all numbers |
| $\kappa$ | $G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$ |
| $\lambda$ | $\alpha_{\rm eff}/\pi=2\alpha_\zeta/\pi$ |
| $d\mu$ | $d^4k/(2\pi)^4$ |
| $\mathcal I$, $\mathcal I_2$, $\tilde I$, $\tilde I_2$ | loop integrals; $\tilde I=16\pi^2\mathcal I$, $\tilde I_2=16\pi^2\mathcal I_2$ |
| $\mathrm{Loop}$ | $4\int d\mu\ln(1+M^2/k^2)$ |
| $\bar D$ | angle-averaged zeugon propagator |
| $\Sigma(p)$ | CJT gap function |
| $s(k)$ | $\Sigma/(k^2+\Sigma^2)$ |
| $\mathcal K$ | ladder kernel of the gap equation |
| $\Delta$ | constant gap of HS and KS; pair field in Section 6 |
| $K$ | projected total coupling of the constant-gap methods |
| $\langle\!\langle\bar D\rangle\!\rangle$ | weighted average of $\bar D$ |
| $V_{\rm CJT}$, $V_{\rm HS}$, $V_{\rm KS}$ | the three effective potentials |
| $M_\zeta$ | zeugon mass |
| $F$ | decay constant of the pair phase (Pagels-Stokar) |
| $Z_\Delta$ | kinetic coefficient of the pair field |
| $\rho,\phi$ | modulus and phase of $\Delta$ |
| $\theta$ | axion angle (phase of the pair relative to the bare mass) |
| $m_{\rm ax}$, $m_\sigma$ | axion mass, amplitude-mode mass |
| $J$ | $O(4)$ spin of a pair channel; also $\int d\mu\,\Sigma^2/(k^2+\Sigma^2)^2$ in Section 6.4 |
| $\mu_c$, $\lambda_c$, $s_c$ | leading eigenvalue, critical zeugon coupling and critical scaling of channel $c$ |
