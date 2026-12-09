---
title: "Condensation of the dark spinors: CJT, Hubbard-Stratonovich and Kohn-Sham"
subtitle: "Stage 3 of PROJECT axion_composite: ground state, excitations, gap, effective Lagrangians and field equations of the spin-zero superfluid (revision 10, which adds the vacuum in which one chirality pairs in Section 7.6 and the channel table SP-CHANNELS at the start of Section 7; revision 9 added the limits on four-fermion terms of one species in Section 7.5; revision 8 added the search for a vacuum with both a pair condensate and a Dirac mass in Section 7.4; revision 7 added the full two-loop functional in Section 7.3; revision 6 which answers the remaining findings of the fourth audit; revision 5.1 followed the comparison with seven published papers)"
date: "2026-12-09"
---

# 1. What this document does, and how to read it

The dark sector of this project contains two species of a four-component fermion field, the **dark spinor**
$\mho_1,\mho_2$, and one abelian gauge field of its own, the **zeugon** $\mathcal Z_\mu$. The dark spinor carries no
charge of the Standard Model and couples to the Standard Model only through gravity [A:AS-NOSM]. Two dark spinors of
different species attract each other in two ways: by a four-fermion contact interaction (the quartic part of the
potential of the model) and by the exchange of a zeugon. This document answers five questions.

1. **Does the attraction produce a condensate of pairs (a superfluid)?** We compute the answer with three different
   methods: the effective potential of Cornwall, Jackiw and Tomboulis (CJT), built from two-particle-irreducible
   diagrams (diagrams that do not fall apart when two propagator lines are cut), the
   Hubbard-Stratonovich auxiliary field (HS), and a Kohn-Sham construction (KS). For each we give the ground state,
   the first excited states and the gap.
2. **Which pair condenses?** We compare the pair channels of one $\mho_1$ and one $\mho_2$ (the mixed-species
   channels) of $O(4)$ spin $J\le2$ (Section 7.1) and find that in set A the pair doublet of $J=0$ condenses
   [C:CH-COMB]; the bare mass of the dark spinor then selects its Lorentz-scalar member, of spin zero [C:CS-SELS].
   Pairs of one species and the particle-antiparticle channels are computed as well, in the *normal vacuum* (the
   vacuum without a condensate): in set A none of them is unstable there except the Dirac-mass channel of $\mho_1$ in
   the Feynman gauge [C:CH-SAMESP] [C:MC-NORMAL]; and, with the contact interaction of the model, which has no
   operator of two fields of one species [A:AS-NOSAME], the paired vacuum is stable against the Dirac mass (Section
   7.2) [C:MC-STAB].
3. **Does the pairing beat the competing dynamical Dirac mass?** The same zeugon also attracts a dark spinor and its
   own antiparticle, which would give the dark spinor a mass instead of pairing it. We compute this competition;
   its comparison of energies holds within the CJT potential, whose omitted parts Section 3 lists [C:CS-CJTSTAT];
   Section 7.3 computes those parts, and with them the paired vacuum of set A remains the lowest in both gauges
   [C:TL-SETA-ORDER]. Section 7.4 looks for a vacuum with both a pair condensate and a Dirac mass and reaches none
   [C:CX-NOCOEX]. Section 7.5 asks how large a four-fermion term of one species may be: within $V_{\rm CJT}$
   and one term at a time, the paired vacuum stays below the mass phase up to $r_1=0.385$ and $r_2=0.576$, and the
   normal vacuum keeps its channels of one species stable down to $r_1=-0.775$ and $r_2=-0.613$ [C:SS-WINDOW]. Section 7.6 shows that, within $V_{\rm CJT}$ and with zero Dirac masses, a vacuum in which only one chirality pairs lies above the paired vacuum and is unstable
   [C:OC-ORDER] [C:OC-STAB].
4. **What are the effective Lagrangians?** For each method we write $\mathcal L=\mathcal L_{\rm kin}-V$, a kinetic
   part plus a potential part, and derive the field equations of the condensate, the zeugon and the axion.
5. **For which couplings do all three methods agree that there is a superfluid?** We adjust the couplings step by
   step (a recursion) until all three methods admit the superfluid, in two gauges, and the superfluid is stable
   against the Dirac mass.

The answer to the last question is a window of couplings: eleven of the twelve points of the grid of Section 8
satisfy every requirement [C:MC-WINDOW]. The benchmark set A, $(\kappa,\lambda)=(0.9,0.15)$, defined in Section 2, is an
interior point of this window, chosen by convention; its four neighbours on the grid also satisfy every requirement
[C:MC-WINDOW]. Two other sets that were studied on the way, R and Z, are reported because they show why the
requirements are needed; both are excluded.

The reader is assumed to know the Dirac equation, Feynman diagrams at one loop, and the idea of spontaneous symmetry
breaking, at the level of a first course in quantum field theory. Every other notion is defined where it is first
used and again in Appendix A; every symbol is listed in Appendix B.

**How the statements are checked.** Every statement of physics carries a tag in square brackets. [Def] A tag of the
form C:ID means that the statement was *computed* by programs of the project, and ID is the name of the claim in the
project's claims ledger, which records the checks that test it, the programming languages of those checks and the
programs that run them; every such check passes. The statement itself is always written out in full here, so the
reader never needs the ledger to follow the argument. A tag A:ID marks an *assumption*, and the tag Def marks a
definition, a convention or a step of algebra or of reasoning shown in the text; a tag R:ID marks a result cited from
the literature, whose reference is given in the text. Every statement that something is absent was computed in at
least two independent programming languages, except where the text says that it rests on an argument, on a cited
result or on an assumption. Most results are computed by programs in Rust and checked independently by programs in Python or in the
Wolfram Language; the results that were checked in one language only are listed in Section 9.

# 2. The setting: couplings, units, loop integrals and the truncation

**The model in one paragraph.** [Def] The Lagrangian density of the two species of dark spinor, of common mass
parameter $m_\mho$, coupled to the zeugon with charges $q_1,q_2$ and gauge coupling $g_\zeta$, is
$$\mathcal L=\sum_{i=1,2}\bar\mho_i\big(i\gamma^\mu D_\mu-m_\mho\big)\mho_i-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}
+G_{\rm 4f}\big(\bar\mho_1\gamma^\mu\mho_1\big)\big(\bar\mho_2\gamma_\mu\mho_2\big),\qquad
D_\mu=\partial_\mu+ig_\zeta q_i\mathcal Z_\mu ,$$
with $\mathcal Z_{\mu\nu}=\partial_\mu\mathcal Z_\nu-\partial_\nu\mathcal Z_\mu$, metric $\eta=\mathrm{diag}(1,-1,-1,-1)$
and natural units, in which the reduced Planck constant $\hbar$ and the speed of light are one. The charges are $q_1=2$ and $q_2=-1$, so the pair $\mho_1\mho_2$ has charge
$q_\Delta=q_1+q_2=1$ and the product that enters one-zeugon exchange between the two species is $q_1q_2=-2$. The
positive sign of $G_{\rm 4f}$ is the one that attracts in the scalar pair channel; it is an assumption of the model
[A:AS-ATTR]. The mass term is the quadratic part and the current-current term the quartic part of the
self-interaction potential of the dark spinor.

**Chirality, the pair fields and the Peccei-Quinn rotation.** [Def] The Dirac matrices $\gamma^\mu$ of Minkowski space
are taken in the chiral basis, in which the chirality matrix is
$\gamma^{\rm ch}=i\gamma^0\gamma^1\gamma^2\gamma^3= \mathrm{diag}(-1,-1,1,1)$; the upper two components of a dark spinor
form its left-handed part $\mho_L$ ($\gamma^{\rm ch}=-1$) and the lower two its right-handed part $\mho_R$. With the
second Pauli matrix $\sigma_2$, the Lorentz-scalar pair operators of the two species are
$\Delta_{LL}=\mho_{1L}^{\mathsf T}(i\sigma_2)\mho_{2L}$ and $\Delta_{RR}=\mho_{1R}^{\mathsf T}(i\sigma_2)\mho_{2R}$, and
their combinations $\Delta_S=-(\Delta_{LL}+\Delta_{RR})$ and $\Delta_P=\Delta_{LL}-\Delta_{RR}$ are the scalar (spin
zero and even parity, $0^+$) and the pseudoscalar ($0^-$) pair [C:MA-PARITY]. [Def] The Peccei-Quinn (PQ) rotation by an
angle $\beta_{\rm PQ}$ acts on both species as $\mho_i\to e^{+i\beta_{\rm PQ}\gamma^{\rm ch}}\mho_i$. It multiplies
$\mho_L$ by $e^{-i\beta_{\rm PQ}}$ and $\mho_R$ by $e^{+i\beta_{\rm PQ}}$, hence $\Delta_{LL}$ by
$e^{-2i\beta_{\rm PQ}}$ and $\Delta_{RR}$ by $e^{+2i\beta_{\rm PQ}}$, so that
$\Delta_S\to\cos(2\beta_{\rm PQ})\,\Delta_S+i\sin(2\beta_{\rm PQ})\,\Delta_P$: it rotates the scalar pair into the
pseudoscalar one. (The ledger entry MA-BREAK2 lists the PQ charges of $\Delta_{LL}$, $\Delta_{RR}$ as $(2,-2)$, that
is, with the opposite sign of the angle; the two conventions describe the same rotation.) The zeugon coupling and the contact term contain the dark spinors only through vector currents, which
do not change under it; the mass term does. In the effective description of Section 6 the pair operators are represented
by pair fields with the same charges and parity, denoted by the same letters.

**A remark on the word superfluid.** The pair carries the charge $q_\Delta$ of the gauged $\mathrm U(1)_\zeta$. A gauge
symmetry cannot be broken spontaneously in the strict sense (Elitzur's theorem): without a fixed gauge only
gauge-invariant operators can have nonzero expectation values [R:LIT-ELITZUR] (S. Elitzur, Physical Review D 12, 3978
(1975)). A nonzero pair amplitude is therefore a statement made in a fixed gauge, and the paired phase is, strictly, a
*Higgs phase*; its gauge-invariant content, the massive zeugon and the gap of the fermions, is the same in every gauge.
Following common usage we call it a superfluid.

**Dimensionless couplings.** [Def] All momenta are Euclidean (after the rotation $k^0=ik_4$) and bounded by a sharp
cutoff, $k^2\le\Lambda_{\rm UV}^2$; the cutoff is the unit of every number in this document, $\Lambda_{\rm UV}=1$. The
contact coupling is measured by $\kappa=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$ and the zeugon coupling by
$\lambda=\alpha_{\rm eff}/\pi$ with the effective fine-structure constant $\alpha_{\rm eff}=|q_1q_2|\,\alpha_\zeta=2\alpha_\zeta$
and $\alpha_\zeta=g_\zeta^2/(4\pi)$.

**Benchmark sets.** [Def] The programs report full results at three choices of $(\kappa,\lambda)$: set A
$(0.9,0.15)$, set R $(0.45,0.3)$ and set Z $(0,0.3)$. Set R is the end point of the first step of the recursion of
Section 8, set Z has the zeugon alone, and set A is the end point of the second step, chosen by convention as an
interior point of the window of viable couplings found there [C:MC-WINDOW]. Set A is the only one of the three sets
that survives: set R fails in the Landau gauge and against a dynamical Dirac mass, and set Z has no pair amplitude
above the threshold of Section 6.1 and is unstable against a Dirac mass [C:MC-SETR-L] [C:MC-STAB] [C:CS-SETZ]. The
gap equations of Sections 3 to 5 are solved at $m_\mho=0$.

**Pair amplitude and gap.** [Def] Two quantities must be kept apart. The *pair amplitude* is the pairing
(off-diagonal) part of the self-energy, the part of the inverse propagator that the interaction adds to the free one:
a constant $\Delta$ in the HS and KS methods, a function $\Sigma(p)$ of the Euclidean momentum in the CJT method. The
*gap* is the least energy needed to create one fermionic excitation at rest. The two are equal for a constant pair
amplitude at $m_\mho=0$ (Section 6.2). For the momentum-dependent CJT pair amplitude the gap is the mass at the pole of
the propagator of the quasi-particle, which is NOT COMPUTED; the tables quote $\Sigma(0)$ instead. By a convention of
the literature the word gap in the names *gap equation*, *gap condition*, *gap function* and *constant-gap method*
refers to the pair amplitude; these names are kept.

**The truncation and the gauge.** All three methods are solved in the ladder (rainbow) truncation: the fermion
self-energy is the one-loop diagram with the full (paired) fermion propagator and the bare interaction, the
wave-function factor of the fermion (the factor that multiplies $\gamma^\mu k_\mu$ in its inverse propagator at
momentum $k$, one for a free field) is set to one, and the cutoff is sharp. Every conclusion about the existence and
the stability of the superfluid is tested in two gauges of the zeugon propagator, the Feynman gauge and the Landau
gauge, and is drawn only when it holds in both; the derived quantities (the decay constant, the amplitude-mode mass,
the axion mass) of every set and the first step of the recursion are given in the Feynman gauge only, while the
existence and the stability of the superfluid of set R are tested in both gauges [A:AS-LADDER]. The
truncation omits the would-be Goldstone boson that accompanies a massive gauge boson in a general ($R_\xi$) gauge,
whose mass squared is $\xi M_\zeta^2$ and which couples to the fermions, and a wave-function factor of one is
self-consistent in the rainbow truncation only in the Landau gauge. Agreement between the two gauges is therefore a
test within the truncation, not a check of gauge invariance [A:AS-LADDER]. The results of the ladder depend on the
gauge, which is why both gauges are used; the corrections beyond the ladder are NOT COMPUTED (Section 9). Nothing
in the model makes these corrections small: each loop of the gap equation sums the states of one pair of species, so
there is no large number of internal states (such as a number of colours) whose inverse would suppress the loops that
the truncation omits [Def]. Within the ladder, the only measure of the uncertainty in this document is the spread of the results: in set
A the pair amplitude is $0.2328$ (CJT, $\Sigma(0)$), $0.1992$ (HS) and $0.1869$ (KS) in the Feynman gauge
[C:CS-SETA] and $0.1743$, $0.1506$ and $0.1417$ in the Landau gauge [C:MC-SETA-L], in units of the cutoff, so the
methods differ by up to a quarter and the gauges by up to a third [Def]. The energies have a further uncertainty that
this spread does not measure: all three potentials keep only the pairing part of the interaction and leave out other
parts of the two-loop functional (Section 3) [C:CS-CJTSTAT]. Section 7.3 computes them for the CJT method: in set A they
reduce the condensation energy by a factor of $15$ in the Feynman gauge and raise it by $12$ per cent in the Landau
gauge [C:TL-SETA].

**How the gauge enters.** [Def] The Euclidean Dirac matrices are $\gamma_4=\gamma^0$ and $\gamma_j=i\gamma^j$
($j=1,2,3$); they obey $\{\gamma_\mu,\gamma_\nu\}=2\delta_{\mu\nu}$, and in Euclidean formulas the chirality matrix
$\gamma^{\rm ch}$, which squares to one and anticommutes with every $\gamma_\mu$, is written $\gamma_5$. The Euclidean
zeugon propagator of mass $M_\zeta$ in a covariant gauge with parameter $\xi$ is
$D_{\mu\nu}(\ell)=\big[\delta_{\mu\nu}-(1-\xi)\,\ell_\mu\ell_\nu/(\ell^2+\xi M_\zeta^2)\big]/(\ell^2+M_\zeta^2)$, with the
momentum transfer $\ell=p-k$ between the external momentum $p$ and the loop momentum $k$. The Feynman gauge is
$\xi=1$, with $D_{\mu\nu}=\delta_{\mu\nu}/(\ell^2+M_\zeta^2)$, and the Landau gauge is $\xi=0$, with
$D_{\mu\nu}=\big[\delta_{\mu\nu}-\hat\ell_\mu\hat\ell_\nu\big]/(\ell^2+M_\zeta^2)$ and $\hat\ell=\ell/|\ell|$. In the gap equation of a Lorentz-scalar self-energy the propagator
enters between two vertices as $\gamma_\mu\gamma_\nu D_{\mu\nu}$. Since $\gamma_\mu\gamma_\mu=4$ and
$\gamma_\mu\gamma_\nu\hat\ell_\mu\hat\ell_\nu=\hat\ell^2=1$, this is $4/(\ell^2+M_\zeta^2)$ in the Feynman gauge and
$3/(\ell^2+M_\zeta^2)$ in the Landau gauge. Hence the Landau-gauge ladder kernel of the zeugon is the
Feynman-gauge kernel with $\lambda$ replaced by $\tfrac34\lambda$ [C:MC-LANDAU]. The contact term contains no
propagator of the zeugon and does not depend on the gauge [Def]. The Higgs relation between the zeugon mass and the
decay constant, $M_\zeta^2=2\pi^2\lambda F^2$ (Section 6.4), holds in both gauges [C:CS-EFT], but the value of
$M_\zeta$ inherits the gauge dependence of $F$ in the ladder: in set A the CJT method gives $M_\zeta=0.08276$ in the
Feynman and $0.06959$ in the Landau gauge [C:CS-SETA] [C:MC-SETA-L].

**Loop integrals.** [Def] We write $\int_k f=\int d^4k\,f/(2\pi)^4$ for the Euclidean momentum integral; for an
integrand that does not depend on the direction of $k$ it reduces to $\int k^2\,dk^2\,f/(16\pi^2)$. Define
$$\mathcal I(M^2)=\int_k\frac1{k^2+M^2},\qquad \mathcal I_2(M^2)=\int_k\frac1{(k^2+M^2)^2},\qquad
\mathrm{Loop}(M^2)=4\int_k\ln\!\Big(1+\frac{M^2}{k^2}\Big),$$
where $M^2\ge0$ is a squared mass.
With $\Lambda_{\rm UV}=1$ their closed forms are
$$16\pi^2\,\mathcal I=\tilde I(M^2)=1-M^2\ln\!\big(1+M^{-2}\big),\qquad
16\pi^2\,\mathcal I_2=\tilde I_2(M^2)=\ln\!\big(1+M^{-2}\big)-\frac1{1+M^2},$$
$$\mathrm{Loop}(M^2)=\frac1{8\pi^2}\Big[\ln(1+M^2)+M^2-M^4\ln\!\big(1+M^{-2}\big)\Big]$$
[C:CS-LOOPS].

**The zeugon propagator, averaged over angles.** [Def] The gap equations below need the scalar factor
$1/((p-k)^2+M_\zeta^2)$ averaged over the angle between the four-vectors $p$ and $k$. With
$(p-k)^2=p^2+k^2-2|p||k|\cos\vartheta$ and the four-dimensional angular weight $\tfrac2\pi\sin^2\vartheta\,d\vartheta$
the standard integral gives
$$\bar D(p,k;M_\zeta^2)=\frac{2}{\omega_{pk}+\sqrt{\omega_{pk}^2-4p^2k^2}},\qquad \omega_{pk}=p^2+k^2+M_\zeta^2 .$$
[Def] For $M_\zeta=0$ one has $\omega_{pk}=p^2+k^2$ and $\sqrt{\omega_{pk}^2-4p^2k^2}=|p^2-k^2|$, so the denominator is
$2\max(p^2,k^2)$ and $\bar D=1/\max(p^2,k^2)$.

**Worked example 1 (the critical contact coupling).** Differentiating under the integral sign,
$\frac{d}{dM^2}\mathrm{Loop}(M^2)=4\int_k\frac1{k^2+M^2}=4\,\mathcal I(M^2)$, and differentiating once more,
$\frac{d\mathcal I}{dM^2}=-\mathcal I_2$, that is $\tilde I\,'=-\tilde I_2$. At $M=0$ the closed form gives
$\tilde I(0)=1$, so $\mathcal I(0)=1/(16\pi^2)$. In Section 4 the gap condition of the contact interaction alone is
$G_{\rm 4f}\cdot4\mathcal I(\Delta^2)=1$; it has a solution $\Delta>0$ exactly when $G_{\rm 4f}$ exceeds
$G_c=1/(4\mathcal I(0))=4\pi^2/\Lambda_{\rm UV}^2$, that is when $\kappa>1$ [C:CS-HSGC]. This is why $\kappa$ is
defined with the factor $4\pi^2$: the contact interaction alone condenses for $\kappa>1$. This is the critical
coupling of a contact interaction of the type of Nambu and Jona-Lasinio [R:LIT-NJL] (Y. Nambu and G. Jona-Lasinio,
Physical Review 122, 345 (1961)), which above it gives a fermion a mass and produces a massless pseudoscalar bound
state; the same mechanism near its critical coupling makes the Higgs boson a bound state of top quarks in the model of
Bardeen, Hill and Lindner [R:LIT-BHL] (W. A. Bardeen, C. T. Hill and M. Lindner, Physical Review D 41, 1647 (1990)).
In both the condensate joins a fermion and an antifermion; here it joins two fermions of different species [Def]. Every benchmark set has
$\kappa<1$, so in each of them the contact interaction alone does not condense, in any of the three methods
[C:CS-HSGC] [C:CS-CJTCRIT] [C:CS-NOZEUGON].

# 3. Method 1: the CJT effective potential

**The idea.** The effective potential of Cornwall, Jackiw and Tomboulis is a function of the full fermion propagator,
not only of the expectation values of fields. In the paired phase the propagator contains an anomalous
(particle-particle) part, the *pairing gap function* $\Sigma(p)$, which is the pair amplitude of the CJT method and
depends on the Euclidean momentum $p$. The
vacuum is a propagator at which the CJT potential is stationary; this condition is the gap equation.

**The gap equation.** [Def] In the ladder truncation [A:AS-LADDER] the gap function of the Lorentz-scalar pair obeys
$$\Sigma(p)=\int_0^{\Lambda_{\rm UV}^2}dk^2\,k^2\,\big[\kappa+\lambda_g\,\bar D(p,k;M_\zeta^2)\big]\,
\frac{\Sigma(k)}{k^2+\Sigma(k)^2}\equiv(\mathcal K s)(p),\qquad s(k)=\frac{\Sigma(k)}{k^2+\Sigma(k)^2},$$
where $\lambda_g=\lambda$ in the Feynman gauge and $\lambda_g=\tfrac34\lambda$ in the Landau gauge (Section 2). The
first term in the bracket is the contact interaction, which gives a constant contribution, and the second is the
exchange of one zeugon, which falls off for large momentum. The equation always has the solution $\Sigma=0$, the
normal (unpaired) vacuum; a superfluid is a solution with $\Sigma\ne0$.

**The CJT potential.** [Def] The CJT potential, measured from the normal vacuum, is the functional
$$V_{\rm CJT}[\Sigma]=\int_k\Big[-4\ln\!\Big(1+\frac{\Sigma^2}{k^2}\Big)+\frac{8\Sigma^2}{k^2+\Sigma^2}\Big]
-4\int_k s(k)\,(\mathcal K s)(k).$$
Here $S_0$ is the free propagator, $S$ the propagator with the pair amplitude, and Tr the trace over momenta and over
all components of the paired fields. The first term is $-\mathrm{Tr}\ln(S^{-1}S_0)$, the logarithm of the *fermion
determinant* (the determinant of the inverse propagator, which the integral over the fermion fields produces)
measured from the free one; the second term is $-\mathrm{Tr}(S_0^{-1}S-1)$; the minus signs in front of
both are those of a closed fermion loop. The third term is the two-particle-irreducible ladder interaction.

**What the CJT potential leaves out.** [Def] In the paired vacuum the fermion propagator has *pairing* components,
which turn a dark spinor into the antiparticle of its partner and so change the number of particles by two, and
*normal* components, which do not change it. The third term of $V_{\rm CJT}$ is the exchange of the contact
interaction and of one zeugon between two pairing components only. The two-loop two-particle-irreducible functional
of the same approximation has two further parts. The first is the exchange of one zeugon between two normal
components (the contact interaction has no such part, because its direct term needs the expectation value of a vector
current, which a Lorentz-invariant vacuum does not have, Section 7.2). Varied with respect to the propagator, this
part gives the ordinary self-energy of a dark spinor: a wave-function factor, which the ladder of Section 2 sets to
one, and a Dirac mass, whose part of the exchange is kept for the phase with a Dirac mass of Section 7.2; the
components that carry the momentum of the fermion are left out in both phases. It is of the same order in the zeugon
coupling as the pairing part, because both come from the exchange of one zeugon. The second is the set of terms of
the zeugon itself, which would make the zeugon propagator a variable to be determined together with that of the
fermions; here the zeugon propagator is held at the mass that the Higgs relation of Section 6 gives. The HS potential
of Section 4 keeps the zeugon only through its pairing part, projected onto a constant pair amplitude, and the KS
potential of Section 5 is $V_{\rm CJT}$ evaluated on a constant pair amplitude, so both leave out the same parts.
Section 7.3 computes the parts left out for the CJT method, with the zeugon of the paired vacuum held at the mass of the
Higgs relation [A:AS-MASSONLY] and without the vacuum polarization of the dark spinors [A:AS-QUENCH]. The stationarity of $V_{\rm CJT}$ on the gap equation and its value at a
stationary point, derived below, are exact statements about the functional as defined here [C:CS-CJTSTAT]. Every
comparison of energies in this document, of the paired vacuum with the normal vacuum below and with the phase with a
Dirac mass in Section 7.2, therefore holds within $V_{\rm CJT}$, and the parts left out could reverse it
[C:CS-CJTSTAT]; for set A, Section 7.3 shows that they do not reverse it [C:TL-SETA-ORDER].

**Worked example 2 (stationarity and the value at the stationary point).** Vary $\Sigma$ at one momentum $k$. The
derivative of the first term is $-8s$; that of the second is $16\Sigma k^2/(k^2+\Sigma^2)^2$; the kernel of the third
term is symmetric, so its derivative is $-8(\mathcal K s)\,ds/d\Sigma$ with $ds/d\Sigma=(k^2-\Sigma^2)/(k^2+\Sigma^2)^2$.
Adding the three gives
$$\frac{\delta V_{\rm CJT}}{\delta\Sigma(k)}\propto\frac{8(k^2-\Sigma^2)}{(k^2+\Sigma^2)^2}\big[\Sigma(k)-(\mathcal K s)(k)\big],$$
so the potential is stationary exactly on the gap equation [C:CS-CJTSTAT] (at an isolated momentum where
$k^2=\Sigma(k)^2$ the prefactor gives no condition, and there the gap equation holds by the continuity of $\Sigma$);
on a solution $s\,\mathcal K s=s\Sigma=\Sigma^2/(k^2+\Sigma^2)$
and the value of the potential reduces to
$$V_{\rm CJT}\big|_{\rm stat}=-4\int_k\Big[\ln\!\Big(1+\frac{\Sigma^2}{k^2}\Big)-\frac{\Sigma^2}{k^2+\Sigma^2}\Big]$$
[C:CS-CJTSTAT]. The bracket is positive for every $\Sigma\ne0$ (because $\ln(1+y)>y/(1+y)$ for $y>0$), so within $V_{\rm CJT}$ a
nonzero solution lies below the normal vacuum.

**The critical line.** Linearizing the gap equation in $\Sigma$ gives the boundary between the normal and the paired
phases. In the ladder, in the Feynman gauge and with a massless zeugon, it is the line
$\kappa_c(\lambda)=\tfrac14\big(1+\sqrt{1-4\lambda}\big)^2$ for $\lambda\le\tfrac14$ [C:CS-CJTCRIT]. For
$\lambda>\tfrac14$ the line ends: in the Feynman gauge the zeugon alone is then strong enough, and set Z
($\kappa=0$, $\lambda=0.3$) has a paired CJT solution with $\Sigma(0)\,e^{\pi/\sqrt{4\lambda-1}}=4.03$ [C:CS-SETZ]. This
value is consistent with the essential-singularity scaling that Miransky found for the massless ladder just above its
critical coupling $\alpha_c$, $\Sigma(0)\propto\Lambda_{\rm UV}\exp\!\big(-\pi/\sqrt{\alpha_{\rm eff}/\alpha_c-1}\big)$
[R:LIT-MIRANSKY] (V. A. Miransky, Nuovo Cimento A 90, 149 (1985)); in the Feynman gauge $\alpha_c=\pi/4$, so
$\alpha_{\rm eff}/\alpha_c=4\lambda$ [Def]. A single value of $\lambda$ cannot test that scaling [C:CS-SETZ]. In the
Landau gauge the massless critical coupling is $\lambda=\tfrac13$, that is $\alpha_c=\pi/3$, the value found by Fukuda
and Kugo [R:LIT-FUKUGO] (R. Fukuda and T. Kugo, Nuclear Physics B 117, 250 (1976)); the Feynman-gauge value
$\tfrac14$ follows from it, because the Feynman-gauge kernel is $\tfrac43$ times the Landau-gauge kernel
[C:MC-LANDAU]. In the Landau gauge the normal vacuum of set Z is linearly stable: its critical scaling (Section 7.1)
is $r_c=1.148>1$ [C:CH-GAUGE], so no CJT pair amplitude bifurcates from it; a solution far from the normal vacuum is
not excluded by this test. The statement "for
$\lambda>\tfrac14$ the zeugon alone pairs" is therefore a statement about the Feynman-gauge ladder only.

**How it is solved.** [Def] The Rust program discretizes $t=\ln k^2$ on $[-40,0]$ with 400 Gauss-Legendre nodes and
solves the gap equation by Picard iteration at a fixed zeugon mass; the zeugon mass is then made self-consistent
(Section 6). Independently, a Python program solves the same discretized CJT, HS and KS problems by Newton's method on
a common grid of 120 nodes, and the two agree to a relative deviation of at most $1.1\times10^{-7}$ for sets A, R and
Z [C:CS-XCHECK]. Doubling the number of nodes changes the values of set A by at most $1.6\times10^{-7}$ (relative)
[C:CS-GRID].

![CJT pair amplitudes (gap functions) $\Sigma(p)$ of the three benchmark sets A, R and Z in the Feynman gauge, in units of the cutoff. The pair amplitude is nearly constant at low momentum and falls off near the cutoff; in set Z (zeugon only) it is about sixty-five times smaller than in set A [C:CS-SETZ].](../figures/condensate/fig_cjt_gap_profiles.pdf)

# 4. Method 2: the Hubbard-Stratonovich auxiliary field

**The idea.** [Def] A four-fermion interaction can be rewritten exactly by introducing an auxiliary boson field
$\Delta(x)$ for the pair. Explicitly, for a coupling $G>0$ and a pair operator $\Phi=\mho_1^{\rm T}\mathcal C\mho_2$
($\mathcal C$ a fixed matrix that makes $\Phi$ a Lorentz scalar), the Gaussian integral
$$\int\mathcal D\Delta\,\mathcal D\Delta^*\;\exp\!\Big\{i\!\int\!d^4x\Big[-\frac{|\Delta|^2}{G}+\Delta^*\Phi+\Phi^\dagger\Delta\Big]\Big\}
=\mathcal N\,\exp\!\Big\{i\!\int\!d^4x\;G\,\Phi^\dagger\Phi\Big\},$$
with a constant $\mathcal N$, is obtained by completing the square, $\Delta\to\Delta+G\Phi$. This is the
Hubbard-Stratonovich identity: the quartic term $G\,\Phi^\dagger\Phi$ is traded for a term quadratic in the fermions.
The fermions can then be integrated out, which gives an effective potential for $\Delta$ alone. At its minimum
$\Delta$ is the pair condensate. The current-current interaction of the model, rewritten by a *Fierz rearrangement*
(the identity that rewrites a product of two fermion bilinears as a sum of products of other bilinears, with the four
fermion fields in another order) as a sum of products of pair operators, contains $\Phi^\dagger\Phi$ in its scalar
part with the coefficient $+G_{\rm 4f}$ [C:MA-FIERZSP]; it is attractive when $G_{\rm 4f}>0$, and that sign is an
assumption of the model [A:AS-ATTR].

**The HS potential.** [Def] For a constant pair field and a constant projected coupling $K$ (defined below, in the
units of $\kappa$) the HS potential, measured from the normal vacuum, is
$$V_{\rm HS}(\Delta)=\frac{\Delta^2}{4\pi^2K}-\mathrm{Loop}(\Delta^2).$$
The first term is the cost of the auxiliary field, the second the energy gained by the fermions when they acquire the
pair amplitude $\Delta$. By Worked example 1, $dV_{\rm HS}/d\Delta=2\Delta\big[1-K\tilde I(\Delta^2)\big]/(4\pi^2K)$, so the gap condition is
$K\,\tilde I(\Delta^2)=1$ [C:CS-HSGC].

**Including the zeugon.** The HS identity is exact only for a contact interaction. The zeugon is included by projecting
its exchange onto constant pair amplitudes. [Def] The projected coupling is
$$K(\Delta,M_\zeta)=\kappa+\lambda_g\,\langle\!\langle\bar D\rangle\!\rangle,\qquad
\langle\!\langle\bar D\rangle\!\rangle=\frac{\int_0^{\Lambda_{\rm UV}^2}\!dp^2\int_0^{\Lambda_{\rm UV}^2}\!dk^2\;w(p)\,\bar D(p,k;M_\zeta^2)\,w(k)}
{\Big(\int_0^{\Lambda_{\rm UV}^2}dk^2\,w(k)\Big)^2},\qquad w(k)=\frac{k^2}{k^2+\Delta^2},$$
the average of the angle-averaged zeugon propagator weighted with the function $w(k)$. The weight comes from the gap
equation of Section 3: for a constant pair amplitude $k^2s(k)=\Delta\,w(k)$, so $w(k)\,dk^2$ is the measure with which
the gap equation integrates the kernel, and $\int_0^{\Lambda_{\rm UV}^2}dk^2\,w(k)=\tilde I(\Delta^2)$ [Def]. As
$\Delta\to0$ and $M_\zeta\to0$ the average tends to $2$, so in the Feynman gauge the constant-gap methods condense
when $\kappa>1-2\lambda$ [C:CS-CONSTCRIT]. With $\lambda_g=\tfrac34\lambda$ the same line in the Landau gauge is
$\kappa>1-\tfrac32\lambda$, and the CJT line of Section 3 becomes $\kappa_c=\tfrac14\big(1+\sqrt{1-3\lambda}\big)^2$ for
$\lambda\le\tfrac13$ [Def] [C:CS-CONSTCRIT] [C:CS-CJTCRIT] [C:MC-LANDAU]. In each gauge the constant-gap line lies
above the CJT line (compare the two curves of the figure below): at the same couplings the CJT pair amplitude appears
first [C:CS-CJTCRIT] [C:CS-CONSTCRIT].

**A bound on the projected coupling.** [Def] The average never exceeds its limit $2$. First,
$\bar D(p,k;M_\zeta^2)\le\bar D(p,k;0)=1/\max(p^2,k^2)$, because $\bar D$ decreases as $M_\zeta^2$ grows. Second, with
$W(u)=\int_0^udk^2\,w(k)$, the double integral of $w(p)\,w(k)/\max(p^2,k^2)$ equals
$2\int_0^{\Lambda_{\rm UV}^2}dp^2\,w(p)\,W(p^2)/p^2$, by the symmetry of the integrand. Because $w(k)$ increases with
$k^2$, its mean $W(u)/u$ over the interval from $0$ to $u$ increases with $u$, so $W(u)/u\le W(\Lambda_{\rm UV}^2)$ in
units of the cutoff, and the double integral is at most $2\,W(\Lambda_{\rm UV}^2)^2$. Hence
$\langle\!\langle\bar D\rangle\!\rangle\le2$ and $K\le\kappa+2\lambda_g\le\kappa+2\lambda$ [Def]. On a grid of pair
amplitudes and zeugon masses the programs find values of the average up to $2.0012$ (Rust) and $2.0122$ (Python), at
$\Delta=10^{-4}$ and $M_\zeta=0$, slightly above the exact bound; the excess is the error of the quadrature at $p=k$,
where the integrand $1/\max(p^2,k^2)$ has a kink [C:CS-KSMAX]. For every set of couplings at which this document uses
the constant-gap methods, $\kappa+2\lambda\le1.45$ [C:CS-KSMAX].

**Why the zeugon cannot simply be replaced by a contact interaction.** One might try to treat the zeugon as heavy and
replace its exchange by a contact interaction of strength $2g_\zeta^2/M_\zeta^2$. But the zeugon gets its mass from the
condensate itself, $M_\zeta^2=g_\zeta^2F^2$ with $F^2\propto\Delta^2$ (Section 6), so this strength grows without
bound as $\Delta\to0$. The left side $K\tilde I$ of the gap condition then exceeds $2$ for every $\Delta$ between $10^{-6}$ and $10$
[C:CS-NAIVEHS]: the local gap equation has no root and the "solution" runs away. The momentum dependence of zeugon
exchange must be kept, which is what the projection above does.

**Worked example 3 (the amplitude mode at the pair-breaking threshold, for a frozen coupling).** Hold the projected
coupling $K$ fixed at its value at the solution. Differentiate the gap condition once more: at a root of $K\tilde I=1$,
and with $\tilde I\,'=-\tilde I_2$ from Worked example 1,
$V_{\rm HS}''(\Delta)=4\Delta^2\tilde I_2(\Delta^2)/(4\pi^2)=16\,\Delta^2\,\mathcal I_2(\Delta^2)$. Section 6 shows
that, if the modulus of the pair field has the kinetic coefficient $Z_\Delta=2\mathcal I_2$ [A:AS-DERIV], its mass is
$m_\sigma^2=V''/(4\mathcal I_2)$; hence $m_\sigma^2=4\Delta^2$, $m_\sigma=2\Delta$ [C:CS-HSAMP]. Under these two
conditions (frozen $K$, and the assumed kinetic coefficient) the amplitude mode sits exactly at the threshold for
breaking a pair into two fermions of mass $\Delta$. In the full HS potential $K$ depends on $\Delta$ through the
projection; that dependence would shift $m_\sigma$, as it does in the KS method below, and it is not included in the HS
entries of the tables, which use $K$ frozen at the solution [C:CS-HSAMP].

![Critical lines in the plane of the contact coupling $\kappa$ and the zeugon coupling $\lambda$, Feynman gauge. Solid: CJT ladder, $\kappa_c=(1+\sqrt{1-4\lambda})^2/4$, with the numerical points; dashed: constant gap (HS and KS), $\kappa_c=1-2\lambda$. Above a line the corresponding method finds a superfluid. The three benchmark sets A, R and Z are marked [C:CS-CJTCRIT] [C:CS-CONSTCRIT].](../figures/condensate/fig_critical_lines.pdf)

![The left side $K\tilde I$ of the gap condition in the naive local HS treatment (zeugon replaced by a contact interaction of strength fixed by its self-consistent mass) stays above $2$, so it never reaches the value $1$ that a nonzero pair amplitude requires [C:CS-NAIVEHS].](../figures/condensate/fig_naive_hs.pdf)

# 5. Method 3: Kohn-Sham

**The idea.** In the Kohn-Sham method of density-functional theory (the description of an interacting many-body system
by a functional of its density) an interacting system is replaced by a reference
system of non-interacting particles in an effective potential, chosen so that the reference system minimizes the
energy functional of the interacting one. [Def] Here the reference system is a set of free quasi-particles in a
constant pairing potential $\Delta_s$, and the energy functional is the CJT potential of Section 3 evaluated on the
propagator of the reference system (the exact-exchange approximation). The KS pair amplitude is the value of
$\Delta_s$ that minimizes it; below we write $\Delta$ for it.

**The KS potential.** [Def] Inserting $\Sigma(k)=\Delta$ into the CJT potential, with the zeugon projected as in
Section 4, gives
$$V_{\rm KS}(\Delta)=-\mathrm{Loop}(\Delta^2)+\frac{\Delta^2\,\tilde I(\Delta^2)}{2\pi^2}
-\frac{K(\Delta,M_\zeta)\,\Delta^2\,\tilde I(\Delta^2)^2}{4\pi^2}.$$
For a constant coupling $K$ its derivative is
$dV_{\rm KS}/d\Delta^2=\big(\tilde I+2\Delta^2\tilde I\,'\big)\big(1-K\tilde I\big)/(4\pi^2)$, so the stationary point
of the HS potential, $K\tilde I=1$, is also stationary for KS, and there the two potentials are equal [C:CS-KSHS]. KS
has a second stationary point, where the first factor vanishes, $\tilde I=2\Delta^2\tilde I_2$ (using
$\tilde I\,'=-\tilde I_2$): it lies at $\Delta=0.74187\,\Lambda_{\rm UV}$ for every $K$, and its curvature is
proportional to $1-K\tilde I(0.74187^2)$, so it is a maximum for $K<K_*=1/\tilde I(0.74187^2)=2.326$ and a minimum for
$K>K_*$ [C:CS-KSMAX]. Every set of couplings at which this document uses the KS method has
$K\le\kappa+2\lambda\le1.45<K_*$ (Section 4), so there this point is a maximum and does not compete with the minimum
that the KS method looks for [C:CS-KSMAX]. The two methods differ only
through the dependence of the projected coupling $K$ on $\Delta$, which enters them differently.

**A limit of the KS method.** The constant-gap CJT functional is unbounded below for $\Delta>\Lambda_{\rm UV}$: with
$\kappa=0.9$ and $\lambda=0$ it is $V_{\rm KS}(0.5)=8.15\times10^{-4}>0$ but $V_{\rm KS}(5)=-2.30\times10^{-2}<0$
[C:CS-KSBOUND]. This is an artifact
of the sharp cutoff (a pair amplitude larger than the cutoff has no meaning), and the KS minimum is therefore
searched for in $0<\Delta\le\Lambda_{\rm UV}$ only.

**How KS is solved.** [Def] The KS ground state is found by a nested procedure. At a fixed zeugon mass the potential
$V_{\rm KS}(\Delta)$, with the projected coupling $K(\Delta,M_\zeta)$ evaluated at each $\Delta$, is evaluated at 201
points equally spaced in $\ln\Delta$ between $10^{-7}\Lambda_{\rm UV}$ and $\Lambda_{\rm UV}$ [Def]; the lowest interior
local minimum with $V_{\rm KS}<0$ is then refined by a golden-section search. The zeugon mass is adjusted, by regula
falsi, until the Higgs relation $M_\zeta^2=2\pi^2\lambda F^2$ of Section 6 holds with $F^2=4\Delta^2\mathcal I_2(\Delta^2)$
at the minimizing $\Delta$. Inserting the Higgs relation into $V_{\rm KS}$ before minimizing would define a different
point; it is NOT COMPUTED here.

![HS (solid) and KS (dashed) potentials as functions of a constant pair amplitude $\Delta$, for benchmark sets A and R in the Feynman gauge, at the self-consistent zeugon mass. Both have a minimum below the normal vacuum at a nonzero pair amplitude, within the parts of the interaction that these potentials keep (Section 3); set R is excluded in Section 7 [C:CS-SETA] [C:CS-SETR] [C:MC-STAB].](../figures/condensate/fig_hs_ks_potentials.pdf)

# 6. Ground state, excitations, gap, effective Lagrangians and field equations

## 6.1 The ground states

[Def] The *ground state* of each method is the superfluid vacuum of that method: for HS and KS the lowest minimum of
the potential at a nonzero pair amplitude; for CJT the solution of the gap equation at which the CJT potential is stationary and
lowest (the CJT potential is a functional whose stationary points need not be minima). [Def] A method is said to
*admit a superfluid* when its pair amplitude is at least $0.01\,\Lambda_{\rm UV}$; smaller amplitudes are reported but
not counted, because they are exponentially sensitive to the couplings and to the gauge.

[Def] The zeugon mass in the ground state is fixed self-consistently by the Higgs relation
$M_\zeta^2=g_\zeta^2q_\Delta^2F^2=2\pi^2\lambda F^2$, derived in Section 6.4 [C:CS-EFT], where $F$ is the decay
constant of the pair phase; the programs solve this condition
together with the gap equation. For a momentum-dependent pair amplitude $F$ is given by the formula of Pagels and
Stokar [R:LIT-PAGELS] (H. Pagels and S. Stokar, Physical Review D 20, 2947 (1979)), written here for a fermion
without an internal (colour) index, whose states would multiply the right side by their number,
$$F^2=\frac1{4\pi^2}\int_0^{\Lambda_{\rm UV}^2}dk^2\,k^2\,\frac{\Sigma(k)^2-\tfrac{k^2}{4}\,d\Sigma(k)^2/dk^2}{\big(k^2+\Sigma(k)^2\big)^2},$$
which for a constant pair amplitude reduces to $F^2=4\Delta^2\mathcal I_2(\Delta^2)$ [C:CS-PS].

**Benchmark set A, Feynman gauge** ($\kappa=0.9$, $\lambda=0.15$, that is $\alpha_\zeta=0.236$): all three methods
admit a self-consistent superfluid [C:CS-SETA]:

| method | pair amplitude | $M_\zeta$ | $F$ | $V_{\rm min}$ | $m_\sigma/\Delta$ | $m_{\rm ax}/m_\mho$ |
|:--|:--|:--|:--|:--|:--|:--|
| CJT | $0.2328$ | $0.08276$ | $0.04809$ | $-5.833\times10^{-5}$ | n.c. | $1.959$ |
| HS | $0.1992$ | $0.08282$ | $0.04813$ | $-5.545\times10^{-5}$ | $2.000$ | $2.000$ |
| KS | $0.1869$ | $0.07967$ | $0.04630$ | $-5.661\times10^{-5}$ | $1.961$ | $2.000$ |

The pair amplitude is $\Sigma(0)$ for CJT and $\Delta$ for HS and KS; the pair amplitude, $M_\zeta$ and $F$ are in
units of $\Lambda_{\rm UV}$ and $V_{\rm min}$, the value of the potential of each method as truncated in Section 3, in
units of $\Lambda_{\rm UV}^4$; the HS value of $m_\sigma/\Delta$ uses
$K$ frozen at the solution (Worked example 3) [C:CS-HSAMP]; the HS and KS values of $m_{\rm ax}/m_\mho$ are the limit
$m_\mho\to0$ of the constant-gap formula of Section 6.4 [C:CS-AXMASS], and the CJT value is the leading order in
$m_\mho$ [C:CS-CJTAX]; the entry n.c. means NOT COMPUTED. The three amplitudes agree to within
twenty-five per cent and the zeugon masses to within four per cent [C:CS-SETA].

**Benchmark set A, Landau gauge.** With the zeugon kernel multiplied by $\tfrac34$ all three methods still admit a
self-consistent superfluid [C:MC-SETA-L]:

| method | pair amplitude | $M_\zeta$ | $V_{\rm min}$ |
|:--|:--|:--|:--|
| CJT | $0.1743$ | $0.06959$ | $-2.309\times10^{-5}$ |
| HS | $0.1506$ | $0.06939$ | $-2.160\times10^{-5}$ |
| KS | $0.1417$ | $0.06661$ | $-2.207\times10^{-5}$ |

The pair amplitudes are about a quarter smaller than in the Feynman gauge, and the projected HS coupling at the solution is
$K=1.0945$, still above one [C:MC-SETA-L]. Without the zeugon ($\lambda=0$, same $\kappa=0.9<1$) none of the three
methods finds a superfluid [C:CS-NOZEUGON]: in set A the zeugon mediates the pairing [C:CS-MEDIATE].

**Benchmark set R** ($\kappa=0.45$, $\lambda=0.3$; excluded): in the Feynman gauge all three methods pair: CJT with
$\Sigma(0)=0.1261$, HS with $\Delta=0.05307$ and KS with $\Delta=0.04529$ [C:CS-SETR]. In the Landau gauge HS and KS
find no superfluid and the CJT pair amplitude $\Sigma(0)$ falls to about $5\times10^{-3}$, below the threshold of $0.01$ [C:MC-SETR-L]. In
addition, its paired vacuum is unstable towards a dynamical Dirac mass in every method (Section 7) [C:MC-STAB]. Set R
is therefore excluded.

**Benchmark set Z** ($\kappa=0$, $\lambda=0.3$: zeugon only; excluded): in the Feynman gauge the CJT pair amplitude is
$\Sigma(0)=3.58\times10^{-3}$, below the threshold of $0.01$, and HS and KS do not condense because
$\kappa+2\lambda=0.6<1$ [C:CS-SETZ]; in the Landau gauge the normal vacuum is linearly stable (critical scaling
$r_c=1.148>1$), so no CJT pair amplitude bifurcates from it [C:CH-GAUGE]. Its Feynman-gauge CJT vacuum is also unstable towards a
Dirac mass [C:MC-STAB]. Set Z is excluded: at $\lambda=0.3$ the zeugon alone gives no superfluid in the sense of
Section 6.1 [C:CS-SETZ] [C:MC-STAB]; larger zeugon couplings, at which the Feynman-gauge ladder pair amplitude
grows, were not computed.

## 6.2 The excitations and the gap

[Def] The *first excited states* are the lightest states above the ground state in each sector of the theory. Two
quantities must be kept apart: the **pair amplitude** $\Delta$ (or $\Sigma(0)$), which is the off-diagonal entry of
the fermion self-energy listed in the tables, and the **gap**, which is the least energy needed to create one
fermionic excitation at rest. They are equal for a constant pair amplitude at $m_\mho=0$; for the momentum-dependent
CJT pair amplitude the gap is the pole mass of item 1 below, which is NOT COMPUTED. There are four kinds of
excitation.

1. **The fermionic quasi-particle.** In the paired vacuum with a scalar pair and a bare mass $m_\mho$, every
   quasi-particle (a mixture of a dark spinor of one species and a *hole* of the other; a hole is a particle missing
   from a filled vacuum, which in a relativistic theory is an antiparticle) has the mass $\sqrt{\Delta^2+m_\mho^2}$
   [C:CS-BDGS]. [Def] This is the gap; the least energy needed to break a pair is twice that. For the CJT method,
   whose pair amplitude depends on momentum, the tables quote $\Sigma(0)$ [C:CS-SETA]; the pole mass of the CJT quasi-particle is
   NOT COMPUTED.
2. **The axion.** It is the pseudoscalar phase of the pair (Sections 6.3 and 6.4). Its mass is proportional to
   $m_\mho$; for a constant pair amplitude the ratio $m_{\rm ax}/m_\mho$ tends to $2$ as $m_\mho\to0$ [C:CS-AXMASS],
   and for the momentum-dependent CJT pair amplitude of set A it is $1.959$ at leading order in $m_\mho$
   [C:CS-CJTAX]. When $m_\mho=0$
   the axion is an exact Nambu-Goldstone boson and has no mass at this order [C:CS-AXMASS], provided that the
   instanton and Pontryagin-density effects of the anomaly of the PQ rotation are neglected [A:AS-NOINST] and that
   no other explicit breaking of the PQ rotation, from gravity or from the completion of the model above the cutoff,
   is present [A:AS-PQQUAL].
3. **The zeugon.** It is a massive spin-one particle of mass $M_\zeta$ (Section 6.4). In set A its mass is below the
   pair amplitude in every method and gauge [C:CS-SETA] [C:MC-SETA-L]. Using the pair amplitude ($\Sigma(0)$ for CJT)
   as an estimate of the mass of a quasi-particle, the zeugon therefore cannot decay into two quasi-particles.
4. **The amplitude mode.** It is the oscillation of the modulus of the pair field. In HS with $K$ frozen its mass is
   $2\Delta$ [C:CS-HSAMP]. In KS the same kinetic coefficient is used, an approximation [A:AS-DERIV], together with the
   $\Delta$-dependent coupling, and gives $m_\sigma=1.961\Delta$ in set A [C:CS-SETA]. For CJT the amplitude mode is
   NOT COMPUTED.

**Which excitation is lightest.** Compare the masses of set A, using the pair amplitude as an estimate of the mass
of a quasi-particle (for HS and KS the quasi-particle mass $\sqrt{\Delta^2+m_\mho^2}$ is at least $\Delta$; for CJT the
pole mass is NOT COMPUTED): the quasi-particle has about the pair amplitude, the amplitude mode about twice that, and
the zeugon less than the pair amplitude [C:CS-SETA] [C:MC-SETA-L]. The axion, with $m_{\rm ax}\approx2m_\mho$ [C:CS-AXMASS], is lighter than all of these when
$m_{\rm ax}<M_\zeta$, that is, for a bare mass $m_\mho$ below about half the zeugon mass. In
that case the one-axion state at rest is the first excited state of the whole theory; for a larger bare mass the
zeugon is.

**Why the scalar pair and not the pseudoscalar.** The channel competition of Section 7 cannot distinguish the
Lorentz-scalar pair ($0^+$) from the pseudoscalar pair ($0^-$): the two are $\gamma_5$ partners, which have the
same critical coupling for a reason of symmetry given in Section 7.1 [Def] [C:CH-G5], and at $m_\mho=0$ they are
related by a Peccei-Quinn rotation. The bare mass decides. With a pseudoscalar
pair the quasi-particle masses would be $|\Delta-m_\mho|$ and $\Delta+m_\mho$ [C:CS-BDGP], and for a condensate
proportional to the mixture $\cos\varphi_{\rm mix}\,\Delta_S+i\sin\varphi_{\rm mix}\,\Delta_P$ of the two, with pair amplitude $\Delta$, they are $\sqrt{\Delta^2+m_\mho^2\mp2\Delta m_\mho\sin\varphi_{\rm mix}}$
[C:CS-BDGMIX]. The zero-point energy of the vacuum is lower for the scalar pair than for the pseudoscalar pair
[C:CS-SELS]: within the potentials of this document (Section 3) the $0^+$ condensate is selected, and the axion is
its $0^-$ partner.

## 6.3 The effective Lagrangians: kinetic plus potential

At low momentum the condensed phase is described by a field theory of its light modes: the pair field
$\Delta(x)=\rho(x)\,e^{i\phi(x)}$, which carries zeugon charge $q_\Delta=1$, the axion phase $\theta_{\rm ax}(x)$,
written below through the shifted variable $\theta=\pi/2-\theta_{\rm ax}$, and the zeugon.
[Def] The derivative expansion of each method gives, in Minkowski space,
$$\mathcal L^{X}=\underbrace{Z_\Delta^X\,(D_\mu\Delta)^*(D^\mu\Delta)+\tfrac12F_X^2\,\partial_\mu\theta\,\partial^\mu\theta
-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}}_{\mathcal L^X_{\rm kin}}
\;-\;\underbrace{\Big[V^X(|\Delta|)+V^X_{\rm ax}(\theta)\Big]}_{\text{potential}},$$
for each method $X\in\{\mathrm{CJT},\mathrm{HS},\mathrm{KS}\}$, with $D_\mu\Delta=(\partial_\mu+ig_\zeta q_\Delta\mathcal Z_\mu)\Delta$.
The three methods differ in the potential and in the decay constant:

* **HS:** $V^{\rm HS}=V_{\rm HS}(\Delta)$ of Section 4 with the projected coupling, and $F_{\rm HS}^2=4\Delta^2\mathcal I_2$
  [C:CS-PS]. The phase part of the kinetic term, $\tfrac12F^2(\partial\phi)^2$, follows from the definition of $F$,
  and it gives the pair field the coefficient $Z_\Delta^{\rm HS}=F_{\rm HS}^2/(2\Delta^2)=2\mathcal I_2(\Delta^2)$ [Def];
  that the modulus has the same coefficient is an assumption [A:AS-DERIV].
* **KS:** $V^{\rm KS}=V_{\rm KS}(\Delta)$ of Section 5, with the same $F$ and $Z_\Delta$ as HS evaluated at the KS pair
  amplitude [A:AS-DERIV].
* **CJT:** the potential is the functional $V_{\rm CJT}[\Sigma]$ of Section 3, and $F_{\rm CJT}$ is the Pagels-Stokar
  constant of the momentum-dependent pair amplitude [C:CS-SETA]. The kinetic coefficient of the modulus of a
  momentum-dependent pair amplitude is NOT COMPUTED; only the phase part of $\mathcal L^{\rm CJT}_{\rm kin}$ is.

**The two pair fields and the axion phase.** [Def] The Lorentz-scalar pair fields of Section 2 come in two chiral
forms, a left-handed pair $\Delta_{LL}=v\,e^{i\theta_L}$ and a right-handed pair $\Delta_{RR}=v\,e^{i\theta_R}$ of equal
modulus $v$. They are normalized so that $|\Delta_{LL}|^2+|\Delta_{RR}|^2=|\Delta|^2=\rho^2$; hence $\rho_0^2=2v^2$ in the
vacuum, where $\rho_0$ is the pair amplitude $\Delta$ of HS and KS. Write $\theta_\pm=\tfrac12(\theta_L\pm\theta_R)$ and
call $\theta_{\rm ax}=\theta_-$ the axion phase. The Lorentz-scalar and pseudoscalar combinations are then
$\Delta_S=-2v\,e^{i\theta_+}\cos\theta_{\rm ax}$ and $\Delta_P=2iv\,e^{i\theta_+}\sin\theta_{\rm ax}$, and the
quasi-particle masses of the mixture of Section 6.2 with $\varphi_{\rm mix}=\theta_{\rm ax}$ agree with those of the axion
potential below for $\theta=\tfrac\pi2-\theta_{\rm ax}$ [C:CS-ANGLE]. The common phase
$\theta_+$ is the phase $\phi$ of the charged pair, which the zeugon absorbs; the relative phase $\theta_{\rm ax}$ is
neutral and is the axion. The kinetic term $Z_\Delta\big(|\partial\Delta_{LL}|^2+|\partial\Delta_{RR}|^2\big)$ equals
$2Z_\Delta v^2\big[(\partial\theta_+)^2+(\partial\theta_{\rm ax})^2\big]$ [C:CS-FAX], so the axion has the same decay
constant as the absorbed phase: $f_{\rm ax}=F$.

[Def] In each method the axion potential is the vacuum energy as a function of $\theta$. For a constant pair amplitude the two
pair sectors have the masses $M_\pm^2=\Delta^2+m_\mho^2\mp2\Delta m_\mho\cos\theta$, and
$$V_{\rm ax}(\theta)=-\tfrac12\big[\mathrm{Loop}(M_+^2)+\mathrm{Loop}(M_-^2)\big]+\text{const},$$
whose minimum is at $\theta=\pi/2$, that is $\theta_{\rm ax}=0$, the scalar pair [C:CS-AXMASS] [C:CS-ANGLE].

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
[C:CS-EFT]. The second equality needs only the phase part of the kinetic term: writing $\Delta=\rho e^{i\phi}$ gives
$Z_\Delta|\partial\Delta|^2=Z_\Delta(\partial\rho)^2+Z_\Delta\rho^2(\partial\phi)^2$, and at $\rho=\rho_0$ the phase term is
$\tfrac12F^2(\partial\phi)^2$ by the definition of the decay constant, so $2Z_\Delta\rho_0^2=F^2$ [Def], with $F$ from the
formula of Pagels and Stokar; no assumption about the kinetic coefficient of the modulus enters. This is the Higgs
mechanism, and it is the self-consistency condition that the programs solve. With $q_\Delta=1$ and
$g_\zeta^2=4\pi\alpha_\zeta=2\pi^2\lambda$ it reads $M_\zeta^2=2\pi^2\lambda F^2$ in either gauge. Small oscillations of
$\rho$ about $\rho_0$ have $m_\sigma^2=V''(\rho_0)/(2Z_\Delta)$; with the coefficient of the modulus taken equal to that of
the phase, $Z_\Delta=2\mathcal I_2$ [A:AS-DERIV], this is $m_\sigma^2=V''(\rho_0)/(4\mathcal I_2)$ [C:CS-EFT]. Small oscillations of $\theta$ about the
minimum have $m_{\rm ax}^2=V_{\rm ax}''(\pi/2)/F^2$ [C:CS-EFT], which for a constant pair amplitude gives
$$\frac{m_{\rm ax}}{m_\mho}=2\sqrt{\frac{\mathcal I_2(\Delta^2+m_\mho^2)}{\mathcal I_2(\Delta^2)}}\;\xrightarrow{\;m_\mho\to0\;}\;2$$
[C:CS-AXMASS]. Here $F^2=4\Delta^2\mathcal I_2(\Delta^2)$ is the decay constant at $m_\mho=0$, while the curvature of
$V_{\rm ax}$ is that of quasi-particles of squared mass $\Delta^2+m_\mho^2$:
$m_{\rm ax}^2F^2=16\,m_\mho^2\Delta^2\mathcal I_2(\Delta^2+m_\mho^2)$ [Def]. With the decay constant of the massive
quasi-particles, $4\Delta^2\mathcal I_2(\Delta^2+m_\mho^2)$, the ratio would be exactly $2$ [Def]; the correction of order
$m_\mho^2$ therefore depends on which decay constant is used, and only the limit $2$ is free of this choice. For the
momentum-dependent CJT pair amplitude the same procedure gives, to leading order in $m_\mho$,
$$m_{\rm ax}^2=\frac{16\,m_\mho^2\,J_\Sigma}{F^2},\qquad J_\Sigma=\int_k\frac{\Sigma^2}{(k^2+\Sigma^2)^2},$$
which the programs confirm against finite differences of $V_{\rm ax}(\theta)$ and which gives $m_{\rm ax}/m_\mho=1.959$
in set A [C:CS-CJTAX]. For a constant pair amplitude $J_\Sigma=\Delta^2\mathcal I_2$ and $F^2=4\Delta^2\mathcal I_2$, so the CJT
formula reduces to $m_{\rm ax}=2m_\mho$, the limit of the constant-gap formula. Vertex corrections to the axion mass
are NOT COMPUTED.

![Axion potential $V_{\rm ax}(\theta)-V_{\rm ax}(\pi/2)$ for a constant pair amplitude $\Delta=0.2\Lambda_{\rm UV}$ and bare mass $m_\mho=0.02\Lambda_{\rm UV}$ [C:CS-AXMASS]. The minima at $\theta=\pi/2$ and $3\pi/2$ are the scalar pair of either sign; the maxima are the pseudoscalar pair [C:CS-AXMASS] [C:CS-SELS]. The two minima describe one vacuum: they are related by the zeugon gauge rotation by $\pi$, which multiplies both pair fields by $-1$ [C:SP-PERIOD].](../figures/condensate/fig_axion_potential.pdf)

# 7. Which condensate forms: pair channels and the Dirac-mass channel

The gap equations of Sections 3 to 5 assume that the condensate is a Lorentz-scalar pair of the two species. This
section tests that assumption against every other pair channel and against the competing dynamical Dirac mass.

**The channel table SP-CHANNELS.** [Def] The zeugon couples to $J_\zeta=2J_1-J_2$, so in the units of
the model document [C:SP-FERMI] $\mho_1$ carries the zeugon charge $2$ and $\mho_2$ the charge $-1$, and an antiparticle carries the opposite
charge. In the spin-zero channels, the exchange of one zeugon attracts two constituents whose charges have a negative
product and repels them when the product is positive [C:SP-CHANNELS]. The table lists the six spin-zero channels with
the product of the charges, the sign, the ladder coupling (the coupling of the momentum-dependent exchange, in units
of the coupling $\lambda$ of the mixed pair) and, for orientation only, the strength of the zeugon's Fermi limit at set
A in units of the critical contact coupling (one) [C:SP-CHANNELS]; the last column gives what the ladder computation
of this section finds in set A.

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
[C:MA-FIERZPA] [C:MC-STAB], and because the contact term has no part of one species [A:AS-NOSAME], whose size
Section 7.5 bounds [C:SS-WINDOW].

## 7.1 Pair channels

**The method.** [Def] A pair of $\mho_1$ and the charge conjugate of $\mho_2$ is described by a $4\times4$ matrix
amplitude $\chi(p)$ in Euclidean momentum space. Pairs of one species and particle-antiparticle channels are treated
in Section 7.2 with the same operators. In Euclidean space the Lorentz group becomes the
rotation group $O(4)$ of four-vectors. [Def] A pair channel of *$O(4)$ spin* $J$ is a set of amplitudes built from a
Dirac matrix structure and the unit vector $\hat p=p/|p|$ that transform together under $O(4)$ like an irreducible
tensor of rank $J$ (for $J=2$ there are two such sets: the symmetric traceless tensors, labelled J2s, and the
antisymmetric ones, labelled J2a). Its
*parity* is its behaviour under the reflection of the spatial components of $p$, and its *$\gamma_5$ partner* is the
channel obtained by multiplying every structure by $\gamma_5$; for each $J$ the two members of a $\gamma_5$ pair are
labelled even and odd. Each structure is multiplied by a function of $|p|$. Linearizing the gap equation in $\chi$
gives, for each channel $c$, an integral operator $\mathcal A_c$ acting on these functions. [Def] Let $\varepsilon_c$ be the
largest eigenvalue of $\mathcal A_c$; the channel becomes unstable (pairs) with the zeugon alone when
$\lambda\varepsilon_c>1$, so its critical zeugon coupling is $\lambda_c=1/\varepsilon_c$. With the contact interaction
included the operator is $\kappa\mathcal A^{\rm contact}_c+\lambda\mathcal A_c$, and a set of couplings is unstable in
channel $c$ when the factor $r_c$ by which both couplings must be scaled to reach the threshold, the *critical
scaling*, is below one. Twelve channels with
$J=0,1,2$ were computed. Channels with $J\ge3$ are not computed and are assumed to bind more weakly [A:AS-JMAX].

**Checks.** The lists of structures are closed under the ladder kernel [C:CH-CLOSURE]; the operators agree element by
element between Rust and an independent Python evaluation [C:CH-KERNEL]; the leading eigenvalues agree between the
Rust eigen-solver and Wolfram [C:CH-EIG]; each channel and its $\gamma_5$ partner have the same critical coupling,
for the reason given in the next paragraph, which the program confirms in one language [C:CH-G5]; and the contact
operator is normalized so that its scalar channel has $\kappa_c=1$ at $\lambda=0$ [C:CH-CONTACT], the same
normalization as in Worked example 1. The scalar channel also reproduces the known critical couplings of the massless
ladder, $\tfrac13$ in the Landau gauge [R:LIT-FUKUGO] and therefore $\tfrac14$ in the Feynman gauge [C:MC-LANDAU]. On a
finite momentum grid the computed values lie above these, because the grid cannot reach arbitrarily small momenta: on
the production grid the critical scalings $r_c$ at $M_\zeta=0$ correspond to critical couplings about three per cent
above the exact values [C:CH-GAUGE]. The program therefore repeats the computation on grids whose lowest node is at
$\ln k^2=-30$, $-45$ and $-60$ and extrapolates linearly in the inverse square of that node, through the values of the
two finest grids; the extrapolated critical couplings are $0.25002$ (Feynman) and $0.33336$ (Landau), within the
tolerances $0.004$ and $0.005$ that the check requires [C:CH-LIMITS].

**Why each channel and its $\gamma_5$ partner are degenerate.** [Def] At $m_\mho=0$ the axial rotation of species 1
alone, $\mho_1\to e^{i\beta\gamma_5}\mho_1$ with $\mho_2$ unchanged, leaves the Lagrangian invariant, because the
zeugon coupling and the contact term contain $\mho_1$ only through vector currents (Section 2). It multiplies every
Dirac structure of a pair amplitude by $e^{i\beta\gamma_5}=\cos\beta+i\sin\beta\,\gamma_5$ on the side of species 1.
Along the line of species 1 the ladder kernel contains the Dirac matrices of one vertex and of one massless
propagator, a product of two, which commutes with $\gamma_5$; so the kernel commutes with the multiplication by
$\gamma_5$ on that side, and a channel and its $\gamma_5$ partner have the same eigenvalues.

**Result with the zeugon alone.** Among the mixed-species pair channels the $J=0$ channel has the smallest
critical coupling in the Feynman and in the Landau gauge for $M_\zeta^2=0$, $0.0064$ and $0.04$; the next channel needs a coupling $3.2$ to $4.1$ times larger
[C:CH-ZEUGON].

**Result with the contact interaction and the zeugon.** The contact interaction attracts also in the vector and
axial-vector pair channels, with half the weight of the scalar channel, and not in the tensor channels
[C:MA-FIERZALL], so it must be included. With both, for sets A, R and Z, both gauges and $M_\zeta^2=0$ and $0.0064$,
the $J=0$ doublet needs the smallest scaling of the couplings among the mixed-species pair channels; in set A
(Feynman gauge, $M_\zeta^2=0.0064$) its leading eigenvalue is $1.197$, above one, and every other such channel has an
eigenvalue at most $0.327$, below one [C:CH-COMB]. Among the mixed-species pair channels, therefore, only the $J=0$
doublet $\{0^+,0^-\}$ condenses in set A; Section 6.2 showed that the bare mass then selects its $0^+$ member, of spin
zero [C:CS-SELS].

![Leading eigenvalue of each pair channel, for zeugon exchange alone (left) and for set A with the contact interaction (right). The channel J0-even is first in every case, and its $\gamma_5$ partner J0-odd is degenerate with it; the dashed line marks $\lambda=0.15$ of set A [C:CH-ZEUGON] [C:CH-COMB] [C:CH-G5].](../figures/channels/fig_channel_ranking.pdf)

## 7.2 The competing Dirac mass

**Why it competes.** The zeugon attracts not only two dark spinors of different species, but also a dark spinor and
its own antiparticle. [Def] In one-zeugon exchange the ladder carries the charge factor $-q_iq_j$ in the
particle-particle channel $\mho_i\mho_j$ and $+q_iq_j$ in the particle-antiparticle channel $\bar\mho_i\mho_j$. With
$q_1=2$, $q_2=-1$ this gives $-4$, $-1$ for the same-species pairs $\mho_1\mho_1$, $\mho_2\mho_2$ and $+2$ for the mixed
pair $\mho_1\mho_2$; and $+4$, $+1$ for $\bar\mho_1\mho_1$, $\bar\mho_2\mho_2$ and $-2$ for $\bar\mho_1\mho_2$
[C:MA-SAMESP]. In the Lorentz-scalar channel a positive factor means attraction and a negative one repulsion; in other
channels the Dirac structure can reverse the sign, as the computation of the other channels below shows. An
attractive particle-antiparticle channel can produce a *dynamical Dirac mass*,
a condensate $\langle\bar\mho_i\mho_i\rangle$ that gives the dark spinor a mass without pairing. In units of the
pairing coupling $\lambda$ the mass channel of $\mho_1$ has the ladder strength $2\lambda$ and that of $\mho_2$ the
strength $\lambda/2$. The contact term of the model, a product of the currents of the two species with no operator
of two fields of one species [A:AS-NOSAME], contributes to no diagonal mass channel [C:MA-FIERZPA]. Its direct (Hartree) term would need the
expectation value of a vector current, which a Lorentz-invariant vacuum does not have, because it would single out a
direction [Def]. Its exchange (Fock) terms in the particle-antiparticle channels are read off from its exact Fierz
rearrangement, which contains only the mixed bilinears $\bar\mho_1\Gamma\mho_2$ and $\bar\mho_2\Gamma\mho_1$, with
$\Gamma$ running over the sixteen Dirac matrices [C:MA-FIERZPA].

**The other channels.** [Def] In the ladder the kernel of an off-diagonal self-energy between two fields is the kernel
of the mixed pair multiplied by the ratio of the products of the couplings of the two fields. With the zeugon operator
$\mathcal A_c$ and the contact operator $\mathcal A^{\rm contact}_c$ of a channel $c$ (Section 7.1) this gives three
further classes of channels. (a) The pairs of one species have the operator $-2\lambda\mathcal A_c$ ($\mho_1\mho_1$) or
$-\tfrac12\lambda\mathcal A_c$ ($\mho_2\mho_2$) and no contact part, because the contact term contains one field and one
conjugate field of each species [A:AS-NOSAME] and so has no matrix element between pairs of one species. (b) The mixed
particle-antiparticle channels $\bar\mho_2\Gamma\mho_1$ have the operator
$-(\kappa\mathcal A^{\rm contact}_c+\lambda\mathcal A_c)$, because the zeugon charge and the vector current of $\mho_2$
are the negatives of those of its charge conjugate. (c) The particle-antiparticle channels of one species other than
the Dirac mass have the operator $2\lambda\mathcal A_c$ ($\mho_1$) or $\tfrac12\lambda\mathcal A_c$ ($\mho_2$); the
contact term enters them only through its Hartree term, which needs a vector-current condensate. A channel is unstable
when its operator has the eigenvalue one. For identical fermions the Pauli principle allows only part of the
structures in (a); their eigenvalues are among those of $\mathcal A_c$, so testing all eigenvalues is sufficient.

**Result for the other channels.** These channels were computed in the normal vacuum. The operator $\mathcal A_c$ has
negative eigenvalues in the channels J0-odd, J1-odd,
J2s-odd (with their $\gamma_5$ partners) and J2a-even, so in these channels the zeugon repels the mixed pair and
attracts a pair of one species [C:CH-SAMESP]. The attraction is weak: over both gauges and $M_\zeta^2=0$, $0.0064$ and
$0.04$, a pair $\mho_1\mho_1$ would form only for $\lambda\ge1.006$ (channel J0-odd, Feynman gauge, massless zeugon)
and a pair $\mho_2\mho_2$ only for $\lambda\ge4.03$ [C:CH-SAMESP]. In set A the lowest eigenvalue of
$0.15\,\mathcal A_c+0.9\,\mathcal A^{\rm contact}_c$ is $-0.0745$, far above the value $-1$ at which a mixed
particle-antiparticle channel would become unstable, and a particle-antiparticle channel of $\mho_1$ other than the
Dirac mass would need $\lambda\ge0.4125$ [C:CH-SAMESP]. In the normal vacuum set A is therefore stable in all three
classes [C:CH-SAMESP]. Whether the *paired* vacuum is stable against these channels, the analogue of the test for the
Dirac mass below, is NOT COMPUTED; the Dirac mass is the competitor that is tested in the paired vacuum.

**In the normal vacuum.** [Def] Let $\varepsilon_m$ denote the largest eigenvalue of the linearized ladder operator of
a mass channel, in the units in which $\varepsilon_m>1$ means that the vacuum is unstable in that channel. With a
massless zeugon the mass channel of $\mho_1$ has $\varepsilon_m=1.18$ in set A in the Feynman gauge but
$\varepsilon_m=0.88$ in the Landau gauge, and for
$\lambda=0.3$ (sets R and Z) it is unstable in both gauges [C:MC-NORMAL]. The trivial vacuum is therefore unstable
towards a mass in some cases; the question is whether the *paired* vacuum is.

**The Nambu spectrum with two masses.** [Def] To answer it, let both a scalar pair amplitude $\Delta$ and Dirac masses
$m_1,m_2$ be present. The *Nambu Hamiltonian* is the one-particle Hamiltonian written in a basis that contains each
field together with the charge conjugate of its partner, so that a pair amplitude appears as an off-diagonal entry;
for the two species of four-component fields and their charge conjugates it is a $16\times16$ matrix. It has, at
rest, the quasi-particle masses
$$E_\pm^2=\Delta^2+\tfrac{\tau_m}{2}\mp\sqrt{\tfrac{\delta_m^2}{4}+\Delta^2(m_1-m_2)^2},\qquad \tau_m=m_1^2+m_2^2,\quad
\delta_m=m_1^2-m_2^2,$$
each four times [C:MC-NAMBU2]. Per Euclidean momentum the fermion determinant is therefore
$\mathcal P=(k^2+E_+^2)(k^2+E_-^2)=(k^2+\Delta^2+\tau_m/2)^2-\delta_m^2/4-\Delta^2(m_1-m_2)^2$, and with
$\mathcal W=2\ln\mathcal P$ the ladder gap equations become
$$\begin{gathered}\Sigma(p)=\int_0^{\Lambda_{\rm UV}^2}dk^2\,k^2\,[\kappa+\lambda_g\bar D]\,\tfrac18\partial_\Delta\mathcal W,\\
m_1(p)=\int_0^{\Lambda_{\rm UV}^2}dk^2\,k^2\,2\lambda_g\bar D\,\tfrac14\partial_{m_1}\mathcal W,\qquad
m_2(p)=\int_0^{\Lambda_{\rm UV}^2}dk^2\,k^2\,\tfrac{\lambda_g}2\bar D\,\tfrac14\partial_{m_2}\mathcal W .\end{gathered}$$
Linearized in the masses at fixed $\Delta$, with $\Omega_k=k^2+\Delta^2$,
$$\tfrac14\partial_{m_1}\mathcal W=\frac{m_1}{\Omega_k}-\frac{\Delta^2(m_1-m_2)}{\Omega_k^2},\qquad
\tfrac14\partial_{m_2}\mathcal W=\frac{m_2}{\Omega_k}+\frac{\Delta^2(m_1-m_2)}{\Omega_k^2}$$
[C:MC-COHER]. The pair amplitude couples the two masses and suppresses their response at momenta below $\Delta$ (the
*coherence factors* of the paired state). [Def] The paired vacuum is stable against masses when the largest
eigenvalue $\varepsilon_m$ of this linear operator is below one.

**Result.** The largest eigenvalue $\varepsilon_m$ in the paired vacua is [C:MC-STAB]:

| set | gauge | CJT | HS | KS |
|:--|:--|:--|:--|:--|
| A | Feynman | $0.400$ | $0.410$ | $0.426$ |
| A | Landau | $0.351$ | $0.359$ | $0.370$ |
| R | Feynman | $1.133$ | $1.354$ | $1.407$ |
| R | Landau | $1.448$ | no pair | no pair |
| Z | Feynman | $1.977$ | no pair | no pair |

The paired vacua of set A are stable against the Dirac mass in every method and both gauges; those of sets R and Z
are not [C:MC-STAB]. For the constant-gap methods this response is computed with the momentum-dependent ladder kernel
in the constant-gap background of that method and with its self-consistent zeugon mass [A:AS-MASSBG].

**Energies.** Within $V_{\rm CJT}$ (Section 3), the energy of the pure $\mho_1$ mass phase (zeugon massless, no
pairing) decides the remaining question of which vacuum is lower [C:CS-CJTSTAT]. In set A in the Feynman gauge the mass phase has $m_1(0)=4.74\times10^{-3}$ and the
energy $-2.89\times10^{-12}$, far above the paired vacuum at $-5.833\times10^{-5}$, and in the Landau gauge there is
no mass phase at all [C:MC-MASSPH]. For $\lambda=0.3$ the mass phase has $m_1(0)=0.320$ and energy $-2.930\times10^{-5}$ in the
Feynman gauge, below the paired vacua of sets R and Z [C:MC-MASSPH]. Within $V_{\rm CJT}$, and with the contact term
of the model [A:AS-NOSAME], the dark spinor of sets R and Z would therefore acquire a mass instead of pairing, and that
of set A pairs [C:MC-MASSPH]. Section 7.3 adds the parts of the two-loop functional that $V_{\rm CJT}$ leaves out
(Section 3): set A still pairs, and its paired vacuum is still the lowest in both gauges [C:TL-SETA-ORDER]. A phase with both a pair condensate and a Dirac mass, which a
first-order transition could reach, is not excluded by the linear stability of the paired vacuum and the comparison with
the pure mass phase; Section 7.4 looks for it.

![Largest eigenvalue $\varepsilon_m$ of the Dirac-mass operator in each paired vacuum (set, gauge F or L, method). Solid bars: stable ($\varepsilon_m<1$); hatched bars: unstable towards a dynamical mass. Only set A is stable [C:MC-STAB].](../figures/masschannel/fig_mass_channel_stability.pdf)

## 7.3 The full two-loop functional: the normal part of the exchange and the zeugon's own energy

The earlier sections use the CJT potential, which keeps of the exchange of one zeugon only its pairing part (Section
3) [C:CS-CJTSTAT]. This section computes the two parts that it leaves out, for the CJT method, in both gauges, for the
three benchmark sets, and redoes the comparison of the vacua [Def].

**The functional.** [Def] Let the inverse propagator of the paired fields $(\mho_1,\mho_2^c)$ at Euclidean momentum $k$
have, besides the pair amplitude $\Sigma(k)$, a *wave-function factor* $A_1(k)$ for species 1 and $A_2(k)$ for species 2:
the diagonal blocks are $i\gamma_\mu k_\mu A_1(k)$ and $i\gamma_\mu k_\mu A_2(k)$ instead of $i\gamma_\mu k_\mu$. Write
$\mathcal Y(k)=k^2A_1(k)A_2(k)+\Sigma(k)^2$. The two-loop functional of the exchange of one zeugon has, besides the
pairing part of Section 3, the *normal part*: the zeugon is exchanged between two normal components of the propagator.
Its kernel is the angle average of the vertex structure of the exchange,
$$\mathcal T(p,k)=\big\langle(2k_\mu p_\nu-\delta_{\mu\nu}\,k\!\cdot\!p)\,D_{\mu\nu}(p-k)\big\rangle ,$$
where the angle average $\langle\cdot\rangle$ is taken over the angle $\vartheta$ between $p$ and $k$ with the weight
$(2/\pi)\sin^2\vartheta$ of four dimensions [Def]. Each species meets the kernel with its own strength,
$\lambda_1=2\lambda$ and $\lambda_2=\lambda/2$, because the strength is $\lambda q^2/2$ with the charges $2$ and $1$ of
$\mho_1$ and $\mho_2^c$ [Def]. In the Feynman gauge the kernel is $\mathcal T=-p^2k^2\bar D^2$, never positive; in the
Landau gauge it is positive and is identically zero for a massless zeugon; for a massless zeugon in the Feynman gauge it
is $-\min(p^2,k^2)/\max(p^2,k^2)$ [C:TL-KERN]. Varying the functional with respect to $\Sigma$, $A_1$ and $A_2$ gives
three coupled equations,
$$\Sigma(p)=\int_0^{\Lambda_{\rm UV}^2}\!dk^2\,k^2\,[\kappa+\lambda_g\bar D(p,k)]\,\frac{\Sigma(k)}{\mathcal Y(k)},\qquad
A_{1,2}(p)=1-\frac{\lambda_{1,2}}{4p^2}\int_0^{\Lambda_{\rm UV}^2}\!dk^2\,k^2\,\mathcal T(p,k)\,\frac{A_{2,1}(k)}{\mathcal Y(k)},$$
and at their solution the functional has the value
$$V=\frac1{16\pi^2}\int_0^{\Lambda_{\rm UV}^2}\!dk^2\,k^2\Big[-4\ln\frac{\mathcal Y(k)}{k^2}+4-\frac{2k^2\,(A_1(k)+A_2(k))}{\mathcal Y(k)}\Big]$$
[C:TL-STAT]. With $\lambda_1=\lambda_2=0$, so that $A_1=A_2=1$, the first equation is the gap equation of Section 3
and the value is that of Section 3.
The normal vacuum ($\Sigma=0$) now has wave-function factors too, and its value $V_N$ is the same expression with
$\Sigma=0$; it is the exchange energy of the filled Dirac sea and is nearly the same in both vacua, so only the
difference of the two vacua matters [Def].

**The zeugon's own terms.** [Def] The second part left out is the energy of the zeugon itself. In the paired vacuum the
zeugon has the mass $M_\zeta$ of the Higgs relation of Section 6, in the normal vacuum it is massless. Its one-loop energy
per unit volume is
$$V_\zeta(M_\zeta)=\frac{n}{32\pi^2}\int_0^{\Lambda_{\rm UV}^2}\!d\ell^2\,\ell^2\Big[\ln\Big(1+\frac{M_\zeta^2}{\ell^2}\Big)-\frac{M_\zeta^2}{\ell^2+M_\zeta^2}\Big]
=\frac{n}{64\pi^2}\Big[\ln(1+M_\zeta^2)-M_\zeta^2+M_\zeta^4\ln\big(1+M_\zeta^{-2}\big)\Big],$$
where $\ell$ is the Euclidean momentum of the zeugon; the logarithm is the change of the zeugon's determinant, and the
second term subtracts the zeugon's self-energy $M_\zeta^2$ times its propagator, as the CJT functional of the zeugon
does [Def].
with $n=4$ in the Feynman gauge (every component of the propagator $\delta_{\mu\nu}/(\ell^2+M_\zeta^2)$ is massive) and
$n=3$ in the Landau gauge, in units of the cutoff [C:TL-GAMMAZ]. The energy of the paired vacuum relative to the normal
vacuum is then the sum of three terms [Def]: $V_{\rm ex}$, the difference of the two vacua computed with the *same*
massive zeugon, both with wave-function factors; $V_{\rm N2}$, the change of the normal vacuum when its zeugon goes
from massless to massive, beyond first order in the change of the propagator; and $V_\zeta$. The first-order term of
that change, $V_{\rm HF}$, is not added: in a treatment in which the zeugon propagator of the normal vacuum is also a
variable, that vacuum is stationary with respect to it, and the first-order term is the one that the second term of
$V_\zeta$ already accounts for; this cancellation is argued here, not computed, and is part of [A:AS-MASSONLY]. Two approximations remain: the zeugon of the paired vacuum is held at the mass of the
Higgs relation instead of being solved together with the fermions [A:AS-MASSONLY], and the vacuum polarization of the
dark spinors (the running of the zeugon coupling) is left out [A:AS-QUENCH].

**How it is computed.** The kernels $\bar D$ and $\mathcal T$ have a kink at $k=p$ for a massless zeugon and a peak of
width about $M_\zeta$ there for a massive one. The momentum grid of the earlier sections does not resolve this peak
when $M_\zeta$ is small, so every row of both kernels is integrated with *product integration* (the interval around
$k=p$ is cut into pieces that shrink geometrically towards $p$, and the smooth factor of the integrand is interpolated
between the grid points) [Def]. For set A the earlier rule is accurate to $2\times10^{-6}$; for the sets with a
small zeugon mass it is not: in set R in the Landau gauge the CJT values with product integration differ from those of
Section 7.2 by $2.1$ per cent in $\Sigma(0)$ and by $7.4$ per cent in the energy, and the Dirac-mass phase of
$\lambda=0.15$ in the Feynman gauge by $0.7$ per cent in $m_1(0)$ and $2.9$ per cent in its energy [C:TL-GRID]. No
conclusion of the earlier sections changes, but every comparison below uses the CJT values recomputed with product
integration, so that it measures the new terms and not the quadrature [C:TL-GRID]. The equations are solved by Newton's
method in Rust and checked by a Python program that computes every kernel by numerical integration over the angle, on
a different grid, with a different solver; the two agree to $10^{-7}$ for set A, and a grid study changes no quantity
of set A by more than $10^{-6}$ [C:TL-SETA] [C:TL-GRID].

**Results for set A.**

| set A, gauge | $\Sigma(0)$, CJT | $\Sigma(0)$, two-loop | $A_1(0)$ | $A_2(0)$ |
|:--|:--|:--|:--|:--|
| Feynman | $0.2328$ | $0.1310$ | $1.220$ | $1.060$ |
| Landau | $0.1743$ | $0.1798$ | $0.975$ | $0.994$ |

| set A, energies in units of $10^{-6}$ | $V_{\rm ex}$ | $V_{\rm N2}$ | $V_\zeta$ | paired $-$ normal, two-loop | paired $-$ normal, CJT |
|:--|:--|:--|:--|:--|:--|
| Feynman | $-5.511$ | $0.287$ | $1.334$ | $-3.890$ | $-58.33$ |
| Landau | $-26.55$ | $0.124$ | $0.539$ | $-25.89$ | $-23.09$ |

The first table lists the pair amplitude at zero momentum and the wave-function factors at zero momentum in the paired
vacuum; the second lists the three terms of the energy and the energy of the paired vacuum relative to the normal one,
with the full two-loop functional and with $V_{\rm CJT}$; all quantities are in units of the cutoff [C:TL-SETA]. Set A pairs in both gauges with the full
two-loop functional, its paired vacuum lies below the normal vacuum, and the Dirac-mass phase of $\mho_1$ does not form
in either gauge, so the paired vacuum is the lowest of the three [C:TL-SETA-ORDER]. The conclusion of Section 7.2 for
set A therefore survives the parts that $V_{\rm CJT}$ leaves out [C:TL-SETA-ORDER].

**The gauge dependence is large.** [Def] In the Feynman gauge the normal part of the exchange makes the wave-function
factors larger than one, which weakens the attraction: the pair amplitude falls by $44$ per cent and the condensation
energy by a factor of $15$, and the zeugon's own energy cancels a quarter of $V_{\rm ex}$ [C:TL-SETA]. In the Landau gauge the wave-function factors stay close to one, the pair amplitude rises by $3$ per cent
and the condensation energy by $12$ per cent [C:TL-SETA]. In the Landau gauge a massless zeugon gives no normal part
at all, which is why the ladder with wave-function factor one is self-consistent there (Section 2); with the massive
zeugon of the paired vacuum the normal part is of order $M_\zeta^2$, and in the paired vacuum it stays small
($A_1(0)=0.975$) [C:TL-KERN] [C:TL-SETA]; in the normal vacuum with the same massive zeugon, where nothing cuts off the
infrared, $A_1(0)$ is $0.880$ [C:TL-SETA]. The results of the two
gauges are therefore not two estimates of one number: the Feynman gauge with a fixed wave-function factor is the
poorer truncation, and the difference between the gauges measures what the truncation still omits (Section 9).

**Sets R and Z.** [Def] In the Feynman gauge the normal part of the exchange of the massive zeugon of the Higgs relation
makes the wave-function factor of species 1 large, $A_1(0)=1.52$ (set R) and $2.09$ (set Z), and with it the pairing of
both sets disappears [C:TL-RZ]. The Dirac-mass phase has a massless zeugon, whose normal part gives $A_1$ a logarithm
of the momentum that grows without limit towards zero momentum, so that its value at the lowest grid point depends on
the grid; on both grids the Dirac-mass phase does not form [C:TL-RZ]. So in the Feynman gauge the normal vacuum is the
lowest of sets R and Z [C:TL-RZ]. In the Landau gauge a massless zeugon gives no normal part, so the Dirac-mass phase (which has a massless
zeugon) is the same as without the normal part, and it remains the lowest vacuum of sets R and Z; the paired vacuum of set R in
the Landau gauge now lies above the normal one, by $2.5\times10^{-12}$ [C:TL-RZ]. Sets R and Z stay excluded; the
reason is now gauge dependent (no condensate in the Feynman gauge, a Dirac mass in the Landau gauge), while within
$V_{\rm CJT}$ it was a Dirac mass in both gauges [C:TL-RZ] [C:MC-MASSPH].

**Regulator dependence.** [Def] The sharp cutoff is not gauge invariant. Computed with the sharp cutoff, the zeugon
mass squared of the loop of the paired vacuum is $0.38$ (set A, Feynman), $2.27$ (set A, Landau) and $3.11$ (set R,
Landau) times the value of the Higgs relation, and for two species of equal charge, where any gauge-invariant
regularization gives zero, the sharp cutoff gives $0.96$, $0.80$ and $0.62$ times that value [C:TL-REG]. Using the
mass of the sharp loop instead of the Higgs value changes $V_{\rm ex}$ by $2.8$ per cent (set A, Feynman), $2.3$ per
cent (set A, Landau) and $13$ per cent (set R, Landau) [C:TL-REG]. The Higgs value is kept. For the same reason the
first-order term $V_{\rm HF}$ must not be added: with the sharp cutoff it carries a spurious zeugon mass of the cutoff,
and it would add $4.4\times10^{-5}$ (set A, Feynman) and $2.6\times10^{-5}$ (set A, Landau), comparable to or larger
than the condensation energy of the full two-loop functional [C:TL-HF1].

**What is still left out.** The vacuum polarization of the two species would make the zeugon coupling run between the
cutoff and the pair amplitude. Its size at the scale of the pair amplitude, in a gauge-invariant regularization, is a
coupling $0.58$ (Feynman) and $0.61$ (Landau) times its value at the cutoff for set A, and $0.25$ times for set R in
the Landau gauge; for sets R and Z in the Feynman gauge, which do not pair with the full two-loop functional, the same
estimate at the CJT pair amplitude gives $0.41$ and $0.24$ [C:TL-QUENCH]. This is not small; it is NOT COMPUTED here beyond this estimate [A:AS-QUENCH]. In set A
the contact interaction does most of the binding: with the zeugon alone (set Z) the pair amplitude is about $65$ times
smaller [C:CS-SETZ].

## 7.4 Can a pair condensate and a Dirac mass coexist?

**The question.** [Def] A vacuum in which a finite pair amplitude and finite Dirac masses $m_1(p)$, $m_2(p)$ are
present together is called here a *coexistence vacuum*. Section 7.2 tests the paired vacuum only against *small*
masses (a linear test) and compares it only with the *pure* mass phase. A coexistence vacuum could lie lower than both
and be reached by a first-order transition, which no linear test sees. This section solves the three coupled gap
equations at finite size and looks for such a vacuum.

**The equations.** [Def] The setting is $V_{\rm CJT}$ of Section 3 in the ladder truncation, with the contact term of
the model [A:AS-NOSAME]. The equations are the three gap equations of Section 7.2 for $\Sigma(p)$, $m_1(p)$ and
$m_2(p)$, now solved at finite size instead of linearized in the masses; as in Section 7.2, $\Delta$ in $\mathcal P$
and $\mathcal W$ stands for the pair amplitude $\Sigma(k)$ at the momentum $k$. The contact term enters only the pair
equation [C:MA-FIERZPA]. For the program the fermion determinant is written as
$$\mathcal P=k^4+k^2\,(2\Delta^2+\tau_m)+(\Delta^2+m_1m_2)^2 ,$$
which equals the form of Section 7.2 identically. The form of Section 7.2 subtracts terms of the size of the fourth
power of the masses, and it loses its digits when $k^2$ and $\Delta^2+m_1m_2$ are both small compared with the squared
masses, as in a pure mass phase at small $k$; the form above has no subtraction. The value of $V_{\rm CJT}$ at a
solution, in units of the fourth power of the cutoff, is
$\int dk^2k^2\,[-\mathcal W+\tfrac12(\Delta\partial_\Delta\mathcal W+m_1\partial_{m_1}\mathcal W+m_2\partial_{m_2}\mathcal W)]/(16\pi^2)$,
with $\mathcal W$ taken relative to its massless value $2\ln k^4$. The zeugon mass follows from the Higgs relation with
the decay constant of the pair amplitude alone [A:AS-COEXF]; a vacuum without a pair amplitude has a massless zeugon.
A solution is called *linearly stable* when the largest eigenvalue $\varepsilon_{\rm all}$ of the linear operator of
all three equations together, at the solution, is below one, the criterion of Section 7.2 applied to all three
amplitudes. It is a test against small changes, made at fixed zeugon mass and within the three functions
$\Sigma$, $m_1$, $m_2$. At a paired solution the operator does not mix the pair amplitude with the masses, so
$\varepsilon_{\rm all}$ is the larger of the eigenvalue of the pair equation alone and $\varepsilon_m$ of Section 7.2;
the new information there is the eigenvalue of the pair equation. The reports of the programs write mu for
$\varepsilon_{\rm all}$.

**The search.** [Def] Each of the three sets and two gauges is solved from eight starting points, each constant in
momentum, with the values $(\Sigma,m_1,m_2)$: $(0.3,10^{-3},10^{-3})$, a pair amplitude with small masses;
$(10^{-3},0.3,0)$, a mass of $\mho_1$ with a small pair amplitude; $(0.1,0.1,0.03)$ and $(0.1,0.3,0.1)$, a pair
amplitude with masses of similar or larger size; $(10^{-3},0,0.3)$, a mass of $\mho_2$ with a small pair amplitude;
$(0.3,0,0)$, the pure pair amplitude; $(0,0.3,0)$, the pure mass of $\mho_1$; and zero. No start has masses of
opposite sign. The Rust program iterates with damping and then applies Newton's method with closed-form derivatives.
The Python program uses a different grid, a numerically integrated angular average and numerical derivatives of
$\mathcal W$, finds the zeugon mass of each paired vacuum from the Higgs relation itself, and iterates only. A damped
iteration converges only to a linearly stable solution, unless the start lies in a set that the equations keep, such
as zero masses or zero pair amplitude; the saddle points in the table below were reached from such starts. A
coexistence vacuum that is a saddle point could therefore not be found by this search.

**Result.** No start converges to a coexistence vacuum, in any set or gauge, in either program [C:CX-NOCOEX]. Every start
ends in a vacuum with only a pair amplitude, only a mass of $\mho_1$ ($m_2=0$), or neither; starts with both amplitudes
lose one of them [C:CX-NOCOEX]. The vacua reached, with their energies and stability, are:

| set, gauge | lowest vacuum | $V$ | $\varepsilon_{\rm all}$ | other vacua reached ($\varepsilon_{\rm all}$) |
|:--|:--|:--|:--|:--|
| A, Feynman | paired | $-5.833\times10^{-5}$ | $0.776$ | mass $-2.81\times10^{-12}$ ($1.224$); normal ($1.2$) |
| A, Landau | paired | $-2.309\times10^{-5}$ | $0.846$ | normal ($1.1$) |
| R, Feynman | mass | $-2.917\times10^{-5}$ | $0.868$ | paired $-3.85\times10^{-6}$ ($1.133$); normal ($2.3$) |
| R, Landau | mass | $-1.592\times10^{-6}$ | $0.881$ | paired $-1.14\times10^{-11}$ ($1.449$); normal ($1.7$) |
| Z, Feynman | mass | $-2.917\times10^{-5}$ | $0.712$ | paired $-2.55\times10^{-12}$ ($1.977$); normal ($2.3$) |
| Z, Landau | mass | $-1.592\times10^{-6}$ | $0.845$ | normal ($1.7$) |

The eigenvalues of the normal vacuum (massless fermions and zeugon) depend on the infrared end of the grid: the two
programs, whose grids end at $k^2=e^{-40}$ and $e^{-23}$, give $2.35$ and $2.28$ (sets R and Z, Feynman) and $1.76$
and $1.71$ (Landau), so they are given to two figures; all are above one [C:CX-RZ].

In each set and gauge exactly one vacuum reached is linearly stable, and it is the lowest [C:CX-SETA] [C:CX-RZ]. The
paired vacuum of set A is linearly stable also when the pair amplitude and both masses change together; and every
start of set A, among them finite combinations of a pair amplitude and masses, ends in it or in a vacuum above it
[C:CX-SETA]. In sets R and Z the mass phase is linearly stable, also
against a small pair amplitude, and the paired vacua of these sets are saddle points [C:CX-RZ]. Sets R and Z have the
same $\lambda$ and differ only in $\kappa$, which enters only the pair equation [C:MA-FIERZPA]; so their mass phases
are the same, while their eigenvalues differ, because $\kappa$ enters the linear operator through the pair equation.

**Accuracy.** The values at zero momentum and the energies change by at most $2.6\times10^{-6}$ (relative) when the
grid is coarsened from 400 to 320 nodes; both grids end at $k^2=e^{-40}$ and use the same quadrature rule
[C:CX-NUM]. The Python
program, with its own grid, angular average and zeugon mass, agrees with Rust to $1.4\times10^{-6}$ in the values,
$1.5\times10^{-6}$ in the energies and $1.5\times10^{-6}$ in the zeugon mass [C:CX-NUM]. The numbers of Section 7.2 were
computed with a simpler quadrature of the kernel near $k=p$; with it this program reproduces them to
$3\times10^{-10}$ [C:CX-NUM]. The quadrature of this section, which both programs use and which agrees between them,
is the more accurate one. The two differ by up to five per cent in the energies of the smallest condensates: the mass
phase of set A in the Feynman gauge, $-2.81\times10^{-12}$ here and $-2.89\times10^{-12}$ in Section 7.2; the paired
vacuum of set R in the Landau gauge, $-1.14\times10^{-11}$ and $-1.20\times10^{-11}$; the mass phases of $\lambda=0.3$,
$-2.917\times10^{-5}$ and $-2.930\times10^{-5}$ (Feynman), $-1.592\times10^{-6}$ and $-1.603\times10^{-6}$ (Landau)
[C:CX-NUM]. No conclusion of Section 7.2 depends on this difference.

**What this does and does not show.** Eight starts do not prove that no coexistence vacuum exists. They show that no
start converges to a linearly stable coexistence vacuum, that starts with both amplitudes lose one of them, and that
the lowest vacuum reached is the only linearly stable one reached [C:CX-NOCOEX]. A coexistence vacuum with its own
zeugon mass, different from the mass the assumption [A:AS-COEXF] gives it, is not excluded either. The computation is
within $V_{\rm CJT}$; Section 7.3 shows that the parts it omits change the energies of set A by large factors but not
the order of its vacua [C:TL-SETA-ORDER], and coexistence with those parts is NOT COMPUTED. Within these limits the
conclusion of Section 7.2 stands: set A pairs and acquires no mass, and only one symmetry breaking occurs; sets R and
Z acquire a mass of $\mho_1$ and do not pair [C:CX-SETA] [C:CX-RZ].

## 7.5 How large may a four-fermion term of one species be?

**The question.** [Def] The quartic term of the model is $G_{\rm 4f}J_1\!\cdot\!J_2$ alone [A:AS-NOSAME]. The
symmetries also allow the terms $G_{11}J_1\!\cdot\!J_1$ and $G_{22}J_2\!\cdot\!J_2$, with two fields of one species,
and the exchange of any massive vector would produce them. This section asks how large these terms may be before set
A loses its superfluid, within $V_{\rm CJT}$ and for the tests listed below. Their size is measured relative to the
term of the model by $r_i=-G_{ii}/G_{\rm 4f}$; a positive $r_i$ attracts in the Dirac-mass channel of $\mho_i$. Only
terms that are products of two vector currents are treated.

**The kernels.** [Def] A product of currents $C_{ij}J_i\!\cdot\!J_j$ is the local limit of the exchange of a heavy
vector, so its ladder kernels follow the rule of the zeugon with the products of charges replaced by the coefficients.
To see the normalization, integrate out a vector of mass $M$ and coupling $g$ that couples to $q_1J_1+q_2J_2$: it
gives $-\tfrac{g^2}{2M^2}(q_1J_1+q_2J_2)^2$, a mixed term $G_{\rm 4f}=-g^2q_1q_2/M^2$ and terms of one species
$G_{ii}=-g^2q_i^2/(2M^2)$. With the charges of the zeugon in the units in which its pair kernel carries $\lambda_g$ and its
mass kernels of Section 7.2 carry $2\lambda_g$ and $\tfrac12\lambda_g$ ($q_1q_2=-1$, $q_1^2=2$, $q_2^2=\tfrac12$) this is $r_1=1$, $r_2=\tfrac14$, and the
dimensionless mixed coupling $G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$ equals $\lambda/M^2$ in units of the cutoff, the
local limit of the zeugon's own pair kernel $\lambda\bar D$ (Feynman gauge). Hence, with $\kappa$ the contact
coupling of the pair equation, the Dirac-mass equation of $\mho_i$ gets the constant kernel $c_i=2r_i\kappa$:
$$m_i(p)=\int dk^2\,k^2\,\big[c_i+f_i\lambda_g\bar D(p,k;M_\zeta^2)\big]\,\tfrac14\partial_{m_i}\mathcal W(k),\qquad
f_1=2,\ f_2=\tfrac12 ,$$
with $\lambda_g$ and $\mathcal W$ as in Section 7.2. For $r_1=1$, $r_2=\tfrac14$, $\kappa=\lambda/M_\zeta^2$ and
$\bar D\to1/M_\zeta^2$ the constant kernels equal the mass kernels of the zeugon; this ratio $r_2/r_1=\tfrac14$ is
called the *zeugon ratio*. The factor 2 in $c_i$ is this derivation; no program checks it independently, and both
programs use it. [Def] Each term contains the fields of one species only, while the pair amplitude joins a $\mho_1$ to
a $\mho_2$, and the constant kernels multiply masses that are zero in the paired vacuum; so the pair equation and the
paired vacuum stay as they are, as the programs find (the paired energy is unchanged at every strength tested)
[C:SS-NOCOEX]. What changes is the stability of the paired vacuum against a mass and the energy of the competing mass
phase. In the normal vacuum the same terms act also on the pairs of one species and on the particle-antiparticle
channels of one species, computed in Section 7.1 [C:CH-SAMESP]: by the same rule the pair channels of $\mho_i$ get
$-2r_i\kappa A_{\rm contact}$ and its particle-antiparticle channels $+2r_i\kappa A_{\rm contact}$, so the operators
become $\mp2B_i$ with $B_1=\lambda A+r_1\kappa A_{\rm contact}$ and $B_2=\tfrac\lambda4A+r_2\kappa A_{\rm contact}$,
and a channel is unstable when $B_i$ has the eigenvalue $-\tfrac12$ (pairs) or $+\tfrac12$ (particle-antiparticle).

**Three limits.** Each is found in both gauges.

1. *The channels of one species in the normal vacuum.* No pair of one species and no particle-antiparticle channel
   of one species other than the Dirac masses is unstable for $-0.7756<r_1<1.7131$ and $-0.6132<r_2<2.0965$; at the
   ends of these intervals one becomes unstable [C:CH-SAMECONTACT]. The lower limits come from the pairs of one
   species in the channel J0-even with the zeugon mass squared $0.0064$ (Landau gauge), a value near the zeugon mass of
   the paired vacuum; with a massless zeugon they are $-0.786$ and $-0.617$ [C:CH-SAMECONTACT]. The upper limits come from the
   particle-antiparticle channel J1-odd (channel names of Section 7.1). The Dirac masses (the particle-antiparticle
   channels J0-even and its $\gamma_5$ partner) are left out of this limit; the next two limits treat the scalar Dirac
   mass in the paired vacuum, and the pseudoscalar mass is not computed there.
2. *Stability of the paired vacuum against a Dirac mass*, for $r_i\ge0$. The largest eigenvalue $\varepsilon_{\rm
   all}$ of Section 7.4 reaches one at $r_1=0.4448$ (Feynman) and $0.4435$ (Landau) for $G_{11}$ alone, and at
   $r_2=0.6349$ and $0.5983$ for $G_{22}$ alone [C:SS-WINDOW].
3. *Energy*, for $r_i\ge0$. Within $V_{\rm CJT}$ the pure mass phase, which has a massless zeugon, reaches the energy
   of the paired vacuum at $r_1=0.3854$ (Feynman) and $0.4051$ (Landau) for $G_{11}$ alone, and at $r_2=0.6044$ and
   $0.5761$ for $G_{22}$ alone [C:SS-WINDOW]. For one term at a time and in both gauges this limit is reached before
   the stability limit [C:SS-ENFIRST] (along the zeugon ratio as well: $0.3854$ against $0.4421$ and $0.4051$ against
   $0.4424$, Rust only), so the paired vacuum ceases to lie below the mass phase while it is still linearly stable; a
   linear test alone would place the limit too high.

**Result.** With one term at a time, in both gauges and within $V_{\rm CJT}$, the window
$$-0.775<r_1<0.385,\qquad -0.613<r_2<0.576$$
is the largest one in which all the tests above are passed [C:SS-WINDOW]. Its two ends mean different things. The upper
ends are energy limits: above them the pure Dirac-mass phase lies below the paired vacuum. The lower ends are limits of
the normal vacuum: below them a pair of one species becomes unstable there. Inside the window, for $r_i\ge0$, the
paired vacuum is linearly stable against the pair amplitude and the scalar Dirac masses and lies below the pure mass
phase; for $r_i<0$ only the normal-vacuum channels were tested. Along the zeugon ratio the upper limit is $r_1<0.385$,
the same as for $G_{11}$ alone, because the competing mass phase is that of $\mho_1$, on which $G_{22}$ has no effect
[C:SS-WINDOW]. At $0.98$ of the smaller limit of each ray with $r_i\ge0$, the eight starts of Section 7.4 reach no
vacuum with both a pair amplitude and a mass, and the paired vacuum is the lowest of the vacua reached [C:SS-NOCOEX].

The zeugon itself is not concerned: its exchange between two fields of one species is already contained in the kernels
$f_i\lambda_g\bar D$. The values $r_1=1$, $r_2=\tfrac14$ describe a *further* heavy vector with the charges of the
zeugon, of the kind that could produce $G_{\rm 4f}$ in the first place; such a vector would bring terms of one species
that set A does not tolerate. The assumption [A:AS-NOSAME] can be weakened to the window above but not dropped.

**Accuracy.** [C:SS-NUM] The limits of the paired vacuum are the same on grids of 400 and 320 nodes to within the
width of the bisection ($10^{-9}$ for the stability limits, $10^{-6}$ for the energy limits); both grids end at
$k^2=e^{-40}$ and use the same rule. The Python program finds the stability limit by another route (a closed form for
the rank-one change of the linear operator, built from numerical derivatives) and the energy limit with its own grid,
angular average and zeugon mass; it agrees with Rust to $6\times10^{-5}$ and $2\times10^{-7}$, and this difference
between the programs is the better measure of the numerical uncertainty. Python finds the limits of the channels of one
species by bisection on eigenvalues computed directly, where Rust uses a rank formula, and agrees to $4\times10^{-15}$
on a common small grid [C:CH-SAMECONTACT].

**What this does not show.** The limits hold for one term at a time and, for the upper limit, for the zeugon ratio;
other directions in the plane of $(r_1,r_2)$ are not scanned. For $r_i<0$ the paired vacuum itself is not tested. The
stability test is linear, at fixed zeugon mass, within the three functions $\Sigma$, $m_1$, $m_2$, as in Section 7.4;
the stability of the paired vacuum against pairs of one species, against the particle-antiparticle channels and
against a pseudoscalar Dirac mass, phases with pairs of one species, operators of one species that are not products
of vector currents, the same question beyond $V_{\rm CJT}$ (Section 7.3 shows that the omitted parts change the
condensation energy of set A by large factors, so the energy limits are the numbers most exposed to them), and the
effect of the terms on the zeugon mass of the paired vacuum (none within the assumption [A:AS-COEXF]) are NOT COMPUTED.

## 7.6 A vacuum in which only one chirality pairs

**The question.** [Def] The pair field has a left-handed part $\Delta_{LL}$ (two left-handed Weyl fields, one of each
species) and a right-handed part $\Delta_{RR}$ (Section 6.3). The paired vacuum of set A has both, with equal moduli:
it is the Lorentz-scalar pair $0^+$, and parity, which exchanges the two, is unbroken. A vacuum with $\Delta_{LL}\neq0$
and $\Delta_{RR}=0$ would break parity, and its one complex field would have one phase, which the zeugon absorbs, so it
would have no axion. This section asks whether such a vacuum competes with the paired vacuum, within $V_{\rm CJT}$ and
with zero Dirac masses.

**Why the two chiralities separate.** With zero Dirac masses, the propagator of a massless fermion and the vertices of
the zeugon and of the contact term (both products of vector currents) keep the chirality of every line. The fermion
[Def] Here $C$ is the charge-conjugation matrix ($C=\gamma_2\gamma_4$ in the Euclidean chiral basis of the programs), $P_{L,R}=\tfrac12(1\mp\gamma^{\rm ch})$ are the chiral
projectors, and $\Delta_L$, $\Delta_R$ are the gaps of the two sectors: in the normalization of Section 6.3,
$\Delta_L=\sqrt2\,|\Delta_{LL}|$ and $\Delta_R=\sqrt2\,|\Delta_{RR}|$, so that the paired vacuum has
$\Delta_L=\Delta_R=\rho_0$, the gap $\Sigma(0)$ of Section 7.2. The fermion determinant with the pair matrix
$\Delta_LCP_L+\Delta_RCP_R$ is then the product of a left-handed and a right-handed
factor, $\big((k^2+\Delta_L^2)/k^2\big)^2\big((k^2+\Delta_R^2)/k^2\big)^2$ relative to the massless value; and a check of
the chirality counting (Feynman vertex, massless lines) confirms that the ladder kernel maps a left-handed pair matrix
to a left-handed one [C:OC-SECTORS]. So each chirality carries half of
$\mathcal W$ of Section 7.2 at the same gap, and the gap equation of $\Delta_{LL}$ does not contain
$\Delta_{RR}$. The two sectors are coupled only through the zeugon mass [A:OC-HALF]. The kinetic term of Section 6.3
gives the zeugon a mass term $Z|\Delta_{LL}|^2q^2$ from each sector, both condensates having charge one under the
zeugon [C:MA-BREAK2]; so one paired sector gives half the $F^2$, and half the $M_\zeta^2=2\pi^2\lambda F^2$, of two
paired sectors with the same gap. And since $\mathcal W$ of one sector is half of $\mathcal W$ at the same gap, the
energy $\int[-\mathcal W+\tfrac12X\cdot\mathcal W_X]$ of Section 7.2 is halved term by term. So the gap equation of the
one-chirality vacuum is that of the paired vacuum with this smaller zeugon mass, its energy is half the two-sector
formula, and the unpaired sector adds nothing. Both programs impose this halving of $F^2$ and of the energy; they do
not test it [A:OC-HALF].

**Result.** In both gauges a one-chirality vacuum exists, and it lies above the parity-symmetric paired vacuum
[C:OC-ORDER]:

| vacuum, gauge | gap of a paired sector at $k=0$ | $M_\zeta$ | $V$ |
|:--|:--|:--|:--|
| both chiralities, Feynman | $0.2328$ | $0.08276$ | $-5.833\times10^{-5}$ |
| one chirality, Feynman | $0.2389$ | $0.05910$ | $-3.093\times10^{-5}$ |
| both chiralities, Landau | $0.1743$ | $0.06959$ | $-2.309\times10^{-5}$ |
| one chirality, Landau | $0.1787$ | $0.04974$ | $-1.225\times10^{-5}$ |

The one-chirality vacuum has a lighter zeugon, $0.714$ (Feynman) and $0.715$ (Landau) of the paired one, close to
the $1/\sqrt2$ that half the $F^2$ would give at equal profiles, and therefore a slightly stronger attraction and a
slightly larger gap in the paired sector [C:OC-ORDER]; but it gains the condensation energy of one sector only, $0.530$ (Feynman) and $0.531$
(Landau) of that of the paired vacuum [C:OC-ORDER]. It is also unstable: a small $\Delta_{RR}$ grows, since the
largest eigenvalue of the pair operator of the unpaired sector at its zeugon mass is $1.205$ (Feynman) and $1.128$
(Landau), above one [C:OC-STAB]. The paired vacuum, in turn, is linearly stable against making the two moduli unequal:
that change leaves $F^2$, and hence the zeugon mass, unchanged at first order, and its eigenvalue is that of the pair
equation, $0.776$ (Feynman) and $0.846$ (Landau) [C:OC-STAB]. So within $V_{\rm CJT}$ the one-chirality vacuum is a
stationary point that is not a minimum: it is unstable towards pairing the other chirality. And within $V_{\rm CJT}$
with zero Dirac masses, no linear instability towards breaking parity is found at the paired vacuum; a vacuum with
both sectors paired but with unequal gaps is not excluded by these linear tests alone [C:OC-STAB].

**Accuracy.** The values of the one-chirality vacuum change by at most $7.4\times10^{-7}$ (largest for $M_\zeta^2$)
when the grid is coarsened from 400 to 320 nodes, and the
Python program, with its own grid, angular average and zeugon mass, agrees with Rust to $1.2\times10^{-6}$ in the
values, zeugon masses and energies, and to five figures in the eigenvalue of the unpaired sector [C:OC-NUM]. The two
programs share the energy formula, the Pagels-Stokar formula and the halving of $F^2$ and of the energy, so this
agreement checks the numerics, not those inputs [A:OC-HALF].

**What this does not show.** The stability of the one-chirality vacuum against a Dirac mass, which joins the two
chiralities; the same question with a bare mass $m_\mho\ne0$, which also joins them; and the question beyond
$V_{\rm CJT}$ (in particular the energy of the zeugon itself, whose mass differs between the two vacua) are NOT
COMPUTED.

# 8. The recursion: adjusting the couplings until all three methods admit the superfluid

The three methods do not agree for every coupling, because the constant-gap methods have the higher critical line
(Section 4). The couplings were therefore adjusted in a recursion until every requirement of this document held at
once: a superfluid in all three methods, in both gauges, stable against the Dirac mass and below the mass phase within
$V_{\rm CJT}$, with $\kappa<1$ so that the zeugon is needed.

**Step 1.** [Def] The first step fixed $\lambda=0.3$, started from the pure zeugon ($\kappa=0$, set Z), solved all
three methods self-consistently in the Feynman gauge at each value of $\kappa$, accepted a method as superfluid if
its gap is at least $0.01\Lambda_{\rm UV}$, and raised $\kappa$ by $0.05$ whenever a method failed. It stopped at
$\kappa=0.45$, where all three methods are superfluid; at the previous value $\kappa=0.40$ the HS and KS gaps are
still below $0.01\Lambda_{\rm UV}$ [C:CS-RECUR]. Its end point is set R.

**Step 2.** Set R fails two requirements that step 1 did not test: in the Landau gauge HS and KS find no superfluid
[C:MC-SETR-L], and its paired vacuum is unstable towards a Dirac mass [C:MC-STAB]. Both failures come from the large
zeugon coupling. The instability towards a Dirac mass does because the mass channel of $\mho_1$ has the ladder
strength $2\lambda$ [C:MA-SAMESP]. The failure in the Landau gauge does because $\kappa=0.45$ lies below the
Landau-gauge constant-gap line $1-\tfrac32\lambda=0.55$, although it lies above the Feynman-gauge line
$1-2\lambda=0.40$; the two lines are $\lambda/2$ apart, a distance that grows with $\lambda$ [Def] [C:CS-CONSTCRIT]
[C:MC-LANDAU]. [Def] The second step therefore lowered
$\lambda$ to at most $\tfrac14$ and raised $\kappa$ towards, but below, one, and tested every requirement on the grid
$\kappa\in\{0.8,0.9,0.95\}$, $\lambda\in\{0.10,0.15,0.20,0.25\}$. Every point of this grid except
$(\kappa,\lambda)=(0.8,0.10)$ satisfies all requirements [C:MC-WINDOW]. The excluded point lies on the Feynman-gauge
constant-gap critical line $\kappa_c=1-2\lambda=0.8$ [C:CS-CONSTCRIT]. In the Landau gauge none of the three methods
has a pair amplitude there; in the Feynman gauge CJT has one, while HS and KS have only marginal amplitudes that
depend on the momentum grid, between $1.48\times10^{-3}$ and $6.81\times10^{-3}$, below the threshold of Section 6.1
[C:MC-WINDOWX]. Set A, $(0.9,0.15)$, is an interior point of the viable window, chosen by convention: its four
neighbours on the grid also satisfy all requirements [C:MC-WINDOW]. It is the end point of the recursion.

![Pair amplitude of each method along step 1 of the recursion at $\lambda=0.3$, Feynman gauge [C:CS-RECUR]. The CJT amplitude is nonzero at every step; the HS and KS amplitudes reach the threshold $0.01$ between $\kappa=0.40$ and $\kappa=0.45$ [C:CS-RECUR].](../figures/condensate/fig_recursion.pdf)

![Pair amplitude of each method as a function of the contact coupling at $\lambda=0.15$, Feynman gauge [C:CS-ONSET]. The CJT amplitude appears between $\kappa=0.65$ and $0.675$, near the critical value $0.666$ of the line of Section 3, and the HS and KS amplitudes between $\kappa=0.675$ and $0.70$, the critical value of the line of Section 4 [C:CS-ONSET] [C:CS-CJTCRIT] [C:CS-CONSTCRIT].](../figures/condensate/fig_gap_vs_kappa.pdf)

![Step 2 of the recursion: the viable window in the plane of $\lambda$ and $\kappa$. Filled circles: all requirements hold; open square: excluded. The lines are the critical lines of the CJT ladder and of the constant-gap methods in the two gauges; set A lies inside the window, sets R and Z outside [C:MC-WINDOW].](../figures/masschannel/fig_viable_window.pdf)

# 9. What is computed, what is assumed, and what is not computed

| question | answer | tag |
|:--|:--|:--|
| ground state of CJT, HS, KS | superfluid in set A, both gauges | C:CS-SETA, C:MC-SETA-L |
| sets R and Z | excluded (Landau gauge, Dirac mass) | C:MC-SETR-L, C:MC-STAB |
| pair that condenses | $J=0$ doublet among the mixed-species pair channels; $0^+$, spin zero, selected by $m_\mho$ | C:CH-COMB, C:CS-SELS |
| other channels | pairs of one species and particle-antiparticle channels other than the Dirac mass are stable in set A, in the normal vacuum | C:CH-SAMESP |
| competing Dirac mass | stable in set A with the contact term of the model; below the mass phase within $V_{\rm CJT}$ | C:MC-STAB, C:MC-MASSPH, A:AS-NOSAME |
| pair condensate together with a Dirac mass | no start of eight converges to such a vacuum in any set or gauge; within $V_{\rm CJT}$ set A pairs and has no mass, sets R and Z have a mass of $\mho_1$ and no pairing | C:CX-NOCOEX, C:CX-SETA, C:CX-RZ |
| four-fermion terms of one species | within $V_{\rm CJT}$, one term at a time: upper limits $r_1<0.385$, $r_2<0.576$ (the mass phase reaches the paired energy, before the linear instability); lower limits $r_1>-0.775$, $r_2>-0.613$ (pairs of one species in the normal vacuum); a further vector with the charges of the zeugon ($r_1=1$) is not tolerated | C:SS-WINDOW, C:SS-ENFIRST, C:CH-SAMECONTACT |
| one chirality paired ($\Delta_{LL}\ne0$, $\Delta_{RR}=0$) | exists; above the paired vacuum ($V_{\rm one}/V_{\rm paired}=0.530$ (Feynman), $0.531$ (Landau)) and unstable towards pairing the other chirality, within $V_{\rm CJT}$ | C:OC-ORDER, C:OC-STAB |
| full two-loop functional (CJT) | set A pairs in both gauges and is the lowest vacuum; condensation energy $15$ times smaller (Feynman), $12$ per cent larger (Landau) | C:TL-SETA, C:TL-SETA-ORDER |
| gap (one quasi-particle) | $\sqrt{\Delta^2+m_\mho^2}$ for a constant pair amplitude; the CJT pole mass is NOT COMPUTED | C:CS-BDGS |
| amplitude mode | $2\Delta$ (HS, frozen $K$) | C:CS-HSAMP |
| axion mass | $2m_\mho$ (constant pair amplitude, limit $m_\mho\to0$), $1.959\,m_\mho$ (CJT, set A) | C:CS-AXMASS, C:CS-CJTAX |
| axion decay constant | $f_{\rm ax}=F$ | C:CS-FAX |
| zeugon mass | $M_\zeta^2=g_\zeta^2q_\Delta^2F^2$ | C:CS-EFT |
| field equations | Section 6.4 | C:CS-EFT |
| who mediates | the zeugon (set A) | C:CS-MEDIATE |
| viable couplings | eleven of twelve grid points, including set A; the excluded point lies on the constant-gap critical line | C:MC-WINDOW, C:MC-WINDOWX |

**Results checked in one language only.** Most results are computed in Rust and checked in Python or in the Wolfram
Language. The following were computed in one language only: the normalization of the contact operator and the equality
of each channel with its $\gamma_5$ partner, which Section 7.1 also derives from a symmetry [C:CH-CONTACT] [C:CH-G5],
the grid convergence of set A [C:CS-GRID], the regulator dependence, the first-order term and the size of the running of Section 7.3 [C:TL-REG] [C:TL-HF1] [C:TL-QUENCH] (in Rust, with the identities behind them derived in the Wolfram Language), the unboundedness of the constant-gap CJT functional [C:CS-KSBOUND], the limits along the zeugon ratio in Section 7.5 [C:SS-WINDOW], and,
among the results of set A in the Feynman gauge [C:CS-SETA], the values of $V_{\rm min}$, of the projected coupling $K$
and of the KS ratio $m_\sigma/\Delta$, in Rust (the pair amplitudes and the zeugon masses of set A are also computed in
Python, and the CJT axion mass is computed in Rust and in Python [C:CS-CJTAX]); and the symbolic results of Section 6,
namely the relation between the mixing angle and the axion phase, the effective field equations, the axion decay
constant, the equality of KS and HS at a stationary point and the Pagels-Stokar formula for a constant pair amplitude
[C:CS-ANGLE] [C:CS-EFT] [C:CS-FAX] [C:CS-KSHS] [C:CS-PS], in the Wolfram Language. Two results are also checked in
Python. Python projects the kernel applied to every structure of each of the twelve pair channels onto the structures of
its list, at momenta, zeugon masses and gauges other than those of Rust; the largest residual is $6.4\times10^{-16}$ of
the size of the integrand, the level of rounding, while a control list without one structure leaves $1.7\times10^{-2}$,
so no structure is missing [C:CH-CLOSURE]. And Python recomputes the four requirements of the viable window at its
eleven viable points with its own solvers and finds all eleven viable [C:MC-WINDOW].

**Assumptions.** The ladder truncation with a sharp cutoff, solved in the Feynman and the Landau gauge
[A:AS-LADDER]; the form of the contact interaction, a product of the currents of the two species with no term of
one species [A:AS-NOSAME], and its attractive sign [A:AS-ATTR]; the kinetic coefficient of the modulus of
the pair field, used only for the amplitude mode [A:AS-DERIV]; that channels with $J\ge3$ bind more weakly
[A:AS-JMAX]; the background used for the mass response of the constant-gap methods [A:AS-MASSBG]; the zeugon mass of a vacuum with Dirac masses, taken from the pair amplitude alone [A:AS-COEXF]; that instanton and
Pontryagin-density effects of the anomalies of the PQ rotation are left out [A:AS-NOINST] and that no other
explicit breaking of the PQ rotation is present [A:AS-PQQUAL], so that the axion is massless at $m_\mho=0$; and that the dark spinor couples to the Standard Model only through gravity [A:AS-NOSM].

**The limits of the ladder.** The ladder sets the wave-function factor of the fermion to one and uses the bare
zeugon vertex. Both approximations make the results depend on the gauge, which this document shows directly: the
critical zeugon coupling of the scalar channel is $\tfrac14$ in the Feynman gauge and $\tfrac13$ in the Landau gauge
[C:CH-LIMITS], and set R pairs in one gauge and not in the other [C:MC-SETR-L]. The ladder also omits the would-be Goldstone boson of the $R_\xi$ gauges, and a wave-function factor of one is
self-consistent only in the Landau gauge [A:AS-LADDER]. A physical conclusion is therefore drawn here only when it
holds in both gauges, which is a test within the truncation and not a proof of gauge invariance. Corrections beyond
the ladder are NOT COMPUTED, and this document does not tell whether they would reduce the gauge dependence. Each
loop sums one pair of species, so no large number of internal states suppresses them [Def]; the spread of up to a
quarter between the methods and up to a third between the gauges in set A (Section 2) [C:CS-SETA] [C:MC-SETA-L] is
the only measure of their size here. It does not measure the parts of the two-loop functional that all three
potentials leave out (Section 3); Section 7.3 computes them for the CJT method and finds the gauge dependence of the
condensation energy of set A larger with them than without them [C:TL-SETA].

**Not computed.** The pole mass of the CJT quasi-particle, the stability of the paired vacuum against pairs of one
species and against the particle-antiparticle channels other than the Dirac mass, the KS point obtained by inserting
the Higgs relation before minimizing, the CJT amplitude mode, the effect of the
$\Delta$-dependence of the projected coupling on the HS amplitude mode, the vertex corrections to the axion mass, the
corrections beyond the ladder, channels with $J\ge3$, a phase with both a pair condensate and a Dirac mass beyond $V_{\rm CJT}$ (Section 7.4 finds none within it), the vacuum polarization of the dark spinors (the running of the zeugon coupling, whose size Section 7.3 estimates) and a zeugon propagator of the paired vacuum solved together with the fermions, the parts of the two-loop functional for the HS and KS methods, the stability of the paired vacuum against operators of one species that are not products of vector currents, and against vector-vector terms of both species in directions other than those of Section 7.5, the physical value of the cutoff $\Lambda_{\rm UV}$, and the coupling to gravity are NOT
COMPUTED in this document. The identification of the condensate, the axion and the zeugon
with dark matter or dark energy is also NOT COMPUTED here.

# Appendix A. Definitions

* **Admit a superfluid**: [Def] a method admits a superfluid when its self-consistent pair amplitude is at least
  $0.01\Lambda_{\rm UV}$.
* **Amplitude mode**: the oscillation of the modulus $|\Delta|$ of the pair field about its value in the ground state.
* **Anomaly**: the failure of a classical symmetry to survive quantization, measured by traces of products of charges
  over the left-handed Weyl fields.
* **Axion**: the parity-odd phase of the pair condensate, a composite pseudoscalar Nambu-Goldstone boson of the PQ
  rotation, made massive by the bare mass of the dark spinor.
* **Benchmark set**: a choice of the couplings $(\kappa,\lambda)$ at which the programs report full results: A
  $(0.9,0.15)$, R $(0.45,0.3)$, Z $(0,0.3)$; only A survives every requirement.
* **Charge-conjugate field**: the field $\mho^c$ that describes the antiparticle of $\mho$ as a particle; it carries
  the opposite charges. A pair $\mho_1\mho_2$ is described as a self-energy between $\mho_1$ and $\mho_2^c$.
* **Coexistence vacuum**: a vacuum in which a pair amplitude and Dirac masses are present together (Section 7.4).
* **Full two-loop functional**: the two-loop two-particle-irreducible functional of the contact interaction and of the
  exchange of one zeugon with all its components: the pairing part kept by $V_{\rm CJT}$, the normal part, and the
  zeugon's own one-loop energy (Section 7.3).
* **Normal part of the exchange**: the exchange of one zeugon between two normal components of the fermion propagator,
  the components that do not change the number of particles; it gives the wave-function factors $A_1$, $A_2$.
* **Product integration**: a quadrature rule for an integrand with one non-smooth factor: the non-smooth factor is
  integrated exactly enough on pieces that shrink towards its kink, and the smooth factor is interpolated between the
  grid points.
* **Quenched**: without the vacuum polarization of the dark spinors, so that the zeugon coupling does not run.
* **Regulator dependence**: the change of a result when the cutoff is imposed in another way; the sharp cutoff is not
  gauge invariant and gives the zeugon a spurious mass.
* **CJT potential**: the effective potential of Cornwall, Jackiw and Tomboulis, a functional of the full propagator
  that is stationary at the physical propagator. In this document its two-loop part is truncated to the exchange
  between pairing components (Section 3).
* **Coherence factors**: the factors by which the pair amplitude modifies the response of the paired vacuum to an
  external perturbation, here to Dirac masses.
* **Condensate**: a nonzero vacuum expectation value of a product of fields, here of a pair of dark spinors or of a
  dark spinor and its antiparticle.
* **Critical coupling**: the value of a coupling above which a nonzero pair amplitude exists.
* **Critical scaling**: the factor by which both couplings of a set must be multiplied to reach the threshold of a
  channel; below one the channel is unstable.
* **Density-functional theory**: the description of an interacting many-body system by a functional of its density.
* **Derivative expansion**: the expansion of an effective action in powers of derivatives of the fields; its leading
  terms are the potential and the kinetic terms.
* **Dynamical Dirac mass**: a mass of the dark spinor generated by a condensate $\langle\bar\mho_i\mho_i\rangle$ of a
  particle and its own antiparticle.
* **Essential-singularity (Miransky) scaling**: the behaviour $\Sigma(0)\propto\exp(-\pi/\sqrt{4\lambda-1})$ of the ladder
  pair amplitude with the zeugon alone in the Feynman gauge, just above $\lambda=\tfrac14$, found by Miransky
  [R:LIT-MIRANSKY].
* **Exact-exchange approximation**: the evaluation of the energy functional of an interacting system on the propagator
  of a non-interacting reference system, without further correlation terms; here the CJT potential evaluated on free
  quasi-particles with a constant pair amplitude.
* **Feynman and Landau gauges**: the choices $\xi=1$ and $\xi=0$ of the gauge parameter in the zeugon propagator.
* **Fermion determinant**: the determinant of the inverse fermion propagator, which the integral over the fermion
  fields produces; its logarithm enters the effective potential.
* **Fierz rearrangement**: the identity that rewrites a product of two fermion bilinears as a sum of products of
  other bilinears, with the four fermion fields in another order; here it rewrites the product of the currents of
  the two species as a sum of products of pair operators.
* **$\gamma_5$ partner**: the pair channel obtained by multiplying every Dirac structure of a channel by $\gamma_5$.
* **Gap**: the least energy needed to create one fermionic excitation at rest in the paired vacuum. For a constant pair
  amplitude $\Delta$ it is $\sqrt{\Delta^2+m_\mho^2}$, equal to $\Delta$ when $m_\mho=0$; for the momentum-dependent CJT
  pair amplitude it is the pole mass of the quasi-particle, which is NOT COMPUTED.
* **Gap equation**: the condition that the effective potential be stationary; it determines the pair amplitude. In
  this name, and in gap condition, gap function and constant-gap method, the word gap refers to the pair amplitude.
* **Hartree and Fock terms**: the two ways of contracting one pair of fields of a four-fermion term in the
  mean-field approximation: the direct (Hartree) term contracts the two fields of one bilinear, the exchange (Fock) term
  one field of each bilinear.
* **Higgs mechanism**: a gauge boson becomes massive by absorbing the phase of a charged condensate.
* **Higgs phase**: the phase of a gauge theory with a charged condensate (in a fixed gauge) and a massive gauge boson;
  the paired phase of this document, which is called a superfluid by common usage.
* **Hole**: a particle missing from a filled vacuum; in a relativistic theory it is an antiparticle.
* **Hubbard-Stratonovich identity**: the rewriting of a four-fermion interaction with an auxiliary boson field, by a
  Gaussian integral.
* **Instanton**: a configuration of a gauge or gravitational field of finite action with a nonzero integral of the
  Pontryagin density; through an anomaly it can change the charge of a symmetry.
* **Kohn-Sham method**: the replacement of an interacting system by a reference system of free (quasi-)particles in an
  effective potential chosen to minimize the energy functional.
* **Ladder (rainbow) truncation**: the approximation in which the fermion self-energy is the one-loop diagram with the
  full fermion propagator and the bare interaction.
* **Linear stability**: a vacuum is linearly stable in a channel when the linearized gap equation of that channel has
  no solution, that is, when the leading eigenvalue of its linear operator is below one.
* **Mixed-species channel**: a pair channel of one $\mho_1$ and one $\mho_2$, or a particle-antiparticle channel
  $\bar\mho_1\Gamma\mho_2$.
* **Nambu Hamiltonian**: the one-particle Hamiltonian written in a basis that contains each field together with the
  charge conjugate of its partner, so that a pair amplitude is an off-diagonal entry.
* **Nambu-Goldstone boson**: the massless spin-zero mode that appears when a continuous global symmetry is broken
  spontaneously.
* **Normal and pairing components**: the components of the fermion propagator in the paired vacuum that do not, and
  that do, change the number of particles (a pairing component changes it by two).
* **Normal vacuum**: the vacuum without any condensate, $\Sigma=0$.
* **$O(4)$ spin**: the rank $J$ of the $O(4)$ tensor by which a pair amplitude transforms in Euclidean space.
* **Pagels-Stokar formula**: the expression of the decay constant of a composite Goldstone boson in terms of the gap
  function.
* **Pair amplitude**: the off-diagonal (particle-particle) entry $\Delta$ or $\Sigma(p)$ of the fermion self-energy.
* **Pair channel**: the set of pair states of given $O(4)$ spin $J$, parity and behaviour under $\gamma_5$.
* **Pair field**: a field of the effective description that represents a pair operator, with its charges and parity.
* **Pair of one species**: a pair $\mho_i\mho_i$ of two dark spinors of the same species.
* **Particle-antiparticle channel**: a channel of a condensate $\langle\bar\mho_i\Gamma\mho_j\rangle$ of a dark spinor
  and an antiparticle; for $i=j$ its Lorentz-scalar member is a Dirac mass.
* **Pauli principle**: the amplitude of a pair of identical fermions changes sign when the two fermions are exchanged;
  it allows a pair of one species only part of the Dirac structures.
* **Peccei-Quinn rotation**: the chiral phase rotation $\mho_i\to e^{+i\beta_{\rm PQ}\gamma^{\rm ch}}\mho_i$ of both species, which
  turns the scalar pair into the pseudoscalar one.
* **Pontryagin density**: the density $\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}$ of a gauge field, with
  $\tilde{\mathcal Z}^{\mu\nu}=\tfrac12\epsilon^{\mu\nu\rho\sigma}\mathcal Z_{\rho\sigma}$, or its analogue built from the
  curvature of space-time.
* **Proca equation**: the field equation $\partial_\mu\mathcal Z^{\mu\nu}+M^2\mathcal Z^\nu=0$ of a massive spin-one
  field.
* **Quasi-particle**: the elementary fermionic excitation of the paired vacuum, a mixture of a particle and a hole.
* **$R_\xi$ gauges and the would-be Goldstone boson**: the family of gauges with parameter $\xi$ for a massive gauge
  boson; in them the phase absorbed by the gauge boson remains as an unphysical scalar of mass squared $\xi M_\zeta^2$.
* **Self-energy**: the part of the inverse propagator produced by the interactions; its pairing (off-diagonal) part
  connects a field with the charge conjugate of another field.
* **Superfluid**: a phase with a pair condensate; here the vacuum with $\Delta\ne0$.
* **Two-particle-irreducible (2PI)**: a diagram that does not fall apart when two propagator lines are cut.
* **Unitary gauge**: the gauge in which the condensate is real.
* **Viable window**: the set of couplings at which every requirement of Section 8 holds.
* **Wave-function factor**: the factor that multiplies $\gamma^\mu k_\mu$ in the inverse fermion propagator; one for a
  free field.

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $\mho_1,\mho_2$; $\mho_i$ | the two species of dark spinor; $i$ (and $j$) $=1,2$ labels the species |
| $i$ | also the imaginary unit |
| $\bar\mho_i$ | Dirac conjugate, $\mho_i^\dagger\gamma^0$ |
| $\mho^c$, $\mho_i^c$ | charge-conjugate field (of species $i$), which carries the opposite charges |
| $\mho_L,\mho_R$; $\mho_{iL},\mho_{iR}$ | left- and right-handed parts (upper and lower two components) of a dark spinor; of species $i$ |
| ${}^{\mathsf T}$, ${}^\dagger$, ${}^*$ | transpose, Hermitian conjugate, complex conjugate |
| $\mathcal Z_\mu$, $\mathcal Z_{\mu\nu}$, $\tilde{\mathcal Z}^{\mu\nu}$ | zeugon field, its field strength, and the dual field strength $\tfrac12\epsilon^{\mu\nu\rho\sigma}\mathcal Z_{\rho\sigma}$ |
| $\epsilon^{\mu\nu\rho\sigma}$ | totally antisymmetric symbol |
| $\mu,\nu,\rho,\sigma$ | space-time indices: $0,\dots,3$ in Minkowski space, $1,\dots,4$ in Euclidean space |
| $\partial_\mu$, $D_\mu$ | partial derivative; covariant derivative $\partial_\mu+ig_\zeta q\,\mathcal Z_\mu$, $q$ the charge of the field it acts on |
| $\eta$ | Minkowski metric $\mathrm{diag}(1,-1,-1,-1)$ |
| $\hbar$ | reduced Planck constant, set to one |
| $\gamma^\mu$ | Dirac matrices of Minkowski space, chiral basis |
| $\gamma^{\rm ch}$ | chirality matrix $i\gamma^0\gamma^1\gamma^2\gamma^3=\mathrm{diag}(-1,-1,1,1)$ |
| $\gamma_\mu$, $\gamma_5$ | Euclidean Dirac matrices, $\gamma_4=\gamma^0$, $\gamma_j=i\gamma^j$; $\gamma_5$ is $\gamma^{\rm ch}$ in Euclidean formulas |
| $\sigma_2$ | second Pauli matrix |
| $\delta_{\mu\nu}$ | Kronecker symbol |
| $\Gamma$, $\sigma_{\mu\nu}$ | one of the sixteen Dirac matrices $1,\gamma_\mu,\sigma_{\mu\nu},\gamma_\mu\gamma_5,\gamma_5$; $\sigma_{\mu\nu}=\tfrac i2[\gamma_\mu,\gamma_\nu]$ |
| $\mathcal L$, $\mathcal L_{\rm kin}$ | Lagrangian density; its kinetic part |
| $X$; $\mathcal L^X$, $\mathcal L^X_{\rm kin}$ | a method, $X\in\{\mathrm{CJT},\mathrm{HS},\mathrm{KS}\}$; its effective Lagrangian and kinetic part |
| $g_\zeta$, $\alpha_\zeta$ | zeugon gauge coupling, $\alpha_\zeta=g_\zeta^2/(4\pi)$ |
| $\alpha_{\rm eff}$ | $\lvert q_1q_2\rvert\alpha_\zeta=2\alpha_\zeta$ |
| $q_1,q_2$; $q_i$; $q_\Delta$ | zeugon charges of the species, $2$ and $-1$; charge of species $i$; charge of the pair, $1$ |
| $\mathrm U(1)_\zeta$ | gauge group of the zeugon |
| $m_\mho$ | bare mass of the dark spinor |
| $m_1,m_2$ | dynamical Dirac masses of the two species (Section 7.2) |
| $G_{\rm 4f}$ | strength of the four-fermion contact interaction |
| $G_{11}$, $G_{22}$, $r_i$ | four-fermion couplings of one species, $G_{ii}J_i\!\cdot\!J_i$, which the model omits [A:AS-NOSAME]; their size relative to the term of the model, $r_i=-G_{ii}/G_{\rm 4f}$ (Section 7.5) |
| $c_i$, $f_i$; zeugon ratio | the constant kernel $2r_i\kappa$ of the Dirac-mass equation of $\mho_i$ from $G_{ii}$, and the factors $f_1=2$, $f_2=\tfrac12$ of the zeugon's mass kernels; the ratio $r_2/r_1=\tfrac14$ of a vector with the charges of the zeugon (Section 7.5) |
| $B_i$ | the operator of the channels of one species of $\mho_i$ in the normal vacuum, $\lambda A+r_1\kappa A_{\rm contact}$ ($i=1$) or $\tfrac\lambda4A+r_2\kappa A_{\rm contact}$ ($i=2$) (Section 7.5) |
| $\Lambda_{\rm UV}$ | momentum cutoff, the unit of all numbers |
| $\kappa$ | $G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$, dimensionless contact coupling (also written $\kappa_{\rm 4f}$, with the label of the four-fermion term) |
| $\kappa_c$ | critical value of $\kappa$ at given $\lambda$: on the CJT critical line (Section 3) or on the constant-gap line $\kappa_c=1-2\lambda$ (Section 4), Feynman gauge; in the Landau gauge $\lambda$ is replaced by $\tfrac34\lambda$ |
| $\alpha_c$ | critical value of $\alpha_{\rm eff}$ of the massless ladder: $\pi/4$ (Feynman gauge), $\pi/3$ (Landau gauge) |
| $\lambda$, $\lambda_g$ | $\alpha_{\rm eff}/\pi=2\alpha_\zeta/\pi$, dimensionless zeugon coupling (also written $\lambda_\zeta$); zeugon kernel strength, $\lambda$ (Feynman) or $\tfrac34\lambda$ (Landau) |
| $\xi$, $R_\xi$ | gauge parameter ($1$ Feynman, $0$ Landau); the family of covariant gauges with parameter $\xi$ |
| $k^0$, $k_4$ | time component of a Minkowski momentum; its Euclidean counterpart, $k^0=ik_4$ |
| $p$, $k$ | external and loop Euclidean momenta (four-vectors), and their lengths |
| $\hat p$ | unit vector $p/\lvert p\rvert$ |
| $\ell$, $\hat\ell$ | momentum transfer $p-k$ and its unit vector |
| $D_{\mu\nu}$ | Euclidean zeugon propagator |
| $\int_k$ | Euclidean momentum integral $\int d^4k/(2\pi)^4$ |
| $M$ | a mass, the argument of the loop integrals |
| $\mathcal I$, $\mathcal I_2$, $\tilde I$, $\tilde I_2$ | loop integrals; $\tilde I=16\pi^2\mathcal I$, $\tilde I_2=16\pi^2\mathcal I_2$; $\tilde I\,'$ is the derivative with respect to $M^2$ |
| $\mathrm{Loop}$ | $4\int_k\ln(1+M^2/k^2)$ |
| $\bar D$, $\omega_{pk}$ | angle-averaged zeugon propagator; $\omega_{pk}=p^2+k^2+M_\zeta^2$ |
| $\vartheta$ | angle between $p$ and $k$ |
| $t$ | $\ln k^2$, the variable of the momentum grid |
| $\Sigma(p)$ | CJT pair amplitude (the pairing part of the self-energy, the gap function) |
| $s(k)$ | $\Sigma/(k^2+\Sigma^2)$ |
| $\mathcal K$ | ladder kernel of the gap equation |
| $S_0$, $S$ | free fermion propagator and propagator with the pair amplitude |
| $\mathrm{Tr}$ | trace over momenta and over all components of the paired fields |
| $x$ | space-time point |
| $y$ | a positive number in an inequality (Section 3) |
| $G$, $G_c$ | coupling of the Hubbard-Stratonovich identity; critical contact coupling $1/(4\mathcal I(0))$ |
| $\Phi$, $\mathcal C$ | pair operator and the matrix that makes it a Lorentz scalar |
| $\mathcal D\Delta\,\mathcal D\Delta^*$, $\mathcal N$ | integration measure of the auxiliary field; a constant factor |
| $\Delta$, $\Delta(x)$ | the pair field: the auxiliary field of the Hubbard-Stratonovich identity (Section 4), which is also the field of the effective description (Section 6); in the vacua of HS and KS it is constant, and its value there, the pair amplitude of these methods, is written $\Delta$ without an argument |
| $\Delta_s$ | constant pairing potential of the KS reference system |
| $\Delta_{LL},\Delta_{RR}$, $v$ | left- and right-handed Lorentz-scalar pair fields and their common modulus |
| $\Delta_S,\Delta_P$ | scalar ($0^+$) and pseudoscalar ($0^-$) pair combinations |
| $0^+$, $0^-$ | spin zero with even and with odd parity |
| $\beta_{\rm PQ}$ | angle of the Peccei-Quinn rotation |
| $\beta$ | parameter of the axial rotation of species 1 alone (Section 7.1) |
| $K$, $K_*$ | projected coupling of the constant-gap methods; the value $2.326$ of $K$ above which the second stationary point of KS is a minimum (Section 5) |
| $\langle\!\langle\bar D\rangle\!\rangle$, $w(k)$, $W(u)$ | weighted average of $\bar D$; its weight $k^2/(k^2+\Delta^2)$; the integral $\int_0^udk^2\,w(k)$, with $u$ a squared momentum (Section 4) |
| $V_{\rm CJT}$, $V_{\rm HS}$, $V_{\rm KS}$ | the three effective potentials |
| $V^X$, $V^X_{\rm ax}$ | potential of the pair modulus and axion potential of method $X$ (also written $V^{\rm HS}$, $V^{\rm KS}$) |
| $V''$ | second derivative of a potential with respect to the pair modulus |
| $V_{\rm min}$ | value of the effective potential in the ground state (the condensation energy density, within the truncation of Section 3) |
| $V_{\rm ax}$, $M_\pm$ | axion potential and the masses of the two pair sectors in it |
| $M_\zeta$ | zeugon mass |
| $F$, $F_X$, $f_{\rm ax}$ | decay constant of the pair phase (Pagels-Stokar); that of method $X$ ($F_{\rm CJT}$, $F_{\rm HS}$); axion decay constant, equal to $F$ |
| $Z_\Delta$, $Z_\Delta^X$ | kinetic coefficient of the pair field; that of method $X$ |
| $\rho,\phi$, $\rho_0$ | modulus and phase of $\Delta$; modulus in the ground state |
| $\theta_{\rm ax}$ | axion phase, $\theta_-$ |
| $\theta$ | shifted variable $\pi/2-\theta_{\rm ax}$, through which $V_{\rm ax}$ depends on the axion phase |
| $\theta_L,\theta_R$; $\theta_\pm$ | phases of $\Delta_{LL},\Delta_{RR}$; $\tfrac12(\theta_L\pm\theta_R)$ |
| $\varphi_{\rm mix}$ | mixing angle of scalar and pseudoscalar pairing (Section 6.2) |
| $m_{\rm ax}$, $m_\sigma$ | axion mass, amplitude-mode mass |
| $J_\Sigma$ | $\int_k\Sigma^2/(k^2+\Sigma^2)^2$ |
| $O(4)$ | rotation group of Euclidean four-vectors |
| $J$, $c$ | $O(4)$ spin of a pair channel, the only meaning of $J$; label of a channel |
| $\chi(p)$ | $4\times4$ matrix amplitude of a pair |
| $\mathcal A_c$, $\mathcal A^{\rm contact}_c$ | linearized zeugon operator and contact operator of channel $c$ |
| $\varepsilon_c$, $\lambda_c$, $r_c$ | leading eigenvalue of $\mathcal A_c$, critical zeugon coupling $1/\varepsilon_c$, critical scaling of both couplings |
| $\varepsilon_m$ | largest eigenvalue of the linearized mass operator; $\varepsilon_m>1$ means instability (Section 7.2) |
| $\varepsilon_{\rm all}$ | largest eigenvalue of the linear operator of the pair and both mass equations together (Section 7.4) |
| $E_\pm$ | Nambu quasi-particle masses with two Dirac masses |
| $\tau_m$, $\delta_m$ | $m_1^2+m_2^2$ and $m_1^2-m_2^2$ |
| $A_1(k)$, $A_2(k)$ | wave-function factors of species 1 and 2 in the paired fields (Section 7.3); set A is a label, not this letter |
| $\lambda_1$, $\lambda_2$ | strengths $2\lambda$ and $\lambda/2$ with which the normal part of the exchange acts on species 1 and on $\mho_2^c$ |
| $\mathcal Y(k)$ | $k^2A_1A_2+\Sigma^2$ |
| $\mathcal T(p,k)$ | angle-averaged kernel of the normal part of the exchange |
| $\langle\cdot\rangle$ | average over the angle between $p$ and $k$ with the weight $(2/\pi)\sin^2\vartheta$ |
| $V_N$ | value of the functional in the normal vacuum |
| $V_{\rm ex}$, $V_{\rm N2}$, $V_{\rm HF}$ | paired minus normal vacuum at the same zeugon; the change of the normal vacuum beyond first order when its zeugon becomes massive; the first-order term of that change |
| $V_\zeta$, $n$ | one-loop energy of the zeugon of mass $M_\zeta$; number of its massive components, $4$ (Feynman) or $3$ (Landau) |
| $\mathcal P$, $\mathcal W$, $\Omega_k$ | fermion determinant per momentum, $2\ln\mathcal P$, and $k^2+\Delta^2$ |
