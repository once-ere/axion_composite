---
title: "The dark spinor coupled to gravity"
subtitle: "Stage 5B of PROJECT axion_composite (task item 7, parts v and vi): the covariant derivative with Lord's connection and the gauge fields of XXX, the field equation in a curved space-time, Einstein-Cartan torsion, the flat FLRW universe, gravitational production and a static star"
date: "2026-12-09"
---

# 1. What this document does

[Def] Stage 5 (the document "Lord's gauge theory of gravitation, read and understood") showed that Lord's local group of
changes of representation of the Dirac matrices is the $\mathrm{SL}(2,\mathbb C)$ of this project. This document uses
that result. It couples the dark spinor $\mho_i$ ($i=1,2$, the two species of Stage 2) to gravity, writes down the
equations that follow, and solves them in two examples: the spatially flat Friedmann-Lemaitre-Robertson-Walker (FLRW)
universe and a static star. It then answers the questions of part (vi) of item 7: what the coupling predicts, what
torsion does, whether gravity can help the pairing, and what is classical and what is quantum.

**How the claims are checked.** [Def] Every physical statement carries a tag. A tag C names an entry of the ledger
`ledger/claims.csv` that a program has verified, and a tag A names an assumption. [Def] marks a definition or a step of
reasoning. The algebraic identities of Sections 2 and 3 are checked twice:
- by `code/python/coupling_check.py`, in floating point at random points;
- by `code/wolfram/coupling_check.wl`, in exact arithmetic.

The equations of Sections 4 to 6 are solved by the Rust program `code/rust/coupling` with the BDF methods of SUNDIALS
(IDA and CVODE; the Runge-Kutta method of order 4 is never used). They are checked independently by
`code/wolfram/coupling_dae.wl`, which solves the production problem exactly and the star with its own integrator. The
figures are drawn by `code/wolfram/coupling_figures.wl`.

**Units and conventions.** [Def] $\hbar=c=k_B=1$. The metric signature is $(+,-,-,-)$, and the curvature follows Landau
and Lifshitz. $\kappa=8\pi G=1/\bar M_{\rm Pl}^2$, with the reduced Planck mass $\bar M_{\rm Pl}=2.435\times10^{18}$ GeV
[R:CI-PDG]. In the star, $G=1$ and the Planck mass $M_{\rm Pl}=G^{-1/2}$ is the unit. The chirality matrix is
$\gamma^{\rm ch}$, and $\gamma^{ab}=\tfrac12[\gamma^a,\gamma^b]$. Latin indices $a,b,\dots$ are frame indices and Greek
indices $\mu,\nu,\dots$ are coordinate indices. The tetrad $E^a{}_\mu$ gives the metric
$g_{\mu\nu}=\eta_{ab}E^a{}_\mu E^b{}_\nu$.

# 2. The coupling (item 7, part v)

## 2.1 The covariant derivative

[Def] The symmetry group of the dark sector is $\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes\mathrm{XXX}$
with $\mathrm{XXX}=\mathrm{cg}\times\mathrm T_4$ (model document, Section 4). Here cg is the torus of the four chiral
phases (the gauged $\mathrm U(1)_\zeta$ and the global D3, PQ, A3), and $\mathrm T_4$ is the group of translations.
- Making $\mathrm{SL}(2,\mathbb C)$ local gives Lord's spinor connection.
- Making the translations local gives the tetrad, which is gravity.
- Of the phases in cg, only $\mathrm U(1)_\zeta$ is gauged; its gauge field is the zeugon $\mathcal Z_\mu$.

Lord writes his derivative with a connection $\omega_{abc}$ and a coupling $g$. In the symbols of this project it is the
spin connection $w_{abc}=-g\,\omega_{abc}$ [C:GC-DERIV]. The full covariant derivative of the dark spinor is therefore
$$D_\mu\mho_i=\Big(\partial_\mu+\tfrac14\,w_{\mu ab}\gamma^{ab}+ig_\zeta q_i\mathcal Z_\mu\Big)\mho_i,\qquad q_1=2,\ q_2=-1 .$$
[C:GC-DERIV] The generators $\gamma^{ab}$ commute with $\gamma^{\rm ch}$, so the chiral phases of cg commute with
$\mathrm{SL}(2,\mathbb C)$, as the product structure requires [C:GC-DERIV].

## 2.2 Covariance

[Def] Under a local change of frame $\mho\to S(x)\mho$, with $S(x)\in\mathrm{SL}(2,\mathbb C)$, the connection changes as
$w\to SwS^{-1}-(\partial S)S^{-1}$. Under a local phase of cg it changes as $\mathcal Z\to\mathcal Z+\partial\alpha/g_\zeta$.
Then $D'(U\mho)=U\,D\mho$, so the Lagrangian $\bar\mho\gamma^\mu D_\mu\mho$ with $\gamma^\mu=E_a{}^\mu\gamma^a$ is
invariant under local Lorentz transformations and under changes of coordinates [C:GC-COV]. The sign of the
inhomogeneous term matters: with $+(\partial S)S^{-1}$ the check fails [C:GC-COV]. On flat M31, a connection that is a
pure gauge, $\Omega_\mu=-(\partial_\mu S)S^{-1}$, has zero curvature [C:GC-COV]. So Lord's connection carries gravity
through its curvature [C:GC-COV].

## 2.3 The field equation and its square

[Def] The field equation of the dark spinor in a curved space-time is
$$\big(i\gamma^\mu D_\mu-m_\mho\big)\mho_i=\text{(terms from }V_{\rm ds}\text{ of Stage 2)} .$$
[Def] For the Levi-Civita connection the vector current $\bar\mho\gamma^\mu\mho$ is conserved,
$\nabla_\mu J^\mu=0$ [C:GC-CURRENT]. The square of the Dirac operator is
$$(i\gamma^\mu D_\mu)^2=-g^{\mu\nu}D_\mu D_\nu+\tfrac R4-\tfrac{ig_\zeta q}{2}\gamma^{\mu\nu}\mathcal Z_{\mu\nu},$$
[C:GC-SQUARE] with $R$ the scalar curvature in the convention of Landau and Lifshitz. The other three sign choices of the
last two terms fail the check [C:GC-SQUARE]. The term $R/4$ is the gravitational analogue of the Pauli term
$\gamma^{\mu\nu}\mathcal Z_{\mu\nu}$, and it is what makes a massive spinor feel the expansion of the universe.

## 2.4 The energy-momentum tensor and Einstein's equations

[Def] The source of gravity is the symmetric energy-momentum tensor
$$T_{\mu\nu}=\tfrac i4\big[\bar\mho\gamma_\mu\nabla_\nu\mho+\bar\mho\gamma_\nu\nabla_\mu\mho-(\nabla_\mu\bar\mho)\gamma_\nu\mho-(\nabla_\nu\bar\mho)\gamma_\mu\mho\big]-g_{\mu\nu}\mathcal L .$$
[C:GC-TMUNU] It is conserved, its trace is $m\bar\mho\mho$, and for a plane wave it equals
$(\mho^\dagger\mho)k_\mu k_\nu/E$ [C:GC-TMUNU]. The condensate enters through the pair field: for a complex scalar with
$\mathcal L=Z\,g^{\mu\nu}\partial_\mu\Delta^*\partial_\nu\Delta-V$, the Hilbert variation gives
$Z(\partial_\mu\Delta^*\partial_\nu\Delta+\partial_\nu\Delta^*\partial_\mu\Delta)-g_{\mu\nu}\mathcal L$ [C:GC-TMUNU]. Einstein's
equations $G^\mu{}_\nu=\kappa T^\mu{}_\nu$ take these sums as their source.

In the flat FLRW universe $ds^2=dt^2-a^2d\mathbf x^2$ they read
$$3H^2=\kappa\rho,\qquad 2\ddot a/a+H^2=-\kappa p,\qquad H=\dot a/a .$$
[C:GC-EINSTEIN] The sign of the coupling is fixed independently from the minisuperspace action [C:GC-EINSTEIN].

For a static star $ds^2=e^{2\Phi}dt^2-dr^2/(1-2m/r)-r^2d\Omega^2$ they give the equations of Tolman, Oppenheimer and
Volkoff (TOV), with $G=1$:
$$m'=4\pi r^2\rho,\qquad \Phi'=\frac{m+4\pi r^3p}{r(r-2m)},\qquad p'=-(\rho+p)\Phi' .$$
[C:GC-EINSTEIN] In the FLRW universe the Dirac operator is
$i\gamma^\mu\nabla_\mu=i\gamma^0(\partial_t+\tfrac32H)+(i/a)\gamma^j\partial_j$. With $\mho=a^{-3/2}\chi$ in conformal time,
the massless equation for $\chi$ is the flat one [C:GC-FLRWDIRAC]. A massless dark spinor therefore does not notice the
expansion: only its mass couples it to the curvature of the FLRW universe [C:GC-FLRWDIRAC].

# 3. Torsion (Einstein-Cartan theory)

**Why torsion appears.** [Def] Lord's connection is an independent field. If it is not required to be the Levi-Civita
connection, it differs from it by a contortion $K_{cab}$, and the space-time has torsion; this is Einstein-Cartan
theory. The contortion has 24 components.
- Only its totally antisymmetric part couples to the dark spinors [C:GC-HD].
- The action is quadratic in the contortion, and the quadratic form is non-degenerate [C:GC-HD]. So the contortion can be
  eliminated exactly; it does not propagate.
- What remains is a contact interaction of the axial currents,
$$\mathcal L_{\rm HD}=+\tfrac{3\kappa}{16}\,J_5\!\cdot\!J_5,\qquad J_5^a=\sum_j\bar\mho_j\gamma^a\gamma^{\rm ch}\mho_j .$$
[C:GC-HD]

**Its sign and its channel.** [Def] In the channels of two particles, the axial-axial product has the spin-zero Fierz
coefficient one. This is the same coefficient, with the same sign, as the vector-vector contact term $G_{\rm 4f}$ of
Stage 2, which drives the pairing [C:GC-FIERZ]. Torsion therefore attracts in the spin-zero pair channel of the
superfluid.

**Its mean value.** [Def] In a spin-unpolarized medium the Hartree-Fock mean value of $J_5\!\cdot\!J_5$ is
$\tfrac12J_V\!\cdot\!J_V+n_s^2$ per Dirac field, with $J_V$ the vector current and $n_s$ the scalar density [C:GC-HF].
So the torsion energy density of a gas is $u=-\tfrac{3\kappa}{16}\big(\tfrac12 n^2+n_s^2\big)$ for one species with net
density $n$, and $u=-\tfrac{3\kappa}{8}n_s^2$ for two species with no net charge [C:GC-HF].

# 4. The flat FLRW universe

**The system.** [Def] The two sectors have their own temperatures, $T$ for the Standard Model and $T_d$ for the dark
sector. Each conserves its own entropy, $g_sT^3a^3$ and $g_{ds}T_d^3a^3$. The Friedmann equation is algebraic. With
$N=\ln a$ as the variable and $H_M=M^2/\bar M_{\rm Pl}$, the program solves the differential-algebraic system
$$\big(3+\gamma_{\rm SM}\big)\tfrac{d\ln T}{dN}=-3,\qquad \big(3+\gamma_d\big)\tfrac{d\ln T_d}{dN}=-3,\qquad H^2=\tfrac{\kappa}{3}\rho,\qquad \tfrac{dt}{dN}=\tfrac1H$$
[C:GC-FLRW] with IDA. Here $\gamma=d\ln g_s/d\ln T$ for each sector, and
$\rho=(\pi^2/30)(gT^4+g_dT_d^4)$. The dark sector is the condensed superfluid of Stage 4: eight fermionic degrees of
freedom of mass $M$, the zeugon, the amplitude mode and the axion.

**The benchmark.** The benchmark is that of Stage 4: $M=3.2269\times10^4$ GeV at $\xi_h=0.5$ [C:GC-FLRW]. The
integration runs from $x=M/T_d=3$ until the Standard Model has cooled to $59.5$ GeV [C:GC-FLRW].

**Two lessons from the checks.**
1. The second Friedmann equation $d\ln H/dN=-\tfrac32(\rho+p)/\rho$ is not imposed by the system. It holds to
   $4.3\times10^{-7}$, and both comoving entropies are conserved to $2.8\times10^{-8}$ [C:GC-FLRW].
2. A first run failed that test by $1.2\times10^{-2}$ near $60$ GeV [C:GC-FLRW]. It used the smoothed plateau steps of the
   Standard Model degrees of freedom of Stage 4. Those steps move $g$ and $g_s$ together, which violates the
   thermodynamic identity $\rho+p=Ts$. The program now treats the top quark, W, Z and Higgs as ideal gases below the
   plateau, which satisfy it exactly. The provenance records the failed run.

**Result.** At the freeze-out of Stage 4, $x=30.292$, the dark sector is slightly hotter than the Standard Model:
$T_d/T=1.03949$, against $1.0396$ in Stage 4 with the smoothed steps (Figure 1a) [C:GC-FLRW].

**Torsion in this universe.** The torsion energy $u=-\tfrac38\kappa n_s^2$ is at most $1.008\times10^{-34}$ of the
total energy density, and it changes $H$ by at most $5.0\times10^{-35}$ (Figure 1b) [C:GC-TORFLRW]. It can never be
larger than its high-temperature form $M^2T_d^4/(96\bar M_{\rm Pl}^2)$, because the scalar density per degree of
freedom is at most $M/(24T_d)$ in units of $T_d^3$ [C:GC-TORFLRW]. A symmetric gas of dark spinors therefore has no
torsion bounce in the epochs that matter here [C:GC-TORFLRW].

![The flat FLRW universe at the benchmark of Stage 4: (a) dark temperature over Standard Model temperature against x = M/T_d, with the freeze-out of Stage 4; (b) log10 of the torsion energy over the total energy density.](../figures/coupling/fig_gc_flrw.pdf)

# 5. Gravitational production

**The question.** [Def] A massless dark spinor is conformal (Section 2.4), so the expansion does not create it. A massive
one is created, because its mass breaks conformal invariance. We compute how many dark spinors the expanding universe
makes on its own, without any interaction.

**Assumptions.** [A:AS-GRAVPROD]
- The universe is radiation dominated, $a=a_1\eta$, from $\eta=0$, and each mode starts in the conformal vacuum.
- The dark spinor has its vacuum mass $M$ while $H\sim M$.
- The dark sector is not thermally populated. If it were, the freeze-out of Stage 4 would set the relic.

**The equations.** [Def] With $\tau=\eta\sqrt{a_1M}$ and $\kappa_k=k/\sqrt{a_1M}$, the two components of a mode obey
$iu_A'=\tau u_A+\kappa_ku_B$ and $iu_B'=\kappa_ku_A-\tau u_B$. In Bogoliubov form these are
$$\alpha'=c\,\beta\,e^{2i\Theta},\qquad \beta'=-c\,\alpha\,e^{-2i\Theta},\qquad c=\frac{\kappa_k}{2(\kappa_k^2+\tau^2)},$$
[C:GC-PROD] with the phase $\Theta=\tfrac12\big[\tau\omega+\kappa_k^2\,{\rm arsinh}(\tau/\kappa_k)\big]$ and
$\omega=\sqrt{\kappa_k^2+\tau^2}$. The occupation of a mode is $|\beta_k|^2$.

**How it was solved.**
- CVODE solves both forms. They agree to $1.5\times10^{-8}$, and $|\alpha|^2+|\beta|^2=1$ holds to $4.8\times10^{-11}$
  [C:GC-PROD].
- The Wolfram program solves the same equations exactly with parabolic cylinder functions and agrees with CVODE to
  $2.6\times10^{-11}$ [C:GC-PROD].
- At a finite time $|\beta|^2$ still oscillates by a few per cent. The late-time value therefore uses the first-order
  adiabatic correction $\beta_\infty\approx\beta+ic\,\alpha\,e^{-2i\Theta}/(2\omega)$ [C:GC-PROD].

**The spectrum.** $|\beta_k|^2$ tends to $\tfrac12-\sqrt{\pi/8}\,\kappa_k$ for small $\kappa_k$ and to $1/(16\kappa_k^4)$
for large $\kappa_k$ (Figure 2) [C:GC-PROD]. The large-$\kappa_k$ tail comes from the sudden start of the mass term at
$\eta=0$. The number of particles is set by
$C_1=\int_0^\infty\kappa^2|\beta|^2d\kappa=0.1137786$ (CVODE) and $0.1137788$ (exact) [C:GC-PROD].

**The relic.** [Def] The density per degree of freedom is $n=C_1(MH)^{3/2}/(2\pi^2)$. Divided by the entropy density it
gives the yield $Y=g_fC_1\,\tfrac{45}{4\pi^4g_s}\big(\tfrac{\pi^2g}{90}\big)^{3/4}(M/\bar M_{\rm Pl})^{3/2}$, with $g_f=8$.
- At the benchmark mass $M=3.2269\times10^4$ GeV, gravitational production gives
  $\Omega h^2=8.418\times10^{-11}$ [C:GC-RELICGRAV]. This is about $7\times10^{-10}$ of the observed dark matter [C:GC-RELICGRAV].
- For gravitational production alone to give all the dark matter, $\Omega h^2=0.120$, the quasi-particle mass would
  have to be $M=1.4804\times10^8$ GeV (Figure 3) [C:GC-RELICGRAV]. The universe would then have to be radiation
  dominated and at least as hot as $1.026\times10^{13}$ GeV when $H=M$, with a dark sector that was never heated
  [C:GC-RELICGRAV].

![Occupation of the modes made by gravitational production in the radiation era, against kappa = k/sqrt(a1 M), with the small- and large-kappa limits.](../figures/coupling/fig_gc_beta.pdf)

![Omega h^2 of gravitational production alone against the quasi-particle mass, with the observed value of Omega h^2 and the benchmark of Stage 4.](../figures/coupling/fig_gc_relic.pdf)

# 6. A static star

**The model.** [Def] The static example is a star of one species of dark spinor, a free degenerate Fermi gas with $g=2$
at zero temperature. The program integrates the TOV equations of Section 2.4 from the centre outwards with CVODE, using
the Fermi momentum $x$ (in units of $M$) as the variable. Masses are in units of $M_{\rm Pl}^3/M^2$ and lengths in units
of $M_{\rm Pl}/M^2$. Pairing changes the equation of state only near the Fermi surface, and this is neglected here
[Def].

**The checks.**
- In the non-relativistic limit the stars approach the Lane-Emden polytrope of index $3/2$. The deviation falls as
  $x_c^2$: the ratio of the deviations at $x_c=0.01$ and $0.005$ is $3.999$ [C:GC-STAR].
- The redshift of the surface equals $\tfrac12\ln(1+x_c^2)$, which holds exactly because $\rho+p=n\mu$ at zero
  temperature [C:GC-STAR].

**The largest mass.** The largest mass is $0.384264\,M_{\rm Pl}^3/M^2$, at central Fermi momentum $0.8339\,M$; Rust and
Wolfram give the same value (Figure 4a) [C:GC-STAR]. At the benchmark mass this unit is $3.12\times10^{24}$ g and the
length unit is $2.3\times10^{-4}$ cm [C:GC-STARTOR]. So a dark-spinor star could be at most about $10^{-9}$ of the mass
of the Sun [C:GC-STARTOR].

**Torsion in the star.** The torsion term adds the energy $u=-\tfrac{3\epsilon}{16}(\tfrac12n^2+n_s^2)$ with
$\epsilon=(M/\bar M_{\rm Pl})^2$, and the pressure $n\,du/dn-u$ [C:GC-STARTOR]. It lowers the largest mass:
$d\ln M_{\rm max}/d\epsilon=-0.0241$ (Figure 4b) [C:GC-STARTOR]. At the benchmark $\epsilon=1.756\times10^{-28}$, so the
change is $-4.2\times10^{-30}$ of the mass [C:GC-STARTOR].

![(a) Mass against radius of stars of the free degenerate gas of one dark spinor species; (b) relative change of the mass per unit epsilon caused by the torsion term.](../figures/coupling/fig_gc_star.pdf)

# 7. Analysis and discussion (item 7, part vi)

**What the coupling predicts.**
- The dark spinor falls like any other matter. Its energy-momentum tensor is the source of Einstein's equations, and the
  superfluid interacts only through gravity and the zeugon [C:GC-TMUNU].
- In the FLRW universe the two sectors expand together with their own temperatures. The computed ratio $T_d/T$
  reproduces the value used in the relic calculation of Stage 4 [C:GC-FLRW].
- The expansion itself makes dark spinors because they are massive. At the benchmark this adds a negligible
  $\Omega h^2=8.4\times10^{-11}$ [C:GC-RELICGRAV].
- A cold, degenerate dark-spinor gas could form stars of at most $0.384\,M_{\rm Pl}^3/M^2$ [C:GC-STAR].

**The role of torsion.** Torsion is not a new field here. It is eliminated exactly and leaves the attractive four-fermion
term $+\tfrac{3\kappa}{16}J_5\!\cdot\!J_5$ in the spin-zero channel [C:GC-HD] [C:GC-FIERZ]. Its strength is set by
$1/\bar M_{\rm Pl}^2$, so it changes the expansion rate by at most $5\times10^{-35}$ [C:GC-TORFLRW] and the largest star
by $4\times10^{-30}$ [C:GC-STARTOR].

**Can gravity help the pairing?** In the spin-zero pair channel, torsion adds a fraction
$0.01055\,(\Lambda_{\rm UV}/\bar M_{\rm Pl})^2$ of the contact coupling of set A [C:GC-STRENGTH]. That is
$4.669\times10^{-29}$ at the benchmark cutoff and at most $6.7\times10^{-4}$ in the axion scenarios [C:GC-STRENGTH].
Gravity alone would reach the critical coupling only for $\Lambda_{\rm UV}\ge10.26\,\bar M_{\rm Pl}$, above the Planck
scale [C:GC-STRENGTH]. So gravity cannot be the cause of the pairing in this model; the zeugon is [C:GC-STRENGTH].

**What is classical and what is quantum.**
- Classical: the metric and the tetrad. Einstein's equations are solved with expectation values as the source.
- Quantum: the dark spinor and its condensate.
- Mixed: the torsion term is classical in origin, because it comes from eliminating a classical contortion field, but
  its effect is quantum, because it enters through the Hartree-Fock mean value of a four-fermion operator [C:GC-HF].
- Mixed: gravitational production is the quantum response of the spinor field to a classical expanding background
  [C:GC-PROD].
- Not computed: the quantization of the metric itself.

# 8. Computed, assumed, not computed

| statement | status | tag |
|:--|:--|:--|
| covariant derivative, covariance, current, square of the Dirac operator | computed (Python, Wolfram) | C:GC-DERIV, C:GC-COV, C:GC-CURRENT, C:GC-SQUARE |
| energy-momentum tensor, Einstein's equations in FLRW and for a star | computed (Python, Wolfram) | C:GC-TMUNU, C:GC-EINSTEIN, C:GC-FLRWDIRAC |
| torsion term, its Fierz form and mean value, its strength | computed (Python, Wolfram) | C:GC-HD, C:GC-FIERZ, C:GC-HF, C:GC-STRENGTH |
| FLRW universe with two temperatures | computed (Rust) | C:GC-FLRW |
| torsion energy in FLRW | computed (Rust, Wolfram) | C:GC-TORFLRW |
| gravitational production and its relic | computed (Rust, Wolfram); assumptions | C:GC-PROD, C:GC-RELICGRAV, A:AS-GRAVPROD |
| static star, torsion in the star | computed (Rust, Wolfram) | C:GC-STAR, C:GC-STARTOR |
| pairing in the equation of state of the star; quantized metric | not computed | [Def] |

# Appendix A. Symbols

| symbol | meaning |
|:--|:--|
| $w_{\mu ab}$ | spin connection; Lord's $\omega_{abc}$ with $w=-g\,\omega$ |
| $K_{cab}$ | contortion |
| $J_5^a$ | axial current of the dark spinors |
| $\mathcal L_{\rm HD}$ | four-fermion term left by torsion |
| $\kappa$ | $8\pi G=1/\bar M_{\rm Pl}^2$ |
| $N$, $H_M$ | $\ln a$; $M^2/\bar M_{\rm Pl}$ |
| $\tau$, $\kappa_k$, $\alpha$, $\beta$, $\Theta$ | production variables and Bogoliubov coefficients |
| $C_1$ | $\int\kappa^2\lvert\beta\rvert^2d\kappa$ |
| $x$, $x_c$, $\epsilon$ | Fermi momentum over $M$; its central value; $(M/\bar M_{\rm Pl})^2$ |
