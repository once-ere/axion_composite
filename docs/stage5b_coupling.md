---
title: "The dark spinor coupled to gravity"
subtitle: "Stage 5B of PROJECT axion_composite (task item 7, parts v and vi): the covariant derivative with Lord's connection and the gauge fields of XXX, the field equation in a curved space-time, Einstein-Cartan torsion, the flat FLRW universe, gravitational production and a static star; revision 2 for the one-field model"
date: "2026-12-09"
---

# 0. Revision 2: one dark spinor field (read this first)

**What changed.** [Def] Revision 1 coupled to gravity the two species $\mho_1$, $\mho_2$ of a model that the author
withdrew on 2026-12-09. The model now has one dark spinor field $\mho$ with the contact term $G_VJ\!\cdot\!J$, and its
Cooper pairs $D_{\rm L}$, $D_{\rm R}$ condense (Stage 2, revision 9; Stage 3, revision 11) [C:OF-SF].

**What stays valid.** [Def] Sections 2, 4, 5 and 6 treat each species separately: the covariant derivative, the field
equation, the energy-momentum tensor, the FLRW universe, the gravitational production and the star of one species. They
hold for the one field by keeping only $i=1$. The elimination of the contortion in Section 3 holds with
$J_5^a=\bar\mho\gamma^a\gamma^{\rm ch}\mho$, a single term [C:GC-HD].

**Torsion in the pair channels of the one field.** [C:OF-J5] The exact Fierz form of the axial-axial product of one field
is
$$J_5\!\cdot\!J_5=2D_{\rm L}^\dagger D_{\rm L}+2D_{\rm R}^\dagger D_{\rm R}+4\,\Phi^\dagger\Phi ,$$
[C:OF-J5] up to terms with two fields, with $\Phi=\mho_{\rm R}^\dagger\mho_{\rm L}$. With $8\pi G=\bar M_{\rm Pl}^{-2}$ the torsion term
$+\tfrac{3}{16\bar M_{\rm Pl}^2}J_5\!\cdot\!J_5$ [C:GC-HD] therefore attracts each Cooper channel with strength
$\tfrac{3}{8\bar M_{\rm Pl}^2}$ and the channel $\Phi$ with $\tfrac{3}{4\bar M_{\rm Pl}^2}$ [Def]. The contact term attracts the Cooper
channels with $G_D=2G_V$ and repels $\Phi$ with $4G_V=2G_D$ [C:OF-J5]. In units of $G_D=4\pi^2\kappa/\Lambda_{\rm UV}^2$,
torsion adds to each Cooper coupling the fraction
$$r_{\rm tor}=\frac{3}{32\pi^2\kappa}\Big(\frac{\Lambda_{\rm UV}}{\bar M_{\rm Pl}}\Big)^2 ,$$
[Def] which at set C, $\kappa=1.3$, is $0.00731\,(\Lambda_{\rm UV}/\bar M_{\rm Pl})^2$ [C:OF-TORS], and it reduces the repulsion of $\Phi$ by
the same fraction [Def]. At the cutoffs that the axion dark matter requires, from $1.05\times10^{13}$ to $1.95\times10^{18}$ GeV
[C:OF-DMDE], this fraction runs from $1.4\times10^{-13}$ to $0.0047$ [Def]. So the vacuum of Stage 3 is unchanged: torsion
strengthens the Cooper pairing very slightly, and $\Phi$ stays repelled unless $\Lambda_{\rm UV}$ exceeds $11.7\,\bar M_{\rm Pl}$ [C:OF-TORS].
Gravity alone, without the contact term, would bind a Cooper pair only for $\Lambda_{\rm UV}\ge10.26\,\bar M_{\rm Pl}$, the same
bound as in revision 1, above the Planck scale [C:GC-STRENGTH] [Def].

**What is replaced.** [Def] Statements of revision 1 that name two species, the pair $\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2$,
set A, or the torus of the chiral phases of two species are replaced by those above and by Stage 3, revision 11: the
internal symmetry of the one field is $\mathrm U(1)_{\rm L}\times\mathrm U(1)_{\rm R}$, of which the zeugon gauges one
combination, and its Cooper vacuum keeps $\mathbb Z_2\times\mathbb Z_2$ [C:OF-COOPER]. The fraction $0.01055$ of Section 7 is the
value for set A of the withdrawn model [C:GC-STRENGTH]. The anomalous mean value of $J_5\!\cdot\!J_5$ in the Cooper phase is
NOT COMPUTED.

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
$w\to SwS^{-1}-(\partial S)S^{-1}$. Under a local phase of the gauged $\mathrm U(1)_\zeta$ (the only factor of cg that is made local) the zeugon changes as $\mathcal Z\to\mathcal Z+\partial\alpha/g_\zeta$.
Then $D'(U\mho)=U\,D\mho$, so the Lagrangian $\bar\mho\gamma^\mu D_\mu\mho$ with $\gamma^\mu=E_a{}^\mu\gamma^a$ is
invariant under local Lorentz transformations and under changes of coordinates [C:GC-COV]. The sign of the
inhomogeneous term matters: with $+(\partial S)S^{-1}$ the check fails [C:GC-COV]. On flat M31, a connection that is a
pure gauge, $\Omega_\mu=-(\partial_\mu S)S^{-1}$, has zero curvature [C:GC-COV]. A connection whose curvature is nonzero is therefore not a pure gauge; we take such a connection as the carrier of gravity [Def].

## 2.3 The field equation and its square

[Def] The Lagrangian of the dark spinors in a curved space-time is that of Stage 2 with $\partial_\mu$ replaced by $D_\mu$
and the volume element $\sqrt{-g}\,d^4x$, plus the four-fermion term $\mathcal L_{\rm HD}$ that torsion leaves (Section 3).
Varying it with respect to $\bar\mho_i$ gives the field equation
$$\big(i\gamma^\mu D_\mu-m_\mho\big)\mho_i+G_{\rm 4f}\big(\bar\mho_j\gamma_\mu\mho_j\big)\gamma^\mu\mho_i+\tfrac{3\kappa}{8}\,J_{5\,a}\,\gamma^a\gamma^{\rm ch}\mho_i=0,\qquad j\ne i,$$
[Def] where the mass appears once (the quadratic part of $V_{\rm ds}$), the second term is the variation of the quartic
part $-V_{\rm ds}^{(4)}=+G_{\rm 4f}J_1\!\cdot\!J_2$, and the last term is the variation of
$+\tfrac{3\kappa}{16}J_5\!\cdot\!J_5$, whose factor two comes from the two currents [Def]. The last term, the
cubic term of Hehl and Datta, follows from the form of $\mathcal L_{\rm HD}$ checked in Section 3; the variation itself is
written here and not checked by a program [Def].
[Def] For the Levi-Civita connection the vector current $\bar\mho\gamma^\mu\mho$ is conserved,
$\nabla_\mu J^\mu=0$ [C:GC-CURRENT]. The square of the Dirac operator is
$$(i\gamma^\mu D_\mu)^2=-g^{\mu\nu}D_\mu D_\nu+\tfrac R4-\tfrac{ig_\zeta q}{2}\gamma^{\mu\nu}\mathcal Z_{\mu\nu},$$
[C:GC-SQUARE] with $R$ the scalar curvature in the convention of Landau and Lifshitz. The other three sign choices of the
last two terms fail the check [C:GC-SQUARE]. The term $R/4$ is the conformal coupling of the squared operator: it is what keeps the massless spinor
conformal. In the radiation era $R$ equals its value for $a\propto t^{1/2}$, which the check of the FLRW tensor gives
as zero [C:GC-EINSTEIN]; there the mass term, which in conformal time reads $a(\eta)M$, is what couples the spinor to the
expansion (Section 5).

## 2.4 The energy-momentum tensor and Einstein's equations

[Def] The source of gravity is the symmetric energy-momentum tensor
$$T_{\mu\nu}=\tfrac i4\big[\bar\mho\gamma_\mu\nabla_\nu\mho+\bar\mho\gamma_\nu\nabla_\mu\mho-(\nabla_\mu\bar\mho)\gamma_\nu\mho-(\nabla_\nu\bar\mho)\gamma_\mu\mho\big]-g_{\mu\nu}\mathcal L .$$
[C:GC-TMUNU] For a free field on its mass shell in flat space-time it is conserved, its trace is $m\bar\mho\mho$, and
for a plane wave it equals $(\mho^\dagger\mho)k_\mu k_\nu/E$ [C:GC-TMUNU]; that it is the variation of the action with
respect to the tetrad in a curved space-time is the standard result of Tetrode, and is not checked by a program here [Def]. The condensate enters through the pair field: for a complex scalar with
$\mathcal L=Z\,g^{\mu\nu}\partial_\mu\Delta^*\partial_\nu\Delta-V$, the Hilbert variation gives
$Z(\partial_\mu\Delta^*\partial_\nu\Delta+\partial_\nu\Delta^*\partial_\mu\Delta)-g_{\mu\nu}\mathcal L$ [C:GC-TMUNU]. Einstein's
equations $G^\mu{}_\nu=\kappa T^\mu{}_\nu$ take as their source the sum of the tensors of the dark spinors, of the pair
field, of the zeugon ($\mathcal Z_{\mu\rho}\mathcal Z_\nu{}^\rho-\tfrac14g_{\mu\nu}\mathcal Z^2$ with the signs of the signature
used here) and of the torsion term, $-g_{\mu\nu}\mathcal L_{\rm HD}$ [Def].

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
- For the symmetrized (Hermitian) Dirac Lagrangian only its totally antisymmetric part couples to the dark spinors
  [C:GC-HD].
- The action is quadratic in the contortion, and the quadratic form is non-degenerate [C:GC-HD]. So the contortion can be
  eliminated exactly; it does not propagate.
- What remains is a contact interaction of the axial currents,
$$\mathcal L_{\rm HD}=+\tfrac{3\kappa}{16}\,J_5\!\cdot\!J_5,\qquad J_5^a=\sum_j\bar\mho_j\gamma^a\gamma^{\rm ch}\mho_j .$$
[C:GC-HD]

**Comparison with the literature.** [Def] The contact term of torsion was found by Hehl and Datta (F. W. Hehl and B. K.
Datta, Journal of Mathematical Physics 12, 1334 (1971)). Its mean value in a gas of fermions has been taken differently by
different authors: Kerlick (G. D. Kerlick, Physical Review D 12, 3004 (1975)) and Poplawski (N. J. Poplawski, Physical
Review D 85, 107502 (2012)) average the square of the spin density, which gives other coefficients and, for a spin-unpolarized
gas, other signs. Here the mean value is the Hartree-Fock expectation value of the operator $J_5\!\cdot\!J_5$ in the
quasi-free state of the gas, with the direct and the exchange contractions both kept; that is why it contains the
square of the vector current and of the scalar density and not the square of the spin density.

**Its sign and its channel.** [Def] In the channels of two particles, the axial-axial product has the spin-zero Fierz
coefficient one. This is the same coefficient, with the same sign, as the vector-vector contact term $G_{\rm 4f}$ of
Stage 2, which drives the pairing [C:GC-FIERZ]. Torsion therefore attracts in the spin-zero pair channel of the
superfluid.

**Its mean value.** [Def] In a spin-unpolarized medium the Hartree-Fock mean value of $J_5\!\cdot\!J_5$ is
$\tfrac12J_V\!\cdot\!J_V+n_s^2$ per Dirac field, with $J_V$ the vector current and $n_s$ the scalar density [C:GC-HF].
So the torsion energy density of a gas is $u=-\tfrac{3\kappa}{16}\big(\tfrac12 n^2+n_s^2\big)$ for one species with net
density $n$, and $u=-\tfrac{3\kappa}{8}n_s^2$ for two species with no net charge [C:GC-HF]. These are the mean values in
a normal (unpaired) gas, measured from the vacuum (normal ordering). In the paired phase the anomalous contraction
$\langle\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2\rangle$ adds a term of order $\tfrac{3\kappa}{8}\lvert\langle\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2\rangle\rvert^2$, which is not computed here; it is
suppressed by the same factor $\kappa\Lambda_{\rm UV}^2$ as the coupling of Section 7, $4.669\times10^{-29}$ at the benchmark, relative to
the condensation energy of the pairs [C:GC-STRENGTH].

# 4. The flat FLRW universe

**The system.** [Def] The two sectors have their own temperatures, $T$ for the Standard Model and $T_d$ for the dark
sector. Each conserves its own entropy, $g_sT^3a^3$ and $g_{ds}T_d^3a^3$. The Friedmann equation is algebraic. With
$N=\ln a$ as the variable, the program solves the differential-algebraic system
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

**Torsion in this universe.** In a normal gas the torsion energy $u=-\tfrac38\kappa n_s^2$ is at most $1.008\times10^{-34}$ of the
total energy density, and it changes $H$ by a relative amount of at most $5.0\times10^{-35}$ (Figure 1b) [C:GC-TORFLRW]. It can never be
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
- The dark sector is never thermally populated. This excludes the thermal scenario of Stage 4 and of Section 4: the two
  cosmologies are alternatives, and the numbers of this section belong to the second.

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
- At a finite time $|\beta|^2$ still oscillates, by a few per cent of its value at large $\kappa_k$. The late-time value therefore uses the first-order
  adiabatic correction $\beta_\infty\approx\beta+ic\,\alpha\,e^{-2i\Theta}/(2\omega)$ [C:GC-PROD].

**The spectrum.** $|\beta_k|^2$ tends to $\tfrac12-\sqrt{\pi/8}\,\kappa_k$ for small $\kappa_k$ and to $1/(16\kappa_k^4)$
for large $\kappa_k$ (Figure 2) [C:GC-PROD]. The large-$\kappa_k$ tail comes from the jump of the derivative of the mass term $a(\eta)M$ at
$\eta=0$, where the assumed radiation era begins; the part of $C_1$ above $\kappa_k=3$ is about a fifth of it [Def], so $C_1$
depends on the assumed onset at the level of tens of per cent. The number of particles is set by
$C_1=\int_0^\infty\kappa_k^2\lvert\beta_k\rvert^2d\kappa_k=0.1137786$ (CVODE) and $0.1137788$ (exact) [C:GC-PROD]. The two differ by
$1.4\times10^{-6}$ of the value, more than the error of $4.0\times10^{-7}$ that the Rust program estimates for its quadrature
[C:GC-PROD]; the comparison of the exact and the CVODE spectrum was made at 8 of the 50 nodes [C:GC-PROD].

**The relic.** [Def] The density per degree of freedom is $n=C_1(MH)^{3/2}/(2\pi^2)$. Divided by the entropy density it
gives the yield $Y=g_fC_1\,\tfrac{45}{4\pi^4g_s}\big(\tfrac{\pi^2g}{90}\big)^{3/4}(M/\bar M_{\rm Pl})^{3/2}$, with $g_f=8$.
- If the dark sector were never heated, gravitational production alone would give, at the benchmark mass
  $M=3.2269\times10^4$ GeV,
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
- The difference of the potential between surface and centre, $\Phi_s-\Phi_c$, equals $\tfrac12\ln(1+x_c^2)$, which holds exactly because $\rho+p=n\mu$ at zero
  temperature [C:GC-STAR].

**The largest mass.** The largest mass is $0.384264\,M_{\rm Pl}^3/M^2$, at central Fermi momentum $0.8339\,M$; Rust and
Wolfram give the same value (Figure 4a) [C:GC-STAR]. At the benchmark mass this unit is $3.12\times10^{24}$ g and the
length unit is $2.3\times10^{-4}$ cm [C:GC-STARTOR]. Multiplying the two numbers, a dark-spinor star could have at most $1.2\times10^{24}$ g, about $6\times10^{-10}$ of the mass
of the Sun, an arithmetic step not printed by the programs [Def].

**Torsion in the star.** The torsion term adds the energy $u=-\tfrac{3\epsilon}{16}(\tfrac12n^2+n_s^2)$ with
$\epsilon=(M/\bar M_{\rm Pl})^2$, and the pressure $n\,du/dn-u$ [C:GC-STARTOR]. It lowers the largest mass:
$d\ln M_{\rm max}/d\epsilon=-0.0241$ (Figure 4b) [C:GC-STARTOR]. At the benchmark $\epsilon=1.756\times10^{-28}$, so the
change is $-4.2\times10^{-30}$ of the mass [C:GC-STARTOR].

![(a) Mass against radius of stars of the free degenerate gas of one dark spinor species; (b) relative change of the mass per unit epsilon caused by the torsion term.](../figures/coupling/fig_gc_star.pdf)

# 7. Analysis and discussion (item 7, part vi)

**What the coupling predicts.**
- The dark spinor falls like any other matter: its energy-momentum tensor is a source of Einstein's equations
  [C:GC-TMUNU]. With the Standard Model it shares only gravity, by the assumption of Stage 2 [A:AS-NOSM].
- In the FLRW universe the two sectors expand together with their own temperatures. The computed ratio $T_d/T$
  agrees with the entropy relation used in Stage 4, which is a check of consistency rather than a new prediction; the
  new results are that the second Friedmann equation holds and that the smoothed steps of Stage 4 had to be replaced
  [C:GC-FLRW].
- The expansion itself makes dark spinors because they are massive. In a dark sector that was never
  heated, this alone would give $\Omega h^2=8.4\times10^{-11}$ at the benchmark mass [C:GC-RELICGRAV].
- A cold, degenerate dark-spinor gas could form stars of at most $0.384\,M_{\rm Pl}^3/M^2$ [C:GC-STAR].

**The role of torsion.** Torsion is not a new field here. It is eliminated exactly and leaves the attractive four-fermion
term $+\tfrac{3\kappa}{16}J_5\!\cdot\!J_5$ in the spin-zero channel [C:GC-HD] [C:GC-FIERZ]. Its strength is set by
$1/\bar M_{\rm Pl}^2$, so in a normal gas it changes the expansion rate by a relative amount of at most $5\times10^{-35}$ [C:GC-TORFLRW] and the largest star
by $4\times10^{-30}$ [C:GC-STARTOR].

**Can gravity help the pairing?** In the spin-zero pair channel, torsion adds a fraction
$0.01055\,(\Lambda_{\rm UV}/\bar M_{\rm Pl})^2$ of the contact coupling of set A [C:GC-STRENGTH]. That is
$4.669\times10^{-29}$ at the benchmark cutoff and at most $6.7\times10^{-4}$ in the axion scenarios [C:GC-STRENGTH].
Gravity alone would reach the critical coupling only for $\Lambda_{\rm UV}\ge10.26\,\bar M_{\rm Pl}$, above the Planck
scale [C:GC-STRENGTH]. So gravity cannot be the cause of the pairing in this model; the contact term of Stage 2, together with the exchange of the
zeugon, is [C:GC-STRENGTH].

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

# Appendix A. Terms from the earlier stages

- **M31**: the flat space-time with one time and three space dimensions, realized as the Hermitian bi-quaternions.
- **cg, ncg**: cg is the torus $\mathrm U(1)^4$ of the chiral phases of the two species, generated by the gauged
  $\mathrm U(1)_\zeta$ and the global D3 (difference of the species numbers), PQ (Peccei-Quinn, the axial rotation of both
  species) and A3 (the axial rotation with opposite signs for the two species); ncg is the Poincare group.
- **Set A**: the benchmark couplings $(\kappa_{\rm 4f},\lambda)$ of the contact term and of the zeugon, in units of the
  cutoff, for which all three methods of Stage 3 give a superfluid in two gauges. $\kappa_{\rm 4f}=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$.
- **Critical coupling**: the smallest coupling at which a nonzero pair amplitude solves the gap equation.
- **$\Lambda_{\rm UV}$**: the momentum cutoff of the dark sector, above which the model is not used.
- **$M$**: the mass of the fermionic quasi-particle of the superfluid; in Section 5 the vacuum mass that the dark spinor
  has when $H\sim M$, which the assumption AS-GRAVPROD takes equal to it.
- **$\xi_h$**: the ratio of the dark to the Standard Model temperature at the hot epoch, in the thermal scenario of Stage 4.
- **$g$, $g_s$, $g_{ds}$, $\gamma_{\rm SM}$**: effective numbers of degrees of freedom of the energy and of the entropy of the
  Standard Model and of the dark sector, and the logarithmic derivative of $g_s$. In Section 6, $g=2$ is the number of spin states.
- **Conformal vacuum**: the state with no particles for the field rescaled by $a^{3/2}$ in conformal time, in which a
  massless field stays empty.
- **Lane-Emden polytrope**: the Newtonian star whose pressure is proportional to a power of its density; a
  non-relativistic degenerate Fermi gas is the case of index $3/2$.
- **dmde, zrelic**: the programs of Stage 4 that compute the dark-matter scenarios.
- **$U$** in Section 2.2: the product of the frame change $S$ and the chiral phases.

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $w_{\mu ab}$ | spin connection; Lord's $\omega_{abc}$ with $w=-g\,\omega$ |
| $K_{cab}$ | contortion |
| $J_5^a$ | axial current of the dark spinors |
| $\mathcal L_{\rm HD}$ | four-fermion term left by torsion |
| $\kappa$ | $8\pi G=1/\bar M_{\rm Pl}^2$ |
| $N$ | $\ln a$ |
| $\tau$, $\kappa_k$, $\alpha$, $\beta$, $\Theta$ | production variables and Bogoliubov coefficients |
| $C_1$ | $\int\kappa_k^2\lvert\beta_k\rvert^2d\kappa_k$ |
| $x$, $x_c$, $\epsilon$ | Fermi momentum over $M$; its central value; $(M/\bar M_{\rm Pl})^2$ |
