---
title: "Dark matter and dark energy from the superfluid of dark spinors"
subtitle: "Stage 4 of PROJECT axion_composite: which particle of the condensed dark sector can be the dark matter, whether anything in it can be the dark energy, and what the condensation energy and the zero-point energy say about the cosmological constant"
date: "2026-12-08"
---

# 1. What this document does, and how to read it

A dark sector made of two species of a four-component fermion, the **dark spinor** $\mho_1,\mho_2$, and of its own
abelian gauge boson, the **zeugon** $\mathcal Z_\mu$, condenses into a superfluid of spin-zero pairs. The condensed
phase contains four kinds of particle: the fermionic quasi-particles, the axion, the massive zeugon and the amplitude
mode of the pair field. This document asks, for each of them, whether it can be the dark matter of the universe, and
whether anything in the dark sector can be its dark energy. It then adds the energy released by the condensation to
the zero-point energy of the quantum fields and compares the sum with the observed dark-energy density.

The dark spinor carries no charge of the Standard Model and couples to the Standard Model only through gravity
[A:AS-NOSM]; it is not related to any neutrino of the Standard Model. Every link between the dark sector and the
visible universe in this document is therefore gravitational: through the expansion rate of the universe, through the
energy density it contributes, and through the radiation it adds.

The results are these.

1. **The axion can be the dark matter**, produced by the misalignment mechanism, for every axion mass above the
   Lyman-alpha bound, with a decay constant below the Planck mass (Section 4) [C:DD-MISF].
2. **The fermionic quasi-particles can be the dark matter** as thermal relics of mass about ten TeV, provided the dark
   sector was colder than the Standard Model by at least the factor that the measured number of relativistic species
   requires (Section 6) [C:DD-QP] [C:DD-NEFF].
3. **Nothing in the model can be the dark energy.** The vacuum energy of the dark sector has the wrong sign, and the
   axion can act as dark energy only if the cutoff of the dark sector lies above the Planck mass (Sections 3 and 5) [C:DD-VAC] [C:DD-PLANCKF].
4. **The cosmological constant.** The condensation energy plus the zero-point energy is negative and, at the cutoffs
   that the dark-matter scenarios require, exceeds the observed dark-energy density in size by a factor between
   $10^{64}$ and $10^{102}$ (Section 3) [C:DD-OVERSHOOT].

The reader is assumed to know the Friedmann equation, the idea of thermal freeze-out and the Lagrangian of a scalar
field, at the level of a first course in cosmology. Every other notion is defined where it is first used and again in
Appendix A; every symbol is listed in Appendix B.

**How the statements are checked.** Every statement of physics carries a tag in square brackets. [Def] A tag of the
form C:ID means that the statement was *computed* by programs of the project, and ID is the name of the claim in the
project's claims ledger, which records the checks that test it, the programming languages of those checks and the
programs that run them; every such check passes. A tag R:ID marks a *cited* number from the literature, with the
reference given in the text; a tag A:ID marks an *assumption*; and the tag Def marks a definition, a convention or a
step of algebra shown in the text. The statement itself is always written out in full here. Every statement that
something is absent was computed in at least two independent programming languages. The differential equations are
integrated by the variable-order backward-differentiation method of the CVODE solver (in a program in Rust) and,
independently, by the IDA solver (in the Wolfram Language); a third, independent program in Python checks every
result that needs no differential equation.

# 2. The dark sector in one page

**Fields and couplings.** [Def] The Lagrangian density of the dark sector is
$$\mathcal L=\sum_{i=1,2}\bar\mho_i\big(i\gamma^\mu D_\mu-m_\mho\big)\mho_i-\tfrac14\mathcal Z_{\mu\nu}\mathcal Z^{\mu\nu}
+G_{\rm 4f}\big(\bar\mho_1\gamma^\mu\mho_1\big)\big(\bar\mho_2\gamma_\mu\mho_2\big),\qquad D_\mu=\partial_\mu+ig_\zeta q_i\mathcal Z_\mu,$$
with zeugon charges $q_1=2$, $q_2=-1$, a bare mass $m_\mho$ that may be zero, and a momentum cutoff $\Lambda_{\rm UV}$
above which the model is not used. The couplings are measured by $\kappa=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$ and
$\lambda=2\alpha_\zeta/\pi$, $\alpha_\zeta=g_\zeta^2/(4\pi)$. The benchmark set A, $(\kappa,\lambda)=(0.9,0.15)$, is the
point at which three different methods of solving the pairing problem (the effective potential of Cornwall, Jackiw and
Tomboulis, CJT; the Hubbard-Stratonovich field, HS; and a Kohn-Sham construction, KS) all find a superfluid, in two
gauges, stable against a dynamical Dirac mass [C:CS-SETA] [C:MC-SETA-L] [C:MC-STAB].

**The condensed phase of set A** (CJT method, Feynman gauge, in units of the cutoff) [C:CS-SETA]:

| quantity | value |
|:--|:--|
| pair amplitude $\Sigma(0)$ | $0.2328$ |
| decay constant $F$ of the pair phase | $0.04809$ |
| zeugon mass $M_\zeta$ | $0.08276$ |
| condensation energy $V_{\rm min}$ (energy density) | $-5.833\times10^{-5}$ |
| axion mass $m_{\rm ax}$ | $1.959\,m_\mho$ |

The HS method gives $\Delta=0.1992$, $F=0.04813$, $M_\zeta=0.08282$ and an amplitude mode of mass
$m_\sigma=2\Delta$ with $K$ frozen [C:CS-SETA] [C:CS-HSAMP]. Physical units enter only through $\Lambda_{\rm UV}$, which
this document fixes, in each scenario, by the requirement that one of the particles be the dark matter.

**The four particles of the condensed phase** [C:CS-BDGS] [C:CS-AXMASS] [C:CS-EFT]:

* the fermionic **quasi-particle**, of mass $M=\sqrt{\Delta^2+m_\mho^2}$, a mixture of a dark spinor and a hole; it
  carries an odd number of fermions, so the lightest quasi-particle is stable [Def];
* the **axion**, the pseudoscalar Nambu-Goldstone boson of the broken Peccei-Quinn symmetry, of mass
  $m_{\rm ax}=1.959\,m_\mho$ and decay constant $f_{\rm ax}=F$ [C:CS-CJTAX] [C:CS-FAX];
* the **zeugon**, a spin-one boson that becomes massive by eating the phase of the pair field (the Higgs mechanism), with $M_\zeta=1.721\,F$ in set A [C:CS-EFT] [C:DD-ZEUGHEAVY];
* the **amplitude mode**, the oscillation of the modulus of the pair field, of mass about $2\Delta$ [C:CS-HSAMP].

# 3. The vacuum energy and the cosmological constant

**The observed dark-energy density.** [Def] In a flat universe the critical density is $\rho_{\rm crit}=3H_0^2M_{\rm Pl}^2$,
with $H_0$ the Hubble constant and $M_{\rm Pl}=(8\pi G_{\rm N})^{-1/2}$ the reduced Planck mass, and the dark-energy
density is $\rho_{\rm DE}=\Omega_{\rm DE}\,\rho_{\rm crit}$ with $\Omega_{\rm DE}=1-\Omega_{\rm m}-\Omega_{\rm r}$. With
the cited values $M_{\rm Pl}=2.435\times10^{18}$ GeV, $H_0=2.1332\times10^{-42}\,h$ GeV [R:CI-PDG], $h=0.674$ and
$\Omega_{\rm m}=0.315$ [R:CI-PLANCK], the program finds $\Omega_{\rm DE}=0.68491$ and
$\rho_{\rm DE}=2.519\times10^{-11}\ \mathrm{eV}^4=(2.240\ \mathrm{meV})^4$ [C:DD-RHODE]. The references are the
Review of Particle Physics of the Particle Data Group (2024), Table 2.1, and the Planck 2018 cosmological parameters,
Astronomy and Astrophysics 641, A6 (2020), abstract.

**The zero-point energy.** [Def] A free field is a set of harmonic oscillators, one for each momentum $\mathbf k$ and
each degree of freedom, and each oscillator has the ground-state energy $\tfrac12\omega_{\mathbf k}$ for a boson and
$-\tfrac12\omega_{\mathbf k}$ for a fermion (the minus sign comes from the anticommutation of the fermion operators).
For a massless degree of freedom, $\omega=|\mathbf k|$, and a cutoff $|\mathbf k|\le\Lambda_{\rm UV}$, the energy
density is
$$\pm\int_{|\mathbf k|\le\Lambda_{\rm UV}}\frac{d^3k}{(2\pi)^3}\,\frac{|\mathbf k|}{2}=\pm\frac{4\pi}{(2\pi)^3}\,\frac12\,\frac{\Lambda_{\rm UV}^4}{4}=\pm\frac{\Lambda_{\rm UV}^4}{16\pi^2}$$
[C:DD-ZP1]. The dark sector has $n_F=8$ fermionic degrees of freedom (two Dirac fields, each with a particle and an
antiparticle of two spin states) and, above the condensation, $n_B=2$ bosonic ones (the two helicities of the massless
zeugon). We count them massless and use the same cutoff as the condensation [A:AS-ZPCUT]; the zero-point energy is
then $(n_B-n_F)\Lambda_{\rm UV}^4/(16\pi^2)$.

**Worked example 1 (the sum and its sign).** With $n_B-n_F=-6$ the zero-point coefficient is
$-6/(16\pi^2)=-3.7995\times10^{-2}$; the condensation adds $-5.833\times10^{-5}$ (set A, CJT); the total is
$$\rho_{\rm vac}=-3.8054\times10^{-2}\,\Lambda_{\rm UV}^4<0$$
[C:DD-VAC]. The condensation is a small correction, about one part in seven hundred, and both terms are negative. The
observed $\rho_{\rm DE}$ is positive. A vacuum energy of this sign would make the universe contract (it is the
energy density of anti-de Sitter space), so **the vacuum energy of the dark sector cannot be the dark energy**, at any
cutoff [C:DD-VAC]. Its size would equal $\rho_{\rm DE}$ only for $\Lambda_{\rm UV}=5.072$ meV (zero-point plus
condensation) or $25.64$ meV (condensation alone) [C:DD-VAC], cutoffs far below every scale that Sections 4 and 6
require.

**The size at the physical cutoffs.** The dark-matter scenarios below fix the cutoff. For axion dark matter at
$m_{\rm ax}=10^{-5}$ eV the cutoff is $\Lambda_{\rm UV}=1.857\times10^{14}$ GeV, and there $|\rho_{\rm vac}|$ exceeds
$\rho_{\rm DE}$ by a factor $1.80\times10^{102}$; for quasi-particle dark matter the cutoff is
$\Lambda_{\rm UV}=6.92\times10^4$ GeV and the factor is $3.47\times10^{64}$ [C:DD-OVERSHOOT]. Adding the Standard Model
counted the same way (28 bosonic and 90 fermionic degrees of freedom) does not change the sign: the coefficient becomes
$-0.4307$, and with the cutoff at the reduced Planck mass the vacuum energy exceeds $\rho_{\rm DE}$ by $6.0\times10^{119}$
[C:DD-VACSM].

**What this means.** The estimate the task asks for, condensation energy plus zero-point energy, gives a cosmological
constant of the wrong sign and of a size that is wrong by the familiar enormous factor. The condensation of the dark
spinors does not solve the cosmological-constant problem: it changes the vacuum energy by a fraction of order
$|V_{\rm min}|/|\rho_{\rm zp}|\approx1.5\times10^{-3}$ [C:DD-VAC]. The observed value can be reproduced only by adding
a constant to the Lagrangian (a bare cosmological constant) that cancels the computed sum to the stated precision;
the model offers no reason for that cancellation, and no mechanism for it is computed here.

![Size of the vacuum energy of the dark sector against the cutoff: condensation energy alone (solid) and zero-point plus condensation (dashed), both negative, compared with the observed, positive dark-energy density (dotted) [C:DD-VAC] [C:DD-RHODE].](../figures/dmde/fig_vacuum_energy.pdf)

# 4. The axion as dark matter

**The axion potential.** [Def] The pair condensate has a left-handed and a right-handed part, and the *axion phase*
$\theta_{\rm ax}$ is half the difference of their phases. The vacuum energy depends on it through the *shifted
variable* $\theta=\pi/2-\theta_{\rm ax}$, which enters the quasi-particle masses $\sqrt{\Delta^2+m_\mho^2\mp2\Delta
m_\mho\cos\theta}$ [C:CS-ANGLE]; the vacuum is at $\theta_{\rm ax}=0$, that is $\theta=\pi/2$. [Def] Write the axion
field as $a=F\psi$, where $\psi=\theta-\pi/2=-\theta_{\rm ax}$ measures the axion phase from the vacuum. The bare mass
$m_\mho$ is taken to be the only source of the axion potential: the contributions of instantons and of Pontryagin
densities through the anomalies of the Peccei-Quinn rotation are left out [A:AS-NOINST]. For a bare mass small
compared with the gap the vacuum energy as a function of $\psi$, computed from the fermion loop of the condensed
phase, is
$$V(\psi)=\frac{m_{\rm ax}^2F^2}{4}\big(1-\cos2\psi\big)$$
to $1.5\times10^{-5}$ of its height for $m_\mho/\Delta\le0.01$ [C:DD-AXSHAPE]. For small $\psi$ it is
$\tfrac12m_{\rm ax}^2a^2$, a free field of mass $m_{\rm ax}$; its period in $\psi$ is $\pi$, and its height is
$m_{\rm ax}^2F^2/2$.

**Misalignment.** [Def] In the early universe the axion field is constant in space and starts at an angle $\psi_i$,
set by whatever happened before (it need not be zero, because at early times, while the Hubble rate is much larger
than the axion mass, the friction of the expansion holds the field at its initial value: this is the
"misalignment"). A homogeneous scalar in an expanding universe obeys $\ddot a+3H\dot a+V'(a)=0$. In the radiation era
$H=1/(2t)$; with $\tau=m_{\rm ax}t$ the equation becomes
$$\psi''+\frac{3}{2\tau}\,\psi'+\tfrac12\sin2\psi=0,\qquad \psi(0)=\psi_i,\ \psi'(0)=0 .$$
While $H\gg m_{\rm ax}$ the friction term freezes the field; when $H$ drops to about $m_{\rm ax}$ the field begins to
oscillate, and the oscillations behave as cold matter. The axion mass does not depend on the temperature once the
condensate exists, and the condensate forms long before the oscillation starts [A:AS-TINDEP].

**Worked example 2 (the adiabatic constant in the harmonic limit).** For small $\psi$ the equation is
$\psi''+\tfrac{3}{2\tau}\psi'+\psi=0$, whose regular solution is $\psi=\psi_i\,\Gamma(5/4)\,(\tau/2)^{-1/4}J_{1/4}(\tau)$.
At large $\tau$, $J_{1/4}(\tau)\approx\sqrt{2/(\pi\tau)}\cos(\tau-3\pi/8)$, so the energy per unit $m_{\rm ax}^2F^2$,
$E=\tfrac12\psi'^2+\tfrac14(1-\cos2\psi)$, falls as $\tau^{-3/2}$ (that is, as the inverse cube of the scale factor, which grows as $t^{1/2}$ in the radiation era: cold matter),
and the comoving constant is
$$C(\psi_i)=\lim_{\tau\to\infty}\tau^{3/2}E=\psi_i^2\,\Gamma(5/4)^2\,\frac{\sqrt2}{\pi}.$$
Both solvers reproduce this at $\psi_i=10^{-3}$, with relative deviations below $3\times10^{-6}$ [C:DD-MISBES]. For larger
$\psi_i$ the potential is flatter than the parabola and the oscillation starts later, which increases $C$ by the
anharmonic factor $C/C_{\rm harm}=1.0303$, $1.4729$ and $4.1531$ at $\psi_i=0.3$, $1$ and $1.5$ [C:DD-ANH]. If the
initial angle takes all values uniformly (the axion field formed after inflation), the average is
$\langle C\rangle=0.7836$ [C:DD-ANH].

**The relic density.** [Def] The comoving energy becomes a conserved number of axions per entropy, $n/s$, evaluated at
the temperature $T_{\rm osc}$ at which $H=m_{\rm ax}$; the present density is $m_{\rm ax}(n/s)s_0$, with $s_0$ the
entropy density today. The Standard Model degrees of freedom that set $H(T)$ and $s(T)$ are the cited plateau values
[R:CI-GSTAR] (Kolb and Turner, *The Early Universe*, Chapter 3), and $s_0=2891.2\ \mathrm{cm}^{-3}$ [R:CI-PDG]. The
observed dark-matter density is $\Omega_ch^2=0.120\pm0.001$ [R:CI-PLANCK].

**Result.** For $\psi_i=1$, axion dark matter requires a decay constant $F=2.958\times10^{16}$ GeV at the smallest
allowed mass, $m_{\rm ax}=2\times10^{-20}$ eV; $F=8.933\times10^{12}$ GeV at $m_{\rm ax}=10^{-5}$ eV, where the oscillation
starts at $T_{\rm osc}=84.4$ GeV; and $F=5.02\times10^{11}$ GeV at $m_{\rm ax}=1$ eV [C:DD-MISF]. The lower bound on the
mass of ultralight dark matter, $2\times10^{-20}$ eV, comes from the Lyman-alpha forest [R:CI-LYA] (K. K. Rogers and
H. V. Peiris, Physical Review Letters 126, 071302 (2021)). On the whole allowed range the required $F$ is below the
reduced Planck mass [C:DD-MISF], so **the axion is a viable dark-matter candidate** for every mass above the
Lyman-alpha bound.

**What it implies for the dark sector.** Since $F=0.04809\,\Lambda_{\rm UV}$ in set A [C:CS-SETA], each axion mass fixes
the cutoff. At $m_{\rm ax}=10^{-5}$ eV the cutoff is $\Lambda_{\rm UV}=1.857\times10^{14}$ GeV, the bare mass is
$m_\mho=5.11\times10^{-6}$ eV and the zeugon mass is $1.54\times10^{13}$ GeV [C:DD-OVERSHOOT]. The axion stays lighter
than twice the zeugon on the whole scanned range of masses [C:DD-ZEUGHEAVY], so it is kinematically stable against
decay into zeugons. The dark spinor must then have a bare mass about twenty orders of magnitude below the cutoff; the
model does not explain this small number, which here plays the role that the small quark masses play for the axion of
quantum chromodynamics.

![Decay constant that makes the axion all of the dark matter, against the axion mass, for three initial angles and for the average over angles. The vertical line is the Lyman-alpha bound and the horizontal line the reduced Planck mass [C:DD-MISF] [C:DD-ANH].](../figures/dmde/fig_misalignment.pdf)

# 5. The axion as dark energy

**Quintessence.** [Def] A scalar field whose mass is of the order of the present Hubble rate $H_0$ is still frozen,
or only starting to roll, today; its potential energy then acts as dark energy, with an equation of state
$w=p/\rho$ slightly above $-1$ that changes with time. The observations of the Dark Energy Spectroscopic Instrument
(DESI), combined with the cosmic microwave background and type Ia supernovae, describe $w$ by $w(a)=w_0+w_a(1-a)$ with
$w_0=-0.752\pm0.057$ and $w_a=-0.86^{+0.23}_{-0.20}$ [R:CI-DESI] (DESI Collaboration, arXiv:2503.14738, Eq. 28).

**The condition.** [Def] The largest energy the axion can store is the top of its potential, $m_{\rm ax}^2F^2/2$. To
be the dark energy today it must reach $\rho_{\rm DE}=3\Omega_{\rm DE}H_0^2M_{\rm Pl}^2$, which requires
$$\frac{m_{\rm ax}}{H_0}\,\frac{F}{M_{\rm Pl}}\ \ge\ \sqrt{6\,\Omega_{\rm DE}}=2.027$$
[C:DD-QUINT]. A field much heavier than $H_0$ would have rolled and oscillated long ago, so $m_{\rm ax}/H_0$ must be of
order one to a few, and then $F$ must be of the order of the Planck mass.

**Result.** The programs solve the axion equation together with the Friedmann equation in a flat universe with matter
and radiation, from scale factor $10^{-6}$ to today, and adjust $\psi_i$ so that the axion is today's dark energy
[C:DD-QUINT]. On
the scan $F/M_{\rm Pl}\in\{0.5,\dots,5\}$, $m_{\rm ax}/H_0\in\{1,\dots,5\}$, 34 of 49 points admit a solution, the smallest
decay constant with a solution is $0.5\,M_{\rm Pl}$, and the best agreement with DESI has a diagonal $\chi^2$ of $4.04$
(all points) and $4.95$ (points with $F\le M_{\rm Pl}$) [C:DD-QUINT]. The axion can therefore mimic the observed
evolving dark energy, at the price of a Planck-scale decay constant.

**Worked example 3 (why this fails in the model).** In the condensed phase the decay constant is not free:
$F=0.04809\,\Lambda_{\rm UV}$ [C:CS-SETA]. A decay constant of $0.5\,M_{\rm Pl}$ needs $\Lambda_{\rm UV}\ge10.40\,M_{\rm Pl}$,
and one of $M_{\rm Pl}$ needs $\Lambda_{\rm UV}\ge20.79\,M_{\rm Pl}$ [C:DD-PLANCKF]. A cutoff above the Planck mass means
that the dark spinors would be described by flat-space field theory at energies where gravity itself is strongly
coupled and the model cannot be used. **The axion of this model cannot be the dark energy** [C:DD-PLANCKF]
[C:DD-QUINT].

![Left: equation of state $w(a)$ of three axion-quintessence solutions. Right: CPL parameters $(w_0,w_a)$ of all solutions on the scan, for decay constants below and above the reduced Planck mass, with the DESI DR2 combination and its two-standard-deviation ellipse (diagonal errors) [C:DD-QUINT] [R:CI-DESI].](../figures/dmde/fig_quintessence.pdf)

# 6. The fermionic quasi-particles as dark matter

**Freeze-out.** [Def] If the dark sector was once hot, its quasi-particles were in equilibrium with the zeugons and
axions; as the dark temperature $T_{\rm d}$ fell below their mass $M$, they annihilated until the expansion made the
annihilation too slow, and a relic abundance was left ("freeze-out"). We let the dark sector have its own temperature
$T_{\rm d}=\xi T$, with $T$ the temperature of the Standard Model, and conserve the two entropies separately
[A:AS-DARKT]. The yield $Y=n/s$ obeys the Boltzmann equation
$$\frac{dY}{dx}=-\frac{s\,\langle\sigma v\rangle}{x\,H}\big(Y^2-Y_{\rm eq}^2\big),\qquad x=\frac{M}{T_{\rm d}},$$
with $Y_{\rm eq}$ the equilibrium yield of a non-relativistic particle with two spin states. The annihilation
cross-section is taken in the s-wave form $\langle\sigma v\rangle=\pi\alpha_{\rm eff}^2/M^2$ with
$\alpha_{\rm eff}=2\alpha_\zeta$ of set A [A:AS-SVFORM]. The equation is stiff (the right side is huge until freeze-out),
which is why backward-differentiation solvers are used.

**Calibration.** For a Majorana fermion of 100 GeV with $\langle\sigma v\rangle=2.2\times10^{-26}\ \mathrm{cm^3/s}$, the
solver gives $\Omega h^2=0.1138$ [C:DD-BOLTZCAL], close to the value of about $0.12$ that the literature gives for this
cross-section [R:CI-WIMPCAL] (G. Steigman, B. Dasgupta and J. F. Beacom, Physical Review D 86, 023506 (2012)).

**Result.** The observed density is reached for $M=9.405\times10^3$, $1.146\times10^4$, $1.379\times10^4$ and
$1.828\times10^4$ GeV at $\xi=1$, $0.7$, $0.5$ and $0.3$ [C:DD-QP]. With the HS ratios of set A, $\xi=0.5$ means a cutoff
$\Lambda_{\rm UV}=6.92\times10^4$ GeV and a zeugon of mass $5.73\times10^3$ GeV [C:DD-QP].

**Dark radiation.** [Def] After the quasi-particles and the zeugons have annihilated, the dark entropy is carried by
the axion, which is light; it adds to the radiation density as an effective number of extra neutrino species,
$\Delta N_{\rm eff}$. Entropy conservation gives $\Delta N_{\rm eff}=1.263\,\xi^4$ for the 18 degrees of freedom of the
hot dark sector [C:DD-NEFF]. The measured $N_{\rm eff}=2.99\pm0.17$ [R:CI-PLANCK] allows, at two standard deviations
above the Standard Model value $3.044$, at most $\Delta N_{\rm eff}=0.286$, so $\xi\le0.690$ [C:DD-NEFF]: **a dark
sector as hot as the Standard Model is excluded**, and quasi-particle dark matter needs a colder dark sector, such as
$\xi=0.5$.

**Self-interaction and phase space.** [Def] The quasi-particles scatter by zeugon exchange, a Yukawa potential of range
$1/M_\zeta$. In the Born approximation the transfer cross-section is
$\sigma_T=\frac{8\pi\alpha_{\rm eff}^2}{M^2v^4}\big[\ln(1+R^2)-\frac{R^2}{1+R^2}\big]$, $R=Mv/M_\zeta$ [R:CI-BORN]
(J. L. Feng, M. Kaplinghat and H.-B. Yu, Physical Review Letters 104, 151301 (2010)). At $\xi=0.5$ and a relative
velocity of 1000 km/s, typical of galaxy clusters, $\sigma_T/M=7.78\times10^{-15}\ \mathrm{cm^2/g}$ [C:DD-QP], far
below the bound $1\ \mathrm{cm^2/g}$ from the Bullet Cluster [R:CI-SIDM] (M. Markevitch et al., Astrophysical Journal
606, 819 (2004)). The Born parameter $\alpha_{\rm eff}M/M_\zeta$ is $1.134$ at this point [C:DD-QP]; it is of order one, so the Born
formula is only an estimate, and a resonant enhancement of the scattering in this non-perturbative regime is NOT
COMPUTED. The mass is also far above the phase-space bound $0.13$ keV on fermionic dark matter [R:CI-PAULI]
(J. Alvey et al., Monthly Notices of the Royal Astronomical Society 501, 1188 (2021)). **The quasi-particles are a
viable cold, collisionless dark-matter candidate for $\xi\le0.690$** [C:DD-QP] [C:DD-NEFF].

**The two scenarios are alternatives.** Axion dark matter needs $\Lambda_{\rm UV}$ of order $10^{14}$ GeV or more; quasi-
particle dark matter needs $\Lambda_{\rm UV}$ of order $10^5$ GeV [C:DD-OVERSHOOT]. For a given cutoff, only one of the two
can supply the observed density. In the quasi-particle scenario the axion has $F=0.04809\,\Lambda_{\rm UV}$, of order
$3\times10^3$ GeV at the cutoff $\Lambda_{\rm UV}=6.92\times10^4$ GeV of $\xi=0.5$ [C:CS-SETA] [C:DD-QP], and its own
relic density (from misalignment and from the thermal dark sector) is NOT COMPUTED.

![Relic density of the quasi-particles against their mass, for four temperature ratios of the dark sector; the dotted line is the observed dark-matter density [C:DD-QP].](../figures/dmde/fig_freezeout.pdf)

![Extra radiation $\Delta N_{\rm eff}$ carried by the axion against the temperature ratio $\xi$ of the dark sector; the dashed lines mark the two-standard-deviation Planck bound and the largest allowed $\xi$ [C:DD-NEFF].](../figures/dmde/fig_delta_neff.pdf)

# 7. The zeugon and the amplitude mode

**The amplitude mode** is a broad resonance: its decay width into two axions,
$\Gamma=m_\sigma^3/(32\pi F^2)$, is $0.682$ times its mass in set A [C:DD-AMPW]. It decays as soon as it is produced and
cannot be dark matter.

**The zeugon** has the mass $M_\zeta=0.08276$, below twice the pair amplitude, $2\Sigma(0)=0.4656$, in units of the
cutoff [C:CS-SETA]; it therefore cannot decay into a pair of quasi-particles. Whether it decays into axions, and so whether a relic population of zeugons survives, is
NOT COMPUTED; the zeugon as dark matter is therefore NOT COMPUTED in this document.

# 8. Summary of the identifications

| candidate | dark matter | dark energy | tag |
|:--|:--|:--|:--|
| vacuum energy (zero-point + condensation) | no (not matter) | no: wrong sign, wrong size | C:DD-VAC, C:DD-OVERSHOOT |
| axion | yes, by misalignment, $m_{\rm ax}\ge2\times10^{-20}$ eV | no: needs $\Lambda_{\rm UV}>10\,M_{\rm Pl}$ | C:DD-MISF, C:DD-PLANCKF |
| fermionic quasi-particle | yes, thermal relic of about ten TeV, $\xi\le0.690$ | no (not a vacuum energy) | C:DD-QP, C:DD-NEFF |
| amplitude mode | no: broad resonance | no | C:DD-AMPW |
| zeugon | NOT COMPUTED | no (massive particle) | C:CS-SETA |

**Is a change of the model required?** The task asks for a change of the potential or of the group if no
identification is viable. Two dark-matter identifications are viable, so the model is kept. No dark-energy
identification is viable; the model, like every model of a composite axion whose decay constant is a fixed fraction
of a sub-Planckian cutoff, cannot supply an evolving dark energy, and the cosmological constant needs a bare term
that cancels the computed vacuum energy [C:DD-PLANCKF] [C:DD-VAC]. Changes that could provide dark energy (for example
several axions whose potentials combine to an effective decay constant above the Planck mass) are NOT COMPUTED.

# 9. What is computed, what is assumed, and what is not computed

**Assumptions.** The dark spinor couples to the Standard Model only through gravity [A:AS-NOSM]; the zero-point energy
is counted with a three-momentum cutoff and massless degrees of freedom [A:AS-ZPCUT]; the axion mass does not depend on
temperature once the condensate exists [A:AS-TINDEP]; the dark sector was thermal at a temperature $\xi T$ with its
own conserved entropy [A:AS-DARKT]; the quasi-particles annihilate with an s-wave cross-section
[A:AS-SVFORM]; and the bare mass of the dark spinor is the only source of the axion potential, the contributions of
instantons and of Pontryagin densities through the anomalies of the Peccei-Quinn rotation being left out
[A:AS-NOINST]. The results of the condensed phase rest on the ladder truncation of the gap equations, which keeps only the exchange of single zeugons and contact interactions between the dark spinors [A:AS-LADDER].

**Not computed.** The production of axions by strings and domain walls (relevant if the axion field formed after
inflation), the relic density of the axion in the quasi-particle scenario, the decays and the relic density of the
zeugon, the annihilation cross-section of the quasi-particles beyond the s-wave form, gravitational production of
dark particles, the temperature of the phase transition of the dark sector, and any mechanism that would cancel the
vacuum energy are NOT COMPUTED in this document.

# Appendix A. Definitions

* **Adiabatic constant $C(\psi_i)$**: the limit of $\tau^{3/2}$ times the energy of the oscillating axion in units of
  $m_{\rm ax}^2F^2$; it fixes the number of axions per comoving volume.
* **Anharmonic factor**: $C(\psi_i)$ divided by its value for a parabolic potential.
* **Bare cosmological constant**: a constant term in the Lagrangian, which adds a constant energy density.
* **CPL parametrization**: $w(a)=w_0+w_a(1-a)$ of the equation of state of dark energy.
* **Critical density**: $3H^2M_{\rm Pl}^2$, the energy density of a flat universe.
* **Dark radiation**: relativistic particles of the dark sector that add to the radiation density.
* **Effective number of neutrino species $N_{\rm eff}$**: the radiation density beyond photons, in units of one
  neutrino species.
* **Freeze-out**: the end of the annihilation of a species when its rate falls below the expansion rate.
* **Misalignment**: the production of a cold condensate of a light scalar from an initial field value away from the
  minimum of its potential.
* **Quintessence**: dark energy made of a slowly rolling scalar field.
* **Reduced Planck mass**: $M_{\rm Pl}=(8\pi G_{\rm N})^{-1/2}$.
* **Relic density**: the present energy density of a species, as a fraction $\Omega$ of the critical density.
* **Transfer cross-section**: the scattering cross-section weighted with $1-\cos$ of the scattering angle.
* **Yield**: the number density of a species divided by the entropy density.
* **Zero-point energy**: the energy of the ground state of a quantum field, $\pm\tfrac12\omega$ for each mode.

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $\mho_1,\mho_2$ | the two species of dark spinor |
| $\mathcal Z_\mu$, $\mathcal Z_{\mu\nu}$ | zeugon field and field strength |
| $q_1,q_2$ | zeugon charges, $2$ and $-1$ |
| $g_\zeta$, $\alpha_\zeta$, $\alpha_{\rm eff}$ | zeugon coupling, $\alpha_\zeta=g_\zeta^2/(4\pi)$, $\alpha_{\rm eff}=2\alpha_\zeta$ |
| $G_{\rm 4f}$, $\kappa$, $\lambda$ | contact coupling, $\kappa=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$, $\lambda=2\alpha_\zeta/\pi$ |
| $\Lambda_{\rm UV}$ | cutoff of the dark sector |
| $m_\mho$ | bare mass of the dark spinor |
| $\Sigma(0)$, $\Delta$ | pair amplitude (CJT, HS) |
| $F$ | decay constant of the pair phase and of the axion |
| $M_\zeta$ | zeugon mass |
| $V_{\rm min}$ | condensation energy density |
| $M$ | quasi-particle mass |
| $m_{\rm ax}$, $a$ | axion mass, axion field $a=F\psi$ |
| $\theta_{\rm ax}$ | axion phase: half the difference of the phases of the left-handed and the right-handed parts of the pair condensate |
| $\theta$ | shifted variable $\theta=\pi/2-\theta_{\rm ax}$ |
| $\psi$, $\psi_i$ | $\psi=\theta-\pi/2=-\theta_{\rm ax}$, the axion phase measured from the vacuum; its initial value |
| $m_\sigma$, $\Gamma$ | amplitude-mode mass and width |
| $\tau$ | $m_{\rm ax}t$ |
| $C$, $C_{\rm harm}$ | adiabatic constant and its harmonic value |
| $J_{1/4}$, $\Gamma(5/4)$ | Bessel function and Gamma function |
| $E$ | axion energy in units of $m_{\rm ax}^2F^2$ |
| $H$, $H_0$, $h$ | Hubble rate, its present value, $H_0=100h$ km/s/Mpc |
| $M_{\rm Pl}$, $G_{\rm N}$ | reduced Planck mass, Newton's constant |
| $\rho_{\rm crit}$, $\rho_{\rm DE}$, $\rho_{\rm vac}$ | critical, dark-energy and vacuum energy densities |
| $\Omega$; $\Omega_{\rm m}$, $\Omega_{\rm r}$, $\Omega_{\rm DE}$, $\Omega_c$ | relic density of one species as a fraction of the critical density; density fractions of matter, radiation, dark energy, cold dark matter |
| $n_B$, $n_F$ | numbers of bosonic and fermionic degrees of freedom |
| $\omega_{\mathbf k}$, $\mathbf k$ | mode frequency and three-momentum |
| $w$, $w_0$, $w_a$, $p$, $\rho$ | equation of state, CPL parameters, pressure, energy density |
| $a$ (scale factor) | scale factor of the universe (in Section 5; the axion field is written $a$ only in Section 4) |
| $T$, $T_{\rm d}$, $\xi$, $T_{\rm osc}$ | temperature of the Standard Model, of the dark sector, their ratio, temperature at the start of oscillation |
| $s$, $s_0$, $n$, $Y$, $Y_{\rm eq}$, $x$ | entropy density, its present value, number density, yield, equilibrium yield, $M/T_{\rm d}$ |
| $\langle\sigma v\rangle$, $\sigma_T$, $v$, $R$ | annihilation cross-section times velocity, transfer cross-section, relative velocity, $Mv/M_\zeta$ |
| $N_{\rm eff}$, $\Delta N_{\rm eff}$ | effective number of neutrino species and its excess |
