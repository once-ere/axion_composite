---
title: "What it means that the axion works as dark matter through misalignment"
subtitle: "An explanation for first-year PhD students (PROJECT axion_composite), revision 2: the axion of the one-field model"
date: "2026-12-09"
---

# 0. Revision 2: the axion of the one-field model (read this first)

**What changed.** [Def] Revision 1 of this note (2026-12-08) explained the misalignment mechanism for the axion of a
model with two dark spinor fields, which the author withdrew on 2026-12-09. The model now has one dark spinor field
$\mho$ (Stage 2, revision 9), whose Cooper pairs $D_{\rm L}=\mho_{\rm L}^{\mathsf T}\mathsf E\mho_{\rm L}$ and
$D_{\rm R}=\mho_{\rm R}^{\mathsf T}\mathsf E\mho_{\rm R}$ condense (Stage 3, revision 11) [C:OF-SF]. Its axion is the
combination $\theta_{\rm L}-2\theta_{\rm R}=a/f_a$ of the phases of the two condensates, and its potential comes from the
six-field term, $V_a=m_a^2f_a^2(1-\cos(a/f_a))$, not from a bare mass, which the gauge symmetry excludes (Stage 3,
Section 6.3) [C:OF-COOPER] [Def].

**What stays valid.** [Def] The potential of revision 1, $V=\tfrac14m_{\rm ax}^2F^2(1-\cos2\psi)$ with $a_{\rm ax}=F\psi$, is
exactly the potential of the one-field axion under the dictionary
$$\psi=\tfrac12\,\frac a{f_a},\qquad F=2f_a,\qquad m_{\rm ax}=m_a,\qquad a_{\rm ax}=a ,$$
[Def] because then $\tfrac14m_a^2(2f_a)^2(1-\cos(a/f_a))=V_a$. In both models the physical angle fills one period with one
vacuum [C:OF-COOPER] [Def]. Every statement of Sections 2 and 4 to 8, which concern a field with this potential in an
expanding universe, therefore holds for the one-field axion without change, with $\psi_i=\theta_i/2$.

**What is replaced.** [Def] Sections 1, 3, 9 and 10 also describe the withdrawn two-field model: its bare mass $m_\mho$,
its set A and its numbers. For the one-field model they are replaced by Stage 4, revision 9, Section 3, which gives:

- for $\theta_i=1$ the observed density needs $f_a=3.440\times10^{16}$ GeV at $m_a=2\times10^{-20}$ eV and
  $f_a=1.848\times10^{11}$ GeV at $m_a=100$ eV, hence a cutoff $\Lambda_{\rm UV}=f_a/0.017616$ between $1.05\times10^{13}$ and
  $1.95\times10^{18}$ GeV, below the reduced Planck mass for every mass above the Lyman-alpha bound [C:OF-DMDE];
- the six-field coupling then lies between $8.9\times10^{-91}$ and $7.7\times10^{-37}$, the quality problem of this axion
  [C:OF-DMDE];
- the zeugon and the quasi-particles weigh between $10^{12}$ and $4\times10^{17}$ GeV [C:OF-DMDE], so the axion, far lighter,
  cannot decay into them [Def].

The bare mass $m_\mho$ and the statements tagged CS-, SP-PERIOD and SP-MASSTERM in Sections 1, 3, 9 and 10 belong to the
withdrawn model [Def].

# 1. The remark, and the short answer

The remark that this document explains is

> "Dark matter: the axion works as dark matter through misalignment."

Here *the axion* is the composite axion of this project: the Nambu-Goldstone boson of a superfluid made of pairs of
dark spinors, made slightly massive by the bare mass of the dark spinor (Section 3) [C:SP-ONEBREAK] [C:CS-AXMASS].
*Works as dark matter* means that, under conditions stated in Section 9, this one field passes the tests that the
dark matter of the universe must pass (Section 2), as far as they are computed in this document: it has the observed
density today [C:MS-RELIC] [R:CI-PLANCK]; it behaves as cold, nearly pressureless matter from long before the epoch at
which matter and radiation had equal densities [C:MS-PRESSURE] [C:MS-EXPANSION]; it interacts with ordinary matter
only through gravity [A:AS-NOSM]; it is too light to decay into two of the fermionic quasi-particles of the
superfluid or into two zeugons, the massive particles of the dark sector described in Section 3 (computed for
$\psi_i=1$ and $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, with the mass of the quasi-particles taken as the
pair amplitude at zero momentum, Section 10) [C:MS-DECAY]; and, for the computed angles and masses, it scatters on
itself far too weakly to be seen [C:MS-SIDM] [R:CI-SIDM]. The tests that are NOT COMPUTED here are listed in Section 10.
*Through misalignment* names the mechanism that produces it. In one sentence: the axion field starts, in the whole
observable universe, at rest at a value that differs from the value at the minimum of its potential (it is
*misaligned* with the vacuum) [A:AS-NOTHERM] [A:AS-NOKICK]; while the expansion of the universe is fast, the field
stays there [C:MS-FROZEN]; when the expansion has slowed down enough, the field rolls down and oscillates about the
minimum [C:MS-ONSET]; and an oscillating, spatially uniform field is a crowd of axions at rest whose number per
comoving volume is conserved and whose average pressure tends to zero, which is cold dark matter [C:MS-NUMBER]
[C:MS-PRESSURE].

The argument has seven steps, each of which this document derives and checks.

1. **A misaligned start.** The axion field took one value, the initial angle $\psi_i$, before or during inflation,
   and inflation made this value the same in the whole observable universe [A:AS-NOTHERM]. The vacuum, the minimum of
   the potential, is at $\psi=0$ [Def]; $\psi_i$ is a random angle that the model does not predict, so in general it
   differs from $0$ [A:AS-NOTHERM]. The field starts at rest [A:AS-NOKICK].
2. **Frozen.** While the expansion rate $H$ is much larger than the axion mass $m_{\rm ax}$, the field stays at
   $\psi_i$: the universe is too young for the field to have moved far, and the expansion acts as a friction that
   slows it further [C:MS-FROZEN]. When $H=10\,m_{\rm ax}$ the field has moved by less than $5\times10^{-4}$ of
   $\psi_i$, its energy is almost all potential energy, and its pressure is very nearly minus its energy density: the
   equation of state $w$ differs from $-1$ by $1+w=8.000\times10^{-4}$ for a small angle and by less for the larger
   computed angles, so $w\approx-1$, like a small cosmological constant [C:MS-FROZEN].
3. **Release.** When $H$ has fallen to about $m_{\rm ax}$ the field starts to move; for a small initial angle it first
   passes through the minimum when $H=0.1798\,m_{\rm ax}$, and later for larger angles [C:MS-ONSET].
4. **Cold matter.** Averaged over one oscillation, the pressure of the oscillating field is zero for a quadratic
   potential, by an exact identity derived in Section 7, and for the actual potential it is about the fraction
   $-\psi_{\rm amp}^2/8$ of the energy density (the leading term for a small amplitude), where $\psi_{\rm amp}$ is the
   amplitude of the oscillation, which itself shrinks with time [C:MS-PRESSURE] [C:MS-ANH]. A fluid without pressure
   dilutes as the inverse cube of the scale factor $a_{\rm sf}$, exactly as non-relativistic matter (Section 2) [Def].
5. **A conserved number of axions.** The oscillating uniform field is a condensate of axions with zero momentum, and
   their number per comoving volume stays constant to about one part in a million in the computations [C:MS-NUMBER].
6. **The right amount.** That number is fixed when the oscillation starts; it gives the observed dark-matter density
   $\Omega_ch^2=0.120$ [R:CI-PLANCK] for a decay constant $F=8.933\times10^{12}$ GeV at $m_{\rm ax}=10^{-5}$ eV and
   $\psi_i=1$, and for a decay constant below the reduced Planck mass, for $\psi_i=0.3$, $1$ and $1.5$, at the
   Lyman-alpha bound $2\times10^{-20}$ eV [R:CI-LYA] and at every computed mass above it up to $100$ eV
   [C:MS-RELIC].
7. **Dark, too light to decay, and nearly collisionless.** The axion couples to the Standard Model only through
   gravity [A:AS-NOSM]; its mass is below twice the mass of the fermionic quasi-particles of the superfluid (taken as
   the pair amplitude at zero momentum, $\Sigma(0)$; Section 10) and twice the mass of the zeugon, the thresholds of a
   decay into two of them, by a factor of at least $5.47\times10^{18}$ (for $\psi_i=1$, the superfluid of Section 3
   and $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV), so it cannot decay into two of them [C:MS-DECAY]; and
   its self-scattering cross-section per unit mass, at most $5.49\times10^{-56}$ cm$^2$/g for $\psi_i=0.3$, $1$ and
   $1.5$ and $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, is far below the observational bound of $1$
   cm$^2$/g [C:MS-SIDM] [R:CI-SIDM].

"Works" therefore means: *is a consistent and complete candidate*, under the stated conditions. It does not mean that
observations have identified the dark matter with this axion, and the list of what is NOT COMPUTED (Section 10) says
which further tests the candidate must still pass.

**How to read this document.** Every statement of physics carries a tag in square brackets. $[\mathrm{C}{:}\,X]$
means *computed*: $X$ names a claim whose numbers were produced by programs and checked, most of them in two or three
programming languages (Rust with the CVODE integrator, the Wolfram Language with the IDA integrator, and Python);
$[\mathrm{R}{:}\,X]$ means *cited* from the published literature; $[\mathrm{A}{:}\,X]$ means *assumed*; and [Def]
marks a definition, a convention or a standard textbook derivation that is written out in full where it is used. The
words NOT COMPUTED mark what this document does not compute. Appendix A lists every symbol, and Appendix B the
programs and checks. Natural units are used throughout: the reduced Planck constant, the speed of light and the
Boltzmann constant are set to one, so that masses, energies and temperatures are all measured in electronvolts (eV)
or gigaelectronvolts (GeV) [Def].

# 2. What dark matter must do

The measurements of the cosmic microwave background by the Planck satellite give the density today of all matter, $\Omega_{\rm m}=0.315$, and of the part of it that is not made of atoms, $\Omega_c$, with
$\Omega_ch^2=0.120$ and $h=0.674$, each as a fraction of the critical density defined in test 1 below [R:CI-PLANCK].
So $\Omega_c=0.2642$, the fraction $\Omega_c/\Omega_{\rm m}=0.8386$ of all matter: most of the matter of the universe
is not made of atoms [C:MS-OMEGAC]. A particle that is to be this *dark matter* must pass the following tests [Def].

1. **The right amount.** Its density today, as a fraction $\Omega$ of the critical density
   $\rho_{\rm crit}=3H_0^2M_{\rm Pl}^2$ that makes the universe spatially flat, must be $\Omega_ch^2=0.120\pm0.001$
   [R:CI-PLANCK] (Planck Collaboration, Astronomy and Astrophysics 641, A6 (2020)). Here $H_0=100\,h$ km/s/Mpc is
   the present expansion rate, $h=0.674$ [R:CI-PLANCK], and $M_{\rm Pl}=(8\pi G_{\rm N})^{-1/2}=2.435\times10^{18}$
   GeV is the reduced Planck mass, with $G_{\rm N}$ Newton's constant [R:CI-PDG] (Particle Data Group, Review of
   Particle Physics (2024)).
2. **Cold.** From long before the epoch of matter-radiation equality, when the density of matter overtook that of
   radiation and structures began to grow, the dark matter must have a pressure much smaller than its energy
   density, and its particles must move slowly; otherwise they would stream out of the small structures that are
   observed [Def]. For the axion of this document the onset of the oscillation lies more than $10^4$ times higher in
   temperature than that equality (Section 8) [C:MS-EXPANSION].
3. **Dark.** It must not emit, absorb or scatter light noticeably [Def].
4. **Stable.** Its lifetime must be longer than the age of the universe [Def].
5. **Nearly collisionless.** Its self-scattering cross-section per unit mass must be below
   $1\ \mathrm{cm^2/g}$, the bound from the collision of the two clusters of galaxies of the *Bullet Cluster*
   [R:CI-SIDM] (M. Markevitch et al., Astrophysical Journal 606, 819 (2004)).
6. **Not too light.** A very light boson behaves as a wave whose wavelength smooths out small structures. The
   *Lyman-alpha forest*, the absorption lines of the hydrogen between the galaxies in the spectra of distant quasars,
   shows small structures, and this requires a mass above $2\times10^{-20}$ eV for such *ultralight* dark matter
   [R:CI-LYA] (K. K. Rogers and H. V. Peiris, Physical Review Letters 126, 071302 (2021)).

Why does *pressureless* mean *matter*? A volume that moves with the expansion, a *comoving volume*, grows as
$a_{\rm sf}^3$, where $a_{\rm sf}(t)$ is the scale factor of the universe (Section 4). The energy in it,
$\rho\,a_{\rm sf}^3$ for an energy density $\rho$, changes by the work done by the pressure $p$, as for a gas in a
cylinder: $d(\rho\,a_{\rm sf}^3)=-p\,d(a_{\rm sf}^3)$ [Def]. Expanding the left side,
$a_{\rm sf}^3\,d\rho+3\rho\,a_{\rm sf}^2\,da_{\rm sf}=-3p\,a_{\rm sf}^2\,da_{\rm sf}$, so
$d\rho=-3(\rho+p)\,da_{\rm sf}/a_{\rm sf}$; dividing by $dt$, and, for $p=w\rho$ with a constant $w$, integrating
$d\rho/\rho=-3(1+w)\,da_{\rm sf}/a_{\rm sf}$, gives
$$\frac{d\rho}{dt}=-3H(\rho+p),\qquad \rho\propto a_{\rm sf}^{-3(1+w)}\quad\text{for constant }w,$$
[Def] where $H=\dot a_{\rm sf}/a_{\rm sf}$ is the expansion rate (the dot is the derivative with respect to the time
$t$). For radiation, a gas of massless particles whose energy equals the magnitude of their momentum, the pressure is
one third of the energy density, $w=\tfrac13$, and the formula gives $\rho\propto a_{\rm sf}^{-4}$: the particles are
diluted ($a_{\rm sf}^{-3}$) and their wavelengths are stretched ($a_{\rm sf}^{-1}$) [Def]. A cosmological constant
has $w=-1$, and the formula gives a constant $\rho$ [Def]. Particles at rest carry no momentum and so exert no
pressure: matter at rest has $w=0$, and the formula gives $\rho\propto a_{\rm sf}^{-3}$, because the number of
particles in a comoving volume stays the same and each keeps its rest energy [Def]. *Cold dark matter* is dark matter
with $w=0$ [Def].

# 3. The axion of this model

**The dark sector.** [Def] The *dark spinor* $\mho_j$, $j=1,2$, consists of two species of a four-component fermion
field on M31, flat space-time with one time and three space dimensions. Each of its four components is a complex
Grassmann (anticommuting) field, so the dark spinor is a quantized fermion. It has a *bare mass* $m_\mho$, which may be
zero, and it interacts with itself through the *zeugon* $\mathcal Z_\mu$, the gauge boson of a dark abelian gauge
symmetry $\mathrm U(1)_\zeta$. The dark spinor carries no charge of the Standard Model and couples to the Standard
Model only through gravity [A:AS-NOSM]. The charges it carries under $\mathrm U(1)_\zeta$ and under the global
Peccei-Quinn symmetry $\mathrm U(1)_{\rm PQ}$ below are charges of the dark sector; they are not electric or magnetic
charges and not any charge of the Standard Model [A:AS-NOSM]. The dark spinor is not related to any neutrino field of
the Standard Model [A:AS-NOSM].

**The superfluid.** The zeugon force attracts two dark spinors of different species in the channel of total spin
zero [C:SP-CHANNELS], and the pairs condense into a *superfluid* (computed for one choice of the parameters of the model,
called set A below) [C:CS-SETA]: a state with a nonzero expectation value of a spin-zero bilinear $\mho_1^{\mathsf T}\Gamma_{\rm pair}\mho_2$
of the dark spinors (with a Dirac matrix $\Gamma_{\rm pair}$; the superscript $\mathsf T$ is the transpose), the analogue
of the Cooper pairs of a superconductor [Def]. The pairs have total spin $S=0$
[C:SP-CHANNELS]; of the two spin-zero pairs, the scalar one (even under parity) and the pseudoscalar one (odd), the
scalar one has the lower energy and condenses [C:MA-PARITY] [C:CS-SELS]. The condensate carries charges of two
$\mathrm U(1)$ symmetries, the gauge symmetry $\mathrm U(1)_\zeta$ and the global Peccei-Quinn symmetry
$\mathrm U(1)_{\rm PQ}$, so it breaks both, spontaneously and once: of its two phases, one is absorbed by the zeugon,
which thereby becomes massive (the Higgs mechanism), and the other is a physical field, the Nambu-Goldstone boson of
$\mathrm U(1)_{\rm PQ}$ [C:SP-ONEBREAK] [C:MA-BREAK2], which is massless when the bare mass of the dark spinor is zero
[C:CS-AXMASS]. This Nambu-Goldstone boson is the *axion* [Def]. It is a pseudoscalar: the condensate has a
left-handed part and a right-handed part (pairs of the left-handed and pairs of the right-handed components of the
dark spinors), each with its own phase, and parity exchanges the two parts; the zeugon absorbs the sum of the two
phases, and the axion is their difference, which changes sign under parity [C:MA-AXPAR]. It is composite: the model
contains no elementary scalar field, and the axion is a phase of a bilinear of dark spinors [Def]. Besides the axion
the superfluid has massive excitations: the fermionic *quasi-particles*, dark spinors dressed by the condensate (the
analogue of the Bogoliubov quasi-particles of a superconductor), of mass $M$; the massive zeugon, of mass $M_\zeta$
[C:CS-SETA] [Def]; and the amplitude modes, oscillations of the size of the condensate, whose masses are NOT
COMPUTED in the CJT treatment used here (the Kohn-Sham construction defined below gives one estimate, $1.961$ times its
pair amplitude, which rests on an assumed coefficient of the kinetic term [C:CS-SETA]; Section 10). The superfluid interacts with the rest of the universe only through gravity
[A:AS-NOSM]; inside the dark sector its forces are those carried by the zeugon [Def].

**The axion field and its potential.** [Def] Write the axion field as $a_{\rm ax}(x)=F\,\psi(x)$, where $F$ is the
*axion decay constant*, a mass that measures the size of the condensate, and $\psi$ is the *axion phase*, an angle,
measured from the vacuum (below). Without the bare mass, $\mathrm U(1)_{\rm PQ}$ is a symmetry of the theory and the
axion has no potential: a shift of $\psi$ by a constant costs no energy, and the axion mass is zero [C:MA-BREAK2]
[C:CS-AXMASS]. (The symmetry has an anomaly with the zeugon and an anomaly with gravity [C:SP-ANOMDARK]: loops of
the dark spinors break it in the presence of these fields [Def]. Both are assumed to have no effect, because an abelian gauge
field has no instantons, the field configurations through which an anomaly could create a potential, in flat
space-time, and gravitational instantons are not considered [A:AS-NOINST].) The bare mass breaks $\mathrm U(1)_{\rm PQ}$ explicitly [C:MA-BREAK2]; the lowest term that it allows
in the energy is of second order in the bare mass and has period $\pi$ in $\psi$ [C:SP-MASSTERM]; and for a bare mass
of at most one hundredth of the pair amplitude the energy density of a uniform axion field is, to $1.5\times10^{-5}$
of its height,
$$V(\psi)=\frac{m_{\rm ax}^2F^2}{4}\,\bigl(1-\cos2\psi\bigr)=\frac{m_{\rm ax}^2F^2}{2}\,\sin^2\psi$$
[C:DD-AXSHAPE]. The axion mass $m_{\rm ax}$ is about twice the bare mass of the dark spinor, and it is zero when the
bare mass is zero [C:CS-AXMASS]; the misalignment mechanism therefore needs a nonzero bare mass, because without it
the axion has no potential and nothing pulls the field towards a minimum [C:CS-AXMASS] [C:SP-MASSTERM]. On the
interval $-\pi\le\psi\le\pi$ of Figure 1 the potential has minima at $\psi=0$ and $\psi=\pm\pi$ and maxima at
$\psi=\pm\pi/2$ [Def]. But $\psi$ and $\psi+\pi$ are the same physical state, because the gauge rotation of
$\mathrm U(1)_\zeta$ by the angle $\pi$ relates them [C:SP-PERIOD]: the physical values of $\psi$ fill an interval of
length $\pi$, on which the potential has exactly one minimum, the *vacuum* $\psi=0$ (the same state as $\psi=\pm\pi$),
and one maximum, $\psi=\pi/2$ (the same state as $\psi=-\pi/2$) [C:SP-NDW]. Expanded about the minimum,
$$V=\frac12m_{\rm ax}^2a_{\rm ax}^2+\frac{\lambda_{\rm ax}}{24}\,a_{\rm ax}^4+\dots,\qquad
\lambda_{\rm ax}=-\frac{4m_{\rm ax}^2}{F^2},$$
[C:MS-SIDM] so $m_{\rm ax}$ is the mass of the axion particle, the quanta of small oscillations about the minimum
[Def], and the quartic coupling $\lambda_{\rm ax}$ is negative, which makes the axions attract each other, weakly
(derived in Section 10) [C:MS-SIDM]. In the superfluid computed in this project for the set A of its parameters, the
decay constant is $F=0.04809\,\Lambda_{\rm UV}$ by the method of Cornwall, Jackiw and Tomboulis (CJT), a
self-consistent treatment in which the pair amplitude depends on the momentum, and $0.04813\,\Lambda_{\rm UV}$ and
$0.04630\,\Lambda_{\rm UV}$ by two methods with a pair amplitude that does not depend on the momentum, the
Hubbard-Stratonovich auxiliary field (HS) and a Kohn-Sham construction (KS) [C:CS-SETA]; here $\Lambda_{\rm UV}$ is
the momentum cutoff of the theory of the dark sector, and this document uses the CJT values [Def]. The dark spinor
carries no colour, so the axion has no coupling to gluons and is not the axion of quantum chromodynamics; it is an
axion-like particle of a dark Peccei-Quinn symmetry [C:SP-NOQCD].

![The potential of the axion, $V/(m_{\rm ax}^2F^2)=(1-\cos2\psi)/4$ [C:DD-AXSHAPE] [C:SP-MASSTERM], with its harmonic approximation $\psi^2/2$ (dashed) [Def]. The minima at $\psi=0$ and $\psi=\pm\pi$ are one and the same vacuum, because $\psi$ and $\psi+\pi$ are related by the gauge rotation of $\mathrm U(1)_\zeta$ by $\pi$ [C:SP-PERIOD] [C:SP-NDW]; the points mark the three initial angles $\psi_i=0.3$, $1$ and $1.5$ that this document uses as examples [Def].](../figures/misalign/fig_ms_potential.pdf)

# 4. The equation of motion of a uniform field in an expanding universe

**The expanding universe.** [Def] In a spatially flat, homogeneous and isotropic universe the physical distance
between two points with fixed coordinates $\mathbf x$ (comoving points) grows in proportion to the scale factor
$a_{\rm sf}(t)$, and $H=\dot a_{\rm sf}/a_{\rm sf}$ is the expansion rate (the Hubble rate). The Friedmann equation relates $H$ to the total energy density
$\rho_{\rm tot}$,
$$3M_{\rm Pl}^2H^2=\rho_{\rm tot}.$$
[Def] When radiation dominates, $\rho_{\rm tot}\propto a_{\rm sf}^{-4}$ gives $H\propto a_{\rm sf}^{-2}$, that is
$\dot a_{\rm sf}\propto a_{\rm sf}^{-1}$; then $d(a_{\rm sf}^2)/dt=2a_{\rm sf}\dot a_{\rm sf}$ is constant, so
$a_{\rm sf}\propto t^{1/2}$ (with $a_{\rm sf}=0$ at $t=0$) and $H=\dot a_{\rm sf}/a_{\rm sf}=1/(2t)$ [Def]. When
matter dominates, $\rho_{\rm tot}\propto a_{\rm sf}^{-3}$ gives $\dot a_{\rm sf}\propto a_{\rm sf}^{-1/2}$; then
$d(a_{\rm sf}^{3/2})/dt=\tfrac32a_{\rm sf}^{1/2}\dot a_{\rm sf}$ is constant, so $a_{\rm sf}\propto t^{2/3}$ and
$H=2/(3t)$ [Def]. The axion starts to oscillate in the radiation era (Section 8) [C:MS-EXPANSION].

**The field equation.** [Def] For a field that is the same everywhere, $a_{\rm ax}(t)$, the action of a comoving volume
of unit coordinate size is $\int dt\,a_{\rm sf}^3\bigl[\tfrac12\dot a_{\rm ax}^2-V\bigr]$, because the physical volume is
$a_{\rm sf}^3$ and a uniform field has no gradient energy. The Euler-Lagrange equation
$\tfrac{d}{dt}(a_{\rm sf}^3\dot a_{\rm ax})=-a_{\rm sf}^3\,dV/da_{\rm ax}$ is
$$\ddot a_{\rm ax}+3H\dot a_{\rm ax}+\frac{dV}{da_{\rm ax}}=0 .$$
[Def] This is the equation of a ball rolling in the potential $V$ with a friction coefficient $3H$: the *Hubble
friction*. The energy density and the pressure of the uniform field are
$$\rho_{\rm ax}=\tfrac12\dot a_{\rm ax}^2+V,\qquad p_{\rm ax}=\tfrac12\dot a_{\rm ax}^2-V,$$
[Def] the kinetic energy entering both with the same sign and the potential energy with opposite signs. Differentiating
$\rho_{\rm ax}$ and using the field equation gives
$\dot\rho_{\rm ax}=\dot a_{\rm ax}(\ddot a_{\rm ax}+dV/da_{\rm ax})=-3H\dot a_{\rm ax}^2=-3H(\rho_{\rm ax}+p_{\rm ax})$,
which is the law of Section 2: the field is a fluid whose equation of state $w=p_{\rm ax}/\rho_{\rm ax}$ changes with
time [Def].

**Dimensionless form.** [Def] Measure time by the *oscillation clock* $\tau=m_{\rm ax}t$, write a prime for $d/d\tau$,
and write $3Ht=\gamma_{\rm H}$, a constant in each era: $\gamma_{\rm H}=\tfrac32$ in the radiation era and
$\gamma_{\rm H}=2$ in the matter era. Since $a_{\rm sf}^3\propto t^{\gamma_{\rm H}}$, the comoving volume grows as
$\tau^{\gamma_{\rm H}}$. With $a_{\rm ax}=F\psi$ and $dV/da_{\rm ax}=\tfrac12m_{\rm ax}^2F\sin2\psi$ the field equation
becomes
$$\psi''+\frac{\gamma_{\rm H}}{\tau}\,\psi'+\tfrac12\sin2\psi=0,\qquad \psi(0)=\psi_i,\quad \psi'(0)=0 .$$
[Def] The field starts at rest because no rotation of the axion field, and so no Peccei-Quinn charge, survives from
earlier epochs [A:AS-NOKICK]. In the radiation era $H/m_{\rm ax}=1/(2\tau)$: the clock reads $\tau=\tfrac12$
when $H=m_{\rm ax}$, and $\tau=0.05$ when $H=10\,m_{\rm ax}$ [Def]. The energy density, the pressure and the
equation of state in units of $m_{\rm ax}^2F^2$ are
$$E_{\rm ax}=\frac{\rho_{\rm ax}}{m_{\rm ax}^2F^2}=\tfrac12\psi'^2+\tfrac12\sin^2\psi,\qquad
P_{\rm ax}=\frac{p_{\rm ax}}{m_{\rm ax}^2F^2}=\tfrac12\psi'^2-\tfrac12\sin^2\psi,\qquad w=\frac{P_{\rm ax}}{E_{\rm ax}} .$$
[Def] The decay constant divides out of the field equation, because both terms that contain the field,
$\ddot a_{\rm ax}+3H\dot a_{\rm ax}=F(\ddot\psi+3H\dot\psi)$ and $dV/da_{\rm ax}=\tfrac12m_{\rm ax}^2F\sin2\psi$, are
proportional to $F$; dividing by $m_{\rm ax}^2F$ leaves an equation whose only scale is the axion mass, through
$\tau$ [Def]. So the *shape* of the history is the same for every $m_{\rm ax}$ and $F$; the masses enter only when the
history is placed in the thermal history of the universe (Section 8) [Def].

**At its release the axion does not drive the expansion.** When the field is released, the expansion rate in the
equation above is set by the radiation of the Standard Model; the axion feels it through gravity, and its own energy is
far too small to change it [C:MS-EXPANSION]. (Much later, after matter-radiation equality, the axion, as the dark
matter, is most of the matter that then sets the expansion [C:MS-RELIC] [C:MS-OMEGAC]; by then it has long been cold
matter, Section 7.)
[Def] When $H=m_{\rm ax}$ the total density is $3M_{\rm Pl}^2m_{\rm ax}^2$ and the axion density is at most
$m_{\rm ax}^2F^2E_{\rm ax}(0)$, so its share is $F^2E_{\rm ax}(0)/(3M_{\rm Pl}^2)$. With the decay constants of
Section 8 this share is at most $3.41\times10^{-5}$ for $\psi_i=0.3$, $1$ and $1.5$, at the Lyman-alpha bound
$2\times10^{-20}$ eV and at each of the $101$ computed masses above it up to $100$ eV: negligible [C:MS-EXPANSION].

**How the equation was solved.** The equation was integrated by two independent programs: one in Rust with CVODE, an
adaptive backward-differentiation integrator for stiff equations, and one in the Wolfram Language with IDA, an
adaptive integrator for differential-algebraic equations; both start from the series of Section 5 at
$\tau=10^{-3}$ and use relative tolerances of $10^{-12}$, and the quantity that an exact identity of Section 7
conserves stays constant along both computed solutions to better than $4\times10^{-8}$ [C:MS-PRESSURE]. The two agree with each other to
$5.4\times10^{-9}$ in the constant that sets the relic density [C:MS-NUMBER]. A third program, in Python, checks the
exact formulas without integrating any equation (Appendix B) [C:MS-ANH].

# 5. Stage 1: the frozen field

At early times, $\tau\ll1$, the friction coefficient $\gamma_{\rm H}/\tau=3H/m_{\rm ax}$ is much larger than $1$, the
angular frequency of small oscillations in the clock $\tau$ [Def]. Inserting $\psi=\psi_i+c_2\tau^2+c_4\tau^4+\dots$
into the field equation and expanding $\sin2\psi$ about $\psi_i$, the powers $\tau^0$ and $\tau^2$ give
$$c_2=-\frac{\sin2\psi_i}{4(1+\gamma_{\rm H})},\qquad c_4=\frac{\sin4\psi_i}{8(1+\gamma_{\rm H})(12+4\gamma_{\rm H})},$$
[C:MS-FROZEN] that is, in the radiation era,
$$\psi=\psi_i-\frac{\sin2\psi_i}{10}\,\tau^2+\frac{\sin4\psi_i}{360}\,\tau^4+O(\tau^6) .$$
[C:MS-FROZEN] For the power $\tau^0$ the derivation is short: with $\psi=\psi_i+c_2\tau^2$ the acceleration is
$\psi''=2c_2$ and the friction term is $(\gamma_{\rm H}/\tau)\,2c_2\tau=2\gamma_{\rm H}c_2$, so
$2c_2(1+\gamma_{\rm H})=-\tfrac12\sin2\psi_i$ [Def]. The integrated solutions agree with this series to
$2.8\times10^{-10}$ of $\psi_i$ at $\tau=0.05$ and $0.1$ [C:MS-FROZEN]. Without friction ($\gamma_{\rm H}=0$) the field
would fall from rest under the constant force $-\tfrac12\sin2\psi_i$ and move by $-\tfrac14\sin2\psi_i\,\tau^2$; the
friction reduces this creep by the factor $1+\gamma_{\rm H}=\tfrac52$ in the radiation era [C:MS-FROZEN]. Either way
the field has moved by an amount proportional to $\tau^2=(m_{\rm ax}/2H)^2$: while $H\gg m_{\rm ax}$ the universe is
much younger than the period of an oscillation, and the field has had too little time to move far [Def].

The table gives the fraction $1-\psi/\psi_i$ by which the field has moved, and the deviation $1+w$ of the equation of
state from $-1$, at the moments when $H=10\,m_{\rm ax}$, $5\,m_{\rm ax}$ and $m_{\rm ax}$ [C:MS-FROZEN].

| $\psi_i$ | $1-\psi/\psi_i$ at $H/m_{\rm ax}=10,\ 5,\ 1$ | $1+w$ at $H/m_{\rm ax}=10,\ 5,\ 1$ |
|:--|:--|:--|
| $10^{-4}$ | $4.999\times10^{-4}$, $1.999\times10^{-3}$, $4.931\times10^{-2}$ | $8.000\times10^{-4}$, $3.201\times10^{-3}$, $8.035\times10^{-2}$ |
| $0.5$ | $4.207\times10^{-4}$, $1.682\times10^{-3}$, $4.175\times10^{-2}$ | $6.162\times10^{-4}$, $2.466\times10^{-3}$, $6.259\times10^{-2}$ |
| $1$ | $2.273\times10^{-4}$, $9.095\times10^{-4}$, $2.286\times10^{-2}$ | $2.336\times10^{-4}$, $9.357\times10^{-4}$, $2.431\times10^{-2}$ |
| $1.5$ | $2.352\times10^{-5}$, $9.413\times10^{-5}$, $2.385\times10^{-3}$ | $4.005\times10^{-6}$, $1.605\times10^{-5}$, $4.230\times10^{-4}$ |

Even when $H=m_{\rm ax}$, the field has moved by less than five per cent of its initial value [C:MS-FROZEN]. During
this stage almost all of the energy is potential energy, $E_{\rm ax}\approx\tfrac12\sin^2\psi_i$, and the pressure is
almost exactly minus the energy density [C:MS-FROZEN]. A frozen field is therefore *not* matter: its energy density
stays nearly constant ($w\approx-1$ in the law of Section 2) while that of the radiation falls as $a_{\rm sf}^{-4}$,
like a tiny cosmological constant [C:MS-FROZEN]. This is the stage that gives the mechanism its name: the field is
*misaligned*, stored at a value $\psi_i$ away from the vacuum, with the energy
$V(\psi_i)=\tfrac12m_{\rm ax}^2F^2\sin^2\psi_i$ per unit volume [Def].

**Worked example 1 (how frozen is frozen).** For a small angle, $c_2=-\psi_i/5$ in the radiation era, so
$\psi'=-\tfrac25\psi_i\tau$ and $1+w\approx\psi'^2/(\tfrac12\psi^2)\approx\tfrac{8}{25}\tau^2$ [Def]. At $H=10\,m_{\rm ax}$,
$\tau=0.05$ gives $1+w=8.0\times10^{-4}$, the value in the first row of the table [C:MS-FROZEN].

# 6. Stage 2: the release, when the expansion rate falls to the axion mass

**The exact solution for small angles.** [Def] For $\psi_i\ll1$ the force $\tfrac12\sin2\psi$ is $\psi$, and the
equation $\psi''+(\gamma_{\rm H}/\tau)\psi'+\psi=0$ is linear. The substitution $\psi=\tau^{-\nu_{\rm B}}f_{\rm B}(\tau)$
with $\nu_{\rm B}=(\gamma_{\rm H}-1)/2$ turns it into Bessel's equation
$f_{\rm B}''+f_{\rm B}'/\tau+(1-\nu_{\rm B}^2/\tau^2)f_{\rm B}=0$, whose solution regular at $\tau=0$ is the Bessel
function $J_{\nu_{\rm B}}(\tau)$. Since $J_{\nu_{\rm B}}(\tau)\to(\tau/2)^{\nu_{\rm B}}/\Gamma(\nu_{\rm B}+1)$ as
$\tau\to0$, where
$\Gamma$ is Euler's Gamma function, the solution with $\psi(0)=\psi_i$ is
$$\psi=\psi_i\,\Gamma(\tfrac54)\,\bigl(\tfrac\tau2\bigr)^{-1/4}J_{1/4}(\tau)\quad\text{(radiation era)},\qquad
\psi=\psi_i\,\frac{\sin\tau}{\tau}\quad\text{(matter era)} .$$
[C:MS-BESSEL] Inserting these functions into the equation leaves zero (checked symbolically), their power series
$1-\tau^2/5+\tau^4/90-\tau^6/3510+\dots$ and $1-\tau^2/6+\tau^4/120-\tau^6/5040+\dots$ follow from the recursion
$c_{2n}=-c_{2n-2}/\bigl(2n(2n-1+\gamma_{\rm H})\bigr)$ with exact fractions, and both integrated solutions at
$\psi_i=10^{-4}$ agree with the Bessel solution to $2.2\times10^{-9}$ of $\psi_i$ for $\tau\le40$ [C:MS-BESSEL].

**When does the field move?** The first time the field passes through the minimum, $\tau_1$, is the first zero of
$J_{1/4}$, $\tau_1=2.7808877240$, for a small angle; then $H/m_{\rm ax}=1/(2\tau_1)=0.1798$ [C:MS-ONSET]. The usual
statement that "the field starts to oscillate when $H\approx m_{\rm ax}$" is a rule of thumb for this moment; this
document uses it only as a convention: the temperature $T_{\rm osc}$ is defined by $H(T_{\rm osc})=m_{\rm ax}$ [Def].
The results are the same for any other choice of this reference moment, because the relic density uses the ratio of
the number of axions to the entropy of the plasma (Section 8), and after the release both densities fall as $T^3$:
the number density as $\tau^{-3/2}\propto H^{3/2}\propto T^3$ [C:MS-NUMBER], and the entropy density as $T^3$, as
long as $g_*$ and $g_{*s}$ do not change [A:AS-GCONST]. The constant $C_N$ of Section 7 is computed from the full
solution, so no approximation of the release, such as a sudden start of the oscillation at $T_{\rm osc}$, enters it
[C:MS-NUMBER].

For larger angles the release comes later [C:MS-ONSET]:

| $\psi_i$ | $10^{-4}$ | $0.3$ | $0.5$ | $1$ | $1.3$ | $1.5$ |
|:--|:--|:--|:--|:--|:--|:--|
| $\tau_1$ | $2.780888$ | $2.822747$ | $2.901581$ | $3.375347$ | $4.112880$ | $5.575642$ |
| $H/m_{\rm ax}$ at $\tau_1$ | $0.17980$ | $0.17713$ | $0.17232$ | $0.14813$ | $0.12157$ | $0.08968$ |

The Rust and Wolfram values of $\tau_1$ agree to $3.1\times10^{-7}$ [C:MS-ONSET]. The reason for the delay is the
shape of the potential: the force $\tfrac12\sin2\psi$ is weaker than the force $\psi$ of the parabola, and near the top
of the potential, $\psi=\pi/2=1.5708$, it is very weak: at $\psi_i=1.5$ it is $\tfrac12\sin3=0.0706$, against $1.5$ for
the parabola [C:MS-ONSET]. A field released near the top waits longer before it rolls [C:MS-ONSET]. Figure 2 shows the
release for three angles; the open circles are the exact small-angle solution.

![The axion phase $\psi/\psi_i$ against the clock $\tau=m_{\rm ax}t$ (lower axis) and the expansion rate $H/m_{\rm ax}=1/(2\tau)$ (upper axis) in the radiation era, for $\psi_i=10^{-4}$, $1$ and $1.5$ [C:MS-BESSEL] [C:MS-ONSET]. The field is frozen while $H\gg m_{\rm ax}$ and starts to move as $H$ approaches $m_{\rm ax}$ [C:MS-FROZEN] (the dashed line marks $H=m_{\rm ax}$, $\tau=\tfrac12$, the reference moment that defines $T_{\rm osc}$ [Def]); it first passes through the minimum later, at $H/m_{\rm ax}=0.180$, $0.148$ and $0.090$ for the three angles [C:MS-ONSET], and then oscillates with a shrinking amplitude; the open circles are the exact solution $\Gamma(5/4)(\tau/2)^{-1/4}J_{1/4}(\tau)$ [C:MS-BESSEL] [C:MS-ONSET].](../figures/misalign/fig_ms_field.pdf)

**The late-time behaviour of the small-angle solution.** For large $\tau$ the Bessel function approaches
$J_{1/4}(\tau)\approx\sqrt{2/(\pi\tau)}\cos(\tau-3\pi/8)$; for $50\le\tau\le2000$ the error of this form is at most
$0.074802\,\tau^{-3/2}$, and the computed coefficient, $0.0748017$, equals $(3/32)\sqrt{2/\pi}$, the size of the next
term of the asymptotic expansion of $J_{1/4}$, to the six digits computed [C:MS-BESSEL]. So
$$\psi\approx\psi_i\,\Gamma(\tfrac54)\,2^{1/4}\sqrt{\tfrac2\pi}\;\tau^{-3/4}\cos\bigl(\tau-\tfrac{3\pi}8\bigr),$$
and for $50\le\tau\le650$ the integrated solutions at $\psi_i=10^{-4}$ differ from this form by at most
$0.08064\,\psi_i\tau^{-7/4}$, close to $0.08063\,\psi_i\tau^{-7/4}$, the fraction $(3/32)/\tau$ of its amplitude
[C:MS-BESSEL]. The field oscillates with angular frequency one in $\tau$, that is
$m_{\rm ax}$ in $t$, and its amplitude falls as $\tau^{-3/4}$ [C:MS-BESSEL], that is as $a_{\rm sf}^{-3/2}$, because
$a_{\rm sf}\propto t^{1/2}\propto\tau^{1/2}$ in the radiation era (Section 4) [Def]. The energy of a harmonic
oscillation is half the square of the amplitude, so $E_{\rm ax}$ falls as $a_{\rm sf}^{-3}$ [Def], and
$$C_{\rm harm}\equiv\lim_{\tau\to\infty}\tau^{3/2}\langle E_{\rm ax}\rangle=\psi_i^2\,\Gamma(\tfrac54)^2\,\frac{\sqrt2}{\pi}
=0.3698343899\,\psi_i^2,$$
[C:MS-NUMBER] where $\langle\cdot\rangle$ is the average over an oscillation [Def]. In the matter era the same reasoning
with $\sin\tau/\tau$ gives $\tau^2\langle E_{\rm ax}\rangle\to\psi_i^2/2$ [C:MS-MATTER].

# 7. Stage 3: the oscillation is cold matter

This section shows why the oscillating field is matter. Averaged over an oscillation, its pressure is zero for a
quadratic potential and, for the actual potential, about the fraction $-\psi_{\rm amp}^2/8$ of its energy density,
which tends to zero as the amplitude shrinks (Section 7.1, Section 7.2 and Section 7.3) [C:MS-PRESSURE] [C:MS-ANH];
and it consists of a conserved number of axions (Section 7.4 and Section 7.5) [C:MS-NUMBER], which are at rest because
the field is uniform (Section 7.5) [Def].

## 7.1 The virial theorem of classical mechanics

[Def] Consider first an oscillation without friction in the quadratic potential $\tfrac12\psi^2$, that is
$\psi''=-\psi$. Then $\tfrac{d}{d\tau}(\psi\psi')=\psi'^2+\psi\psi''=\psi'^2-\psi^2$. Over one period the
derivative of a periodic function averages to $0$, so $\langle\psi'^2\rangle=\langle\psi^2\rangle$: the average kinetic
energy $\tfrac12\langle\psi'^2\rangle$ equals the average potential energy $\tfrac12\langle\psi^2\rangle$. This is the
*virial theorem* of classical mechanics for a harmonic oscillator; for a general potential the same two steps, with
$\psi''$ equal to minus the derivative of the potential with respect to $\psi$, give twice the average kinetic energy
equal to the average of $\psi$ times that derivative [Def]. Since
the pressure is the kinetic minus the potential energy (Section 4), a field oscillating without friction in a quadratic
potential has zero average pressure [C:MS-PRESSURE].

## 7.2 An exact identity that includes the expansion

The argument of Section 7.1 ignores the friction and the slow decrease of the amplitude. An exact version exists. Let
$V_1(\psi)=\tfrac12\sin^2\psi$ be the potential in units of $m_{\rm ax}^2F^2$, so that the field equation is
$\psi''+(\gamma_{\rm H}/\tau)\psi'+dV_1/d\psi=0$, and define the *virial remainder*
$$r_{\rm vir}(\psi)=\tfrac12\psi\,\frac{dV_1}{d\psi}-V_1(\psi)=\tfrac14\psi\sin2\psi-\tfrac12\sin^2\psi .$$
[Def] Then, along every solution of the field equation,
$$\tau^{\gamma_{\rm H}}P_{\rm ax}=\frac12\,\frac{d}{d\tau}\Bigl(\tau^{\gamma_{\rm H}}\,\psi\,\psi'\Bigr)+\tau^{\gamma_{\rm H}}\,r_{\rm vir}(\psi).$$
[C:MS-PRESSURE] *Proof.* The derivative is
$\tfrac{d}{d\tau}(\tau^{\gamma_{\rm H}}\psi\psi')=\gamma_{\rm H}\tau^{\gamma_{\rm H}-1}\psi\psi'+\tau^{\gamma_{\rm H}}(\psi'^2+\psi\psi'')$,
and the field equation replaces $\tau^{\gamma_{\rm H}}\psi\psi''$ by
$-\gamma_{\rm H}\tau^{\gamma_{\rm H}-1}\psi\psi'-\tau^{\gamma_{\rm H}}\psi\,dV_1/d\psi$; the friction terms cancel,
leaving $\tau^{\gamma_{\rm H}}(\psi'^2-\psi\,dV_1/d\psi)$. Half of this plus $\tau^{\gamma_{\rm H}}r_{\rm vir}$ is
$\tau^{\gamma_{\rm H}}(\tfrac12\psi'^2-V_1)=\tau^{\gamma_{\rm H}}P_{\rm ax}$ [Def]. The identity was also verified
symbolically, and both integrators keep the conserved combination that it implies constant to better than
$4\times10^{-8}$ [C:MS-PRESSURE].

**Consequence.** [Def] Integrate the identity between two times $\tau_<$ and $\tau_>$ at which $\psi=0$ (two passages
through the minimum). The total derivative contributes $\tfrac12[\tau^{\gamma_{\rm H}}\psi\psi']$ at the ends, and
$\psi=0$ there, so
$$\langle w\rangle\equiv\frac{\int_{\tau_<}^{\tau_>}\tau^{\gamma_{\rm H}}P_{\rm ax}\,d\tau}{\int_{\tau_<}^{\tau_>}\tau^{\gamma_{\rm H}}E_{\rm ax}\,d\tau}
=\frac{\int_{\tau_<}^{\tau_>}\tau^{\gamma_{\rm H}}\,r_{\rm vir}(\psi)\,d\tau}{\int_{\tau_<}^{\tau_>}\tau^{\gamma_{\rm H}}E_{\rm ax}\,d\tau}$$
[C:MS-PRESSURE] *exactly*, with the expansion included. The weight $\tau^{\gamma_{\rm H}}\propto a_{\rm sf}^3$
(Section 4) makes $\langle w\rangle$ the ratio of the pressure to the energy of the matter in a comoving volume
[Def]. For a quadratic potential
$V_1=\tfrac12\psi^2$ the remainder is $r_{\rm vir}=\tfrac12\psi^2-\tfrac12\psi^2$, identically, so the average pressure
of a field oscillating in a quadratic potential is zero in an expanding universe too [C:MS-PRESSURE].

## 7.3 The actual potential: a small negative pressure that disappears

For the potential $\tfrac12\sin^2\psi$ the remainder follows from the power series
$\tfrac14\psi\sin2\psi=\tfrac12\psi^2-\tfrac13\psi^4+\tfrac1{15}\psi^6-\tfrac2{315}\psi^8+\dots$ and
$\tfrac12\sin^2\psi=\tfrac12\psi^2-\tfrac16\psi^4+\tfrac1{45}\psi^6-\tfrac1{630}\psi^8+\dots$, whose difference is
$$r_{\rm vir}=-\frac{\psi^4}{6}+\frac{2\psi^6}{45}-\frac{\psi^8}{210}+\dots$$
[C:MS-ANH]. For an oscillation $\psi\approx\psi_{\rm amp}\cos\tau$ the averages
$\langle\psi^4\rangle=\tfrac38\psi_{\rm amp}^4$ and $\langle E_{\rm ax}\rangle\approx\tfrac12\psi_{\rm amp}^2$ give
$$\langle w\rangle\approx-\frac{\psi_{\rm amp}^2}{8}\;\longrightarrow\;0\quad\text{as the amplitude shrinks}$$
[C:MS-ANH]. The pressure is slightly negative, because the potential is flatter than the parabola [C:MS-ANH]
[C:MS-PRESSURE], and it tends to zero as the amplitude shrinks: at leading order in the amplitude the oscillation is
harmonic, and its energy, $\tfrac12\psi_{\rm amp}^2$, falls as $a_{\rm sf}^{-3}$, so that
$\psi_{\rm amp}^2\propto a_{\rm sf}^{-3}$ (Section 6) [C:MS-BESSEL] [C:MS-NUMBER]. The averages over whole
oscillations computed by the Rust program, in three windows of the clock, are [C:MS-PRESSURE]:

| $\psi_i$ | $\langle w\rangle$, $100<\tau<150$ | $\langle w\rangle$, $300<\tau<350$ | $\langle w\rangle$, $550<\tau<650$ | $\psi_{\rm amp}$ near $\tau=600$ |
|:--|:--|:--|:--|:--|
| $10^{-4}$ | $-1.5\times10^{-11}$ | $-2.8\times10^{-12}$ | $-4.2\times10^{-12}$ | $7.083\times10^{-7}$ |
| $0.3$ | $-6.372\times10^{-6}$ | $-1.469\times10^{-6}$ | $-5.838\times10^{-7}$ | $2.157\times10^{-3}$ |
| $0.5$ | $-1.867\times10^{-5}$ | $-4.309\times10^{-6}$ | $-1.719\times10^{-6}$ | $3.709\times10^{-3}$ |
| $1$ | $-1.003\times10^{-4}$ | $-2.325\times10^{-5}$ | $-9.329\times10^{-6}$ | $8.621\times10^{-3}$ |
| $1.3$ | $-2.500\times10^{-4}$ | $-5.882\times10^{-5}$ | $-2.349\times10^{-5}$ | $1.368\times10^{-2}$ |
| $1.5$ | $-6.372\times10^{-4}$ | $-1.475\times10^{-4}$ | $-5.918\times10^{-5}$ | $2.171\times10^{-2}$ |

For $\psi_i=10^{-4}$ the computed averages are of order $10^{-11}$ or smaller and depend on the integrator (in the
last window the Wolfram program gives $+4.0\times10^{-12}$): they are zero within the accuracy of the integration, as
the identity predicts for an oscillation that is practically harmonic [C:MS-PRESSURE]. For the larger angles the
averages agree with the right-hand side of the identity to $5\times10^{-6}$ and with the leading form
$-\psi_{\rm amp}^2/8$ to better than one per cent; the IDA and CVODE values agree to $7\times10^{-5}$
[C:MS-PRESSURE]. Figure 3(a) shows $w$ at each instant and averaged over each half-period.

**The exact anharmonic oscillation.** Without friction, multiplying the field equation $\psi''+\tfrac12\sin2\psi=0$
by $2$ shows that the doubled angle obeys $(2\psi)''+\sin(2\psi)=0$, the equation of a pendulum [Def]. Its period is
$4K_{\rm ell}$ and its angular frequency in units of $m_{\rm ax}$ is $\omega_{\rm osc}=\pi/(2K_{\rm ell})$
[C:MS-ANH], with the complete elliptic integrals
$$K_{\rm ell}=\int_0^{\pi/2}\frac{d\vartheta}{\sqrt{1-\sin^2\psi_{\rm amp}\sin^2\vartheta}},\qquad
E_{\rm ell}=\int_0^{\pi/2}\sqrt{1-\sin^2\psi_{\rm amp}\sin^2\vartheta}\;d\vartheta .$$
[Def] The *action* of one oscillation, $I_{\rm act}=\oint\psi'\,d\psi$, follows from energy conservation,
$\psi'^2=\sin^2\psi_{\rm amp}-\sin^2\psi$, and the substitution $\sin\psi=\sin\psi_{\rm amp}\sin\vartheta$:
$$I_{\rm act}=4\Bigl[E_{\rm ell}-\cos^2\psi_{\rm amp}\,K_{\rm ell}\Bigr],\qquad
\langle\psi'^2\rangle=\frac{I_{\rm act}\,\omega_{\rm osc}}{2\pi},\qquad
\langle w\rangle=\frac{\langle\psi'^2\rangle}{E_{\rm ax}}-1,\quad E_{\rm ax}=\tfrac12\sin^2\psi_{\rm amp}.$$
[C:MS-ANH] Expanded in the amplitude these give $\omega_{\rm osc}=1-\psi_{\rm amp}^2/4+\dots$ and
$\langle w\rangle=-\psi_{\rm amp}^2/8+\dots$; the exact values and the leading terms agree to $2\times10^{-5}$ at
$\psi_{\rm amp}=0.01$, and the exact $\langle w\rangle$ at the amplitude of the last window agrees with the integrated
averages of the table to $4.2\times10^{-3}$ [C:MS-ANH]. The measured spacing of the zeros also contains a small effect
of the expansion, $\omega_{\rm osc}\approx\pi/(2K_{\rm ell})+\tfrac{3}{32}\tau^{-2}$, from the asymptotic expansion of
the zeros of $J_{1/4}$; with it, the measured frequencies agree with the exact ones to $4.2\times10^{-3}$ of
$1-\omega_{\rm osc}$ [C:MS-ANH].

## 7.4 The energy per comoving volume becomes constant

[Def] Multiply the energy by the comoving volume, which grows as $\tau^{\gamma_{\rm H}}$: by the product rule and the
field equation in the form $\psi''+\tfrac12\sin2\psi=-(\gamma_{\rm H}/\tau)\psi'$,
$$\frac{d}{d\tau}\bigl(\tau^{\gamma_{\rm H}}E_{\rm ax}\bigr)=\gamma_{\rm H}\tau^{\gamma_{\rm H}-1}E_{\rm ax}
+\tau^{\gamma_{\rm H}}\psi'\bigl(\psi''+\tfrac12\sin2\psi\bigr)
=\gamma_{\rm H}\tau^{\gamma_{\rm H}-1}\bigl(E_{\rm ax}-\psi'^2\bigr)=-\gamma_{\rm H}\,\tau^{\gamma_{\rm H}-1}P_{\rm ax},$$
[Def] since $E_{\rm ax}-\psi'^2=-P_{\rm ax}$. This is the law $d(\rho\,a_{\rm sf}^3)=-p\,d(a_{\rm sf}^3)$ of Section 2,
with $a_{\rm sf}^3\propto\tau^{\gamma_{\rm H}}$: the energy in a comoving volume changes only through the work of the
pressure [Def]. While the field is frozen ($P_{\rm ax}\approx-E_{\rm ax}$) it grows as $\tau^{\gamma_{\rm H}}$
[C:MS-FROZEN], and as the average pressure tends to zero it tends to a constant [C:MS-PRESSURE] [C:MS-NUMBER]. The
*energy constant* $C_E=\langle\tau^{3/2}E_{\rm ax}\rangle$, averaged over whole oscillations, changes by at most
$8.9\times10^{-5}$ between the windows $300<\tau<350$ and $550<\tau<650$ for all six initial angles of Section 6
(Figure 3(b)) [C:MS-NUMBER]; it tends to the number constant $C_N$ of Section 7.5 as the amplitude shrinks, because
$n_{\rm ax}m_{\rm ax}/\rho_{\rm ax}=1+\psi_{\rm amp}^2/8+\dots$ (Section 7.5) [C:MS-ANH]. For $\psi_i=10^{-4}$ it equals
the exact value $C_{\rm harm}$ to $2.6\times10^{-7}$ [C:MS-NUMBER].

![(a) The equation of state $w$ of the field for $\psi_i=1$ at each instant (line) and averaged over each half-period (squares): $w\approx-1$ while the field is frozen; once it oscillates, $w$ swings between $-1$ and $+1$ and its average is close to $0$. (b) The energy per comoving volume, $\tau^{3/2}E_{\rm ax}$, divided by the number constant $C_N$, the value that it approaches at late times (Section 7.5), for $\psi_i=10^{-4}$, $1$ and $1.5$: it grows as $\tau^{3/2}$ while the field is frozen and becomes nearly constant, as for cold matter, once the field oscillates [C:MS-FROZEN] [C:MS-PRESSURE] [C:MS-NUMBER].](../figures/misalign/fig_ms_eos.pdf)

## 7.5 A conserved number of axions at rest

**The adiabatic invariant.** [Def] When the frequency of an oscillator changes slowly compared with its period, its
energy is not conserved but its action, the area that its orbit encloses in phase space (the plane of the coordinate
and its canonical momentum), is: it is an *adiabatic invariant* of classical mechanics. Here the canonical momentum
of the field in a comoving volume is proportional to $\tau^{\gamma_{\rm H}}\psi'$, so the adiabatic invariant is
$\tau^{\gamma_{\rm H}}I_{\rm act}$; that it is constant here is checked below [C:MS-NUMBER].

**The number of axions.** [Def] In quantum mechanics the number of quanta of an oscillator is its action divided by
$2\pi$ (in the natural units of this document); for a harmonic oscillator this is the energy divided by the angular
frequency. Applied to the uniform field, whose
physical frequency is $m_{\rm ax}\omega_{\rm osc}$, the number density of axions is
$$n_{\rm ax}=m_{\rm ax}F^2\,\frac{\langle\psi'^2\rangle}{\omega_{\rm osc}}=m_{\rm ax}F^2\,\frac{I_{\rm act}}{2\pi},\qquad
C_N\equiv\lim_{\tau\to\infty}\frac{\tau^{\gamma_{\rm H}}n_{\rm ax}}{m_{\rm ax}F^2}=\lim_{\tau\to\infty}\frac{\langle\tau^{\gamma_{\rm H}}\psi'^2\rangle}{\omega_{\rm osc}} .$$
[Def] In the harmonic limit $\langle\psi'^2\rangle=E_{\rm ax}$ and $\omega_{\rm osc}=1$, so $n_{\rm ax}=\rho_{\rm ax}/m_{\rm ax}$:
each axion carries its rest energy $m_{\rm ax}$ [Def]. For the actual potential, the exact formulas of Section 7.3 give
$n_{\rm ax}m_{\rm ax}/\rho_{\rm ax}=1+\psi_{\rm amp}^2/8+\dots$, a small binding effect of the attractive
self-interaction that disappears as the amplitude shrinks [C:MS-ANH].

**The computed number is conserved.** Between the windows $300<\tau<350$ and $550<\tau<650$ the number constant $C_N$
changes by at most $1.3\times10^{-6}$ for all six initial angles, while the energy constant $C_E$ still changes by up
to $8.9\times10^{-5}$ (at $\psi_i=1.5$, as its anharmonic part $\psi_{\rm amp}^2/8$ decays); for $\psi_i=10^{-4}$, $C_N$
equals $C_{\rm harm}$ to $5.2\times10^{-7}$, and IDA and CVODE give the same $C_N$ to $5.4\times10^{-9}$
[C:MS-NUMBER]. The number of axions per comoving volume is therefore the quantity that the oscillation conserves, to
$1.3\times10^{-6}$ in the computed windows [C:MS-NUMBER], and it is the quantity from which Section 8 computes the
relic density [C:MS-RELIC].

**Why "at rest", and why "cold".** [Def] A field that is the same everywhere contains only the Fourier mode of zero
wave vector. Quantized, that mode is an oscillator whose quanta are axions of zero momentum, that is, axions at rest,
and a classical oscillation of it is a coherent state of these quanta, a Bose-Einstein condensate of axions at rest
[Def]. Particles at rest exert no pressure and dilute as $a_{\rm sf}^{-3}$ (Section 2) [Def], and the computed field
does the same: its average pressure tends to zero and its number per comoving volume is constant [C:MS-PRESSURE]
[C:MS-NUMBER]. This is the precise sense in which the oscillating misaligned field is *cold dark matter*: not because
it was ever in thermal equilibrium at a low temperature, but because it was produced as a coherent, uniform field
[Def]. The small momenta that the fluctuations of the field during inflation add are NOT COMPUTED.

**The anharmonic factor.** [Def] Define the anharmonic factor $C_N/C_{\rm harm}$: how much more number a field
released from $\psi_i$ carries than the harmonic estimate. The table gives the computed values [C:MS-ANHFAC]:

| $\psi_i$ | $C_N$ | $C_N/C_{\rm harm}$ |
|:--|:--|:--|
| $10^{-4}$ | $3.69834\times10^{-9}$ | $1.00000$ |
| $0.3$ | $3.42920\times10^{-2}$ | $1.03025$ |
| $0.5$ | $1.00635\times10^{-1}$ | $1.08843$ |
| $1$ | $5.44732\times10^{-1}$ | $1.47291$ |
| $1.3$ | $1.37518$ | $2.20021$ |
| $1.5$ | $3.45613$ | $4.15337$ |

The computed factor grows steeply towards the top of the potential [C:MS-ANHFAC], although the initial energy
$\tfrac12\sin^2\psi_i$ is smaller than the harmonic value $\tfrac12\psi_i^2$ [Def]. Two effects act in its favour.
The release comes later there [C:MS-ONSET], and until it comes the energy in a comoving volume keeps growing as
$\tau^{3/2}$ (Section 7.4) [C:MS-FROZEN]. And near the top the oscillation is slower, because $K_{\rm ell}$ grows
without bound as $\psi_{\rm amp}$ approaches $\pi/2$, so that $\omega_{\rm osc}=\pi/(2K_{\rm ell})$ falls towards
zero [Def]; a slower oscillation of a given energy carries more axions, $n_{\rm ax}=m_{\rm ax}F^2\langle\psi'^2\rangle/\omega_{\rm osc}$
[C:MS-ANH]. How the factor divides between these two effects is NOT COMPUTED.

**The matter era.** In the matter era ($\gamma_{\rm H}=2$) the small-angle solution is $\psi_i\sin\tau/\tau$, with
first zero $\pi$ and $\tau^2\langle E_{\rm ax}\rangle\to\psi_i^2/2$; the number constant is conserved there too, to
$5.2\times10^{-9}$ between the windows $300<\tau<350$ and $550<\tau<650$ for $\psi_i=10^{-4}$, $1$ and $1.5$, and
the average equation of state in the last window is $-6.013\times10^{-7}$ for $\psi_i=1$ and $-5.388\times10^{-6}$ for
$\psi_i=1.5$ [C:MS-MATTER]. So in the matter era too, for the three computed angles $\psi_i=10^{-4}$, $1$ and
$1.5$, the number per comoving volume is conserved and the average pressure in the last window is small
[C:MS-MATTER]; the other results of this section were computed for the radiation era only.

# 8. The relic density today

**From the number per comoving volume to the density today.** After the release, the number of axions in a comoving
volume is constant (Section 7.5) [C:MS-NUMBER]. The entropy of the Standard Model plasma in a comoving volume is also
constant, because the plasma stays in thermal equilibrium as it expands and nothing produces entropy in it
[A:AS-ADIAB]. [Def] Let $T$ be the temperature of the plasma, and $g_*$, $g_{*s}$ the effective numbers of
relativistic degrees of freedom for the energy and for the entropy (bosons count one per state and fermions seven
eighths). The energy density of the plasma is $(\pi^2/30)\,g_*T^4$ and its entropy density is
$s=(2\pi^2/45)\,g_{*s}T^3$; the Friedmann equation of Section 4 then gives the expansion rate in the radiation era,
$H=\sqrt{\pi^2g_*/90}\;T^2/M_{\rm Pl}$ [Def]. Therefore $n_{\rm ax}/s$ is constant after the release [C:MS-NUMBER]
[A:AS-ADIAB], and the density today is $\rho_{\rm ax,0}=m_{\rm ax}(n_{\rm ax}/s)\,s_0$ [Def].

**The number at the release.** [Def] In the radiation era $\tau=m_{\rm ax}t=m_{\rm ax}/(2H)$, so the late-time law
$n_{\rm ax}=m_{\rm ax}F^2C_N\tau^{-3/2}$ reads
$$n_{\rm ax}=m_{\rm ax}F^2C_N\Bigl(\frac{2H}{m_{\rm ax}}\Bigr)^{3/2},\qquad
\frac{n_{\rm ax}}{s}=\frac{2^{3/2}\,m_{\rm ax}F^2C_N}{s(T_{\rm osc})},\qquad
\Omega_{\rm ax}h^2=\frac{m_{\rm ax}\,(n_{\rm ax}/s)\,s_0}{\rho_{\rm crit}/h^2}.$$
[Def] The second form evaluates the constant ratio at $T_{\rm osc}$, where $H=m_{\rm ax}$ and $\tau=\tfrac12$. This is
legitimate if $g_*$ and $g_{*s}$ do not change while the field is released, so that $a_{\rm sf}\propto t^{1/2}$ there
[A:AS-GCONST]; the constant $C_N$, computed from the full solution, then contains the whole history of the
release, with no approximation of the release itself, and its computed value is constant to $1.3\times10^{-6}$ between
the windows of Section 7.5 [C:MS-NUMBER]. The inputs are the entropy density today $s_0=2891.2\ \mathrm{cm^{-3}}$ and
$\rho_{\rm crit}/h^2=1.05375\times10^{-5}\ \mathrm{GeV\,cm^{-3}}$ [R:CI-PDG]; the values $g_*=3.36$ and $g_{*s}=3.91$
after the annihilation of electrons and positrons, which hold today; and the plateau values $10.75$, $17.25$,
$61.75$, $75.75$, $86.25$, $96.25$ and $106.75$ at higher temperatures, where all species share one temperature and so
$g_{*s}=g_*$ [R:CI-GSTAR] (E. W. Kolb and M. S. Turner, *The Early Universe*, Addison-Wesley (1990)). The programs
join these values by the smooth steps $\tfrac12[1+\tanh(\ln(T/T_{\rm step})/0.25)]$, placed by choice at
$T_{\rm step}=0.3$ MeV and $0.12$, $0.2$, $0.6$, $1.5$, $20$ and $45$ GeV [Def].

**The neutrinos in $g_*$ and $g_{*s}$.** [Def] Before the electrons and positrons annihilate, they (four states,
fermions) and the photons (two states) share one temperature, and the entropy of this plasma counts
$2+\tfrac78\cdot4=\tfrac{11}2$ effective states; the neutrinos, which interact more weakly, are taken to have
decoupled already, all at once (*instant decoupling*), and they keep $a_{\rm sf}T$ constant on their own. The
annihilation hands the entropy of the electrons and positrons to the photons alone, which count $2$ states, so that
afterwards $a_{\rm sf}T$ of the photons is larger by the factor $(11/4)^{1/3}$: the neutrinos are then colder than the
photons by the factor $(4/11)^{1/3}$. With three species of neutrinos (two states each), $g_*=2+\tfrac78\cdot6\cdot(4/11)^{4/3}=3.363$ and
$g_{*s}=2+\tfrac78\cdot6\cdot\tfrac4{11}=\tfrac{43}{11}=3.909$, the cited values $3.36$ and $3.91$ to two decimals, and
$(2\pi^2/45)\,\tfrac{43}{11}\,T_0^3$, with the photon temperature today $T_0$ given below, equals the cited $s_0$ to
$3\times10^{-5}$ [C:MS-GSTAR]. The energy
density of the neutrinos defines the effective number of neutrino species $N_{\rm eff}$:
$g_*=2+\tfrac78\cdot2N_{\rm eff}\,(4/11)^{4/3}$ after the annihilation, so that instant decoupling gives
$N_{\rm eff}=3$ [Def]. The value of the Standard Model, $N_{\rm eff}=3.044$, comes from a calculation in which the
decoupling is not instant [R:CI-NEFFSM]; it is used below for the epoch of equality, and it gives $g_*=3.383$
[C:MS-GSTAR]. With this $g_*$ in place of $3.36$ below the first step of $g_*$ (and $g_{*s}$ kept at $3.91$), the
decay constants of the table below would be lower by at most $2.514\times10^{-3}$ of their value, at the Lyman-alpha
bound, $2\times10^{-20}$ eV, whose
$T_{\rm osc}$ of about $9\times10^{-6}$ GeV lies far below the first step at $0.3$ MeV, and by less than $10^{-9}$ of
their value for $m_{\rm ax}\ge10^{-15}$ eV [C:MS-GSTAR]. This document keeps the cited values $3.36$ and $3.91$ [Def].

**The decay constant that gives all of the dark matter.** Setting $\Omega_{\rm ax}h^2=0.120$ [R:CI-PLANCK] and solving
for $F$ gives the following decay constants, in GeV [C:MS-RELIC]:

| $m_{\rm ax}$ | $T_{\rm osc}$ (GeV) | $g_*$ at $T_{\rm osc}$ | $F$, $\psi_i=0.3$ | $F$, $\psi_i=1$ | $F$, $\psi_i=1.5$ |
|:--|:--|:--|:--|:--|:--|
| $2\times10^{-20}$ eV | $8.9571\times10^{-6}$ | $3.360$ | $1.1787\times10^{17}$ | $2.9575\times10^{16}$ | $1.1741\times10^{16}$ |
| $10^{-5}$ eV | $84.375$ | $106.682$ | $3.5602\times10^{13}$ | $8.9326\times10^{12}$ | $3.5463\times10^{12}$ |
| $1$ eV | $2.6677\times10^{4}$ | $106.750$ | $2.0022\times10^{12}$ | $5.0236\times10^{11}$ | $1.9944\times10^{11}$ |
| $100$ eV | $2.6677\times10^{5}$ | $106.750$ | $6.3315\times10^{11}$ | $1.5886\times10^{11}$ | $6.3068\times10^{10}$ |

The Python program reproduces every entry of the table to the five digits printed [C:MS-RELIC]. On a scan of $121$
masses from $10^{-24}$ eV to $100$ eV the Wolfram program, with its own integration (IDA), reproduces the decay
constants of the Rust program (CVODE) to $3\times10^{-9}$, and the Python program, with the constants $C_N$ of the Rust
program, to $5\times10^{-13}$ [C:MS-RELIC]. $F$ decreases as the mass grows [C:MS-RELIC]. For all three angles it
stays below the reduced Planck mass at the Lyman-alpha bound and at each of the $101$ scanned masses above it up to
$100$ eV: the largest value is $4.84\times10^{-2}\,M_{\rm Pl}$, at the bound itself for $\psi_i=0.3$, and the largest
over the scanned masses alone is $4.75\times10^{-2}\,M_{\rm Pl}$, at the first of them, $2.15\times10^{-20}$ eV
[C:MS-RELIC]. Where $g_*$ and $g_{*s}$ do not change, the formulas above give a simple scaling [Def]: the condition
$H=m_{\rm ax}$ gives $T_{\rm osc}\propto(m_{\rm ax}M_{\rm Pl})^{1/2}$, so $s(T_{\rm osc})\propto T_{\rm osc}^3\propto
m_{\rm ax}^{3/2}$, and $\Omega_{\rm ax}\propto m_{\rm ax}\cdot m_{\rm ax}F^2C_N/m_{\rm ax}^{3/2}=m_{\rm ax}^{1/2}F^2C_N$;
holding $\Omega_{\rm ax}$ fixed gives $F\propto m_{\rm ax}^{-1/4}C_N^{-1/2}$ [Def]. The table follows it: between $1$
and $100$ eV, where $g_*=106.750$ at both masses, the decay constant falls by the factor $100^{-1/4}=0.3162$
[C:MS-RELIC].

**Worked example 2 (one entry of the table by hand).** Take $m_{\rm ax}=10^{-5}$ eV $=10^{-14}$ GeV and $\psi_i=1$
[C:MS-RELIC]. The condition $H=m_{\rm ax}$ with $g_*=106.682$ gives
$T_{\rm osc}=\bigl[m_{\rm ax}M_{\rm Pl}/\sqrt{\pi^2g_*/90}\bigr]^{1/2}=84.375$ GeV [C:MS-RELIC]. Then
$n_{\rm ax}/F^2=2^{3/2}m_{\rm ax}C_N=1.5407\times10^{-14}$ GeV with $C_N=0.544732$ (Section 7.5) [C:MS-ANHFAC],
and, with $g_{*s}=106.682$,
$s=(2\pi^2/45)\,g_{*s}T_{\rm osc}^3=2.8109\times10^7\ \mathrm{GeV^3}$ [C:MS-RELIC]. With
$s_0/(\rho_{\rm crit}/h^2)=2.7437\times10^{8}\ \mathrm{GeV^{-1}}$ (the units $\mathrm{cm^{-3}}$ cancel),
$\Omega_{\rm ax}h^2=1.5039\times10^{-27}\,(F/\mathrm{GeV})^2$, which equals $0.120$ for $F=8.9326\times10^{12}$ GeV
[C:MS-RELIC].

**When the oscillation starts, compared with equality.** Matter and radiation had equal densities at the scale factor
$a_{\rm eq}=\Omega_{\rm r}/\Omega_{\rm m}=2.9227\times10^{-4}$, with $\Omega_{\rm m}=0.315$ [R:CI-PLANCK] and the
radiation density $\Omega_{\rm r}=9.2065\times10^{-5}$ of photons and of $N_{\rm eff}=3.044$ species of neutrinos
[R:CI-NEFFSM] (J. J. Bennett, G. Buldgen, P. F. de Salas, M. Drewes, S. Gariazzo, S. Pastor and Y. Y. Y. Wong, Journal
of Cosmology and Astroparticle Physics 04 (2021) 073) [C:MS-EXPANSION]. The temperature then was $T_{\rm eq}=T_0/a_{\rm eq}=0.80359$ eV, with the photon
temperature today $T_0=2.7255$ K [R:CI-PDG] [C:MS-EXPANSION]. Even at the Lyman-alpha bound the release happens at
$T_{\rm osc}=8.9571\times10^3$ eV $=11146\,T_{\rm eq}$, deep in the radiation era [C:MS-EXPANSION]. So, when
structures start to grow, the axion has long been cold matter, a condensate of axions at rest whose average pressure
tends to zero and whose number per comoving volume is conserved [C:MS-EXPANSION] [C:MS-PRESSURE] [C:MS-NUMBER]: this is
test 2 of Section 2 (Figure 4(b)), except for the small momenta that the fluctuations of the field during inflation
add, which are NOT COMPUTED (Section 7.5).

![(a) The decay constant $F$ that makes the axion all of the dark matter, $\Omega h^2=0.120$, against the axion mass, for $\psi_i=0.3$, $1$ and $1.5$ [C:MS-RELIC]; the shaded region is excluded by the Lyman-alpha forest, and the dashed horizontal line is the reduced Planck mass. (b) The temperature $T_{\rm osc}$ at which $H=m_{\rm ax}$, against the temperature $T_{\rm eq}=0.80$ eV of matter-radiation equality [C:MS-RELIC] [C:MS-EXPANSION].](../figures/misalign/fig_ms_relic.pdf)

**What this fixes in the dark sector.** The bare mass $m_\mho$ of the dark spinor and the cutoff $\Lambda_{\rm UV}$
are free parameters of the model [Def]. The axion mass is set by the bare mass [C:CS-AXMASS], and the decay constant
by the cutoff [C:CS-SETA]; requiring the axion to be the dark matter fixes one combination of the two for each initial
angle [C:MS-RELIC]. With $F=0.04809\,\Lambda_{\rm UV}$ [C:CS-SETA] and $\psi_i=1$, the cutoff is $\Lambda_{\rm UV}=6.1494\times10^{17}$, $1.8573\times10^{14}$, $1.0445\times10^{13}$ and
$3.3031\times10^{12}$ GeV at $m_{\rm ax}=2\times10^{-20}$, $10^{-5}$, $1$ and $100$ eV [C:MS-DECAY].

# 9. The conditions under which the statement holds

The remark is true under the following conditions; each is either assumed (tag A) or computed (tag C).

1. **The pre-inflation case.** *Inflation* is a period of accelerated expansion before the hot early universe, which
   stretched one causally connected region beyond the present horizon [Def]. The axion field took its value before
   or during inflation, and the Peccei-Quinn symmetry was never restored afterwards [A:AS-NOTHERM]. The assumption is
   stated as a bound on the dark sector: it was never in thermal equilibrium at a dark temperature above $M/154$,
   where $M$ is the mass of the fermionic quasi-particles of the superfluid. Above that temperature the zeugons, which
   are stable, would be produced thermally and, unless they annihilate, would leave more than the observed density of
   dark matter [A:AS-NOTHERM]. The assumption also excludes the case in which the symmetry breaks after inflation:
   restoring the Peccei-Quinn symmetry would need a dark temperature at which the condensate dissolves, and the
   assumption takes this critical temperature to lie above $M/154$ [A:AS-NOTHERM]. The critical temperature, the relic
   density of thermal zeugons and their annihilation are NOT COMPUTED in this document. Then one value
   $\psi_i$ fills the observable universe [A:AS-NOTHERM], and the field settles into the same vacuum everywhere,
   because the potential has only one vacuum [C:SP-NDW]; so no domain walls, sheets that would separate regions in
   different states of the field, form inside the observable universe [A:AS-NOTHERM] [C:SP-NDW]. The value $\psi_i$ is not predicted: it is
   a random angle [A:AS-NOTHERM], and the decay constant needed for the dark matter depends on it (Section 8)
   [C:MS-RELIC].
2. **A start at rest.** No rotation of the axion field survives from earlier epochs [A:AS-NOKICK]. A start with a
   velocity, *kinetic misalignment*, is NOT COMPUTED.
3. **A mass that does not depend on the temperature.** The condensate, and with it the axion mass, exists long before
   the release, and the mass does not change with the temperature [A:AS-TINDEP].
4. **Constant degrees of freedom during the release.** The numbers $g_*$ and $g_{*s}$ do not change while the field is
   released [A:AS-GCONST].
5. **Only gravity connects the dark and the visible sectors.** [A:AS-NOSM]
6. **A Peccei-Quinn symmetry of high quality.** The bare mass is the only explicit breaking of $\mathrm U(1)_{\rm PQ}$:
   other operators that change the Peccei-Quinn charge are absent or tiny [A:AS-PQQUAL], and the anomalies of the
   symmetry with the zeugon and with gravity have no effect [A:AS-NOINST].
7. **A spectator during the release.** The axion's share of the energy density at the release is negligible, so it
   does not change the expansion rate [C:MS-EXPANSION].

# 10. Interactions, stability, and what is not computed

**Self-interaction.** Expanded in powers of $a_{\rm ax}$, the potential of Section 3 is
$V=\tfrac12m_{\rm ax}^2a_{\rm ax}^2+\tfrac1{24}\lambda_{\rm ax}a_{\rm ax}^4+\dots$ with the quartic coupling
$\lambda_{\rm ax}=-4m_{\rm ax}^2/F^2$ [C:MS-SIDM]. The potential is even in $a_{\rm ax}$: the coefficients of the odd
powers vanish, which the Python and Wolfram programs compute, so there is no cubic coupling [C:MS-SIDM].

*Why a negative quartic coupling means attraction.* [Def] Axions that move slowly make a field that oscillates with
the angular frequency $m_{\rm ax}$ and an amplitude that changes slowly; write it
$a_{\rm ax}=(\mathcal B e^{-im_{\rm ax}t}+\mathcal B^*e^{im_{\rm ax}t})/\sqrt{2m_{\rm ax}}$, where the star is the
complex conjugate. Averaged over an oscillation, the energy density of the quadratic part of $V$ and of the kinetic
energy is $m_{\rm ax}|\mathcal B|^2$, so $n_{\rm ax}=|\mathcal B|^2$ is the number density of the axions. In the
fourth power of $\mathcal B e^{-im_{\rm ax}t}+\mathcal B^*e^{im_{\rm ax}t}$ only the six terms with two factors
$e^{-im_{\rm ax}t}$ and two factors $e^{im_{\rm ax}t}$ survive the average, each equal to $|\mathcal B|^4$, so
$$\langle a_{\rm ax}^4\rangle=\frac{6|\mathcal B|^4}{4m_{\rm ax}^2}=\frac32\,\frac{n_{\rm ax}^2}{m_{\rm ax}^2},\qquad
\frac{\lambda_{\rm ax}}{24}\,\langle a_{\rm ax}^4\rangle=\frac{\lambda_{\rm ax}n_{\rm ax}^2}{16m_{\rm ax}^2}=-\frac{n_{\rm ax}^2}{4F^2}$$
[C:MS-SIDM]. This energy is negative and grows in magnitude as the axions crowd together, so the axions lower their
energy by coming closer: their self-interaction is attractive, and weak, because it is suppressed by $F^2$ [Def].

**Self-scattering.** [Def] At tree level the quartic term $\tfrac1{24}\lambda_{\rm ax}a_{\rm ax}^4$ of $V$ enters
the Lagrangian with a minus sign, and its $4!=24$ ways of attaching four axions cancel the $\tfrac1{24}$, so the
amplitude of the scattering of two axions is $-\lambda_{\rm ax}$. For the elastic scattering of two particles of equal
mass, the cross-section per unit solid angle in the centre-of-mass frame is the square of the amplitude divided by
$64\pi^2$ times the square of the total energy; at threshold the total energy is $2m_{\rm ax}$, so the cross-section
per unit solid angle is $\lambda_{\rm ax}^2/(256\pi^2m_{\rm ax}^2)$. Integrating over all directions (the solid angle
$4\pi$) and dividing by $2$, because the two axions of the final state are identical, gives
$$\sigma_{\rm self}=\frac{\lambda_{\rm ax}^2}{128\pi m_{\rm ax}^2},\qquad
\frac{\sigma_{\rm self}}{m_{\rm ax}}=\frac{m_{\rm ax}}{8\pi F^4},$$
[C:MS-SIDM] the second form with $\lambda_{\rm ax}=-4m_{\rm ax}^2/F^2$. With
the decay constants of Section 8 its largest value, for $\psi_i=0.3$, $1$ and $1.5$ and
$2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, is $5.49\times10^{-56}\ \mathrm{cm^2/g}$, more than fifty
orders of magnitude below the bound $1\ \mathrm{cm^2/g}$ [C:MS-SIDM] [R:CI-SIDM]. The axion dark matter is effectively collisionless [C:MS-SIDM]. Scattering through the exchange
of zeugons or of the amplitude modes of the superfluid is NOT COMPUTED.

**Stability.** [Def] A particle at rest can decay into two particles of mass $M$ only if its mass is at least $2M$;
for a decay of the axion into two quasi-particles or two zeugons the thresholds are $2M$ and $2M_\zeta$. In the
superfluid of set A, by the CJT method, $M_\zeta=0.082756\,\Lambda_{\rm UV}$ for the zeugon, and
$M=0.232825\,\Lambda_{\rm UV}$ for the fermionic quasi-particles, where $M$ is taken as $\Sigma(0)$, the pair
amplitude of the CJT method at zero momentum [C:CS-SETA] [C:MS-DECAY]. With these values the ratios
$m_{\rm ax}/(2M)$ and $m_{\rm ax}/(2M_\zeta)$ are at most $1.83\times10^{-19}$ for $\psi_i=1$ and
$2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV: the axion mass is below both thresholds by a factor of at least
$5.47\times10^{18}$, so a decay of the axion into two of them is forbidden by energy conservation [C:MS-DECAY]. The
pole mass of the CJT quasi-particle, which differs from $\Sigma(0)$ because the pair amplitude depends on the
momentum, is NOT COMPUTED; the two methods with a constant pair amplitude give $0.1992\,\Lambda_{\rm UV}$ (HS) and
$0.1869\,\Lambda_{\rm UV}$ (KS) for it [C:CS-SETA]. The axion's only link to the Standard Model is gravity
[A:AS-NOSM]. A decay into two gravitons, and the masses of the amplitude
modes of the superfluid (the oscillations of the size of the condensate; Section 3 gives the one Kohn-Sham estimate)
with a decay into them, are NOT COMPUTED in this document.

**Not computed.** The following questions belong to a complete test of the candidate and are NOT COMPUTED in this
document:

* the isocurvature perturbations that the quantum fluctuations of the axion field during inflation produce, and the
  bound they put on the expansion rate during inflation;
* the growth of perturbations of the axion field, its effective pressure on small scales (the wave nature that the
  Lyman-alpha bound tests is cited, not computed), and the formation of structures;
* the classical effects of the attractive self-interaction, such as bound clumps of axions (*axion stars*);
* kinetic misalignment; a start closer to the top of the potential than the largest initial angle computed here;
* scattering through the exchange of zeugons or amplitude modes; the decay into gravitons; the masses of the
  amplitude modes and a decay into them;
* a population of axions from a thermal dark sector, which the conditions of Section 9 exclude above $M/154$ but not
  below; the critical temperature at which the condensate dissolves;
* the change of $g_*$ during the release, which assumption AS-GCONST sets aside.

# 11. Summary: the meaning of the remark

"The axion works as dark matter through misalignment" means the following chain, each link of which is derived
above, and computed or, where it is marked A, assumed (Section 9).

1. The axion field starts uniform and at rest at an angle $\psi_i$ away from the vacuum [A:AS-NOTHERM] [A:AS-NOKICK].
2. It stays frozen while $H\gg m_{\rm ax}$, because the universe is too young for it to move far and the Hubble
   friction slows it further; it then has $w\approx-1$ [C:MS-FROZEN].
3. It is released when $H$ falls to about $m_{\rm ax}$, first crossing the vacuum at $H=0.1798\,m_{\rm ax}$ for small
   angles and later for larger ones [C:MS-ONSET].
4. Its average pressure is zero for a quadratic potential, by an exact identity, and about $-\psi_{\rm amp}^2/8$ of
   its energy (the leading term in the amplitude) for the actual potential, which tends to zero [C:MS-PRESSURE]
   [C:MS-ANH].
5. It is a condensate of axions at rest whose number per comoving volume is conserved, so its density falls as
   $a_{\rm sf}^{-3}$: cold dark matter [C:MS-NUMBER] [C:MS-PRESSURE] [C:MS-MATTER].
6. The conserved number gives $\Omega h^2=0.120$ for a decay constant below the reduced Planck mass, for
   $\psi_i=0.3$, $1$ and $1.5$, at the Lyman-alpha bound $2\times10^{-20}$ eV and at every computed mass above it up
   to $100$ eV [C:MS-RELIC].
7. The axion is dark, too light to decay into two quasi-particles or two zeugons (computed for $\psi_i=1$ and
   $2\times10^{-20}\ \mathrm{eV}\le m_{\rm ax}\le100$ eV, with the mass of the quasi-particles taken as $\Sigma(0)$),
   and effectively collisionless [A:AS-NOSM] [C:MS-DECAY] [C:MS-SIDM].

# Appendix A. Symbols

Every symbol used in this document, with its one meaning [Def].

| symbol | meaning |
|:--|:--|
| $\mho_j$, $j=1,2$ | the two species of the dark spinor, a four-component fermion field with complex Grassmann components |
| $m_\mho$ | the bare mass of the dark spinor (it may be zero) |
| $\mathcal Z_\mu$ | the zeugon, the gauge boson of the dark gauge symmetry $\mathrm U(1)_\zeta$ |
| $\mathrm U(1)_\zeta$, $\mathrm U(1)_{\rm PQ}$ | the dark gauge symmetry; the global Peccei-Quinn symmetry of the dark sector |
| $\Gamma_{\rm pair}$ | the Dirac matrix of the spin-zero pair $\mho_1^{\mathsf T}\Gamma_{\rm pair}\mho_2$ |
| $S$ | the total spin of a pair ($S=0$ in the superfluid [C:SP-CHANNELS]) |
| $M$, $M_\zeta$ | the mass of the fermionic quasi-particles of the superfluid (in the numbers of this document taken as $\Sigma(0)$); the mass of the zeugon |
| $\Sigma(0)$ | the pair amplitude of the CJT method at zero momentum |
| CJT, HS, KS | the three methods of computing the superfluid: Cornwall-Jackiw-Tomboulis, Hubbard-Stratonovich, Kohn-Sham |
| $\Lambda_{\rm UV}$ | the momentum cutoff of the theory of the dark sector |
| $a_{\rm ax}$ | the axion field |
| $F$ | the axion decay constant |
| $\psi$, $\psi_i$ | the axion phase $a_{\rm ax}/F$, measured from the vacuum ($\psi$ and $\psi+\pi$ are the same state [C:SP-PERIOD]); its initial value |
| $\psi_{\rm amp}$ | the amplitude of the oscillation of $\psi$ |
| $m_{\rm ax}$ | the axion mass |
| $V$, $V_1$ | the axion potential; the same in units of $m_{\rm ax}^2F^2$, $V_1=\tfrac12\sin^2\psi$ |
| $\lambda_{\rm ax}$ | the quartic self-coupling of the axion: $24$ times the coefficient of $a_{\rm ax}^4$ in $V$ |
| $\mathcal B$, $\mathcal B^*$ | the slowly changing complex amplitude of the field of slow axions, $\lvert\mathcal B\rvert^2=n_{\rm ax}$; its complex conjugate |
| $\sigma_{\rm self}$ | the cross-section of the scattering of two axions at threshold |
| $t$, $\tau$ | cosmic time; the oscillation clock $m_{\rm ax}t$ |
| $'$ , $\dot{}$ | derivative with respect to $\tau$; derivative with respect to $t$ |
| $a_{\rm sf}$ | the scale factor of the universe |
| $H$, $H_0$, $h$ | the expansion rate $\dot a_{\rm sf}/a_{\rm sf}$; its present value; $H_0=100h$ km/s/Mpc |
| $\gamma_{\rm H}$ | $3Ht$: $\tfrac32$ in the radiation era, $2$ in the matter era |
| $M_{\rm Pl}$, $G_{\rm N}$ | the reduced Planck mass $(8\pi G_{\rm N})^{-1/2}$; Newton's constant |
| $\rho$, $p$, $w$ | energy density, pressure and equation of state $p/\rho$ of a fluid |
| $\rho_{\rm ax}$, $p_{\rm ax}$ | energy density and pressure of the axion field |
| $E_{\rm ax}$, $P_{\rm ax}$ | $\rho_{\rm ax}$ and $p_{\rm ax}$ in units of $m_{\rm ax}^2F^2$ |
| $\langle\cdot\rangle$ | the average over one oscillation, or over the whole oscillations of a window |
| $\langle w\rangle$ | the average equation of state over whole oscillations, weighted by $a_{\rm sf}^3$ |
| $\rho_{\rm tot}$, $\rho_{\rm crit}$ | the total energy density; the critical density $3H_0^2M_{\rm Pl}^2$ |
| $r_{\rm vir}$ | the virial remainder $\tfrac12\psi\,dV_1/d\psi-V_1$ |
| $c_2$, $c_4$, $c_{2n}$, $n$ | coefficients of the power series of $\psi$ in $\tau$; the counting index $n=1,2,\dots$ of that series |
| $\nu_{\rm B}$ | the order $(\gamma_{\rm H}-1)/2$ of the Bessel function |
| $J_{\nu_{\rm B}}$, $\Gamma(\cdot)$ | the Bessel function of the first kind of order $\nu_{\rm B}$; Euler's Gamma function |
| $f_{\rm B}$ | the function $\tau^{\nu_{\rm B}}\psi$ in the derivation of the Bessel solution |
| $\tau_1$ | the first time at which $\psi=0$ |
| $\tau_<$, $\tau_>$ | two times at which $\psi=0$, bounding an average |
| $K_{\rm ell}$, $E_{\rm ell}$, $\vartheta$ | complete elliptic integrals of the first and second kind with modulus $\sin\psi_{\rm amp}$; their integration variable |
| $\omega_{\rm osc}$ | the angular frequency of the oscillation in units of $m_{\rm ax}$ |
| $I_{\rm act}$ | the action $\oint\psi'd\psi$ of one oscillation |
| $n_{\rm ax}$ | the number density of axions |
| $C_{\rm harm}$, $C_E$, $C_N$ | the harmonic constant, $\lim\tau^{3/2}\langle E_{\rm ax}\rangle$ for the small-angle solution of Section 6; the energy constant $\langle\tau^{3/2}E_{\rm ax}\rangle$; the number constant $\lim\tau^{\gamma_{\rm H}}n_{\rm ax}/(m_{\rm ax}F^2)$ |
| $T$, $T_{\rm osc}$, $T_{\rm eq}$, $T_0$, $T_{\rm step}$ | the temperature of the Standard-Model plasma; its value when $H=m_{\rm ax}$; at matter-radiation equality; of the photons today; of a step of $g_*$ |
| $g_*$, $g_{*s}$ | the effective numbers of relativistic degrees of freedom of the Standard Model, for energy and for entropy |
| $s$, $s_0$ | the entropy density of the Standard Model; its value today |
| $\Omega$, $\Omega_c$, $\Omega_{\rm ax}$ | a density today as a fraction of $\rho_{\rm crit}$; that of the matter not made of atoms, the dark matter (observed as $\Omega_ch^2$); that of the axion |
| $\Omega_{\rm m}$, $\Omega_{\rm r}$, $a_{\rm eq}$ | the matter and radiation fractions today; the scale factor at matter-radiation equality |
| $N_{\rm eff}$ | the effective number of neutrino species, defined by $g_*=2+\tfrac78\cdot2N_{\rm eff}(4/11)^{4/3}$ after the annihilation of electrons and positrons |
| $\rho_{\rm ax,0}$ | the axion density today |
| $\mathbf x$ | comoving coordinates |
| $x$ | a point of space-time, in $a_{\rm ax}(x)$ and $\psi(x)$ |
| $\mu$ | a space-time index, from $0$ to $3$, in $\mathcal Z_\mu$ |
| ${}^{\mathsf T}$ | the transpose of a dark spinor, in $\mho_1^{\mathsf T}\Gamma_{\rm pair}\mho_2$ |
| $i$ | the imaginary unit, $i^2=-1$ |
| $O(\cdot)$ | terms of the order of the argument |

# Appendix B. The programs and the checks

[Def] Three programs produce and check every number of the claims whose names begin with MS, the computations of
this document. The Rust program integrates the field
equation with CVODE (backward differentiation, variable order and step) and writes the data and the figures' tables;
the Wolfram Language program integrates it again with IDA and checks the Rust results; the Python program uses exact
formulas only. No fixed-step method such as the fourth-order Runge-Kutta method is used.

| claim | what is checked | checks |
|:----------|:----------------------------------------------|:---------------|
| MS-FROZEN | the series of the frozen stage, the motion and the equation of state at $H=10,5,1\,m_{\rm ax}$ | MS01, MW01, MY01 |
| MS-BESSEL | the exact small-angle solutions, their series, their late-time form, and the integrated solutions | MS02, MW02, MW03, MW12, MY01 |
| MS-ONSET | the first passage $\tau_1$ through the minimum; the first zero of $J_{1/4}$; the force near the top | MS03, MW04, MY10 |
| MS-PRESSURE | the virial identity, its conserved combination, and the average equation of state | MS04, MW06, MY03 |
| MS-ANH | the exact pendulum averages and their leading terms; the power series of $r_{\rm vir}$ and the leading $\langle w\rangle$ | MY03, MS04, MY11, MW06 |
| MS-NUMBER | the constancy of $C_N$ and of $C_E$, and $C_{\rm harm}$ | MS05, MW05, MY02 |
| MS-ANHFAC | the anharmonic factor $C_N/C_{\rm harm}$ | MS06, MW05 |
| MS-MATTER | the matter era | MS12, MW07, MY08 |
| MS-EXPANSION | the share of the axion at the release; matter-radiation equality | MS07, MW09, MY05 |
| MS-RELIC | $T_{\rm osc}$ and the decay constant for $\Omega h^2=0.120$ at $121$ masses and in the table; worked example 2 | MS08, MS09, MW08, MY04, MY09 |
| MS-SIDM | the self-coupling, the absence of a cubic term, the sign of the self-energy of slow axions, and the self-scattering | MS10, MW10, MY06 |
| MS-DECAY | the kinematics of decays into quasi-particles and zeugons | MS11, MW11, MY07 |
| MS-OMEGAC | the share $\Omega_c/\Omega_{\rm m}$ of the matter that is not made of atoms | MS13, MW13, MY12 |
| MS-GSTAR | $g_*$, $g_{*s}$ and $s_0$ for three neutrino species that decouple instantly; the effect of $N_{\rm eff}=3.044$ on $g_*$ and on $F$ | MS13, MW13, MY12 |

To run them, from the top folder of the project:

```
# Rust, CVODE: checks MS01-MS13, about 0.5 s
cargo run --release --manifest-path code/rust/Cargo.toml -p misalign
# Wolfram Language, IDA: checks MW01-MW13, about 11 s
wolframscript -file code/wolfram/misalign_check.wl
# Python: checks MY01-MY12, under 1 s
python3 code/python/misalign_check.py
# Wolfram Language: the four figures, about 6 s
wolframscript -file code/wolfram/misalign_figures.wl
```

The reports are written to reports/misalign_rust.txt, reports/misalign_wolfram.txt and reports/misalign_python.txt,
and the data to data/misalign/.

The other computed claims that this document cites concern the dark sector, and their numbers come from the programs
that compute it [Def]:

| claim | what it states | checks | programs |
|:------------|:--------------------------------------------|:--------------|:--------------------------------|
| SP-ONEBREAK | the condensate breaks $\mathrm U(1)_\zeta$ and $\mathrm U(1)_{\rm PQ}$ once: one phase is absorbed by the zeugon, one is the Nambu-Goldstone boson | SP01b-py, SP01c-py, SW01b, SW01c | papers_check.py, papers_check.wl |
| SP-CHANNELS | the zeugon force attracts the spin-zero pairs of the two species | SP04c-py, SW04c | the same two |
| SP-MASSTERM | the lowest term of the bare mass in the energy: second order, period $\pi$ | SP02b-py, SW02b | the same two |
| SP-PERIOD | $\psi$ and $\psi+\pi$ are related by a gauge rotation of $\mathrm U(1)_\zeta$ | SP02a-py, SW02a | the same two |
| SP-NDW | one vacuum on the physical range of $\psi$ | SP02a-py, SP02c-py, SW02a, SW02c | the same two |
| SP-NOQCD | no coupling to gluons | SP05b-py, SW05b | the same two |
| SP-ANOMDARK | the anomalies of $\mathrm U(1)_{\rm PQ}$ with two zeugons and with two gravitons | SP05c-py, SW05c | the same two |
| MA-PARITY | the scalar and the pseudoscalar pair | MA03-rs, MA03, MA03-py | model_algebra (Rust), model_algebra.wl, model_algebra_check.py |
| MA-BREAK2 | the charges of the condensate, and what it breaks | MA13b-rs, MA13b, MA13b-py | the same three |
| MA-AXPAR | the axion is odd under parity | MA09 | model_algebra.wl |
| CS-SELS | the scalar pair has the lower energy | CS07e-rs, CP07e-py | condensate (Rust), condensate_check.py |
| CS-SETA | the superfluid of set A by CJT, HS and KS | CS10A-rs, CS11A-rs, CS12A-rs, CS13AHS-rs, CS13AKS-rs, CP19A-py | the same two |
| CS-AXMASS | the axion mass, about twice the bare mass and zero without it | CS17-rs, CW08, CP17-py | condensate (Rust), condensate.wl, condensate_check.py |
| DD-AXSHAPE | the shape of the potential of the axion | AX01, DP04 | dmde (Rust), dmde_check.py |

The Python programs are in the folder code/python, the Wolfram Language programs in code/wolfram, and each Rust
program is a folder of code/rust; their reports are in reports/.
