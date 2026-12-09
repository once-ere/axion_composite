---
title: "Dark matter and dark energy from the superfluid of the dark spinor"
subtitle: "Stage 4 of PROJECT axion_composite, revision 9: the one-field superfluid of Stage 3, revision 11, as dark matter and dark energy"
date: "2026-12-09"
---

# 1. What this document does, and how to read it

The dark sector of this project is one quantized four-component fermion field, the **dark spinor** $\mho$, with its own
abelian gauge boson, the **zeugon** $\mathcal Z_\mu$ (Stage 2, revision 9). Its pairs condense into a superfluid (Stage 3,
revision 11). This document asks which particles of that superfluid can be the dark matter of the universe, and whether
anything in it can be the dark energy. The dark spinor carries no charge of the Standard Model and couples to it only
through gravity [A:AS-NOSM], so every link computed here is gravitational: through the expansion of the universe and the
energy densities.

**Revision 9 and why it was made.** [Def] Revisions 1 to 8 described the withdrawn model with two dark spinor fields. This
revision is written from the beginning for the one field, with the numbers of Stage 3, revision 11; nothing of revisions 1
to 8 is used.

**The results.**

1. **The axion can be the dark matter**, made by the misalignment mechanism (Section 3), for every axion mass from the
   Lyman-alpha bound $2\times10^{-20}$ eV to $100$ eV that we computed [C:OF-DMDE]. The observed density fixes the axion
   decay constant and, through Stage 3, the cutoff $\Lambda_{\rm UV}$ of the dark sector: for an initial angle $\theta_i=1$,
   $\Lambda_{\rm UV}=1.95\times10^{18}$ GeV at $2\times10^{-20}$ eV and $1.05\times10^{13}$ GeV at $100$ eV [C:OF-DMDE]. It
   stays below the reduced Planck mass for every mass in this range [C:OF-DMDE].
2. **The price is a very weak six-field term.** The axion mass then needs $g6$ between $8.9\times10^{-91}$ and
   $7.7\times10^{-37}$ [C:OF-DMDE]. A six-field term of natural size would come from a scale between $72$ and
   $8.2\times10^{17}$ times the reduced Planck mass [C:OF-DMDE]. This is the quality problem of every axion, here in its
   most severe form (Section 3.4).
3. **The two Majorana quasi-particles are heavy and stable** at these cutoffs (Section 4); the zeugon decays into three
   axions with a lifetime below $10^{-26}$ s [C:OF-ZDECAY]. The axion scenario therefore needs a dark sector that was never
   hot enough to make the quasi-particles [A:AS-NOTHERM].
4. **Nothing in the model is the dark energy without a fine tuning.** The vacuum energy of the dark sector, counted with
   the cutoff, is negative and larger than the observed dark-energy density by a factor between $6\times10^{96}$ and
   $7\times10^{117}$ at the cutoffs of result 1 [C:OF-DMDE]. The axion of a second, separate dark sector with the cutoff at
   the reduced Planck mass could be the dark energy only if its mass lies between $57.54$ and $57.62$ times the present
   expansion rate and its field started within about $10^{-22}$ of the top of its potential (Section 5) [C:OF-DMDE].

The reader is assumed to know the Friedmann equation and the Lagrangian of a scalar field. Every other notion is defined
where it is first used and again in Appendix A; every symbol is defined where it first appears and listed in Appendix B.

**How the statements are checked.** [Def] Every statement of physics carries a tag: C:ID for a statement computed by the
programs of the project (ID names the claim in ledger/claims.csv, which lists its checks, languages and programs, all of
which pass), A:ID for an assumption, R:ID for a cited result and Def for a definition or a step shown in the text. Cited
constants are tagged CI-PDG (Particle Data Group), CI-PLANCK (Planck satellite), CI-LYA (Lyman-alpha forest) and CI-GSTAR
(numbers of relativistic species). The claims of the first revision are checked by code/python/onefield_dmde.py and
code/wolfram/onefield_dmde.wl, with the same checks DM01 to DM06 in both [C:OF-DMDE]; the programs of the later sections are
listed in Section 7.

# 2. The dark sector in one page

[Def] All masses of the superfluid are fixed multiples of the cutoff $\Lambda_{\rm UV}$ (Stage 3, Section 6). We use the
benchmark set C (contact coupling $\kappa=1.3$, zeugon coupling $\lambda=0.05$) in the CJT method and the Feynman gauge
[C:OF-SF]; the other methods and gauges change these multiples by at most 20 per cent [C:OF-SF].

| particle | spin | mass / $\Lambda_{\rm UV}$ | stable? |
|:--|:--|:--|:--|
| quasi-particle L (Majorana) | 1/2 | $0.1809$ | yes (Section 4) |
| quasi-particle R (Majorana) | 1/2 | $0.2778$ | yes (Section 4) |
| zeugon $\zeta$ | 1 | $0.1577$ | no: decays into three axions (Section 4) [C:OF-ZDECAY] |
| amplitude modes $\sigma_{\rm L}$, $\sigma_{\rm R}$ | 0 | $0.360$, $0.462$ | no |
| axion $a$ | 0 (CP odd) | $m_a=\sqrt{1.1805\times10^{-4}\,g6}$ | yes (Section 4) |

[C:OF-SF] The quasi-particle masses are the CJT gaps at the smallest momentum, the amplitude-mode masses those of the
scaled CJT family, and the axion mass is to first order in $g6=G_6\Lambda_{\rm UV}^5$, the coupling of the six-field term
[C:OF-SF]. The axion decay constant is $f_a=0.017616\,\Lambda_{\rm UV}$ [C:OF-SF]. The amplitude modes are heavier than
two zeugons and decay at once into axions and zeugons (Section 4) [C:OF-SIGDECAY].

# 3. The axion as dark matter

## 3.1 The misalignment mechanism

[Def] Write the axion field as $a=f_a\theta$. In a universe that expands uniformly with the Hubble rate $H$, a uniform
axion field obeys
$$\ddot\theta+3H\dot\theta+m_a^2\sin\theta=0,$$
[Def] the field equation of Stage 3, Section 6.4, with the friction of the expansion. Early on $H\gg m_a$ and the field is
frozen at its initial angle $\theta_i$, the value it took when the axion appeared, which inflation made the same
everywhere in our universe [A:AS-NOKICK]. When $H$ falls to about $m_a$ the field is released and oscillates about
$\theta=0$; an oscillating field is a gas of axions at rest, cold dark matter, whose number per comoving volume stays
constant once the oscillation is fast (Appendix A, *adiabatic invariant*).

**The number of axions.** [Def] In the radiation era $H=1/(2t)$. With $x=m_at$ the equation is
$\theta''+\tfrac{3}{2x}\theta'+\sin\theta=0$, and the number density $n_a$ obeys
$$n_at^{3/2}\to f_a^2\,m_a^{-1/2}\,C(\theta_i),\qquad C(\theta_i)=\lim_{x\to\infty}x^{3/2}\Big[\tfrac12\theta'^2+1-\cos\theta\Big],$$
[Def] with $\theta(0)=\theta_i$, $\theta'(0)=0$. For small angles the solution is a Bessel function and
$C=\theta_i^2\,\Gamma(5/4)^2\sqrt2/\pi=0.36983\,\theta_i^2$ [C:OF-DMDE]. The programs integrate the equation to $x=400$ and
average over the last $100$ units: they give $0.36984$ at $\theta_i=0.01$ and $C(1)=0.4025$, 9 per cent above the small-angle
form because the cosine potential is flatter [C:OF-DMDE].

**The density today.** [Def] The ratio of $n_a$ to the entropy density $s=\tfrac{2\pi^2}{45}g_{*s}T^3$ is constant after the
release. Evaluated at the temperature $T_{\rm osc}$ where $H=m_a$,
$$\begin{gathered}\frac{n_a}{s}=\frac{2^{3/2}\,C(\theta_i)\,f_a^2\,m_a}{s(T_{\rm osc})},\qquad H(T)=\sqrt{\frac{\pi^2g_*}{90}}\frac{T^2}{M_{\rm Pl}},\\
\Omega_ah^2=\frac{m_a\,(n_a/s)\,s_0}{\rho_{\rm c}/h^2},\end{gathered}$$
[Def] with the reduced Planck mass $M_{\rm Pl}=2.435\times10^{18}$ GeV, the entropy density today $s_0=2891.2$ cm$^{-3}$ and
the critical density $\rho_{\rm c}/h^2=1.05375\times10^{-5}$ GeV cm$^{-3}$ [R:CI-PDG], and with the effective numbers of
relativistic species $g_*$, $g_{*s}$ of the Standard Model, joined smoothly between cited plateaus [R:CI-GSTAR]. The dark
sector itself is assumed cold enough not to change them [A:AS-NOTHERM]. The observed density is $\Omega_ch^2=0.120$
[R:CI-PLANCK].

## 3.2 The cutoff and the six-field coupling that the dark matter requires

[Def] Requiring $\Omega_ah^2=0.120$ fixes $f_a$ at each axion mass; Stage 3 then gives $\Lambda_{\rm UV}=f_a/0.017616$, every
other mass, and $g6=(m_a/\Lambda_{\rm UV})^2/(1.1805\times10^{-4})$ [C:OF-SF]. At $\theta_i=1$ [C:OF-DMDE]:

| $m_a$ (eV) | $f_a$ (GeV) | $\Lambda_{\rm UV}$ (GeV) | $g6$ | $M_\zeta$ (GeV) | $\Delta_{\rm L}$ (GeV) | $M_6/M_{\rm Pl}$ |
|:--|:--|:--|:--|:--|:--|:--|
| $2\times10^{-20}$ | $3.440\times10^{16}$ | $1.953\times10^{18}$ | $8.88\times10^{-91}$ | $3.080\times10^{17}$ | $3.533\times10^{17}$ | $8.2\times10^{17}$ |
| $10^{-5}$ | $1.039\times10^{13}$ | $5.899\times10^{14}$ | $2.43\times10^{-54}$ | $9.303\times10^{13}$ | $1.067\times10^{14}$ | $1.3\times10^{7}$ |
| $1$ | $5.844\times10^{11}$ | $3.317\times10^{13}$ | $7.70\times10^{-42}$ | $5.232\times10^{12}$ | $6.001\times10^{12}$ | $2.3\times10^{3}$ |
| $100$ | $1.848\times10^{11}$ | $1.049\times10^{13}$ | $7.70\times10^{-37}$ | $1.654\times10^{12}$ | $1.898\times10^{12}$ | $72$ |

[C:OF-DMDE] The Python, Wolfram and Rust programs agree to $2\times10^{-4}$ in every entry [C:OF-DMDE]. The last column is defined in
Section 3.4. In every row the Preskill bound of Stage 3, $\Lambda_P=45.6\,\Lambda_{\rm UV}$, lies above the cutoff [C:OF-SF].

## 3.3 The Planck mass and the initial angle

[Def] A cutoff above the reduced Planck mass would put the dark sector beyond the reach of the field theory of this
project [A:AS-SUBPL]. Since $f_a$ falls as $m_a$ rises, the largest cutoff is at the Lyman-alpha bound on the mass of a
dark-matter axion, $m_a>2\times10^{-20}$ eV [R:CI-LYA]. There, at $\theta_i=1$, $\Lambda_{\rm UV}=0.802\,M_{\rm Pl}$
[C:OF-DMDE]: the whole range of masses is allowed. Because $f_a\propto C(\theta_i)^{-1/2}$, a smaller initial angle needs a
larger cutoff; at the Lyman-alpha bound the cutoff stays below $M_{\rm Pl}$ for $\theta_i\ge0.814$ [C:OF-DMDE].

![The cutoff $\Lambda_{\rm UV}=f_a/0.017616$ that makes the axion all of the dark matter, against the axion mass, for three initial angles; the vertical line is the Lyman-alpha bound and the horizontal line the reduced Planck mass [C:OF-DMDE].](../figures/onefield/fig_dm_cutoff.pdf)

**Isocurvature.** [Def] If $\mathrm U(1)_{\rm V}$ is already broken during inflation and never restored afterwards, the
axion angle has quantum fluctuations $\delta\theta=H_I/(2\pi f_a)$, with $H_I$ the Hubble rate during inflation. The density of
the axions is proportional to $C(\theta_i)$, so it fluctuates by $S=(C'/C)\,\delta\theta$ independently of the adiabatic
fluctuations: an *isocurvature* fluctuation of the dark matter. The cosmic microwave background limits its fraction of
the power to $\beta_{\rm iso}<0.038$, against the adiabatic amplitude $A_s=2.099\times10^{-9}$ [R:CI-ISO]. Hence
$$H_I<2\pi f_a\sqrt{\frac{0.038\,A_s}{0.962}}\;\frac{C(\theta_i)}{C'(\theta_i)},\qquad \frac{C}{C'}=0.4596\ \text{at}\ \theta_i=1 .$$
[C:OF-ISOCURV] For the dark matter at $\theta_i=1$ this gives $H_I<9.05\times10^{11}$, $2.73\times10^8$, $1.54\times10^7$ and
$4.86\times10^6$ GeV at $m_a=2\times10^{-20}$ eV, $10^{-5}$ eV, 1 eV and 100 eV, and in single-field slow roll a ratio of tensor
to scalar fluctuations $r<1.3\times10^{-5}$ at the lightest mass and far less at the others [C:OF-ISOCURV]. Inflation must
therefore have a low scale; primordial gravitational waves would rule out this scenario. The bound is far below the gap,
$H_I/\Delta_{\rm L}<2.6\times10^{-6}$, so the condensate survives inflation [C:OF-ISOCURV].

## 3.4 The quality of the axion

[Def] The axion is light because the phase symmetry of the dark-fermion number, $\mathrm U(1)_{\rm V}$, is broken explicitly
only by the six-field term $G_6\big(D_{\rm L}(D_{\rm R}^\dagger)^2+\text{h.c.}\big)$, whose operator has mass dimension 9. If
that term came from physics at a scale $M_6$ with a coefficient of natural size, $G_6=M_6^{-5}$ and
$M_6=\Lambda_{\rm UV}\,g6^{-1/5}$. The table gives $M_6$ between $72$ and $8.2\times10^{17}$ times the reduced Planck mass
[C:OF-DMDE]. No known physics lies above the Planck mass, so the coefficient must instead be small for another reason, and
every other source of explicit breaking must be smaller still [A:AS-PQQUAL]. This is the axion quality problem
[A:AS-PQQUAL], and this model does not solve it: the six-field term is the source of the axion mass and must be weak, not
absent.

# 4. The other particles: stability and the thermal history

**The quasi-particles are stable.** [C:OF-COOPER] The vacuum keeps the group $\mathbb Z_2\times\mathbb Z_2$: the sign
changes $\mho_{\rm L}\to-\mho_{\rm L}$ and $\mho_{\rm R}\to-\mho_{\rm R}$, each separately [C:OF-COOPER]. Every boson of the superfluid
is even under both, a quasi-particle of type L is odd under the first and one of type R under the second. So the number of
each type is conserved modulo two, and the lightest state of each type, the quasi-particle itself, cannot decay [Def].

**The zeugon.** [Def] It is lighter than two quasi-particles and than any amplitude mode (Section 2), so it can decay only
into axions. A particle of spin one cannot decay into two identical particles of spin zero: their state would have to be
symmetric under the exchange of the two, while one unit of orbital angular momentum makes it antisymmetric; the effective
Lagrangian has no vertex with one zeugon and two axions either [C:OF-ZDECAY].

[Def] It decays into three axions through the amplitude modes. Write $\phi_X=(\Delta_X+\sigma_X/\sqrt{2Z_X})e^{i\theta_X}$ in the
effective Lagrangian of Stage 3. In the unitary gauge the axion is $\theta_{\rm L}=(f_a/F_{\rm L}^2)\,a$,
$\theta_{\rm R}=-(2f_a/F_{\rm R}^2)\,a$, and the kinetic term $\tfrac12F_X^2(1+\sigma_X/F_X)^2(\partial\theta_X+2q_Xg_\zeta\mathcal Z)^2$ gives,
to first order in $\sigma_X$, the vertices
$$\mathcal L_3=\frac{8g_\zeta f_a}{F_{\rm L}}\sigma_{\rm L}\,\mathcal Z\!\cdot\!\partial a-\frac{8g_\zeta f_a}{F_{\rm R}}\sigma_{\rm R}\,\mathcal Z\!\cdot\!\partial a
+\frac{f_a^2}{F_{\rm L}^3}\sigma_{\rm L}(\partial a)^2+\frac{4f_a^2}{F_{\rm R}^3}\sigma_{\rm R}(\partial a)^2 .$$
[C:OF-ZDECAY] The zeugon emits an axion and a virtual amplitude mode, which turns into two axions. With
$F(s)=\sum_XA_XB_X\,s/(s-m_{\sigma X}^2)$, $A_X$ and $B_X$ the coefficients above, the amplitude is $\varepsilon\cdot V$ with
$V=-\sum_iF(s_{jk})\,p_i$, $s_{jk}=(p_j+p_k)^2$. Integrated over the Dalitz plot, the width is [C:OF-ZDECAY]:

| row | $\Gamma/M_\zeta$ | $\sigma_{\rm L}$ alone | $\sigma_{\rm R}$ alone |
|:--|:--|:--|:--|
| CJT, Feynman | $2.66\times10^{-10}$ | $7.26\times10^{-8}$ | $8.15\times10^{-8}$ |
| HS, Feynman | $1.46\times10^{-9}$ | $4.93\times10^{-8}$ | $3.38\times10^{-8}$ |
| KS, Feynman | $3.86\times10^{-10}$ | $8.57\times10^{-8}$ | $9.74\times10^{-8}$ |
| CJT, Landau | $2.56\times10^{-8}$ | $4.04\times10^{-8}$ | $1.30\times10^{-7}$ |

[C:OF-ZDECAY] The two amplitude modes give amplitudes of opposite sign that nearly cancel, so the width varies by a factor
of about 100 between the methods and gauges; it rests on the common kinetic coefficient of modulus and phase
[A:AS-DERIV]. Even the smallest width gives a lifetime of $1.6\times10^{-27}$ s at $\Lambda_{\rm UV}=10^{13}$ GeV and
$7.9\times10^{-33}$ s at $2\times10^{18}$ GeV, and the decay rate equals the expansion rate at a temperature
$1.7\times10^{-3}$ and $3.9\times10^{-6}$ times the cutoff [C:OF-ZDECAY]. The zeugon is therefore not a dark-matter
candidate: any zeugons made in the early universe turn into relativistic axions [C:OF-ZDECAY].

**The amplitude modes.** [Def] The same expansion, to first order in $\sigma_X$, gives the vertices
$B_X\sigma_X(\partial a)^2+A_X\sigma_X\mathcal Z\!\cdot\!\partial a+C_X\sigma_X\mathcal Z\!\cdot\!\mathcal Z$, with
$c_{\rm L}=f_a/F_{\rm L}^2$, $c_{\rm R}=-2f_a/F_{\rm R}^2$, $B_X=F_Xc_X^2$, $A_X=4F_Xc_Xq_Xg_\zeta$ and $C_X=4F_Xq_X^2g_\zeta^2$;
the last coefficients add up to the zeugon mass, $\sum_XC_XF_X=M_\zeta^2$ [C:OF-SIGDECAY]. Each amplitude mode is heavier
than two zeugons and, in every method, no heavier than two of its own quasi-particles (HS sits exactly at that threshold;
for CJT in the Feynman gauge $\sigma_{\rm L}$ lies only 0.4 per cent below it, within the uncertainty of the CJT gaps, which
are not pole masses) [C:OF-SIGDECAY]. The heavier mode $\sigma_{\rm R}$ lies above $2\Delta_{\rm L}$ in every row, and
$\sigma_{\rm R}\to\Psi_{\rm L}\Psi_{\rm L}$ is closed here only because the mixing of $\sigma_{\rm L}$ and $\sigma_{\rm R}$ is
NOT COMPUTED (Stage 3); with couplings this large that mixing need not be small [C:OF-SIGDECAY]. With the vertices above,
which rest on the common kinetic coefficient [A:AS-DERIV], each mode decays into two axions, a zeugon and an axion, or two zeugons, with the widths, for $m=m_{\sigma X}$ and
$M=M_\zeta$ [C:OF-SIGDECAY]:
$$\Gamma_{aa}=\frac{B_X^2m^3}{32\pi},\qquad \Gamma_{\mathcal Za}=\frac{A_X^2(m^2-M^2)^3}{64\pi m^3M^2},\qquad
\Gamma_{\mathcal Z\mathcal Z}=\frac{C_X^2}{8\pi m}\sqrt{1-\frac{4M^2}{m^2}}\Big[2+\frac{(m^2-2M^2)^2}{4M^4}\Big].$$
[C:OF-SIGDECAY] Python and Rust compute them from explicit polarization vectors and from these formulas, which agree to
$10^{-15}$. The total widths are

| row | $\Gamma/m$ of $\sigma_{\rm L}$ | $\Gamma/m$ of $\sigma_{\rm R}$ |
|:--|:--|:--|
| CJT, Feynman | $0.510$ | $1.054$ |
| HS, Feynman | $0.703$ | $1.664$ |
| KS, Feynman | $0.390$ | $1.025$ |
| CJT, Landau | $0.559$ | $1.062$ |

[C:OF-SIGDECAY] The amplitude modes are therefore broad resonances, with widths of the order of their masses, and not
particles in any useful sense; a width this large also means that the lowest order of perturbation theory used here gives
only the size of the effect [C:OF-SIGDECAY]. Every width is at least $0.39\,m_{\sigma X}$, while the Hubble rate after
inflation never exceeds $H_I<2.6\times10^{-6}\Delta_{\rm L}$ (Section 3.3) [C:OF-ISOCURV], so any amplitude mode decays at
once and none is left [C:OF-SIGDECAY].

**What this requires of the early universe.** [A:AS-NOTHERM] At the cutoffs of Section 3 the lighter quasi-particle weighs
between $1.9\times10^{12}$ and $3.5\times10^{17}$ GeV [C:OF-DMDE] and the other $\Delta_{\rm R}/\Delta_{\rm L}=1.54$ times more [C:OF-SF]. A thermal freeze-out gives the observed density only at
$\Lambda_{\rm UV}$ near $10^5$ GeV (end of this section) [C:OF-THERMAL]; since the annihilation rate falls as the square of
the mass, particles this heavy would leave far more, so the axion scenario assumes that the dark sector was never in
thermal equilibrium at a temperature comparable with their masses [A:AS-NOTHERM]. The gravitational
production of Stage 5B assumes a radiation era that starts with an expansion rate above the mass. Here the isocurvature
bound of Section 3.3 keeps the Hubble rate of inflation below $2.6\times10^{-6}$ of the lighter mass [C:OF-ISOCURV], so the
expansion never reaches the masses of these particles. Their production during inflation is then suppressed by a factor of
order $e^{-2\pi\Delta_{\rm L}/H_I}$, below $e^{-2.4\times10^6}$ [Def].

**Production by graviton exchange after inflation.** [Def] After inflation the hot Standard Model plasma, of temperature
$T$, makes the quasi-particles through a virtual graviton, SM SM $\to$ graviton $\to\chi\chi$. Here $\chi$ is either
quasi-particle, a Majorana fermion of mass $M$, and $\bar M=2.435\times10^{18}$ GeV is the reduced Planck mass [Def]. The cross-section
follows from the energy-momentum tensors of 4 real scalars, 45 Weyl fermions and 12 gauge bosons (the Standard Model above
the electroweak scale) and of $\chi$, joined by the graviton propagator in de Donder gauge; at high energy it is
$\sigma=0.0469\,s/\bar M^4$ for a Dirac pair [C:OF-GRAVPROD]. With Boltzmann statistics the number of $\chi$ made per unit
volume and time is $0.01154\,T^8/\bar M^4$ for $T\gg M$ [C:OF-GRAVPROD]; the published rate is $1.47$ times larger [R:CI-GRAVRATE].
The squared amplitudes of each initial species agree with the published ones [C:OF-GRAVPROD]; the factor is $1.48$ from
counting, because the published rate gives each of the 45 Weyl fermions the spin-summed amplitude of a whole Dirac pair while
we count 22.5 Dirac pairs, each fermion-antifermion pair once, times $0.99$ from Bose-Einstein and Fermi-Dirac statistics
with the published counting [C:OF-GRAVPROD]. In our counting the relative weights of scalar, fermion and vector are
$1:6:12$ per real scalar, Dirac fermion and gauge boson, the coefficients of the trace anomaly, so the Standard Model counts
$4+22.5\times6+12\times12=283$ against the published $418$ [Def]. With our counting quantum statistics raises our rate by
4 per cent, and the published rate is $1.41$ times ours with quantum statistics included [C:OF-GRAVPROD]. With both changes our program reproduces the published coefficient exactly [C:OF-GRAVPROD]. We keep our
counting; scaling the rate to the published one moves the temperature limits below by at most 8 per cent [C:OF-GRAVPROD].

For reheating at a temperature $T_{\rm rh}$, followed by radiation domination with $g_*=106.75$
[A:AS-INSTRH], the yield of one species is
$$
Y_\chi=\frac{n_\chi}{s}=\Big(\frac{M}{\bar M}\Big)^3 J\Big(\frac{T_{\rm rh}}{M}\Big),
$$
[C:OF-GRAVPROD] with $J=8.5\times10^{-7}$, $1.7\times10^{-5}$ and $1.7\times10^{-4}$ at $T_{\rm rh}/M=0.5$, $1$ and $2$
[C:OF-GRAVPROD]. The isocurvature bound limits the reheating temperature to
$T_{\rm max}=(90/\pi^2g_*)^{1/4}(\bar M H_I)^{1/2}$ [Def]. Example: at $m_a=1$ eV the cutoff is $3.3\times10^{13}$ GeV,
$T_{\rm max}=3.3\times10^{12}$ GeV $=0.55\,\Delta_{\rm L}$, and reheating at $T_{\rm max}$ gives the two quasi-particles
$\Omega h^2=0.051$, 43 per cent of the dark matter [C:OF-GRAVPROD].

| $m_a$ (eV) | $T_{\rm max}$ (GeV) | $T_{\rm max}/\Delta_{\rm L}$ | $\Omega h^2$ at $T_{\rm max}$ | $T_{\rm rh}$ for $\Omega h^2\le0.0012$ (GeV) |
|:--|:--|:--|:--|:--|
| $2\times10^{-20}$ | $8.0\times10^{14}$ | $0.0023$ | $<10^{-300}$ | any allowed |
| $10^{-5}$ | $1.39\times10^{13}$ | $0.131$ | $0.0099$ | $\le1.23\times10^{13}$ |
| $1$ | $3.31\times10^{12}$ | $0.551$ | $0.051$ | $\le1.84\times10^{12}$ |
| $100$ | $1.86\times10^{12}$ | $0.980$ | $0.0075$ | $\le1.24\times10^{12}$ |

[C:OF-GRAVPROD] Graviton exchange therefore never makes more than the observed dark matter within the isocurvature bound,
but between $m_a=10^{-5}$ and $100$ eV it can make up to 43 per cent of it if the plasma is reheated near $T_{\rm max}$; keeping
the quasi-particles below 1 per cent needs $T_{\rm rh}$ below $0.12$ to $0.65\,\Delta_{\rm L}$ [C:OF-GRAVPROD]. These
numbers assume that the whole energy of inflation turns into a plasma at once [A:AS-INSTRH], which is the hottest possible
start and so the strongest constraint.

**Reheating by the decay of the inflaton.** [Def] If instead the inflaton, of energy density $\rho_\phi=3\bar M^2H_I^2$ at
the end of inflation, decays into the plasma at a constant rate $\Gamma_\phi\le H_I$ [A:AS-PERTDECAY], the plasma heats up
gradually. We solve $\dot\rho_\phi=-3H\rho_\phi-\Gamma_\phi\rho_\phi$, $\dot\rho_R=-4H\rho_R+\Gamma_\phi\rho_\phi$ and
$\dot n_\chi=-3Hn_\chi+\gamma_\chi(T)$ together, with $\gamma_\chi$ the production rate of the section above, and define
$T_{\rm rh}$ as the temperature at which $\rho_R=\rho_\phi$ [C:OF-REHEAT]. For $\Gamma_\phi\ll H_I$ the largest temperature
follows from $\rho_R^{\rm max}=\frac65\big[(\tfrac38)^{3/5}-(\tfrac38)^{8/5}\big]\Gamma_\phi H_I\bar M^2$, which the program
reproduces to $10^{-3}$ in the density, the size of the correction of order $\Gamma_\phi/H_I$ [C:OF-REHEAT]. Even with $\Gamma_\phi=H_I$ the plasma reaches only $0.58\,T_{\rm max}$, and the yield
is $0.047$ of the instantaneous one at $m_a=1$ eV [C:OF-REHEAT]. With $H_I$ at the isocurvature bound the quasi-particles
then give $\Omega h^2=1.8\times10^{-7}$, $1.8\times10^{-3}$ and $6.6\times10^{-4}$ at $m_a=10^{-5}$, $1$ and $100$ eV for the
fastest decay, and only at $m_a=1$ eV does the 1 per cent limit bite, at $T_{\rm rh}\le1.7\times10^{12}$ GeV $=0.28\,\Delta_{\rm L}$
[C:OF-REHEAT]. Example: a decay rate $\Gamma_\phi=10^{-3}H_I$ at $m_a=1$ eV gives $T_{\rm rh}=0.011\,M$ and a largest
temperature of $0.060\,M$, and the yield $Y_\chi=3\times10^{-41}$ is negligible [C:OF-REHEAT].

**The other scenario, thermal quasi-particles as the dark matter.** [A:AS-DARKEQ] Suppose the dark sector was once in
equilibrium with itself at a temperature $T'=\xi_hT$, with $\xi_h$ fixed while it still held only the two Weyl fields of
$\mho$ and the massless zeugon, $g_d=2\times2\times\tfrac78+2=5.5$ degrees of freedom, against $g_s=106.75$ of the Standard
Model. [Def] After condensation each quasi-particle $\Psi_X$, a Majorana fermion of mass $\Delta_X$, couples to the
amplitude mode with strength $\Delta_X/F_X$, to the axion through its phase $\theta_X=c_Xa$, and to the zeugon with the
axial coupling $\tfrac12q_Xg_\zeta$; writing its mass term as
$-\tfrac12\Delta_X(1+\sigma_X/F_X)\bar\Psi_X(\cos\theta_X+i\gamma^5\sin\theta_X)\Psi_X$ gives the vertices of the
quasi-particle; those of the bosons alone are the ones of the amplitude-mode paragraph above. The two
species cannot annihilate into each other, and each annihilates into two axions, a zeugon and an axion, or two zeugons
through quasi-particle exchange, a contact term and the amplitude mode in the $s$-channel [C:OF-THERMAL]. Three checks fix
the signs: the derivative form of the axion coupling gives the same squared amplitudes to $10^{-15}$; at high energy the
amplitudes for longitudinal zeugons approach those of the eaten phase, as the equivalence theorem requires; and at high
energy the amplitude-mode exchange cancels the contact term, so the squared amplitude into two axions stays bounded, while
with the opposite sign it would grow like $s$ [C:OF-THERMAL]. At threshold only the annihilation into two zeugons has an $s$-wave; the other two vanish as $v^2$, as CP
requires, but with large coefficients [C:OF-THERMAL].

[Def] The Boltzmann equation for $Y=n/s$, with $T'$ followed through the conservation of the dark entropy and the thermal
averages of Gondolo and Gelmini, gives $\Omega h^2=0.120$ for the two quasi-particles together at

| $\xi_h$ | $\Lambda_{\rm UV}$ (GeV) | $\Delta_{\rm L}$ (GeV) | $\Delta N_{\rm eff}$ |
|:--|:--|:--|:--|
| $1$ | $4.10\times10^4$ | $7.4\times10^3$ | $0.26$ |
| $0.735$ | $4.98\times10^4$ | $9.0\times10^3$ | $0.076$ |
| $0.5$ | $6.26\times10^4$ | $1.13\times10^4$ | $0.016$ |
| $0.3$ | $8.45\times10^4$ | $1.53\times10^4$ | $0.002$ |

[C:OF-THERMAL] The lighter species makes 35 per cent of the density. All the dark entropy ends in the axion. If the axion is
much lighter than 0.1 eV it is still radiation when the microwave background forms and gives
$\Delta N_{\rm eff}=\tfrac47(5.5\times10.75/106.75)^{4/3}\xi_h^4=0.260\,\xi_h^4$ [C:OF-THERMAL]; a heavier axion is hot dark
matter instead, with $\Omega_ah^2=3.9\times10^{-3}\,\xi_h^3\,(m_a/{\rm eV})$, all of the dark matter at $m_a=31$ eV for
$\xi_h=1$ [C:OF-THERMAL], so this scenario needs a light axion [Def]; the second row is the largest $\xi_h$ that
keeps $N_{\rm eff}$ within two standard deviations of the ACT value $2.86\pm0.13$ [R:CI-ACTNEFF] [C:OF-THERMAL], the rule used
elsewhere in the project; a one-sided limit would be stricter. The same
program gives $\Omega h^2=0.099$ for a standard particle of 100 GeV with $\langle\sigma v\rangle=2.2\times10^{-26}$ cm$^3$/s
[C:OF-THERMAL]. The axion decay constant is then $f_a=0.017616\,\Lambda_{\rm UV}$, between 720 and 1490 GeV [C:OF-THERMAL].
These numbers are of lowest order in couplings that are not small: $(\Delta_X/F_X)^2/4\pi=2.3$ and $3.6$ for the two species
[C:OF-THERMAL]. Further, $\sigma_{\rm L}$ lies just below the threshold of two $\Psi_{\rm L}$, where a propagator with a
constant width is crude, and the final states $\sigma a$ and $\sigma\mathcal Z$, open for $\Psi_{\rm R}$, are of the same
order as those computed but are left out [Def]. The result therefore fixes the scale of the cutoff only to within a factor
of a few. Bound states, the Sommerfeld factor and final states with an amplitude mode are NOT COMPUTED. A dark sector this
hot also restores the symmetry of the axion, so strings and domain walls form when it condenses; their evolution is NOT
COMPUTED [Def].

# 5. Dark energy

## 5.1 The vacuum energy

[Def] The energy density of the vacuum of the dark sector, measured from the vacuum of free massless fields and counted
with the cutoff [A:AS-ZPCUT], is the zero-point energy of the free fields plus the condensation energy of Stage 3. Each
bosonic state adds $\Lambda_{\rm UV}^4/(16\pi^2)$ and each fermionic state subtracts it: two states of the massless zeugon
and four of the Dirac field give $-2\Lambda_{\rm UV}^4/(16\pi^2)=-1.2665\times10^{-2}\Lambda_{\rm UV}^4$, and the condensation adds
$-1.134\times10^{-4}\Lambda_{\rm UV}^4$ [C:OF-DMDE]. The sum is negative [C:OF-DMDE], the wrong sign for the dark energy, and at
the cutoffs of Section 3.2 its size exceeds the observed density $\rho_{\rm DE}=2.519\times10^{-47}$ GeV$^4$ by factors
$7.4\times10^{117}$, $6.1\times10^{103}$, $6.1\times10^{98}$ and $6.1\times10^{96}$ [C:OF-DMDE]. This is the cosmological-constant
problem; the model does not solve it. The coupling of this energy to gravity is the subject of Stage 5.

## 5.2 The axion as the dark energy

[Def] A field that is still frozen today acts as a cosmological constant. The axion potential
$V_a=m_a^2f_a^2(1-\cos\theta)$ has its top at $2m_a^2f_a^2$, so the axion can carry the observed dark energy only if
$$2m_a^2f_a^2\ge\rho_{\rm DE}=3\,\Omega_{\rm DE}H_0^2M_{\rm Pl}^2 ,$$
[C:OF-DMDE] with $\Omega_{\rm DE}=0.68491$ (one minus the cited densities of matter and radiation) [C:OF-DMDE]. With
$\Lambda_{\rm UV}\le M_{\rm Pl}$, $f_a\le0.017616\,M_{\rm Pl}$, and so $m_a\ge57.54\,H_0$ [C:OF-DMDE]; a smaller cutoff raises the
bound in proportion. Near the top the potential falls steeply: $M_{\rm Pl}^2\lvert V_a''\rvert/V_a=M_{\rm Pl}^2/(2f_a^2)\ge1611$
[C:OF-DMDE], so the field cannot roll slowly, and it stays near the top only if it starts extremely close to it.

**The computation.** [Def] With $N=\ln a$, $a$ the scale factor, and units $H_0=M_{\rm Pl}=1$, the field and the expansion obey
$$\begin{gathered}\theta''=-\Big(3+\frac{H'}{H}\Big)\theta'-\frac{m_a^2}{H^2}\sin\theta,\\
H^2=\frac{\rho_m+\rho_r+V_a}{3-f_a^2\theta'^2/2},\qquad \frac{H'}{H}=-\frac{\rho_m+\tfrac43\rho_r+f_a^2H^2\theta'^2}{2H^2},\end{gathered}$$
[Def] with $\rho_m=3\Omega_ma^{-3}$ and $\rho_r=3\Omega_ra^{-4}$ [R:CI-PLANCK]. The programs start the field at rest at
$\theta_i=\pi-\varepsilon$ at $a=10^{-6}$, with $f_a=0.017616$, and find the $\varepsilon$ for which the axion is the whole dark
energy today, $H(a=1)=H_0$ [C:OF-DMDE]. In the range $10^{-35}\le\varepsilon\le10^{-5}$ there is one such $\varepsilon$ for each mass
[C:OF-DMDE]:

| $m_a/H_0$ | $\log_{10}\varepsilon$ | $w_0$ |
|:--|:--|:--|
| $57.6$ | $-22.03$ | $-0.921$ |
| $58$ | $-21.69$ | $-0.446$ |
| $60$ | $-21.79$ | $+0.925$ |
| $100$ | $-20.67$ | $-0.105$ |

[C:OF-DMDE] Here $w_0$ is the ratio of pressure to energy density of the axion today. An equation of state near $-1$, as the
observations require, needs $w_0\le-0.9$, which holds only for $57.54\le m_a/H_0\le57.62$ [C:OF-DMDE]. The axion can be the dark
energy only with its mass tuned to one part in a thousand and its initial angle tuned to one part in $10^{22}$ [C:OF-DMDE].
The figure shows $w_0$ against the mass [C:OF-DMDE].

![The equation of state today of the hilltop axion that is the whole dark energy, against $m_a/H_0$, with $f_a=0.017616\,M_{\rm Pl}$; the dashed lines mark $w_0=-0.9$ and the least mass $57.54\,H_0$ [C:OF-DMDE].](../figures/onefield/fig_de_hilltop.pdf)

Such an axion cannot also be the dark matter, which needs a mass above $2\times10^{-20}$ eV, about $10^{13}$ times larger
[R:CI-LYA] [Def].

# 6. Summary of the identifications

| component | candidate | status |
|:--|:--|:--|
| dark matter | the axion, by misalignment | works for $2\times10^{-20}$ to $100$ eV with $\Lambda_{\rm UV}<M_{\rm Pl}$ [C:OF-DMDE]; needs a tiny $g6$ [C:OF-DMDE] |
| dark matter | the quasi-particles | stable [C:OF-COOPER]; graviton exchange makes at most 43 per cent of it [C:OF-GRAVPROD]; a thermal freeze-out gives all of it at $\Lambda_{\rm UV}=4.1\times10^4$ to $8.4\times10^4$ GeV [C:OF-THERMAL] |
| dark matter | the zeugon | decays into three axions [C:OF-ZDECAY] |
| dark energy | the vacuum energy | wrong sign and $10^{97}$ to $10^{118}$ times too large [C:OF-DMDE] |
| dark energy | an axion at the hilltop | only with a mass and an initial angle tuned finely [C:OF-DMDE] |

# 7. What is computed, what is assumed, and what is not computed

**Computed** (Python and Wolfram Language, checks DM01 to DM06): the misalignment factor; the decay constant, cutoff,
six-field coupling and masses required by the dark matter; the Planck-mass condition and the least initial angle; the
vacuum energy; the conditions for an axion as dark energy and the hilltop solutions [C:OF-DMDE]. From Stage 3: the masses
in units of the cutoff [C:OF-SF] and the unbroken group [C:OF-COOPER].

**Assumed**: no coupling to the Standard Model except gravity [A:AS-NOSM]; an initial angle common to our universe and a
field at rest [A:AS-NOKICK]; a dark sector never hot enough to make its heavy particles [A:AS-NOTHERM]; a cutoff below the
reduced Planck mass [A:AS-SUBPL]; the cutoff counting of the zero-point energy [A:AS-ZPCUT]; no explicit breaking of
$\mathrm U(1)_{\rm V}$ beyond the six-field term [A:AS-PQQUAL].

**Computed later** (Python with the Wolfram Language or Rust; checks ZD01 to ZD05 and IS01 to IS03): the decay of the zeugon into
three axions [C:OF-ZDECAY]; the isocurvature bound on the Hubble rate during inflation [C:OF-ISOCURV]; the production of
the heavy particles by graviton exchange after an instantaneous reheating (checks GP01 to GP06, WG01, WG02, RG01 to RG03)
[C:OF-GRAVPROD] and during reheating by inflaton decay (GP07, GP08, RG04) [C:OF-REHEAT]; the decays of the amplitude
modes (SD01 to SD04, SG01, SG02) [C:OF-SIGDECAY]; the thermal quasi-particles (TH01 to TH06, RT01 to RT05) [C:OF-THERMAL].

**NOT COMPUTED**: the decay of the amplitude modes beyond the lowest order (their widths are of the order of their
masses); the mixing of $\sigma_{\rm L}$ and $\sigma_{\rm R}$, and with it $\sigma_{\rm R}\to\Psi_{\rm L}\Psi_{\rm L}$; the pole masses
of the quasi-particles; the Sommerfeld factor, bound states and final states with an amplitude mode in the thermal
scenario; the production of the heavy particles during preheating or any reheating other than instantaneous thermalization and
perturbative decay at a constant rate; the thermal scenario beyond the lowest order; the change of
$g_*$ at $T_{\rm osc}$ beyond the evaluation at $H=m_a$; the corrections beyond the ladder of Stage 3.

# Appendix A. Definitions

- **Dark matter, dark energy**: the pressureless matter that is not made of the particles of the Standard Model, with
  $\Omega_ch^2=0.120$ today [R:CI-PLANCK]; the component with negative pressure that makes the expansion accelerate.
- **Misalignment mechanism**: the production of a cold gas of axions by the oscillation of a uniform field that was
  frozen away from the minimum of its potential.
- **Adiabatic invariant**: a quantity that stays constant when a parameter of an oscillator changes slowly compared with
  its period; here the number of axions per comoving volume.
- **Entropy density** $s$: of the radiation, $\tfrac{2\pi^2}{45}g_{*s}T^3$; constant per comoving volume.
- **Quality problem**: the need for any explicit breaking of the symmetry of an axion to be extremely small.
- **Hilltop**: the maximum of the axion potential.
- **Equation of state** $w$: pressure divided by energy density; $-1$ for a cosmological constant, $0$ for cold matter.

# Appendix B. Symbols

| symbol | meaning |
|:--|:--|
| $\mho$, $\mathcal Z_\mu$, $\zeta$ | the dark spinor, the zeugon field, the zeugon particle |
| $a$, $\theta$, $\theta_i$, $f_a$, $m_a$, $V_a$ | axion field, angle, initial angle, decay constant, mass, potential |
| $C(\theta_i)$, $x$ | misalignment factor, $m_at$ |
| $n_a$, $s$, $s_0$, $g_*$, $g_{*s}$, $T$, $T_{\rm osc}$ | axion number density, entropy density (today), relativistic species, temperature, temperature of release |
| $H$, $H_0$, $t$, $a$ (scale factor), $N$ | Hubble rate (today), time, scale factor, $\ln a$ |
| $M_{\rm Pl}$ | reduced Planck mass |
| $\Omega_ah^2$, $\Omega_ch^2$, $\Omega_m$, $\Omega_r$, $\Omega_{\rm DE}$, $\rho_{\rm c}$, $\rho_{\rm DE}$ | density parameters, critical and dark-energy densities |
| $\rho_m$, $\rho_r$ | densities of matter and radiation in units $H_0=M_{\rm Pl}=1$ |
| $\Lambda_{\rm UV}$, $\Lambda_P$ | cutoff, Preskill bound |
| $g6$, $G_6$, $M_6$ | six-field coupling, dimensionless and dimensionful, and its natural scale |
| $\Delta_{\rm L}$, $M_\zeta$, $\sigma_{\rm L}$, $\sigma_{\rm R}$ | quasi-particle L mass, zeugon mass, amplitude modes |
| $\kappa$, $\lambda$ | couplings of Stage 3 |
| $\varepsilon$, $w_0$ | distance of the start from the hilltop, equation of state today |
| $\Delta_{\rm R}$, $\Delta_X$ ($X=\rm L,R$) | quasi-particle R mass; mass of the quasi-particle of type $X$ |
| $\phi_X$, $\theta_X$, $Z_X$, $F_X$, $q_X$, $g_\zeta$ | pair field of channel $X$, its phase, kinetic coefficient, decay constant $F_X^2=2Z_X\Delta_X^2$, zeugon charge of the Weyl field of channel $X$ ($q_{\rm L}=2$, $q_{\rm R}=1$), zeugon gauge coupling |
| $m_{\sigma X}$, $c_X$, $A_X$, $B_X$, $C_X$ | mass of the amplitude mode $\sigma_X$; $\theta_X=c_Xa$ in the unitary gauge; its couplings to a zeugon and an axion, to two axions, to two zeugons |
| $\Gamma$, $\Gamma_{aa}$, $\Gamma_{\mathcal Za}$, $\Gamma_{\mathcal Z\mathcal Z}$ | decay width; partial widths of an amplitude mode |
| $\chi$, $M$, $\bar M$ | either quasi-particle in the graviton-exchange section, its mass, reduced Planck mass $2.435\times10^{18}$ GeV |
| $H_I$, $T_{\rm rh}$, $T_{\rm max}$ | Hubble rate during inflation; reheating temperature; its largest value allowed by the isocurvature bound |
| $J$, $Y_\chi$ | yield integral; number density of one species divided by the entropy density |
| $\rho_\phi$, $\rho_R$, $\Gamma_\phi$ | energy densities of inflaton and radiation after inflation; decay rate of the inflaton |
| $\Psi_X$, $T'$, $\xi_h$, $g_d$ | Majorana field of quasi-particle $X$; dark temperature; $T'/T$ at the hot epoch; dark degrees of freedom then ($5.5$) |
| $\langle\sigma v\rangle$, $\Delta N_{\rm eff}$ | thermally averaged annihilation rate; extra effective number of neutrino species |
