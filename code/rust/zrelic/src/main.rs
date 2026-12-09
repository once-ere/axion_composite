//! zrelic -- PROJECT axion_composite, revision 8 of Stage 4 (dark matter): the relic densities of the quasi-particles
//! and of the stable zeugon in the scenario of a dark sector that was once hot.
//!
//! Every time integration uses CVODE (BDF, dense Newton) of the pure-Rust SUNDIALS 7.8.0 port (crate `odes`); the
//! Runge-Kutta method of order 4 is never used.
//!
//! WHY.  The zeugon is stable: charge conjugation is a symmetry of the model, the zeugon is odd under it, the axion and
//! the amplitude mode are even, and every other odd state is heavier.  Whether the relic zeugons exceed the observed
//! density of dark matter depends on how fast they are removed once the dark sector is colder than their mass.  This
//! program computes, at tree level in the effective theory of the condensed phase, both processes that remove zeugons
//! and the process that makes them, and solves the Boltzmann equations of the quasi-particles and of the zeugon
//! together:
//!   (1) annihilation zeta zeta -> a a, through the amplitude mode sigma (s-channel) and the relative amplitude mode
//!       chi (t- and u-channels);
//!   (2) conversion on the relic quasi-particles, zeta Psi -> Psi a, through the quasi-particle (s- and u-channels)
//!       and chi (t-channel); it removes one zeugon and leaves the number of quasi-particles unchanged;
//!   (3) (revision 8) annihilation of a quasi-particle and its own antiparticle, Psi Psibar -> zeta zeta and
//!       -> zeta a, with the threshold (s-wave) value of its tree-level cross-section (ZR15), which makes two zeugons
//!       or one; the inverse reactions follow from detailed balance.
//!
//! EFFECTIVE THEORY (unitary gauge; every mass in units of the quasi-particle mass M = Delta of the HS vacuum of set A;
//! metric (+,-,-,-)).
//!   Pair fields Phi_L = (v + s_L) e^{i theta/2}/sqrt2 and Phi_R = (v + s_R) e^{-i theta/2}/sqrt2, both of zeugon
//!   charge 1, covariant derivative D = d - i g Z, decay constant F = sqrt2 v, axion a = F theta/2,
//!   sigma = (s_L + s_R)/sqrt2 (even under charge conjugation), chi = (s_L - s_R)/sqrt2 (odd), zeugon mass M_z = g F.
//!   Expanding |D Phi_L|^2 + |D Phi_R|^2 gives
//!     (1/2)(da)^2 + (1/2) M_z^2 Z.Z + (1/F) sigma (da)^2 + (M_z^2/F) sigma Z.Z - (2 M_z/F) chi Z.da
//!   plus terms with two heavy fields, which do not enter the tree amplitudes below.
//!   The quasi-particles of the left-handed pair form the Dirac field Psi = (mho1_L, conj(mho2_L)) of mass M; its two
//!   chiral components carry the zeugon charges 2 and 1, and the phase and the size of Phi_L enter its mass term
//!   -M (1 + s_L/v) Psibar exp(i theta gamma5/2) Psi.  To first order in the fields:
//!     g Psibar gamma^mu (QV - QA gamma5) Psi Z_mu - i y a Psibar gamma5 Psi - y (sigma + chi) Psibar Psi,
//!     QV = 3/2, QA = 1/2, y = M/F.
//!   The right-handed pair gives the same couplings after the relabelling Z -> -Z, chi -> -chi, so both pairs have the
//!   same cross-sections.  The relative amplitude mode has the mass of the amplitude mode, m_chi = m_sigma.
//!   The amplitude mode decays into two axions and two zeugons, its width is large (ZR10), and its pole
//!   s = m_sigma^2 = 4 M^2 lies inside the physical region of zeta zeta -> a a.  The thermal averages therefore use the
//!   propagator 1/(s - m_sigma^2 + i Im Pi(s)) with the one-loop Im Pi(s) of these two decay channels; the checks of
//!   the Feynman rules (ZR02) use the tree-level propagator.  The decay into two quasi-particles opens at s = 4 M^2,
//!   where the effective theory ends; it is not included, and that region enters the thermal averages with a weight
//!   below e^{-1.17 x}.
//!
//! FEYNMAN RULES (vertex = i times the coefficient in the Lagrangian; d -> -i p for an incoming and +i k for an
//! outgoing particle) and the amplitudes iM used here:
//!   zeta(p1,e1) zeta(p2,e2) -> a(k1) a(k2):
//!     iM = i (4 M_z^2/F^2) [ (k1.k2)(e1.e2)/(s - m_s^2) + (e1.k1)(e2.k2)/(t - m_c^2) + (e1.k2)(e2.k1)/(u - m_c^2) ];
//!   zeta(p1,e) Psi(p2) -> Psi(p3) a(k):  iM = ubar(p3) Gamma u(p2) with
//!     Gamma = -g y [ gamma5 (Ps/ + M) e/ Q/(s - M^2) + e/ Q (Pu/ + M) gamma5/(u - M^2) ]
//!             + (2 M_z/F) y (e.k)/(t - m_c^2),        Q = QV - QA gamma5,  Ps = p1 + p2,  Pu = p2 - k.
//!   For the antiparticle of Psi the same formula holds with QV -> -QV (the vector current is odd and the axial current,
//!   the scalar and the pseudoscalar densities are even under charge conjugation).
//!   Goldstone-boson equivalence: for a longitudinal zeugon at high energy these amplitudes approach those of the eaten
//!   phase G = F theta_+, which couples, in the theory without the gauge field, exactly like the axion:
//!     -i y G Psibar gamma5 Psi,  (1/F) sigma (dG)^2,  (2/F) chi dG.da,  (y/F) G a Psibar Psi;
//!   the last coupling comes from the second order of the mass term -M Psibar exp(i (G + a) gamma5/F) Psi.
//!   In the theory without the gauge field the eaten phase is massless, so its amplitudes are evaluated on light-like
//!   momenta at the same s and angle.
//!
//! NAMES (program -> symbols of the dark-matter document, Section 7).  The program writes the covariant derivative
//!   D = d - i g Z and the document D = d + i g_zeta Z (the same operator), so the program's Z is the NEGATIVE of the
//!   document's zeugon field, and every coupling with an odd number of zeugon fields has the opposite sign in the
//!   document; Phi_L, Phi_R, the axion a and the eaten phase G are the same fields in both.  For the same reason the
//!   Ward identity, which replaces the polarization vector of a zeugon by its four-momentum divided by M_z, gives the
//!   factor -i per longitudinal zeugon here and +i for the zeugon field of the document (both give -1 for two).
//!   Masses and couplings: M -> M, the quasi-particle mass (= Delta of HS; in the condensation programs M is the
//!   zeugon mass); M_z -> M_zeta; m_s, m_sigma -> m_sigma; m_c, m_chi -> m_rel; g -> g_zeta; y -> y_qp; F -> F;
//!   v -> F/sqrt2.
//!   Fields: Z -> -Z_mu (the zeugon); a -> a_ax (the axion); G -> G_eat (the eaten phase); sigma -> s_amp and
//!   chi -> s_rel (the amplitude modes); s_L, s_R -> sqrt2 times the changes of the moduli of Phi_L, Phi_R;
//!   Psi, Psibar -> Psi_qp, Psibar_qp; mho1_L, mho2_L -> mho_1L, mho_2L; gamma5 -> gamma^ch;
//!   Q = QV - QA gamma5 -> 3/2 - (1/2) gamma^ch; Gamma in the conversion amplitude -> the Dirac matrix between the
//!   spinors (not a width).
//!   Phases: theta -> 2 theta_ax (twice the axion phase; not the shifted variable theta of the axion-potential
//!   programs); theta_+ -> G_eat/F, the common phase of the pair fields (not the angle theta_+ of the comparison
//!   document, which is the sum of the two phases).
//!   Kinematics: s, t, u in the amplitudes, in W(s) and in Pi(s) -> the Mandelstam variables s-hat, t-hat, u-hat;
//!   e, e1, e2 -> the polarization vectors epsilon_1, epsilon_2; k at 1000 km/s -> k_cm; r in ZR10 and in the
//!   width formula -> r_zeta = M_zeta^2/m_sigma^2; sigma in sigma v and sigma/M -> a cross-section.
//!   Relic: s in Y = n/s and in s <sigma v> -> the entropy density s; Y_q, Y_z, Y_q,eq, Y_z,eq -> Y_qp, Y_zeta,
//!   Y_qp,eq, Y_zeta,eq; x -> M/T_d; lam_q, lam_z, lam_c -> cal-J <sigma_ann v_rel>, cal-J <sigma_zetazeta v_rel>,
//!   cal-J <sigma_conv v_rel>, with cal-J = s (1 + gam/3)/(x H) the factor of the Boltzmann equations;
//!   c_ann -> c_ann (<sigma_ann v_rel> = c_ann/M^2); b_zz -> b_zetazeta, the fraction of the annihilations of
//!   quasi-particles into two zeugons; alpha_V -> alpha_V = alpha_zeta Q_V^2;
//!   gam -> d ln g_ds/d ln T_d; K0, K1, K2 -> K_0, K_1, K_2; Omega_z -> Omega_zeta.
//!   Widths and Sommerfeld factors: Gamma(sigma -> a a), Gamma(sigma -> zeta zeta) -> Gamma_sigma,ax,
//!   Gamma_sigma,zeta; Gamma(chi -> zeta a) -> Gamma_rel; alpha -> alpha_sigma; mu -> m_red; kappa -> b_Som (not kappa_4f of the condensation
//!   programs); S -> S_Som; rho -> m_sigma r, the scaled distance (not an energy density); phi -> the radial function
//!   of the zero-energy scattering state.
//!
//! CHECKS (each prints "CHECK <id>-rs PASS|FAIL ..." to reports/zrelic_rust.txt)
//!   ZR01  tools: Clifford algebra of the gamma matrices, gamma5 = i gamma0 gamma1 gamma2 gamma3; the recurrence
//!         K2 = K0 + (2/x) K1 of the Bessel functions computed by quadrature; Gauss-Legendre exact for polynomials.
//!   ZR02  zeta zeta -> a a (tree-level propagator): the polarization sum at threshold equals the closed form
//!         16 M_z^4/F^4 (3A^2 + 2AB + B^2), A = 2 M_z^2/(m_s^2 - 4 M_z^2), B = 2 M_z^2/(M_z^2 + m_c^2); the s-channel
//!         alone gives sigma v = M_z^6/(3 pi F^4 (m_s^2 - 4 M_z^2)^2); at high energy the longitudinal amplitude equals
//!         minus the Goldstone amplitude (light-like momenta) and tends to (m_s^2 + 2 m_c^2)/F^2; on the massive
//!         momenta of the zeugons the Goldstone amplitude is off its mass shell and differs from minus the
//!         longitudinal amplitude by 4 M_z^2/F^2 (the leading E^2 terms cancel, so this term of order M_z^2/F^2 is
//!         not suppressed at high energy).
//!   ZR03  zeta Psi -> Psi a: equal summed |M|^2 on a quasi-particle and on its antiparticle (CP); Ward identity:
//!         with the polarization replaced by p1/M_z the zeugon matrix equals the Goldstone matrix between on-shell
//!         spinors, at every energy, for the quasi-particle and its antiparticle; at high energy the longitudinal
//!         amplitude equals the Goldstone amplitude; threshold value.
//!   ZR04  thermal averages (Gondolo-Gelmini; unequal masses): constant cross-section gives the mean Moller speed
//!         4/sqrt(pi x) (1 - 25/(16 x)) to first order in 1/x; interpolation errors of the tables; non-relativistic
//!         limits of both processes.
//!   ZR05  the coupled solver reproduces the masses that give Omega h^2 = 0.120 for the quasi-particles alone at
//!         xi_h = 1, 0.8691405 (the N_eff limit), 0.7, 0.5, 0.3 (cross-section c_ann/M^2 of ZR15, the masses of the
//!         dark-matter program).
//!   ZR06  zeugon relic from the annihilation of zeugons alone, without the conversion and without the zeugons made
//!         by the annihilation of quasi-particles (the s-channel threshold value as a constant; the s-channel and the
//!         full annihilation with their temperature dependence); after freeze-out the solver obeys
//!         1/Y(x_end) - 1/Y(x1) = Int lam_z dx.
//!   ZR07  zeugon relic with the conversion on the relic quasi-particles, first without the zeugons made by
//!         annihilation (the quasi-particle relic is unchanged; after freeze-out the solver obeys the closed solution
//!         of du/dx = lam_z + 4 lam_c Y_q u, u = 1/Y_z), then with them (all three processes, the full system); the
//!         bookkeeping of the new terms: with the removal of zeugons switched off, 4 Y_q + Y_z is conserved if every
//!         annihilation gives two zeugons and 2 Y_q + Y_z if every annihilation gives one.
//!   ZR08  sensitivity: the zeugon relic of the full system at the benchmark xi_h = 0.5 when the conversion rate is
//!         multiplied by f; the factors at which the zeugons make 100, 10 and 1 per cent of the observed density.
//!   ZR09  two-component dark matter: the mass M for which quasi-particles and zeugons together give 0.120, for the
//!         full system, without the zeugons made by annihilation, and without the conversion.
//!   ZR10  widths of the amplitude mode: the explicit polarization sum of sigma -> zeta zeta against the closed form
//!         (m^3/(32 pi F^2)) sqrt(1 - 4r)(1 - 4r + 12 r^2); side results (unitarity bound on the self-interaction of
//!         the quasi-particles; the width at the zeugon threshold).
//!   ZR11  Sommerfeld factors at zero relative velocity from the radial Schroedinger equation (CVODE) for the Yukawa
//!         potentials of sigma exchange between two zeugons and between a zeugon and a quasi-particle; the
//!         weak-coupling expansion S = 1 + 2 kappa + (1 + 2 ln 2) kappa^2, kappa = 2 mu alpha/m_sigma, is reproduced.
//!   ZR12  what the two-component solution (ZR09, with the conversion) implies: the cutoff Lambda_UV = M/Delta; the
//!         vacuum energy of the dark sector, c_vac Lambda_UV^4 with c_vac = (n_B - n_F)/(16 pi^2) + V_min(CJT) (n_B = 2,
//!         n_F = 8), against the observed rho_DE = (1 - Omega_m - Omega_r) rho_crit (rho_DE and the overshoot at the
//!         quasi-particle-only cutoff of the benchmark must equal, digit for digit, the values printed by the
//!         dark-energy program of Stage 4); the largest xi_h allowed by the ACT DR6 values of N_eff (same rule as
//!         xi_max) and the two-component and quasi-particle-only masses there; at the benchmark xi_h = 0.5 the zeugon
//!         mass, the decay constant, the unitarity bounds at 1000 km/s on the scattering of two quasi-particles, of two
//!         zeugons and of a zeugon on a quasi-particle, and the Born transfer
//!         cross-section of zeugon exchange (whose value at the quasi-particle-only benchmark must equal, digit for
//!         digit, the one printed by the dark-energy program); the zero-velocity Sommerfeld factors of ZR11 applied to
//!         both rates (an estimate of their effect on the mass); the share of the dark entropy that the relic
//!         quasi-particles and zeugons keep when the microwave background is released (bounded by the Sackur-Tetrode
//!         entropy of a non-relativistic gas at the dark temperature), which the extra radiation Delta N_eff of Stage 4
//!         counts in the axion.
//!   ZR14  width of the relative amplitude mode chi -> zeta a: the explicit polarization sum against the closed form
//!         (m^2 - M_z^2)^3/(16 pi F^2 m^3) = 2 Gamma(sigma -> a a)(1 - r)^3; the limit of a light zeugon against the
//!         eaten phase (equivalence); the decay into two quasi-particles, which closes at m_chi = 2M.
//!   ZR15  annihilation of the quasi-particles at tree level, Psi Psibar -> zeta zeta and -> zeta a (the channels whose
//!         amplitudes start in an s wave) and -> a a: sigma v of a pair at rest from the explicit amplitudes against
//!         the closed forms of c_ann (and, digit for digit, the value printed by the dark-matter program); checks of
//!         the normalization (the two-photon limit, pi alpha^2/M^2), of current conservation for QA = 0, of the
//!         crossing from the conversion and of its Ward identity, of the two forms of the axion coupling; the
//!         comparison with the estimate pi (2 alpha_zeta)^2/M^2 and the mass of the quasi-particles at the benchmark
//!         xi_h = 0.5 with that estimate.  (ZR13 is the number of a check of the Wolfram program only.)
//!
//! CITED INPUTS: reduced Planck mass 2.435e18 GeV; rho_crit/h^2 = 1.05375e-5 GeV cm^-3; s0 = 2891.2 cm^-3;
//!   T0 = 2.7255 K (Review of Particle Physics, PDG 2024, Astrophysical constants); Omega_c h^2 = 0.120, h = 0.674,
//!   Omega_m = 0.315 (Planck 2018 VI, A&A 641 A6); k_B = 8.617333262e-5 eV/K (exact in the SI); Standard Model
//!   N_eff = 3.044 (Bennett et al., JCAP 04 (2021) 073); N_eff = 2.86 +- 0.13, and 2.89 +- 0.11 with BBN data
//!   (Calabrese et al., ACT DR6 extended models, arXiv:2503.14454); redshift of last scattering z_* = 1089.9 (Planck
//!   2018 VI, Table 2); Born transfer cross-section of a Yukawa
//!   potential (Feng, Kaplinghat & Yu, PRL 104 151301, 2010) and the bound sigma/M < 1 cm^2/g (Markevitch et al., ApJ
//!   606 819, 2004); plateau
//!   values of the effective numbers of relativistic degrees of freedom of the Standard Model (Kolb & Turner, The
//!   Early Universe, 1990); thermal average of sigma v (Gondolo & Gelmini, Nucl. Phys. B 360 (1991) 145; Edsjo &
//!   Gondolo, Phys. Rev. D 56 (1997) 1879); Sommerfeld factor as the squared wave function at the origin of the
//!   zero-energy scattering state and the unitarity bound sigma <= 4 pi/k^2 of one partial wave (standard quantum
//!   mechanics).
//! INPUTS FROM THE PROJECT: data/condensate/summary.csv (the HS vacuum of set A and the CJT condensation energy
//!   V_min, in units of the cutoff); reports/dmde_rust.txt (the dark-energy density and the overshoot printed by the
//!   dark-energy program, compared in ZR12).
//! OUTPUT: reports/zrelic_rust.txt, data/zrelic/*.csv
//! RUN:    cargo run --release --manifest-path code/rust/Cargo.toml -p zrelic
#![allow(non_snake_case)]

use odes::cv;
use std::f64::consts::PI;
use std::fs;
use std::ops::{Add, Mul, Neg, Sub};
use std::sync::OnceLock;
use std::time::Instant;

// ------------------------------------------------------------------ cited constants
const MPL: f64 = 2.435e18; // reduced Planck mass (GeV)
const RHOC_PER_H2_CM3: f64 = 1.05375e-5; // GeV cm^-3
const S0_CM3: f64 = 2891.2; // cm^-3
const HBARC: f64 = 1.97326980e-14; // GeV cm
const GEV_IN_G: f64 = 1.78266192e-24; // grams per GeV
const OMEGA_C_H2: f64 = 0.120;
const C_KM_S: f64 = 2.99792458e5;
/// Symmetric (uncondensed) dark sector: g_d = 2 + (7/8) 8 = 9; the Standard Model with every particle relativistic.
const G_DARK_HOT: f64 = 9.0;
const G_SM_HOT: f64 = 106.75;
/// Standard Model entropy degrees of freedom when the neutrinos decouple (Kolb & Turner).
const G_SM_NUDEC: f64 = 10.75;
/// N_eff: Standard Model value 3.044; measured 2.99 +- 0.17 (Planck 2018 VI, A&A 641 A6).
const NEFF_SM: f64 = 3.044;
const NEFF_OBS: f64 = 2.99;
const NEFF_ERR: f64 = 0.17;
/// N_eff of the ACT DR6 analysis of extended models: alone, and combined with BBN data (value, error).
const NEFF_ACT: [(f64, f64); 2] = [(2.86, 0.13), (2.89, 0.11)];
/// The observed dark-energy density: h, Omega_m, T0 (K) and k_B (GeV/K).
const H_LITTLE: f64 = 0.674;
const OMEGA_M: f64 = 0.315;
const T0_K: f64 = 2.7255;
const KB: f64 = 8.617333262e-14;
/// Redshift of last scattering (Planck 2018 VI, Table 2), used as 1089.9.
const Z_STAR: f64 = 1089.9;
/// Riemann zeta(3), for the number density (zeta(3)/pi^2) T^3 of one massless bosonic degree of freedom.
const ZETA3: f64 = 1.2020569031595942;
/// End of every freeze-out integration, x = M/T_d.
const X_END: f64 = 1e5;
/// Start of every freeze-out integration (the masses of the condensed phase are taken at zero temperature below M/3).
const X_START: f64 = 3.0;
/// The temperature ratios xi_h = T_d/T of the hot epoch in the quasi-particle scenario of Stage 4: 1; the largest value
/// allowed by N_eff, from Delta N_eff = (4/7) (9 x 10.75/106.75)^(4/3) xi_h^4 <= 2.99 + 2 (0.17) - 3.044 (all dark
/// entropy ends in the light axion), which gives xi_max = 0.8691405; 0.7; 0.5; 0.3.  The exact xi_max is used, as in
/// Stage 4 (the rounded 0.8691 changes M by 3e-5).
fn xi_list() -> [f64; 5] {
    [1.0, xi_bound(NEFF_OBS, NEFF_ERR), 0.7, 0.5, 0.3]
}
/// The largest xi_h for which Delta N_eff = (4/7) (9 x 10.75/106.75)^(4/3) xi_h^4 stays two standard deviations above
/// a measured N_eff (value neff, error err), the Standard Model value 3.044 being subtracted.
fn xi_bound(neff: f64, err: f64) -> f64 {
    let c9 = 4.0 / 7.0 * (G_DARK_HOT * G_SM_NUDEC / G_SM_HOT).powf(4.0 / 3.0);
    ((neff + 2.0 * err - NEFF_SM) / c9).powf(0.25)
}
/// Masses (GeV) that give Omega h^2 = 0.120 for the quasi-particles alone with one amplitude mode in the dark entropy
/// (quasi-particle scenario of Stage 4) at the five values of xi_list(); recomputed here (ZR05).
const M_DMDE: [f64; 5] = [2.13390e4, 2.34044e4, 2.66759e4, 3.22690e4, 4.27198e4];

fn cm3() -> f64 {
    HBARC.powi(3)
}
fn rho_crit_per_h2() -> f64 {
    RHOC_PER_H2_CM3 * cm3()
}
fn s0() -> f64 {
    S0_CM3 * cm3()
}

// ------------------------------------------------------------------ complex numbers and Dirac matrices
#[derive(Clone, Copy, Debug, PartialEq)]
struct C {
    re: f64,
    im: f64,
}
const C0: C = C { re: 0.0, im: 0.0 };
const C1: C = C { re: 1.0, im: 0.0 };
const CI: C = C { re: 0.0, im: 1.0 };
impl C {
    fn conj(self) -> C {
        C { re: self.re, im: -self.im }
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
}
impl Add for C {
    type Output = C;
    fn add(self, o: C) -> C {
        C { re: self.re + o.re, im: self.im + o.im }
    }
}
impl Sub for C {
    type Output = C;
    fn sub(self, o: C) -> C {
        C { re: self.re - o.re, im: self.im - o.im }
    }
}
impl Mul for C {
    type Output = C;
    fn mul(self, o: C) -> C {
        C { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}
impl Mul<f64> for C {
    type Output = C;
    fn mul(self, o: f64) -> C {
        C { re: self.re * o, im: self.im * o }
    }
}
impl Neg for C {
    type Output = C;
    fn neg(self) -> C {
        C { re: -self.re, im: -self.im }
    }
}
/// A 4x4 complex matrix (row, column).
type M4 = [[C; 4]; 4];
fn mzero() -> M4 {
    [[C0; 4]; 4]
}
fn mid() -> M4 {
    let mut a = mzero();
    for (i, row) in a.iter_mut().enumerate() {
        row[i] = C1;
    }
    a
}
fn mmul(a: &M4, b: &M4) -> M4 {
    let mut c = mzero();
    for i in 0..4 {
        for k in 0..4 {
            let aik = a[i][k];
            if aik.re == 0.0 && aik.im == 0.0 {
                continue;
            }
            for j in 0..4 {
                c[i][j] = c[i][j] + aik * b[k][j];
            }
        }
    }
    c
}
fn madd(a: &M4, b: &M4) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = c[i][j] + b[i][j];
        }
    }
    c
}
fn msub(a: &M4, b: &M4) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = c[i][j] - b[i][j];
        }
    }
    c
}
fn mscale(a: &M4, z: C) -> M4 {
    let mut c = *a;
    for row in c.iter_mut() {
        for x in row.iter_mut() {
            *x = *x * z;
        }
    }
    c
}
fn mscale_r(a: &M4, r: f64) -> M4 {
    let mut c = *a;
    for row in c.iter_mut() {
        for x in row.iter_mut() {
            *x = *x * r;
        }
    }
    c
}
fn mdag(a: &M4) -> M4 {
    let mut c = mzero();
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = a[j][i].conj();
        }
    }
    c
}
fn mtr(a: &M4) -> C {
    a[0][0] + a[1][1] + a[2][2] + a[3][3]
}
fn mmaxabs(a: &M4) -> f64 {
    a.iter().flat_map(|r| r.iter()).map(|z| z.abs()).fold(0.0, f64::max)
}
/// Dirac matrices in the chiral representation: gamma^0 = [[0, 1], [1, 0]], gamma^k = [[0, sigma^k], [-sigma^k, 0]],
/// gamma5 = diag(-1, -1, 1, 1).
struct Dirac {
    g: [M4; 4],
    g5: M4,
}
fn dirac() -> &'static Dirac {
    static D: OnceLock<Dirac> = OnceLock::new();
    D.get_or_init(|| {
        let s1 = [[C0, C1], [C1, C0]];
        let s2 = [[C0, -CI], [CI, C0]];
        let s3 = [[C1, C0], [C0, -C1]];
        let mut g = [mzero(); 4];
        for i in 0..2 {
            g[0][i][i + 2] = C1;
            g[0][i + 2][i] = C1;
        }
        for (k, s) in [s1, s2, s3].iter().enumerate() {
            for i in 0..2 {
                for j in 0..2 {
                    g[k + 1][i][j + 2] = s[i][j];
                    g[k + 1][i + 2][j] = -s[i][j];
                }
            }
        }
        let mut g5 = mzero();
        for i in 0..2 {
            g5[i][i] = -C1;
            g5[i + 2][i + 2] = C1;
        }
        Dirac { g, g5 }
    })
}
/// Minkowski four-vector with upper (contravariant) components.
type V4 = [f64; 4];
fn dot(a: &V4, b: &V4) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn vadd(a: &V4, b: &V4) -> V4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
fn vsub(a: &V4, b: &V4) -> V4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}
/// p/ = gamma^mu p_mu = gamma^0 p^0 - gamma^k p^k.
fn slash(p: &V4) -> M4 {
    let d = dirac();
    let mut a = mscale_r(&d.g[0], p[0]);
    for k in 1..4 {
        a = madd(&a, &mscale_r(&d.g[k], -p[k]));
    }
    a
}
/// The three real polarization vectors of a massive vector of mass m, energy e and momentum of size pa along +z
/// (dir = +1) or -z (dir = -1): two transverse ones and the longitudinal (pa, 0, 0, dir e)/m.
fn pols(e: f64, pa: f64, m: f64, dir: f64) -> [V4; 3] {
    [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [pa / m, 0.0, 0.0, dir * e / m]]
}

// ------------------------------------------------------------------ quadrature, Bessel functions, spline, roots
/// Gauss-Legendre nodes and weights on [-1, 1] (Newton iteration on P_n).
fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        for _ in 0..100 {
            let (mut p1, mut p2) = (1.0, 0.0);
            for j in 0..n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j + 1) as f64 * z * p2 - j as f64 * p3) / (j + 1) as f64;
            }
            let pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            x[i] = z;
            w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
            if (z - z1).abs() < 1e-15 {
                break;
            }
        }
    }
    (x, w)
}
fn gl10() -> &'static (Vec<f64>, Vec<f64>) {
    static GL: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    GL.get_or_init(|| gauss_legendre(10))
}
fn gl8() -> &'static (Vec<f64>, Vec<f64>) {
    static GL: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    GL.get_or_init(|| gauss_legendre(8))
}
/// e^x K_n(x) for n = 0, 1, 2, from K_n(x) = Int_0^oo exp(-x cosh t) cosh(n t) dt (composite Gauss-Legendre on
/// [0, acosh(1 + 80/x)], where the integrand has fallen by e^-80).
fn kn_scaled(n: i32, x: f64) -> f64 {
    let (gx, gw) = gl10();
    let tmax = (1.0 + 80.0 / x).acosh();
    let npan = 8;
    let h = tmax / npan as f64;
    let mut acc = 0.0;
    for k in 0..npan {
        for i in 0..10 {
            let t = h * (k as f64 + 0.5 * (gx[i] + 1.0));
            acc += 0.5 * h * gw[i] * (-x * (t.cosh() - 1.0)).exp() * (n as f64 * t).cosh();
        }
    }
    acc
}
/// Natural cubic spline through (x_i, y_i), x increasing.
struct Spline {
    x: Vec<f64>,
    y: Vec<f64>,
    m: Vec<f64>, // second derivatives at the nodes
}
impl Spline {
    fn new(x: Vec<f64>, y: Vec<f64>) -> Spline {
        let n = x.len();
        let mut m = vec![0.0; n];
        let mut c = vec![0.0; n];
        let mut d = vec![0.0; n];
        // tridiagonal system for the interior second derivatives (Thomas algorithm), m_0 = m_{n-1} = 0
        for i in 1..n - 1 {
            let h0 = x[i] - x[i - 1];
            let h1 = x[i + 1] - x[i];
            let a = h0 / 6.0;
            let b = (h0 + h1) / 3.0;
            let cc = h1 / 6.0;
            let r = (y[i + 1] - y[i]) / h1 - (y[i] - y[i - 1]) / h0;
            let denom = b - a * c[i - 1];
            c[i] = cc / denom;
            d[i] = (r - a * d[i - 1]) / denom;
        }
        for i in (1..n - 1).rev() {
            m[i] = d[i] - c[i] * m[i + 1];
        }
        Spline { x, y, m }
    }
    fn eval(&self, t: f64) -> f64 {
        let n = self.x.len();
        let t = t.clamp(self.x[0], self.x[n - 1]);
        let (mut lo, mut hi) = (0usize, n - 1);
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if self.x[mid] > t { hi = mid } else { lo = mid }
        }
        let h = self.x[hi] - self.x[lo];
        let a = (self.x[hi] - t) / h;
        let b = (t - self.x[lo]) / h;
        a * self.y[lo] + b * self.y[hi] + ((a * a * a - a) * self.m[lo] + (b * b * b - b) * self.m[hi]) * h * h / 6.0
    }
}
/// Root of f on [a, b] with f(a) f(b) <= 0 by the Illinois variant of regula falsi (the bracket is kept and the
/// convergence is superlinear).  Stops when |f| <= ftol or the bracket is narrower than xtol.  Returns the root and the
/// number of evaluations.
fn root_illinois<Ff: Fn(f64) -> f64>(f: Ff, a: f64, b: f64, xtol: f64, ftol: f64) -> Result<(f64, usize), String> {
    let (mut a, mut b) = (a, b);
    let (mut fa, mut fb) = (f(a), f(b));
    let mut nev = 2;
    if !(fa.is_finite() && fb.is_finite()) || fa * fb > 0.0 {
        return Err(format!("no sign change on [{:.6e}, {:.6e}]: f = {:.6e}, {:.6e}", a, b, fa, fb));
    }
    if fa == 0.0 {
        return Ok((a, nev));
    }
    if fb == 0.0 {
        return Ok((b, nev));
    }
    let mut side = 0;
    for _ in 0..200 {
        let c = (a * fb - b * fa) / (fb - fa);
        let fc = f(c);
        nev += 1;
        if fc.abs() <= ftol || (b - a).abs() <= xtol {
            return Ok((c, nev));
        }
        if fc * fb > 0.0 {
            b = c;
            fb = fc;
            if side == -1 {
                fa *= 0.5;
            }
            side = -1;
        } else {
            a = c;
            fa = fc;
            if side == 1 {
                fb *= 0.5;
            }
            side = 1;
        }
    }
    Err("no convergence in 200 steps".into())
}
/// Apply f to every item on its own thread (std::thread::scope) and return the results in order.
fn par_map<T: Sync, R: Send, F: Fn(&T) -> R + Sync>(items: &[T], f: F) -> Vec<R> {
    std::thread::scope(|sc| {
        let f = &f;
        let hs: Vec<_> = items.iter().map(|it| sc.spawn(move || f(it))).collect();
        hs.into_iter().map(|h| h.join().expect("worker thread")).collect()
    })
}

// ------------------------------------------------------------------ the model: parameters in units of M
#[derive(Clone, Copy)]
struct Par {
    m: f64,  // quasi-particle mass (= 1)
    mz: f64, // zeugon mass
    f: f64,  // decay constant
    ms: f64, // amplitude mode sigma
    mc: f64, // relative amplitude mode chi
    g: f64,  // zeugon coupling, M_z = g F
    y: f64,  // quasi-particle couplings to the axion and to sigma, chi: M/F
    qv: f64, // vector charge of Psi
    qa: f64, // axial charge of Psi
}
/// Mandelstam s, t = (p1 - k1)^2, u = (p1 - k2)^2.
fn mandelstam(p1: &V4, p2: &V4, k1: &V4, k2: &V4) -> (f64, f64, f64) {
    let ps = vadd(p1, p2);
    let qt = vsub(p1, k1);
    let qu = vsub(p1, k2);
    (dot(&ps, &ps), dot(&qt, &qt), dot(&qu, &qu))
}
/// Imaginary part of the one-loop self-energy of the amplitude mode at s from its decays into two axions and (above
/// s = 4 M_z^2) two zeugons: Im Pi(s) = sqrt(s) Gamma(sqrt(s)) = (s^2/(32 pi F^2)) [1 + sqrt(1 - 4r)(1 - 4r + 12 r^2)],
/// r = M_z^2/s.
fn im_pi_sigma(pr: &Par, s: f64) -> f64 {
    let r = pr.mz * pr.mz / s;
    let zz = if 4.0 * r < 1.0 { (1.0 - 4.0 * r).sqrt() * (1.0 - 4.0 * r + 12.0 * r * r) } else { 0.0 };
    s * s / (32.0 * PI * pr.f * pr.f) * (1.0 + zz)
}
/// Propagator of the amplitude mode: 1/(s - m_sigma^2 + i Im Pi(s)) (width = true) or 1/(s - m_sigma^2).
fn prop_sigma(pr: &Par, s: f64, width: bool) -> C {
    let d = s - pr.ms * pr.ms;
    if !width {
        return C { re: 1.0 / d, im: 0.0 };
    }
    let g = im_pi_sigma(pr, s);
    let den = d * d + g * g;
    C { re: d / den, im: -g / den }
}
/// Tree amplitude M of zeta(p1,e1) zeta(p2,e2) -> a(k1) a(k2) for real polarization vectors (s_only: the s-channel
/// alone; width: the propagator of sigma with its width).
#[allow(clippy::too_many_arguments)]
fn amp_zz(pr: &Par, p1: &V4, p2: &V4, k1: &V4, k2: &V4, e1: &V4, e2: &V4, s_only: bool, width: bool) -> C {
    let (s, t, u) = mandelstam(p1, p2, k1, k2);
    let c = 4.0 * pr.mz * pr.mz / (pr.f * pr.f);
    let a_s = prop_sigma(pr, s, width) * (c * dot(k1, k2) * dot(e1, e2));
    if s_only {
        return a_s;
    }
    let a_tu = dot(e1, k1) * dot(e2, k2) / (t - pr.mc * pr.mc) + dot(e1, k2) * dot(e2, k1) / (u - pr.mc * pr.mc);
    a_s + C { re: c * a_tu, im: 0.0 }
}
/// Tree amplitude of G(p1) G(p2) -> a(k1) a(k2) for the eaten phase G in the theory without the gauge field
/// (couplings (1/F) sigma (dG)^2, (1/F) sigma (da)^2, (2/F) chi dG.da; tree-level propagators).
fn amp_gg(pr: &Par, p1: &V4, p2: &V4, k1: &V4, k2: &V4) -> f64 {
    let (s, t, u) = mandelstam(p1, p2, k1, k2);
    -(4.0 / (pr.f * pr.f))
        * (dot(p1, p2) * dot(k1, k2) / (s - pr.ms * pr.ms)
            + dot(p1, k1) * dot(p2, k2) / (t - pr.mc * pr.mc)
            + dot(p1, k2) * dot(p2, k1) / (u - pr.mc * pr.mc))
}
/// Centre-of-mass kinematics of zeta zeta -> a a at s, with the first axion at polar angle theta (cos = cth):
/// returns p1, p2, k1, k2 and the initial momentum.
fn kin_zz(pr: &Par, s: f64, cth: f64) -> (V4, V4, V4, V4, f64) {
    let e = 0.5 * s.sqrt();
    let pa = (e * e - pr.mz * pr.mz).max(0.0).sqrt();
    let sn = (1.0 - cth * cth).max(0.0).sqrt();
    ([e, 0.0, 0.0, pa], [e, 0.0, 0.0, -pa], [e, e * sn, 0.0, e * cth], [e, -e * sn, 0.0, -e * cth], pa)
}
/// Sum over the 3 x 3 polarizations of |M|^2 for zeta zeta -> a a.
fn sumsq_zz(pr: &Par, s: f64, cth: f64, s_only: bool, width: bool) -> f64 {
    let (p1, p2, k1, k2, pa) = kin_zz(pr, s, cth);
    let e = p1[0];
    let e1s = pols(e, pa, pr.mz, 1.0);
    let e2s = pols(e, pa, pr.mz, -1.0);
    let mut acc = 0.0;
    for e1 in e1s.iter() {
        for e2 in e2s.iter() {
            acc += amp_zz(pr, &p1, &p2, &k1, &k2, e1, e2, s_only, width).norm2();
        }
    }
    acc
}
/// Angular rule on cos theta in [-1, 1]: Gauss-Legendre (8 points) on panels graded towards both ends (edges at
/// +-(1 - 10^-k), k = 1..7, and at -0.5, 0, 0.5), so that peaks of width down to 1e-7 near the ends are resolved.
fn angular_rule() -> &'static Vec<(f64, f64)> {
    static R: OnceLock<Vec<(f64, f64)>> = OnceLock::new();
    R.get_or_init(|| {
        let mut edges = vec![-1.0];
        for k in (1..=7).rev() {
            edges.push(-1.0 + 10f64.powi(-k));
        }
        edges.extend_from_slice(&[-0.5, 0.0, 0.5]);
        for k in 1..=7 {
            edges.push(1.0 - 10f64.powi(-k));
        }
        edges.push(1.0);
        let (gx, gw) = gl8();
        let mut nodes = Vec::new();
        for w in edges.windows(2) {
            let (a, b) = (w[0], w[1]);
            for i in 0..8 {
                nodes.push((0.5 * (a + b) + 0.5 * (b - a) * gx[i], 0.5 * (b - a) * gw[i]));
            }
        }
        nodes
    })
}
/// Momentum of either initial particle in the centre-of-mass frame, for masses m1, m2 at s.
fn pcm(s: f64, m1: f64, m2: f64) -> f64 {
    let a = (s - (m1 + m2).powi(2)) * (s - (m1 - m2).powi(2));
    a.max(0.0).sqrt() / (2.0 * s.sqrt())
}
/// W(s) = sigma(s) p(s) for zeta zeta -> a a, averaged over the 9 initial polarizations, with the factor 1/2 for two
/// identical axions:  W = (p_f/(64 pi^2 s)) 2 pi Int dcos (Sum|M|^2/9) (1/2),  p_f = sqrt(s)/2.
fn w_zz(pr: &Par, s: f64, s_only: bool, width: bool) -> f64 {
    let pf = 0.5 * s.sqrt();
    let mut acc = 0.0;
    for &(c, w) in angular_rule().iter() {
        acc += w * sumsq_zz(pr, s, c, s_only, width);
    }
    pf / (64.0 * PI * PI * s) * 2.0 * PI * acc / 9.0 * 0.5
}
/// The matrix Gamma of zeta(p1,e) Psi(p2) -> Psi(p3) a(k), iM = ubar(p3) Gamma u(p2) (header).  anti = true gives the
/// antiparticle of Psi (QV -> -QV).
fn gamma_conv(pr: &Par, p1: &V4, p2: &V4, k: &V4, e: &V4, anti: bool) -> M4 {
    let d = dirac();
    let qv = if anti { -pr.qv } else { pr.qv };
    let q = msub(&mscale_r(&mid(), qv), &mscale_r(&d.g5, pr.qa));
    let ps = vadd(p1, p2);
    let pu = vsub(p2, k);
    let s = dot(&ps, &ps);
    let qt = vsub(p1, k);
    let t = dot(&qt, &qt);
    let u = dot(&pu, &pu);
    let mm = mscale_r(&mid(), pr.m);
    let eq = mmul(&slash(e), &q);
    let gs = mmul(&mmul(&d.g5, &madd(&slash(&ps), &mm)), &eq);
    let gu = mmul(&mmul(&eq, &madd(&slash(&pu), &mm)), &d.g5);
    let gam = madd(&mscale_r(&gs, -pr.g * pr.y / (s - pr.m * pr.m)), &mscale_r(&gu, -pr.g * pr.y / (u - pr.m * pr.m)));
    let ct = 2.0 * pr.mz / pr.f * pr.y * dot(e, k) / (t - pr.mc * pr.mc);
    madd(&gam, &mscale_r(&mid(), ct))
}
/// The same for the eaten phase G(p1) in place of the zeugon (theory without the gauge field):
/// Gamma_G = y^2 [ gamma5 (Ps/ + M) gamma5/(s - M^2) + gamma5 (Pu/ + M) gamma5/(u - M^2) ] + (2/F) y (p1.k)/(t - m_c^2)
///           + y/F,
/// up to an overall factor i.  The last term is the contact vertex (y/F) G a Psibar Psi from the second order of the
/// mass term -M Psibar exp(i (G + a) gamma5/F) Psi.  Between on-shell spinors, Gamma_G equals the zeugon matrix Gamma
/// with the polarization replaced by p1/M_z exactly (this uses 2 QA = 1 and M_z = g F; checked in ZR03).
fn gamma_conv_goldstone(pr: &Par, p1: &V4, p2: &V4, k: &V4) -> M4 {
    let d = dirac();
    let ps = vadd(p1, p2);
    let pu = vsub(p2, k);
    let s = dot(&ps, &ps);
    let qt = vsub(p1, k);
    let t = dot(&qt, &qt);
    let u = dot(&pu, &pu);
    let mm = mscale_r(&mid(), pr.m);
    let gs = mmul(&mmul(&d.g5, &madd(&slash(&ps), &mm)), &d.g5);
    let gu = mmul(&mmul(&d.g5, &madd(&slash(&pu), &mm)), &d.g5);
    let gam = madd(&mscale_r(&gs, pr.y * pr.y / (s - pr.m * pr.m)), &mscale_r(&gu, pr.y * pr.y / (u - pr.m * pr.m)));
    madd(&gam, &mscale_r(&mid(), pr.y / pr.f + 2.0 / pr.f * pr.y * dot(p1, k) / (t - pr.mc * pr.mc)))
}
/// Sum over the spins of the two quasi-particles of |ubar(p3) Gamma u(p2)|^2 = Tr[(p3/ + M) Gamma (p2/ + M) Gammabar],
/// Gammabar = gamma0 Gamma^dagger gamma0.
fn spin_sum(pr: &Par, gam: &M4, p2: &V4, p3: &V4) -> f64 {
    let d = dirac();
    let mm = mscale_r(&mid(), pr.m);
    let gbar = mmul(&mmul(&d.g[0], &mdag(gam)), &d.g[0]);
    let a = mmul(&mmul(&madd(&slash(p3), &mm), gam), &mmul(&madd(&slash(p2), &mm), &gbar));
    mtr(&a).re
}
/// Centre-of-mass kinematics of zeta Psi -> Psi a at s, with the axion at polar angle theta from the zeugon:
/// returns p1 (zeugon, +z), p2 (Psi, -z), p3, k, the initial momentum and the energy of the zeugon.
fn kin_conv(pr: &Par, s: f64, cth: f64) -> (V4, V4, V4, V4, f64, f64) {
    let rs = s.sqrt();
    let pa = pcm(s, pr.mz, pr.m);
    let e1 = (pa * pa + pr.mz * pr.mz).sqrt();
    let e2 = (pa * pa + pr.m * pr.m).sqrt();
    let k0 = (s - pr.m * pr.m) / (2.0 * rs);
    let sn = (1.0 - cth * cth).max(0.0).sqrt();
    let k = [k0, k0 * sn, 0.0, k0 * cth];
    let p3 = [rs - k0, -k0 * sn, 0.0, -k0 * cth];
    ([e1, 0.0, 0.0, pa], [e2, 0.0, 0.0, -pa], p3, k, pa, e1)
}
/// Sum over the 3 polarizations of the zeugon and the spins of |M|^2 for zeta Psi -> Psi a.
fn sumsq_conv(pr: &Par, s: f64, cth: f64, anti: bool) -> f64 {
    let (p1, p2, p3, k, pa, e1) = kin_conv(pr, s, cth);
    let mut acc = 0.0;
    for e in pols(e1, pa, pr.mz, 1.0).iter() {
        acc += spin_sum(pr, &gamma_conv(pr, &p1, &p2, &k, e, anti), &p2, &p3);
    }
    acc
}
/// W(s) = sigma(s) p(s) for zeta Psi -> Psi a, averaged over 3 x 2 initial states:
/// W = (p_f/(64 pi^2 s)) 2 pi Int dcos (Sum|M|^2/6),  p_f = (s - M^2)/(2 sqrt(s)).
fn w_conv(pr: &Par, s: f64) -> f64 {
    let pf = (s - pr.m * pr.m) / (2.0 * s.sqrt());
    let mut acc = 0.0;
    for &(c, w) in angular_rule().iter() {
        acc += w * sumsq_conv(pr, s, c, false);
    }
    pf / (64.0 * PI * PI * s) * 2.0 * PI * acc / 6.0
}
// ------------------------------------------------------------------ annihilation of the quasi-particles (ZR15)
/// Centre-of-mass kinematics of Psi(p1) Psibar(p2) -> X(k1) Y(k2) at s: the quasi-particle along +z, X (mass m1) at
/// polar angle theta in the x-z plane and Y (mass m2) opposite; returns p1, p2, k1, k2.  At s = 4 M^2 both
/// quasi-particles are at rest.
fn kin_ann(pr: &Par, s: f64, cth: f64, m1: f64, m2: f64) -> (V4, V4, V4, V4) {
    let rs = s.sqrt();
    let pa = pcm(s, pr.m, pr.m);
    let kf = pcm(s, m1, m2);
    let (e1, e2) = ((kf * kf + m1 * m1).sqrt(), (kf * kf + m2 * m2).sqrt());
    let sn = (1.0 - cth * cth).max(0.0).sqrt();
    ([0.5 * rs, 0.0, 0.0, pa], [0.5 * rs, 0.0, 0.0, -pa], [e1, kf * sn, 0.0, kf * cth], [e2, -kf * sn, 0.0, -kf * cth])
}
/// The three real polarization vectors of a massive vector of mass m and four-momentum k in the x-z plane: the
/// transverse (0, n_z, 0, -n_x) and (0, 0, 1, 0), and the longitudinal (|k|, E n)/m, where n is the direction of k.
fn pols_xz(k: &V4, m: f64) -> [V4; 3] {
    let ka = (k[1] * k[1] + k[3] * k[3]).sqrt();
    let (nx, nz) = (k[1] / ka, k[3] / ka);
    [[0.0, nz, 0.0, -nx], [0.0, 0.0, 1.0, 0.0], [ka / m, k[0] * nx / m, 0.0, k[0] * nz / m]]
}
/// Imaginary part of the one-loop self-energy of the relative amplitude mode from its decay into a zeugon and an axion:
/// Im Pi_chi(s) = sqrt(s) Gamma(sqrt(s)) = (s - M_z^2)^3/(16 pi F^2 s) (ZR14).
fn im_pi_chi(pr: &Par, s: f64) -> f64 {
    if s <= pr.mz * pr.mz {
        return 0.0;
    }
    (s - pr.mz * pr.mz).powi(3) / (16.0 * PI * pr.f * pr.f * s)
}
/// Propagator of chi: 1/(s - m_chi^2 + i Im Pi_chi(s)) (width = true) or 1/(s - m_chi^2).
fn prop_chi(pr: &Par, s: f64, width: bool) -> C {
    let d = s - pr.mc * pr.mc;
    if !width {
        return C { re: 1.0 / d, im: 0.0 };
    }
    let g = im_pi_chi(pr, s);
    let den = d * d + g * g;
    C { re: d / den, im: -g / den }
}
/// The matrix Gamma of Psi(p1) Psibar(p2) -> zeta(k1,e1) zeta(k2,e2), iM = i vbar(p2) Gamma u(p1):
///   Gamma = -g^2 [ e2/ Q (p1/ - k1/ + M) e1/ Q/(t - M^2) + e1/ Q (p1/ - k2/ + M) e2/ Q/(u - M^2) ]
///           + 2 y (M_z^2/F) (e1.e2) D_sigma(s),        Q = QV - QA gamma5,  t = (p1 - k1)^2,  u = (p1 - k2)^2.
/// The first two terms exchange a quasi-particle (vertices i g gamma^mu Q, propagator i(p/ + M)/(p^2 - M^2)); the last
/// is the s-channel amplitude mode (vertices -i y and 2 i (M_z^2/F) g^{mu nu}, propagator i D_sigma).  chi has no
/// coupling to two zeugons.
fn gamma_ann_zz(pr: &Par, p1: &V4, k1: &V4, k2: &V4, e1: &V4, e2: &V4, width: bool) -> M4 {
    let d = dirac();
    let q = msub(&mscale_r(&mid(), pr.qv), &mscale_r(&d.g5, pr.qa));
    let mm = mscale_r(&mid(), pr.m);
    let (pt, pu, ps) = (vsub(p1, k1), vsub(p1, k2), vadd(k1, k2));
    let (s, t, u) = (dot(&ps, &ps), dot(&pt, &pt), dot(&pu, &pu));
    let e1q = mmul(&slash(e1), &q);
    let e2q = mmul(&slash(e2), &q);
    let gt = mmul(&mmul(&e2q, &madd(&slash(&pt), &mm)), &e1q);
    let gu = mmul(&mmul(&e1q, &madd(&slash(&pu), &mm)), &e2q);
    let ferm = madd(&mscale_r(&gt, -pr.g * pr.g / (t - pr.m * pr.m)), &mscale_r(&gu, -pr.g * pr.g / (u - pr.m * pr.m)));
    madd(&ferm, &mscale(&mid(), prop_sigma(pr, s, width) * (2.0 * pr.y * pr.mz * pr.mz / pr.f * dot(e1, e2))))
}
/// The matrix Gamma of Psi(p1) Psibar(p2) -> zeta(k1,e) a(k2), iM = vbar(p2) Gamma u(p1):
///   Gamma = -g y [ gamma5 (p1/ - k1/ + M) e/ Q/(t - M^2) + e/ Q (p1/ - k2/ + M) gamma5/(u - M^2) ]
///           + (2 M_z/F) y (e.k2) D_chi(s).
/// It is the matrix of the conversion zeta Psi -> Psi a (gamma_conv) crossed, zeta(p1) -> zeta(-k1) and
/// ubar(p3) -> vbar(p2): the s-channel quasi-particle of the conversion becomes the t-channel here, and its t-channel
/// chi becomes the s-channel (checked in ZR15).  sigma has no coupling to a zeugon and an axion.
fn gamma_ann_za(pr: &Par, p1: &V4, k1: &V4, k2: &V4, e: &V4, width: bool) -> M4 {
    let d = dirac();
    let q = msub(&mscale_r(&mid(), pr.qv), &mscale_r(&d.g5, pr.qa));
    let mm = mscale_r(&mid(), pr.m);
    let (pt, pu, ps) = (vsub(p1, k1), vsub(p1, k2), vadd(k1, k2));
    let (s, t, u) = (dot(&ps, &ps), dot(&pt, &pt), dot(&pu, &pu));
    let eq = mmul(&slash(e), &q);
    let gt = mmul(&mmul(&d.g5, &madd(&slash(&pt), &mm)), &eq);
    let gu = mmul(&mmul(&eq, &madd(&slash(&pu), &mm)), &d.g5);
    let ferm = madd(&mscale_r(&gt, -pr.g * pr.y / (t - pr.m * pr.m)), &mscale_r(&gu, -pr.g * pr.y / (u - pr.m * pr.m)));
    madd(&ferm, &mscale(&mid(), prop_chi(pr, s, width) * (2.0 * pr.mz / pr.f * pr.y * dot(e, k2))))
}
/// Sum over the spins of |vbar(p2) Gamma u(p1)|^2 = Tr[(p2/ - M) Gamma (p1/ + M) Gammabar], Gammabar = gamma0
/// Gamma^dagger gamma0 (Sum u ubar = p/ + M, Sum v vbar = p/ - M).
fn spin_sum_ann(pr: &Par, gam: &M4, p1: &V4, p2: &V4) -> f64 {
    let d = dirac();
    let mm = mscale_r(&mid(), pr.m);
    let gbar = mmul(&mmul(&d.g[0], &mdag(gam)), &d.g[0]);
    mtr(&mmul(&mmul(&msub(&slash(p2), &mm), gam), &mmul(&madd(&slash(p1), &mm), &gbar))).re
}
/// The matrix Gamma of Psi(p1) Psibar(p2) -> a(k1) a(k2), iM = i vbar(p2) Gamma u(p1):
///   Gamma = y^2 [ gamma5 (p1/ - k1/ + M) gamma5/(t - M^2) + gamma5 (p1/ - k2/ + M) gamma5/(u - M^2) ] + y/F
///           - 2 y (k1.k2) D_sigma(s)/F,
/// from the vertex y gamma5 of -i y a Psibar gamma5 Psi, the contact vertex i y/F of the second-order term
/// (y/(2F)) a^2 Psibar Psi of the mass term -M Psibar exp(i a gamma5/F) Psi, and the s-channel sigma (vertices -i y and
/// -2 i (k1.k2)/F from (1/F) sigma (da)^2).  chi has no coupling to two axions.
fn gamma_ann_aa(pr: &Par, p1: &V4, k1: &V4, k2: &V4, width: bool) -> M4 {
    let d = dirac();
    let mm = mscale_r(&mid(), pr.m);
    let (pt, pu, ps) = (vsub(p1, k1), vsub(p1, k2), vadd(k1, k2));
    let (s, t, u) = (dot(&ps, &ps), dot(&pt, &pt), dot(&pu, &pu));
    let gt = mmul(&mmul(&d.g5, &madd(&slash(&pt), &mm)), &d.g5);
    let gu = mmul(&mmul(&d.g5, &madd(&slash(&pu), &mm)), &d.g5);
    let ferm = madd(&mscale_r(&gt, pr.y * pr.y / (t - pr.m * pr.m)), &mscale_r(&gu, pr.y * pr.y / (u - pr.m * pr.m)));
    let sc = C { re: pr.y / pr.f, im: 0.0 } - prop_sigma(pr, s, width) * (2.0 * pr.y * dot(k1, k2) / pr.f);
    madd(&ferm, &mscale(&mid(), sc))
}
/// The same process after the field redefinition Psi -> exp(-i a gamma5/(2F)) Psi, which removes the axion from the
/// mass term and couples it through (d_mu a/(2F)) Psibar gamma^mu gamma5 Psi (vertex -(1/(2F)) k/ gamma5 for an outgoing
/// axion of momentum k); the s-channel sigma is the same.  Between on-shell spinors both forms must agree.
fn gamma_ann_aa_deriv(pr: &Par, p1: &V4, k1: &V4, k2: &V4, width: bool) -> M4 {
    let d = dirac();
    let mm = mscale_r(&mid(), pr.m);
    let (pt, pu, ps) = (vsub(p1, k1), vsub(p1, k2), vadd(k1, k2));
    let (s, t, u) = (dot(&ps, &ps), dot(&pt, &pt), dot(&pu, &pu));
    let (k1g, k2g) = (mmul(&slash(k1), &d.g5), mmul(&slash(k2), &d.g5));
    let gt = mmul(&mmul(&k2g, &madd(&slash(&pt), &mm)), &k1g);
    let gu = mmul(&mmul(&k1g, &madd(&slash(&pu), &mm)), &k2g);
    let c4 = 1.0 / (4.0 * pr.f * pr.f);
    let ferm = madd(&mscale_r(&gt, c4 / (t - pr.m * pr.m)), &mscale_r(&gu, c4 / (u - pr.m * pr.m)));
    madd(&ferm, &mscale(&mid(), prop_sigma(pr, s, width) * (-2.0 * pr.y * dot(k1, k2) / pr.f)))
}
/// Psi Psibar -> a a at s and angle theta: the spin sum.
fn sumsq_ann_aa(pr: &Par, s: f64, cth: f64, width: bool) -> f64 {
    let (p1, p2, k1, k2) = kin_ann(pr, s, cth, 0.0, 0.0);
    spin_sum_ann(pr, &gamma_ann_aa(pr, &p1, &k1, &k2, width), &p1, &p2)
}
/// Psi Psibar -> zeta zeta at s and angle theta: the spin sum for each pair of polarizations (index 3 i + j, with
/// 0, 1 transverse and 2 longitudinal).
fn sumsq_ann_zz(pr: &Par, s: f64, cth: f64, width: bool) -> [f64; 9] {
    let (p1, p2, k1, k2) = kin_ann(pr, s, cth, pr.mz, pr.mz);
    let (pa, pb) = (pols_xz(&k1, pr.mz), pols_xz(&k2, pr.mz));
    let mut out = [0.0; 9];
    for (i, e1) in pa.iter().enumerate() {
        for (j, e2) in pb.iter().enumerate() {
            out[3 * i + j] = spin_sum_ann(pr, &gamma_ann_zz(pr, &p1, &k1, &k2, e1, e2, width), &p1, &p2);
        }
    }
    out
}
/// Psi Psibar -> zeta a at s and angle theta: the spin sum for each polarization of the zeugon.
fn sumsq_ann_za(pr: &Par, s: f64, cth: f64, width: bool) -> [f64; 3] {
    let (p1, p2, k1, k2) = kin_ann(pr, s, cth, pr.mz, 0.0);
    let mut out = [0.0; 3];
    for (i, e) in pols_xz(&k1, pr.mz).iter().enumerate() {
        out[i] = spin_sum_ann(pr, &gamma_ann_za(pr, &p1, &k1, &k2, e, width), &p1, &p2);
    }
    out
}

/// Closed forms of the threshold (s-wave) value of the annihilation of a quasi-particle and its own antiparticle at
/// rest, sigma v in units of 1/M^2 (r = M_z^2/M^2, y = M/F, Q = QV - QA gamma5), compared with the explicit
/// amplitudes in ZR15:
///   Psi Psibar -> zeta zeta, two transverse zeugons:              g^4 (1 - r)^{3/2} (QV^2 + QA^2)^2/(4 pi (2 - r)^2),
///   Psi Psibar -> zeta zeta, one transverse and one longitudinal: 2 g^4 (1 - r)^{5/2} QV^2 QA^2/(pi r (2 - r)^2),
///   Psi Psibar -> zeta a, transverse zeugon:                      g^2 y^2 QV^2 (4 - r)/(32 pi);
/// every other polarization, Psi Psibar -> a a and the s-channel sigma and chi give zero at rest.
fn c_ann_closed(pr: &Par) -> [f64; 3] {
    let r = (pr.mz / pr.m).powi(2);
    let (g, y, qv, qa) = (pr.g, pr.y, pr.qv, pr.qa);
    [
        g.powi(4) * (1.0 - r).powf(1.5) * (qv * qv + qa * qa).powi(2) / (4.0 * PI * (2.0 - r).powi(2)),
        2.0 * g.powi(4) * (1.0 - r).powf(2.5) * qv * qv * qa * qa / (PI * r * (2.0 - r).powi(2)),
        g * g * y * y * qv * qv * (4.0 - r) / (32.0 * PI),
    ]
}
/// Thermal average of sigma v (Moller velocity) for two particles of masses m1, m2 at temperature t, Maxwell-Boltzmann
/// statistics:  <sigma v> = [1/(2 m1^2 m2^2 T K2(m1/T) K2(m2/T))] Int_{(m1+m2)^2}^oo ds sigma p^2 sqrt(s) K1(sqrt(s)/T).
/// With W = sigma p, sqrt(s) = m1 + m2 + z T and z = y^2 the exponentials of the Bessel functions cancel:
///   <sigma v> = [1/(m1^2 m2^2 k2(m1/T) k2(m2/T))] Int_0^oo 2 y dy s W(s) p(s) e^{-y^2} k1(sqrt(s)/T),  k_n = e^x K_n.
/// The integrand vanishes like y^2 at y = 0; composite Gauss-Legendre on [0, 8] (e^-64 at the end).
fn thermal_avg<Fw: Fn(f64) -> f64>(w: &Fw, m1: f64, m2: f64, t: f64) -> f64 {
    let (gx, gw) = gl10();
    let rs0 = m1 + m2;
    let npan = 16;
    let h = 8.0 / npan as f64;
    let mut acc = 0.0;
    for kp in 0..npan {
        for i in 0..10 {
            let y = h * (kp as f64 + 0.5 * (gx[i] + 1.0));
            let rs = rs0 + y * y * t;
            let s = rs * rs;
            let wt = 0.5 * h * gw[i];
            acc += wt * 2.0 * y * s * w(s) * pcm(s, m1, m2) * (-y * y).exp() * kn_scaled(1, rs / t);
        }
    }
    acc / (m1 * m1 * m2 * m2 * kn_scaled(2, m1 / t) * kn_scaled(2, m2 / t))
}
/// W tabulated against the initial momentum q = p(s) on q_i = Q_MAX (i/N)^2 and interpolated by a natural cubic spline.
const Q_MAX: f64 = 16.0;
const NQ: usize = 600;
struct WTable {
    sp: Spline,
    m1: f64,
    m2: f64,
}
impl WTable {
    fn new<Fw: Fn(f64) -> f64>(w: &Fw, m1: f64, m2: f64) -> WTable {
        let mut qs = Vec::with_capacity(NQ + 1);
        let mut ws = Vec::with_capacity(NQ + 1);
        for i in 0..=NQ {
            let q = Q_MAX * (i as f64 / NQ as f64).powi(2);
            qs.push(q);
            ws.push(w(s_of_q(q.max(1e-9), m1, m2)));
        }
        WTable { sp: Spline::new(qs, ws), m1, m2 }
    }
    fn at(&self, s: f64) -> f64 {
        let q = pcm(s, self.m1, self.m2);
        assert!(q <= Q_MAX, "momentum beyond the table");
        self.sp.eval(q)
    }
}
/// s at which the centre-of-mass momentum of masses m1, m2 equals q.
fn s_of_q(q: f64, m1: f64, m2: f64) -> f64 {
    let rs = (q * q + m1 * m1).sqrt() + (q * q + m2 * m2).sqrt();
    rs * rs
}
/// The tables used by the Boltzmann equations: M^2 <sigma v> against u = ln x, x = M/T_d.
struct Tables {
    zz: Spline,
    zz_s: Spline,
    conv: Spline,
}
static TABLES: OnceLock<Tables> = OnceLock::new();
const NX: usize = 1441;
const X_TAB_LO: f64 = 2.5;
const X_TAB_HI: f64 = 1.2e5;

// ------------------------------------------------------------------ thermodynamics of the two sectors
/// Effective numbers of relativistic degrees of freedom of the Standard Model at temperature T (GeV): energy g,
/// entropy g_s and d g_s/d ln T; the cited plateaus joined by tanh steps at 0.3 MeV, 120 MeV, 200 MeV, 600 MeV,
/// 1.5 GeV, 20 GeV and 45 GeV (the same model as in the quasi-particle freeze-out of Stage 4).
fn gstar_full(t: f64) -> (f64, f64, f64) {
    let steps = [(3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75)];
    let (mut g, mut gs, mut dgs) = (3.36, 3.91, 0.0);
    let mut prev = (3.36, 3.91);
    for &(tt, gv) in steps.iter() {
        let u = (t / tt).ln() / 0.25;
        let w = 0.5 * (1.0 + u.tanh());
        let dw = if u.abs() < 300.0 { 2.0 / (u.cosh() * u.cosh()) } else { 0.0 };
        g += w * (gv - prev.0);
        gs += w * (gv - prev.1);
        dgs += dw * (gv - prev.1);
        prev = (gv, gv);
    }
    (g, gs, dgs)
}
/// One degree of freedom of mass m at temperature T, r = m/T (Bose: fermion = false, Fermi: true), no chemical
/// potential: (g_rho, g_s, d g_s/d ln T) defined by rho = (pi^2/30) g_rho T^4 and s = (2 pi^2/45) g_s T^3.
fn free_dof(r: f64, fermion: bool) -> (f64, f64, f64) {
    if r > 500.0 {
        return (0.0, 0.0, 0.0);
    }
    let (gx, gw) = gl10();
    let sg = if fermion { 1.0 } else { -1.0 };
    let ymax = (140.0 * r + 4900.0).sqrt();
    let npan = 40;
    let h = ymax / npan as f64;
    let (mut ir, mut is, mut id) = (0.0, 0.0, 0.0);
    for k in 0..npan {
        for i in 0..10 {
            let y = h * (k as f64 + 0.5 * (gx[i] + 1.0));
            let w = 0.5 * h * gw[i];
            let e = (y * y + r * r).sqrt();
            let ex = (-e).exp();
            let den = 1.0 + sg * ex;
            let occ = ex / den;
            let docc = -ex / (den * den);
            let fs = y * y * e + y.powi(4) / (3.0 * e);
            let dfs = y * y * r / e - y.powi(4) * r / (3.0 * e * e * e);
            ir += w * y * y * e * occ;
            is += w * fs * occ;
            id += w * (dfs * occ + fs * docc * r / e);
        }
    }
    let c = 45.0 / (4.0 * PI.powi(4));
    (15.0 / PI.powi(4) * ir, c * is, -r * c * id)
}
/// Mass ratios of the condensed dark sector in units of M and the number of amplitude modes (sigma and chi: 2); the
/// annihilation of the quasi-particles: c_ann (<sigma v> = c_ann/M^2), the fraction b_zz into two zeugons, and src = 1
/// if the zeugons it makes (and the inverse reactions) enter the equations, 0 if not.
#[derive(Clone, Copy)]
struct DarkSpec {
    mu_z: f64,
    mu_s: f64,
    n_amp: f64,
    c_ann: f64,
    b_zz: f64,
    src: f64,
}
/// The condensed dark sector at x = M/T_d as an ideal gas: 8 fermionic degrees of freedom of mass M, 3 of the zeugon,
/// n_amp amplitude modes and the massless axion.  Returns (g_s, g_rho, d g_s/d ln T_d).
fn dark_dof(x: f64, d: &DarkSpec) -> (f64, f64, f64) {
    let q = free_dof(x, true);
    let z = free_dof(d.mu_z * x, false);
    let a = free_dof(d.mu_s * x, false);
    (8.0 * q.1 + 3.0 * z.1 + d.n_amp * a.1 + 1.0, 8.0 * q.0 + 3.0 * z.0 + d.n_amp * a.0 + 1.0, 8.0 * q.2 + 3.0 * z.2 + d.n_amp * a.2)
}
/// The Standard-Model temperature T (GeV) at which g_s(T) T^3 = k.
fn t_of_entropy(k: f64) -> f64 {
    let mut t = (k / G_SM_HOT).cbrt();
    for _ in 0..400 {
        let (_, gs, _) = gstar_full(t);
        let tn = (k / gs).cbrt();
        if ((tn - t) / t).abs() < 1e-15 {
            return tn;
        }
        t = tn;
    }
    t
}

// ------------------------------------------------------------------ coupled Boltzmann equations
// Unknowns y = [ln Y_q, ln Y_z]: Y_q the yield of ONE of the four two-state quasi-particle species (each annihilates
// only with its own antiparticle), Y_z the yield of the zeugon (3 states, its own antiparticle).  Independent variable
// x = M/T_d.  Parameter vector:
const P_M: usize = 0; // quasi-particle mass M (GeV)
const P_XI: usize = 1; // xi_h = T_d/T at the hot epoch
const P_MUZ: usize = 2; // M_z/M
const P_MUS: usize = 3; // m_sigma/M = m_chi/M
const P_NAMP: usize = 4; // amplitude modes in the dark entropy
const P_SVQ: usize = 5; // <sigma v> of a quasi-particle and its own antiparticle (GeV^-2)
const P_FC: usize = 6; // factor on the conversion rate (1 = tree level, 0 = no conversion)
const P_FZ: usize = 7; // factor on the annihilation rate of zeugon pairs
const P_ZMODE: usize = 8; // 0: temperature-dependent table (all channels); 1: constant P_SVZ; 2: table, s-channel only
const P_SVZ: usize = 9; // constant <sigma v> of zeugon pairs (GeV^-2), used when P_ZMODE = 1
const P_BZZ: usize = 10; // fraction of the annihilations of quasi-particles into two zeugons (the rest: zeta a)
const P_SRC: usize = 11; // 1: the zeugons made by these annihilations and the inverse reactions are included; 0: not
const NPAR: usize = 12;

struct Bath {
    s: f64,
    h: f64,
    gam: f64,
    td: f64,
}
/// Thermodynamics at x: the dark entropy ratio s_d/s_SM = 9 xi_h^3/106.75 is conserved; T follows from it; the
/// expansion rate includes the energy density of the dark sector; gam = d ln g_ds/d ln T_d.
fn bath(x: f64, p: &[f64]) -> Bath {
    let m = p[P_M];
    let td = m / x;
    let d = DarkSpec { mu_z: p[P_MUZ], mu_s: p[P_MUS], n_amp: p[P_NAMP], c_ann: f64::NAN, b_zz: f64::NAN, src: f64::NAN }; // dof only
    let (gds, gdr, dgds) = dark_dof(x, &d);
    let ratio = G_DARK_HOT * p[P_XI].powi(3) / G_SM_HOT;
    let t = t_of_entropy(gds * td.powi(3) / ratio);
    let (g, gs, _) = gstar_full(t);
    let h = (PI * PI / 90.0 * (g * t.powi(4) + gdr * td.powi(4))).sqrt() / MPL;
    Bath { s: 2.0 * PI * PI / 45.0 * gs * t.powi(3), h, gam: dgds / gds, td }
}
/// ln Y_eq = ln[n_eq/s], n_eq = g/(2 pi^2) m^2 T_d K2(m/T_d) (Maxwell-Boltzmann statistics).
fn ln_yeq(gq: f64, mass: f64, td: f64, s: f64) -> f64 {
    let z = mass / td;
    (gq / (2.0 * PI * PI)).ln() + 2.0 * mass.ln() + td.ln() + kn_scaled(2, z).ln() - z - s.ln()
}
/// The rates at x: (lam_q, lam_z, lam_c, ln Y_q,eq, ln Y_z,eq, gam) with, without the zeugons made by annihilation
/// (P_SRC = 0),
///   dY_q/dx = -lam_q (Y_q^2 - Y_q,eq^2),
///   dY_z/dx = -lam_z (Y_z^2 - Y_z,eq^2) - lam_c (4 Y_q) (Y_z - Y_z,eq),
/// and with them (P_SRC = 1; b = P_BZZ, R = Y_z/Y_z,eq; Psi Psibar <-> zeta zeta and <-> zeta a with the axions in
/// equilibrium, so that detailed balance gives the inverse rates Y_q,eq^2 R^2 and Y_q,eq^2 R)
///   Q_zz = Y_q^2 - Y_q,eq^2 R^2,   Q_za = Y_q^2 - Y_q,eq^2 R,
///   dY_q/dx = -lam_q [b Q_zz + (1 - b) Q_za],
///   dY_z/dx = -lam_z (Y_z^2 - Y_z,eq^2) - lam_c (4 Y_q) (Y_z - Y_z,eq) + 2 lam_q [2 b Q_zz + (1 - b) Q_za]
/// (two particle-antiparticle pairs of species; two zeugons per annihilation into zeta zeta, one into zeta a);
/// lam = s <sigma v> (1 + gam/3)/(x H)  (dx/dt = H x/(1 + gam/3) from the conservation of the dark entropy).
fn rates(x: f64, p: &[f64]) -> (f64, f64, f64, f64, f64, f64) {
    let b = bath(x, p);
    let m = p[P_M];
    let fac = b.s * (1.0 + b.gam / 3.0) / (x * b.h);
    let tb = TABLES.get().expect("tables");
    let u = x.ln();
    let svz = match p[P_ZMODE] as i32 {
        1 => p[P_SVZ],
        2 => tb.zz_s.eval(u) / (m * m),
        _ => tb.zz.eval(u) / (m * m),
    };
    let svc = tb.conv.eval(u) / (m * m);
    let wq = ln_yeq(2.0, m, b.td, b.s);
    let wz = ln_yeq(3.0, p[P_MUZ] * m, b.td, b.s);
    (fac * p[P_SVQ], fac * svz * p[P_FZ], fac * svc * p[P_FC], wq, wz, b.gam)
}
/// The right sides for y = [ln Y_q, ln Y_z] (each equation above divided by its yield).
fn rel_rhs(x: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let (lq, lz, lc, wq, wz, _) = rates(x, p);
    let removal = -lz * (y[1].exp() - (2.0 * wz - y[1]).exp()) - lc * 4.0 * y[0].exp() * (1.0 - (wz - y[1]).exp());
    if p[P_SRC] == 0.0 {
        yd[0] = -lq * (y[0].exp() - (2.0 * wq - y[0]).exp());
        yd[1] = removal;
        return;
    }
    let b = p[P_BZZ];
    let dz = y[1] - wz; // ln R
    // Q_zz/Y_q, Q_za/Y_q
    let qzz_q = y[0].exp() - (2.0 * wq - y[0] + 2.0 * dz).exp();
    let qza_q = y[0].exp() - (2.0 * wq - y[0] + dz).exp();
    yd[0] = -lq * (b * qzz_q + (1.0 - b) * qza_q);
    // Q_zz/Y_z, Q_za/Y_z
    let qzz_z = (2.0 * y[0] - y[1]).exp() - (2.0 * wq + y[1] - 2.0 * wz).exp();
    let qza_z = (2.0 * y[0] - y[1]).exp() - (2.0 * wq - wz).exp();
    yd[1] = removal + 2.0 * lq * (2.0 * b * qzz_z + (1.0 - b) * qza_z);
}
/// One coupled integration from X_START (both species at equilibrium) to X_END.
struct RelOut {
    y_q: f64,
    ln_yz: f64,
    x_fz: f64,
    traj: Vec<[f64; 5]>, // x, ln Y_q, ln Y_q,eq, ln Y_z, ln Y_z,eq
}
static N_SOLVE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static N_LOOSE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
fn rel_solve(p: &[f64]) -> Result<RelOut, String> {
    let (_, _, _, wq0, wz0, _) = rates(X_START, p);
    let n = 500;
    let touts: Vec<f64> = (1..=n).map(|i| X_START * (X_END / X_START).powf(i as f64 / n as f64)).collect();
    // In the equilibrium regime the right side is -2 lam Y_eq (W - W_eq) with lam Y_eq up to about 1e7, so rounding
    // errors are amplified; if the error test of CVODE fails at the tightest tolerance the integration is repeated
    // with a looser one (counted and reported).
    let mut res = Err(String::new());
    let mut used = 0.0;
    for &rtol in [1e-10, 1e-9, 1e-8].iter() {
        res = cv::solve(rel_rhs, p, &[wq0, wz0], X_START, &touts, rtol, 1e-2 * rtol, 10_000_000);
        if res.is_ok() {
            used = rtol;
            break;
        }
    }
    let (ys, _) = res?;
    N_SOLVE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    if used > 1e-10 {
        N_LOOSE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
    let mut traj = Vec::with_capacity(n);
    let mut x_fz = f64::NAN;
    let mut prev: Option<(f64, f64)> = None;
    for (k, y) in ys.iter().enumerate() {
        let (_, _, _, wq, wz, _) = rates(touts[k], p);
        traj.push([touts[k], y[0], wq, y[1], wz]);
        let dev = y[1] - wz - 2f64.ln();
        if x_fz.is_nan() {
            if dev > 0.0 {
                x_fz = match prev {
                    Some((xp, dp)) => xp + dp / (dp - dev) * (touts[k] - xp),
                    None => touts[k],
                };
            }
            prev = Some((touts[k], dev));
        }
    }
    let last = ys.last().expect("output");
    Ok(RelOut { y_q: last[0].exp(), ln_yz: last[1], x_fz, traj })
}
/// Omega h^2 of the quasi-particles (four species) and of the zeugons, for the parameters p.
fn omegas(p: &[f64]) -> (f64, f64, RelOut) {
    let o = rel_solve(p).expect("cvode failed at every tolerance");
    let c = s0() / rho_crit_per_h2();
    let om_q = 4.0 * p[P_M] * o.y_q * c;
    let om_z = p[P_MUZ] * p[P_M] * o.ln_yz.exp() * c;
    (om_q, om_z, o)
}
/// The parameter vector for mass m (GeV), xi_h, conversion factor fc, zeugon mode zmode (constant <sigma v> svz).
fn params(m: f64, xi: f64, spec: &DarkSpec, fc: f64, zmode: f64, svz: f64) -> Vec<f64> {
    let mut p = vec![0.0; NPAR];
    p[P_M] = m;
    p[P_XI] = xi;
    p[P_MUZ] = spec.mu_z;
    p[P_MUS] = spec.mu_s;
    p[P_NAMP] = spec.n_amp;
    p[P_SVQ] = spec.c_ann / (m * m);
    p[P_FC] = fc;
    p[P_FZ] = 1.0;
    p[P_ZMODE] = zmode;
    p[P_SVZ] = svz;
    p[P_BZZ] = spec.b_zz;
    p[P_SRC] = spec.src;
    p
}
/// The parameter vector with the full temperature-dependent rates, the factor fc on the conversion rate and the factor
/// fz on the annihilation rate of zeugon pairs.
fn params_fz(m: f64, xi: f64, spec: &DarkSpec, fc: f64, fz: f64) -> Vec<f64> {
    let mut p = params(m, xi, spec, fc, 0.0, 0.0);
    p[P_FZ] = fz;
    p
}
/// The mass M (GeV) at which target(Omega_q, Omega_z) = 0.120 for xi_h and the conversion factor fc: root in ln M on
/// [m_ref/100, 3 m_ref] by the Illinois method (the left side grows with M).
fn m_for<Ft: Fn(f64, f64) -> f64>(xi: f64, m_ref: f64, spec: &DarkSpec, fc: f64, target: &Ft) -> Result<f64, String> {
    m_for_fz(xi, m_ref, spec, fc, 1.0, target)
}
/// As m_for, with the factor fz on the annihilation rate of zeugon pairs.
fn m_for_fz<Ft: Fn(f64, f64) -> f64>(xi: f64, m_ref: f64, spec: &DarkSpec, fc: f64, fz: f64, target: &Ft) -> Result<f64, String> {
    let g = |lm: f64| {
        let (oq, oz, _) = omegas(&params_fz(lm.exp(), xi, spec, fc, fz));
        (target(oq, oz) / OMEGA_C_H2).ln()
    };
    let (lm, _) = root_illinois(g, (0.01 * m_ref).ln(), (3.0 * m_ref).ln(), 1e-11, 1e-9)?;
    Ok(lm.exp())
}
/// Check of the integration after the zeugons have left equilibrium.  For Y_z >> Y_z,eq the zeugon equation is
///   dY_z/dx = -lam_z Y_z^2 - 4 lam_c Y_q Y_z,
/// so u = 1/Y_z obeys the linear equation du/dx = lam_z + 4 lam_c Y_q u, solved by
///   u(x_end) = e^{G} [u(x1) + Int_{x1}^{x_end} lam_z e^{-G(x)} dx],   G(x) = Int_{x1}^{x} 4 lam_c Y_q dx'.
/// The integrals are done by composite Gauss-Legendre quadrature in ln x (40 panels of 10 points; G at each node by a
/// further 10-point rule from the start of its panel), Y_q by a natural cubic spline of ln Y_q along the trajectory.
/// x1 is the first output point at or after xmin where Y_z > 1e8 Y_z,eq.  Returns (|ln u_quadrature - ln u_CVODE|, x1,
/// Y_z/Y_z,eq at x1).
fn after_freezeout_check(p: &[f64], o: &RelOut, xmin: f64) -> Result<(f64, f64, f64), String> {
    let k1 = o
        .traj
        .iter()
        .position(|r| r[0] >= xmin && r[3] - r[4] > 1e8f64.ln())
        .ok_or("no output point after xmin with Y_z > 1e8 Y_z,eq")?;
    let x1 = o.traj[k1][0];
    let lx: Vec<f64> = o.traj.iter().map(|r| r[0].ln()).collect();
    let lyq = Spline::new(lx, o.traj.iter().map(|r| r[1]).collect());
    // the two integrands in d ln x: lam_z x and 4 lam_c Y_q x
    let integrands = |l: f64| -> (f64, f64) {
        let x = l.exp();
        let (_, lz, lc, _, _, _) = rates(x, p);
        (lz * x, 4.0 * lc * lyq.eval(l).exp() * x)
    };
    let (gx, gw) = gl10();
    let (a, b) = (x1.ln(), X_END.ln());
    let npan = 40;
    let h = (b - a) / npan as f64;
    let mut g0 = 0.0; // G at the start of the current panel
    let mut j = 0.0; // Int lam_z e^{-G} dx
    for k in 0..npan {
        let l0 = a + h * k as f64;
        for i in 0..10 {
            let l = l0 + 0.5 * h * (gx[i] + 1.0);
            let hl = l - l0;
            let mut gn = g0;
            for q in 0..10 {
                gn += 0.5 * hl * gw[q] * integrands(l0 + 0.5 * hl * (gx[q] + 1.0)).1;
            }
            j += 0.5 * h * gw[i] * integrands(l).0 * (-gn).exp();
        }
        for i in 0..10 {
            g0 += 0.5 * h * gw[i] * integrands(l0 + 0.5 * h * (gx[i] + 1.0)).1;
        }
    }
    let ln_u1 = -o.traj[k1][3];
    let ln_u_quad = g0 + (ln_u1.exp() + j).ln();
    Ok(((ln_u_quad + o.ln_yz).abs(), x1, (o.traj[k1][3] - o.traj[k1][4]).exp()))
}

// ------------------------------------------------------------------ Sommerfeld factor at zero velocity
/// Zero-energy radial s-wave equation for the attractive Yukawa potential V = -alpha e^{-m r}/r, in rho = m r:
/// phi'' = -kappa e^{-rho} phi/rho, kappa = 2 mu alpha/m; y = [phi, phi'], p = [kappa].
fn radial_rhs(rho: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    yd[0] = y[1];
    yd[1] = -p[0] * (-rho).exp() * y[0] / rho;
}
/// Sommerfeld factor at zero relative velocity, S = |psi(0)|^2 = 1/phi'(oo)^2 for the regular solution with
/// phi'(0) = 1 (far away phi = A (rho - a); the scattering state normalized to a unit incoming plane wave then has
/// psi(0) = 1/A).  Started at rho0 = 1e-6 from the series phi = rho - kappa rho^2/2, phi' = 1 - kappa rho; integrated
/// with CVODE to rho = 60, where the potential has fallen by e^-60.
fn sommerfeld0(kappa: f64) -> Result<f64, String> {
    let r0 = 1e-6;
    let y0 = [r0 - 0.5 * kappa * r0 * r0, 1.0 - kappa * r0];
    let (ys, _) = cv::solve(radial_rhs, &[kappa], &y0, r0, &[60.0], 1e-12, 1e-14, 1_000_000)?;
    Ok(1.0 / (ys[0][1] * ys[0][1]))
}

// ------------------------------------------------------------------ report
struct Report {
    lines: Vec<String>,
    nfail: usize,
    npass: usize,
}
impl Report {
    fn check(&mut self, id: &str, ok: bool, d: String) {
        if ok { self.npass += 1 } else { self.nfail += 1 }
        let l = format!("CHECK {}-rs {}  {}", id, if ok { "PASS" } else { "FAIL" }, d);
        println!("{}", l);
        self.lines.push(l);
    }
    fn note(&mut self, s: String) {
        println!("{}", s);
        self.lines.push(s);
    }
}
fn csv(path: &str, header: &str, rows: &[Vec<f64>]) {
    let mut s = String::from(header);
    s.push('\n');
    for r in rows {
        s.push_str(&r.iter().map(|x| format!("{:.10e}", x)).collect::<Vec<_>>().join(","));
        s.push('\n');
    }
    fs::write(path, s).expect("write csv");
}
fn root() -> String {
    format!("{}/../../..", env!("CARGO_MANIFEST_DIR"))
}
/// The HS vacuum of set A (units of the cutoff): (Delta, F, M_zeta, m_sigma).
fn read_hs() -> (f64, f64, f64, f64) {
    let txt = fs::read_to_string(format!("{}/data/condensate/summary.csv", root())).expect("summary.csv");
    let mut lines = txt.lines();
    let hdr: Vec<&str> = lines.next().expect("header").split(',').collect();
    let row: Vec<f64> = lines.next().expect("row").split(',').map(|x| x.trim().parse().expect("number")).collect();
    let g = |name: &str| row[hdr.iter().position(|h| *h == name).expect(name)];
    (g("HS_Delta"), g("HS_F"), g("HS_Mzeta"), g("HS_msigma"))
}
/// One column of the first row (set A) of data/condensate/summary.csv.
fn read_col(name: &str) -> f64 {
    let txt = fs::read_to_string(format!("{}/data/condensate/summary.csv", root())).expect("summary.csv");
    let mut lines = txt.lines();
    let hdr: Vec<&str> = lines.next().expect("header").split(',').collect();
    let row: Vec<&str> = lines.next().expect("row").split(',').collect();
    row[hdr.iter().position(|h| *h == name).expect(name)].trim().parse().expect("number")
}
/// Comma-separated list of numbers with prec digits (scientific notation when sci).
fn fmt_list(v: &[f64], prec: usize, sci: bool) -> String {
    v.iter().map(|x| if sci { format!("{:.*e}", prec, x) } else { format!("{:.*}", prec, x) }).collect::<Vec<_>>().join(", ")
}

fn main() {
    let t_start = Instant::now();
    let lap = |what: &str| eprintln!("[time] {} done at {:.1} s", what, t_start.elapsed().as_secs_f64());
    let r = root();
    fs::create_dir_all(format!("{}/data/zrelic", r)).expect("mkdir");
    let mut rep = Report {
        lines: vec!["# zrelic (pure Rust, CVODE BDF of the SUNDIALS 7.8.0 port) -- revision 8 of Stage 4: relic densities of the quasi-particles and of the stable zeugon".into()],
        nfail: 0,
        npass: 0,
    };
    let (delta, f_l, mz_l, ms_l) = read_hs();
    // every mass in units of the quasi-particle mass M = Delta
    let pr = Par { m: 1.0, mz: mz_l / delta, f: f_l / delta, ms: ms_l / delta, mc: ms_l / delta, g: mz_l / f_l, y: delta / f_l, qv: 1.5, qa: 0.5 };
    rep.note(format!("# HS vacuum of set A (units of the cutoff): Delta = {:.6e}, F = {:.6e}, M_zeta = {:.6e}, m_sigma = {:.6e}; in units of M = Delta: M_zeta = {:.6}, F = {:.6}, m_sigma = m_chi = {:.8}; g = M_zeta/F = {:.6} (alpha_zeta = {:.6}), y = M/F = {:.6} (y^2/(4 pi) = {:.4})",
        delta, f_l, mz_l, ms_l, pr.mz, pr.f, pr.ms, pr.g, pr.g * pr.g / (4.0 * PI), pr.y, pr.y * pr.y / (4.0 * PI)));
    // the annihilation of the quasi-particles (revision 8): the threshold value at tree level, from the closed forms
    // (compared with the explicit amplitudes in ZR15); sigma v = c_ann/M^2, a fraction b_zz into two zeugons
    let ann = c_ann_closed(&pr);
    let c_ann = ann[0] + ann[1] + ann[2];
    let b_zz_ann = (ann[0] + ann[1]) / c_ann;
    rep.note(format!("# annihilation of the quasi-particles at threshold (closed forms, units of 1/M^2): zeta zeta {:.6} (two transverse zeugons {:.6}, one transverse and one longitudinal {:.6}), zeta a {:.6}; c_ann = {:.6}, fraction into zeta zeta b_zz = {:.6}",
        ann[0] + ann[1], ann[0], ann[1], ann[2], c_ann, b_zz_ann));
    let idx: Vec<usize> = (0..5).collect();
    let xis = xi_list();

    // ============================================================ ZR01 tools
    let d = dirac();
    let eta = [1.0, -1.0, -1.0, -1.0];
    let mut cliff = 0.0f64;
    for mu in 0..4 {
        for nu in 0..4 {
            let ac = madd(&mmul(&d.g[mu], &d.g[nu]), &mmul(&d.g[nu], &d.g[mu]));
            let target = if mu == nu { mscale_r(&mid(), 2.0 * eta[mu]) } else { mzero() };
            cliff = cliff.max(mmaxabs(&msub(&ac, &target)));
        }
        let anti = madd(&mmul(&d.g5, &d.g[mu]), &mmul(&d.g[mu], &d.g5));
        cliff = cliff.max(mmaxabs(&anti));
    }
    let g5c = mscale(&mmul(&mmul(&d.g[0], &d.g[1]), &mmul(&d.g[2], &d.g[3])), CI);
    let g5err = mmaxabs(&msub(&g5c, &d.g5)).max(mmaxabs(&msub(&mmul(&d.g5, &d.g5), &mid())));
    let mut krec = 0.0f64;
    for &x in [0.3, 1.0, 3.0, 10.0, 100.0, 1e4].iter() {
        let (k0, k1, k2) = (kn_scaled(0, x), kn_scaled(1, x), kn_scaled(2, x));
        krec = krec.max(((k0 + 2.0 / x * k1) / k2 - 1.0).abs());
    }
    let (gx, gw) = gauss_legendre(8);
    let mut glerr = 0.0f64;
    for pw in 0..16 {
        let num: f64 = gx.iter().zip(gw.iter()).map(|(x, w)| w * x.powi(pw)).sum();
        let exact = if pw % 2 == 0 { 2.0 / (pw as f64 + 1.0) } else { 0.0 };
        glerr = glerr.max((num - exact).abs());
    }
    let angsum: f64 = angular_rule().iter().map(|(_, w)| w).sum();
    let ang14: f64 = angular_rule().iter().map(|(c, w)| w * c.powi(14)).sum();
    let angerr = (angsum - 2.0).abs().max((ang14 - 2.0 / 15.0).abs());
    rep.check("ZR01", cliff < 1e-15 && g5err < 1e-15 && krec < 1e-12 && glerr < 1e-14 && angerr < 1e-14,
        format!("tools: Clifford algebra {{gamma^mu, gamma^nu}} = 2 eta^munu and {{gamma5, gamma^mu}} = 0 to {:.1e}; gamma5 = i gamma0 gamma1 gamma2 gamma3 and gamma5^2 = 1 to {:.1e}; Bessel functions by quadrature obey K2 = K0 + (2/x) K1 to {:.1e} (x = 0.3 to 1e4), K1(1) = {:.15}, K2(1) = {:.15}; 8-point Gauss-Legendre exact for x^0..x^15 to {:.1e}; the graded angular rule integrates 1 and c^14 to {:.1e}",
            cliff, g5err, krec, kn_scaled(1, 1.0) * (-1.0f64).exp(), kn_scaled(2, 1.0) * (-1.0f64).exp(), glerr, angerr));

    // ============================================================ ZR02 zeta zeta -> a a
    let s_thr = 4.0 * pr.mz * pr.mz * (1.0 + 1e-12);
    let mut avg = 0.0;
    for &(c, w) in angular_rule().iter() {
        avg += 0.5 * w * sumsq_zz(&pr, s_thr, c, false, false);
    }
    let aa = 2.0 * pr.mz * pr.mz / (pr.ms * pr.ms - 4.0 * pr.mz * pr.mz);
    let bb = 2.0 * pr.mz * pr.mz / (pr.mz * pr.mz + pr.mc * pr.mc);
    let closed = 16.0 * pr.mz.powi(4) / pr.f.powi(4) * (3.0 * aa * aa + 2.0 * aa * bb + bb * bb);
    // threshold sigma v = 2 W/M_z
    let sv0 = 2.0 * w_zz(&pr, s_thr, false, false) / pr.mz;
    let sv0_closed = pr.mz * pr.mz * (3.0 * aa * aa + 2.0 * aa * bb + bb * bb) / (36.0 * PI * pr.f.powi(4));
    let sv0s = 2.0 * w_zz(&pr, s_thr, true, false) / pr.mz;
    let sv0s_closed = pr.mz.powi(6) / (3.0 * PI * pr.f.powi(4) * (pr.ms * pr.ms - 4.0 * pr.mz * pr.mz).powi(2));
    // with the width of sigma
    let sv0w = 2.0 * w_zz(&pr, s_thr, false, true) / pr.mz;
    let sv0sw = 2.0 * w_zz(&pr, s_thr, true, true) / pr.mz;
    // equivalence theorem: longitudinal zeugons against the eaten phase, at sqrt(s) = 200 M_z and 2e4 M_z.  In the
    // theory without the gauge field the eaten phase is massless: its amplitude is taken on light-like momenta at the
    // same s and angle (the axion momenta are the same).  On the massive momenta of the zeugons the Goldstone amplitude
    // is off its mass shell; there M_LL + M_GG tends to 4 M_z^2/F^2 (s + t + u = 2 M_z^2 instead of 0).
    let mut eqv: f64 = 0.0;
    let mut r200: f64 = 0.0;
    let mut offs: f64 = 0.0;
    let mut a_hi: f64 = 0.0;
    let off_ref = 4.0 * pr.mz * pr.mz / (pr.f * pr.f);
    for &rs in [200.0 * pr.mz, 2e4 * pr.mz].iter() {
        for &c in [-0.7, -0.2, 0.3, 0.8].iter() {
            let (p1, p2, k1, k2, pa) = kin_zz(&pr, rs * rs, c);
            let el1 = pols(p1[0], pa, pr.mz, 1.0)[2];
            let el2 = pols(p2[0], pa, pr.mz, -1.0)[2];
            let al = amp_zz(&pr, &p1, &p2, &k1, &k2, &el1, &el2, false, false).re;
            let e = p1[0];
            let ag = amp_gg(&pr, &[e, 0.0, 0.0, e], &[e, 0.0, 0.0, -e], &k1, &k2);
            let ag_off = amp_gg(&pr, &p1, &p2, &k1, &k2);
            if rs > 1000.0 * pr.mz {
                eqv = eqv.max((al / ag + 1.0).abs());
                offs = offs.max(((al + ag_off) / off_ref - 1.0).abs());
                a_hi = a_hi.max(al.abs());
            } else {
                r200 = r200.max((al / ag + 1.0).abs());
            }
        }
    }
    let lim = (pr.ms * pr.ms + 2.0 * pr.mc * pr.mc) / (pr.f * pr.f);
    rep.check("ZR02", (avg / closed - 1.0).abs() < 1e-9 && (sv0 / sv0_closed - 1.0).abs() < 1e-9 && (sv0s / sv0s_closed - 1.0).abs() < 1e-9 && eqv < 1e-6 && offs < 1e-5 && (a_hi / lim - 1.0).abs() < 1e-5,
        format!("zeta zeta -> a a (units of M, tree-level propagators): angle-averaged polarization sum at threshold {:.10e} = closed form 16 M_z^4/F^4 (3A^2+2AB+B^2) = {:.10e} (A = {:.6}, B = {:.6}); threshold sigma v = {:.8e}/M^2 (closed form {:.8e}), s-channel alone {:.8e} (M_z^6/(3 pi F^4 (m_s^2-4M_z^2)^2) = {:.8e}); the t- and u-channel exchange of chi multiplies the threshold rate by {:.5}; in units of the cutoff sigma v = {:.5} (s-channel {:.5}); the width of sigma changes the threshold value by {:.2e} (s-channel alone {:.2e}); Goldstone equivalence (the eaten phase on light-like momenta): longitudinal amplitude = -(Goldstone amplitude) within {:.1e} at sqrt(s) = 200 M_z and {:.1e} at 2e4 M_z, where |M_LL| = {:.6} against (m_s^2 + 2 m_c^2)/F^2 = {:.6}; on the massive zeugon momenta (off the mass shell of the eaten phase) M_LL + M_GG = 4 M_z^2/F^2 = {:.6} within {:.1e} at 2e4 M_z",
            avg, closed, aa, bb, sv0, sv0_closed, sv0s, sv0s_closed, sv0 / sv0s, sv0 / (delta * delta), sv0s / (delta * delta), sv0w / sv0 - 1.0, sv0sw / sv0s - 1.0, r200, eqv, a_hi, lim, off_ref, offs));

    // ============================================================ ZR03 zeta Psi -> Psi a
    let mut cp = 0.0f64;
    for &q in [1e-3, 0.1, 0.5, 2.0, 8.0].iter() {
        let s = s_of_q(q, pr.mz, pr.m);
        for &c in [-0.9, -0.3, 0.4, 0.95].iter() {
            let a = sumsq_conv(&pr, s, c, false);
            let b = sumsq_conv(&pr, s, c, true);
            cp = cp.max((a / b - 1.0).abs());
        }
    }
    // Ward identity: with e = p1/M_z the zeugon matrix equals the Goldstone matrix between on-shell spinors, i.e.
    // (p3/ + M) [Gamma(p1/M_z) - Gamma_G] (p2/ + M) = 0, for the quasi-particle and its antiparticle, at every energy
    let mut ward = 0.0f64;
    for &q in [1e-3, 0.1, 0.5, 2.0, 8.0, 100.0].iter() {
        let s = s_of_q(q, pr.mz, pr.m);
        for &c in [-0.9, -0.3, 0.4, 0.95].iter() {
            let (p1, p2, p3, k, _, _) = kin_conv(&pr, s, c);
            let ep = [p1[0] / pr.mz, p1[1] / pr.mz, p1[2] / pr.mz, p1[3] / pr.mz];
            let pp3 = madd(&slash(&p3), &mscale_r(&mid(), pr.m));
            let pp2 = madd(&slash(&p2), &mscale_r(&mid(), pr.m));
            let gg = mmul(&mmul(&pp3, &gamma_conv_goldstone(&pr, &p1, &p2, &k)), &pp2);
            for &anti in [false, true].iter() {
                let gz = mmul(&mmul(&pp3, &gamma_conv(&pr, &p1, &p2, &k, &ep, anti)), &pp2);
                ward = ward.max(mmaxabs(&msub(&gz, &gg)) / mmaxabs(&gg));
            }
        }
    }
    let mut eqc = 0.0f64;
    let mut eqc_lo = 0.0f64;
    for &rs in [30.0, 3000.0].iter() {
        for &c in [-0.6, -0.1, 0.5, 0.9].iter() {
            let (p1, p2, p3, k, pa, e1) = kin_conv(&pr, rs * rs, c);
            let el = pols(e1, pa, pr.mz, 1.0)[2];
            let tl = spin_sum(&pr, &gamma_conv(&pr, &p1, &p2, &k, &el, false), &p2, &p3);
            let tg = spin_sum(&pr, &gamma_conv_goldstone(&pr, &p1, &p2, &k), &p2, &p3);
            if rs > 100.0 { eqc = eqc.max((tl / tg - 1.0).abs()) } else { eqc_lo = eqc_lo.max((tl / tg - 1.0).abs()) }
        }
    }
    let wc0 = w_conv(&pr, s_of_q(1e-7, pr.mz, pr.m));
    let svc0 = wc0 * (pr.m + pr.mz) / (pr.m * pr.mz);
    rep.check("ZR03", cp < 1e-10 && ward < 1e-11 && eqc < 1e-3 && eqc_lo < 0.2,
        format!("zeta Psi -> Psi a (units of M): the summed |M|^2 on a quasi-particle and on its antiparticle agree to {:.1e} (CP); Ward identity (polarization replaced by p1/M_z, between on-shell spinors, particle and antiparticle, 24 points from threshold to q = 100 M): zeugon matrix = Goldstone matrix (with the contact vertex (y/F) G a Psibar Psi) within {:.1e}; longitudinal zeugon / eaten phase, summed over spins: within {:.2e} of 1 at sqrt(s) = 30 M and {:.2e} at 3000 M (Goldstone equivalence); threshold sigma v = {:.6e}/M^2, {:.4} times the threshold sigma v of zeugon pairs; in units of the cutoff {:.6e}",
            cp, ward, eqc_lo, eqc, svc0, svc0 / sv0, svc0 / (delta * delta)));
    lap("ZR01-ZR03");

    // ============================================================ ZR04 thermal averages and tables
    // (a) constant cross-section sigma0 = 1, equal masses m = 1: <sigma v> -> 4/sqrt(pi x) (1 + O(1/x))
    let wconst = |s: f64| pcm(s, 1.0, 1.0);
    let xbig = 1e4;
    let tc = thermal_avg(&wconst, 1.0, 1.0, 1.0 / xbig);
    // first order in 1/x from K_n(z) = sqrt(pi/(2z)) e^-z (1 + (4n^2 - 1)/(8z) + ...): 4/sqrt(pi x) (1 - 25/(16 x))
    let tc_ref = 4.0 / (PI * xbig).sqrt() * (1.0 - 25.0 / (16.0 * xbig));
    // (b) tables of W against q (sigma with its width) and the direct values in between
    let wzz = WTable::new(&|s| w_zz(&pr, s, false, true), pr.mz, pr.mz);
    let wzzs = WTable::new(&|s| w_zz(&pr, s, true, true), pr.mz, pr.mz);
    let wcv = WTable::new(&|s| w_conv(&pr, s), pr.mz, pr.m);
    let mut werr = 0.0f64;
    for i in (7..NQ).step_by(20) {
        let q = Q_MAX * ((i as f64 + 0.5) / NQ as f64).powi(2);
        let a = wzz.sp.eval(q) / w_zz(&pr, s_of_q(q, pr.mz, pr.mz), false, true) - 1.0;
        let b = wcv.sp.eval(q) / w_conv(&pr, s_of_q(q, pr.mz, pr.m)) - 1.0;
        werr = werr.max(a.abs()).max(b.abs());
    }
    // (c) tables of M^2 <sigma v> against u = ln x
    let mut us = Vec::with_capacity(NX);
    let (mut tz, mut tzs, mut tcv) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..NX {
        let u = X_TAB_LO.ln() + (X_TAB_HI / X_TAB_LO).ln() * i as f64 / (NX - 1) as f64;
        let t = (-u).exp();
        us.push(u);
        tz.push(thermal_avg(&|s| wzz.at(s), pr.mz, pr.mz, t));
        tzs.push(thermal_avg(&|s| wzzs.at(s), pr.mz, pr.mz, t));
        tcv.push(thermal_avg(&|s| wcv.at(s), pr.mz, pr.m, t));
    }
    let tables = Tables { zz: Spline::new(us.clone(), tz.clone()), zz_s: Spline::new(us.clone(), tzs.clone()), conv: Spline::new(us.clone(), tcv.clone()) };
    let mut xerr = 0.0f64;
    for i in (3..NX - 1).step_by(23) {
        let u = 0.5 * (us[i] + us[i + 1]);
        let t = (-u).exp();
        let a = tables.zz.eval(u) / thermal_avg(&|s| wzz.at(s), pr.mz, pr.mz, t) - 1.0;
        let b = tables.conv.eval(u) / thermal_avg(&|s| wcv.at(s), pr.mz, pr.m, t) - 1.0;
        xerr = xerr.max(a.abs()).max(b.abs());
    }
    let nr_zz = tz[NX - 1] / sv0w - 1.0;
    let nr_zzs = tzs[NX - 1] / sv0sw - 1.0;
    let nr_cv = tcv[NX - 1] / svc0 - 1.0;
    let trows: Vec<Vec<f64>> = (0..NX).map(|i| vec![us[i].exp(), tz[i], tzs[i], tcv[i]]).collect();
    csv(&format!("{}/data/zrelic/sigmav_tables.csv", r), "x,M2_sv_zz,M2_sv_zz_s_only,M2_sv_conv", &trows);
    let at = |sp: &Spline, x: f64| sp.eval(x.ln());
    rep.check("ZR04", (tc / tc_ref - 1.0).abs() < 1e-6 && werr < 1e-6 && xerr < 1e-6 && nr_zz.abs() < 1e-3 && nr_zzs.abs() < 1e-3 && nr_cv.abs() < 1e-3,
        format!("thermal averages: constant sigma, equal masses, x = 1e4: <sigma v>/sigma = {:.8e} against 4/sqrt(pi x) (1 - 25/(16 x)) = {:.8e} (Bessel functions to first order in 1/x); W tables against direct values: {:.1e}; tables of <sigma v>(x) against direct values between the nodes: {:.1e}; at x = 1.2e5 the averages are within {:.1e} (pairs), {:.1e} (pairs, s-channel) and {:.1e} (conversion) of the threshold values; M^2 <sigma v> of zeugon pairs at x = 10, 25, 60, 150: {:.5e}, {:.5e}, {:.5e}, {:.5e} (s-channel alone at x = 60: {:.5e}); of the conversion: {:.5e}, {:.5e}, {:.5e}, {:.5e}",
            tc, tc_ref, werr, xerr, nr_zz, nr_zzs, nr_cv, at(&tables.zz, 10.0), at(&tables.zz, 25.0), at(&tables.zz, 60.0), at(&tables.zz, 150.0), at(&tables.zz_s, 60.0),
            at(&tables.conv, 10.0), at(&tables.conv, 25.0), at(&tables.conv, 60.0), at(&tables.conv, 150.0)));
    if TABLES.set(tables).is_err() {
        panic!("tables set twice");
    }
    lap("ZR04");

    // ============================================================ ZR05 quasi-particles reproduced
    // spec: the full system (the zeugons made by the annihilation of quasi-particles included); spec0: without them
    let spec = DarkSpec { mu_z: pr.mz, mu_s: pr.ms, n_amp: 2.0, c_ann, b_zz: b_zz_ann, src: 1.0 };
    let spec0 = DarkSpec { src: 0.0, ..spec };
    // the quasi-particle equation of the dark-matter program: no zeugons made by annihilation (spec0), no conversion
    let mq: Vec<f64> = par_map(&idx, |&i| m_for(xis[i], M_DMDE[i], &spec0, 0.0, &|oq: f64, _oz: f64| oq).unwrap_or(f64::NAN));
    let dev_m = mq.iter().zip(M_DMDE.iter()).map(|(a, b)| (a / b - 1.0).abs()).fold(0.0, f64::max);
    rep.check("ZR05", mq.iter().all(|m| m.is_finite()) && dev_m < 2e-5,
        format!("the quasi-particle relic of the coupled solver (two amplitude modes in the dark entropy) gives Omega h^2 = 0.120 for M = {} GeV at xi_h = 1, {:.7} (the N_eff limit), 0.7, 0.5, 0.3, within {:.1e} of the values {} GeV with one amplitude mode",
            fmt_list(&mq, 5, true), xis[1], dev_m, fmt_list(&M_DMDE, 5, true)));
    lap("ZR05");

    // ============================================================ ZR06 zeugons without conversion
    struct NoConv {
        oq: f64,
        oz_c: f64,
        oz_st: f64,
        oz: f64,
        o_c: RelOut,
        o: RelOut,
    }
    let nc: Vec<NoConv> = par_map(&idx, |&i| {
        let (m, xi) = (M_DMDE[i], xis[i]);
        let (_, oz_c, o_c) = omegas(&params(m, xi, &spec0, 0.0, 1.0, sv0s / (m * m)));
        let (_, oz_st, _) = omegas(&params(m, xi, &spec0, 0.0, 2.0, 0.0));
        let (oq, oz, o) = omegas(&params(m, xi, &spec0, 0.0, 0.0, 0.0));
        NoConv { oq, oz_c, oz_st, oz, o_c, o }
    });
    let rows6: Vec<Vec<f64>> = (0..5).map(|i| vec![xis[i], M_DMDE[i], nc[i].oq, nc[i].oz_c, nc[i].oz_st, nc[i].oz, nc[i].o.x_fz, nc[i].o.x_fz * pr.mz]).collect();
    csv(&format!("{}/data/zrelic/relic_noconv.csv", r), "xi_h,M_GeV,Omega_qp,Omega_z_s_channel_const,Omega_z_s_channel_T,Omega_z_tree,x_fz,xz_fz", &rows6);
    let mb = M_DMDE[3];
    let xb = xis[3];
    let id_c = after_freezeout_check(&params(mb, xb, &spec0, 0.0, 1.0, sv0s / (mb * mb)), &nc[3].o_c, 10.0 * nc[3].o_c.x_fz);
    let id_t = after_freezeout_check(&params(mb, xb, &spec0, 0.0, 0.0, 0.0), &nc[3].o, 10.0 * nc[3].o.x_fz);
    let id_ok = |r: &Result<(f64, f64, f64), String>| matches!(r, Ok((dev, _, _)) if *dev < 1e-6);
    let id_str = |r: &Result<(f64, f64, f64), String>| match r {
        Ok((dev, x1, ratio)) => format!("{:.1e} (from x1 = {:.1}, where Y_z/Y_z,eq = {:.1e})", dev, x1, ratio),
        Err(e) => format!("not evaluated: {}", e),
    };
    let finite6 = nc.iter().all(|n| n.oz.is_finite() && n.oz > 0.0 && n.oz_c.is_finite() && n.oz_st.is_finite() && n.o.x_fz.is_finite());
    let svz_b = sv0s / (mb * mb) * HBARC * HBARC * C_KM_S * 1e5;
    rep.check("ZR06", finite6 && id_ok(&id_c) && id_ok(&id_t),
        format!("zeugon relic from the annihilation of zeugons alone (WITHOUT the conversion on quasi-particles and without the zeugons made by their annihilation), at the quasi-particle masses of xi_h = 1, 0.86914, 0.7, 0.5, 0.3: the s-channel threshold value as a constant <sigma v> ({:.4e} cm^3/s at the benchmark xi_h = 0.5) gives Omega_z h^2 = {}; the s-channel with its temperature dependence {}; the full tree-level annihilation (sigma and chi exchange, temperature-dependent <sigma v>) {}, the zeugons leaving equilibrium (Y = 2 Y_eq) at x = M/T_d = {} (M_z/T_d = {:.2} at the benchmark); after freeze-out the CVODE yield obeys 1/Y(x_end) - 1/Y(x1) = Int lam dx to {} (constant <sigma v>) and {} (full annihilation)",
            svz_b, fmt_list(&nc.iter().map(|n| n.oz_c).collect::<Vec<_>>(), 4, false), fmt_list(&nc.iter().map(|n| n.oz_st).collect::<Vec<_>>(), 4, false),
            fmt_list(&nc.iter().map(|n| n.oz).collect::<Vec<_>>(), 4, false), fmt_list(&nc.iter().map(|n| n.o.x_fz).collect::<Vec<_>>(), 2, false), nc[3].o.x_fz * pr.mz,
            id_str(&id_c), id_str(&id_t)));
    lap("ZR06");

    // ============================================================ ZR07 zeugons with conversion
    struct Conv {
        oq: f64,
        oz: f64,
        o: RelOut,
        gam_h: f64,
    }
    let cr: Vec<Conv> = par_map(&idx, |&i| {
        let (m, xi) = (M_DMDE[i], xis[i]);
        let p = params(m, xi, &spec0, 1.0, 0.0, 0.0);
        let (oq, oz, o) = omegas(&p);
        // Gamma_c/H at the freeze-out point of the zeugons without conversion: 4 Y_q s <sigma v>_c/H
        // = 4 Y_q lam_c x/(1 + gam/3)
        let xf = nc[i].o.x_fz;
        let (_, _, lc, _, _, gam) = rates(xf, &p);
        let near = o.traj.iter().min_by(|a, b| (a[0] - xf).abs().total_cmp(&(b[0] - xf).abs())).expect("trajectory");
        let gam_h = lc * 4.0 * near[1].exp() * xf / (1.0 + gam / 3.0);
        Conv { oq, oz, o, gam_h }
    });
    // the full system: the conversion and the zeugons made by the annihilation of quasi-particles
    let full: Vec<(f64, f64, RelOut)> = par_map(&idx, |&i| omegas(&params(M_DMDE[i], xis[i], &spec, 1.0, 0.0, 0.0)));
    let rows7: Vec<Vec<f64>> = (0..5).map(|i| vec![xis[i], M_DMDE[i], cr[i].oq, cr[i].oz, cr[i].o.ln_yz, cr[i].o.x_fz, cr[i].gam_h, full[i].0, full[i].1, full[i].2.x_fz]).collect();
    csv(&format!("{}/data/zrelic/relic_conv.csv", r), "xi_h,M_GeV,Omega_qp,Omega_z,lnYz_end,x_fz,GammaC_over_H_at_xf_noconv,Omega_qp_full,Omega_z_full,x_fz_full", &rows7);
    let tr: Vec<Vec<f64>> = cr[3].o.traj.iter().zip(nc[3].o.traj.iter()).zip(full[3].2.traj.iter())
        .map(|((a, b), c)| vec![a[0], a[1], a[2], a[3], a[4], b[3], c[1], c[3]]).collect();
    csv(&format!("{}/data/zrelic/traj_benchmark.csv", r), "x,lnYq,lnYq_eq,lnYz_conv,lnYz_eq,lnYz_noconv,lnYq_full,lnYz_full", &tr);
    // the bookkeeping of the new terms: with the removal of zeugons switched off (factors 0 on the conversion and on
    // the pair annihilation), 4 Y_q + Y_z is conserved when every annihilation gives two zeugons (b = 1) and
    // 2 Y_q + Y_z when every annihilation gives one (b = 0)
    let inv_dev = |b: f64, w: f64| -> Result<f64, String> {
        let p = params_fz(mb, xb, &DarkSpec { b_zz: b, ..spec }, 0.0, 0.0);
        let (_, _, _, wq0, wz0, _) = rates(X_START, &p);
        let i0 = w * wq0.exp() + wz0.exp();
        let o = rel_solve(&p)?;
        Ok(o.traj.iter().map(|t| ((w * t[1].exp() + t[3].exp()) / i0 - 1.0).abs()).fold(0.0, f64::max))
    };
    let inv1 = inv_dev(1.0, 4.0).unwrap_or(f64::NAN);
    let inv0 = inv_dev(0.0, 2.0).unwrap_or(f64::NAN);
    // the same bookkeeping on the right sides themselves, exact up to rounding: at 200 states (20 values of x from 3 to
    // 1e3, ten pairs of ln(Y_q/Y_q,eq) from -7 to 5.6 and ln(Y_z/Y_z,eq) from 6 to -5.7) w Y_q' + Y_z' vanishes against
    // the size of its two terms
    let rhs_dev = |b: f64, w: f64| -> f64 {
        let p = params_fz(mb, xb, &DarkSpec { b_zz: b, ..spec }, 0.0, 0.0);
        let mut worst = 0.0f64;
        for i in 0..20 {
            let x = 3.0 * (1e3f64 / 3.0).powf(i as f64 / 19.0);
            let (_, _, _, wq, wz, _) = rates(x, &p);
            for j in 0..10 {
                let y = [wq - 7.0 + 1.4 * j as f64, wz + 6.0 - 1.3 * j as f64];
                let mut yd = [0.0; 2];
                rel_rhs(x, &y, &mut yd, &p);
                let (t1, t2) = (w * y[0].exp() * yd[0], y[1].exp() * yd[1]);
                if t1.abs() + t2.abs() > 0.0 {
                    worst = worst.max((t1 + t2).abs() / (t1.abs() + t2.abs()));
                }
            }
        }
        worst
    };
    let (rhs1, rhs0) = (rhs_dev(1.0, 4.0), rhs_dev(0.0, 2.0));
    let dq_full = (0..5).map(|i| (full[i].0 / cr[i].oq - 1.0).abs()).fold(0.0, f64::max);
    let dq = (0..5).map(|i| (cr[i].oq / nc[i].oq - 1.0).abs()).fold(0.0, f64::max);
    let xmin7 = if cr[3].o.x_fz.is_finite() { (10.0 * cr[3].o.x_fz).min(1e4) } else { 1e3 };
    let id7 = after_freezeout_check(&params(mb, xb, &spec0, 1.0, 0.0, 0.0), &cr[3].o, xmin7);
    rep.check("ZR07", cr.iter().all(|c| c.oz.is_finite() && c.oz > 0.0) && dq < 1e-7 && id_ok(&id7)
        && full.iter().all(|f| f.1.is_finite() && f.1 > 0.0) && rhs1 < 1e-13 && rhs0 < 1e-13 && inv1 < 1e-5 && inv0 < 1e-5,
        format!("zeugon relic WITH the conversion zeta Psi -> Psi a on the relic quasi-particles (tree level), without the zeugons made by the annihilation of quasi-particles: Omega_z h^2 = {} at xi_h = 1, 0.86914, 0.7, 0.5, 0.3 (ln Y_z at x = 1e5: {}); the zeugons leave equilibrium (Y = 2 Y_eq) at x = M/T_d = {}; at the freeze-out point without conversion the conversion rate per zeugon is Gamma_c/H = {}; the quasi-particle relic is unchanged by the conversion to {:.1e}; after freeze-out the CVODE yield obeys the closed solution of du/dx = lam_z + 4 lam_c Y_q u to {}; the FULL system (the conversion and the zeugons made by Psi Psibar -> zeta zeta, zeta a with the inverse reactions, b_zz = {:.6}): Omega_z h^2 = {} (zeugons leave equilibrium at x = {}), the quasi-particle relic changes by at most {:.1e}; bookkeeping with the removal of zeugons switched off (w = 4 if every annihilation gives two zeugons, b = 1; w = 2 if it gives one, b = 0): the right sides give w Y_q' + Y_z' = 0 to {:.1e} (b = 1) and {:.1e} (b = 0) of the size of its terms at 200 states, and along the CVODE solutions w Y_q + Y_z stays constant to {:.1e} (b = 1) and {:.1e} (b = 0), the accuracy of the integration",
            fmt_list(&cr.iter().map(|c| c.oz).collect::<Vec<_>>(), 3, true), fmt_list(&cr.iter().map(|c| c.o.ln_yz).collect::<Vec<_>>(), 2, false),
            fmt_list(&cr.iter().map(|c| c.o.x_fz).collect::<Vec<_>>(), 1, false), fmt_list(&cr.iter().map(|c| c.gam_h).collect::<Vec<_>>(), 2, false), dq, id_str(&id7),
            b_zz_ann, fmt_list(&full.iter().map(|f| f.1).collect::<Vec<_>>(), 3, true), fmt_list(&full.iter().map(|f| f.2.x_fz).collect::<Vec<_>>(), 1, false), dq_full, rhs1, rhs0, inv1, inv0));
    lap("ZR07");

    // ============================================================ ZR08 sensitivity to the conversion rate
    let fs = [0.0, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0, 3.0];
    let scan: Vec<(f64, f64, f64)> = par_map(&fs, |&fc| {
        let (oq, oz, o) = omegas(&params(mb, xb, &spec, fc, 0.0, 0.0));
        (oq, oz, o.x_fz)
    });
    let rows8: Vec<Vec<f64>> = fs.iter().zip(scan.iter()).map(|(f, s)| vec![*f, s.0, s.1, s.2]).collect();
    csv(&format!("{}/data/zrelic/sensitivity.csv", r), "f_conv,Omega_qp,Omega_z,x_fz", &rows8);
    let mono = scan.windows(2).all(|w| w[1].1 <= w[0].1 * (1.0 + 1e-9));
    let targets = [OMEGA_C_H2, 0.1 * OMEGA_C_H2, 0.01 * OMEGA_C_H2];
    let roots: Vec<Result<(f64, f64), String>> = par_map(&targets, |&tg| {
        let g = |lf: f64| {
            let (_, oz, _) = omegas(&params(mb, xb, &spec, lf.exp(), 0.0, 0.0));
            (oz / tg).ln()
        };
        let (lf, _) = root_illinois(g, (1e-6f64).ln(), (1e4f64).ln(), 1e-9, 1e-7)?;
        let (_, oz, _) = omegas(&params(mb, xb, &spec, lf.exp(), 0.0, 0.0));
        Ok((lf.exp(), oz / tg - 1.0))
    });
    let root_ok = roots.iter().all(|r| match r {
        Ok((_, res)) => res.abs() < 1e-5,
        Err(e) => e.starts_with("no sign change"),
    });
    let root_str = roots
        .iter()
        .zip(["100", "10", "1"].iter())
        .map(|(r, pc)| match r {
            Ok((f, res)) => format!("{} per cent at f = {:.4e} (residual {:.1e})", pc, f, res),
            Err(e) => format!("{} per cent not reached for f in [1e-6, 1e4] ({})", pc, e),
        })
        .collect::<Vec<_>>()
        .join("; ");
    rep.check("ZR08", mono && root_ok,
        format!("full system at the benchmark xi_h = 0.5, M = {:.5e} GeV, conversion rate multiplied by f = {}: Omega_z h^2 = {} (decreasing in f); the zeugons make {}",
            mb, fmt_list(&fs, 3, false), fmt_list(&scan.iter().map(|s| s.1).collect::<Vec<_>>(), 4, true), root_str));
    lap("ZR08");

    // ============================================================ ZR09 two-component dark matter
    // three variants: 0 = the full system, 1 = without the zeugons made by the annihilation of quasi-particles,
    // 2 = without the conversion (the zeugons made by annihilation included)
    let variants = [(1.0, spec), (1.0, spec0), (0.0, spec)];
    let jobs: Vec<(usize, usize)> = (0..5).flat_map(|i| [(i, 0), (i, 1), (i, 2)]).collect();
    let m2: Vec<f64> = par_map(&jobs, |&(i, v)| m_for(xis[i], M_DMDE[i], &variants[v].1, variants[v].0, &|oq: f64, oz: f64| oq + oz).unwrap_or(f64::NAN));
    let k9: Vec<usize> = (0..jobs.len()).collect();
    let om2: Vec<(f64, f64)> = par_map(&k9, |&k| {
        let (i, v) = jobs[k];
        if !m2[k].is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let (oq, oz, _) = omegas(&params(m2[k], xis[i], &variants[v].1, variants[v].0, 0.0, 0.0));
        (oq, oz)
    });
    let pick = |v: usize| -> (Vec<f64>, Vec<(f64, f64)>) { ((0..5).map(|i| m2[3 * i + v]).collect(), (0..5).map(|i| om2[3 * i + v]).collect()) };
    let (m_c, om_c) = pick(0);
    let (m_ns, om_ns) = pick(1);
    let (m_nc, om_nc) = pick(2);
    let rows9: Vec<Vec<f64>> = (0..5)
        .map(|i| vec![xis[i], m_c[i], om_c[i].0, om_c[i].1, m_c[i] / delta, m_ns[i], om_ns[i].0, om_ns[i].1, m_nc[i], om_nc[i].0, om_nc[i].1])
        .collect();
    csv(&format!("{}/data/zrelic/two_component.csv", r), "xi_h,M_full_GeV,Omega_qp_full,Omega_z_full,LambdaUV_full_GeV,M_nosource_GeV,Omega_qp_nosource,Omega_z_nosource,M_noconv_GeV,Omega_qp_noconv,Omega_z_noconv", &rows9);
    let tot_err = om2.iter().map(|(a, b)| ((a + b) / OMEGA_C_H2 - 1.0).abs()).fold(0.0, f64::max);
    let all_fin = om2.iter().all(|(a, b)| a.is_finite() && b.is_finite());
    let frac = |o: &[(f64, f64)]| -> Vec<f64> { o.iter().map(|(a, b)| b / (a + b)).collect() };
    let rat_c: Vec<f64> = (0..5).map(|i| m_c[i] / mq[i]).collect();
    let (fz_c, fz_ns, fz_nc) = (frac(&om_c), frac(&om_ns), frac(&om_nc));
    rep.check("ZR09", all_fin && tot_err < 1e-6,
        format!("quasi-particles and zeugons together give Omega h^2 = 0.120 (to {:.1e}) at M = {} GeV for the FULL system (the conversion and the zeugons made by the annihilation of quasi-particles; ratio to the quasi-particle-only masses {}, zeugon fraction {}; Lambda_UV = M/Delta = {:.4e} GeV at xi_h = 0.5); without the zeugons made by annihilation at M = {} GeV (zeugon fraction {}); without the conversion at M = {} GeV (zeugon fraction {})",
            tot_err, fmt_list(&m_c, 5, true), fmt_list(&rat_c, 6, false), fmt_list(&fz_c, 4, false), m_c[3] / delta,
            fmt_list(&m_ns, 5, true), fmt_list(&fz_ns, 4, false), fmt_list(&m_nc, 5, true), fmt_list(&fz_nc, 4, false)));
    lap("ZR09");

    // ============================================================ ZR10 widths of the amplitude mode and side results
    // sigma (rest frame, mass m) -> zeta(p1) zeta(p2), amplitude M = 2 (M_z^2/F) e1.e2 for real polarization vectors;
    // Gamma = (1/2)(p/(8 pi m^2)) Sum|M|^2 (identical zeugons)
    let m = pr.ms;
    let e = 0.5 * m;
    let pz = (e * e - pr.mz * pr.mz).sqrt();
    let mut sum = 0.0;
    for e1 in pols(e, pz, pr.mz, 1.0).iter() {
        for e2 in pols(e, pz, pr.mz, -1.0).iter() {
            let a = 2.0 * pr.mz * pr.mz / pr.f * dot(e1, e2);
            sum += a * a;
        }
    }
    let g_zz_pol = 0.5 * pz / (8.0 * PI * m * m) * sum;
    let rr = (pr.mz / m).powi(2);
    let g_aa = m.powi(3) / (32.0 * PI * pr.f * pr.f);
    let g_zz = g_aa * (1.0 - 4.0 * rr).sqrt() * (1.0 - 4.0 * rr + 12.0 * rr * rr);
    // unitarity bound on the self-interaction of the quasi-particles at 1000 km/s, benchmark mass
    let v = 1000.0 / C_KM_S;
    let kq = 0.5 * mb * v;
    let sig_max = 4.0 * PI / (kq * kq) * HBARC * HBARC / (mb * GEV_IN_G);
    // the width of sigma at the zeugon threshold: |1/(s - m^2 + i Im Pi)|^2 against |1/(s - m^2)|^2
    let s_z = 4.0 * pr.mz * pr.mz;
    let wcorr = (im_pi_sigma(&pr, s_z) / (pr.ms * pr.ms - s_z)).powi(2);
    rep.check("ZR10", (g_zz_pol / g_zz - 1.0).abs() < 1e-12,
        format!("amplitude mode: the explicit polarization sum gives Gamma(sigma -> zeta zeta) = {:.12e} M against the closed form (m^3/(32 pi F^2)) sqrt(1-4r)(1-4r+12r^2) = {:.12e} M (r = M_z^2/m_sigma^2 = {:.5}); in units of the cutoff Gamma(sigma -> a a) = {:.4}, Gamma(sigma -> zeta zeta) = {:.4} ({:.4} of the former), total {:.4}, Gamma/m_sigma = {:.3}; side results: the width changes |1/(s - m_sigma^2)|^2 at the zeugon threshold by {:.1e}; at 1000 km/s and the benchmark M = {:.4e} GeV (k = {:.3} GeV, k/M_zeta = {:.2e}) one partial wave allows at most sigma/M = 4 pi/(k^2 M) = {:.3e} cm^2/g for the self-interaction of the quasi-particles",
            g_zz_pol, g_zz, rr, g_aa * delta, g_zz * delta, g_zz / g_aa, (g_aa + g_zz) * delta, (g_aa + g_zz) / m, wcorr, mb, kq, kq / (pr.mz * mb), sig_max));

    // ============================================================ ZR11 Sommerfeld factors at zero velocity
    // kappa = 2 mu alpha/m_sigma: zeta zeta (sigma exchange, alpha = g^2/(4 pi), mu = M_z/2); zeta Psi (sigma exchange,
    // alpha = g y/(4 pi), mu = M M_z/(M + M_z)); both potentials are attractive.
    let a_zz = pr.g * pr.g / (4.0 * PI);
    let k_zz = 2.0 * (0.5 * pr.mz) * a_zz / pr.ms;
    let a_zp = pr.g * pr.y / (4.0 * PI);
    let k_zp = 2.0 * (pr.m * pr.mz / (pr.m + pr.mz)) * a_zp / pr.ms;
    let c2 = |k: f64| -> f64 { (sommerfeld0(k).expect("radial equation") - 1.0 - 2.0 * k) / (k * k) };
    let (ka, kb) = (2e-3, 4e-3);
    let c2_0 = 2.0 * c2(ka) - c2(kb);
    let c2_exact = 1.0 + 2.0 * 2f64.ln();
    let s_zz = sommerfeld0(k_zz).expect("radial equation");
    let s_zp = sommerfeld0(k_zp).expect("radial equation");
    rep.check("ZR11", (c2_0 - c2_exact).abs() < 1e-4 && s_zz.is_finite() && s_zp.is_finite(),
        format!("Sommerfeld factors at zero relative velocity from the zero-energy radial equation (CVODE): weak coupling (S - 1 - 2 kappa)/kappa^2 extrapolated to kappa = 0 is {:.6} against 1 + 2 ln 2 = {:.6}; zeugon pairs (alpha = {:.4}, kappa = {:.5}): S = {:.5} (Born 1 + 2 kappa = {:.5}); zeugon on quasi-particle (alpha = {:.4}, kappa = {:.5}): S = {:.5} (Born {:.5})",
            c2_0, c2_exact, a_zz, k_zz, s_zz, 1.0 + 2.0 * k_zz, a_zp, k_zp, s_zp, 1.0 + 2.0 * k_zp));
    lap("ZR10-ZR11");

    // ============================================================ ZR12 what the two-component solution implies
    // (a) The cutoff Lambda_UV = M/Delta and the vacuum energy of the dark sector.  rho_DE = (1 - Omega_m - Omega_r)
    //     rho_crit, with Omega_r of the photons and of N_eff = 3.044 relativistic neutrinos at T0; the vacuum energy is
    //     c_vac Lambda_UV^4 with c_vac = (n_B - n_F)/(16 pi^2) + V_min: the zero-point energy of n_B = 2 bosonic (the
    //     massless zeugon before the breaking) and n_F = 8 fermionic (two Dirac dark spinors) degrees of freedom with a
    //     three-momentum cutoff, plus the condensation energy V_min of set A (CJT, units of the cutoff); c_vac < 0.
    let rhoc = rho_crit_per_h2() * H_LITTLE * H_LITTLE;
    let t0 = T0_K * KB;
    let rho_g = PI * PI / 15.0 * t0.powi(4);
    let om_r = rho_g * (1.0 + 7.0 / 8.0 * (4.0f64 / 11.0).powf(4.0 / 3.0) * NEFF_SM) / rhoc;
    let rho_de_ev4 = (1.0 - OMEGA_M - om_r) * rhoc * 1e36; // GeV^4 -> eV^4
    let c_vac = (2.0 - 8.0) / (16.0 * PI * PI) + read_col("CJT_Vmin");
    let over = |lam_gev: f64| c_vac.abs() * (lam_gev * 1e9).powi(4) / rho_de_ev4;
    let lam_c: Vec<f64> = m_c.iter().map(|m| m / delta).collect();
    let ov_c: Vec<f64> = lam_c.iter().map(|&l| over(l)).collect();
    // The dark-energy program prints rho_DE (4 digits after the point, check DE01) and the overshoot at the
    // quasi-particle-only cutoff M/Delta of the benchmark (3 digits, check DE06); both must be reproduced digit for digit.
    let dmde = fs::read_to_string(format!("{}/reports/dmde_rust.txt", r)).expect("reports/dmde_rust.txt");
    let line_of = |id: &str| dmde.lines().find(|l| l.starts_with(id)).unwrap_or("").to_string();
    let de01 = line_of("CHECK DE01");
    let de06 = line_of("CHECK DE06");
    let rho_printed = de01.split("M_Pl^2 = ").nth(1).and_then(|t| t.split(' ').next()).unwrap_or("").to_string();
    let ov_printed = de06.split(" at xi_h = 0.5,").next().filter(|_| de06.contains(" at xi_h = 0.5,"))
        .and_then(|t| t.rsplit(' ').next()).unwrap_or("").to_string();
    let lam_qb = M_DMDE[3] / delta;
    let (rho_str, ov_str) = (format!("{:.4e}", rho_de_ev4), format!("{:.3e}", over(lam_qb)));
    // (b) The largest xi_h allowed by the ACT DR6 values of N_eff, and the masses there; (d) the zero-velocity
    //     Sommerfeld factors of ZR11 on both rates at the benchmark.  Each job: (xi_h, factor on the conversion, factor
    //     on the pair annihilation, 1 = quasi-particles and zeugons together give 0.120, 0 = quasi-particles alone).
    let xi_act: Vec<f64> = NEFF_ACT.iter().map(|&(n, e)| xi_bound(n, e)).collect();
    let jobs12: Vec<(f64, f64, f64, usize)> = vec![
        (xi_act[0], 1.0, 1.0, 1),
        (xi_act[1], 1.0, 1.0, 1),
        (xi_act[0], 1.0, 1.0, 0),
        (xi_act[1], 1.0, 1.0, 0),
        (0.5, s_zp, s_zz, 1),
    ];
    // two components: the full system (spec); quasi-particles alone: the equation of the dark-matter program (spec0)
    let spec_of = |both: usize| if both == 1 { spec } else { spec0 };
    let m12: Vec<f64> = par_map(&jobs12, |&(xi, fc, fz, both)| {
        let res = if both == 1 {
            m_for_fz(xi, M_DMDE[3], &spec, fc, fz, &|oq: f64, oz: f64| oq + oz)
        } else {
            m_for_fz(xi, M_DMDE[3], &spec0, fc, fz, &|oq: f64, _oz: f64| oq)
        };
        res.unwrap_or(f64::NAN)
    });
    let k12: Vec<usize> = (0..jobs12.len()).collect();
    let om12: Vec<(f64, f64)> = par_map(&k12, |&k| {
        let (xi, fc, fz, both) = jobs12[k];
        if !m12[k].is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let (oq, oz, _) = omegas(&params_fz(m12[k], xi, &spec_of(both), fc, fz));
        (oq, oz)
    });
    let fin12 = m12.iter().all(|m| m.is_finite()) && om12.iter().all(|(a, b)| a.is_finite() && b.is_finite());
    let err12 = k12.iter().map(|&k| {
        let tot = if jobs12[k].3 == 1 { om12[k].0 + om12[k].1 } else { om12[k].0 };
        (tot / OMEGA_C_H2 - 1.0).abs()
    }).fold(0.0, f64::max);
    let fz12: Vec<f64> = om12.iter().map(|(a, b)| b / (a + b)).collect();
    // (c) The benchmark xi_h = 0.5 of the two-component solution: zeugon mass, decay constant, and one partial wave
    //     at 1000 km/s (k = M v/2): sigma/M <= 4 pi/(k^2 M).
    let mb2 = m_c[3];
    let v12 = 1000.0 / C_KM_S;
    let kb2 = 0.5 * mb2 * v12;
    let sig_b2 = 4.0 * PI / (kb2 * kb2) * HBARC * HBARC / (mb2 * GEV_IN_G);
    //     The zeugons are most of this dark matter, so their scattering is bounded too.  Two identical
    //     zeugons (k = M_zeta v/2): the symmetrized amplitude f(theta) + f(pi - theta) is at most twice the amplitude of
    //     one partial wave, so sigma <= 16 pi/k^2 whatever the counting of the final states.  A zeugon on a
    //     quasi-particle (distinguishable particles, k = mu v with the reduced mass mu = M M_zeta/(M + M_zeta)):
    //     sigma <= 4 pi/k^2.  Both per unit mass of the zeugon, the lighter of the partners (the larger ratio).  The
    //     ratios k/M_zeta measure k times the longest range of the exchanged particles (1/M_zeta).
    let mzb2 = pr.mz * mb2;
    let kzz = 0.5 * mzb2 * v12;
    let sig_zz = 16.0 * PI / (kzz * kzz) * HBARC * HBARC / (mzb2 * GEV_IN_G);
    let mu_zq = mb2 * mzb2 / (mb2 + mzb2);
    let kzq = mu_zq * v12;
    let sig_zq = 4.0 * PI / (kzq * kzq) * HBARC * HBARC / (mzb2 * GEV_IN_G);
    //     The Born transfer cross-section of zeugon exchange between the vector charges of two quasi-particles (Feng,
    //     Kaplinghat & Yu, PRL 104 151301, 2010), sigma_T = (8 pi alpha_V^2/(M^2 v^4)) [ln(1 + R^2) - R^2/(1 + R^2)],
    //     alpha_V = alpha_zeta QV^2, R = M v/M_zeta, per unit mass in cm^2/g; R does not depend on M, so sigma_T/M falls
    //     as 1/M^3.  At the quasi-particle-only benchmark M_DMDE[3] it must equal, digit for digit, the value printed by
    //     the dark-energy program (check DM06).
    let alpha_v = pr.g * pr.g / (4.0 * PI) * pr.qv * pr.qv;
    let born = |m: f64| -> f64 {
        let r2 = (v12 / pr.mz).powi(2);
        8.0 * PI * alpha_v * alpha_v / (m * m * v12.powi(4)) * (r2.ln_1p() - r2 / (1.0 + r2)) / m * HBARC * HBARC / GEV_IN_G
    };
    let born_printed = dmde.split("Born sigma_T/M at 1000 km/s = ").nth(1).and_then(|t| t.split(' ').next()).unwrap_or("").to_string();
    let born_str = format!("{:.3e}", born(M_DMDE[3]));
    let born_b2 = born(mb2);
    // (e) The share of the dark entropy that the relic quasi-particles and zeugons keep.  The extra radiation
    //     Delta N_eff = 0.5012 xi_h^4 of Stage 4 counts the whole dark entropy in the axion.  After they leave equilibrium
    //     the relic particles keep part of it.  At a dark temperature T_d a non-relativistic gas of n particles with g
    //     states and mass m has at most the entropy of the same gas in equilibrium at T_d (the Sackur-Tetrode entropy
    //     n [5/2 + ln(g (m T_d/(2 pi))^(3/2)/n)]): a gas that still scatters elastically on the axions has temperature
    //     T_d, and one that has stopped scattering has a lower temperature and the entropy of the moment it stopped.
    //     The bound grows as T_d falls, so it is evaluated at the release of the microwave background (z_* = 1089.9),
    //     the latest epoch at which N_eff is measured, with T_d from the conserved ratio g_ds T_d^3/(g_s T^3) =
    //     9 xi_h^3/106.75 and g_ds = 1 (the axion alone).  Yields from Omega h^2 = 4 M Y_q s0/(rho_crit/h^2) (four
    //     two-state species) and Omega_z h^2 = M_zeta Y_z s0/(rho_crit/h^2); the axion number density (zeta(3)/pi^2) T_d^3.
    let t_rec = t0 * (1.0 + Z_STAR);
    let (_, gs_rec, _) = gstar_full(t_rec);
    let s_rec = 2.0 * PI * PI / 45.0 * gs_rec * t_rec.powi(3);
    let ent: Vec<(f64, f64)> = (0..5)
        .map(|i| {
            let (m, ratio) = (m_c[i], G_DARK_HOT * xis[i].powi(3) / G_SM_HOT);
            let (oq, oz) = om_c[i];
            let yq = oq * rho_crit_per_h2() / (4.0 * m * s0());
            let yz = oz * rho_crit_per_h2() / (pr.mz * m * s0());
            let td = t_rec * (gs_rec * ratio).cbrt();
            let st = |y: f64, g: f64, mass: f64| {
                let n = y * s_rec;
                n * (2.5 + (g * (mass * td / (2.0 * PI)).powf(1.5) / n).ln())
            };
            let frac = (4.0 * st(yq, 2.0, m) + st(yz, 3.0, pr.mz * m)) / (ratio * s_rec);
            let nrat = (4.0 * yq + yz) * s_rec / (ZETA3 / (PI * PI) * td.powi(3));
            (nrat, frac)
        })
        .collect();
    let nrat_max = ent.iter().map(|e| e.0).fold(0.0, f64::max);
    let frac_max = ent.iter().map(|e| e.1).fold(0.0, f64::max);
    let ent_ok = ent.iter().all(|e| e.0.is_finite() && e.1.is_finite() && e.1 > 0.0) && frac_max < 1e-6;
    let rows12: Vec<Vec<f64>> = (0..5)
        .map(|i| vec![(i + 1) as f64, 1.0, xis[i], 1.0, 1.0, m_c[i], om_c[i].0, om_c[i].1, lam_c[i], ov_c[i]])
        .chain(k12.iter().map(|&k| {
            let (xi, fc, fz, both) = jobs12[k];
            vec![(k + 6) as f64, both as f64, xi, fc, fz, m12[k], om12[k].0, om12[k].1, m12[k] / delta, over(m12[k] / delta)]
        }))
        .collect();
    csv(&format!("{}/data/zrelic/two_component_extra.csv", r), "case,both,xi_h,f_conv,f_pair,M_GeV,Omega_qp,Omega_z,LambdaUV_GeV,overshoot", &rows12);
    // masses grow as xi_h falls: M(0.7) < M(xi_ACT,BBN-free) < M(xi_ACT with BBN) < M(0.5)
    let order_ok = m_c[2] < m12[0] && m12[0] < m12[1] && m12[1] < m_c[3] && mq[2] < m12[2] && m12[2] < m12[3] && m12[3] < mq[3];
    rep.check("ZR12", fin12 && err12 < 1e-6 && order_ok && rho_str == rho_printed && ov_str == ov_printed && born_str == born_printed && born_b2 < 1.0 && sig_b2 < 1.0 && sig_zz < 1.0 && sig_zq < 1.0 && c_vac < 0.0 && ent_ok,
        format!("two-component dark matter (the full system: the conversion and the zeugons made by the annihilation of quasi-particles): Lambda_UV = M/Delta = {} GeV at xi_h = 1, {:.7}, 0.7, 0.5, 0.3; the vacuum energy {:.4e} Lambda_UV^4 of the dark sector is negative and exceeds rho_DE = {} eV^4 in size by {} (rho_DE and the overshoot {} at the quasi-particle-only cutoff {:.4e} GeV of the benchmark equal the values printed by the dark-energy program: {}, {}); ACT DR6: xi_h <= {:.4} (N_eff = 2.86 +- 0.13) and {:.4} (2.89 +- 0.11 with BBN data), where quasi-particles and zeugons together give 0.120 (to {:.1e}) at M = {:.5e} and {:.5e} GeV (zeugon fraction {:.4}, {:.4}; Lambda_UV = {:.4e}, {:.4e} GeV; overshoot {:.3e}, {:.3e}) and the quasi-particles alone at M = {:.5e} and {:.5e} GeV; benchmark xi_h = 0.5: M = {:.5e} GeV, M_zeta = {:.4e} GeV, F = {:.4e} GeV, one partial wave at 1000 km/s (k = {:.4} GeV) allows sigma/M <= {:.4e} cm^2/g for two quasi-particles, for two zeugons (k = {:.4} GeV, k/M_zeta = {:.2e}; identical particles, 16 pi/k^2) sigma/M_zeta <= {:.4e} cm^2/g and for a zeugon on a quasi-particle (k = {:.4} GeV, k/M_zeta = {:.2e}; 4 pi/k^2 with the reduced mass) sigma/M_zeta <= {:.4e} cm^2/g, the Born transfer cross-section of zeugon exchange between the vector charges is sigma_T/M = {:.4e} cm^2/g < 1 cm^2/g (alpha_V = alpha_zeta QV^2 = {:.6}, Born parameter alpha_V M/M_zeta = {:.4}; at M = {:.5e} GeV {} cm^2/g, as printed by the dark-energy program: {}); with the zero-velocity Sommerfeld factors on both rates (S = {:.5} on the conversion, {:.5} on the pairs) the benchmark mass is {:.5e} GeV ({:.4} of the tree-level value, zeugon fraction {:.4}); when the microwave background is released (z_* = 1089.9, T = {:.4e} eV, g_s = {:.4}) the relic quasi-particles and zeugons of the five two-component solutions number at most {:.3e} times the axions and keep at most the fraction {:.3e} of the dark entropy (Sackur-Tetrode entropy at T_d; per solution {})",
            fmt_list(&lam_c, 5, true), xis[1], c_vac, rho_str, fmt_list(&ov_c, 3, true), ov_str, lam_qb, rho_printed, ov_printed,
            xi_act[0], xi_act[1], err12, m12[0], m12[1], fz12[0], fz12[1], m12[0] / delta, m12[1] / delta, over(m12[0] / delta), over(m12[1] / delta),
            m12[2], m12[3], mb2, pr.mz * mb2, pr.f * mb2, kb2, sig_b2, kzz, kzz / mzb2, sig_zz, kzq, kzq / mzb2, sig_zq, born_b2, alpha_v, alpha_v / pr.mz, M_DMDE[3], born_str, born_printed,
            s_zp, s_zz, m12[4], m12[4] / mb2, fz12[4], t_rec * 1e9, gs_rec, nrat_max, frac_max,
            ent.iter().map(|e| format!("{:.3e}", e.1)).collect::<Vec<_>>().join(", ")));
    lap("ZR12");

    // ============================================================ ZR14 width of the relative amplitude mode
    // chi (rest frame, mass m_c = m_sigma) -> zeta(k) a(q) through the cubic coupling -(2 M_z/F) chi Z.da: the
    // amplitude is M = (2 M_z/F) e(k).q (the factor i and the sign dropped) for each of the three real polarization
    // vectors of the zeugon, and Gamma = (|k|/(8 pi m^2)) Sum|M|^2 (two different particles).  Closed form, from
    // Sum e^mu e^nu = -eta^{mu nu} + k^mu k^nu/M_z^2, q.q = 0 and k.q = (m^2 - M_z^2)/2:
    //   Gamma(chi -> zeta a) = (m^2 - M_z^2)^3/(16 pi F^2 m^3) = 2 Gamma(sigma -> a a)(1 - r)^3,  r = M_z^2/m^2.
    // chi is odd under charge conjugation, so the cubic Lagrangian has no chi a a and no chi Z Z coupling.  Its decay
    // into two quasi-particles (Yukawa coupling -y chi Psibar Psi, and +y for the quasi-particles of the right-handed
    // pair) has the rate 2 y^2 m beta^3/(8 pi), beta^2 = 1 - 4 M^2/m^2, which closes at m = 2M.  In HS the amplitude
    // modes have exactly m = 2M (CS03 of the condensation program); the m_chi of summary.csv exceeds 2M by the
    // numerical error, about 1e-7, of the derivative expansion that computes it.
    let m = pr.mc;
    let ez = (m * m + pr.mz * pr.mz) / (2.0 * m);
    let kz = (m * m - pr.mz * pr.mz) / (2.0 * m);
    let qa: V4 = [kz, 0.0, 0.0, -kz];
    let c14 = 2.0 * pr.mz / pr.f;
    let g_rel_pol: f64 = pols(ez, kz, pr.mz, 1.0).iter().map(|e| (c14 * dot(e, &qa)).powi(2)).sum::<f64>() * kz / (8.0 * PI * m * m);
    let r14 = (pr.mz / m).powi(2);
    let g_aa14 = m.powi(3) / (32.0 * PI * pr.f * pr.f);
    let g_rel = (m * m - pr.mz * pr.mz).powi(3) / (16.0 * PI * pr.f * pr.f * m.powi(3));
    // equivalence: a zeugon of mass 1e-6 m (same F) against the eaten phase G, coupled by (2/F) chi dG.da (ZR01)
    let mzs = 1e-6 * m;
    let (ezs, kzs) = ((m * m + mzs * mzs) / (2.0 * m), (m * m - mzs * mzs) / (2.0 * m));
    let qs: V4 = [kzs, 0.0, 0.0, -kzs];
    let g_small: f64 = pols(ezs, kzs, mzs, 1.0).iter().map(|e| (2.0 * mzs / pr.f * dot(e, &qs)).powi(2)).sum::<f64>() * kzs / (8.0 * PI * m * m);
    let kg: V4 = [0.5 * m, 0.0, 0.0, 0.5 * m];
    let qg: V4 = [0.5 * m, 0.0, 0.0, -0.5 * m];
    let a_gold = 2.0 / pr.f * dot(&kg, &qg);
    let g_gold = (0.5 * m) / (8.0 * PI * m * m) * a_gold * a_gold;
    let beta2 = 1.0 - 4.0 * pr.m * pr.m / (m * m);
    let g_qq = if beta2 > 0.0 { 2.0 * pr.y * pr.y * m * beta2.powf(1.5) / (8.0 * PI) } else { 0.0 };
    rep.check("ZR14", (g_rel_pol / g_rel - 1.0).abs() < 1e-12 && (g_rel / (2.0 * g_aa14 * (1.0 - r14).powi(3)) - 1.0).abs() < 1e-13
        && (g_small / g_gold - 1.0).abs() < 1e-9 && g_qq < 1e-9 * g_rel,
        format!("relative amplitude mode: the explicit polarization sum gives Gamma(chi -> zeta a) = {:.12e} M against the closed form (m^2 - M_z^2)^3/(16 pi F^2 m^3) = 2 Gamma(sigma -> a a)(1 - r)^3 = {:.12e} M (r = {:.5}); in units of the cutoff Gamma(chi -> zeta a) = {:.4}, Gamma/m_chi = {:.4}; equivalence: with M_z = 1e-6 m and the same F the width is {:.10e} M, and the eaten phase, coupled by (2/F) chi dG.da, gives {:.10e} M; the decay into two quasi-particles, which closes at m_chi = 2M (the exact HS value), gives {:.2e} M at the computed m_chi = {:.9} M, {:.1e} of the width",
            g_rel_pol, g_rel, r14, g_rel * delta, g_rel / m, g_small, g_gold, g_qq, m, g_qq / g_rel));
    lap("ZR14");

    // ============================================================ ZR15 annihilation of the quasi-particles at tree level
    // Psi Psibar -> zeta zeta and -> zeta a are the channels open at threshold whose amplitudes start in an s wave;
    // Psi Psibar -> a a, computed here as well, starts in a p wave (the s-wave states of a pair are 0^-+ and 1^--, two
    // axions in an s wave are 0^++), and every channel with sigma or chi in the final state is closed at threshold
    // (sigma a opens at sqrt(s) = m_sigma = 2M, the threshold itself).  With both quasi-particles at rest (s = 4 M^2):
    //   sigma v = p_f |Mbar|^2 S/(32 pi M^3),   |Mbar|^2 = (1/4) Sum|M|^2,   S = 1/2 for two zeugons, 1 for zeta a,
    // from sigma = (p_f/p_i) Int dOmega |Mbar|^2 S/(64 pi^2 s) and v = 4 p_i/sqrt(s).  The s-channel sigma and chi couple
    // through Psibar Psi, whose matrix element between a quasi-particle and an antiparticle at rest vanishes, so they do
    // not enter the threshold value (checked below by moving their masses).
    let thr = |p: &Par, cth: f64| -> ([f64; 9], [f64; 3]) { (sumsq_ann_zz(p, 4.0, cth, true), sumsq_ann_za(p, 4.0, cth, true)) };
    // (a) the normalization: a vector boson of mass 1e-3 M with charge QV = 1, QA = 0 and coupling e = 0.3 must give the
    //     annihilation of a Dirac pair into two photons, sigma v = pi alpha^2/M^2 (Dirac 1930)
    let pr_qed = Par { m: 1.0, mz: 1e-3, f: 1.0, ms: 3.0, mc: 3.0, g: 0.3, y: 0.0, qv: 1.0, qa: 0.0 };
    let tq = sumsq_ann_zz(&pr_qed, 4.0, 0.37, true);
    let a_qed = pr_qed.g * pr_qed.g / (4.0 * PI);
    let sv_qed = (1.0 - pr_qed.mz * pr_qed.mz).sqrt() * tq.iter().sum::<f64>() / 4.0 * 0.5 / (32.0 * PI);
    let qed_dev = (sv_qed / (PI * a_qed * a_qed) - 1.0).abs();
    // (b) current conservation: with QA = 0 (and no sigma coupling) the polarization e1 -> k1 gives zero between
    //     on-shell spinors, for every e2; (c) the matrix of zeta a equals the crossed conversion matrix; (d) the Ward
    //     identity of the conversion (ZR03), crossed: e -> -k1/M_z gives the matrix of the eaten phase
    let pr_v = Par { qa: 0.0, y: 0.0, ..pr };
    let (mut ward_v, mut cross, mut ward_a, mut deriv) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for &sq in [4.5, 6.0, 10.0, 40.0].iter() {
        for &c in [-0.85, -0.2, 0.45, 0.9].iter() {
            let (p1, p2, k1, k2) = kin_ann(&pr_v, sq, c, pr.mz, pr.mz);
            let lp = msub(&slash(&p2), &mscale_r(&mid(), pr.m));
            let rp = madd(&slash(&p1), &mscale_r(&mid(), pr.m));
            let sand = |g: &M4| mmul(&mmul(&lp, g), &rp);
            let ek = [k1[0] / pr.mz, k1[1] / pr.mz, k1[2] / pr.mz, k1[3] / pr.mz];
            let el = pols_xz(&k1, pr.mz)[2];
            for e2 in pols_xz(&k2, pr.mz).iter() {
                let w = sand(&gamma_ann_zz(&pr_v, &p1, &k1, &k2, &ek, e2, false));
                let ph = sand(&gamma_ann_zz(&pr_v, &p1, &k1, &k2, &el, e2, false));
                ward_v = ward_v.max(mmaxabs(&w) / mmaxabs(&ph));
            }
            let (p1, p2, k1, k2) = kin_ann(&pr, sq, c, pr.mz, 0.0);
            let lp = msub(&slash(&p2), &mscale_r(&mid(), pr.m));
            let rp = madd(&slash(&p1), &mscale_r(&mid(), pr.m));
            let sand = |g: &M4| mmul(&mmul(&lp, g), &rp);
            let mk1 = [-k1[0], -k1[1], -k1[2], -k1[3]];
            for e in pols_xz(&k1, pr.mz).iter() {
                let a = sand(&gamma_ann_za(&pr, &p1, &k1, &k2, e, false));
                let b = sand(&gamma_conv(&pr, &mk1, &p1, &k2, e, false));
                cross = cross.max(mmaxabs(&msub(&a, &b)) / mmaxabs(&b));
            }
            let ep = [mk1[0] / pr.mz, mk1[1] / pr.mz, mk1[2] / pr.mz, mk1[3] / pr.mz];
            let gz = sand(&gamma_ann_za(&pr, &p1, &k1, &k2, &ep, false));
            let gg = sand(&gamma_conv_goldstone(&pr, &mk1, &p1, &k2));
            ward_a = ward_a.max(mmaxabs(&msub(&gz, &gg)) / mmaxabs(&gg));
            // (i) Psi Psibar -> a a: the pseudoscalar form with its contact vertex equals the derivative form
            let (p1, p2, k1, k2) = kin_ann(&pr, sq, c, 0.0, 0.0);
            let lp = msub(&slash(&p2), &mscale_r(&mid(), pr.m));
            let rp = madd(&slash(&p1), &mscale_r(&mid(), pr.m));
            let ga = mmul(&mmul(&lp, &gamma_ann_aa(&pr, &p1, &k1, &k2, true)), &rp);
            let gd = mmul(&mmul(&lp, &gamma_ann_aa_deriv(&pr, &p1, &k1, &k2, true)), &rp);
            deriv = deriv.max(mmaxabs(&msub(&ga, &gd)) / mmaxabs(&gd));
        }
    }
    // (e) at threshold the summed |M|^2 does not depend on the direction of the final state; (f) nor on the masses of
    //     sigma and chi (moved from 2M to 3M and 5M)
    let (tz0, ta0) = thr(&pr, 0.3);
    let (mut rot, mut sch) = (0.0f64, 0.0f64);
    let sz0: f64 = tz0.iter().sum();
    let sa0: f64 = ta0.iter().sum();
    for &c in [-0.8, 0.1, 0.7].iter() {
        let (tz, ta) = thr(&pr, c);
        rot = rot.max((tz.iter().sum::<f64>() / sz0 - 1.0).abs()).max((ta.iter().sum::<f64>() / sa0 - 1.0).abs());
    }
    for &mh in [3.0, 5.0].iter() {
        let (tz, ta) = thr(&Par { ms: mh, mc: mh, ..pr }, 0.3);
        sch = sch.max((tz.iter().sum::<f64>() / sz0 - 1.0).abs()).max((ta.iter().sum::<f64>() / sa0 - 1.0).abs());
    }
    // (g) the threshold values in units of 1/M^2
    let c_zz = (1.0 - pr.mz * pr.mz).sqrt() * 0.5 / (4.0 * 32.0 * PI); // p_f = sqrt(M^2 - M_z^2), S = 1/2
    let c_za = (4.0 - pr.mz * pr.mz) / 4.0 / (4.0 * 32.0 * PI); // p_f = (s - M_z^2)/(2 sqrt s), S = 1
    let sv_zz = c_zz * sz0;
    let sv_tt = c_zz * (tz0[0] + tz0[1] + tz0[3] + tz0[4]);
    let sv_tl = c_zz * (tz0[2] + tz0[5] + tz0[6] + tz0[7]);
    let sv_ll = c_zz * tz0[8];
    let sv_za = c_za * sa0;
    let (sv_zat, sv_zal) = (c_za * (ta0[0] + ta0[1]), c_za * ta0[2]);
    let sv_tree = sv_zz + sv_za;
    // a a at threshold (p_f = M, S = 1/2), relative to the total; and the zeugons made per annihilation
    let sv_aa = 0.5 / (4.0 * 32.0 * PI) * sumsq_ann_aa(&pr, 4.0, 0.3, true);
    let (b_zz, b_za) = (sv_zz / sv_tree, sv_za / sv_tree);
    let n_zeta = 2.0 * b_zz + b_za;
    // (h) the explicit amplitudes against the closed forms used by the freeze-out above (c_ann_closed), and their sum
    //     against the value printed by the dark-matter program (6 digits after the point, its note DM2), digit for digit
    let dev_closed = [(sv_tt / ann[0] - 1.0).abs(), (sv_tl / ann[1] - 1.0).abs(), (sv_za / ann[2] - 1.0).abs(), (sv_tree / c_ann - 1.0).abs()]
        .iter().fold(0.0f64, |a, &b| a.max(b));
    let c_ann_printed = dmde.split("c_ann = ").nth(1).and_then(|t| t.split(' ').next()).unwrap_or("").to_string();
    let c_ann_str = format!("{:.6}", sv_tree);
    // (i) the estimate pi (2 alpha_zeta)^2/M^2, alpha_zeta = g^2/(4 pi) (in set A 2 alpha_zeta = 0.15 pi = pi lambda),
    //     and the quasi-particles alone at the benchmark xi_h = 0.5: the mass that gives Omega h^2 = 0.120 with the
    //     threshold value of the tree level (must reproduce the benchmark of the dark-matter program) and with the
    //     estimate (no zeugons made by annihilation in either)
    let alpha_z = pr.g * pr.g / (4.0 * PI);
    let sv_est = PI * (2.0 * alpha_z).powi(2);
    let x15 = sv_tree / sv_est;
    let m_sv = |fsv: f64| -> Result<f64, String> {
        let g = |lm: f64| {
            let mut p = params(lm.exp(), xis[3], &spec0, 0.0, 0.0, 0.0);
            p[P_SVQ] *= fsv;
            (omegas(&p).0 / OMEGA_C_H2).ln()
        };
        root_illinois(g, (0.1 * M_DMDE[3]).ln(), (10.0 * M_DMDE[3]).ln(), 1e-11, 1e-9).map(|(lm, _)| lm.exp())
    };
    let mb_tree = m_sv(1.0).unwrap_or(f64::NAN);
    let mb_est = m_sv(1.0 / x15).unwrap_or(f64::NAN);
    rep.check("ZR15", qed_dev < 1e-5 && ward_v < 1e-10 && cross < 1e-12 && ward_a < 1e-11 && deriv < 1e-12 && rot < 1e-12 && sch < 1e-12
        && sv_aa.abs() < 1e-12 * sv_tree && dev_closed < 1e-10 && c_ann_str == c_ann_printed
        && (mb_tree / M_DMDE[3] - 1.0).abs() < 2e-5 && mb_est.is_finite(),
        format!("annihilation of the quasi-particles at tree level (units of M): a vector boson of mass 1e-3 M with QV = 1, QA = 0 gives at threshold sigma v = {:.8} pi alpha^2/M^2 (two photons: pi alpha^2/M^2); with QA = 0 the polarization e1 -> k1 gives zero between on-shell spinors to {:.1e}; the matrix of zeta a equals the crossed conversion matrix to {:.1e} and obeys the crossed Ward identity of ZR03 (e -> -k1/M_z gives the eaten phase) to {:.1e}; the amplitude of a a with the pseudoscalar coupling and its contact vertex equals the one with the derivative coupling (d_mu a/(2F)) Psibar gamma^mu gamma5 Psi to {:.1e}; at threshold the summed |M|^2 depends on the direction of the final state by {:.1e} and on the masses of sigma and chi by {:.1e}; threshold sigma v: Psi Psibar -> zeta zeta {:.6}/M^2 (two transverse zeugons {:.6}, one transverse and one longitudinal {:.6}, two longitudinal {:.1e}), Psi Psibar -> zeta a {:.6}/M^2 (transverse zeugon {:.6}, longitudinal {:.1e}), Psi Psibar -> a a {:.1e}/M^2; together c_ann = {}/M^2 (the dark-matter program prints {}); the closed forms agree with the explicit amplitudes to {:.1e}; {:.4} times the estimate pi (2 alpha_zeta)^2/M^2 = {:.6}/M^2 (2 alpha_zeta/(0.15 pi) - 1 = {:.1e}); in units of the cutoff {:.5}; fractions {:.4} (zeta zeta) and {:.4} (zeta a), so {:.4} zeugons per annihilation at rest; quasi-particles alone at xi_h = 0.5: Omega h^2 = 0.120 at M = {:.5e} GeV with the threshold value of the tree level (benchmark {:.5e}) and at M = {:.5e} GeV with the estimate (ratio {:.4})",
            sv_qed / (PI * a_qed * a_qed), ward_v, cross, ward_a, deriv, rot, sch, sv_zz, sv_tt, sv_tl, sv_ll, sv_za, sv_zat, sv_zal, sv_aa, c_ann_str, c_ann_printed,
            dev_closed, x15, sv_est, 2.0 * alpha_z / (0.15 * PI) - 1.0, sv_tree / (delta * delta), b_zz, b_za, n_zeta, mb_tree, M_DMDE[3], mb_est, mb_tree / mb_est));
    lap("ZR15");

    rep.note(format!("# freeze-out integrations: {} in all, {} needed a relative tolerance looser than 1e-10", N_SOLVE.load(std::sync::atomic::Ordering::Relaxed), N_LOOSE.load(std::sync::atomic::Ordering::Relaxed)));
    rep.note(format!("# SUMMARY {} PASS, {} FAIL", rep.npass, rep.nfail));
    fs::write(format!("{}/reports/zrelic_rust.txt", r), rep.lines.join("\n") + "\n").expect("report");
}
