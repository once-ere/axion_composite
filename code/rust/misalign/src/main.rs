//! misalign -- PROJECT axion_composite: the computations behind the explanation of the statement
//! "the axion works as dark matter through misalignment".
//!
//! PHYSICS IN ONE PARAGRAPH
//!   The axion field a_ax = F psi is taken homogeneous (the same everywhere); F is the decay constant and psi the
//!   axion phase measured from the vacuum.  Its potential is V = (m_ax^2 F^2/4)(1 - cos 2 psi): minimum at psi = 0,
//!   curvature m_ax^2 there (V = m_ax^2 a_ax^2/2 + ...).  In a spatially flat universe the field obeys
//!   a_ax'' + 3 H a_ax' + dV/da_ax = 0.  With tau = m_ax t and ' = d/dtau this is
//!       psi'' + (k/tau) psi' + (1/2) sin 2 psi = 0,      psi(0) = psi_i,  psi'(0) = 0,
//!   where k = 3/2 in the radiation era (H = 1/(2t), scale factor a_sf proportional to t^(1/2)) and k = 2 in the matter
//!   era (H = 2/(3t), a_sf proportional to t^(2/3)); in both cases a_sf^3 is proportional to tau^k.
//!   The energy density and the pressure of the field, in units of m_ax^2 F^2, are
//!       E_ax = psi'^2/2 + (1 - cos 2 psi)/4,      P_ax = psi'^2/2 - (1 - cos 2 psi)/4,      w = P_ax/E_ax.
//!
//! HOW IT IS SOLVED
//!   The program integrates the scaled field u = psi/psi_i (u(0) = 1), so that every initial angle, also 1e-4, is
//!   solved with variables of order one:
//!       u'' = -(k/tau) u' - sin(2 psi_i u)/(2 psi_i).
//!   Three running integrals are carried along with the field:
//!       P' = tau^k P_ax/psi_i^2,      R' = tau^k E_ax/psi_i^2,      Q' = tau^k g(psi)/psi_i^2,
//!   with g(psi) = psi V'(psi)/2 - V(psi) = (psi sin 2psi)/4 - (sin^2 psi)/2 (in units of m_ax^2 F^2), where
//!   (1 - cos 2 psi)/(4 psi_i^2) is computed as sin^2(psi_i u)/(2 psi_i^2), and g by its Taylor series
//!   -x^4/6 + 2x^6/45 - x^8/210 for |x| < 1e-2, without cancellation.
//!   VIRIAL IDENTITY (exact): from (psi psi')' = psi'^2 - (k/tau) psi psi' - psi V'(psi),
//!       tau^k P_ax = (1/2) d(tau^k psi psi')/dtau + tau^k g(psi),   so   P - Q - (1/2) tau^k u u' = constant.
//!   Between two zeros of psi the boundary term vanishes: the pressure weighted with the comoving volume tau^k averages
//!   to Int tau^k g / Int tau^k E_ax, which is exactly zero for a quadratic potential (g = 0) and -E_ax/4 to leading
//!   order for V = (1 - cos 2psi)/4 = psi^2/2 - psi^4/6 + ... (g = -psi^4/6, <psi^4> = 3A^4/8, E_ax = A^2/2).  Between two
//!   zeros z_a < z_b of psi, which are a whole number N of half-periods of the field apart (and so a whole number of
//!   periods of the pressure, which oscillates twice as fast):
//!       <w>   = [P(z_b) - P(z_a)]/[R(z_b) - R(z_a)]                 (equation of state averaged over whole cycles),
//!       C     = psi_i^2 [R(z_b) - R(z_a)]/(z_b - z_a)                (cycle average of tau^k E_ax),
//!       omega = pi N/(z_b - z_a)                                     (angular frequency in units of m_ax),
//!       C_N   = psi_i^2 [R(z_b) - R(z_a) + P(z_b) - P(z_a)]/[(z_b - z_a) omega]   (cycle average of tau^k psi'^2/omega).
//!   For a periodic oscillation <psi'^2>/omega is the action J = closed integral of psi' dpsi divided by 2 pi, i.e. the
//!   number density n of axions in units of m_ax F^2; tau^k is a_sf^3 up to a constant, so C_N measures the number of
//!   axions per comoving volume.  It is an adiabatic invariant, also when the oscillation is anharmonic; C approaches
//!   C_N as the amplitude shrinks (E_ax = m_ax n for a harmonic oscillation).
//!   The zeros and the values of P and R there come from cubic Hermite interpolation between the output times, with
//!   the derivatives given by the equations themselves.  The start at tau0 = 1e-3 uses the series
//!       psi = psi_i - (sin 2 psi_i/(4(1+k))) tau^2 + (sin 4 psi_i/(8(1+k)(12+4k))) tau^4 + O(tau^6),
//!   i.e. psi_i - (sin 2psi_i/10) tau^2 + (sin 4psi_i/360) tau^4 in the radiation era.
//!   Integrator: CVODE (BDF, variable order 1 to 5, Newton iteration with a dense linear solver) of the pure-Rust
//!   port of SUNDIALS 7.8.0, through the crate odes of this project.  The Runge-Kutta method is never used.
//!
//! WHAT IS COMPUTED (one line "CHECK <id> PASS|FAIL ..." each, in reports/misalign_rust.txt); radiation era unless said
//!   MS01  the frozen stage: the solution equals the series above at tau = 0.05, 0.1, 0.2; how far psi has moved,
//!         and 1 + w, at H = 10 m_ax, 5 m_ax and m_ax (tau = 0.05, 0.1, 0.5), for psi_i = 1e-4, 0.5, 1, 1.5.
//!   MS02  the small-angle limit: at psi_i = 1e-4 the solution equals the exact solution of the linearized equation,
//!         u = Gamma(5/4) (tau/2)^(-1/4) J_(1/4)(tau), for 0 < tau <= 650 (power series of J_(1/4) up to tau = 15,
//!         its asymptotic expansion, 16 terms, beyond); for 50 <= tau <= 650 the leading term of that expansion,
//!         u ~ A tau^(-3/4) cos(tau - 3 pi/8) with A = Gamma(5/4) 2^(1/4) sqrt(2/pi), differs from J_(1/4) and from the
//!         CVODE solution by the size of the next term, (3/32) sqrt(2/pi) tau^(-3/2) in J_(1/4) and
//!         A (3/32) tau^(-7/4) in u.
//!   MS03  the onset of the oscillation: the first passage through the minimum, tau_1(psi_i), and H/m_ax there;
//!         tau_1(1e-4) equals the first zero j of J_(1/4); tau_1 grows with psi_i.
//!   MS04  the cycle-averaged equation of state <w> in the windows tau in [100, 150], [300, 350] and [550, 650]: the
//!         virial identity P - Q - tau^k u u'/2 = constant holds at every output time to 1e-7; for psi_i = 1e-4
//!         |<w>| < 1e-9 (zero for a quadratic potential); for psi_i >= 0.3 <w> equals the leading anharmonic value
//!         -E_ax/4, averaged over the window, to 10 per cent; |<w>| < 2e-4 in the last window.
//!   MS05  the dilution like matter: C_N (number of axions per comoving volume) is the same in the last two windows to
//!         2e-5, C (energy per comoving volume) to 5e-4; for psi_i = 1e-4 both equal
//!         C_harm = psi_i^2 Gamma(5/4)^2 sqrt(2)/pi to 1/tau^2.
//!   MS06  the anharmonic factor C_N/C_harm at psi_i = 0.3, 0.5, 1, 1.3, 1.5: above 1 and growing with psi_i.
//!   MS07  the axion energy when H = m_ax is a small fraction F^2 E_ax(0)/(3 M_Pl^2) of the radiation, at the
//!         Lyman-alpha bound 2e-20 eV itself and at every scanned mass above it, so it does not change the expansion;
//!         the oscillation starts deep in the radiation era (T_osc/T_eq).
//!   MS08  the relic density: the decay constant F that gives Omega_c h^2 = 0.120 at m_ax = 2e-20 eV, 1e-5 eV, 1 eV and
//!         100 eV for psi_i = 0.3, 1, 1.5, the temperature T_osc at which H = m_ax, and F < M_Pl; the largest F/M_Pl
//!         over the Lyman-alpha bound itself and the scanned masses above it, and where it occurs.
//!   MS09  the decay constants of MS08, on the 121 masses of the scan of the project's dark-matter program
//!         (data/dmde/misalignment_F_required.csv), agree with that program.
//!   MS10  self-interaction: the quartic coupling lambda_4 = -4 m_ax^2/F^2 and the threshold cross-section per mass
//!         sigma/m_ax = m_ax/(8 pi F^4) of axion-axion scattering, against the bound 1 cm^2/g.
//!   MS11  decay kinematics: the axion mass is far below the thresholds of a decay into two quasi-particles,
//!         2M (M = Sigma(0) Lambda_UV), and into two zeugons, 2 M_zeta (M_zeta = 0.08276 Lambda_UV), with
//!         Lambda_UV = F/F_CJT (set A of the condensation); the factor min(2M, 2 M_zeta)/m_ax is printed.
//!   MS12  the matter era (k = 2): for psi_i = 1e-4 the exact solution is sin(tau)/tau (first zero pi, tau^2 <E_ax>
//!         = psi_i^2/2); C_N is the same in the windows [300, 350] and [550, 650] to 2e-5 for psi_i = 1e-4, 1, 1.5;
//!         the virial identity holds to 1e-7; <w> as in MS04.
//!   MS13  the cited cosmological inputs: the share Omega_c/Omega_m of the matter that is not made of atoms; g_* and
//!         g_*s after the annihilation of electrons and positrons for three species of neutrinos that decouple
//!         instantly, 2 + (7/8) 6 (4/11)^(4/3) and 2 + (7/8) 6 (4/11) = 43/11, against the cited 3.36 and 3.91, and the
//!         cited s0 against (2 pi^2/45)(43/11) T0^3; g_* = 2 + (7/8) 2 N_eff (4/11)^(4/3) for N_eff = 3.044, and the
//!         change of the decay constants of MS08 when this value replaces 3.36 below the first step of g_*.
//!
//! CITED INPUTS (GeV units unless stated): reduced Planck mass 2.435e18; rho_crit/h^2 = 1.05375e-5 GeV cm^-3;
//!   s0 = 2891.2 cm^-3; T0 = 2.7255 K (Particle Data Group 2024, Astrophysical constants); h = 0.674, Omega_m = 0.315,
//!   Omega_c h^2 = 0.120 (Planck 2018 VI); N_eff = 3.044 (Bennett et al. 2021); m_ax > 2e-20 eV (Rogers and Peiris
//!   2021); sigma/m < 1 cm^2/g (Markevitch et al. 2004); the plateau values of g_* and g_*s (Kolb and Turner).
//! NAMES (program -> symbols of the explanation): psi -> psi; u -> psi/psi_i; tau -> tau = m_ax t; e -> E_ax;
//!   ma -> m_ax; f -> F; c -> C_E (energy constant); cn -> C_N (number constant); t_osc -> T_osc; k -> gamma_H = 3Ht
//!   (the friction coefficient); gfun, g -> r_vir (the virial remainder); wq -> Int tau^gamma_H r_vir / Int tau^gamma_H
//!   E_ax; lam4, lambda_4 -> lambda_ax (the quartic self-coupling); amplitude of psi -> psi_amp.
//! OUTPUT: reports/misalign_rust.txt; data/misalign/field.csv (the field, its energy and w up to tau = 40),
//!   data/misalign/halfperiods.csv (averages over each half-period), data/misalign/windows.csv, data/misalign/matter.csv,
//!   data/misalign/relic.csv.
//! RUN: cargo run --release --manifest-path code/rust/Cargo.toml -p misalign
#![allow(clippy::needless_range_loop)]
use odes::cv;
use std::f64::consts::PI;
use std::fs;

// ------------------------------------------------------------------ cited constants
const MPL: f64 = 2.435e18; // reduced Planck mass, GeV
const H_LITTLE: f64 = 0.674;
const RHOC_PER_H2_CM3: f64 = 1.05375e-5; // GeV cm^-3
const S0_CM3: f64 = 2891.2; // cm^-3
const T0_K: f64 = 2.7255; // K
const KB: f64 = 8.617333262e-14; // Boltzmann constant, GeV/K
const HBARC: f64 = 1.97326980e-14; // GeV cm
const GEV_IN_G: f64 = 1.78266192e-24; // grams per GeV
const OMEGA_M: f64 = 0.315;
const NEFF_SM: f64 = 3.044;
const OMEGA_C_H2: f64 = 0.120;
const LYA_MIN_EV: f64 = 2e-20;
const SIDM_MAX_CM2_G: f64 = 1.0;
const GAMMA_5_4: f64 = 0.906_402_477_055_477; // Gamma(5/4)
const TAU0: f64 = 1e-3; // start of the integration (the series covers [0, TAU0])
const RTOL: f64 = 1e-12; // CVODE relative tolerance
const ATOL: f64 = 1e-15; // CVODE absolute tolerance (all variables are of order one or smaller)
const RAD: f64 = 1.5; // friction coefficient k of the radiation era
const MAT: f64 = 2.0; // friction coefficient k of the matter era

fn root() -> String {
    format!("{}/../../..", env!("CARGO_MANIFEST_DIR"))
}

struct Report {
    lines: Vec<String>,
    npass: usize,
    nfail: usize,
}
impl Report {
    fn check(&mut self, id: &str, ok: bool, d: String) {
        if ok {
            self.npass += 1
        } else {
            self.nfail += 1
        }
        let l = format!("CHECK {} {}  {}", id, if ok { "PASS" } else { "FAIL" }, d);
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
        let line: Vec<String> = r.iter().map(|x| format!("{:.12e}", x)).collect();
        s.push_str(&line.join(","));
        s.push('\n');
    }
    fs::write(path, s).expect("write csv");
}
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

// ------------------------------------------------------------------ the Standard Model and the expansion
/// Effective numbers of relativistic degrees of freedom of the Standard Model at temperature T (GeV): energy g_* and
/// entropy g_*s.  The cited plateau values (Kolb and Turner) are joined by smooth steps (1 + tanh(ln(T/T_i)/0.25))/2
/// placed, by choice, at T_i = 0.3 MeV, 120 MeV, 200 MeV, 600 MeV, 1.5 GeV, 20 GeV and 45 GeV (the same model as the
/// project's dark-matter program).
fn gstar(t: f64) -> (f64, f64) {
    gstar_low(t, G_LOW)
}
/// The values of g_* and g_*s below the first step, after the annihilation of electrons and positrons: photons and
/// three species of neutrinos that decouple instantly (Kolb and Turner).
const G_LOW: f64 = 3.36;
const GS_LOW: f64 = 3.91;
/// g_* and g_*s as in gstar, but with the value g0 of g_* below the first step (g_*s keeps GS_LOW); MS13 uses it to
/// measure the effect of the neutrino content N_eff on g_* (gstar(t) is gstar_low(t, G_LOW)).
fn gstar_low(t: f64, g0: f64) -> (f64, f64) {
    let steps = [(3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75)];
    let (mut g, mut gs) = (g0, GS_LOW);
    let mut prev = (g0, GS_LOW);
    for &(tt, gv) in steps.iter() {
        let w = 0.5 * (1.0 + ((t / tt).ln() / 0.25).tanh());
        g += w * (gv - prev.0);
        gs += w * (gv - prev.1);
        prev = (gv, gv);
    }
    (g, gs)
}
/// 1 cm^-3 in GeV^3
fn cm3() -> f64 {
    HBARC.powi(3)
}
fn rho_crit_per_h2() -> f64 {
    RHOC_PER_H2_CM3 * cm3()
}
fn s0() -> f64 {
    S0_CM3 * cm3()
}
/// photon temperature today in GeV
fn t0() -> f64 {
    T0_K * KB
}
/// Hubble rate of the radiation era, H = sqrt(pi^2 g_* / 90) T^2 / M_Pl
fn hubble_low(t: f64, g0: f64) -> f64 {
    (PI * PI * gstar_low(t, g0).0 / 90.0).sqrt() * t * t / MPL
}
/// T_osc: the temperature (GeV) at which H = m_ax (fixed-point iteration on g_*)
fn t_osc(ma: f64) -> f64 {
    t_osc_low(ma, G_LOW)
}
/// T_osc with the value g0 of g_* below the first step
fn t_osc_low(ma: f64, g0: f64) -> f64 {
    let mut t = (ma * MPL).sqrt();
    for _ in 0..80 {
        t = (ma * MPL / (PI * PI * gstar_low(t, g0).0 / 90.0).sqrt()).sqrt();
    }
    t
}
/// Omega h^2 of the axions for decay constant f (GeV), mass ma (GeV) and number constant c:
/// n = m_ax F^2 c tau^(-3/2) with tau = m_ax t = m_ax/(2H), so at T_osc (H = m_ax) n = 2^(3/2) m_ax F^2 c;
/// n/s is constant afterwards, and Omega h^2 = m_ax (n/s) s0/(rho_crit/h^2).
/// (g0 is the value of g_* below the first step; the results of MS07 to MS12 use G_LOW)
fn omega_mis_low(ma: f64, f: f64, c: f64, g0: f64) -> f64 {
    let t = t_osc_low(ma, g0);
    let (_, gs) = gstar_low(t, g0);
    let h = hubble_low(t, g0);
    let n = 2f64.powf(1.5) * f * f * c * h.powf(1.5) * ma.powf(-0.5);
    let s = 2.0 * PI * PI / 45.0 * gs * t.powi(3);
    ma * (n / s) * s0() / rho_crit_per_h2()
}
/// the decay constant that makes Omega h^2 = 0.120
fn f_required(ma: f64, c: f64) -> f64 {
    f_required_low(ma, c, G_LOW)
}
/// the same with the value g0 of g_* below the first step
fn f_required_low(ma: f64, c: f64, g0: f64) -> f64 {
    (OMEGA_C_H2 / omega_mis_low(ma, 1.0, c, g0)).sqrt()
}

// ------------------------------------------------------------------ the field equation
/// g(x) = x V'(x)/2 - V(x) = (x sin 2x)/4 - (sin^2 x)/2, by its Taylor series for |x| < 1e-2 (no cancellation)
fn gfun(x: f64) -> f64 {
    if x.abs() < 1e-2 {
        let x2 = x * x;
        x2 * x2 * (-1.0 / 6.0 + x2 * (2.0 / 45.0 - x2 / 210.0))
    } else {
        0.25 * x * (2.0 * x).sin() - 0.5 * x.sin() * x.sin()
    }
}
/// y = [u, u', P, R, Q]; p = [psi_i, k]
fn rhs(tau: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let (pi_, k) = (p[0], p[1]);
    let (u, v) = (y[0], y[1]);
    yd[0] = v;
    yd[1] = -k / tau * v - (2.0 * pi_ * u).sin() / (2.0 * pi_);
    let kin = 0.5 * v * v;
    let s = (pi_ * u).sin() / pi_;
    let pot = 0.5 * s * s; // (1 - cos 2 psi)/(4 psi_i^2)
    let wgt = tau.powf(k);
    yd[2] = wgt * (kin - pot);
    yd[3] = wgt * (kin + pot);
    yd[4] = wgt * gfun(pi_ * u) / (pi_ * pi_);
}
/// E_ax/psi_i^2 and P_ax/psi_i^2 at one point
fn e_p(psi_i: f64, y: &[f64]) -> (f64, f64) {
    let kin = 0.5 * y[1] * y[1];
    let s = (psi_i * y[0]).sin() / psi_i;
    let pot = 0.5 * s * s;
    (kin + pot, kin - pot)
}
/// the series solution u and u' near tau = 0
fn series(psi_i: f64, k: f64, tau: f64) -> (f64, f64) {
    let a2 = -(2.0 * psi_i).sin() / (4.0 * (1.0 + k) * psi_i);
    let a4 = (4.0 * psi_i).sin() / (8.0 * (1.0 + k) * (12.0 + 4.0 * k) * psi_i);
    (1.0 + a2 * tau * tau + a4 * tau.powi(4), 2.0 * a2 * tau + 4.0 * a4 * tau.powi(3))
}
struct Run {
    psi_i: f64,
    k: f64,
    tau: Vec<f64>,
    y: Vec<Vec<f64>>,
    nsteps: i64,
    d0: f64,
}
fn integrate(psi_i: f64, k: f64, touts: &[f64]) -> Run {
    let (u0, v0) = series(psi_i, k, TAU0);
    let s = psi_i.sin() / psi_i;
    // Int_0^tau0 tau^k E_ax/psi_i^2 dtau; the field is at rest there, so E_ax = -P_ax = potential
    let r0 = TAU0.powf(k + 1.0) / (k + 1.0) * 0.5 * s * s;
    let q0 = TAU0.powf(k + 1.0) / (k + 1.0) * gfun(psi_i) / (psi_i * psi_i);
    let y0 = [u0, v0, -r0, r0, q0];
    let (ys, st) = cv::solve(rhs, &[psi_i, k], &y0, TAU0, touts, RTOL, ATOL, 10_000_000).expect("CVODE failed");
    let d0 = y0[2] - y0[4] - 0.5 * TAU0.powf(k) * y0[0] * y0[1];
    Run { psi_i, k, tau: touts.to_vec(), y: ys, nsteps: st.nsteps, d0 }
}
/// largest change of the virial combination P - Q - tau^k u u'/2 over all output times (zero for the exact solution)
fn virial_drift(run: &Run) -> f64 {
    let mut m: f64 = 0.0;
    for (i, &t) in run.tau.iter().enumerate() {
        let y = &run.y[i];
        m = m.max((y[2] - y[4] - 0.5 * t.powf(run.k) * y[0] * y[1] - run.d0).abs());
    }
    m
}
fn deriv(run: &Run, i: usize) -> [f64; 5] {
    let mut d = [0.0; 5];
    rhs(run.tau[i], &run.y[i], &mut d, &[run.psi_i, run.k]);
    d
}
fn hermite(h: f64, s: f64, ya: f64, da: f64, yb: f64, db: f64) -> f64 {
    let (s2, s3) = (s * s, s * s * s);
    (2.0 * s3 - 3.0 * s2 + 1.0) * ya + (s3 - 2.0 * s2 + s) * h * da + (-2.0 * s3 + 3.0 * s2) * yb + (s3 - s2) * h * db
}
/// derivative with respect to s of the Hermite cubic
fn hermite_ds(h: f64, s: f64, ya: f64, da: f64, yb: f64, db: f64) -> f64 {
    let s2 = s * s;
    (6.0 * s2 - 6.0 * s) * ya + (3.0 * s2 - 4.0 * s + 1.0) * h * da + (-6.0 * s2 + 6.0 * s) * yb + (3.0 * s2 - 2.0 * s) * h * db
}
/// zeros z of u in (lo, hi], with P(z), R(z) and Q(z)
fn zeros(run: &Run, lo: f64, hi: f64) -> Vec<(f64, f64, f64, f64)> {
    let mut out = Vec::new();
    for i in 0..run.tau.len() - 1 {
        let (ta, tb) = (run.tau[i], run.tau[i + 1]);
        if tb <= lo || ta > hi {
            continue;
        }
        let (ua, ub) = (run.y[i][0], run.y[i + 1][0]);
        if !(ua > 0.0 && ub <= 0.0 || ua < 0.0 && ub >= 0.0) {
            continue;
        }
        let h = tb - ta;
        let da = deriv(run, i);
        let db = deriv(run, i + 1);
        let mut s = ua / (ua - ub);
        for _ in 0..40 {
            let f = hermite(h, s, ua, da[0], ub, db[0]);
            let fp = hermite_ds(h, s, ua, da[0], ub, db[0]);
            let ds = f / fp;
            s -= ds;
            if ds.abs() < 1e-15 {
                break;
            }
        }
        let z = ta + s * h;
        if z <= lo || z > hi {
            continue;
        }
        let p = hermite(h, s, run.y[i][2], da[2], run.y[i + 1][2], db[2]);
        let r = hermite(h, s, run.y[i][3], da[3], run.y[i + 1][3], db[3]);
        let q = hermite(h, s, run.y[i][4], da[4], run.y[i + 1][4], db[4]);
        out.push((z, p, r, q));
    }
    out
}
struct Win {
    za: f64,
    zb: f64,
    nhalf: usize,
    omega: f64,
    w: f64,
    wq: f64,
    c: f64,
    cn: f64,
    amp_mid: f64,
}
/// averages over the whole half-periods between the first and the last zero of psi in (lo, hi]
fn window(run: &Run, lo: f64, hi: f64) -> Win {
    let z = zeros(run, lo, hi);
    assert!(z.len() >= 3, "too few zeros in the window");
    let (a, b) = (z[0], z[z.len() - 1]);
    let nh = z.len() - 1;
    let dt = b.0 - a.0;
    let (dp, dr) = (b.1 - a.1, b.2 - a.2);
    let omega = PI * nh as f64 / dt;
    // amplitude: max |psi| over the half-period that contains the middle of the window (sampled at the output times)
    let mid = 0.5 * (a.0 + b.0);
    let j = z.iter().position(|q| q.0 > mid).unwrap_or(z.len() - 1).max(1);
    let (l, r) = (z[j - 1].0, z[j].0);
    let mut amp: f64 = 0.0;
    for (i, &t) in run.tau.iter().enumerate() {
        if t > l && t < r {
            amp = amp.max(run.y[i][0].abs());
        }
    }
    let p2 = run.psi_i * run.psi_i;
    Win { za: a.0, zb: b.0, nhalf: nh, omega, w: dp / dr, wq: (b.3 - a.3) / dr, c: p2 * dr / dt, cn: p2 * (dr + dp) / dt / omega, amp_mid: run.psi_i * amp }
}
/// leading anharmonic value of <w>, -E_ax/4 with E_ax = C tau^(-k), averaged over [za, zb]
fn w_anh(k: f64, c: f64, za: f64, zb: f64) -> f64 {
    -(c / 4.0) * (za.powf(1.0 - k) - zb.powf(1.0 - k)) / ((k - 1.0) * (zb - za))
}

// ------------------------------------------------------------------ Bessel function J_(1/4)
/// u_B(tau) = Gamma(5/4) (tau/2)^(-1/4) J_(1/4)(tau) by its power series sum_k (-tau^2/4)^k/(k! prod_(j=1..k)(j + 1/4))
fn ub_series(tau: f64) -> f64 {
    let x = -tau * tau / 4.0;
    let mut term = 1.0;
    let mut sum = 1.0;
    for k in 1..200 {
        term *= x / (k as f64 * (k as f64 + 0.25));
        sum += term;
        if term.abs() < 1e-18 * sum.abs().max(1e-3) && k > 5 {
            break;
        }
    }
    sum
}
/// J_(1/4)(x) for large x by its asymptotic (Hankel) expansion, 16 terms:
/// J = sqrt(2/(pi x)) [P cos chi - Q sin chi], chi = x - 3 pi/8, P = a0 - a2 + a4 - ..., Q = a1 - a3 + ...,
/// a_k = prod_(j=1..k) (4 nu^2 - (2j-1)^2) / (k! (8x)^k), 4 nu^2 = 1/4
fn j14_asym(x: f64) -> f64 {
    let mu = 0.25;
    let chi = x - 0.375 * PI;
    let mut a = 1.0;
    let (mut pp, mut qq) = (0.0, 0.0);
    for k in 0..16 {
        if k > 0 {
            let odd = (2 * k - 1) as f64;
            a *= (mu - odd * odd) / (k as f64 * 8.0 * x);
        }
        match k % 4 {
            0 => pp += a,
            1 => qq += a,
            2 => pp -= a,
            _ => qq -= a,
        }
    }
    (2.0 / (PI * x)).sqrt() * (pp * chi.cos() - qq * chi.sin())
}
fn ub(tau: f64) -> f64 {
    if tau <= 15.0 {
        ub_series(tau)
    } else {
        GAMMA_5_4 * (tau / 2.0).powf(-0.25) * j14_asym(tau)
    }
}

fn main() {
    let tstart = std::time::Instant::now();
    let r = root();
    let ddir = format!("{}/data/misalign", r);
    fs::create_dir_all(&ddir).expect("mkdir data/misalign");
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note("# misalign (pure Rust, CVODE BDF): the axion as dark matter through misalignment".into());
    rep.note("# equation: psi'' + (k/tau) psi' + (1/2) sin 2 psi = 0, tau = m_ax t, k = 3/2 (radiation era, H/m_ax = 1/(2 tau)) or 2 (matter era, H/m_ax = 2/(3 tau)), psi(0) = psi_i, psi'(0) = 0".into());

    // output times: 241 logarithmic points on [2e-3, 1], then a step of 0.02 up to tau = 650
    let mut touts: Vec<f64> = (0..241).map(|i| 2e-3 * 500f64.powf(i as f64 / 240.0)).collect();
    for i in 1..=32450 {
        touts.push(1.0 + 0.02 * i as f64);
    }
    let psis = [1e-4, 0.3, 0.5, 1.0, 1.3, 1.5];
    let runs: Vec<Run> = psis.iter().map(|&p| integrate(p, RAD, &touts)).collect();
    rep.note(format!(
        "# CVODE (rtol {:e}, atol {:e}), radiation era: {} output times per initial angle; internal steps {}",
        RTOL, ATOL, touts.len(),
        runs.iter().map(|q| format!("{} (psi_i = {})", q.nsteps, q.psi_i)).collect::<Vec<_>>().join(", ")
    ));
    let ch1 = GAMMA_5_4 * GAMMA_5_4 * 2f64.sqrt() / PI; // C_harm/psi_i^2

    // ============================================================ MS01 the frozen stage
    {
        let tt = [0.05, 0.1, 0.2, 0.5];
        let mut maxdev01: f64 = 0.0;
        let mut maxdev2: f64 = 0.0;
        let mut moved10: f64 = 0.0;
        let mut text = Vec::new();
        for &p in &[1e-4, 0.5, 1.0, 1.5] {
            let run = integrate(p, RAD, &tt);
            for i in 0..3 {
                let (us, _) = series(p, RAD, tt[i]);
                let d = (run.y[i][0] - us).abs();
                if i < 2 {
                    maxdev01 = maxdev01.max(d);
                } else {
                    maxdev2 = maxdev2.max(d);
                }
            }
            let mv = |i: usize| 1.0 - run.y[i][0];
            let opw = |i: usize| {
                let (e, pr) = e_p(p, &run.y[i]);
                1.0 + pr / e
            };
            moved10 = moved10.max(mv(0).abs());
            text.push(format!(
                "psi_i = {}: 1 - psi/psi_i = {:.3e} (H = 10 m_ax), {:.3e} (H = 5 m_ax), {:.4e} (H = m_ax); 1 + w = {:.3e}, {:.3e}, {:.4e}",
                p, mv(0), mv(1), mv(3), opw(0), opw(1), opw(3)
            ));
        }
        rep.check("MS01", maxdev01 < 1e-8 && maxdev2 < 1e-6 && moved10 < 1e-3,
            format!("frozen stage: CVODE equals the series psi_i - (sin 2psi_i/10) tau^2 + (sin 4psi_i/360) tau^4 to {:.1e} of psi_i at tau = 0.05, 0.1 and to {:.1e} at tau = 0.2; {}",
                maxdev01, maxdev2, text.join("; ")));
    }

    // ============================================================ MS02 the exact solution of the small-angle limit
    let jzero;
    {
        let run = &runs[0];
        let mut dev: f64 = 0.0;
        for (i, &t) in run.tau.iter().enumerate() {
            if t > 40.0 {
                break;
            }
            dev = dev.max((run.y[i][0] - ub(t)).abs());
        }
        let joint = (ub_series(15.0) - GAMMA_5_4 * 7.5f64.powf(-0.25) * j14_asym(15.0)).abs();
        // first zero of J_(1/4): bisection of the series on [2, 3.5]
        let (mut a, mut b) = (2.0, 3.5);
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if ub_series(a) * ub_series(m) <= 0.0 {
                b = m
            } else {
                a = m
            }
        }
        jzero = 0.5 * (a + b);
        // the late-time form used in the explanation: psi/psi_i ~ A tau^(-3/4) cos(tau - 3 pi/8), A = Gamma(5/4) 2^(1/4)
        // sqrt(2/pi), the leading term of the asymptotic expansion; the next term of J_(1/4) has the size
        // (3/32) sqrt(2/pi) tau^(-3/2), so tau^(3/2) |J - leading term| and tau^(7/4) |u - A tau^(-3/4) cos| tend to
        // (3/32) sqrt(2/pi) and Gamma(5/4) 2^(1/4) (3/32) sqrt(2/pi) = A (3/32) at the maxima of |sin(tau - 3 pi/8)|
        let amp = GAMMA_5_4 * 2f64.powf(0.25) * (2.0 / PI).sqrt();
        let hank = 3.0 / 32.0 * (2.0 / PI).sqrt();
        let (mut late, mut lead_j, mut lead_u): (f64, f64, f64) = (0.0, 0.0, 0.0);
        for (i, &t) in run.tau.iter().enumerate() {
            if t < 40.0 {
                continue;
            }
            late = late.max((run.y[i][0] - ub(t)).abs());
            if t >= 50.0 {
                let c = (t - 0.375 * PI).cos();
                lead_j = lead_j.max(t.powf(1.5) * (j14_asym(t) - (2.0 / (PI * t)).sqrt() * c).abs());
                lead_u = lead_u.max(t.powf(1.75) * (run.y[i][0] - amp * t.powf(-0.75) * c).abs());
            }
        }
        let ok_late = late < 1e-7 && (lead_j / hank - 1.0).abs() < 1e-2 && (lead_u / (amp * 3.0 / 32.0) - 1.0).abs() < 1e-2;
        rep.check("MS02", dev < 1e-7 && joint < 1e-9 && ok_late,
            format!("small-angle limit psi_i = 1e-4: max |psi/psi_i - Gamma(5/4) (tau/2)^(-1/4) J_(1/4)(tau)| = {:.2e} for 0 < tau <= 40 and {:.2e} for 40 <= tau <= 650 (series and asymptotic forms of J_(1/4) agree to {:.1e} at tau = 15); first zero of J_(1/4): j = {:.10}; late-time form psi/psi_i = A tau^(-3/4) cos(tau - 3 pi/8) with A = Gamma(5/4) 2^(1/4) sqrt(2/pi) = {:.10}: for 50 <= tau <= 650 the largest tau^(3/2) |J_(1/4) - sqrt(2/(pi tau)) cos(tau - 3 pi/8)| is {:.5e} and the largest tau^(7/4) |psi/psi_i (CVODE) - A tau^(-3/4) cos(tau - 3 pi/8)| is {:.5e}, against the size of the next term of the expansion, (3/32) sqrt(2/pi) = {:.5e} and A (3/32) = {:.5e}",
                dev, late, joint, jzero, amp, lead_j, lead_u, hank, amp * 3.0 / 32.0));
    }

    // ============================================================ MS03 onset of the oscillation
    {
        let tau1: Vec<f64> = runs.iter().map(|run| zeros(run, 0.0, 50.0)[0].0).collect();
        let mono = tau1.windows(2).all(|w| w[1] > w[0]);
        let text: Vec<String> = psis
            .iter()
            .zip(tau1.iter())
            .map(|(p, t1)| format!("psi_i = {}: tau_1 = {:.6}, H/m_ax = {:.5}", p, t1, 1.0 / (2.0 * t1)))
            .collect();
        rep.check("MS03", rel(tau1[0], jzero) < 1e-7 && mono,
            format!("first passage of psi through the minimum: {}; for psi_i = 1e-4 tau_1 equals j = {:.10} (rel. dev. {:.1e}); tau_1 grows with psi_i",
                text.join("; "), jzero, rel(tau1[0], jzero)));
    }

    // ============================================================ MS04, MS05, MS06 windows
    let wins = [(100.0, 150.0), (300.0, 350.0), (550.0, 650.0)];
    let mut wrows = Vec::new();
    let mut c_fin = Vec::new();
    let mut cn_fin = Vec::new();
    let (mut ok4, mut ok5) = (true, true);
    let (mut t4, mut t5) = (Vec::new(), Vec::new());
    let mut t5h = String::new();
    for (ir, run) in runs.iter().enumerate() {
        let ws: Vec<Win> = wins.iter().map(|&(lo, hi)| window(run, lo, hi)).collect();
        let mut wt = Vec::new();
        let drift = virial_drift(run);
        ok4 &= drift < 1e-7;
        for (j, w) in ws.iter().enumerate() {
            let anh = w_anh(RAD, w.c, w.za, w.zb);
            if ir == 0 {
                ok4 &= w.w.abs() < 1e-9;
            } else {
                ok4 &= (w.w - anh).abs() < 0.1 * anh.abs();
            }
            wt.push(format!("{:.4e} (virial {:.4e}, leading anharmonic {:.4e})", w.w, w.wq, anh));
            let p2 = run.psi_i * run.psi_i;
            wrows.push(vec![run.psi_i, RAD, j as f64, w.za, w.zb, w.nhalf as f64, w.omega, w.w, w.wq, anh, w.c, w.cn, w.c / (p2 * ch1), w.cn / (p2 * ch1), w.amp_mid]);
        }
        ok4 &= ws[2].w.abs() < 2e-4;
        let d23 = rel(ws[1].c, ws[2].c);
        let dn23 = rel(ws[1].cn, ws[2].cn);
        ok5 &= d23 < 5e-4 && dn23 < 2e-5;
        if ir == 0 {
            let p2 = run.psi_i * run.psi_i;
            let lim = 1.0 / (ws[2].za * ws[2].za);
            let (e1, e2) = (rel(ws[2].c / p2, ch1), rel(ws[2].cn / p2, ch1));
            ok5 &= e1 < lim && e2 < lim;
            t5h = format!("for psi_i = 1e-4, C/psi_i^2 and C_N/psi_i^2 equal Gamma(5/4)^2 sqrt(2)/pi = {:.10} to {:.1e} and {:.1e} (bound 1/tau^2 = {:.1e})", ch1, e1, e2, lim);
        }
        t4.push(format!("psi_i = {}: {} (amplitude of psi {:.3e} in the last window; virial drift {:.1e})", run.psi_i, wt.join(", "), ws[2].amp_mid, drift));
        t5.push(format!(
            "psi_i = {}: C = {:.8e}, {:.8e}, {:.8e} (last two differ by {:.1e}); C_N = {:.8e}, {:.8e}, {:.8e} (last two differ by {:.1e})",
            run.psi_i, ws[0].c, ws[1].c, ws[2].c, d23, ws[0].cn, ws[1].cn, ws[2].cn, dn23
        ));
        c_fin.push(ws[2].c);
        cn_fin.push(ws[2].cn);
    }
    csv(&format!("{}/windows.csv", ddir),
        "psi_i,k,window,z_a,z_b,half_periods,omega,w_avg,w_virial,w_anharmonic_leading,C,C_N,C_over_Charm,C_N_over_Charm,amplitude_mid", &wrows);
    rep.check("MS04", ok4,
        format!("equation of state averaged over whole cycles (weight a_sf^3) in the windows tau in [100,150], [300,350], [550,650]; the virial identity P - Q - tau^(3/2) u u'/2 = constant holds to the drift shown, so <w> = Int tau^(3/2) g/Int tau^(3/2) E_ax, zero for a quadratic potential and -E_ax/4 to leading order: {}; |<w>| < 2e-4 in the last window",
            t4.join("; ")));
    rep.check("MS05", ok5,
        format!("energy per comoving volume C = <tau^(3/2) E_ax> and number per comoving volume C_N = <tau^(3/2) psi'^2>/omega in the three windows: {}; {}",
            t5.join("; "), t5h));
    let anh: Vec<f64> = psis.iter().zip(cn_fin.iter()).map(|(p, c)| c / (p * p * ch1)).collect();
    let anh_e: Vec<f64> = psis.iter().zip(c_fin.iter()).map(|(p, c)| c / (p * p * ch1)).collect();
    let ok6 = (anh[0] - 1.0).abs() < 1e-5 && anh[1..].iter().all(|&a| a > 1.0) && anh[1..].windows(2).all(|w| w[1] > w[0]);
    rep.check("MS06", ok6,
        format!("anharmonic factor C_N/C_harm (C_harm = psi_i^2 Gamma(5/4)^2 sqrt(2)/pi): {} (energy-based C/C_harm at tau = 550 to 650: {})",
            psis.iter().zip(anh.iter()).map(|(p, a)| format!("{:.5} at psi_i = {}", a, p)).collect::<Vec<_>>().join(", "),
            anh_e.iter().map(|a| format!("{:.5}", a)).collect::<Vec<_>>().join(", ")));

    // half-period averages (figure data)
    let mut hrows = Vec::new();
    for run in &runs {
        let z = zeros(run, 0.0, 650.0);
        let p2 = run.psi_i * run.psi_i;
        for q in z.windows(2) {
            let (a, b) = (q[0], q[1]);
            let (dt, dp, dr) = (b.0 - a.0, b.1 - a.1, b.2 - a.2);
            hrows.push(vec![run.psi_i, 0.5 * (a.0 + b.0), dp / dr, p2 * dr / dt, p2 * (dr + dp) / PI]);
        }
    }
    csv(&format!("{}/halfperiods.csv", ddir), "psi_i,tau_mid,w_avg,C_half,C_N_half", &hrows);
    // the field up to tau = 40 (figure data)
    let mut frows = Vec::new();
    for (i, &t) in touts.iter().enumerate() {
        if t > 40.0 {
            break;
        }
        if t > 1.0 && i % 2 == 1 {
            continue;
        }
        let mut row = vec![t, ub(t)];
        for run in &runs {
            let (e, p) = e_p(run.psi_i, &run.y[i]);
            row.push(run.y[i][0]);
            row.push(e * run.psi_i * run.psi_i);
            row.push(p / e);
        }
        frows.push(row);
    }
    let mut hdr = String::from("tau,u_Bessel");
    for p in &psis {
        hdr.push_str(&format!(",u_{p},E_{p},w_{p}", p = p));
    }
    csv(&format!("{}/field.csv", ddir), &hdr, &frows);

    // ============================================================ MS07 the axion does not change the expansion
    let c_of = |p: f64| cn_fin[psis.iter().position(|&q| q == p).expect("psi_i not computed")];
    let masses_scan: Vec<f64> = (0..=120).map(|i| 10f64.powf(-24.0 + 26.0 * i as f64 / 120.0)).collect();
    {
        let mut maxratio: f64 = 0.0;
        let mut ms: Vec<f64> = masses_scan.iter().cloned().filter(|&m| m >= LYA_MIN_EV).collect();
        ms.push(LYA_MIN_EV);
        for &mev in &ms {
            for &p in &[0.3, 1.0, 1.5] {
                let f = f_required(mev * 1e-9, c_of(p));
                let e0 = 0.5 * p.sin() * p.sin(); // E_ax of the field at rest, (1 - cos 2 psi_i)/4
                maxratio = maxratio.max(f * f * e0 / (3.0 * MPL * MPL));
            }
        }
        let rho_g = PI * PI / 15.0 * t0().powi(4);
        let omega_r = rho_g * (1.0 + 7.0 / 8.0 * (4.0f64 / 11.0).powf(4.0 / 3.0) * NEFF_SM) / (rho_crit_per_h2() * H_LITTLE * H_LITTLE);
        let a_eq = omega_r / OMEGA_M;
        let t_eq = t0() / a_eq;
        let tlya = t_osc(LYA_MIN_EV * 1e-9);
        rep.check("MS07", maxratio < 1e-4 && tlya / t_eq > 100.0,
            format!("when H = m_ax the axion energy is the fraction F^2 E_ax(0)/(3 M_Pl^2) of the total: at most {:.2e} for psi_i = 0.3, 1, 1.5 at the Lyman-alpha bound 2e-20 eV and the {} scanned masses above it, up to 100 eV (F from MS08); matter-radiation equality at a_eq = Omega_r/Omega_m = {:.4e} (Omega_r = {:.4e}), T_eq = {:.4e} eV; at the Lyman-alpha bound T_osc = {:.4e} eV = {:.0} T_eq",
                maxratio, ms.len() - 1, a_eq, omega_r, t_eq * 1e9, tlya * 1e9, tlya / t_eq));
    }

    // ============================================================ MS08 the relic density and the decay constant
    let bench = [LYA_MIN_EV, 1e-5, 1.0, 100.0];
    let mut text8 = Vec::new();
    let mut ok8 = true;
    for &mev in &bench {
        let ma = mev * 1e-9;
        let (f03, f1, f15) = (f_required(ma, c_of(0.3)), f_required(ma, c_of(1.0)), f_required(ma, c_of(1.5)));
        ok8 &= f1 < MPL && f15 < f1 && f1 < f03;
        let (g, gs) = gstar(t_osc(ma));
        text8.push(format!("m_ax = {:e} eV: T_osc = {:.4e} GeV (g_* = {:.3}, g_*s = {:.3}), F = {:.4e} / {:.4e} / {:.4e} GeV for psi_i = 0.3 / 1 / 1.5",
            mev, t_osc(ma), g, gs, f03, f1, f15));
    }
    let (sig0, fcjt, mzr) = {
        let txt = fs::read_to_string(format!("{}/data/condensate/summary.csv", r)).expect("data/condensate/summary.csv");
        let mut lines = txt.lines();
        let hdr: Vec<&str> = lines.next().expect("header").split(',').collect();
        let row: Vec<f64> = lines.next().expect("row").split(',').map(|x| x.trim().parse().expect("number")).collect();
        let g = |name: &str| row[hdr.iter().position(|h| *h == name).expect(name)];
        (g("CJT_Sigma0"), g("CJT_F"), g("CJT_Mzeta"))
    };
    // sigma/m_ax in cm^2/g: sigma (GeV^-2) times (hbar c)^2 (cm^2 GeV^2), divided by m_ax in grams
    let sigma_over_m = |ma: f64, f: f64| ma / (8.0 * PI * f.powi(4)) * HBARC * HBARC / GEV_IN_G;
    let mut prev = f64::INFINITY;
    let mut rrows = Vec::new();
    for &mev in &masses_scan {
        let ma = mev * 1e-9;
        let f1 = f_required(ma, c_of(1.0));
        ok8 &= f1 < prev;
        prev = f1;
        let lam = f1 / fcjt;
        rrows.push(vec![mev, t_osc(ma), f_required(ma, c_of(0.3)), f1, f_required(ma, c_of(1.5)),
            f1 * f1 * 0.5 * 1f64.sin().powi(2) / (3.0 * MPL * MPL), sigma_over_m(ma, f1), ma / (2.0 * sig0 * lam), ma / (2.0 * mzr * lam)]);
    }
    csv(&format!("{}/relic.csv", ddir),
        "m_ax_eV,T_osc_GeV,F_GeV_psi0.3,F_GeV_psi1.0,F_GeV_psi1.5,rho_ax_over_rho_tot_at_onset_psi1,sigma_over_m_cm2_per_g_psi1,m_ax_over_2M_psi1,m_ax_over_2Mzeta_psi1",
        &rrows);
    // the largest decay constant of the allowed masses: the Lyman-alpha bound itself and the scanned masses above it
    let allowed: Vec<f64> = std::iter::once(LYA_MIN_EV).chain(masses_scan.iter().cloned().filter(|&m| m >= LYA_MIN_EV)).collect();
    let (mut fmax_pl, mut at_m, mut at_p) = (0.0f64, 0.0f64, 0.0f64);
    for &mev in &allowed {
        for &p in &[0.3, 1.0, 1.5] {
            let q = f_required(mev * 1e-9, c_of(p)) / MPL;
            if q > fmax_pl {
                fmax_pl = q;
                at_m = mev;
                at_p = p;
            }
        }
    }
    ok8 &= fmax_pl < 1.0;
    rep.check("MS08", ok8,
        format!("Omega_c h^2 = 0.120 (number constant C_N of MS06): {}; F decreases with m_ax and stays below M_Pl = 2.435e18 GeV for psi_i = 1; largest F/M_Pl at the Lyman-alpha bound and the {} scanned masses above it, up to 100 eV, for psi_i = 0.3, 1, 1.5: {:.4e} (at m_ax = {:e} eV, psi_i = {})",
            text8.join("; "), allowed.len() - 1, fmax_pl, at_m, at_p));

    // ============================================================ MS09 agreement with the dark-matter program
    {
        let txt = fs::read_to_string(format!("{}/data/dmde/misalignment_F_required.csv", r)).expect("data/dmde/misalignment_F_required.csv");
        let mut maxd: f64 = 0.0;
        let mut n = 0;
        for line in txt.lines().skip(1) {
            let v: Vec<f64> = line.split(',').map(|x| x.trim().parse().expect("number")).collect();
            let ma = v[0] * 1e-9;
            maxd = maxd
                .max(rel(f_required(ma, c_of(0.3)), v[1]))
                .max(rel(f_required(ma, c_of(1.0)), v[2]))
                .max(rel(f_required(ma, c_of(1.5)), v[3]));
            n += 1;
        }
        rep.check("MS09", maxd < 1e-3 && n == 121,
            format!("the decay constants for psi_i = 0.3, 1, 1.5 at the {} masses of the dark-matter program agree with it to {:.1e} (relative)", n, maxd));
    }

    // ============================================================ MS10 self-interaction
    {
        let mut text = Vec::new();
        let mut maxsm: f64 = 0.0;
        for &mev in &bench {
            let ma = mev * 1e-9;
            let f = f_required(ma, c_of(1.0));
            let lam4 = -4.0 * ma * ma / (f * f);
            let sm = sigma_over_m(ma, f);
            maxsm = maxsm.max(sm);
            text.push(format!("m_ax = {:e} eV: lambda_4 = {:.3e}, sigma/m_ax = {:.3e} cm^2/g", mev, lam4, sm));
        }
        for &mev in masses_scan.iter().filter(|&&m| m >= LYA_MIN_EV) {
            let ma = mev * 1e-9;
            for &p in &[0.3, 1.0, 1.5] {
                maxsm = maxsm.max(sigma_over_m(ma, f_required(ma, c_of(p))));
            }
        }
        let orders = (SIDM_MAX_CM2_G / maxsm).log10(); // orders of magnitude below the bound
        rep.check("MS10", maxsm < 1e-30 * SIDM_MAX_CM2_G && orders > 50.0,
            format!("self-interaction: V = m_ax^2 a^2/2 + lambda_4 a^4/24 + ..., lambda_4 = -4 m_ax^2/F^2; threshold cross-section of a a -> a a, sigma = lambda_4^2/(128 pi m_ax^2), so sigma/m_ax = m_ax/(8 pi F^4); psi_i = 1: {}; largest over psi_i = 0.3, 1, 1.5 and 2e-20 eV <= m_ax <= 100 eV: {:.2e} cm^2/g, {:.2} orders of magnitude below the bound 1 cm^2/g",
                text.join("; "), maxsm, orders));
    }

    // ============================================================ MS11 decay kinematics
    {
        let mut text = Vec::new();
        let mut maxr: f64 = 0.0;
        for &mev in &bench {
            let ma = mev * 1e-9;
            let lam = f_required(ma, c_of(1.0)) / fcjt;
            let (rq, rz) = (ma / (2.0 * sig0 * lam), ma / (2.0 * mzr * lam));
            maxr = maxr.max(rq).max(rz);
            text.push(format!("m_ax = {:e} eV: Lambda_UV = {:.4e} GeV, m_ax/(2M) = {:.3e}, m_ax/(2 M_zeta) = {:.3e}", mev, lam, rq, rz));
        }
        rep.check("MS11", maxr < 1e-15,
            format!("set A (Sigma(0) = {:.6}, F_CJT = {:.6}, M_zeta = {:.6} in units of Lambda_UV), psi_i = 1: {}; the axion cannot decay into two quasi-particles or two zeugons (largest ratio {:.2e}: the axion mass is below the thresholds 2M and 2 M_zeta of these decays by a factor of at least {:.4e})",
                sig0, fcjt, mzr, text.join("; "), maxr, 1.0 / maxr));
    }

    // ============================================================ MS12 the matter era
    {
        let psis_m = [1e-4, 1.0, 1.5];
        let runs_m: Vec<Run> = psis_m.iter().map(|&p| integrate(p, MAT, &touts)).collect();
        let mut ok = true;
        let mut text = Vec::new();
        let mut mrows = Vec::new();
        for (ir, run) in runs_m.iter().enumerate() {
            let ws: Vec<Win> = [(300.0, 350.0), (550.0, 650.0)].iter().map(|&(lo, hi)| window(run, lo, hi)).collect();
            let mut wt = Vec::new();
            let drift = virial_drift(run);
            ok &= drift < 1e-7;
            for (j, w) in ws.iter().enumerate() {
                let anh = w_anh(MAT, w.c, w.za, w.zb);
                if ir == 0 {
                    ok &= w.w.abs() < 1e-9;
                } else {
                    ok &= (w.w - anh).abs() < 0.1 * anh.abs();
                }
                wt.push(format!("{:.4e} (virial {:.4e}, leading anharmonic {:.4e})", w.w, w.wq, anh));
                mrows.push(vec![run.psi_i, MAT, j as f64, w.za, w.zb, w.nhalf as f64, w.omega, w.w, w.wq, anh, w.c, w.cn, w.amp_mid]);
            }
            let dn = rel(ws[0].cn, ws[1].cn);
            ok &= dn < 2e-5 && ws[1].w.abs() < 2e-4;
            if ir == 0 {
                let p2 = run.psi_i * run.psi_i;
                let lim = 1.0 / (ws[1].za * ws[1].za);
                let z1 = zeros(run, 0.0, 10.0)[0].0;
                ok &= rel(ws[1].c / p2, 0.5) < lim && rel(z1, PI) < 1e-7;
                text.push(format!("psi_i = 1e-4: first zero tau_1 = {:.10} (pi, rel. dev. {:.1e}); tau^2 <E_ax>/psi_i^2 = {:.9} (exact solution sin(tau)/tau: 1/2)",
                    z1, rel(z1, PI), ws[1].c / p2));
            }
            text.push(format!("psi_i = {}: C_N = <tau^2 psi'^2>/omega = {:.8e}, {:.8e} (rel. change {:.1e}); <w> = {}; virial drift {:.1e}",
                run.psi_i, ws[0].cn, ws[1].cn, dn, wt.join(", "), drift));
        }
        csv(&format!("{}/matter.csv", ddir), "psi_i,k,window,z_a,z_b,half_periods,omega,w_avg,w_virial,w_anharmonic_leading,C,C_N,amplitude_mid", &mrows);
        rep.check("MS12", ok,
            format!("matter era (H = 2/(3t), a_sf^3 proportional to tau^2), windows tau in [300,350] and [550,650]: {}; the number per comoving volume is conserved also in the matter era",
                text.join("; ")));
    }

    // ============================================================ MS13 the cited cosmological inputs
    // (a) Omega_c = (Omega_c h^2)/h^2, the matter that is not made of atoms, against Omega_m, all matter;
    // (b) after the annihilation of electrons and positrons the plasma holds photons (2 states) and three species of
    //     neutrinos (2 states each, fermions counted 7/8) at the temperature (4/11)^(1/3) T if they decouple
    //     instantly: g_* = 2 + (7/8) 6 (4/11)^(4/3) and g_*s = 2 + (7/8) 6 (4/11) = 43/11; the cited s0 is
    //     (2 pi^2/45) g_*s T0^3 with this g_*s; with N_eff species in the energy density (the definition of N_eff used
    //     for Omega_r in MS07), g_* = 2 + (7/8) 2 N_eff (4/11)^(4/3);
    // (c) the decay constants of MS08 at the Lyman-alpha bound and the scanned masses above it, recomputed with the
    //     g_* of N_eff = 3.044 below the first step (g_*s unchanged), and the largest relative change.
    {
        let omega_c = OMEGA_C_H2 / (H_LITTLE * H_LITTLE);
        let frac = omega_c / OMEGA_M;
        let r411 = 4.0f64 / 11.0;
        let g3 = 2.0 + 7.0 / 8.0 * 6.0 * r411.powf(4.0 / 3.0);
        let gs3 = 2.0 + 7.0 / 8.0 * 6.0 * r411;
        let gneff = 2.0 + 7.0 / 8.0 * 2.0 * NEFF_SM * r411.powf(4.0 / 3.0);
        let s0_calc = 2.0 * PI * PI / 45.0 * gs3 * t0().powi(3) / cm3();
        let (mut dmax, mut at_m, mut fmax_new, mut dmax_hi) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut lower = true;
        for &mev in &allowed {
            for &p in &[0.3, 1.0, 1.5] {
                let f0 = f_required(mev * 1e-9, c_of(p));
                let f1 = f_required_low(mev * 1e-9, c_of(p), gneff);
                lower &= f1 <= f0;
                let d = rel(f1, f0);
                if d > dmax {
                    dmax = d;
                    at_m = mev;
                }
                if mev >= 1e-15 {
                    dmax_hi = dmax_hi.max(d);
                }
                fmax_new = fmax_new.max(f1 / MPL);
            }
        }
        let tl_new = t_osc_low(LYA_MIN_EV * 1e-9, gneff);
        rep.check("MS13",
            frac > 0.8 && (g3 - G_LOW).abs() < 5e-3 && (gs3 - GS_LOW).abs() < 5e-3 && rel(s0_calc, S0_CM3) < 1e-4
                && lower && dmax < 3e-3 && fmax_new < 1.0,
            format!("Omega_c = Omega_c h^2/h^2 = {:.5} = {:.5} Omega_m; after the annihilation of electrons and positrons, for three species of neutrinos that decouple instantly: g_* = 2 + (7/8) 6 (4/11)^(4/3) = {:.5} (cited {}), g_*s = 2 + (7/8) 6 (4/11) = 43/11 = {:.5} (cited {}), (2 pi^2/45)(43/11) T0^3 = {:.2} cm^-3 (cited s0 = {}); with N_eff = 3.044: g_* = 2 + (7/8) 2 N_eff (4/11)^(4/3) = {:.5}; with this g_* below the first step the decay constants at the Lyman-alpha bound and the {} scanned masses above it (psi_i = 0.3, 1, 1.5) are lower ({}) by at most {:.4e} (relative, at m_ax = {:e} eV; at most {:.1e} for m_ax >= 1e-15 eV), T_osc at the bound becomes {:.4e} GeV and the largest F/M_Pl {:.4e}",
                omega_c, frac, g3, G_LOW, gs3, GS_LOW, s0_calc, S0_CM3, gneff, allowed.len() - 1, lower, dmax, at_m, dmax_hi, tl_new, fmax_new));
    }

    let secs = tstart.elapsed().as_secs_f64();
    rep.note(format!("# SUMMARY {} PASS, {} FAIL; runtime {:.1} s", rep.npass, rep.nfail, secs));
    let mut text = rep.lines.join("\n");
    text.push('\n');
    fs::write(format!("{}/reports/misalign_rust.txt", r), text).expect("write report");
}
