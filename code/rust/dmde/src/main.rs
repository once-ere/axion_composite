//! dmde -- Stage 4 of PROJECT axion_composite: can the superfluid of dark spinors, its axion, its zeugon or its
//! fermionic quasi-particles be the dark matter or the dark energy?
//!
//! Every time integration uses CVODE (BDF, dense Newton) of the pure-Rust SUNDIALS 7.8.0 port (crate `odes`);
//! the Runge-Kutta method of order 4 is never used.
//!
//! PARTS (each prints lines "CHECK <id> PASS|FAIL ..." to reports/dmde_rust.txt and writes data/dmde/*.csv)
//!   DE1  vacuum energy budget: zero-point energy of the dark sector at the cutoff plus the computed condensation
//!        energy, compared with the observed density of dark energy (sign and size).
//!   AX   shape of the axion potential: for m_mho << Delta the computed V(theta) equals (m_a^2 F^2/4)(1 - cos 2 psi),
//!        psi = pi/2 - theta = theta_ax.
//!   DM1  axion dark matter by misalignment: CVODE solution of psi'' + 3 H psi' + (m_a^2/2) sin 2 psi = 0 in the
//!        radiation era, the adiabatic invariant, the relic density and the decay constant F that gives
//!        Omega h^2 = 0.120, as a function of the axion mass; validated against the exact (Bessel) solution of the
//!        harmonic limit.
//!   DE2  axion dark energy (thawing quintessence): CVODE solution of the axion in a flat FLRW universe with matter
//!        and radiation, shooting on the initial angle so that the axion is today's dark energy; w(a) and its
//!        CPL parameters (w0, wa), compared with DESI DR2; (revision 4) the lowest w today among the solutions with
//!        m_a >= 4 H0 and the smallest scanned decay constant that admits a solution.
//!   DM2  fermionic quasi-particles as thermal relics (revision 4).  The dark sector has its own temperature T_d and
//!        its own conserved entropy.  xi_h = T_d/T is fixed at an epoch at which the dark sector is above its
//!        condensation temperature (g_d = 2 + (7/8) 8 = 9 effective degrees of freedom) and the Standard Model has all
//!        its particles relativistic (g_s = 106.75).  Below it T_d(T) follows from
//!            g_ds(T_d) T_d^3 / (g_s(T) T^3) = 9 xi_h^3 / 106.75,
//!        with the free-gas entropy of the condensed dark sector (8 fermionic degrees of freedom of mass M, the
//!        zeugon, the amplitude mode, the massless axion).  CVODE solves the Boltzmann equation in x = M/T_d,
//!            dY/dx = -(s <sigma v> / (x H)) (1 + (1/3) dln g_ds/dln T_d) (Y^2 - Y_eq^2),
//!        for each of the four two-state species (two Dirac-type quasi-particles, each with a distinct antiparticle,
//!        each annihilating only with its own antiparticle); the relic density is the sum of the four.  The same
//!        result follows from the equation for the total yield with g = 8 and <sigma v>/4 (checked).  (Revision 8)
//!        <sigma v> = c_ann/M^2 is the threshold (s-wave) value of the tree-level annihilation of a quasi-particle and
//!        its own antiparticle in the effective theory of the condensed phase, from the closed forms written at
//!        c_ann below (the relic check ZR15 compares them with the explicit amplitudes and this program's printed
//!        value); terms of order v^2 are not included.  Outputs: the mass that gives Omega h^2 = 0.120 for several
//!        xi_h, the temperature ratio at freeze-out, Delta N_eff with the correct count, the self-interaction (Born),
//!        the spread between the CJT and HS conventions, and the thermal relic that heavy quasi-particles would have
//!        in the axion scenario.
//!   AMP  width of the amplitude mode, Gamma(sigma -> a a) = m_sigma^3/(32 pi F^2): it is not a particle.
//!   (round 4) DE11: when an axion of the masses that a sub-Planckian cutoff needs for dark energy starts to
//!        oscillate (H = m_a, 3H = m_a, first passage through the minimum); DE12: the specification of the CPL fit and
//!        the dependence of the diagonal chi2 on the range of the fit.
//!   EXT  (revision 4) ranges over the scenarios: the cutoff, m_mho/Lambda_UV and the vacuum-energy overshoot on the
//!        whole computed range of axion masses and temperature ratios; the smallest initial angle that keeps F below
//!        the Planck mass; the largest F/Lambda_UV of a constant pair amplitude and the axion masses that a
//!        sub-Planckian cutoff then needs for dark energy; the zero-point integral and the Standard Model vacuum
//!        energy (second language for Python-only results); the free-particle g_* at the oscillation temperature.
//!
//! CITED INPUTS (each is a cited claim of the ledger):
//!   reduced Planck mass 2.435e18 GeV; H0 = 2.1332e-42 h GeV; rho_crit/h^2 = 1.05375e-5 GeV cm^-3;
//!   s0 = 2891.2 cm^-3; T0 = 2.7255 K (Review of Particle Physics, PDG 2024, Astrophysical constants);
//!   h = 0.674, Omega_m = 0.315, Omega_c h^2 = 0.120 +- 0.001, N_eff = 2.99 +- 0.17 (Planck 2018 VI, A&A 641 A6);
//!   w0 = -0.752 +- 0.057, wa = -0.86 +0.23 -0.20 (DESI DR2 + CMB + DESY5, arXiv:2503.14738);
//!   m_a > 2e-20 eV for ultralight dark matter (Rogers & Peiris, PRL 126 071302, 2021);
//!   fermion dark matter m >= 0.13 keV (Alvey et al., MNRAS 501 1188, 2021);
//!   sigma/m < 1 cm^2/g (Markevitch et al., ApJ 606 819, 2004);
//!   plateau values of the effective numbers of relativistic degrees of freedom of the Standard Model
//!   (3.36/3.91, 10.75, 17.25, 61.75, 75.75, 86.25, 96.25, 106.75; Kolb & Turner, The Early Universe, 1990);
//!   Born transfer cross-section of a Yukawa potential (Feng, Kaplinghat & Yu, PRL 104 151301, 2010);
//!   redshift of last scattering z_* = 1089.9 (Planck 2018 VI, Table 2);
//!   Standard Model N_eff = 3.044 (Bennett et al., JCAP 04 (2021) 073, arXiv:2012.02726);
//!   m_t = 172.60 GeV, m_W = 80.3625 GeV, m_Z = 91.1879 GeV, m_H = 125.13 GeV (Particle Data Group, pdgLive,
//!   2026 release).
//!
//! INPUTS FROM THE PROJECT: data/condensate/summary.csv (the condensation results of Stage 3).
//! OUTPUT: reports/dmde_rust.txt, data/dmde/*.csv
//! NAMES (program -> symbols of the dark-matter document; one sign of the axion phase everywhere):
//!   th           -> theta = pi/2 - theta_ax, the shifted variable on which the quasi-particle masses depend;
//!   psi, psi_i   -> psi = theta_ax = pi/2 - theta, the axion phase measured from the vacuum, and its initial value;
//!   phi (DE2)    -> the axion field a_ax = F psi in units of the reduced Planck mass; phi (DE11) the same field
//!                   near the minimum of its potential, in arbitrary units;
//!   d, m         -> the pair amplitude Delta and the bare mass m_mho, in units of the cutoff Lambda_UV;
//!   ma, m_a      -> the axion mass m_ax;  F, f -> the decay constant F and the ratio F/M_Pl;  mu -> m_ax/H0;
//!   n            -> N = ln a, with a the scale factor;  om, or -> Omega_m, Omega_r;
//!   i2til(x)     -> 16 pi^2 I_2(x), with I_2 the cutoff integral of Section 5 of the document;
//!   loop4(x)     -> 4 Int_{k_E <= 1} d^4k_E/(2 pi)^4 ln(1 + x/k_E^2), the one-loop vacuum energy of a field of four
//!                   components and squared mass x (cutoff units), up to a constant;
//!   v_theta      -> the vacuum energy V(theta) of the quasi-particles at fixed Delta.
//! RUN:    cargo run --release --manifest-path code/rust/Cargo.toml -p dmde
#![allow(non_snake_case)]

use odes::cv;
use std::f64::consts::PI;
use std::fs;

// ------------------------------------------------------------------ cited constants (GeV units unless stated)
const MPL: f64 = 2.435e18; // reduced Planck mass
const H_LITTLE: f64 = 0.674;
const H0_PER_H: f64 = 2.1332e-42; // GeV
const RHOC_PER_H2_CM3: f64 = 1.05375e-5; // GeV cm^-3
const S0_CM3: f64 = 2891.2; // cm^-3
const T0_K: f64 = 2.7255;
const KB: f64 = 8.617333262e-14; // GeV/K
const HBARC: f64 = 1.97326980e-14; // GeV cm
const GEV_IN_G: f64 = 1.78266192e-24; // grams per GeV
const OMEGA_M: f64 = 0.315;
const OMEGA_C_H2: f64 = 0.120;
const NEFF_SM: f64 = 3.044;
const NEFF_OBS: f64 = 2.99;
const NEFF_ERR: f64 = 0.17;
const DESI_W0: f64 = -0.752;
const DESI_W0_ERR: f64 = 0.057;
const DESI_WA: f64 = -0.86;
const DESI_WA_ERR_UP: f64 = 0.23;
const DESI_WA_ERR_DN: f64 = 0.20;
const LYA_MIN_EV: f64 = 2e-20;
const PAULI_MIN_KEV: f64 = 0.13;
const SIDM_MAX_CM2_G: f64 = 1.0;
const GAMMA_5_4: f64 = 0.906_402_477_055_477; // Gamma(5/4)

fn cm3() -> f64 {
    // 1 cm^-3 in GeV^3
    HBARC.powi(3)
}
fn rho_crit_per_h2() -> f64 {
    RHOC_PER_H2_CM3 * cm3()
}
fn s0() -> f64 {
    S0_CM3 * cm3()
}
fn t0() -> f64 {
    T0_K * KB
}
fn h0() -> f64 {
    H0_PER_H * H_LITTLE
}
fn omega_r() -> f64 {
    // photons + neutrinos (relativistic), from T0
    let rho_g = PI * PI / 15.0 * t0().powi(4);
    rho_g * (1.0 + 7.0 / 8.0 * (4.0f64 / 11.0).powf(4.0 / 3.0) * NEFF_SM) / (rho_crit_per_h2() * H_LITTLE * H_LITTLE)
}

/// Effective numbers of relativistic degrees of freedom of the Standard Model at temperature T (GeV): energy g,
/// entropy g_s and the logarithmic derivative d g_s / d ln T.  The cited plateau values (Kolb and Turner) are joined by
/// smooth steps w = (1 + tanh(ln(T/T_i)/0.25))/2 placed, by choice of this program, at T_i = 0.3 MeV (electron-positron
/// annihilation together with neutrino decoupling), 120 MeV, 200 MeV (quark-hadron transition), 600 MeV, 1.5 GeV,
/// 20 GeV and 45 GeV (top quark).
fn gstar_full(t: f64) -> (f64, f64, f64) {
    // (threshold GeV, g after crossing upward)
    let steps = [(3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75)];
    let (mut g, mut gs, mut dgs) = (3.36, 3.91, 0.0);
    let mut prev = (3.36, 3.91);
    for &(tt, gv) in steps.iter() {
        let u = (t / tt).ln() / 0.25;
        let w = 0.5 * (1.0 + u.tanh());
        // dw/d ln T = (1/2)(1/0.25) sech^2 u
        let dw = if u.abs() < 300.0 { 2.0 / (u.cosh() * u.cosh()) } else { 0.0 };
        g += w * (gv - prev.0);
        gs += w * (gv - prev.1);
        dgs += dw * (gv - prev.1);
        prev = (gv, gv);
    }
    (g, gs, dgs)
}
fn gstar(t: f64) -> (f64, f64) {
    let (g, gs, _) = gstar_full(t);
    (g, gs)
}

// ------------------------------------------------------------------ free-gas thermodynamics (revision 4)
/// 10-point Gauss-Legendre nodes and weights on [-1, 1], computed once.
fn gl10() -> &'static (Vec<f64>, Vec<f64>) {
    static GL: std::sync::OnceLock<(Vec<f64>, Vec<f64>)> = std::sync::OnceLock::new();
    GL.get_or_init(|| gauss_legendre(10))
}
/// Contribution of ONE degree of freedom of mass m at temperature T, r = m/T, of an ideal Bose (fermion = false) or
/// Fermi gas without chemical potential, to the effective numbers of degrees of freedom defined by
/// rho = (pi^2/30) g_rho T^4 and s = (2 pi^2/45) g_s T^3:
///     g_rho = (15/pi^4) Int_0^oo y^2 E n(E) dy,   g_s = (45/(4 pi^4)) Int_0^oo (y^2 E + y^4/(3E)) n(E) dy,
///     E = sqrt(y^2 + r^2),  n(E) = 1/(e^E -+ 1)  (s = (rho + p)/T, p = (1/(6 pi^2)) T^4 Int y^4 n/E dy);
/// and d g_s/d ln T = -r d g_s/dr (derivative under the integral, dE/dr = r/E).  A massless boson gives (1, 1, 0) and a
/// massless fermion (7/8, 7/8, 0).  Composite 10-point Gauss-Legendre quadrature on [0, y_max], E - r <= 70 there.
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
            let occ = ex / den; // 1/(e^E + sg)
            let docc = -ex / (den * den); // d occ/dE
            let fs = y * y * e + y.powi(4) / (3.0 * e);
            let dfs = y * y * r / e - y.powi(4) * r / (3.0 * e * e * e); // d fs/dr at fixed y
            ir += w * y * y * e * occ;
            is += w * fs * occ;
            id += w * (dfs * occ + fs * docc * r / e);
        }
    }
    let c = 45.0 / (4.0 * PI.powi(4));
    (15.0 / PI.powi(4) * ir, c * is, -r * c * id)
}
/// Mass ratios of the condensed dark sector, in units of the quasi-particle mass M, the number of amplitude modes, and
/// the annihilation coefficient c_ann (<sigma v> = c_ann/M^2 for a quasi-particle and its own antiparticle).
#[derive(Clone, Copy)]
struct DarkSpec {
    mu_z: f64,
    mu_s: f64,
    n_amp: f64,
    c_ann: f64,
}
/// Effective degrees of freedom of the condensed dark sector at T_d = M/x, as an ideal gas with the masses of the
/// zero-temperature vacuum: 8 fermionic degrees of freedom of the quasi-particles (mass M), 3 of the massive zeugon
/// (mu_z M), n_amp of the amplitude mode (mu_s M) and 1 of the massless axion.  Returns (g_s, g_rho, d g_s/d ln T_d).
fn dark_dof(x: f64, d: &DarkSpec) -> (f64, f64, f64) {
    let q = free_dof(x, true);
    let z = free_dof(d.mu_z * x, false);
    let a = free_dof(d.mu_s * x, false);
    let gs = 8.0 * q.1 + 3.0 * z.1 + d.n_amp * a.1 + 1.0;
    let gr = 8.0 * q.0 + 3.0 * z.0 + d.n_amp * a.0 + 1.0;
    let dg = 8.0 * q.2 + 3.0 * z.2 + d.n_amp * a.2;
    (gs, gr, dg)
}
/// Symmetric (uncondensed) dark sector: two massless Dirac fields (8 fermionic degrees of freedom) and the two
/// helicities of the massless zeugon: g_d = 2 + (7/8) 8 = 9.
const G_DARK_HOT: f64 = 9.0;
/// The Standard Model with all its particles relativistic (cited plateau value).
const G_SM_HOT: f64 = 106.75;
/// The Standard Model at neutrino decoupling (cited plateau value).
const G_SM_NUDEC: f64 = 10.75;
/// The temperature T (GeV) of the Standard Model at which g_s(T) T^3 = k (fixed-point iteration).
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
/// e^x K_2(x), from K_2(x) = Int_0^oo exp(-x cosh t) cosh 2t dt (composite Gauss-Legendre).
fn k2_scaled(x: f64) -> f64 {
    let (gx, gw) = gl10();
    let tmax = (1.0 + 80.0 / x).acosh();
    let npan = 8;
    let h = tmax / npan as f64;
    let mut acc = 0.0;
    for k in 0..npan {
        for i in 0..10 {
            let t = h * (k as f64 + 0.5 * (gx[i] + 1.0));
            acc += 0.5 * h * gw[i] * (-x * (t.cosh() - 1.0)).exp() * (2.0 * t).cosh();
        }
    }
    acc
}
// cited masses (GeV) of the heavy Standard Model particles, for the free-particle g_* at the oscillation temperature
const M_TOP: f64 = 172.60;
const M_W: f64 = 80.3625;
const M_Z: f64 = 91.1879;
const M_H: f64 = 125.13;
const Z_STAR: f64 = 1089.9;
/// Free-particle (g, g_s) of the Standard Model above about 10 GeV: the plateau 106.75 minus the deficit of the top
/// quark (12 fermionic degrees of freedom), the W (6), the Z (3) and the Higgs boson (1) at temperature T.
fn gstar_free_heavy(t: f64) -> (f64, f64) {
    let parts = [(M_TOP, 12.0, true), (M_W, 6.0, false), (M_Z, 3.0, false), (M_H, 1.0, false)];
    let (mut g, mut gs) = (G_SM_HOT, G_SM_HOT);
    for &(m, n, ferm) in parts.iter() {
        let (r0, s0_, _) = free_dof(0.0, ferm);
        let (r1, s1, _) = free_dof(m / t, ferm);
        g -= n * (r0 - r1);
        gs -= n * (s0_ - s1);
    }
    (g, gs)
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
        s.push_str(&r.iter().map(|x| format!("{:.10e}", x)).collect::<Vec<_>>().join(","));
        s.push('\n');
    }
    fs::write(path, s).expect("write csv");
}
fn root() -> String {
    format!("{}/../../..", env!("CARGO_MANIFEST_DIR"))
}

// ------------------------------------------------------------------ Stage-3 inputs
struct Cond {
    cjt_sigma0: f64,
    cjt_vmin: f64,
    cjt_f: f64,
    cjt_mz: f64,
    cjt_ma_over_m: f64,
    hs_delta: f64,
    hs_vmin: f64,
    hs_f: f64,
    hs_mz: f64,
    hs_msig: f64,
    ks_vmin: f64,
}
fn read_set_a() -> Cond {
    let txt = fs::read_to_string(format!("{}/data/condensate/summary.csv", root())).expect("summary.csv");
    let mut lines = txt.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split(',').collect();
    let row: Vec<f64> = lines.next().unwrap().split(',').map(|x| x.trim().parse().unwrap()).collect();
    let g = |name: &str| row[hdr.iter().position(|h| *h == name).expect(name)];
    Cond {
        cjt_sigma0: g("CJT_Sigma0"),
        cjt_vmin: g("CJT_Vmin"),
        cjt_f: g("CJT_F"),
        cjt_mz: g("CJT_Mzeta"),
        cjt_ma_over_m: g("CJT_ma_over_m"),
        hs_delta: g("HS_Delta"),
        hs_vmin: g("HS_Vmin"),
        hs_f: g("HS_F"),
        hs_mz: g("HS_Mzeta"),
        hs_msig: g("HS_msigma"),
        ks_vmin: g("KS_Vmin"),
    }
}

// ------------------------------------------------------------------ closed forms (cutoff = 1), as in Stage 3
fn loop4(m2: f64) -> f64 {
    if m2 == 0.0 {
        return 0.0;
    }
    (m2.ln_1p() + m2 - m2 * m2 * (1.0 / m2).ln_1p()) / (8.0 * PI * PI)
}
fn i2til(m2: f64) -> f64 {
    (1.0 / m2).ln_1p() - 1.0 / (1.0 + m2)
}
fn v_theta(d: f64, m: f64, th: f64) -> f64 {
    let a = d * d + m * m;
    let b = 2.0 * d * m * th.cos();
    -0.5 * (loop4(a + b) + loop4(a - b))
}

// ------------------------------------------------------------------ DM1: misalignment in units tau = m_a t
fn mis_rhs(tau: f64, y: &[f64], yd: &mut [f64], _p: &[f64]) {
    yd[0] = y[1];
    yd[1] = -1.5 / tau * y[1] - 0.5 * (2.0 * y[0]).sin();
}
/// C(psi_i) = lim tau^{3/2} [psi'^2/2 + (1 - cos 2 psi)/4]: the comoving energy of the axion in units m_a^2 F^2
/// (radiation era, H = 1/(2t)); averaged over tau in [tau_end - 100, tau_end].
fn mis_c(psi_i: f64, tau_end: f64) -> Result<f64, String> {
    let tau0 = 1e-3;
    let s = 0.5 * (2.0 * psi_i).sin();
    let y0 = [psi_i - s * tau0 * tau0 / 5.0, -2.0 * s * tau0 / 5.0];
    let nout = 2000;
    let touts: Vec<f64> = (0..nout).map(|i| tau_end - 100.0 + 100.0 * i as f64 / (nout - 1) as f64).collect();
    let (ys, _) = cv::solve(mis_rhs, &[], &y0, tau0, &touts, 1e-11, 1e-14, 2_000_000)?;
    let mut acc = 0.0;
    for (k, y) in ys.iter().enumerate() {
        let e = 0.5 * y[1] * y[1] + 0.25 * (1.0 - (2.0 * y[0]).cos());
        acc += touts[k].powf(1.5) * e;
    }
    Ok(acc / nout as f64)
}
/// Temperature (GeV) at which H = m_a in the radiation era (iterating g*).
fn t_osc(ma_gev: f64) -> f64 {
    let mut t = (ma_gev * MPL).sqrt();
    for _ in 0..60 {
        let (g, _) = gstar(t);
        t = (ma_gev * MPL / (PI * PI * g / 90.0).sqrt()).sqrt();
    }
    t
}
/// Omega h^2 of misalignment axions for decay constant F (GeV), mass m_a (GeV) and comoving constant C.
fn omega_mis(ma: f64, f: f64, c: f64) -> f64 {
    let (g, gs) = gstar(t_osc(ma));
    let a = 2.0 * (PI * PI * g / 90.0).sqrt();
    let n_over_s = f * f * c * ma.powf(-0.5) * MPL.powf(-1.5) * a.powf(1.5) / (2.0 * PI * PI / 45.0 * gs);
    ma * n_over_s * s0() / rho_crit_per_h2()
}

// ------------------------------------------------------------------ DE2: axion quintessence in N = ln a
// units: H0 = 1, reduced Planck mass = 1; p = [mu = m_a/H0, f = F/MPL, Om, Or]
fn q_parts(n: f64, phi: f64, v: f64, p: &[f64]) -> (f64, f64, f64, f64) {
    let (mu, f, om, or) = (p[0], p[1], p[2], p[3]);
    let rr = 3.0 * or * (-4.0 * n).exp();
    let rm = 3.0 * om * (-3.0 * n).exp();
    let vv = mu * mu * f * f / 4.0 * (1.0 - (2.0 * phi / f).cos());
    let h2 = (rr + rm + vv) / (3.0 - 0.5 * v * v);
    (rr, rm, vv, h2)
}
fn q_rhs(n: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let (mu, f) = (p[0], p[1]);
    let (rr, rm, _vv, h2) = q_parts(n, y[0], y[1], p);
    let dlnh = -(rm + 4.0 / 3.0 * rr + h2 * y[1] * y[1]) / (2.0 * h2);
    let dv = mu * mu * f / 2.0 * (2.0 * y[0] / f).sin();
    yd[0] = y[1];
    yd[1] = -(3.0 + dlnh) * y[1] - dv / h2;
}
/// (Round 4, finding A3.) Squared Hubble rate of the flat LambdaCDM universe in units of H0^2 at N = ln a, with
/// Omega_DE = 1 - Omega_m - Omega_r.
fn lcdm_h2(n: f64, om: f64, or: f64) -> f64 {
    or * (-4.0 * n).exp() + om * (-3.0 * n).exp() + (1.0 - om - or)
}
/// (Round 4, finding A3.) An axion of small amplitude in that background, with the potential m_a^2 phi^2/2 (the
/// leading term of the axion potential near its minimum) and no effect of its own on H: in N = ln a,
///     phi'' + (3 + d ln H/dN) phi' + (m_a/H)^2 phi = 0,
/// y = [phi, dphi/dN], p = [m_a/H0, Omega_m, Omega_r].
fn osc_rhs(n: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let (mu, om, or) = (p[0], p[1], p[2]);
    let h2 = lcdm_h2(n, om, or);
    let dlnh = -(4.0 * or * (-4.0 * n).exp() + 3.0 * om * (-3.0 * n).exp()) / (2.0 * h2);
    yd[0] = y[1];
    yd[1] = -(3.0 + dlnh) * y[1] - mu * mu / h2 * y[0];
}
/// Integrate from a = 1e-6 to a = 1 with the field frozen at psi_i (phi = f (psi_i)); returns H^2(a=1) and w(a).
fn q_run(mu: f64, f: f64, psi_i: f64, ns: &[f64]) -> Result<(f64, Vec<f64>, Vec<f64>), String> {
    let p = [mu, f, OMEGA_M, omega_r()];
    let n0 = (1e-6f64).ln();
    let y0 = [f * psi_i, 0.0];
    let (ys, _) = cv::solve(q_rhs, &p, &y0, n0, ns, 1e-10, 1e-13, 2_000_000)?;
    let mut w = Vec::new();
    let mut od = Vec::new();
    for (k, y) in ys.iter().enumerate() {
        let (rr, rm, vv, h2) = q_parts(ns[k], y[0], y[1], &p);
        let kin = 0.5 * h2 * y[1] * y[1];
        w.push((kin - vv) / (kin + vv));
        od.push((kin + vv) / (rr + rm + kin + vv));
    }
    let last = ys.last().unwrap();
    let (_, _, _, h2) = q_parts(0.0, last[0], last[1], &p);
    Ok((h2, w, od))
}

// ------------------------------------------------------------------ DM2: freeze-out (revision 4)
// The yield Y = n/s of ONE two-state species (g = 2) in units of the entropy density s of the Standard Model.
// y = [W = ln Y], independent variable x = M/T_d.
// p = [M (GeV), <sigma v> (GeV^-2), xi_h, mu_z, mu_s, n_amp, g, mode]
//   mode 0: a particle in equilibrium with the Standard Model (T_d = T; the calibration);
//   mode 1: the dark sector, T_d from the separate conservation of the two entropies.
/// Zeugon charges of the quasi-particle field Psi: the coupling is g Psibar gamma^mu (QV - QA gamma^ch) Psi Z_mu.
const QV: f64 = 1.5;
const QA: f64 = 0.5;
/// Threshold (s-wave) value of the tree-level annihilation of a quasi-particle and its own antiparticle at rest, in
/// the effective theory of the condensed phase: <sigma v> = c_ann/M^2 with, for r = M_zeta^2/M^2, g = M_zeta/F and
/// y = M/F (sigma v = p_f |M|^2 S/(32 pi M^3), |M|^2 averaged over the four spin states, S = 1/2 for two zeugons),
///   Psi Psibar -> zeta zeta, two transverse zeugons:   c_tt = g^4 (1 - r)^{3/2} (QV^2 + QA^2)^2/(4 pi (2 - r)^2),
///   Psi Psibar -> zeta zeta, one transverse and one longitudinal zeugon:
///                                                      c_tl = 2 g^4 (1 - r)^{5/2} QV^2 QA^2/(pi r (2 - r)^2),
///   Psi Psibar -> zeta a, transverse zeugon:           c_za = g^2 y^2 QV^2 (4 - r)/(32 pi);
/// two longitudinal zeugons, a longitudinal zeugon with an axion, two axions, and the s-channel amplitude modes give
/// zero at rest.  Returns (c_tt, c_tl, c_za, c_ann = c_tt + c_tl + c_za).
fn c_ann_parts(m: f64, mz: f64, f: f64) -> (f64, f64, f64, f64) {
    let (r, g, y) = ((mz / m).powi(2), mz / f, m / f);
    let tt = g.powi(4) * (1.0 - r).powf(1.5) * (QV * QV + QA * QA).powi(2) / (4.0 * PI * (2.0 - r).powi(2));
    let tl = 2.0 * g.powi(4) * (1.0 - r).powf(2.5) * QV * QV * QA * QA / (PI * r * (2.0 - r).powi(2));
    let za = g * g * y * y * QV * QV * (4.0 - r) / (32.0 * PI);
    (tt, tl, za, tt + tl + za)
}
/// Returns (lam, ln Y_eq, T, T_d, H) at x, where dY/dx = -lam (Y^2 - Y_eq^2).
fn fo_state(x: f64, p: &[f64]) -> (f64, f64, f64, f64, f64) {
    let (m, sv, xi_h, gq) = (p[0], p[1], p[2], p[6]);
    let td = m / x;
    let (t, h, s, gam) = if p[7] == 0.0 {
        let (g, gs, dgs) = gstar_full(td);
        (td, (PI * PI * g / 90.0).sqrt() * td * td / MPL, 2.0 * PI * PI / 45.0 * gs * td.powi(3), dgs / gs)
    } else {
        let d = DarkSpec { mu_z: p[3], mu_s: p[4], n_amp: p[5], c_ann: f64::NAN }; // c_ann is not used by dark_dof
        let (gds, gdr, dgds) = dark_dof(x, &d);
        // s_dark/s_SM is conserved and equal to its value at the hot epoch, 9 xi_h^3/106.75
        let ratio = G_DARK_HOT * xi_h.powi(3) / G_SM_HOT;
        let t = t_of_entropy(gds * td.powi(3) / ratio);
        let (g, gs, _) = gstar_full(t);
        // the expansion rate includes the energy density of the dark sector
        let h = (PI * PI / 90.0 * (g * t.powi(4) + gdr * td.powi(4))).sqrt() / MPL;
        (t, h, 2.0 * PI * PI / 45.0 * gs * t.powi(3), dgds / gds)
    };
    // dx/dt = H x / (1 + gam/3), gam = d ln g_ds / d ln T_d, from d(g_ds T_d^3 a^3)/dt = 0
    let lam = s * sv * (1.0 + gam / 3.0) / (x * h);
    // n_eq = g/(2 pi^2) M^2 T_d K_2(M/T_d) (Maxwell-Boltzmann statistics)
    let ln_neq = (gq / (2.0 * PI * PI)).ln() + 2.0 * m.ln() + td.ln() + k2_scaled(x).ln() - x;
    (lam, ln_neq - s.ln(), t, td, h)
}
fn fo_rhs(x: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let (lam, weq, _, _, _) = fo_state(x, p);
    yd[0] = -lam * (y[0].exp() - (2.0 * weq - y[0]).exp());
}
/// Result of one freeze-out integration.
struct FoOut {
    y_inf: f64,
    x_f: f64,
    xi_f: f64,
    traj: Vec<[f64; 5]>, // x, W, W_eq, T, T_d
}
/// Counters of the freeze-out integrations and of those that needed a looser tolerance (reported).
static LOOSENED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static TOTAL_FO: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
/// The end of the integration: x = 1e5, where the remaining annihilation changes Y by about x_f/1e5.
const X_END: f64 = 1e5;
/// Integrate from x0 (Y = Y_eq there) to X_END; freeze-out x_f is where Y = 2 Y_eq.
fn fo_solve(p: &[f64], x0: f64) -> Result<FoOut, String> {
    let (_, w0, _, _, _) = fo_state(x0, p);
    let n = 400;
    let touts: Vec<f64> = (1..=n).map(|i| x0 * (X_END / x0).powf(i as f64 / n as f64)).collect();
    // In the equilibrium-tracking regime the right side is -2 lam Y_eq (W - W_eq) with lam Y_eq up to about 1e6, so the
    // rounding error of W_eq (about 1e-14) is amplified to the level of the tightest tolerance; if the error test of
    // CVODE fails there, the integration is repeated with a looser tolerance (each attempt is reported by the caller
    // through the returned tolerance).
    let mut res = Err(String::new());
    let mut used = 0.0;
    for &rtol in [1e-10, 1e-9, 1e-8].iter() {
        res = cv::solve(fo_rhs, p, &[w0], x0, &touts, rtol, 1e-2 * rtol, 5_000_000);
        if res.is_ok() {
            used = rtol;
            break;
        }
    }
    let (ys, _) = res?;
    if used > 1e-10 {
        LOOSENED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
    TOTAL_FO.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let mut traj = Vec::new();
    let (mut x_f, mut xi_f) = (f64::NAN, f64::NAN);
    let mut prev: Option<(f64, f64, f64, f64)> = None; // x, W - W_eq - ln 2, T, T_d
    for (k, y) in ys.iter().enumerate() {
        let (_, weq, t, td, _) = fo_state(touts[k], p);
        traj.push([touts[k], y[0], weq, t, td]);
        let dev = y[0] - weq - 2f64.ln();
        if x_f.is_nan() {
            if dev > 0.0 {
                match prev {
                    Some((xp, dp, tp, tdp)) => {
                        let f = dp / (dp - dev);
                        x_f = xp + f * (touts[k] - xp);
                        xi_f = (tdp + f * (td - tdp)) / (tp + f * (t - tp));
                    }
                    None => {
                        x_f = touts[k];
                        xi_f = td / t;
                    }
                }
            }
            prev = Some((touts[k], dev, t, td));
        }
    }
    Ok(FoOut { y_inf: ys.last().unwrap()[0].exp(), x_f, xi_f, traj })
}
/// Relic density of the quasi-particles of mass M (GeV): four two-state species (two Dirac-type quasi-particles,
/// each a particle and a distinct antiparticle of two spin states; each annihilates only with its own antiparticle,
/// with <sigma v> = c_ann/M^2).  With no asymmetry every one of the four obeys the equation of one species
/// with g = 2, so Omega h^2 = 4 M Y_inf s0/rho_crit.
fn omega_qp(m: f64, xi_h: f64, d: &DarkSpec, x0: f64) -> Result<(f64, FoOut), String> {
    let sv = d.c_ann / (m * m);
    let p = [m, sv, xi_h, d.mu_z, d.mu_s, d.n_amp, 2.0, 1.0];
    let fo = fo_solve(&p, x0)?;
    Ok((4.0 * m * fo.y_inf * s0() / rho_crit_per_h2(), fo))
}
/// The same relic from the equation for the total yield Y_tot = 4 Y: g = 8 in Y_eq and <sigma v>/4
/// (a factor 1/2 because particle and antiparticle differ, and 1/2 because the two Dirac species do not annihilate
/// with each other).
fn omega_qp_total(m: f64, xi_h: f64, d: &DarkSpec) -> Result<f64, String> {
    let sv = d.c_ann / (m * m) / 4.0;
    let p = [m, sv, xi_h, d.mu_z, d.mu_s, d.n_amp, 8.0, 1.0];
    let fo = fo_solve(&p, 3.0)?;
    Ok(m * fo.y_inf * s0() / rho_crit_per_h2())
}
/// The mass M (GeV) that gives Omega h^2 = 0.120 (bisection in ln M on [1e2, 1e6] GeV).
fn m_relic(xi_h: f64, d: &DarkSpec) -> f64 {
    let (mut lo, mut hi) = (1e2f64.ln(), 1e6f64.ln());
    for _ in 0..48 {
        let mid = 0.5 * (lo + hi);
        let om = omega_qp(mid.exp(), xi_h, d, 3.0).expect("cvode failed at every tolerance").0;
        if om > OMEGA_C_H2 { hi = mid } else { lo = mid }
    }
    (0.5 * (lo + hi)).exp()
}

fn main() {
    let r = root();
    fs::create_dir_all(format!("{}/data/dmde", r)).expect("mkdir");
    let mut rep = Report { lines: vec!["# dmde (pure Rust, CVODE BDF of the SUNDIALS 7.8.0 port) -- Stage 4: dark matter and dark energy".into()], nfail: 0, npass: 0 };
    let c = read_set_a();
    rep.note(format!("# inputs from Stage 3, set A: CJT Sigma(0) = {:.6e}, F = {:.6e}, M_zeta = {:.6e}, V_min = {:.6e}; HS Delta = {:.6e}, F = {:.6e}, M_zeta = {:.6e}, m_sigma = {:.6e}",
        c.cjt_sigma0, c.cjt_f, c.cjt_mz, c.cjt_vmin, c.hs_delta, c.hs_f, c.hs_mz, c.hs_msig));

    // ============================================================ DE1
    let rhoc = rho_crit_per_h2() * H_LITTLE * H_LITTLE;
    let rho_crit_check = 3.0 * h0() * h0() * MPL * MPL;
    let om_r = omega_r();
    let omega_de = 1.0 - OMEGA_M - om_r;
    let rho_de_ev4 = omega_de * rhoc * 1e36; // GeV^4 -> eV^4
    rep.check("DM00", ((rhoc - rho_crit_check) / rhoc).abs() < 2e-3,
        format!("cited constants consistent: rho_crit = {:.5e} GeV^4 and 3 H0^2 M_Pl^2 = {:.5e} GeV^4; Omega_r = {:.4e}", rhoc, rho_crit_check, om_r));
    rep.check("DE01", (rho_de_ev4 - 2.52e-11).abs() / 2.52e-11 < 0.02,
        format!("observed dark-energy density rho_DE = Omega_DE 3 H0^2 M_Pl^2 = {:.4e} eV^4 = ({:.4} meV)^4 with Omega_DE = 1 - Omega_m - Omega_r = {:.5}", rho_de_ev4, rho_de_ev4.powf(0.25) * 1e3, omega_de));
    // zero-point: each massless degree of freedom +- Lambda^4/(16 pi^2) (three-momentum cutoff)
    let nb = 2.0; // massless zeugon, two helicities (before the breaking)
    let nf = 8.0; // two Dirac dark spinors
    let czp = (nb - nf) / (16.0 * PI * PI);
    let ccond = c.cjt_vmin; // Euclidean four-momentum cutoff (Stage 3)
    let ctot = czp + ccond;
    let lam_cond = (rho_de_ev4 / ccond.abs()).powf(0.25);
    let lam_tot = (rho_de_ev4 / ctot.abs()).powf(0.25);
    rep.note(format!("DE1 zero-point coefficient (n_B - n_F)/(16 pi^2) = ({} - {})/(16 pi^2) = {:.6e}; condensation (CJT, set A) {:.6e}; HS {:.6e}; KS {:.6e}; total {:.6e}",
        nb, nf, czp, ccond, c.hs_vmin, c.ks_vmin, ctot));
    rep.check("DE02", ccond < 0.0 && c.hs_vmin < 0.0 && c.ks_vmin < 0.0 && czp < 0.0 && ctot < 0.0,
        format!("sign: the condensation energy (CJT, HS, KS) and the dark-sector zero-point energy are both negative; total rho_vac = {:.4e} Lambda^4 < 0 (anti-de Sitter), the opposite sign of the observed rho_DE > 0; |condensation|/|zero-point| = {:.4e} (one part in {:.0})",
            ctot, ccond.abs() / czp.abs(), czp.abs() / ccond.abs()));
    rep.check("DE03", lam_cond > 0.0 && lam_tot > 0.0,
        format!("size: |rho_cond| = rho_DE for Lambda = {:.4} meV; |zero-point + condensation| = rho_DE for Lambda = {:.4} meV", lam_cond * 1e3, lam_tot * 1e3));
    // with the Standard Model: bosons 28, fermions 90 (massless counting)
    let csm = (28.0 - 90.0) / (16.0 * PI * PI);
    rep.note(format!("DE1 with the Standard Model counted massless (n_B = 28, n_F = 90): coefficient {:.6e}; total {:.6e}; |rho| = rho_DE at Lambda = {:.4} meV; a cutoff at the reduced Planck mass overshoots by a factor {:.3e}",
        csm, csm + ctot, (rho_de_ev4 / (csm + ctot).abs()).powf(0.25) * 1e3, (csm + ctot).abs() * (MPL * 1e9).powi(4) / rho_de_ev4));
    // revision 4: second language for the Python-only results DD-ZP1 and DD-VACSM
    let (gx, gw) = gauss_legendre(10);
    let zp: f64 = (0..10).map(|i| {
        let k = 0.5 * (gx[i] + 1.0);
        0.5 * gw[i] * k * k * 4.0 * PI / (2.0 * PI).powi(3) * k / 2.0
    }).sum();
    rep.check("DE07", (zp * 16.0 * PI * PI - 1.0).abs() < 1e-12,
        format!("zero-point energy of one massless bosonic degree of freedom with a three-momentum cutoff: Int_|k|<1 d^3k/(2 pi)^3 |k|/2 = {:.12e} = (1/(16 pi^2)) x {:.12}", zp, zp * 16.0 * PI * PI));
    let l_sm = (rho_de_ev4 / (csm + ctot).abs()).powf(0.25) * 1e3;
    let ov_sm = (csm + ctot).abs() * (MPL * 1e9).powi(4) / rho_de_ev4;
    rep.check("DE08", csm + ctot < 0.0 && (l_sm - 2.766).abs() < 2e-3 && (ov_sm / 6.0e119 - 1.0).abs() < 1e-2,
        format!("with the Standard Model counted massless (28 bosonic, 90 fermionic degrees of freedom) the coefficient is {:.6e} Lambda^4 < 0; |rho| = rho_DE at Lambda = {:.4} meV; a cutoff at the reduced Planck mass overshoots rho_DE by {:.3e}", csm + ctot, l_sm, ov_sm));

    // ============================================================ AX: shape of the axion potential
    let d = 0.2;
    let mut maxdev: f64 = 0.0;
    let mut rows = Vec::new();
    for &mr in [1e-3, 1e-2, 1e-1].iter() {
        let m = mr * d;
        let vmin = v_theta(d, m, 0.5 * PI);
        let f2 = d * d * i2til(d * d) / (4.0 * PI * PI);
        let ma2 = 4.0 * m * m * i2til(d * d + m * m) / i2til(d * d);
        let mut dev: f64 = 0.0;
        for k in 0..=200 {
            let psi = -0.5 * PI + PI * k as f64 / 200.0;
            let exact = v_theta(d, m, 0.5 * PI - psi) - vmin; // theta = pi/2 - psi
            let model = ma2 * f2 / 4.0 * (1.0 - (2.0 * psi).cos());
            dev = dev.max((exact - model).abs() / (ma2 * f2 / 2.0));
            if mr == 1e-2 {
                rows.push(vec![psi, exact / (ma2 * f2 / 2.0), model / (ma2 * f2 / 2.0)]);
            }
        }
        rep.note(format!("AX m/Delta = {:.0e}: max |V_exact - (m_a^2 F^2/4)(1 - cos 2 psi)| / (m_a^2 F^2/2) = {:.3e}", mr, dev));
        if mr <= 1e-2 {
            maxdev = maxdev.max(dev);
        }
    }
    csv(&format!("{}/data/dmde/axion_shape.csv", r), "psi,V_exact_over_height,V_model_over_height", &rows);
    rep.check("AX01", maxdev < 1e-3,
        format!("for m_mho/Delta <= 0.01 the computed axion potential equals (m_a^2 F^2/4)(1 - cos 2 psi), psi = pi/2 - theta, to {:.2e} of its height m_a^2 F^2/2", maxdev));

    // ============================================================ DM1: misalignment
    let small = 1e-3;
    let ch = mis_c(small, 600.0).expect("cvode");
    let ch_exact = small * small * GAMMA_5_4 * GAMMA_5_4 * 2f64.sqrt() / PI;
    rep.check("DM01", ((ch - ch_exact) / ch_exact).abs() < 2e-3,
        format!("CVODE misalignment, harmonic limit psi_i = 1e-3: C = {:.6e}, exact Bessel value psi_i^2 Gamma(5/4)^2 sqrt(2)/pi = {:.6e} (rel. dev. {:.2e})", ch, ch_exact, ((ch - ch_exact) / ch_exact).abs()));
    let psis = [0.3, 0.5, 1.0, 1.3, 1.5];
    let mut anh = Vec::new();
    let mut ok_mono = true;
    let mut prev = 0.0;
    for &ps in psis.iter() {
        let cc = mis_c(ps, 600.0).expect("cvode");
        let fa = cc / (ps * ps * GAMMA_5_4 * GAMMA_5_4 * 2f64.sqrt() / PI);
        if fa < prev { ok_mono = false }
        prev = fa;
        anh.push((ps, cc, fa));
        rep.note(format!("DM1 psi_i = {:.2}: C = {:.6e}, anharmonic factor C/C_harmonic = {:.5}", ps, cc, fa));
    }
    // average over psi_i uniform in (-pi/2, pi/2) (post-inflation), Gauss-Legendre in (0, pi/2)
    let (gx, gw) = gauss_legendre(24);
    let mut cavg = 0.0;
    for i in 0..24 {
        let ps = 0.25 * PI * (gx[i] + 1.0);
        cavg += gw[i] * 0.25 * PI * mis_c(ps, 600.0).expect("cvode");
    }
    cavg /= 0.5 * PI;
    rep.note(format!("DM1 post-inflation average over psi_i: <C> = {:.6e} (harmonic value with <psi_i^2> = pi^2/12: {:.6e})", cavg, PI * PI / 12.0 * GAMMA_5_4 * GAMMA_5_4 * 2f64.sqrt() / PI));
    rep.check("DM02", ok_mono && anh[0].2 > 1.0 && anh[4].2 > anh[0].2,
        format!("the anharmonic factor grows with psi_i: {:.4} at 0.3, {:.4} at 1.0, {:.4} at 1.5", anh[0].2, anh[2].2, anh[4].2));
    // required decay constant for Omega h^2 = 0.120 versus m_a
    let c1 = anh[2].1;
    let mut rows = Vec::new();
    let mut ma_min_planck = f64::NAN;
    let mut prevf = f64::INFINITY;
    let mut all_stable = true;
    let mut all_sub_planck = true;
    let mut n_allowed = 0;
    for k in 0..=120 {
        let ma_ev = 10f64.powf(-24.0 + 26.0 * k as f64 / 120.0);
        let ma = ma_ev * 1e-9;
        let freq = |cc: f64| (OMEGA_C_H2 / omega_mis(ma, 1.0, cc)).sqrt();
        let (f03, f1, f15, favg) = (freq(anh[0].1), freq(c1), freq(anh[4].1), freq(cavg));
        if prevf > MPL && f1 <= MPL {
            ma_min_planck = ma_ev;
        }
        prevf = f1;
        let lam_uv = f1 / c.cjt_f;
        let m_mho = ma / c.cjt_ma_over_m;
        let mz = c.cjt_mz * lam_uv;
        if ma >= 2.0 * mz { all_stable = false }
        if ma_ev >= LYA_MIN_EV && f1 >= MPL { all_sub_planck = false }
        if ma_ev >= LYA_MIN_EV { n_allowed += 1 }
        rows.push(vec![ma_ev, f03, f1, f15, favg, lam_uv, m_mho, mz, t_osc(ma)]);
    }
    csv(&format!("{}/data/dmde/misalignment_F_required.csv", r),
        "m_a_eV,F_GeV_psi0.3,F_GeV_psi1.0,F_GeV_psi1.5,F_GeV_postinflation,LambdaUV_GeV_psi1,m_mho_GeV_psi1,M_zeta_GeV_psi1,T_osc_GeV", &rows);
    let ma_ref = 1e-5 * 1e-9;
    let f_ref = (OMEGA_C_H2 / omega_mis(ma_ref, 1.0, c1)).sqrt();
    let f_lya = (OMEGA_C_H2 / omega_mis(LYA_MIN_EV * 1e-9, 1.0, c1)).sqrt();
    let f_lya_hill = (OMEGA_C_H2 / omega_mis(LYA_MIN_EV * 1e-9, 1.0, anh[4].1)).sqrt();
    let f_1ev = (OMEGA_C_H2 / omega_mis(1e-9, 1.0, c1)).sqrt();
    let _ = ma_min_planck;
    rep.check("DM03", f_lya < MPL && f_lya_hill < MPL && f_1ev < f_ref && f_ref < f_lya && all_sub_planck,
        format!("misalignment, psi_i = 1: Omega h^2 = 0.120 needs F = {:.4e} GeV at the Lyman-alpha bound m_a = 2e-20 eV ({:.3e} GeV for psi_i = 1.5), {:.4e} GeV at m_a = 1e-5 eV (T_osc = {:.3e} GeV) and {:.4e} GeV at m_a = 1 eV; F < M_Pl at the bound and at all {} scanned masses between 2e-20 eV and 100 eV", f_lya, f_lya_hill, f_ref, t_osc(ma_ref), f_1ev, n_allowed));
    // revision 4 (E2): the smallest initial angle that keeps F below M_Pl at the Lyman-alpha bound.  For small psi_i
    // the harmonic value C = psi_i^2 Gamma(5/4)^2 sqrt(2)/pi holds, so F is proportional to 1/psi_i.
    let ch1 = GAMMA_5_4 * GAMMA_5_4 * 2f64.sqrt() / PI;
    let f_lya_h1 = (OMEGA_C_H2 / omega_mis(LYA_MIN_EV * 1e-9, 1.0, ch1)).sqrt(); // F at psi_i = 1 with harmonic C
    let psi_min = f_lya_h1 / MPL;
    let c_at_min = mis_c(psi_min, 600.0).expect("cvode");
    let anh_min = c_at_min / (psi_min * psi_min * ch1);
    rep.check("DM09", psi_min > 0.01 && psi_min < 0.02 && (anh_min - 1.0).abs() < 1e-3,
        format!("at the Lyman-alpha bound m_a = 2e-20 eV, F = {:.4e} GeV / psi_i for small initial angles (harmonic limit), so F < M_Pl needs psi_i > {:.4e}; the anharmonic factor there is {:.6} (CVODE)", f_lya_h1, psi_min, anh_min));
    // revision 4 (A1, E4): the cutoff and the ratio m_mho/Lambda_UV over the computed range of axion masses (psi_i = 1)
    let lam_of = |ma_ev: f64| (OMEGA_C_H2 / omega_mis(ma_ev * 1e-9, 1.0, c1)).sqrt() / c.cjt_f;
    let ratio_of = |ma_ev: f64| ma_ev * 1e-9 / c.cjt_ma_over_m / lam_of(ma_ev);
    let (l_lya, l_ref, l_1ev, l_100) = (lam_of(LYA_MIN_EV), lam_of(1e-5), lam_of(1.0), lam_of(100.0));
    rep.check("DM10", l_1ev > 1e13 && l_100 < l_1ev && l_lya > l_ref,
        format!("axion dark matter, psi_i = 1, Lambda_UV = F/F_CJT: Lambda_UV = {:.4e} GeV at 2e-20 eV, {:.4e} GeV at 1e-5 eV, {:.4e} GeV at 1 eV, {:.4e} GeV at 100 eV; m_mho/Lambda_UV = {:.3e} (2e-20 eV), {:.3e} (1e-5 eV), {:.3e} (1 eV), {:.3e} (100 eV), i.e. {:.1}, {:.1}, {:.1} and {:.1} orders of magnitude; at 1e-5 eV m_mho = {:.4e} eV and M_zeta = {:.4e} GeV",
            l_lya, l_ref, l_1ev, l_100, ratio_of(LYA_MIN_EV), ratio_of(1e-5), ratio_of(1.0), ratio_of(100.0),
            -ratio_of(LYA_MIN_EV).log10(), -ratio_of(1e-5).log10(), -ratio_of(1.0).log10(), -ratio_of(100.0).log10(),
            1e-5 / c.cjt_ma_over_m, c.cjt_mz * l_ref));
    // revision 4 (A12): g_* at the oscillation temperature, step model against free particles (t, W, Z, H)
    let tref = t_osc(ma_ref);
    let (g_step, gs_step) = gstar(tref);
    let (g_free, gs_free) = gstar_free_heavy(tref);
    // F^2 is proportional to g_s/g^(3/4) at T_osc (from n/s at H = m_a), so F scales as (g_s/g^(3/4))^(1/2)
    let f_shift = ((gs_free / g_free.powf(0.75)) / (gs_step / g_step.powf(0.75))).sqrt() - 1.0;
    rep.check("DM12", f_shift.abs() < 0.01 && g_free < g_step,
        format!("at T_osc = {:.2} GeV (m_a = 1e-5 eV) the step model gives g = {:.3}, g_s = {:.3}; free particles with the masses of t, W, Z, H give g = {:.3}, g_s = {:.3}; the required F changes by {:.3} per cent", tref, g_step, gs_step, g_free, gs_free, 100.0 * f_shift));
    rep.check("DM04", all_stable,
        format!("on the whole scan (1e-24 eV <= m_a <= 1e2 eV, psi_i = 1, set A ratios) m_a < 2 M_zeta: the axion cannot decay into two zeugons"));
    rep.note(format!("DM1 at m_a = 1e-5 eV, psi_i = 1: Lambda_UV = F/F_CJT = {:.4e} GeV, m_mho = m_a/{:.4} = {:.4e} eV, M_zeta = {:.4e} GeV",
        f_ref / c.cjt_f, c.cjt_ma_over_m, ma_ref / c.cjt_ma_over_m * 1e9, c.cjt_mz * f_ref / c.cjt_f));

    // ============================================================ DE2: axion quintessence
    let nq = 400;
    let ns: Vec<f64> = (1..=nq).map(|i| (1e-6f64).ln() * (1.0 - i as f64 / nq as f64)).collect();
    let mut qrows = Vec::new();
    let mut wrows = Vec::new();
    let fvals = [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0];
    let muvals = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0];
    let mut best_pull = f64::INFINITY;
    let mut best_at = (f64::NAN, f64::NAN); // (F/M_Pl, m_a/H0) of the smallest diagonal chi2
    let mut best_sub_planck_pull = f64::INFINITY;
    let mut nsol = 0;
    let mut min_f_solution = f64::INFINITY;
    // round 4 (D2): the smallest diagonal chi2 (all, F <= M_Pl) and where it lies, for the fit ranges a >= 1/2, 1/3, 1/4
    let fit_ranges = [0.5f64, 1.0 / 3.0, 0.25];
    let mut fit_np = [0usize; 3];
    let mut fit_best = [(f64::INFINITY, f64::NAN, f64::NAN); 3];
    let mut fit_best_sub = [(f64::INFINITY, f64::NAN, f64::NAN); 3];
    let mut fit_at22 = [(f64::NAN, f64::NAN); 3];
    // revision 4: lowest equation of state today among the solutions with m_a/H0 >= 4, and where it occurs
    let mut min_w_heavy = f64::INFINITY;
    let mut min_w_heavy_at = (f64::NAN, f64::NAN);
    for &f in fvals.iter() {
        for &mu in muvals.iter() {
            // shoot psi_i in (0, pi/2) so that H^2(a = 1) = 1
            let g = |ps: f64| q_run(mu, f, ps, &ns).map(|x| x.0 - 1.0).unwrap_or(f64::NAN);
            let (mut lo, mut hi) = (1e-4, 0.5 * PI - 1e-9);
            let (glo, ghi) = (g(lo), g(hi));
            if !(glo < 0.0 && ghi > 0.0) {
                rep.note(format!("DE2 f = F/M_Pl = {}, m_a/H0 = {}: no solution (H^2(today) - 1 = {:.3e} at the top of the potential)", f, mu, ghi));
                qrows.push(vec![f, mu, f64::NAN, f64::NAN, f64::NAN, f64::NAN]);
                continue;
            }
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if g(mid) > 0.0 { hi = mid } else { lo = mid }
            }
            let ps = 0.5 * (lo + hi);
            let (_, w, od) = q_run(mu, f, ps, &ns).expect("cvode");
            // CPL fit w = w0 + wa (1 - a): unweighted least squares on the output points of the integration (equally
            // spaced in ln a, spacing ln(1e6)/400) with a >= amin; the production fit uses amin = 1/3, and (round 4,
            // finding D2) the fits with amin = 1/2 and 1/4 show how the indicator depends on that choice.
            let cpl = |amin: f64| -> (f64, f64, usize) {
                let (mut s1, mut sx, mut sxx, mut sy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
                let mut np = 0;
                for k in 0..nq {
                    let a = ns[k].exp();
                    if a >= amin {
                        let x = 1.0 - a;
                        s1 += 1.0; sx += x; sxx += x * x; sy += w[k]; sxy += x * w[k];
                        np += 1;
                    }
                }
                let wa = (s1 * sxy - sx * sy) / (s1 * sxx - sx * sx);
                ((sy - wa * sx) / s1, wa, np)
            };
            // diagonal chi2; the error of wa is asymmetric: the upper error when the fitted wa lies above the DESI value
            let chi2 = |w0: f64, wa: f64| ((w0 - DESI_W0) / DESI_W0_ERR).powi(2) + ((wa - DESI_WA) / if wa > DESI_WA { DESI_WA_ERR_UP } else { DESI_WA_ERR_DN }).powi(2);
            let (w0, wa, _) = cpl(1.0 / 3.0);
            let pull = chi2(w0, wa);
            for (ir, &amin) in fit_ranges.iter().enumerate() {
                let (u0, ua, npr) = cpl(amin);
                let c2 = chi2(u0, ua);
                fit_np[ir] = npr;
                if c2 < fit_best[ir].0 { fit_best[ir] = (c2, f, mu); }
                if f <= 1.0 && c2 < fit_best_sub[ir].0 { fit_best_sub[ir] = (c2, f, mu); }
                if f == 2.0 && mu == 2.0 { fit_at22[ir] = (u0, ua); }
            }
            if pull < best_pull {
                best_pull = pull;
                best_at = (f, mu);
            }
            if f <= 1.0 { best_sub_planck_pull = best_sub_planck_pull.min(pull) }
            nsol += 1;
            min_f_solution = min_f_solution.min(f);
            if mu >= 4.0 && w[nq - 1] < min_w_heavy {
                min_w_heavy = w[nq - 1];
                min_w_heavy_at = (f, mu);
            }
            rep.note(format!("DE2 f = {}, m_a/H0 = {}: psi_i = {:.6}, Omega_DE(today) = {:.5}, w(today) = {:.4}, CPL fit w0 = {:.4}, wa = {:.4}, chi2 (diagonal, DESI DR2+CMB+DESY5) = {:.2}",
                f, mu, ps, od[nq - 1], w[nq - 1], w0, wa, pull));
            qrows.push(vec![f, mu, ps, w0, wa, pull]);
            if (f == 2.0 && mu == 2.0) || (f == 1.0 && mu == 2.5) || (f == 5.0 && mu == 1.0) {
                for k in 0..nq {
                    wrows.push(vec![f, mu, ns[k].exp(), w[k], od[k]]);
                }
            }
        }
    }
    csv(&format!("{}/data/dmde/quintessence_scan.csv", r), "f_over_MPl,ma_over_H0,psi_i,w0,wa,chi2_diag", &qrows);
    csv(&format!("{}/data/dmde/quintessence_w_of_a.csv", r), "f_over_MPl,ma_over_H0,a,w,Omega_axion", &wrows);
    let fmin_top = (2.0 * 3.0 * omega_de).sqrt(); // mu f >= sqrt(6 Omega_DE) to reach rho_DE at the top
    rep.check("DE04", nsol > 0 && min_f_solution >= 0.5,
        format!("axion quintessence: {} of {} scanned (f, m_a/H0) admit Omega_DE today; a solution needs (m_a/H0)(F/M_Pl) >= sqrt(6 Omega_DE) = {:.4}; best diagonal chi2 against DESI: {:.2} (all), {:.2} (F <= M_Pl); the smallest is at F = {} M_Pl, m_a = {} H0",
            nsol, fvals.len() * muvals.len(), fmin_top, best_pull, best_sub_planck_pull, best_at.0, best_at.1));
    // revision 4: the heavier scanned axions already oscillate today, and the scan has solutions down to its lower edge
    rep.check("DE10", min_w_heavy > -0.23 && min_f_solution == fvals[0],
        format!("every quintessence solution with m_a/H0 >= 4 has w(today) >= {:.4} > -0.23 (lowest at F = {} M_Pl, m_a = {} H0); the smallest scanned F that admits a solution is {} M_Pl, the lower edge of the scan",
            min_w_heavy, min_w_heavy_at.0, min_w_heavy_at.1, min_f_solution));
    // round 4 (D2): the specification of the fit and the dependence of the indicator on its range
    rep.check("DE12", fit_np.iter().all(|&k| k > 10) && (fit_best[1].0 - best_pull).abs() < 1e-12 && fit_best.iter().all(|b| b.0.is_finite()),
        format!("CPL fit w = w0 + wa (1 - a), unweighted least squares on the output points of the integration (equally spaced in ln a) with a >= a_min; diagonal chi2 with the upper error of wa when the fitted wa lies above the DESI value: a_min = 1/2: {} points, smallest chi2 {:.2} at F = {} M_Pl, m_a = {} H0 ({:.2} at F = {} M_Pl, m_a = {} H0 for F <= M_Pl); a_min = 1/3 (production): {} points, {:.2} at F = {} M_Pl, m_a = {} H0 ({:.2} at F = {} M_Pl, m_a = {} H0); a_min = 1/4: {} points, {:.2} at F = {} M_Pl, m_a = {} H0 ({:.2} at F = {} M_Pl, m_a = {} H0); at F = 2 M_Pl, m_a = 2 H0 the fits give (w0, wa) = ({:.4}, {:.4}), ({:.4}, {:.4}), ({:.4}, {:.4})",
            fit_np[0], fit_best[0].0, fit_best[0].1, fit_best[0].2, fit_best_sub[0].0, fit_best_sub[0].1, fit_best_sub[0].2,
            fit_np[1], fit_best[1].0, fit_best[1].1, fit_best[1].2, fit_best_sub[1].0, fit_best_sub[1].1, fit_best_sub[1].2,
            fit_np[2], fit_best[2].0, fit_best[2].1, fit_best[2].2, fit_best_sub[2].0, fit_best_sub[2].1, fit_best_sub[2].2,
            fit_at22[0].0, fit_at22[0].1, fit_at22[1].0, fit_at22[1].1, fit_at22[2].0, fit_at22[2].1));
    let lam_needed = 1.0 / c.cjt_f; // F = M_Pl -> Lambda_UV / M_Pl
    rep.check("DE05", lam_needed > 1.0 && min_f_solution * lam_needed > 1.0,
        format!("with F = F_CJT Lambda_UV (set A, F_CJT = {:.4e}), F >= M_Pl means Lambda_UV >= {:.2} M_Pl, and the smallest scanned F that admits dark energy, {} M_Pl, means Lambda_UV >= {:.2} M_Pl: the cutoff of the dark sector would lie above the Planck mass", c.cjt_f, lam_needed, min_f_solution, min_f_solution * lam_needed));

    // ============================================================ DM2: freeze-out of the quasi-particles (revision 4)
    // annihilation coefficients (revision 8): HS with M = Delta, CJT with M = Sigma(0) as an estimate
    let ann_hs = c_ann_parts(c.hs_delta, c.hs_mz, c.hs_f);
    let ann_cjt = c_ann_parts(c.cjt_sigma0, c.cjt_mz, c.cjt_f);
    let alpha_zeta = (c.hs_mz / c.hs_f).powi(2) / (4.0 * PI);
    rep.note(format!("DM2 annihilation at threshold (tree level, effective theory; <sigma v> = c_ann/M^2): HS r = M_zeta^2/M^2 = {:.6}, g = M_zeta/F = {:.6}, y = M/F = {:.6}: c_tt = {:.6}, c_tl = {:.6}, c_za = {:.6}, c_ann = {:.6} (fraction into zeta zeta {:.6}; {:.4} times pi (2 alpha_zeta)^2 = {:.6}); CJT (M = Sigma(0)) r = {:.6}, g = {:.6}, y = {:.6}: c_ann = {:.6}",
        (c.hs_mz / c.hs_delta).powi(2), c.hs_mz / c.hs_f, c.hs_delta / c.hs_f, ann_hs.0, ann_hs.1, ann_hs.2, ann_hs.3, (ann_hs.0 + ann_hs.1) / ann_hs.3,
        ann_hs.3 / (PI * 4.0 * alpha_zeta * alpha_zeta), PI * 4.0 * alpha_zeta * alpha_zeta,
        (c.cjt_mz / c.cjt_sigma0).powi(2), c.cjt_mz / c.cjt_f, c.cjt_sigma0 / c.cjt_f, ann_cjt.3));
    // mass ratios of the condensed dark sector in units of the quasi-particle mass (HS: M = Delta; CJT: M ~ Sigma(0))
    let hs = DarkSpec { mu_z: c.hs_mz / c.hs_delta, mu_s: c.hs_msig / c.hs_delta, n_amp: 1.0, c_ann: ann_hs.3 };
    let cjt = DarkSpec { mu_z: c.cjt_mz / c.cjt_sigma0, mu_s: 2.0, n_amp: 1.0, c_ann: ann_cjt.3 };
    rep.note(format!("DM2 mass ratios: HS M_zeta/M = {:.5}, m_sigma/M = {:.5}; CJT M_zeta/Sigma(0) = {:.5} (amplitude mode taken at 2 Sigma(0))", hs.mu_z, hs.mu_s, cjt.mu_z));
    // thermodynamic functions: limits and sample values (compared by the Python program)
    let fb0 = free_dof(0.0, false);
    let ff0 = free_dof(0.0, true);
    let dz = dark_dof(1e-6, &hs);
    let dinf = dark_dof(2000.0, &hs);
    rep.check("DM08", (fb0.0 - 1.0).abs() < 1e-10 && (fb0.1 - 1.0).abs() < 1e-10 && (ff0.0 - 0.875).abs() < 1e-10 && (ff0.1 - 0.875).abs() < 1e-10
        && (dz.0 - 12.0).abs() < 1e-4 && (dinf.0 - 1.0).abs() < 1e-12,
        format!("free-gas functions: massless boson (g_rho, g_s) = ({:.12}, {:.12}), massless fermion ({:.12}, {:.12}); condensed dark sector g_ds = {:.6} with every particle relativistic (7 + 3 + 1 + 1 = 12) and {:.6} when only the axion is light",
            fb0.0, fb0.1, ff0.0, ff0.1, dz.0, dinf.0));
    let mut samples = String::new();
    for &x in [1.0, 3.0, 10.0, 30.0].iter() {
        let (gs, gr, dg) = dark_dof(x, &hs);
        let q = free_dof(x, true);
        samples.push_str(&format!(" x = {}: g_ds = {:.10e}, g_drho = {:.10e}, dg_ds/dlnT_d = {:.10e}, fermion g_s(r=x) = {:.10e};", x, gs, gr, dg, q.1));
    }
    rep.note(format!("DM2 dark-sector thermodynamics (HS ratios, one amplitude mode):{}", samples));
    rep.note(format!("DM2 e^x K_2(x): x = 3: {:.12e}; x = 20: {:.12e}; x = 100: {:.12e}", k2_scaled(3.0), k2_scaled(20.0), k2_scaled(100.0)));

    // ---- dark radiation first: it fixes the largest allowed xi_h
    let dneff_coef = |gd: f64| 4.0 / 7.0 * (gd * G_SM_NUDEC / G_SM_HOT).powf(4.0 / 3.0);
    let c9 = dneff_coef(G_DARK_HOT);
    let dmax = NEFF_OBS + 2.0 * NEFF_ERR - NEFF_SM;
    let xi_max = (dmax / c9).powf(0.25);
    // the same from the entropy relation at T = 10 MeV (g_s = 10.75), where only the axion is left in the dark sector
    let t10 = 0.01;
    let (_, gs10, _) = gstar_full(t10);
    let td10 = (G_DARK_HOT / G_SM_HOT * gs10 * t10.powi(3) / 1.0).cbrt(); // xi_h = 1, g_ds = 1
    let dneff_dyn = 4.0 / 7.0 * (td10 / t10).powi(4);
    // the photon temperature at last scattering and the dark temperature then (axion only), per unit xi_h
    let t_gam_rec = t0() * (1.0 + Z_STAR);
    let td_rec = (G_DARK_HOT * G_SM_NUDEC / G_SM_HOT).cbrt() * (4.0f64 / 11.0).cbrt() * t_gam_rec;
    let mut nrows = Vec::new();
    for k in 0..=50 {
        let xi = 0.1 + 0.9 * k as f64 / 50.0;
        nrows.push(vec![xi, c9 * xi.powi(4)]);
    }
    csv(&format!("{}/data/dmde/delta_neff.csv", r), "xi_h,Delta_Neff", &nrows);
    rep.check("DM07", (c9 - 0.5012).abs() < 5e-4 && (dneff_dyn / c9 - 1.0).abs() < 1e-6 && c9 > dmax && xi_max < 1.0,
        format!("dark radiation: with xi_h = T_d/T fixed when the dark sector is uncondensed (g_d = 9) and the Standard Model has g_s = 106.75, all dark entropy ends in the light axion: Delta N_eff = (4/7) (9 x 10.75/106.75)^(4/3) xi_h^4 = {:.4} xi_h^4 (the entropy relation at T = 10 MeV gives {:.4}); for comparison g_d = 12 gives {:.4} and g_d = 18 gives {:.4}; the upper two-standard-deviation limit N_eff <= 2.99 + 0.34 = 3.33 exceeds the Standard Model value 3.044 by {:.3}, so xi_h <= {:.4}; xi_h = 1 gives {:.3} and is excluded; the dark temperature at last scattering (z = 1089.9) is {:.4e} xi_h eV",
            c9, dneff_dyn, dneff_coef(12.0), dneff_coef(18.0), dmax, xi_max, c9, td_rec * 1e9));

    // ---- relic masses
    let xis = [1.0, xi_max, 0.7, 0.5, 0.3];
    let mut frows = Vec::new();
    let mut trows = Vec::new();
    let mut msol: Vec<(f64, f64, f64, f64)> = Vec::new(); // xi_h, M, x_f, xi_f
    let mut scan_fail = 0usize;
    for &xi_h in xis.iter() {
        let m = m_relic(xi_h, &hs);
        let (om, fo) = omega_qp(m, xi_h, &hs, 3.0).expect("cvode");
        msol.push((xi_h, m, fo.x_f, fo.xi_f));
        for k in 0..=40 {
            let mm = 10f64.powf(3.0 + 2.0 * k as f64 / 40.0);
            let o = omega_qp(mm, xi_h, &hs, 3.0).map(|x| x.0).unwrap_or(f64::NAN);
            if o.is_nan() { scan_fail += 1 }
            frows.push(vec![xi_h, mm, o]);
        }
        for t in fo.traj.iter() {
            trows.push(vec![xi_h, t[0], t[1], t[2], t[3], t[4], t[4] / t[3]]);
        }
        let sv_cm3s = hs.c_ann / (m * m) * HBARC * HBARC * 2.99792458e10;
        rep.note(format!("DM2 xi_h = {:.4}: Omega h^2 = {:.5} for M = {:.5e} GeV; freeze-out (Y = 2 Y_eq) at x_f = {:.3}, where T_d/T = {:.4}; <sigma v> = {:.4e} cm^3/s",
            xi_h, om, m, fo.x_f, fo.xi_f, sv_cm3s));
    }
    csv(&format!("{}/data/dmde/freezeout_omega.csv", r), "xi_h,M_GeV,Omega_h2", &frows);
    csv(&format!("{}/data/dmde/freezeout_traj.csv", r), "xi_h,x,lnY,lnYeq,T_GeV,Td_GeV,Td_over_T", &trows);
    let ms: Vec<f64> = msol.iter().map(|s| s.1).collect();
    let mono = ms.windows(2).all(|w| w[1] > w[0]);
    rep.check("DM13", mono && msol.iter().all(|s| s.3 > s.0),
        format!("quasi-particle dark matter (HS ratios): Omega h^2 = 0.120 for M = {:.4e}, {:.4e}, {:.4e}, {:.4e}, {:.4e} GeV at xi_h = 1, {:.4}, 0.7, 0.5, 0.3; at freeze-out the dark sector is hotter than at the hot epoch relative to the Standard Model: T_d/T = {:.3}, {:.3}, {:.3}, {:.3}, {:.3} (x_f = {:.2}, {:.2}, {:.2}, {:.2}, {:.2})",
            ms[0], ms[1], ms[2], ms[3], ms[4], xi_max, msol[0].3, msol[1].3, msol[2].3, msol[3].3, msol[4].3,
            msol[0].2, msol[1].2, msol[2].2, msol[3].2, msol[4].2));
    // multiplicity: the equation for the total yield (g = 8, <sigma v>/4) gives the same relic
    let (bxi, bm) = (0.5, msol[3].1);
    let om_species = omega_qp(bm, bxi, &hs, 3.0).expect("cvode").0;
    let om_total = omega_qp_total(bm, bxi, &hs).expect("cvode");
    let sv_b = hs.c_ann / (bm * bm) * HBARC * HBARC * 2.99792458e10;
    rep.check("DM14", (om_total / om_species - 1.0).abs() < 1e-5,
        format!("multiplicity at xi_h = 0.5, M = {:.5e} GeV: four two-state species with g = 2 and <sigma v> = {:.4e} cm^3/s give Omega h^2 = {:.6}; the total yield with g = 8 and <sigma v>/4 gives {:.6}; <sigma v> is {:.3} times the calibration value 2.2e-26 cm^3/s of one self-conjugate species",
            bm, sv_b, om_species, om_total, sv_b / 2.2e-26));
    // sensitivity to the amplitude modes and the end of the integration
    let m_a0 = m_relic(bxi, &DarkSpec { n_amp: 0.0, ..hs });
    let m_a2 = m_relic(bxi, &DarkSpec { n_amp: 2.0, ..hs });
    rep.note(format!("DM2 xi_h = 0.5: with no amplitude mode M = {:.6e} GeV, with two {:.6e} GeV (one: {:.6e}); relative change {:.2e}", m_a0, m_a2, bm, ((m_a2 - m_a0) / bm).abs()));
    // calibration: one self-conjugate (Majorana) fermion, g = 2, M = 100 GeV, sigma v = 2.2e-26 cm^3/s, in
    // equilibrium with the Standard Model.  Steigman, Dasgupta & Beacom (PRD 86 023506, 2012), Eq. (25), for masses
    // above about 10 GeV: 1e27 <sigma v> Omega h^2 = 2.0 + 0.3 log10(1e27 <sigma v>), i.e. Omega h^2 = 0.1092 here.
    let sv_gev = 2.2e-26 / (HBARC * HBARC * 2.99792458e10);
    let fo_cal = fo_solve(&[100.0, sv_gev, 1.0, 0.0, 0.0, 0.0, 2.0, 0.0], 3.0).expect("cvode");
    let om_w = 100.0 * fo_cal.y_inf * s0() / rho_crit_per_h2();
    let om_sdb = (2.0 + 0.3 * 22.0f64.log10()) / 22.0;
    rep.check("DM05", (om_w / om_sdb - 1.0).abs() < 0.03,
        format!("Boltzmann solver calibration: a Majorana fermion of 100 GeV with sigma v = 2.2e-26 cm^3/s gives Omega h^2 = {:.4}; the fit of Steigman, Dasgupta and Beacom, 1e27 <sigma v> Omega h^2 = 2.0 + 0.3 log10(1e27 <sigma v>), gives {:.4} (deviation {:.2} per cent); x_f = {:.3}", om_w, om_sdb, 100.0 * (om_w / om_sdb - 1.0), fo_cal.x_f));
    // benchmark xi_h = 0.5: self-interaction, phase space, convention spread (C5)
    let m1 = bm;
    let lam_uv = m1 / c.hs_delta;
    let mz = c.hs_mz * lam_uv;
    let v = 1000.0 / 2.99792458e5;
    let rr = m1 * v / mz;
    // Born transfer cross-section of the Yukawa potential of zeugon exchange between the vector charges QV of two
    // quasi-particles, alpha_V = alpha_zeta QV^2 (the spin-dependent axial and Goldstone exchanges are not included)
    let alpha_v = alpha_zeta * QV * QV;
    let sigt = 8.0 * PI * alpha_v * alpha_v / (m1 * m1 * v.powi(4)) * ((1.0 + rr * rr).ln() - rr * rr / (1.0 + rr * rr));
    let som = sigt / m1 * HBARC * HBARC / GEV_IN_G;
    rep.check("DM06", som < SIDM_MAX_CM2_G && m1 * 1e6 > PAULI_MIN_KEV,
        format!("xi_h = 0.5 (benchmark): M = {:.4e} GeV, Lambda_UV = M/Delta_HS = {:.4e} GeV, M_zeta = {:.4e} GeV, F = {:.4e} GeV; Born sigma_T/M at 1000 km/s = {:.3e} cm^2/g < 1 cm^2/g (alpha_V = alpha_zeta QV^2 = {:.6}; Born parameter alpha_V M/M_zeta = {:.3}); far above the Pauli bound 0.13 keV",
            m1, lam_uv, mz, c.cjt_f * lam_uv, som, alpha_v, alpha_v * m1 / mz));
    let m_cjt = m_relic(bxi, &cjt);
    let om_cjt = omega_qp(m_cjt, bxi, &cjt, 3.0).expect("cvode").0;
    let lam_cjt = m_cjt / c.cjt_sigma0;
    // the check tests the root (Omega h^2 = 0.120 with the CJT ratios); the sign of the spread is a result, not a test
    rep.check("DM15", lam_cjt.is_finite() && (om_cjt - OMEGA_C_H2).abs() < 1e-3,
        format!("convention spread at xi_h = 0.5: with the CJT ratios (M = Sigma(0) as an estimate, M_zeta/M = {:.4}) Omega h^2 = {:.5} needs M = {:.4e} GeV, so Lambda_UV = M/Sigma(0) = {:.4e} GeV and M_zeta = {:.4e} GeV, against {:.4e} GeV and {:.4e} GeV with the HS ratios; (Lambda_CJT/Lambda_HS)^4 = {:.3}",
            cjt.mu_z, om_cjt, m_cjt, lam_cjt, c.cjt_mz * lam_cjt, lam_uv, mz, (lam_cjt / lam_uv).powi(4)));
    // the cutoffs of the quasi-particle scenario on the allowed range xi_h in [0.3, xi_max]
    let lam_qp_lo = msol[1].1 / c.hs_delta;
    let lam_qp_hi = msol[4].1 / c.hs_delta;

    // ---- heavy quasi-particles in the axion scenario (E2): m_a = 1e-5 eV, psi_i = 1
    let lam_ax = f_ref / c.cjt_f;
    let m_heavy = c.cjt_sigma0 * lam_ax;
    let (om_heavy3, _) = omega_qp(m_heavy, 1.0, &cjt, 3.0).expect("cvode");
    let (om_heavy3b, _) = omega_qp(m_heavy, 0.1, &cjt, 3.0).expect("cvode");
    let mut hrows = Vec::new();
    for k in 0..=60 {
        let x0 = 3.0 + 97.0 * k as f64 / 60.0;
        let o = omega_qp(m_heavy, 1.0, &cjt, x0).map(|x| x.0).unwrap_or(f64::NAN);
        if o.is_nan() { scan_fail += 1 }
        hrows.push(vec![x0, o]);
    }
    csv(&format!("{}/data/dmde/heavy_qp_omega.csv", r), "x0,Omega_h2", &hrows);
    let (mut lo, mut hi) = (3.0f64, 100.0f64);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        let o = omega_qp(m_heavy, 1.0, &cjt, mid).expect("cvode failed at every tolerance").0;
        if o > OMEGA_C_H2 { lo = mid } else { hi = mid }
    }
    let x0_min = 0.5 * (lo + hi);
    rep.check("DM11", om_heavy3 > 1e10 && om_heavy3b > 1e10 && x0_min > 10.0,
        format!("axion scenario at m_a = 1e-5 eV: quasi-particles of mass M = Sigma(0) Lambda_UV = {:.4e} GeV (estimate), in equilibrium in the dark sector at T_d = M/3, would leave Omega h^2 = {:.3e} (xi_h = 1) and {:.3e} (xi_h = 0.1); a dark sector that starts in equilibrium at T_d = M/x0 leaves Omega h^2 <= 0.120 only for x0 >= {:.3} (xi_h = 1), i.e. T_d <= {:.4e} GeV",
            m_heavy, om_heavy3, om_heavy3b, x0_min, m_heavy / x0_min));

    rep.check("DM16", scan_fail == 0,
        format!("freeze-out integrations: {} in all, {} needed a relative tolerance looser than 1e-10 (1e-9 or 1e-8), {} failed at every tolerance", TOTAL_FO.load(std::sync::atomic::Ordering::Relaxed), LOOSENED.load(std::sync::atomic::Ordering::Relaxed), scan_fail));

    // ============================================================ EXT: ranges over the scenarios (revision 4)
    let cvac = ctot.abs();
    let ov = |lam: f64| cvac * (lam * 1e9).powi(4) / rho_de_ev4;
    let (ov_ax_hi, ov_ax_ref, ov_ax_1, ov_ax_lo) = (ov(l_lya), ov(l_ref), ov(l_1ev), ov(l_100));
    let (ov_qp_lo, ov_qp_b, ov_qp_hi) = (ov(lam_qp_lo), ov(lam_uv), ov(lam_qp_hi));
    rep.check("DE06", ov_qp_lo < ov_ax_lo && ov_ax_hi > 1e115 && ov_qp_lo > 1e62,
        format!("|rho_vac|/rho_DE = {:.4e} Lambda_UV^4/rho_DE at the cutoffs of the dark-matter scenarios: axion (psi_i = 1) {:.3e} at 2e-20 eV (Lambda_UV = {:.4e} GeV), {:.3e} at 1e-5 eV, {:.3e} at 1 eV, {:.3e} at 100 eV; quasi-particles (HS) {:.3e} at xi_h = {:.4} (Lambda_UV = {:.4e} GeV), {:.3e} at xi_h = 0.5, {:.3e} at xi_h = 0.3 (Lambda_UV = {:.4e} GeV); range {:.2e} to {:.2e}",
            cvac, ov_ax_hi, l_lya, ov_ax_ref, ov_ax_1, ov_ax_lo, ov_qp_lo, xi_max, lam_qp_lo, ov_qp_b, ov_qp_hi, lam_qp_hi, ov_qp_lo, ov_ax_hi));
    // E1: the largest F/Lambda_UV of a constant pair amplitude, F = Delta sqrt(I2til(Delta^2))/(2 pi), and the axion
    // masses that dark energy then needs with a sub-Planckian cutoff
    let fpair = |dd: f64| dd * i2til(dd * dd).sqrt() / (2.0 * PI);
    let (mut a, mut b) = (0.01f64, 5.0f64);
    let gr = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..200 {
        let x1 = b - gr * (b - a);
        let x2 = a + gr * (b - a);
        if fpair(x1) > fpair(x2) { b = x2 } else { a = x1 }
    }
    let dstar = 0.5 * (a + b);
    let fmax = fpair(dstar);
    let need = (6.0 * omega_de).sqrt();
    rep.check("DE09", (fmax - 0.0740).abs() < 5e-4 && need / fmax > 27.0,
        format!("for a constant pair amplitude Delta (in units of Lambda_UV) F/Lambda_UV = Delta sqrt(I2til(Delta^2))/(2 pi) is largest, {:.5}, at Delta = {:.4}; with Lambda_UV <= M_Pl the dark-energy condition (m_a/H0)(F/M_Pl) >= {:.4} needs m_a >= {:.2} H0 ({:.2} H0 with the set A value F = {:.5} Lambda_UV)",
            fmax, dstar, need, need / fmax, need / c.cjt_f, c.cjt_f));

    // ============================================================ A3 (round 4): when an axion of these masses oscillates
    // For m_a = 27.39 H0 and 42.15 H0 (the two masses of DE09, used as computed): the redshift at which the Hubble rate
    // of flat LambdaCDM equals m_a and m_a/3 (bisection in ln(1+z)); and, for an axion of small amplitude released at
    // rest at a = 1e-4 (H = 1.1e6 H0), the redshift of its first passage through the minimum of the potential and the
    // number of such passages by today (CVODE, output on 20000 points equally spaced in ln a, the zeros located by
    // linear interpolation between them).
    let zcross = |target: f64| -> f64 {
        let (mut lo, mut hi) = (0.0f64, 20.0f64); // ln(1 + z)
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if lcdm_h2(-mid, OMEGA_M, om_r).sqrt() > target { hi = mid } else { lo = mid }
        }
        (0.5 * (lo + hi)).exp()
    };
    let nosc = 20000;
    let n_start = (1e-4f64).ln();
    let nsg: Vec<f64> = (1..=nosc).map(|i| n_start * (1.0 - i as f64 / nosc as f64)).collect();
    let mut osc = Vec::new();
    for &mu in &[need / fmax, need / c.cjt_f] {
        let (ys, _) = cv::solve(osc_rhs, &[mu, OMEGA_M, om_r], &[1.0, 0.0], n_start, &nsg, 1e-10, 1e-13, 2_000_000).expect("cvode");
        let (mut n_first, mut zeros, mut prev) = (f64::NAN, 0usize, (n_start, 1.0f64));
        for (k, y) in ys.iter().enumerate() {
            if y[0] * prev.1 < 0.0 {
                zeros += 1;
                if n_first.is_nan() {
                    n_first = prev.0 + (nsg[k] - prev.0) * prev.1 / (prev.1 - y[0]);
                }
            }
            prev = (nsg[k], y[0]);
        }
        osc.push((mu, zcross(mu), zcross(mu / 3.0), (-n_first).exp(), zeros));
    }
    let osc_ok = osc.iter().all(|o| o.1 > 10.0 && o.1 < 20.0 && o.3 < o.2 && o.2 < o.1 && o.4 >= 4);
    rep.check("DE11", osc_ok,
        format!("flat LambdaCDM (Omega_m = {}, Omega_r = {:.4e}): for m_a = {:.2} H0, H = m_a at 1 + z = {:.3} and 3H = m_a at 1 + z = {:.3}; an axion of small amplitude released at rest at a = 1e-4 first passes through the minimum at 1 + z = {:.3} and passes it {} times by today; for m_a = {:.2} H0: {:.3}, {:.3}, {:.3}, {} times",
            OMEGA_M, om_r, osc[0].0, osc[0].1, osc[0].2, osc[0].3, osc[0].4, osc[1].0, osc[1].1, osc[1].2, osc[1].3, osc[1].4));

    // ============================================================ AMP: amplitude mode width
    let gam = c.hs_msig.powi(3) / (32.0 * PI * c.hs_f * c.hs_f);
    rep.check("AMP1", gam / c.hs_msig > 0.3,
        format!("amplitude mode (HS, set A): m_sigma = {:.4}, F = {:.4}, Gamma(sigma -> a a) = m_sigma^3/(32 pi F^2) = {:.4}, Gamma/m_sigma = {:.3}: a broad resonance that decays at once, not a dark-matter particle", c.hs_msig, c.hs_f, gam, gam / c.hs_msig));

    rep.note(format!("# SUMMARY {} PASS, {} FAIL", rep.npass, rep.nfail));
    fs::write(format!("{}/reports/dmde_rust.txt", r), rep.lines.join("\n") + "\n").expect("report");
}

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
            if (z - z1).abs() < 1e-15 {
                x[i] = z;
                w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
                break;
            }
            x[i] = z;
            w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
        }
    }
    (x, w)
}
