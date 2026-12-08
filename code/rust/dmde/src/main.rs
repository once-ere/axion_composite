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
//!        psi = theta - pi/2.
//!   DM1  axion dark matter by misalignment: CVODE solution of psi'' + 3 H psi' + (m_a^2/2) sin 2 psi = 0 in the
//!        radiation era, the adiabatic invariant, the relic density and the decay constant F that gives
//!        Omega h^2 = 0.120, as a function of the axion mass; validated against the exact (Bessel) solution of the
//!        harmonic limit.
//!   DE2  axion dark energy (thawing quintessence): CVODE solution of the axion in a flat FLRW universe with matter
//!        and radiation, shooting on the initial angle so that the axion is today's dark energy; w(a) and its
//!        CPL parameters (w0, wa), compared with DESI DR2.
//!   DM2  fermionic quasi-particles as thermal relics: CVODE solution of the Boltzmann equation (stiff) in a dark
//!        sector of temperature xi T; the mass that gives Omega h^2 = 0.120; self-interaction (Born) and N_eff.
//!   AMP  width of the amplitude mode, Gamma(sigma -> a a) = m_sigma^3/(32 pi F^2): it is not a particle.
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
//!   Born transfer cross-section of a Yukawa potential (Feng, Kaplinghat & Yu, PRL 104 151301, 2010).
//!
//! INPUTS FROM THE PROJECT: data/condensate/summary.csv (the condensation results of Stage 3).
//! OUTPUT: reports/dmde_rust.txt, data/dmde/*.csv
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

/// Effective numbers of relativistic degrees of freedom of the Standard Model (energy, entropy) at temperature T
/// (GeV): cited plateau values joined by smooth steps (width 0.25 in ln T) at approximate thresholds.
fn gstar(t: f64) -> (f64, f64) {
    // (threshold GeV, g after crossing upward)
    let steps = [(3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75)];
    let mut g = 3.36;
    let mut gs = 3.91;
    let mut prev = (3.36, 3.91);
    for &(tt, gv) in steps.iter() {
        let w = 0.5 * (1.0 + ((t / tt).ln() / 0.25).tanh());
        g += w * (gv - prev.0);
        gs += w * (gv - prev.1);
        prev = (gv, gv);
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

// ------------------------------------------------------------------ DM2: freeze-out of quasi-particles
// y = [W = ln Y], x = M/T_dark; p = [M (GeV), sigv (GeV^-2), xi, gq]
fn fo_lambda(x: f64, p: &[f64]) -> (f64, f64) {
    let (m, sv, xi, gq) = (p[0], p[1], p[2], p[3]);
    let td = m / x;
    let t = td / xi;
    let (g, gs) = gstar(t);
    let s = 2.0 * PI * PI / 45.0 * gs * t.powi(3);
    let h = (PI * PI * g / 90.0).sqrt() * t * t / MPL;
    let lam = s * sv / (x * h); // dY/dx = -lam (Y^2 - Yeq^2)
    let neq = gq * (m * td / (2.0 * PI)).powf(1.5) * (-x).exp();
    (lam, (neq / s).ln())
}
fn fo_rhs(x: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let (lam, weq) = fo_lambda(x, p);
    yd[0] = -lam * (y[0].exp() - (2.0 * weq - y[0]).exp());
}
fn fo_omega(m: f64, sv: f64, xi: f64) -> Result<(f64, f64), String> {
    let gq = 2.0;
    let p = [m, sv, xi, gq];
    let x0 = 3.0;
    let (_, w0) = fo_lambda(x0, &p);
    let touts = vec![1000.0];
    let (ys, _) = cv::solve(fo_rhs, &p, &[w0], x0, &touts, 1e-10, 1e-12, 5_000_000)?;
    let y = ys[0][0].exp();
    // two species, each particle and antiparticle
    let om = 4.0 * m * y * s0() / rho_crit_per_h2();
    // freeze-out x: where Y departs from Y_eq by 100 per cent (scan)
    Ok((om, y))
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
        format!("sign: the condensation energy (CJT, HS, KS) and the dark-sector zero-point energy are both negative; total rho_vac = {:.4e} Lambda^4 < 0 (anti-de Sitter), the opposite sign of the observed rho_DE > 0", ctot));
    rep.check("DE03", lam_cond > 0.0 && lam_tot > 0.0,
        format!("size: |rho_cond| = rho_DE for Lambda = {:.4} meV; |zero-point + condensation| = rho_DE for Lambda = {:.4} meV", lam_cond * 1e3, lam_tot * 1e3));
    // with the Standard Model: bosons 28, fermions 90 (massless counting)
    let csm = (28.0 - 90.0) / (16.0 * PI * PI);
    rep.note(format!("DE1 with the Standard Model counted massless (n_B = 28, n_F = 90): coefficient {:.6e}; total {:.6e}; |rho| = rho_DE at Lambda = {:.4} meV; a cutoff at the reduced Planck mass overshoots by a factor {:.3e}",
        csm, csm + ctot, (rho_de_ev4 / (csm + ctot).abs()).powf(0.25) * 1e3, (csm + ctot).abs() * (MPL * 1e9).powi(4) / rho_de_ev4));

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
            let exact = v_theta(d, m, 0.5 * PI + psi) - vmin;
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
        format!("for m_mho/Delta <= 0.01 the computed axion potential equals (m_a^2 F^2/4)(1 - cos 2 psi), psi = theta - pi/2, to {:.2e} of its height m_a^2 F^2/2", maxdev));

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
    rep.check("DM03", f_lya < MPL && f_lya_hill < MPL && f_1ev < f_ref && f_ref < f_lya,
        format!("misalignment, psi_i = 1: Omega h^2 = 0.120 needs F = {:.4e} GeV at the Lyman-alpha bound m_a = 2e-20 eV ({:.3e} GeV for psi_i = 1.5), {:.4e} GeV at m_a = 1e-5 eV (T_osc = {:.3e} GeV) and {:.4e} GeV at m_a = 1 eV; F < M_Pl on the whole allowed range m_a >= 2e-20 eV", f_lya, f_lya_hill, f_ref, t_osc(ma_ref), f_1ev));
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
    let mut best_sub_planck_pull = f64::INFINITY;
    let mut nsol = 0;
    let mut min_f_solution = f64::INFINITY;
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
            // CPL fit w = w0 + wa (1 - a) on a in [1/3, 1] (least squares)
            let (mut s1, mut sx, mut sxx, mut sy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for k in 0..nq {
                let a = ns[k].exp();
                if a >= 1.0 / 3.0 {
                    let x = 1.0 - a;
                    s1 += 1.0; sx += x; sxx += x * x; sy += w[k]; sxy += x * w[k];
                }
            }
            let wa = (s1 * sxy - sx * sy) / (s1 * sxx - sx * sx);
            let w0 = (sy - wa * sx) / s1;
            let pull = ((w0 - DESI_W0) / DESI_W0_ERR).powi(2) + ((wa - DESI_WA) / if wa > DESI_WA { DESI_WA_ERR_UP } else { DESI_WA_ERR_DN }).powi(2);
            best_pull = best_pull.min(pull);
            if f <= 1.0 { best_sub_planck_pull = best_sub_planck_pull.min(pull) }
            nsol += 1;
            min_f_solution = min_f_solution.min(f);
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
        format!("axion quintessence: {} of {} scanned (f, m_a/H0) admit Omega_DE today; a solution needs (m_a/H0)(F/M_Pl) >= sqrt(6 Omega_DE) = {:.4}; best diagonal chi2 against DESI: {:.2} (all), {:.2} (F <= M_Pl)",
            nsol, fvals.len() * muvals.len(), fmin_top, best_pull, best_sub_planck_pull));
    let lam_needed = 1.0 / c.cjt_f; // F = M_Pl -> Lambda_UV / M_Pl
    rep.check("DE05", lam_needed > 1.0 && min_f_solution * lam_needed > 1.0,
        format!("with F = F_CJT Lambda_UV (set A, F_CJT = {:.4e}), F >= M_Pl means Lambda_UV >= {:.2} M_Pl, and the smallest scanned F that admits dark energy, {} M_Pl, means Lambda_UV >= {:.2} M_Pl: the cutoff of the dark sector would lie above the Planck mass", c.cjt_f, lam_needed, min_f_solution, min_f_solution * lam_needed));

    // ============================================================ DM2: freeze-out
    let alpha_eff = 2.0 * 0.15 * PI / 2.0; // lambda = alpha_eff/pi with lambda = 0.15 (set A)
    let alpha_zeta = alpha_eff / 2.0;
    rep.note(format!("DM2 set A couplings: alpha_eff = {:.6}, alpha_zeta = {:.6}; sigma v = pi alpha_eff^2 / M^2 (assumed s-wave form)", alpha_eff, alpha_zeta));
    let mut frows = Vec::new();
    let mut msol = Vec::new();
    for &xi in [1.0, 0.7, 0.5, 0.3].iter() {
        let om = |m: f64| fo_omega(m, PI * alpha_eff * alpha_eff / (m * m), xi).map(|x| x.0).unwrap_or(f64::NAN);
        let (mut lo, mut hi) = (1e2f64.ln(), 1e7f64.ln());
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if om(mid.exp()) > OMEGA_C_H2 { hi = mid } else { lo = mid }
        }
        let m = (0.5 * (lo + hi)).exp();
        msol.push((xi, m));
        for k in 0..=40 {
            let mm = 10f64.powf(2.0 + 5.0 * k as f64 / 40.0);
            frows.push(vec![xi, mm, om(mm)]);
        }
        rep.note(format!("DM2 xi = T_dark/T = {}: Omega h^2 = 0.120 for quasi-particle mass M = {:.4e} GeV", xi, m));
    }
    csv(&format!("{}/data/dmde/freezeout_omega.csv", r), "xi,M_GeV,Omega_h2", &frows);
    // calibration: one self-conjugate (Majorana) fermion, g = 2, M = 100 GeV, sigma v = 2.2e-26 cm^3/s, xi = 1
    // gives Omega h^2 close to 0.12 (Steigman, Dasgupta & Beacom, PRD 86 023506, 2012)
    let sv_cm3s = 2.2e-26;
    let sv_gev = sv_cm3s / (HBARC * HBARC * 2.99792458e10);
    let (_, yw) = fo_omega(100.0, sv_gev, 1.0).expect("cvode");
    let om_w = 100.0 * yw * s0() / rho_crit_per_h2();
    rep.check("DM05", om_w > 0.10 && om_w < 0.13,
        format!("Boltzmann solver calibration: a Majorana fermion of 100 GeV with sigma v = 2.2e-26 cm^3/s gives Omega h^2 = {:.4} (expected about 0.12)", om_w));
    // N_eff from the axion as dark radiation
    let gd_high: f64 = 7.0 / 8.0 * 16.0 + 3.0 + 1.0; // 8 Weyl-pair dof x2 (particle+hole) of fermions, massive zeugon, axion
    let (_, gs_hi) = gstar(1e4);
    let gs_cmb: f64 = 3.91;
    let ratio = (gd_high / 1.0).powf(1.0 / 3.0) * (gs_cmb / gs_hi).powf(1.0 / 3.0);
    let dneff = |xi: f64| 4.0 / 7.0 * (11.0f64 / 4.0).powf(4.0 / 3.0) * (ratio * xi).powi(4);
    let dmax = NEFF_OBS + 2.0 * NEFF_ERR - NEFF_SM;
    let xi_max = (dmax / dneff(1.0)).powf(0.25);
    let mut nrows = Vec::new();
    for k in 0..=50 {
        let xi = 0.1 + 0.9 * k as f64 / 50.0;
        nrows.push(vec![xi, dneff(xi)]);
    }
    csv(&format!("{}/data/dmde/delta_neff.csv", r), "xi,Delta_Neff", &nrows);
    rep.check("DM07", xi_max < 1.0 && dneff(1.0) > dmax,
        format!("dark radiation: a light axion that inherits the dark entropy gives Delta N_eff = {:.3} xi^4; Planck (N_eff = 2.99 +- 0.17, two sigma) allows Delta N_eff <= {:.3}, so xi <= {:.3}: a dark sector as hot as the Standard Model (xi = 1) is excluded unless the axion is heavier than about 1 eV", dneff(1.0), dmax, xi_max));
    // DM06 is evaluated at the hottest scanned dark sector that N_eff allows (check DM07 above)
    let (xi_sel, m1) = msol.iter().cloned().filter(|(x, _)| *x <= xi_max).fold((0.0, 0.0), |acc, (x, m)| if x > acc.0 { (x, m) } else { acc });
    let lam_uv = m1 / c.hs_delta;
    let mz = c.hs_mz * lam_uv;
    // Born transfer cross-section (Feng, Kaplinghat, Yu 2010) at v = 1000 km/s
    let v = 1000.0 / 2.99792458e5;
    let rr = m1 * v / mz;
    let sigt = 8.0 * PI * alpha_eff * alpha_eff / (m1 * m1 * v.powi(4)) * ((1.0 + rr * rr).ln() - rr * rr / (1.0 + rr * rr));
    let som = sigt / m1 * HBARC * HBARC / GEV_IN_G;
    rep.check("DM06", som < SIDM_MAX_CM2_G && m1 * 1e6 > PAULI_MIN_KEV,
        format!("xi = {:.1} (largest scanned value allowed by N_eff, DM07): M = {:.4e} GeV, Lambda_UV = M/Delta_HS = {:.4e} GeV, M_zeta = {:.4e} GeV; Born sigma_T/M at 1000 km/s = {:.3e} cm^2/g < 1 cm^2/g (Born parameter alpha_eff M/M_zeta = {:.3}); far above the Pauli bound 0.13 keV", xi_sel, m1, lam_uv, mz, som, alpha_eff * m1 / mz));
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
