//! coupling -- Stage 5B of PROJECT axion_composite (task item [7], parts v and vi): the dark spinor coupled to gravity,
//! worked out in the spatially flat Friedmann-Lemaitre-Robertson-Walker (FLRW) universe and in a static star.
//!
//! The algebraic identities of the coupling (covariant derivative, covariance, current, square of the Dirac operator,
//! Einstein-Cartan torsion and the four-fermion term it leaves, Fierz form, Hartree-Fock mean value, energy-momentum
//! tensor, the Dirac operator and the Einstein tensor in FLRW) are checked in code/python/coupling_check.py and
//! code/wolfram/coupling_check.wl (checks GC01 to GC12).  This program solves the equations that follow from them.
//! Every time integration uses IDA or CVODE (BDF) of the pure-Rust SUNDIALS port (crate `odes`); the Runge-Kutta method of
//! order 4 is never used.
//!
//! PARTS (lines "CHECK <id>-rs PASS|FAIL ..." in reports/coupling_rust.txt; data in data/coupling/*.csv)
//!   GC13  the FLRW background with the Standard Model and the dark sector, each with its own temperature and its own
//!         conserved entropy, as a differential-algebraic system (IDA) in N = ln a:
//!             y = [ln(T/M), ln(T_d/M), ln(H/H_M), ln(t H_M)],  H_M = M^2/Mbar,
//!             r0 = (3 + gamma_SM) y0' + 3,   r1 = (3 + gamma_d) y1' + 3     (entropy of each sector conserved),
//!             r2 = y2 - (1/2) ln(rho/(3 M^4))                               (Friedmann's equation, algebraic),
//!             r3 = y3' - exp(-y3 - y2)                                       (dt/dN = 1/H),
//!         gamma = d ln g_s/d ln T of each sector (the Standard Model as ideal gases of the top, W, Z and Higgs below
//!         the plateau 106.75, which satisfy rho + p = T s exactly); rho = (pi^2/30)(g T^4 + g_d T_d^4).  Mbar is the reduced Planck
//!         mass.  Checks: d ln H/dN = -(3/2)(rho + p)/rho (the second Friedmann equation, which the DAE does not
//!         impose); the comoving entropies; T(T_d) against the algebraic entropy relation of Stage 4; T_d/T at the
//!         freeze-out of Stage 4.
//!   GC14  the torsion of Einstein-Cartan theory in this background: the four-fermion term (3/(16 Mbar^2)) J5.J5 has,
//!         in a spin-unpolarized gas with no net charge, the Hartree-Fock energy density u = -(3/(8 Mbar^2)) n_s^2 for
//!         two Dirac fields of equal scalar density n_s each; with n_s = 4 nu_s T_d^3 (nu_s per degree of freedom),
//!         u/M^4 = -6 eps nu_s^2 (T_d/M)^6, eps = (M/Mbar)^2.  Checks: nu_s -> r/24 for r = M/T_d -> 0; the largest
//!         |u|/rho along the solution and the bound by the high-temperature form M^2 T_d^4/(96 Mbar^2).
//!   GC15  gravitational production of the massive dark spinor in the radiation era (CVODE BDF): Bogoliubov form and
//!         mode equations in tau = eta sqrt(a1 M), kap = k/sqrt(a1 M); unitarity; limits 1/2 (kap -> 0) and 1/(16 kap^4)
//!         (kap -> oo); C1 = Int kap^2 |beta|^2 dkap from the late-time (adiabatically corrected) values; the relic
//!         Omega h^2 of gravitational production alone and the mass M for which it is 0.120.
//!   GC16  a static star of the dark spinor (TOV, CVODE BDF), free degenerate gas of one species with g = 2, in units
//!         M_Pl^3/M^2 and M_Pl/M^2 (G = 1): Lane-Emden limit, surface redshift, the largest mass.
//!   GC17  the torsion term in the star (Hartree-Fock): d ln M_max/d eps and its size at the benchmark.
//! RUN: cargo run --release --manifest-path code/rust/Cargo.toml -p coupling
#![allow(non_snake_case)]
use odes::ida;
use std::f64::consts::PI;
use std::fs;

const MPL: f64 = 2.435e18; // reduced Planck mass, GeV
const MPL_FULL: f64 = 1.22089e19; // Planck mass, GeV
const S0_CM3: f64 = 2891.2; // entropy density today, cm^-3
const RHOC_PER_H2_CM3: f64 = 1.05375e-5; // critical density over h^2, GeV cm^-3
const HBARC: f64 = 1.97326980e-14; // GeV cm
const GEV_IN_G: f64 = 1.78266192e-24; // grams per GeV
const G_DARK_HOT: f64 = 9.0;
const G_SM_HOT: f64 = 106.75;

// ------------------------------------------------------------------ thermodynamics (copied from the dmde program)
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
    static GL: std::sync::OnceLock<(Vec<f64>, Vec<f64>)> = std::sync::OnceLock::new();
    GL.get_or_init(|| gauss_legendre(10))
}
/// One degree of freedom of mass m at temperature T, r = m/T (as in the dmde program): (g_rho, g_s, d g_s/d ln T).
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
/// Scalar density of ONE fermionic degree of freedom of mass m at temperature T, r = m/T, in units of T^3:
/// (1/(2 pi^2)) Int y^2 (r/E) n(E) dy, n = 1/(e^E + 1).  It is at most r/24, its value for r -> 0.
fn fermion_scalar_density(r: f64) -> f64 {
    let (gx, gw) = gl10();
    let ymax = (140.0 * r + 4900.0).sqrt();
    let npan = 40;
    let h = ymax / npan as f64;
    let mut ns = 0.0;
    for k in 0..npan {
        for i in 0..10 {
            let y = h * (k as f64 + 0.5 * (gx[i] + 1.0));
            let w = 0.5 * h * gw[i];
            let e = (y * y + r * r).sqrt();
            ns += w * y * y * (r / e) / (e.exp() + 1.0);
        }
    }
    ns / (2.0 * PI * PI)
}
#[derive(Clone, Copy)]
struct DarkSpec {
    mu_z: f64,
    mu_s: f64,
    n_amp: f64,
}
/// The condensed dark sector at T_d = M/x (as in the dmde program): (g_s, g_rho, d g_s/d ln T_d).
fn dark_dof(x: f64, d: &DarkSpec) -> (f64, f64, f64) {
    let q = free_dof(x, true);
    let z = free_dof(d.mu_z * x, false);
    let a = free_dof(d.mu_s * x, false);
    (8.0 * q.1 + 3.0 * z.1 + d.n_amp * a.1 + 1.0, 8.0 * q.0 + 3.0 * z.0 + d.n_amp * a.0 + 1.0, 8.0 * q.2 + 3.0 * z.2 + d.n_amp * a.2)
}
// cited masses (GeV) of the heavy Standard Model particles (as in the dmde program)
const M_TOP: f64 = 172.60;
const M_W: f64 = 80.3625;
const M_Z: f64 = 91.1879;
const M_H: f64 = 125.13;
/// Thermodynamically consistent Standard Model above about 10 GeV: the plateau 106.75 minus the deficits of the top
/// quark (12 fermionic degrees of freedom), the W (6), the Z (3) and the Higgs boson (1), each an ideal gas of its
/// mass at temperature T.  Returns (g, g_s, d g_s/d ln T).  Unlike the smoothed plateau steps of the dmde program, this satisfies
/// rho + p = T s exactly; the lighter particles (bottom quark and below) are taken as massless.
fn sm_dof(t: f64) -> (f64, f64, f64) {
    let parts = [(M_TOP, 12.0, true), (M_W, 6.0, false), (M_Z, 3.0, false), (M_H, 1.0, false)];
    let (mut g, mut gs, mut dgs) = (G_SM_HOT, G_SM_HOT, 0.0);
    for &(mm, nn, ferm) in parts.iter() {
        let (r0, s0, _) = free_dof(0.0, ferm);
        let (r1, s1, d1) = free_dof(mm / t, ferm);
        g -= nn * (r0 - r1);
        gs -= nn * (s0 - s1);
        dgs += nn * d1;
    }
    (g, gs, dgs)
}
/// The temperature T (GeV) of the Standard Model at which g_s(T) T^3 = k.
fn t_of_entropy(k: f64) -> f64 {
    let mut t = (k / G_SM_HOT).cbrt();
    for _ in 0..400 {
        let (_, gs, _) = sm_dof(t);
        let tn = (k / gs).cbrt();
        if ((tn - t) / t).abs() < 1e-15 {
            return tn;
        }
        t = tn;
    }
    t
}

// ------------------------------------------------------------------ report and files
struct Report {
    lines: Vec<String>,
    nfail: usize,
    npass: usize,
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
        s.push_str(&r.iter().map(|x| format!("{:.10e}", x)).collect::<Vec<_>>().join(","));
        s.push('\n');
    }
    fs::write(path, s).expect("write csv");
}
fn root() -> String {
    format!("{}/../../..", env!("CARGO_MANIFEST_DIR"))
}
/// HS values of set A from data/condensate/summary.csv: (Delta, M_zeta, m_sigma), units of the cutoff
fn read_set_a() -> (f64, f64, f64) {
    let txt = fs::read_to_string(format!("{}/data/condensate/summary.csv", root())).expect("summary.csv");
    let mut lines = txt.lines();
    let hdr: Vec<&str> = lines.next().expect("header").split(',').collect();
    let row: Vec<f64> = lines.next().expect("row").split(',').map(|x| x.trim().parse().expect("number")).collect();
    let g = |name: &str| row[hdr.iter().position(|h| *h == name).expect(name)];
    (g("HS_Delta"), g("HS_Mzeta"), g("HS_msigma"))
}

// ------------------------------------------------------------------ GC13: the FLRW background (IDA)
// parameters p = [M (GeV), mu_z, mu_s, n_amp]
/// (rho/M^4, (rho + p)/M^4, gamma_SM, gamma_d) at the state y
fn sectors(y: &[f64], p: &[f64]) -> (f64, f64, f64, f64) {
    let m = p[0];
    let d = DarkSpec { mu_z: p[1], mu_s: p[2], n_amp: p[3] };
    let tm = y[0].exp();
    let tdm = y[1].exp();
    let (g, gs, dgs) = sm_dof(tm * m);
    let (gds, gdr, dgd) = dark_dof(1.0 / tdm, &d);
    let rho = PI * PI / 30.0 * (g * tm.powi(4) + gdr * tdm.powi(4));
    let rpp = 2.0 * PI * PI / 45.0 * (gs * tm.powi(4) + gds * tdm.powi(4));
    (rho, rpp, dgs / gs, dgd / gds)
}
fn flrw_res(_n: f64, y: &[f64], yp: &[f64], r: &mut [f64], p: &[f64]) {
    let (rho, _, gsm, gd) = sectors(y, p);
    r[0] = (3.0 + gsm) * yp[0] + 3.0;
    r[1] = (3.0 + gd) * yp[1] + 3.0;
    r[2] = y[2] - 0.5 * (rho / 3.0).ln();
    r[3] = yp[3] - (-y[3] - y[2]).exp();
}


// ------------------------------------------------------------------ GC15: gravitational production (CVODE BDF)
/// Bogoliubov form for one mode of the massive Dirac field in the radiation era, a = a1 eta, in tau = eta sqrt(a1 M),
/// kap = k/sqrt(a1 M): alpha' = c beta e^{2i Theta}, beta' = -c alpha e^{-2i Theta}, c = kap/(2 w^2), w^2 = kap^2 + tau^2,
/// Theta = (1/2)[tau w + kap^2 asinh(tau/kap)].  y = [Re alpha, Im alpha, Re beta, Im beta], p = [kap].
fn bog_rhs(tau: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let kap = p[0];
    let w = (kap * kap + tau * tau).sqrt();
    let c = kap / (2.0 * w * w);
    let th = 0.5 * (tau * w + kap * kap * (tau / kap).asinh());
    let (sn, cs) = (2.0 * th).sin_cos();
    yd[0] = c * (y[2] * cs - y[3] * sn);
    yd[1] = c * (y[2] * sn + y[3] * cs);
    yd[2] = -c * (y[0] * cs + y[1] * sn);
    yd[3] = -c * (y[1] * cs - y[0] * sn);
}
/// The mode equations i uA' = tau uA + kap uB, i uB' = kap uA - tau uB; y = [Re uA, Im uA, Re uB, Im uB], p = [kap].
fn mode_rhs(tau: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let kap = p[0];
    yd[0] = tau * y[1] + kap * y[3];
    yd[1] = -(tau * y[0] + kap * y[2]);
    yd[2] = kap * y[1] - tau * y[3];
    yd[3] = -(kap * y[0] - tau * y[2]);
}
/// |beta|^2 at the times touts, from the Bogoliubov form and from the mode equations; the largest |1 - |alpha|^2 -
/// |beta|^2|; and the late-time value from the first-order adiabatic correction (integration by parts of
/// beta' = -c alpha e^{-2i Theta}): beta_oo = beta + i c alpha e^{-2i Theta}/(2 w), error of order 1/tau^4.
fn production(kap: f64, touts: &[f64], rtol: f64) -> (Vec<f64>, Vec<f64>, f64, Vec<f64>) {
    let (sb, _) = odes::cv::solve(bog_rhs, &[kap], &[1.0, 0.0, 0.0, 0.0], 0.0, touts, rtol, 1e-3 * rtol, 20_000_000).expect("CVODE Bogoliubov");
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let (sm, _) = odes::cv::solve(mode_rhs, &[kap], &[r, 0.0, r, 0.0], 0.0, touts, rtol, 1e-3 * rtol, 20_000_000).expect("CVODE modes");
    let mut b1 = Vec::new();
    let mut b2 = Vec::new();
    let mut unit: f64 = 0.0;
    let mut binf = Vec::new();
    for (k, &tau) in touts.iter().enumerate() {
        let y = &sb[k];
        let bb = y[2] * y[2] + y[3] * y[3];
        {
            let w = (kap * kap + tau * tau).sqrt();
            let kk = kap / (2.0 * w * w) / (2.0 * w);
            let th = 0.5 * (tau * w + kap * kap * (tau / kap).asinh());
            let (sn, cs) = (2.0 * th).sin_cos();
            let (br, bi) = (y[2] - kk * (y[1] * cs - y[0] * sn), y[3] + kk * (y[0] * cs + y[1] * sn));
            binf.push(br * br + bi * bi);
        }
        unit = unit.max((1.0 - y[0] * y[0] - y[1] * y[1] - bb).abs());
        b1.push(bb);
        let u = &sm[k];
        let w = (kap * kap + tau * tau).sqrt();
        let da = u[0] * u[0] + u[1] * u[1] - u[2] * u[2] - u[3] * u[3];
        let re = u[0] * u[2] + u[1] * u[3];
        b2.push(0.5 - tau / (2.0 * w) * da - kap / w * re);
    }
    (b1, b2, unit, binf)
}

// ------------------------------------------------------------------ GC16, GC17: a static star (CVODE BDF)
/// Binomial series coefficients of (1 + x^2)^a: sum_k b_k x^(2k).
fn binom_series(a: f64, n: usize) -> Vec<f64> {
    let mut b = vec![1.0; n];
    for k in 1..n {
        b[k] = b[k - 1] * (a - (k - 1) as f64) / k as f64;
    }
    b
}
/// Free degenerate Fermi gas of one species with g = 2, Fermi momentum x (units of the mass M, hbar = c = 1), c = g/(2 pi^2):
/// (rho, p, n, n_s) = c ((1/8)[x(1+2x^2)s - asinh x], (1/24)[x(2x^2-3)s + 3 asinh x], x^3/3, (1/2)[x s - asinh x]),
/// s = sqrt(1+x^2).  For |x| < 0.1 the brackets come from the series of their derivatives 8 x^2 s, 8 x^4/s and 2 x^2/s.
fn gas(x: f64) -> (f64, f64, f64, f64) {
    let c = 1.0 / (PI * PI);
    let s = (1.0 + x * x).sqrt();
    let n = c * x.powi(3) / 3.0;
    if x.abs() < 0.1 {
        let bp = binom_series(0.5, 14);
        let bm = binom_series(-0.5, 14);
        let (mut br, mut bpp, mut bn) = (0.0, 0.0, 0.0);
        for k in 0..14 {
            let x2k = x.powi(2 * k as i32);
            br += 8.0 * bp[k] * x2k * x.powi(3) / (2 * k + 3) as f64;
            bpp += 8.0 * bm[k] * x2k * x.powi(5) / (2 * k + 5) as f64;
            bn += 2.0 * bm[k] * x2k * x.powi(3) / (2 * k + 3) as f64;
        }
        return (c * br / 8.0, c * bpp / 24.0, n, c * bn / 2.0);
    }
    let a = x.asinh();
    (c / 8.0 * (x * (1.0 + 2.0 * x * x) * s - a), c / 24.0 * (x * (2.0 * x * x - 3.0) * s + 3.0 * a), n, c / 2.0 * (x * s - a))
}
/// Equation of state with the torsion term of strength eps = (M/Mbar)^2 (Hartree-Fock, one species):
/// u = -(3 eps/16)((1/2) n^2 + n_s^2), Dp = n du/dn - u = -(3 eps/16)[(1/2) n^2 + 2 n n_s/s - n_s^2].
/// Returns (rho, p, dp/dx) in units of M^4.
fn eos(x: f64, eps: f64) -> (f64, f64, f64) {
    let c = 1.0 / (PI * PI);
    let s = (1.0 + x * x).sqrt();
    let (r0, p0, n, ns) = gas(x);
    let k = 3.0 * eps / 16.0;
    let u = -k * (0.5 * n * n + ns * ns);
    let dp = -k * (0.5 * n * n + 2.0 * n * ns / s - ns * ns);
    let (dn, dns) = (c * x * x, c * x * x / s);
    let ddp = -k * (n * dn + 2.0 * (dn * ns + n * dns) / s - 2.0 * n * ns * x / (s * s * s) - 2.0 * ns * dns);
    (r0 + u, p0 + dp, c * x.powi(4) / (3.0 * s) + ddp)
}
/// TOV in G = 1 units (lengths M_Pl/M^2, masses M_Pl^3/M^2, densities M^4), independent variable s = x0 - x,
/// y = [r, m, Phi]; p = [x0, eps].
fn tov_rhs(sv: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    let x = (p[0] - sv).max(0.0);
    let (rho, pr, dpdx) = eos(x, p[1]);
    let (r, m) = (y[0], y[1]);
    // (dp/dx)/(rho + p) = x/s(x) for the free gas at zero temperature; at the surface (x -> 0) both vanish, so the
    // limit x is used below x = 1e-8
    let q = if x < 1e-8 { x } else { dpdx / (rho + pr) };
    let drds = q * r * (r - 2.0 * m) / (m + 4.0 * PI * r.powi(3) * pr);
    yd[0] = drds;
    yd[1] = 4.0 * PI * r * r * rho * drds;
    yd[2] = q;
}
/// A star with central Fermi momentum xc: (mass, radius, Phi_surface - Phi_centre).
fn star(xc: f64, eps: f64) -> (f64, f64, f64) {
    let delta = 1e-6;
    let x0 = xc * (1.0 - delta);
    let (rc, pc, _) = eos(xc, eps);
    let (_, p0, _) = eos(x0, eps);
    let r0 = ((pc - p0) / ((2.0 * PI / 3.0) * (rc + pc) * (rc + 3.0 * pc))).sqrt();
    let m0 = 4.0 * PI / 3.0 * rc * r0.powi(3);
    let phi0 = (pc - p0) / (rc + pc);
    let (sol, _) = odes::cv::solve(tov_rhs, &[x0, eps], &[r0, m0, phi0], 0.0, &[x0], 1e-11, 1e-14, 2_000_000).expect("CVODE TOV");
    (sol[0][1], sol[0][0], sol[0][2])
}
/// Golden-section search for the largest mass along the sequence, xc in [a, b] (on ln xc).
fn max_mass(a: f64, b: f64, eps: f64) -> (f64, f64, f64) {
    let g = (5f64.sqrt() - 1.0) / 2.0;
    let (mut lo, mut hi) = (a.ln(), b.ln());
    let mut x1 = hi - g * (hi - lo);
    let mut x2 = lo + g * (hi - lo);
    let mut f1 = star(x1.exp(), eps).0;
    let mut f2 = star(x2.exp(), eps).0;
    for _ in 0..60 {
        if f1 > f2 {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - g * (hi - lo);
            f1 = star(x1.exp(), eps).0;
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + g * (hi - lo);
            f2 = star(x2.exp(), eps).0;
        }
    }
    let xm = (0.5 * (lo + hi)).exp();
    let (mm, rr, _) = star(xm, eps);
    (xm, mm, rr)
}

fn main() {
    let t0 = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/coupling", base);
    fs::create_dir_all(&ddir).expect("mkdir");
    let mut rep = Report { lines: Vec::new(), nfail: 0, npass: 0 };
    rep.note("# coupling (pure Rust, SUNDIALS IDA and CVODE BDF): Stage 5B, the dark spinor coupled to gravity in the flat FLRW universe and in a static star".into());

    // the benchmark of Stage 4: HS ratios of set A, xi_h = 0.5 and the quasi-particle mass that gives Omega h^2 = 0.120
    let (hd, hz, hsg) = read_set_a();
    let spec = DarkSpec { mu_z: hz / hd, mu_s: hsg / hd, n_amp: 1.0 };
    let xi_h: f64 = 0.5;
    let m = 3.22690e4; // GeV, dmde report line "DM2 xi_h = 0.5000"
    let ratio = G_DARK_HOT * xi_h.powi(3) / G_SM_HOT;
    rep.note(format!("# benchmark of Stage 4: M = {:.5e} GeV, xi_h = {}, M_zeta/M = {:.5}, m_sigma/M = {:.5}; s_dark/s_SM = 9 xi_h^3/106.75 = {:.6e}", m, xi_h, spec.mu_z, spec.mu_s, ratio));
    let p = [m, spec.mu_z, spec.mu_s, spec.n_amp];

    // ---------------------------------------------------------------- GC13
    let x0 = 3.0;
    let tdm0 = 1.0 / x0;
    let (gds0, _, _) = dark_dof(x0, &spec);
    let tm0 = t_of_entropy(gds0 * (tdm0 * m).powi(3) / ratio) / m;
    let mut y0 = vec![tm0.ln(), tdm0.ln(), 0.0, 0.0];
    let (rho0, rpp0, gsm0, gd0) = sectors(&y0, &p);
    y0[2] = 0.5 * (rho0 / 3.0).ln();
    // radiation domination before N = 0: t = 1/(2H)
    y0[3] = -(2.0f64).ln() - y0[2];
    let yp0 = vec![-3.0 / (3.0 + gsm0), -3.0 / (3.0 + gd0), -1.5 * rpp0 / rho0, (-y0[3] - y0[2]).exp()];
    let n_end = (1000.0 / x0).ln();
    let nout = 600;
    let touts: Vec<f64> = (1..=nout).map(|i| n_end * i as f64 / nout as f64).collect();
    let (sol, stats) = ida::solve(flrw_res, &p, &y0, &yp0, &[true, true, false, true], true, 0.0, &touts, 1e-10, 1e-12, 200000).expect("IDA");
    rep.note(format!("# GC13 IDA: {} steps, {} residual evaluations, N from 0 to {:.4} (x = M/T_d from 3 to {:.1}; T from {:.4e} to {:.4e} GeV)", stats.nsteps, stats.nfevals, n_end, 1.0 / sol[sol.len() - 1].0[1].exp(), tm0 * m, sol[sol.len() - 1].0[0].exp() * m));

    let mut rows = Vec::new();
    let (mut e_h, mut e_s, mut e_sd, mut e_alg): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
    let s_sm0 = sm_dof(tm0 * m).1 * tm0.powi(3);
    let s_d0 = gds0 * tdm0.powi(3);
    let mut u_max: f64 = 0.0;
    let mut u_bound_ratio: f64 = 0.0;
    let mut x_prev = x0;
    let mut tdt_prev = tdm0 / tm0;
    let mut tdt_fo = f64::NAN;
    let x_fo = 30.292; // freeze-out of Stage 4 at xi_h = 0.5 (dmde report, DM13)
    let eps = (m / MPL).powi(2);
    for (k, (y, _yp)) in sol.iter().enumerate() {
        let n = touts[k];
        let (rho, rpp, _, _) = sectors(y, &p);
        // d ln H/dN by a central difference of the computed ln H on the output grid (IDA's derivative of an algebraic
        // component is not part of its error control); interior points only
        if k > 0 && k + 1 < sol.len() {
            let dlnh = (sol[k + 1].0[2] - sol[k - 1].0[2]) / (touts[k + 1] - touts[k - 1]);
            e_h = e_h.max((dlnh + 1.5 * rpp / rho).abs());
        }
        let tm = y[0].exp();
        let tdm = y[1].exp();
        let a3 = (3.0 * n).exp();
        e_s = e_s.max((sm_dof(tm * m).1 * tm.powi(3) * a3 / s_sm0 - 1.0).abs());
        let x = 1.0 / tdm;
        let gds = dark_dof(x, &spec).0;
        e_sd = e_sd.max((gds * tdm.powi(3) * a3 / s_d0 - 1.0).abs());
        let t_alg = t_of_entropy(gds * (tdm * m).powi(3) / ratio) / m;
        e_alg = e_alg.max((tm / t_alg - 1.0).abs());
        // GC14: torsion energy density (Hartree-Fock) of two Dirac fields of mass M at T_d
        let nus = fermion_scalar_density(x);
        let u = -6.0 * eps * nus * nus * tdm.powi(6);
        u_max = u_max.max(u.abs() / rho);
        let hi_t = eps / 96.0 * tdm.powi(4); // M^2 T_d^4/(96 Mbar^2) in units of M^4
        u_bound_ratio = u_bound_ratio.max(u.abs() / hi_t);
        let tdt = tdm / tm;
        if x_prev < x_fo && x >= x_fo {
            tdt_fo = tdt_prev + (tdt - tdt_prev) * (x_fo - x_prev) / (x - x_prev);
        }
        x_prev = x;
        tdt_prev = tdt;
        rows.push(vec![n, x, tm, tdm, y[2].exp(), y[3].exp(), u / rho]);
    }
    csv(&format!("{}/flrw_dae.csv", ddir), "N,x=M/T_d,T/M,T_d/M,H/H_M,tH_M,u_torsion/rho", &rows);
    rep.check("GC13a-rs", e_h < 1e-4, format!("FLRW DAE: the second Friedmann equation d ln H/dN = -(3/2)(rho + p)/rho, which the system does not impose, holds along the solution to {:.1e} (central difference of the computed ln H on the output grid, step {:.2e}; the difference itself is accurate to the square of the step)", e_h, n_end / nout as f64));
    rep.check("GC13b-rs", e_s < 1e-7 && e_sd < 1e-7, format!("comoving entropies conserved: Standard Model g_s T^3 a^3 to {:.1e}, dark sector g_ds T_d^3 a^3 to {:.1e}", e_s, e_sd));
    rep.check("GC13c-rs", e_alg < 1e-7, format!("the temperature of the Standard Model from the DAE agrees with the algebraic entropy relation g_ds T_d^3/(g_s T^3) = 9 xi_h^3/106.75 of Stage 4 to {:.1e}", e_alg));
    rep.check("GC13d-rs", (tdt_fo / 1.0396 - 1.0).abs() < 5e-4, format!("at the freeze-out of Stage 4 (x = M/T_d = {}) the DAE gives T_d/T = {:.5}; Stage 4 reports 1.0396 (dmde DM13) with the smoothed plateau steps of the Standard Model, which differ from the ideal gases used here by the top-quark deficit (relative difference {:.1e})", x_fo, tdt_fo, (tdt_fo / 1.0396 - 1.0).abs()));

    // ---------------------------------------------------------------- GC14
    let nus_small = fermion_scalar_density(1e-4);
    rep.check("GC14a-rs", (nus_small / (1e-4 / 24.0) - 1.0).abs() < 1e-6, format!("scalar density per fermionic degree of freedom at r = M/T = 1e-4: {:.10e} = (r/24) x {:.8} (the high-temperature limit r/24)", nus_small, nus_small / (1e-4 / 24.0)));
    rep.check("GC14b-rs", u_bound_ratio <= 1.0 + 1e-9 && u_max < 1e-20, format!("torsion in the FLRW background (eps = (M/Mbar)^2 = {:.4e}): the Hartree-Fock energy density u = -6 eps nu_s^2 T_d^6 of the two Dirac fields is at most {:.3e} of rho along the solution, and never more than the high-temperature form M^2 T_d^4/(96 Mbar^2) (largest ratio {:.6}); it changes H by u/(2 rho), at most {:.3e}", eps, u_max, u_bound_ratio, 0.5 * u_max));


    // ---------------------------------------------------------------- GC15
    let tend = [20.0, 30.0, 40.0];
    let (gx, gw) = gauss_legendre(10);
    let npan = 5;
    let kmax = 10.0;
    let hk = kmax / npan as f64;
    let mut c1 = [0.0f64; 3];
    let mut c1_fine = 0.0;
    let (mut e_unit, mut e_modes, mut e_modes_coarse): (f64, f64, f64) = (0.0, 0.0, 0.0);
    let mut prow = Vec::new();
    for pn in 0..npan {
        for i in 0..10 {
            let kap = hk * (pn as f64 + 0.5 * (gx[i] + 1.0));
            let wk = 0.5 * hk * gw[i];
            let (b1raw, b2, un, b1) = production(kap, &tend, 1e-12);
            let (c1b, c2b, _, _) = production(kap, &tend[2..], 1e-10);
            for j in 0..3 {
                e_modes = e_modes.max((b1raw[j] - b2[j]).abs());
            }
            e_modes_coarse = e_modes_coarse.max((c1b[0] - c2b[0]).abs());
            e_unit = e_unit.max(un);
            for j in 0..3 {
                c1[j] += wk * kap * kap * b1[j];
            }
            prow.push(vec![kap, b1raw[2], b1[0], b1[1], b1[2], b2[2]]);
        }
    }
    // the same integral with twice as many panels (tau = 40)
    for pn in 0..2 * npan {
        for i in 0..10 {
            let kap = 0.5 * hk * (pn as f64 + 0.5 * (gx[i] + 1.0));
            let (_, _, _, b1) = production(kap, &tend[2..], 1e-12);
            c1_fine += 0.25 * hk * gw[i] * kap * kap * b1[0];
        }
    }
    c1_fine += 1.0 / 160.0;
    for j in 0..3 {
        c1[j] += 1.0 / 160.0; // tail: Int_10^oo kap^2/(16 kap^4) dkap
    }
    csv(&format!("{}/production_beta.csv", ddir), "kappa,beta2_raw_tau40,beta2_late_tau20,beta2_late_tau30,beta2_late_tau40,beta2_modes_raw_tau40", &prow);
    let small: Vec<f64> = [1e-2, 1e-3, 1e-4].iter().map(|&k| production(k, &[40.0], 1e-12).3[0]).collect();
    let large: Vec<f64> = [5.0, 10.0, 20.0].iter().map(|&k: &f64| production(k, &[40.0], 1e-12).3[0] * k.powi(4)).collect();
    rep.check("GC15a-rs", e_unit < 1e-8 && e_modes < e_modes_coarse, format!("gravitational production of the massive dark spinor in the radiation era (a = a1 eta, conformal vacuum at eta = 0), 50 modes 0 < kappa < 10, CVODE BDF to tau = 20, 30, 40: |alpha|^2 + |beta|^2 = 1 to {:.1e}; the Bogoliubov form and the mode equations give the same |beta|^2 to {:.1e} at rtol = 1e-12 and to {:.1e} at rtol = 1e-10 (the difference shrinks with the tolerance)", e_unit, e_modes, e_modes_coarse));
    let d_small: Vec<f64> = small.iter().map(|b| (0.5 - b).abs()).collect();
    let d_large: Vec<f64> = large.iter().map(|v| (16.0 * v - 1.0).abs()).collect();
    let lin = (d_small[1] / d_small[0], d_small[2] / d_small[1]);
    rep.check("GC15b-rs", (lin.0 - 0.1).abs() < 1e-3 && (lin.1 - 0.1).abs() < 1e-3 && d_large[2] < d_large[1] && d_large[1] < d_large[0], format!("limits (late-time values): |beta|^2 = {:.7}, {:.7}, {:.7} at kappa = 1e-2, 1e-3, 1e-4, approaching 1/2 linearly in kappa (distance {:.4} kappa; ratios of successive distances {:.5}, {:.5}); kappa^4 |beta|^2 = {:.6}, {:.6}, {:.6} at kappa = 5, 10, 20, approaching 1/16 = 0.0625, the value from the jump of the mass derivative at eta = 0 (relative distances {:.1e}, {:.1e}, {:.1e})", small[0], small[1], small[2], d_small[1] / 1e-3, lin.0, lin.1, large[0], large[1], large[2], d_large[0], d_large[1], d_large[2]));
    let (d23, d34, dq) = (((c1[1] - c1[0]) / c1[2]).abs(), ((c1[2] - c1[1]) / c1[2]).abs(), ((c1_fine - c1[2]) / c1[2]).abs());
    rep.check("GC15c-rs", d34 < d23 && dq < 1e-6, format!("C1 = Int kappa^2 |beta|^2 dkappa = {:.8} (tau = 20), {:.8} (30), {:.8} (40): the change from 20 to 30 is {:.1e}, from 30 to 40 {:.1e} (taken as the uncertainty of C1); twice as many quadrature panels change it by {:.1e}", c1[0], c1[1], c1[2], d23, d34, dq));
    // relic abundance: n per dof = C1 (M H)^(3/2)/(2 pi^2); Y = g_f C1 (45/(4 pi^4 g_s)) (pi^2 g/90)^(3/4) (M/Mbar)^(3/2)
    let gf = 8.0;
    let g_sm = G_SM_HOT;
    let yield_of = |mm: f64| gf * c1[2] * 45.0 / (4.0 * PI.powi(4) * g_sm) * (PI * PI * g_sm / 90.0).powf(0.75) * (mm / MPL).powf(1.5);
    let omega_of = |mm: f64| mm * yield_of(mm) * S0_CM3 / RHOC_PER_H2_CM3;
    let om_b = omega_of(m);
    let m_star = m * (0.12 / om_b).powf(0.4);
    let t_hm = |mm: f64| (90.0 / (PI * PI * g_sm)).powf(0.25) * (mm * MPL).sqrt();
    let mut orow = Vec::new();
    for i in 0..=60 {
        let mm = 10f64.powf(2.0 + 0.2 * i as f64);
        orow.push(vec![mm, yield_of(mm), omega_of(mm), t_hm(mm)]);
    }
    csv(&format!("{}/production_omega.csv", ddir), "M_GeV,Y,Omega_h2,T_at_H_eq_M_GeV", &orow);
    rep.check("GC15d-rs", (omega_of(m_star) / 0.12 - 1.0).abs() < 1e-12 && t_hm(m_star) > 300.0, format!("relic of gravitational production alone (two Dirac fields, g_f = 8, produced while the Standard Model has g = g_s = 106.75 and the dark sector is not thermally populated): Omega h^2 = {:.4e} at the Stage 4 benchmark M = {:.5e} GeV; Omega h^2 = 0.120 needs M = {:.4e} GeV, for which H = M at T = {:.3e} GeV", om_b, m, m_star, t_hm(m_star)));

    // ---------------------------------------------------------------- GC16
    // Lane-Emden n = 3/2 (xi_1 = 3.65375374, -xi_1^2 theta'(xi_1) = 2.71405512): non-relativistic limit
    let le = |xc: f64| {
        let (ml, rl, _) = star(xc, 0.0);
        let cc = 1.0 / (PI * PI);
        let kk = cc / 15.0 * (3.0 / cc).powf(5.0 / 3.0); // p = K rho_m^(5/3), rho_m = M n (M = 1)
        let rho_c = cc * xc.powi(3) / 3.0;
        let a_le = (2.5 * kk * rho_c.powf(-1.0 / 3.0) / (4.0 * PI)).sqrt();
        let (r_le, m_le) = (a_le * 3.65375374, 4.0 * PI * a_le.powi(3) * rho_c * 2.71405512);
        (ml, rl, m_le, r_le, (ml / m_le - 1.0).abs(), (rl / r_le - 1.0).abs())
    };
    let (l1, l2) = (le(0.01), le(0.005));
    let (q_m, q_r) = (l1.4 / l2.4, l1.5 / l2.5);
    rep.check("GC16a-rs", (q_m - 4.0).abs() < 0.2 && (q_r - 4.0).abs() < 0.2, format!("static star (TOV, CVODE BDF, units M_Pl^3/M^2 and M_Pl/M^2), free degenerate gas of one species, g = 2, non-relativistic limit: at x_c = 0.01 the mass {:.6e} and radius {:.6e} differ from the Lane-Emden polytrope n = 3/2 ({:.6e}, {:.6e}) by {:.2e} and {:.2e}; at x_c = 0.005 by {:.2e} and {:.2e}; the ratios {:.3} and {:.3} show the expected decrease as x_c^2", l1.0, l1.1, l1.2, l1.3, l1.4, l1.5, l2.4, l2.5, q_m, q_r));
    let mut e_klein: f64 = 0.0;
    for &xc in [0.3, 1.0, 3.0, 10.0].iter() {
        let (_, _, ph) = star(xc, 0.0);
        e_klein = e_klein.max((ph - 0.5 * (1.0 + xc * xc).ln()).abs());
    }
    let mut mrow = Vec::new();
    let mut best = (0.0, 0.0);
    for i in 0..=60 {
        let xc = 10f64.powf(-2.0 + 3.5 * i as f64 / 60.0);
        let (mm, rr, _) = star(xc, 0.0);
        if mm > best.1 {
            best = (xc, mm);
        }
        mrow.push(vec![xc, mm, rr]);
    }
    let (xm, mmax, rmax) = max_mass(best.0 / 1.5, best.0 * 1.5, 0.0);
    rep.check("GC16b-rs", e_klein < 1e-8 && mmax > best.1, format!("the redshift of the surface: Phi_s - Phi_c = (1/2) ln(1 + x_c^2) (zero temperature, rho + p = n mu) holds to {:.1e} at x_c = 0.3, 1, 3, 10; the largest mass {:.6} M_Pl^3/M^2 at x_c = {:.5}, radius {:.5} M_Pl/M^2 (scan of 61 stars, then golden section)", e_klein, mmax, xm, rmax));

    // ---------------------------------------------------------------- GC17
    let epss = [0.005, 0.01, 0.02];
    let mut mm_e = Vec::new();
    for &e in epss.iter() {
        let (xe, me, re) = max_mass(xm / 1.5, xm * 1.5, e);
        mm_e.push((xe, me, re));
        for i in (0..=60).step_by(5) {
            let xc = 10f64.powf(-2.0 + 3.5 * i as f64 / 60.0);
            let (m2, r2, _) = star(xc, e);
            mrow.push(vec![xc, m2, r2, e]);
        }
    }
    let rows_mr: Vec<Vec<f64>> = mrow.iter().map(|r| if r.len() == 3 { vec![r[0], r[1], r[2], 0.0] } else { r.clone() }).collect();
    csv(&format!("{}/tov_mr.csv", ddir), "x_c,mass_MPl3_over_M2,radius_MPl_over_M2,eps", &rows_mr);
    let slope: Vec<f64> = mm_e.iter().zip(epss.iter()).map(|(r, e)| (r.1 / mmax).ln() / e).collect();
    // Klein relation with torsion: Phi_s - Phi_c = ln(mu_eff(x_c)), mu_eff = s - (3 eps/16)(n + 2 n_s/s)
    let (xk, ek) = (1.0, 0.02);
    let (_, _, phk) = star(xk, ek);
    let (_, _, nk, nsk) = gas(xk);
    let sk = (1.0 + xk * xk).sqrt();
    let mu_eff = sk - 3.0 * ek / 16.0 * (nk + 2.0 * nsk / sk);
    rep.check("GC17a-rs", (phk - mu_eff.ln()).abs() < 1e-8 && slope.iter().all(|v| *v < 0.0), format!("torsion in the star (Hartree-Fock energy u = -(3 eps/16)((1/2) n^2 + n_s^2), eps = (M/Mbar)^2): with eps = 0.02 the surface redshift equals ln mu_eff(x_c) to {:.1e}; the largest mass is {:.6}, {:.6}, {:.6} for eps = 0.005, 0.01, 0.02, so d ln M_max/d eps = {:.4}, {:.4}, {:.4} (the attraction lowers the largest mass)", (phk - mu_eff.ln()).abs(), mm_e[0].1, mm_e[1].1, mm_e[2].1, slope[0], slope[1], slope[2]));
    let rho_b = 144.0 * PI * PI * MPL.powi(4);
    rep.note(format!("GC17 physical size: at the benchmark M = {:.5e} GeV, eps = {:.4e}, so the largest mass changes by {:.3e} of itself; M_Pl^3/M^2 = {:.4e} g, M_Pl/M^2 = {:.4e} cm; the torsion term would cancel the rest energy only near rho_b = 144 pi^2 Mbar^4 = {:.3e} GeV^4", m, eps, slope[0] * eps, MPL_FULL.powi(3) / (m * m) * GEV_IN_G, MPL_FULL / (m * m) * HBARC, rho_b));

    rep.note(format!("# SUMMARY {} PASS, {} FAIL (every CHECK line of this report); total runtime {:.1} s", rep.npass, rep.nfail, t0.elapsed().as_secs_f64()));
    fs::write(format!("{}/reports/coupling_rust.txt", base), rep.lines.join("\n") + "\n").expect("write report");
}
