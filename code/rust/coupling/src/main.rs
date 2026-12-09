//! coupling -- Stage 5B of PROJECT axion_composite (task item [7], parts v and vi): the dark spinor coupled to gravity,
//! worked out in the spatially flat Friedmann-Lemaitre-Robertson-Walker (FLRW) universe.
//!
//! The algebraic identities of the coupling (covariant derivative, covariance, current, square of the Dirac operator,
//! Einstein-Cartan torsion and the four-fermion term it leaves, Fierz form, Hartree-Fock mean value, energy-momentum
//! tensor, the Dirac operator and the Einstein tensor in FLRW) are checked in code/python/coupling_check.py and
//! code/wolfram/coupling_check.wl (checks CP01 to CP12).  This program solves the equations that follow from them.
//! Every time integration uses IDA (BDF) of the pure-Rust SUNDIALS port (crate `odes`); the Runge-Kutta method of
//! order 4 is never used.
//!
//! PARTS (lines "CHECK <id>-rs PASS|FAIL ..." in reports/coupling_rust.txt; data in data/coupling/*.csv)
//!   CP13  the FLRW background with the Standard Model and the dark sector, each with its own temperature and its own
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
//!   CP14  the torsion of Einstein-Cartan theory in this background: the four-fermion term (3/(16 Mbar^2)) J5.J5 has,
//!         in a spin-unpolarized gas with no net charge, the Hartree-Fock energy density u = -(3/(8 Mbar^2)) n_s^2 for
//!         two Dirac fields of equal scalar density n_s each; with n_s = 4 nu_s T_d^3 (nu_s per degree of freedom),
//!         u/M^4 = -6 eps nu_s^2 (T_d/M)^6, eps = (M/Mbar)^2.  Checks: nu_s -> r/24 for r = M/T_d -> 0; the largest
//!         |u|/rho along the solution and the bound by the high-temperature form M^2 T_d^4/(96 Mbar^2).
//! RUN: cargo run --release --manifest-path code/rust/Cargo.toml -p coupling
#![allow(non_snake_case)]
use odes::ida;
use std::f64::consts::PI;
use std::fs;

const MPL: f64 = 2.435e18; // reduced Planck mass, GeV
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

// ------------------------------------------------------------------ CP13: the FLRW background (IDA)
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

fn main() {
    let t0 = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/coupling", base);
    fs::create_dir_all(&ddir).expect("mkdir");
    let mut rep = Report { lines: Vec::new(), nfail: 0, npass: 0 };
    rep.note("# coupling (pure Rust, SUNDIALS IDA): Stage 5B, the dark spinor coupled to gravity in the flat FLRW universe".into());

    // the benchmark of Stage 4: HS ratios of set A, xi_h = 0.5 and the quasi-particle mass that gives Omega h^2 = 0.120
    let (hd, hz, hsg) = read_set_a();
    let spec = DarkSpec { mu_z: hz / hd, mu_s: hsg / hd, n_amp: 1.0 };
    let xi_h: f64 = 0.5;
    let m = 3.22690e4; // GeV, dmde report line "DM2 xi_h = 0.5000"
    let ratio = G_DARK_HOT * xi_h.powi(3) / G_SM_HOT;
    rep.note(format!("# benchmark of Stage 4: M = {:.5e} GeV, xi_h = {}, M_zeta/M = {:.5}, m_sigma/M = {:.5}; s_dark/s_SM = 9 xi_h^3/106.75 = {:.6e}", m, xi_h, spec.mu_z, spec.mu_s, ratio));
    let p = [m, spec.mu_z, spec.mu_s, spec.n_amp];

    // ---------------------------------------------------------------- CP13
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
    rep.note(format!("# CP13 IDA: {} steps, {} residual evaluations, N from 0 to {:.4} (x = M/T_d from 3 to {:.1}; T from {:.4e} to {:.4e} GeV)", stats.nsteps, stats.nfevals, n_end, 1.0 / sol[sol.len() - 1].0[1].exp(), tm0 * m, sol[sol.len() - 1].0[0].exp() * m));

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
        // CP14: torsion energy density (Hartree-Fock) of two Dirac fields of mass M at T_d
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
    rep.check("CP13a-rs", e_h < 1e-4, format!("FLRW DAE: the second Friedmann equation d ln H/dN = -(3/2)(rho + p)/rho, which the system does not impose, holds along the solution to {:.1e} (central difference of the computed ln H on the output grid, step {:.2e}; the difference itself is accurate to the square of the step)", e_h, n_end / nout as f64));
    rep.check("CP13b-rs", e_s < 1e-7 && e_sd < 1e-7, format!("comoving entropies conserved: Standard Model g_s T^3 a^3 to {:.1e}, dark sector g_ds T_d^3 a^3 to {:.1e}", e_s, e_sd));
    rep.check("CP13c-rs", e_alg < 1e-7, format!("the temperature of the Standard Model from the DAE agrees with the algebraic entropy relation g_ds T_d^3/(g_s T^3) = 9 xi_h^3/106.75 of Stage 4 to {:.1e}", e_alg));
    rep.check("CP13d-rs", (tdt_fo / 1.0396 - 1.0).abs() < 5e-4, format!("at the freeze-out of Stage 4 (x = M/T_d = {}) the DAE gives T_d/T = {:.5}; Stage 4 reports 1.0396 (dmde DM13) with the smoothed plateau steps of the Standard Model, which differ from the ideal gases used here by the top-quark deficit (relative difference {:.1e})", x_fo, tdt_fo, (tdt_fo / 1.0396 - 1.0).abs()));

    // ---------------------------------------------------------------- CP14
    let nus_small = fermion_scalar_density(1e-4);
    rep.check("CP14a-rs", (nus_small / (1e-4 / 24.0) - 1.0).abs() < 1e-6, format!("scalar density per fermionic degree of freedom at r = M/T = 1e-4: {:.10e} = (r/24) x {:.8} (the high-temperature limit r/24)", nus_small, nus_small / (1e-4 / 24.0)));
    rep.check("CP14b-rs", u_bound_ratio <= 1.0 + 1e-9 && u_max < 1e-20, format!("torsion in the FLRW background (eps = (M/Mbar)^2 = {:.4e}): the Hartree-Fock energy density u = -6 eps nu_s^2 T_d^6 of the two Dirac fields is at most {:.3e} of rho along the solution, and never more than the high-temperature form M^2 T_d^4/(96 Mbar^2) (largest ratio {:.6}); it changes H by u/(2 rho), at most {:.3e}", eps, u_max, u_bound_ratio, 0.5 * u_max));

    rep.note(format!("# SUMMARY {} PASS, {} FAIL (every CHECK line of this report); total runtime {:.1} s", rep.npass, rep.nfail, t0.elapsed().as_secs_f64()));
    fs::write(format!("{}/reports/coupling_rust.txt", base), rep.lines.join("\n") + "\n").expect("write report");
}
