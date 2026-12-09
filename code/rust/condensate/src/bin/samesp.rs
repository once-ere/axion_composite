//! samesp -- PROJECT axion_composite, queue item 4 (second part): how large may a four-fermion term of ONE species be
//! before the superfluid of set A is lost?
//!
//! WHY THIS PROGRAM EXISTS
//!   The model has the quartic term G_4f J_1.J_2 alone (assumption AS-NOSAME): the terms G_11 J_1.J_1 and G_22 J_2.J_2
//!   with two fields of one species, which the symmetries allow and which the exchange of any massive vector would
//!   produce, are set to zero.  This program finds the largest such terms that set A (kappa 0.9, lambda 0.15) tolerates.
//!   The channels program (check CH10) gives the limits from the pairs of one species and the particle-antiparticle
//!   channels of one species in the normal vacuum.  This program gives the limits from the Dirac mass, the channel in
//!   which a same-species term acts directly: (1) the strength at which the paired vacuum becomes linearly unstable
//!   towards a Dirac mass, and (2) the strength at which the pure Dirac-mass phase reaches the energy of the paired
//!   vacuum; and (3) it repeats the coexistence search just below these limits.
//!
//! THE CONTACT KERNELS
//!   A vector-vector term C_ij J_i.J_j is the local limit of the exchange of vectors, so its ladder kernels follow the
//!   rule of the zeugon with the charge products replaced by the coefficients (header of CH10 in channels.rs).  With
//!   r_i = -G_ii/G_4f the Dirac-mass equation of species i gets the constant kernel c_i = 2 r_i kappa:
//!       m_i(p) = Int dk^2 k^2 [c_i + f_i lam_k Dbar(p,k;M^2)] S_i(k),   f_1 = 2, f_2 = 1/2,
//!   which reproduces the zeugon's own mass kernels for r_1 = 1, r_2 = 1/4 with Dbar -> 1/M^2.  The pair equation is
//!   unchanged (the term has no matrix element between mixed pairs), so the paired vacuum (masses zero) is unchanged;
//!   only its stability against masses and the competing mass phase change.  Positive r_i attract in the mass channel.
//!   Only vector-vector terms are treated; other same-species operators are not.
//!
//! THE SCAN
//!   Three rays r = t (a, b): G_11 alone (1, 0), G_22 alone (0, 1) and the ratio of the zeugon (1, 1/4); both gauges;
//!   bisection in t for (1) eps_all = 1 (largest eigenvalue of the linearized map at the paired vacuum, at fixed zeugon
//!   mass, within (Delta, m_1, m_2): the test of the coexistence program) and (2) V(mass phase) = V(paired); the mass
//!   phase has a massless zeugon.  The equations, quadrature (product integration near k = p, 50 panels of 8 nodes on
//!   t = ln k^2 in [-40, 0]) and solvers are those of the coexistence program (coexist.rs), copied here with the
//!   constant kernels added.
//!
//! CHECKS
//!   SS01 normalization: a constant mass kernel c alone has the eigenvalue c Int dk^2 in the normal vacuum;
//!   SS02 the paired vacuum without same-species terms equals that of the coexistence program;
//!   SS03 the stability thresholds, confirmed by the eigenvalue just inside and just outside;
//!   SS04 the energy thresholds;
//!   SS05 at 0.98 of the smaller threshold the eight starts reach no coexistence vacuum and the paired vacuum is lowest;
//!   SS06 grid study 400 against 320 nodes (criterion < 1e-2, fixed before the run).
//! OUTPUT: reports/samesp_rust.txt; data/samesp/thresholds.csv (grid_nodes, gauge_factor, ray, r_stab, r_energy,
//!   eps_at_zero; the thresholds are values of t, so r_1 = t a, r_2 = t b).
//! RUN: cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin samesp
#![allow(clippy::needless_range_loop)]
#[path = "../num.rs"]
mod num;
use num::*;
use std::f64::consts::PI;
use std::fs;

const PI2: f64 = PI * PI;
type Mat = Vec<Vec<f64>>;

fn root() -> String {
    format!("{}/../../..", env!("CARGO_MANIFEST_DIR"))
}

struct Report {
    lines: Vec<String>,
    npass: usize,
    nfail: usize,
}
impl Report {
    fn check(&mut self, id: &str, pass: bool, detail: String) {
        if pass {
            self.npass += 1
        } else {
            self.nfail += 1
        }
        let l = format!("CHECK {} {}  {}", id, if pass { "PASS" } else { "FAIL" }, detail);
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
    (a - b).abs() / b.abs().max(1e-300)
}
fn read_csv(path: &str) -> Vec<Vec<f64>> {
    let t = fs::read_to_string(path).unwrap_or_else(|_| panic!("{} (run the masschannel program first)", path));
    t.lines().skip(1).map(|l| l.split(',').map(|x| x.trim().parse::<f64>().unwrap()).collect()).collect()
}

// ---------------------------------------------------------------------------------------------- kernels
/// Dbar = angular average of 1/((p-k)^2 + M^2)
fn dav(p2: f64, k2: f64, m2: f64) -> f64 {
    let a = p2 + k2 + m2;
    let r = ((p2 - k2) * (p2 - k2) + m2 * (2.0 * p2 + 2.0 * k2 + m2)).sqrt();
    2.0 / (a + r)
}
/// kernel matrix with entries w_j k_j Dbar(p_i, k_j); `refine` = product integration of the kink or peak at k = p, then
/// symmetrization (K_ij = M_ij/(w_j k_j) made symmetric), as in twoloop.rs
fn kernel(g: &LogGrid, npan: usize, m2: f64, refine: bool) -> Mat {
    let n = g.len();
    let mut dk = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            dk[i][j] = g.wk2[j] * g.k2[j] * dav(g.k2[i], g.k2[j], m2);
        }
        if refine {
            refine_row(g, npan, i, &|k2: f64| dav(g.k2[i], k2, m2), &mut dk[i]);
        }
    }
    if refine {
        let wk: Vec<f64> = (0..n).map(|j| g.wk2[j] * g.k2[j]).collect();
        for i in 0..n {
            for j in (i + 1)..n {
                let ks = 0.5 * (dk[i][j] / wk[j] + dk[j][i] / wk[i]);
                dk[i][j] = ks * wk[j];
                dk[j][i] = ks * wk[i];
            }
        }
    }
    dk
}
/// Product integration of row i (the same rule as twoloop.rs): the panel of p_i and its two neighbours are cut at t_i and
/// t_i +- h 2^-m (m = 0..14), each piece gets 8 Gauss-Legendre points, and the smooth factor is carried by the Lagrange
/// interpolant through the panel's own 8 nodes.
fn refine_row(g: &LogGrid, npan: usize, i: usize, f: &dyn Fn(f64) -> f64, row: &mut [f64]) {
    const NPER: usize = 8;
    let t0 = -40.0;
    let h = -t0 / npan as f64;
    let (gx, gw) = gauss_legendre(NPER);
    let ti = g.k2[i].ln();
    let pi = i / NPER;
    let lo = pi.saturating_sub(1);
    let hi = (pi + 1).min(npan - 1);
    for q in lo..=hi {
        let (a, b) = (t0 + q as f64 * h, t0 + (q + 1) as f64 * h);
        let tn: Vec<f64> = (0..NPER).map(|j| g.k2[q * NPER + j].ln()).collect();
        let mut cuts = vec![a, b];
        if ti > a && ti < b {
            cuts.push(ti);
        }
        for m in 0..15 {
            let d = h * 0.5f64.powi(m);
            for c in [ti - d, ti + d] {
                if c > a && c < b {
                    cuts.push(c);
                }
            }
        }
        cuts.sort_by(|x, y| x.partial_cmp(y).unwrap());
        let mut w = [0.0f64; NPER];
        for c in cuts.windows(2) {
            let (mid, half) = (0.5 * (c[0] + c[1]), 0.5 * (c[1] - c[0]));
            if half <= 0.0 {
                continue;
            }
            for (x, wq) in gx.iter().zip(gw.iter()) {
                let t = mid + half * x;
                let k2 = t.exp();
                let base = half * wq * k2 * k2 * f(k2);
                for j in 0..NPER {
                    let mut l = 1.0;
                    for m in 0..NPER {
                        if m != j {
                            l *= (t - tn[m]) / (tn[j] - tn[m]);
                        }
                    }
                    w[j] += base * l;
                }
            }
        }
        for j in 0..NPER {
            row[q * NPER + j] = w[j];
        }
    }
}

// ---------------------------------------------------------------------------------------------- linear algebra
/// solve A x = b by Gaussian elimination with partial pivoting (dense; A is consumed)
fn lu_solve(mut a: Mat, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for k in 0..n {
        let mut p = k;
        let mut amax = a[k][k].abs();
        for i in k + 1..n {
            if a[i][k].abs() > amax {
                amax = a[i][k].abs();
                p = i;
            }
        }
        if amax == 0.0 || !amax.is_finite() {
            return None;
        }
        a.swap(k, p);
        b.swap(k, p);
        let piv = a[k][k];
        let rowk: Vec<f64> = a[k][k..].to_vec();
        let bk = b[k];
        for i in k + 1..n {
            let f = a[i][k] / piv;
            if f != 0.0 {
                for (x, y) in a[i][k..].iter_mut().zip(rowk.iter()) {
                    *x -= f * y;
                }
                b[i] -= f * bk;
            }
        }
    }
    let mut x = vec![0.0; n];
    for k in (0..n).rev() {
        let s: f64 = (k + 1..n).map(|j| a[k][j] * x[j]).sum();
        x[k] = (b[k] - s) / a[k][k];
    }
    if x.iter().all(|v| v.is_finite()) {
        Some(x)
    } else {
        None
    }
}
/// Largest algebraic eigenvalue of a real matrix with real spectrum, by power iteration with a shift (as in
/// masschannel.rs); returns (mu, residual)
fn top_eig(t: &Mat) -> (f64, f64) {
    let n = t.len();
    let pow = |shift: f64| -> (f64, Vec<f64>) {
        let mut v: Vec<f64> = (0..n).map(|i| 1.0 + 0.1 * ((i as f64) * 0.7).sin()).collect();
        let mut mu = 0.0;
        for _ in 0..8000 {
            let w: Vec<f64> = (0..n).map(|i| t[i].iter().zip(v.iter()).map(|(a, b)| a * b).sum::<f64>() + shift * v[i]).collect();
            let nw = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            let rq: f64 = (0..n).map(|i| w[i] * v[i]).sum::<f64>() / (nv * nv);
            let conv = (rq - mu).abs() < 1e-13 * rq.abs().max(1e-300);
            mu = rq;
            v = w.iter().map(|x| x / nw).collect();
            if conv {
                break;
            }
        }
        (mu - shift, v)
    };
    let (mu0, v0) = pow(0.0);
    let (mu, v) = if mu0 < 0.0 { pow(-mu0 * 1.05) } else { (mu0, v0) };
    let tv: Vec<f64> = (0..n).map(|i| t[i].iter().zip(v.iter()).map(|(a, b)| a * b).sum::<f64>()).collect();
    let res = (0..n).map(|i| (tv[i] - mu * v[i]).powi(2)).sum::<f64>().sqrt() / mu.abs().max(1e-300);
    (mu, res)
}

// ---------------------------------------------------------------------------------------------- local functions
/// P and its first and second derivatives with respect to (Delta, m_1, m_2), in the form without cancellation
///     P = k^4 + k^2 (2 Delta^2 + m_1^2 + m_2^2) + q^2,   q = Delta^2 + m_1 m_2
/// (equal to a^2 - d^2/4 - Delta^2 D^2; the latter loses all digits when k^2 << m^2, which is why it is not used)
fn pder(k2: f64, d: f64, m1: f64, m2: f64) -> (f64, [f64; 3], [[f64; 3]; 3]) {
    let q = d * d + m1 * m2;
    let p = k2 * k2 + k2 * (2.0 * d * d + m1 * m1 + m2 * m2) + q * q;
    let pv = [4.0 * d * (k2 + q), 2.0 * k2 * m1 + 2.0 * q * m2, 2.0 * k2 * m2 + 2.0 * q * m1];
    let pdd = 4.0 * k2 + 4.0 * q + 8.0 * d * d;
    let pd1 = 4.0 * d * m2;
    let pd2 = 4.0 * d * m1;
    let p11 = 2.0 * k2 + 2.0 * m2 * m2;
    let p12 = 2.0 * q + 2.0 * m1 * m2;
    let p22 = 2.0 * k2 + 2.0 * m1 * m1;
    (p, pv, [[pdd, pd1, pd2], [pd1, p11, p12], [pd2, p12, p22]])
}
/// L = 2 ln(P/k^4) without cancellation
fn ell(k2: f64, d: f64, m1: f64, m2: f64) -> f64 {
    let q = d * d + m1 * m2;
    2.0 * ((2.0 * d * d + m1 * m1 + m2 * m2) / k2 + (q / k2) * (q / k2)).ln_1p()
}
/// S_c = CS[c] * dL/dX_c / 2 ... precisely S_D = (1/8) L_D = P_D/(4P), S_1 = (1/4) L_1 = P_1/(2P), S_2 = P_2/(2P)
const CS: [f64; 3] = [0.25, 0.5, 0.5];
/// S_X and dS_X/dY at one node
fn local(k2: f64, x: [f64; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    let (p, pv, h) = pder(k2, x[0], x[1], x[2]);
    let mut s = [0.0; 3];
    let mut ds = [[0.0; 3]; 3];
    for a in 0..3 {
        s[a] = CS[a] * pv[a] / p;
        for b in 0..3 {
            ds[a][b] = CS[a] * (h[a][b] / p - pv[a] * pv[b] / (p * p));
        }
    }
    (s, ds)
}

// ---------------------------------------------------------------------------------------------- one problem
struct Prob<'a> {
    g: &'a LogGrid,
    kd: Mat, // w_j k_j Dbar(p_i, k_j; M^2)
    m2z: f64,
    kappa: f64,
    lk: f64,
    /// constant kernels of the two Dirac-mass channels from the same-species contact terms: c_i = 2 r_i kappa
    cm: [f64; 2],
}
impl<'a> Prob<'a> {
    fn new(g: &'a LogGrid, npan: usize, m2z: f64, refine: bool, kappa: f64, lk: f64, cm: [f64; 2]) -> Self {
        Prob { g, kd: kernel(g, npan, m2z, refine), m2z, kappa, lk, cm }
    }
    fn n(&self) -> usize {
        self.g.len()
    }
    /// coupling matrix of channel c (0 pair, 1 mass of species 1, 2 mass of species 2), entry (i, j)
    fn kc(&self, c: usize, i: usize, j: usize) -> f64 {
        match c {
            0 => self.kappa * self.g.wk2[j] * self.g.k2[j] + self.lk * self.kd[i][j],
            1 => self.cm[0] * self.g.wk2[j] * self.g.k2[j] + 2.0 * self.lk * self.kd[i][j],
            _ => self.cm[1] * self.g.wk2[j] * self.g.k2[j] + 0.5 * self.lk * self.kd[i][j],
        }
    }
    fn svec(&self, x: &[f64]) -> Vec<[f64; 3]> {
        let n = self.n();
        (0..n).map(|j| local(self.g.k2[j], [x[j], x[n + j], x[2 * n + j]]).0).collect()
    }
    /// right-hand sides K S(X)
    fn map(&self, x: &[f64]) -> Vec<f64> {
        let n = self.n();
        let s = self.svec(x);
        let mut out = vec![0.0; 3 * n];
        for c in 0..3 {
            for i in 0..n {
                out[c * n + i] = (0..n).map(|j| self.kc(c, i, j) * s[j][c]).sum();
            }
        }
        out
    }
    /// the linearized map T = K dS/dX
    fn tmat(&self, x: &[f64]) -> Mat {
        let n = self.n();
        let loc: Vec<[[f64; 3]; 3]> = (0..n).map(|j| local(self.g.k2[j], [x[j], x[n + j], x[2 * n + j]]).1).collect();
        let mut t = vec![vec![0.0; 3 * n]; 3 * n];
        for c in 0..3 {
            for i in 0..n {
                for j in 0..n {
                    let k = self.kc(c, i, j);
                    for e in 0..3 {
                        t[c * n + i][e * n + j] = k * loc[j][c][e];
                    }
                }
            }
        }
        t
    }
    /// Newton on R = X - K S(X), with step halving; returns (X, converged, relative residual)
    fn newton(&self, mut x: Vec<f64>) -> (Vec<f64>, bool, f64) {
        let n3 = 3 * self.n();
        let size = |x: &[f64]| x.iter().map(|v| v.abs()).fold(1e-12, f64::max);
        let resid = |x: &[f64]| -> Vec<f64> {
            let m = self.map(x);
            (0..n3).map(|i| x[i] - m[i]).collect()
        };
        let norm = |r: &[f64]| r.iter().map(|v| v.abs()).fold(0.0, f64::max);
        let mut r = resid(&x);
        for _ in 0..60 {
            let rn = norm(&r);
            if rn <= 1e-13 * size(&x) {
                return (x.clone(), true, rn / size(&x));
            }
            let mut jm = self.tmat(&x);
            for i in 0..n3 {
                for j in 0..n3 {
                    jm[i][j] = -jm[i][j];
                }
                jm[i][i] += 1.0;
            }
            let neg: Vec<f64> = r.iter().map(|v| -v).collect();
            let dx = match lu_solve(jm, neg) {
                Some(d) => d,
                None => return (x.clone(), false, rn / size(&x)),
            };
            let mut step = 1.0;
            let mut ok = false;
            for _ in 0..30 {
                let xt: Vec<f64> = (0..n3).map(|i| x[i] + step * dx[i]).collect();
                let rt = resid(&xt);
                if norm(&rt) < rn || norm(&rt) <= 1e-13 * size(&xt) {
                    x = xt;
                    r = rt;
                    ok = true;
                    break;
                }
                step *= 0.5;
            }
            if !ok {
                return (x.clone(), rn <= 1e-12 * size(&x), rn / size(&x));
            }
        }
        let rn = norm(&r);
        (x.clone(), rn <= 1e-12 * size(&x), rn / size(&x))
    }
    /// the CJT energy at a solution, in units of the cutoff to the fourth
    fn energy(&self, x: &[f64]) -> f64 {
        let n = self.n();
        let mut v = 0.0;
        for j in 0..n {
            let k2 = self.g.k2[j];
            let xs = [x[j], x[n + j], x[2 * n + j]];
            let (p, pv, _) = pder(k2, xs[0], xs[1], xs[2]);
            let half: f64 = (0..3).map(|c| xs[c] * 2.0 * pv[c] / p).sum::<f64>() * 0.5;
            v += self.g.wk2[j] * k2 / (16.0 * PI2) * (-ell(k2, xs[0], xs[1], xs[2]) + half);
        }
        v
    }
    fn at0(&self, x: &[f64]) -> [f64; 3] {
        let n = self.n();
        let s = self.svec(x);
        let fac = [1.0, 2.0, 0.5];
        let mut out = [0.0; 3];
        for c in 0..3 {
            out[c] = (0..n)
                .map(|j| {
                    let wk = self.g.wk2[j] * self.g.k2[j];
                    let z = self.lk * dav(0.0, self.g.k2[j], self.m2z);
                    let k = if c == 0 { self.kappa + z } else { self.cm[c - 1] + fac[c] * z };
                    wk * k * s[j][c]
                })
                .sum();
        }
        out
    }
}

/// Pagels-Stokar F^2 of the pair amplitude (as in masschannel.rs: Delta(p) evaluated off the grid with the plain kernel)
fn f2_ps(g: &LogGrid, kappa: f64, lk: f64, m2z: f64, x: &[f64]) -> f64 {
    let n = g.len();
    let sd: Vec<f64> = (0..n).map(|j| local(g.k2[j], [x[j], x[n + j], x[2 * n + j]]).0[0]).collect();
    let sig_at = |p2: f64| -> f64 { (0..n).map(|j| g.wk2[j] * g.k2[j] * (kappa + lk * dav(p2, g.k2[j], m2z)) * sd[j]).sum() };
    let h: f64 = 1e-4;
    let mut f2 = 0.0;
    for i in 0..n {
        let k2 = g.k2[i];
        let dsig = (sig_at(k2 * h.exp()) - sig_at(k2 * (-h).exp())) / (k2 * (h.exp() - (-h).exp()));
        let xx = x[i] * x[i];
        let dx = 2.0 * x[i] * dsig;
        f2 += g.wk2[i] * k2 * (xx - 0.25 * k2 * dx) / ((k2 + xx) * (k2 + xx));
    }
    f2 / (4.0 * PI2)
}

// ---------------------------------------------------------------------------------------------- one case
#[derive(Clone)]
struct Sol {
    start: usize,
    kind: usize,
    at0: [f64; 3],
    m2z: f64,
    v: f64,
    mu: f64,
    mu_res: f64,
    conv: bool,
    res: f64,
    x: Vec<f64>,
    /// for a start whose Picard state matched an earlier solution: (that start, relative distance at zero momentum)
    reused: Option<(usize, f64)>,
}
const KINDS: [&str; 4] = ["normal", "paired", "mass", "coexistence"];
fn kind_of(a0: &[f64; 3]) -> usize {
    let tol = 1e-9;
    match (a0[0].abs() > tol, a0[1].abs() > tol || a0[2].abs() > tol) {
        (false, false) => 0,
        (true, false) => 1,
        (false, true) => 2,
        (true, true) => 3,
    }
}

/// Damped Picard (factor 1/2) with the zeugon mass refreshed from the Higgs relation every 25 iterations, plain rule.
fn picard(g: &LogGrid, npan: usize, kappa: f64, lam: f64, lk: f64, cm: [f64; 2], mut x: Vec<f64>) -> (Vec<f64>, f64) {
    let n = g.len();
    let mut m2z = 0.0;
    for _ in 0..160 {
        let has_pair = x[..n].iter().any(|v| v.abs() > 1e-9);
        m2z = if has_pair { (2.0 * PI2 * lam * f2_ps(g, kappa, lk, m2z, &x)).max(0.0) } else { 0.0 };
        let pr = Prob::new(g, npan, m2z, false, kappa, lk, cm);
        let mut done = false;
        for _ in 0..25 {
            let m = pr.map(&x);
            let diff = (0..3 * n).map(|i| (m[i] - x[i]).abs()).fold(0.0, f64::max);
            let size = x.iter().map(|v| v.abs()).fold(1e-12, f64::max);
            for i in 0..3 * n {
                x[i] = 0.5 * (x[i] + m[i]);
                if x[i].abs() < 1e-14 {
                    x[i] = 0.0;
                }
            }
            if diff < 1e-7 * size {
                done = true;
                break;
            }
        }
        if done {
            break;
        }
    }
    (x, m2z)
}

/// Newton at fixed M^2 (refined rule) and a secant iteration on M^2 for the Higgs relation M^2 = 2 pi^2 lambda F^2.
fn polish(g: &LogGrid, npan: usize, kappa: f64, lam: f64, lk: f64, cm: [f64; 2], x: Vec<f64>, m2z0: f64, start: usize) -> Sol {
    let n = g.len();
    let solve_at = |m2: f64, xs: &[f64]| -> (Vec<f64>, bool, f64) { Prob::new(g, npan, m2, true, kappa, lk, cm).newton(xs.to_vec()) };
    let higgs = |xs: &[f64], m2: f64| -> f64 { 2.0 * PI2 * lam * f2_ps(g, kappa, lk, m2, xs) - m2 };
    let paired = x[..n].iter().any(|v| v.abs() > 1e-9);
    let (xs, m2z, conv, res) = if paired {
        let (mut xa, _, _) = solve_at(m2z0, &x);
        let mut a = m2z0;
        let mut fa = higgs(&xa, a);
        let mut b = (a + fa).max(1e-14);
        let (mut xb, mut cb, mut rb) = solve_at(b, &xa);
        let mut fb = higgs(&xb, b);
        for _ in 0..40 {
            if (b - a).abs() <= 1e-12 * b.abs().max(1e-300) || fb == 0.0 || fb == fa {
                break;
            }
            let c = (b - fb * (b - a) / (fb - fa)).max(0.0);
            let (xc, cc, rc) = solve_at(c, &xb);
            let fc = higgs(&xc, c);
            xa = xb;
            a = b;
            fa = fb;
            b = c;
            fb = fc;
            xb = xc;
            cb = cc;
            rb = rc;
        }
        let _ = xa;
        // if the pair amplitude has died at the end the vacuum has no zeugon mass: redo at M = 0
        if xb[..n].iter().all(|v| v.abs() <= 1e-9) {
            let (x0, c0, r0) = solve_at(0.0, &xb);
            (x0, 0.0, c0, r0)
        } else {
            let ok = cb && fb.abs() <= 1e-9 * b.max(1e-300);
            (xb, b, ok, rb)
        }
    } else {
        let (x0, c0, r0) = solve_at(0.0, &x);
        (x0, 0.0, c0, r0)
    };
    let pr = Prob::new(g, npan, m2z, true, kappa, lk, cm);
    let at0 = pr.at0(&xs);
    let v = pr.energy(&xs);
    let (mu, mu_res) = top_eig(&pr.tmat(&xs));
    Sol { start, kind: kind_of(&at0), at0, m2z, v, mu, mu_res, conv, res, x: xs, reused: None }
}

/// the starting points (constant profiles) (Delta, m_1, m_2); the last two are the pure mass phase and the normal vacuum
const STARTS: [(f64, f64, f64); 8] = [
    (0.3, 1e-3, 1e-3), // the paired vacuum with small masses: where does the paired vacuum flow?
    (1e-3, 0.3, 0.0),  // the mass phase of species 1 with a small pair amplitude
    (0.1, 0.1, 0.03),  // both at once
    (0.1, 0.3, 0.1),   // large masses with a pair amplitude
    (1e-3, 0.0, 0.3),  // a mass of species 2 with a small pair amplitude
    (0.3, 0.0, 0.0),   // the pure paired vacuum (masses exactly zero stay zero)
    (0.0, 0.3, 0.0),   // the pure mass phase of species 1 (pair amplitude exactly zero stays zero)
    (0.0, 0.0, 0.0),   // the normal vacuum
];
/// two solutions are the same when they have the same kind and their values at zero momentum agree to `tol` of the
/// largest of them (components far below that size, such as a mass of 1e-15 next to one of 0.3, count as equal)
fn same(a: &[f64; 3], ka: usize, b: &[f64; 3], kb: usize, tol: f64) -> bool {
    let sc = (0..3).map(|c| a[c].abs().max(b[c].abs())).fold(1e-12, f64::max);
    ka == kb && (0..3).all(|c| (a[c].abs() - b[c].abs()).abs() <= tol * sc)
}
/// all starts for one (set, gauge); returns every start's solution and the distinct ones ordered by energy
fn case(g: &LogGrid, npan: usize, kappa: f64, lam: f64, gf: f64, cm: [f64; 2]) -> (Vec<Sol>, Vec<Sol>) {
    let n = g.len();
    let lk = gf * lam;
    let mut sols: Vec<Sol> = Vec::new();
    let mut found: Vec<Sol> = Vec::new();
    for (si, &(d, a, b)) in STARTS.iter().enumerate() {
        let mut x0 = vec![d; n];
        x0.extend(vec![a; n]);
        x0.extend(vec![b; n]);
        let (xp, m2p) = picard(g, npan, kappa, lam, lk, cm, x0);
        // if the Picard state is already a found solution (to 1e-3 at zero momentum), reuse its polished form
        let pre = Prob::new(g, npan, m2p, false, kappa, lk, cm);
        let a0 = pre.at0(&xp);
        let k0 = kind_of(&a0);
        if let Some(f) = found.iter().find(|f| same(&f.at0, f.kind, &a0, k0, 1e-3)) {
            let mut s = f.clone();
            let sc = (0..3).map(|c| a0[c].abs().max(f.at0[c].abs())).fold(1e-12, f64::max);
            let dist = (0..3).map(|c| (a0[c].abs() - f.at0[c].abs()).abs()).fold(0.0, f64::max) / sc;
            s.reused = Some((f.start, dist));
            s.start = si;
            sols.push(s);
            continue;
        }
        let s = polish(g, npan, kappa, lam, lk, cm, xp, m2p, si);
        if !found.iter().any(|f| same(&f.at0, f.kind, &s.at0, s.kind, 1e-6)) {
            found.push(s.clone());
        }
        sols.push(s);
    }
    found.sort_by(|a, b| a.v.total_cmp(&b.v));
    (sols, found)
}


// ---------------------------------------------------------------------------------------------- the same-species scan
/// root of f between a and b (f(a) < 0 < f(b)) by bisection, to the relative width tol
fn bisect(f: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64, tol: f64) -> f64 {
    for _ in 0..200 {
        if (b - a).abs() <= tol * b.abs().max(a.abs()) {
            break;
        }
        let m = 0.5 * (a + b);
        if f(m) < 0.0 {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// the three directions in (r_1, r_2) that are scanned: r = t (a, b), t >= 0
const RAYS: [(&str, f64, f64); 3] = [("G_11 only", 1.0, 0.0), ("G_22 only", 0.0, 1.0), ("zeugon ratio r_2 = r_1/4", 1.0, 0.25)];
const GAUGES: [(&str, f64); 2] = [("Feynman", 1.0), ("Landau", 0.75)];
const KAP: f64 = 0.9;
const LAM: f64 = 0.15;

struct RayOut {
    eps0: f64,
    r_stab: f64,
    eps_in: f64,
    eps_out: f64,
    r_en: f64,
    v_pair: f64,
}

/// positive when the mass phase lies below the paired vacuum
fn v_pair_minus(v_pair: f64, v_mass: f64) -> f64 {
    (v_pair - v_mass) / v_pair.abs()
}

/// for one grid, gauge and ray: the paired vacuum of set A (independent of the contact terms, whose kernels act only on
/// the masses, which are zero there), the strength t at which its largest eigenvalue reaches one, and the strength at
/// which the pure mass phase reaches the energy of the paired vacuum
fn scan(g: &LogGrid, npan: usize, gi: usize, ray: usize, paired: &Sol) -> RayOut {
    let lk = GAUGES[gi].1 * LAM;
    let (a, b) = (RAYS[ray].1, RAYS[ray].2);
    let cm_of = |t: f64| [2.0 * KAP * t * a, 2.0 * KAP * t * b];
    let eps = |t: f64| -> f64 { top_eig(&Prob::new(g, npan, paired.m2z, true, KAP, lk, cm_of(t)).tmat(&paired.x)).0 };
    let eps0 = eps(0.0);
    let mut hi = 0.125;
    while eps(hi) < 1.0 && hi < 64.0 {
        hi *= 2.0;
    }
    let r_stab = bisect(&|t| eps(t) - 1.0, 0.0, hi, 1e-9);
    let (eps_in, eps_out) = (eps(0.999 * r_stab), eps(1.001 * r_stab));
    // the pure mass phase (massless zeugon) of the species the ray acts on (species 1 when a > 0)
    let n = g.len();
    let mut x0 = vec![0.0; n];
    x0.extend(vec![if a > 0.0 { 0.3 } else { 0.0 }; n]);
    x0.extend(vec![if a > 0.0 { 0.0 } else { 0.3 }; n]);
    let v_mass = |t: f64| -> f64 {
        let cm = cm_of(t);
        let (xp, m2p) = picard(g, npan, 0.0, LAM, lk, cm, x0.clone());
        polish(g, npan, 0.0, LAM, lk, cm, xp, m2p, 6).v
    };
    let f = |t: f64| v_pair_minus(paired.v, v_mass(t));
    let mut hi = 0.125;
    while f(hi) < 0.0 && hi < 64.0 {
        hi *= 2.0;
    }
    let r_en = if f(hi) < 0.0 { f64::INFINITY } else { bisect(&f, 0.0, hi, 1e-6) };
    RayOut { eps0, r_stab, eps_in, eps_out, r_en, v_pair: paired.v }
}

/// rows (species index 0 or 1, r_dn, r_up) of data/channels/same_species_contact.csv
fn read_csv_named(path: &str) -> Vec<(usize, f64, f64)> {
    fs::read_to_string(path)
        .expect("read channel windows")
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            (f[0].parse::<usize>().expect("species") - 1, f[4].parse().expect("r_dn"), f[5].parse().expect("r_up"))
        })
        .collect()
}

fn main() {
    let t0 = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/samesp", base);
    fs::create_dir_all(&ddir).expect("mkdir");
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note("# samesp (pure Rust): the largest same-species quartic terms G_11 J_1.J_1, G_22 J_2.J_2 that set A tolerates".into());
    rep.note("# units: Euclidean cutoff = 1; set A: kappa 0.9, lambda 0.15; r_i = -G_ii/G_4f; Dirac-mass kernel 2 r_i kappa".into());

    // SS01: normalization of the constant mass kernel
    let g50 = LogGrid::new(-40.0, 50, 8);
    let n = g50.len();
    let c = 0.7;
    let pr = Prob::new(&g50, 50, 0.0, false, 0.0, 0.0, [c, 0.0]);
    let (mu1, _) = top_eig(&pr.tmat(&vec![0.0; 3 * n]));
    let sw: f64 = g50.wk2.iter().sum();
    rep.check("SS01-rs", (mu1 / (c * sw) - 1.0).abs() < 1e-10,
        format!("normalization of the constant Dirac-mass kernel c: with no zeugon and no pair coupling the largest eigenvalue of the linearized mass operator in the normal vacuum is {:.12} = c Int dk^2 = {:.12} (a contact kernel c alone gives a mass for c > 1, as kappa does for the pair)", mu1, c * sw));

    // the paired vacuum of set A on each grid and gauge
    let g40 = LogGrid::new(-40.0, 40, 8);
    let grids: [(&LogGrid, usize); 2] = [(&g50, 50), (&g40, 40)];
    let mut paired: Vec<Vec<Sol>> = Vec::new();
    for &(g, np) in &grids {
        let mut v = Vec::new();
        for gi in 0..2 {
            let lk = GAUGES[gi].1 * LAM;
            let n = g.len();
            let mut x0 = vec![0.3; n];
            x0.extend(vec![0.0; 2 * n]);
            let (xp, m2p) = picard(g, np, KAP, LAM, lk, [0.0, 0.0], x0);
            v.push(polish(g, np, KAP, LAM, lk, [0.0, 0.0], xp, m2p, 5));
        }
        paired.push(v);
    }
    // SS02: the paired vacuum is that of the coexistence program
    let cx = read_csv(&format!("{}/data/coexist/solutions.csv", base));
    let mut e2: f64 = 0.0;
    let mut t2 = Vec::new();
    for gi in 0..2 {
        let p = &paired[0][gi];
        let row = cx.iter().find(|r| r[0] == 400.0 && r[1] == 0.0 && r[2] == GAUGES[gi].1 && r[6] == 1.0).expect("paired row");
        let d = [rel(p.at0[0], row[7]), rel(p.m2z.sqrt(), row[10]), rel(p.v, row[11]), rel(p.mu, row[12])];
        e2 = d.iter().fold(e2, |m, x| m.max(*x));
        t2.push(format!("{}: Sigma(0) {:.6e}, M_zeta {:.6e}, V {:.8e}, eps_all {:.5}", GAUGES[gi].0, p.at0[0], p.m2z.sqrt(), p.v, p.mu));
    }
    rep.check("SS02-rs", e2 < 1e-9 && paired[0].iter().all(|p| p.conv && p.kind == 1),
        format!("the paired vacuum of set A without same-species terms equals that of the coexistence program (data/coexist/solutions.csv; largest relative difference {:.1e}): {}", e2, t2.join("; ")));

    // the scans, in parallel
    let mut jobs = Vec::new();
    for k in 0..2 {
        for gi in 0..2 {
            for ray in 0..3 {
                jobs.push((k, gi, ray));
            }
        }
    }
    let outs: Vec<((usize, usize, usize), RayOut)> = std::thread::scope(|sc| {
        let hs: Vec<_> = jobs
            .iter()
            .map(|&(k, gi, ray)| {
                let (g, np) = grids[k];
                let p = &paired[k][gi];
                sc.spawn(move || ((k, gi, ray), scan(g, np, gi, ray, p)))
            })
            .collect();
        hs.into_iter().map(|h| h.join().expect("scan thread")).collect()
    });
    let get = |k: usize, gi: usize, ray: usize| -> &RayOut { &outs.iter().find(|o| o.0 == (k, gi, ray)).expect("job").1 };

    let mut rows = Vec::new();
    for o in &outs {
        let (k, gi, ray) = o.0;
        rows.push(vec![if k == 0 { 400.0 } else { 320.0 }, GAUGES[gi].1, ray as f64, o.1.r_stab, o.1.r_en, o.1.eps0]);
    }
    csv(&format!("{}/thresholds.csv", ddir), "grid_nodes,gauge_factor,ray(0=G11;1=G22;2=zeugon_ratio),r_stab,r_energy,eps_at_zero", &rows);

    // SS03: the stability thresholds
    let mut ok3 = true;
    let mut t3 = Vec::new();
    for gi in 0..2 {
        for ray in 0..3 {
            let o = get(0, gi, ray);
            ok3 &= o.eps_in < 1.0 && o.eps_out > 1.0 && o.r_stab > 0.0 && (o.eps0 - paired[0][gi].mu).abs() < 1e-9;
            t3.push(format!("{} {}: eps_all {:.4} at t = 0, 1 at t = {:.5} ({:.6} at 0.999 t, {:.6} at 1.001 t)", GAUGES[gi].0, RAYS[ray].0, o.eps0, o.r_stab, o.eps_in, o.eps_out));
        }
    }
    rep.check("SS03-rs", ok3, format!("the paired vacuum of set A stays linearly stable (largest eigenvalue of the linearized map of pair amplitude and both masses, at fixed zeugon mass, below one) along r = t (a, b) up to: {}", t3.join("; ")));

    // SS04: the energy thresholds
    let mut t4 = Vec::new();
    let mut ok4 = true;
    for gi in 0..2 {
        for ray in 0..3 {
            let o = get(0, gi, ray);
            ok4 &= o.r_en > 0.0;
            t4.push(format!("{} {}: the pure mass phase reaches the paired energy {:.6e} at t = {:.5}", GAUGES[gi].0, RAYS[ray].0, o.v_pair, o.r_en));
        }
    }
    rep.check("SS04-rs", ok4, format!("energy order: the pure Dirac-mass phase (massless zeugon) lies above the paired vacuum of set A for t below: {}", t4.join("; ")));

    // SS05: at 0.98 of the smaller threshold of each ray: no coexistence, paired lowest
    let mut t5 = Vec::new();
    let mut ok5 = true;
    let tol_jobs: Vec<(usize, usize, f64)> = (0..2)
        .flat_map(|gi| (0..3).map(move |ray| (gi, ray)))
        .map(|(gi, ray)| {
            let o = get(0, gi, ray);
            (gi, ray, 0.98 * o.r_stab.min(o.r_en))
        })
        .collect();
    let found: Vec<(usize, usize, f64, Vec<Sol>)> = std::thread::scope(|sc| {
        let hs: Vec<_> = tol_jobs
            .iter()
            .map(|&(gi, ray, t)| {
                let g = &g50;
                sc.spawn(move || {
                    let cm = [2.0 * KAP * t * RAYS[ray].1, 2.0 * KAP * t * RAYS[ray].2];
                    (gi, ray, t, case(g, 50, KAP, LAM, GAUGES[gi].1, cm).1)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().expect("case thread")).collect()
    });
    for (gi, ray, t, f) in &found {
        let coex = f.iter().any(|s| s.kind == 3);
        let low = &f[0];
        ok5 &= !coex && low.kind == 1 && low.mu < 1.0 && f.iter().all(|s| s.conv);
        let list: Vec<String> = f.iter().map(|s| format!("{} V {:.4e} (eps {:.3}, eigen-residual {:.0e}, Newton residual {:.0e})", KINDS[s.kind], s.v, s.mu, s.mu_res, s.res)).collect();
        t5.push(format!("{} {} at t = {:.4}: {}", GAUGES[*gi].0, RAYS[*ray].0, t, list.join(", ")));
    }
    rep.check("SS05-rs", ok5, format!("at 0.98 of the smaller of the two thresholds of each ray the eight starts of the coexistence program reach no vacuum with both a pair amplitude and a mass, and the lowest vacuum reached is the paired one, linearly stable: {}", t5.join("; ")));

    // SS06: grid study
    let mut e6: f64 = 0.0;
    for gi in 0..2 {
        for ray in 0..3 {
            let (a, b) = (get(0, gi, ray), get(1, gi, ray));
            e6 = e6.max(rel(a.r_stab, b.r_stab)).max(if a.r_en.is_finite() { rel(a.r_en, b.r_en) } else { 0.0 });
        }
    }
    rep.check("SS06-rs", e6 < 1e-2, format!("grid study: every threshold on 400 against 320 nodes, largest relative change {:.1e} (criterion < 1e-2, fixed before the run)", e6));

    // the tolerable window, combined with the channel windows of CH10 (channels program)
    let chw = read_csv_named(&format!("{}/data/channels/same_species_contact.csv", base));
    let mut w = [(f64::NEG_INFINITY, f64::INFINITY); 2];
    for (sp, dn, up) in &chw {
        w[*sp].0 = w[*sp].0.max(*dn);
        w[*sp].1 = w[*sp].1.min(*up);
    }
    let lim = |ray: usize| -> f64 { (0..2).map(|gi| get(0, gi, ray).r_stab.min(get(0, gi, ray).r_en)).fold(f64::INFINITY, f64::min) };
    let r1max = lim(0).min(w[0].1);
    let r2max = lim(1).min(w[1].1);
    let rzmax = lim(2).min(w[0].1).min(4.0 * w[1].1);
    rep.note(format!("# WINDOW (both gauges): G_11 alone: {:.4} < r_1 < {:.4}; G_22 alone: {:.4} < r_2 < {:.4}; in the zeugon ratio r_2 = r_1/4: r_1 < {:.4} (the zeugon itself has r_1 = 1); lower limits from the pairs of one species (channels program, CH10), upper limits from the smallest of the Dirac-mass threshold (SS03), the energy threshold (SS04) and CH10",
        w[0].0, r1max, w[1].0, r2max, rzmax));
    rep.note(format!("# SUMMARY {} PASS, {} FAIL (every CHECK line of this report); total runtime {:.1} s", rep.npass, rep.nfail, t0.elapsed().as_secs_f64()));
    fs::write(format!("{}/reports/samesp_rust.txt", base), rep.lines.join("\n") + "\n").expect("write report");
    for l in &rep.lines {
        if l.starts_with("CHECK") || l.starts_with("# WINDOW") || l.starts_with("# SUMMARY") {
            println!("{}", l);
        }
    }
}
