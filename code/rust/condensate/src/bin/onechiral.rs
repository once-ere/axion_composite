//! onechiral -- PROJECT axion_composite, queue item 4 (third part): does a vacuum in which only ONE chirality pairs
//! (Delta_LL != 0, Delta_RR = 0) compete with the parity-symmetric paired vacuum of set A?
//!
//! WHY THIS PROGRAM EXISTS
//!   The pair condensate of the model has a left-handed part Delta_LL (two left-handed Weyl fields, one of each species)
//!   and a right-handed part Delta_RR; the paired vacuum of set A has both, with equal moduli (the Lorentz scalar 0+).
//!   A vacuum with Delta_LL alone would break parity and leave no axion (comparison document, Section 7); whether it lies
//!   above the symmetric vacuum was NOT COMPUTED.  This program computes it within V_CJT, in the ladder truncation.
//!
//! WHY THE SECTORS SEPARATE (checked in code/python/onechiral_check.py)
//!   With zero bare and dynamical Dirac masses, the propagator of a massless fermion and the vertices of the zeugon and
//!   of the contact term J_1.J_2 (both products of vector currents) keep the chirality of every line.  The left-handed
//!   and right-handed sectors are then two copies of one problem: the Nambu-Gorkov determinant is the product of the
//!   determinants of the sectors, each the square root of the two-sector one, and the gap equation of Delta_LL does not
//!   contain Delta_RR.  The sectors are coupled only through the zeugon mass: the Higgs relation
//!   M^2 = 2 pi^2 lambda F^2 sums the decay constants of the condensates that the zeugon couples to, both with charge 1,
//!   so F^2 of the one-chirality vacuum is half the two-sector Pagels-Stokar formula at the same profile.
//!   Hence, with the functions of the coexistence program (masses zero):
//!     symmetric vacuum:      gap equation of the pair, M^2 = 2 pi^2 lambda F^2[Sigma],      V = V_2[Sigma];
//!     one-chirality vacuum:  the same gap equation,    M^2 = 2 pi^2 lambda F^2[Sigma] / 2,  V = V_2[Sigma] / 2,
//!   where V_2 is the two-sector energy formula of the coexistence program; the unpaired sector adds zero.
//!
//! STABILITY (linear, at fixed zeugon mass, as in Sections 7.2 and 7.4 of the condensation document)
//!   * one-chirality vacuum against a small Delta_RR: the pair operator of the normal sector at the zeugon mass of the
//!     one-chirality vacuum (F^2 depends on Delta_RR only at second order);
//!   * one-chirality vacuum within its own sector: the pair operator at its solution;
//!   * symmetric vacuum against Delta_LL - Delta_RR (unequal moduli): F^2 is unchanged at first order, so the pair
//!     operator at its solution at fixed M.
//!   Instability towards a Dirac mass (which joins L and R) is NOT tested here.
//!
//! CHECKS
//!   OC01 both sectors paired reproduce the paired vacuum of the coexistence program;
//!   OC02 the one-chirality vacuum exists in both gauges and solves its Higgs relation;
//!   OC03 energy order: V(symmetric) < V(one chirality) < 0;
//!   OC04 the one-chirality vacuum is unstable towards Delta_RR, the symmetric one stable against Delta_LL - Delta_RR;
//!   OC05 grid study 400 against 320 nodes (criterion < 1e-4, fixed before the run).
//! OUTPUT: reports/onechiral_rust.txt; data/onechiral/vacua.csv (grid_nodes, gauge_factor, sectors_paired, sigma0,
//!   m_zeta, V, eps_pair_block, eps_rr_at_zero).
//! RUN: cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin onechiral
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

// ---------------------------------------------------------------------------------------------- the one-chirality vacuum
const GAUGES: [(&str, f64); 2] = [("Feynman", 1.0), ("Landau", 0.75)];
const KAP: f64 = 0.9;
const LAM: f64 = 0.15;

/// one paired solution of the gap equation of one chiral sector, with the zeugon mass from the Higgs relation
/// M^2 = 2 pi^2 lambda (h F^2), where F^2 is the Pagels-Stokar constant of the two-sector (parity-symmetric) formula and
/// h = 1 (both sectors pair) or 1/2 (one sector pairs)
struct Pv {
    x: Vec<f64>,
    m2z: f64,
    conv: bool,
    higgs_res: f64,
    newton_res: f64,
}
fn paired(g: &LogGrid, npan: usize, lk: f64, h: f64) -> Pv {
    let n = g.len();
    let mut x = vec![0.3; n];
    x.extend(vec![0.0; 2 * n]);
    // damped Picard with the zeugon mass refreshed every 25 iterations
    let mut m2z = 0.0;
    for _ in 0..160 {
        m2z = (2.0 * PI2 * LAM * h * f2_ps(g, KAP, lk, m2z, &x)).max(0.0);
        let pr = Prob::new(g, npan, m2z, false, KAP, lk, [0.0, 0.0]);
        let mut done = false;
        for _ in 0..25 {
            let m = pr.map(&x);
            let diff = (0..n).map(|i| (m[i] - x[i]).abs()).fold(0.0, f64::max);
            let size = x[..n].iter().map(|v| v.abs()).fold(1e-12, f64::max);
            for i in 0..n {
                x[i] = 0.5 * (x[i] + m[i]);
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
    // Newton at fixed M^2 on the refined rule, secant on M^2 for the Higgs relation
    let solve_at = |m2: f64, xs: &[f64]| -> (Vec<f64>, bool, f64) { Prob::new(g, npan, m2, true, KAP, lk, [0.0, 0.0]).newton(xs.to_vec()) };
    let higgs = |xs: &[f64], m2: f64| -> f64 { 2.0 * PI2 * LAM * h * f2_ps(g, KAP, lk, m2, xs) - m2 };
    let (xa, _, _) = solve_at(m2z, &x);
    let mut a = m2z;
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
        a = b;
        fa = fb;
        b = c;
        fb = fc;
        xb = xc;
        cb = cc;
        rb = rc;
    }
    Pv { conv: cb && fb.abs() <= 1e-9 * b, higgs_res: fb.abs() / b, newton_res: rb, x: xb, m2z: b }
}

/// largest eigenvalue of the pair block (rows and columns of the pair amplitude) of the linearized map
fn pair_eig(pr: &Prob, x: &[f64]) -> f64 {
    let n = pr.n();
    let t = pr.tmat(x);
    let tp: Mat = (0..n).map(|i| t[i][..n].to_vec()).collect();
    top_eig(&tp).0
}

struct Out {
    sym: Pv,
    one: Pv,
    v_sym: f64,
    v_one: f64,
    s0_sym: f64,
    s0_one: f64,
    eps_sym_pair: f64,
    eps_one_pair: f64,
    eps_one_rr: f64,
}
fn run(g: &LogGrid, npan: usize, gi: usize) -> Out {
    let lk = GAUGES[gi].1 * LAM;
    let n = g.len();
    let sym = paired(g, npan, lk, 1.0);
    let one = paired(g, npan, lk, 0.5);
    let ps = Prob::new(g, npan, sym.m2z, true, KAP, lk, [0.0, 0.0]);
    let po = Prob::new(g, npan, one.m2z, true, KAP, lk, [0.0, 0.0]);
    Out {
        v_sym: ps.energy(&sym.x),
        // one sector pairs, the other is normal (energy zero relative to the normal vacuum): half the two-sector formula
        v_one: 0.5 * po.energy(&one.x),
        s0_sym: ps.at0(&sym.x)[0],
        s0_one: po.at0(&one.x)[0],
        // the mode Delta_LL - Delta_RR of the symmetric vacuum leaves F^2, hence M, unchanged to first order: its
        // eigenvalue is that of the pair block at fixed M
        eps_sym_pair: pair_eig(&ps, &sym.x),
        eps_one_pair: pair_eig(&po, &one.x),
        // a small Delta_RR in the one-chirality vacuum: the pair block of the normal sector at the zeugon mass M_one
        eps_one_rr: pair_eig(&po, &vec![0.0; 3 * n]),
        sym,
        one,
    }
}

fn main() {
    let t0 = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/onechiral", base);
    fs::create_dir_all(&ddir).expect("mkdir");
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note("# onechiral (pure Rust): the vacuum in which only one chirality pairs (Delta_LL != 0, Delta_RR = 0), set A, within V_CJT".into());
    rep.note("# units: Euclidean cutoff = 1; set A: kappa 0.9, lambda 0.15; energies relative to the normal vacuum".into());
    let g50 = LogGrid::new(-40.0, 50, 8);
    let g40 = LogGrid::new(-40.0, 40, 8);
    let grids: [(&LogGrid, usize); 2] = [(&g50, 50), (&g40, 40)];
    let outs: Vec<((usize, usize), Out)> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..2)
            .flat_map(|k| (0..2).map(move |gi| (k, gi)))
            .map(|(k, gi)| {
                let (g, np) = grids[k];
                sc.spawn(move || ((k, gi), run(g, np, gi)))
            })
            .collect();
        hs.into_iter().map(|h| h.join().expect("thread")).collect()
    });
    let get = |k: usize, gi: usize| -> &Out { &outs.iter().find(|o| o.0 == (k, gi)).expect("job").1 };
    let mut rows = Vec::new();
    for ((k, gi), o) in &outs {
        let nodes = if *k == 0 { 400.0 } else { 320.0 };
        rows.push(vec![nodes, GAUGES[*gi].1, 2.0, o.s0_sym, o.sym.m2z.sqrt(), o.v_sym, o.eps_sym_pair, f64::NAN]);
        rows.push(vec![nodes, GAUGES[*gi].1, 1.0, o.s0_one, o.one.m2z.sqrt(), o.v_one, o.eps_one_pair, o.eps_one_rr]);
    }
    csv(&format!("{}/vacua.csv", ddir), "grid_nodes,gauge_factor,sectors_paired(2=both;1=one),sigma0,m_zeta,V,eps_pair_block,eps_rr_at_zero", &rows);

    // OC01: h = 1 reproduces the paired vacuum of the coexistence program
    let cx = read_csv(&format!("{}/data/coexist/solutions.csv", base));
    let mut e1: f64 = 0.0;
    let mut t1 = Vec::new();
    for gi in 0..2 {
        let o = get(0, gi);
        let row = cx.iter().find(|r| r[0] == 400.0 && r[1] == 0.0 && r[2] == GAUGES[gi].1 && r[6] == 1.0).expect("paired row");
        for d in [rel(o.s0_sym, row[7]), rel(o.sym.m2z.sqrt(), row[10]), rel(o.v_sym, row[11])] {
            e1 = e1.max(d);
        }
        t1.push(format!("{}: Sigma(0) {:.6e}, M_zeta {:.6e}, V {:.8e}", GAUGES[gi].0, o.s0_sym, o.sym.m2z.sqrt(), o.v_sym));
    }
    rep.check("OC01-rs", e1 < 1e-9, format!("both chiral sectors paired (h = 1) reproduce the paired vacuum of the coexistence program (largest relative difference {:.1e}): {}", e1, t1.join("; ")));

    // OC02: the one-chirality vacuum exists and solves its Higgs relation
    let mut ok2 = true;
    let mut t2 = Vec::new();
    for gi in 0..2 {
        let o = get(0, gi);
        ok2 &= o.one.conv && o.sym.conv && o.s0_one > 1e-6;
        t2.push(format!("{}: Sigma_LL(0) {:.6e} (symmetric {:.6e}), M_zeta {:.6e} (symmetric {:.6e}); Higgs residual {:.0e}, Newton residual {:.0e}",
            GAUGES[gi].0, o.s0_one, o.s0_sym, o.one.m2z.sqrt(), o.sym.m2z.sqrt(), o.one.higgs_res, o.one.newton_res));
    }
    rep.check("OC02-rs", ok2, format!("a vacuum with one chiral sector paired exists in both gauges; its zeugon mass comes from the Higgs relation with half the decay constant squared, and it is solved to the stated residuals: {}", t2.join("; ")));

    // OC03: energy order
    let mut ok3 = true;
    let mut t3 = Vec::new();
    for gi in 0..2 {
        let o = get(0, gi);
        ok3 &= o.v_one > o.v_sym && o.v_one < 0.0;
        t3.push(format!("{}: V(one) {:.8e}, V(both) {:.8e}, ratio {:.4}", GAUGES[gi].0, o.v_one, o.v_sym, o.v_one / o.v_sym));
    }
    rep.check("OC03-rs", ok3, format!("energy order within V_CJT: the one-chirality vacuum lies below the normal vacuum and above the parity-symmetric paired vacuum in both gauges: {}", t3.join("; ")));

    // OC04: stability
    let mut ok4 = true;
    let mut t4 = Vec::new();
    for gi in 0..2 {
        let o = get(0, gi);
        ok4 &= o.eps_one_rr > 1.0 && o.eps_sym_pair < 1.0 && o.eps_one_pair < 1.0;
        t4.push(format!("{}: one-chirality vacuum against a small Delta_RR {:.5}, within its own sector {:.5}; symmetric vacuum against Delta_LL - Delta_RR {:.5}",
            GAUGES[gi].0, o.eps_one_rr, o.eps_one_pair, o.eps_sym_pair));
    }
    rep.check("OC04-rs", ok4, format!("linear stability (largest eigenvalue of the pair block at fixed zeugon mass; below one stable): the one-chirality vacuum is unstable towards pairing the other chirality, so it is a saddle point, while the parity-symmetric vacuum is stable against making the two chiral amplitudes unequal: {}", t4.join("; ")));

    // OC05: grid study
    let mut e5: f64 = 0.0;
    for gi in 0..2 {
        let (a, b) = (get(0, gi), get(1, gi));
        for (p, q) in [(a.v_one, b.v_one), (a.s0_one, b.s0_one), (a.one.m2z, b.one.m2z), (a.eps_one_rr, b.eps_one_rr)] {
            e5 = e5.max(rel(p, q));
        }
    }
    rep.check("OC05-rs", e5 < 1e-4, format!("grid study: the one-chirality values on 400 against 320 nodes, largest relative change {:.1e} (criterion < 1e-4, fixed before the run)", e5));

    rep.note(format!("# SUMMARY {} PASS, {} FAIL (every CHECK line of this report); total runtime {:.1} s", rep.npass, rep.nfail, t0.elapsed().as_secs_f64()));
    fs::write(format!("{}/reports/onechiral_rust.txt", base), rep.lines.join("\n") + "\n").expect("write report");
    for l in &rep.lines {
        println!("{}", l);
    }
}
