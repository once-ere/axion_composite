//! coexist -- PROJECT axion_composite, queue item 4 (first part): can the pair condensate of the two dark-spinor species
//! and dynamical Dirac masses coexist in one vacuum, and which vacuum is lowest when they may?
//!
//! WHY THIS PROGRAM EXISTS
//!   The mass-channel program (masschannel.rs) answers two narrower questions: whether the paired vacuum is stable
//!   against SMALL Dirac masses (a linear test, MC07) and whether the pure Dirac-mass phase of species 1 (no pairing,
//!   massless zeugon) lies below the paired vacuum (MC08).  It does not look for a vacuum in which a finite pair
//!   amplitude Delta(p) and finite dynamical masses m_1(p), m_2(p) are present together.  This program solves the
//!   three coupled CJT gap equations of the rainbow (ladder) truncation for (Delta, m_1, m_2) at finite size, from
//!   eight starting points, finds every stationary vacuum they reach, computes its energy and its stability, and
//!   reports the lowest vacuum of each benchmark set (A: kappa 0.9, lambda 0.15; R: 0.45, 0.30; Z: 0, 0.30) in the
//!   Feynman and the Landau gauge.
//!
//! THE EQUATIONS (the same as in the header of masschannel.rs, here solved at finite size)
//!   With the pair amplitude Delta and Dirac masses m_1, m_2 the fermion determinant per Euclidean momentum k is
//!       P = a^2 - d^2/4 - Delta^2 D^2,   a = k^2 + Delta^2 + (m_1^2 + m_2^2)/2,   d = m_1^2 - m_2^2,   D = m_1 - m_2,
//!   and L = 2 ln(P/k^4) is the one-loop logarithm (relative to the massless value).  The program evaluates P in the
//!   equal form k^4 + k^2 (2 Delta^2 + m_1^2 + m_2^2) + (Delta^2 + m_1 m_2)^2, which has no cancellation; the form above
//!   loses its digits when k^2 and Delta^2 + m_1 m_2 are both small compared with the squared masses.  The rainbow CJT equations are
//!       Delta(p) = Int dk^2 k^2 [kappa + lam_k Dbar(p,k;M^2)] S_D(k),     S_D = (1/8) dL/dDelta = P_Delta/(4P),
//!       m_1(p)   = Int dk^2 k^2 [2 lam_k Dbar(p,k;M^2)]          S_1(k),     S_1 = (1/4) dL/dm_1  = P_1/(2P),
//!       m_2(p)   = Int dk^2 k^2 [(lam_k/2) Dbar(p,k;M^2)]        S_2(k),     S_2 = (1/4) dL/dm_2  = P_2/(2P),
//!   lam_k = lambda (Feynman gauge) or 3 lambda/4 (Landau gauge); Dbar = angular average of 1/((p-k)^2 + M^2); P_X is the
//!   derivative of P with respect to X.  The contact term kappa J_1.J_2 acts only in the pair channel (masschannel.rs,
//!   header).  The value of the CJT functional at a solution is
//!       V = (1/16 pi^2) Int dk^2 k^2 [ -L + (1/2)(Delta L_Delta + m_1 L_1 + m_2 L_2) ],
//!   because the CJT functional is F = Int dmu [-L + X.L_X] - Phi_2(S) (X = (Delta, m_1, m_2), S_c = c_c L_c with
//!   c = (1/8, 1/4, 1/4), Phi_2 = sum_c (1/(2 c_c)) Int dmu S_c (K_c S_c), dmu = dk^2 k^2/(16 pi^2)), whose variation is
//!   delta F = sum_c (1/c_c) Int dmu (X_c - K_c S_c) delta S_c, zero exactly on the gap equations; at a solution
//!   Phi_2 = (1/2) Int dmu X.L_X, which gives V (CX03 checks both statements numerically).
//!
//! THE ZEUGON MASS
//!   The zeugon mass comes from the pair condensate only (a Dirac mass is neutral): M^2 = 2 pi^2 lambda F^2 (the Higgs
//!   relation of the condensation program, with lambda in both gauges), and F^2 is computed with the Pagels-Stokar formula
//!   from Delta alone, as for the pure paired vacuum.  In a vacuum with masses the masses would also change F; that change
//!   is left out (assumption AS-COEXF of the documents).  A vacuum with Delta = 0 has a massless zeugon.
//!
//! STABILITY
//!   A solution is a local minimum of the CJT functional when the largest eigenvalue mu of the linearized map
//!   T = K dS/dX (the derivative of the right-hand sides with respect to (Delta, m_1, m_2), at fixed zeugon mass) is below
//!   one, as in MC07 of masschannel.rs.  This is a linear test, at fixed zeugon mass, within the ansatz (Delta, m_1, m_2).  At a paired solution (m = 0) T is block diagonal and its mass block is the MC07
//!   operator, so mu = max(mu_pair, mu_mass).
//!
//! QUADRATURE
//!   Grid t = ln k^2 in [-40, 0], 50 panels of 8 Gauss-Legendre nodes (the production grid of the condensation program).
//!   The kernel Dbar has a kink at k = p (massless zeugon) or a peak of width about M (massive zeugon); every row is
//!   integrated with product integration on the panel of p and its two neighbours (cuts at t_p +- h 2^-m, m = 0..14,
//!   Lagrange interpolation of the smooth factor) and the matrix is then symmetrized, as in twoloop.rs.  The plain rule
//!   of masschannel.rs is used for the regression CX02 and for the first (Picard) iterations from each start.  The grid
//!   study CX07 repeats everything on 40 panels.
//!
//! CHECKS
//!   CX01 the derivatives P_X, P_XY of the closed form equal finite differences, and the pure limits hold;
//!   CX02 regression with the plain rule: the paired CJT vacuum (Sigma(0), V), the stability eigenvalue of its mass
//!        block (MC07) and the pure mass phase (m(0), V) of masschannel.rs are reproduced;
//!   CX03 at every solution the functional F above equals the energy formula and is stationary along the solution's own
//!        direction;
//!   CX04 every polished solve converged (Newton residual below 1e-12 of the size of the solution, Higgs relation to 1e-9);
//!        a start whose Picard state matches an earlier solution to 1e-3 is listed with that solution and marked;
//!   CX05 every distinct solution, with its kind (normal, paired, mass, coexistence), energy and stability;
//!   CX06 the lowest vacuum of each set and gauge, resolved against the grid change;
//!   CX07 grid study: every quantity on 400 nodes against 320 nodes (criterion < 1e-2, fixed before the run).
//! OUTPUT: reports/coexist_rust.txt; data/coexist/solutions.csv with the columns
//!   grid_nodes, set_index (0 = A, 1 = R, 2 = Z), gauge_factor (1 Feynman, 0.75 Landau), kappa, lambda, start, kind
//!   (0 normal, 1 paired, 2 mass, 3 coexistence), Delta0, m1_0, m2_0, Mzeta, V, mu, converged.
//! RUN: cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin coexist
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
/// the form of masschannel.rs, a^2 - d^2/4 - Delta^2 D^2, used only to check pder (CX01) where it is accurate
fn p_document(k2: f64, d: f64, m1: f64, m2: f64) -> f64 {
    let a = k2 + d * d + 0.5 * (m1 * m1 + m2 * m2);
    let dd = m1 * m1 - m2 * m2;
    a * a - 0.25 * dd * dd - d * d * (m1 - m2) * (m1 - m2)
}
/// L = 2 ln(P/k^4) without cancellation
fn ell(k2: f64, d: f64, m1: f64, m2: f64) -> f64 {
    let q = d * d + m1 * m2;
    2.0 * ((2.0 * d * d + m1 * m1 + m2 * m2) / k2 + (q / k2) * (q / k2)).ln_1p()
}
/// S_c = CS[c] * dL/dX_c / 2 ... precisely S_D = (1/8) L_D = P_D/(4P), S_1 = (1/4) L_1 = P_1/(2P), S_2 = P_2/(2P)
const CS: [f64; 3] = [0.25, 0.5, 0.5];
/// the factor c_c with S_c = c_c L_c (L_c = 2 P_c/P): 1/8, 1/4, 1/4
const CL: [f64; 3] = [0.125, 0.25, 0.25];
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
}
impl<'a> Prob<'a> {
    fn new(g: &'a LogGrid, npan: usize, m2z: f64, refine: bool, kappa: f64, lk: f64) -> Self {
        Prob { g, kd: kernel(g, npan, m2z, refine), m2z, kappa, lk }
    }
    fn n(&self) -> usize {
        self.g.len()
    }
    /// coupling matrix of channel c (0 pair, 1 mass of species 1, 2 mass of species 2), entry (i, j)
    fn kc(&self, c: usize, i: usize, j: usize) -> f64 {
        match c {
            0 => self.kappa * self.g.wk2[j] * self.g.k2[j] + self.lk * self.kd[i][j],
            1 => 2.0 * self.lk * self.kd[i][j],
            _ => 0.5 * self.lk * self.kd[i][j],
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
    /// the CJT functional F(X) = Int dmu[-L + X.L_X] - Phi_2(S(X)) at any X (stationary on the gap equations)
    fn functional(&self, x: &[f64]) -> f64 {
        let n = self.n();
        let st = self.svec(x);
        let mut f = 0.0;
        for j in 0..n {
            let k2 = self.g.k2[j];
            let xs = [x[j], x[n + j], x[2 * n + j]];
            let (p, pv, _) = pder(k2, xs[0], xs[1], xs[2]);
            let tr: f64 = (0..3).map(|c| xs[c] * 2.0 * pv[c] / p).sum();
            f += self.g.wk2[j] * k2 * (-ell(k2, xs[0], xs[1], xs[2]) + tr);
        }
        for c in 0..3 {
            let ks: Vec<f64> = (0..n).map(|i| (0..n).map(|j| self.kc(c, i, j) * st[j][c]).sum()).collect();
            let q: f64 = (0..n).map(|i| self.g.wk2[i] * self.g.k2[i] * st[i][c] * ks[i]).sum();
            f -= q / (2.0 * CL[c]);
        }
        f / (16.0 * PI2)
    }
    /// the values at zero momentum (the right-hand sides at p = 0)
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
                    let k = if c == 0 { self.kappa + z } else { fac[c] * z };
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
fn picard(g: &LogGrid, npan: usize, kappa: f64, lam: f64, lk: f64, mut x: Vec<f64>) -> (Vec<f64>, f64) {
    let n = g.len();
    let mut m2z = 0.0;
    for _ in 0..160 {
        let has_pair = x[..n].iter().any(|v| v.abs() > 1e-9);
        m2z = if has_pair { (2.0 * PI2 * lam * f2_ps(g, kappa, lk, m2z, &x)).max(0.0) } else { 0.0 };
        let pr = Prob::new(g, npan, m2z, false, kappa, lk);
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
fn polish(g: &LogGrid, npan: usize, kappa: f64, lam: f64, lk: f64, x: Vec<f64>, m2z0: f64, start: usize) -> Sol {
    let n = g.len();
    let solve_at = |m2: f64, xs: &[f64]| -> (Vec<f64>, bool, f64) { Prob::new(g, npan, m2, true, kappa, lk).newton(xs.to_vec()) };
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
    let pr = Prob::new(g, npan, m2z, true, kappa, lk);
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
fn case(g: &LogGrid, npan: usize, kappa: f64, lam: f64, gf: f64) -> (Vec<Sol>, Vec<Sol>) {
    let n = g.len();
    let lk = gf * lam;
    let mut sols: Vec<Sol> = Vec::new();
    let mut found: Vec<Sol> = Vec::new();
    for (si, &(d, a, b)) in STARTS.iter().enumerate() {
        let mut x0 = vec![d; n];
        x0.extend(vec![a; n]);
        x0.extend(vec![b; n]);
        let (xp, m2p) = picard(g, npan, kappa, lam, lk, x0);
        // if the Picard state is already a found solution (to 1e-3 at zero momentum), reuse its polished form
        let pre = Prob::new(g, npan, m2p, false, kappa, lk);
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
        let s = polish(g, npan, kappa, lam, lk, xp, m2p, si);
        if !found.iter().any(|f| same(&f.at0, f.kind, &s.at0, s.kind, 1e-6)) {
            found.push(s.clone());
        }
        sols.push(s);
    }
    found.sort_by(|a, b| a.v.total_cmp(&b.v));
    (sols, found)
}

// ---------------------------------------------------------------------------------------------- run on one grid
struct RunOut {
    rep: Report,
    rows: Vec<Vec<f64>>,
    all: Vec<(usize, usize, Vec<Sol>)>,
    conv: bool,
}
const SETS: [(&str, f64, f64); 3] = [("A", 0.9, 0.15), ("R", 0.45, 0.30), ("Z", 0.0, 0.30)];
const GAUGES: [(&str, f64); 2] = [("Feynman", 1.0), ("Landau", 0.75)];

fn run(npan: usize, results: Vec<(usize, usize, (Vec<Sol>, Vec<Sol>))>) -> RunOut {
    let nn = npan * 8;
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note(format!("# grid: t = ln k^2 in [-40, 0], {} panels of 8 Gauss-Legendre nodes, {} nodes", npan, nn));
    let mut rows = Vec::new();
    let mut conv = true;
    let mut all = Vec::new();
    for (si, gi, (sols, found)) in results {
        for s in &sols {
            conv &= s.conv;
            rep.note(format!(
                "SOLUTION set {} {:7} start {}: {:11} Delta(0) = {:.6e}, m1(0) = {:.6e}, m2(0) = {:.6e}, M_zeta = {:.5e}, V = {:.8e}, mu = {:.5} (eigen-residual {:.1e}), converged {} (residual {:.1e}){}",
                SETS[si].0, GAUGES[gi].0, s.start, KINDS[s.kind], s.at0[0], s.at0[1], s.at0[2], s.m2z.sqrt(), s.v, s.mu, s.mu_res, s.conv, s.res,
                match s.reused {
                    Some((k, d)) => format!("; not polished: its Picard state is within {:.1e} (relative, at zero momentum) of the solution of start {}, whose values are listed", d, k),
                    None => String::new(),
                }
            ));
            rows.push(vec![nn as f64, si as f64, GAUGES[gi].1, SETS[si].1, SETS[si].2, s.start as f64, s.kind as f64, s.at0[0], s.at0[1], s.at0[2], s.m2z.sqrt(), s.v, s.mu, if s.conv { 1.0 } else { 0.0 }]);
        }
        all.push((si, gi, found));
    }
    RunOut { rep, rows, all, conv }
}

fn main() {
    let t0 = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/coexist", base);
    fs::create_dir_all(&ddir).expect("mkdir");
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note("# coexist (pure Rust): the pair amplitude Delta(p) and the Dirac masses m_1(p), m_2(p) solved together (CJT, rainbow)".into());
    rep.note("# units: Euclidean cutoff = 1; lambda = ladder coupling of the pair channel; kappa = contact coupling".into());

    // ------------------------------------------------ the twelve cases (3 sets x 2 gauges x 2 grids), in parallel
    let g50 = LogGrid::new(-40.0, 50, 8);
    let g40 = LogGrid::new(-40.0, 40, 8);
    let mut res50 = Vec::new();
    let mut res40 = Vec::new();
    std::thread::scope(|sc| {
        let mut hs = Vec::new();
        for (npan, g) in [(50usize, &g50), (40usize, &g40)] {
            for si in 0..3 {
                for gi in 0..2 {
                    hs.push(sc.spawn(move || (npan, si, gi, case(g, npan, SETS[si].1, SETS[si].2, GAUGES[gi].1))));
                }
            }
        }
        for h in hs {
            let (npan, si, gi, r) = h.join().expect("thread");
            if npan == 50 {
                res50.push((si, gi, r));
            } else {
                res40.push((si, gi, r));
            }
        }
    });
    let fine = run(50, res50);
    let coarse = run(40, res40);

    // ------------------------------------------------ CX01 the closed-form derivatives
    let mut e01: f64 = 0.0;
    for &(k2, d, m1, m2) in &[(0.3, 0.2, 0.1, 0.05), (1e-3, 0.05, 0.2, -0.1), (0.7, 0.0, 0.3, 0.3), (0.02, 0.4, 0.0, 0.0), (0.5, 0.1, -0.2, 0.4)] {
        let (p, pv, h) = pder(k2, d, m1, m2);
        // the size of the polynomial P and of its derivatives at this point (errors are measured against it)
        let sz = pv.iter().map(|v| v.abs()).chain(h.iter().flat_map(|r| r.iter().map(|v| v.abs()))).fold(p.abs(), f64::max);
        let xs = [d, m1, m2];
        let hh = 1e-5;
        for a in 0..3 {
            let mut up = xs;
            let mut dn = xs;
            up[a] += hh;
            dn[a] -= hh;
            let fd = (pder(k2, up[0], up[1], up[2]).0 - pder(k2, dn[0], dn[1], dn[2]).0) / (2.0 * hh);
            e01 = e01.max((fd - pv[a]).abs() / sz);
            let gu = pder(k2, up[0], up[1], up[2]).1;
            let gd = pder(k2, dn[0], dn[1], dn[2]).1;
            for b in 0..3 {
                e01 = e01.max(((gu[b] - gd[b]) / (2.0 * hh) - h[a][b]).abs() / sz);
            }
        }
        e01 = e01.max((ell(k2, d, m1, m2) - 2.0 * (p / (k2 * k2)).ln()).abs());
        e01 = e01.max((p_document(k2, d, m1, m2) - p).abs() / sz);
    }
    let (sp, _) = local(0.3, [0.2, 0.0, 0.0]);
    let (sm, _) = local(0.3, [0.0, 0.25, 0.0]);
    let lim = rel(sp[0], 0.2 / (0.3 + 0.04)).max(rel(sm[1], 0.25 / (0.3 + 0.0625))).max(sp[1].abs()).max(sm[0].abs());
    rep.check("CX01-rs", e01 < 1e-8 && lim < 1e-14,
        format!("P(k^2; Delta, m_1, m_2) in the form without cancellation equals the form of masschannel.rs where both are accurate, its closed-form first and second derivatives equal central finite differences (max deviation {:.1e} of the size of P and its derivatives at the point), L = 2 ln(P/k^4), and the pure limits S_D = Delta/(k^2+Delta^2), S_1 = m_1/(k^2+m_1^2) hold ({:.1e})", e01, lim));

    // ------------------------------------------------ CX02 regression with the plain rule against masschannel.rs
    let bg = read_csv(&format!("{}/data/masschannel/backgrounds.csv", base));
    let ps = read_csv(&format!("{}/data/masschannel/paired_stability.csv", base));
    let mp = read_csv(&format!("{}/data/masschannel/mass_phase.csv", base));
    let n = g50.len();
    let mut e02: f64 = 0.0;
    let mut t02 = Vec::new();
    for (si, &(sname, kap, lam)) in SETS.iter().enumerate() {
        for &(gname, gf) in &GAUGES {
            let row = bg.iter().find(|r| r[0] as usize == si && (r[1] - gf).abs() < 1e-12).expect("background");
            let (sig0, mz, v) = (row[4], row[5], row[6]);
            if sig0 <= 0.0 {
                continue;
            }
            let pr = Prob::new(&g50, 50, mz * mz, false, kap, gf * lam);
            let mut xp = vec![sig0; n];
            xp.extend(vec![0.0; 2 * n]);
            for _ in 0..4000 {
                let m = pr.map(&xp);
                let diff = (0..n).map(|i| (m[i] - xp[i]).abs()).fold(0.0, f64::max);
                xp = m;
                if diff < 1e-10 * sig0 {
                    break;
                }
            }
            let (xs, _, _) = pr.newton(xp);
            let a0 = pr.at0(&xs);
            let vv = pr.energy(&xs);
            let tm = pr.tmat(&xs);
            let tb: Mat = (0..2 * n).map(|i| (0..2 * n).map(|j| tm[n + i][n + j]).collect()).collect();
            let (mu, _) = top_eig(&tb);
            let mu_ref = ps.iter().find(|r| r[0] as usize == si && (r[1] - gf).abs() < 1e-12 && r[2] == 0.0).map(|r| r[5]).unwrap_or(f64::NAN);
            e02 = e02.max(rel(a0[0], sig0)).max(rel(vv, v)).max(rel(mu, mu_ref));
            t02.push(format!("set {} {} paired: Sigma(0) {:.6e} (masschannel {:.6e}), V {:.6e} ({:.6e}), mu_mass {:.6} ({:.6})", sname, gname, a0[0], sig0, vv, v, mu, mu_ref));
        }
    }
    for r in &mp {
        let (lam, gf, m0d, vd) = (r[0], r[1], r[2], r[3]);
        let pr = Prob::new(&g50, 50, 0.0, false, 0.0, gf * lam);
        let mut xp = vec![0.0; n];
        xp.extend(vec![0.3; n]);
        xp.extend(vec![0.0; n]);
        for _ in 0..200000 {
            let m = pr.map(&xp);
            let diff = (0..3 * n).map(|i| (m[i] - xp[i]).abs()).fold(0.0, f64::max);
            let mx = m.iter().map(|v| v.abs()).fold(0.0, f64::max);
            xp = m;
            if mx < 1e-13 {
                xp = vec![0.0; 3 * n];
                break;
            }
            if diff < 1e-12 * mx {
                break;
            }
        }
        let a0 = pr.at0(&xp);
        let vv = pr.energy(&xp);
        let d = if m0d > 0.0 { rel(a0[1], m0d).max(rel(vv, vd)) } else { a0[1].abs().max(vv.abs()) };
        e02 = e02.max(d);
        t02.push(format!("mass phase lambda {:.2}, gauge factor {:.2}: m(0) {:.6e} (masschannel {:.6e}), V {:.6e} ({:.6e})", lam, gf, a0[1], m0d, vv, vd));
    }
    rep.check("CX02-rs", e02 < 1e-6,
        format!("with the plain rule of masschannel.rs this program reproduces its paired CJT vacua, the stability eigenvalue of their mass block (MC07) and its pure mass phases (MC08): {}; max relative deviation {:.1e}", t02.join("; "), e02));

    // ------------------------------------------------ CX03 the functional at the solutions
    let mut e03: f64 = 0.0;
    let mut e03v: f64 = 0.0;
    for (si, gi, d) in &fine.all {
        for s in d {
            if s.kind == 0 {
                continue;
            }
            let pr = Prob::new(&g50, 50, s.m2z, true, SETS[*si].1, GAUGES[*gi].1 * SETS[*si].2);
            let fun = |t: f64| -> f64 { let xt: Vec<f64> = s.x.iter().map(|v| v * t).collect(); pr.functional(&xt) };
            let e = 1e-3;
            let (fp, fm, f0) = (fun(1.0 + e), fun(1.0 - e), fun(1.0));
            let slope = (fp - fm) / (2.0 * e);
            let curv = (fp - 2.0 * f0 + fm).abs() / (e * e);
            e03 = e03.max(slope.abs() / curv.max(1e-300));
            e03v = e03v.max(rel(f0, s.v));
        }
    }
    rep.check("CX03-rs", e03 < 1e-6 && e03v < 1e-10,
        format!("at every solution with a condensate the CJT functional F = Int dmu[-L + X.L_X] - Phi_2(S) equals the energy formula Int dmu[-L + (1/2) X.L_X] (max relative difference {:.1e}) and is stationary along the solution's own direction X -> t X (slope at t = 1 relative to the curvature: {:.1e})", e03v, e03));

    // ------------------------------------------------ CX04 convergence
    rep.check("CX04-rs", fine.conv && coarse.conv,
        format!("every polished solve converged (Newton residual below 1e-12 of the size of the solution, Higgs relation to 1e-9); a start whose damped Picard state lies within 1e-3 of an earlier solution is not polished again and is listed with that solution (its SOLUTION line says so): production grid {}, coarse grid {}", fine.conv, coarse.conv));

    // ------------------------------------------------ CX05 the solutions
    let mut t05 = Vec::new();
    let mut coex_any = false;
    let mut a_coex = false;
    for (si, gi, d) in &fine.all {
        let parts: Vec<String> = d
            .iter()
            .map(|s| {
                if s.kind == 3 {
                    coex_any = true;
                    if *si == 0 {
                        a_coex = true;
                    }
                }
                format!("{} V {:.4e} (mu {:.3}, {})", KINDS[s.kind], s.v, s.mu, if s.mu < 1.0 { "a minimum" } else { "not a minimum" })
            })
            .collect();
        t05.push(format!("set {} {}: {}", SETS[*si].0, GAUGES[*gi].0, parts.join(", ")));
    }
    rep.check("CX05-rs", fine.conv,
        format!("distinct stationary vacua reached from the eight starts, ordered by energy: {}; a coexistence vacuum was found for set A: {}; for any set: {}", t05.join("; "), a_coex, coex_any));

    // ------------------------------------------------ CX06 the lowest vacuum, resolved against the grid change
    let mut ok06 = true;
    let mut t06 = Vec::new();
    for (si, gi, d) in &fine.all {
        let dc = &coarse.all.iter().find(|x| x.0 == *si && x.1 == *gi).unwrap().2;
        let (lo, lc) = (&d[0], &dc[0]);
        let margin = if d.len() > 1 { d[1].v - d[0].v } else { f64::INFINITY };
        let spread = (lo.v - lc.v).abs();
        let ok = lo.kind == lc.kind && margin > 10.0 * spread && lo.mu < 1.0;
        ok06 &= ok;
        t06.push(format!("set {} {}: lowest {} (Delta(0) {:.4e}, m1(0) {:.4e}, m2(0) {:.4e}, V {:.6e}, mu {:.3}); coarse grid: {}; margin {:.2e}, grid spread {:.1e}{}",
            SETS[*si].0, GAUGES[*gi].0, KINDS[lo.kind], lo.at0[0], lo.at0[1], lo.at0[2], lo.v, lo.mu, KINDS[lc.kind], margin, spread, if ok { "" } else { " NOT RESOLVED" }));
    }
    rep.check("CX06-rs", ok06,
        format!("the lowest vacuum of each set and gauge is the same on both grids, is a local minimum (mu < 1), and its energy margin to the next vacuum exceeds 10 times the change of its energy between the grids: {}", t06.join("; ")));

    // ------------------------------------------------ CX07 grid study
    let mut worst: f64 = 0.0;
    let mut t07 = Vec::new();
    for (si, gi, d) in &fine.all {
        let dc = &coarse.all.iter().find(|x| x.0 == *si && x.1 == *gi).unwrap().2;
        for s in d {
            if s.kind == 0 {
                continue;
            }
            match dc.iter().find(|c| c.kind == s.kind) {
                Some(c) => {
                    let mut r: f64 = rel(c.v, s.v);
                    for q in 0..3 {
                        if s.at0[q].abs() > 1e-9 {
                            r = r.max(rel(c.at0[q], s.at0[q]));
                        }
                    }
                    worst = worst.max(r);
                    t07.push(format!("{} {} {} {:.1e}", SETS[*si].0, &GAUGES[*gi].0[..1], KINDS[s.kind], r));
                }
                None => {
                    worst = worst.max(1.0);
                    t07.push(format!("{} {} {} MISSING on the coarse grid", SETS[*si].0, &GAUGES[*gi].0[..1], KINDS[s.kind]));
                }
            }
        }
    }
    rep.check("CX07-rs", worst < 1e-2,
        format!("grid study: every vacuum on 400 nodes against 320 nodes, largest relative change of V and of the values at zero momentum (criterion < 1e-2, fixed before the run): {}; largest {:.1e}", t07.join(", "), worst));

    let mut rows = fine.rows.clone();
    rows.extend(coarse.rows.clone());
    csv(&format!("{}/solutions.csv", ddir), "grid_nodes,set_index(0=A;1=R;2=Z),gauge_factor,kappa,lambda,start,kind(0=normal;1=paired;2=mass;3=coexistence),Delta0,m1_0,m2_0,Mzeta,V,mu,converged", &rows);

    let mut text = rep.lines.join("\n");
    text.push_str("\n# ---------------- the solution of every start on the production grid (400 nodes)\n");
    text.push_str(&fine.rep.lines.join("\n"));
    text.push_str("\n# ---------------- the solution of every start on the coarser grid of the grid study (320 nodes)\n");
    text.push_str(&coarse.rep.lines.join("\n"));
    let summary = format!("# SUMMARY {} PASS, {} FAIL (every CHECK line of this report); total runtime {:.1} s", rep.npass, rep.nfail, t0.elapsed().as_secs_f64());
    text.push_str(&format!("\n{}\n", summary));
    println!("{}", summary);
    fs::write(format!("{}/reports/coexist_rust.txt", base), text).expect("write report");
}
