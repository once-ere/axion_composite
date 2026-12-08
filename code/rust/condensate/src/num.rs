//! num.rs -- numerical tools of the program `condensate` (standard library only, no external crate):
//!   * `Cx`, a complex number, and dense complex matrices `CMat`;
//!   * `jacobi_eigenvalues`: eigenvalues of a real symmetric matrix by cyclic Jacobi rotations;
//!   * `hermitian_eigenvalues`: eigenvalues of a complex Hermitian matrix H = A + iB, from the real
//!     symmetric matrix [[A, -B], [B, A]] of twice the size (each eigenvalue of H appears twice there);
//!   * `gauss_legendre`: nodes and weights of Gauss-Legendre quadrature on [-1, 1] (Newton iteration);
//!   * `LogGrid`: a composite Gauss-Legendre grid in t = ln(k^2) on [t0, 0]; every integral over the
//!     Euclidean momentum k uses the cutoff k^2 <= 1 (the cutoff Lambda is the unit of energy).
#![allow(dead_code)]

use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cx {
    pub re: f64,
    pub im: f64,
}
impl Cx {
    pub const fn new(re: f64, im: f64) -> Self {
        Cx { re, im }
    }
    pub fn conj(self) -> Self {
        Cx::new(self.re, -self.im)
    }
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    pub fn scale(self, s: f64) -> Self {
        Cx::new(self.re * s, self.im * s)
    }
    pub fn expi(theta: f64) -> Self {
        Cx::new(theta.cos(), theta.sin())
    }
}
impl Add for Cx {
    type Output = Cx;
    fn add(self, o: Cx) -> Cx {
        Cx::new(self.re + o.re, self.im + o.im)
    }
}
impl Sub for Cx {
    type Output = Cx;
    fn sub(self, o: Cx) -> Cx {
        Cx::new(self.re - o.re, self.im - o.im)
    }
}
impl Mul for Cx {
    type Output = Cx;
    fn mul(self, o: Cx) -> Cx {
        Cx::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Neg for Cx {
    type Output = Cx;
    fn neg(self) -> Cx {
        Cx::new(-self.re, -self.im)
    }
}
pub const ZERO: Cx = Cx::new(0.0, 0.0);
pub const ONE: Cx = Cx::new(1.0, 0.0);
pub const I: Cx = Cx::new(0.0, 1.0);

/// A dense complex matrix (row-major, n x n).
pub type CMat = Vec<Vec<Cx>>;

pub fn czeros(n: usize) -> CMat {
    vec![vec![ZERO; n]; n]
}
pub fn cmul(a: &CMat, b: &CMat) -> CMat {
    let n = a.len();
    let mut c = czeros(n);
    for i in 0..n {
        for k in 0..n {
            let aik = a[i][k];
            if aik.re == 0.0 && aik.im == 0.0 {
                continue;
            }
            for j in 0..n {
                c[i][j] = c[i][j] + aik * b[k][j];
            }
        }
    }
    c
}
pub fn ctrans(a: &CMat) -> CMat {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| a[j][i]).collect()).collect()
}
pub fn cdag(a: &CMat) -> CMat {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| a[j][i].conj()).collect()).collect()
}
pub fn cmaxdiff(a: &CMat, b: &CMat) -> f64 {
    let mut m: f64 = 0.0;
    for i in 0..a.len() {
        for j in 0..a.len() {
            m = m.max((a[i][j] - b[i][j]).abs());
        }
    }
    m
}

/// Eigenvalues of a real symmetric matrix (cyclic Jacobi rotations until the off-diagonal norm is
/// below 1e-14 times the Frobenius norm).  Returned in increasing order.
pub fn jacobi_eigenvalues(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    let frob: f64 = a.iter().flatten().map(|x| x * x).sum::<f64>().sqrt().max(1e-300);
    for _sweep in 0..100 {
        let mut off = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off.sqrt() < 1e-14 * frob {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                // rotation that annihilates a[p][q] (Golub & Van Loan, Algorithm 8.5.2 conventions)
                let tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    ev.sort_by(|x, y| x.partial_cmp(y).unwrap());
    ev
}

/// Eigenvalues of a complex Hermitian matrix (each returned once, in increasing order).
pub fn hermitian_eigenvalues(h: &CMat) -> Vec<f64> {
    let n = h.len();
    let mut r = vec![vec![0.0; 2 * n]; 2 * n];
    for i in 0..n {
        for j in 0..n {
            r[i][j] = h[i][j].re;
            r[i + n][j + n] = h[i][j].re;
            r[i][j + n] = -h[i][j].im;
            r[i + n][j] = h[i][j].im;
        }
    }
    let ev = jacobi_eigenvalues(r);
    ev.iter().step_by(2).cloned().collect()
}

/// Gauss-Legendre nodes and weights on [-1, 1] (n points).
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        for _ in 0..200 {
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * z * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            let dp = n as f64 * (z * p1 - p0) / (z * z - 1.0);
            let dz = p1 / dp;
            z -= dz;
            if dz.abs() < 1e-15 {
                break;
            }
        }
        let (mut q0, mut q1) = (1.0, z);
        for k in 2..=n {
            let q2 = ((2 * k - 1) as f64 * z * q1 - (k - 1) as f64 * q0) / k as f64;
            q0 = q1;
            q1 = q2;
        }
        let dq = n as f64 * (z * q1 - q0) / (z * z - 1.0);
        x[i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * dq * dq);
    }
    (x, w)
}

/// Composite Gauss-Legendre grid in t = ln k^2 on [t0, 0]: `npan` panels of `nper` points each.
/// For each node: `k2` = e^t and `wk2` = the weight of the measure d(k^2) = k^2 dt.
pub struct LogGrid {
    pub k2: Vec<f64>,
    pub wk2: Vec<f64>,
}
impl LogGrid {
    pub fn new(t0: f64, npan: usize, nper: usize) -> Self {
        let (x, w) = gauss_legendre(nper);
        let mut k2 = Vec::new();
        let mut wk2 = Vec::new();
        let h = -t0 / npan as f64;
        for p in 0..npan {
            let a = t0 + p as f64 * h;
            for i in 0..nper {
                let t = a + 0.5 * h * (x[i] + 1.0);
                let kk = t.exp();
                k2.push(kk);
                wk2.push(0.5 * h * w[i] * kk);
            }
        }
        LogGrid { k2, wk2 }
    }
    pub fn len(&self) -> usize {
        self.k2.len()
    }
    /// The integral of f(k^2) d(k^2) over [e^{t0}, 1].
    pub fn int<F: Fn(f64) -> f64>(&self, f: F) -> f64 {
        self.k2.iter().zip(self.wk2.iter()).map(|(&k, &w)| w * f(k)).sum()
    }
}
