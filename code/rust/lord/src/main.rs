//! lord -- PROJECT axion_composite, Stage 5: program checks of every equation of Section 4 of
//! E. A. Lord, "General relativity from gauge invariance", Proc. Camb. Phil. Soc. 69 (1971) 423,
//! against Lord's own definitions; checks of the relations of his Section 1 that the Stage 5
//! document uses and of the statements of his Section 2 on the free fields of spin 1 and spin 2;
//! and checks of the association of Lord's group SL(2,C) with the SL(2,C) of the unit
//! bi-quaternions of the project.
//!
//! METHOD.  Every field is a polynomial in the coordinates x^0, x^1, x^2, x^3 with random
//! coefficients (fixed seed).  A field is stored as a "jet": its Taylor coefficients at the point
//! x = 0 up to the total degree DEG = 4.  Sums, products, inverses (by the finite geometric series,
//! which is exact for jets) and derivatives of jets are exact up to rounding, except that each
//! derivative makes the coefficients of the highest remaining degree unreliable.  So a relation
//! between fields and their derivatives is tested on the Taylor coefficients that are still exact
//! (at x = 0 at least), and a relation without derivatives on all coefficients.  A relation that
//! holds is printed PASS with its largest residual (rounding level, below 1e-9).  An equation that,
//! as printed, does not follow from Lord's definitions is reported by a check that asserts BOTH
//! the zero residual of the corrected form AND the non-zero residual (above 1e-3) of the printed
//! form; PASS then means "the finding is confirmed".
//!
//! NOTATION (Lord's symbols, written in ASCII in the comments and in the report).
//!   sigma^a(x)    Hermitian 2x2 matrix fields; eps = [[0,1],[-1,0]];
//!   sigmabar^a    = -eps (sigma^a)^T eps                                       (Lord's (4.3))
//!   gamma^a       = [[0, sigma^a],[sigmabar^a, 0]]                              (4.5)
//!   gamma^{ab}    = (1/2)(gamma^a gamma^b - gamma^b gamma^a)
//!   eta           = diag(1,-1,-1,-1), for frame indices a, b, c, e, f and for coordinate indices
//!   d_a           = h_a^mu d/dx^mu, Lord's derivations (4.6); h_a^mu his reference vectors (4.33)
//!   S(x)          unimodular 2x2 (the gauge group (4.30)); diag(S, (S^dag)^-1) its 4x4 form (4.1)
//!   L(x), Lambda  spin matrix and constant Lorentz matrix of (4.8), (4.10), (4.12)
//!   Gamma_a       spinor connection (4.13); a_abc its components, Gamma_a = (1/2) g a_abc gamma^{bc} (4.15)
//!   C_ba^e        frame connection (4.17)-(4.20); Gamma_{mu nu}^rho affine connection (4.37)
//!   T_{mu nu}^rho torsion (4.44); R_{mu nu rho}^sigma curvature (4.46)
//! The array conventions of the program are stated where the arrays are built.
//!
//! Run:    cargo run --release --manifest-path code/rust/Cargo.toml -p lord
//! Output: reports/lord_rust.txt (one line "CHECK <id>-rs PASS|FAIL <text>" per check).
#![allow(non_snake_case)]

use std::fmt::Write as _;
use std::ops::{Add, Mul, Neg, Sub};
use std::sync::OnceLock;

// ======================================================================================
// Complex numbers (no external crate is used)
// ======================================================================================
#[derive(Clone, Copy, Debug, PartialEq)]
struct Cx {
    re: f64,
    im: f64,
}
impl Cx {
    const fn new(re: f64, im: f64) -> Self {
        Cx { re, im }
    }
    fn r(x: f64) -> Self {
        Cx::new(x, 0.0)
    }
    fn conj(self) -> Self {
        Cx::new(self.re, -self.im)
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn inv(self) -> Self {
        let d = self.re * self.re + self.im * self.im;
        Cx::new(self.re / d, -self.im / d)
    }
    /// principal square root
    fn sqrt(self) -> Self {
        let m = self.abs();
        let re = ((m + self.re) / 2.0).max(0.0).sqrt();
        let im = ((m - self.re) / 2.0).max(0.0).sqrt();
        Cx::new(re, if self.im < 0.0 { -im } else { im })
    }
    /// multiply by a real number
    fn scale_r(self, x: f64) -> Cx {
        Cx::new(self.re * x, self.im * x)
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
const Z: Cx = Cx::new(0.0, 0.0);
const O: Cx = Cx::new(1.0, 0.0);
const I: Cx = Cx::new(0.0, 1.0);
/// the frame (and Minkowski) metric eta = diag(1,-1,-1,-1)
const ETA: [f64; 4] = [1.0, -1.0, -1.0, -1.0];

// ======================================================================================
// Jets: truncated Taylor series in the four coordinates, total degree <= DEG
// ======================================================================================
const DEG: usize = 4;

struct Tab {
    nmon: usize,                        // number of monomials of degree <= DEG (70)
    deg: Vec<usize>,                    // total degree of each monomial
    idx: Vec<usize>,                    // monomial index from its exponents (base-5 key)
    mul: Vec<(usize, usize, usize)>,    // (i, j, k): monomial i times monomial j = monomial k
    der: Vec<Vec<(usize, usize, f64)>>, // der[mu]: (i, k, f): d/dx^mu of monomial i = f * monomial k
}
fn key(e: &[usize; 4]) -> usize {
    ((e[0] * 5 + e[1]) * 5 + e[2]) * 5 + e[3]
}
fn tab() -> &'static Tab {
    static T: OnceLock<Tab> = OnceLock::new();
    T.get_or_init(|| {
        let mut exps: Vec<[usize; 4]> = Vec::new();
        for d in 0..=DEG {
            for e0 in 0..=d {
                for e1 in 0..=(d - e0) {
                    for e2 in 0..=(d - e0 - e1) {
                        exps.push([e0, e1, e2, d - e0 - e1 - e2]);
                    }
                }
            }
        }
        let mut idx = vec![usize::MAX; 625];
        for (k, e) in exps.iter().enumerate() {
            idx[key(e)] = k;
        }
        let mut mul = Vec::new();
        for (i, a) in exps.iter().enumerate() {
            for (j, b) in exps.iter().enumerate() {
                let s = [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]];
                if s.iter().sum::<usize>() <= DEG {
                    mul.push((i, j, idx[key(&s)]));
                }
            }
        }
        let mut der = vec![Vec::new(); 4];
        for (mu, dm) in der.iter_mut().enumerate() {
            for (i, a) in exps.iter().enumerate() {
                if a[mu] > 0 {
                    let mut b = *a;
                    b[mu] -= 1;
                    dm.push((i, idx[key(&b)], a[mu] as f64));
                }
            }
        }
        let deg = exps.iter().map(|e| e.iter().sum()).collect();
        Tab { nmon: exps.len(), deg, idx, mul, der }
    })
}

/// A scalar field near x = 0, by its Taylor coefficients.
#[derive(Clone, Debug)]
struct Jet {
    c: Vec<Cx>,
}
impl Jet {
    fn zero() -> Jet {
        Jet { c: vec![Z; tab().nmon] }
    }
    fn cst(z: Cx) -> Jet {
        let mut j = Jet::zero();
        j.c[0] = z;
        j
    }
    fn re(x: f64) -> Jet {
        Jet::cst(Cx::r(x))
    }
    /// the coordinate function x^mu
    fn var(mu: usize) -> Jet {
        let mut e = [0usize; 4];
        e[mu] = 1;
        let mut j = Jet::zero();
        j.c[tab().idx[key(&e)]] = O;
        j
    }
    fn scale(&self, z: Cx) -> Jet {
        Jet { c: self.c.iter().map(|&x| x * z).collect() }
    }
    fn sr(&self, x: f64) -> Jet {
        self.scale(Cx::r(x))
    }
    fn conj(&self) -> Jet {
        Jet { c: self.c.iter().map(|x| x.conj()).collect() }
    }
    /// partial derivative d/dx^mu
    fn d(&self, mu: usize) -> Jet {
        let mut r = Jet::zero();
        for &(i, k, f) in &tab().der[mu] {
            r.c[k] = r.c[k] + self.c[i] * Cx::r(f);
        }
        r
    }
    /// value at x = 0
    fn v(&self) -> Cx {
        self.c[0]
    }
    /// largest modulus of the coefficients of degree <= k
    fn nrm(&self, k: usize) -> f64 {
        let t = tab();
        let mut m: f64 = 0.0;
        for (i, x) in self.c.iter().enumerate() {
            if t.deg[i] <= k {
                m = m.max(x.abs());
            }
        }
        m
    }
}
impl<'a> Add<&'a Jet> for &'a Jet {
    type Output = Jet;
    fn add(self, o: &Jet) -> Jet {
        Jet { c: self.c.iter().zip(&o.c).map(|(&a, &b)| a + b).collect() }
    }
}
impl<'a> Sub<&'a Jet> for &'a Jet {
    type Output = Jet;
    fn sub(self, o: &Jet) -> Jet {
        Jet { c: self.c.iter().zip(&o.c).map(|(&a, &b)| a - b).collect() }
    }
}
impl<'a> Mul<&'a Jet> for &'a Jet {
    type Output = Jet;
    fn mul(self, o: &Jet) -> Jet {
        let mut r = Jet::zero();
        for &(i, j, k) in &tab().mul {
            let a = self.c[i];
            if a.re != 0.0 || a.im != 0.0 {
                r.c[k] = r.c[k] + a * o.c[j];
            }
        }
        r
    }
}
impl Neg for &Jet {
    type Output = Jet;
    fn neg(self) -> Jet {
        self.scale(-O)
    }
}

// ======================================================================================
// Matrices of jets (n rows, m columns, row-major)
// ======================================================================================
#[derive(Clone, Debug)]
struct JM {
    n: usize,
    m: usize,
    e: Vec<Jet>,
}
impl JM {
    fn zeros(n: usize, m: usize) -> JM {
        JM { n, m, e: vec![Jet::zero(); n * m] }
    }
    fn ident(n: usize) -> JM {
        let mut r = JM::zeros(n, n);
        for i in 0..n {
            r.e[i * n + i] = Jet::re(1.0);
        }
        r
    }
    /// a constant matrix from numbers (row-major)
    fn cst(n: usize, m: usize, v: &[Cx]) -> JM {
        JM { n, m, e: v.iter().map(|&z| Jet::cst(z)).collect() }
    }
    fn at(&self, i: usize, j: usize) -> &Jet {
        &self.e[i * self.m + j]
    }
    fn set(&mut self, i: usize, j: usize, x: Jet) {
        let m = self.m;
        self.e[i * m + j] = x;
    }
    fn mul(&self, o: &JM) -> JM {
        assert_eq!(self.m, o.n);
        let mut r = JM::zeros(self.n, o.m);
        for i in 0..self.n {
            for j in 0..o.m {
                let mut s = Jet::zero();
                for k in 0..self.m {
                    s = &s + &(self.at(i, k) * o.at(k, j));
                }
                r.set(i, j, s);
            }
        }
        r
    }
    fn add(&self, o: &JM) -> JM {
        JM { n: self.n, m: self.m, e: self.e.iter().zip(&o.e).map(|(a, b)| a + b).collect() }
    }
    fn sub(&self, o: &JM) -> JM {
        JM { n: self.n, m: self.m, e: self.e.iter().zip(&o.e).map(|(a, b)| a - b).collect() }
    }
    fn scale(&self, z: Cx) -> JM {
        JM { n: self.n, m: self.m, e: self.e.iter().map(|a| a.scale(z)).collect() }
    }
    fn sr(&self, x: f64) -> JM {
        self.scale(Cx::r(x))
    }
    /// multiply every entry by the scalar field f
    fn sj(&self, f: &Jet) -> JM {
        JM { n: self.n, m: self.m, e: self.e.iter().map(|a| a * f).collect() }
    }
    fn conj(&self) -> JM {
        JM { n: self.n, m: self.m, e: self.e.iter().map(|a| a.conj()).collect() }
    }
    fn t(&self) -> JM {
        let mut r = JM::zeros(self.m, self.n);
        for i in 0..self.n {
            for j in 0..self.m {
                r.set(j, i, self.at(i, j).clone());
            }
        }
        r
    }
    fn dag(&self) -> JM {
        self.t().conj()
    }
    fn trace(&self) -> Jet {
        let mut s = Jet::zero();
        for i in 0..self.n {
            s = &s + self.at(i, i);
        }
        s
    }
    fn d(&self, mu: usize) -> JM {
        JM { n: self.n, m: self.m, e: self.e.iter().map(|a| a.d(mu)).collect() }
    }
    fn val(&self) -> Vec<Cx> {
        self.e.iter().map(|a| a.v()).collect()
    }
    fn comm(&self, o: &JM) -> JM {
        self.mul(o).sub(&o.mul(self))
    }
    /// largest modulus of all Taylor coefficients of degree <= k of all entries
    fn nrm(&self, k: usize) -> f64 {
        self.e.iter().map(|a| a.nrm(k)).fold(0.0, f64::max)
    }
    /// inverse: (M0 + N)^-1 = sum_k (-M0^-1 N)^k M0^-1, exact for jets (N has no constant part)
    fn inv(&self) -> JM {
        let n = self.n;
        let m0i = cinv(&self.val(), n);
        let m0i_j = JM::cst(n, n, &m0i);
        let mut nn = self.clone();
        for x in nn.e.iter_mut() {
            x.c[0] = Z;
        }
        let p = m0i_j.mul(&nn).scale(-O);
        let mut term = m0i_j.clone();
        let mut sum = m0i_j.clone();
        for _ in 0..DEG {
            term = p.mul(&term);
            sum = sum.add(&term);
        }
        sum
    }
    /// 4x4 matrix from four 2x2 blocks [[a, b],[c, d]]
    fn blk(a: &JM, b: &JM, c: &JM, d: &JM) -> JM {
        let mut r = JM::zeros(4, 4);
        for i in 0..2 {
            for j in 0..2 {
                r.set(i, j, a.at(i, j).clone());
                r.set(i, j + 2, b.at(i, j).clone());
                r.set(i + 2, j, c.at(i, j).clone());
                r.set(i + 2, j + 2, d.at(i, j).clone());
            }
        }
        r
    }
    fn det2(&self) -> Jet {
        &(self.at(0, 0) * self.at(1, 1)) - &(self.at(0, 1) * self.at(1, 0))
    }
}

/// numeric inverse of an n x n complex matrix (Gauss-Jordan elimination, partial pivoting)
fn cinv(a: &[Cx], n: usize) -> Vec<Cx> {
    let mut m: Vec<Cx> = a.to_vec();
    let mut r = vec![Z; n * n];
    for i in 0..n {
        r[i * n + i] = O;
    }
    for col in 0..n {
        let mut piv = col;
        for row in col..n {
            if m[row * n + col].abs() > m[piv * n + col].abs() {
                piv = row;
            }
        }
        for k in 0..n {
            m.swap(col * n + k, piv * n + k);
            r.swap(col * n + k, piv * n + k);
        }
        let d = m[col * n + col].inv();
        for k in 0..n {
            m[col * n + k] = m[col * n + k] * d;
            r[col * n + k] = r[col * n + k] * d;
        }
        for row in 0..n {
            if row != col {
                let f = m[row * n + col];
                for k in 0..n {
                    m[row * n + k] = m[row * n + k] - f * m[col * n + k];
                    r[row * n + k] = r[row * n + k] - f * r[col * n + k];
                }
            }
        }
    }
    r
}
/// numeric determinant of a 4x4 complex matrix (Gaussian elimination, partial pivoting)
fn det4(a: &[Cx]) -> Cx {
    let mut a = a.to_vec();
    let mut det = O;
    for col in 0..4 {
        let mut piv = col;
        for r in col..4 {
            if a[r * 4 + col].abs() > a[piv * 4 + col].abs() {
                piv = r;
            }
        }
        if piv != col {
            for k in 0..4 {
                a.swap(col * 4 + k, piv * 4 + k);
            }
            det = -det;
        }
        det = det * a[col * 4 + col];
        let d = a[col * 4 + col].inv();
        for r in (col + 1)..4 {
            let f = a[r * 4 + col] * d;
            for k in 0..4 {
                a[r * 4 + k] = a[r * 4 + k] - f * a[col * 4 + k];
            }
        }
    }
    det
}
/// values at x = 0 of a 4x4 array of jets, row-major
fn val44(m: &[Vec<Jet>]) -> Vec<Cx> {
    m.iter().flat_map(|r| r.iter().map(|x| x.v())).collect()
}

// ======================================================================================
// Random numbers (xorshift64*, fixed seed) and random polynomial fields
// ======================================================================================
struct Rng(u64);
impl Rng {
    /// uniform in [-1, 1)
    fn u(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        let x = self.0.wrapping_mul(0x2545_F491_4F6C_DD1D);
        ((x >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
    }
    fn c(&mut self) -> Cx {
        Cx::new(self.u(), self.u())
    }
}
/// random complex polynomial field of degree <= dmax; coefficient size amp/(1+degree)
fn rpc(rng: &mut Rng, amp: f64, dmax: usize) -> Jet {
    let t = tab();
    let mut j = Jet::zero();
    for i in 0..t.nmon {
        if t.deg[i] <= dmax {
            j.c[i] = rng.c().scale_r(amp / (1.0 + t.deg[i] as f64));
        }
    }
    j
}
/// random real polynomial field of degree <= dmax
fn rpr(rng: &mut Rng, amp: f64, dmax: usize) -> Jet {
    let t = tab();
    let mut j = Jet::zero();
    for i in 0..t.nmon {
        if t.deg[i] <= dmax {
            j.c[i] = Cx::r(rng.u() * amp / (1.0 + t.deg[i] as f64));
        }
    }
    j
}

// ======================================================================================
// Constant matrices of Lord's Section 1 (identical to the project's chiral basis)
// ======================================================================================
fn pauli() -> Vec<JM> {
    vec![
        JM::cst(2, 2, &[O, Z, Z, O]),
        JM::cst(2, 2, &[Z, O, O, Z]),
        JM::cst(2, 2, &[Z, -I, I, Z]),
        JM::cst(2, 2, &[O, Z, Z, -O]),
    ]
}
fn eps2() -> JM {
    JM::cst(2, 2, &[Z, O, -O, Z])
}
/// sigmabar = -eps sigma^T eps  (Lord's (1.2), (4.3))
fn bar(s: &JM) -> JM {
    let e = eps2();
    e.mul(&s.t()).mul(&e).scale(-O)
}
/// gamma = [[0, sigma],[sigmabar, 0]]  (Lord's (1.9), (4.5))
fn gam(s: &JM, sb: &JM) -> JM {
    let z = JM::zeros(2, 2);
    JM::blk(&z, s, sb, &z)
}
/// 4x4 spinor matrix diag(S, (S^dag)^-1) of a unimodular 2x2 S  (Lord's (1.22), (4.1), (4.10))
fn ss4(s: &JM) -> JM {
    let z = JM::zeros(2, 2);
    JM::blk(s, &z, &z, &s.dag().inv())
}
/// unimodular 2x2 field S = [[1,p],[0,1]] [[1,0],[q,1]] [[1,r],[0,1]] (no square root is needed)
fn unimod(p: &Jet, q: &Jet, r: &Jet) -> JM {
    let one = Jet::re(1.0);
    let z = Jet::zero();
    let u1 = JM { n: 2, m: 2, e: vec![one.clone(), p.clone(), z.clone(), one.clone()] };
    let l1 = JM { n: 2, m: 2, e: vec![one.clone(), z.clone(), q.clone(), one.clone()] };
    let u2 = JM { n: 2, m: 2, e: vec![one.clone(), r.clone(), z, one] };
    u1.mul(&l1).mul(&u2)
}
/// Levi-Civita symbol with eps_{0123} = +1 (lower indices)
fn levi(i: usize, j: usize, k: usize, l: usize) -> f64 {
    let p = [i, j, k, l];
    for a in 0..4 {
        for b in (a + 1)..4 {
            if p[a] == p[b] {
                return 0.0;
            }
        }
    }
    let mut s = 1.0;
    for a in 0..4 {
        for b in (a + 1)..4 {
            if p[a] > p[b] {
                s = -s;
            }
        }
    }
    s
}

// ======================================================================================
// The geometric objects of Lord's Section 4, built from random polynomial data
// ======================================================================================
struct Geo {
    h: Vec<Vec<Jet>>,       // h[a][mu] = h_a^mu (reference vectors; here d_a = h_a^mu d_mu, so Y = 0)
    hi: Vec<Vec<Jet>>,      // hi[mu][a] = h_mu^a (inverse: sum_mu h[a][mu] hi[mu][b] = delta_ab)
    s: JM,                  // S(x), unimodular 2x2
    gu: Vec<JM>,            // gamma^a(x), 4x4
    gd: Vec<JM>,            // gamma_a(x) = eta_aa gamma^a(x)
    gbu: Vec<Vec<JM>>,      // gamma^{ab}(x)
    gbd: Vec<Vec<JM>>,      // gamma_{ab}(x)
    aa: Vec<Vec<Vec<Jet>>>, // aa[a][b][c] = a_abc (all indices lower), antisymmetric in b, c
    gsp: Vec<JM>,           // Gamma_a = k g a_abc gamma^{bc}, k = 1/2 as printed in (4.15)
    c: Vec<Vec<Vec<Jet>>>,  // c[b][a][e] = C_ba^e (e upper), solved from (4.19)
    ga: Vec<Vec<Vec<Jet>>>, // ga[mu][nu][rho] = Gamma_{mu nu}^rho from (4.37)
    gsg: Vec<JM>,           // Gamma_mu = h_mu^a Gamma_a (spinor connection, coordinate index)
    gup: Vec<Vec<Jet>>,     // g^{mu nu} (4.34)
    gdn: Vec<Vec<Jet>>,     // g_{mu nu}
}

/// d_a f = h_a^mu d f / d x^mu
fn da(h: &[Vec<Jet>], a: usize, f: &Jet) -> Jet {
    let mut s = Jet::zero();
    for mu in 0..4 {
        s = &s + &(&h[a][mu] * &f.d(mu));
    }
    s
}
fn da_m(h: &[Vec<Jet>], a: usize, m: &JM) -> JM {
    JM { n: m.n, m: m.m, e: m.e.iter().map(|x| da(h, a, x)).collect() }
}
/// inverse of a 4x4 matrix of jets given as nested vectors
fn inv44(h: &[Vec<Jet>]) -> Vec<Vec<Jet>> {
    let mut m = JM::zeros(4, 4);
    for i in 0..4 {
        for j in 0..4 {
            m.set(i, j, h[i][j].clone());
        }
    }
    let mi = m.inv();
    (0..4).map(|i| (0..4).map(|j| mi.at(i, j).clone()).collect()).collect()
}
/// gamma matrices from Hermitian sigma fields: (gamma^a, gamma_a, gamma^{ab}, gamma_{ab})
fn gammas(sig: &[JM]) -> (Vec<JM>, Vec<JM>, Vec<Vec<JM>>, Vec<Vec<JM>>) {
    let gu: Vec<JM> = sig.iter().map(|s| gam(s, &bar(s))).collect();
    let gd: Vec<JM> = (0..4).map(|a| gu[a].sr(ETA[a])).collect();
    let gbu: Vec<Vec<JM>> = (0..4)
        .map(|a| (0..4).map(|b| gu[a].mul(&gu[b]).sub(&gu[b].mul(&gu[a])).sr(0.5)).collect())
        .collect();
    let gbd: Vec<Vec<JM>> =
        (0..4).map(|a| (0..4).map(|b| gbu[a][b].sr(ETA[a] * ETA[b])).collect()).collect();
    (gu, gd, gbu, gbd)
}
/// spinor connection Gamma_a = k g a_abc gamma^{bc}
fn spin_conn(aa: &[Vec<Vec<Jet>>], gbu: &[Vec<JM>], k: f64, g: f64) -> Vec<JM> {
    (0..4)
        .map(|a| {
            let mut s = JM::zeros(4, 4);
            for b in 0..4 {
                for c in 0..4 {
                    s = s.add(&gbu[b][c].sj(&aa[a][b][c]).sr(k * g));
                }
            }
            s
        })
        .collect()
}
/// C_ba^e from (4.19): C[b][a][e] = (1/4) tr[(d_a gamma_b - [Gamma_a, gamma_b]) gamma^e]
fn solve_c(h: &[Vec<Jet>], gu: &[JM], gd: &[JM], gsp: &[JM]) -> Vec<Vec<Vec<Jet>>> {
    let mut c = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for b in 0..4 {
        for a in 0..4 {
            let m = da_m(h, a, &gd[b]).sub(&gsp[a].comm(&gd[b]));
            for e in 0..4 {
                c[b][a][e] = m.mul(&gu[e]).trace().sr(0.25);
            }
        }
    }
    c
}
/// Gamma_{mu nu}^rho from (4.37): Gamma_ba^rho = C_ba^e h_e^rho - d_a h_b^rho and
/// Gamma_{mu nu}^rho = h_mu^b h_nu^a Gamma_ba^rho.  With misprint = true the derivative term is
/// taken literally as printed, d_a h_a^rho (for each a), instead of d_a h_b^rho.
fn affine(h: &[Vec<Jet>], hi: &[Vec<Jet>], c: &[Vec<Vec<Jet>>], misprint: bool) -> Vec<Vec<Vec<Jet>>> {
    let mut gba = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for b in 0..4 {
        for a in 0..4 {
            for rho in 0..4 {
                let src = if misprint { &h[a][rho] } else { &h[b][rho] };
                let mut s = -&da(h, a, src);
                for e in 0..4 {
                    s = &s + &(&c[b][a][e] * &h[e][rho]);
                }
                gba[b][a][rho] = s;
            }
        }
    }
    let mut ga = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for mu in 0..4 {
        for nu in 0..4 {
            for rho in 0..4 {
                let mut s = Jet::zero();
                for a in 0..4 {
                    for b in 0..4 {
                        s = &s + &(&(&hi[mu][b] * &hi[nu][a]) * &gba[b][a][rho]);
                    }
                }
                ga[mu][nu][rho] = s;
            }
        }
    }
    ga
}
/// largest residual of the metric compatibility d_mu g_rs - Gamma_{r mu}^l g_ls - Gamma_{s mu}^l g_rl
fn metric_res(ga: &[Vec<Vec<Jet>>], gdn: &[Vec<Jet>], k: usize) -> f64 {
    let mut e: f64 = 0.0;
    for mu in 0..4 {
        for r in 0..4 {
            for s in 0..4 {
                let mut x = gdn[r][s].d(mu);
                for l in 0..4 {
                    x = &x - &(&ga[r][mu][l] * &gdn[l][s]);
                    x = &x - &(&ga[s][mu][l] * &gdn[r][l]);
                }
                e = e.max(x.nrm(k));
            }
        }
    }
    e
}

fn build(rng: &mut Rng, k: f64, g: f64) -> Geo {
    // reference vectors h_a^mu = delta + random real polynomial (degree <= 3)
    let mut h = vec![vec![Jet::zero(); 4]; 4];
    for a in 0..4 {
        for mu in 0..4 {
            let mut x = rpr(rng, 0.25, 3);
            if a == mu {
                x = &x + &Jet::re(1.0);
            }
            h[a][mu] = x;
        }
    }
    let hi = inv44(&h);
    // unimodular S(x) and the frame sigma^a(x) = S sigma^a S^dag
    let s = unimod(&rpc(rng, 0.5, 3), &rpc(rng, 0.5, 3), &rpc(rng, 0.5, 3));
    let pa = pauli();
    let sig: Vec<JM> = pa.iter().map(|p| s.mul(p).mul(&s.dag())).collect();
    let (gu, gd, gbu, gbd) = gammas(&sig);
    // a_abc real, antisymmetric in b, c
    let mut aa = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            for c in (b + 1)..4 {
                let x = rpr(rng, 0.5, 3);
                aa[a][c][b] = -&x;
                aa[a][b][c] = x;
            }
        }
    }
    let gsp = spin_conn(&aa, &gbu, k, g);
    let c = solve_c(&h, &gu, &gd, &gsp);
    let ga = affine(&h, &hi, &c, false);
    let gsg: Vec<JM> = (0..4)
        .map(|mu| {
            let mut m = JM::zeros(4, 4);
            for a in 0..4 {
                m = m.add(&gsp[a].sj(&hi[mu][a]));
            }
            m
        })
        .collect();
    let mut gup = vec![vec![Jet::zero(); 4]; 4];
    let mut gdn = vec![vec![Jet::zero(); 4]; 4];
    for mu in 0..4 {
        for nu in 0..4 {
            for a in 0..4 {
                gup[mu][nu] = &gup[mu][nu] + &(&h[a][mu] * &h[a][nu]).sr(ETA[a]);
                gdn[mu][nu] = &gdn[mu][nu] + &(&hi[mu][a] * &hi[nu][a]).sr(ETA[a]);
            }
        }
    }
    Geo { h, hi, s, gu, gd, gbu, gbd, aa, gsp, c, ga, gsg, gup, gdn }
}

/// Lorentz matrix Lambda (entry [a][b] = Lambda^a_b) of a constant spin matrix L0 by (1.8)/(4.8):
/// sum_b Lambda^a_b L0 sigma^b L0^dag = sigma^a.  With K[c][b] = (1/2) tr(sigma^c L0 sigma^b L0^dag),
/// L0 sigma^b L0^dag = sum_c K[c][b] sigma^c, hence Lambda K^T = 1.
fn lambda_of(l0: &JM) -> Vec<Cx> {
    let pa = pauli();
    let mut kt = vec![Z; 16];
    for c in 0..4 {
        for b in 0..4 {
            let x = pa[c].mul(l0).mul(&pa[b]).mul(&l0.dag()).trace().v().scale_r(0.5);
            kt[b * 4 + c] = x; // K^T[b][c] = K[c][b]
        }
    }
    cinv(&kt, 4)
}

// ======================================================================================
// The report
// ======================================================================================
struct Rep {
    text: String,
    npass: usize,
    nfail: usize,
}
impl Rep {
    fn check(&mut self, id: &str, ok: bool, text: String) {
        let line = format!("CHECK {}-rs {} {}", id, if ok { "PASS" } else { "FAIL" }, text);
        println!("{line}");
        writeln!(self.text, "{line}").unwrap();
        if ok {
            self.npass += 1;
        } else {
            self.nfail += 1;
        }
    }
    fn note(&mut self, s: &str) {
        println!("{s}");
        writeln!(self.text, "{s}").unwrap();
    }
}
/// a relation holds when its residual is below TOL; a printed form fails when its residual exceeds BIG
const TOL: f64 = 1e-9;
const BIG: f64 = 1e-3;

fn main() {
    let t0 = std::time::Instant::now();
    let mut rep = Rep { text: String::new(), npass: 0, nfail: 0 };
    rep.note("# lord (Rust): checks of Section 4 of E. A. Lord (1971), of the Section 1 relations used, of the Section 2 statements on the free fields of spin 1 and spin 2, and of the");
    rep.note("# association of Lord's SL(2,C) with the unit bi-quaternions of the project.  Jets of total degree 4 at x = 0.");
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let pa = pauli();
    let eps = eps2();
    let one2 = JM::ident(2);
    let one4 = JM::ident(4);

    // ----------------------------------------------------------------------------------
    // Section 1 (constant matrices): (1.2), (1.3), (1.5), (1.7), (1.8), (1.10)-(1.17), (1.23)
    // ----------------------------------------------------------------------------------
    let sb: Vec<JM> = pa.iter().map(bar).collect();
    let mut e12: f64 = 0.0;
    for mu in 0..4 {
        let expect = if mu == 0 { pa[0].clone() } else { pa[mu].scale(-O) };
        e12 = e12.max(sb[mu].sub(&expect).nrm(DEG));
    }
    rep.check("LD1.02", e12 < TOL, format!("sigmabar^mu = -eps sigma^(mu T) eps = (1, -sigma): residual {e12:.1e}"));
    let mut e13: f64 = 0.0;
    for mu in 0..4 {
        for nu in 0..4 {
            let lhs = pa[mu].mul(&sb[nu]).add(&pa[nu].mul(&sb[mu])).sr(0.5);
            let rhs = if mu == nu { one2.sr(ETA[mu]) } else { JM::zeros(2, 2) };
            e13 = e13.max(lhs.sub(&rhs).nrm(DEG));
        }
    }
    rep.check("LD1.03", e13 < TOL, format!("(1/2)(sigma^mu sigmabar^nu + sigma^nu sigmabar^mu) = eta^(mu nu): residual {e13:.1e}"));
    // sigma^{mu nu} = (1/2)(sigma^mu sigmabar^nu - sigma^nu sigmabar^mu)  (1.4)
    let smn: Vec<Vec<JM>> = (0..4)
        .map(|m| (0..4).map(|n| pa[m].mul(&sb[n]).sub(&pa[n].mul(&sb[m])).sr(0.5)).collect())
        .collect();
    let et = |a: usize, b: usize| if a == b { ETA[a] } else { 0.0 };
    let mut e15: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            for r in 0..4 {
                for s in 0..4 {
                    let lhs = smn[m][n].comm(&smn[r][s]);
                    let rhs = smn[r][m].sr(et(n, s)).sub(&smn[r][n].sr(et(m, s)))
                        .add(&smn[s][n].sr(et(m, r))).sub(&smn[s][m].sr(et(n, r))).sr(2.0);
                    e15 = e15.max(lhs.sub(&rhs).nrm(DEG));
                }
            }
        }
    }
    rep.check("LD1.05", e15 < TOL, format!("[sigma^(mu nu), sigma^(rho sigma)] = 2(eta^(nu sigma) sigma^(rho mu) - eta^(mu sigma) sigma^(rho nu) + eta^(mu rho) sigma^(sigma nu) - eta^(nu rho) sigma^(sigma mu)): residual {e15:.1e}"));
    // (1.7) self-duality sigma_{mu nu} = (1/2) i eps_{mu nu rho sigma} sigma^{rho sigma}, dual of (1.6)
    let mut e17: f64 = 0.0;
    let mut e17m: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            let low = smn[m][n].sr(ETA[m] * ETA[n]);
            let mut dual = JM::zeros(2, 2);
            for r in 0..4 {
                for s in 0..4 {
                    dual = dual.add(&smn[r][s].sr(levi(m, n, r, s)).scale(Cx::new(0.0, 0.5)));
                }
            }
            e17 = e17.max(low.sub(&dual).nrm(DEG));
            e17m = e17m.max(low.add(&dual).nrm(DEG));
        }
    }
    rep.check("LD1.07", e17 < TOL && e17m > BIG,
        format!("sigma_(mu nu) is self-dual with the dual (1.6) fbar_(mu nu) = (1/2) i eps_(mu nu rho sigma) f^(rho sigma), eps_0123 = 1: residual {e17:.1e} (anti-self-dual residual {e17m:.2})"));
    // (1.9), (1.10)-(1.13)
    let gL: Vec<JM> = (0..4).map(|m| gam(&pa[m], &sb[m])).collect();
    let mut e110: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            let lhs = gL[m].mul(&gL[n]).add(&gL[n].mul(&gL[m])).sr(0.5);
            let rhs = if m == n { one4.sr(ETA[m]) } else { JM::zeros(4, 4) };
            e110 = e110.max(lhs.sub(&rhs).nrm(DEG));
        }
    }
    let g5 = gL[0].mul(&gL[1]).mul(&gL[2]).mul(&gL[3]).scale(-I); // (1.13) first form
    let mut g5b = JM::zeros(4, 4);
    for m in 0..4 {
        for n in 0..4 {
            for r in 0..4 {
                for s in 0..4 {
                    let l = levi(m, n, r, s);
                    if l != 0.0 {
                        // eps_{mu nu rho sigma} gamma^mu gamma^nu gamma^rho gamma^sigma
                        g5b = g5b.add(&gL[m].mul(&gL[n]).mul(&gL[r]).mul(&gL[s]).sr(l));
                    }
                }
            }
        }
    }
    let g5b = g5b.scale(Cx::new(0.0, -1.0 / 24.0));
    let g5expect = JM::cst(4, 4, &[O, Z, Z, Z, Z, O, Z, Z, Z, Z, -O, Z, Z, Z, Z, -O]);
    let mut e111: f64 = 0.0;
    for m in 0..4 {
        e111 = e111.max(gL[m].mul(&g5).add(&g5.mul(&gL[m])).nrm(DEG));
    }
    let e112 = g5.mul(&g5).sub(&one4).nrm(DEG);
    let e113 = g5.sub(&g5b).nrm(DEG).max(g5.sub(&g5expect).nrm(DEG));
    rep.check("LD1.10", e110 < TOL, format!("(1/2)(gamma^mu gamma^nu + gamma^nu gamma^mu) = eta^(mu nu): residual {e110:.1e}"));
    rep.check("LD1.11", e111 < TOL && e112 < TOL, format!("gamma^mu gamma^5 + gamma^5 gamma^mu = 0 and (gamma^5)^2 = 1: residuals {e111:.1e}, {e112:.1e}"));
    rep.check("LD1.13", e113 < TOL, format!("gamma^5 = -i gamma^0 gamma^1 gamma^2 gamma^3 = -(1/24) i eps_(mu nu rho sigma) gamma^mu gamma^nu gamma^rho gamma^sigma = diag(1,1,-1,-1): residual {e113:.1e}"));
    let cL = JM::blk(&eps, &JM::zeros(2, 2), &JM::zeros(2, 2), &eps.scale(-O));
    let cLi = cL.inv();
    let mut e114: f64 = 0.0;
    for m in 0..4 {
        e114 = e114.max(cL.mul(&gL[m]).mul(&cLi).add(&gL[m].t()).nrm(DEG));
    }
    rep.check("LD1.14", e114 < TOL, format!("C gamma^mu C^-1 = -gamma^(mu T) with C = diag(eps, -eps): residual {e114:.1e}"));
    let gmn: Vec<Vec<JM>> = (0..4)
        .map(|m| (0..4).map(|n| gL[m].mul(&gL[n]).sub(&gL[n].mul(&gL[m])).sr(0.5)).collect())
        .collect();
    let mut e115: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            let z = JM::zeros(2, 2);
            let rhs = JM::blk(&smn[m][n], &z, &z, &smn[m][n].dag().scale(-O));
            e115 = e115.max(gmn[m][n].sub(&rhs).nrm(DEG));
        }
    }
    rep.check("LD1.15", e115 < TOL, format!("gamma^(mu nu) = diag(sigma^(mu nu), -sigma^(mu nu dag)): residual {e115:.1e}"));
    // (1.17): gamma_5 gamma_{mu nu} = gamma_{mu nu} gamma_5 = (1/2) i eps_{mu nu rho sigma} gamma^{rho sigma}
    let mut e117: f64 = 0.0;
    let mut e117c: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            let low = gmn[m][n].sr(ETA[m] * ETA[n]);
            let mut dual = JM::zeros(4, 4);
            for r in 0..4 {
                for s in 0..4 {
                    dual = dual.add(&gmn[r][s].sr(levi(m, n, r, s)).scale(Cx::new(0.0, 0.5)));
                }
            }
            e117 = e117.max(g5.mul(&low).sub(&dual).nrm(DEG));
            e117c = e117c.max(g5.mul(&low).sub(&low.mul(&g5)).nrm(DEG));
        }
    }
    rep.check("LD1.17", e117 < TOL && e117c < TOL, format!("gamma_5 gamma_(mu nu) = gamma_(mu nu) gamma_5 = (1/2) i eps_(mu nu rho sigma) gamma^(rho sigma): residuals {e117:.1e}, {e117c:.1e}"));
    // (1.23): eps S = (S^T)^-1 eps for unimodular S (here a constant random one)
    let sc = unimod(&Jet::cst(rng.c()), &Jet::cst(rng.c()), &Jet::cst(rng.c()));
    let e123 = eps.mul(&sc).sub(&sc.t().inv().mul(&eps)).nrm(DEG);
    rep.check("LD1.23", e123 < TOL, format!("eps S = (S^T)^-1 eps for a unimodular S: residual {e123:.1e}"));
    // (1.8) to first order: L = 1 + (1/4) lambda_{mu nu} sigma^{mu nu}, Lambda_nu^mu = delta + eta^{mu rho} lambda_{rho nu}
    let mut lam = vec![vec![0.0; 4]; 4];
    for a in 0..4 {
        for b in (a + 1)..4 {
            let x = rng.u();
            lam[a][b] = x;
            lam[b][a] = -x;
        }
    }
    // residual of G sigma^a + sigma^a G^dag + eta^{aa} lambda_{ab} sigma^b, G = coef lambda_{cd} sigma^{cd}
    let first_order = |sig: &[JM], sigb: &[JM], coef: f64| -> f64 {
        let mut gen = JM::zeros(2, 2);
        for c in 0..4 {
            for d in 0..4 {
                let scd = sig[c].mul(&sigb[d]).sub(&sig[d].mul(&sigb[c])).sr(0.5);
                gen = gen.add(&scd.sr(coef * lam[c][d]));
            }
        }
        let mut e: f64 = 0.0;
        for a in 0..4 {
            let mut r = gen.mul(&sig[a]).add(&sig[a].mul(&gen.dag()));
            for b in 0..4 {
                r = r.add(&sig[b].sr(ETA[a] * lam[a][b]));
            }
            e = e.max(r.nrm(DEG));
        }
        e
    };
    let e18 = first_order(&pa, &sb, 0.25);
    let e18w = first_order(&pa, &sb, -0.25);
    rep.check("LD1.08", e18 < TOL && e18w > BIG, format!("L = 1 + (1/4) lambda_(mu nu) sigma^(mu nu) solves Lambda_nu^mu L sigma^nu L^dag = sigma^mu to first order: residual {e18:.1e} (with -1/4: {e18w:.2})"));

    // ----------------------------------------------------------------------------------
    // Section 2 (flat space, constant matrices): the maps (2.1) and (2.7) and the equivalences of the
    // Bargmann-Wigner equations of spin 1 and spin 2 with the tensor equations.  The equivalences are
    // pointwise linear algebra in the first derivatives X_lam = d_lam psi: two systems of linear
    // equations have the same solutions exactly when their ranks agree with the rank of the two
    // stacked together.  No random numbers are drawn here.
    // ----------------------------------------------------------------------------------
    {
        let gl0: Vec<Vec<Cx>> = (0..4).map(|m| gL[m].val()).collect();
        let cv = cL.val();
        let cvi = cLi.val();
        let g5v = g5.val();
        // (C gamma_mn)^AB with lower frame indices, and (gamma^mn C^-1)_AB with upper ones
        let cg: Vec<Vec<Vec<Cx>>> = (0..4)
            .map(|m| {
                (0..4)
                    .map(|n| {
                        let low: Vec<Cx> = gmn[m][n].val().iter().map(|z| z.scale_r(ETA[m] * ETA[n])).collect();
                        nmul4(&cv, &low)
                    })
                    .collect()
            })
            .collect();
        let gc: Vec<Vec<Vec<Cx>>> = (0..4).map(|m| (0..4).map(|n| nmul4(&gmn[m][n].val(), &cvi)).collect()).collect();
        // Lord's dual (1.6) of a 2-form, (1/2) i eps_mn^rs t_rs
        let ldual2 = |t: &[Cx]| -> Vec<Cx> {
            let mut r = vec![Z; 16];
            for m in 0..4 {
                for n in 0..4 {
                    for p in 0..4 {
                        for q in 0..4 {
                            r[m * 4 + n] = r[m * 4 + n] + (I * t[p * 4 + q]).scale_r(0.5 * levi(m, n, p, q) * ETA[p] * ETA[q]);
                        }
                    }
                }
            }
            r
        };
        let unit2 = |a: usize, b: usize| -> Vec<Cx> {
            let mut t = vec![Z; 16];
            t[a * 4 + b] = O;
            t[b * 4 + a] = -O;
            t
        };
        // (2.1): psi_AB = (1/2) psi_mn (gamma^mn C^-1)_AB and psi_mn = -(1/4) (C gamma_mn)^AB psi_AB
        let psi_ab = |t: &[Cx]| -> Vec<Cx> {
            let mut r = vec![Z; 16];
            for m in 0..4 {
                for n in 0..4 {
                    for k in 0..16 {
                        r[k] = r[k] + gc[m][n][k] * t[m * 4 + n].scale_r(0.5);
                    }
                }
            }
            r
        };
        let psi_mn = |p: &[Cx]| -> Vec<Cx> {
            (0..16)
                .map(|mn| {
                    let mut s = Z;
                    for k in 0..16 {
                        s = s + cg[mn / 4][mn % 4][k] * p[k];
                    }
                    s.scale_r(-0.25)
                })
                .collect()
        };
        let sd: Vec<Vec<Cx>> = [(0, 1), (0, 2), (0, 3)]
            .iter()
            .map(|&(a, b)| {
                let u = unit2(a, b);
                let du = ldual2(&u);
                (0..16).map(|k| (u[k] + du[k]).scale_r(0.5)).collect()
            })
            .collect();
        let (mut e_sym, mut e_ch, mut e_rt, mut e_sd) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut img: Vec<Vec<Cx>> = Vec::new();
        for t in &sd {
            e_sd = e_sd.max(maxdiff(&ldual2(t), t));
            let p = psi_ab(t);
            let pt: Vec<Cx> = (0..16).map(|k| p[(k % 4) * 4 + k / 4]).collect();
            e_sym = e_sym.max(maxdiff(&p, &pt));
            e_ch = e_ch.max(maxdiff(&nmul4(&g5v, &p), &p));
            e_rt = e_rt.max(maxdiff(&psi_mn(&p), t));
            img.push(p);
        }
        let rk = crank(&img, 1e-9);
        rep.check("LD2.01", [e_sd, e_sym, e_ch, e_rt].iter().all(|&x| x < TOL) && rk == 3,
            format!("(2.1): for a self-dual psi_(mu nu) ({e_sd:.1e}), psi_AB = (1/2) psi_(mu nu)(gamma^(mu nu) C^-1)_AB is symmetric ({e_sym:.1e}) with gamma_5 psi = psi ({e_ch:.1e}); psi_(mu nu) = -(1/4)(C gamma_(mu nu))^AB psi_AB recovers it ({e_rt:.1e}); the image has dimension {rk} (3)"));
        // (2.2): gamma^(lam)_A^E X_lam EB = 0 against eta^(lam lam) X_lam(lam nu) = 0
        let (mut rs_rows, mut rt_rows, mut rb_rows) = (Vec::new(), Vec::new(), Vec::new());
        for lam in 0..4 {
            for t in &sd {
                let out = nmul4(&gl0[lam], &psi_ab(t));
                let tcol: Vec<Cx> = (0..4).map(|n| t[lam * 4 + n].scale_r(ETA[lam])).collect();
                let mut both = out.clone();
                both.extend(tcol.iter().copied());
                rs_rows.push(out);
                rt_rows.push(tcol);
                rb_rows.push(both);
            }
        }
        let (rs, rt, rb) = (crank(&rs_rows, 1e-9), crank(&rt_rows, 1e-9), crank(&rb_rows, 1e-9));
        rep.check("LD2.02", rs == 4 && rt == 4 && rb == 4,
            format!("spin 1: the BW equation gamma^(mu E)_A d_mu psi_EB = 0 and (2.2) d^mu psi_(mu nu) = 0 have the same solutions: ranks {rs}, {rt}, stacked {rb} (4 equations)"));
        // (2.2) for psi = f + (Lord's dual of f), f real, against (2.3) and (2.4) together (8 real equations each)
        let (mut ra_rows, mut rbb_rows, mut rab_rows) = (Vec::new(), Vec::new(), Vec::new());
        let pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
        for lam in 0..4 {
            for &(a, b) in &pairs {
                let f = unit2(a, b);
                let df = ldual2(&f);
                let mut row_a: Vec<Cx> = Vec::new();
                for n in 0..4 {
                    row_a.push(Cx::r((f[lam * 4 + n] + df[lam * 4 + n]).re * ETA[lam]));
                }
                for n in 0..4 {
                    row_a.push(Cx::r((f[lam * 4 + n] + df[lam * 4 + n]).im * ETA[lam]));
                }
                let mut row_b: Vec<Cx> = (0..4).map(|n| f[lam * 4 + n].scale_r(ETA[lam])).collect();
                for &(m, r, s) in &[(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)] {
                    let mut v = Z;
                    if lam == m {
                        v = v + f[r * 4 + s];
                    }
                    if lam == r {
                        v = v + f[s * 4 + m];
                    }
                    if lam == s {
                        v = v + f[m * 4 + r];
                    }
                    row_b.push(v);
                }
                let mut both = row_a.clone();
                both.extend(row_b.iter().copied());
                ra_rows.push(row_a);
                rbb_rows.push(row_b);
                rab_rows.push(both);
            }
        }
        let (ra, rb2, rab) = (crank(&ra_rows, 1e-9), crank(&rbb_rows, 1e-9), crank(&rab_rows, 1e-9));
        rep.check("LD2.04", ra == 8 && rb2 == 8 && rab == 8,
            format!("spin 1: (2.2) for psi = f + fbar with f real is equivalent to (2.3) and (2.4) together: ranks {ra}, {rb2}, stacked {rab} (8 real equations)"));
        // spin 2: the five symmetric spinors with gamma_5 = +1 and their tensors (2.7)
        let sp2: Vec<Vec<Cx>> = (0..5).map(|k| sym4(&(0..5).map(|i| if i == k { O } else { Z }).collect::<Vec<Cx>>())).collect();
        let t2: Vec<Vec<Cx>> = sp2.iter().map(|p| tens4(p, &cg, &cg)).collect();
        let lord1 = |x: &[Cx]| -> Vec<Cx> { rdual4(x, true).iter().map(|z| I * *z).collect() };
        let lord2 = |x: &[Cx]| -> Vec<Cx> { rdual4(x, false).iter().map(|z| I * *z).collect() };
        let (mut e8, mut e9, mut e13, mut e14, mut ert) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for (p, t) in sp2.iter().zip(&t2) {
            e9 = e9.max(maxdiff(&lord1(t), t)).max(maxdiff(&lord2(t), t));
            for m in 0..4 {
                for n in 0..4 {
                    for r in 0..4 {
                        for s in 0..4 {
                            let z = t[i4(m, n, r, s)];
                            e8 = e8.max((z - t[i4(r, s, m, n)]).abs()).max((z + t[i4(m, n, s, r)]).abs());
                            e14 = e14.max((z + t[i4(n, r, m, s)] + t[i4(r, m, n, s)]).abs());
                        }
                    }
                }
            }
            for n in 0..4 {
                for r in 0..4 {
                    let mut tr = Z;
                    for a in 0..4 {
                        tr = tr + t[i4(a, n, r, a)].scale_r(ETA[a]);
                    }
                    e13 = e13.max(tr.abs());
                }
            }
            // the first line of (2.7): psi_ABCD = (1/4) psi_mnrs (gamma^mn C^-1)_AB (gamma^rs C^-1)_CD
            let mut back = vec![Z; 256];
            for a in 0..4 {
                for b in 0..4 {
                    for c in 0..4 {
                        for d in 0..4 {
                            let mut s = Z;
                            for m in 0..4 {
                                for n in 0..4 {
                                    let w = gc[m][n][a * 4 + b];
                                    if w.abs() == 0.0 {
                                        continue;
                                    }
                                    for r in 0..4 {
                                        for q in 0..4 {
                                            s = s + w * gc[r][q][c * 4 + d] * t[i4(m, n, r, q)];
                                        }
                                    }
                                }
                            }
                            back[i4(a, b, c, d)] = s.scale_r(0.25);
                        }
                    }
                }
            }
            ert = ert.max(maxdiff(&back, p));
        }
        let rk2 = crank(&t2, 1e-9);
        rep.check("LD2.07", [e8, e9, e13, e14, ert].iter().all(|&x| x < TOL) && rk2 == 5,
            format!("(2.7)-(2.15): the tensor of a symmetric spinor with gamma_5 = +1 has the symmetries (2.8) ({e8:.1e}), is self-dual in each pair (2.9) ({e9:.1e}), traceless (2.13) ({e13:.1e}) and cyclic (2.14) ({e14:.1e}); the first line of (2.7) recovers the spinor ({ert:.1e}); {rk2} independent components (5)"));
        // (2.16) against (2.17)
        let (mut rs_rows, mut rt_rows, mut rb_rows) = (Vec::new(), Vec::new(), Vec::new());
        for lam in 0..4 {
            for (p, t) in sp2.iter().zip(&t2) {
                let mut out = vec![Z; 256];
                for a in 0..4 {
                    for b in 0..4 {
                        for c in 0..4 {
                            for d in 0..4 {
                                let mut s = Z;
                                for e in 0..4 {
                                    s = s + gl0[lam][a * 4 + e] * p[i4(e, b, c, d)];
                                }
                                out[i4(a, b, c, d)] = s;
                            }
                        }
                    }
                }
                let tcol: Vec<Cx> = (0..64).map(|k| t[lam * 64 + k].scale_r(ETA[lam])).collect();
                let mut both = out.clone();
                both.extend(tcol.iter().copied());
                rs_rows.push(out);
                rt_rows.push(tcol);
                rb_rows.push(both);
            }
        }
        let (rs, rt, rb) = (crank(&rs_rows, 1e-9), crank(&rt_rows, 1e-9), crank(&rb_rows, 1e-9));
        rep.check("LD2.17", rs == 8 && rt == 8 && rb == 8,
            format!("spin 2: the BW equation (2.16) and (2.17) d^mu psi_(mu nu rho sigma) = 0 have the same solutions: ranks {rs}, {rt}, stacked {rb} (8 equations)"));
        // (2.18)-(2.25): the real tensor A = Re psi
        let mut areal: Vec<Vec<Cx>> = Vec::new();
        for t in &t2 {
            for z in [O, I] {
                areal.push(t.iter().map(|x| Cx::r((z * *x).re)).collect());
            }
        }
        let (mut e22, mut e23) = (0.0f64, 0.0f64);
        for a in &areal {
            e22 = e22.max(maxdiff(&lord2(&lord1(a)), a));
        }
        for t in &t2 {
            let a = re_v(t);
            let la = lord1(&a);
            e23 = e23.max(maxdiff(&(0..256).map(|k| a[k] + la[k]).collect::<Vec<Cx>>(), t));
        }
        let rka = crank(&areal, 1e-9);
        let (mut rd, mut rdd, mut rc_, mut rd_dd, mut rd_c) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for lam in 0..4 {
            for a in &areal {
                let sa = rdual4(a, true);
                let d: Vec<Cx> = (0..64).map(|k| a[lam * 64 + k].scale_r(ETA[lam])).collect();
                let dd: Vec<Cx> = (0..64).map(|k| sa[lam * 64 + k].scale_r(ETA[lam])).collect();
                let mut cyc: Vec<Cx> = Vec::new();
                for &(m, n, r) in &[(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)] {
                    for s in 0..4 {
                        for q in 0..4 {
                            let mut v = Z;
                            if lam == m {
                                v = v + a[i4(n, r, s, q)];
                            }
                            if lam == n {
                                v = v + a[i4(r, m, s, q)];
                            }
                            if lam == r {
                                v = v + a[i4(m, n, s, q)];
                            }
                            cyc.push(v);
                        }
                    }
                }
                let mut x1 = d.clone();
                x1.extend(dd.iter().copied());
                let mut x2 = d.clone();
                x2.extend(cyc.iter().copied());
                rd.push(d);
                rdd.push(dd);
                rc_.push(cyc);
                rd_dd.push(x1);
                rd_c.push(x2);
            }
        }
        let (r1, r2, r3, r12, r13) =
            (crank(&rd, 1e-9), crank(&rdd, 1e-9), crank(&rc_, 1e-9), crank(&rd_dd, 1e-9), crank(&rd_c, 1e-9));
        rep.check("LD2.22", e22 < TOL && e23 < TOL && rka == 10 && [r1, r2, r3, r12, r13].iter().all(|&r| r == 16),
            format!("real tensor A = Re psi (10 components, found {rka}): A with both pairs dualized is A (2.22) ({e22:.1e}); psi = A + A_(mu nu dual) (2.23) ({e23:.1e}); (2.24) d^mu A_(mu nu rho sigma) = 0, (2.25) d^mu A_(mu nu dual, rho sigma) = 0 and the cyclic form d_(mu A_(nu rho)) sigma lambda = 0 have the same solutions: ranks {r1}, {r2}, {r3}, stacked {r12}, {r13} (16 equations)"));
    }

    // ----------------------------------------------------------------------------------
    // The data of Section 4
    // ----------------------------------------------------------------------------------
    let g = 0.7;
    let geo = build(&mut rng, 0.5, g);
    let h = &geo.h;
    // d_a gamma_b and tr[(d_f gamma_b) gamma^e], used several times
    let dgam: Vec<Vec<JM>> = (0..4).map(|a| (0..4).map(|b| da_m(h, a, &geo.gd[b])).collect()).collect();
    let trdg: Vec<Vec<Vec<Jet>>> = (0..4)
        .map(|f| (0..4).map(|b| (0..4).map(|e| dgam[f][b].mul(&geo.gu[e]).trace()).collect()).collect())
        .collect();

    // (4.1): S(x) unimodular
    let e41 = geo.s.det2().sub(&Jet::re(1.0)).nrm(DEG);
    rep.check("LD4.01", e41 < TOL, format!("S(x) is unimodular (all Taylor coefficients of det S - 1): {e41:.1e}"));
    // (4.2)-(4.4): a second gauge transformation S2(x)
    let s2 = unimod(&rpc(&mut rng, 0.4, 3), &rpc(&mut rng, 0.4, 3), &rpc(&mut rng, 0.4, 3));
    let sig: Vec<JM> = pa.iter().map(|p| geo.s.mul(p).mul(&geo.s.dag())).collect();
    let sigb: Vec<JM> = sig.iter().map(bar).collect();
    let sig2: Vec<JM> = sig.iter().map(|x| s2.mul(x).mul(&s2.dag())).collect(); // (4.2)
    let mut e44: f64 = 0.0;
    for a in 0..4 {
        let lhs = bar(&sig2[a]); // (4.3) applied to the transformed sigma
        let rhs = s2.dag().inv().mul(&sigb[a]).mul(&s2.inv()); // (4.4)
        e44 = e44.max(lhs.sub(&rhs).nrm(DEG));
    }
    rep.check("LD4.04", e44 < TOL, format!("under (4.2) sigma^a -> S sigma^a S^dag, the sigmabar^a of (4.3) go to (S^dag)^-1 sigmabar^a S^-1 (4.4): residual {e44:.1e}"));
    let ss2 = ss4(&s2);
    let ss2i = ss2.inv();
    let mut e45: f64 = 0.0;
    for a in 0..4 {
        let lhs = gam(&sig2[a], &bar(&sig2[a]));
        let rhs = ss2.mul(&geo.gu[a]).mul(&ss2i);
        e45 = e45.max(lhs.sub(&rhs).nrm(DEG));
    }
    rep.check("LD4.05", e45 < TOL, format!("the gamma^a(x) of (4.5) go to S gamma^a S^-1 with S = diag(S, (S^dag)^-1) of (4.1): residual {e45:.1e}"));
    // Clifford relation of the frame fields, and of arbitrary Hermitian fields
    let mut ecl: f64 = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            let ac = geo.gu[a].mul(&geo.gu[b]).add(&geo.gu[b].mul(&geo.gu[a]));
            let rhs = if a == b { one4.sr(2.0 * ETA[a]) } else { JM::zeros(4, 4) };
            ecl = ecl.max(ac.sub(&rhs).nrm(DEG));
        }
    }
    // arbitrary Hermitian sigma fields: {gamma^a, gamma^b} = 2 N(sigma^a, sigma^b) 1, N = polarized determinant
    let herm: Vec<JM> = (0..4)
        .map(|a| {
            let x = JM { n: 2, m: 2, e: vec![rpc(&mut rng, 0.3, 2), rpc(&mut rng, 0.3, 2), rpc(&mut rng, 0.3, 2), rpc(&mut rng, 0.3, 2)] };
            x.add(&x.dag()).sr(0.5).add(&pa[a])
        })
        .collect();
    let (hgu, _, _, _) = gammas(&herm);
    let mut epol: f64 = 0.0;
    let mut dev: f64 = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            let ac = hgu[a].mul(&hgu[b]).add(&hgu[b].mul(&hgu[a]));
            let nab = &(&herm[a].add(&herm[b]).det2() - &herm[a].det2()) - &herm[b].det2(); // 2 N(a,b)
            epol = epol.max(ac.sub(&one4.sj(&nab)).nrm(DEG));
            let etab = if a == b { 2.0 * ETA[a] } else { 0.0 };
            dev = dev.max((&nab - &Jet::re(etab)).nrm(DEG));
        }
    }
    rep.check("LD4.05b", ecl < TOL && epol < TOL && dev > BIG,
        format!("frame fields sigma^a = S sigma^a S^dag: {{gamma^a, gamma^b}} = 2 eta^(ab) (residual {ecl:.1e}); arbitrary Hermitian fields: {{gamma^a, gamma^b}} = 2 N(sigma^a, sigma^b) with N the polarized determinant (residual {epol:.1e}), which differs from eta^(ab) (by {dev:.2}): the constant eta used in (4.24) requires frame fields"));

    // (4.6), (4.7), (4.7a): derivations d_a = H_a^mu d_mu with an arbitrary invertible H
    let mut hh = vec![vec![Jet::zero(); 4]; 4];
    for a in 0..4 {
        for mu in 0..4 {
            let mut x = rpr(&mut rng, 0.3, 3);
            if a == mu {
                x = &x + &Jet::re(1.0);
            }
            hh[a][mu] = x;
        }
    }
    let hhi = inv44(&hh);
    let f1 = rpc(&mut rng, 0.6, 4);
    let f2 = rpc(&mut rng, 0.6, 4);
    let mut e46: f64 = 0.0;
    for a in 0..4 {
        let lhs = da(&hh, a, &(&f1 * &f2));
        let rhs = &(&da(&hh, a, &f1) * &f2) + &(&f1 * &da(&hh, a, &f2));
        e46 = e46.max((&lhs - &rhs).nrm(DEG - 1)).max(da(&hh, a, &Jet::cst(rng.c())).nrm(DEG));
    }
    rep.check("LD4.06", e46 < TOL, format!("d_a(AB) = (d_a A) B + A d_a B and d_a C = 0 for constant C: residual {e46:.1e}"));
    // X_ab^c = (d_a H_b^mu - d_b H_a^mu) (H^-1)_mu^c
    let mut xx = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let mut s = Jet::zero();
                for mu in 0..4 {
                    s = &s + &(&(&da(&hh, a, &hh[b][mu]) - &da(&hh, b, &hh[a][mu])) * &hhi[mu][c]);
                }
                xx[a][b][c] = s;
            }
        }
    }
    let mut e47: f64 = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            let lhs = &da(&hh, a, &da(&hh, b, &f1)) - &da(&hh, b, &da(&hh, a, &f1));
            let mut rhs = Jet::zero();
            for c in 0..4 {
                rhs = &rhs + &(&xx[a][b][c] * &da(&hh, c, &f1));
            }
            e47 = e47.max((&lhs - &rhs).nrm(DEG - 2));
        }
    }
    rep.check("LD4.07", e47 < TOL, format!("[d_a, d_b] = X_ab^c d_c with X_ab^c = (d_a H_b^mu - d_b H_a^mu)(H^-1)_mu^c: residual {e47:.1e}"));
    let mut e47a: f64 = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for f in 0..4 {
                    let mut s = Jet::zero();
                    for (p, q, r) in [(a, b, c), (b, c, a), (c, a, b)] {
                        s = &s + &da(&hh, p, &xx[q][r][f]);
                        for e in 0..4 {
                            s = &s + &(&xx[q][r][e] * &xx[p][e][f]);
                        }
                    }
                    e47a = e47a.max(s.nrm(DEG - 2));
                }
            }
        }
    }
    rep.check("LD4.07a", e47a < TOL, format!("Jacobi identity d_(a X_bc)^f + X_(bc^e X_a)e^f = 0 (cyclic sums): residual {e47a:.1e}"));

    // (4.8)-(4.12): constant Lorentz transformation; L(x) = S(x) L0 S(x)^-1
    let l0 = unimod(&Jet::cst(rng.c().scale_r(0.6)), &Jet::cst(rng.c().scale_r(0.6)), &Jet::cst(rng.c().scale_r(0.6)));
    let lamb = lambda_of(&l0); // lamb[a*4+b] = Lambda^a_b
    let mut elor: f64 = 0.0;
    for b in 0..4 {
        for d in 0..4 {
            let mut s = Z;
            for a in 0..4 {
                s = s + lamb[a * 4 + b] * lamb[a * 4 + d].scale_r(ETA[a]);
            }
            elor = elor.max((s - Cx::r(et(b, d))).abs());
        }
    }
    let lx = geo.s.mul(&l0).mul(&geo.s.inv());
    let mut e48: f64 = 0.0;
    for a in 0..4 {
        let mut r = JM::zeros(2, 2);
        for b in 0..4 {
            r = r.add(&lx.mul(&sig[b]).mul(&lx.dag()).scale(lamb[a * 4 + b]));
        }
        e48 = e48.max(r.sub(&sig[a]).nrm(DEG));
    }
    rep.check("LD4.08", e48 < TOL && elor < TOL, format!("sigma^a(x) = Lambda^a_b L(x) sigma^b(x) L^dag(x) with constant Lambda (a Lorentz matrix, residual {elor:.1e}) and L(x) = S(x) L0 S(x)^-1: residual {e48:.1e}"));
    let e49 = first_order(&sig, &sigb, 0.25);
    let e49w = first_order(&sig, &sigb, -0.25);
    rep.check("LD4.09", e49 < TOL && e49w > BIG, format!("generators: L(x) = 1 + (1/4) lambda_ab sigma^ab(x) with sigma^ab(x) = (1/2)(sigma^a sigmabar^b - sigma^b sigmabar^a)(x) solves (4.8) to first order: residual {e49:.1e} (with -1/4: {e49w:.2})"));
    let lx4 = ss4(&lx); // (4.10)
    let lx4i = lx4.inv();
    let mut e412: f64 = 0.0;
    for a in 0..4 {
        let mut r = JM::zeros(4, 4);
        for b in 0..4 {
            r = r.add(&lx4.mul(&geo.gu[b]).mul(&lx4i).scale(lamb[a * 4 + b]));
        }
        e412 = e412.max(r.sub(&geo.gu[a]).nrm(DEG));
    }
    rep.check("LD4.12a", e412 < TOL, format!("gamma^a = Lambda^a_b L gamma^b L^-1 with L(x) of (4.10): residual {e412:.1e}"));
    // Lambda^-1: sum_a Lambda^a_b (Lambda^-1)_a^c = delta_b^c  ->  (Lambda^-1)_a^c = (M^-1)[c][a]
    let minv = cinv(&lamb, 4);
    let linv = |a: usize, c: usize| minv[c * 4 + a];
    // (4.11)-(4.12): psi -> L psi, gamma unchanged, d_a -> (Lambda^-1)_a^b d_b; anomaly L gamma^b L^-1 (d_b L) psi
    let psi = JM { n: 4, m: 1, e: (0..4).map(|_| rpc(&mut rng, 0.5, 4)).collect() };
    let psi_t = lx4.mul(&psi);
    let mut lhs = JM::zeros(4, 1);
    for a in 0..4 {
        for b in 0..4 {
            lhs = lhs.add(&geo.gu[a].mul(&da_m(h, b, &psi_t)).scale(linv(a, b)));
        }
    }
    let mut free = JM::zeros(4, 1);
    let mut anom = JM::zeros(4, 1);
    for b in 0..4 {
        free = free.add(&geo.gu[b].mul(&da_m(h, b, &psi)));
        anom = anom.add(&lx4.mul(&geo.gu[b]).mul(&lx4i).mul(&da_m(h, b, &lx4)).mul(&psi));
    }
    let diff = lhs.sub(&lx4.mul(&free));
    let e411 = diff.sub(&anom).nrm(0);
    let an = anom.nrm(0);
    rep.check("LD4.12b", e411 < TOL && an > BIG, format!("(4.11) is not invariant under (4.12): gamma^a d'_a (L psi) - L gamma^a d_a psi = L gamma^b L^-1 (d_b L) psi (residual {e411:.1e}), whose size at x = 0 is {an:.3} (not zero)"));

    // (4.13): D_a psi = d_a psi - Gamma_a psi and D_a psibar = d_a psibar + psibar Gamma_a give D_a(psibar psi) = d_a(psibar psi)
    let psib = JM { n: 1, m: 4, e: (0..4).map(|_| rpc(&mut rng, 0.5, 4)).collect() };
    let mut e413: f64 = 0.0;
    for a in 0..4 {
        let dpb = da_m(h, a, &psib).add(&psib.mul(&geo.gsp[a]));
        let dp = da_m(h, a, &psi).sub(&geo.gsp[a].mul(&psi));
        let lhs = dpb.mul(&psi).add(&psib.mul(&dp));
        let rhs = da_m(h, a, &psib.mul(&psi));
        e413 = e413.max(lhs.sub(&rhs).nrm(DEG - 1));
    }
    rep.check("LD4.13", e413 < TOL, format!("D_a psi = d_a psi - Gamma_a psi and D_a psibar = d_a psibar + psibar Gamma_a give D_a(psibar psi) = d_a(psibar psi): residual {e413:.1e}"));

    // (4.14): transformation law of Gamma_a under (4.12)
    let d_old = |a: usize, m: &JM| da_m(h, a, m);
    let d_new = |a: usize, m: &JM| {
        let mut r = JM::zeros(m.n, m.m);
        for b in 0..4 {
            r = r.add(&da_m(h, b, m).scale(linv(a, b)));
        }
        r
    };
    let dpsi = |gs: &[JM], dd: &dyn Fn(usize, &JM) -> JM, p: &JM, a: usize| dd(a, p).sub(&gs[a].mul(p));
    let lgl: Vec<JM> = (0..4).map(|b| lx4.mul(&geo.gsp[b]).mul(&lx4i)).collect();
    let dll: Vec<JM> = (0..4).map(|b| da_m(h, b, &lx4).mul(&lx4i)).collect(); // (d_b L) L^-1
    let ldl: Vec<JM> = (0..4).map(|b| lx4.mul(&da_m(h, b, &lx4i))).collect(); // L (d_b L^-1)
    let sum_lin = |v: &[JM], a: usize| {
        let mut r = JM::zeros(4, 4);
        for b in 0..4 {
            r = r.add(&v[b].scale(linv(a, b)));
        }
        r
    };
    let g_corr: Vec<JM> = (0..4).map(|a| sum_lin(&lgl, a).add(&sum_lin(&dll, a))).collect();
    let g_lord: Vec<JM> = (0..4).map(|a| sum_lin(&lgl, a).add(&ldl[a])).collect();
    let g_lord2: Vec<JM> = (0..4).map(|a| sum_lin(&lgl, a).add(&sum_lin(&ldl, a))).collect();
    let g_nolam: Vec<JM> = (0..4).map(|a| sum_lin(&lgl, a).add(&dll[a])).collect();
    let cov_res = |gnew: &[JM]| -> f64 {
        let mut e: f64 = 0.0;
        for a in 0..4 {
            let lhs = dpsi(gnew, &d_new, &psi_t, a);
            let mut rhs = JM::zeros(4, 1);
            for b in 0..4 {
                rhs = rhs.add(&lx4.mul(&dpsi(&geo.gsp, &d_old, &psi, b)).scale(linv(a, b)));
            }
            e = e.max(lhs.sub(&rhs).nrm(0));
        }
        e
    };
    let (r414c, r414p, r414p2, r414n) = (cov_res(&g_corr), cov_res(&g_lord), cov_res(&g_lord2), cov_res(&g_nolam));
    rep.check("LD4.14", r414c < TOL && r414p > BIG && r414p2 > BIG && r414n > BIG,
        format!("D_a psi is covariant iff Gamma_a -> (Lambda^-1)_a^b [L Gamma_b L^-1 + (d_b L) L^-1] (residual {r414c:.1e}); the printed + L d_a L^-1, read as L (d_a L^-1), fails (residual {r414p:.3}; with (Lambda^-1)_a^b on it {r414p2:.3}); (d_a L) L^-1 without (Lambda^-1) also fails ({r414n:.3})"));

    // (4.15): tr(gamma_bc Gamma_a) = -4 g a_abc  (Gamma_a = (1/2) g a_abc gamma^bc as printed)
    let mut e415: f64 = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let lhs = geo.gbd[b][c].mul(&geo.gsp[a]).trace();
                e415 = e415.max((&lhs - &geo.aa[a][b][c].sr(-4.0 * g)).nrm(DEG));
            }
        }
    }
    rep.check("LD4.15", e415 < TOL, format!("with Gamma_a = (1/2) g a_abc gamma^bc (4.15): tr(gamma_bc Gamma_a) = -4 g a_abc, so a_abc = -(1/(4g)) tr(gamma_bc Gamma_a): residual {e415:.1e}"));
    // (4.16): transformation of a_abc
    let a_from = |gs: &JM, b: usize, c: usize| geo.gbd[b][c].mul(gs).trace().sr(-0.25 / g);
    let mut r416c: f64 = 0.0;
    let mut r416p: f64 = 0.0;
    let mut r416_two: f64 = 0.0;
    let mut r416_coef: f64 = 0.0;
    for a in 0..4 {
        let dlla = sum_lin(&dll, a); // (d'_a L) L^-1
        for b in 0..4 {
            for c in 0..4 {
                let anew = a_from(&g_corr[a], b, c);
                let mut hom3 = Jet::zero();
                let mut hom2 = Jet::zero();
                for e in 0..4 {
                    for f in 0..4 {
                        hom2 = &hom2 + &geo.aa[e][f][c].scale(linv(a, e) * linv(b, f));
                        for k in 0..4 {
                            hom3 = &hom3 + &geo.aa[e][f][k].scale(linv(a, e) * linv(b, f) * linv(c, k));
                        }
                    }
                }
                let inh = geo.gbd[b][c].mul(&dlla).trace(); // tr[gamma_bc (d'_a L) L^-1]
                let corr = &hom3 - &inh.sr(0.25 / g);
                let printed = &hom2 - &geo.gbd[b][c].mul(&ldl[a]).trace().sr(1.0 / g);
                let two = &hom2 - &inh.sr(0.25 / g);
                let coef = &hom3 - &inh.sr(1.0 / g);
                r416c = r416c.max((&anew - &corr).nrm(0));
                r416p = r416p.max((&anew - &printed).nrm(0));
                r416_two = r416_two.max((&anew - &two).nrm(0));
                r416_coef = r416_coef.max((&anew - &coef).nrm(0));
            }
        }
    }
    rep.check("LD4.16", r416c < TOL && r416p > BIG && r416_two > BIG && r416_coef > BIG,
        format!("a_abc -> (Lambda^-1)_a^e (Lambda^-1)_b^f (Lambda^-1)_c^g a_efg - (1/(4g)) tr[gamma_bc (d'_a L) L^-1] (residual {r416c:.1e}); the printed form fails ({r416p:.3}); with only two factors Lambda^-1 ({r416_two:.3}) or with the coefficient 1/g ({r416_coef:.3}) it also fails"));

    // (4.17), (4.18): D_a(v_b w^b) = d_a(v_b w^b) for any C
    let v: Vec<Jet> = (0..4).map(|_| rpr(&mut rng, 0.5, 4)).collect(); // v_b (lower)
    let w: Vec<Jet> = (0..4).map(|_| rpr(&mut rng, 0.5, 4)).collect(); // w^b (upper)
    let mut e418: f64 = 0.0;
    for a in 0..4 {
        let mut lhs = Jet::zero();
        let mut contr = Jet::zero();
        for b in 0..4 {
            let mut dv = da(h, a, &v[b]); // (4.17): D_a v_b = d_a v_b - C_ba^e v_e
            let mut dw = da(h, a, &w[b]); // (4.18): D_a w^b = d_a w^b + C_ea^b w^e
            for e in 0..4 {
                dv = &dv - &(&geo.c[b][a][e] * &v[e]);
                dw = &dw + &(&geo.c[e][a][b] * &w[e]);
            }
            lhs = &lhs + &(&(&dv * &w[b]) + &(&v[b] * &dw));
            contr = &contr + &(&v[b] * &w[b]);
        }
        e418 = e418.max((&lhs - &da(h, a, &contr)).nrm(DEG - 1));
    }
    rep.check("LD4.18", e418 < TOL, format!("(4.17) for lower and (4.18) for upper indices give D_a(v_b w^b) = d_a(v_b w^b): residual {e418:.1e}"));

    // (4.19): d_a gamma_b - [Gamma_a, gamma_b] lies in the span of the gamma_e, and the C solved from it satisfies D_a gamma_b = 0
    let mut e419: f64 = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            let mut r = dgam[a][b].sub(&geo.gsp[a].comm(&geo.gd[b]));
            for e in 0..4 {
                r = r.sub(&geo.gd[e].sj(&geo.c[b][a][e]));
            }
            e419 = e419.max(r.nrm(DEG - 1));
        }
    }
    rep.check("LD4.19", e419 < TOL, format!("d_a gamma_b - [Gamma_a, gamma_b] lies in the span of the gamma_e, so D_a gamma_b = 0 fixes C_ba^e = (1/4) tr[(d_a gamma_b - [Gamma_a, gamma_b]) gamma^e]: residual {e419:.1e}"));
    // (4.20): compare with the printed and with the corrected formula
    let mut r420p: f64 = 0.0;
    let mut r420c: f64 = 0.0;
    for b in 0..4 {
        for a in 0..4 {
            for e in 0..4 {
                let trm = &trdg[a][b][e];
                let ab_e = geo.aa[a][b][e].sr(ETA[e]); // a_ab^e
                let printed = &ab_e.sr(g) + &trm.sr(0.5);
                let corr = &ab_e.sr(2.0 * g) + &trm.sr(0.25);
                r420p = r420p.max((&geo.c[b][a][e] - &printed).nrm(DEG - 1));
                r420c = r420c.max((&geo.c[b][a][e] - &corr).nrm(DEG - 1));
            }
        }
    }
    // the same with the normalization Gamma_a = (1/4) g a_abc gamma^bc
    let gsp_q = spin_conn(&geo.aa, &geo.gbu, 0.25, g);
    let c_q = solve_c(h, &geo.gu, &geo.gd, &gsp_q);
    let mut r420q: f64 = 0.0;
    for b in 0..4 {
        for a in 0..4 {
            for e in 0..4 {
                let corr = &geo.aa[a][b][e].sr(g * ETA[e]) + &trdg[a][b][e].sr(0.25);
                r420q = r420q.max((&c_q[b][a][e] - &corr).nrm(DEG - 1));
            }
        }
    }
    rep.check("LD4.20", r420c < TOL && r420q < TOL && r420p > BIG,
        format!("from (4.15) as printed and (4.19): C_ba^e = 2 g a_ab^e + (1/4) tr[(d_a gamma_b) gamma^e] (residual {r420c:.1e}); with Gamma_a = (1/4) g a_abc gamma^bc instead: C_ba^e = g a_ab^e + (1/4) tr[(d_a gamma_b) gamma^e] (residual {r420q:.1e}); the printed g a_ab^e + (1/2) tr[(d_a gamma_b) gamma^e] fails ({r420p:.3})"));
    // (4.21)-(4.23): the trace term under (4.12) (gamma unchanged, d_a -> (Lambda^-1)_a^f d_f)
    let mut r423id: f64 = 0.0;
    let mut r423p: f64 = 0.0;
    for a in 0..4 {
        let dlla = sum_lin(&dll, a);
        for b in 0..4 {
            for e in 0..4 {
                // (4.21), with Lord's coefficient 1/2 of the trace in (4.20)
                let mut lhs = Jet::zero();
                for f in 0..4 {
                    lhs = &lhs + &trdg[f][b][e].scale(linv(a, f).scale_r(0.5));
                }
                // tensor part of (4.23)
                let mut tens = Jet::zero();
                for f in 0..4 {
                    for gg in 0..4 {
                        for hk in 0..4 {
                            let coef = linv(a, f) * linv(b, gg) * lamb[e * 4 + hk];
                            tens = &tens + &trdg[f][gg][hk].scale(coef.scale_r(0.5));
                        }
                    }
                }
                // gamma_b^e = eta_bb gamma^{be}
                let gbe = geo.gbu[b][e].sr(ETA[b]);
                let extra_true = gbe.mul(&dlla).trace(); // 2 x (1/2) x tr[gamma_b^e (d'_a L) L^-1]
                let extra_printed = gbe.mul(&ldl[a]).trace().sr(0.5); // + (1/2) tr[gamma_b^e L d_a L^-1]
                r423id = r423id.max((&(&lhs - &tens) - &extra_true).nrm(0));
                r423p = r423p.max((&(&lhs - &tens) - &extra_printed).nrm(0));
            }
        }
    }
    rep.check("LD4.23", r423id < TOL && r423p > BIG,
        format!("(4.21) = tensor part of (4.23) + 2c (Lambda^-1)_a^f tr[gamma_b^e (d_f L) L^-1], c = 1/2 the coefficient of the trace in (4.20) (residual {r423id:.1e}); the printed second term + (1/2) tr[gamma_b^e L d_a L^-1] fails ({r423p:.3})"));
    // C is a tensor: C' computed from (4.19) with the transformed objects equals the tensor transform of C
    let mut r_tens: f64 = 0.0;
    for b in 0..4 {
        for a in 0..4 {
            let m = d_new(a, &geo.gd[b]).sub(&g_corr[a].comm(&geo.gd[b]));
            for e in 0..4 {
                let cnew = m.mul(&geo.gu[e]).trace().sr(0.25);
                let mut tl = Jet::zero();
                for f in 0..4 {
                    for gg in 0..4 {
                        for hk in 0..4 {
                            let coef = linv(b, f) * linv(a, gg) * lamb[e * 4 + hk];
                            tl = &tl + &geo.c[f][gg][hk].scale(coef);
                        }
                    }
                }
                r_tens = r_tens.max((&cnew - &tl).nrm(0));
            }
        }
    }
    rep.check("LD4.23b", r_tens < TOL, format!("C_ba^e defined by (4.19) is a tensor under (4.12): C' = (Lambda^-1)_b^f (Lambda^-1)_a^g Lambda^e_h C_fg^h, residual {r_tens:.1e}"));

    // (4.24): C_bae = -C_eab, and the trace form of Lord's argument
    let mut e424: f64 = 0.0;
    let mut emat: f64 = 0.0;
    let mut etr: f64 = 0.0;
    for b in 0..4 {
        for a in 0..4 {
            for e in 0..4 {
                let cbae = geo.c[b][a][e].sr(ETA[e]);
                let ceab = geo.c[e][a][b].sr(ETA[b]);
                e424 = e424.max((&cbae + &ceab).nrm(DEG - 1));
                let m = dgam[a][b].mul(&geo.gd[e]).add(&geo.gd[b].mul(&dgam[a][e]));
                if b != e {
                    emat = emat.max(m.nrm(0));
                }
                etr = etr.max(m.trace().nrm(DEG - 1));
            }
        }
    }
    rep.check("LD4.24", e424 < TOL && etr < TOL && emat > BIG,
        format!("C_bae = -C_eab (residual {e424:.1e}); (d_a gamma_b) gamma_e + gamma_b d_a gamma_e has zero trace ({etr:.1e}) but is not the zero matrix for b != e ({emat:.3}): the argument after (4.24) holds under the trace"));
    // (4.25)
    let mut e425id: f64 = 0.0;
    let mut e425: f64 = 0.0;
    let crand: Vec<Vec<Vec<f64>>> = (0..4).map(|_| (0..4).map(|_| (0..4).map(|_| rng.u()).collect()).collect()).collect();
    for e in 0..4 {
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    for d in 0..4 {
                        // for an arbitrary M_x^f := crand[x][e][f] and for M_x^f := C_xe^f:
                        // M_a^f eps_fbcd + M_b^f eps_afcd + M_c^f eps_abfd + M_d^f eps_abcf = M_f^f eps_abcd
                        let mut s = 0.0;
                        let mut s2 = Jet::zero();
                        let mut tr = 0.0;
                        let mut tr2 = Jet::zero();
                        for f in 0..4 {
                            s += crand[a][e][f] * levi(f, b, c, d) + crand[b][e][f] * levi(a, f, c, d)
                                + crand[c][e][f] * levi(a, b, f, d) + crand[d][e][f] * levi(a, b, c, f);
                            tr += crand[f][e][f];
                            let cf = |x: usize| geo.c[x][e][f].clone();
                            s2 = &s2 + &(&(&cf(a).sr(levi(f, b, c, d)) + &cf(b).sr(levi(a, f, c, d)))
                                + &(&cf(c).sr(levi(a, b, f, d)) + &cf(d).sr(levi(a, b, c, f))));
                            tr2 = &tr2 + &geo.c[f][e][f];
                        }
                        e425id = e425id.max((s - tr * levi(a, b, c, d)).abs());
                        e425 = e425.max(s2.nrm(DEG - 1)).max(tr2.nrm(DEG - 1));
                    }
                }
            }
        }
    }
    rep.check("LD4.25", e425id < TOL && e425 < TOL,
        format!("for any M_a^f: M_a^f eps_fbcd + M_b^f eps_afcd + M_c^f eps_abfd + M_d^f eps_abcf = M_f^f eps_abcd (residual {e425id:.1e}); for M_a^f = C_ae^f of (4.19) the sum and C_fe^f vanish ({e425:.1e}), so D_e eps_abcd = 0 (by (4.17) the four terms carry a minus sign, which does not change the conclusion)"));

    // (4.26)-(4.29): the maps between spinors and tensors commute with D_a
    let mut e426a: f64 = 0.0;
    for a in 0..4 {
        e426a = e426a.max(cL.mul(&geo.gu[a]).mul(&cLi).add(&geo.gu[a].t()).nrm(DEG));
    }
    let e426b = ss2.mul(&cLi).mul(&ss2.t()).sub(&cLi).nrm(DEG);
    let mut e426c: f64 = 0.0;
    for a in 0..4 {
        e426c = e426c.max(geo.gsp[a].mul(&cLi).add(&cLi.mul(&geo.gsp[a].t())).nrm(DEG));
    }
    let mbc: Vec<Vec<JM>> = (0..4).map(|p| (0..4).map(|q| geo.gbd[p][q].mul(&cLi)).collect()).collect();
    let mut e426d: f64 = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                // D_a M_bc = d_a M_bc - Gamma_a M_bc - M_bc Gamma_a^T - C_ba^e M_ec - C_ca^e M_be
                let mut r = da_m(h, a, &mbc[b][c]).sub(&geo.gsp[a].mul(&mbc[b][c])).sub(&mbc[b][c].mul(&geo.gsp[a].t()));
                for e in 0..4 {
                    r = r.sub(&mbc[e][c].sj(&geo.c[b][a][e])).sub(&mbc[b][e].sj(&geo.c[c][a][e]));
                }
                e426d = e426d.max(r.nrm(DEG - 1));
            }
        }
    }
    rep.check("LD4.26", e426a < TOL && e426b < TOL && e426c < TOL && e426d < TOL,
        format!("C gamma^a(x) C^-1 = -gamma^a(x)^T ({e426a:.1e}); S C^-1 S^T = C^-1 for the gauge group ({e426b:.1e}); Gamma_a C^-1 + C^-1 Gamma_a^T = 0 ({e426c:.1e}); D_a (gamma_bc C^-1) = 0 ({e426d:.1e}): D_a commutes with the spinor-tensor maps (2.1), (2.7)"));

    // (4.26)-(4.29) at the point x = 0: the generalized BW equations with Lord's point-dependent Dirac
    // matrices gamma^a(x), his auxiliary fields and the derivative D_a, and their tensor forms.  Only the
    // values and the first derivatives at x = 0 enter.  The random BW fields come from a separate
    // generator, so that the random data of the later checks do not change.
    {
        let h0: Vec<Vec<Cx>> = (0..4).map(|a| (0..4).map(|mu| h[a][mu].v()).collect()).collect();
        // (d_a f)(0) = h_a^mu(0) (d f / d x^mu)(0) for a jet f, and the same for given partial derivatives
        let dfr = |f: &Jet, a: usize| -> Cx {
            let mut s = Z;
            for mu in 0..4 {
                s = s + h0[a][mu] * f.d(mu).v();
            }
            s
        };
        let dfr_n = |grad: &[Cx], a: usize| -> Cx {
            let mut s = Z;
            for mu in 0..4 {
                s = s + h0[a][mu] * grad[mu];
            }
            s
        };
        let g0: Vec<Vec<Cx>> = (0..4).map(|a| geo.gsp[a].val()).collect();
        let c0: Vec<Vec<Vec<Cx>>> =
            (0..4).map(|b| (0..4).map(|a| (0..4).map(|f| geo.c[b][a][f].v()).collect()).collect()).collect();
        let gu0: Vec<Vec<Cx>> = (0..4).map(|a| geo.gu[a].val()).collect();
        let cv = cL.val();
        let cg0: Vec<Vec<Vec<Cx>>> = (0..4).map(|p| (0..4).map(|q| nmul4(&cv, &geo.gbd[p][q].val())).collect()).collect();
        let dcg: Vec<Vec<Vec<Vec<Cx>>>> = (0..4)
            .map(|e| {
                (0..4)
                    .map(|p| {
                        (0..4)
                            .map(|q| {
                                let dm: Vec<Cx> = geo.gbd[p][q].e.iter().map(|x| dfr(x, e)).collect();
                                nmul4(&cv, &dm)
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect();
        let e_re = c0.iter().flat_map(|x| x.iter().flat_map(|y| y.iter())).map(|z| z.im.abs()).fold(0.0, f64::max);
        let mut rng4 = Rng(0x1971_0427_5EED_0001);
        // a random BW field of spin 2: values and partial derivatives of its five components at x = 0
        let v2: Vec<Cx> = (0..5).map(|_| rng4.c().scale_r(0.5)).collect();
        let grad2: Vec<Vec<Cx>> = (0..5).map(|_| (0..4).map(|_| rng4.c().scale_r(0.25)).collect()).collect();
        let p0 = sym4(&v2);
        let dp: Vec<Vec<Cx>> = (0..4).map(|e| sym4(&grad2.iter().map(|g| dfr_n(g, e)).collect::<Vec<Cx>>())).collect();
        let t0 = tens4(&p0, &cg0, &cg0);
        let dt: Vec<Vec<Cx>> = (0..4)
            .map(|e| {
                let x1 = tens4(&dp[e], &cg0, &cg0);
                let x2 = tens4(&p0, &dcg[e], &cg0);
                let x3 = tens4(&p0, &cg0, &dcg[e]);
                (0..256).map(|k| x1[k] + x2[k] + x3[k]).collect()
            })
            .collect();
        let dtc: Vec<Vec<Cx>> = (0..4).map(|e| dframe4(&c0, e, &t0, &dt[e])).collect();
        let dpc: Vec<Vec<Cx>> = (0..4).map(|e| dspin4(&g0[e], &p0, &dp[e])).collect();
        let e_map = (0..4).map(|e| maxdiff(&dtc[e], &tens4(&dpc[e], &cg0, &cg0))).fold(0.0, f64::max);
        let mut e_chi: f64 = 0.0;
        for x in &dpc {
            for a in 0..4 {
                for b in 0..4 {
                    for c in 0..4 {
                        for d in 0..4 {
                            let z = x[i4(a, b, c, d)];
                            if a.max(b).max(c).max(d) > 1 {
                                e_chi = e_chi.max(z.abs());
                            }
                            e_chi = e_chi.max((z - x[i4(b, a, c, d)]).abs()).max((z - x[i4(a, c, b, d)]).abs())
                                .max((z - x[i4(a, b, d, c)]).abs());
                        }
                    }
                }
            }
        }
        // the real tensor A = Re psi, its dual *A, and their derivatives D_e
        let a0 = re_v(&t0);
        let da: Vec<Vec<Cx>> = (0..4).map(|e| dframe4(&c0, e, &a0, &re_v(&dt[e]))).collect();
        let dsa: Vec<Vec<Cx>> = (0..4).map(|e| dframe4(&c0, e, &rdual4(&a0, true), &rdual4(&re_v(&dt[e]), true))).collect();
        let e_dec = (0..4)
            .map(|e| {
                let y: Vec<Cx> = (0..256).map(|k| da[e][k] + I * dsa[e][k]).collect();
                maxdiff(&dtc[e], &y)
            })
            .fold(0.0, f64::max);
        let mut e_w: f64 = 0.0;
        for x in &da {
            let lx = rdual4(x, true);
            let rx = rdual4(x, false);
            e_w = e_w.max(maxdiff(&lx, &rx));
            for a in 0..4 {
                for b in 0..4 {
                    for c in 0..4 {
                        for d in 0..4 {
                            let z = x[i4(a, b, c, d)];
                            e_w = e_w.max((z - x[i4(c, d, a, b)]).abs()).max((z + x[i4(b, a, c, d)]).abs())
                                .max((z + x[i4(b, c, a, d)] + x[i4(c, a, b, d)]).abs());
                        }
                    }
                    let mut tr = Z;
                    for c in 0..4 {
                        tr = tr + x[i4(c, a, b, c)].scale_r(ETA[c]);
                    }
                    e_w = e_w.max(tr.abs());
                }
            }
        }
        // div_bcd = D^a A_abcd, sdiv_bcd = D^a (*A)_abcd, cyc_epqcd = D_e A_pqcd + D_p A_qecd + D_q A_epcd
        let mut div = vec![Z; 64];
        let mut sdiv = vec![Z; 64];
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    for e in 0..4 {
                        div[(b * 4 + c) * 4 + d] = div[(b * 4 + c) * 4 + d] + da[e][i4(e, b, c, d)].scale_r(ETA[e]);
                        sdiv[(b * 4 + c) * 4 + d] = sdiv[(b * 4 + c) * 4 + d] + dsa[e][i4(e, b, c, d)].scale_r(ETA[e]);
                    }
                }
            }
        }
        let cyc = |e: usize, p: usize, q: usize, c: usize, d: usize| -> Cx {
            da[e][i4(p, q, c, d)] + da[p][i4(q, e, c, d)] + da[q][i4(e, p, c, d)]
        };
        let (mut e_al, mut e_b1, mut e_b2, mut s_div, mut s_cyc) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let mut rd = Z;
                    let mut rs = Z;
                    for r in 0..4 {
                        for s in 0..4 {
                            let w = 0.5 * levi(c, d, r, s) * ETA[r] * ETA[s];
                            rd = rd + div[(b * 4 + r) * 4 + s].scale_r(w);
                            rs = rs + sdiv[(b * 4 + r) * 4 + s].scale_r(w);
                        }
                    }
                    e_al = e_al.max((sdiv[(b * 4 + c) * 4 + d] - rd).abs()).max((div[(b * 4 + c) * 4 + d] + rs).abs());
                    let mut ec = Z;
                    for e in 0..4 {
                        for p in 0..4 {
                            for q in 0..4 {
                                ec = ec + cyc(e, p, q, c, d).scale_r(ETA[e] * ETA[p] * ETA[q] * levi(e, b, p, q) / 6.0);
                            }
                        }
                    }
                    e_b1 = e_b1.max((sdiv[(b * 4 + c) * 4 + d] - ec).abs());
                    s_div = s_div.max(div[(b * 4 + c) * 4 + d].abs());
                }
            }
        }
        for e in 0..4 {
            for p in 0..4 {
                for q in 0..4 {
                    for c in 0..4 {
                        for d in 0..4 {
                            let mut x = cyc(e, p, q, c, d);
                            s_cyc = s_cyc.max(x.abs());
                            for r in 0..4 {
                                x = x + sdiv[(r * 4 + c) * 4 + d].scale_r(levi(e, p, q, r) * ETA[r]);
                            }
                            e_b2 = e_b2.max(x.abs());
                        }
                    }
                }
            }
        }
        // the equations at the point as linear equations in X_a = D_a psi, each X_a in the five-dimensional
        // space of symmetric spinors with gamma_5 = +1: gamma^a(0)_A^E X_aEBCD = 0 against eta^ae T(X_e)_abcd = 0
        let mut rs_rows: Vec<Vec<Cx>> = Vec::new();
        let mut rt_rows: Vec<Vec<Cx>> = Vec::new();
        let mut rb_rows: Vec<Vec<Cx>> = Vec::new();
        for lam in 0..4 {
            for k in 0..5 {
                let pb = sym4(&(0..5).map(|i| if i == k { O } else { Z }).collect::<Vec<Cx>>());
                let mut out = vec![Z; 256];
                for a in 0..4 {
                    for b in 0..4 {
                        for c in 0..4 {
                            for d in 0..4 {
                                let mut s = Z;
                                for e in 0..4 {
                                    s = s + gu0[lam][a * 4 + e] * pb[i4(e, b, c, d)];
                                }
                                out[i4(a, b, c, d)] = s;
                            }
                        }
                    }
                }
                let tb = tens4(&pb, &cg0, &cg0);
                let tcol: Vec<Cx> = (0..64).map(|k2| tb[lam * 64 + k2].scale_r(ETA[lam])).collect();
                let mut both = out.clone();
                both.extend(tcol.iter().copied());
                rs_rows.push(out);
                rt_rows.push(tcol);
                rb_rows.push(both);
            }
        }
        let (r2s, r2t, r2b) = (crank(&rs_rows, 1e-9), crank(&rt_rows, 1e-9), crank(&rb_rows, 1e-9));
        rep.check("LD4.27", [e_re, e_map, e_chi, e_dec, e_w, e_al, e_b1, e_b2].iter().all(|&x| x < TOL)
            && r2s == 8 && r2t == 8 && r2b == 8 && s_div.min(s_cyc) > BIG,
            format!("(4.26)-(4.28) at x = 0 with the point-dependent gamma^a(x), Gamma_a and C_ba^e, for a random BW field of spin 2: D_e of the tensor (2.7) built with gamma_ab(x) equals the tensor of D_e psi_ABCD ({e_map:.1e}), and D_e psi_ABCD is symmetric with gamma_5 = +1 ({e_chi:.1e}); C_ba^e is real ({e_re:.1e}) and D_e psi_abcd = D_e A_abcd + i D_e(*A)_abcd, A = Re psi ({e_dec:.1e}); D_e A has the symmetries of A and its left and right duals agree ({e_w:.1e}); gamma^a(0) X_a = 0 and eta^ae T(X_e)_abcd = 0 have the same solutions (ranks {r2s}, {r2t}, stacked {r2b}); with div_bcd = D^a A_abcd (size {s_div:.3}): D^a(*A)_abcd = (1/2) eps_cd^rs div_brs and div_bcd = -(1/2) eps_cd^rs D^a(*A)_ars ({e_al:.1e}); D^a(*A)_abcd = (1/6) eps^e_b^pq D_(e A_pq)cd ({e_b1:.1e}); D_(e A_pq)cd (size {s_cyc:.3}) = -eps_epq^r D^a(*A)_arcd ({e_b2:.1e}): (4.26) <=> (4.27) <=> (4.28)"));

        // spin 1: (4.29).  psi_AB symmetric with gamma_5 = +1 (three components); the map (2.1),
        // psi_ab = -(1/4) (C gamma_ab)^AB psi_AB; f = Re psi_ab
        let v1: Vec<Cx> = (0..3).map(|_| rng4.c().scale_r(0.5)).collect();
        let grad1: Vec<Vec<Cx>> = (0..3).map(|_| (0..4).map(|_| rng4.c().scale_r(0.25)).collect()).collect();
        let sym2 = |v: &[Cx]| -> Vec<Cx> {
            let mut q = vec![Z; 16];
            for a in 0..2 {
                for b in 0..2 {
                    q[a * 4 + b] = v[a + b];
                }
            }
            q
        };
        let tens2 = |q: &[Cx], m: &[Vec<Vec<Cx>>]| -> Vec<Cx> {
            let mut f = vec![Z; 16];
            for a in 0..4 {
                for b in 0..4 {
                    let mut s = Z;
                    for x in 0..16 {
                        s = s + m[a][b][x] * q[x];
                    }
                    f[a * 4 + b] = s.scale_r(-0.25);
                }
            }
            f
        };
        let dframe2 = |e: usize, f: &[Cx], df: &[Cx]| -> Vec<Cx> {
            let mut r = df.to_vec();
            for a in 0..4 {
                for b in 0..4 {
                    for g in 0..4 {
                        r[a * 4 + b] = r[a * 4 + b] - c0[a][e][g] * f[g * 4 + b] - c0[b][e][g] * f[a * 4 + g];
                    }
                }
            }
            r
        };
        let rdual2 = |x: &[Cx]| -> Vec<Cx> {
            let mut r = vec![Z; 16];
            for a in 0..4 {
                for b in 0..4 {
                    for p in 0..4 {
                        for q in 0..4 {
                            r[a * 4 + b] = r[a * 4 + b] + x[p * 4 + q].scale_r(0.5 * levi(a, b, p, q) * ETA[p] * ETA[q]);
                        }
                    }
                }
            }
            r
        };
        let q0 = sym2(&v1);
        let dq: Vec<Vec<Cx>> = (0..4).map(|e| sym2(&grad1.iter().map(|g| dfr_n(g, e)).collect::<Vec<Cx>>())).collect();
        let f0c = tens2(&q0, &cg0);
        let dfc: Vec<Vec<Cx>> = (0..4)
            .map(|e| {
                let x1 = tens2(&dq[e], &cg0);
                let x2 = tens2(&q0, &dcg[e]);
                (0..16).map(|k| x1[k] + x2[k]).collect()
            })
            .collect();
        let dfcc: Vec<Vec<Cx>> = (0..4).map(|e| dframe2(e, &f0c, &dfc[e])).collect();
        let dqc: Vec<Vec<Cx>> = (0..4)
            .map(|e| {
                let mut r = dq[e].clone();
                for a in 0..4 {
                    for b in 0..4 {
                        for x in 0..4 {
                            r[a * 4 + b] = r[a * 4 + b] - g0[e][a * 4 + x] * q0[x * 4 + b] - g0[e][b * 4 + x] * q0[a * 4 + x];
                        }
                    }
                }
                r
            })
            .collect();
        let e1_map = (0..4).map(|e| maxdiff(&dfcc[e], &tens2(&dqc[e], &cg0))).fold(0.0, f64::max);
        let f0 = re_v(&f0c);
        let df: Vec<Vec<Cx>> = (0..4).map(|e| dframe2(e, &f0, &re_v(&dfc[e]))).collect();
        let dsf: Vec<Vec<Cx>> = (0..4).map(|e| dframe2(e, &rdual2(&f0), &rdual2(&re_v(&dfc[e])))).collect();
        let sf0 = rdual2(&f0);
        let mut e1_dec = maxdiff(&f0c, &(0..16).map(|k| f0[k] + I * sf0[k]).collect::<Vec<Cx>>());
        for e in 0..4 {
            e1_dec = e1_dec.max(maxdiff(&dfcc[e], &(0..16).map(|k| df[e][k] + I * dsf[e][k]).collect::<Vec<Cx>>()));
        }
        let div1: Vec<Cx> = (0..4).map(|b| (0..4).fold(Z, |s, e| s + df[e][e * 4 + b].scale_r(ETA[e]))).collect();
        let sdiv1: Vec<Cx> = (0..4).map(|b| (0..4).fold(Z, |s, e| s + dsf[e][e * 4 + b].scale_r(ETA[e]))).collect();
        let cyc1 = |e: usize, p: usize, q: usize| -> Cx { df[e][p * 4 + q] + df[p][q * 4 + e] + df[q][e * 4 + p] };
        let (mut e1_b1, mut e1_b2, mut s1_cyc) = (0.0f64, 0.0f64, 0.0f64);
        for b in 0..4 {
            let mut ec = Z;
            for e in 0..4 {
                for p in 0..4 {
                    for q in 0..4 {
                        ec = ec + cyc1(e, p, q).scale_r(ETA[e] * ETA[p] * ETA[q] * levi(e, b, p, q) / 6.0);
                    }
                }
            }
            e1_b1 = e1_b1.max((sdiv1[b] - ec).abs());
        }
        for e in 0..4 {
            for p in 0..4 {
                for q in 0..4 {
                    let mut x = cyc1(e, p, q);
                    s1_cyc = s1_cyc.max(x.abs());
                    for r in 0..4 {
                        x = x + sdiv1[r].scale_r(levi(e, p, q, r) * ETA[r]);
                    }
                    e1_b2 = e1_b2.max(x.abs());
                }
            }
        }
        let s1_div = div1.iter().map(|z| z.abs()).fold(0.0, f64::max);
        let mut rs_rows: Vec<Vec<Cx>> = Vec::new();
        let mut rt_rows: Vec<Vec<Cx>> = Vec::new();
        let mut rb_rows: Vec<Vec<Cx>> = Vec::new();
        for lam in 0..4 {
            for k in 0..3 {
                let qb = sym2(&(0..3).map(|i| if i == k { O } else { Z }).collect::<Vec<Cx>>());
                let out = nmul4(&gu0[lam], &qb);
                let fb = tens2(&qb, &cg0);
                let tcol: Vec<Cx> = (0..4).map(|n| fb[lam * 4 + n].scale_r(ETA[lam])).collect();
                let mut both = out.clone();
                both.extend(tcol.iter().copied());
                rs_rows.push(out);
                rt_rows.push(tcol);
                rb_rows.push(both);
            }
        }
        let (r1s, r1t, r1b) = (crank(&rs_rows, 1e-9), crank(&rt_rows, 1e-9), crank(&rb_rows, 1e-9));
        rep.check("LD4.29", [e_re, e1_map, e1_dec, e1_b1, e1_b2].iter().all(|&x| x < TOL)
            && r1s == 4 && r1t == 4 && r1b == 4 && s1_div.min(s1_cyc) > BIG,
            format!("(4.29) at x = 0, spin 1: D_e of the tensor (2.1) built with gamma_ab(x) equals the tensor of D_e psi_AB ({e1_map:.1e}); psi_ab = f_ab + i (*f)_ab and D_e psi_ab = D_e f_ab + i D_e(*f)_ab, f = Re psi ({e1_dec:.1e}); gamma^a(0) X_a = 0 and eta^ae T(X_e)_ab = 0 have the same solutions (ranks {r1s}, {r1t}, stacked {r1b}); D^a(*f)_ab = (1/6) eps^e_b^pq D_(e f_pq) ({e1_b1:.1e}); D_(e f_pq) (size {s1_cyc:.3}) = -eps_epq^r D^a(*f)_ar ({e1_b2:.1e}); D^a f_ab has size {s1_div:.3}: the generalized BW equation of spin 1 holds exactly when D^a f_ab = 0 and D_(a f_bc) = 0"));
    }

    // (4.30): gamma^5 invariant under block-diagonal S
    let e430 = ss2.mul(&g5).mul(&ss2i).sub(&g5).nrm(DEG);
    rep.check("LD4.30", e430 < TOL, format!("gamma^5 -> S gamma^5 S^-1 = gamma^5 for S = diag(S, (S^dag)^-1): residual {e430:.1e}"));
    // (4.31): gauge transformation of Gamma_a
    let gl_corr: Vec<JM> = (0..4).map(|a| ss2.mul(&geo.gsp[a]).mul(&ss2i).add(&da_m(h, a, &ss2).mul(&ss2i))).collect();
    let gl_print: Vec<JM> = (0..4).map(|a| ss2.mul(&geo.gsp[a]).mul(&ss2i).add(&ss2.mul(&da_m(h, a, &ss2i)))).collect();
    let psi_g = ss2.mul(&psi);
    let gauge_res = |gnew: &[JM]| -> f64 {
        let mut e: f64 = 0.0;
        for a in 0..4 {
            let lhs = da_m(h, a, &psi_g).sub(&gnew[a].mul(&psi_g));
            let rhs = ss2.mul(&da_m(h, a, &psi).sub(&geo.gsp[a].mul(&psi)));
            e = e.max(lhs.sub(&rhs).nrm(DEG - 1));
        }
        e
    };
    let (r431c, r431p) = (gauge_res(&gl_corr), gauge_res(&gl_print));
    rep.check("LD4.31", r431c < TOL && r431p > BIG,
        format!("D_a psi -> S D_a psi iff Gamma_a -> S Gamma_a S^-1 + (d_a S) S^-1 (residual {r431c:.1e}); the printed + S d_a S^-1, read as S (d_a S^-1), fails ({r431p:.3})"));
    // (4.32)
    let gbd2: Vec<Vec<JM>> = (0..4).map(|b| (0..4).map(|c| ss2.mul(&geo.gbd[b][c]).mul(&ss2i)).collect()).collect();
    let mut r432c: f64 = 0.0;
    let mut r432p: f64 = 0.0;
    let mut r432p2: f64 = 0.0;
    for a in 0..4 {
        let dss = da_m(h, a, &ss2).mul(&ss2i);
        let sds = ss2.mul(&da_m(h, a, &ss2i));
        for b in 0..4 {
            for c in 0..4 {
                let anew = gbd2[b][c].mul(&gl_corr[a]).trace().sr(-0.25 / g);
                let corr = &geo.aa[a][b][c] - &gbd2[b][c].mul(&dss).trace().sr(0.25 / g);
                let printed_old = &geo.aa[a][b][c] - &geo.gbd[b][c].mul(&sds).trace().sr(1.0 / g);
                let printed_new = &geo.aa[a][b][c] - &gbd2[b][c].mul(&sds).trace().sr(1.0 / g);
                r432c = r432c.max((&anew - &corr).nrm(DEG - 1));
                r432p = r432p.max((&anew - &printed_old).nrm(0));
                r432p2 = r432p2.max((&anew - &printed_new).nrm(0));
            }
        }
    }
    rep.check("LD4.32", r432c < TOL && r432p > BIG && r432p2 > BIG,
        format!("a_abc -> a_abc - (1/(4g)) tr[gamma'_bc (d_a S) S^-1] with gamma' = S gamma S^-1 (residual {r432c:.1e}); the printed a_abc - (1/g) tr[gamma_bc S d_a S^-1] fails with the old gamma ({r432p:.3}) and with the new gamma ({r432p2:.3})"));
    // C invariant under the gauge group
    let mut r432b: f64 = 0.0;
    for b in 0..4 {
        let gdb2 = ss2.mul(&geo.gd[b]).mul(&ss2i);
        for a in 0..4 {
            let m = da_m(h, a, &gdb2).sub(&gl_corr[a].comm(&gdb2));
            for e in 0..4 {
                let gue2 = ss2.mul(&geo.gu[e]).mul(&ss2i);
                let cnew = m.mul(&gue2).trace().sr(0.25);
                r432b = r432b.max((&cnew - &geo.c[b][a][e]).nrm(DEG - 1));
            }
        }
    }
    rep.check("LD4.32b", r432b < TOL, format!("the C_ba^e of (4.19) are invariant under the gauge group (4.30), (4.31): residual {r432b:.1e}"));

    // (4.33)-(4.36)
    let mut e436: f64 = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            let mut s = Jet::zero();
            for mu in 0..4 {
                for nu in 0..4 {
                    s = &s + &(&(&h[a][mu] * &geo.gdn[mu][nu]) * &h[b][nu]);
                }
            }
            e436 = e436.max((&s - &Jet::re(et(a, b))).nrm(DEG));
        }
    }
    rep.check("LD4.36", e436 < TOL, format!("with g^(mu nu) = h_a^mu h^(a nu) (4.34): eta_ab = h_a^mu h_b mu (4.36): residual {e436:.1e}"));
    // (4.37), (4.38): consistency of (4.38) with (4.18); metric compatibility; the literal misprint
    let vf: Vec<Jet> = (0..4).map(|_| rpr(&mut rng, 0.5, 4)).collect(); // v^e (frame components)
    let mut vr: Vec<Jet> = vec![Jet::zero(); 4]; // v^rho = h_e^rho v^e
    for r in 0..4 {
        for e in 0..4 {
            vr[r] = &vr[r] + &(&h[e][r] * &vf[e]);
        }
    }
    let mut e438: f64 = 0.0;
    for a in 0..4 {
        for rho in 0..4 {
            // (4.38): D_a v^rho = d_a v^rho + Gamma_{mu a}^rho v^mu, Gamma_{mu a}^rho = Gamma_{mu nu}^rho h_a^nu
            let mut lhs = da(h, a, &vr[rho]);
            for mu in 0..4 {
                for nu in 0..4 {
                    lhs = &lhs + &(&(&geo.ga[mu][nu][rho] * &h[a][nu]) * &vr[mu]);
                }
            }
            // h_b^rho D_a v^b with (4.18)
            let mut rhs = Jet::zero();
            for b in 0..4 {
                let mut dvb = da(h, a, &vf[b]);
                for e in 0..4 {
                    dvb = &dvb + &(&geo.c[e][a][b] * &vf[e]);
                }
                rhs = &rhs + &(&h[b][rho] * &dvb);
            }
            e438 = e438.max((&lhs - &rhs).nrm(DEG - 1));
        }
    }
    let emet = metric_res(&geo.ga, &geo.gdn, DEG - 1);
    let ga_mis = affine(h, &geo.hi, &geo.c, true);
    let emet_mis = metric_res(&ga_mis, &geo.gdn, 0);
    rep.check("LD4.37", e438 < TOL && emet < TOL && emet_mis > BIG,
        format!("with (4.37) read as D_a h_b^rho = d_a h_b^rho - C_ba^rho + Gamma_ba^rho = 0 and (4.38) read as D_a v^rho = d_a v^rho + Gamma_(mu a)^rho v^mu: (4.38) agrees with (4.18) on v^rho = h_e^rho v^e (residual {e438:.1e}) and D_mu g_(rho sigma) = 0 (residual {emet:.1e}); the printed d_a h_a^rho, taken literally, gives a connection that is not metric-compatible ({emet_mis:.3})"));

    // (4.39)-(4.41) with an abstract d_a = H_a^mu d_mu and independent reference vectors h_a^mu
    let dgr = |mu: usize, f: &Jet| {
        // d_mu = h_mu^a d_a
        let mut s = Jet::zero();
        for a in 0..4 {
            s = &s + &(&geo.hi[mu][a] * &da(&hh, a, f));
        }
        s
    };
    let mut yy = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for mu in 0..4 {
        for nu in 0..4 {
            for rho in 0..4 {
                let mut s = Jet::zero();
                for a in 0..4 {
                    for b in 0..4 {
                        for c in 0..4 {
                            s = &s + &(&(&(&geo.hi[mu][a] * &geo.hi[nu][b]) * &xx[a][b][c]) * &h[c][rho]);
                        }
                    }
                    s = &s + &(&(&dgr(mu, &geo.hi[nu][a]) - &dgr(nu, &geo.hi[mu][a])) * &h[a][rho]);
                }
                yy[mu][nu][rho] = s;
            }
        }
    }
    let mut e439: f64 = 0.0;
    for mu in 0..4 {
        for nu in 0..4 {
            let lhs = &dgr(mu, &dgr(nu, &f1)) - &dgr(nu, &dgr(mu, &f1));
            let mut rhs = Jet::zero();
            for rho in 0..4 {
                rhs = &rhs + &(&yy[mu][nu][rho] * &dgr(rho, &f1));
            }
            e439 = e439.max((&lhs - &rhs).nrm(DEG - 2));
        }
    }
    rep.check("LD4.39", e439 < TOL, format!("[d_mu, d_nu] = Y_(mu nu)^rho d_rho with Y = X_(mu nu)^rho + (d_mu h_nu^a - d_nu h_mu^a) h_a^rho: residual {e439:.1e}"));
    // (4.40), (4.41): h_a^mu -> G^mu_nu h_a^nu with an arbitrary invertible G(x)
    let mut gm = vec![vec![Jet::zero(); 4]; 4];
    for mu in 0..4 {
        for nu in 0..4 {
            let mut x = rpr(&mut rng, 0.3, 3);
            if mu == nu {
                x = &x + &Jet::re(1.2);
            }
            gm[mu][nu] = x;
        }
    }
    let det_gm = det4(&val44(&gm));
    let gmi = inv44(&gm); // gmi[a][b] = (G^-1)^a_b
    let mut hn = vec![vec![Jet::zero(); 4]; 4];
    for a in 0..4 {
        for mu in 0..4 {
            for nu in 0..4 {
                hn[a][mu] = &hn[a][mu] + &(&gm[mu][nu] * &h[a][nu]);
            }
        }
    }
    let hni = inv44(&hn);
    let dgr_new = |mu: usize, f: &Jet| {
        let mut s = Jet::zero();
        for a in 0..4 {
            s = &s + &(&hni[mu][a] * &da(&hh, a, f));
        }
        s
    };
    // W^rho_(al la) = d_al G^rho_la - d_la G^rho_al, the combination of (4.41)
    let mut wq = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for rho in 0..4 {
        for al in 0..4 {
            for la in 0..4 {
                wq[rho][al][la] = &dgr(al, &gm[rho][la]) - &dgr(la, &gm[rho][al]);
            }
        }
    }
    let mut e441: f64 = 0.0;
    let mut wsize: f64 = 0.0;
    for mu in 0..4 {
        for nu in 0..4 {
            let lhs = &dgr_new(mu, &dgr_new(nu, &f1)) - &dgr_new(nu, &dgr_new(mu, &f1));
            // Y' = (G^-1)^al_mu (G^-1)^be_nu G^rho_ga Y_(al be)^ga - (G^-1)^al_mu (G^-1)^la_nu W^rho_(al la)
            let mut rhs = Jet::zero();
            for rho in 0..4 {
                let mut y = Jet::zero();
                for al in 0..4 {
                    for be in 0..4 {
                        for ga in 0..4 {
                            y = &y + &(&(&(&gmi[al][mu] * &gmi[be][nu]) * &gm[rho][ga]) * &yy[al][be][ga]);
                        }
                        y = &y - &(&(&gmi[al][mu] * &gmi[be][nu]) * &wq[rho][al][be]);
                    }
                }
                rhs = &rhs + &(&y * &dgr_new(rho, &f1));
                wsize = wsize.max(wq[rho][mu][nu].nrm(0));
            }
            e441 = e441.max((&lhs - &rhs).nrm(DEG - 2));
        }
    }
    rep.check("LD4.41", e441 < TOL && wsize > BIG,
        format!("under (4.40) with an invertible G (det G = {:.3} at x = 0, not 1): Y' = (G^-1)^a_mu (G^-1)^b_nu G^rho_c Y_ab^c - (G^-1)^a_mu (G^-1)^l_nu (d_a G^rho_l - d_l G^rho_a) (residual {e441:.1e}; here the bracket is {wsize:.3}, not zero): Y is a tensor exactly when (4.41) holds", det_gm.re));

    // (4.42)-(4.44): a coordinate transformation y(x) in the case Y = 0 (d_a = h_a^mu d/dx^mu)
    let mut ycoord: Vec<Jet> = Vec::new();
    for mu in 0..4 {
        let mut y = rpr(&mut rng, 0.3, 3);
        y.c[0] = Z;
        let lin = Jet::var(mu).sr(1.3);
        ycoord.push(&y + &lin);
    }
    let gj: Vec<Vec<Jet>> = (0..4).map(|mu| (0..4).map(|nu| ycoord[mu].d(nu)).collect()).collect(); // G^mu_nu = d y^mu / d x^nu
    let gji = inv44(&gj);
    let detg = det4(&val44(&gj));
    let mut hc = vec![vec![Jet::zero(); 4]; 4];
    for a in 0..4 {
        for mu in 0..4 {
            for nu in 0..4 {
                hc[a][mu] = &hc[a][mu] + &(&gj[mu][nu] * &h[a][nu]);
            }
        }
    }
    let hci = inv44(&hc);
    // new connection from (4.37) in the new coordinates; the derivations d_a are unchanged
    let gnew = affine_with(h, &hc, &hci, &geo.c);
    let mut r442: f64 = 0.0;
    let mut r444: f64 = 0.0;
    for mu in 0..4 {
        for nu in 0..4 {
            for rho in 0..4 {
                let mut rhs = Jet::zero();
                for be in 0..4 {
                    let mut br = Jet::zero();
                    for al in 0..4 {
                        for ga in 0..4 {
                            br = &br + &(&(&gji[al][mu] * &geo.ga[al][be][ga]) * &gj[rho][ga]);
                        }
                        br = &br + &(&gj[rho][al] * &gji[al][mu].d(be));
                    }
                    rhs = &rhs + &(&gji[be][nu] * &br);
                }
                r442 = r442.max((&gnew[mu][nu][rho] - &rhs).nrm(0));
                // torsion is a tensor
                let tn = &gnew[mu][nu][rho] - &gnew[nu][mu][rho];
                let mut tt = Jet::zero();
                for al in 0..4 {
                    for be in 0..4 {
                        for ga in 0..4 {
                            let t_old = &geo.ga[al][be][ga] - &geo.ga[be][al][ga];
                            tt = &tt + &(&(&(&gji[al][mu] * &gji[be][nu]) * &gj[rho][ga]) * &t_old);
                        }
                    }
                }
                r444 = r444.max((&tn - &tt).nrm(0));
            }
        }
    }
    rep.check("LD4.42", r442 < TOL,
        format!("Gamma_(mu nu)^rho -> (G^-1)^beta_nu [(G^-1)^alpha_mu Gamma_(alpha beta)^gamma G^rho_gamma + G^rho_alpha d_beta (G^-1)^alpha_mu] for a change of coordinates with det G = {:.3} at x = 0 (not 1): residual {r442:.1e}; the upper index of the first factor is the summed beta", detg.re));
    rep.check("LD4.44", r444 < TOL, format!("T_(mu nu)^rho = Gamma_(mu nu)^rho - Gamma_(nu mu)^rho is a tensor under the same change: residual {r444:.1e}"));

    // torsion, curvature, Christoffel symbol of the connection (4.37)
    let ga = &geo.ga;
    let tor: Vec<Vec<Vec<Jet>>> = (0..4).map(|m| (0..4).map(|n| (0..4).map(|r| &ga[m][n][r] - &ga[n][m][r]).collect()).collect()).collect();
    let rr = curvature(ga);
    // (4.43)
    let mut r443: f64 = 0.0;
    let mut r443p: f64 = 0.0;
    for mu in 0..4 {
        for nu in 0..4 {
            for rho in 0..4 {
                let sym = (&ga[mu][nu][rho] + &ga[nu][mu][rho]).sr(0.5);
                let mut chr = Jet::zero();
                let mut tt = Jet::zero();
                for s in 0..4 {
                    let br = &(&geo.gdn[s][mu].d(nu) + &geo.gdn[nu][s].d(mu)) - &geo.gdn[mu][nu].d(s);
                    chr = &chr + &(&geo.gup[rho][s] * &br).sr(0.5);
                    // T_(nu sigma mu) + T_(mu sigma nu), last index lowered with g
                    let mut tl = Jet::zero();
                    for l in 0..4 {
                        tl = &tl + &(&tor[nu][s][l] * &geo.gdn[l][mu]);
                        tl = &tl + &(&tor[mu][s][l] * &geo.gdn[l][nu]);
                    }
                    tt = &tt + &(&geo.gup[rho][s] * &tl).sr(0.5);
                }
                r443 = r443.max((&sym - &(&chr + &tt)).nrm(DEG - 2));
                r443p = r443p.max((&sym - &chr).nrm(0));
            }
        }
    }
    rep.check("LD4.43", r443 < TOL && r443p > BIG,
        format!("(1/2)(Gamma_(mu nu)^rho + Gamma_(nu mu)^rho) = {{rho mu nu}} + (1/2) g^(rho sigma)(T_(nu sigma mu) + T_(mu sigma nu)) (residual {r443:.1e}); it differs from the Christoffel symbol {{rho mu nu}} alone ({r443p:.3}), so the middle member of the printed (4.43) is correct only without torsion"));
    // (4.45), (4.46): Ricci identity for a covector
    let vc: Vec<Jet> = (0..4).map(|_| rpr(&mut rng, 0.5, 4)).collect();
    let dv: Vec<Vec<Jet>> = (0..4)
        .map(|nu| (0..4).map(|rho| {
            let mut x = vc[rho].d(nu);
            for s in 0..4 {
                x = &x - &(&ga[rho][nu][s] * &vc[s]);
            }
            x
        }).collect())
        .collect();
    // D_m D_n v_p (Lord's convention: D_nu v_rho = d_nu v_rho - Gamma_(rho nu)^sigma v_sigma)
    let ddv = |m: usize, n: usize, p: usize| {
        let mut x = dv[n][p].d(m);
        for l in 0..4 {
            x = &x - &(&ga[n][m][l] * &dv[l][p]);
            x = &x - &(&ga[p][m][l] * &dv[n][l]);
        }
        x
    };
    let mut r445: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            for p in 0..4 {
                let lhs = &ddv(m, n, p) - &ddv(n, m, p);
                let mut rhs = Jet::zero();
                for s in 0..4 {
                    rhs = &rhs + &(&rr[m][n][p][s] * &vc[s]);
                    rhs = &rhs + &(&tor[m][n][s] * &dv[s][p]);
                }
                r445 = r445.max((&lhs - &rhs).nrm(0));
            }
        }
    }
    rep.check("LD4.45", r445 < TOL, format!("[D_mu, D_nu] v_rho = R_(mu nu rho)^sigma v_sigma + T_(mu nu)^sigma D_sigma v_rho with R of (4.46): residual {r445:.1e}"));
    // (4.47), (4.48): spinor
    let gs = &geo.gsg;
    let dps: Vec<JM> = (0..4).map(|n| psi.d(n).sub(&gs[n].mul(&psi))).collect();
    let ddps = |m: usize, n: usize| {
        let mut x = dps[n].d(m).sub(&gs[m].mul(&dps[n]));
        for l in 0..4 {
            x = x.sub(&dps[l].sj(&ga[n][m][l]));
        }
        x
    };
    // gamma^(alpha beta) = h_a^alpha h_b^beta gamma^(ab)
    let gco: Vec<Vec<JM>> = (0..4)
        .map(|al| (0..4).map(|be| {
            let mut gab = JM::zeros(4, 4);
            for a in 0..4 {
                for b in 0..4 {
                    gab = gab.add(&geo.gbu[a][b].sj(&(&h[a][al] * &h[b][be])));
                }
            }
            gab
        }).collect())
        .collect();
    let mut r447: f64 = 0.0;
    let mut r448c: f64 = 0.0;
    let mut r448p: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            let fmn = gs[m].d(n).sub(&gs[n].d(m)).add(&gs[m].comm(&gs[n]));
            let lhs = ddps(m, n).sub(&ddps(n, m));
            let mut rhs = fmn.mul(&psi);
            for s in 0..4 {
                rhs = rhs.add(&dps[s].sj(&tor[m][n][s]));
            }
            r447 = r447.max(lhs.sub(&rhs).nrm(0));
            // R_(mu nu alpha beta) gamma^(alpha beta)
            let mut rg = JM::zeros(4, 4);
            for al in 0..4 {
                for be in 0..4 {
                    let mut rl = Jet::zero();
                    for s in 0..4 {
                        rl = &rl + &(&rr[m][n][al][s] * &geo.gdn[s][be]);
                    }
                    rg = rg.add(&gco[al][be].sj(&rl));
                }
            }
            r448c = r448c.max(fmn.sub(&rg.sr(0.25)).nrm(0));
            r448p = r448p.max(fmn.sub(&rg.sr(0.5)).nrm(0));
        }
    }
    rep.check("LD4.47", r447 < TOL, format!("[D_mu, D_nu] psi = F_(mu nu) psi + T_(mu nu)^sigma D_sigma psi with F_(mu nu) = d_nu Gamma_mu - d_mu Gamma_nu + [Gamma_mu, Gamma_nu] (the right side of (4.48)): residual {r447:.1e}"));
    rep.check("LD4.48", r448c < TOL && r448p > BIG,
        format!("F_(mu nu) = (1/4) R_(mu nu alpha beta) gamma^(alpha beta) (residual {r448c:.1e}); the printed factor 1/2 in (4.47), (4.48) fails ({r448p:.3})"));
    // (4.49): Jacobi identity of the D_mu on a covector (triple covariant derivatives)
    let dddv = |l: usize, m: usize, n: usize, p: usize| {
        // D_l of the rank-3 tensor W_mnp = D_m D_n v_p
        let mut x = ddv(m, n, p).d(l);
        for k in 0..4 {
            x = &x - &(&ga[m][l][k] * &ddv(k, n, p));
            x = &x - &(&ga[n][l][k] * &ddv(m, k, p));
            x = &x - &(&ga[p][l][k] * &ddv(m, n, k));
        }
        x
    };
    let mut r449: f64 = 0.0;
    for (l, m, n) in [(0usize, 1usize, 2usize), (1, 2, 3), (0, 2, 3), (3, 1, 0)] {
        for p in 0..4 {
            let mut s = Jet::zero();
            for (a, b, c) in [(l, m, n), (m, n, l), (n, l, m)] {
                // [D_a, [D_b, D_c]] = D_a D_b D_c - D_a D_c D_b - D_b D_c D_a + D_c D_b D_a
                s = &s + &(&(&dddv(a, b, c, p) - &dddv(a, c, b, p)) - &(&dddv(b, c, a, p) - &dddv(c, b, a, p)));
            }
            r449 = r449.max(s.nrm(0));
        }
    }
    rep.check("LD4.49", r449 < TOL, format!("Jacobi identity [D_mu,[D_rho,D_sigma]] + cyclic = 0 on a covector (an identity of the signed sum of index orders of D D D v): residual {r449:.1e}"));
    // (4.50), (4.51): Bianchi identities; a general connection (no metric) and the connection (4.37)
    let mut gen_conn = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for m in 0..4 {
        for n in 0..4 {
            for p in 0..4 {
                gen_conn[m][n][p] = rpr(&mut rng, 0.4, 3);
            }
        }
    }
    for (id, label, gc) in [("a", "general connection", &gen_conn), ("b", "connection (4.37)", ga)] {
        let tr_: Vec<Vec<Vec<Jet>>> = (0..4).map(|m| (0..4).map(|n| (0..4).map(|r| &gc[m][n][r] - &gc[n][m][r]).collect()).collect()).collect();
        let rc = curvature(gc);
        let mut r450: f64 = 0.0;
        let mut r451p: f64 = 0.0;
        let mut r451c: f64 = 0.0;
        for (l, m, n) in [(0usize, 1usize, 2usize), (0, 1, 3), (0, 2, 3), (1, 2, 3), (2, 1, 0)] {
            for s in 0..4 {
                // (4.51)
                let mut lhs = Jet::zero();
                let mut dt = Jet::zero();
                let mut tt = Jet::zero();
                for (a, b, c) in [(l, m, n), (m, n, l), (n, l, m)] {
                    lhs = &lhs + &rc[a][b][c][s];
                    // D_a T_(bc)^s
                    let mut x = tr_[b][c][s].d(a);
                    for k in 0..4 {
                        x = &x - &(&gc[b][a][k] * &tr_[k][c][s]);
                        x = &x - &(&gc[c][a][k] * &tr_[b][k][s]);
                        x = &x + &(&gc[k][a][s] * &tr_[b][c][k]);
                    }
                    dt = &dt + &x;
                    for k in 0..4 {
                        tt = &tt + &(&tr_[a][b][k] * &tr_[c][k][s]);
                    }
                }
                let printed = &(-&dt) - &tt;
                let corr = &dt + &tt;
                r451p = r451p.max((&lhs - &printed).nrm(0));
                r451c = r451c.max((&lhs - &corr).nrm(0));
                // (4.50)
                for p in 0..4 {
                    let mut dr = Jet::zero();
                    let mut trr = Jet::zero();
                    for (a, b, c) in [(l, m, n), (m, n, l), (n, l, m)] {
                        let mut x = rc[b][c][p][s].d(a);
                        for k in 0..4 {
                            x = &x - &(&gc[b][a][k] * &rc[k][c][p][s]);
                            x = &x - &(&gc[c][a][k] * &rc[b][k][p][s]);
                            x = &x - &(&gc[p][a][k] * &rc[b][c][k][s]);
                            x = &x + &(&gc[k][a][s] * &rc[b][c][p][k]);
                        }
                        dr = &dr + &x;
                        for k in 0..4 {
                            trr = &trr + &(&tr_[a][b][k] * &rc[c][k][p][s]);
                        }
                    }
                    r450 = r450.max((&dr + &trr).nrm(0));
                }
            }
        }
        rep.check(&format!("LD4.50{id}"), r450 < TOL,
            format!("{label}: D_(lambda R_(mu nu))rho^sigma = -T_(lambda mu)^alpha R_(nu) alpha rho^sigma (cyclic sums; the index alpha on T is missing in the print): residual {r450:.1e}"));
        rep.check(&format!("LD4.51{id}"), r451c < TOL && r451p > BIG,
            format!("{label}: R_(lambda mu nu)^sigma = +D_(lambda T_(mu nu))^sigma + T_(lambda mu)^alpha T_(nu) alpha^sigma (cyclic sums; residual {r451c:.1e}); the printed signs (both minus) fail ({r451p:.3})"));
    }

    // ----------------------------------------------------------------------------------
    // The association (item (iv)): Lord's SL(2,C) and the unit bi-quaternions of the project
    // ----------------------------------------------------------------------------------
    type Q = [Cx; 4];
    // product of bi-quaternions b = xi_0 e_0 + xi_j e_j with e_1 e_2 = e_3 (cyclic), e_j^2 = -1
    let qmul = |a: &Q, b: &Q| -> Q {
        [
            a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] + a[2] * b[0] + a[3] * b[1] - a[1] * b[3],
            a[0] * b[3] + a[3] * b[0] + a[1] * b[2] - a[2] * b[1],
        ]
    };
    let qbar = |a: &Q| -> Q { [a[0], -a[1], -a[2], -a[3]] }; // quaternion conjugate
    let qstar = |a: &Q| -> Q { [a[0].conj(), a[1].conj(), a[2].conj(), a[3].conj()] }; // btilde
    let qdag = |a: &Q| -> Q { qbar(&qstar(a)) }; // b^dag
    // M_LL(b) = xi_0 sigma_0 - i (xi_1 sigma_1 + xi_2 sigma_2 + xi_3 sigma_3)
    let mll = |b: &Q| -> JM {
        let mut m = pa[0].scale(b[0]);
        for j in 1..4 {
            m = m.add(&pa[j].scale(-I * b[j]));
        }
        m
    };
    let rand_unit = |rng: &mut Rng| -> Q {
        let b: Q = [rng.c(), rng.c(), rng.c(), rng.c()];
        let n = b[0] * b[0] + b[1] * b[1] + b[2] * b[2] + b[3] * b[3];
        let s = n.sqrt().inv();
        [b[0] * s, b[1] * s, b[2] * s, b[3] * s]
    };
    // L_LL(g)_(mu nu) = (1/2) Re tr(sigma_mu M sigma_nu M^dag)
    let lll = |m: &JM| -> Vec<f64> {
        let mut r = vec![0.0; 16];
        for mu in 0..4 {
            for nu in 0..4 {
                r[mu * 4 + nu] = 0.5 * pa[mu].mul(m).mul(&pa[nu]).mul(&m.dag()).trace().v().re;
            }
        }
        r
    };
    let mut ela1: f64 = 0.0;
    let mut ela2: f64 = 0.0;
    let mut ela3: f64 = 0.0;
    let mut ela5: f64 = 0.0;
    let mut ela6: f64 = 0.0;
    let mut ela7: f64 = 0.0;
    let el = eps2();
    let eli = el.inv();
    let s_of = |q: &Q| mll(&qstar(q)); // Lord's S = M_LL(gtilde)
    for _ in 0..20 {
        let gq = rand_unit(&mut rng);
        let hq = rand_unit(&mut rng);
        // LA01: homomorphism and unimodularity
        ela1 = ela1.max(s_of(&qmul(&gq, &hq)).sub(&s_of(&gq).mul(&s_of(&hq))).nrm(0));
        ela1 = ela1.max((&s_of(&gq).det2() - &Jet::re(1.0)).nrm(0));
        ela1 = ela1.max(mll(&qmul(&gq, &hq)).sub(&mll(&gq).mul(&mll(&hq))).nrm(0));
        // LA02: Lord's 4x4 diag(S, (S^dag)^-1) equals S_LL(g) = diag(M(gtilde), M(g))
        let z = JM::zeros(2, 2);
        let sll = JM::blk(&mll(&qstar(&gq)), &z, &z, &mll(&gq));
        ela2 = ela2.max(ss4(&s_of(&gq)).sub(&sll).nrm(0));
        // LA03: Lord's sigma^mu -> S sigma^mu S^dag is the turning of the canonical frame f -> gtilde f gtilde^dag
        let frames: [Q; 4] = [[O, Z, Z, Z], [Z, I, Z, Z], [Z, Z, I, Z], [Z, Z, Z, I]];
        for (mu, f) in frames.iter().enumerate() {
            ela3 = ela3.max(mll(f).sub(&pa[mu]).nrm(0));
            let gt = qstar(&gq);
            let turned = qmul(&qmul(&gt, f), &qdag(&gt));
            let lord = s_of(&gq).mul(&pa[mu]).mul(&s_of(&gq).dag());
            ela3 = ela3.max(mll(&turned).sub(&lord).nrm(0));
        }
        // LA05: super-loop spinor charges psi'(b) = E^-1 M(b)^T, E = i sigma_2 = eps:
        // psi'(b gbar) = M(g) psi'(b) = (S^dag)^-1 psi'(b) (the law of Lord's chi)
        let bq = [rng.c(), rng.c(), rng.c(), rng.c()];
        let psip = |b: &Q| eli.mul(&mll(b).t());
        let lhs = psip(&qmul(&bq, &qbar(&gq)));
        ela5 = ela5.max(lhs.sub(&mll(&gq).mul(&psip(&bq))).nrm(0));
        ela5 = ela5.max(lhs.sub(&s_of(&gq).dag().inv().mul(&psip(&bq))).nrm(0));
        // LA06: Lord's Lambda of (1.8) for L = S = M(gtilde) equals L_LL(g) (entry [mu][nu] = Lambda_nu^mu)
        let lam_lord = lambda_of(&s_of(&gq));
        let lp = lll(&mll(&gq));
        for k in 0..16 {
            ela6 = ela6.max((lam_lord[k] - Cx::r(lp[k])).abs());
        }
        // LA07: generators: for a pure bi-quaternion u, M(utilde) = (1/4) lambda_(mu nu) sigma^(mu nu)
        // with lambda_(rho nu) = eta_(rho rho) dL_LL/dt [rho][nu] at t = 0 (g = 1 + t u)
        let th: Q = [Z, Cx::new(rng.u(), rng.u()), Cx::new(rng.u(), rng.u()), Cx::new(rng.u(), rng.u())];
        let mu_ = mll(&th);
        let mut dl = vec![0.0; 16];
        for m in 0..4 {
            for n in 0..4 {
                let x = pa[m].mul(&mu_).mul(&pa[n]).add(&pa[m].mul(&pa[n]).mul(&mu_.dag())).trace().v().re;
                dl[m * 4 + n] = 0.5 * x;
            }
        }
        let mut gen = JM::zeros(2, 2);
        for r in 0..4 {
            for n in 0..4 {
                gen = gen.add(&smn[r][n].sr(0.25 * ETA[r] * dl[r * 4 + n]));
            }
        }
        ela7 = ela7.max(mll(&qstar(&th)).sub(&gen).nrm(0));
    }
    rep.check("LA01", ela1 < TOL, format!("g -> S = M_LL(gtilde) maps the unit bi-quaternions homomorphically into SL(2,C) (20 random pairs; M_LL is multiplicative and det S = 1): residual {ela1:.1e}"));
    rep.check("LA02", ela2 < TOL, format!("Lord's 4x4 matrix diag(S, (S^dag)^-1) with S = M_LL(gtilde) equals the project's spinor matrix S_LL(g) = diag(M_LL(gtilde), M_LL(g)): residual {ela2:.1e}"));
    rep.check("LA03", ela3 < TOL, format!("Lord's sigma^mu are the matrices M_LL(f_mu) of the canonical frame (f_0 = e_0, f_j = i e_j), and sigma^mu -> S sigma^mu S^dag is the frame turning f_mu -> gtilde f_mu gtilde^dag: residual {ela3:.1e}"));
    let gch = JM::cst(4, 4, &[-O, Z, Z, Z, Z, -O, Z, Z, Z, Z, O, Z, Z, Z, Z, O]);
    let cll = gL[2].mul(&gL[0]).scale(I);
    let ela4 = g5.add(&gch).nrm(0).max(cll.sub(&cL).nrm(0));
    rep.check("LA04", ela4 < TOL, format!("Lord's gamma^mu of (1.9) are the gamma^mu_LL of the project; gamma^5 = -gamma^ch_LL = -diag(-1,-1,1,1); Lord's C = diag(eps, -eps) = C_LL = i gamma^2_LL gamma^0_LL; eps = E_LL = i sigma_2: residual {ela4:.1e}"));
    rep.check("LA05", ela5 < TOL, format!("the spinor charges of the super-loop, psi'(b) = E_LL^-1 M_LL(b)^T, change under b -> b gbar by M_LL(g) = (S^dag)^-1: they transform as Lord's chi (lower components): residual {ela5:.1e}"));
    rep.check("LA06", ela6 < TOL, format!("Lord's Lorentz matrix of (1.8) for L = M_LL(gtilde), with entry [mu][nu] = Lambda_nu^mu, is the project's L_LL(g) acting on M31: residual {ela6:.1e}"));
    rep.check("LA07", ela7 < TOL, format!("generators: for a pure bi-quaternion u, M_LL(utilde) = (1/4) lambda_(mu nu) sigma^(mu nu) with lambda_(rho nu) = eta_(rho rho) dL_LL/dt (g = 1 + t u): residual {ela7:.1e}"));

    let summary = format!("# SUMMARY {} PASS, {} FAIL; run time {:.1} s", rep.npass, rep.nfail, t0.elapsed().as_secs_f64());
    rep.note(&summary);
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../reports/lord_rust.txt");
    std::fs::write(root, &rep.text).expect("cannot write reports/lord_rust.txt");
}

/// Gamma_{mu nu}^rho of (4.37) for given d_a = h_a^mu d/dx^mu (h) but reference-vector components
/// hc (with inverse hci) in other coordinates: Gamma'_ba^rho = C_ba^e hc_e^rho - d_a hc_b^rho
fn affine_with(h: &[Vec<Jet>], hc: &[Vec<Jet>], hci: &[Vec<Jet>], c: &[Vec<Vec<Jet>>]) -> Vec<Vec<Vec<Jet>>> {
    let mut gba = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for b in 0..4 {
        for a in 0..4 {
            for rho in 0..4 {
                let mut s = -&da(h, a, &hc[b][rho]);
                for e in 0..4 {
                    s = &s + &(&c[b][a][e] * &hc[e][rho]);
                }
                gba[b][a][rho] = s;
            }
        }
    }
    let mut ga = vec![vec![vec![Jet::zero(); 4]; 4]; 4];
    for mu in 0..4 {
        for nu in 0..4 {
            for rho in 0..4 {
                let mut s = Jet::zero();
                for a in 0..4 {
                    for b in 0..4 {
                        s = &s + &(&(&hci[mu][b] * &hci[nu][a]) * &gba[b][a][rho]);
                    }
                }
                ga[mu][nu][rho] = s;
            }
        }
    }
    ga
}
/// R_{m n p}^s = d_n Gamma_{p m}^s - d_m Gamma_{p n}^s + Gamma_{p m}^l Gamma_{l n}^s - Gamma_{p n}^l Gamma_{l m}^s  (4.46)
fn curvature(ga: &[Vec<Vec<Jet>>]) -> Vec<Vec<Vec<Vec<Jet>>>> {
    let mut r = vec![vec![vec![vec![Jet::zero(); 4]; 4]; 4]; 4];
    for m in 0..4 {
        for n in 0..4 {
            for p in 0..4 {
                for s in 0..4 {
                    let mut x = &ga[p][m][s].d(n) - &ga[p][n][s].d(m);
                    for l in 0..4 {
                        x = &x + &(&ga[p][m][l] * &ga[l][n][s]);
                        x = &x - &(&ga[p][n][l] * &ga[l][m][s]);
                    }
                    r[m][n][p][s] = x;
                }
            }
        }
    }
    r
}

// ======================================================================================
// Numbers at the point x = 0 for the checks of (4.26)-(4.29): four-index arrays of complex numbers
// stored flat with the index ((a*4 + b)*4 + c)*4 + d, and 4x4 matrices stored row-major.
// ======================================================================================
fn i4(a: usize, b: usize, c: usize, d: usize) -> usize {
    ((a * 4 + b) * 4 + c) * 4 + d
}
/// totally symmetric spinor with gamma_5 = +1 (all indices 0 or 1) from its five components
fn sym4(v: &[Cx]) -> Vec<Cx> {
    let mut p = vec![Z; 256];
    for a in 0..2 {
        for b in 0..2 {
            for c in 0..2 {
                for d in 0..2 {
                    p[i4(a, b, c, d)] = v[a + b + c + d];
                }
            }
        }
    }
    p
}
/// (D_a psi)_ABCD = d_a psi_ABCD - (Gamma_a)_A^E psi_EBCD - ... on each of the four spinor indices (4.13)
fn dspin4(g: &[Cx], p: &[Cx], dp: &[Cx]) -> Vec<Cx> {
    let mut r = dp.to_vec();
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let mut s = Z;
                    for e in 0..4 {
                        s = s + g[a * 4 + e] * p[i4(e, b, c, d)] + g[b * 4 + e] * p[i4(a, e, c, d)]
                            + g[c * 4 + e] * p[i4(a, b, e, d)] + g[d * 4 + e] * p[i4(a, b, c, e)];
                    }
                    r[i4(a, b, c, d)] = r[i4(a, b, c, d)] - s;
                }
            }
        }
    }
    r
}
/// the map (2.7): T_pqrs = (1/16) psi_ABCD (M1_pq)^AB (M2_rs)^CD
fn tens4(p: &[Cx], m1: &[Vec<Vec<Cx>>], m2: &[Vec<Vec<Cx>>]) -> Vec<Cx> {
    let mut y = vec![Z; 256];
    for pp in 0..4 {
        for q in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let mut s = Z;
                    for a in 0..4 {
                        for b in 0..4 {
                            s = s + m1[pp][q][a * 4 + b] * p[i4(a, b, c, d)];
                        }
                    }
                    y[i4(pp, q, c, d)] = s;
                }
            }
        }
    }
    let mut t = vec![Z; 256];
    for pp in 0..4 {
        for q in 0..4 {
            for r in 0..4 {
                for ss in 0..4 {
                    let mut s = Z;
                    for c in 0..4 {
                        for d in 0..4 {
                            s = s + y[i4(pp, q, c, d)] * m2[r][ss][c * 4 + d];
                        }
                    }
                    t[i4(pp, q, r, ss)] = s.scale_r(1.0 / 16.0);
                }
            }
        }
    }
    t
}
/// D_e T_abcd = d_e T_abcd - C_ae^f T_fbcd - C_be^f T_afcd - C_ce^f T_abfd - C_de^f T_abcf (4.18); c0[b][a][f] = C_ba^f
fn dframe4(c0: &[Vec<Vec<Cx>>], e: usize, t: &[Cx], dt: &[Cx]) -> Vec<Cx> {
    let mut r = dt.to_vec();
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let mut s = Z;
                    for f in 0..4 {
                        s = s + c0[a][e][f] * t[i4(f, b, c, d)] + c0[b][e][f] * t[i4(a, f, c, d)]
                            + c0[c][e][f] * t[i4(a, b, f, d)] + c0[d][e][f] * t[i4(a, b, c, f)];
                    }
                    r[i4(a, b, c, d)] = r[i4(a, b, c, d)] - s;
                }
            }
        }
    }
    r
}
/// the real dual on the first pair, (1/2) eps_ab^pq X_pqcd (first = true), or on the second pair
fn rdual4(x: &[Cx], first: bool) -> Vec<Cx> {
    let mut r = vec![Z; 256];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let mut s = Z;
                    for p in 0..4 {
                        for q in 0..4 {
                            let w = 0.5 * ETA[p] * ETA[q];
                            if first {
                                s = s + x[i4(p, q, c, d)].scale_r(w * levi(a, b, p, q));
                            } else {
                                s = s + x[i4(a, b, p, q)].scale_r(w * levi(c, d, p, q));
                            }
                        }
                    }
                    r[i4(a, b, c, d)] = s;
                }
            }
        }
    }
    r
}
/// real part, kept as complex numbers
fn re_v(x: &[Cx]) -> Vec<Cx> {
    x.iter().map(|z| Cx::r(z.re)).collect()
}
/// largest modulus of the difference of two arrays
fn maxdiff(x: &[Cx], y: &[Cx]) -> f64 {
    x.iter().zip(y).map(|(a, b)| (*a - *b).abs()).fold(0.0, f64::max)
}
/// numeric product of two 4x4 matrices (row-major)
fn nmul4(a: &[Cx], b: &[Cx]) -> Vec<Cx> {
    let mut r = vec![Z; 16];
    for i in 0..4 {
        for j in 0..4 {
            let mut s = Z;
            for k in 0..4 {
                s = s + a[i * 4 + k] * b[k * 4 + j];
            }
            r[i * 4 + j] = s;
        }
    }
    r
}
/// rank of a complex matrix given by its rows (Gaussian elimination with full pivot search per column,
/// relative tolerance rel)
fn crank(rows: &[Vec<Cx>], rel: f64) -> usize {
    let mut m: Vec<Vec<Cx>> = rows.to_vec();
    let scale = m.iter().flat_map(|r| r.iter()).map(|z| z.abs()).fold(0.0, f64::max);
    if scale == 0.0 {
        return 0;
    }
    let ncol = m[0].len();
    let mut rank = 0;
    for c in 0..ncol {
        if rank == m.len() {
            break;
        }
        let mut piv = rank;
        for r in rank..m.len() {
            if m[r][c].abs() > m[piv][c].abs() {
                piv = r;
            }
        }
        if m[piv][c].abs() <= rel * scale {
            continue;
        }
        m.swap(rank, piv);
        let pv = m[rank][c].inv();
        for r in (rank + 1)..m.len() {
            let f = m[r][c] * pv;
            if f.abs() != 0.0 {
                for k in 0..ncol {
                    let y = m[rank][k];
                    m[r][k] = m[r][k] - f * y;
                }
            }
        }
        rank += 1;
    }
    rank
}
