//! model_algebra -- PROJECT axion_composite, Stage 2: floating-point checks of the algebra of the
//! dark-spinor model, independent of the exact Wolfram Language program `code/wolfram/model_algebra.wl`.
//!
//! The program builds the Dirac matrices of the chiral basis of the project,
//!     gamma^0 = [[0, 1],[1, 0]],  gamma^j = [[0, sigma_j],[-sigma_j, 0]],
//!     gch = i gamma^0 gamma^1 gamma^2 gamma^3 = diag(-1,-1,1,1),
//!     C = i gamma^2 gamma^0,  Sing = C gch,
//! with the metric eta = diag(1,-1,-1,-1), and prints one line per check:
//!     CHECK <id> PASS|FAIL <text>
//! The checks have the same identifiers as in the Wolfram program, with the suffix "-rs":
//!     MA01-rs  Clifford relation and gch
//!     MA02-rs  Lorentz invariance of the pair matrices for 200 random elements of SL(2,C)
//!     MA03-rs  parity of the scalar and pseudoscalar pairs
//!     MA04-rs  the Peccei-Quinn rotation mixes Sing and C (at 50 angles)
//!     MA05-rs  Fierz coefficients of the particle-particle channels (256 x 256 complex linear system
//!              solved by Gaussian elimination with partial pivoting): c_S = c_P = 1, no S-P cross term
//!     MA05c-rs all particle-particle coefficients of the contact operator: S, P = 1, vector/axial = -(1/2) eta, tensor 0
//!     MA05b-rs Fierz coefficients of the particle-antiparticle channels: k_SS = -1, k(gch,gch) = +1
//!     MA06-rs  anomaly sums with the charges q1 = +2, q2 = -1
//!     MA07-rs  no charge pair (qL, qR) on a grid of rational numbers satisfies the three requirements
//!              of the single-Dirac-field theorem (an independent search, not a proof)
//!     MA11-rs  the zeugon-photon mixing sum is zero
//!
//! Run:   cargo run --release --manifest-path code/rust/Cargo.toml -p model_algebra
//! The report is written to reports/model_algebra_rust.txt (path relative to the repository root,
//! found from the location of this crate at compile time).
#![allow(non_snake_case)]

use std::fmt::Write as _;
use std::ops::{Add, Mul, Neg, Sub};

/// A complex number with f64 parts (no external crate is used).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Cx {
    re: f64,
    im: f64,
}
impl Cx {
    const fn new(re: f64, im: f64) -> Self {
        Cx { re, im }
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
const ZERO: Cx = Cx::new(0.0, 0.0);
const ONE: Cx = Cx::new(1.0, 0.0);
const I: Cx = Cx::new(0.0, 1.0);

/// A 4 x 4 complex matrix, row-major.
type M4 = [[Cx; 4]; 4];

fn zero4() -> M4 {
    [[ZERO; 4]; 4]
}
fn id4() -> M4 {
    let mut m = zero4();
    for (k, row) in m.iter_mut().enumerate() {
        row[k] = ONE;
    }
    m
}
fn mul(a: &M4, b: &M4) -> M4 {
    let mut c = zero4();
    for i in 0..4 {
        for j in 0..4 {
            let mut s = ZERO;
            for k in 0..4 {
                s = s + a[i][k] * b[k][j];
            }
            c[i][j] = s;
        }
    }
    c
}
fn scale(a: &M4, z: Cx) -> M4 {
    let mut c = *a;
    for row in c.iter_mut() {
        for x in row.iter_mut() {
            *x = *x * z;
        }
    }
    c
}
fn addm(a: &M4, b: &M4) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = a[i][j] + b[i][j];
        }
    }
    c
}
fn tr(a: &M4) -> M4 {
    let mut c = zero4();
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = a[j][i];
        }
    }
    c
}
fn dag(a: &M4) -> M4 {
    let mut c = zero4();
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = a[j][i].conj();
        }
    }
    c
}
fn maxdiff(a: &M4, b: &M4) -> f64 {
    let mut m: f64 = 0.0;
    for i in 0..4 {
        for j in 0..4 {
            m = m.max((a[i][j] - b[i][j]).abs());
        }
    }
    m
}

/// Build a 4x4 block matrix [[a, b],[c, d]] from 2x2 blocks.
fn blk(a: [[Cx; 2]; 2], b: [[Cx; 2]; 2], c: [[Cx; 2]; 2], d: [[Cx; 2]; 2]) -> M4 {
    let mut m = zero4();
    for i in 0..2 {
        for j in 0..2 {
            m[i][j] = a[i][j];
            m[i][j + 2] = b[i][j];
            m[i + 2][j] = c[i][j];
            m[i + 2][j + 2] = d[i][j];
        }
    }
    m
}

/// Deterministic pseudo-random numbers (a linear congruential generator), so that every run is identical.
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
    }
}

/// Solve the complex linear system A x = b (n x n) by Gaussian elimination with partial pivoting.
/// Returns the solution, or None if a pivot is (numerically) zero.
fn solve(mut a: Vec<Vec<Cx>>, mut b: Vec<Cx>) -> Option<Vec<Cx>> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        for r in col + 1..n {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        if a[piv][col].abs() < 1e-12 {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let inv = a[col][col].inv();
        for r in col + 1..n {
            let f = a[r][col] * inv;
            if f.abs() == 0.0 {
                continue;
            }
            for k in col..n {
                let t = a[col][k];
                a[r][k] = a[r][k] - f * t;
            }
            let t = b[col];
            b[r] = b[r] - f * t;
        }
    }
    let mut x = vec![ZERO; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for k in r + 1..n {
            s = s - a[r][k] * x[k];
        }
        x[r] = s * a[r][r].inv();
    }
    Some(x)
}

fn main() {
    let mut rep = String::new();
    let mut check = |id: &str, ok: bool, text: String| {
        let line = format!("CHECK {} {} {}", id, if ok { "PASS" } else { "FAIL" }, text);
        println!("{line}");
        writeln!(rep, "{line}").unwrap();
    };

    // ---------------- Dirac matrices of the chiral basis ----------------
    let s0 = [[ONE, ZERO], [ZERO, ONE]];
    let s1 = [[ZERO, ONE], [ONE, ZERO]];
    let s2 = [[ZERO, -I], [I, ZERO]];
    let s3 = [[ONE, ZERO], [ZERO, -ONE]];
    let neg2 = |m: [[Cx; 2]; 2]| [[-m[0][0], -m[0][1]], [-m[1][0], -m[1][1]]];
    let z2 = [[ZERO; 2]; 2];
    let sig = [s0, s1, s2, s3];
    let sigbar = [s0, neg2(s1), neg2(s2), neg2(s3)];
    let g: Vec<M4> = (0..4).map(|m| blk(z2, sig[m], sigbar[m], z2)).collect();
    let eta = [1.0, -1.0, -1.0, -1.0];
    let gch = scale(&mul(&mul(&g[0], &g[1]), &mul(&g[2], &g[3])), I);
    let cm = scale(&mul(&g[2], &g[0]), I);
    let sing = mul(&cm, &gch);
    let id = id4();

    // MA01
    let mut err: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            let ac = addm(&mul(&g[m], &g[n]), &mul(&g[n], &g[m]));
            let rhs = if m == n { scale(&id, Cx::new(2.0 * eta[m], 0.0)) } else { zero4() };
            err = err.max(maxdiff(&ac, &rhs));
        }
    }
    let mut gch_expect = zero4();
    for (k, v) in [-1.0, -1.0, 1.0, 1.0].iter().enumerate() {
        gch_expect[k][k] = Cx::new(*v, 0.0);
    }
    check("MA01-rs", err < 1e-15 && maxdiff(&gch, &gch_expect) < 1e-15,
          format!("Clifford relation (max error {err:.1e}) and gch = diag(-1,-1,1,1)"));

    // MA02: random SL(2,C) elements M = [[a,b],[c,(1+b c)/a]]
    let mut rng = Lcg(20261207);
    let mut e2: f64 = 0.0;
    for _ in 0..200 {
        let a = Cx::new(1.0 + 0.5 * rng.next(), 0.5 * rng.next());
        let b = Cx::new(rng.next(), rng.next());
        let c = Cx::new(rng.next(), rng.next());
        let d = (ONE + b * c) * a.inv();
        let m2 = [[a, b], [c, d]];
        // M~ = (M^dagger)^{-1}; for det M = 1, (M^dagger)^{-1} = [[d*, -c*],[-b*, a*]]
        let mt = [[d.conj(), -c.conj()], [-b.conj(), a.conj()]];
        let s = blk(mt, z2, z2, m2);
        e2 = e2.max(maxdiff(&mul(&mul(&tr(&s), &sing), &s), &sing));
        e2 = e2.max(maxdiff(&mul(&mul(&tr(&s), &cm), &s), &cm));
    }
    let anti = maxdiff(&tr(&sing), &scale(&sing, -ONE)).max(maxdiff(&tr(&cm), &scale(&cm, -ONE)));
    check("MA02-rs", e2 < 1e-12 && anti == 0.0,
          format!("S^T Sing S = Sing and S^T C S = C for 200 random SL(2,C) elements (max error {e2:.1e}); both antisymmetric"));

    // MA03
    let p_s = maxdiff(&mul(&mul(&tr(&g[0]), &sing), &g[0]), &sing);
    let p_c = maxdiff(&mul(&mul(&tr(&g[0]), &cm), &g[0]), &scale(&cm, -ONE));
    check("MA03-rs", p_s == 0.0 && p_c == 0.0, "g0^T Sing g0 = +Sing, g0^T C g0 = -C".to_string());

    // MA04: U = exp(-i a gch) is diagonal: diag(e^{ia}, e^{ia}, e^{-ia}, e^{-ia})
    let mut e4: f64 = 0.0;
    for k in 0..50 {
        let a = 0.13 * k as f64;
        let mut u = zero4();
        for j in 0..4 {
            let ph = -a * gch[j][j].re;
            u[j][j] = Cx::new(ph.cos(), ph.sin());
        }
        let lhs = mul(&mul(&tr(&u), &sing), &u);
        let rhs = addm(&scale(&sing, Cx::new((2.0 * a).cos(), 0.0)), &scale(&cm, Cx::new(0.0, -(2.0 * a).sin())));
        e4 = e4.max(maxdiff(&lhs, &rhs));
    }
    check("MA04-rs", e4 < 1e-14, format!("U^T Sing U = cos 2a Sing - i sin 2a C at 50 angles (max error {e4:.1e})"));

    // ---------------- MA05: Fierz rearrangement, particle-particle ----------------
    // basis Gamma_X: 1, gch, g^mu, g^mu gch, sigma^{mu nu} (mu<nu)
    let mut gam: Vec<M4> = vec![id, gch];
    gam.extend(g.iter().cloned());
    for m in 0..4 {
        gam.push(mul(&g[m], &gch));
    }
    for m in 0..4 {
        for n in m + 1..4 {
            let comm = addm(&mul(&g[m], &g[n]), &scale(&mul(&g[n], &g[m]), -ONE));
            gam.push(scale(&comm, Cx::new(0.0, 0.5)));
        }
    }
    let q: Vec<M4> = gam.iter().map(|gx| mul(&cm, gx)).collect();
    let p: Vec<M4> = q.iter().map(|qx| mul(&mul(&g[0], &dag(qx)), &tr(&g[0]))).collect();
    // T[a,b,c,d] = sum_mu eta_mu g^mu_ab g^mu_cd ; unknown c[y][x] multiplies P_y[c][a] Q_x[b][d]
    let idx = |a: usize, b: usize, c: usize, d: usize| ((a * 4 + b) * 4 + c) * 4 + d;
    let mut amat = vec![vec![ZERO; 256]; 256];
    let mut tvec = vec![ZERO; 256];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let r = idx(a, b, c, d);
                    let mut t = ZERO;
                    for m in 0..4 {
                        t = t + Cx::new(eta[m], 0.0) * g[m][a][b] * g[m][c][d];
                    }
                    tvec[r] = t;
                    for y in 0..16 {
                        for x in 0..16 {
                            amat[r][y * 16 + x] = p[y][c][a] * q[x][b][d];
                        }
                    }
                }
            }
        }
    }
    let sol = solve(amat, tvec).expect("Fierz system singular");
    let c_p = sol[0];
    let c_s = sol[16 + 1];
    let cross = sol[1].abs().max(sol[16].abs());
    check("MA05-rs", (c_s - ONE).abs() < 1e-12 && (c_p - ONE).abs() < 1e-12 && cross < 1e-12,
          format!("Fierz particle-particle: c_S = {:.12}, c_P = {:.12}, |S-P cross| = {:.1e}", c_s.re, c_p.re, cross));

    // MA05c: the complete list of particle-particle coefficients c[y][x] of the contact operator (not only S, P).
    // Basis labels, in the order of `gam`: 1, gch, g^0..g^3, g^0 gch..g^3 gch, sigma^{01},02,03,12,13,23.
    let labels = ["1", "gch", "g0", "g1", "g2", "g3", "g0gch", "g1gch", "g2gch", "g3gch", "s01", "s02", "s03", "s12", "s13", "s23"];
    let mut nonzero = Vec::new();
    let mut offdiag: f64 = 0.0;
    for y in 0..16 {
        for x in 0..16 {
            let v = sol[y * 16 + x];
            if v.abs() > 1e-12 {
                nonzero.push(format!("c[{}][{}] = {:.6}{:+.6}i", labels[y], labels[x], v.re, v.im));
                if x != y {
                    offdiag = offdiag.max(v.abs());
                }
            }
        }
    }
    // the operator acts only on the pairs whose matrix C Gamma_X is antisymmetric (Fermi statistics with two different
    // species does not forbid the symmetric ones, so every nonzero coefficient is listed, whatever its symmetry)
    // expected (and verified here): c_S = c_P = 1; vector and axial-vector pairs -(1/2) eta_{mu mu}; tensor pairs 0;
    // nothing off the diagonal.  The contact operator therefore attracts also in the J = 1 pair channels; their
    // competition with the scalar pair is computed by the program `channels` (check CH08).
    let mut dev: f64 = (sol[0] - ONE).abs().max((sol[17] - ONE).abs());
    for m in 0..4 {
        let want = Cx::new(-0.5 * eta[m], 0.0);
        dev = dev.max((sol[(2 + m) * 17] - want).abs()).max((sol[(6 + m) * 17] - want).abs());
    }
    let ten: f64 = (10..16).map(|x| sol[x * 17].abs()).fold(0.0, f64::max);
    check("MA05c-rs", dev < 1e-12 && ten < 1e-12 && offdiag < 1e-12,
          format!("all particle-particle coefficients of the contact operator: S, P = +1; vector, axial-vector = -(1/2) eta_mu_mu; tensor = 0; off-diagonal 0 (max deviation {dev:.1e}, tensor {ten:.1e}, off-diagonal {offdiag:.1e}); list: {}", nonzero.join(", ")));

    // MA05b: particle-antiparticle channels, monomial sign -1, tensor -(G_x)_ad (G_y)_cb
    let mut amat2 = vec![vec![ZERO; 256]; 256];
    let mut tvec2 = vec![ZERO; 256];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let r = idx(a, b, c, d);
                    let mut t = ZERO;
                    for m in 0..4 {
                        t = t + Cx::new(eta[m], 0.0) * g[m][a][b] * g[m][c][d];
                    }
                    tvec2[r] = t;
                    for x in 0..16 {
                        for y in 0..16 {
                            amat2[r][x * 16 + y] = -(gam[x][a][d] * gam[y][c][b]);
                        }
                    }
                }
            }
        }
    }
    let sol2 = solve(amat2, tvec2).expect("Fierz system 2 singular");
    check("MA05b-rs", (sol2[0] + ONE).abs() < 1e-12 && (sol2[17] - ONE).abs() < 1e-12,
          format!("Fierz particle-antiparticle: k_SS = {:.12}, k(gch,gch) = {:.12}", sol2[0].re, sol2[17].re));

    // ---------------- MA06: anomalies ----------------
    let (q1, q2) = (2i64, -1i64);
    // left-handed Weyl fields Y1L, (Y1R)^c, Y2L, (Y2R)^c: zeta charges and PQ charges
    let zt = [q1, -q1, q2, -q2];
    let pq = [1i64, 1, 1, 1];
    let a_z3: i64 = zt.iter().map(|z| z * z * z).sum();
    let a_z: i64 = zt.iter().sum();
    let a_pqzz: i64 = zt.iter().zip(pq.iter()).map(|(z, p)| p * z * z).sum();
    let a_pq: i64 = pq.iter().sum();
    check("MA06-rs", a_z3 == 0 && a_z == 0,
          format!("Tr Q^3 = {a_z3}, Tr Q = {a_z}; global PQ: Tr PQ Q^2 = {a_pqzz}, Tr PQ = {a_pq}"));

    // ---------------- MA07: independent search on a rational grid ----------------
    // (qL, qR) = (i/6, j/6), |i|,|j| <= 60, not both zero
    let mut found = 0;
    for i in -60i64..=60 {
        for j in -60i64..=60 {
            if i == 0 && j == 0 {
                continue;
            }
            let (a, b) = (i, -j); // LH Weyl charges, in units of 1/6
            let anomaly_free = a * a * a + b * b * b == 0 && a + b == 0;
            let attractive = i * j > 0;
            let charged = i != j;
            if anomaly_free && attractive && charged {
                found += 1;
            }
        }
    }
    check("MA07-rs", found == 0,
          format!("no (qL, qR) on the grid {{k/6 : |k| <= 60}}^2 meets all three requirements (solutions found: {found})"));

    // ---------------- MA11: zeugon-photon mixing ----------------
    // q_zeta(f) * Q_em(f), Q_em in units of 1/3: dark spinors (q1, 0), (q2, 0); one SM generation (0, Q)
    let fields: Vec<(i64, i64)> = vec![(q1, 0), (q2, 0), (0, 2), (0, -1), (0, -3), (0, 0)];
    let mix: i64 = fields.iter().map(|(z, e)| z * e).sum();
    check("MA11-rs", mix == 0, format!("Sum_f q_zeta(f) Q_em(f) = {mix}"));

    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../reports/model_algebra_rust.txt");
    std::fs::write(path, format!("model_algebra (Rust)\n{rep}")).expect("cannot write the report");
}
