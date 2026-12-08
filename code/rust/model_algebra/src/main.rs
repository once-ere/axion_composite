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
//!     MA04-rs  the Peccei-Quinn rotation mixes Sing and C (at 50 angles), for U = exp(-i a gch) and U = exp(+i a gch)
//!     MA05-rs  Fierz coefficients of the particle-particle channels (256 x 256 complex linear system
//!              solved by Gaussian elimination with partial pivoting): c_S = c_P = 1, no S-P cross term
//!     MA05c-rs all particle-particle coefficients of the contact operator: S, P = 1, vector/axial = -(1/2) eta, tensor 0
//!     MA05b-rs Fierz coefficients of the particle-antiparticle channels: k_SS = -1, k(gch,gch) = +1
//!     MA06-rs  anomaly sums with the charges q1 = +2, q2 = -1
//!     MA07-rs  no charge pair (qL, qR) on a grid of rational numbers satisfies the three requirements
//!              of the single-Dirac-field theorem (an independent search, not a proof)
//!     MA11-rs  the zeugon-photon mixing sum is zero
//!     MA13a-rs the old basis {zeta, D, D3, PQ} is redundant; {zeta, D3, PQ, A3} generates all chiral phases (kernel of order 8)
//!     MA13b-rs condensate and Dirac-mass charges; unbroken U(1)_A3 x U(1)_D3 (A3 exact only at m = 0)
//!     MA13c-rs anomaly traces of the new basis
//!     MA13e-rs the remaining traces with D3 (Tr zeta D3 PQ = 6, Tr zeta D3 A3 = 2) and the 't Hooft traces of A3 x D3
//!     MA13d-rs same-species pairs repulsive in the zeugon ladder
//!     MA13f-rs the unbroken group at m = 0 is (U(1)_A3 x U(1)_D3)/Z_2: A3(pi) = D3(pi) = -1 on every chiral field, no further element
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
    // MA04 (document convention): U = exp(+i a gch) = diag(e^{-ia}, e^{-ia}, e^{ia}, e^{ia}) gives the opposite sign,
    // U^T Sing U = cos 2a Sing + i sin 2a C (the documents write the PQ rotation with exp(+i a gch)).
    let mut e4p: f64 = 0.0;
    for k in 0..50 {
        let a = 0.13 * k as f64;
        let mut u = zero4();
        for j in 0..4 {
            let ph = a * gch[j][j].re;
            u[j][j] = Cx::new(ph.cos(), ph.sin());
        }
        let lhs = mul(&mul(&tr(&u), &sing), &u);
        let rhs = addm(&scale(&sing, Cx::new((2.0 * a).cos(), 0.0)), &scale(&cm, Cx::new(0.0, (2.0 * a).sin())));
        e4p = e4p.max(maxdiff(&lhs, &rhs));
    }
    check("MA04-rs", e4 < 1e-14 && e4p < 1e-14,
          format!("U = exp(-i a gch): U^T Sing U = cos 2a Sing - i sin 2a C; U = exp(+i a gch) (convention of the documents): U^T Sing U = cos 2a Sing + i sin 2a C; 50 angles each (max errors {e4:.1e}, {e4p:.1e})"));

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

    // ---------------- MA13: corrected compact group, basis {zeta, D3, PQ, A3} ----------------
    // charges on the chiral components (Y1L, Y1R, Y2L, Y2R); a field of charge c goes to e^{-i c angle} (the convention of the zeta gauge
    // transformation); PQ with parameter a is Y -> e^{+i a gch} Y, A3 is Y1 -> e^{+i a gch} Y1, Y2 -> e^{-i a gch} Y2
    let zeta = [2i64, 2, -1, -1];
    let dd = [1i64, 1, 1, 1];
    let d3 = [1i64, 1, -1, -1];
    let pqc = [1i64, -1, 1, -1];
    let a3 = [1i64, -1, -1, 1];
    // (a) old basis redundant: 2 zeta = D + 3 D3 on every field
    let redundant = (0..4).all(|f| 2 * zeta[f] == dd[f] + 3 * d3[f] && dd[f] - 2 * zeta[f] == -3 * d3[f]);
    // integer determinant by cofactor expansion
    fn det_i(m: &[[i64; 4]; 4]) -> i64 {
        fn det3(a: [[i64; 3]; 3]) -> i64 {
            a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
        }
        let mut d = 0;
        for c in 0..4 {
            let mut minor = [[0i64; 3]; 3];
            for r in 1..4 {
                let mut cc = 0;
                for k in 0..4 {
                    if k != c {
                        minor[r - 1][cc] = m[r][k];
                        cc += 1;
                    }
                }
            }
            let sgn = if c % 2 == 0 { 1 } else { -1 };
            d += sgn * m[0][c] * det3(minor);
        }
        d
    }
    let mnew = [zeta, d3, pqc, a3];
    let dnew = det_i(&mnew);
    let mut kernel = Vec::new();
    for n0 in 0..8i64 {
        for n1 in 0..8i64 {
            for n2 in 0..8i64 {
                for n3 in 0..8i64 {
                    let n = [n0, n1, n2, n3];
                    if (0..4).all(|f| (0..4).map(|g| n[g] * mnew[g][f]).sum::<i64>().rem_euclid(8) == 0) {
                        kernel.push(n);
                    }
                }
            }
        }
    }
    check("MA13a-rs", redundant && dnew.abs() == 8 && kernel.len() == 8 && kernel.contains(&[0, 0, 4, 4]),
          format!("old basis redundant (2 zeta = D + 3 D3 on every field, D - 2 zeta = -3 D3); det[zeta, D3, PQ, A3] = {dnew}: the four phases generate the whole torus of chiral phases, kernel of order {} containing (PQ, A3) = (pi, pi)", kernel.len()));
    // (b) condensates Delta_LL = Y1L Y2L, Delta_RR = Y1R Y2R and Dirac masses Ybar_R Y_L
    let names = ["zeta", "D3", "PQ", "A3"];
    let mut unb = Vec::new();
    let mut unb_m = Vec::new();
    let mut cond_rows = Vec::new();
    let mut mass_rows = Vec::new();
    for (i, gch) in mnew.iter().enumerate() {
        let c = [gch[0] + gch[2], gch[1] + gch[3]];
        let m = [gch[0] - gch[1], gch[2] - gch[3]];
        cond_rows.push(c);
        mass_rows.push(m);
        if c == [0, 0] {
            unb.push(names[i]);
            if m == [0, 0] {
                unb_m.push(names[i]);
            }
        }
    }
    // the Dirac mass terms Ybar_iR Y_iL (species 1, 2) carry the charge c(Y_iL) - c(Y_iR): (0,0) under zeta and D3, (2,2) under PQ, (2,-2) under A3
    check("MA13b-rs", unb == vec!["D3", "A3"] && unb_m == vec!["D3"] && cond_rows[0] == [1, 1] && cond_rows[2] == [2, -2]
            && mass_rows == vec![[0, 0], [0, 0], [2, 2], [2, -2]],
          format!("condensate charges (Delta_LL, Delta_RR) per generator (zeta, D3, PQ, A3) {:?}; Dirac-mass charges (species 1, species 2) {:?}; unbroken by the condensate: {:?}; also by the Dirac mass: {:?}", cond_rows, mass_rows, unb, unb_m));
    // (f) the unbroken group at m = 0.  The map U(1)_A3 x U(1)_D3 -> cg sends the angles (b, beta3) (in units of 2 pi) to the phases
    // -(a3_f b + d3_f beta3) of the four chiral fields f.  The kernel of this map of tori is Z/d1 x Z/d2, with d1 the gcd of the
    // entries and d1 d2 the gcd of the 2x2 minors of the 4x2 integer matrix (Smith normal form).  Every kernel element t obeys
    // d2 t in Z^2, so the enumeration on the lattice (Z/24)^2 finds all of them.  The subgroup of cg that fixes the condensates
    // Delta_LL = Y1L Y2L and Delta_RR = Y1R Y2R is {(x, y, -x, -y)}, a connected two-torus; it equals the image of the map,
    // because the map to the first two phases (x, y) has determinant 2 and can be inverted for every (x, y).
    fn gcd(a: i64, b: i64) -> i64 { if b == 0 { a.abs() } else { gcd(b, a % b) } }
    let mut g1 = 0i64;
    for f in 0..4 {
        g1 = gcd(gcd(g1, a3[f]), d3[f]);
    }
    let mut g2 = 0i64;
    for f in 0..4 {
        for h2 in (f + 1)..4 {
            g2 = gcd(g2, a3[f] * d3[h2] - a3[h2] * d3[f]);
        }
    }
    let (sd1, sd2) = (g1, g2 / g1);
    let nl = 24i64;
    let mut ker_ad = Vec::new();
    for n1 in 0..nl {
        for n2 in 0..nl {
            if (0..4).all(|f| (a3[f] * n1 + d3[f] * n2).rem_euclid(nl) == 0) {
                ker_ad.push((n1, n2));
            }
        }
    }
    let par = |c: i64| if c.rem_euclid(2) == 0 { 1i64 } else { -1 };
    let a3pi: Vec<i64> = a3.iter().map(|&c| par(c)).collect();
    let d3pi: Vec<i64> = d3.iter().map(|&c| par(c)).collect();
    // matrix of (b, beta3) -> (phase of Y1L, phase of Y1R)
    let m2 = [[-a3[0], -d3[0]], [-a3[1], -d3[1]]];
    let det2 = m2[0][0] * m2[1][1] - m2[0][1] * m2[1][0];
    // inversion for pseudo-random (x, y) (linear congruential generator, fixed seed) and the image of every preimage
    let mut seed: u64 = 20261208;
    let mut rnd = || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (seed >> 11) as f64 / (1u64 << 53) as f64 };
    let frac = |t: f64| { let r = t - t.floor(); if r > 0.5 { r - 1.0 } else { r } };
    let mut inv_err: f64 = 0.0;
    for _ in 0..1000 {
        let (x, y) = (rnd(), rnd());
        let dt = det2 as f64;
        let b = (m2[1][1] as f64 * x - m2[0][1] as f64 * y) / dt;
        let bt = (-(m2[1][0] as f64) * x + m2[0][0] as f64 * y) / dt;
        let ph: Vec<f64> = (0..4).map(|f| -(a3[f] as f64 * b + d3[f] as f64 * bt)).collect();
        for (p, t) in ph.iter().zip([x, y, -x, -y]) {
            inv_err = inv_err.max(frac(p - t).abs());
        }
    }
    check("MA13f-rs", (sd1, sd2) == (1, 2) && ker_ad == vec![(0, 0), (12, 12)] && a3pi == vec![-1; 4] && d3pi == vec![-1; 4]
            && det2.abs() == 2 && inv_err < 1e-12,
          format!("unbroken group at m = 0: the map U(1)_A3 x U(1)_D3 -> cg has Smith invariants ({sd1}, {sd2}), so its kernel is Z_2; on the lattice of angles 2 pi n/24 the kernel is {:?} (in units of 2 pi/24), i.e. (0, 0) and (pi, pi); A3(pi) and D3(pi) both act as {:?} on (Y1L, Y1R, Y2L, Y2R); the stabilizer of both condensates in cg is the connected two-torus (x, y, -x, -y), and the map onto it has determinant {det2} and is inverted for 1000 pseudo-random points with largest phase error {:.1e}: the unbroken group is (U(1)_A3 x U(1)_D3)/Z_2, with no further element", ker_ad, a3pi, inv_err));
    // (c) anomalies over LH Weyl fields (Y1L, (Y1R)^c, Y2L, (Y2R)^c)
    let w = |g: [i64; 4]| [g[0], -g[1], g[2], -g[3]];
    let (zw, pw, aw, dw) = (w(zeta), w(pqc), w(a3), w(d3));
    let t3 = |a: [i64; 4], b: [i64; 4], c: [i64; 4]| (0..4).map(|f| a[f] * b[f] * c[f]).sum::<i64>();
    let one = [1i64; 4];
    let an = [t3(zw, zw, zw), t3(zw, one, one), t3(pw, zw, zw), t3(aw, zw, zw), t3(dw, zw, zw), t3(pw, one, one), t3(aw, one, one), t3(zw, pw, pw), t3(zw, aw, aw), t3(zw, pw, aw)];
    check("MA13c-rs", an == [0, 0, 10, 6, 0, 4, 0, 0, 0, 0] && 3 * an[2] - 5 * an[3] == 0,
          format!("Tr zeta^3, zeta, PQ zeta^2, A3 zeta^2, D3 zeta^2, PQ, A3, zeta PQ^2, zeta A3^2, zeta PQ A3 = {:?}; 3 PQ - 5 A3 is free of the zeta^2 anomaly", an));
    // (c') the remaining mixed traces with one zeugon charge, and the 't Hooft traces of the unbroken group (A3, D3)
    let ane = [t3(zw, dw, dw), t3(zw, dw, pw), t3(zw, dw, aw), t3(dw, one, one), t3(aw, aw, aw), t3(aw, aw, dw), t3(aw, dw, dw), t3(dw, dw, dw)];
    check("MA13e-rs", ane == [0, 6, 2, 0, 0, 0, 0, 0],
          format!("Tr zeta D3^2, zeta D3 PQ, zeta D3 A3, D3, A3^3, A3^2 D3, A3 D3^2, D3^3 = {:?}: two traces linear in zeta are NOT zero (zeta D3 PQ = 6, zeta D3 A3 = 2); the unbroken A3 x D3 has no pure 't Hooft anomaly", ane));
    // (d) particle-particle ladder strength -q_a q_b
    let qs = [2i64, -1];
    let st = [-qs[0] * qs[0], -qs[1] * qs[1], -qs[0] * qs[1]];
    let pa = [qs[0] * qs[0], qs[1] * qs[1], qs[0] * qs[1]];
    check("MA13d-rs", st[0] < 0 && st[1] < 0 && st[2] == 2 && pa == [4, 1, -2],
          format!("particle-particle zeugon ladder strength -q_a q_b for (11, 22, 12) = {:?}: same-species pairs are repulsive, the mixed pair attractive; particle-antiparticle strength +q_a q_b = {:?}", st, pa));

    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../reports/model_algebra_rust.txt");
    std::fs::write(path, format!("model_algebra (Rust)\n{rep}")).expect("cannot write the report");
}
