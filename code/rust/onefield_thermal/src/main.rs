//! Thermal quasi-particles of the one-field model as dark matter (set C), Rust, standard library only.
//!
//! The same physics as code/python/onefield_thermal.py (see its docstring for the Lagrangian, the Feynman rules and the
//! Boltzmann equation), computed differently where possible:
//!   Python                                          this program
//!   trace Tr[(p2slash - m) G (p1slash + m) Gbar]    explicit helicity spinors u(p1, xi), v(p2, eta), |vbar G u|^2 summed
//!   Gauss-Legendre with 16 nodes in cos theta       Gauss-Legendre with 24 nodes
//!   Simpson in w = sqrt(z), 200 nodes               trapezoid in w, 600 nodes
//!   backward Euler, 1000 and 2000 steps             backward Euler, 1500 and 3000 steps
//! CHECKS
//!   RT01  derivative and non-derivative axion couplings give the same sum |M|^2 (a a, Z a)
//!   RT02  equivalence theorem: longitudinal zeugons against the eaten phase at high energy
//!   RT03  near threshold a a and Z a are p-wave (sigma v grows as v^2), Z Z is s-wave; all four rows
//!   RT04  <sigma v> at x' = 20 agrees with the Python report
//!   RT06  sum |M(a a)|^2 bounded at high energy; grows like s with the sigma exchange reversed
//!   RT05  Lambda_UV for Omega h^2 = 0.120 at xi_h = 1, the ACT bound, 0.5, 0.3 agrees with the Python report
#![allow(non_snake_case, non_camel_case_types, non_upper_case_globals)]

use std::f64::consts::PI;
use std::fs;
use std::ops::{Add, Mul, Sub};

#[derive(Clone, Copy, Debug)]
struct Cx {
    re: f64,
    im: f64,
}
impl Cx {
    fn new(re: f64, im: f64) -> Cx {
        Cx { re, im }
    }
    fn r(re: f64) -> Cx {
        Cx { re, im: 0.0 }
    }
    fn conj(self) -> Cx {
        Cx { re: self.re, im: -self.im }
    }
    fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
    fn inv(self) -> Cx {
        let n = self.norm2();
        Cx { re: self.re / n, im: -self.im / n }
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
impl Mul<f64> for Cx {
    type Output = Cx;
    fn mul(self, o: f64) -> Cx {
        Cx::new(self.re * o, self.im * o)
    }
}

const ZERO: Cx = Cx { re: 0.0, im: 0.0 };
const I: Cx = Cx { re: 0.0, im: 1.0 };
type M4 = [[Cx; 4]; 4];
type P4 = [f64; 4];

fn mm(a: &M4, b: &M4) -> M4 {
    let mut c = [[ZERO; 4]; 4];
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
fn madd(a: &M4, b: &M4) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = a[i][j] + b[i][j];
        }
    }
    c
}
fn msc(z: Cx, a: &M4) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = z * a[i][j];
        }
    }
    c
}
fn ident() -> M4 {
    let mut c = [[ZERO; 4]; 4];
    for (i, row) in c.iter_mut().enumerate() {
        row[i] = Cx::r(1.0);
    }
    c
}
fn from_re(r: [[f64; 4]; 4]) -> M4 {
    let mut c = [[ZERO; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = Cx::r(r[i][j]);
        }
    }
    c
}

struct Gam {
    g: [M4; 4],
    g5: M4,
}
fn gammas() -> Gam {
    let g0 = from_re([[0., 0., 1., 0.], [0., 0., 0., 1.], [1., 0., 0., 0.], [0., 1., 0., 0.]]);
    let g1 = from_re([[0., 0., 0., 1.], [0., 0., 1., 0.], [0., -1., 0., 0.], [-1., 0., 0., 0.]]);
    let mut g2 = [[ZERO; 4]; 4];
    g2[0][3] = Cx::new(0.0, -1.0);
    g2[1][2] = Cx::new(0.0, 1.0);
    g2[2][1] = Cx::new(0.0, 1.0);
    g2[3][0] = Cx::new(0.0, -1.0);
    let g3 = from_re([[0., 0., 1., 0.], [0., 0., 0., -1.], [-1., 0., 0., 0.], [0., 1., 0., 0.]]);
    let g5 = from_re([[-1., 0., 0., 0.], [0., -1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]]);
    Gam { g: [g0, g1, g2, g3], g5 }
}
fn slash(gm: &Gam, p: &P4) -> M4 {
    let mut c = [[ZERO; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = gm.g[0][i][j] * p[0] - gm.g[1][i][j] * p[1] - gm.g[2][i][j] * p[2] - gm.g[3][i][j] * p[3];
        }
    }
    c
}
fn dot(a: &P4, b: &P4) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn sub4(a: &P4, b: &P4) -> P4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

#[derive(Clone, Copy)]
struct Sp {
    m: f64,
    F: f64,
    c: f64,
    q: f64,
    B: f64,
    A: f64,
    C: f64,
    M: f64,
    ms: f64,
    gs: f64,
    d: f64,
}

fn g_z() -> f64 {
    (2.0 * PI * PI * 0.05f64).sqrt()
}

/// rows: Delta_L, Delta_R, M_zeta, F_L, F_R, f_a, m_sigma_L, m_sigma_R (reports/onefield_superfluid_table.txt, SF06/07/11)
fn species(v: [f64; 8]) -> [Sp; 2] {
    let g = g_z();
    let [dl, dr, mz, fl, fr, fa, msl, msr] = v;
    let mk = |m: f64, F: f64, c: f64, q: f64, ms: f64| -> Sp {
        let (B, A, C) = (F * c * c, 4.0 * F * c * q * g, 4.0 * F * q * q * g * g);
        let M = mz;
        let gs = B * B * ms.powi(3) / (32.0 * PI)
            + A * A * (ms * ms - M * M).powi(3) / (64.0 * PI * ms.powi(3) * M * M)
            + C * C / (8.0 * PI * ms) * (1.0 - 4.0 * M * M / (ms * ms)).sqrt() * (2.0 + (ms * ms - 2.0 * M * M).powi(2) / (4.0 * M.powi(4)));
        Sp { m, F, c, q, B, A, C, M, ms, gs, d: 2.0 * q * g / M }
    };
    [mk(dl, fl, fa / (fl * fl), 2.0, msl), mk(dr, fr, -2.0 * fa / (fr * fr), 1.0, msr)]
}

#[derive(Clone, Copy, PartialEq)]
enum Fin {
    AA,
    ZA,
    ZZ,
    GG,
    GA,
}

fn prop(gm: &Gam, q: &P4, m: f64) -> M4 {
    let den = dot(q, q) - m * m;
    msc(I * (1.0 / den), &madd(&slash(gm, q), &msc(Cx::r(m), &ident())))
}

#[allow(clippy::too_many_arguments)]
fn g_matrix(gm: &Gam, sp: &Sp, fin: Fin, p1: &P4, p2: &P4, k1: &P4, k2: &P4, e1: &P4, e2: &P4, deriv: bool) -> M4 {
    let m = sp.m;
    let pt = [p1[0] + p2[0], p1[1] + p2[1], p1[2] + p2[2], p1[3] + p2[3]];
    let s = dot(&pt, &pt);
    let ps = I * Cx::new(s - sp.ms * sp.ms, sp.ms * sp.gs).inv();
    let ys = Cx::new(0.0, -m / sp.F);
    let va = |k: &P4, cc: f64| -> M4 {
        if deriv {
            msc(Cx::r(-cc / 2.0), &mm(&slash(gm, k), &gm.g5))
        } else {
            msc(Cx::r(m * cc), &gm.g5)
        }
    };
    let vz = |e: &P4| -> M4 { msc(I * (sp.q * g_z()), &mm(&slash(gm, e), &gm.g5)) };
    let id = ident();
    let zero = [[ZERO; 4]; 4];
    let (v1, v2, cont, sv) = match fin {
        Fin::AA => (va(k1, sp.c), va(k2, sp.c), if deriv { zero } else { msc(I * (m * sp.c * sp.c), &id) }, I * (-2.0 * sp.B * dot(k1, k2))),
        Fin::GG => (va(k1, sp.d), va(k2, sp.d), msc(I * (m * sp.d * sp.d), &id), I * (-2.0 * sp.F * sp.d * sp.d * dot(k1, k2))),
        Fin::GA => (va(k1, sp.d), va(k2, sp.c), msc(I * (m * sp.c * sp.d), &id), I * (-2.0 * sp.F * sp.c * sp.d * dot(k1, k2))),
        Fin::ZA => (vz(e1), va(k2, sp.c), zero, Cx::r(-sp.A * dot(e1, k2))),
        Fin::ZZ => (vz(e1), vz(e2), zero, I * (2.0 * sp.C * dot(e1, e2))),
    };
    let t = mm(&v2, &mm(&prop(gm, &sub4(p1, k1), m), &v1));
    let u = mm(&v1, &mm(&prop(gm, &sub4(p1, k2), m), &v2));
    madd(&madd(&t, &u), &madd(&cont, &msc(ys * ps * sv, &id)))
}

/// sum over helicities of |vbar(p2, eta) G u(p1, xi)|^2 with p1 along +z, p2 along -z (spinors of Peskin and Schroeder)
fn spinsum(gm: &Gam, g: &M4, e: f64, p: f64) -> f64 {
    let (a, b) = ((e - p).max(0.0).sqrt(), (e + p).sqrt());
    let mut tot = 0.0;
    for xs in 0..2 {
        // u(p1, xi) = (sqrt(p.sigma) xi, sqrt(p.sigmabar) xi), p.sigma = diag(E - p, E + p)
        let u: [Cx; 4] = if xs == 0 { [Cx::r(a), ZERO, Cx::r(b), ZERO] } else { [ZERO, Cx::r(b), ZERO, Cx::r(a)] };
        for es in 0..2 {
            // v(p2, eta) = (sqrt(p2.sigma) eta, -sqrt(p2.sigmabar) eta), p2.sigma = diag(E + p, E - p)
            let v: [Cx; 4] = if es == 0 { [Cx::r(b), ZERO, Cx::r(-a), ZERO] } else { [ZERO, Cx::r(a), ZERO, Cx::r(-b)] };
            let mut vbar = [ZERO; 4];
            for (j, vb) in vbar.iter_mut().enumerate() {
                for k in 0..4 {
                    *vb = *vb + v[k].conj() * gm.g[0][k][j];
                }
            }
            let mut amp = ZERO;
            for i in 0..4 {
                for j in 0..4 {
                    amp = amp + vbar[i] * g[i][j] * u[j];
                }
            }
            tot += amp.norm2();
        }
    }
    tot
}

fn pols(k: &P4, M: f64) -> [P4; 3] {
    let kk = (k[1] * k[1] + k[2] * k[2] + k[3] * k[3]).sqrt();
    let n = [k[1] / kk, k[2] / kk, k[3] / kk];
    let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let pr = a[0] * n[0] + a[1] * n[1] + a[2] * n[2];
    let mut e1 = [a[0] - pr * n[0], a[1] - pr * n[1], a[2] - pr * n[2]];
    let l = (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]).sqrt();
    e1 = [e1[0] / l, e1[1] / l, e1[2] / l];
    let e2 = [n[1] * e1[2] - n[2] * e1[1], n[2] * e1[0] - n[0] * e1[2], n[0] * e1[1] - n[1] * e1[0]];
    [[0.0, e1[0], e1[1], e1[2]], [0.0, e2[0], e2[1], e2[2]], [kk / M, k[0] / M * n[0], k[0] / M * n[1], k[0] / M * n[2]]]
}

struct Kin {
    p1: P4,
    p2: P4,
    k1: P4,
    k2: P4,
    e: f64,
    pi: f64,
    pf: f64,
}
fn kin(sqs: f64, m: f64, m1: f64, m2: f64, cth: f64) -> Kin {
    let pi = (sqs * sqs / 4.0 - m * m).sqrt();
    let pf = ((sqs * sqs - (m1 + m2).powi(2)) * (sqs * sqs - (m1 - m2).powi(2))).sqrt() / (2.0 * sqs);
    let sth = (1.0 - cth * cth).max(0.0).sqrt();
    let n = [sth * 0.3f64.cos(), sth * 0.3f64.sin(), cth];
    Kin {
        p1: [sqs / 2.0, 0.0, 0.0, pi],
        p2: [sqs / 2.0, 0.0, 0.0, -pi],
        k1: [(pf * pf + m1 * m1).sqrt(), pf * n[0], pf * n[1], pf * n[2]],
        k2: [(pf * pf + m2 * m2).sqrt(), -pf * n[0], -pf * n[1], -pf * n[2]],
        e: sqs / 2.0,
        pi,
        pf,
    }
}

fn fmass(sp: &Sp, f: Fin) -> (f64, f64) {
    match f {
        Fin::AA => (0.0, 0.0),
        Fin::ZA => (sp.M, 0.0),
        _ => (sp.M, sp.M),
    }
}

fn sumsq(gm: &Gam, sp: &Sp, f: Fin, sqs: f64, cth: f64, deriv: bool) -> f64 {
    let (m1, m2) = fmass(sp, f);
    let k = kin(sqs, sp.m, m1, m2, cth);
    let z = [0.0; 4];
    match f {
        Fin::AA => spinsum(gm, &g_matrix(gm, sp, f, &k.p1, &k.p2, &k.k1, &k.k2, &z, &z, deriv), k.e, k.pi),
        Fin::ZA => pols(&k.k1, sp.M).iter().map(|e| spinsum(gm, &g_matrix(gm, sp, f, &k.p1, &k.p2, &k.k1, &k.k2, e, &z, deriv), k.e, k.pi)).sum(),
        _ => {
            let (a, b) = (pols(&k.k1, sp.M), pols(&k.k2, sp.M));
            let mut t = 0.0;
            for e in a.iter() {
                for e2 in b.iter() {
                    t += spinsum(gm, &g_matrix(gm, sp, f, &k.p1, &k.p2, &k.k1, &k.k2, e, e2, deriv), k.e, k.pi);
                }
            }
            t
        }
    }
}

fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let (mut xs, mut ws) = (Vec::new(), Vec::new());
    for i in 1..=n {
        let mut x = (PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-15 {
                break;
            }
        }
        xs.push(x);
        ws.push(2.0 / ((1.0 - x * x) * dp * dp));
    }
    (xs, ws)
}

fn sigma_pi2(gm: &Gam, gl: &(Vec<f64>, Vec<f64>), sp: &Sp, f: Fin, sqs: f64) -> f64 {
    let (m1, m2) = fmass(sp, f);
    if sqs <= m1 + m2 {
        return 0.0;
    }
    let k = kin(sqs, sp.m, m1, m2, 0.0);
    let ang: f64 = 2.0 * PI * gl.0.iter().zip(gl.1.iter()).map(|(x, w)| w * sumsq(gm, sp, f, sqs, *x, false)).sum::<f64>() / 4.0;
    let S = if f == Fin::ZA { 1.0 } else { 0.5 };
    S * k.pf * k.pi * ang / (64.0 * PI * PI * sqs * sqs)
}

fn sv_thr(gm: &Gam, gl: &(Vec<f64>, Vec<f64>), sp: &Sp, f: Fin, v: f64) -> f64 {
    let pi = sp.m * v / (1.0 - v * v).sqrt();
    let sqs = 2.0 * (sp.m * sp.m + pi * pi).sqrt();
    sigma_pi2(gm, gl, sp, f, sqs) / (pi * pi) * 2.0 * v
}

fn kscaled(n: f64, x: f64) -> f64 {
    let tmax = (1.0 + 60.0 / x).acosh();
    let nn = 600;
    let h = tmax / nn as f64;
    let mut tot = 0.5 * (1.0 + (-x * (tmax.cosh() - 1.0)).exp() * (n * tmax).cosh());
    for i in 1..nn {
        let t = i as f64 * h;
        tot += (-x * (t.cosh() - 1.0)).exp() * (n * t).cosh();
    }
    tot * h
}

struct Tab {
    us: Vec<f64>,
    vals: Vec<f64>,
}
fn w_table(gm: &Gam, gl: &(Vec<f64>, Vec<f64>), sp: &Sp) -> Tab {
    let mut us = vec![0.0];
    let mut vals = vec![0.0];
    let mut u: f64 = 0.008;
    while u < 3.0 {
        let sqs = 2.0 * sp.m * (1.0 + u * u).sqrt();
        us.push(u);
        vals.push([Fin::AA, Fin::ZA, Fin::ZZ].iter().map(|f| sigma_pi2(gm, gl, sp, *f, sqs)).sum());
        u *= 1.08;
    }
    Tab { us, vals }
}
fn interp(t: &Tab, u: f64) -> f64 {
    if u >= *t.us.last().unwrap() {
        return *t.vals.last().unwrap();
    }
    let k = t.us.partition_point(|&x| x <= u) - 1;
    let w = (u - t.us[k]) / (t.us[k + 1] - t.us[k]);
    t.vals[k] + w * (t.vals[k + 1] - t.vals[k])
}
fn sigv(sp: &Sp, t: &Tab, xp: f64) -> f64 {
    let m = sp.m;
    let tp = m / xp;
    let k2 = kscaled(2.0, xp);
    let (nn, wmax) = (600usize, 50f64.sqrt());
    let h = wmax / nn as f64;
    let mut tot = 0.0;
    for i in 1..=nn {
        let w = i as f64 * h;
        let z = w * w;
        let sqs = 2.0 * m + z * tp;
        let u = (sqs * sqs / (4.0 * m * m) - 1.0).max(0.0).sqrt();
        let f = (-z).exp() * 4.0 * kscaled(1.0, sqs / tp) * sqs * 2.0 * sqs * tp * 2.0 * w * interp(t, u);
        tot += if i == nn { 0.5 * f } else { f } * h;
    }
    tot / (8.0 * m.powi(4) * tp * k2 * k2)
}

fn s_dof(x: f64, fermion: bool) -> f64 {
    if x > 60.0 {
        return 0.0;
    }
    let (nn, pmax) = (800usize, 40.0 + x);
    let mut tot = 0.0;
    for i in 1..nn {
        let p = pmax * i as f64 / nn as f64;
        let e = (p * p + x * x).sqrt();
        let f = 1.0 / (e.exp() + if fermion { 1.0 } else { -1.0 });
        tot += p * p * (e + p * p / (3.0 * e)) * f;
    }
    tot * pmax / nn as f64 / (2.0 * PI * PI) / (2.0 * PI * PI / 45.0)
}

fn main() {
    let gm = gammas();
    let gl = gauss_legendre(24);
    let mut out: Vec<String> = Vec::new();
    let mut check = |id: &str, ok: bool, msg: String| {
        let l = format!("CHECK {} {}  {}", id, if ok { "PASS" } else { "FAIL" }, msg);
        println!("{}", l);
        out.push(l);
    };
    let rows: [(&str, [f64; 8]); 4] = [
        ("CJT Feynman", [0.180901, 0.277806, 0.157709, 0.033913, 0.041230, 0.017616, 0.360223, 0.462403]),
        ("HS Feynman", [0.196681, 0.282870, 0.157211, 0.033769, 0.041220, 0.017592, 2.0 * 0.196681, 2.0 * 0.282870]),
        ("KS Feynman", [0.206256, 0.285229, 0.160682, 0.034738, 0.041387, 0.017778, 0.345993, 0.458528]),
        ("CJT Landau", [0.216848, 0.285480, 0.168830, 0.037026, 0.041671, 0.018158, 0.403361, 0.468487]),
    ];
    let sps = species(rows[0].1);
    let names = ["L", "R"];

    // RT01
    let mut dev: f64 = 0.0;
    for sp in sps.iter() {
        for f in [Fin::AA, Fin::ZA] {
            for (r, cth) in [(2.05, 0.3), (2.6, -0.7), (5.0, 0.9)] {
                let a = sumsq(&gm, sp, f, r * sp.m, cth, false);
                let b = sumsq(&gm, sp, f, r * sp.m, cth, true);
                dev = dev.max((a / b - 1.0).abs());
            }
        }
    }
    check("RT01", dev < 1e-10, format!("derivative and non-derivative axion coupling, a a and Z a, 12 points: largest relative difference {:.1e}", dev));

    // RT02
    let mut parts = Vec::new();
    let mut ok2 = true;
    for (sp, nm) in sps.iter().zip(names.iter()) {
        for f in [Fin::ZZ, Fin::ZA] {
            let r: Vec<f64> = [10.0, 30.0, 300.0]
                .iter()
                .map(|x| {
                    let m2 = if f == Fin::ZZ { sp.M } else { 0.0 };
                    let k = kin(x * sp.m, sp.m, sp.M, m2, 0.37);
                    let (e1, e2) = (pols(&k.k1, sp.M)[2], if f == Fin::ZZ { pols(&k.k2, sp.M)[2] } else { [0.0; 4] });
                    let gz = g_matrix(&gm, sp, f, &k.p1, &k.p2, &k.k1, &k.k2, &e1, &e2, false);
                    let gg = g_matrix(&gm, sp, if f == Fin::ZZ { Fin::GG } else { Fin::GA }, &k.p1, &k.p2, &k.k1, &k.k2, &e1, &e2, false);
                    spinsum(&gm, &gz, k.e, k.pi) / spinsum(&gm, &gg, k.e, k.pi)
                })
                .collect();
            ok2 &= if f == Fin::ZA { r.iter().all(|x| (x - 1.0).abs() < 1e-9) } else { (r[2] - 1.0).abs() < 1e-4 && (r[2] - 1.0).abs() < (r[0] - 1.0).abs() };
            parts.push(format!("Psi_{} -> {}: {:.6}, {:.6}, {:.8}", nm, if f == Fin::ZZ { "ZZ" } else { "Za" }, r[0], r[1], r[2]));
        }
    }
    check("RT02", ok2, format!("|M(longitudinal)|^2/|M(Goldstone)|^2 at sqrt(s) = 10, 30, 300 m: {}", parts.join("; ")));

    // RT06: sign of the s-channel amplitude mode; sum |M(a a)|^2 bounded at high energy, grows like s if the sign is reversed
    let mut parts = Vec::new();
    let mut ok6 = true;
    for (sp, nm) in sps.iter().zip(names.iter()) {
        let he = |r: f64, flip: bool| -> f64 {
            let k = kin(r * sp.m, sp.m, 0.0, 0.0, 0.37);
            let z = [0.0; 4];
            let mut g = g_matrix(&gm, sp, Fin::AA, &k.p1, &k.p2, &k.k1, &k.k2, &z, &z, false);
            if flip {
                let s = 4.0 * k.e * k.e;
                let ps = I * Cx::new(s - sp.ms * sp.ms, sp.ms * sp.gs).inv();
                let sv = I * (-2.0 * sp.B * dot(&k.k1, &k.k2));
                g = madd(&g, &msc(Cx::new(0.0, -sp.m / sp.F) * ps * sv * (-2.0), &ident()));
            }
            spinsum(&gm, &g, k.e, k.pi)
        };
        let a: Vec<f64> = [10.0, 100.0, 1000.0].iter().map(|&r| he(r, false)).collect();
        let b: Vec<f64> = [10.0, 100.0, 1000.0].iter().map(|&r| he(r, true)).collect();
        ok6 &= (a[2] / a[1] - 1.0).abs() < 0.05 && b[2] / b[1] > 50.0;
        parts.push(format!("Psi_{}: {:.4e}, {:.4e}, {:.4e}; reversed {:.4e}, {:.4e}, {:.4e}", nm, a[0], a[1], a[2], b[0], b[1], b[2]));
    }
    check("RT06", ok6, format!("sum |M(a a)|^2 at sqrt(s) = 10, 100, 1000 m stays bounded, and grows like s with the sigma exchange reversed: {}", parts.join("; ")));

    // RT03
    let mut parts = Vec::new();
    let mut ok3 = true;
    for (nm, v) in rows.iter() {
        for (sp, x) in species(*v).iter().zip(names.iter()) {
            let a: Vec<f64> = [Fin::AA, Fin::ZA, Fin::ZZ].iter().map(|f| sv_thr(&gm, &gl, sp, *f, 1e-4)).collect();
            let b: Vec<f64> = [Fin::AA, Fin::ZA, Fin::ZZ].iter().map(|f| sv_thr(&gm, &gl, sp, *f, 2e-4)).collect();
            ok3 &= (b[0] / a[0] - 4.0).abs() < 0.01 && (b[1] / a[1] - 4.0).abs() < 0.01 && (b[2] / a[2] - 1.0).abs() < 0.01;
            parts.push(format!("{} Psi_{}: m^2 sigma v = aa {:.3e}, Za {:.3e}, ZZ {:.5e}", nm, x, a[0] * sp.m * sp.m, a[1] * sp.m * sp.m, a[2] * sp.m * sp.m));
        }
    }
    check("RT03", ok3, format!("at v = 1e-4 and 2e-4: a a and Z a grow as v^2 (p-wave only), Z Z constant; {}", parts.join("; ")));

    // RT04: thermal averages against the Python report
    let py = fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../../reports/onefield_thermal_python.txt")).unwrap_or_default();
    let pyval = |key: &str| -> Vec<f64> {
        let Some(i) = py.find(key) else { return vec![] };
        let rest = &py[i + key.len()..];
        let end = rest.find(';').unwrap_or(rest.len());
        rest[..end].split(", ").filter_map(|t| t.split_whitespace().last().and_then(|x| x.parse::<f64>().ok())).collect()
    };
    let tabs: Vec<Tab> = sps.iter().map(|sp| w_table(&gm, &gl, sp)).collect();
    let mut parts = Vec::new();
    let mut ok4 = true;
    for ((sp, t), x) in sps.iter().zip(tabs.iter()).zip(names.iter()) {
        let v = sigv(sp, t, 20.0) * sp.m * sp.m;
        let p: f64 = pyval(&format!("Psi_{} x' = 20: m^2 <sigma v> = ", x)).iter().sum();
        ok4 &= (v / p - 1.0).abs() < 2e-3;
        parts.push(format!("Psi_{}: m^2 <sigma v> = {:.5e} (Python {:.5e})", x, v, p));
    }
    check("RT04", ok4, format!("x' = 20, all channels: {}", parts.join("; ")));

    // RT05: freeze-out and the cutoff
    let xg: Vec<f64> = (0..110).map(|i| 0.01 * 1.08f64.powi(i)).collect();
    let sb: Vec<f64> = xg.iter().map(|&x| s_dof(x, false)).collect();
    let sf: Vec<f64> = xg.iter().map(|&x| s_dof(x, true)).collect();
    let sint = |t: &Vec<f64>, x: f64| -> f64 {
        if x <= xg[0] {
            return t[0];
        }
        if x >= xg[109] {
            return 0.0;
        }
        let k = ((x / xg[0]).ln() / 1.08f64.ln()) as usize;
        let w = (x - xg[k]) / (xg[k + 1] - xg[k]);
        t[k] + w * (t[k + 1] - t[k])
    };
    let gsd = |tp: f64| -> f64 { 1.0 + 3.0 * sint(&sb, sps[0].M / tp) + sps.iter().map(|s| 2.0 * sint(&sf, s.m / tp)).sum::<f64>() };
    let xs: Vec<f64> = (0..32).map(|i| 3.0 * 1.25f64.powi(i)).filter(|&x| x < 3500.0).collect();
    let svt: Vec<Vec<f64>> = sps.iter().zip(tabs.iter()).map(|(sp, t)| xs.iter().map(|&x| sigv(sp, t, x).ln()).collect()).collect();
    let svf = |j: usize, x: f64| -> f64 {
        if x >= *xs.last().unwrap() {
            return svt[j].last().unwrap().exp();
        }
        let k = xs.partition_point(|&a| a <= x) - 1;
        let w = (x.ln() - xs[k].ln()) / (xs[k + 1].ln() - xs[k].ln());
        (svt[j][k] + w * (svt[j][k + 1] - svt[j][k])).exp()
    };
    let (mpl, gsm, ghot, s0rho) = (2.435e18, 106.75, 5.5, 2891.2 / 1.05375e-5);
    let freeze = |j: usize, lam: f64, xi: f64, n: usize| -> f64 {
        let m = sps[j].m * lam;
        let (l0, l1) = (3f64.ln(), 3000f64.ln());
        let h = (l1 - l0) / n as f64;
        let co = |l: f64| -> (f64, f64) {
            let xp = l.exp();
            let tp = m / xp;
            let gs = gsd(tp / lam);
            let gs2 = gsd(tp * 0.01f64.exp() / lam);
            let jac = 1.0 + (gs2.ln() - gs.ln()) / 0.01 / 3.0;
            let t = tp * (gs / ghot).powf(1.0 / 3.0) / xi;
            let ssm = 2.0 * PI * PI / 45.0 * gsm * t.powi(3);
            let hub = (PI * PI / 90.0 * (gsm * t.powi(4) + gs * tp.powi(4))).sqrt() / mpl;
            let yeq = m * m * tp * (-xp).exp() * kscaled(2.0, xp) / (PI * PI) / ssm;
            (ssm * svf(j, xp) / (lam * lam) / hub * jac, yeq)
        };
        let mut y = co(l0).1;
        for i in 1..=n {
            let (lm, ye) = co(l0 + i as f64 * h);
            let a = h * lm;
            let rhs = y + a * ye * ye;
            y = 2.0 * rhs / (1.0 + (1.0 + 4.0 * a * rhs).sqrt());
        }
        y
    };
    let omega = |lam: f64, xi: f64| -> (f64, f64) {
        let mut o = 0.0;
        let mut ol = 0.0;
        for j in 0..2 {
            let y = 2.0 * freeze(j, lam, xi, 3000) - freeze(j, lam, xi, 1500);
            let v = sps[j].m * lam * y * s0rho;
            o += v;
            if j == 0 {
                ol = v;
            }
        }
        (o, ol / o)
    };
    let dn = 4.0 / 7.0 * (ghot * 10.75 / gsm).powf(4.0 / 3.0);
    let xi_act = ((2.86 + 2.0 * 0.13 - 3.044) / dn).powf(0.25);
    let mut parts = Vec::new();
    let mut ok5 = true;
    let pyl: Vec<f64> = py
        .match_indices("Omega h^2 = 0.120 at Lambda_UV = ")
        .filter_map(|(i, k)| py[i + k.len()..].split_whitespace().next().and_then(|x| x.parse::<f64>().ok()))
        .collect();
    for (n, xi) in [1.0, xi_act, 0.5, 0.3].iter().enumerate() {
        let (mut lo, mut hi) = (1e3f64.ln(), 1e8f64.ln());
        for _ in 0..30 {
            let mid = 0.5 * (lo + hi);
            if omega(mid.exp(), *xi).0 > 0.120 { hi = mid } else { lo = mid }
        }
        let lam = (0.5 * (lo + hi)).exp();
        let fr = omega(lam, *xi).1;
        let p = pyl.get(n).copied().unwrap_or(f64::NAN);
        ok5 &= (lam / p - 1.0).abs() < 0.01;
        parts.push(format!("xi_h = {:.4}: Lambda_UV = {:.4e} GeV (Python {:.4e}), Psi_L fraction {:.3}", xi, lam, p, fr));
    }
    check("RT05", ok5, format!("Omega h^2 = 0.120; Delta N_eff = {:.4} xi_h^4, ACT bound {:.4}; {}", dn, xi_act, parts.join("; ")));
    let npass = out.iter().filter(|l| l.contains(" PASS ")).count();
    println!("{}/{} checks PASS", npass, out.len());
}
