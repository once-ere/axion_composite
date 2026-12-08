//! condensate -- Stage 3 of PROJECT axion_composite: the condensation of two dark-spinor species into the
//! spin-zero (S = 0) Cooper-pair superfluid, computed by three methods:
//!   CJT : the Cornwall-Jackiw-Tomboulis two-particle-irreducible effective potential in the ladder
//!         (rainbow) truncation, with a momentum-dependent pairing gap Sigma(p), a contact (quartic)
//!         coupling kappa and the exchange of the massive zeugon (coupling lambda = alpha_eff / pi);
//!   HS  : the Hubbard-Stratonovich auxiliary pair field with a constant coupling; the zeugon is included
//!         through a projected constant coupling, made self-consistent ("recursively adjusted");
//!   KS  : Kohn-Sham: a constant Kohn-Sham pairing potential Delta_s that minimizes the CJT functional
//!         restricted to constant gaps (exact-exchange Kohn-Sham functional), with a self-consistent zeugon mass.
//!
//! UNITS AND CONVENTIONS (every number printed by this program uses them)
//!   * The ultraviolet cutoff Lambda of the Euclidean four-momentum is the unit: k^2 <= 1.
//!   * d mu = d^4k/(2 pi)^4 = k^2 dk^2 / (16 pi^2).
//!   * kappa = G / G_c with G_c = 4 pi^2 (contact coupling in units of its critical value);
//!     lambda = alpha_eff / pi, alpha_eff = |q_1 q_2| alpha_zeta = 2 alpha_zeta.
//!   * Gap equation (CJT, ladder, Feynman gauge, wave-function factor A = 1):
//!       Sigma(p) = Int_0^1 dk^2 k^2 [kappa + lambda Dav(p,k;M^2)] Sigma(k)/(k^2+Sigma(k)^2),
//!       Dav = 2/(a + sqrt(a^2 - 4 p^2 k^2)), a = p^2 + k^2 + M^2  (angular average of 1/((p-k)^2+M^2)).
//!   * Zeugon mass (Higgs mechanism, condensate charge 1): M^2 = g^2 F^2 = 2 pi^2 lambda F^2.
//!   * F^2 = Pagels-Stokar decay constant (one colour):
//!       F^2 = (1/4pi^2) Int dk^2 k^2 [Sigma^2 - (k^2/4) dSigma^2/dk^2]/(k^2+Sigma^2)^2 ;  constant gap: F^2 = 4 Delta^2 I_2.
//!   * Closed forms (tilde = times 16 pi^2):  Itil(M^2) = 1 - M^2 ln(1+1/M^2),
//!     I2til(M^2) = ln(1+1/M^2) - 1/(1+M^2),  Loop(M^2) = 4 Int dmu ln(1+M^2/k^2)
//!                = (1/8pi^2)[ln(1+M^2) + M^2 - M^4 ln(1+1/M^2)].
//!
//!   * Axion: bare Dirac mass m; the Cooper-pair sectors have masses |Delta e^{i theta} -/+ m|; the vacuum sits at
//!     theta = pi/2 (the S channel) and m_a^2 = V''(theta)/F^2.  CJT: m_a^2/m^2 = 16 J / F^2,
//!     J = Int dmu Sigma^2/(k^2+Sigma^2)^2 (leading order in m, exchange (vertex) corrections to m_a not included).
//!   * Amplitude mode: derivative expansion m_sigma^2 = V''(Delta)/Z with Z = 4 I_2 (HS exact: m_sigma = 2 Delta;
//!     KS: the same Z is used, an approximation; CJT: not computed).
//!
//! OUTPUT: reports/condensate_rust.txt (lines "CHECK <id> PASS|FAIL ..."), and CSV files in data/condensate/.
//! RUN:    cd code/rust && cargo run --release -p condensate
#![allow(non_snake_case)]

mod num;
use num::*;
use std::f64::consts::PI;
use std::fs;

const PI2: f64 = PI * PI;

fn root() -> String {
    format!("{}/../../..", env!("CARGO_MANIFEST_DIR"))
}

// ------------------------------------------------------------------------------------------------
// report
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

// ------------------------------------------------------------------------------------------------
// closed forms
fn itil(m2: f64) -> f64 {
    if m2 == 0.0 {
        1.0
    } else {
        1.0 - m2 * (1.0 / m2).ln_1p()
    }
}
fn i2til(m2: f64) -> f64 {
    (1.0 / m2).ln_1p() - 1.0 / (1.0 + m2)
}
fn loop4(m2: f64) -> f64 {
    if m2 == 0.0 {
        return 0.0;
    }
    (m2.ln_1p() + m2 - m2 * m2 * (1.0 / m2).ln_1p()) / (8.0 * PI2)
}
/// F^2 for a constant gap Delta (both Cooper-pair sectors): 4 Delta^2 I_2 = Delta^2 I2til / (4 pi^2)
fn f2_const(d2: f64) -> f64 {
    if d2 == 0.0 {
        0.0
    } else {
        d2 * i2til(d2) / (4.0 * PI2)
    }
}
/// angular average of the massive (Feynman-gauge) zeugon propagator 1/((p-k)^2 + M^2)
fn dav(p2: f64, k2: f64, m2: f64) -> f64 {
    let a = p2 + k2 + m2;
    let r = ((p2 - k2) * (p2 - k2) + m2 * (2.0 * p2 + 2.0 * k2 + m2)).sqrt();
    2.0 / (a + r)
}
/// gauged-NJL critical line (ladder, analytic): kappa_c = (1 + sqrt(1 - 4 lambda))^2 / 4
fn kappa_kmy(lam: f64) -> f64 {
    let s = 1.0 + (1.0 - 4.0 * lam).sqrt();
    0.25 * s * s
}

// ------------------------------------------------------------------------------------------------
// CJT
#[derive(Clone)]
struct Cjt {
    sig: Vec<f64>,
    sig0: f64,
    m2z: f64,
    f2: f64,
    j: f64,
    v: f64,
    vfun: f64,
    iters: usize,
    converged: bool,
}

fn sigma_at(p2: f64, g: &LogGrid, kappa: f64, lam: f64, m2z: f64, s: &[f64]) -> f64 {
    let mut acc = 0.0;
    for j in 0..g.len() {
        acc += g.wk2[j] * g.k2[j] * (kappa + lam * dav(p2, g.k2[j], m2z)) * s[j];
    }
    acc
}

/// Root of h(M^2) = 2 pi^2 lambda F^2(M^2) - M^2 on [0, hi] with h(0) > 0 >= h(hi) (Illinois regula falsi).
/// This is the self-consistency condition of the zeugon mass (Higgs mechanism, M^2 = g^2 F^2).
fn zeugon_root<F: FnMut(f64) -> f64>(mut h: F, hi: f64) -> (f64, bool) {
    let (mut a, mut b) = (0.0f64, hi);
    let (mut fa, mut fb) = (h(a), h(b));
    if fb >= 0.0 {
        return (b, fb.abs() <= 1e-12 * b.max(1e-300));
    }
    let mut side = 0i32;
    for _ in 0..200 {
        let c = (a * fb - b * fa) / (fb - fa);
        let fc = h(c);
        if (b - a).abs() <= 1e-11 * c.max(1e-300) || fc == 0.0 {
            return (c, true);
        }
        if fc * fb > 0.0 {
            b = c;
            fb = fc;
            if side == -1 {
                fa *= 0.5;
            }
            side = -1;
        } else {
            a = c;
            fa = fc;
            if side == 1 {
                fb *= 0.5;
            }
            side = 1;
        }
    }
    ((a * fb - b * fa) / (fb - fa), false)
}

/// Picard iteration of the CJT gap equation at a fixed zeugon mass.  Returns (Sigma, converged, iterations).
fn cjt_fixed_m(g: &LogGrid, kappa: f64, lam: f64, m2z: f64, start: &[f64]) -> (Vec<f64>, bool, usize) {
    let n = g.len();
    let kmat: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| g.wk2[j] * g.k2[j] * (kappa + lam * dav(g.k2[i], g.k2[j], m2z))).collect())
        .collect();
    let mut sig = start.to_vec();
    for it in 0..60000 {
        let s: Vec<f64> = (0..n).map(|j| sig[j] / (g.k2[j] + sig[j] * sig[j])).collect();
        let new: Vec<f64> = (0..n).map(|i| (0..n).map(|j| kmat[i][j] * s[j]).sum()).collect();
        let smax = new.iter().cloned().fold(0.0, f64::max);
        let diff = (0..n).map(|i| (new[i] - sig[i]).abs()).fold(0.0, f64::max);
        sig = new;
        if smax < 1e-13 {
            return (vec![0.0; n], true, it + 1);
        }
        if diff < 1e-12 * smax {
            return (sig, true, it + 1);
        }
    }
    (sig, false, 60000)
}

fn cjt_solve(g: &LogGrid, kappa: f64, lam: f64, self_consistent: bool, init: f64) -> Cjt {
    let n = g.len();
    let fresh = vec![init; n];
    let mut warm = fresh.clone();
    let mut iters = 0usize;
    let mut inner_ok = true;
    let eval = |m2: f64, warm: &mut Vec<f64>, iters: &mut usize, ok: &mut bool| -> (Vec<f64>, f64) {
        let st = if warm.iter().any(|&x| x > 0.0) { warm.clone() } else { fresh.clone() };
        let (sig, conv, it) = cjt_fixed_m(g, kappa, lam, m2, &st);
        *iters += it;
        *ok = *ok && conv;
        if sig.iter().any(|&x| x > 0.0) {
            *warm = sig.clone();
        }
        let s: Vec<f64> = (0..n).map(|j| sig[j] / (g.k2[j] + sig[j] * sig[j])).collect();
        let f2 = pagels_stokar(g, kappa, lam, m2, &sig, &s);
        (sig, f2)
    };
    let (sig0v, f20) = eval(0.0, &mut warm, &mut iters, &mut inner_ok);
    let (m2z, root_ok) = if !self_consistent || f20 == 0.0 {
        (0.0, true)
    } else {
        let hi = 2.0 * PI2 * lam * f20;
        zeugon_root(|m2| { let (_, f2) = eval(m2, &mut warm, &mut iters, &mut inner_ok); 2.0 * PI2 * lam * f2 - m2 }, hi)
    };
    let (sig, f2) = if m2z == 0.0 { (sig0v, f20) } else { eval(m2z, &mut warm, &mut iters, &mut inner_ok) };
    let converged = inner_ok && root_ok;
    let s: Vec<f64> = (0..n).map(|j| sig[j] / (g.k2[j] + sig[j] * sig[j])).collect();
    let sig0 = sigma_at(0.0, g, kappa, lam, m2z, &s);
    let mut j = 0.0;
    let mut v = 0.0;
    let mut vfun = 0.0;
    for i in 0..n {
        let k2 = g.k2[i];
        let w = g.wk2[i] * k2 / (16.0 * PI2);
        let x = sig[i] * sig[i];
        j += w * x / ((k2 + x) * (k2 + x));
        v += -4.0 * w * ((x / k2).ln_1p() - x / (k2 + x));
        let ks = sigma_at(k2, g, kappa, lam, m2z, &s);
        vfun += w * (-4.0 * (x / k2).ln_1p() + 8.0 * x / (k2 + x) - 4.0 * s[i] * ks);
    }
    Cjt { sig, sig0, m2z, f2, j, v, vfun, iters, converged }
}

fn pagels_stokar(g: &LogGrid, kappa: f64, lam: f64, m2z: f64, sig: &[f64], s: &[f64]) -> f64 {
    let h: f64 = 1e-4;
    let mut f2 = 0.0;
    for i in 0..g.len() {
        let k2 = g.k2[i];
        let sp = sigma_at(k2 * h.exp(), g, kappa, lam, m2z, s);
        let sm = sigma_at(k2 * (-h).exp(), g, kappa, lam, m2z, s);
        let dsig = (sp - sm) / (k2 * (h.exp() - (-h).exp())); // dSigma/dk^2
        let x = sig[i] * sig[i];
        let dx = 2.0 * sig[i] * dsig;
        f2 += g.wk2[i] * k2 * (x - 0.25 * k2 * dx) / ((k2 + x) * (k2 + x));
    }
    f2 / (4.0 * PI2)
}

// ------------------------------------------------------------------------------------------------
// constant-gap (HS and KS) machinery
/// <<D>> = Int Int dmu dmu w(p) Dav(p,k;M^2) w(k) / (Int dmu w)^2,  w = 1/(k^2 + Delta^2)
fn ddav(g: &LogGrid, d2: f64, m2z: f64) -> f64 {
    let n = g.len();
    let w: Vec<f64> = (0..n).map(|i| g.wk2[i] * g.k2[i] / (g.k2[i] + d2)).collect();
    let mut num = 0.0;
    for i in 0..n {
        let mut row = 0.0;
        for j in 0..n {
            row += dav(g.k2[i], g.k2[j], m2z) * w[j];
        }
        num += w[i] * row;
    }
    let den: f64 = w.iter().sum();
    num / (den * den)
}
/// KS (exact-exchange) potential for a constant gap Delta at fixed zeugon mass
fn v_ks(g: &LogGrid, d: f64, kappa: f64, lam: f64, m2z: f64) -> f64 {
    let d2 = d * d;
    if d2 == 0.0 {
        return 0.0;
    }
    let it = itil(d2);
    let kk = kappa + lam * ddav(g, d2, m2z);
    -loop4(d2) + d2 * it / (2.0 * PI2) - d2 * it * it * kk / (4.0 * PI2)
}
/// HS potential for a constant gap at fixed total coupling K = kappa_total
fn v_hs(d: f64, kk: f64) -> f64 {
    let d2 = d * d;
    d2 / (4.0 * PI2 * kk) - loop4(d2)
}

#[derive(Clone, Debug)]
struct ConstGap {
    delta: f64,
    m2z: f64,
    kk: f64,
    v: f64,
    f2: f64,
    msig: f64,
    outer: usize,
    converged: bool,
}

/// HS gap at fixed zeugon mass M: the roots of phi(Delta) = K(Delta, M) Itil(Delta^2) - 1 on 0 < Delta <= Lambda,
/// with the projected constant coupling K = kappa + lambda <<D>>(Delta, M).  A root where phi changes sign from
/// + to - (increasing Delta) is a minimum of V_HS; the lowest such minimum is returned as (Delta, K, true);
/// (0, K(0), true) if there is none.
fn hs_fixed_m(g: &LogGrid, kappa: f64, lam: f64, m2z: f64, _init: f64) -> (f64, f64, bool) {
    let phi = |d: f64| -> (f64, f64) {
        let kk = kappa + lam * ddav(g, d * d, m2z);
        (kk * itil(d * d) - 1.0, kk)
    };
    let nscan = 160;
    let (a, b) = ((1e-7f64).ln(), 0.0f64);
    let us: Vec<f64> = (0..=nscan).map(|i| a + (b - a) * i as f64 / nscan as f64).collect();
    let ph: Vec<f64> = us.iter().map(|&u| phi(u.exp()).0).collect();
    let mut best: Option<(f64, f64, f64)> = None; // (Delta, K, V)
    for i in 0..nscan {
        if ph[i] > 0.0 && ph[i + 1] <= 0.0 {
            let (mut lo, mut hi) = (us[i], us[i + 1]);
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                if phi(mid.exp()).0 > 0.0 {
                    lo = mid
                } else {
                    hi = mid
                }
                if hi - lo < 1e-14 {
                    break;
                }
            }
            let d = (0.5 * (lo + hi)).exp();
            let kk = phi(d).1;
            let v = v_hs(d, kk);
            if v < 0.0 && best.map_or(true, |bb| v < bb.2) {
                best = Some((d, kk, v));
            }
        }
    }
    match best {
        Some((d, kk, _)) => (d, kk, true),
        None => (0.0, kappa + lam * ddav(g, 1e-300, m2z), true),
    }
}

fn hs_solve(g: &LogGrid, kappa: f64, lam: f64, init: f64) -> ConstGap {
    let mut ok = true;
    let mut outer = 0usize;
    let (d0, _, c0) = hs_fixed_m(g, kappa, lam, 0.0, init);
    ok &= c0;
    let f20 = f2_const(d0 * d0);
    let (m2z, rok) = if d0 == 0.0 || lam == 0.0 {
        (0.0, true)
    } else {
        zeugon_root(|m2| { outer += 1; let (d, _, c) = hs_fixed_m(g, kappa, lam, m2, init); ok &= c; 2.0 * PI2 * lam * f2_const(d * d) - m2 }, 2.0 * PI2 * lam * f20)
    };
    let (d, kk, c1) = hs_fixed_m(g, kappa, lam, m2z, init);
    let v = if d > 0.0 { v_hs(d, kk) } else { 0.0 };
    // amplitude mode by the derivative expansion: m_sigma^2 = V''(Delta) / Z, Z = 4 I_2 = I2til/(4 pi^2)
    let msig = if d > 0.0 {
        let h = 1e-4 * d;
        let vpp = (v_hs(d + h, kk) - 2.0 * v_hs(d, kk) + v_hs(d - h, kk)) / (h * h);
        (vpp / (i2til(d * d) / (4.0 * PI2))).sqrt()
    } else {
        0.0
    };
    ConstGap { delta: d, m2z, kk, v, f2: f2_const(d * d), msig, outer, converged: ok && rok && c1 }
}

/// KS minimization over the physical domain 0 < Delta <= Lambda = 1.  The constant-gap CJT functional is
/// unbounded below for Delta > Lambda (a cutoff artifact, check CS16); the KS solution is the lowest
/// interior local minimum with V < 0.  Returns (Delta, V) or (0, 0) if there is none.
fn ks_minimize(g: &LogGrid, kappa: f64, lam: f64, m2z: f64) -> (f64, f64) {
    let nscan = 200;
    let (a, b) = ((1e-7f64).ln(), 0.0f64);
    let vals: Vec<(f64, f64)> = (0..=nscan)
        .map(|i| {
            let u = a + (b - a) * i as f64 / nscan as f64;
            (u, v_ks(g, u.exp(), kappa, lam, m2z))
        })
        .collect();
    let mut best: Option<usize> = None;
    for i in 1..nscan {
        if vals[i].1 < vals[i - 1].1 && vals[i].1 <= vals[i + 1].1 && vals[i].1 < 0.0 {
            if best.map_or(true, |j| vals[i].1 < vals[j].1) {
                best = Some(i);
            }
        }
    }
    let ib = match best {
        None => return (0.0, 0.0),
        Some(i) => i,
    };
    let (mut lo, mut hi): (f64, f64) = (vals[ib - 1].0, vals[ib + 1].0);
    let gr = (5.0f64.sqrt() - 1.0) / 2.0;
    let mut c = hi - gr * (hi - lo);
    let mut d = lo + gr * (hi - lo);
    let mut fc = v_ks(g, c.exp(), kappa, lam, m2z);
    let mut fd = v_ks(g, d.exp(), kappa, lam, m2z);
    for _ in 0..200 {
        if fc < fd {
            hi = d;
            d = c;
            fd = fc;
            c = hi - gr * (hi - lo);
            fc = v_ks(g, c.exp(), kappa, lam, m2z);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + gr * (hi - lo);
            fd = v_ks(g, d.exp(), kappa, lam, m2z);
        }
        if (hi - lo).abs() < 1e-13 {
            break;
        }
    }
    let u = 0.5 * (lo + hi);
    (u.exp(), v_ks(g, u.exp(), kappa, lam, m2z))
}

fn ks_solve(g: &LogGrid, kappa: f64, lam: f64, _init: f64) -> ConstGap {
    let mut outer = 0usize;
    let (d0, _) = ks_minimize(g, kappa, lam, 0.0);
    let f20 = f2_const(d0 * d0);
    let (m2z, rok) = if d0 == 0.0 || lam == 0.0 {
        (0.0, true)
    } else {
        zeugon_root(|m2| { outer += 1; let (d, _) = ks_minimize(g, kappa, lam, m2); 2.0 * PI2 * lam * f2_const(d * d) - m2 }, 2.0 * PI2 * lam * f20)
    };
    let (d, v) = ks_minimize(g, kappa, lam, m2z);
    let kk = if d > 0.0 { kappa + lam * ddav(g, d * d, m2z) } else { kappa + lam * ddav(g, 1e-300, 0.0) };
    let msig = if d > 0.0 {
        let h = 1e-3 * d;
        let vpp = (v_ks(g, d + h, kappa, lam, m2z) - 2.0 * v_ks(g, d, kappa, lam, m2z) + v_ks(g, d - h, kappa, lam, m2z)) / (h * h);
        (vpp.max(0.0) / (i2til(d * d) / (4.0 * PI2))).sqrt()
    } else {
        0.0
    };
    ConstGap { delta: d, m2z, kk, v, f2: f2_const(d * d), msig, outer, converged: rok }
}

/// Mean-field vacuum energy as a function of the shifted variable theta = pi/2 - theta_ax, where theta_ax is the
/// axion phase (constant pair amplitude Delta, bare mass m):
/// the two Cooper-pair sectors have masses M_pm^2 = Delta^2 + m^2 -/+ 2 Delta m cos(theta), and
/// V(theta) = -2 sum_pm Int dmu ln(k^2 + M_pm^2) + const = -(1/2) sum_pm Loop(M_pm^2) + const.
fn v_theta(d: f64, m: f64, th: f64) -> f64 {
    let a = d * d + m * m;
    let b = 2.0 * d * m * th.cos();
    -0.5 * (loop4(a + b) + loop4(a - b))
}
/// m_a / m from the derivative expansion: m_a^2 = V''(theta = pi/2) / F^2, F^2 = 4 Delta^2 I_2(Delta^2).
/// V'' by Richardson-extrapolated central differences (steps h and h/2).
fn axion_ratio_const(d: f64, m: f64) -> f64 {
    let t = 0.5 * PI;
    let fd = |h: f64| (v_theta(d, m, t + h) - 2.0 * v_theta(d, m, t) + v_theta(d, m, t - h)) / (h * h);
    let vpp = (4.0 * fd(0.01) - fd(0.02)) / 3.0;
    (vpp / f2_const(d * d)).sqrt() / m
}
/// closed form of the same quantity: m_a/m = 2 sqrt(I_2(Delta^2 + m^2) / I_2(Delta^2))  (-> 2 as m -> 0)
fn axion_ratio_closed(d: f64, m: f64) -> f64 {
    2.0 * (i2til(d * d + m * m) / i2til(d * d)).sqrt()
}

// ------------------------------------------------------------------------------------------------
// Bogoliubov-de Gennes (Nambu) check of the quasi-particle masses of the two-species dark spinor
fn pauli() -> [[[Cx; 2]; 2]; 4] {
    [
        [[ONE, ZERO], [ZERO, ONE]],
        [[ZERO, ONE], [ONE, ZERO]],
        [[ZERO, -I], [I, ZERO]],
        [[ONE, ZERO], [ZERO, -ONE]],
    ]
}
/// chiral gamma matrices gamma^mu = [[0, sigma^mu],[sigmabar^mu, 0]], sigma = (1, s), sigmabar = (1, -s)
fn gammas() -> Vec<CMat> {
    let s = pauli();
    (0..4)
        .map(|mu| {
            let mut g = czeros(4);
            for a in 0..2 {
                for b in 0..2 {
                    g[a][b + 2] = s[mu][a][b];
                    g[a + 2][b] = if mu == 0 { s[0][a][b] } else { -s[mu][a][b] };
                }
            }
            g
        })
        .collect()
}
fn bdg_masses(k_pair: &CMat, delta: Cx, m: f64, p: [f64; 3]) -> Vec<f64> {
    let g = gammas();
    let beta = g[0].clone();
    let alpha: Vec<CMat> = (1..4).map(|i| cmul(&g[0], &g[i])).collect();
    let h = |q: [f64; 3]| -> CMat {
        let mut hh = czeros(4);
        for a in 0..4 {
            for b in 0..4 {
                let mut v = beta[a][b].scale(m);
                for i in 0..3 {
                    v = v + alpha[i][a][b].scale(q[i]);
                }
                hh[a][b] = v;
            }
        }
        hh
    };
    let hp = h(p);
    let hmt = ctrans(&h([-p[0], -p[1], -p[2]]));
    let kd: CMat = k_pair.iter().map(|r| r.iter().map(|&x| x * delta.conj()).collect()).collect(); // K Delta*
    let kdag_d = cdag(&kd); // K^dag Delta
    let mkt: CMat = ctrans(&kd).iter().map(|r| r.iter().map(|&x| -x).collect()).collect(); // -K^T Delta*
    let mkt_dag = cdag(&mkt); // -K^* Delta
    let mut big = czeros(16);
    for a in 0..4 {
        for b in 0..4 {
            big[a][b] = hp[a][b];
            big[4 + a][4 + b] = hp[a][b];
            big[8 + a][8 + b] = -hmt[a][b];
            big[12 + a][12 + b] = -hmt[a][b];
            big[4 + a][8 + b] = kdag_d[a][b];
            big[8 + a][4 + b] = kd[a][b];
            big[a][12 + b] = mkt_dag[a][b];
            big[12 + a][b] = mkt[a][b];
        }
    }
    let herm = cmaxdiff(&big, &cdag(&big));
    assert!(herm < 1e-14);
    let ev = hermitian_eigenvalues(&big);
    let p2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    let mut ms: Vec<f64> = ev.iter().filter(|&&e| e > 0.0).map(|&e| (e * e - p2).max(0.0).sqrt()).collect();
    ms.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ms
}

// ------------------------------------------------------------------------------------------------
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

fn main() {
    let t_start = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/condensate", base);
    fs::create_dir_all(&ddir).expect("mkdir data");
    fs::create_dir_all(format!("{}/reports", base)).expect("mkdir reports");
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note("# condensate (pure Rust) -- Stage 3: CJT, HS and KS condensation of the dark spinors".into());
    rep.note("# units: Euclidean cutoff Lambda = 1; kappa = G/(4 pi^2); lambda = alpha_eff/pi".into());

    // ---------------- CS01: quadrature and closed forms
    let g = LogGrid::new(-40.0, 50, 8);
    rep.note(format!("# grid: t = ln k^2 in [-40, 0], {} Gauss-Legendre nodes", g.len()));
    let mut e1: f64 = 0.0;
    let mut e2: f64 = 0.0;
    let mut e3: f64 = 0.0;
    for &m2 in &[1e-4, 0.01, 0.09, 0.5, 2.0] {
        let qi = g.int(|k2| k2 / (k2 + m2));
        let qi2 = g.int(|k2| k2 / ((k2 + m2) * (k2 + m2)));
        let ql = g.int(|k2| k2 * (m2 / k2).ln_1p()) / (4.0 * PI2);
        e1 = e1.max((qi - itil(m2)).abs());
        e2 = e2.max((qi2 - i2til(m2)).abs() / i2til(m2));
        e3 = e3.max((ql - loop4(m2)).abs() / loop4(m2));
    }
    rep.check("CS01-rs", e1 < 1e-12 && e2 < 1e-10 && e3 < 1e-10,
        format!("closed forms of I, I_2 and the HS loop agree with quadrature: max errors {:.2e}, {:.2e}, {:.2e}", e1, e2, e3));

    // ---------------- CS02: HS critical coupling G_c = 4 pi^2  <=>  kappa_c = 1 (no zeugon)
    let gc = 1.0 / (4.0 * itil(0.0) / (16.0 * PI2));
    rep.check("CS02-rs", (gc - 4.0 * PI2).abs() < 1e-12, format!("HS critical contact coupling G_c = 1/(4 I(0)) = {:.12} = 4 pi^2", gc));

    // ---------------- CS03: HS amplitude mode m_sigma = 2 Delta and decay constant (no zeugon)
    let mut worst: f64 = 0.0;
    // the list includes K = 1.149, the total coupling K = 1/Itil(Delta^2) of the HS vacuum of set A (Feynman gauge)
    for &kap in &[1.05, 1.1, 1.149, 1.2, 1.5, 2.0, 3.0] {
        let r = hs_solve(&g, kap, 0.0, 0.3);
        worst = worst.max((r.msig / (2.0 * r.delta) - 1.0).abs());
    }
    rep.check("CS03-rs", worst < 1e-5, format!("HS: amplitude mode m_sigma = 2 Delta (derivative expansion, Z = 4 I_2) for kappa = 1.05, 1.1, 1.149, 1.2, 1.5, 2, 3 (1.149 is the total coupling K of the HS vacuum of set A); max rel. dev. {:.2e}", worst));

    // ---------------- CS04: critical lines kappa_c(lambda)
    let gl = LogGrid::new(-60.0, 60, 8);
    let n = gl.len();
    let mut rows = Vec::new();
    let mut maxdev: f64 = 0.0;
    let dd0 = ddav(&gl, 1e-300, 0.0);
    for il in 0..=24 {
        let lam = 0.01 * il as f64;
        // (1 - lam L) x = 1;  kappa_c = 1 / sum_i w_i x_i ; L_ij = w_j / max(p_i^2, k_j^2)
        let mut a = vec![vec![0.0; n + 1]; n];
        for i in 0..n {
            for j in 0..n {
                a[i][j] = (if i == j { 1.0 } else { 0.0 }) - lam * gl.wk2[j] / gl.k2[i].max(gl.k2[j]);
            }
            a[i][n] = 1.0;
        }
        // Gaussian elimination with partial pivoting
        for c in 0..n {
            let piv = (c..n).max_by(|&x, &y| a[x][c].abs().partial_cmp(&a[y][c].abs()).unwrap()).unwrap();
            a.swap(c, piv);
            for r in c + 1..n {
                let f = a[r][c] / a[c][c];
                if f != 0.0 {
                    for k in c..=n {
                        a[r][k] -= f * a[c][k];
                    }
                }
            }
        }
        let mut x = vec![0.0; n];
        for r in (0..n).rev() {
            let mut s = a[r][n];
            for k in r + 1..n {
                s -= a[r][k] * x[k];
            }
            x[r] = s / a[r][r];
        }
        let kc: f64 = 1.0 / (0..n).map(|i| gl.wk2[i] * x[i]).sum::<f64>();
        let kk = kappa_kmy(lam);
        maxdev = maxdev.max((kc - kk).abs());
        rows.push(vec![lam, kc, kk, 1.0 - lam * dd0, 1.0 - 2.0 * lam]);
    }
    csv(&format!("{}/critical_lines.csv", ddir), "lambda,kappa_c_CJT_numeric,kappa_c_ladder_analytic,kappa_c_constgap_numeric,one_minus_2lambda", &rows);
    rep.check("CS04-rs", maxdev < 2e-3,
        format!("CJT linearized critical line reproduces kappa_c = (1+sqrt(1-4 lambda))^2/4 for lambda = 0..0.24; max |dev| {:.2e}", maxdev));
    let mut dds = Vec::new();
    for &np in &[60usize, 120, 240] {
        let gg = LogGrid::new(-60.0, np, 8);
        dds.push(ddav(&gg, 1e-300, 0.0));
    }
    let conv = (dds[2] - 2.0).abs() < (dds[1] - 2.0).abs() && (dds[1] - 2.0).abs() < (dds[0] - 2.0).abs();
    rep.check("CS05-rs", conv && (dds[2] - 2.0).abs() < 1e-3,
        format!("constant-gap (HS/KS) projection at Delta -> 0, M -> 0: <<D>> = {:.7}, {:.7}, {:.7} with 60, 120, 240 panels, converging to 2 (kernel kink limits the order); kappa_c = 1 - 2 lambda", dds[0], dds[1], dds[2]));
    // CS16: the constant-gap CJT (KS) functional is unbounded below above the cutoff, even without the zeugon
    let vk_lo = v_ks(&g, 0.5, 0.9, 0.0, 0.0);
    let vk_hi = v_ks(&g, 5.0, 0.9, 0.0, 0.0);
    rep.check("CS16-rs", vk_lo > 0.0 && vk_hi < 0.0,
        format!("KS functional (kappa = 0.9, lambda = 0): V(0.5) = {:.4e} > 0 but V(5) = {:.4e} < 0: unbounded below for Delta > Lambda (cutoff artifact); KS is restricted to Delta <= Lambda", vk_lo, vk_hi));

    // CS16b: at fixed K the KS potential has dV/dDelta^2 = (Itil - 2 Delta^2 I2til)(1 - K Itil)/(4 pi^2): besides the HS
    // root K Itil = 1 it is stationary where Itil = 2 Delta^2 I2til, independent of K; find that point and its curvature
    let fz = |x: f64| itil(x) - 2.0 * x * i2til(x);
    let (mut lo, mut hi) = (0.1f64, 2.0f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if fz(lo) * fz(mid) <= 0.0 { hi = mid; } else { lo = mid; }
    }
    let dstat = (0.5 * (lo + hi)).sqrt();
    let h = 1e-4;
    let mut curv = Vec::new();
    for &kk in &[0.9f64, 1.149] {
        let vks_k = |d: f64| { let d2 = d * d; let it = itil(d2); -loop4(d2) + d2 * it / (2.0 * PI2) - d2 * it * it * kk / (4.0 * PI2) };
        let slope = (vks_k(dstat + h) - vks_k(dstat - h)) / (2.0 * h);
        let c2 = (vks_k(dstat + h) - 2.0 * vks_k(dstat) + vks_k(dstat - h)) / (h * h);
        curv.push((kk, slope, c2));
    }
    // The curvature there is proportional to (1 - K Itil): the point is a maximum only for K < K* = 1/Itil(Delta*^2), a minimum
    // above.  K* is compared with the largest projected coupling that the document meets: K = kappa + lambda_g <<D>> with
    // <<D>> <= 2 (exact: Dav <= 1/max(p^2,k^2) and the weight is increasing; on the grid the value exceeds 2 only by the
    // quadrature error at the kink p = k, below one per cent), so K <= kappa + 2 lambda <= 0.95 + 2 x 0.25 = 1.45 on the window
    // of Section 8 and 1.05, 0.6 for the sets R and Z.
    let kstar = 1.0 / itil(dstat * dstat);
    for &kk in &[kstar + 0.5] {
        let vks_k = |d: f64| { let d2 = d * d; let it = itil(d2); -loop4(d2) + d2 * it / (2.0 * PI2) - d2 * it * it * kk / (4.0 * PI2) };
        let slope = (vks_k(dstat + h) - vks_k(dstat - h)) / (2.0 * h);
        let c2 = (vks_k(dstat + h) - 2.0 * vks_k(dstat) + vks_k(dstat - h)) / (h * h);
        curv.push((kk, slope, c2));
    }
    let mut dmax_avg: f64 = 0.0;
    let mut dmax_at = (0.0f64, 0.0f64);
    for &dd in &[1e-4f64, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.5, 1.0] {
        for &mm in &[0.0f64, 1e-4, 1e-3, 0.0064, 0.04] {
            let a = ddav(&g, dd * dd, mm);
            if a > dmax_avg { dmax_avg = a; dmax_at = (dd, mm); }
        }
    }
    let kmax_doc = 0.95 + 2.0 * 0.25;
    rep.check("CS16b-rs", (dstat - 0.7419).abs() < 1e-3 && curv.iter().all(|&(k, s, c)| s.abs() < 1e-8 && ((k < kstar && c < 0.0) || (k > kstar && c > 0.0)))
            && (kstar - 2.3255).abs() < 1e-3 && dmax_avg <= 2.0 * 1.01 && 0.95 + 0.25 * dmax_avg < kstar,
        format!("KS at fixed K: second stationary point (Itil = 2 Delta^2 I2til) at Delta = {:.5}, independent of K; a maximum for K < K* = 1/Itil(Delta^2) = {:.4} and a minimum above: (K, dV/dDelta, d2V/dDelta2) = {:?}; largest <<D>> on the grid Delta in [1e-4, 1], M_zeta^2 in [0, 0.04]: {:.6} (at Delta = {:.0e}, M^2 = {:.0e}), the exact bound 2 up to the quadrature error at p = k, so K <= kappa + 2 lambda <= {:.2} < K* on every coupling of the document",
            dstat, kstar,
            curv.iter().map(|&(k, s, c)| format!("({:.3}, {:.1e}, {:.4e})", k, s, c)).collect::<Vec<_>>(), dmax_avg, dmax_at.0, dmax_at.1, kmax_doc));

    // ---------------- CS06: naive local HS (contact zeugon G_zeta = 2 g^2/M^2, M^2 = g^2 F^2) has no gap root
    //   gap function: (kappa + 2/(Delta^2 I2til)) * Itil(Delta^2); we show min over Delta > 1 for kappa = 0
    let mut minval = f64::INFINITY;
    let mut rowsn = Vec::new();
    for i in 0..=400 {
        let d = (1e-6f64.ln() + (10.0f64.ln() - 1e-6f64.ln()) * i as f64 / 400.0).exp();
        let d2 = d * d;
        let val = (2.0 / (d2 * i2til(d2))) * itil(d2);
        minval = minval.min(val);
        rowsn.push(vec![d, val]);
    }
    csv(&format!("{}/naive_hs_gap_function.csv", ddir), "Delta,gap_function_naive_HS_kappa0", &rowsn);
    rep.check("CS06-rs", minval > 2.0,
        format!("naive local HS: (2/(Delta^2 I2til)) Itil > 2 > 1 for all Delta in [1e-6, 10] (min {:.6}); the local gap equation has no root (runaway)", minval));

    // ---------------- CS07: BdG spectrum of the two-species dark spinor with bare mass m and Cooper pairing
    let gm = gammas();
    let g5 = cmul(&cmul(&gm[0], &gm[1]), &cmul(&gm[2], &gm[3])).iter().map(|r| r.iter().map(|&x| x * I).collect()).collect::<CMat>();
    let cc: CMat = cmul(&gm[2], &gm[0]).iter().map(|r| r.iter().map(|&x| x * I).collect()).collect();
    let sing = cmul(&cc, &g5);
    let mut diagok = true;
    for a in 0..4 {
        for b in 0..4 {
            let want = if a == b { if a < 2 { -1.0 } else { 1.0 } } else { 0.0 };
            if (g5[a][b] - Cx::new(want, 0.0)).abs() > 1e-15 {
                diagok = false;
            }
        }
    }
    rep.check("CS07a-rs", diagok, "gamma^ch = i g0 g1 g2 g3 = diag(-1,-1,1,1) in the chiral basis".into());
    let (dm, mm) = (0.7, 0.4);
    let mut ok_s = true;
    let mut ok_p = true;
    let mut ok_mix = true;
    let mut maxe: f64 = 0.0;
    for &p in &[[0.3f64, -0.2, 0.5], [0.0, 0.0, 0.0], [1.1, 0.4, -0.7]] {
        let ms = bdg_masses(&sing, Cx::new(dm, 0.0), mm, p);
        let want = (dm * dm + mm * mm).sqrt();
        for &x in &ms {
            maxe = maxe.max((x - want).abs());
            if (x - want).abs() > 1e-9 {
                ok_s = false;
            }
        }
        let mp = bdg_masses(&cc, Cx::new(dm, 0.0), mm, p);
        for (i, &x) in mp.iter().enumerate() {
            let want = if i < 4 { (dm - mm).abs() } else { dm + mm };
            maxe = maxe.max((x - want).abs());
            if (x - want).abs() > 1e-9 {
                ok_p = false;
            }
        }
        for &phi in &[0.3f64, 1.0, 2.2] {
            // K = cos(phi) Sing + i sin(phi) C : expected masses^2 = Delta^2 + m^2 -/+ 2 Delta m sin(phi)
            let kmix: CMat = (0..4).map(|a| (0..4).map(|b| sing[a][b].scale(phi.cos()) + (I * cc[a][b]).scale(phi.sin())).collect()).collect();
            let mx = bdg_masses(&kmix, Cx::new(dm, 0.0), mm, p);
            let lo = (dm * dm + mm * mm - 2.0 * dm * mm * phi.sin().abs()).sqrt();
            let hi = (dm * dm + mm * mm + 2.0 * dm * mm * phi.sin().abs()).sqrt();
            for (i, &x) in mx.iter().enumerate() {
                let want = if i < 4 { lo } else { hi };
                maxe = maxe.max((x - want).abs());
                if (x - want).abs() > 1e-9 {
                    ok_mix = false;
                }
            }
        }
    }
    rep.check("CS07b-rs", ok_s, format!("BdG: S-channel pairing Delta_S (K = C g^ch) with bare mass m: all 8 quasi-particle masses = sqrt(Delta^2 + m^2) (Delta={}, m={})", dm, mm));
    rep.check("CS07c-rs", ok_p, "BdG: P-channel pairing Delta_P (K = C): masses |Delta - m| (x4) and Delta + m (x4)".into());
    rep.check("CS07d-rs", ok_mix, format!("BdG: K = cos(phi) C g^ch + i sin(phi) C: masses sqrt(Delta^2 + m^2 -/+ 2 Delta m |sin phi|); max error over all BdG tests {:.1e}", maxe));
    // vacuum (zero-point) energy comparison per mode: -sum of positive eigenvalues, at |p| = 0.5
    let pz = [0.0, 0.0, 0.5];
    let es: f64 = bdg_masses(&sing, Cx::new(dm, 0.0), mm, pz).iter().map(|&x| (x * x + 0.25).sqrt()).sum();
    let ep: f64 = bdg_masses(&cc, Cx::new(dm, 0.0), mm, pz).iter().map(|&x| (x * x + 0.25).sqrt()).sum();
    rep.check("CS07e-rs", es > ep, format!("BdG zero-point energy -1/2 sum E is lower for the S channel ({:.6}) than for the P channel ({:.6}): the S = 0, J^P = 0^+ condensate is selected; the axion is its 0^- (phase) partner", -0.5 * es, -0.5 * ep));

    // ---------------- CS17: axion mass m_a = 2 m (constant gap, leading order in m) and the minimum at theta = pi/2
    let mut worst_a: f64 = 0.0;
    let mut lim: f64 = 0.0;
    for &d in &[0.05, 0.2, 0.5] {
        let r = axion_ratio_const(d, 0.1 * d);
        worst_a = worst_a.max((r / axion_ratio_closed(d, 0.1 * d) - 1.0).abs());
        lim = lim.max((axion_ratio_closed(d, 1e-6 * d) - 2.0).abs());
    }
    let mut thmin = 0.0;
    let mut vmin = f64::INFINITY;
    let mut arows = Vec::new();
    for i in 0..=360 {
        let th = 2.0 * PI * i as f64 / 360.0;
        let v = v_theta(0.2, 0.02, th);
        arows.push(vec![th, v - v_theta(0.2, 0.02, 0.5 * PI)]);
        if v < vmin - 1e-18 {
            vmin = v;
            thmin = th;
        }
    }
    csv(&format!("{}/axion_potential_D0.2_m0.02.csv", ddir), "theta,V_minus_V_at_pi_over_2", &arows);
    rep.check("CS17-rs", worst_a < 1e-6 && lim < 1e-9 && ((thmin - 0.5 * PI).abs() < 1e-9 || (thmin - 1.5 * PI).abs() < 1e-9),
        format!("constant gap: vacuum energy minimal at theta = pi/2 (S channel); numerical m_a/m = sqrt(V''/F^2)/m equals 2 sqrt(I_2(Delta^2+m^2)/I_2(Delta^2)) (rel. dev. {:.1e}, m = 0.1 Delta), which tends to 2 as m -> 0 (dev. {:.1e} at m = 1e-6 Delta); Delta = 0.05, 0.2, 0.5", worst_a, lim));

    // ---------------- CS08: control: contact alone below critical (kappa = 0.9, lambda = 0): no condensate in all methods
    let c_cjt = cjt_solve(&g, 0.9, 0.0, true, 0.5);
    let c_hs = hs_solve(&g, 0.9, 0.0, 0.5);
    let c_ks = ks_solve(&g, 0.9, 0.0, 0.5);
    rep.check("CS08-rs", c_cjt.sig0 < 1e-8 && c_hs.delta == 0.0 && c_ks.delta == 0.0,
        format!("control kappa = 0.9, lambda = 0 (no zeugon): no condensate: Sigma_CJT(0) = {:.1e}, Delta_HS = {:.1e}, Delta_KS = {:.1e}", c_cjt.sig0, c_hs.delta, c_ks.delta));

    // ---------------- CS09: parameter recursion until all three methods admit the superfluid
    //   start: pure zeugon (kappa = 0) with lambda = 0.30; raise the quartic coupling of V_ds (kappa) in steps of 0.05;
    //   a method "admits the superfluid" when it converges with V_min < 0 and a gap >= 0.01 Lambda
    //   while kappa < 1 (so that the contact alone stays below critical: the zeugon is required)
    let mut rec_rows = Vec::new();
    let mut final_set: Option<(f64, f64)> = None;
    let mut lam = 0.30;
    'outer: while lam < 0.6 {
        let mut kap = 0.0;
        while kap < 0.999 {
            let a = cjt_solve(&g, kap, lam, true, 0.5);
            let b = hs_solve(&g, kap, lam, 0.5);
            let c = ks_solve(&g, kap, lam, 0.5);
            // "admits the superfluid": converged, condensation energy < 0 and gap >= 0.01 Lambda (well resolved)
            let sa = a.converged && a.v < 0.0 && a.sig0 >= 1e-2;
            let sb = b.converged && b.v < 0.0 && b.delta >= 1e-2;
            let sc = c.converged && c.v < 0.0 && c.delta >= 1e-2;
            rep.note(format!("RECURSION kappa={:.2} lambda={:.2}  CJT Sigma(0)={:.4e} ({}), HS Delta={:.4e} ({}), KS Delta={:.4e} ({})",
                kap, lam, a.sig0, sa, b.delta, sb, c.delta, sc));
            rec_rows.push(vec![kap, lam, a.sig0, b.delta, c.delta, sa as i32 as f64, sb as i32 as f64, sc as i32 as f64]);
            if sa && sb && sc {
                final_set = Some((kap, lam));
                break 'outer;
            }
            kap = ((kap + 0.05) * 100.0).round() / 100.0;
        }
        lam = ((lam + 0.05) * 100.0).round() / 100.0;
    }
    csv(&format!("{}/recursion_log.csv", ddir), "kappa,lambda,Sigma0_CJT,Delta_HS,Delta_KS,CJT_superfluid,HS_superfluid,KS_superfluid", &rec_rows);
    rep.check("CS09-rs", final_set.is_some(), format!("parameter recursion ends with all three methods superfluid at (kappa, lambda) = {:?}, kappa < 1", final_set));

    // ---------------- CS10..: full results at the benchmark points
    let mut sets: Vec<(&str, f64, f64)> = vec![("A", 0.9, 0.15)];
    if let Some((k, l)) = final_set {
        sets.push(("R", k, l));
    }
    sets.push(("Z", 0.0, 0.30)); // pure zeugon exchange, CJT only expected
    let mut summ = Vec::new();
    for (name, kap, lam) in sets {
        rep.note(format!("# ---- benchmark set {}: kappa = {}, lambda = {} (alpha_eff = {:.6}, alpha_zeta = {:.6})", name, kap, lam, PI * lam, PI * lam / 2.0));
        let a = cjt_solve(&g, kap, lam, true, 0.5);
        let b = hs_solve(&g, kap, lam, 0.5);
        let c = ks_solve(&g, kap, lam, 0.5);
        // CJT profile
        let prow: Vec<Vec<f64>> = (0..g.len()).map(|i| vec![g.k2[i], a.sig[i]]).collect();
        csv(&format!("{}/cjt_sigma_set{}.csv", ddir, name), "p2,Sigma", &prow);
        let ma_cjt = if a.f2 > 0.0 { 4.0 * (a.j / a.f2).sqrt() } else { 0.0 };
        rep.note(format!("CJT  Sigma(0)={:.8e}  M_zeta={:.6e}  F={:.6e}  V_min={:.8e}  m_a/m={:.6}  iters={} converged={}",
            a.sig0, a.m2z.sqrt(), a.f2.sqrt(), a.v, ma_cjt, a.iters, a.converged));
        rep.note(format!("HS   Delta={:.8e}  M_zeta={:.6e}  F={:.6e}  V_min={:.8e}  K={:.6}  m_sigma/Delta={:.6}  m_a/m(m=0.01Delta)={:.6}  outer={} converged={}",
            b.delta, b.m2z.sqrt(), b.f2.sqrt(), b.v, b.kk, if b.delta > 0.0 { b.msig / b.delta } else { 0.0 }, if b.delta > 0.0 { axion_ratio_const(b.delta, 0.01 * b.delta) } else { 0.0 }, b.outer, b.converged));
        rep.note(format!("KS   Delta={:.8e}  M_zeta={:.6e}  F={:.6e}  V_min={:.8e}  K={:.6}  m_sigma/Delta={:.6}  m_a/m(m=0.01Delta)={:.6}  outer={} converged={}",
            c.delta, c.m2z.sqrt(), c.f2.sqrt(), c.v, c.kk, if c.delta > 0.0 { c.msig / c.delta } else { 0.0 }, if c.delta > 0.0 { axion_ratio_const(c.delta, 0.01 * c.delta) } else { 0.0 }, c.outer, c.converged));
        if a.sig0 > 0.0 {
            rep.check(&format!("CS10{}-rs", name), (a.v - a.vfun).abs() < 1e-6 * a.v.abs(),
                format!("CJT set {}: stationary value -4 Int[ln(1+S^2/k^2) - S^2/(k^2+S^2)] = full 2PI functional ({:.10e} vs {:.10e})", name, a.v, a.vfun));
            rep.check(&format!("CS11{}-rs", name), a.v < 0.0 && a.converged,
                format!("CJT set {}: converged superfluid with condensation energy V_min = {:.6e} < 0", name, a.v));
            // the axion mass of the momentum-dependent gap at leading order in m: m_ax/m = 4 sqrt(J_Sigma)/F (closed form)
            rep.check(&format!("CS12{}-rs", name), (a.m2z - 2.0 * PI2 * lam * a.f2).abs() <= 1e-8 * a.m2z && ma_cjt > 1.5 && ma_cjt < 2.5,
                format!("CJT set {}: zeugon mass self-consistent, M^2 = 2 pi^2 lambda F^2 = {:.6e}; Sigma(0) = {:.6e}, M_zeta = {:.6e}, F = {:.6e}; axion mass at leading order in m, m_ax/m = 4 sqrt(J_Sigma)/F = {:.6}", name, a.m2z, a.sig0, a.m2z.sqrt(), a.f2.sqrt(), ma_cjt));
        }
        for (lab, r) in [("HS", &b), ("KS", &c)] {
            if r.delta > 0.0 {
                rep.check(&format!("CS13{}{}-rs", name, lab), r.converged && r.v < 0.0 && (r.m2z - 2.0 * PI2 * lam * r.f2).abs() <= 1e-7 * r.m2z && r.msig > 0.0,
                    format!("{} set {}: self-consistent superfluid, Delta = {:.6e}, V_min = {:.6e} < 0, M_zeta = {:.6e}, F = {:.6e}, projected coupling K = {:.6}, amplitude mode m_sigma/Delta = {:.6} (kinetic coefficient 2 I_2 assumed), |M^2 - 2 pi^2 lambda F^2|/M^2 = {:.1e}", lab, name, r.delta, r.v, r.m2z.sqrt(), r.f2.sqrt(), r.kk, r.msig / r.delta, (r.m2z - 2.0 * PI2 * lam * r.f2).abs() / r.m2z));
            }
        }
        // potentials for figures (HS at its fixed-point K, KS at its self-consistent M)
        if b.delta > 0.0 && c.delta > 0.0 {
            let mut prow2 = Vec::new();
            let dmax = 2.0 * b.delta.max(c.delta);
            for i in 1..=200 {
                let d = dmax * i as f64 / 200.0;
                prow2.push(vec![d, v_hs(d, b.kk), v_ks(&g, d, kap, lam, c.m2z)]);
            }
            csv(&format!("{}/potentials_set{}.csv", ddir, name), "Delta,V_HS,V_KS", &prow2);
        }
        if name == "Z" {
            rep.check("CS18-rs", a.converged && a.sig0 > 1e-3 && b.delta == 0.0 && c.delta == 0.0,
                format!("set Z (pure zeugon, kappa = 0, lambda = 0.3 > 1/4): CJT condenses (Sigma(0) = {:.4e}; Sigma(0) exp(pi/sqrt(4 lambda - 1)) = {:.4}, the coefficient of the essential-singularity scaling), but the constant-gap methods HS and KS do not (kappa + 2 lambda = 0.6 < 1)",
                    a.sig0, a.sig0 * (PI / (4.0 * lam - 1.0).sqrt()).exp()));
        }
        summ.push(vec![kap, lam, a.sig0, a.v, a.f2.sqrt(), a.m2z.sqrt(), ma_cjt, b.delta, b.v, b.f2.sqrt(), b.m2z.sqrt(), b.msig, c.delta, c.v, c.f2.sqrt(), c.m2z.sqrt(), c.msig]);
    }
    csv(&format!("{}/summary.csv", ddir),
        "kappa,lambda,CJT_Sigma0,CJT_Vmin,CJT_F,CJT_Mzeta,CJT_ma_over_m,HS_Delta,HS_Vmin,HS_F,HS_Mzeta,HS_msigma,KS_Delta,KS_Vmin,KS_F,KS_Mzeta,KS_msigma", &summ);

    // ---------------- CS14: zeugon mediation: at set A the contact alone gives nothing (CS08 uses kappa = 0.9, lambda = 0)
    rep.check("CS14-rs", c_cjt.sig0 < 1e-8 && summ[0][2] > 1e-6 && summ[0][7] > 1e-6 && summ[0][12] > 1e-6,
        "set A (kappa = 0.9, lambda = 0.15): all three methods superfluid, while the same contact coupling without the zeugon is not (CS08): the zeugon mediates the pairing".into());

    // ---------------- CS15: kappa_c(lambda) scan of the nonlinear solvers near set A's lambda, for the figure
    let mut rows_on = Vec::new();
    for ik in 0..=20 {
        let kap = 0.5 + 0.025 * ik as f64;
        let a = cjt_solve(&g, kap, 0.15, true, 0.5);
        let b = hs_solve(&g, kap, 0.15, 0.5);
        let c = ks_solve(&g, kap, 0.15, 0.5);
        rows_on.push(vec![kap, a.sig0, b.delta, c.delta]);
    }
    csv(&format!("{}/gap_vs_kappa_lambda015.csv", ddir), "kappa,Sigma0_CJT,Delta_HS,Delta_KS", &rows_on);
    rep.note("# wrote gap_vs_kappa_lambda015.csv (gap versus contact coupling at lambda = 0.15)".into());
    // CS20: onsets on this scan (Feynman gauge, self-consistent zeugon mass, kappa step 0.025): the CJT amplitude is zero up to
    // kappa = 0.65 and nonzero from 0.675 (CJT line: 0.666); HS and KS are zero up to 0.675 and nonzero from 0.70 (constant-gap
    // line: 1 - 2 lambda = 0.70); exactly on that line the HS and KS amplitudes are of order 1e-3 (marginal)
    let at = |k: f64| rows_on.iter().find(|r| (r[0] - k).abs() < 1e-9).unwrap().clone();
    let (r650, r675, r700, r725) = (at(0.65), at(0.675), at(0.70), at(0.725));
    rep.check("CS20-rs", r650[1] == 0.0 && r650[2] == 0.0 && r650[3] == 0.0 && r675[1] > 1e-3 && r675[2] == 0.0 && r675[3] == 0.0
            && r700[2] > 0.0 && r700[3] > 0.0 && r700[2] < 1e-2 && r725[2] > 1e-2 && r725[3] > 1e-2,
        format!("onsets at lambda = 0.15 (Feynman): kappa = 0.650: all three amplitudes zero; 0.675: CJT {:.4e}, HS and KS zero; 0.700: CJT {:.4e}, HS {:.4e}, KS {:.4e} (marginal, on the line 1 - 2 lambda); 0.725: HS {:.4e}, KS {:.4e}",
            r675[1], r700[1], r700[2], r700[3], r725[2], r725[3]));

    // ---------------- CS19: grid convergence and the cross-check grid of the Python program
    //   the benchmark sets are recomputed on t-grids [-40, 0] with 25x8, 50x8 (production) and 100x8 nodes, and on the
    //   Python program's grid 20x6; the 20x6 values are written for the Python comparison (same discrete problem).
    let bench = [("A", 0.9, 0.15), ("R", 0.45, 0.30), ("Z", 0.0, 0.30)];
    let mut conv_rows = Vec::new();
    let mut maxrel_a: f64 = 0.0;
    let mut cross_rows = Vec::new();
    for (bi, &(_, kap, lam)) in bench.iter().enumerate() {
        let mut vals: Vec<[f64; 4]> = Vec::new();
        for &(np, nq) in &[(25usize, 8usize), (50, 8), (100, 8), (20, 6)] {
            let gg = LogGrid::new(-40.0, np, nq);
            let a = cjt_solve(&gg, kap, lam, true, if kap == 0.0 { 0.01 } else { 0.5 });
            let b = hs_solve(&gg, kap, lam, 0.5);
            let c = ks_solve(&gg, kap, lam, 0.5);
            vals.push([a.sig0, a.m2z.sqrt(), b.delta, c.delta]);
            conv_rows.push(vec![bi as f64, kap, lam, (np * nq) as f64, a.sig0, a.m2z.sqrt(), b.delta, b.m2z.sqrt(), c.delta, c.m2z.sqrt()]);
            if np == 20 {
                cross_rows.push(vec![kap, lam, a.sig0, a.m2z.sqrt(), b.delta, b.m2z.sqrt(), c.delta, c.m2z.sqrt()]);
            }
        }
        let rel = |x: f64, y: f64| if y != 0.0 { ((x - y) / y).abs() } else { x.abs() };
        let d1: f64 = (0..4).map(|q| rel(vals[1][q], vals[2][q])).fold(0.0, f64::max);
        let d0: f64 = (0..4).map(|q| rel(vals[0][q], vals[2][q])).fold(0.0, f64::max);
        rep.note(format!("GRID set {}: max rel. change vs 800 nodes: 200 nodes {:.2e}, 400 nodes (production) {:.2e}", bench[bi].0, d0, d1));
        if bi == 0 {
            maxrel_a = d1;
        }
    }
    csv(&format!("{}/grid_convergence.csv", ddir), "set_index,kappa,lambda,nodes,CJT_Sigma0,CJT_Mzeta,HS_Delta,HS_Mzeta,KS_Delta,KS_Mzeta", &conv_rows);
    csv(&format!("{}/crosscheck_grid20x6.csv", ddir), "kappa,lambda,CJT_Sigma0,CJT_Mzeta,HS_Delta,HS_Mzeta,KS_Delta,KS_Mzeta", &cross_rows);
    rep.check("CS19-rs", maxrel_a < 1e-3, format!("set A production values (400 nodes) differ from 800-node values by at most {:.1e} (relative); see the GRID lines for sets R and Z", maxrel_a));

    rep.note(format!("# elapsed {:.2} s", t_start.elapsed().as_secs_f64()));
    rep.note(format!("# SUMMARY {} PASS, {} FAIL", rep.npass, rep.nfail));
    let mut out = rep.lines.join("\n");
    out.push('\n');
    fs::write(format!("{}/reports/condensate_rust.txt", base), out).expect("write report");
}
