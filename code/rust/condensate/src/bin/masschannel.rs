//! masschannel -- PROJECT axion_composite: does the dark spinor prefer to pair (mho_1 mho_2 Cooper pairs) or to
//! acquire a dynamical Dirac mass (mhobar_1 mho_1)?  And does the superfluid survive in the Landau gauge?
//!
//! WHY THIS PROGRAM EXISTS
//!   The pairing channel mho_1 mho_2 (zeta charge 2 - 1 = 1) is attractive because the zeugon couples the two species
//!   with charges of opposite sign (q_1 q_2 = -2 < 0 for the particle-particle channel means attraction after charge
//!   conjugation: the ladder coupling is q_1 (-q_2) g^2 = 2 g^2, lambda = 2 g^2/(4 pi^2)).  The same zeugon exchange
//!   also attracts a particle and its OWN antiparticle, with coupling q_s^2 g^2: the particle-antiparticle (mass)
//!   channel mhobar_s mho_s.  In units of the pairing coupling lambda the mass channels have
//!       mho_1 :  q_1^2 / (q_1 |q_2|) = 4/2 = 2   ->  2 lambda
//!       mho_2 :  q_2^2 / (q_1 |q_2|) = 1/2      ->  lambda/2
//!       mhobar_1 mho_2 (off-diagonal): q_1 q_2 < 0 -> repulsive (no instability).
//!   The contact operator +G J_1.J_2 contributes to no diagonal mass channel (its Hartree term needs <J> = 0 by Lorentz
//!   invariance; its exchange (Fock) term contains only the off-diagonal bilinears mhobar_1 Gamma mho_2).
//!   A dynamical mass is neutral under U(1)_zeta and U(1)_D3, but breaks U(1)_PQ and the species-odd axial U(1)_A3.
//!   This program decides, for the benchmark sets A (kappa 0.9, lambda 0.15), R (0.45, 0.30), Z (0, 0.30):
//!     (1) whether the trivial vacuum is unstable towards the mass channels (normal vacuum, massless zeugon);
//!     (2) whether the PAIRED vacuum is stable against small masses m_1, m_2 (exact linear response, with coherence
//!         factors, from the Nambu spectrum checked in MC04/MC05);
//!     (3) the CJT energy of the pure mass phase (mho_1 massive, zeugon massless) against the paired phase;
//!     (4) the three condensation methods (CJT, HS, KS) in the Landau gauge.
//!
//! GAUGE
//!   Ladder (rainbow) truncation, no wave-function renormalization.  For a Lorentz-scalar self-energy the Dirac algebra
//!   of the zeugon vertex gives gamma_mu 1 gamma_nu D_mu_nu(q) with D_mu_nu = [delta_mu_nu - (1 - xi) qhat_mu qhat_nu]/(q^2+M^2):
//!   gamma_mu gamma_nu delta_mu_nu = 4 (Feynman, xi = 1) and gamma_mu gamma_nu (delta - qhat qhat)_mu_nu = 3 (Landau, xi = 0),
//!   checked in MC01.  So the Landau-gauge kernel is the Feynman one with lambda -> (3/4) lambda in every ZEUGON kernel,
//!   while the Higgs relation M_zeta^2 = 2 pi^2 lambda F^2 (a property of the gauge field, not of the ladder) keeps lambda.
//!
//! NAMBU SPECTRUM WITH TWO MASSES (MC04, MC05)
//!   With the S-channel pair amplitude Delta and Dirac masses m_1, m_2 the 16x16 Nambu Hamiltonian has the rest-frame
//!   quasi-particle masses (4 each)
//!       E_pm^2 = Delta^2 + s/2 -/+ sqrt( (d/2)^2 + Delta^2 (m_1 - m_2)^2 ),   s = m_1^2 + m_2^2,  d = m_1^2 - m_2^2,
//!   so per Euclidean momentum the fermion determinant is P = (k^2 + E_+^2)(k^2 + E_-^2)
//!       = (k^2 + Delta^2 + s/2)^2 - (d/2)^2 - Delta^2 (m_1 - m_2)^2,
//!   and the one-loop vacuum energy is -2 Int dmu ln P, dmu = k^2 dk^2/(16 pi^2) (m = 0: -4 Int dmu ln(k^2+Delta^2), the
//!   pair energy of the condensation program; Delta = 0: -2 Int dmu ln(k^2 + m_1^2) - 2 Int dmu ln(k^2 + m_2^2)).
//!   Writing L = 2 ln P, the rainbow CJT equations are
//!       Delta(p) = Int dk^2 k^2 [kappa + lam_k Dav(p,k;M^2)] (1/8) dL/dDelta,
//!       m_1(p)   = Int dk^2 k^2 [2 lam_k Dav(p,k;M^2)]      (1/4) dL/dm_1,
//!       m_2(p)   = Int dk^2 k^2 [(lam_k/2) Dav(p,k;M^2)]    (1/4) dL/dm_2,
//!   (lam_k = lambda (Feynman) or 3 lambda/4 (Landau)), each reducing to the single-channel equation when the other
//!   functions vanish.  Linearized in m at fixed Delta(k): (1/4) dL/dm_1 = m_1/A - Delta^2 (m_1 - m_2)/A^2,
//!   (1/4) dL/dm_2 = m_2/A + Delta^2 (m_1 - m_2)/A^2, A = k^2 + Delta^2.  The paired vacuum is stable against masses iff
//!   the largest eigenvalue mu_m of this linear operator is below 1.  Note that the pairing COUPLES m_1 and m_2.
//!
//! APPROXIMATIONS (stated in the documents as assumptions): ladder/rainbow truncation [AS-LADDER]; for HS and KS the
//!   background is the constant gap of that method while the mass response is still computed with the momentum-dependent
//!   ladder kernel; the zeugon mass in the paired background is the self-consistent Higgs mass of the method.
//!
//! CHECKS: MC01 gauge algebra; MC02 regression against the condensation program (Feynman gauge); MC03 Landau-gauge
//!   ground states; MC04 two-mass Nambu spectrum; MC05 curvature of the one-loop energy; MC06 normal-vacuum critical
//!   couplings (Feynman 1/4, Landau 1/3); MC07 stability of the paired vacua; MC08 pure mass phase vs paired phase;
//!   MC09 scan of (kappa, lambda): where all requirements hold at once (the viable window);
//!   MC09b the gaps of the six (method, gauge) cases at the excluded point (0.8, 0.10): no gap in the Landau gauge.
//! OUTPUT: reports/masschannel_rust.txt, data/masschannel/*.csv.
//! RUN: cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin masschannel
#![allow(clippy::needless_range_loop)]
#[path = "../num.rs"]
mod num;
use num::*;
use std::f64::consts::PI;
use std::fs;

const PI2: f64 = PI * PI;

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

// ---------------------------------------------------------------------------------------------- closed forms
fn itil(m2: f64) -> f64 {
    if m2 == 0.0 { 1.0 } else { 1.0 - m2 * (1.0 / m2).ln_1p() }
}
fn i2til(m2: f64) -> f64 {
    (1.0 / m2).ln_1p() - 1.0 / (1.0 + m2)
}
fn loop4(m2: f64) -> f64 {
    if m2 == 0.0 { return 0.0; }
    (m2.ln_1p() + m2 - m2 * m2 * (1.0 / m2).ln_1p()) / (8.0 * PI2)
}
fn f2_const(d2: f64) -> f64 {
    if d2 == 0.0 { 0.0 } else { d2 * i2til(d2) / (4.0 * PI2) }
}
/// angular average of 1/((p-k)^2 + M^2)
fn dav(p2: f64, k2: f64, m2: f64) -> f64 {
    let a = p2 + k2 + m2;
    let r = ((p2 - k2) * (p2 - k2) + m2 * (2.0 * p2 + 2.0 * k2 + m2)).sqrt();
    2.0 / (a + r)
}

// ---------------------------------------------------------------------------------------------- Higgs root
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
            if side == -1 { fa *= 0.5; }
            side = -1;
        } else {
            a = c;
            fa = fc;
            if side == 1 { fb *= 0.5; }
            side = 1;
        }
    }
    ((a * fb - b * fa) / (fb - fa), false)
}

// ---------------------------------------------------------------------------------------------- CJT pair channel
// lk = coupling in the zeugon kernel (lambda or 3 lambda/4); lh = coupling of the Higgs relation (lambda).
struct Cjt {
    sig: Vec<f64>,
    sig0: f64,
    m2z: f64,
    v: f64,
    converged: bool,
}
fn sigma_at(p2: f64, g: &LogGrid, kappa: f64, lk: f64, m2z: f64, s: &[f64]) -> f64 {
    (0..g.len()).map(|j| g.wk2[j] * g.k2[j] * (kappa + lk * dav(p2, g.k2[j], m2z)) * s[j]).sum()
}
fn cjt_fixed_m(g: &LogGrid, kappa: f64, lk: f64, m2z: f64, start: &[f64]) -> (Vec<f64>, bool) {
    let n = g.len();
    let kmat: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| g.wk2[j] * g.k2[j] * (kappa + lk * dav(g.k2[i], g.k2[j], m2z))).collect())
        .collect();
    let mut sig = start.to_vec();
    for _ in 0..60000 {
        let s: Vec<f64> = (0..n).map(|j| sig[j] / (g.k2[j] + sig[j] * sig[j])).collect();
        let new: Vec<f64> = (0..n).map(|i| (0..n).map(|j| kmat[i][j] * s[j]).sum()).collect();
        let smax = new.iter().cloned().fold(0.0, f64::max);
        let diff = (0..n).map(|i| (new[i] - sig[i]).abs()).fold(0.0, f64::max);
        sig = new;
        if smax < 1e-13 {
            return (vec![0.0; n], true);
        }
        if diff < 1e-12 * smax {
            return (sig, true);
        }
    }
    (sig, false)
}
fn pagels_stokar(g: &LogGrid, kappa: f64, lk: f64, m2z: f64, sig: &[f64], s: &[f64]) -> f64 {
    let h: f64 = 1e-4;
    let mut f2 = 0.0;
    for i in 0..g.len() {
        let k2 = g.k2[i];
        let sp = sigma_at(k2 * h.exp(), g, kappa, lk, m2z, s);
        let sm = sigma_at(k2 * (-h).exp(), g, kappa, lk, m2z, s);
        let dsig = (sp - sm) / (k2 * (h.exp() - (-h).exp()));
        let x = sig[i] * sig[i];
        let dx = 2.0 * sig[i] * dsig;
        f2 += g.wk2[i] * k2 * (x - 0.25 * k2 * dx) / ((k2 + x) * (k2 + x));
    }
    f2 / (4.0 * PI2)
}
fn cjt_solve(g: &LogGrid, kappa: f64, lk: f64, lh: f64, init: f64) -> Cjt {
    let n = g.len();
    let fresh = vec![init; n];
    let mut warm = fresh.clone();
    let mut ok = true;
    let mut eval = |m2: f64, warm: &mut Vec<f64>| -> (Vec<f64>, f64) {
        let st = if warm.iter().any(|&x| x > 0.0) { warm.clone() } else { fresh.clone() };
        let (sig, conv) = cjt_fixed_m(g, kappa, lk, m2, &st);
        ok &= conv;
        if sig.iter().any(|&x| x > 0.0) {
            *warm = sig.clone();
        }
        let s: Vec<f64> = (0..n).map(|j| sig[j] / (g.k2[j] + sig[j] * sig[j])).collect();
        let f2 = pagels_stokar(g, kappa, lk, m2, &sig, &s);
        (sig, f2)
    };
    let (sig0v, f20) = eval(0.0, &mut warm);
    let (m2z, rok) = if f20 == 0.0 || lh == 0.0 {
        (0.0, true)
    } else {
        zeugon_root(|m2| { let (_, f2) = eval(m2, &mut warm); 2.0 * PI2 * lh * f2 - m2 }, 2.0 * PI2 * lh * f20)
    };
    let (sig, _) = if m2z == 0.0 { (sig0v, f20) } else { eval(m2z, &mut warm) };
    let s: Vec<f64> = (0..n).map(|j| sig[j] / (g.k2[j] + sig[j] * sig[j])).collect();
    let sig0 = sigma_at(0.0, g, kappa, lk, m2z, &s);
    let mut v = 0.0;
    for i in 0..n {
        let k2 = g.k2[i];
        let w = g.wk2[i] * k2 / (16.0 * PI2);
        let x = sig[i] * sig[i];
        v += -4.0 * w * ((x / k2).ln_1p() - x / (k2 + x));
    }
    Cjt { sig, sig0, m2z, v, converged: ok && rok }
}

// ---------------------------------------------------------------------------------------------- HS and KS
fn ddav(g: &LogGrid, d2: f64, m2z: f64) -> f64 {
    let n = g.len();
    let w: Vec<f64> = (0..n).map(|i| g.wk2[i] * g.k2[i] / (g.k2[i] + d2)).collect();
    let mut num = 0.0;
    for i in 0..n {
        let row: f64 = (0..n).map(|j| dav(g.k2[i], g.k2[j], m2z) * w[j]).sum();
        num += w[i] * row;
    }
    let den: f64 = w.iter().sum();
    num / (den * den)
}
fn v_hs(d: f64, kk: f64) -> f64 {
    d * d / (4.0 * PI2 * kk) - loop4(d * d)
}
fn v_ks(g: &LogGrid, d: f64, kappa: f64, lk: f64, m2z: f64) -> f64 {
    let d2 = d * d;
    if d2 == 0.0 { return 0.0; }
    let it = itil(d2);
    let kk = kappa + lk * ddav(g, d2, m2z);
    -loop4(d2) + d2 * it / (2.0 * PI2) - d2 * it * it * kk / (4.0 * PI2)
}
fn hs_fixed_m(g: &LogGrid, kappa: f64, lk: f64, m2z: f64) -> (f64, f64) {
    let phi = |d: f64| -> (f64, f64) {
        let kk = kappa + lk * ddav(g, d * d, m2z);
        (kk * itil(d * d) - 1.0, kk)
    };
    let nscan = 160;
    let (a, b) = ((1e-7f64).ln(), 0.0f64);
    let us: Vec<f64> = (0..=nscan).map(|i| a + (b - a) * i as f64 / nscan as f64).collect();
    let ph: Vec<f64> = us.iter().map(|&u| phi(u.exp()).0).collect();
    let mut best: Option<(f64, f64, f64)> = None;
    for i in 0..nscan {
        if ph[i] > 0.0 && ph[i + 1] <= 0.0 {
            let (mut lo, mut hi) = (us[i], us[i + 1]);
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                if phi(mid.exp()).0 > 0.0 { lo = mid } else { hi = mid }
                if hi - lo < 1e-14 { break; }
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
        Some((d, kk, _)) => (d, kk),
        None => (0.0, kappa + lk * ddav(g, 1e-300, m2z)),
    }
}
fn ks_minimize(g: &LogGrid, kappa: f64, lk: f64, m2z: f64) -> f64 {
    let nscan = 200;
    let (a, b) = ((1e-7f64).ln(), 0.0f64);
    let vals: Vec<(f64, f64)> = (0..=nscan)
        .map(|i| { let u = a + (b - a) * i as f64 / nscan as f64; (u, v_ks(g, u.exp(), kappa, lk, m2z)) })
        .collect();
    let mut best: Option<usize> = None;
    for i in 1..nscan {
        if vals[i].1 < vals[i - 1].1 && vals[i].1 <= vals[i + 1].1 && vals[i].1 < 0.0 && best.map_or(true, |j| vals[i].1 < vals[j].1) {
            best = Some(i);
        }
    }
    let ib = match best { None => return 0.0, Some(i) => i };
    let (mut lo, mut hi): (f64, f64) = (vals[ib - 1].0, vals[ib + 1].0);
    let gr = (5.0f64.sqrt() - 1.0) / 2.0;
    for _ in 0..200 {
        let c = hi - gr * (hi - lo);
        let d = lo + gr * (hi - lo);
        if v_ks(g, c.exp(), kappa, lk, m2z) < v_ks(g, d.exp(), kappa, lk, m2z) { hi = d } else { lo = c }
        if (hi - lo).abs() < 1e-13 { break; }
    }
    (0.5 * (lo + hi)).exp()
}
/// constant-gap method (HS if hs, else KS): returns (Delta, M^2, V, K, converged)
fn const_gap(g: &LogGrid, kappa: f64, lk: f64, lh: f64, hs: bool) -> (f64, f64, f64, f64, bool) {
    let solve = |m2: f64| -> f64 { if hs { hs_fixed_m(g, kappa, lk, m2).0 } else { ks_minimize(g, kappa, lk, m2) } };
    let d0 = solve(0.0);
    let (m2z, rok) = if d0 == 0.0 || lh == 0.0 {
        (0.0, true)
    } else {
        zeugon_root(|m2| 2.0 * PI2 * lh * f2_const(solve(m2) * solve(m2)) - m2, 2.0 * PI2 * lh * f2_const(d0 * d0))
    };
    let d = solve(m2z);
    let kk = kappa + lk * ddav(g, (d * d).max(1e-300), m2z);
    let v = if d == 0.0 { 0.0 } else if hs { v_hs(d, kk) } else { v_ks(g, d, kappa, lk, m2z) };
    (d, m2z, v, kk, rok)
}

// ---------------------------------------------------------------------------------------------- Dirac algebra, Nambu
fn pauli() -> [[[Cx; 2]; 2]; 4] {
    [
        [[ONE, ZERO], [ZERO, ONE]],
        [[ZERO, ONE], [ONE, ZERO]],
        [[ZERO, -I], [I, ZERO]],
        [[ONE, ZERO], [ZERO, -ONE]],
    ]
}
/// Minkowski chiral gammas gamma^mu = [[0, sigma^mu],[sigmabar^mu, 0]]
fn gammas_mink() -> Vec<CMat> {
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
/// Euclidean gammas: gE_4 = gamma^0, gE_j = -i gamma^j (hermitian, {gE_mu, gE_nu} = 2 delta)
fn gammas_eucl() -> Vec<CMat> {
    let gm = gammas_mink();
    let mut v: Vec<CMat> = (1..4).map(|j| gm[j].iter().map(|r| r.iter().map(|&x| x * (-I)).collect()).collect()).collect();
    v.push(gm[0].clone());
    v
}
/// rest-frame masses (positive eigenvalues of the 16x16 Nambu Hamiltonian with momentum p, minus p^2), two masses
fn bdg_masses2(k_pair: &CMat, delta: Cx, m1: f64, m2: f64, p: [f64; 3]) -> Vec<f64> {
    let g = gammas_mink();
    let beta = g[0].clone();
    let alpha: Vec<CMat> = (1..4).map(|i| cmul(&g[0], &g[i])).collect();
    let h = |q: [f64; 3], m: f64| -> CMat {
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
    let pm = [-p[0], -p[1], -p[2]];
    let h1 = h(p, m1);
    let h2 = h(p, m2);
    let h1mt = ctrans(&h(pm, m1));
    let h2mt = ctrans(&h(pm, m2));
    let kd: CMat = k_pair.iter().map(|r| r.iter().map(|&x| x * delta.conj()).collect()).collect();
    let kdag_d = cdag(&kd);
    let mkt: CMat = ctrans(&kd).iter().map(|r| r.iter().map(|&x| -x).collect()).collect();
    let mkt_dag = cdag(&mkt);
    let mut big = czeros(16);
    for a in 0..4 {
        for b in 0..4 {
            big[a][b] = h1[a][b];
            big[4 + a][4 + b] = h2[a][b];
            big[8 + a][8 + b] = -h1mt[a][b];
            big[12 + a][12 + b] = -h2mt[a][b];
            big[4 + a][8 + b] = kdag_d[a][b];
            big[8 + a][4 + b] = kd[a][b];
            big[a][12 + b] = mkt_dag[a][b];
            big[12 + a][b] = mkt[a][b];
        }
    }
    assert!(cmaxdiff(&big, &cdag(&big)) < 1e-14);
    let ev = hermitian_eigenvalues(&big);
    let p2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    let mut ms: Vec<f64> = ev.iter().filter(|&&e| e > 0.0).map(|&e| (e * e - p2).max(0.0).sqrt()).collect();
    ms.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ms
}
/// E_-^2, E_+^2 of the two-mass Nambu spectrum (closed form)
fn e2pm(d: f64, m1: f64, m2: f64) -> (f64, f64) {
    let s = m1 * m1 + m2 * m2;
    let dd = m1 * m1 - m2 * m2;
    let r = (0.25 * dd * dd + d * d * (m1 - m2) * (m1 - m2)).sqrt();
    (d * d + 0.5 * s - r, d * d + 0.5 * s + r)
}
/// L = 2 ln P (P = (k^2+E_-^2)(k^2+E_+^2)), relative to the massless value 2 ln k^4
fn ell(k2: f64, d: f64, m1: f64, m2: f64) -> f64 {
    let (a, b) = e2pm(d, m1, m2);
    2.0 * ((a / k2).ln_1p() + (b / k2).ln_1p())
}

// ---------------------------------------------------------------------------------------------- largest eigenvalue
/// Largest (algebraic) real eigenvalue of a real matrix whose spectrum is real (here: a product of a symmetric
/// positive kernel and a symmetric weight), by power iteration on T + shift*I; returns (mu, residual).
fn top_eig(t: &[Vec<f64>]) -> (f64, f64) {
    let n = t.len();
    let pow = |shift: f64| -> (f64, Vec<f64>) {
        let mut v = vec![1.0; n];
        let mut mu = 0.0;
        for _ in 0..20000 {
            let w: Vec<f64> = (0..n).map(|i| (0..n).map(|j| t[i][j] * v[j]).sum::<f64>() + shift * v[i]).collect();
            let nw = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            let rq: f64 = (0..n).map(|i| w[i] * v[i]).sum::<f64>() / (nv * nv);
            let wn: Vec<f64> = w.iter().map(|x| x / nw).collect();
            let conv = (rq - mu).abs() < 1e-14 * rq.abs().max(1e-300);
            mu = rq;
            v = wn;
            if conv { break; }
        }
        (mu - shift, v)
    };
    let (mu0, v0) = pow(0.0);
    // if the dominant eigenvalue is negative, shift by its magnitude to reach the largest algebraic one
    let (mu, v) = if mu0 < 0.0 { pow(-mu0 * 1.05) } else { (mu0, v0) };
    let tv: Vec<f64> = (0..n).map(|i| (0..n).map(|j| t[i][j] * v[j]).sum::<f64>()).collect();
    let res = (0..n).map(|i| (tv[i] - mu * v[i]).powi(2)).sum::<f64>().sqrt() / mu.abs().max(1e-300);
    (mu, res)
}
/// Linear mass operator in a paired background: unknowns (m_1(k_a), m_2(k_a)).  gap(k) = pair amplitude at node k.
fn mass_operator(g: &LogGrid, lk: f64, m2z: f64, gap: &[f64]) -> Vec<Vec<f64>> {
    let n = g.len();
    let c = [2.0 * lk, 0.5 * lk];
    let mut t = vec![vec![0.0; 2 * n]; 2 * n];
    for i in 0..n {
        for j in 0..n {
            let k2 = g.k2[j];
            let a = k2 + gap[j] * gap[j];
            let x = gap[j] * gap[j] / (a * a);
            let w = g.wk2[j] * k2 * dav(g.k2[i], k2, m2z);
            // s_1 = m_1 (1/A - x) + m_2 x ;  s_2 = m_1 x + m_2 (1/A - x)
            t[i][j] = c[0] * w * (1.0 / a - x);
            t[i][n + j] = c[0] * w * x;
            t[n + i][j] = c[1] * w * x;
            t[n + i][n + j] = c[1] * w * (1.0 / a - x);
        }
    }
    t
}
/// pure mass phase of one species: CJT for m(p) with coupling c, massless zeugon; returns (m(0), V)
fn mass_phase(g: &LogGrid, c: f64) -> (f64, f64, bool) {
    let n = g.len();
    let kmat: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| g.wk2[j] * g.k2[j] * c * dav(g.k2[i], g.k2[j], 0.0)).collect()).collect();
    let mut m = vec![0.3; n];
    let mut conv = false;
    for _ in 0..200000 {
        let s: Vec<f64> = (0..n).map(|j| m[j] / (g.k2[j] + m[j] * m[j])).collect();
        let new: Vec<f64> = (0..n).map(|i| (0..n).map(|j| kmat[i][j] * s[j]).sum()).collect();
        let mmax = new.iter().cloned().fold(0.0, f64::max);
        let diff = (0..n).map(|i| (new[i] - m[i]).abs()).fold(0.0, f64::max);
        m = new;
        if mmax < 1e-13 { m = vec![0.0; n]; conv = true; break; }
        if diff < 1e-12 * mmax { conv = true; break; }
    }
    let s: Vec<f64> = (0..n).map(|j| m[j] / (g.k2[j] + m[j] * m[j])).collect();
    let m0: f64 = (0..n).map(|j| g.wk2[j] * g.k2[j] * c * dav(0.0, g.k2[j], 0.0) * s[j]).sum();
    let mut v = 0.0;
    for i in 0..n {
        let k2 = g.k2[i];
        let x = m[i] * m[i];
        v += -2.0 * g.wk2[i] * k2 / (16.0 * PI2) * ((x / k2).ln_1p() - x / (k2 + x));
    }
    (m0, v, conv)
}

fn main() {
    let t0 = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/masschannel", base);
    fs::create_dir_all(&ddir).expect("mkdir");
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note("# masschannel (pure Rust): pairing versus dynamical mass; Landau-gauge condensation".into());
    rep.note("# units: Euclidean cutoff Lambda = 1; lambda = alpha_eff/pi (pair-channel ladder coupling); kappa = G/(4 pi^2)".into());

    // ------------------------------------------------ MC01 gauge algebra
    let ge = gammas_eucl();
    let mut e_cl: f64 = 0.0;
    for mu in 0..4 {
        for nu in 0..4 {
            let ac = cmul(&ge[mu], &ge[nu]);
            let ca = cmul(&ge[nu], &ge[mu]);
            for a in 0..4 {
                for b in 0..4 {
                    let want = if a == b && mu == nu { 2.0 } else { 0.0 };
                    e_cl = e_cl.max(((ac[a][b] + ca[a][b]) - Cx::new(want, 0.0)).abs());
                }
            }
        }
    }
    let mut e_l: f64 = 0.0;
    for q in [[0.3f64, -0.7, 0.2, 0.9], [1.0, 0.0, 0.0, 0.0], [0.1, 0.2, -0.3, -0.4]] {
        let qq: f64 = q.iter().map(|x| x * x).sum();
        let mut feyn = czeros(4);
        let mut land = czeros(4);
        for mu in 0..4 {
            for nu in 0..4 {
                let gg = cmul(&ge[mu], &ge[nu]);
                let df = if mu == nu { 1.0 } else { 0.0 };
                let dl = df - q[mu] * q[nu] / qq;
                for a in 0..4 {
                    for b in 0..4 {
                        feyn[a][b] = feyn[a][b] + gg[a][b].scale(df);
                        land[a][b] = land[a][b] + gg[a][b].scale(dl);
                    }
                }
            }
        }
        for a in 0..4 {
            for b in 0..4 {
                let i4 = if a == b { 1.0 } else { 0.0 };
                e_l = e_l.max((feyn[a][b] - Cx::new(4.0 * i4, 0.0)).abs()).max((land[a][b] - Cx::new(3.0 * i4, 0.0)).abs());
            }
        }
    }
    rep.check("MC01-rs", e_cl < 1e-15 && e_l < 1e-14,
        format!("Euclidean Clifford algebra (err {:.1e}); scalar vertex sum g_mu g_nu D_mu_nu numerator = 4 (Feynman) and 3 (Landau) times 1 (err {:.1e}): Landau kernel = (3/4) Feynman kernel", e_cl, e_l));

    let g = LogGrid::new(-40.0, 50, 8);
    let n = g.len();
    rep.note(format!("# grid: t = ln k^2 in [-40, 0], {} Gauss-Legendre nodes (the production grid of the condensation program)", n));

    // ------------------------------------------------ MC02 / MC03 backgrounds
    // read the condensation program's summary (Feynman gauge) for the regression check
    let summ = fs::read_to_string(format!("{}/data/condensate/summary.csv", base)).expect("summary.csv (run the condensate program first)");
    let rows: Vec<Vec<f64>> = summ.lines().skip(1).map(|l| l.split(',').map(|x| x.trim().parse::<f64>().unwrap()).collect()).collect();
    let sets = [("A", 0.9f64, 0.15f64), ("R", 0.45, 0.30), ("Z", 0.0, 0.30)];
    struct Bg { set: &'static str, gauge: &'static str, method: &'static str, lk: f64, gap: Vec<f64>, gap0: f64, m2z: f64, v: f64 }
    let mut bgs: Vec<Bg> = Vec::new();
    let mut reg_max: f64 = 0.0;
    let mut out_rows = Vec::new();
    let mut landau_ok = true;
    for (si, &(name, kap, lam)) in sets.iter().enumerate() {
        for (gname, gf) in [("Feynman", 1.0f64), ("Landau", 0.75f64)] {
            let lk = gf * lam;
            let c = cjt_solve(&g, kap, lk, lam, 0.5);
            let (dh, mh, vh, kh, okh) = const_gap(&g, kap, lk, lam, true);
            let (dk, mk, vk, kk, okk) = const_gap(&g, kap, lk, lam, false);
            rep.note(format!("BG set {} {:7}: CJT Sigma(0)={:.6e} M={:.4e} V={:.6e} conv={} | HS Delta={:.6e} M={:.4e} V={:.6e} K={:.5} | KS Delta={:.6e} M={:.4e} V={:.6e} K={:.5}",
                name, gname, c.sig0, c.m2z.sqrt(), c.v, c.converged, dh, mh.sqrt(), vh, kh, dk, mk.sqrt(), vk, kk));
            out_rows.push(vec![si as f64, gf, kap, lam, c.sig0, c.m2z.sqrt(), c.v, dh, mh.sqrt(), vh, kh, dk, mk.sqrt(), vk, kk]);
            if gname == "Feynman" {
                let r = &rows[si];
                let pairs = [(c.sig0, r[2]), (c.v, r[3]), (c.m2z.sqrt(), r[5]), (dh, r[7]), (vh, r[8]), (dk, r[12]), (vk, r[13])];
                for (a, b) in pairs {
                    if b != 0.0 { reg_max = reg_max.max((a - b).abs() / b.abs()); } else { reg_max = reg_max.max(a.abs()); }
                }
            } else {
                landau_ok &= c.converged && okh && okk;
            }
            let mut lab = "CJT";
            for (gap, gap0, m2z, v) in [(c.sig.clone(), c.sig0, c.m2z, c.v), (vec![dh; n], dh, mh, vh), (vec![dk; n], dk, mk, vk)] {
                bgs.push(Bg { set: name, gauge: gname, method: lab, lk, gap, gap0, m2z, v });
                lab = if lab == "CJT" { "HS" } else { "KS" };
            }
        }
    }
    csv(&format!("{}/backgrounds.csv", ddir), "set_index(0=A;1=R;2=Z),gauge_factor,kappa,lambda,CJT_Sigma0,CJT_Mzeta,CJT_V,HS_Delta,HS_Mzeta,HS_V,HS_K,KS_Delta,KS_Mzeta,KS_V,KS_K", &out_rows);
    rep.check("MC02-rs", reg_max < 1e-6, format!("Feynman gauge: this program's CJT, HS and KS solutions reproduce data/condensate/summary.csv (max relative deviation {:.1e})", reg_max));
    let find = |s: &str, ga: &str, me: &str| bgs.iter().find(|b| b.set == s && b.gauge == ga && b.method == me).unwrap();
    let rl_hs = find("R", "Landau", "HS").gap0;
    let rl_ks = find("R", "Landau", "KS").gap0;
    let al = [find("A", "Landau", "CJT").gap0, find("A", "Landau", "HS").gap0, find("A", "Landau", "KS").gap0];
    rep.check("MC03-rs", landau_ok,
        format!("Landau gauge (zeugon kernel x 3/4): set A gaps CJT {:.4e}, HS {:.4e}, KS {:.4e}; set R gaps CJT {:.4e}, HS {:.4e}, KS {:.4e}; set Z CJT {:.4e} (all solvers converged)",
            al[0], al[1], al[2], find("R", "Landau", "CJT").gap0, rl_hs, rl_ks, find("Z", "Landau", "CJT").gap0));

    // ------------------------------------------------ MC04 two-mass Nambu spectrum
    let gm = gammas_mink();
    let g5: CMat = cmul(&cmul(&gm[0], &gm[1]), &cmul(&gm[2], &gm[3])).iter().map(|r| r.iter().map(|&x| x * I).collect()).collect();
    let cc: CMat = cmul(&gm[2], &gm[0]).iter().map(|r| r.iter().map(|&x| x * I).collect()).collect();
    let sing = cmul(&cc, &g5);
    let mut e_nb: f64 = 0.0;
    for &(d, m1, m2) in &[(0.7f64, 0.4f64, 0.0f64), (0.7, 0.4, 0.15), (0.3, -0.2, 0.5), (0.0, 0.6, 0.2), (0.5, 0.0, 0.0)] {
        for &p in &[[0.3f64, -0.2, 0.5], [0.0, 0.0, 0.0]] {
            let ms = bdg_masses2(&sing, Cx::new(d, 0.0), m1, m2, p);
            let (a, b) = e2pm(d, m1, m2);
            for (i, &x) in ms.iter().enumerate() {
                let want = if i < 4 { a.sqrt() } else { b.sqrt() };
                e_nb = e_nb.max((x - want).abs());
            }
        }
    }
    rep.check("MC04-rs", e_nb < 1e-9, format!("16x16 Nambu Hamiltonian with S-channel pairing Delta and masses m_1, m_2: the 8 positive rest-frame masses are E_-, E_+ (4 each), E_pm^2 = Delta^2 + (m_1^2+m_2^2)/2 -/+ sqrt((m_1^2-m_2^2)^2/4 + Delta^2 (m_1-m_2)^2) (max error {:.1e})", e_nb));

    // ------------------------------------------------ MC05 curvature of L in (m_1, m_2) (coherence factors)
    let mut e_cv: f64 = 0.0;
    for &(k2, d) in &[(0.04f64, 0.2f64), (0.5, 0.3), (1e-3, 0.05)] {
        let h = 1e-5;
        let a = k2 + d * d;
        // finite-difference Hessian of L/4 at m = 0 against (1/4) dL/dm: [[1/A - D^2/A^2, D^2/A^2], [D^2/A^2, 1/A - D^2/A^2]] times 2
        let l = |m1: f64, m2: f64| ell(k2, d, m1, m2);
        let h11 = (l(h, 0.0) - 2.0 * l(0.0, 0.0) + l(-h, 0.0)) / (h * h);
        let h12 = (l(h, h) - l(h, -h) - l(-h, h) + l(-h, -h)) / (4.0 * h * h);
        let w11 = 4.0 * (1.0 / a - d * d / (a * a));
        let w12 = 4.0 * d * d / (a * a);
        e_cv = e_cv.max((h11 - w11).abs() / w11.abs()).max((h12 - w12).abs() / w12.abs());
        // and the pair-channel normalization (1/8) dL/dDelta at m = 0 equals Delta/(k^2 + Delta^2)
        let dd = (l(0.0, 0.0) - 0.0) * 0.0 + (ell(k2, d + h, 0.0, 0.0) - ell(k2, d - h, 0.0, 0.0)) / (2.0 * h) / 8.0;
        e_cv = e_cv.max((dd - d / a).abs() / (d / a));
    }
    rep.check("MC05-rs", e_cv < 1e-6, format!("one-loop curvature (coherence factors): d^2L/dm_1^2 = 4(1/A - Delta^2/A^2), d^2L/dm_1 dm_2 = 4 Delta^2/A^2 at m = 0, and (1/8) dL/dDelta = Delta/(k^2+Delta^2) (max rel. error {:.1e}; central differences, step 1e-5)", e_cv));

    // ------------------------------------------------ MC06 normal vacuum: critical couplings of the mass channel
    // symmetric form of the operator wk2_j Dav(p_i,k_j;0): S_ij = sqrt(wk2_i) Dav sqrt(wk2_j)
    let sym: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| g.wk2[i].sqrt() * dav(g.k2[i], g.k2[j], 0.0) * g.wk2[j].sqrt()).collect()).collect();
    let mu0 = *jacobi_eigenvalues(sym).last().unwrap();
    let lc_f = 1.0 / mu0;
    let lc_l = 1.0 / (0.75 * mu0);
    rep.check("MC06-rs", (lc_f - 0.25).abs() < 0.01 && (lc_l - 1.0 / 3.0).abs() < 0.013,
        format!("massless ladder on this grid: critical lam_k = 1/mu_max = {:.5} (continuum 1/4); Landau {:.5} (continuum 1/3).  Mass channel of mho_1 needs 2 lambda > lam_c, of mho_2 lambda/2 > lam_c", lc_f, lc_l));
    let mut nrows = Vec::new();
    for &(name, kap, lam) in &sets {
        for (gname, gf) in [("Feynman", 1.0f64), ("Landau", 0.75f64)] {
            // pair channel normal-vacuum parameter: largest eigenvalue of wk2_j k_j^2 (kappa + gf lam Dav)/k_j^2
            let sp: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| g.wk2[i].sqrt() * (kap + gf * lam * dav(g.k2[i], g.k2[j], 0.0)) * g.wk2[j].sqrt()).collect()).collect();
            let mup = *jacobi_eigenvalues(sp).last().unwrap();
            let mu1 = 2.0 * gf * lam * mu0;
            let mu2 = 0.5 * gf * lam * mu0;
            rep.note(format!("NORMAL set {} {:7}: pair mu = {:.4} ; mass mho_1 mu = {:.4} ; mass mho_2 mu = {:.4}  (mu > 1: the trivial vacuum is unstable in that channel)", name, gname, mup, mu1, mu2));
            nrows.push(vec![kap, lam, gf, mup, mu1, mu2]);
        }
    }
    csv(&format!("{}/normal_vacuum.csv", ddir), "kappa,lambda,gauge_factor,mu_pair,mu_mass1,mu_mass2", &nrows);

    // ------------------------------------------------ MC07 stability of the paired vacua against masses
    let mut srows = Vec::new();
    let mut res_max: f64 = 0.0;
    let mut stab: Vec<(String, f64)> = Vec::new();
    for b in &bgs {
        if b.gap0 <= 0.0 { continue; }
        let t = mass_operator(&g, b.lk, b.m2z, &b.gap);
        let (mu, res) = top_eig(&t);
        res_max = res_max.max(res);
        // the same operator without coherence factors (naive 1/A) for comparison
        let tn: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| 2.0 * b.lk * g.wk2[j] * g.k2[j] * dav(g.k2[i], g.k2[j], b.m2z) / (g.k2[j] + b.gap[j] * b.gap[j])).collect()).collect();
        let (mun, _) = top_eig(&tn);
        rep.note(format!("PAIRED set {} {:7} {}: gap(0) = {:.4e}, M_zeta = {:.4e}: mass-channel mu = {:.5} ({}), [naive 1/A for mho_1 alone: {:.5}]",
            b.set, b.gauge, b.method, b.gap0, b.m2z.sqrt(), mu, if mu < 1.0 { "stable" } else { "UNSTABLE" }, mun));
        srows.push(vec![["A", "R", "Z"].iter().position(|&x| x == b.set).unwrap() as f64, if b.gauge == "Feynman" { 1.0 } else { 0.75 },
            ["CJT", "HS", "KS"].iter().position(|&x| x == b.method).unwrap() as f64, b.gap0, b.m2z.sqrt(), mu, mun]);
        stab.push((format!("{}-{}-{}", b.set, b.gauge, b.method), mu));
    }
    csv(&format!("{}/paired_stability.csv", ddir), "set_index(0=A;1=R;2=Z),gauge_factor,method(0=CJT;1=HS;2=KS),gap0,Mzeta,mu_mass_coherent,mu_mass1_naive", &srows);
    let a_stable = stab.iter().filter(|(k, _)| k.starts_with("A-")).all(|(_, m)| *m < 1.0);
    let unstable: Vec<String> = stab.iter().filter(|(_, m)| *m >= 1.0).map(|(k, m)| format!("{} ({:.3})", k, m)).collect();
    rep.check("MC07-rs", res_max < 1e-8,
        format!("paired vacua against Dirac masses (exact coherence factors, coupled m_1, m_2): set A stable in every method and gauge: {}; unstable cases: [{}]; eigen-residual max {:.1e}",
            a_stable, unstable.join(", "), res_max));

    // ------------------------------------------------ MC08 pure mass phase (mho_1) vs paired phase
    let mut mrows = Vec::new();
    for &(name, _kap, lam) in &sets {
        for (gname, gf) in [("Feynman", 1.0f64), ("Landau", 0.75f64)] {
            let (m0, vm, conv) = mass_phase(&g, 2.0 * gf * lam);
            let vp = find(name, gname, "CJT").v;
            rep.note(format!("MASS PHASE set {} {:7}: mho_1 mass m(0) = {:.5e}, V_mass = {:.6e} (converged {}) vs paired CJT V = {:.6e}: {}",
                name, gname, m0, vm, conv, vp, if vm < vp { "MASS PHASE LOWER" } else if m0 > 0.0 { "paired phase lower" } else { "no mass phase" }));
            mrows.push(vec![lam, if gname == "Feynman" { 1.0 } else { 0.75 }, m0, vm, vp]);
        }
    }
    csv(&format!("{}/mass_phase.csv", ddir), "lambda,gauge_factor,mass1_m0,V_mass_phase,V_paired_CJT", &mrows);
    let a_pair_wins = mrows.iter().filter(|r| (r[0] - 0.15).abs() < 1e-12).all(|r| r[3] >= r[4]);
    rep.check("MC08-rs", a_pair_wins, "set A: the paired CJT vacuum has lower energy than the pure mho_1 mass phase in both gauges (see MASS PHASE lines for sets R, Z)".into());

    // ------------------------------------------------ MC09 viable window in (kappa, lambda)
    // requirements at one point: (a) kappa < 1 (the contact alone does not condense: the zeugon mediates);
    // (b) CJT, HS and KS superfluid in BOTH gauges; (c) every paired vacuum stable against masses (mu_m < 1);
    // (d) paired CJT energy below the pure mho_1 mass phase in both gauges.
    let mut wrows = Vec::new();
    let mut viable: Vec<String> = Vec::new();
    let mut wgaps: Vec<(f64, f64, f64, f64, f64, f64)> = Vec::new();
    for &kap in &[0.8f64, 0.9, 0.95] {
        for &lam in &[0.10f64, 0.15, 0.20, 0.25] {
            let mut ok_b = true;
            let mut mu_max: f64 = 0.0;
            let mut ok_d = true;
            let mut gmin = f64::INFINITY;
            for gf in [1.0f64, 0.75] {
                let lk = gf * lam;
                let c = cjt_solve(&g, kap, lk, lam, 0.5);
                let (dh, mh, _, _, _) = const_gap(&g, kap, lk, lam, true);
                let (dk, mk, _, _, _) = const_gap(&g, kap, lk, lam, false);
                gmin = gmin.min(c.sig0).min(dh).min(dk);
                rep.note(format!("WINDOW-GAPS kappa = {:.2} lambda = {:.2} {}: CJT Sigma(0) = {:.4e}, HS Delta = {:.4e}, KS Delta = {:.4e}",
                    kap, lam, if gf == 1.0 { "Feynman" } else { "Landau " }, c.sig0, dh, dk));
                wgaps.push((kap, lam, gf, c.sig0, dh, dk));
                if c.sig0 <= 1e-6 || dh <= 1e-6 || dk <= 1e-6 { ok_b = false; continue; }
                for (gap, m2z) in [(c.sig.clone(), c.m2z), (vec![dh; n], mh), (vec![dk; n], mk)] {
                    let (mu, _) = top_eig(&mass_operator(&g, lk, m2z, &gap));
                    mu_max = mu_max.max(mu);
                }
                let (_, vm, _) = mass_phase(&g, 2.0 * lk);
                if vm < c.v { ok_d = false; }
            }
            let ok = kap < 1.0 && ok_b && mu_max < 1.0 && ok_d;
            rep.note(format!("WINDOW kappa = {:.2} lambda = {:.2}: min gap over methods and gauges = {:.4e}; max mass-channel mu = {:.4}; paired below mass phase: {} -> {}",
                kap, lam, gmin, mu_max, ok_d, if ok { "VIABLE" } else { "excluded" }));
            if ok { viable.push(format!("({}, {})", kap, lam)); }
            wrows.push(vec![kap, lam, gmin, mu_max, if ok_d { 1.0 } else { 0.0 }, if ok { 1.0 } else { 0.0 }]);
        }
    }
    csv(&format!("{}/viable_window.csv", ddir), "kappa,lambda,min_gap,max_mu_mass,paired_below_mass_phase,viable", &wrows);
    rep.check("MC09-rs", viable.contains(&"(0.9, 0.15)".to_string()),
        format!("viable (kappa, lambda) on the scan kappa in {{0.8, 0.9, 0.95}}, lambda in {{0.10, 0.15, 0.20, 0.25}}: [{}]; set A = (0.9, 0.15) is viable", viable.join(", ")));
    // MC09b: why (0.8, 0.10) is excluded: the gaps of the six (method, gauge) cases at that point
    let ex: Vec<&(f64, f64, f64, f64, f64, f64)> = wgaps.iter().filter(|w| (w.0 - 0.8).abs() < 1e-12 && (w.1 - 0.10).abs() < 1e-12).collect();
    let fey = ex.iter().find(|w| w.2 == 1.0).unwrap();
    let lan = ex.iter().find(|w| w.2 == 0.75).unwrap();
    rep.check("MC09b-rs", fey.3 > 1e-6 && fey.4 > 1e-6 && fey.5 > 1e-6 && lan.3 <= 1e-6 && lan.4 <= 1e-6 && lan.5 <= 1e-6,
        format!("(kappa, lambda) = (0.8, 0.10) is excluded by the Landau gauge, in which none of the three methods has a gap; in the Feynman gauge all three condense, HS and KS only weakly: Feynman CJT {:.4e}, HS {:.4e}, KS {:.4e}; Landau CJT {:.4e}, HS {:.4e}, KS {:.4e}",
            fey.3, fey.4, fey.5, lan.3, lan.4, lan.5));

    rep.note(format!("# SUMMARY: {} PASS, {} FAIL; run time {:.1} s", rep.npass, rep.nfail, t0.elapsed().as_secs_f64()));
    fs::write(format!("{}/reports/masschannel_rust.txt", base), rep.lines.join("\n") + "\n").expect("write report");
}
