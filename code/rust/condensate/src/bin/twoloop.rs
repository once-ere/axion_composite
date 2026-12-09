//! twoloop -- PROJECT axion_composite: the full two-loop (2PI) functional of the condensation of the two dark-spinor
//! species, beyond the CJT potential of the condensation document.
//!
//! WHY THIS PROGRAM EXISTS
//!   The condensation document computes the pair amplitude Sigma(p) with the CJT potential in the rainbow (ladder)
//!   truncation.  Of the two-loop functional of one-zeugon exchange it keeps only the PAIRING part; the fermions keep
//!   the free wave-function factor A = 1, and the zeugon is a fixed massive propagator.  Two parts of the same
//!   functional are left out:
//!     (a) the NORMAL part of the one-zeugon exchange, which dresses each species with a wave-function factor A_a(p),
//!         in the paired vacuum AND in the normal vacuum;
//!     (b) the zeugon's OWN terms: the one-loop energy of the zeugon when it acquires the mass M.
//!   This program computes both, in the Feynman and in the Landau gauge, for the benchmark sets A (kappa 0.9,
//!   lambda 0.15), R (0.45, 0.30) and Z (0, 0.30), and redoes the energy order of the vacua (paired, normal, Dirac mass).
//!
//! UNITS AND CONVENTIONS (those of the condensation document)
//!   Euclidean momenta; sharp cutoff k^2 <= 1 (the unit of every scale); Int == Int_0^1 dk^2 k^2 (the angular average
//!   is done analytically); energies V = Vt/(16 pi^2).  lambda = alpha_eff/pi = g^2/(2 pi^2), kappa = G/(4 pi^2).
//!   Zeugon charges in the Nambu-Gorkov basis Psi = (mho_1, mho_2^c): q1 = 2, qbar2 = -q2 = 1.
//!
//! THE FUNCTIONAL
//!   W = k^2 A1 A2 + Sigma^2, s = Sigma/W, v1 = A2/W, v2 = A1/W (the propagator S = [[-i kslash v1, -gamma5 s],
//!   [gamma5 s, -i kslash v2]] of the inverse S^{-1} = [[i kslash A1, Sigma gamma5], [-Sigma gamma5, i kslash A2]]):
//!     Vt = Int f - 4 Int Int s(p) K(p,k) s(k) + (1/2) Sum_a lam_a Int Int v_a(p) t(p,k) v_a(k),
//!     f  = 4 ln(k^2 (k^2 v1 v2 + s^2)) + 8 - 4 k^2 (v1 + v2)          (zero for free fermions),
//!   K = kappa + lam_g Dbar with lam_g = lambda (Feynman) or 3 lambda/4 (Landau); lam_1 = 2 lambda, lam_2 = lambda/2
//!   (= lambda q_a^2/2);  Dbar(p,k) = <1/((p-k)^2 + M^2)> = 2/(w + u), w = p^2 + k^2 + M^2,
//!   u = sqrt((p^2-k^2)^2 + M^2 (2p^2 + 2k^2 + M^2));  t(p,k) = <(2 k_mu p_nu - delta_munu k.p) D_munu(p-k)>:
//!     Feynman  t_F = -p^2 k^2 Dbar^2   (<= 0),
//!     Landau   t_L = M^2/(w+u) { 4 p^2 k^2 dl/(mx [(u+dl)^2 - M^4]) + [2 mn + 4 p^2 k^2/(w+u)]/(u+dl) }   (> 0),
//!              mx = max(p^2,k^2), mn = min(p^2,k^2), dl = mx - mn;  t_L = 0 for a massless zeugon.
//!   Both forms have no cancellation (every term has one sign), so t/p^2 is accurate down to p^2 = 1e-30; the exact
//!   derivation is checked in code/wolfram/twoloop_kernels.wl (checks TLW1-TLW10).
//!
//! QUADRATURE
//!   Grid t = ln k^2 in [-40, 0], 50 panels of 8 Gauss-Legendre nodes (400 nodes, the grid of the condensation
//!   program).  Both kernels have a kink at k = p (massless zeugon) or a peak of width about M there, which the plain
//!   Nystrom rule does not resolve.  Every row is therefore integrated with product integration on the panel of p and
//!   its two neighbours (pieces cut at t_p and t_p +- h 2^-m, m = 0..14, the smooth factor carried by the Lagrange
//!   interpolant of the panel's nodes), and the kernel matrices are then symmetrized.  The plain rule of the document
//!   is kept only to reproduce its numbers (TL05); every comparison of the two-loop results with the CJT potential uses
//!   the CJT potential recomputed with the refined rule, so that it measures the new terms, not the quadrature.
//!   Stationarity gives the gap equations
//!     Sigma(p) = Int K(p,k) s(k),    A_a(p) = 1 - (lam_a/(4 p^2)) Int t(p,k) v_a(k),
//!   and the value Vt = Int [-4 ln(W/k^2) + 4 - 2 k^2 (A1 + A2)/W].  With lam_a = 0 (so A = 1) this is the CJT
//!   potential of the document.  The NORMAL vacuum (Sigma = 0, v_a = 1/(k^2 A_a)) has
//!   Vt_N = Int [-4 ln(A1 A2) + 4 - 2/A1 - 2/A2]: not zero, it is the exchange energy of the Dirac sea (first order in
//!   lambda), almost the same in both vacua; only the difference matters.
//!   Dirac-mass phase of mho_1 (zeugon massless, no pairing): W1 = k^2 A1^2 + B1^2, u1 = B1/W1, v1 = A1/W1,
//!   v2 = 1/(k^2 A2);  Vt = Sum_a Int [2 ln(k^2 (k^2 v_a^2 + u_a^2)) + 4 - 4 k^2 v_a] + Sum_a (lam_a/2) Int Int v_a t v_a
//!   - (lam_1/2) Int Int u1 (4 g_f Dbar) u1, so B1(p) = lam_1 g_f Int Dbar(p,k;0) u1(k) (g_f = 1 Feynman, 3/4 Landau:
//!   the document's mass-channel coupling 2 lambda g_f).
//!
//! THE ZEUGON'S OWN TERMS AND THE ENERGY OF THE PAIRED VACUUM
//!   Gamma_Z[D] = (1/2) Tr ln(D^{-1} D0) + (1/2) Tr(D0^{-1} D - 1).  The paired zeugon is the massive propagator D_M of
//!   the document (M from its Higgs relation, held fixed here); the normal vacuum's zeugon is massless (quenched: the
//!   vacuum polarization of the dark spinors is left out, assumption AS-QUENCH, whose size TL12 estimates).  Then
//!     DeltaV = V_paired - V_normal = E1 + V_N2 + Gamma_Z(M),
//!     E1     = V_paired(D_M) - V_normal(D_M)   (both vacua with the SAME zeugon, both with A_a),
//!     V_N2   = V_normal(D_M) - V_normal(D_0) - HF1   (the second and higher orders of the normal vacuum in D_M - D_0),
//!     HF1    = (1/2) Sum_a lam_a Int Int v0_a (t_M - t_0) v0_a   (the first order; because the dressed normal zeugon is
//!              stationary it cancels against the first order of Gamma_Z, so it does NOT enter DeltaV),
//!     Gamma_Z(M) = n [ln(1+M^2) - M^2 + M^4 ln(1+1/M^2)]/(64 pi^2),  n = 4 (Feynman: the propagator delta/(l^2+M^2) of
//!              the document) or 3 (Landau).
//!   With the sharp cutoff HF1 contains the spurious zeugon mass of the cutoff (Pi(0) = -10 g^2/(16 pi^2) in the normal
//!   vacuum, check TLW10); it is printed to show what an undressed reference would wrongly add.
//!
//! CHECKS (each prints "CHECK <id> PASS|FAIL")
//!   TL01-rs kernels Dbar, t_F, t_L against a direct numerical angular integral (composite Gauss-Legendre in theta on
//!           panels graded towards theta = 0) at 11 points, from the deep infrared to nearly equal momenta
//!   TL02-rs limits of t_L: -> 0 for M -> 0; (3/2) M^2 mn/(mx (mx - mn)) for small M; 3 M^2 mn/(2 (mx + M^2)^2) for small
//!           mn; and the p -> 0 limits of t/p^2 used for A_a(0)
//!   TL03-rs the functional equals its stationary value at every solution (paired, normal, Dirac-mass phase), and E1 from
//!           the difference form equals the difference of the two functionals
//!   TL04-rs the gradient of the coded functional equals central finite differences at a perturbed point, and it vanishes
//!           at the solution: the solved equations are the stationarity conditions of the functional
//!   TL05-rs regression: with lam_a = 0 the solver reproduces the CJT pair amplitude and energy of the document
//!           (data/masschannel/backgrounds.csv) and its Dirac-mass phase (data/masschannel/mass_phase.csv)
//!   TL06-rs Feynman gauge, massless zeugon, first order: A(p) = 1 + (lam_a/4)(1/2 + ln(1/p^2)) (exact quadrature of the
//!           kernel; the production grid to its quadrature accuracy)
//!   TL07-rs the two-loop paired and normal vacua for A, R, Z in both gauges (Newton, converged), and E1
//!   TL08-rs Gamma_Z(M): closed form against quadrature on the grid
//!   TL09-rs the zeugon mass of the sharp-cutoff loop, Delta Pi(0), against the Higgs value M^2 of the document; the Ward
//!           test (equal charges q1 = qbar2 must give zero; the sharp cutoff does not)
//!   TL10-rs E1 recomputed with the zeugon mass of the sharp-cutoff loop (regulator dependence)
//!   TL11-rs the normal vacuum at D_M against D_0: HF1 and V_N2
//!   TL12-rs size of the running left out by the quenched treatment: Pi_N(l^2)/l^2 = (5 lambda/6)[ln(1/l^2) + 5/3] at
//!           the gap scale (Int_0^1 x(1-x) ln(x(1-x)) dx = -5/18 against quadrature)
//!   TL13-rs the energy order of the vacua with the full two-loop functional: every solve converged on both grids and
//!           the lowest vacuum is resolved (energy margin > 10 times the change of the energies between the grids); the
//!           order is printed next to the CJT order, and a change of order is a RESULT, not a failure
//!   TL14-rs grid study: every computed quantity on the production grid against a coarser grid (40 panels, 320
//!           nodes); relative change below 1e-2 (criterion fixed before the run)
//! OUTPUT: reports/twoloop_rust.txt (the production grid, then the repeat on the coarser grid), data/twoloop/energies.csv,
//!         data/twoloop/profiles.csv
//! RUN: cargo run --release --manifest-path code/rust/Cargo.toml -p condensate --bin twoloop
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

// ---------------------------------------------------------------------------------------------- small helpers
/// ln(1 + z) - z without cancellation for small z (series for |z| < 1e-2)
fn l1pmz(z: f64) -> f64 {
    if z.abs() < 1e-2 {
        let mut term = z;
        let mut s = 0.0;
        for n in 2..18 {
            term *= -z;
            s += term / n as f64;
        }
        s
    } else {
        z.ln_1p() - z
    }
}
fn matvec(m: &Mat, x: &[f64]) -> Vec<f64> {
    m.iter().map(|r| r.iter().zip(x.iter()).map(|(a, b)| a * b).sum()).collect()
}
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}
/// |a - b| / max(|a|, |b|), zero when both vanish
/// |a - b| / max(|a|, |b|, 1e-14): the floor 1e-14 (in units of Vt) is for the phases that do not form, whose
/// functional and stationary value are both zero up to rounding
fn symrel(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs()).max(1e-14)
}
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

// ---------------------------------------------------------------------------------------------- kernels
/// Dbar = angular average of 1/((p-k)^2 + M^2) (the kernel of the condensation program)
fn dav(p2: f64, k2: f64, m2: f64) -> f64 {
    let a = p2 + k2 + m2;
    let r = ((p2 - k2) * (p2 - k2) + m2 * (2.0 * p2 + 2.0 * k2 + m2)).sqrt();
    2.0 / (a + r)
}
/// Feynman-gauge normal kernel t_F = <-2 k.p/((p-k)^2 + M^2)> = -p^2 k^2 Dbar^2
fn t_feyn(p2: f64, k2: f64, m2: f64) -> f64 {
    let d = dav(p2, k2, m2);
    -p2 * k2 * d * d
}
/// Landau-gauge normal kernel (form without cancellation; zero for a massless zeugon)
fn t_land(p2: f64, k2: f64, m2: f64) -> f64 {
    if m2 == 0.0 {
        return 0.0;
    }
    let (mx, mn) = if p2 >= k2 { (p2, k2) } else { (k2, p2) };
    let b = p2 + k2;
    let w = b + m2;
    let dl = mx - mn;
    let u = (dl * dl + m2 * (2.0 * b + m2)).sqrt();
    let q = (dl + (dl * dl + 2.0 * b * m2) / (u + m2)) * (u + dl + m2); // (u+dl)^2 - M^4
    let pk = p2 * k2;
    m2 / (w + u) * (4.0 * pk * dl / (mx * q) + (2.0 * mn + 4.0 * pk / (w + u)) / (u + dl))
}
#[derive(Clone, Copy, PartialEq)]
enum Gauge {
    Feynman,
    Landau,
}
impl Gauge {
    fn name(self) -> &'static str {
        match self {
            Gauge::Feynman => "Feynman",
            Gauge::Landau => "Landau",
        }
    }
    /// factor of every scalar (pairing, Dirac-mass) zeugon kernel: gamma_mu gamma_nu D_munu numerator = 4 or 3, over 4
    fn gf(self) -> f64 {
        match self {
            Gauge::Feynman => 1.0,
            Gauge::Landau => 0.75,
        }
    }
    /// number of zeugon components that acquire the mass M in the propagator of the document
    fn npol(self) -> f64 {
        match self {
            Gauge::Feynman => 4.0,
            Gauge::Landau => 3.0,
        }
    }
    fn t(self, p2: f64, k2: f64, m2: f64) -> f64 {
        match self {
            Gauge::Feynman => t_feyn(p2, k2, m2),
            Gauge::Landau => t_land(p2, k2, m2),
        }
    }
    /// lim_{p -> 0} t(p,k)/p^2 (used for A_a(0))
    fn tau0(self, k2: f64, m2: f64) -> f64 {
        match self {
            Gauge::Feynman => -k2 / ((k2 + m2) * (k2 + m2)),
            Gauge::Landau => 1.5 * m2 / ((k2 + m2) * (k2 + m2)),
        }
    }
}

/// kernel matrices of one (gauge, M^2); every entry carries the quadrature weight w_j k_j of its column
struct Kern {
    dk: Mat, // w_j k_j Dbar(p_i, k_j)
    tr: Mat, // w_j k_j t(p_i, k_j)
    tt: Mat, // w_j k_j t(p_i, k_j)/(4 p_i^2)
    gauge: Gauge,
    m2: f64,
}
/// `refine` = false: the plain Nystrom rule of the condensation document (used only to reproduce its numbers, TL05);
/// `refine` = true: product integration of the kink or peak at k = p in both kernels, then symmetrization
fn kernels(g: &LogGrid, gauge: Gauge, m2: f64, refine: bool) -> Kern {
    let n = g.len();
    let mut dk = vec![vec![0.0; n]; n];
    let mut tr = vec![vec![0.0; n]; n];
    let mut tt = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            let wk = g.wk2[j] * g.k2[j];
            dk[i][j] = wk * dav(g.k2[i], g.k2[j], m2);
            tr[i][j] = wk * gauge.t(g.k2[i], g.k2[j], m2);
        }
        if refine {
            // both kernels have a kink at k = p (massless zeugon) or a peak of width about M there
            refine_row(g, i, &|k2: f64| dav(g.k2[i], k2, m2), &mut dk[i]);
            refine_row(g, i, &|k2: f64| gauge.t(g.k2[i], k2, m2), &mut tr[i]);
        }
    }
    if refine {
        // the kernels are symmetric in (p, k): symmetrize K_ij = M_ij / (w_j k_j), so that the double integrals of the
        // functional are symmetric quadratic forms and the gap equations stay its exact stationarity conditions
        let wk: Vec<f64> = (0..n).map(|j| g.wk2[j] * g.k2[j]).collect();
        for mtx in [&mut dk, &mut tr] {
            for i in 0..n {
                for j in (i + 1)..n {
                    let ks = 0.5 * (mtx[i][j] / wk[j] + mtx[j][i] / wk[i]);
                    mtx[i][j] = ks * wk[j];
                    mtx[j][i] = ks * wk[i];
                }
            }
        }
    }
    for i in 0..n {
        for j in 0..n {
            tt[i][j] = tr[i][j] / (4.0 * g.k2[i]);
        }
    }
    Kern { dk, tr, tt, gauge, m2 }
}

/// Product integration of row i of a kernel f(k^2) = K(p_i, k) whose only non-smooth place is k = p_i (a kink for a
/// massless zeugon, a peak of width about M otherwise).  The integral Int dt k^4 K(p_i,k) v(k) (t = ln k^2) over the
/// panel of p_i and its two neighbours is recomputed: each such panel is cut at t_i and at t_i +- h 2^-m (m = 0..14)
/// where these fall inside it, every piece gets 8 Gauss-Legendre points, and the SMOOTH factor v(k) is carried by the
/// Lagrange interpolant through the panel's own 8 nodes.  The row entries of those panels are replaced by the
/// resulting weights; all other entries keep the plain Nystrom rule (smooth integrand there).
fn refine_row(g: &LogGrid, i: usize, f: &dyn Fn(f64) -> f64, row: &mut [f64]) {
    const NPER: usize = 8;
    let n = g.len();
    let npan = n / NPER;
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

// ---------------------------------------------------------------------------------------------- the three phases
#[derive(Clone, Copy, PartialEq)]
enum Phase {
    Paired,
    Mass,
    Normal,
}
/// local variables q = (q0, q1, q2) of one node, from the unknowns x = (x0, x1, x2), and dq_b/dx_c:
///   paired: x = (Sigma, A1, A2), q = (s, v1, v2);  mass: x = (B1, A1, A2), q = (u1, v1, v2);  normal: q = (0, v1, v2)
fn local(ph: Phase, k2: f64, x0: f64, x1: f64, x2: f64) -> ([f64; 3], [[f64; 3]; 3]) {
    match ph {
        Phase::Paired => {
            let w = k2 * x1 * x2 + x0 * x0;
            let w2 = w * w;
            (
                [x0 / w, x2 / w, x1 / w],
                [
                    [(w - 2.0 * x0 * x0) / w2, -x0 * k2 * x2 / w2, -x0 * k2 * x1 / w2],
                    [-2.0 * x0 * x2 / w2, -k2 * x2 * x2 / w2, x0 * x0 / w2],
                    [-2.0 * x0 * x1 / w2, x0 * x0 / w2, -k2 * x1 * x1 / w2],
                ],
            )
        }
        Phase::Mass => {
            let w = k2 * x1 * x1 + x0 * x0;
            let w2 = w * w;
            (
                [x0 / w, x1 / w, 1.0 / (k2 * x2)],
                [
                    [(w - 2.0 * x0 * x0) / w2, -2.0 * k2 * x0 * x1 / w2, 0.0],
                    [-2.0 * x0 * x1 / w2, (w - 2.0 * k2 * x1 * x1) / w2, 0.0],
                    [0.0, 0.0, -1.0 / (k2 * x2 * x2)],
                ],
            )
        }
        Phase::Normal => (
            [0.0, 1.0 / (k2 * x1), 1.0 / (k2 * x2)],
            [[0.0; 3], [0.0, -1.0 / (k2 * x1 * x1), 0.0], [0.0, 0.0, -1.0 / (k2 * x2 * x2)]],
        ),
    }
}
/// f of the Nambu functional at one node: f = 4 ln(1 + z) - 4 (x1 + x2), with a_a = k^2 v_a, x_a = a_a - 1,
/// y = k^2 s^2 and 1 + z = a1 a2 + y.  Near the free case (|z| < 1/2: the ultraviolet, the normal vacuum) the form
/// 4 [ln(1+z) - z] + 4 (x1 x2 + y) has no cancellation; far from it (the deep infrared of the paired vacuum, where
/// 1 + z ~ k^2/Sigma^2 is below the rounding of 1 + z) the logarithm of a1 a2 + y is taken directly.
fn f_nambu(k2: f64, s: f64, v1: f64, v2: f64) -> f64 {
    let a1 = k2 * v1;
    let a2 = k2 * v2;
    let y = k2 * s * s;
    let x1 = a1 - 1.0;
    let x2 = a2 - 1.0;
    let z = x1 + x2 + x1 * x2 + y;
    if z.abs() < 0.5 {
        4.0 * l1pmz(z) + 4.0 * (x1 * x2 + y)
    } else {
        4.0 * (a1 * a2 + y).ln() - 4.0 * (x1 + x2)
    }
}
/// f of one Dirac species, 2 ln(k^2 (k^2 v^2 + u^2)) + 4 - 4 k^2 v = 2 ln(1 + z) - 4 x with a = k^2 v, x = a - 1,
/// 1 + z = a^2 + k^2 u^2 (same two forms as f_nambu)
fn f_dirac(k2: f64, u: f64, v: f64) -> f64 {
    let a = k2 * v;
    let y = k2 * u * u;
    let x = a - 1.0;
    let z = 2.0 * x + x * x + y;
    if z.abs() < 0.5 {
        2.0 * l1pmz(z) + 2.0 * (x * x + y)
    } else {
        2.0 * (a * a + y).ln() - 4.0 * x
    }
}

/// one problem: phase, kernels, couplings.  Residual F(x) = x - G(x) with
///   F0 = x0 - K0 q0 (K0 = kappa w_j k_j + lg dk; lg = lam_g paired, lam_1 g_f mass phase; F0 = x0 for the normal phase)
///   F1 = A1 - 1 + lam_1 (tt q1),  F2 = A2 - 1 + lam_2 (tt q2)
struct Prob<'a> {
    g: &'a LogGrid,
    kr: &'a Kern,
    phase: Phase,
    kappa: f64,
    lg: f64,
    l1: f64,
    l2: f64,
    /// FIXED scale of the gap block (block 0) of the residual: the CJT pair amplitude Sigma(0) (paired), 0.1 (mass
    /// phase), 1 (normal; block 0 is identically zero there).  A scale that follows the current solution cannot fall
    /// when the amplitude itself goes to zero, so it would never report convergence to the unpaired solution.
    sc0: f64,
}
impl<'a> Prob<'a> {
    fn n(&self) -> usize {
        self.g.len()
    }
    fn qs(&self, x: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let n = self.n();
        let mut q = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        for j in 0..n {
            let (l, _) = local(self.phase, self.g.k2[j], x[j], x[n + j], x[2 * n + j]);
            q.0[j] = l[0];
            q.1[j] = l[1];
            q.2[j] = l[2];
        }
        q
    }
    /// K0 q0 at the grid nodes
    fn k0(&self, q0: &[f64]) -> Vec<f64> {
        let n = self.n();
        let c: f64 = self.kappa * (0..n).map(|j| self.g.wk2[j] * self.g.k2[j] * q0[j]).sum::<f64>();
        let d = matvec(&self.kr.dk, q0);
        (0..n).map(|i| c + self.lg * d[i]).collect()
    }
    /// K0 q0 at p = 0 (the document's Sigma(0) or m(0))
    fn k0_at0(&self, q0: &[f64]) -> f64 {
        (0..self.n())
            .map(|j| self.g.wk2[j] * self.g.k2[j] * (self.kappa + self.lg * dav(0.0, self.g.k2[j], self.kr.m2)) * q0[j])
            .sum()
    }
    /// A_a(0) from the p -> 0 limit of the gap equation
    fn a_at0(&self, la: f64, va: &[f64]) -> f64 {
        1.0 - la * (0..self.n())
            .map(|j| self.g.wk2[j] * self.g.k2[j] * self.kr.gauge.tau0(self.g.k2[j], self.kr.m2) * va[j])
            .sum::<f64>()
            / 4.0
    }
    fn resid(&self, x: &[f64]) -> Vec<f64> {
        let n = self.n();
        let (q0, q1, q2) = self.qs(x);
        let kq = if self.phase == Phase::Normal { vec![0.0; n] } else { self.k0(&q0) };
        let t1 = matvec(&self.kr.tt, &q1);
        let t2 = matvec(&self.kr.tt, &q2);
        let mut f = vec![0.0; 3 * n];
        for i in 0..n {
            f[i] = x[i] - kq[i];
            f[n + i] = x[n + i] - 1.0 + self.l1 * t1[i];
            f[2 * n + i] = x[2 * n + i] - 1.0 + self.l2 * t2[i];
        }
        f
    }
    /// residual size: block 0 relative to the fixed scale sc0, the A blocks absolute
    fn norm(&self, _x: &[f64], f: &[f64]) -> f64 {
        let n = self.n();
        let m0 = (0..n).map(|i| f[i].abs()).fold(0.0, f64::max);
        let r0 = m0 / self.sc0;
        r0.max((n..3 * n).map(|i| f[i].abs()).fold(0.0, f64::max))
    }
    fn jac(&self, x: &[f64]) -> Mat {
        let n = self.n();
        let dq: Vec<[[f64; 3]; 3]> =
            (0..n).map(|j| local(self.phase, self.g.k2[j], x[j], x[n + j], x[2 * n + j]).1).collect();
        let mut jm = vec![vec![0.0; 3 * n]; 3 * n];
        for i in 0..n {
            for j in 0..n {
                let wk = self.g.wk2[j] * self.g.k2[j];
                let k0ij = if self.phase == Phase::Normal { 0.0 } else { self.kappa * wk + self.lg * self.kr.dk[i][j] };
                let tij = self.kr.tt[i][j];
                for c in 0..3 {
                    jm[i][c * n + j] = -k0ij * dq[j][0][c];
                    jm[n + i][c * n + j] = self.l1 * tij * dq[j][1][c];
                    jm[2 * n + i][c * n + j] = self.l2 * tij * dq[j][2][c];
                }
            }
            for b in 0..3 {
                jm[b * n + i][b * n + i] += 1.0;
            }
        }
        jm
    }
    fn valid(&self, x: &[f64]) -> bool {
        let n = self.n();
        x.iter().all(|v| v.is_finite()) && (n..3 * n).all(|i| x[i] > 0.0)
    }
    /// the functional Vt in the variables q (variational: its error is second order in the error of q)
    fn functional(&self, q0: &[f64], q1: &[f64], q2: &[f64]) -> f64 {
        let n = self.n();
        let g = self.g;
        let wk: Vec<f64> = (0..n).map(|i| g.wk2[i] * g.k2[i]).collect();
        let mut v = 0.0;
        for i in 0..n {
            let k2 = g.k2[i];
            v += wk[i]
                * match self.phase {
                    Phase::Mass => f_dirac(k2, q0[i], q1[i]) + f_dirac(k2, 0.0, q2[i]),
                    _ => f_nambu(k2, q0[i], q1[i], q2[i]),
                };
        }
        let t1 = matvec(&self.kr.tr, q1);
        let t2 = matvec(&self.kr.tr, q2);
        v += 0.5 * (0..n).map(|i| wk[i] * (self.l1 * q1[i] * t1[i] + self.l2 * q2[i] * t2[i])).sum::<f64>();
        match self.phase {
            Phase::Paired => {
                let kq = self.k0(q0);
                v -= 4.0 * (0..n).map(|i| wk[i] * q0[i] * kq[i]).sum::<f64>();
            }
            Phase::Mass => {
                let kq = self.k0(q0);
                v -= 2.0 * (0..n).map(|i| wk[i] * q0[i] * kq[i]).sum::<f64>();
            }
            Phase::Normal => {}
        }
        v
    }
    /// gradient of the (paired or normal) Nambu functional with respect to (s, v1, v2), divided by nothing
    fn grad_nambu(&self, q0: &[f64], q1: &[f64], q2: &[f64]) -> [Vec<f64>; 3] {
        let n = self.n();
        let g = self.g;
        let kq = self.k0(q0);
        let t1 = matvec(&self.kr.tr, q1);
        let t2 = matvec(&self.kr.tr, q2);
        let mut gr = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
        for i in 0..n {
            let k2 = g.k2[i];
            let wk = g.wk2[i] * k2;
            let d = k2 * q1[i] * q2[i] + q0[i] * q0[i];
            gr[0][i] = wk * (8.0 * q0[i] / d - 8.0 * kq[i]);
            gr[1][i] = wk * (4.0 * k2 * q2[i] / d - 4.0 * k2 + self.l1 * t1[i]);
            gr[2][i] = wk * (4.0 * k2 * q1[i] / d - 4.0 * k2 + self.l2 * t2[i]);
        }
        gr
    }
    /// the value at a stationary point, from the solution x (uses the gap equations)
    fn stationary(&self, x: &[f64]) -> f64 {
        let n = self.n();
        let g = self.g;
        (0..n)
            .map(|i| {
                let k2 = g.k2[i];
                let (x0, a1, a2) = (x[i], x[n + i], x[2 * n + i]);
                let val = match self.phase {
                    Phase::Paired => {
                        let w = k2 * a1 * a2 + x0 * x0;
                        -4.0 * (w / k2).ln() + 4.0 - 2.0 * k2 * (a1 + a2) / w
                    }
                    Phase::Normal => -4.0 * (a1 * a2).ln() + 4.0 - 2.0 / a1 - 2.0 / a2,
                    Phase::Mass => {
                        let w1 = k2 * a1 * a1 + x0 * x0;
                        (-2.0 * (w1 / k2).ln() + 2.0 - 2.0 * k2 * a1 / w1) + (-4.0 * a2.ln() + 2.0 - 2.0 / a2)
                    }
                };
                g.wk2[i] * k2 * val
            })
            .sum()
    }
}

struct Sol {
    x: Vec<f64>,
    conv: bool,
    steps: usize,
    res: f64,
}
/// damped Newton iteration for F(x) = 0, after `npic` Picard steps x <- x - F(x)
fn newton(pr: &Prob, mut x: Vec<f64>, npic: usize) -> Sol {
    for _ in 0..npic {
        let f = pr.resid(&x);
        let xn: Vec<f64> = (0..x.len()).map(|i| x[i] - f[i]).collect();
        if !pr.valid(&xn) {
            break;
        }
        x = xn;
    }
    let mut f = pr.resid(&x);
    let mut r = pr.norm(&x, &f);
    for step in 0..60 {
        if r < 1e-13 {
            return Sol { x, conv: true, steps: step, res: r };
        }
        let rhs: Vec<f64> = f.iter().map(|v| -v).collect();
        let dx = match lu_solve(pr.jac(&x), rhs) {
            Some(d) => d,
            None => return Sol { x, conv: false, steps: step, res: r },
        };
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..50 {
            let xn: Vec<f64> = (0..x.len()).map(|i| x[i] + alpha * dx[i]).collect();
            if pr.valid(&xn) {
                let fnw = pr.resid(&xn);
                let rn = pr.norm(&xn, &fnw);
                if rn < r {
                    x = xn;
                    f = fnw;
                    r = rn;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            // no decrease possible: the residual is at the level of rounding
            return Sol { conv: r < 1e-12, x, steps: step, res: r };
        }
    }
    Sol { conv: r < 1e-13, x, steps: 60, res: r }
}

/// E1 = Vt_paired - Vt_normal in the difference form (both on the same kernels; no subtraction of large numbers)
fn e1_diff(pp: &Prob, xp: &[f64], pn: &Prob, xn: &[f64]) -> f64 {
    let n = pp.n();
    let g = pp.g;
    let (s, v1p, v2p) = pp.qs(xp);
    let (_, v1n, v2n) = pn.qs(xn);
    let wk: Vec<f64> = (0..n).map(|i| g.wk2[i] * g.k2[i]).collect();
    let mut e = 0.0;
    for i in 0..n {
        e += wk[i] * (f_nambu(g.k2[i], s[i], v1p[i], v2p[i]) - f_nambu(g.k2[i], 0.0, v1n[i], v2n[i]));
    }
    let kq = pp.k0(&s);
    e -= 4.0 * (0..n).map(|i| wk[i] * s[i] * kq[i]).sum::<f64>();
    let d1: Vec<f64> = (0..n).map(|i| v1p[i] - v1n[i]).collect();
    let d2: Vec<f64> = (0..n).map(|i| v2p[i] - v2n[i]).collect();
    let s1: Vec<f64> = (0..n).map(|i| v1p[i] + v1n[i]).collect();
    let s2: Vec<f64> = (0..n).map(|i| v2p[i] + v2n[i]).collect();
    let t1 = matvec(&pp.kr.tr, &s1);
    let t2 = matvec(&pp.kr.tr, &s2);
    e += 0.5 * (0..n).map(|i| wk[i] * (pp.l1 * d1[i] * t1[i] + pp.l2 * d2[i] * t2[i])).sum::<f64>();
    e
}
/// zeugon mass^2 of the sharp-cutoff loop at zero momentum, paired minus normal (charges qa, qb)
fn meissner(g: &LogGrid, lam: f64, qa: f64, qb: f64, s: &[f64], v1: &[f64], v2: &[f64], a1n: &[f64], a2n: &[f64]) -> f64 {
    let n = g.len();
    let mut ss = 0.0;
    let mut n1 = 0.0;
    let mut n2 = 0.0;
    for i in 0..n {
        let k2 = g.k2[i];
        let wk = g.wk2[i] * k2;
        ss += wk * s[i] * s[i];
        n1 += wk * (k2 * v1[i] * v1[i] - 1.0 / (k2 * a1n[i] * a1n[i]));
        n2 += wk * (k2 * v2[i] * v2[i] - 1.0 / (k2 * a2n[i] * a2n[i]));
    }
    lam / 8.0 * (-8.0 * qa * qb * ss - 2.0 * qa * qa * n1 - 2.0 * qb * qb * n2)
}
/// the zeugon's own energy Gamma_Z(M) in V units (closed form, sharp cutoff l^2 <= 1)
fn gamma_z(m2: f64, npol: f64) -> f64 {
    if m2 == 0.0 {
        return 0.0;
    }
    npol * (l1pmz(m2) + m2 * m2 * (1.0 / m2).ln_1p()) / (64.0 * PI2)
}

/// one complete computation on the grid LogGrid::new(-40, npan, 8); returns the report, the energy rows and convergence
fn run(npan: usize, primary: bool) -> (Report, Vec<Vec<f64>>, bool) {
    let t0 = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/twoloop", base);
    fs::create_dir_all(&ddir).expect("mkdir");
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note("# twoloop (pure Rust): the full two-loop functional of the condensation, beyond the CJT potential".into());
    rep.note("# units: Euclidean cutoff Lambda = 1; lambda = alpha_eff/pi; kappa = G/(4 pi^2); V = Vt/(16 pi^2)".into());

    // ------------------------------------------------ TL01 kernels against a direct angular integral
    let (gx, gw) = gauss_legendre(16);
    // composite Gauss-Legendre in theta on [pi/2, pi], [pi/4, pi/2], ..., [pi 2^-45, pi 2^-44], [0, pi 2^-45]
    let angular = |f: &dyn Fn(f64) -> f64| -> f64 {
        let mut s = 0.0;
        let mut hi = PI;
        for j in 0..46 {
            let lo = if j == 45 { 0.0 } else { 0.5 * hi };
            let (c, h) = (0.5 * (hi + lo), 0.5 * (hi - lo));
            for q in 0..gx.len() {
                let th = c + h * gx[q];
                s += h * gw[q] * (2.0 / PI) * th.sin().powi(2) * f(th);
            }
            hi = lo;
        }
        s
    };
    // T_F, T_L, 1/(l^2+M^2) at angle theta, with l^2, k.l, p.l in forms without cancellation near theta = 0
    let direct = |p2: f64, k2: f64, m2: f64| -> (f64, f64, f64) {
        let (p, k) = (p2.sqrt(), k2.sqrt());
        let df = angular(&|th: f64| {
            let sh = (0.5 * th).sin();
            let l2 = (p - k) * (p - k) + 4.0 * p * k * sh * sh;
            1.0 / (l2 + m2)
        });
        let tf = angular(&|th: f64| {
            let sh = (0.5 * th).sin();
            let l2 = (p - k) * (p - k) + 4.0 * p * k * sh * sh;
            -2.0 * p * k * th.cos() / (l2 + m2)
        });
        let tl = angular(&|th: f64| {
            let sh = (0.5 * th).sin();
            let l2 = (p - k) * (p - k) + 4.0 * p * k * sh * sh;
            let kl = k * ((p - k) - 2.0 * p * sh * sh);
            let pl = p * ((p - k) + 2.0 * k * sh * sh);
            (-p * k * th.cos() - 2.0 * kl * pl / l2) / (l2 + m2)
        });
        (df, tf, tl)
    };
    let pts = [
        (0.3, 0.7, 0.069),
        (0.01, 0.5, 0.004843),
        (0.5, 0.5, 0.01),
        (0.9, 1e-3, 0.02),
        (0.05, 0.075, 0.2),
        (0.3, 0.3001, 1e-5),
        (1e-6, 0.4, 9.257e-6),
        (2e-3, 2.1e-3, 3.7e-6),
        (1e-8, 1.2e-8, 5e-3),
        (0.2, 1e-8, 5e-3),
        (0.3, 0.7, 0.0),
    ];
    let mut e01: f64 = 0.0;
    let mut sign_ok = true;
    for &(p2, k2, m2) in &pts {
        let (df, tf, tl) = direct(p2, k2, m2);
        e01 = e01.max(rel(dav(p2, k2, m2), df)).max(rel(t_feyn(p2, k2, m2), tf));
        if m2 > 0.0 {
            e01 = e01.max(rel(t_land(p2, k2, m2), tl));
            sign_ok &= t_land(p2, k2, m2) > 0.0;
        } else {
            e01 = e01.max(tl.abs());
        }
        sign_ok &= t_feyn(p2, k2, m2) < 0.0;
    }
    rep.check("TL01-rs", e01 < 1e-9 && sign_ok,
        format!("the kernels Dbar, t_F = -p^2 k^2 Dbar^2 and t_L (form without cancellation) equal a direct numerical angular integral at {} points from p^2 = 1e-8 to near-equal momenta (p^2 = 0.3, k^2 = 0.3001, M^2 = 1e-5): max relative deviation {:.1e}; t_F < 0 and t_L > 0 at every point (the massless Landau kernel vanishes)", pts.len(), e01));

    // ------------------------------------------------ TL02 limits of t_L and of t/p^2
    let lim_m = rel(t_land(0.3, 0.7, 1e-10) / 1e-10, 1.5 * 0.3 / (0.7 * 0.4));
    let lim_p = rel(t_land(1e-30, 0.4, 5e-3) / 1e-30, 3.0 * 5e-3 / (2.0 * 0.405 * 0.405));
    let lim_0 = t_land(0.3, 0.7, 1e-30).abs();
    let tau_f = rel(t_feyn(1e-30, 0.4, 5e-3) / 1e-30, Gauge::Feynman.tau0(0.4, 5e-3));
    let tau_l = rel(t_land(1e-30, 0.4, 5e-3) / 1e-30, Gauge::Landau.tau0(0.4, 5e-3));
    rep.check("TL02-rs", lim_m < 1e-8 && lim_p < 1e-12 && lim_0 < 1e-29 && tau_f < 1e-12 && tau_l < 1e-12,
        format!("t_L(0.3, 0.7; M^2 = 1e-10)/M^2 = (3/2) mn/(mx (mx - mn)) (rel {:.1e}); t_L(p^2 = 1e-30, 0.4; 5e-3)/p^2 = 3 M^2/(2 (k^2 + M^2)^2) (rel {:.1e}); t_L(M^2 = 1e-30) = {:.1e}; the p -> 0 limits of t/p^2 (Feynman -k^2/(k^2+M^2)^2, Landau 3M^2/(2(k^2+M^2)^2)) hold to {:.1e}, {:.1e}",
            lim_m, lim_p, lim_0, tau_f, tau_l));

    // ------------------------------------------------ grid and the document's CJT values
    let g = LogGrid::new(-40.0, npan, 8);
    let n = g.len();
    rep.note(format!("# grid: t = ln k^2 in [-40, 0], {} panels of 8 Gauss-Legendre nodes, {} nodes{}", npan, n, if primary { " (the production grid of the condensation program)" } else { " (the coarser grid of the grid study TL14)" }));
    let read = |name: &str| -> Vec<Vec<f64>> {
        let s = fs::read_to_string(format!("{}/data/masschannel/{}", base, name)).expect("run the masschannel program first");
        s.lines().skip(1).map(|l| l.split(',').map(|x| x.trim().parse::<f64>().unwrap()).collect()).collect()
    };
    let bgs = read("backgrounds.csv");
    let mph = read("mass_phase.csv");
    let sets = [("A", 0.9f64, 0.15f64), ("R", 0.45, 0.30), ("Z", 0.0, 0.30)];
    let gauges = [Gauge::Feynman, Gauge::Landau];

    // ------------------------------------------------ TL06 first-order wave-function factor (Feynman, M = 0)
    {
        let kr0 = kernels(&g, Gauge::Feynman, 0.0, true);
        let mut egrid: f64 = 0.0;
        for i in 0..n {
            let p2 = g.k2[i];
            // nodes within e^-15 of the infrared end of the grid miss the part k^2 < e^-40 of the integral (of
            // relative size (e^-40/p^2)^2/2), which the formula includes: they are left out of the comparison
            if p2 > 0.9 || p2 < 1e-11 {
                continue;
            }
            let first: f64 = -4.0 * (0..n).map(|j| kr0.tt[i][j] / g.k2[j]).sum::<f64>();
            egrid = egrid.max(rel(first, 0.5 + (1.0 / p2).ln()));
        }
        // exact quadrature of the kernel function, split at k^2 = p^2 (Gauss-Legendre in ln k^2, 64 points per side; the
        // part below p^2 e^-40 is e^-80/2 of the integral)
        let (qx, qw) = gauss_legendre(64);
        let mut eexact: f64 = 0.0;
        for &p2 in &[1e-12f64, 1e-4, 0.05, 0.6] {
            let lp = p2.ln();
            let mut s = 0.0;
            for (a, b) in [(lp - 40.0, lp), (lp, 0.0)] {
                for q in 0..64 {
                    let t = 0.5 * (a + b) + 0.5 * (b - a) * qx[q];
                    let k2 = t.exp();
                    s += 0.5 * (b - a) * qw[q] * k2 * (-t_feyn(p2, k2, 0.0)) / p2;
                }
            }
            eexact = eexact.max(rel(s, 0.5 + (1.0 / p2).ln()));
        }
        rep.check("TL06-rs", eexact < 1e-10 && egrid < 1e-6,
            format!("Feynman gauge, massless zeugon, first order in lambda_a: (A(p) - 1)/(lambda_a/4) = 1/2 + ln(1/p^2): exact quadrature of the kernel t_F(p,k;0) = -min/max to {:.1e}; on the grid, with the product integration of the kink of the massless kernel at k = p (rows refined on the panel of p and its neighbours), to {:.1e} (nodes 1e-11 < p^2 < 0.9)", eexact, egrid));
    }

    // ------------------------------------------------ the cases
    struct Case {
        set: &'static str,
        gauge: Gauge,
        kappa: f64,
        lam: f64,
        m2: f64,
        sig0_cjt: f64,
        sig0_ref: f64,
        v_ref: f64,
        v_cjt: f64,
        sig0: f64,
        a10: f64,
        a20: f64,
        a1n0: f64,
        a2n0: f64,
        e1: f64,
        vn2: f64,
        hf1: f64,
        gz: f64,
        m2loop: f64,
        e1loop: f64,
        ward: f64,
        paired: bool,
    }
    let mut cases: Vec<Case> = Vec::new();
    let mut reg_max: f64 = 0.0;
    let mut tl03_max: f64 = 0.0;
    let mut tl03_where = String::from("none");
    let mut tl03_diff: f64 = 0.0;
    let mut tl04_fd: f64 = 0.0;
    let mut tl04_stat: f64 = 0.0;
    let mut all_conv = true;
    let mut conv_text = String::new();
    let mut gz_quad: f64 = 0.0;
    let mut profile_cols: Vec<Vec<f64>> = vec![g.k2.clone()];
    let mut profile_names: Vec<String> = vec!["k2".into()];
    for (si, &(sname, kap, lam)) in sets.iter().enumerate() {
        for &gauge in &gauges {
            let tc = std::time::Instant::now();
            let gf = gauge.gf();
            let row = bgs.iter().find(|r| r[0] as usize == si && (r[1] - gf).abs() < 1e-12).expect("background row");
            let (sig0_cjt, mz, v_cjt) = (row[4], row[5], row[6]);
            let m2 = mz * mz;
            let (l1, l2) = (2.0 * lam, 0.5 * lam);
            let mut cs = Case { set: sname, gauge, kappa: kap, lam, m2, sig0_cjt, v_cjt, sig0_ref: 0.0, v_ref: 0.0, sig0: 0.0, a10: 1.0, a20: 1.0,
                a1n0: 1.0, a2n0: 1.0, e1: 0.0, vn2: 0.0, hf1: 0.0, gz: 0.0, m2loop: 0.0, e1loop: 0.0, ward: 0.0, paired: false };
            if sig0_cjt == 0.0 {
                rep.note(format!("CASE set {} {:7}: no pair in the CJT potential (M = 0, so t_L = 0 and A = 1: no pair either)", sname, gauge.name()));
                cases.push(cs);
                continue;
            }
            let krdoc = kernels(&g, gauge, m2, false);
            let kr = kernels(&g, gauge, m2, true);
            // TL05: lam_a = 0 with the plain rule reproduces the document (Sigma = constant, Picard warm-up, then Newton)
            let p0 = Prob { g: &g, kr: &krdoc, phase: Phase::Paired, kappa: kap, lg: gf * lam, l1: 0.0, l2: 0.0, sc0: sig0_cjt };
            let mut x = vec![sig0_cjt; n];
            x.extend(vec![1.0; 2 * n]);
            let s0 = newton(&p0, x, 400);
            let (q0c, _, _) = p0.qs(&s0.x);
            let sig0c = p0.k0_at0(&q0c);
            let vc = p0.stationary(&s0.x) / (16.0 * PI2);
            reg_max = reg_max.max(rel(sig0c, sig0_cjt)).max(rel(vc, v_cjt));
            // the CJT potential (lam_a = 0) with the refined rule: the reference of every comparison below
            let p0r = Prob { g: &g, kr: &kr, phase: Phase::Paired, kappa: kap, lg: gf * lam, l1: 0.0, l2: 0.0, sc0: sig0_cjt };
            let s0r = newton(&p0r, s0.x.clone(), 0);
            all_conv &= s0r.conv;
            let (q0r, _, _) = p0r.qs(&s0r.x);
            cs.sig0_ref = p0r.k0_at0(&q0r);
            cs.v_ref = if cs.sig0_ref > 1e-10 { p0r.stationary(&s0r.x) / (16.0 * PI2) } else { 0.0 };
            // the two-loop paired vacuum, from the CJT solution
            let pp = Prob { g: &g, kr: &kr, phase: Phase::Paired, kappa: kap, lg: gf * lam, l1, l2, sc0: sig0_cjt };
            let sp = newton(&pp, s0r.x.clone(), 0);
            // the normal vacuum with the same zeugon
            let pn = Prob { g: &g, kr: &kr, phase: Phase::Normal, kappa: 0.0, lg: 0.0, l1, l2, sc0: 1.0 };
            let mut xn0 = vec![0.0; n];
            xn0.extend(vec![1.0; 2 * n]);
            let snn = newton(&pn, xn0.clone(), 30);
            all_conv &= s0.conv && sp.conv && snn.conv;
            conv_text.push_str(&format!(" {}{}: {}/{}/{} steps, res {:.0e};", sname, &gauge.name()[..1], s0.steps, sp.steps, snn.steps, sp.res.max(snn.res)));
            let (sq, v1q, v2q) = pp.qs(&sp.x);
            let (_, v1n, v2n) = pn.qs(&snn.x);
            cs.sig0 = pp.k0_at0(&sq);
            cs.a10 = pp.a_at0(l1, &v1q);
            cs.a20 = pp.a_at0(l2, &v2q);
            cs.a1n0 = pn.a_at0(l1, &v1n);
            cs.a2n0 = pn.a_at0(l2, &v2n);
            cs.paired = cs.sig0 > 1e-10;
            // energies (TL03): functional = stationary value; difference form = difference of functionals
            let fp = pp.functional(&sq, &v1q, &v2q);
            let fnn = pn.functional(&vec![0.0; n], &v1n, &v2n);
            let stp = pp.stationary(&sp.x);
            let stn = pn.stationary(&snn.x);
            let e1 = e1_diff(&pp, &sp.x, &pn, &snn.x);
            let r03 = symrel(fp, stp).max(symrel(fnn, stn));
            if r03 > tl03_max {
                tl03_max = r03;
                tl03_where = format!("set {} {}", sname, gauge.name());
            }
            tl03_diff = tl03_diff.max((e1 - (fp - fnn)).abs() / fp.abs().max(fnn.abs()));
            cs.e1 = e1 / (16.0 * PI2);
            // TL04: gradient against finite differences (perturbed point) and at the solution
            {
                // perturbed point: every variable changed by a few per cent
                let pert = |v: &[f64], c: f64| -> Vec<f64> { (0..n).map(|i| v[i] * (1.0 + c * (1.7 * i as f64).sin())).collect() };
                // the s block is built on the CJT s, which has a finite size even where the two-loop pairing vanishes
                let a = [pert(&q0c, 0.05), pert(&v1q, 0.03), pert(&v2q, 0.04)];
                let gr = pp.grad_nambu(&a[0], &a[1], &a[2]);
                // directional derivatives along a smooth relative change of one block (s, v1 or v2) or of all three;
                // (finite differences of single deep-infrared components would be below the rounding of the functional)
                for d in 0..4 {
                    let dir: Vec<Vec<f64>> = (0..3)
                        .map(|b| (0..n).map(|i| if d == 3 || d == b { a[b][i] * (0.37 * i as f64 + b as f64).cos() } else { 0.0 }).collect())
                        .collect();
                    // fourth-order central difference (error h^4 f^(5)/30): with h = 1e-3 the truncation is about 1e-12 and
                    // the rounding about 1e-16 |F|/h, so the comparison does not depend on the grid
                    let h = 1e-3;
                    let shift = |sg: f64| -> Vec<Vec<f64>> { (0..3).map(|b| (0..n).map(|i| a[b][i] + sg * h * dir[b][i]).collect()).collect() };
                    let fv = |sg: f64| -> f64 { let q = shift(sg); pp.functional(&q[0], &q[1], &q[2]) };
                    let fd = (8.0 * (fv(1.0) - fv(-1.0)) - (fv(2.0) - fv(-2.0))) / (12.0 * h);
                    let an: f64 = (0..3).map(|b| (0..n).map(|i| gr[b][i] * dir[b][i]).sum::<f64>()).sum();
                    // relative to the sum of the absolute values of its terms (the derivative itself may cancel)
                    let size: f64 = (0..3).map(|b| (0..n).map(|i| (gr[b][i] * dir[b][i]).abs()).sum::<f64>()).sum();
                    tl04_fd = tl04_fd.max((fd - an).abs() / size);
                }
                // at the solution: each gradient component relative to the size of its terms
                let gs = pp.grad_nambu(&sq, &v1q, &v2q);
                for i in 0..n {
                    let k2 = g.k2[i];
                    let wk = g.wk2[i] * k2;
                    let sc0 = wk * 8.0 * sp.x[i].abs().max(s0.x[i].abs());
                    let sc = wk * 4.0 * k2;
                    tl04_stat = tl04_stat.max(gs[0][i].abs() / sc0).max(gs[1][i].abs() / sc).max(gs[2][i].abs() / sc);
                }
            }
            // TL08 Gamma_Z quadrature
            let gq: f64 = (0..n).map(|i| g.wk2[i] * g.k2[i] * ((m2 / g.k2[i]).ln_1p() - m2 / (g.k2[i] + m2))).sum::<f64>()
                * gauge.npol() / 2.0 / (16.0 * PI2);
            gz_quad = gz_quad.max(rel(gq, gamma_z(m2, gauge.npol())));
            cs.gz = gamma_z(m2, gauge.npol());
            // TL09 Meissner mass of the sharp loop, and the Ward test on the CJT solution (A = 1)
            let a1n: Vec<f64> = snn.x[n..2 * n].to_vec();
            let a2n: Vec<f64> = snn.x[2 * n..].to_vec();
            cs.m2loop = meissner(&g, lam, 2.0, 1.0, &sq, &v1q, &v2q, &a1n, &a2n);
            let (q0w, q1w, q2w) = p0.qs(&s0.x);
            let ones = vec![1.0; n];
            cs.ward = meissner(&g, lam, 2f64.sqrt(), 2f64.sqrt(), &q0w, &q1w, &q2w, &ones, &ones);
            // TL10: E1 with the zeugon mass of the sharp loop
            if cs.m2loop > 0.0 {
                let krl = kernels(&g, gauge, cs.m2loop, true);
                let ppl = Prob { g: &g, kr: &krl, phase: Phase::Paired, kappa: kap, lg: gf * lam, l1, l2, sc0: sig0_cjt };
                let pnl = Prob { g: &g, kr: &krl, phase: Phase::Normal, kappa: 0.0, lg: 0.0, l1, l2, sc0: 1.0 };
                let spl = newton(&ppl, sp.x.clone(), 200);
                let snl = newton(&pnl, snn.x.clone(), 0);
                all_conv &= spl.conv && snl.conv;
                let (sl, _, _) = ppl.qs(&spl.x);
                cs.e1loop = if ppl.k0_at0(&sl) > 1e-10 { e1_diff(&ppl, &spl.x, &pnl, &snl.x) / (16.0 * PI2) } else { 0.0 };
            }
            // TL11: the normal vacuum at D_0, HF1 and V_N2
            let kr0 = kernels(&g, gauge, 0.0, true);
            let pn0 = Prob { g: &g, kr: &kr0, phase: Phase::Normal, kappa: 0.0, lg: 0.0, l1, l2, sc0: 1.0 };
            let sn0 = newton(&pn0, xn0.clone(), 30);
            all_conv &= sn0.conv;
            let (_, v10, v20) = pn0.qs(&sn0.x);
            let fn0 = pn0.functional(&vec![0.0; n], &v10, &v20);
            let mut hf1 = 0.0;
            for i in 0..n {
                let wk = g.wk2[i] * g.k2[i];
                let mut r1 = 0.0;
                let mut r2 = 0.0;
                for j in 0..n {
                    let dt = kr.tr[i][j] - kr0.tr[i][j];
                    r1 += dt * v10[j];
                    r2 += dt * v20[j];
                }
                hf1 += wk * (l1 * v10[i] * r1 + l2 * v20[i] * r2);
            }
            hf1 *= 0.5;
            cs.hf1 = hf1 / (16.0 * PI2);
            cs.vn2 = (fnn - fn0 - hf1) / (16.0 * PI2);
            rep.note(format!("CASE set {} {:7} (M^2 = {:.6e}): CJT (document rule) Sigma(0) = {:.7e}, V = {:.6e}; CJT (refined rule) Sigma(0) = {:.7e}, V = {:.6e} | two-loop Sigma(0) = {:.7e}, A1(0) = {:.6}, A2(0) = {:.6} (normal vacuum: {:.6}, {:.6}) | E1 = {:.6e}, V_N2 = {:.3e}, Gamma_Z = {:.4e}, HF1 = {:.4e} | {:.1} s",
                sname, gauge.name(), m2, sig0_cjt, v_cjt, cs.sig0_ref, cs.v_ref, cs.sig0, cs.a10, cs.a20, cs.a1n0, cs.a2n0, cs.e1, cs.vn2, cs.gz, cs.hf1, tc.elapsed().as_secs_f64()));
            if sname == "A" {
                let tag = &gauge.name()[..1];
                profile_cols.push(s0.x[..n].to_vec());
                profile_names.push(format!("Sigma_CJT_{}", tag));
                profile_cols.push(sp.x[..n].to_vec());
                profile_names.push(format!("Sigma_2L_{}", tag));
                profile_cols.push(sp.x[n..2 * n].to_vec());
                profile_names.push(format!("A1_paired_{}", tag));
                profile_cols.push(sp.x[2 * n..].to_vec());
                profile_names.push(format!("A2_paired_{}", tag));
                profile_cols.push(a1n.clone());
                profile_names.push(format!("A1_normal_{}", tag));
                profile_cols.push(a2n.clone());
                profile_names.push(format!("A2_normal_{}", tag));
            }
            cases.push(cs);
        }
    }

    // ------------------------------------------------ the Dirac-mass phase (zeugon massless), by lambda and gauge
    struct MassCase {
        lam: f64,
        gauge: Gauge,
        m0_cjt: f64,
        v_cjt: f64,
        m0_ref: f64,
        v_ref: f64,
        b0: f64,
        a10: f64,
        v_2l: f64,
    }
    let mut mcs: Vec<MassCase> = Vec::new();
    let mut mreg: f64 = 0.0;
    let mut mconv = true;
    for &lam in &[0.15f64, 0.30] {
        for &gauge in &gauges {
            let gf = gauge.gf();
            let row = mph.iter().find(|r| (r[0] - lam).abs() < 1e-12 && (r[1] - gf).abs() < 1e-12).expect("mass_phase row");
            let (m0_doc, v_doc) = (row[2], row[3]);
            let (l1, l2) = (2.0 * lam, 0.5 * lam);
            let kr0 = kernels(&g, gauge, 0.0, true);
            let kr0doc = kernels(&g, gauge, 0.0, false);
            let mut mc = MassCase { lam, gauge, m0_cjt: 0.0, v_cjt: 0.0, m0_ref: 0.0, v_ref: 0.0, b0: 0.0, a10: 1.0, v_2l: 0.0 };
            // normal vacuum at D_0 (the reference of the mass phase)
            let pn0 = Prob { g: &g, kr: &kr0, phase: Phase::Normal, kappa: 0.0, lg: 0.0, l1, l2, sc0: 1.0 };
            let mut xn0 = vec![0.0; n];
            xn0.extend(vec![1.0; 2 * n]);
            let sn0 = newton(&pn0, xn0, 30);
            let (_, v10, v20) = pn0.qs(&sn0.x);
            let fn0 = pn0.functional(&vec![0.0; n], &v10, &v20);
            // pass 0: lam_a = 0, plain rule (the document, TL05); pass 1: lam_a = 0, refined rule (the reference);
            // pass 2: the two-loop functional, refined rule
            for (k, (la1, la2)) in [(0.0, 0.0), (0.0, 0.0), (l1, l2)].iter().enumerate() {
                let krk = if k == 0 { &kr0doc } else { &kr0 };
                let pm = Prob { g: &g, kr: krk, phase: Phase::Mass, kappa: 0.0, lg: l1 * gf, l1: *la1, l2: *la2, sc0: 0.1 };
                let mut x = vec![0.3; n];
                x.extend(vec![1.0; 2 * n]);
                let sm = newton(&pm, x, 3000);
                mconv &= sm.conv && sn0.conv;
                let (u, v1, v2) = pm.qs(&sm.x);
                let b0 = pm.k0_at0(&u);
                let has = b0 > 1e-9;
                if k == 0 {
                    mc.m0_cjt = if has { b0 } else { 0.0 };
                    mc.v_cjt = if has { pm.stationary(&sm.x) / (16.0 * PI2) } else { 0.0 };
                    mreg = mreg.max(if m0_doc > 0.0 { rel(mc.m0_cjt, m0_doc).max(rel(mc.v_cjt, v_doc)) } else { mc.m0_cjt.abs() });
                } else if k == 1 {
                    mc.m0_ref = if has { b0 } else { 0.0 };
                    mc.v_ref = if has { pm.stationary(&sm.x) / (16.0 * PI2) } else { 0.0 };
                } else {
                    mc.b0 = if has { b0 } else { 0.0 };
                    mc.a10 = pm.a_at0(*la1, &v1);
                    let fm = pm.functional(&u, &v1, &v2);
                    let r03 = symrel(fm, pm.stationary(&sm.x));
                    if r03 > tl03_max {
                        tl03_max = r03;
                        tl03_where = format!("mass phase lambda {} {}", lam, gauge.name());
                    }
                    mc.v_2l = if has { (fm - fn0) / (16.0 * PI2) } else { 0.0 };
                }
            }
            rep.note(format!("MASS PHASE lambda = {:.2} {:7}: document m(0) = {:.6e}, V = {:.6e} | this solver, lambda_a = 0, document rule: m(0) = {:.6e}, V = {:.6e}; refined rule: m(0) = {:.6e}, V = {:.6e} | two-loop: B1(0) = {:.6e}, A1(0) = {:.5}, m(0) = B1(0)/A1(0) = {:.6e}, V = {:.6e}",
                lam, gauge.name(), m0_doc, v_doc, mc.m0_cjt, mc.v_cjt, mc.m0_ref, mc.v_ref, mc.b0, mc.a10, mc.b0 / mc.a10, mc.v_2l));
            mcs.push(mc);
        }
    }

    // ------------------------------------------------ the checks of the cases
    rep.check("TL03-rs", tl03_max < 1e-10 && tl03_diff < 1e-13,
        format!("at every solution (paired, normal, Dirac-mass phase; all sets and gauges) the functional equals its stationary value Int[-4 ln(W/k^2) + 4 - 2k^2(A1+A2)/W] (resp. the normal and mass-phase forms) to {:.1e} relative (largest at {}); E1 from the difference form equals the difference of the two functionals to {:.1e} of the functionals (the difference form is used because E1 is as small as 1e-8 of each functional for the near-critical sets)", tl03_max, tl03_where, tl03_diff));
    rep.check("TL04-rs", tl04_fd < 1e-6 && tl04_stat < 1e-9,
        format!("the gradient of the coded functional with respect to (s, v1, v2) equals fourth-order central finite differences at a perturbed point (directional derivatives along smooth relative changes of s, v1, v2 and of all three, per case; max relative deviation {:.1e}); at the solutions it vanishes to {:.1e} of the size of its terms: the gap equations are the stationarity conditions", tl04_fd, tl04_stat));
    // the size of the quadrature finding: plain rule of the document against the refined rule (lam_a = 0)
    let mut drift_a: f64 = 0.0;
    let mut drift_text = Vec::new();
    for c in cases.iter().filter(|c| c.sig0_cjt > 0.0) {
        let (ds, dv) = (rel(c.sig0_ref, c.sig0_cjt), rel(c.v_ref, c.v_cjt));
        if c.set == "A" { drift_a = drift_a.max(ds).max(dv); }
        drift_text.push(format!("set {} {}: Sigma(0) {:.2e}, V {:.2e}", c.set, c.gauge.name(), ds, dv));
    }
    for mc in &mcs {
        if mc.m0_cjt > 0.0 {
            drift_text.push(format!("mass phase lambda {:.2} {}: m(0) {:.2e}, V {:.2e}", mc.lam, mc.gauge.name(), rel(mc.m0_ref, mc.m0_cjt), rel(mc.v_ref, mc.v_cjt)));
        }
    }
    let drift = format!("the refined rule (product integration) against the plain rule of the document, relative change: {}; largest for set A {:.1e}", drift_text.join("; "), drift_a);
    if primary {
        rep.check("TL05-rs", reg_max < 1e-7 && mreg < 1e-7,
            format!("with lambda_a = 0 (A = 1) this solver reproduces the CJT Sigma(0) and V of the document (data/masschannel/backgrounds.csv; max relative deviation {:.1e}) and its Dirac-mass phase m(0), V (data/masschannel/mass_phase.csv; {:.1e}); {}", reg_max, mreg, drift));
    } else {
        // the document's values were computed on the 400-node grid, so this regression is defined on that grid only
        rep.note(format!("TL05-rs NOT APPLICABLE on this grid: the reference values of the document were computed on the 400-node production grid (deviation here {:.1e} and {:.1e}, the change of the plain rule between the grids); {}", reg_max, mreg, drift));
    }
    rep.check("TL07-rs", all_conv && mconv,
        format!("Newton (dense Jacobian, 1200 unknowns) converged for every vacuum (CJT/two-loop/normal steps and final residual:{}) and every Dirac-mass phase", conv_text));
    let paired_cases: Vec<&Case> = cases.iter().filter(|c| c.sig0_cjt > 0.0).collect();
    rep.check("TL08-rs", gz_quad < 1e-8,
        format!("Gamma_Z(M) = n [ln(1+M^2) - M^2 + M^4 ln(1+1/M^2)]/(64 pi^2) equals its quadrature on the grid (max relative deviation {:.1e}); values: {}", gz_quad,
            paired_cases.iter().map(|c| format!("{} {} {:.4e}", c.set, c.gauge.name(), c.gz)).collect::<Vec<_>>().join(", ")));
    let pair2: Vec<&Case> = cases.iter().filter(|c| c.sig0_cjt > 0.0 && c.paired).collect();
    let ward_rel: Vec<f64> = pair2.iter().map(|c| c.ward / c.m2).collect();
    rep.check("TL09-rs", pair2.iter().all(|c| c.m2loop > 0.0) && ward_rel.iter().all(|w| w.abs() > 0.1),
        format!("for the cases that pair with the two-loop functional, the zeugon mass^2 of the sharp-cutoff loop Delta Pi(0) against the Higgs value M^2 of the document: {}; Ward test (q1 = qbar2, zero in any gauge-invariant regularization) gives with the sharp cutoff {} of M^2: the sharp cutoff breaks the Ward identity by an amount comparable with the physical mass",
            pair2.iter().map(|c| format!("{} {} {:.3}", c.set, c.gauge.name(), c.m2loop / c.m2)).collect::<Vec<_>>().join(", "),
            ward_rel.iter().map(|w| format!("{:.3}", w)).collect::<Vec<_>>().join(", ")));
    rep.check("TL10-rs", paired_cases.iter().all(|c| c.e1loop.is_finite()),
        format!("E1 with the zeugon mass of the sharp-cutoff loop instead of the Higgs value: {}",
            paired_cases.iter().map(|c| format!("{} {} {:.4e} (Higgs M: {:.4e})", c.set, c.gauge.name(), c.e1loop, c.e1)).collect::<Vec<_>>().join("; ")));
    rep.check("TL11-rs", paired_cases.iter().all(|c| c.vn2.is_finite() && c.hf1.is_finite()),
        format!("normal vacuum with D_M against D_0: first order HF1 (cancels against the first order of Gamma_Z when the normal zeugon is dressed) and the rest V_N2: {}",
            paired_cases.iter().map(|c| format!("{} {} HF1 {:.4e}, V_N2 {:.4e}", c.set, c.gauge.name(), c.hf1, c.vn2)).collect::<Vec<_>>().join("; ")));

    // ------------------------------------------------ TL12 the running left out (quenched)
    {
        let (qx, qw) = gauss_legendre(32);
        // Int_0^1 x(1-x) ln(x(1-x)) dx = 2 Int_0^{1/2}, on panels [2^-(j+1), 2^-j] / 2
        let mut s = 0.0;
        let mut hi = 0.5;
        for j in 0..60 {
            let lo = if j == 59 { 0.0 } else { 0.5 * hi };
            for q in 0..32 {
                let x = 0.5 * (hi + lo) + 0.5 * (hi - lo) * qx[q];
                s += 0.5 * (hi - lo) * qw[q] * x * (1.0 - x) * (x * (1.0 - x)).ln();
            }
            hi = lo;
        }
        s *= 2.0;
        let ok = rel(s, -5.0 / 18.0) < 1e-12;
        let txt: Vec<String> = paired_cases
            .iter()
            .map(|c| {
                // the scale of the pair amplitude: the two-loop Sigma(0) where the two-loop functional pairs; where it
                // does not pair (Sigma(0) at rounding level) there is no gap scale, and the CJT value is used and named
                let (sg, lab) = if c.paired { (c.sig0, "two-loop") } else { (c.sig0_ref, "CJT (no two-loop pair)") };
                let l2 = sg * sg;
                let cp = 5.0 * c.lam * ((1.0 / l2).ln() / 6.0 + 5.0 / 18.0);
                format!("{} {} Pi/l^2 = {:.3} at l^2 = Sigma(0)^2 ({} Sigma(0) = {:.4e}), lambda_gap/lambda_cutoff = {:.3}", c.set, c.gauge.name(), cp, lab, sg, 1.0 / (1.0 + cp))
            })
            .collect();
        rep.check("TL12-rs", ok,
            format!("Int_0^1 x(1-x) ln(x(1-x)) dx = -5/18 (quadrature, rel {:.1e}), so the vacuum polarization of the two species (q1^2 + qbar2^2 = 5) in a gauge-invariant regularization is Pi_N(l^2)/l^2 = (5 lambda/6)[ln(1/l^2) + 5/3]; at the gap scale: {}", rel(s, -5.0 / 18.0), txt.join("; ")));
    }

    // ------------------------------------------------ TL13 the energy order of the vacua
    let mut order_same = true;
    let mut otext = Vec::new();
    let mut erows = Vec::new();
    for c in &cases {
        let mc = mcs.iter().find(|m| (m.lam - c.lam).abs() < 1e-12 && m.gauge == c.gauge).unwrap();
        let pair_cjt = c.v_ref;
        let pair_2l = if c.sig0_cjt > 0.0 && c.paired { c.e1 + c.vn2 + c.gz } else { 0.0 };
        let lowest = |pair: f64, mass: f64| -> &'static str {
            if pair < mass && pair < 0.0 {
                "paired"
            } else if mass < 0.0 && mass <= pair {
                "mass"
            } else {
                "normal"
            }
        };
        let o1 = lowest(pair_cjt, mc.v_ref);
        let o2 = lowest(pair_2l, mc.v_2l);
        order_same &= o1 == o2;
        otext.push(format!("{} {}: CJT paired {:.4e}, mass {:.4e} -> {}; two-loop paired {:.4e} (E1 {:.4e} + V_N2 {:.2e} + Gamma_Z {:.3e}), mass {:.4e} -> {}",
            c.set, c.gauge.name(), pair_cjt, mc.v_ref, o1, pair_2l, c.e1, c.vn2, c.gz, mc.v_2l, o2));
        erows.push(vec![
            ["A", "R", "Z"].iter().position(|&s| s == c.set).unwrap() as f64,
            c.gauge.gf(), c.kappa, c.lam, c.m2.sqrt(), c.sig0_ref, c.v_ref, c.sig0, c.a10, c.a20, c.a1n0, c.a2n0,
            c.e1, c.vn2, c.gz, pair_2l, c.hf1, if c.m2 > 0.0 { c.m2loop / c.m2 } else { 0.0 }, c.e1loop,
            if c.m2 > 0.0 { c.ward / c.m2 } else { 0.0 }, mc.m0_ref, mc.v_ref, mc.b0 / mc.a10, mc.v_2l,
            c.sig0_cjt, c.v_cjt, mc.m0_cjt, mc.v_cjt,
        ]);
    }
    rep.note(format!("ORDER on this grid (two-loop order compared with the CJT order; the resolution test is TL13): {}{}", otext.join("; "), if order_same { " -- the same order as CJT" } else { " -- the order CHANGES" }));

    if !primary {
        return (rep, erows, all_conv && mconv);
    }
    csv(&format!("{}/energies.csv", ddir),
        "set_index(0=A;1=R;2=Z),gauge_factor,kappa,lambda,Mzeta,Sigma0_CJT_refined,V_CJT_refined,Sigma0_2L,A1_0,A2_0,A1N_0,A2N_0,E1,V_N2,Gamma_Z,V_paired_2L,HF1,M2loop_over_M2,E1_at_Mloop,Ward_over_M2,m0_mass_CJT_refined,V_mass_CJT_refined,m0_mass_2L,V_mass_2L,Sigma0_CJT_document_rule,V_CJT_document_rule,m0_mass_CJT_document_rule,V_mass_CJT_document_rule",
        &erows);
    let prow: Vec<Vec<f64>> = (0..n).map(|i| profile_cols.iter().map(|c| c[i]).collect()).collect();
    csv(&format!("{}/profiles.csv", ddir), &profile_names.join(","), &prow);

    rep.note(format!("# runtime of this grid {:.1} s", t0.elapsed().as_secs_f64()));
    (rep, erows, all_conv && mconv)
}

fn main() {
    let t0 = std::time::Instant::now();
    let base = root();
    // the coarser grid first (grid study), then the production grid
    let (repc, rc, convc) = run(40, false);
    let (mut rep, rf, convf) = run(50, true);
    // TL14: the change of every computed quantity between the two grids
    // columns of the rows: 7 Sigma0_2L, 12 E1, 13 V_N2, 15 V_paired_2L, 22 m0_mass_2L, 23 V_mass_2L
    let names = ["A", "R", "Z"];
    let cols = [(5usize, "CJT Sigma(0)"), (6, "CJT V"), (20, "CJT m(0)"), (21, "CJT V_mass"), (7, "Sigma(0)"), (12, "E1"), (13, "V_N2"), (15, "V_paired"), (22, "m(0) mass phase"), (23, "V_mass")];
    let mut worst: f64 = 0.0;
    let mut gtext = Vec::new();
    for (a, b) in rf.iter().zip(rc.iter()) {
        let tag = format!("{} {}", names[a[0] as usize], if a[1] == 1.0 { "F" } else { "L" });
        let mut parts = Vec::new();
        for &(c, nm) in &cols {
            if a[c] == 0.0 && b[c] == 0.0 {
                continue;
            }
            // Sigma(0) and E1 of a case without two-loop pairing are rounding-level zeros (|Sigma(0)| < 1e-10)
            if (c == 7 || c == 12) && (a[7].abs() < 1e-10 || b[7].abs() < 1e-10) {
                continue;
            }
            let r = (a[c] - b[c]).abs() / a[c].abs().max(b[c].abs());
            worst = worst.max(r);
            parts.push(format!("{} {:.1e}", nm, r));
        }
        gtext.push(format!("{}: {}", tag, parts.join(", ")));
    }
    rep.check("TL14-rs", worst < 1e-2 && convc,
        format!("grid study: every computed quantity on the production grid (50 panels, 400 nodes) against the coarser grid (40 panels, 320 nodes), relative change (criterion < 1e-2, fixed before the run): {}; largest {:.1e}", gtext.join("; "), worst));
    // TL13: the energy order of the vacua, resolved against the grid change
    let mut resolved = true;
    let mut finite = true;
    let mut otext = Vec::new();
    for (a, b) in rf.iter().zip(rc.iter()) {
        let tag = format!("{} {}", names[a[0] as usize], if a[1] == 1.0 { "F" } else { "L" });
        // candidates: the normal vacuum (0), the paired vacuum if it pairs, the Dirac-mass phase if it has a mass
        let mut cand: Vec<(&str, f64, f64)> = vec![("normal", 0.0, 0.0)];
        if a[7] > 0.0 {
            cand.push(("paired", a[15], b[15]));
        }
        if a[22] > 0.0 {
            cand.push(("mass", a[23], b[23]));
        }
        finite &= cand.iter().all(|c| c.1.is_finite() && c.2.is_finite());
        let spread = cand.iter().map(|c| (c.1 - c.2).abs()).fold(0.0, f64::max);
        cand.sort_by(|x, y| x.1.partial_cmp(&y.1).unwrap());
        let cjt = {
            let (vp, vm) = (a[6], a[21]);
            if vp < 0.0 && vp < vm { "paired" } else if vm < 0.0 && vm <= vp { "mass" } else { "normal" }
        };
        let (ok, margin) = if cand.len() == 1 { (true, f64::INFINITY) } else { let m = cand[1].1 - cand[0].1; (m > 10.0 * spread, m) };
        resolved &= ok;
        otext.push(format!("{}: A1(0) {:.3} (paired solve, massive zeugon), lowest {} (CJT: {}){}; margin {:.2e}, grid spread {:.1e}{}", tag, a[8], cand[0].0, cjt,
            if cand[0].0 == cjt { "" } else { " CHANGED" }, margin, spread, if ok { "" } else { " NOT RESOLVED" }));
    }
    rep.check("TL13-rs", convf && convc && finite && resolved,
        format!("the energy order of the vacua (paired, Dirac-mass phase of mho_1, normal) with the full two-loop functional: every solve converged on both grids, every energy is finite, and the lowest vacuum is resolved (energy margin to the next vacuum > 10 times the largest change of the energies between the grids): {}", otext.join("; ")));
    let mut text = rep.lines.join("\n");
    text.push_str("\n# ---------------- the run on the coarser grid of TL14 (its checks repeat those above on 320 nodes)\n");
    text.push_str(&repc.lines.iter().map(|l| l.replacen("CHECK ", "coarse-grid repeat of ", 1)).collect::<Vec<_>>().join("\n"));
    // every CHECK line of the report is counted: the production grid and the coarse-grid repeats
    let summary = format!("# SUMMARY production grid and grid study: {} PASS, {} FAIL; coarse-grid repeats: {} PASS, {} FAIL; all checks: {} PASS, {} FAIL; total runtime {:.1} s",
        rep.npass, rep.nfail, repc.npass, repc.nfail, rep.npass + repc.npass, rep.nfail + repc.nfail, t0.elapsed().as_secs_f64());
    text.push_str(&format!("\n{}\n", summary));
    println!("{}", summary);
    fs::write(format!("{}/reports/twoloop_rust.txt", base), text).expect("write report");
}
