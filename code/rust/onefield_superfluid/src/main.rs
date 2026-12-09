//! Superfluid of the one dark spinor field in the Cooper phase, Rust version of code/python/onefield_superfluid.py
//! (checks SF01-SF08, SF10, SF11) and of code/python/onefield_window.py (SF09), standard library only.
//!
//! Units: sharp Euclidean cutoff Lambda_UV = 1. kappa = 2 G_V Lambda^2/(4 pi^2), lam = 2 alpha_zeta/pi, lam_g = lam
//! (Feynman gauge) or 3 lam/4 (Landau gauge). Channel kernels: L: kappa - 2 lam_g Dbar, R: kappa - lam_g/2 Dbar,
//! Phi (M): -kappa + lam_g Dbar. Three methods: CJT (momentum-dependent ladder, 64 Gauss-Legendre nodes in ln k^2 on
//! [1e-6, 1]), HS (constant gaps, auxiliary fields), KS (constant-gap reference system in the CJT functional).
//! Report: reports/onefield_superfluid_rust.txt; SF12 compares with reports/onefield_superfluid_table.txt (Python).

use std::f64::consts::PI;
use std::fs;
use std::path::PathBuf;

const N: usize = 64;
const PI2: f64 = PI * PI;

#[derive(Clone, Copy, PartialEq)]
enum Ch {
    L,
    R,
    M,
}
fn fx(c: Ch) -> f64 {
    match c {
        Ch::L => -2.0,
        Ch::R => -0.5,
        Ch::M => 1.0,
    }
}

struct Grid {
    k2: Vec<f64>,
    w: Vec<f64>,
}
fn grid() -> Grid {
    let mut xw: Vec<(f64, f64)> = Vec::new();
    for i in 1..=N {
        let mut x = (PI * (i as f64 - 0.25) / (N as f64 + 0.5)).cos();
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=N {
                let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            dp = N as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-15 {
                break;
            }
        }
        xw.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    xw.sort_by(|a, b| a.0.partial_cmp(&b.0).expect("finite nodes"));
    let (a, b) = ((1e-6f64).ln(), 0.0);
    let k2: Vec<f64> = xw.iter().map(|&(x, _)| ((b - a) / 2.0 * x + (b + a) / 2.0).exp()).collect();
    let w: Vec<f64> = xw.iter().zip(k2.iter()).map(|(&(_, wi), &k)| (b - a) / 2.0 * wi * k).collect();
    Grid { k2, w }
}

fn dbar(p2: f64, k2: f64, mz2: f64) -> f64 {
    let om = p2 + k2 + mz2;
    2.0 / (om + (om * om - 4.0 * p2 * k2).max(0.0).sqrt())
}
fn it(d2: f64) -> f64 {
    if d2 > 0.0 { 1.0 - d2 * (1.0 / d2).ln_1p() } else { 1.0 }
}
fn i2t(d2: f64) -> f64 {
    (1.0 / d2).ln_1p() - 1.0 / (1.0 + d2)
}
fn lp(m2: f64) -> f64 {
    if m2 <= 0.0 {
        return 0.0;
    }
    (m2.ln_1p() + m2 - m2 * m2 * (1.0 / m2).ln_1p()) / (8.0 * PI2)
}
fn lg(lam: f64, landau: bool) -> f64 {
    lam * if landau { 0.75 } else { 1.0 }
}

// ---------------------------------------------------------------- constant-gap methods
fn dmat(g: &Grid, mz2: f64) -> Vec<Vec<f64>> {
    g.k2.iter().map(|&p| g.k2.iter().map(|&k| dbar(p, k, mz2)).collect()).collect()
}
fn dbl(g: &Grid, dm: &[Vec<f64>], d: f64) -> f64 {
    let u: Vec<f64> = (0..N).map(|i| g.w[i] * g.k2[i] / (g.k2[i] + d * d)).collect();
    let num: f64 = (0..N).map(|i| u[i] * (0..N).map(|j| dm[i][j] * u[j]).sum::<f64>()).sum();
    let den: f64 = u.iter().sum();
    num / (den * den)
}
struct P {
    kap: f64,
    lam: f64,
    landau: bool,
}
fn kproj(g: &Grid, dm: &[Vec<f64>], c: Ch, d: f64, p: &P) -> f64 {
    p.kap + fx(c) * lg(p.lam, p.landau) * dbl(g, dm, d)
}
fn vhs1(d: f64, k: f64) -> f64 {
    0.5 * (d * d / (4.0 * PI2 * k) - lp(d * d))
}
fn vks1(d: f64, k: f64) -> f64 {
    let i = it(d * d);
    0.5 * (-lp(d * d) + d * d * i / (2.0 * PI2) - k * d * d * i * i / (4.0 * PI2))
}
fn hs_gap(g: &Grid, dm: &[Vec<f64>], c: Ch, p: &P) -> f64 {
    let f = |d: f64| kproj(g, dm, c, d, p) * it(d * d) - 1.0;
    let (mut lo, mut hi) = (1e-7f64, 1.0f64);
    if f(lo) <= 0.0 {
        return 0.0;
    }
    if f(hi) > 0.0 {
        return hi;
    }
    for _ in 0..60 {
        let mid = (lo * hi).sqrt();
        if f(mid) > 0.0 { lo = mid } else { hi = mid }
    }
    (lo * hi).sqrt()
}
fn ks_gap(g: &Grid, dm: &[Vec<f64>], c: Ch, p: &P) -> f64 {
    let fv = |d: f64| vks1(d, kproj(g, dm, c, d, p));
    let gr: Vec<f64> = (0..=200).map(|i| 10f64.powf(-7.0 + 7.0 * i as f64 / 200.0)).collect();
    let v: Vec<f64> = gr.iter().map(|&d| fv(d)).collect();
    let mut best: Option<usize> = None;
    for i in 1..200 {
        if v[i] < v[i - 1] && v[i] <= v[i + 1] && v[i] < 0.0 && best.map_or(true, |b| v[i] < v[b]) {
            best = Some(i);
        }
    }
    let b0 = match best {
        Some(b) => b,
        None => return 0.0,
    };
    let (mut a, mut b) = (gr[b0 - 1], gr[b0 + 1]);
    let gg = (5f64.sqrt() - 1.0) / 2.0;
    let (mut c1, mut e1) = (b - gg * (b - a), a + gg * (b - a));
    for _ in 0..50 {
        if fv(c1) < fv(e1) { b = e1 } else { a = c1 }
        c1 = b - gg * (b - a);
        e1 = a + gg * (b - a);
    }
    (a + b) / 2.0
}
fn f2const(d: f64) -> f64 {
    if d > 0.0 { d * d * i2t(d * d) / (8.0 * PI2) } else { 0.0 }
}
fn vconst(d: f64) -> f64 {
    d * it(d * d) / (8.0 * PI2)
}

#[derive(Clone)]
struct Res {
    dl: f64,
    dr: f64,
    mz2: f64,
    fl2: f64,
    fr2: f64,
    vl: f64,
    vr: f64,
    v: f64,
    kl: f64,
    kr: f64,
    arr: Option<(Vec<f64>, Vec<f64>, Vec<f64>)>,
}

fn selfcons_const(g: &Grid, hs: bool, p: &P, iters: usize) -> Res {
    let gap = |dm: &[Vec<f64>], c: Ch| if hs { hs_gap(g, dm, c, p) } else { ks_gap(g, dm, c, p) };
    let mut mz2 = 0.0;
    for _ in 0..iters {
        let dm = dmat(g, mz2);
        let (dl, dr) = (gap(&dm, Ch::L), gap(&dm, Ch::R));
        let new = 2.0 * PI2 * p.lam * (16.0 * f2const(dl) + 4.0 * f2const(dr));
        if (new - mz2).abs() < 1e-12 {
            mz2 = new;
            break;
        }
        mz2 = 0.5 * mz2 + 0.5 * new;
    }
    let dm = dmat(g, mz2);
    let (dl, dr) = (gap(&dm, Ch::L), gap(&dm, Ch::R));
    let (kl, kr) = (kproj(g, &dm, Ch::L, dl, p), kproj(g, &dm, Ch::R, dr, p));
    let vf = |d: f64, k: f64| if hs { vhs1(d, k) } else { vks1(d, k) };
    let v = if dl > 0.0 { vf(dl, kl) } else { 0.0 } + if dr > 0.0 { vf(dr, kr) } else { 0.0 };
    Res { dl, dr, mz2, fl2: f2const(dl), fr2: f2const(dr), vl: vconst(dl), vr: vconst(dr), v, kl, kr, arr: None }
}

// ---------------------------------------------------------------- CJT
struct Ker {
    m: Vec<Vec<f64>>,
    l: Vec<Vec<f64>>,
    r: Vec<Vec<f64>>,
}
fn kernels(g: &Grid, p: &P, mz2: f64) -> Ker {
    let l = lg(p.lam, p.landau);
    let mk = |c: Ch, kc: f64| -> Vec<Vec<f64>> {
        g.k2.iter().map(|&pp| (0..N).map(|j| (kc + fx(c) * l * dbar(pp, g.k2[j], mz2)) * g.w[j]).collect()).collect()
    };
    Ker { m: mk(Ch::M, -p.kap), l: mk(Ch::L, p.kap), r: mk(Ch::R, p.kap) }
}
fn smat(m: f64, l: f64, r: f64, k2: f64) -> (f64, f64, f64) {
    let a11 = k2 + l * l + m * m;
    let a12 = l * m + m * r;
    let a22 = k2 + m * m + r * r;
    let det = a11 * a22 - a12 * a12;
    let (i11, i12, i22) = (a22 / det, -a12 / det, a11 / det);
    (l * i11 + m * i12, (l * i12 + m * i22 + m * i11 + r * i12) / 2.0, m * i12 + r * i22)
}
fn matvec(k: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
    k.iter().map(|row| row.iter().zip(v.iter()).map(|(a, b)| a * b).sum()).collect()
}
fn cjt_solve(g: &Grid, ker: &Ker, m0: &[f64], l0: &[f64], r0: &[f64], iters: usize, tol: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let (mut m, mut l, mut r) = (m0.to_vec(), l0.to_vec(), r0.to_vec());
    for _ in 0..iters {
        let s: Vec<(f64, f64, f64)> = (0..N).map(|j| smat(m[j], l[j], r[j], g.k2[j])).collect();
        let s0: Vec<f64> = (0..N).map(|j| g.k2[j] * s[j].0).collect();
        let s1: Vec<f64> = (0..N).map(|j| g.k2[j] * s[j].1).collect();
        let s2: Vec<f64> = (0..N).map(|j| g.k2[j] * s[j].2).collect();
        let (nm, nl, nr) = (matvec(&ker.m, &s1), matvec(&ker.l, &s0), matvec(&ker.r, &s2));
        let mut err = 0.0f64;
        for j in 0..N {
            err = err.max((nm[j] - m[j]).abs()).max((nl[j] - l[j]).abs()).max((nr[j] - r[j]).abs());
            m[j] = (nm[j] + m[j]) / 2.0;
            l[j] = (nl[j] + l[j]) / 2.0;
            r[j] = (nr[j] + r[j]) / 2.0;
        }
        if err < tol {
            break;
        }
    }
    (m, l, r)
}
/// 16 pi^2 V_CJT
fn cjt_energy(g: &Grid, ker: &Ker, m: &[f64], l: &[f64], r: &[f64]) -> f64 {
    let s: Vec<(f64, f64, f64)> = (0..N).map(|j| smat(m[j], l[j], r[j], g.k2[j])).collect();
    let mut v = 0.0;
    for j in 0..N {
        let k2 = g.k2[j];
        let (mm, ll, rr) = (m[j], l[j], r[j]);
        let trln = ((k2 * k2 + k2 * (ll * ll + rr * rr + 2.0 * mm * mm) + (ll * rr - mm * mm).powi(2)) / (k2 * k2)).ln();
        v += g.w[j] * k2 * (-2.0 * trln + 4.0 * (ll * s[j].0 + 2.0 * mm * s[j].1 + rr * s[j].2));
    }
    let s0: Vec<f64> = (0..N).map(|j| g.k2[j] * s[j].0).collect();
    let s1: Vec<f64> = (0..N).map(|j| g.k2[j] * s[j].1).collect();
    let s2: Vec<f64> = (0..N).map(|j| g.k2[j] * s[j].2).collect();
    let (km, kl, kr) = (matvec(&ker.m, &s1), matvec(&ker.l, &s0), matvec(&ker.r, &s2));
    for i in 0..N {
        v -= 2.0 * g.w[i] * g.k2[i] * (s[i].0 * kl[i] + 2.0 * s[i].1 * km[i] + s[i].2 * kr[i]);
    }
    v
}
fn gap_at(g: &Grid, c: Ch, p2: f64, p: &P, mz2: f64, s: &[(f64, f64, f64)]) -> f64 {
    let l = lg(p.lam, p.landau);
    let kc = if c == Ch::M { -p.kap } else { p.kap };
    (0..N)
        .map(|j| {
            let sx = match c {
                Ch::L => s[j].0,
                Ch::M => s[j].1,
                Ch::R => s[j].2,
            };
            (kc + fx(c) * l * dbar(p2, g.k2[j], mz2)) * g.w[j] * g.k2[j] * sx
        })
        .sum()
}
struct Arr<'a> {
    m: &'a [f64],
    l: &'a [f64],
    r: &'a [f64],
}
fn f2_ps(g: &Grid, c: Ch, p: &P, mz2: f64, a: &Arr) -> f64 {
    let s: Vec<(f64, f64, f64)> = (0..N).map(|j| smat(a.m[j], a.l[j], a.r[j], g.k2[j])).collect();
    let x = if c == Ch::L { a.l } else { a.r };
    let h = 1e-4f64;
    let mut tot = 0.0;
    for j in 0..N {
        let k2 = g.k2[j];
        let d = x[j];
        let dp = gap_at(g, c, k2 * h.exp(), p, mz2, &s);
        let dmn = gap_at(g, c, k2 * (-h).exp(), p, mz2, &s);
        let dd = (dp - dmn) / (2.0 * h) / k2;
        tot += g.w[j] * k2 * (d * d - k2 * d * dd / 2.0) / (k2 + d * d).powi(2);
    }
    tot / (8.0 * PI2)
}
fn vps(g: &Grid, x: &[f64]) -> f64 {
    (0..N).map(|j| g.w[j] * g.k2[j] * x[j] / (g.k2[j] + x[j] * x[j])).sum::<f64>() / (8.0 * PI2)
}
fn selfcons_cjt(g: &Grid, p: &P) -> Res {
    let mut mz2 = 0.0;
    let (mut m, mut l, mut r) = (vec![0.0; N], vec![0.3; N], vec![0.3; N]);
    for _ in 0..40 {
        let ker = kernels(g, p, mz2);
        let s = cjt_solve(g, &ker, &m, &l, &r, 4000, 1e-11);
        m = s.0;
        l = s.1;
        r = s.2;
        let a = Arr { m: &m, l: &l, r: &r };
        let (fl2, fr2) = (f2_ps(g, Ch::L, p, mz2, &a), f2_ps(g, Ch::R, p, mz2, &a));
        let new = 2.0 * PI2 * p.lam * (16.0 * fl2 + 4.0 * fr2);
        if (new - mz2).abs() < 1e-10 {
            mz2 = new;
            break;
        }
        mz2 = 0.5 * mz2 + 0.5 * new;
    }
    let ker = kernels(g, p, mz2);
    let (m, l, r) = cjt_solve(g, &ker, &m, &l, &r, 4000, 1e-11);
    let a = Arr { m: &m, l: &l, r: &r };
    let (fl2, fr2) = (f2_ps(g, Ch::L, p, mz2, &a), f2_ps(g, Ch::R, p, mz2, &a));
    let v = cjt_energy(g, &ker, &m, &l, &r) / (16.0 * PI2);
    Res {
        dl: l[0].abs(),
        dr: r[0].abs(),
        mz2,
        fl2,
        fr2,
        vl: vps(g, &l).abs(),
        vr: vps(g, &r).abs(),
        v,
        kl: 0.0,
        kr: 0.0,
        arr: Some((m, l, r)),
    }
}

/// (f_a, m_a^2/g6, M_z, Lambda_P)
fn derived(r: &Res, lam: f64) -> (f64, f64, f64, f64) {
    let (fl2, fr2) = (r.fl2, r.fr2);
    let fa = if fl2 > 0.0 && fr2 > 0.0 { (fl2 * fr2 / (fr2 + 4.0 * fl2)).sqrt() } else { 0.0 };
    let ma2 = if fa > 0.0 { 2.0 * r.vl * r.vr * r.vr * (fr2 + 4.0 * fl2) / (fl2 * fr2) } else { 0.0 };
    let g = (2.0 * PI2 * lam).sqrt();
    let mz = r.mz2.sqrt();
    (fa, ma2, mz, 64.0 * PI.powi(3) * mz / (g.powi(3) * 7.0))
}

fn main() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let g = grid();
    let mut out: Vec<String> = Vec::new();
    let mut check = |id: &str, ok: bool, msg: String| {
        let line = format!("CHECK {} {}  {}", id, if ok { "PASS" } else { "FAIL" }, msg);
        println!("{}", line);
        out.push(line);
    };
    let (kap, lam) = (1.3, 0.05);

    let x = dbl(&g, &dmat(&g, 0.0), 1e-4);
    check("SF01", (x - 2.0).abs() < 0.02, format!("<<Dbar>>(1e-4, 0) = {:.4} (limit 2): constant-gap lines kappa_c,L = 1 + 4 lam_g, kappa_c,R = 1 + lam_g", x));

    let mut ok = true;
    let mut txt = Vec::new();
    for (c, cc) in [(Ch::L, 8.0), (Ch::R, 2.0)] {
        for lm in [0.05, 0.1] {
            let pred = (1.0 + (1.0f64 + cc * lm).sqrt()).powi(2) / 4.0;
            let has = |k: f64| {
                let p = P { kap: k, lam: lm, landau: false };
                let ker = kernels(&g, &p, 0.0);
                let z = vec![0.0; N];
                let st = vec![0.05; N];
                let (l0, r0) = if c == Ch::L { (&st, &z) } else { (&z, &st) };
                let (_, l, r) = cjt_solve(&g, &ker, &z, l0, r0, 6000, 1e-13);
                (if c == Ch::L { l[0] } else { r[0] }).abs() > 1e-6
            };
            let okc = has(pred + 0.02) && !has(pred - 0.02);
            ok &= okc;
            txt.push(format!("{} lam {:.2} kc {:.4} {}", if c == Ch::L { "L" } else { "R" }, lm, pred, okc));
        }
    }
    check("SF02", ok, format!("CJT critical lines, massless zeugon: {}", txt.join("; ")));

    let mut table: Vec<(&str, bool, Res)> = Vec::new();
    for landau in [false, true] {
        let p = P { kap, lam, landau };
        table.push(("CJT", landau, selfcons_cjt(&g, &p)));
        table.push(("HS", landau, selfcons_const(&g, true, &p, 60)));
        table.push(("KS", landau, selfcons_const(&g, false, &p, 60)));
    }
    let gname = |l: bool| if l { "Landau" } else { "Feynman" };
    let ok3 = table.iter().all(|(_, _, r)| r.dl > 1e-4 && r.dr > 1e-4 && r.v < 0.0);
    check(
        "SF03",
        ok3,
        format!(
            "set C (kappa 1.3, lam 0.05): {}",
            table
                .iter()
                .map(|(m, l, r)| format!("{} {} dL {:.4} dR {:.4} Mz {:.4} V {:.3e}", m, &gname(*l)[..3], r.dl, r.dr, r.mz2.sqrt(), r.v))
                .collect::<Vec<_>>()
                .join("; ")
        ),
    );
    check("SF04", table.iter().all(|(_, _, r)| r.dl < r.dr), "Delta_L < Delta_R in all six".to_string());

    let mut ok5 = true;
    let mut t5 = Vec::new();
    for landau in [false, true] {
        let r = &table.iter().find(|(m, l, _)| *m == "CJT" && *l == landau).expect("CJT row").2;
        let p = P { kap, lam, landau };
        let ker = kernels(&g, &p, r.mz2);
        let mut best: Option<(f64, f64, f64, f64)> = None;
        for st in [(0.3, 0.0, 0.0), (0.0, 0.3, 0.3), (0.0, 0.3, -0.3), (0.3, 0.3, 0.3), (0.3, 0.3, -0.3), (0.2, 0.1, 0.1), (0.2, 0.1, -0.1)] {
            let (m, l, rr) = cjt_solve(&g, &ker, &vec![st.0; N], &vec![st.1; N], &vec![st.2; N], 4000, 1e-11);
            let v = cjt_energy(&g, &ker, &m, &l, &rr);
            if best.map_or(true, |b| v < b.0) {
                best = Some((v, m[0], l[0], rr[0]));
            }
        }
        let b = best.expect("a start");
        ok5 &= b.1.abs() < 1e-4 && b.2.abs() > 1e-4 && b.3.abs() > 1e-4;
        t5.push(format!("{} vacuum (Phi, DL, DR) = ({:.4}, {:.4}, {:.4})", gname(landau), b.1, b.2, b.3));
    }
    check("SF05", ok5, t5.join("; "));

    let hs = &table.iter().find(|(m, l, _)| *m == "HS" && !*l).expect("HS").2;
    let mut ok6 = true;
    let mut t6 = Vec::new();
    for (nm, d, k) in [("L", hs.dl, hs.kl), ("R", hs.dr, hs.kr)] {
        let h = 1e-4 * d;
        let vpp = (vhs1(d + h, k) - 2.0 * vhs1(d, k) + vhs1(d - h, k)) / (h * h);
        let z = i2t(d * d) / (16.0 * PI2);
        let ms = (vpp / (2.0 * z)).sqrt();
        ok6 &= (ms / (2.0 * d) - 1.0).abs() < 1e-3;
        t6.push(format!("{} m_sigma/(2 Delta) = {:.5}", nm, ms / (2.0 * d)));
    }
    check("SF06", ok6, format!("HS amplitude modes, frozen K: {}", t6.join("; ")));

    let ks = &table.iter().find(|(m, l, _)| *m == "KS" && !*l).expect("KS").2;
    let pf = P { kap, lam, landau: false };
    let dmk = dmat(&g, ks.mz2);
    let mut ok7 = true;
    let mut t7 = Vec::new();
    for (nm, c, d) in [("L", Ch::L, ks.dl), ("R", Ch::R, ks.dr)] {
        let h = 2e-3 * d;
        let fv = |x: f64| vks1(x, kproj(&g, &dmk, c, x, &pf));
        let vpp = (fv(d + h) - 2.0 * fv(d) + fv(d - h)) / (h * h);
        let z = i2t(d * d) / (16.0 * PI2);
        ok7 &= vpp > 0.0;
        t7.push(format!("{} m_sigma = {:.4} (Delta {:.4})", nm, (vpp / (2.0 * z)).sqrt(), d));
    }
    check("SF07", ok7, format!("KS amplitude modes, K(Delta) varying, Feynman: {}", t7.join("; ")));

    let mut ok8 = true;
    let mut t8 = Vec::new();
    for meth in ["CJT", "HS", "KS"] {
        let r = &table.iter().find(|(m, l, _)| *m == meth && !*l).expect("row").2;
        let (fa, ma2, mz, lp_) = derived(r, lam);
        ok8 &= fa > 0.0 && lp_ > 1.0;
        t8.push(format!(
            "{} F_L {:.5} F_R {:.5} f_a {:.5} M_z {:.5} v_L {:.3e} v_R {:.3e} m_a^2/g6 {:.4e} Lambda_P {:.1}",
            meth,
            r.fl2.sqrt(),
            r.fr2.sqrt(),
            fa,
            mz,
            r.vl,
            r.vr,
            ma2,
            lp_
        ));
    }
    check("SF08", ok8, format!("Feynman: {} (cutoff 1 lies below the Preskill bound)", t8.join("; ")));


    // SF09: the window of couplings with both gaps for HS and KS in both gauges (onefield_window.py)
    let mut inside = Vec::new();
    let mut outside = Vec::new();
    for kp in [1.1, 1.2, 1.3, 1.4] {
        for lm in [0.02, 0.05, 0.1] {
            let mut good = true;
            for landau in [false, true] {
                for hs in [true, false] {
                    let r = selfcons_const(&g, hs, &P { kap: kp, lam: lm, landau }, 40);
                    good &= r.dl > 1e-4 && r.dr > 1e-4;
                }
            }
            if good { inside.push((kp, lm)) } else { outside.push((kp, lm)) }
        }
    }
    let expect = [(1.1, 0.02), (1.2, 0.02), (1.2, 0.05), (1.3, 0.02), (1.3, 0.05), (1.4, 0.02), (1.4, 0.05), (1.4, 0.1)];
    check("SF09", inside == expect, format!("window (both gaps, HS and KS, both gauges): {:?}; excluded: {:?}", inside, outside));

    let (mut lo, mut hi) = (0.5f64, 1.0f64);
    for _ in 0..80 {
        let mid = (lo + hi) / 2.0;
        if it(mid * mid) - 2.0 * mid * mid * i2t(mid * mid) > 0.0 { lo = mid } else { hi = mid }
    }
    let dst = (lo + hi) / 2.0;
    let kst = 1.0 / it(dst * dst);
    let kmax = table.iter().filter(|(m, _, _)| *m != "CJT").map(|(_, _, r)| r.kl.max(r.kr)).fold(0.0f64, f64::max);
    check("SF10", (dst - 0.74187).abs() < 1e-4 && kst > 1.4 && kmax <= 1.4, format!("Delta_* = {:.5}, K_* = {:.4}, largest K used {:.4}", dst, kst, kmax));

    let mut ok11 = true;
    let mut t11 = Vec::new();
    for landau in [false, true] {
        let r = &table.iter().find(|(m, l, _)| *m == "CJT" && *l == landau).expect("CJT").2;
        let (m, l, rr) = r.arr.as_ref().expect("arrays");
        let p = P { kap, lam, landau };
        let ker = kernels(&g, &p, r.mz2);
        for (nm, isl) in [("L", true), ("R", false)] {
            let vt = |t: f64| {
                let ll: Vec<f64> = if isl { l.iter().map(|x| t * x).collect() } else { l.clone() };
                let rs: Vec<f64> = if isl { rr.clone() } else { rr.iter().map(|x| t * x).collect() };
                cjt_energy(&g, &ker, m, &ll, &rs) / (16.0 * PI2)
            };
            let h = 1e-3;
            let (v1, vp, vm) = (vt(1.0), vt(1.0 + h), vt(1.0 - h));
            let vtt = (vp - 2.0 * v1 + vm) / (h * h);
            let f2 = if isl { r.fl2 } else { r.fr2 };
            let ms = if vtt > 0.0 { (vtt / f2).sqrt() } else { f64::NAN };
            let gv: Vec<f64> = (0..17).map(|i| vt(0.1 * i as f64)).collect();
            let imin = (0..17).min_by(|&a, &b| gv[a].partial_cmp(&gv[b]).expect("finite")).unwrap_or(0);
            ok11 &= vtt > 0.0 && imin == 10 && ((vp - vm) / (2.0 * h)).abs() < 1e-3 * vtt.abs();
            let x0 = if isl { l[0] } else { rr[0] };
            t11.push(format!("{} {} m_sigma {:.4} (2 Sigma(0) = {:.4})", &gname(landau)[..3], nm, ms, 2.0 * x0.abs()));
        }
    }
    check("SF11", ok11, format!("CJT scaled family: minimum at t = 1, {}", t11.join("; ")));

    // SF12: agreement with the Python table
    let tab = fs::read_to_string(root.join("reports/onefield_superfluid_table.txt")).expect("table");
    let mut worst = 0.0f64;
    let mut n = 0;
    for (m, l, r) in table.iter() {
        let row: Vec<f64> = tab
            .lines()
            .skip(1)
            .map(|s| s.split_whitespace().collect::<Vec<_>>())
            .find(|p| p.len() > 7 && p[0] == *m && p[1] == gname(*l))
            .expect("row")[2..8]
            .iter()
            .map(|s| s.parse::<f64>().expect("number"))
            .collect();
        let (fa, _, mz, _) = derived(r, lam);
        let mine = [r.dl, r.dr, mz, r.fl2.sqrt(), r.fr2.sqrt(), fa];
        for k in 0..6 {
            worst = worst.max((mine[k] - row[k]).abs());
            n += 1;
        }
    }
    check(
        "SF12",
        worst < 2e-6,
        format!("{} entries (Delta_L, Delta_R, M_z, F_L, F_R, f_a for six rows) agree with the Python table to {:.1e} (printed to six decimals)", n, worst),
    );

    let npass = out.iter().filter(|l| l.split_whitespace().nth(2) == Some("PASS")).count();
    let report = format!("One-field superfluid, Rust\n{}\n{}/{} checks PASS\n", out.join("\n"), npass, out.len());
    fs::write(root.join("reports/onefield_superfluid_rust.txt"), report).expect("write report");
    println!("{}/{}", npass, out.len());
}
