//! One dark spinor field: momentum-dependent CJT gap equations (code/python/onefield_cjt.py, OC01-OC04) and the
//! current-current four-fermion terms (code/python/onefield_j5.py, OJ01-OJ04), in Rust, standard library only.
//!
//! Weyl fields chi1 = mho_L (zeugon charge 2) and chi2 = (mho_R)^c (charge -1); real mass matrix [[DL, M], [M, DR]].
//! Ladder gap equations, Euclidean, cutoff 1, 64 Gauss-Legendre nodes in ln k^2 on [1e-6, 1]:
//!   X(p) = int dk^2 k^2 [kappa_X + (f_X/2) lam_g Dbar(p,k;Mz^2)] s_X(k),  f_Phi = 2, f_L = -4, f_R = -1.
//! OJ01 Fierz-rearranges J.J and J5.J5 with an exact Grassmann algebra (four psi and four psi^dagger generators).
//! Report: reports/onefield_cjt_rust.txt.

use std::collections::HashMap;
use std::f64::consts::PI;
use std::fs;
use std::path::PathBuf;

const N: usize = 64;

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

/// kernels (M, L, R), each N x N, already multiplied by the weight w_j k_j^2
struct Ker {
    m: Vec<Vec<f64>>,
    l: Vec<Vec<f64>>,
    r: Vec<Vec<f64>>,
}
fn setup(g: &Grid, kg: f64, kd: f64, lam: f64, mz2: f64, landau: bool) -> Ker {
    let lg = lam * if landau { 0.75 } else { 1.0 };
    let mk = |kc: f64, f: f64| -> Vec<Vec<f64>> {
        (0..N).map(|i| (0..N).map(|j| (kc + lg * f / 2.0 * dbar(g.k2[i], g.k2[j], mz2)) * g.w[j] * g.k2[j]).collect()).collect()
    };
    Ker { m: mk(kg, 2.0), l: mk(kd, -4.0), r: mk(kd, -1.0) }
}
fn smat(m: f64, l: f64, r: f64, k2: f64) -> (f64, f64, f64) {
    let a11 = k2 + l * l + m * m;
    let a12 = l * m + m * r;
    let a22 = k2 + m * m + r * r;
    let det = a11 * a22 - a12 * a12;
    let (i11, i12, i22) = (a22 / det, -a12 / det, a11 / det);
    let (s11, s12, s21, s22) = (l * i11 + m * i12, l * i12 + m * i22, m * i11 + r * i12, m * i12 + r * i22);
    (s11, (s12 + s21) / 2.0, s22)
}
fn matvec(k: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
    k.iter().map(|row| row.iter().zip(v.iter()).map(|(a, b)| a * b).sum()).collect()
}
fn solve(g: &Grid, ker: &Ker, st: (f64, f64, f64), iters: usize, tol: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let (mut m, mut l, mut r) = (vec![st.0; N], vec![st.1; N], vec![st.2; N]);
    for _ in 0..iters {
        let s: Vec<(f64, f64, f64)> = (0..N).map(|j| smat(m[j], l[j], r[j], g.k2[j])).collect();
        let nm = matvec(&ker.m, &s.iter().map(|x| x.1).collect::<Vec<_>>());
        let nl = matvec(&ker.l, &s.iter().map(|x| x.0).collect::<Vec<_>>());
        let nr = matvec(&ker.r, &s.iter().map(|x| x.2).collect::<Vec<_>>());
        let mut err = 0.0f64;
        for j in 0..N {
            err = err.max((nm[j] - m[j]).abs()).max((nl[j] - l[j]).abs()).max((nr[j] - r[j]).abs());
            m[j] = 0.5 * nm[j] + 0.5 * m[j];
            l[j] = 0.5 * nl[j] + 0.5 * l[j];
            r[j] = 0.5 * nr[j] + 0.5 * r[j];
        }
        if err < tol {
            break;
        }
    }
    (m, l, r)
}
/// 16 pi^2 V_CJT
fn energy(g: &Grid, ker: &Ker, m: &[f64], l: &[f64], r: &[f64]) -> f64 {
    let s: Vec<(f64, f64, f64)> = (0..N).map(|j| smat(m[j], l[j], r[j], g.k2[j])).collect();
    let mut v = 0.0;
    for j in 0..N {
        let k2 = g.k2[j];
        let (mm, ll, rr) = (m[j], l[j], r[j]);
        let tr2 = ll * ll + rr * rr + 2.0 * mm * mm;
        let det = ll * rr - mm * mm;
        let trln = ((k2 * k2 + k2 * tr2 + det * det) / (k2 * k2)).ln();
        v += g.w[j] * k2 * (-2.0 * trln + 4.0 * (ll * s[j].0 + 2.0 * mm * s[j].1 + rr * s[j].2));
    }
    let km = matvec(&ker.m, &s.iter().map(|x| x.1).collect::<Vec<_>>());
    let kl = matvec(&ker.l, &s.iter().map(|x| x.0).collect::<Vec<_>>());
    let kr = matvec(&ker.r, &s.iter().map(|x| x.2).collect::<Vec<_>>());
    for i in 0..N {
        v -= 2.0 * g.w[i] * g.k2[i] * (s[i].0 * kl[i] + 2.0 * s[i].1 * km[i] + s[i].2 * kr[i]);
    }
    v
}
const STARTS: [(f64, f64, f64); 7] =
    [(0.3, 0.0, 0.0), (0.0, 0.3, 0.3), (0.0, 0.3, -0.3), (0.3, 0.3, 0.3), (0.3, 0.3, -0.3), (0.2, 0.1, 0.1), (0.2, 0.1, -0.1)];
/// all solutions from the seven starts, as (V, M(0), DL(0), DR(0)), lowest V first
fn allsol(g: &Grid, kg: f64, kd: f64, lam: f64, mz2: f64, landau: bool) -> Vec<(f64, f64, f64, f64)> {
    let ker = setup(g, kg, kd, lam, mz2, landau);
    let mut out: Vec<(f64, f64, f64, f64)> = STARTS
        .iter()
        .map(|&st| {
            let (m, l, r) = solve(g, &ker, st, 2000, 1e-10);
            (energy(g, &ker, &m, &l, &r), m[0], l[0], r[0])
        })
        .collect();
    out.sort_by(|a, b| a.partial_cmp(b).expect("finite energies"));
    out
}
fn on(x: f64) -> bool {
    x.abs() > 1e-4
}

// ---------------------------------------------------------------- Grassmann algebra
type C = (f64, f64);
type Poly = HashMap<Vec<u8>, C>;
fn cmul(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn clean(p: Poly) -> Poly {
    p.into_iter().filter(|(_, v)| v.0.abs() > 1e-15 || v.1.abs() > 1e-15).collect()
}
fn pmul(a: &Poly, b: &Poly) -> Poly {
    let mut out: Poly = HashMap::new();
    for (ka, va) in a.iter() {
        for (kb, vb) in b.iter() {
            if ka.iter().any(|x| kb.contains(x)) {
                continue;
            }
            let mut seq: Vec<u8> = ka.iter().chain(kb.iter()).cloned().collect();
            let mut sgn = 1.0;
            let n = seq.len();
            for i in 0..n {
                for j in 0..n - 1 - i {
                    if seq[j] > seq[j + 1] {
                        seq.swap(j, j + 1);
                        sgn = -sgn;
                    }
                }
            }
            let v = cmul(*va, *vb);
            let e = out.entry(seq).or_insert((0.0, 0.0));
            e.0 += sgn * v.0;
            e.1 += sgn * v.1;
        }
    }
    clean(out)
}
fn padd(a: &Poly, b: &Poly, c: C) -> Poly {
    let mut out = a.clone();
    for (k, v) in b.iter() {
        let cv = cmul(c, *v);
        let e = out.entry(k.clone()).or_insert((0.0, 0.0));
        e.0 += cv.0;
        e.1 += cv.1;
    }
    clean(out)
}
fn gen(n: u8) -> Poly {
    let mut p = HashMap::new();
    p.insert(vec![n], (1.0, 0.0));
    p
}
fn psi(n: u8) -> Poly {
    gen(n)
}
fn dag(n: u8) -> Poly {
    gen(4 + n)
}
type M2 = [[C; 2]; 2];
fn bil(upper: &M2, lower: &M2) -> Poly {
    let mut out: Poly = HashMap::new();
    for a in 0..4u8 {
        for b in 0..4u8 {
            let v = if a < 2 && b < 2 {
                upper[a as usize][b as usize]
            } else if a >= 2 && b >= 2 {
                lower[(a - 2) as usize][(b - 2) as usize]
            } else {
                (0.0, 0.0)
            };
            if v != (0.0, 0.0) {
                out = padd(&out, &pmul(&dag(a), &psi(b)), v);
            }
        }
    }
    out
}
fn neg(m: &M2) -> M2 {
    let mut r = *m;
    for i in 0..2 {
        for j in 0..2 {
            r[i][j] = (-m[i][j].0, -m[i][j].1);
        }
    }
    r
}
fn sq(j: &[Poly]) -> Poly {
    let eta = [1.0, -1.0, -1.0, -1.0];
    let mut out: Poly = HashMap::new();
    for mu in 0..4 {
        out = padd(&out, &pmul(&j[mu], &j[mu]), (eta[mu], 0.0));
    }
    out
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

    // ------------------------------------------------ OC
    let a = allsol(&g, 1.05, 0.5, 0.0, 0.0, false)[0].1;
    let b = allsol(&g, 0.95, 0.5, 0.0, 0.0, false)[0].1;
    check("OC01", on(a) && !on(b), format!("Dirac gap M(0) at kG 1.05: {:.4}, at 0.95: {:.2e}", a, b));
    let boundary = |mz2: f64, landau: bool, kd0: f64| -> (bool, String) {
        let mut seq: Vec<&str> = Vec::new();
        let mut okmix = true;
        for i in 0..13 {
            let kd = kd0 + 0.02 * i as f64;
            let s = allsol(&g, 1.2, kd, 0.05, mz2, landau);
            let (v, m, l, r) = s[0];
            seq.push(if on(m) && !on(l) && !on(r) {
                "M"
            } else if on(l) && on(r) && !on(m) {
                "LR"
            } else {
                "?"
            });
            okmix &= s.iter().filter(|x| on(x.1) && (on(x.2) || on(x.3))).all(|x| x.0 > v + 1e-9);
        }
        let k = seq.iter().position(|t| *t == "LR");
        let ok = match k {
            Some(k) => k > 0 && seq[..k].iter().all(|t| *t == "M") && seq[k..].iter().all(|t| *t == "LR") && okmix,
            None => false,
        };
        let kk = k.map_or(-1.0, |k| k as f64);
        let phases: String = seq.iter().map(|t| &t[..1]).collect();
        let gauge = if landau { "Landau" } else { "Feynman" };
        (ok, format!("{} boundary at kD {:.2}, phases {}, mixed points higher: {}", gauge, kd0 + 0.02 * kk, phases, okmix))
    };
    let (okf, wf) = boundary(0.0, false, 1.30);
    let (okl, wl) = boundary(0.0, true, 1.30);
    check("OC02", okf && okl, format!("{}; {}", wf, wl));
    let (okf, wf) = boundary(0.04, false, 1.26);
    let (okl, wl) = boundary(0.04, true, 1.26);
    check("OC03", okf && okl, format!("{}; {}", wf, wl));
    let (_, m, l, r) = allsol(&g, 0.0, 1.3, 0.25, 0.0, false)[0];
    check("OC04", !on(m) && !on(l) && on(r), format!("vacuum M {:.4} L {:.4} R {:.4}", m, l, r));

    // ------------------------------------------------ OJ
    let one: C = (1.0, 0.0);
    let z: C = (0.0, 0.0);
    let s0: M2 = [[one, z], [z, one]];
    let s1: M2 = [[z, one], [one, z]];
    let s2: M2 = [[z, (0.0, -1.0)], [(0.0, 1.0), z]];
    let s3: M2 = [[one, z], [z, (-1.0, 0.0)]];
    let sig = [s0, s1, s2, s3];
    let sigb = [s0, neg(&s1), neg(&s2), neg(&s3)];
    let jv: Vec<Poly> = (0..4).map(|mu| bil(&sigb[mu], &sig[mu])).collect();
    let j5: Vec<Poly> = (0..4).map(|mu| bil(&neg(&sigb[mu]), &sig[mu])).collect();
    let mone: C = (-1.0, 0.0);
    let dl = padd(&pmul(&psi(0), &psi(1)), &pmul(&psi(1), &psi(0)), mone);
    let dr = padd(&pmul(&psi(2), &psi(3)), &pmul(&psi(3), &psi(2)), mone);
    let dld = padd(&pmul(&dag(1), &dag(0)), &pmul(&dag(0), &dag(1)), mone);
    let drd = padd(&pmul(&dag(3), &dag(2)), &pmul(&dag(2), &dag(3)), mone);
    let mut phi: Poly = HashMap::new();
    let mut phid: Poly = HashMap::new();
    for a in 0..2u8 {
        phi = padd(&phi, &pmul(&dag(2 + a), &psi(a)), one);
        phid = padd(&phid, &pmul(&dag(a), &psi(2 + a)), one);
    }
    let cands = [pmul(&dld, &dl), pmul(&drd, &dr), pmul(&phid, &phi)];
    let decompose = |o: &Poly| -> (Vec<f64>, usize) {
        let mut coef = Vec::new();
        let mut rec: Poly = HashMap::new();
        for c in cands.iter() {
            // any monomial of the candidate fixes its coefficient; the candidates share no monomial
            let (k, v) = c.iter().next().expect("nonempty");
            let ov = *o.get(k).unwrap_or(&(0.0, 0.0));
            let den = v.0 * v.0 + v.1 * v.1;
            let q: C = ((ov.0 * v.0 + ov.1 * v.1) / den, (ov.1 * v.0 - ov.0 * v.1) / den);
            coef.push(q.0);
            rec = padd(&rec, c, q);
        }
        let resid = padd(o, &rec, (-1.0, 0.0));
        (coef, resid.values().filter(|v| v.0.abs() > 1e-12 || v.1.abs() > 1e-12).count())
    };
    let (fv, rv) = decompose(&sq(&jv));
    let (f5, r5) = decompose(&sq(&j5));
    let okj = fv.iter().zip([2.0, 2.0, -4.0].iter()).all(|(a, b)| (a - b).abs() < 1e-12)
        && f5.iter().zip([2.0, 2.0, 4.0].iter()).all(|(a, b)| (a - b).abs() < 1e-12)
        && rv == 0
        && r5 == 0;
    check(
        "OJ01",
        okj,
        format!("J.J -> (D_L^dag D_L, D_R^dag D_R, Phi^dag Phi) {:?}, J5.J5 -> {:?}, remainders {}, {}", fv, f5, rv, r5),
    );
    let ker = setup(&g, 1.3, 1.3, 0.0, 0.0, false);
    let (m1, l1, r1) = solve(&g, &ker, (0.3, 0.0, 0.0), 3000, 1e-11);
    let (m2, l2, r2) = solve(&g, &ker, (0.0, 0.3, 0.3), 3000, 1e-11);
    let (vp, vc) = (energy(&g, &ker, &m1, &l1, &r1), energy(&g, &ker, &m2, &l2, &r2));
    check("OJ02", (vp - vc).abs() < 1e-8 && vp < -1e-3, format!("V Phi-only {:.10}, V Cooper-only {:.10}", vp, vc));
    let mut ok3 = true;
    let mut bad = String::new();
    for landau in [false, true] {
        for lam in [0.02, 0.05, 0.1] {
            for k in [1.1, 1.3, 1.5] {
                let (_, m, l, r) = allsol(&g, k, k, lam, 0.0, landau)[0];
                let good = on(m) && !on(l) && !on(r);
                ok3 &= good;
                if !good {
                    bad.push_str(&format!(" ({},{},{})", landau, lam, k));
                }
            }
        }
    }
    check("OJ03", ok3, format!("Phi-only vacuum at all 18 points{}", bad));
    let mut ok4 = true;
    let mut vals = Vec::new();
    for landau in [false, true] {
        let (_, m, l, r) = allsol(&g, -1.3, 1.3, 0.05, 0.0, landau)[0];
        ok4 &= !on(m) && on(l) && on(r);
        vals.push(format!("({:.4}, {:.4}, {:.4})", m, l, r));
    }
    check("OJ04", ok4, format!("vacua (M, DL, DR) Feynman, Landau: {}", vals.join(", ")));

    let npass = out.iter().filter(|l| l.split_whitespace().nth(2) == Some("PASS")).count();
    let report = format!("One-field CJT phases and current-current terms, Rust\n{}\n{}/{} checks PASS\n", out.join("\n"), npass, out.len());
    fs::write(root.join("reports/onefield_cjt_rust.txt"), report).expect("write report");
    println!("{}/{}", npass, out.len());
}
