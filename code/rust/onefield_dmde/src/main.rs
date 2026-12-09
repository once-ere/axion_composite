//! Stage 4, revision 9: dark matter and dark energy of the one-field superfluid (set C), in Rust.
//!
//! The same checks DM01-DM06 as code/python/onefield_dmde.py and code/wolfram/onefield_dmde.wl, computed
//! independently; the report is reports/onefield_dmde_rust.txt.
//!
//!   DM01  misalignment factor C(theta_i): harmonic limit Gamma(5/4)^2 sqrt(2)/pi, and C(1)
//!   DM02  axion dark matter at theta_i = 1: f_a, Lambda_UV, g6, M6 at four axion masses
//!   DM03  Lambda_UV <= M_Pl above the Lyman-alpha bound; least theta_i at that bound
//!   DM04  vacuum energy: sign and size relative to rho_DE
//!   DM05  axion as dark energy: least m_a/H0 and the hilltop eta parameter
//!   DM06  hilltop starts that give Omega_DE today and their w0; the largest m_a/H0 with w0 <= -0.9
//!
//! Integrator: adaptive embedded Dormand-Prince 5(4) with error control (never the classical fourth-order method).
//! Units: GeV unless stated; DM05 and DM06 in units H0 = 1 and reduced Planck mass = 1.

use std::f64::consts::PI;
use std::fs;
use std::path::PathBuf;

const MPL: f64 = 2.435e18;
const HH: f64 = 0.674;
const HBARC: f64 = 1.97326980e-14;
const OM: f64 = 0.315;
const NEFF_SM: f64 = 3.044;
const M_LYA: f64 = 2e-20;
const STEPS: [(f64, f64); 7] =
    [(3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75)];

struct Cosmo {
    rhoc_h2: f64,
    s0: f64,
    omr: f64,
    ode: f64,
    rho_de: f64,
}

fn cosmo() -> Cosmo {
    let rhoc_h2 = 1.05375e-5 * HBARC.powi(3);
    let s0 = 2891.2 * HBARC.powi(3);
    let t0: f64 = 8.617333262e-14 * 2.7255;
    let omr = PI * PI / 15.0 * t0.powi(4) * (1.0 + 7.0 / 8.0 * (4.0f64 / 11.0).powf(4.0 / 3.0) * NEFF_SM)
        / (rhoc_h2 * HH * HH);
    let ode = 1.0 - OM - omr;
    Cosmo { rhoc_h2, s0, omr, ode, rho_de: ode * rhoc_h2 * HH * HH }
}

fn gstar_both(t: f64) -> (f64, f64) {
    let (mut g, mut gs) = (3.36, 3.91);
    let mut prev = (3.36, 3.91);
    for &(tt, gv) in STEPS.iter() {
        let w = 0.5 * (1.0 + ((t / tt).ln() / 0.25).tanh());
        g += w * (gv - prev.0);
        gs += w * (gv - prev.1);
        prev = (gv, gv);
    }
    (g, gs)
}

/// Lanczos approximation of the gamma function (g = 7, nine coefficients), for x > 0.5.
fn gamma(x: f64) -> f64 {
    let c = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let x = x - 1.0;
    let mut a = c[0];
    let t = x + 7.5;
    for (i, ci) in c.iter().enumerate().skip(1) {
        a += ci / (x + i as f64);
    }
    (2.0 * PI).sqrt() * t.powf(x + 0.5) * (-t).exp() * a
}

// ---------------------------------------------------------------- integrator
const CC: [f64; 7] = [0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0];
const B5: [f64; 7] = [35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0, 0.0];
const B4: [f64; 7] =
    [5179.0 / 57600.0, 0.0, 7571.0 / 16695.0, 393.0 / 640.0, -92097.0 / 339200.0, 187.0 / 2100.0, 1.0 / 40.0];

fn a_coef(i: usize) -> &'static [f64] {
    const A: [&[f64]; 7] = [
        &[],
        &[1.0 / 5.0],
        &[3.0 / 40.0, 9.0 / 40.0],
        &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0],
        &[19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0],
        &[9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0],
        &[35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0],
    ];
    A[i]
}

/// Adaptive Dormand-Prince 5(4) for a system of two equations; hook(x_old, y_old, x_new, y_new) after each accepted step.
fn dopri<F, H>(f: F, x0: f64, x1: f64, y0: [f64; 2], rtol: f64, atol: f64, mut hook: H) -> [f64; 2]
where
    F: Fn(f64, &[f64; 2]) -> [f64; 2],
    H: FnMut(f64, &[f64; 2], f64, &[f64; 2]),
{
    let (mut x, mut y, mut h) = (x0, y0, (x1 - x0) * 1e-6);
    while x < x1 {
        h = h.min(x1 - x);
        let mut k = [[0.0f64; 2]; 7];
        for i in 0..7 {
            let ai = a_coef(i);
            let mut yi = y;
            for j in 0..2 {
                yi[j] += h * ai.iter().enumerate().map(|(m, a)| a * k[m][j]).sum::<f64>();
            }
            k[i] = f(x + CC[i] * h, &yi);
        }
        let mut y5 = y;
        let mut y4 = y;
        for j in 0..2 {
            y5[j] += h * (0..7).map(|m| B5[m] * k[m][j]).sum::<f64>();
            y4[j] += h * (0..7).map(|m| B4[m] * k[m][j]).sum::<f64>();
        }
        let err = (0..2)
            .map(|j| (y5[j] - y4[j]).abs() / (atol + rtol * y[j].abs().max(y5[j].abs())))
            .fold(0.0f64, f64::max);
        if err <= 1.0 {
            hook(x, &y, x + h, &y5);
            x += h;
            y = y5;
        }
        h *= 5.0f64.min(0.2f64.max(0.9 * (err + 1e-300).powf(-0.2)));
    }
    y
}

// ---------------------------------------------------------------- DM01
fn c_mis(th: f64) -> f64 {
    let x0 = 1e-3;
    let c = -th.sin() / 5.0;
    let y0 = [th + c * x0 * x0, 2.0 * c * x0];
    let f = |x: f64, y: &[f64; 2]| [y[1], -1.5 / x * y[1] - y[0].sin()];
    let g = |x: f64, y: &[f64; 2]| (0.5 * y[1] * y[1] + 1.0 - y[0].cos()) * x.powf(1.5);
    let y300 = dopri(f, x0, 300.0, y0, 1e-11, 1e-13, |_, _, _, _| {});
    let mut acc = 0.0;
    dopri(f, 300.0, 400.0, y300, 1e-11, 1e-13, |xa, ya, xb, yb| {
        if xa >= 300.0 {
            acc += 0.5 * (g(xa, ya) + g(xb, yb)) * (xb - xa);
        }
    });
    acc / 100.0
}

// ---------------------------------------------------------------- DM02
fn t_osc(ma: f64) -> f64 {
    let mut t = (ma * MPL).sqrt();
    for _ in 0..60 {
        let (g, _) = gstar_both(t);
        t = (ma * MPL / (PI * PI * g / 90.0).sqrt()).sqrt();
    }
    t
}

fn omega(cs: &Cosmo, ma: f64, f: f64, c: f64) -> f64 {
    let (g, gs) = gstar_both(t_osc(ma));
    let a = 2.0 * (PI * PI * g / 90.0).sqrt();
    let nos = f * f * c * ma.powf(-0.5) * MPL.powf(-1.5) * a.powf(1.5) / (2.0 * PI * PI / 45.0 * gs);
    ma * nos * cs.s0 / cs.rhoc_h2
}

fn f_req(cs: &Cosmo, ma_ev: f64, c: f64) -> f64 {
    (0.120 / omega(cs, ma_ev * 1e-9, 1.0, c)).sqrt()
}

// ---------------------------------------------------------------- DM06
fn evolve(cs: &Cosmo, r: f64, leps: f64, f: f64) -> (f64, f64) {
    let m2 = r * r;
    let (rm, rr) = (3.0 * OM, 3.0 * cs.omr);
    let hub = |n: f64, d: f64, u: f64| {
        let a = n.exp();
        (rm / a.powi(3) + rr / a.powi(4) + f * f * m2 * (1.0 + d.cos())) / (3.0 - f * f * u * u / 2.0)
    };
    let rhs = |n: f64, y: &[f64; 2]| {
        let (d, u) = (y[0], y[1]);
        let h2 = hub(n, d, u);
        let a = n.exp();
        let hp = -(rm / a.powi(3) + 4.0 / 3.0 * rr / a.powi(4) + f * f * h2 * u * u) / (2.0 * h2);
        [u, -(3.0 + hp) * u + m2 / h2 * d.sin()]
    };
    let y = dopri(rhs, (1e-6f64).ln(), 0.0, [10f64.powf(leps), 0.0], 1e-10, 1e-300, |_, _, _, _| {});
    let h2 = hub(0.0, y[0], y[1]);
    let kin = 0.5 * f * f * h2 * y[1] * y[1];
    let v = f * f * m2 * (1.0 + y[0].cos());
    ((kin + v) / 3.0, (kin - v) / (kin + v))
}

fn roots(cs: &Cosmo, r: f64, f: f64, lo: f64, hi: f64, n: usize) -> Vec<(f64, f64, f64)> {
    let mut out = Vec::new();
    let mut prev: Option<(f64, f64)> = None;
    for i in 0..=n {
        let le = lo + (hi - lo) * i as f64 / n as f64;
        let om = evolve(cs, r, le, f).0;
        if let Some((ple, pom)) = prev {
            if (pom - cs.ode) * (om - cs.ode) < 0.0 {
                let (mut a, mut b, fa) = (ple, le, pom - cs.ode);
                for _ in 0..40 {
                    let mid = 0.5 * (a + b);
                    if (evolve(cs, r, mid, f).0 - cs.ode) * fa > 0.0 {
                        a = mid;
                    } else {
                        b = mid;
                    }
                }
                let le0 = 0.5 * (a + b);
                let (o, w) = evolve(cs, r, le0, f);
                out.push((le0, o, w));
            }
        }
        prev = Some((le, om));
    }
    out
}

fn main() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let table = fs::read_to_string(root.join("reports/onefield_superfluid_table.txt")).expect("superfluid table");
    let row: Vec<f64> = table
        .lines()
        .skip(1)
        .map(|l| l.split_whitespace().collect::<Vec<_>>())
        .find(|p| p.len() > 2 && p[0] == "CJT" && p[1] == "Feynman")
        .expect("CJT Feynman row")[2..]
        .iter()
        .map(|s| s.parse::<f64>().expect("number"))
        .collect();
    let (dl, mz, fa_l, ma2g6, vmin, lp) = (row[0], row[2], row[5], row[8], row[9], row[10]);
    let cs = cosmo();
    let mut out: Vec<String> = Vec::new();
    let mut check = |id: &str, ok: bool, msg: String| {
        let line = format!("CHECK {} {}  {}", id, if ok { "PASS" } else { "FAIL" }, msg);
        println!("{}", line);
        out.push(line);
    };

    // DM01
    let ch = gamma(1.25).powi(2) * 2f64.sqrt() / PI;
    let c_small = c_mis(0.01) / 1e-4;
    let c1 = c_mis(1.0);
    check(
        "DM01",
        (c_small / ch - 1.0).abs() < 2e-3 && 0.35 < c1 && c1 < 0.45,
        format!("C(0.01)/0.01^2 = {:.5}, harmonic Gamma(5/4)^2 sqrt2/pi = {:.5}; C(1) = {:.5}", c_small, ch, c1),
    );

    // DM02
    let rows: Vec<(f64, f64, f64, f64)> = [2e-20, 1e-5, 1.0, 100.0]
        .iter()
        .map(|&m| {
            let fa = f_req(&cs, m, c1);
            let lam = fa / fa_l;
            let g6 = (m * 1e-9 / lam).powi(2) / ma2g6;
            (m, fa, lam, g6)
        })
        .collect();
    let ok2 = rows.iter().all(|r| r.1 < MPL && r.2 * r.3.powf(-0.2) > MPL) && rows[0].2 > rows[3].2;
    let txt: Vec<String> = rows
        .iter()
        .map(|r| {
            format!(
                "m_a = {:e} eV: f_a = {:.4e}, Lambda_UV = {:.4e}, g6 = {:.3e}, M_zeta = {:.3e}, Delta_L = {:.3e}, Lambda_P = {:.3e} GeV, M6 = {:.3e} M_Pl",
                r.0, r.1, r.2, r.3, mz * r.2, dl * r.2, lp * r.2, r.2 * r.3.powf(-0.2) / MPL
            )
        })
        .collect();
    check("DM02", ok2, format!("theta_i = 1, Omega h^2 = 0.120: {}", txt.join("; ")));

    // DM03
    let (mut lo, mut hi) = (M_LYA.log10(), 2.0);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if f_req(&cs, 10f64.powf(mid), c1) / fa_l > MPL {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let m_min = 10f64.powf(hi);
    let lam_lya = f_req(&cs, M_LYA, c1) / fa_l / MPL;
    let need_c = c1 * lam_lya * lam_lya;
    let (mut tlo, mut thi) = if need_c > c1 { (1.0, 3.0) } else { (0.0, 1.0) };
    for _ in 0..50 {
        let tm = 0.5 * (tlo + thi);
        if c_mis(tm) < need_c {
            tlo = tm;
        } else {
            thi = tm;
        }
    }
    check(
        "DM03",
        lam_lya < 1.0 && (m_min / M_LYA - 1.0).abs() < 1e-6 && thi > 0.0 && thi < 1.0,
        format!(
            "Lambda_UV(theta_i = 1) = {:.4} M_Pl at the Lyman-alpha bound and smaller above it (lower end {:.4e} eV); Lambda_UV <= M_Pl there needs theta_i >= {:.5}",
            lam_lya, m_min, thi
        ),
    );

    // DM04
    let czp = (2.0 - 4.0) / (16.0 * PI * PI);
    let ctot = czp + vmin;
    let ovs: Vec<String> = rows.iter().map(|r| format!("{:.3e}", ctot.abs() * r.2.powi(4) / cs.rho_de)).collect();
    check(
        "DM04",
        ctot < 0.0 && czp < 0.0 && vmin < 0.0,
        format!(
            "zero-point {:.6e} + condensation {:.6e} = {:.6e} Lambda_UV^4 < 0; rho_DE = {:.4e} GeV^4; |rho_vac|/rho_DE = {}",
            czp, vmin, ctot, cs.rho_de, ovs.join(", ")
        ),
    );

    // DM05
    let fmax = fa_l;
    let rmin = (1.5 * cs.ode).sqrt() / fmax;
    let eta = 1.0 / (2.0 * fmax * fmax);
    check(
        "DM05",
        rmin > 50.0 && eta > 1000.0,
        format!("Omega_DE = {:.5}; m_a/H0 >= {:.3}; |eta| >= {:.1}", cs.ode, rmin, eta),
    );

    // DM06
    let res: Vec<(f64, Vec<(f64, f64, f64)>)> =
        [57.6, 58.0, 60.0, 100.0].iter().map(|&r| (r, roots(&cs, r, fmax, -35.0, -5.0, 200))).collect();
    let (mut lo_r, mut hi_r) = (57.6, 58.0);
    for _ in 0..20 {
        let mid = 0.5 * (lo_r + hi_r);
        let rt = roots(&cs, mid, fmax, -30.0, -15.0, 30);
        if !rt.is_empty() && rt[0].2 <= -0.9 {
            lo_r = mid;
        } else {
            hi_r = mid;
        }
    }
    let ok6 = res.iter().all(|x| x.1.len() == 1 && (x.1[0].1 / cs.ode - 1.0).abs() < 1e-4) && rmin < lo_r && lo_r < 58.0;
    let txt6: Vec<String> = res
        .iter()
        .map(|x| match x.1.first() {
            Some(t) => format!("m_a/H0 = {}: log10 eps = {:.3}, w0 = {:.4}", x.0, t.0, t.2),
            None => format!("m_a/H0 = {}: no start found", x.0),
        })
        .collect();
    check("DM06", ok6, format!("{}; w0 <= -0.9 needs {:.3} <= m_a/H0 <= {:.3}", txt6.join("; "), rmin, lo_r));

    let npass = out.iter().filter(|l| l.split_whitespace().nth(2) == Some("PASS")).count();
    let report = format!(
        "Stage 4 revision 9, one-field set C (CJT, Feynman), Rust\n{}\n{}/{} checks PASS\n",
        out.join("\n"),
        npass,
        out.len()
    );
    fs::write(root.join("reports/onefield_dmde_rust.txt"), report).expect("write report");
    println!("{}/{}", npass, out.len());
}
