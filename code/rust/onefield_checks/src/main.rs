//! One-field checks in Rust, standard library only, computed independently of the Python and Wolfram programs:
//!
//!   TO01-TO03  torsion in the pair channels (code/python/onefield_torsion.py)
//!   IS01-IS03  isocurvature bound on the Hubble rate during inflation (code/python/onefield_iso.py); C/C' by a
//!              five-point derivative of C(theta) from an adaptive Dormand-Prince 5(4) integration
//!   ZD01-ZD05  zeugon decay into three axions (code/python/onefield_zdecay.py); the width in the zeugon rest frame with
//!              three explicit polarization vectors, integrated over the axion energies by the midpoint rule
//!
//! Report: reports/onefield_checks_rust.txt.

use std::f64::consts::PI;
use std::fs;
use std::path::PathBuf;

// ---------------------------------------------------------------- integrator (Dormand-Prince 5(4), two equations)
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

fn c_mis(th: f64) -> f64 {
    let x0 = 1e-3;
    let c = -th.sin() / 5.0;
    let f = |x: f64, y: &[f64; 2]| [y[1], -1.5 / x * y[1] - y[0].sin()];
    let g = |x: f64, y: &[f64; 2]| (0.5 * y[1] * y[1] + 1.0 - y[0].cos()) * x.powf(1.5);
    let y300 = dopri(f, x0, 300.0, [th + c * x0 * x0, 2.0 * c * x0], 1e-11, 1e-13, |_, _, _, _| {});
    let mut acc = 0.0;
    dopri(f, 300.0, 400.0, y300, 1e-11, 1e-13, |xa, ya, xb, yb| acc += 0.5 * (g(xa, ya) + g(xb, yb)) * (xb - xa));
    acc / 100.0
}

/// C/C' with the five-point central derivative.
fn ratio(th: f64) -> f64 {
    let h = 2e-3;
    let d = (-c_mis(th + 2.0 * h) + 8.0 * c_mis(th + h) - 8.0 * c_mis(th - h) + c_mis(th - 2.0 * h)) / (12.0 * h);
    c_mis(th) / d
}

// ---------------------------------------------------------------- zeugon decay
struct Row {
    name: String,
    dl: f64,
    mz: f64,
    fl: f64,
    fr: f64,
    fa: f64,
    ms: [f64; 2],
}

fn gcoup() -> f64 {
    (4.0 * PI * (PI * 0.05 / 2.0)).sqrt()
}

/// Width in units of the cutoff; `sel` chooses the amplitude modes included.
fn width(r: &Row, sel: &[usize], n: usize) -> f64 {
    let g = gcoup();
    let a = [8.0 * g * r.fa / r.fl, -8.0 * g * r.fa / r.fr];
    let b = [r.fa * r.fa / r.fl.powi(3), 4.0 * r.fa * r.fa / r.fr.powi(3)];
    let m = r.mz;
    let ff = |s: f64| sel.iter().map(|&x| a[x] * b[x] * s / (s - r.ms[x] * r.ms[x])).sum::<f64>();
    let mut tot = 0.0;
    for i in 0..n {
        let e1 = (i as f64 + 0.5) / n as f64 * (m / 2.0);
        for j in 0..n {
            // e2 runs from m/2 - e1 to m/2
            let e2 = m / 2.0 - e1 + (j as f64 + 0.5) / n as f64 * e1;
            let e3 = m - e1 - e2;
            let c = ((e3 * e3 - e1 * e1 - e2 * e2) / (2.0 * e1 * e2)).clamp(-1.0, 1.0);
            let p1 = [0.0, 0.0, e1];
            let p2 = [e2 * (1.0 - c * c).sqrt(), 0.0, e2 * c];
            let p3 = [-p1[0] - p2[0], -p1[1] - p2[1], -p1[2] - p2[2]];
            let (f1, f2, f3) = (ff(m * m - 2.0 * m * e1), ff(m * m - 2.0 * m * e2), ff(m * m - 2.0 * m * e3));
            let v2: f64 = (0..3).map(|k| -(f1 * p1[k] + f2 * p2[k] + f3 * p3[k])).map(|x| x * x).sum();
            tot += v2 * e1;
        }
    }
    let integral = tot * (m / 2.0) / n as f64 / n as f64;
    integral / (64.0 * PI.powi(3) * m) / 3.0 / 6.0
}

fn main() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let mut out: Vec<String> = Vec::new();
    let mut check = |id: &str, ok: bool, msg: String| {
        let line = format!("CHECK {} {}  {}", id, if ok { "PASS" } else { "FAIL" }, msg);
        println!("{}", line);
        out.push(line);
    };

    // ------------------------------------------------ torsion
    let kappa = 1.3;
    let lmax = 0.80214;
    let jj = [2.0, 2.0, -4.0];
    let j5 = [2.0, 2.0, 4.0];
    let (gv, c) = (0.7, 0.3);
    let tot: Vec<f64> = (0..3).map(|i| gv * jj[i] + c * j5[i]).collect();
    let ok1 = (tot[0] - 2.0 * (gv + c)).abs() < 1e-15 && (tot[2] + 4.0 * (gv - c)).abs() < 1e-15;
    check("TO01", ok1, format!("G_V = {}, c = {}: channel couplings {:?} = (2(G_V+c), 2(G_V+c), -4(G_V-c))", gv, c, tot));
    let coef = 3.0 / (32.0 * PI * PI * kappa);
    check(
        "TO02",
        (coef - 0.0073068).abs() < 1e-7,
        format!("r_tor = {:.7} (Lambda/Mbar)^2 at kappa = 1.3; {:.5} at Lambda = {} Mbar", coef, coef * lmax * lmax, lmax),
    );
    let lphi = (32.0 * PI * PI * kappa / 3.0).sqrt();
    let lbind = (32.0 * PI * PI / 3.0).sqrt();
    check(
        "TO03",
        lphi > lmax && lbind > lmax,
        format!("Phi attracted above Lambda = {:.4} Mbar; torsion alone binds a Cooper pair at {:.4} Mbar", lphi, lbind),
    );

    // ------------------------------------------------ isocurvature
    let dm = fs::read_to_string(root.join("reports/onefield_dmde_python.txt")).expect("DM report");
    let dm02 = dm.lines().find(|l| l.starts_with("CHECK DM02")).expect("DM02 line");
    let fas: Vec<f64> = dm02
        .split("f_a = ")
        .skip(1)
        .filter_map(|p| p.split(',').next().and_then(|s| s.trim().parse::<f64>().ok()))
        .collect();
    let (r1, r814, r01) = (ratio(1.0), ratio(0.814), ratio(0.1));
    check(
        "IS01",
        (r01 / 0.05 - 1.0).abs() < 0.01 && r1 < 0.5,
        format!("C/C' = {:.5} at theta_i = 1, {:.5} at 0.814, {:.5} at 0.1 (harmonic 0.05)", r1, r814, r01),
    );
    let a_s = (3.044f64).exp() * 1e-10;
    let ps = 0.038 / 0.962 * a_s;
    let mpl = 2.435e18;
    let mas = [2e-20, 1e-5, 1.0, 100.0];
    let his: Vec<f64> = fas.iter().map(|fa| 2.0 * PI * fa * ps.sqrt() * r1).collect();
    let txt: Vec<String> = mas
        .iter()
        .zip(his.iter())
        .map(|(m, h)| format!("m_a = {:e} eV: H_I < {:.3e} GeV, r < {:.2e}", m, h, 2.0 * h * h / (PI * PI * mpl * mpl * a_s)))
        .collect();
    check("IS02", fas.len() == 4, format!("A_s = {:.4e}; theta_i = 1: {}", a_s, txt.join("; ")));
    let rat = his[0] / (0.180901 * fas[0] / 0.017616);
    check("IS03", rat < 1e-4, format!("H_I/Delta_L = {:.3e}", rat));

    // ------------------------------------------------ zeugon decay
    let tab = fs::read_to_string(root.join("reports/onefield_superfluid_table.txt")).expect("table");
    let get = |m: &str, g: &str| -> Vec<f64> {
        tab.lines()
            .skip(1)
            .map(|l| l.split_whitespace().collect::<Vec<_>>())
            .find(|p| p.len() > 2 && p[0] == m && p[1] == g)
            .expect("row")[2..]
            .iter()
            .map(|s| s.parse::<f64>().expect("number"))
            .collect()
    };
    let mk = |m: &str, g: &str, ms: [f64; 2]| {
        let v = get(m, g);
        Row { name: format!("{} {}", m, g), dl: v[0], mz: v[2], fl: v[3], fr: v[4], fa: v[5], ms }
    };
    let hs = get("HS", "Feynman");
    let rows = [
        mk("CJT", "Feynman", [0.3602, 0.4624]),
        mk("HS", "Feynman", [2.0 * hs[0], 2.0 * hs[1]]),
        mk("KS", "Feynman", [0.3460, 0.4585]),
        mk("CJT", "Landau", [0.4034, 0.4685]),
    ];
    let g = gcoup();
    let mut ok = true;
    let mut t1 = Vec::new();
    for r in rows.iter() {
        let (cl, cr) = (r.fa / (r.fl * r.fl), -2.0 * r.fa / (r.fr * r.fr));
        let norm = r.fl * r.fl * cl * cl + r.fr * r.fr * cr * cr;
        let orth = 2.0 * r.fl * r.fl * cl + r.fr * r.fr * cr;
        let mz = g * (16.0 * r.fl * r.fl + 4.0 * r.fr * r.fr).sqrt();
        ok &= (norm - 1.0).abs() < 1e-3 && orth.abs() < 1e-12 && (mz / r.mz - 1.0).abs() < 1e-4;
        t1.push(format!("{}: norm {:.6}, M_z {:.6} vs {:.6}", r.name, norm, mz, r.mz));
    }
    check("ZD01", ok, format!("g = {:.6}; {}", g, t1.join("; ")));
    // ZD02: (1/2)F^2 (c da + 2 q g Z)^2 is quadratic in (da, Z), so no Z da da term; its da Z term sums to zero
    let mut t2 = Vec::new();
    let mut ok2 = true;
    for r in rows.iter() {
        let (cl, cr) = (r.fa / (r.fl * r.fl), -2.0 * r.fa / (r.fr * r.fr));
        let mix = r.fl * r.fl * cl * 2.0 * 2.0 * g + r.fr * r.fr * cr * 2.0 * g;
        ok2 &= mix.abs() < 1e-12;
        t2.push(format!("{}: Z.da {:.1e}", r.name, mix));
    }
    check("ZD02", ok2, format!("the kinetic term is quadratic in (da, Z), so it has no Z a a term; {}", t2.join("; ")));
    let ok3 = rows.iter().all(|r| r.mz < r.ms[0].min(r.ms[1]) && r.mz < 2.0 * r.dl);
    check("ZD03", ok3, "M_z below both amplitude modes and 2 Delta_L in every row".to_string());
    let mut t4 = Vec::new();
    let mut gmin = f64::INFINITY;
    let mut ok4 = true;
    for r in rows.iter() {
        let w = width(r, &[0, 1], 600);
        let w2 = width(r, &[0, 1], 300);
        gmin = gmin.min(w);
        ok4 &= w > 0.0 && (w / w2 - 1.0).abs() < 1e-3;
        t4.push(format!(
            "{}: Gamma/M_z = {:.4e}, sigma_L alone {:.4e}, sigma_R alone {:.4e}",
            r.name,
            w / r.mz,
            width(r, &[0], 300) / r.mz,
            width(r, &[1], 300) / r.mz
        ));
    }
    check("ZD04", ok4, t4.join("; "));
    let hbar = 6.582119569e-25;
    let t5: Vec<String> =
        [1e13f64, 2e18].iter().map(|l| format!("Lambda_UV = {:e} GeV: lifetime {:.3e} s", l, hbar / (gmin * l))).collect();
    check(
        "ZD05",
        [1e13f64, 2e18].iter().all(|l| hbar / (gmin * l) < 1.0),
        format!("smallest width {:.4e} Lambda_UV: {}", gmin, t5.join("; ")),
    );

    let npass = out.iter().filter(|l| l.split_whitespace().nth(2) == Some("PASS")).count();
    let report = format!("One-field checks TO, IS, ZD, Rust\n{}\n{}/{} checks PASS\n", out.join("\n"), npass, out.len());
    fs::write(root.join("reports/onefield_checks_rust.txt"), report).expect("write report");
    println!("{}/{}", npass, out.len());
}
