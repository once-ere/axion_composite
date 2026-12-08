//! ode_validate -- validation of the CVODE and IDA wrappers of the crate `odes` against exact solutions.
//!   OV01: damped harmonic oscillator y'' + 2 g y' + w^2 y = 0 (CVODE BDF)
//!   OV02: stiff linear system y1' = -1000 y1 + y2, y2' = -y2 (eigenvalues -1000 and -1; CVODE BDF)
//!   OV03: index-1 DAE  y1' = -y1 + y2, 0 = y2 - cos t (IDA, with IDACalcIC fixing the algebraic y2)
//!   OV04: the same oscillator as OV01 written as a DAE with an algebraic velocity: 0 = v - y' (IDA)
//! Writes reports/ode_validate_rust.txt.   Run: cargo run --release -p odes --bin ode_validate
use odes::{cv, ida};

fn osc(_t: f64, y: &[f64], yd: &mut [f64], p: &[f64]) {
    yd[0] = y[1];
    yd[1] = -2.0 * p[0] * y[1] - p[1] * p[1] * y[0];
}
fn stiff(_t: f64, y: &[f64], yd: &mut [f64], _p: &[f64]) {
    yd[0] = -1000.0 * y[0] + y[1];
    yd[1] = -y[1];
}
fn dae1(t: f64, y: &[f64], yp: &[f64], r: &mut [f64], _p: &[f64]) {
    r[0] = yp[0] + y[0] - y[1];
    r[1] = y[1] - t.cos();
}
fn dae_osc(_t: f64, y: &[f64], yp: &[f64], r: &mut [f64], p: &[f64]) {
    // y = (x, v): x' = v (differential), v' = -2 g v - w^2 x (differential)
    r[0] = yp[0] - y[1];
    r[1] = yp[1] + 2.0 * p[0] * y[1] + p[1] * p[1] * y[0];
}

fn main() {
    let mut lines = vec!["# ode_validate (pure Rust; SUNDIALS 7.8.0 port: CVODE BDF and IDA)".to_string()];
    let mut nf = 0;
    let mut chk = |id: &str, ok: bool, d: String, lines: &mut Vec<String>| {
        if !ok {
            nf += 1;
        }
        let l = format!("CHECK {} {}  {}", id, if ok { "PASS" } else { "FAIL" }, d);
        println!("{}", l);
        lines.push(l);
    };
    let (g, w) = (0.1, 2.0);
    let wd = (w * w - g * g as f64).sqrt();
    let touts: Vec<f64> = (1..=20).map(|i| 0.5 * i as f64).collect();
    let (ys, st) = cv::solve(osc, &[g, w], &[1.0, 0.0], 0.0, &touts, 1e-10, 1e-12, 100000).expect("cvode");
    let mut e: f64 = 0.0;
    for (i, &t) in touts.iter().enumerate() {
        let ex = (-g * t).exp() * ((wd * t).cos() + g / wd * (wd * t).sin());
        e = e.max((ys[i][0] - ex).abs());
    }
    chk("OV01-rs", e < 1e-7, format!("CVODE BDF, damped oscillator to t = 10: max error {:.2e} ({} steps)", e, st.nsteps), &mut lines);

    let touts2 = [0.01, 0.1, 1.0, 10.0];
    let (ys, st) = cv::solve(stiff, &[], &[1.0, 1.0], 0.0, &touts2, 1e-9, 1e-12, 100000).expect("cvode");
    let mut e2: f64 = 0.0;
    for (i, &t) in touts2.iter().enumerate() {
        let y2 = (-t).exp();
        let y1 = (1.0 - 1.0 / 999.0) * (-1000.0 * t).exp() + y2 / 999.0;
        e2 = e2.max((ys[i][0] - y1).abs()).max((ys[i][1] - y2).abs());
    }
    chk("OV02-rs", e2 < 1e-7 && st.nsteps < 2000, format!("CVODE BDF, stiff system (stiffness ratio 1000) to t = 10: max error {:.2e} in {} steps", e2, st.nsteps), &mut lines);

    // OV03: y1(0) = 1, y2(0) given wrong (0.3): IDACalcIC must set y2 = cos 0 = 1 and y1' = 0
    let (ys, st) = ida::solve(dae1, &[], &[1.0, 0.3], &[0.0, 0.0], &[true, false], true, 0.0, &touts, 1e-10, 1e-12, 100000).expect("ida");
    let mut e3: f64 = 0.0;
    for (i, &t) in touts.iter().enumerate() {
        let ex = 0.5 * (-t).exp() + 0.5 * (t.cos() + t.sin());
        e3 = e3.max((ys[i].0[0] - ex).abs()).max((ys[i].0[1] - t.cos()).abs());
    }
    chk("OV03-rs", e3 < 1e-7, format!("IDA with IDACalcIC, index-1 DAE to t = 10: max error {:.2e} ({} steps)", e3, st.nsteps), &mut lines);

    let (ys, st) = ida::solve(dae_osc, &[g, w], &[1.0, 0.0], &[0.0, -w * w], &[true, true], false, 0.0, &touts, 1e-10, 1e-12, 100000).expect("ida");
    let mut e4: f64 = 0.0;
    for (i, &t) in touts.iter().enumerate() {
        let ex = (-g * t).exp() * ((wd * t).cos() + g / wd * (wd * t).sin());
        e4 = e4.max((ys[i].0[0] - ex).abs());
    }
    chk("OV04-rs", e4 < 1e-7, format!("IDA, damped oscillator as an implicit system to t = 10: max error {:.2e} ({} steps)", e4, st.nsteps), &mut lines);
    lines.push(format!("# SUMMARY {} FAIL", nf));
    let root = format!("{}/../../..", env!("CARGO_MANIFEST_DIR"));
    std::fs::write(format!("{}/reports/ode_validate_rust.txt", root), lines.join("\n") + "\n").expect("write");
}
