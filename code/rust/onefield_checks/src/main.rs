//! One-field checks in Rust, standard library only, computed independently of the Python and Wolfram programs:
//!
//!   TO01-TO03  torsion in the pair channels (code/python/onefield_torsion.py)
//!   IS01-IS03  isocurvature bound on the Hubble rate during inflation (code/python/onefield_iso.py); C/C' by a
//!              five-point derivative of C(theta) from an adaptive Dormand-Prince 5(4) integration
//!   SG01-SG02  decays of the amplitude modes into axions and zeugons
//!   RG01-RG04  graviton-exchange production of the heavy quasi-particles (code/python/onefield_gravprod.py)
//!   OF01-OF10  group theory of the one field (code/python/onefield_check.py)
//!   OP01-OP03  mean-field phases (code/python/onefield_phases.py)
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


// ---------------------------------------------------------------- graviton-exchange production (GP in Python)
type T4 = [[[[f64; 4]; 4]; 4]; 4];
type T2 = [[f64; 4]; 4];
const ETA: [f64; 4] = [1.0, -1.0, -1.0, -1.0];

fn mdot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    (0..4).map(|i| ETA[i] * a[i] * b[i]).sum()
}
fn ed(m: usize, n: usize) -> f64 {
    if m == n { ETA[m] } else { 0.0 }
}
fn zero4() -> T4 {
    [[[[0.0; 4]; 4]; 4]; 4]
}
/// sum over spins of T^{mn} T^{ab*} for a Dirac pair (all indices up)
fn ferm(p1: &[f64; 4], p2: &[f64; 4], m2: f64) -> T4 {
    let q: Vec<f64> = (0..4).map(|i| p1[i] - p2[i]).collect();
    let d = mdot(p1, p2);
    let mut w = [[0.0; 4]; 4];
    for m in 0..4 {
        for a in 0..4 {
            w[m][a] = 4.0 * (p1[m] * p2[a] + p1[a] * p2[m] - ed(m, a) * (d + m2));
        }
    }
    let mut t = zero4();
    for m in 0..4 {
        for n in 0..4 {
            for a in 0..4 {
                for b in 0..4 {
                    t[m][n][a][b] = (q[n] * q[b] * w[m][a] + q[n] * q[a] * w[m][b] + q[m] * q[b] * w[n][a]
                        + q[m] * q[a] * w[n][b])
                        / 16.0;
                }
            }
        }
    }
    t
}
fn ttilde2(t: &T2) -> T2 {
    let tr: f64 = (0..4).map(|m| ETA[m] * t[m][m]).sum();
    let mut r = *t;
    for m in 0..4 {
        r[m][m] -= 0.5 * ETA[m] * tr;
    }
    r
}
fn ttilde4(t: &T4) -> T4 {
    let mut r = *t;
    for a in 0..4 {
        for b in 0..4 {
            let tr: f64 = (0..4).map(|k| ETA[k] * t[k][k][a][b]).sum();
            for m in 0..4 {
                r[m][m][a][b] -= 0.5 * ETA[m] * tr;
            }
        }
    }
    let mut s = r;
    for m in 0..4 {
        for n in 0..4 {
            let tr: f64 = (0..4).map(|k| ETA[k] * r[m][n][k][k]).sum();
            for a in 0..4 {
                s[m][n][a][a] -= 0.5 * ETA[a] * tr;
            }
        }
    }
    s
}
fn add_outer(acc: &mut T4, t: &T2, c: f64) {
    for m in 0..4 {
        for n in 0..4 {
            for a in 0..4 {
                for b in 0..4 {
                    acc[m][n][a][b] += c * t[m][n] * t[a][b];
                }
            }
        }
    }
}
fn initial(e: f64) -> T4 {
    let k1 = [e, 0.0, 0.0, e];
    let k2 = [e, 0.0, 0.0, -e];
    let mut acc = zero4();
    let mut ts = [[0.0; 4]; 4];
    for m in 0..4 {
        for n in 0..4 {
            ts[m][n] = k1[m] * k2[n] + k2[m] * k1[n] - ed(m, n) * mdot(&k1, &k2);
        }
    }
    add_outer(&mut acc, &ttilde2(&ts), 4.0 * 0.5);
    let tf = ttilde4(&ferm(&k1, &k2, 0.0));
    for m in 0..4 {
        for n in 0..4 {
            for a in 0..4 {
                for b in 0..4 {
                    acc[m][n][a][b] += 22.5 * tf[m][n][a][b];
                }
            }
        }
    }
    let pols = [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]];
    for e1 in pols.iter() {
        for e2 in pols.iter() {
            let mut f1 = [[0.0; 4]; 4];
            let mut f2 = [[0.0; 4]; 4];
            for m in 0..4 {
                for n in 0..4 {
                    f1[m][n] = k1[m] * e1[n] - k1[n] * e1[m];
                    f2[m][n] = k2[m] * e2[n] - k2[n] * e2[m];
                }
            }
            let ff: f64 = (0..4).flat_map(|m| (0..4).map(move |a| (m, a))).map(|(m, a)| f1[m][a] * f2[m][a] * ETA[m] * ETA[a]).sum();
            let mut t = [[0.0; 4]; 4];
            for m in 0..4 {
                for n in 0..4 {
                    t[m][n] = (0..4).map(|a| (f1[m][a] * f2[n][a] + f2[m][a] * f1[n][a]) * ETA[a]).sum::<f64>() - 0.5 * ed(m, n) * ff;
                }
            }
            add_outer(&mut acc, &ttilde2(&t), 12.0 * 0.5);
        }
    }
    acc
}
fn contract(a: &T4, b: &T4) -> f64 {
    let mut s = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            for x in 0..4 {
                for y in 0..4 {
                    s += a[m][n][x][y] * b[m][n][x][y] * ETA[m] * ETA[n] * ETA[x] * ETA[y];
                }
            }
        }
    }
    s
}
/// sigma(s) for a Dirac final pair in units mass^2/Mbar^4, x = s/mass^2 (mass m2 = 1 or 0 with s = x)
fn sigma_hat(x: f64, m2: f64) -> f64 {
    // 8-point Gauss-Legendre in cos(theta), as in the Python program
    const GL: [(f64, f64); 8] = [
        (-0.9602898564975363, 0.1012285362903763),
        (-0.7966664774136267, 0.2223810344533745),
        (-0.5255324099163290, 0.3137066458778873),
        (-0.1834346424956498, 0.3626837833783620),
        (0.1834346424956498, 0.3626837833783620),
        (0.5255324099163290, 0.3137066458778873),
        (0.7966664774136267, 0.2223810344533745),
        (0.9602898564975363, 0.1012285362903763),
    ];
    let e = x.sqrt() / 2.0;
    let i0 = initial(e);
    let beta = (1.0 - 4.0 * m2 / x).sqrt();
    let pf = e * beta;
    let mut tot = 0.0;
    for &(c, w) in GL.iter() {
        let sn = (1.0 - c * c).sqrt();
        tot += w * contract(&i0, &ferm(&[e, pf * sn, 0.0, pf * c], &[e, -pf * sn, 0.0, -pf * c], m2));
    }
    tot / (x * x) / (2.0 * x) * beta / (32.0 * PI * PI) * 2.0 * PI
}
fn bessel_k1(z: f64) -> f64 {
    if z > 700.0 {
        return 0.0;
    }
    let umax = (1.0 + 745.0 / z).acosh();
    let n = ((umax / 0.01) as usize).max(100);
    let h = umax / n as f64;
    let mut s = 0.5 * (-z).exp();
    for i in 1..=n {
        let u = i as f64 * h;
        s += (-z * u.cosh()).exp() * u.cosh() * if i == n { 0.5 } else { 1.0 };
    }
    s * h
}
/// gamma for a Dirac final pair, units M^8/Mbar^4, at t = T/M; sigma tabulated on y = sqrt(s)/M
struct Rate {
    ys: Vec<f64>,
    gs: Vec<f64>,
}
impl Rate {
    fn new() -> Rate {
        let n = 300;
        let ys: Vec<f64> = (0..=n).map(|k| 2.0 + 400.0 * (k as f64 / n as f64).powi(3)).collect();
        let gs: Vec<f64> = ys.iter().map(|&y| if y <= 2.0 { 0.0 } else { sigma_hat(y * y, 1.0) }).collect();
        Rate { ys, gs }
    }
    fn sig(&self, y: f64) -> f64 {
        if y <= 2.0 {
            return 0.0;
        }
        let k = match self.ys.iter().position(|&v| v > y) {
            Some(k) => k,
            None => return *self.gs.last().unwrap_or(&0.0),
        };
        let (a, b) = (self.ys[k - 1], self.ys[k]);
        self.gs[k - 1] + (self.gs[k] - self.gs[k - 1]) * (y - a) / (b - a)
    }
    fn gamma(&self, t: f64) -> f64 {
        let ymax = 2.0 + (80.0 * t).min(400.0);
        let n = 800;
        let h = (ymax - 2.0) / n as f64;
        let mut s = 0.0;
        for i in 0..=n {
            let y = 2.0 + i as f64 * h;
            let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
            s += w * 2.0 * y.powi(4) * bessel_k1(y / t) * self.sig(y);
        }
        t / (32.0 * PI.powi(4)) * s * h / 3.0
    }
}

// ---------------------------------------------------------------- mean-field phases (code/python/onefield_phases.py)
fn ell(s: f64) -> f64 {
    if s <= 0.0 {
        return 0.0;
    }
    (1.0 - s * s) / 2.0 * s.ln_1p() + s / 2.0 + s * s / 2.0 * s.ln()
}
/// 16 pi^2 V(M, DL, DR, psi) with the zeugon exchange in the Fermi limit already in the couplings
fn vphase(x: &[f64; 4], kp: f64, kl: f64, kr: f64) -> f64 {
    let (m, dl, dr, psi) = (x[0], x[1], x[2], x[3]);
    let a = dl * dl + dr * dr + 2.0 * m * m;
    let det2 = dl * dl * dr * dr + m.powi(4) - 2.0 * dl * dr * m * m * psi.cos();
    let d = (a * a - 4.0 * det2).max(0.0).sqrt();
    2.0 * m * m / kp + dl * dl / kl + dr * dr / kr - (ell((a + d) / 2.0) + ell(((a - d) / 2.0).max(0.0)))
}
fn minimize_phase(kp: f64, kl: f64, kr: f64) -> (f64, [f64; 4]) {
    let mut best = (f64::INFINITY, [0.0; 4]);
    for psi in [0.0, PI] {
        for i in 0..=20 {
            for j in 0..=20 {
                for k in 0..=20 {
                    let x = [0.04 * i as f64, 0.04 * j as f64, 0.04 * k as f64, psi];
                    let v = vphase(&x, kp, kl, kr);
                    if v < best.0 {
                        best = (v, x);
                    }
                }
            }
        }
    }
    let (mut v, mut x) = best;
    let mut st = 0.02;
    while st > 1e-5 {
        let mut imp = false;
        for i in 0..3 {
            for sg in [1.0, -1.0] {
                let mut y = x;
                y[i] = (y[i] + sg * st).max(0.0);
                let w = vphase(&y, kp, kl, kr);
                if w < v - 1e-14 {
                    v = w;
                    x = y;
                    imp = true;
                }
            }
        }
        if !imp {
            st /= 2.0;
        }
    }
    (v, x)
}

// ---------------------------------------------------------------- group theory (code/python/onefield_check.py)
/// rank of a small integer matrix by fraction-free Gaussian elimination
fn irank(rows: &[[i64; 2]]) -> usize {
    let mut m: Vec<[i64; 2]> = rows.to_vec();
    let mut r = 0;
    for c in 0..2 {
        let p = match (r..m.len()).find(|&i| m[i][c] != 0) {
            Some(p) => p,
            None => continue,
        };
        m.swap(r, p);
        for i in 0..m.len() {
            if i != r && m[i][c] != 0 {
                let (a, b) = (m[r][c], m[i][c]);
                for k in 0..2 {
                    m[i][k] = a * m[i][k] - b * m[r][k];
                }
            }
        }
        r += 1;
    }
    r
}
/// rotations (aL, aR) in units of pi/12 that leave every pair field with (L, R) charges in `ch` unchanged
fn unbroken(ch: &[[i64; 2]]) -> Vec<(i64, i64)> {
    let mut v = Vec::new();
    for a in 0..24 {
        for b in 0..24 {
            if ch.iter().all(|c| (c[0] * a + c[1] * b).rem_euclid(24) == 0) {
                v.push((a, b));
            }
        }
    }
    v
}

/// inflaton-decay reheating (units Mbar = 1): one Majorana species of mass m, decay rate gam, H_I = hi.
/// gd(t) is the Dirac reaction rate in units M^8 at t = T/M, jf the radiation-era yield integral.
/// Returns (Y = n/s, T_peak, T_rh) with T_rh the temperature when rho_R first equals rho_phi.
fn reheat(m: f64, hi: f64, gam: f64, rtol: f64, gd: &dyn Fn(f64) -> f64, jf: &dyn Fn(f64) -> f64) -> (f64, f64, f64) {
    let gs = 106.75;
    let cr = PI * PI * gs / 30.0;
    let f = |n: f64, y: &[f64; 3]| -> [f64; 3] {
        let a = n.exp();
        let (ph, r) = (y[0].max(0.0), y[1].max(0.0));
        let h = ((ph / a.powi(3) + r / a.powi(4)) / 3.0).sqrt();
        let t = if r > 0.0 { (r / a.powi(4) / cr).powf(0.25) } else { 0.0 };
        let src = if t > 0.0 { m.powi(8) * gd(t / m) } else { 0.0 };
        [-gam / h * ph, gam / h * ph * a, a.powi(3) * src / h]
    };
    let (mut n, mut y, mut h) = (0.0f64, [3.0 * hi * hi, 0.0, 0.0], 1e-3f64);
    let (mut tpk, mut trh) = (0.0f64, -1.0f64);
    loop {
        let a = n.exp();
        let hub = ((y[0] / a.powi(3) + y[1] / a.powi(4)) / 3.0).sqrt();
        if gam / hub > 60.0 && trh > 0.0 {
            break;
        }
        let mut k = [[0.0f64; 3]; 7];
        for i in 0..7 {
            let ai = a_coef(i);
            let mut yi = y;
            for j in 0..3 {
                yi[j] += h * ai.iter().enumerate().map(|(q, c)| c * k[q][j]).sum::<f64>();
            }
            k[i] = f(n + CC[i] * h, &yi);
        }
        let mut y5 = y;
        let mut y4 = y;
        for j in 0..3 {
            y5[j] += h * (0..7).map(|q| B5[q] * k[q][j]).sum::<f64>();
            y4[j] += h * (0..7).map(|q| B4[q] * k[q][j]).sum::<f64>();
        }
        let err = (0..2)
            .filter(|&j| y5[j] != 0.0 || y[j] != 0.0)
            .map(|j| (y5[j] - y4[j]).abs() / (1e-300 + rtol * y[j].abs().max(y5[j].abs())))
            .fold(0.0f64, f64::max);
        if err <= 1.0 {
            let (n0, y0) = (n, y);
            n += h;
            y = y5;
            let a = n.exp();
            let tn = (y[1] / a.powi(4) / cr).powf(0.25);
            tpk = tpk.max(tn);
            if trh < 0.0 && y[1] / a >= y[0] {
                // interpolate ln(rho_R/rho_phi) and ln T linearly in N to the crossing
                let a0 = n0.exp();
                if y0[1] > 0.0 {
                    let t0 = (y0[1] / a0.powi(4) / cr).powf(0.25);
                    let (g0, g1) = ((y0[1] / a0 / y0[0]).ln(), (y[1] / a / y[0]).ln());
                    let w = g0 / (g0 - g1);
                    trh = (t0.ln() + w * (tn.ln() - t0.ln())).exp();
                } else {
                    trh = tn;
                }
            }
        }
        h = 0.02f64.min(h * 5.0f64.min(0.2f64.max(0.9 * (err + 1e-300).powf(-0.2))));
    }
    let a = n.exp();
    let tend = (y[1] / a.powi(4) / cr).powf(0.25);
    let s_end = 2.0 * PI * PI / 45.0 * gs * tend.powi(3);
    (y[2] / a.powi(3) / s_end + m.powi(3) * jf(tend / m), tpk, trh)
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


    // ------------------------------------------------ graviton-exchange production
    let py = fs::read_to_string(root.join("reports/onefield_gravprod_python.txt")).expect("GP report");
    let gp01 = py.lines().find(|l| l.starts_with("CHECK GP01")).expect("GP01");
    let pyv: Vec<f64> = gp01.rsplit("100: ").next().unwrap_or("").split(", ").filter_map(|x| x.trim().parse().ok()).collect();
    let rv: Vec<f64> = [5.0, 10.0, 100.0].iter().map(|&x| sigma_hat(x, 1.0)).collect();
    let rel = (0..3).map(|i| (rv[i] / pyv[i + 1] - 1.0).abs()).fold(0.0f64, f64::max);
    check("RG01", pyv.len() == 4 && rel < 1e-5, format!("sigma/(M^2/Mbar^4) at s/M^2 = 5, 10, 100: {:.6e}, {:.6e}, {:.6e}; largest relative difference from Python {:.1e} (Python prints six digits)", rv[0], rv[1], rv[2], rel));
    let a0 = sigma_hat(1.0, 0.0);
    let rate = Rate::new();
    let b10 = rate.gamma(10.0) / 1e8; // Majorana: 2 gamma_Maj = gamma_Dirac
    check("RG02", (b10 / (24.0 * a0 / PI.powi(4)) - 1.0).abs() < 0.02, format!("massless Dirac pair sigma = {:.6} s/Mbar^4, 24 a/pi^4 = {:.6}; Majorana rate 2 gamma at T = 10 M = {:.6} T^8/Mbar^4", a0, 24.0 * a0 / PI.powi(4), b10));
    // yield J(t) = int 2 gamma_Maj/(H T s) dT = int gamma_Dirac/(C t^5) dln t, cumulative in ln t
    let gstar = 106.75;
    let ch = (PI * PI * gstar / 90.0).sqrt() * (2.0 * PI * PI / 45.0) * gstar;
    let (l0, l1, nt) = ((0.02f64).ln(), (50.0f64).ln(), 600usize);
    let lts: Vec<f64> = (0..=nt).map(|i| l0 + (l1 - l0) * i as f64 / nt as f64).collect();
    let ft: Vec<f64> = lts.iter().map(|&lt| rate.gamma(lt.exp()) / (ch * (5.0 * lt).exp())).collect();
    let mut jc = vec![0.0];
    for i in 0..nt {
        let v = jc[i] + 0.5 * (ft[i] + ft[i + 1]) * (lts[i + 1] - lts[i]);
        jc.push(v);
    }
    let jf = |t: f64| -> f64 {
        let lt = t.ln();
        if lt <= l0 {
            return 0.0;
        }
        if lt >= l1 {
            return jc[nt];
        }
        let k = ((lt - l0) / (l1 - l0) * nt as f64) as usize;
        let w = (lt - lts[k]) / (lts[k + 1] - lts[k]);
        if jc[k] > 0.0 { (jc[k].ln() + w * (jc[k + 1].ln() - jc[k].ln())).exp() } else { jc[k] + w * (jc[k + 1] - jc[k]) }
    };
    let jt: Vec<String> = [0.5, 1.0, 2.0].iter().map(|&t| format!("{:.4e} at {}", jf(t), t)).collect();
    let mpl = 2.435e18;
    let s0rho = 2891.2 / 1.05375e-5;
    let (fa_l, dlc, drc) = (0.017616, 0.180901, 0.277806);
    let omega = |trh: f64, lam: f64| -> f64 { [dlc, drc].iter().map(|d| { let m = d * lam; m * (m / mpl).powi(3) * jf(trh / m) * s0rho }).sum() };
    let mut parts = Vec::new();
    let mut ok5 = true;
    for (i, fa) in fas.iter().enumerate() {
        let lam = fa / fa_l;
        let tmax = (90.0 / (PI * PI * gstar)).powf(0.25) * (mpl * his[i]).sqrt();
        let (mut a, mut b) = ((0.03 * dlc * lam).ln(), (3.0 * dlc * lam).ln());
        for _ in 0..40 {
            let mid = 0.5 * (a + b);
            if omega(mid.exp(), lam) > 0.0012 { b = mid } else { a = mid }
        }
        let om = omega(tmax, lam);
        ok5 &= om < 0.12;
        parts.push(format!("m_a = {:e} eV: T_max = {:.3e} GeV, Omega h^2 = {:.3e}, Omega h^2 <= 0.0012 needs T_rh <= {:.3e} GeV", mas[i], tmax, om, a.exp()));
    }
    check("RG03", ok5, format!("J = {}; {}", jt.join(", "), parts.join("; ")));
    // RG04: inflaton-decay reheating (GP07, GP08 in Python)
    let lft: Vec<f64> = ft.iter().map(|&v| if v > 0.0 { v.ln() } else { -745.0 }).collect();
    let beta_d = rate.gamma(10.0) / 1e8;
    let gd = |t: f64| -> f64 {
        let lt = t.ln();
        if lt <= l0 {
            return 0.0;
        }
        if lt >= l1 {
            return beta_d * t.powi(8);
        }
        let k = ((lt - l0) / (l1 - l0) * nt as f64) as usize;
        let w = (lt - lts[k]) / (lts[k + 1] - lts[k]);
        (lft[k] + w * (lft[k + 1] - lft[k])).exp() * ch * t.powi(5)
    };
    let lam1 = fas[2] / fa_l;
    let m1 = dlc * lam1 / mpl;
    let hi1 = his[2] / mpl;
    let gt = 1e-3 * hi1;
    let (ya, tpa, _) = reheat(m1, hi1, gt, 1e-8, &gd, &jf);
    let (yb, _, _) = reheat(m1, hi1, gt, 1e-10, &gd, &jf);
    let tpk_an = (0.4 * 3.0 * gt * hi1 * ((3.0f64 / 8.0).powf(0.6) - (3.0f64 / 8.0).powf(1.6)) / (PI * PI * gstar / 30.0)).powf(0.25);
    let om_rh = |gam: f64, lam: f64, hi: f64| -> (f64, f64) {
        let mut om = 0.0;
        let mut trh = 0.0;
        for (i, d) in [dlc, drc].iter().enumerate() {
            let (y, _, tr) = reheat(d * lam / mpl, hi, gam, 1e-9, &gd, &jf);
            om += d * lam * y * s0rho;
            if i == 0 {
                trh = tr * mpl;
            }
        }
        (om, trh)
    };
    let mut t6 = Vec::new();
    let mut ok6 = (ya / yb - 1.0).abs() < 1e-3 && (tpa / tpk_an - 1.0).abs() < 0.01;
    for i in 1..4 {
        let lam = fas[i] / fa_l;
        let hi = his[i] / mpl;
        let top = om_rh(hi, lam, hi).0;
        if top <= 0.0012 {
            t6.push(format!("m_a = {:e} eV: Omega h^2 = {:.3e} at Gamma_phi = H_I, no limit", mas[i], top));
            ok6 &= i != 2;
            continue;
        }
        let (mut lo, mut up) = ((1e-12 * hi).ln(), hi.ln());
        for _ in 0..30 {
            let mid = 0.5 * (lo + up);
            if om_rh(mid.exp(), lam, hi).0 > 0.0012 { up = mid } else { lo = mid }
        }
        let trh = om_rh(lo.exp(), lam, hi).1;
        ok6 &= i == 2;
        t6.push(format!("m_a = {:e} eV: Omega h^2 = {:.3e} at Gamma_phi = H_I; Omega h^2 <= 0.0012 needs Gamma_phi <= {:.3e} H_I, T_rh <= {:.3e} GeV", mas[i], top, lo.exp() / hi, trh));
    }
    check("RG04", ok6, format!("Gamma_phi = 1e-3 H_I at m_a = 1 eV: Y = {:.6e}, {:.6e} (two tolerances), peak {:.5} M (analytic {:.5} M); {}", ya, yb, tpa / m1, tpk_an / m1, t6.join("; ")));

    // SG01-SG02: decays of the amplitude modes (SD01-SD04 in Python)
    {
        let g = (2.0 * PI * PI * 0.05f64).sqrt();
        // method, Delta_L, Delta_R, M_zeta, F_L, F_R, f_a (reports/onefield_superfluid_table.txt), m_sigma L, R
        let rows: [(&str, [f64; 8]); 4] = [
            ("CJT Feynman", [0.180901, 0.277806, 0.157709, 0.033913, 0.041230, 0.017616, 0.360223, 0.462403]),
            ("HS Feynman", [0.196681, 0.282870, 0.157211, 0.033769, 0.041220, 0.017592, 2.0 * 0.196681, 2.0 * 0.282870]),
            ("KS Feynman", [0.206256, 0.285229, 0.160682, 0.034738, 0.041387, 0.017778, 0.345993, 0.458528]),
            ("CJT Landau", [0.216848, 0.285480, 0.168830, 0.037026, 0.041671, 0.018158, 0.403361, 0.468487]),
        ];
        let mdot = |a: &[f64; 4], b: &[f64; 4]| a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
        let pols = |e: f64, pz: f64, mm: f64| -> [[f64; 4]; 3] {
            [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [pz.abs() / mm, 0.0, 0.0, pz.signum() * e / mm]]
        };
        let mut parts = Vec::new();
        let (mut okf, mut gmin, mut gmax) = (true, 1e9f64, 0.0f64);
        let mut sumcf_ok = true;
        for (name, v) in rows.iter() {
            let [dl, dr, mz, fl, fr, fa, msl, msr] = *v;
            let sumcf = 4.0 * fl * 4.0 * g * g * fl + 4.0 * fr * g * g * fr;
            sumcf_ok &= (sumcf / (mz * mz) - 1.0).abs() < 1e-3;
            let mut txt = Vec::new();
            for (x, ff, c, q, m, d) in [("L", fl, fa / (fl * fl), 2.0, msl, dl), ("R", fr, -2.0 * fa / (fr * fr), 1.0, msr, dr)] {
                let (b, a, cc) = (ff * c * c, 4.0 * ff * c * q * g, 4.0 * ff * q * q * g * g);
                // explicit amplitudes, Gamma = S |M|^2 p/(8 pi m^2)
                let k = m / 2.0;
                let w_aa = 0.5 * (2.0 * b * mdot(&[k, 0.0, 0.0, k], &[k, 0.0, 0.0, -k])).powi(2) * k / (8.0 * PI * m * m);
                let p = (m * m - mz * mz) / (2.0 * m);
                let ka = [p, 0.0, 0.0, -p];
                let sa: f64 = pols((p * p + mz * mz).sqrt(), p, mz).iter().map(|e| mdot(e, &ka).powi(2)).sum();
                let w_za = a * a * sa * p / (8.0 * PI * m * m);
                let qz = (m * m / 4.0 - mz * mz).sqrt();
                let mut sz = 0.0;
                for e1 in pols(m / 2.0, qz, mz).iter() {
                    for e2 in pols(m / 2.0, -qz, mz).iter() {
                        sz += (2.0 * cc * mdot(e1, e2)).powi(2);
                    }
                }
                let w_zz = 0.5 * sz * qz / (8.0 * PI * m * m);
                // closed forms
                let c_aa = b * b * m.powi(3) / (32.0 * PI);
                let c_za = a * a * (m * m - mz * mz).powi(3) / (64.0 * PI * m.powi(3) * mz * mz);
                let c_zz = cc * cc / (8.0 * PI * m) * (1.0 - 4.0 * mz * mz / (m * m)).sqrt() * (2.0 + (m * m - 2.0 * mz * mz).powi(2) / (4.0 * mz.powi(4)));
                okf &= (w_aa / c_aa - 1.0).abs() < 1e-10 && (w_za / c_za - 1.0).abs() < 1e-10 && (w_zz / c_zz - 1.0).abs() < 1e-10;
                okf &= m <= 2.0 * d * (1.0 + 1e-9) && m > 2.0 * mz;
                let gm = (w_aa + w_za + w_zz) / m;
                gmin = gmin.min(gm);
                gmax = gmax.max(gm);
                txt.push(format!("sigma_{} Gamma/m = {:.4e}", x, gm));
            }
            parts.push(format!("{}: {}", name, txt.join(", ")));
        }
        check("SG01", okf && sumcf_ok, format!("closed widths = explicit polarization sums (aa, Z a, Z Z), sum_X C_X F_X = M_zeta^2 in every row, pair channel closed; {}", parts.join("; ")));
        // the Hubble rate after inflation never exceeds H_I < 2.6e-6 Delta_L (isocurvature bound); slowest mode: KS sigma_L
        let ratio_hi = gmin * 0.345993 / (2.6e-6 * 0.206256);
        check("SG02", gmin > 0.1 && ratio_hi > 1e4, format!("Gamma/m between {:.4} and {:.4}; the smallest width exceeds the largest Hubble rate after inflation, 2.6e-6 Delta_L, by {:.3e}: no relic", gmin, gmax, ratio_hi));
    }


    // ------------------------------------------------ mean-field phases
    let a = minimize_phase(0.9, 1e-9, 1e-9).1[0];
    let b = minimize_phase(1.2, 1e-9, 1e-9).1[0];
    check("OP01", a < 1e-3 && b > 0.1, format!("Dirac gap at kP 0.9: {:.4}, at 1.2: {:.4}", a, b));
    let (lamp, kg) = (0.05, 1.2);
    let mut nboth = 0;
    let mut at = std::collections::HashMap::new();
    for i in 0..26 {
        let kd = 1.40 + 0.01 * i as f64;
        let x = minimize_phase(kg + 2.0 * lamp, kd - 4.0 * lamp, kd - lamp).1;
        let on = (x[0] > 1e-3, x[1] > 1e-3, x[2] > 1e-3);
        if on.0 && on.1 && on.2 {
            nboth += 1;
        }
        at.insert(i, on);
    }
    check(
        "OP02",
        at[&1] == (true, false, false) && at[&2] == (false, true, true) && nboth == 0,
        format!("phase at 1.41 {:?}, at 1.42 {:?}, points with all three gaps: {}", at[&1], at[&2], nboth),
    );
    let (v1, v2) = (minimize_phase(1.5, 1.5, 1.5).0, minimize_phase(1.5, 1e-9, 1e-9).0);
    check("OP03", (v1 - v2).abs() < 1e-9, format!("V mixed {:.10}, V Dirac-only {:.10}", v1, v2));


    // ------------------------------------------------ group theory of the one field, exact integer arithmetic
    let (ql, qr) = (2i64, 1i64);
    let weyl = [ql, -qr];
    let (t3, t1) = (weyl.iter().map(|q| q * q * q).sum::<i64>(), weyl.iter().sum::<i64>());
    check("OF01", t3 == 7 && t1 == 1, format!("Tr Q^3 = {}, Tr Q = {}", t3, t1));
    let pairs: [(&str, [i64; 2]); 3] = [("Phi", [1, -1]), ("D_L", [2, 0]), ("D_R", [0, 2])];
    let z: Vec<i64> = pairs.iter().map(|(_, c)| c[0] * ql + c[1] * qr).collect();
    check("OF02", z == vec![1, 4, 2], format!("zeta charges Phi {}, D_L {}, D_R {}", z[0], z[1], z[2]));
    let all: Vec<[i64; 2]> = pairs.iter().map(|(_, c)| *c).collect();
    let (r1, r3) = (irank(&all[..1]), irank(&all));
    check("OF03", r1 == 1 && z[0] != 0 && r3 == 2, format!("rank with Phi alone {} (eaten by zeta, no physical Goldstone); rank with Phi, D_L, D_R {} (one eaten, one physical)", r1, r3));
    check("OF04", (ql * qr, -ql * ql, -qr * qr) == (2, -4, -1), format!("exchange factors Phi {}, D_L {}, D_R {}", ql * qr, -ql * ql, -qr * qr));
    let mut sols: Vec<(i64, i64)> = Vec::new();
    for a in -8..=8i64 {
        for b in -8..=8i64 {
            if a * ql + b * qr == 0 && a + b != 0 && (a.abs() + b.abs()) % 2 == 0 {
                sols.push((a, b));
            }
        }
    }
    let smallest = sols.iter().map(|(a, b)| a.abs() + b.abs()).min().unwrap_or(0);
    let small: Vec<&(i64, i64)> = sols.iter().filter(|(a, b)| a.abs() + b.abs() == smallest).collect();
    check("OF05", smallest == 6 && sols.contains(&(2, -4)) && ql - qr != 0, format!("smallest number-violating invariant has {} fields: {:?}", smallest, small));
    let op: Vec<i64> = (0..2).map(|i| -2 * all[0][i] + all[1][i] - all[2][i]).collect();
    check("OF06", op == vec![0, 0], format!("charges of conj(Phi)^2 D_L conj(D_R) under (L, R): {:?}", op));
    check("OF07", 2 * 1 - 1 * 1 == 1, "det [[2, 1], [1, 1]] = 1".to_string());
    let vv = [1i64, -1];
    let tr = (
        (0..2).map(|i| vv[i] * weyl[i] * weyl[i]).sum::<i64>(),
        (0..2).map(|i| vv[i] * vv[i] * weyl[i]).sum::<i64>(),
        vv.iter().map(|v| v * v * v).sum::<i64>(),
        vv.iter().sum::<i64>(),
    );
    check("OF08", tr == (3, 1, 0, 0), format!("Tr V Q^2, Tr V^2 Q, Tr V^3, Tr V = {:?}", tr));
    let k1 = unbroken(&all);
    check("OF09", k1 == vec![(0, 0), (12, 12)], format!("unbroken rotations (in units of pi/12): {:?}", k1));
    let k2 = unbroken(&all[1..]);
    check("OF10", irank(&all[1..]) == 2 && k2 == vec![(0, 0), (0, 12), (12, 0), (12, 12)], format!("Cooper phase: rank {}; unbroken rotations (units of pi/12): {:?}", irank(&all[1..]), k2));

    let npass = out.iter().filter(|l| l.split_whitespace().nth(2) == Some("PASS")).count();
    let report = format!("One-field checks TO, IS, ZD, RG, OP, OF, Rust\n{}\n{}/{} checks PASS\n", out.join("\n"), npass, out.len());
    fs::write(root.join("reports/onefield_checks_rust.txt"), report).expect("write report");
    println!("{}/{}", npass, out.len());
}
