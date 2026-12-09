//! channels -- PROJECT axion_composite: the competition of the pairing channels of two dark spinors
//! (Lorentz scalar against vector and tensor pairs) under the exchange of the zeugon.
//!
//! WHY THIS PROGRAM EXISTS
//!   The model wants the zeugon to bind the two dark-spinor species mho_1 (zeta charge +2) and mho_2 (charge -1)
//!   into a Lorentz-scalar (spin-zero) pair.  Whether the scalar pair is the pair that forms FIRST is a question
//!   of dynamics, not of wishes: the same zeugon exchange also attracts in vector (J1) and tensor (J2) channels.
//!   This program computes, with ONE kernel, the coupling at which pairing sets in for every channel with
//!   O(4) spin J = 0, 1, 2 (O(4) = the Euclidean form of the Lorentz group).  Channels with J >= 3 are NOT COMPUTED.
//!
//! THE EQUATION (Euclidean momenta; massless dark spinors; the cutoff Lambda_UV = 1 is the unit of momentum)
//!   With the charge-conjugate field mho_2c = C mhobar_2^T (zeta charge +1), the pair amplitude <mho_1 mho_2^T> is an
//!   off-diagonal self-energy Sigma(p) between mho_1 and mho_2c.  The zeugon couples mho_1 and mho_2c with the product
//!   of charges q_1 (-q_2) = 2 > 0, so the linearized ladder (rainbow) equation is the QED-like one
//!       Sigma(p) = e^2 Int d^4k/(2 pi)^4  gamma_mu [kslash Sigma(k) kslash / k^4] gamma_nu D_{mu nu}(p - k),
//!   e^2 = 2 g_zeta^2.  With lambda_zeta = e^2/(4 pi^2) and d^4k = pi^2 k^2 dk^2 x (angular average), the prefactor is
//!   lambda_zeta/4 Int dk^2 k^2 <...>.  Massive zeugon in a covariant gauge xi:
//!       D_{mu nu}(q) = [delta_{mu nu} - (1 - xi) q_mu q_nu / q^2] / (q^2 + M^2);
//!   xi = 1 Feynman gauge (the gauge of the condensation program `condensate`, whose scalar equation this reproduces),
//!   xi = 0 Landau gauge.  The ladder truncation depends on the gauge; both gauges are reported.
//!
//!   In each channel Sigma(p) = sum_i f_i(|p|) T_i(phat), T_i a list of covariant 4x4 structures built from the unit
//!   vector phat = p/|p| (for example J1-even: phat_nu * 1 and sigma_{nu rho} phat_rho, one matrix per free index nu).
//!   Projection: f_i = sum_l Ginv_{il} b_l with the Gram matrix G_{il} = sum_free tr(T_i^dagger T_l) (a constant).
//!   Kernel: K_{ij}(p,k) = < sum_free tr(T_i(phat)^dagger gamma_mu khat T_j(khat) khat gamma_nu) Dnum_{mu nu} > / (q^2+M^2),
//!   which is invariant under O(4); so p is put on the 4-axis, k in the (1,4) plane at angle psi to p, and the average
//!   over directions of k is Int_0^pi dpsi (2/pi) sin^2 psi.  With the numerator of the propagator split as
//!       q Y q = |p|^2 phat Y phat - |p||k| (phat Y khat + khat Y phat) + |k|^2 khat Y khat,  Y = khat T_j khat,
//!   the matrices F, Lpp, Lpk, Lkk are computed once per angle node and reused for every |p|, |k|.
//!   Discretized operator (grid in t = ln k^2, LogGrid of the crate):
//!       A[(i,a),(j,b)] = (1/4) wk2_b  sum_l Ginv_{il} <K_{lj}(p_a, k_b)>,
//!   a pair forms at the coupling lambda when 1 is an eigenvalue of lambda A, so the critical coupling of the channel
//!   is lambda_c = 1/mu_max, mu_max = the largest real eigenvalue of A.  The SMALLEST lambda_c wins: it is the leading
//!   pairing instability.  Scalar channel, Feynman gauge: A = wk2 <1/(q^2+M^2)>, the equation of `condensate`.
//!
//! CHECKS (each prints "CHECK <id> PASS|FAIL ..."):
//!   CH00 Euclidean Clifford algebra;  CH01 each structure list is complete (full three-sphere quadrature, residual of
//!   the projection);  CH02 the projected kernels are real;  CH03 each channel and its gamma5 partner are degenerate;
//!   CH04 the scalar channel reproduces the known massless ladder limits 1/4 (Feynman) and 1/3 (Landau);
//!   CH05 eigen-solver residual (inverse iteration);  CH06 which channel leads, per gauge and zeugon mass;
//!   CH07 normalization of the contact (four-fermion) operator;  CH08 which channel leads with contact AND zeugon for the
//!   benchmark sets A (kappa 0.9, lambda 0.15), R (0.45, 0.3), Z (0, 0.3) of the condensation program;
//!   CH09 the channels that the competition above does not contain, in the normal vacuum: (a) pairs of ONE species
//!   (mho_1 mho_1, mho_2 mho_2), whose zeugon operator is a NEGATIVE multiple of the operator A of the same channel, so
//!   that they can pair only through a negative real eigenvalue of A (see `leading_and_lowest`); (b) the mixed
//!   particle-antiparticle channels mhobar_2 Gamma mho_1, whose operator is -(lambda A + kappa A_contact); (c) the
//!   particle-antiparticle channels of one species other than the Dirac mass (the Dirac mass, channel J0-even, is the
//!   subject of the program `masschannel`), whose operator is +2 A (mho_1) or +A/2 (mho_2).  The check is that none of
//!   them is unstable at the couplings of set A, in either gauge and for every zeugon mass computed.  The contact term
//!   contains one field and one conjugate field of EACH species, so it scatters a mixed pair into a mixed pair only and
//!   has no matrix element between pairs of one species; in a particle-antiparticle channel of one species it enters
//!   only through its direct (Hartree) term, which needs a vector-current condensate and is absent in a
//!   Lorentz-invariant vacuum (statements about the form of the term, used here and not computed).
//!
//! NAMES (program -> document symbols): lambda -> lambda_zeta; M2 -> M_zeta^2; Sigma -> Delta_gap; e[mu] -> the Euclidean
//!   Dirac matrices gamma^E_mu built from the project's chiral basis gamma^mu_LL: gamma^E_4 = gamma^0_LL,
//!   gamma^E_j = -i gamma^j_LL (j = 1, 2, 3); g5 = gamma^E_1 gamma^E_2 gamma^E_3 gamma^E_4.
//!
//! OUTPUT: reports/channels_rust.txt; data/channels/critical_couplings.csv (channel,xi,M2,mu_max,lambda_c,
//!   im_of_leading,residual); data/channels/same_species.csv (channel,xi,M2,mu_min,lambda_c_11,lambda_c_22: the most
//!   negative real eigenvalue of A and the zeugon couplings at which mho_1 mho_1 and mho_2 mho_2 would pair);
//!   data/channels/operator_<channel>_xi1_M2_0.0064.csv and operator_<channel>_xi0_M2_0.0064.csv (dense A in the
//!   Feynman and the Landau gauge, for the Wolfram eigenvalues; not committed, regenerated by this program);
//!   data/channels/small_<channel>.csv (A on a small grid at xi = 0.3, M2 = 0.01, for the Python cross-check);
//!   data/channels/small_extremes.csv (operator,channel,xi,M2,mu_max,mu_min: largest and most negative real eigenvalue
//!   on the small grid of the zeugon operator A for (xi, M2) = (0.3, 0.01), (1, 0), (0, 0), and of the set-A operator
//!   0.15 A + 0.9 A_contact for (1, 0), (0, 0), for the Python cross-check of CH09); combined_sets.csv carries mu_min.
//! RUN:    cd code/rust && cargo run --release -p condensate --bin channels
#![allow(non_snake_case)]

#[path = "../num.rs"]
mod num;
use num::*;
use std::f64::consts::PI;
use std::fs;

const ZEROC: Cx = Cx::new(0.0, 0.0);
const ONEC: Cx = Cx::new(1.0, 0.0);

fn root() -> String {
    let here = std::env::current_dir().expect("cwd");
    let mut p = here.as_path();
    loop {
        if p.join("code").is_dir() && p.join("provenance").is_dir() {
            return p.to_string_lossy().to_string();
        }
        p = p.parent().expect("project root not found (run inside the project)");
    }
}

// ------------------------------------------------------------------ 4x4 complex algebra
type M4 = [[Cx; 4]; 4];
fn mz() -> M4 {
    [[ZEROC; 4]; 4]
}
fn mid() -> M4 {
    let mut a = mz();
    for i in 0..4 {
        a[i][i] = ONEC;
    }
    a
}
fn mm(a: &M4, b: &M4) -> M4 {
    let mut c = mz();
    for i in 0..4 {
        for k in 0..4 {
            let x = a[i][k];
            if x.re == 0.0 && x.im == 0.0 {
                continue;
            }
            for j in 0..4 {
                c[i][j] = c[i][j] + x * b[k][j];
            }
        }
    }
    c
}
fn madd(a: &M4, b: &M4) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = c[i][j] + b[i][j];
        }
    }
    c
}
fn mscr(a: &M4, s: f64) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = c[i][j].scale(s);
        }
    }
    c
}
/// tr(a^dagger b)
fn trdag(a: &M4, b: &M4) -> Cx {
    let mut s = ZEROC;
    for i in 0..4 {
        for j in 0..4 {
            s = s + a[i][j].conj() * b[i][j];
        }
    }
    s
}

/// Euclidean Dirac matrices e[0..3] = gamma^E_1..gamma^E_4, g5, and sig[m][n] = sigma_{mn} = (i/2)[gamma_m, gamma_n].
struct Gam {
    e: [M4; 4],
    g5: M4,
    sig: [[M4; 4]; 4],
}
fn gammas() -> Gam {
    let i1 = Cx::new(0.0, 1.0);
    let s0 = [[ONEC, ZEROC], [ZEROC, ONEC]];
    let s1 = [[ZEROC, ONEC], [ONEC, ZEROC]];
    let s2 = [[ZEROC, Cx::new(0.0, -1.0)], [i1, ZEROC]];
    let s3 = [[ONEC, ZEROC], [ZEROC, Cx::new(-1.0, 0.0)]];
    let sg = [s0, s1, s2, s3];
    // Minkowski chiral basis gamma^mu_LL = [[0, sigma^mu], [sigmabar^mu, 0]], sigmabar = (1, -sigma_j)
    let mut gm = [mz(); 4];
    for mu in 0..4 {
        for i in 0..2 {
            for j in 0..2 {
                gm[mu][i][j + 2] = sg[mu][i][j];
                gm[mu][i + 2][j] = if mu == 0 { sg[mu][i][j] } else { -sg[mu][i][j] };
            }
        }
    }
    let mut e = [mz(); 4];
    for j in 1..4 {
        let mut a = mz();
        for r in 0..4 {
            for c in 0..4 {
                a[r][c] = gm[j][r][c] * Cx::new(0.0, -1.0);
            }
        }
        e[j - 1] = a;
    }
    e[3] = gm[0];
    let g5 = mm(&mm(&e[0], &e[1]), &mm(&e[2], &e[3]));
    let mut sig = [[mz(); 4]; 4];
    for m in 0..4 {
        for n in 0..4 {
            let a = mm(&e[m], &e[n]);
            let b = mm(&e[n], &e[m]);
            for r in 0..4 {
                for c in 0..4 {
                    sig[m][n][r][c] = (a[r][c] - b[r][c]) * Cx::new(0.0, 0.5);
                }
            }
        }
    }
    Gam { e, g5, sig }
}
fn slash(g: &Gam, v: &[f64; 4]) -> M4 {
    let mut a = mz();
    for mu in 0..4 {
        a = madd(&a, &mscr(&g.e[mu], v[mu]));
    }
    a
}
fn eps4(v: [usize; 4]) -> f64 {
    for i in 0..4 {
        for j in i + 1..4 {
            if v[i] == v[j] {
                return 0.0;
            }
        }
    }
    let mut s = 1.0;
    let mut w = v;
    for i in 0..4 {
        for j in 0..3 - i {
            if w[j] > w[j + 1] {
                w.swap(j, j + 1);
                s = -s;
            }
        }
    }
    s
}

// ------------------------------------------------------------------ the channels
#[derive(Clone, Copy)]
struct Channel {
    name: &'static str,
    nstruct: usize, // number of structures in the final list (doubled when `both`)
    id: usize,
    g5: bool,   // multiply every base structure by gamma5 on the right
    both: bool, // the list is the base structures AND the base structures times gamma5 (needed for closure, CH01)
}
// The even J1, J2a and J2s lists include their gamma5 duals (sigma_{nu rho} gamma5 is proportional to the dual
// eps_{nu rho alpha beta} sigma_{alpha beta}); with the duals included the list is complete whether or not the kernel mixes
// a structure with its dual, and CH01 verifies the completeness.
const CHANNELS: [Channel; 12] = [
    Channel { name: "J0-even", nstruct: 1, id: 0, g5: false, both: false },
    Channel { name: "J0-even-g5", nstruct: 1, id: 0, g5: true, both: false },
    Channel { name: "J0-odd", nstruct: 1, id: 1, g5: false, both: false },
    Channel { name: "J0-odd-g5", nstruct: 1, id: 1, g5: true, both: false },
    Channel { name: "J1-even", nstruct: 4, id: 2, g5: false, both: true },
    Channel { name: "J1-odd", nstruct: 2, id: 3, g5: false, both: false },
    Channel { name: "J1-odd-g5", nstruct: 2, id: 3, g5: true, both: false },
    Channel { name: "J2a-even", nstruct: 4, id: 4, g5: false, both: true },
    Channel { name: "J2a-odd", nstruct: 2, id: 5, g5: false, both: false },
    Channel { name: "J2s-even", nstruct: 4, id: 6, g5: false, both: true },
    Channel { name: "J2s-odd", nstruct: 2, id: 7, g5: false, both: false },
    Channel { name: "J2s-odd-g5", nstruct: 2, id: 7, g5: true, both: false },
];

/// The structures of a channel at the 4-vector p: out[i][c] = matrix of structure i, free-index component c.
fn structures(g: &Gam, ch: &Channel, p: &[f64; 4]) -> Vec<Vec<M4>> {
    let one = mid();
    let ps = slash(g, p);
    let p2: f64 = p.iter().map(|x| x * x).sum();
    let sp = |nu: usize| -> M4 {
        let mut a = mz();
        for r in 0..4 {
            a = madd(&a, &mscr(&g.sig[nu][r], p[r]));
        }
        a
    };
    let nbase = if ch.both { ch.nstruct / 2 } else { ch.nstruct };
    let mut out: Vec<Vec<M4>> = vec![Vec::new(); nbase];
    match ch.id {
        0 => out[0].push(one),
        1 => out[0].push(ps),
        2 => {
            for nu in 0..4 {
                out[0].push(mscr(&one, p[nu]));
                out[1].push(sp(nu));
            }
        }
        3 => {
            for nu in 0..4 {
                out[0].push(g.e[nu]);
                out[1].push(mscr(&ps, p[nu]));
            }
        }
        4 => {
            for nu in 0..4 {
                for la in 0..4 {
                    out[0].push(g.sig[nu][la]);
                    out[1].push(madd(&mscr(&sp(la), p[nu]), &mscr(&sp(nu), -p[la])));
                }
            }
        }
        5 => {
            for nu in 0..4 {
                for la in 0..4 {
                    out[0].push(madd(&mscr(&g.e[la], p[nu]), &mscr(&g.e[nu], -p[la])));
                    let mut b = mz();
                    for al in 0..4 {
                        for be in 0..4 {
                            let e = eps4([nu, la, al, be]);
                            if e != 0.0 {
                                b = madd(&b, &mscr(&mm(&g.e[be], &g.g5), e * p[al]));
                            }
                        }
                    }
                    out[1].push(b);
                }
            }
        }
        6 => {
            for nu in 0..4 {
                for la in 0..4 {
                    let d = if nu == la { 1.0 } else { 0.0 };
                    out[0].push(mscr(&one, p[nu] * p[la] - 0.25 * d * p2));
                    out[1].push(madd(&mscr(&sp(la), p[nu]), &mscr(&sp(nu), p[la])));
                }
            }
        }
        7 => {
            for nu in 0..4 {
                for la in 0..4 {
                    let d = if nu == la { 1.0 } else { 0.0 };
                    let a = madd(&madd(&mscr(&g.e[la], p[nu]), &mscr(&g.e[nu], p[la])), &mscr(&ps, -0.5 * d));
                    out[0].push(a);
                    out[1].push(mscr(&ps, p[nu] * p[la] - 0.25 * d * p2));
                }
            }
        }
        _ => unreachable!(),
    }
    if ch.g5 {
        for s in out.iter_mut() {
            for m in s.iter_mut() {
                *m = mm(m, &g.g5);
            }
        }
    }
    if ch.both {
        let dual: Vec<Vec<M4>> = out.iter().map(|s| s.iter().map(|m| mm(m, &g.g5)).collect()).collect();
        out.extend(dual);
    }
    out
}

/// gamma_mu kslash X kslash gamma_nu Dnum_{mu nu}(q) for the FULL vectors k, q (used by the closure test only).
fn ladder_full(g: &Gam, x: &M4, k: &[f64; 4], q: &[f64; 4], xi: f64) -> M4 {
    let ks = slash(g, k);
    let y = mm(&mm(&ks, x), &ks);
    let mut s = mz();
    for mu in 0..4 {
        s = madd(&s, &mm(&mm(&g.e[mu], &y), &g.e[mu]));
    }
    let q2: f64 = q.iter().map(|v| v * v).sum();
    let qs = slash(g, q);
    madd(&s, &mscr(&mm(&mm(&qs, &y), &qs), -(1.0 - xi) / q2))
}

fn gram(t: &[Vec<M4>]) -> Vec<Vec<f64>> {
    let n = t.len();
    let mut gm = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut s = ZEROC;
            for c in 0..t[i].len() {
                s = s + trdag(&t[i][c], &t[j][c]);
            }
            gm[i][j] = s.re;
        }
    }
    gm
}
fn inv_small(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut m: Vec<Vec<f64>> = a.to_vec();
    let mut inv = vec![vec![0.0; n]; n];
    for i in 0..n {
        inv[i][i] = 1.0;
    }
    for c in 0..n {
        let mut piv = c;
        for r in c..n {
            if m[r][c].abs() > m[piv][c].abs() {
                piv = r;
            }
        }
        m.swap(c, piv);
        inv.swap(c, piv);
        let d = m[c][c];
        for j in 0..n {
            m[c][j] /= d;
            inv[c][j] /= d;
        }
        for r in 0..n {
            if r != c {
                let f = m[r][c];
                for j in 0..n {
                    m[r][j] -= f * m[c][j];
                    inv[r][j] -= f * inv[c][j];
                }
            }
        }
    }
    inv
}

/// The angular tables of one channel: for each psi node, the n x n matrices F, Lpp, Lpk, Lkk (Ginv applied on the
/// left) together with cos psi and the weight (2/pi) sin^2 psi dpsi.
struct Tables {
    cosp: Vec<f64>,
    w: Vec<f64>,
    f: Vec<Vec<Vec<f64>>>,
    lpp: Vec<Vec<Vec<f64>>>,
    lpk: Vec<Vec<Vec<f64>>>,
    lkk: Vec<Vec<Vec<f64>>>,
    imag_max: f64,
}
fn tables(g: &Gam, ch: &Channel, npsi: usize) -> Tables {
    let (xs, ws) = gauss_legendre(npsi);
    let ph = [0.0, 0.0, 0.0, 1.0];
    let tp = structures(g, ch, &ph);
    let gi = inv_small(&gram(&tp));
    let n = ch.nstruct;
    let pslash = slash(g, &ph);
    let mut t = Tables { cosp: vec![], w: vec![], f: vec![], lpp: vec![], lpk: vec![], lkk: vec![], imag_max: 0.0 };
    for a in 0..npsi {
        let psi = 0.5 * PI * (xs[a] + 1.0);
        t.cosp.push(psi.cos());
        t.w.push(0.5 * PI * ws[a] * (2.0 / PI) * psi.sin().powi(2));
        let kh = [psi.sin(), 0.0, 0.0, psi.cos()];
        let ks = slash(g, &kh);
        let tk = structures(g, ch, &kh);
        let mut raw = [vec![vec![0.0; n]; n], vec![vec![0.0; n]; n], vec![vec![0.0; n]; n], vec![vec![0.0; n]; n]];
        for j in 0..n {
            for c in 0..tk[j].len() {
                let y = mm(&mm(&ks, &tk[j][c]), &ks);
                let mut fm = mz();
                for mu in 0..4 {
                    fm = madd(&fm, &mm(&mm(&g.e[mu], &y), &g.e[mu]));
                }
                let lpp = mm(&mm(&pslash, &y), &pslash);
                let lpk = madd(&mm(&mm(&pslash, &y), &ks), &mm(&mm(&ks, &y), &pslash));
                let lkk = mm(&mm(&ks, &y), &ks);
                for i in 0..n {
                    for (r, m) in [&fm, &lpp, &lpk, &lkk].iter().enumerate() {
                        let z = trdag(&tp[i][c], m);
                        raw[r][i][j] += z.re;
                        t.imag_max = t.imag_max.max(z.im.abs());
                    }
                }
            }
        }
        let apply = |m: &Vec<Vec<f64>>| -> Vec<Vec<f64>> {
            (0..n).map(|i| (0..n).map(|j| (0..n).map(|l| gi[i][l] * m[l][j]).sum()).collect()).collect()
        };
        t.f.push(apply(&raw[0]));
        t.lpp.push(apply(&raw[1]));
        t.lpk.push(apply(&raw[2]));
        t.lkk.push(apply(&raw[3]));
    }
    t
}

/// The discretized operator A (index i*N + a for structure i at grid node a).
fn operator(ch: &Channel, tb: &Tables, grid: &LogGrid, m2: f64, xi: f64) -> Vec<Vec<f64>> {
    let n = ch.nstruct;
    let nn = grid.len();
    let mut a = vec![vec![0.0; n * nn]; n * nn];
    for ia in 0..nn {
        let pm = grid.k2[ia].sqrt();
        for jb in 0..nn {
            let km = grid.k2[jb].sqrt();
            let mut kk = vec![vec![0.0; n]; n];
            for s in 0..tb.w.len() {
                let q2 = pm * pm + km * km - 2.0 * pm * km * tb.cosp[s];
                let den = q2 + m2;
                for i in 0..n {
                    for j in 0..n {
                        let long = pm * pm * tb.lpp[s][i][j] - pm * km * tb.lpk[s][i][j] + km * km * tb.lkk[s][i][j];
                        kk[i][j] += tb.w[s] * (tb.f[s][i][j] - (1.0 - xi) * long / q2) / den;
                    }
                }
            }
            for i in 0..n {
                for j in 0..n {
                    a[i * nn + ia][j * nn + jb] = 0.25 * grid.wk2[jb] * kk[i][j];
                }
            }
        }
    }
    a
}

/// The contact (four-fermion) operator in the same channel: the current-current operator G (mhobar_1 gamma^mu mho_1)
/// (mhobar_2 gamma_mu mho_2) is the local limit of zeugon exchange, D_{mu nu} -> delta_{mu nu} x constant, so its ladder
/// kernel is the Feynman numerator with the denominator (q^2 + M^2) replaced by 1.  With the factor 1/4 of the zeugon
/// operator the scalar channel gives A_c = wk2_b, i.e. the coupling of this operator is kappa = kappa_4f = G/G_c of the
/// condensation program (Sigma(p) = Int dk^2 k^2 [kappa + lambda Dav] Sigma/(k^2+Sigma^2)).  The model_algebra check
/// MA05c lists the particle-particle Fierz coefficients of this operator: S and P with +1, vector and axial-vector pairs
/// with -(1/2) eta_{mu mu}, tensor pairs with 0; the contact operator therefore competes in the J1 channels too.
fn contact_operator(ch: &Channel, tb: &Tables, grid: &LogGrid) -> Vec<Vec<f64>> {
    let n = ch.nstruct;
    let nn = grid.len();
    let mut kk = vec![vec![0.0; n]; n];
    for s in 0..tb.w.len() {
        for i in 0..n {
            for j in 0..n {
                kk[i][j] += tb.w[s] * tb.f[s][i][j];
            }
        }
    }
    let mut a = vec![vec![0.0; n * nn]; n * nn];
    for ia in 0..nn {
        for jb in 0..nn {
            for i in 0..n {
                for j in 0..n {
                    a[i * nn + ia][j * nn + jb] = 0.25 * grid.wk2[jb] * kk[i][j];
                }
            }
        }
    }
    a
}

/// Closure test (completeness of a structure list): the full matrix-valued average over the three-sphere of the
/// directions of k, for input structure j with coefficient 1, minus its projection on the structures at p.
/// Returns (residual / absref, ||output|| / absref): both are relative to the size of the integrand.
fn closure(g: &Gam, ch: &Channel, pm: f64, km: f64, m2: f64, xi: f64, j: usize) -> (f64, f64) {
    let p = [0.0, 0.0, 0.0, pm];
    let tp = structures(g, ch, &[0.0, 0.0, 0.0, 1.0]);
    let (xp, wp) = gauss_legendre(40);
    let (xt, wt) = gauss_legendre(10);
    let nphi = 20;
    let ncomp = tp[0].len();
    let mut full: Vec<M4> = vec![mz(); ncomp];
    let mut wsum = 0.0;
    let mut absref = 0.0; // sum of w ||ladder||_F / (q^2+M^2): the size the output would have without cancellations
    let mut ref2 = 0.0; // sum of w 4 ||kslash X kslash||_F / (q^2+M^2): the same before the gamma_mu ... gamma_mu sandwich
    for a in 0..xp.len() {
        let ps = 0.5 * PI * (xp[a] + 1.0);
        for b in 0..xt.len() {
            let ct = xt[b];
            let st = (1.0 - ct * ct).sqrt();
            for c in 0..nphi {
                let ph = 2.0 * PI * (c as f64) / (nphi as f64);
                // measure on S^3: sin^2 psi dpsi d(cos theta) dphi, total 2 pi^2
                let w = 0.5 * PI * wp[a] * ps.sin().powi(2) * wt[b] * (2.0 * PI / nphi as f64) / (2.0 * PI * PI);
                let kh = [ps.sin() * st * ph.cos(), ps.sin() * st * ph.sin(), ps.sin() * ct, ps.cos()];
                let k = [km * kh[0], km * kh[1], km * kh[2], km * kh[3]];
                let q = [p[0] - k[0], p[1] - k[1], p[2] - k[2], p[3] - k[3]];
                let q2: f64 = q.iter().map(|v| v * v).sum();
                let tk = structures(g, ch, &kh);
                for cc in 0..ncomp {
                    let l = ladder_full(g, &tk[j][cc], &k, &q, xi);
                    full[cc] = madd(&full[cc], &mscr(&l, w / (q2 + m2)));
                    absref += w * trdag(&l, &l).re.sqrt() / (q2 + m2);
                    let ks = slash(g, &k);
                    let y = mm(&mm(&ks, &tk[j][cc]), &ks);
                    ref2 += w * 4.0 * trdag(&y, &y).re.sqrt() / (q2 + m2);
                }
                wsum += w;
            }
        }
    }
    assert!((wsum - 1.0).abs() < 1e-10, "sphere weights sum to {}", wsum);
    let gi = inv_small(&gram(&tp));
    let n = ch.nstruct;
    let b: Vec<f64> = (0..n)
        .map(|i| {
            let mut s = ZEROC;
            for cc in 0..ncomp {
                s = s + trdag(&tp[i][cc], &full[cc]);
            }
            s.re
        })
        .collect();
    let coef: Vec<f64> = (0..n).map(|i| (0..n).map(|l| gi[i][l] * b[l]).sum()).collect();
    let (mut res, mut nrm) = (0.0, 0.0);
    for cc in 0..ncomp {
        let mut proj = mz();
        for i in 0..n {
            proj = madd(&proj, &mscr(&tp[i][cc], coef[i]));
        }
        let d = madd(&full[cc], &mscr(&proj, -1.0));
        res += trdag(&d, &d).re;
        nrm += trdag(&full[cc], &full[cc]).re;
    }
    // The reference is the larger of the two sizes, so that an input whose image vanishes identically (for example
    // sigma_{nu rho} khat_rho in the Feynman gauge, since gamma_mu sigma gamma_mu = 0) is not judged by rounding noise.
    let den = absref.max(ref2);
    (res.sqrt() / den, nrm.sqrt() / den)
}

// ------------------------------------------------------------------ general real eigenvalues
/// All eigenvalues of a real square matrix: balancing, reduction to upper Hessenberg form by elimination, and the
/// Francis double-shift QR iteration (the classical algorithms balanc / elmhes / hqr, written here 1-indexed).
fn eigenvalues_general(a0: &[Vec<f64>]) -> Vec<(f64, f64)> {
    let n = a0.len();
    let mut a = vec![vec![0.0; n + 1]; n + 1];
    for i in 0..n {
        for j in 0..n {
            a[i + 1][j + 1] = a0[i][j];
        }
    }
    // balance
    let radix = 2.0f64;
    let sqrdx = radix * radix;
    let mut done = false;
    while !done {
        done = true;
        for i in 1..=n {
            let (mut r, mut c) = (0.0, 0.0);
            for j in 1..=n {
                if j != i {
                    c += a[j][i].abs();
                    r += a[i][j].abs();
                }
            }
            if c != 0.0 && r != 0.0 {
                let mut g = r / radix;
                let mut f = 1.0;
                let s = c + r;
                while c < g {
                    f *= radix;
                    c *= sqrdx;
                }
                g = r * radix;
                while c > g {
                    f /= radix;
                    c /= sqrdx;
                }
                if (c + r) / f < 0.95 * s {
                    done = false;
                    let g = 1.0 / f;
                    for j in 1..=n {
                        a[i][j] *= g;
                    }
                    for j in 1..=n {
                        a[j][i] *= f;
                    }
                }
            }
        }
    }
    // Hessenberg reduction by stabilized elimination
    for m in 2..n {
        let mut x: f64 = 0.0;
        let mut i = m;
        for j in m..=n {
            if a[j][m - 1].abs() > x.abs() {
                x = a[j][m - 1];
                i = j;
            }
        }
        if i != m {
            for j in (m - 1)..=n {
                let t = a[i][j];
                a[i][j] = a[m][j];
                a[m][j] = t;
            }
            for j in 1..=n {
                let t = a[j][i];
                a[j][i] = a[j][m];
                a[j][m] = t;
            }
        }
        if x != 0.0 {
            for i in (m + 1)..=n {
                let mut y = a[i][m - 1];
                if y != 0.0 {
                    y /= x;
                    a[i][m - 1] = y;
                    for j in m..=n {
                        a[i][j] -= y * a[m][j];
                    }
                    for j in 1..=n {
                        a[j][m] += y * a[j][i];
                    }
                }
            }
        }
    }
    for i in 1..=n {
        for j in 1..=n {
            if i > j + 1 {
                a[i][j] = 0.0;
            }
        }
    }
    // QR iteration
    let mut wr = vec![0.0; n + 1];
    let mut wi = vec![0.0; n + 1];
    let mut anorm = 0.0;
    for i in 1..=n {
        for j in (if i > 1 { i - 1 } else { 1 })..=n {
            anorm += a[i][j].abs();
        }
    }
    let sign = |a: f64, b: f64| if b >= 0.0 { a.abs() } else { -a.abs() };
    let mut nn = n;
    let mut t = 0.0;
    while nn >= 1 {
        let mut its = 0;
        loop {
            let mut l = nn;
            while l >= 2 {
                let mut s = a[l - 1][l - 1].abs() + a[l][l].abs();
                if s == 0.0 {
                    s = anorm;
                }
                if a[l][l - 1].abs() + s == s {
                    a[l][l - 1] = 0.0;
                    break;
                }
                l -= 1;
            }
            let mut x = a[nn][nn];
            if l == nn {
                wr[nn] = x + t;
                wi[nn] = 0.0;
                nn -= 1;
            } else {
                let mut y = a[nn - 1][nn - 1];
                let mut w = a[nn][nn - 1] * a[nn - 1][nn];
                if l == nn - 1 {
                    let p = 0.5 * (y - x);
                    let q = p * p + w;
                    let mut z = q.abs().sqrt();
                    x += t;
                    if q >= 0.0 {
                        z = p + sign(z, p);
                        wr[nn - 1] = x + z;
                        wr[nn] = x + z;
                        if z != 0.0 {
                            wr[nn] = x - w / z;
                        }
                        wi[nn - 1] = 0.0;
                        wi[nn] = 0.0;
                    } else {
                        wr[nn - 1] = x + p;
                        wr[nn] = x + p;
                        wi[nn - 1] = -z;
                        wi[nn] = z;
                    }
                    if nn < 2 {
                        nn = 0;
                    } else {
                        nn -= 2;
                    }
                } else {
                    assert!(its < 400, "QR iteration did not converge");
                    if its > 0 && its % 10 == 0 {
                        t += x;
                        for i in 1..=nn {
                            a[i][i] -= x;
                        }
                        let s = a[nn][nn - 1].abs() + a[nn - 1][nn - 2].abs();
                        x = 0.75 * s;
                        y = x;
                        w = -0.4375 * s * s;
                    }
                    its += 1;
                    let mut m = nn - 2;
                    let (mut p, mut q, mut r);
                    loop {
                        let z = a[m][m];
                        let r0 = x - z;
                        let s0 = y - z;
                        p = (r0 * s0 - w) / a[m + 1][m] + a[m][m + 1];
                        q = a[m + 1][m + 1] - z - r0 - s0;
                        r = a[m + 2][m + 1];
                        let s = p.abs() + q.abs() + r.abs();
                        p /= s;
                        q /= s;
                        r /= s;
                        if m == l {
                            break;
                        }
                        let u = a[m][m - 1].abs() * (q.abs() + r.abs());
                        let v = p.abs() * (a[m - 1][m - 1].abs() + z.abs() + a[m + 1][m + 1].abs());
                        if u + v == v {
                            break;
                        }
                        m -= 1;
                    }
                    for i in (m + 2)..=nn {
                        a[i][i - 2] = 0.0;
                        if i != m + 2 {
                            a[i][i - 3] = 0.0;
                        }
                    }
                    let mut k = m;
                    while k <= nn - 1 {
                        if k != m {
                            p = a[k][k - 1];
                            q = a[k + 1][k - 1];
                            r = 0.0;
                            if k != nn - 1 {
                                r = a[k + 2][k - 1];
                            }
                            x = p.abs() + q.abs() + r.abs();
                            if x != 0.0 {
                                p /= x;
                                q /= x;
                                r /= x;
                            }
                        }
                        let s = sign((p * p + q * q + r * r).sqrt(), p);
                        if s != 0.0 {
                            if k == m {
                                if l != m {
                                    a[k][k - 1] = -a[k][k - 1];
                                }
                            } else {
                                a[k][k - 1] = -s * x;
                            }
                            p += s;
                            x = p / s;
                            y = q / s;
                            let z = r / s;
                            q /= p;
                            r /= p;
                            for j in k..=nn {
                                let mut pp = a[k][j] + q * a[k + 1][j];
                                if k != nn - 1 {
                                    pp += r * a[k + 2][j];
                                    a[k + 2][j] -= pp * z;
                                }
                                a[k + 1][j] -= pp * y;
                                a[k][j] -= pp * x;
                            }
                            let mmin = if nn < k + 3 { nn } else { k + 3 };
                            for i in l..=mmin {
                                let mut pp = x * a[i][k] + y * a[i][k + 1];
                                if k != nn - 1 {
                                    pp += z * a[i][k + 2];
                                    a[i][k + 2] -= pp * r;
                                }
                                a[i][k + 1] -= pp * q;
                                a[i][k] -= pp;
                            }
                        }
                        k += 1;
                    }
                }
            }
            if nn < 2 || l >= nn - 1 {
                break;
            }
        }
    }
    (1..=n).map(|i| (wr[i], wi[i])).collect()
}

/// Solve (A - s I) x = b by Gaussian elimination with partial pivoting.
fn solve_shifted(a: &[Vec<f64>], s: f64, b: &[f64]) -> Vec<f64> {
    let n = a.len();
    let mut m: Vec<Vec<f64>> = a.to_vec();
    let mut x = b.to_vec();
    for i in 0..n {
        m[i][i] -= s;
    }
    for c in 0..n {
        let mut piv = c;
        for r in c + 1..n {
            if m[r][c].abs() > m[piv][c].abs() {
                piv = r;
            }
        }
        m.swap(c, piv);
        x.swap(c, piv);
        let d = m[c][c];
        for r in c + 1..n {
            let f = m[r][c] / d;
            if f != 0.0 {
                for j in c..n {
                    m[r][j] -= f * m[c][j];
                }
                x[r] -= f * x[c];
            }
        }
    }
    for c in (0..n).rev() {
        let mut s = x[c];
        for j in c + 1..n {
            s -= m[c][j] * x[j];
        }
        x[c] = s / m[c][c];
    }
    x
}

/// The largest real eigenvalue mu, the largest imaginary part among eigenvalues with real part >= mu (0 if the
/// leading eigenvalue is real and simple-real), and the residual ||A v - mu v|| / ||A v|| of the inverse-iteration
/// eigenvector.
fn leading(a: &[Vec<f64>]) -> (f64, f64, f64) {
    let (mu, im, res, _) = leading_and_lowest(a);
    (mu, im, res)
}

/// As `leading`, and in addition the SMALLEST real eigenvalue mu_min of A (+infinity if A has no real eigenvalue).
/// WHY: a pair of ONE species, mho_i mho_i, is an off-diagonal self-energy between mho_i and its own charge conjugate,
/// whose zeta charges multiply to q_i (-q_i) = -q_i^2 instead of q_1 (-q_2) = +2 for the mixed pair.  Its zeugon
/// operator in a channel is therefore (-q_i^2 / 2) A, that is -2 A for mho_1 mho_1 (q_1 = 2) and -A/2 for mho_2 mho_2
/// (q_2 = -1), and it pairs at the coupling lambda when 1 is an eigenvalue of -2 lambda A (or of -lambda A / 2), i.e.
/// when A has the real eigenvalue -1/(2 lambda) (or -2/lambda).  As lambda grows from zero the first such eigenvalue
/// met is mu_min, so the same-species critical couplings are 1/(2|mu_min|) and 2/|mu_min| when mu_min < 0, and there
/// is no same-species pairing at any lambda when mu_min >= 0.  The Pauli principle allows only part of the structures
/// for identical fermions; they span a subspace that the kernel maps into itself, so their eigenvalues are among those
/// of A, and the test over all eigenvalues is a sufficient condition.
fn leading_and_lowest(a: &[Vec<f64>]) -> (f64, f64, f64, f64) {
    let ev = eigenvalues_general(a);
    let scale = ev.iter().map(|e| e.0.abs().max(e.1.abs())).fold(0.0, f64::max);
    let mut mu = f64::NEG_INFINITY;
    let mut mu_min = f64::INFINITY;
    for e in &ev {
        if e.1.abs() <= 1e-10 * scale && e.0 > mu {
            mu = e.0;
        }
        if e.1.abs() <= 1e-10 * scale && e.0 < mu_min {
            mu_min = e.0;
        }
    }
    let mut im = 0.0f64;
    for e in &ev {
        if e.0 >= mu - 1e-12 * scale && e.1.abs() > 1e-10 * scale {
            im = im.max(e.1.abs());
        }
    }
    let n = a.len();
    let mut v = vec![1.0; n];
    for _ in 0..3 {
        let w = solve_shifted(a, mu * (1.0 + 1e-9) + 1e-14, &v);
        let nrm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        v = w.iter().map(|x| x / nrm).collect();
    }
    let (mut r, mut av2) = (0.0, 0.0);
    for i in 0..n {
        let t: f64 = (0..n).map(|j| a[i][j] * v[j]).sum();
        r += (t - mu * v[i]).powi(2);
        av2 += t * t;
    }
    (mu, im, (r / av2.max(1e-300)).sqrt(), mu_min)
}

/// lambda A_zeugon + kappa A_contact: the linearized operator of a mixed pair channel with both interactions.
fn combine(az: &[Vec<f64>], ac: &[Vec<f64>], lam: f64, kap: f64) -> Vec<Vec<f64>> {
    az.iter().zip(ac.iter()).map(|(r1, r2)| r1.iter().zip(r2.iter()).map(|(x, y)| lam * x + kap * y).collect()).collect()
}

fn write_matrix(path: &str, a: &[Vec<f64>]) {
    let mut s = String::new();
    for row in a {
        s.push_str(&row.iter().map(|x| format!("{:.17e}", x)).collect::<Vec<_>>().join(","));
        s.push('\n');
    }
    fs::write(path, s).expect("write matrix");
}

struct Report {
    lines: Vec<String>,
    npass: usize,
    nfail: usize,
}
impl Report {
    fn check(&mut self, id: &str, ok: bool, text: String) {
        let l = format!("CHECK {} {} {}", id, if ok { "PASS" } else { "FAIL" }, text);
        println!("{}", l);
        self.lines.push(l);
        if ok {
            self.npass += 1
        } else {
            self.nfail += 1
        }
    }
    fn note(&mut self, text: String) {
        println!("{}", text);
        self.lines.push(text);
    }
}

/// The 4 x 4 (structure) matrix kk of the contact operator: contact_operator(ch, tb, grid) = U W^T with
/// U[(i, a)][l] = kk[i][l] (the same for every momentum node a) and W[(j, b)][l] = (1/4) wk2_b delta_{j l}; the contact
/// operator of a channel therefore has rank at most nstruct.
fn contact_kk(ch: &Channel, tb: &Tables) -> Vec<Vec<f64>> {
    let n = ch.nstruct;
    let mut kk = vec![vec![0.0; n]; n];
    for s in 0..tb.w.len() {
        for i in 0..n {
            for j in 0..n {
                kk[i][j] += tb.w[s] * tb.f[s][i][j];
            }
        }
    }
    kk
}

/// Solve (a - s I) X = B for several right-hand sides (columns of B) with one LU factorization (partial pivoting).
fn solve_shifted_multi(a: &[Vec<f64>], s: f64, b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let nr = b.len();
    let mut m: Vec<Vec<f64>> = a.to_vec();
    for i in 0..n {
        m[i][i] -= s;
    }
    // x[r][i]: right-hand side r, row i
    let mut x: Vec<Vec<f64>> = b.to_vec();
    for c in 0..n {
        let mut piv = c;
        for r in c + 1..n {
            if m[r][c].abs() > m[piv][c].abs() {
                piv = r;
            }
        }
        m.swap(c, piv);
        for xr in x.iter_mut() {
            xr.swap(c, piv);
        }
        let d = m[c][c];
        for r in c + 1..n {
            let f = m[r][c] / d;
            if f != 0.0 {
                let (top, bot) = m.split_at_mut(r);
                let mc = &top[c];
                let mr = &mut bot[0];
                for j in c..n {
                    mr[j] -= f * mc[j];
                }
                for xr in x.iter_mut() {
                    xr[r] -= f * xr[c];
                }
            }
        }
    }
    for xr in x.iter_mut() {
        for c in (0..n).rev() {
            let mut t = xr[c];
            for j in c + 1..n {
                t -= m[c][j] * xr[j];
            }
            xr[c] = t / m[c][c];
        }
    }
    let _ = nr;
    x
}

/// The same-species contact strengths r at which the operator B(r) = lam_i A + r kappa A_contact of a channel has the
/// real eigenvalue s (s = +1/2 or -1/2).  WHY: with a quartic term G_ii J_i.J_i of one species added to the model, the
/// ladder operators of the pairs of one species and of the particle-antiparticle channels of one species become -2 B_i
/// and +2 B_i, with lam_1 = lambda, lam_2 = lambda/4 and r_i = -G_ii/G_4f (G_4f the coefficient of J_1.J_2, which gives
/// the contact coupling kappa of the mixed pair); see CH10 in main.  Since A_contact = U W^T has rank nstruct,
///     det(s - lam A - r kappa U W^T) = det(s - lam A) det(1 - r kappa W^T (s - lam A)^{-1} U),
/// so s is an eigenvalue of B(r) exactly when r = 1/(kappa nu) for a real eigenvalue nu of the nstruct x nstruct matrix
/// Q(s) = W^T (s - lam A)^{-1} U.  Returns these r (only for real nu).
fn contact_thresholds(az: &[Vec<f64>], kk: &[Vec<f64>], grid: &LogGrid, lam: f64, kap: f64, s: f64) -> Vec<f64> {
    let n = kk.len();
    let nn = grid.len();
    let la: Vec<Vec<f64>> = az.iter().map(|r| r.iter().map(|x| lam * x).collect()).collect();
    // columns of U
    let u: Vec<Vec<f64>> = (0..n).map(|l| (0..n * nn).map(|row| kk[row / nn][l]).collect()).collect();
    // (lam A - s) X = U  =>  (s - lam A)^{-1} U = -X
    let x = solve_shifted_multi(&la, s, &u);
    let mut q = vec![vec![0.0; n]; n];
    for j in 0..n {
        for l in 0..n {
            q[j][l] = -(0..nn).map(|b| 0.25 * grid.wk2[b] * x[l][j * nn + b]).sum::<f64>();
        }
    }
    let ev = eigenvalues_general(&q);
    let scale = ev.iter().map(|e| e.0.abs().max(e.1.abs())).fold(1e-300, f64::max);
    ev.iter().filter(|e| e.1.abs() <= 1e-10 * scale && e.0 != 0.0).map(|e| 1.0 / (kap * e.0)).collect()
}

/// The window (r_dn, r_up) of same-species contact strengths around r = 0 inside which the spectrum of B(r) has no real
/// eigenvalue at +1/2 (a particle-antiparticle channel of one species) or at -1/2 (a pair of one species).  In the
/// channel J0-even the value +1/2 is the Dirac mass, which the program `samesp` treats in the paired vacuum, and in
/// J0-even-g5 it is its chiral partner, the pseudoscalar Dirac mass, whose operator in the normal vacuum is the same
/// (CH09 (c) leaves both out); they are left out here (with_upper = false).  The window is the one around r = 0 only if
/// B(0) is inside (-1/2, 1/2); for set A this is CH09 ((a) and (c)).
fn contact_window(az: &[Vec<f64>], kk: &[Vec<f64>], grid: &LogGrid, lam: f64, kap: f64, with_upper: bool) -> (f64, f64) {
    let mut up = f64::INFINITY;
    let mut dn = f64::NEG_INFINITY;
    let mut ss = vec![-0.5];
    if with_upper {
        ss.push(0.5);
    }
    for s in ss {
        for r in contact_thresholds(az, kk, grid, lam, kap, s) {
            if r > 0.0 {
                up = up.min(r);
            } else if r < 0.0 {
                dn = dn.max(r);
            }
        }
    }
    (dn, up)
}

fn main() {
    let t0 = std::time::Instant::now();
    let base = root();
    let ddir = format!("{}/data/channels", base);
    fs::create_dir_all(&ddir).expect("mkdir");
    let g = gammas();
    let mut rep = Report { lines: Vec::new(), npass: 0, nfail: 0 };
    rep.note("# channels (pure Rust): onset of pairing in every O(4) channel J = 0, 1, 2 under zeugon exchange".into());
    rep.note("# units: Lambda_UV = 1; lambda = lambda_zeta; M2 = M_zeta^2; xi = gauge parameter (1 Feynman, 0 Landau)".into());

    // CH00 Clifford algebra
    let mut e: f64 = 0.0;
    for m in 0..4 {
        for n in 0..4 {
            let ac = madd(&mm(&g.e[m], &g.e[n]), &mm(&g.e[n], &g.e[m]));
            let tg = if m == n { mscr(&mid(), 2.0) } else { mz() };
            for i in 0..4 {
                for j in 0..4 {
                    e = e.max((ac[i][j] - tg[i][j]).abs());
                }
            }
        }
    }
    let g52 = mm(&g.g5, &g.g5);
    for i in 0..4 {
        for j in 0..4 {
            e = e.max((g52[i][j] - if i == j { ONEC } else { ZEROC }).abs());
        }
    }
    rep.check("CH00-rs", e < 1e-15, format!("Euclidean gammas obey {{g_mu, g_nu}} = 2 delta_mu_nu and g5^2 = 1 (max error {:.1e})", e));

    // CH01 completeness
    let mut worst: f64 = 0.0;
    let mut wname = String::new();
    for ch in CHANNELS.iter() {
        let mut wc: f64 = 0.0;
        let mut outs = Vec::new();
        for &(pm, km, m2, xi) in &[(0.6, 0.3, 0.01, 1.0), (0.2, 0.7, 0.05, 0.0), (0.45, 0.47, 0.0064, 0.5)] {
            for j in 0..ch.nstruct {
                let (r, o) = closure(&g, ch, pm, km, m2, xi, j);
                wc = wc.max(r);
                outs.push(format!("{:.1e}", o));
            }
        }
        rep.note(format!("  closure {:12} residual {:.1e} (output sizes per sample and input structure: {})", ch.name, wc, outs.join(" ")));
        if wc > worst {
            worst = wc;
            wname = ch.name.to_string();
        }
    }
    rep.check("CH01-rs", worst < 1e-9, format!("every structure list is closed under the kernel (worst residual {:.1e} relative to the integrated size of the integrand, {}; 3 samples of p, k, M2, xi; 8000-point three-sphere quadrature)", worst, wname));

    // tables
    let npsi = 48;
    let tabs: Vec<Tables> = CHANNELS.iter().map(|ch| tables(&g, ch, npsi)).collect();
    let imag = tabs.iter().map(|t| t.imag_max).fold(0.0, f64::max);
    rep.check("CH02-rs", imag < 1e-12, format!("the projected angular kernels are real (largest imaginary part {:.1e})", imag));

    // Python cross-check input: small grid, xi = 0.3, M2 = 0.01
    let small = LogGrid::new(-8.0, 4, 4);
    let mut gs = String::from("k2,wk2\n");
    for (k, w) in small.k2.iter().zip(small.wk2.iter()) {
        gs.push_str(&format!("{:.17e},{:.17e}\n", k, w));
    }
    fs::write(format!("{}/small_grid.csv", ddir), gs).expect("write grid");
    let mut sx = String::from("operator,channel,xi,M2,mu_max,mu_min\n");
    for (ch, tb) in CHANNELS.iter().zip(tabs.iter()) {
        let _ = tb;
        let tsm = tables(&g, ch, 16);
        write_matrix(&format!("{}/small_{}.csv", ddir, ch.name), &operator(ch, &tsm, &small, 0.01, 0.3));
        let csm = contact_operator(ch, &tsm, &small);
        write_matrix(&format!("{}/small_contact_{}.csv", ddir, ch.name), &csm);
        for &(xi, m2) in &[(0.3, 0.01), (1.0, 0.0), (0.0, 0.0)] {
            let zs = operator(ch, &tsm, &small, m2, xi);
            let (mx, _, _, mn) = leading_and_lowest(&zs);
            sx.push_str(&format!("zeugon,{},{},{},{:.15e},{:.15e}\n", ch.name, xi, m2, mx, mn));
            if m2 == 0.0 {
                let (mx, _, _, mn) = leading_and_lowest(&combine(&zs, &csm, 0.15, 0.9));
                sx.push_str(&format!("setA,{},{},{},{:.15e},{:.15e}\n", ch.name, xi, m2, mx, mn));
            }
        }
    }
    fs::write(format!("{}/small_extremes.csv", ddir), sx).expect("write small extremes");

    // main scan
    let grid = LogGrid::new(-30.0, 30, 6);
    rep.note(format!("# grid: t = ln k^2 in [-30, 0], {} nodes (30 panels x 6 Gauss-Legendre); psi: {} Gauss-Legendre nodes", grid.len(), npsi));
    let mut csv = String::from("channel,xi,M2,mu_max,lambda_c,im_of_leading,residual\n");
    let mut csv_same = String::from("channel,xi,M2,mu_min,lambda_c_11,lambda_c_22\n");
    let mut lowest: Vec<(String, f64, f64, f64)> = Vec::new(); // (channel, xi, M2, mu_min)
    let mut results: Vec<(String, f64, f64, f64)> = Vec::new();
    let mut resmax: f64 = 0.0;
    let mut immax: f64 = 0.0;
    for &xi in &[1.0, 0.0] {
        for &m2 in &[0.0, 0.0064, 0.04] {
            for (ch, tb) in CHANNELS.iter().zip(tabs.iter()) {
                let a = operator(ch, tb, &grid, m2, xi);
                let (mu, im, res, mu_min) = leading_and_lowest(&a);
                let (l11, l22) = if mu_min < 0.0 { (0.5 / (-mu_min), 2.0 / (-mu_min)) } else { (f64::INFINITY, f64::INFINITY) };
                csv_same.push_str(&format!("{},{},{},{:.12e},{:.12e},{:.12e}\n", ch.name, xi, m2, mu_min, l11, l22));
                lowest.push((ch.name.to_string(), xi, m2, mu_min));
                let lc = if mu > 0.0 { 1.0 / mu } else { f64::INFINITY };
                if lc < 100.0 {
                    // the eigen-solver test is applied to binding channels (lambda_c < 100); for mu_max < 0.01 the leading
                    // eigenvalue lies in a cluster near zero and is ill-conditioned (such a channel does not bind at all
                    // in any coupling range of the model)
                    resmax = resmax.max(res);
                    immax = immax.max(im);
                }
                rep.note(format!("  {:12} xi={} M2={:<7} mu_max={:>13.6e}  lambda_c={:>10.6}  (complex part above it {:.1e}; residual {:.1e})", ch.name, xi, m2, mu, lc, im, res));
                csv.push_str(&format!("{},{},{},{:.12e},{:.12e},{:.3e},{:.3e}\n", ch.name, xi, m2, mu, lc, im, res));
                results.push((ch.name.to_string(), xi, m2, lc));
                if m2 == 0.0064 {
                    write_matrix(&format!("{}/operator_{}_xi{}_M2_0.0064.csv", ddir, ch.name, if xi == 1.0 { 1 } else { 0 }), &a);
                }
            }
        }
    }
    fs::write(format!("{}/critical_couplings.csv", ddir), csv).expect("write csv");
    fs::write(format!("{}/same_species.csv", ddir), csv_same).expect("write same-species csv");

    // CH03 gamma5 partners
    let mut dmax: f64 = 0.0;
    for (a, b) in [("J0-even", "J0-even-g5"), ("J0-odd", "J0-odd-g5"), ("J1-odd", "J1-odd-g5"), ("J2s-odd", "J2s-odd-g5")] {
        for r in results.iter().filter(|r| r.0 == a) {
            let s = results.iter().find(|x| x.0 == b && x.1 == r.1 && x.2 == r.2).unwrap();
            if r.3.is_finite() && s.3.is_finite() {
                dmax = dmax.max((r.3 - s.3).abs() / r.3.min(s.3));
            } else if r.3.is_finite() != s.3.is_finite() {
                dmax = f64::INFINITY;
            }
        }
    }
    rep.check("CH03-rs", dmax < 1e-8, format!("each channel and its gamma5 partner have the same critical coupling (max relative difference {:.1e})", dmax));

    // CH04 known limits of the scalar channel
    let ch0 = &CHANNELS[0];
    let mut ext = Vec::new();
    for &xi in &[1.0, 0.0] {
        let mut pts = Vec::new();
        for &tt in &[-30.0f64, -45.0, -60.0] {
            let gr = LogGrid::new(tt, (-tt) as usize, 6);
            let (mu, _, _) = leading(&operator(ch0, &tabs[0], &gr, 0.0, xi));
            pts.push((1.0 / (tt * tt), 1.0 / mu));
        }
        let (x1, y1) = pts[1];
        let (x2, y2) = pts[2];
        let y0 = y2 - (y2 - y1) / (x2 - x1) * x2;
        rep.note(format!("  scalar channel xi={} massless: lambda_c(t0 = -30, -45, -60) = {:.6}, {:.6}, {:.6}; extrapolated to t0 -> -inf: {:.5}", xi, pts[0].1, pts[1].1, pts[2].1, y0));
        ext.push(y0);
    }
    rep.check("CH04-rs", (ext[0] - 0.25).abs() < 0.004 && (ext[1] - 1.0 / 3.0).abs() < 0.005,
        format!("scalar channel reproduces the known massless ladder limits: Feynman {:.5} (exact 1/4), Landau {:.5} (exact 1/3)", ext[0], ext[1]));

    rep.check("CH05-rs", resmax < 1e-8 && immax == 0.0, format!("for every binding channel (lambda_c < 100): eigenvector residual of the leading eigenvalue below 1e-8 (max {:.1e}) and no complex eigenvalue with larger real part (largest such imaginary part {:.1e})", resmax, immax));

    // CH06 leading channel
    let mut lead_ok = true;
    for &xi in &[1.0, 0.0] {
        for &m2 in &[0.0, 0.0064, 0.04] {
            let mut rs: Vec<&(String, f64, f64, f64)> = results.iter().filter(|r| r.1 == xi && r.2 == m2).collect();
            rs.sort_by(|a, b| a.3.partial_cmp(&b.3).unwrap());
            let first = rs[0];
            let next = rs.iter().find(|r| !r.0.starts_with("J0-even")).unwrap();
            if !first.0.starts_with("J0-even") {
                lead_ok = false;
            }
            rep.note(format!("  ranking xi={} M2={}: {}", xi, m2, rs.iter().map(|r| format!("{} {:.4}", r.0, r.3)).collect::<Vec<_>>().join(" < ")));
            rep.note(format!("    lead {} lambda_c = {:.5}; first channel that is not the Lorentz-scalar gap: {} lambda_c = {:.5} (ratio {:.3})", first.0, first.3, next.0, next.3, next.3 / first.3));
        }
    }
    rep.check("CH06-rs", lead_ok, "the Lorentz-scalar gap channel (J0-even, degenerate with J0-even-g5) has the smallest critical coupling in both gauges for M2 = 0, 0.0064, 0.04".into());

    // CH07: contact check -- the scalar contact kernel is exactly wk2 (so kappa_c = 1 for a constant gap at Delta -> 0
    // with the grid's integral Int dk^2 = 1: largest eigenvalue of the rank-one matrix wk2 is sum wk2 = 1 - e^{t0})
    let ac0 = contact_operator(&CHANNELS[0], &tabs[0], &grid);
    let (mu0, _, _) = leading(&ac0);
    let sumw: f64 = grid.wk2.iter().sum();
    rep.check("CH07-rs", (mu0 - sumw).abs() < 1e-12, format!("contact operator, scalar channel: largest eigenvalue {:.12} = Int dk^2 over the grid {:.12} (so kappa_c = 1 at lambda = 0)", mu0, sumw));

    // CH08: the competition with the contact AND the zeugon, for the benchmark sets of the condensation program.
    // For each channel, s_c = 1/mu_max(kappa A_c + lambda A_z) is the factor by which both couplings must be scaled for
    // the channel to pair; s_c < 1 means the channel is unstable at the set's couplings; the smallest s_c leads.
    let sets = [("A", 0.9, 0.15), ("R", 0.45, 0.3), ("Z", 0.0, 0.3)];
    let mut csv2 = String::from("set,kappa,lambda,xi,M2,channel,mu_max,s_c,mu_min\n");
    let mut mixed_pa: Vec<(String, f64, f64, String, f64)> = Vec::new(); // (set, xi, M2, channel, mu_min of the combined operator)
    let mut comb_ok = true;
    let mut unstable_other = Vec::new();
    for &(sn, kap, lam) in &sets {
        for &xi in &[1.0, 0.0] {
            for &m2 in &[0.0, 0.0064] {
                let mut rs: Vec<(String, f64)> = Vec::new();
                for (ch, tb) in CHANNELS.iter().zip(tabs.iter()) {
                    let az = operator(ch, tb, &grid, m2, xi);
                    let ac = contact_operator(ch, tb, &grid);
                    let comb = combine(&az, &ac, lam, kap);
                    let (mu, _, _, mu_min) = leading_and_lowest(&comb);
                    let sc = if mu > 0.0 { 1.0 / mu } else { f64::INFINITY };
                    csv2.push_str(&format!("{},{},{},{},{},{},{:.12e},{:.12e},{:.12e}\n", sn, kap, lam, xi, m2, ch.name, mu, sc, mu_min));
                    mixed_pa.push((sn.to_string(), xi, m2, ch.name.to_string(), mu_min));
                    if sn == "A" && xi == 1.0 && m2 == 0.0064 {
                        write_matrix(&format!("{}/operator_setA_{}_xi1_M2_0.0064.csv", ddir, ch.name), &comb);
                    }
                    rs.push((ch.name.to_string(), sc));
                }
                rs.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
                if !rs[0].0.starts_with("J0-even") {
                    comb_ok = false;
                }
                for r in rs.iter().filter(|r| !r.0.starts_with("J0-even") && r.1 < 1.0) {
                    unstable_other.push(format!("{} (set {}, xi={}, M2={}): s_c = {:.4}", r.0, sn, xi, m2, r.1));
                }
                let next = rs.iter().find(|r| !r.0.starts_with("J0-even")).unwrap();
                rep.note(format!("  set {} (kappa={}, lambda={}) xi={} M2={}: s_c lead {} {:.4}; next {} {:.4} (ratio {:.3}); all: {}", sn, kap, lam, xi, m2, rs[0].0, rs[0].1, next.0, next.1, next.1 / rs[0].1,
                    rs.iter().map(|r| format!("{} {:.3}", r.0, r.1)).collect::<Vec<_>>().join(", ")));
            }
        }
    }
    fs::write(format!("{}/combined_sets.csv", ddir), csv2).expect("write combined");
    rep.check("CH08-rs", comb_ok, "with the contact operator AND the zeugon (benchmark sets A, R, Z; both gauges; M2 = 0, 0.0064) the Lorentz-scalar gap channel needs the smallest coupling scale s_c".into());
    rep.note(if unstable_other.is_empty() {
        "  no channel other than the Lorentz-scalar gap is unstable (s_c < 1) at the couplings of the sets".to_string()
    } else {
        format!("  channels OTHER than the scalar gap that are also unstable (s_c < 1) at the couplings of the sets: {}", unstable_other.join("; "))
    });

    // CH09: the channels that the competition above does not contain (header).  In the rainbow (ladder) approximation
    // the kernel of an off-diagonal self-energy between two fields is the kernel of the mixed pair (fields mho_1 and
    // mho_2c, zeta charges 2 and 1, contact coupling +kappa) times the ratio of the products of their couplings:
    //   (a) pair of ONE species mho_i mho_i (fields mho_i, mho_ic): zeugon (-q_i^2 / 2) A = -2 A, -A/2; no contact term;
    //       unstable when A has the real eigenvalue -1/(2 lambda) (mho_1 mho_1; mho_2 mho_2 needs -2/lambda);
    //   (b) mixed particle-antiparticle mhobar_2 Gamma mho_1 (fields mho_1, mho_2): the charge and the vector current of
    //       mho_2 are the negatives of those of mho_2c, so the operator is -(lambda A + kappa A_contact); unstable when
    //       lambda A + kappa A_contact has the real eigenvalue -1;
    //   (c) particle-antiparticle channel of one species mhobar_i Gamma mho_i other than the Dirac mass (J0-even):
    //       zeugon (q_i^2 / 2) A = 2 A, A/2; the contact term enters only through its Hartree term, absent in a
    //       Lorentz-invariant vacuum; unstable when A has the real eigenvalue 1/(2 lambda) (mho_1; mho_2 needs 2/lambda).
    // Set A has (kappa, lambda) = (0.9, 0.15); sets R and Z have lambda = 0.3 and are reported for information.
    let mut l11_min = f64::INFINITY;
    let mut l11_where = String::from("none");
    let mut neg_count = 0usize;
    for r in &lowest {
        rep.note(format!("  (a) {:12} xi={} M2={:<7} most negative real eigenvalue of A: mu_min={:>13.6e}", r.0, r.1, r.2, r.3));
        if r.3 < 0.0 {
            neg_count += 1;
            let l11 = 0.5 / (-r.3);
            if l11 < l11_min {
                l11_min = l11;
                l11_where = format!("{} (xi={}, M2={})", r.0, r.1, r.2);
            }
        }
    }
    rep.note(format!("  (a) {} of {} (channel, gauge, M2) operators A have a negative real eigenvalue: in those channels the zeugon attracts a pair of one species; the smallest zeugon coupling at which mho_1 mho_1 would pair is {:.4} ({}), and mho_2 mho_2 needs four times more", neg_count, lowest.len(), l11_min, l11_where));
    let mut pa_min = f64::INFINITY;
    let mut pa_where = String::from("none");
    for r in mixed_pa.iter().filter(|r| r.0 == "A") {
        if r.4 < pa_min {
            pa_min = r.4;
            pa_where = format!("{} (xi={}, M2={})", r.3, r.1, r.2);
        }
    }
    for sn in ["R", "Z"] {
        let m = mixed_pa.iter().filter(|r| r.0 == sn).map(|r| r.4).fold(f64::INFINITY, f64::min);
        rep.note(format!("  (b) set {}: most negative real eigenvalue of lambda A + kappa A_contact over all channels, both gauges, M2 = 0, 0.0064: {:.4e}", sn, m));
    }
    rep.note(format!("  (b) set A: most negative real eigenvalue of 0.15 A + 0.9 A_contact over all channels, both gauges, M2 = 0, 0.0064: {:.4e} ({}); a mixed particle-antiparticle channel would need -1", pa_min, pa_where));
    let mut lpa_min = f64::INFINITY;
    let mut lpa_where = String::from("none");
    for r in results.iter().filter(|r| !r.0.starts_with("J0-even")) {
        if r.3 < lpa_min {
            lpa_min = r.3;
            lpa_where = format!("{} (xi={}, M2={})", r.0, r.1, r.2);
        }
    }
    rep.note(format!("  (c) smallest critical coupling lambda_c = 1/mu_max of A among the channels other than J0-even: {:.4} ({}); the particle-antiparticle channel of mho_1 in that channel needs lambda_c/2 = {:.4}", lpa_min, lpa_where, 0.5 * lpa_min));
    rep.check("CH09-rs", l11_min > 0.15 && pa_min > -1.0 && 0.5 * lpa_min > 0.15,
        format!("set A (kappa 0.9, lambda 0.15) is stable, in both gauges and for M2 = 0, 0.0064, 0.04 (0, 0.0064 for (b)), in the channels outside the mixed-pair competition: (a) pairs of one species need lambda >= {:.4} (mho_1 mho_1, {}); (b) the mixed particle-antiparticle channels have the lowest eigenvalue {:.4e} > -1 ({}); (c) the particle-antiparticle channels of one species other than the Dirac mass need lambda >= {:.4} ({})",
            l11_min, l11_where, pa_min, pa_where, 0.5 * lpa_min, lpa_where));


    // CH10: a quartic term of ONE species, G_11 J_1.J_1 + G_22 J_2.J_2 (assumption AS-NOSAME sets both to zero).  It is the
    // local limit of the exchange of a vector of charges e_i with C_ij = e_i e_j (only the ratios matter), so its ladder
    // kernels follow the zeugon rule above with the charge products replaced by the coefficients: a channel between the
    // fields a and b gets the contact operator of the mixed pair times C_ab/C_12, with the sign of charge conjugation.
    // With r_i = -G_ii/G_4f this gives: pair mho_i mho_i: -2 r_i kappa A_contact; particle-antiparticle channel of
    // mho_i: +2 r_i kappa A_contact; Dirac mass of mho_i (J0-even): the constant kernel 2 r_i kappa (program samesp).
    // Combined with the zeugon: -2 B_i and +2 B_i, B_1 = lambda A + r_1 kappa A_contact, B_2 = (lambda/4) A + r_2 kappa
    // A_contact.  For set A, both gauges and M2 = 0, 0.0064, the window of r_i in which no channel of (a) or (c) is
    // unstable is computed with the rank of A_contact (contact_thresholds); the zeugon itself has r_1 = 1, r_2 = 1/4.
    {
        let (kap, lam) = (0.9, 0.15);
        let mut jobs = Vec::new();
        for sp in 0..2usize {
            for &xi in &[1.0, 0.0] {
                for &m2 in &[0.0, 0.0064] {
                    for ci in 0..CHANNELS.len() {
                        jobs.push((sp, xi, m2, ci));
                    }
                }
            }
        }
        let out: Vec<(usize, f64, f64, usize, f64, f64)> = std::thread::scope(|sc| {
            let chunks: Vec<_> = jobs.chunks((jobs.len() + 7) / 8).map(|c| c.to_vec()).collect();
            let hs: Vec<_> = chunks
                .into_iter()
                .map(|chunk| {
                    let (grid, tabs) = (&grid, &tabs);
                    sc.spawn(move || {
                        chunk
                            .into_iter()
                            .map(|(sp, xi, m2, ci)| {
                                let ch = &CHANNELS[ci];
                                let tb = &tabs[ci];
                                let az = operator(ch, tb, grid, m2, xi);
                                let kk = contact_kk(ch, tb);
                                let li = if sp == 0 { lam } else { 0.25 * lam };
                                let (dn, up) = contact_window(&az, &kk, grid, li, kap, !ch.name.starts_with("J0-even"));
                                (sp, xi, m2, ci, dn, up)
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            hs.into_iter().flat_map(|h| h.join().expect("CH10 thread")).collect()
        });
        let mut csv10 = String::from("species,xi,M2,channel,r_dn,r_up\n");
        let mut win: [(f64, f64, String, String); 2] = std::array::from_fn(|_| (f64::NEG_INFINITY, f64::INFINITY, String::new(), String::new()));
        for &(sp, xi, m2, ci, dn, up) in &out {
            csv10.push_str(&format!("{},{},{},{},{:.12e},{:.12e}\n", sp + 1, xi, m2, CHANNELS[ci].name, dn, up));
            let w = &mut win[sp];
            if dn > w.0 {
                w.0 = dn;
                w.2 = format!("{} xi={} M2={}", CHANNELS[ci].name, xi, m2);
            }
            if up < w.1 {
                w.1 = up;
                w.3 = format!("{} xi={} M2={}", CHANNELS[ci].name, xi, m2);
            }
        }
        fs::write(format!("{}/same_species_contact.csv", ddir), csv10).expect("write CH10 csv");
        // verification at the limiting channel: direct eigenvalues of B just inside and just outside the window
        let mut ver_ok = true;
        let mut ver = Vec::new();
        for sp in 0..2usize {
            let li = if sp == 0 { lam } else { 0.25 * lam };
            for (r, side) in [(win[sp].1, &win[sp].3), (win[sp].0, &win[sp].2)] {
                if !r.is_finite() {
                    continue;
                }
                let parts: Vec<&str> = side.split(' ').collect();
                let ci = CHANNELS.iter().position(|c| c.name == parts[0]).expect("channel");
                let xi: f64 = parts[1][3..].parse().expect("xi");
                let m2: f64 = parts[2][3..].parse().expect("M2");
                let az = operator(&CHANNELS[ci], &tabs[ci], &grid, m2, xi);
                let ac = contact_operator(&CHANNELS[ci], &tabs[ci], &grid);
                let ext = |rr: f64| -> f64 {
                    let b = combine(&az, &ac, li, rr * kap);
                    let (mx, _, _, mn) = leading_and_lowest(&b);
                    if CHANNELS[ci].name.starts_with("J0-even") { -mn } else { mx.max(-mn) }
                };
                let (inside, outside) = (ext(0.999 * r), ext(1.001 * r));
                ver_ok &= inside < 0.5 && outside > 0.5;
                ver.push(format!("species {} r = {:.4} ({}): largest |eigenvalue| of B at 0.999 r {:.6}, at 1.001 r {:.6}", sp + 1, r, side, inside, outside));
            }
        }
        for v in &ver {
            rep.note(format!("  CH10 {}", v));
        }
        // the same windows on the small grid of the Python cross-check (xi = 1, 0; M2 = 0)
        let mut sx10 = String::from("species,xi,M2,channel,r_dn,r_up\n");
        for (ch, _) in CHANNELS.iter().zip(tabs.iter()) {
            let tsm = tables(&g, ch, 16);
            let kk = contact_kk(ch, &tsm);
            for sp in 0..2usize {
                let li = if sp == 0 { lam } else { 0.25 * lam };
                for &xi in &[1.0, 0.0] {
                    let az = operator(ch, &tsm, &small, 0.0, xi);
                    let (dn, up) = contact_window(&az, &kk, &small, li, kap, !ch.name.starts_with("J0-even"));
                    sx10.push_str(&format!("{},{},{},{},{:.15e},{:.15e}\n", sp + 1, xi, 0.0, ch.name, dn, up));
                }
            }
        }
        fs::write(format!("{}/small_same_species_contact.csv", ddir), sx10).expect("write small CH10 csv");
        rep.check("CH10-rs", ver_ok && win[0].0 < 0.0 && win[0].1 > 0.0 && win[1].0 < 0.0 && win[1].1 > 0.0,
            format!("a quartic term of one species, G_ii J_i.J_i with r_i = -G_ii/G_4f (the zeugon has r_1 = 1, r_2 = 1/4): at set A (kappa 0.9, lambda 0.15), both gauges, M2 = 0 and 0.0064, no pair of one species and no particle-antiparticle channel of one species other than the scalar and pseudoscalar Dirac masses (J0-even, J0-even-g5) is unstable (at r = 0 by CH09) for {:.4} < r_1 < {:.4} (limits from {} and {}) and {:.4} < r_2 < {:.4} (limits from {} and {}); the limits are confirmed by direct eigenvalues of B just inside and just outside them",
                win[0].0, win[0].1, win[0].2, win[0].3, win[1].0, win[1].1, win[1].2, win[1].3));
    }
    rep.note(format!("# {} PASS, {} FAIL; run time {:.1} s", rep.npass, rep.nfail, t0.elapsed().as_secs_f64()));
    fs::write(format!("{}/reports/channels_rust.txt", base), rep.lines.join("\n") + "\n").expect("write report");
}
