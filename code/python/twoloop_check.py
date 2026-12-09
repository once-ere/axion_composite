#!/usr/bin/env python3
"""twoloop_check.py -- PROJECT axion_composite: independent check of the full two-loop functional of the
condensation of the two dark-spinor species (the Rust program `twoloop`).

WHY: the condensation document computes the pair amplitude with the CJT potential, which keeps only the PAIRING part of
the one-zeugon exchange.  The Rust program adds the NORMAL part (wave-function factors A_1(p), A_2(p) of the two
species) and the zeugon's own energy.  This program repeats the decisive numbers in a second language by a different
route: every kernel is computed by NUMERICAL angular integration of the four-dimensional integrand (no closed form of
an angular average is used), on a different grid, and the equations are solved by damped Picard iteration (Rust uses
Newton's method).  Standard library only.

UNITS AND CONVENTIONS (those of the condensation document): Euclidean momenta, sharp cutoff k^2 <= 1;
lambda = alpha_eff/pi, kappa = G/(4 pi^2); integrals Int = Int_0^1 dk^2 k^2 = Int dt k^4 with t = ln k^2;
energies V = Vt/(16 pi^2).  Zeugon charges in the Nambu-Gorkov basis: q1 = 2, qbar2 = 1, so lambda_1 = 2 lambda,
lambda_2 = lambda/2.  The zeugon propagator D_munu(l) = [delta_munu - (1 - xi) l_mu l_nu / l^2]/(l^2 + M^2), xi = 1
(Feynman) or 0 (Landau).

KERNELS (angular average <f> = (2/pi) Int_0^pi dtheta sin^2(theta) f(theta), l = p - k):
  Dbar(p,k) = <1/(l^2 + M^2)>,
  t(p,k)    = <(2 k_mu p_nu - delta_munu k.p) D_munu(l)>:
     Feynman  T = -2 k.p/(l^2 + M^2); written as -(b^2/a) <cos^2(theta)/(l^2 + M^2)>, a = p^2 + k^2 + M^2,
              b = 2 p k (an exact rewriting with <cos theta> = 0 that has no cancellation),
     Landau   T = [-k.p - 2 (k.l)(p.l)/l^2]/(l^2 + M^2), with l^2 = (p - k)^2 + 4 p k sin^2(theta/2),
              k.l = k (p - k) - 2 p k sin^2(theta/2), p.l = p (p - k) + 2 p k sin^2(theta/2).
  The scalar (pairing, Dirac-mass) kernels carry the factor g_f = 1 (Feynman) or 3/4 (Landau).
  Every row is integrated in k with product integration around k = p (kink or narrow peak), then symmetrized.

EQUATIONS (stationarity of the functional; W = k^2 A1 A2 + Sigma^2, s = Sigma/W, v1 = A2/W, v2 = A1/W):
  Sigma(p) = Int [kappa + g_f lambda Dbar(p,k)] s(k),   A_a(p) = 1 - (lambda_a/(4 p^2)) Int t(p,k) v_a(k);
  stationary value Vt = Int [-4 ln(W/k^2) + 4 - 2 k^2 (A1 + A2)/W]; normal vacuum (Sigma = 0)
  Vt_N = Int [-4 ln(A1 A2) + 4 - 2/A1 - 2/A2].
  Dirac-mass phase of mho_1 (massless zeugon): W1 = k^2 A1^2 + B1^2, u1 = B1/W1, v1 = A1/W1, v2 = 1/(k^2 A2),
  B1(p) = 2 lambda g_f Int Dbar(p,k;0) u1(k), value Int [-2 ln(W1/k^2) + 2 - 2 k^2 A1/W1 - 4 ln A2 + 2 - 2/A2].
  Energy of the paired vacuum relative to the normal one: E1 + V_N2 + Gamma_Z(M), with
  E1 = Vt_paired(D_M) - Vt_normal(D_M), V_N2 = Vt_normal(D_M) - Vt_normal(D_0) - HF1,
  HF1 = (1/2) Sum_a lambda_a Int Int v0_a [t_M - t_0] v0_a (v0 of the normal vacuum at D_0),
  Gamma_Z(M) = (n/2) Int_0^1 dl^2 l^2 [ln(1 + M^2/l^2) - M^2/(l^2 + M^2)] / (16 pi^2), n = 4 (Feynman), 3 (Landau).

GRID: t = ln k^2 in [-23, 0] (k^2 >= 1e-10), 20 panels of 8 Gauss-Legendre nodes (Rust: [-40, 0], 400 nodes).  The
part k^2 < 1e-10 contributes at most of order (1e-10/Sigma^2)^2 to the quantities compared below.

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/twoloop_python.txt):
  TP01  the numerical angular kernels against textbook limits: massless Dbar = 1/max(p^2, k^2), massless Feynman
        t = -min(p^2,k^2)/max(p^2,k^2), massless Landau t = 0, and Dbar(0,k) = 1/(k^2 + M^2) (tolerance 1e-10)
  TP02  Gamma_Z(M): quadrature against the closed form n [ln(1+M^2) - M^2 + M^4 ln(1 + 1/M^2)]/(64 pi^2) (1e-10)
  TP03  set A (kappa 0.9, lambda 0.15), Feynman gauge: CJT Sigma(0) and V, two-loop Sigma(0), A_a near p = 0,
        E1, V_N2 and the paired energy, against the Rust file data/twoloop/energies.csv (tolerances 1e-4 for
        amplitudes and factors, 1e-3 for energies, fixed before the run)
  TP04  the same for set A in the Landau gauge
  TP05  Dirac-mass phase of mho_1 (massless zeugon) for lambda = 0.15 and 0.3 in both gauges: CJT and two-loop m(0)
        and V against Rust; the mass is absent exactly where Rust finds none
  TP06  the order of the vacua of set A in both gauges: the paired vacuum lies below the normal one with the full
        two-loop functional (paired energy < 0)
  TP07  sets R (kappa 0.45, lambda 0.3) and Z (kappa 0, lambda 0.3), Feynman gauge: the CJT pair amplitude agrees with
        Rust, and with the wave-function factors the pairing disappears in both programs
  TP08  set R, Landau gauge: amplitudes and energies against Rust; the paired vacuum lies above the normal one; the
        CJT values of the refined rule differ from those of the plain rule of the condensation document by more than
        one per cent
RUN: python3 code/python/twoloop_check.py   (about one minute; uses the cores of the machine for the kernels)
"""
import math
import os
import sys
import time
from multiprocessing import Pool

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
PI2 = math.pi * math.pi
T0, NPAN, NPER = -23.0, 20, 8


def gauss_legendre(n):
    """nodes and weights of the n-point Gauss-Legendre rule on [-1, 1] (Newton iteration on P_n)"""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2.0 / ((1.0 - x * x) * dp * dp))
    return xs, ws


GX, GW = gauss_legendre(NPER)
AX, AW = gauss_legendre(12)
# angular panels graded towards theta = 0: [pi/2, pi], [pi/4, pi/2], ..., [pi 2^-24, pi 2^-23], [0, pi 2^-24]
ANG = []
_hi = math.pi
for _j in range(25):
    _lo = 0.0 if _j == 24 else 0.5 * _hi
    _c, _h = 0.5 * (_hi + _lo), 0.5 * (_hi - _lo)
    for _x, _w in zip(AX, AW):
        th = _c + _h * _x
        ANG.append((th, _h * _w * (2.0 / math.pi) * math.sin(th) ** 2, math.sin(0.5 * th) ** 2, math.cos(th)))
    _hi = _lo


def kern_pair(p2, k2, m2, landau):
    """(Dbar, t) at (p^2, k^2; M^2) by numerical angular integration"""
    p, k = math.sqrt(p2), math.sqrt(k2)
    a, b = p2 + k2 + m2, 2.0 * p * k
    d = tf = tl = 0.0
    for th, w, sh2, c in ANG:
        l2 = (p - k) ** 2 + 4.0 * p * k * sh2
        den = l2 + m2
        d += w / den
        if landau:
            if l2 == 0.0:
                continue
            kl = k * (p - k) - 2.0 * p * k * sh2
            pl = p * (p - k) + 2.0 * p * k * sh2
            tl += w * (-p * k * c - 2.0 * kl * pl / l2) / den
        else:
            tf += w * c * c / den
    return d, (tl if landau else -(b * b / a) * tf)


def grid():
    h = -T0 / NPAN
    t, wk = [], []
    for q in range(NPAN):
        a = T0 + q * h
        for x, w in zip(GX, GW):
            tt = a + 0.5 * h * (x + 1.0)
            t.append(tt)
            wk.append(0.5 * h * w * math.exp(2.0 * tt))  # measure dt k^4
    return t, wk, h


TG, WK, H = grid()
N = len(TG)
K2 = [math.exp(x) for x in TG]


def row(args):
    """row i of the kernel matrices M_ij = w_j k_j^4 K(p_i, k_j), with product integration near k = p_i"""
    i, m2, landau = args
    p2 = K2[i]
    dr, tr = [0.0] * N, [0.0] * N
    for j in range(N):
        d, t = kern_pair(p2, K2[j], m2, landau)
        dr[j], tr[j] = WK[j] * d, WK[j] * t
    ti, pi = TG[i], i // NPER
    for q in range(max(pi - 1, 0), min(pi + 1, NPAN - 1) + 1):
        a, b = T0 + q * H, T0 + (q + 1) * H
        tn = TG[q * NPER:(q + 1) * NPER]
        cuts = {a, b}
        if a < ti < b:
            cuts.add(ti)
        for m in range(13):
            for c in (ti - H * 0.5 ** m, ti + H * 0.5 ** m):
                if a < c < b:
                    cuts.add(c)
        cuts = sorted(cuts)
        wd, wt = [0.0] * NPER, [0.0] * NPER
        for c0, c1 in zip(cuts[:-1], cuts[1:]):
            mid, half = 0.5 * (c0 + c1), 0.5 * (c1 - c0)
            for x, w in zip(GX, GW):
                tt = mid + half * x
                kk = math.exp(tt)
                d, t = kern_pair(p2, kk, m2, landau)
                base = half * w * kk * kk
                for j in range(NPER):
                    lj = 1.0
                    for m in range(NPER):
                        if m != j:
                            lj *= (tt - tn[m]) / (tn[j] - tn[m])
                    wd[j] += base * d * lj
                    wt[j] += base * t * lj
        for j in range(NPER):
            dr[q * NPER + j], tr[q * NPER + j] = wd[j], wt[j]
    return dr, tr


def kernels(pool, m2, landau):
    rows = pool.map(row, [(i, m2, landau) for i in range(N)])
    dk = [r[0] for r in rows]
    tr = [r[1] for r in rows]
    for mtx in (dk, tr):  # symmetrize K_ij = M_ij / w_j
        for i in range(N):
            for j in range(i + 1, N):
                ks = 0.5 * (mtx[i][j] / WK[j] + mtx[j][i] / WK[i])
                mtx[i][j], mtx[j][i] = ks * WK[j], ks * WK[i]
    return dk, tr


def mv(m, x):
    return [sum(a * b for a, b in zip(r, x)) for r in m]


def solve_paired(dk, tr, kappa, lg, l1, l2, x0, iters=20000, damp=0.5):
    """damped Picard iteration for (Sigma, A1, A2); returns the solution and the number of iterations"""
    S, A1, A2 = list(x0[0]), list(x0[1]), list(x0[2])
    for it in range(iters):
        W = [K2[i] * A1[i] * A2[i] + S[i] ** 2 for i in range(N)]
        s = [S[i] / W[i] for i in range(N)]
        v1 = [A2[i] / W[i] for i in range(N)]
        v2 = [A1[i] / W[i] for i in range(N)]
        c = kappa * sum(WK[j] * s[j] for j in range(N))
        ds = mv(dk, s)
        Sn = [c + lg * ds[i] for i in range(N)]
        t1 = mv(tr, v1) if l1 else [0.0] * N
        t2 = mv(tr, v2) if l2 else [0.0] * N
        A1n = [1.0 - l1 * t1[i] / (4.0 * K2[i]) for i in range(N)]
        A2n = [1.0 - l2 * t2[i] / (4.0 * K2[i]) for i in range(N)]
        ch = max(max(abs(Sn[i] - S[i]) for i in range(N)) / max(abs(x0[0][0]), 1e-300),
                 max(abs(A1n[i] - A1[i]) for i in range(N)), max(abs(A2n[i] - A2[i]) for i in range(N)))
        S = [S[i] + damp * (Sn[i] - S[i]) for i in range(N)]
        A1 = [A1[i] + damp * (A1n[i] - A1[i]) for i in range(N)]
        A2 = [A2[i] + damp * (A2n[i] - A2[i]) for i in range(N)]
        if ch < 1e-13:
            return (S, A1, A2), it + 1, True
    return (S, A1, A2), iters, False


def v_paired(S, A1, A2):
    return sum(WK[i] * (-4.0 * math.log((K2[i] * A1[i] * A2[i] + S[i] ** 2) / K2[i]) + 4.0
                        - 2.0 * K2[i] * (A1[i] + A2[i]) / (K2[i] * A1[i] * A2[i] + S[i] ** 2)) for i in range(N))


def v_normal(A1, A2):
    return sum(WK[i] * (-4.0 * math.log(A1[i] * A2[i]) + 4.0 - 2.0 / A1[i] - 2.0 / A2[i]) for i in range(N))


def sigma0(S, A1, A2, kappa, lg, m2):
    """the gap equation at p = 0 (Dbar(0,k) by the same angular routine)"""
    tot = 0.0
    for j in range(N):
        d0, _ = kern_pair(0.0, K2[j], m2, False)
        sj = S[j] / (K2[j] * A1[j] * A2[j] + S[j] ** 2)
        tot += WK[j] * (kappa + lg * d0) * sj
    return tot


def solve_mass(dk, tr, lg, l1, l2, iters=20000, damp=0.5):
    B, A1, A2 = [0.3] * N, [1.0] * N, [1.0] * N
    for it in range(iters):
        W1 = [K2[i] * A1[i] ** 2 + B[i] ** 2 for i in range(N)]
        u = [B[i] / W1[i] for i in range(N)]
        v1 = [A1[i] / W1[i] for i in range(N)]
        v2 = [1.0 / (K2[i] * A2[i]) for i in range(N)]
        Bn = [lg * x for x in mv(dk, u)]
        t1 = mv(tr, v1) if l1 else [0.0] * N
        t2 = mv(tr, v2) if l2 else [0.0] * N
        A1n = [1.0 - l1 * t1[i] / (4.0 * K2[i]) for i in range(N)]
        A2n = [1.0 - l2 * t2[i] / (4.0 * K2[i]) for i in range(N)]
        ch = max(max(abs(Bn[i] - B[i]) for i in range(N)) / 0.1,
                 max(abs(A1n[i] - A1[i]) for i in range(N)), max(abs(A2n[i] - A2[i]) for i in range(N)))
        B = [B[i] + damp * (Bn[i] - B[i]) for i in range(N)]
        A1 = [A1[i] + damp * (A1n[i] - A1[i]) for i in range(N)]
        A2 = [A2[i] + damp * (A2n[i] - A2[i]) for i in range(N)]
        if ch < 1e-13:
            break
    m0 = 0.0
    for j in range(N):
        d0, _ = kern_pair(0.0, K2[j], 0.0, False)
        m0 += WK[j] * lg * d0 * B[j] / (K2[j] * A1[j] ** 2 + B[j] ** 2)
    val = sum(WK[i] * (-2.0 * math.log((K2[i] * A1[i] ** 2 + B[i] ** 2) / K2[i]) + 2.0
                       - 2.0 * K2[i] * A1[i] / (K2[i] * A1[i] ** 2 + B[i] ** 2) - 4.0 * math.log(A2[i]) + 2.0
                       - 2.0 / A2[i]) for i in range(N))
    return m0, val, it + 1, ch < 1e-13


def gamma_z_quad(m2, npol):
    """(n/2) Int_0^1 dl^2 l^2 [ln(1+M^2/l^2) - M^2/(l^2+M^2)] / (16 pi^2), Gauss-Legendre in ln l^2 on 60 panels"""
    x, w = gauss_legendre(16)
    tot, h = 0.0, 60.0 / 120
    for q in range(120):
        a = -60.0 + q * h
        for xi, wi in zip(x, w):
            t = a + 0.5 * h * (xi + 1.0)
            l2 = math.exp(t)
            tot += 0.5 * h * wi * l2 * l2 * (math.log1p(m2 / l2) - m2 / (l2 + m2))
    return npol / 2.0 * tot / (16.0 * PI2)


def gamma_z_closed(m2, npol):
    return npol * (math.log1p(m2) - m2 + m2 * m2 * math.log1p(1.0 / m2)) / (64.0 * PI2)


def main():
    t_start = time.time()
    lines = []
    npass = nfail = 0

    def check(cid, ok, text):
        nonlocal npass, nfail
        npass, nfail = npass + bool(ok), nfail + (not ok)
        ln = "CHECK %s %s  %s" % (cid, "PASS" if ok else "FAIL", text)
        print(ln, flush=True)
        lines.append(ln)

    def note(text):
        print(text, flush=True)
        lines.append(text)

    note("# twoloop_check.py: independent check of the full two-loop functional (numerical angular kernels, Picard)")
    note("# grid: t = ln k^2 in [%g, 0], %d panels of %d Gauss-Legendre nodes, %d nodes" % (T0, NPAN, NPER, N))
    rust = [[float(v) for v in ln.split(",")] for ln in
            open(os.path.join(ROOT, "data", "twoloop", "energies.csv")).read().splitlines()[1:]]
    # rows: 0 A Feynman, 1 A Landau, 2 R Feynman (lambda 0.3: the mass-phase columns of lambda 0.3 Feynman)

    # TP01 the angular routine against textbook limits
    e01 = 0.0
    for p2, k2 in ((0.3, 0.7), (1e-6, 0.4), (0.2, 1e-8), (0.5, 0.5001)):
        d, tf = kern_pair(p2, k2, 0.0, False)
        _, tl = kern_pair(p2, k2, 0.0, True)
        e01 = max(e01, abs(d * max(p2, k2) - 1.0), abs(tf / (-min(p2, k2) / max(p2, k2)) - 1.0), abs(tl))
    for k2, m2 in ((0.3, 5e-3), (1e-4, 7e-3)):
        d, _ = kern_pair(0.0, k2, m2, False)
        e01 = max(e01, abs(d * (k2 + m2) - 1.0))
    check("TP01-py", e01 < 1e-10, "numerical angular averages against textbook limits (massless Dbar = 1/max, "
          "massless Feynman t = -min/max, massless Landau t = 0, Dbar(0,k) = 1/(k^2+M^2)): max deviation %.1e" % e01)

    # TP02 Gamma_Z
    e02 = 0.0
    for m2 in (6.848568e-3, 4.842853e-3, 1e-5):
        for npol in (3.0, 4.0):
            e02 = max(e02, abs(gamma_z_quad(m2, npol) / gamma_z_closed(m2, npol) - 1.0))
    check("TP02-py", e02 < 1e-10, "Gamma_Z(M): quadrature against n[ln(1+M^2) - M^2 + M^4 ln(1+1/M^2)]/(64 pi^2): "
          "max relative deviation %.1e" % e02)

    docbg = [[float(v) for v in ln.split(",")] for ln in
             open(os.path.join(ROOT, "data", "masschannel", "backgrounds.csv")).read().splitlines()[1:]]
    rel = lambda a, b: abs(a - b) / abs(b)
    sets = {0: "A", 1: "R", 2: "Z"}
    out = {}
    with Pool(min(os.cpu_count() or 1, 16)) as pool:
        k0 = {}
        for landau in (False, True):
            tk = time.time()
            k0[landau] = kernels(pool, 0.0, landau)
            note("# massless %s kernels: %.1f s" % ("Landau" if landau else "Feynman", time.time() - tk))
        # the paired cases A, R, Z in both gauges (Z Landau has no CJT pair: M = 0, skipped as in Rust)
        for ri, r in enumerate(rust):
            if r[5] == 0.0:
                continue
            landau = r[1] != 1.0
            gname = "Landau" if landau else "Feynman"
            gf, npol = (0.75, 3.0) if landau else (1.0, 4.0)
            kappa, lam = r[2], r[3]
            l1, l2 = 2.0 * lam, 0.5 * lam
            m2 = r[4] ** 2
            tk = time.time()
            dk, tr = kernels(pool, m2, landau)
            lg = gf * lam
            ones = [1.0] * N
            # CJT (lambda_a = 0) with the refined rule, from a constant amplitude
            xc, itc, okc = solve_paired(dk, tr, kappa, lg, 0.0, 0.0, ([r[5]] * N, ones, ones))
            sig_c = sigma0(*xc, kappa, lg, m2)
            v_c = v_paired(*xc) / (16.0 * PI2)
            # two-loop paired and normal vacua with the same zeugon
            xp, itp, okp = solve_paired(dk, tr, kappa, lg, l1, l2, xc)
            xn, itn, okn = solve_paired(dk, tr, 0.0, 0.0, l1, l2, ([0.0] * N, ones, ones))
            sig_p = sigma0(*xp, kappa, lg, m2)
            e1 = (v_paired(*xp) - v_normal(xn[1], xn[2])) / (16.0 * PI2)
            # the normal vacuum at D_0 (massless zeugon) and HF1
            tr0 = k0[landau][1]
            x0s, _, ok0 = solve_paired(k0[landau][0], tr0, 0.0, 0.0, l1, l2, ([0.0] * N, ones, ones))
            a10, a20 = x0s[1], x0s[2]
            vn0 = v_normal(a10, a20)
            v10 = [1.0 / (K2[i] * a10[i]) for i in range(N)]
            v20 = [1.0 / (K2[i] * a20[i]) for i in range(N)]
            dtr = [[tr[i][j] - tr0[i][j] for j in range(N)] for i in range(N)]
            d1, d2 = mv(dtr, v10), mv(dtr, v20)
            hf1 = 0.5 * sum(WK[i] * (l1 * v10[i] * d1[i] + l2 * v20[i] * d2[i]) for i in range(N))
            vn2 = (v_normal(xn[1], xn[2]) - vn0 - hf1) / (16.0 * PI2)
            gz = gamma_z_quad(m2, npol)
            paired = sig_p > 1e-8
            vpair = e1 + vn2 + gz if paired else 0.0
            conv = okc and okp and okn and ok0
            doc = [b for b in docbg if b[0] == r[0] and b[1] == r[1]][0]
            tag = "%s %s" % (sets[int(r[0])], gname)
            note("CASE set %-9s: CJT (refined) Sigma(0) = %.7e (Rust %.7e; document rule %.7e), V = %.6e (Rust %.6e; "
                 "document rule %.6e) | two-loop Sigma(0) = %.4e (Rust %.4e), A1 = %.6f, A2 = %.6f at p^2 = %.1e (Rust "
                 "p -> 0: %.6f, %.6f) | E1 = %.6e (Rust %.6e), V_N2 = %.4e (Rust %.4e), Gamma_Z = %.4e, paired energy "
                 "%.6e (Rust %.6e) | Picard %d/%d/%d iterations, %.1f s"
                 % (tag, sig_c, r[5], doc[4], v_c, r[6], doc[6], sig_p, r[7], xp[1][0], xp[2][0], K2[0], r[8], r[9],
                    e1, r[12], vn2, r[13], gz, vpair, r[15], itc, itp, itn, time.time() - tk))
            out[tag] = dict(conv=conv, sig_c=sig_c, v_c=v_c, sig_p=sig_p, a1=xp[1][0], a2=xp[2][0], e1=e1, vn2=vn2,
                            vpair=vpair, paired=paired, r=r, doc=doc)
        # the Dirac-mass phase of mho_1 with a massless zeugon, lambda = 0.15 and 0.3, both gauges
        mass = {}
        for ri in range(4):
            r = rust[ri]
            landau = r[1] != 1.0
            lm = r[3]
            gf = 0.75 if landau else 1.0
            dk0, tr0 = k0[landau]
            m0c, vc, itc, okc = solve_mass(dk0, tr0, 2.0 * lm * gf, 0.0, 0.0)
            m02, v2, it2, ok2 = solve_mass(dk0, tr0, 2.0 * lm * gf, 2.0 * lm, 0.5 * lm)
            # the reference: the normal vacuum at D_0 with the wave-function factors
            x0s, _, ok0 = solve_paired(dk0, tr0, 0.0, 0.0, 2.0 * lm, 0.5 * lm, ([0.0] * N, [1.0] * N, [1.0] * N))
            vn0 = v_normal(x0s[1], x0s[2])
            hc, h2 = m0c > 1e-9, m02 > 1e-9
            vcj = vc / (16.0 * PI2) if hc else 0.0
            v2l = (v2 - vn0) / (16.0 * PI2) if h2 else 0.0
            tag = "lambda %.2f %s" % (lm, "Landau" if landau else "Feynman")
            note("MASS PHASE %s: CJT m(0) = %.7e (Rust %.7e), V = %.6e (Rust %.6e) | two-loop m(0) = %.4e (Rust %.4e), "
                 "V = %.6e (Rust %.6e) | Picard %d/%d iterations" % (tag, m0c if hc else 0.0, r[20], vcj, r[21],
                                                                     m02 if h2 else 0.0, r[22], v2l, r[23], itc, it2))
            mass[tag] = dict(ok=okc and ok2 and ok0, hc=hc, h2=h2, m0c=m0c, vcj=vcj, m02=m02, v2l=v2l, r=r)

    def agree(o):
        r = o["r"]
        return max(rel(o["sig_c"], r[5]), rel(o["sig_p"], r[7]), rel(o["a1"], r[8]), rel(o["a2"], r[9])), \
            max(rel(o["v_c"], r[6]), rel(o["e1"], r[12]), rel(o["vn2"], r[13]), rel(o["vpair"], r[15]))
    for k, (tag, gname) in enumerate((("A Feynman", "Feynman"), ("A Landau", "Landau"))):
        o = out[tag]
        amp, en = agree(o)
        check("TP0%d-py" % (3 + k), o["conv"] and o["paired"] and amp < 1e-4 and en < 1e-3,
              "set A, %s gauge, against Rust: every Picard iteration converged (%s); amplitudes and wave-function "
              "factors agree to %.1e (criterion 1e-4), energies (CJT V, E1, V_N2, paired energy) to %.1e "
              "(criterion 1e-3)" % (gname, o["conv"], amp, en))
    ok5, txt5 = True, []
    for tag, m in mass.items():
        r = m["r"]
        cj = (rel(m["m0c"], r[20]) < 1e-4 and rel(m["vcj"], r[21]) < 1e-3) if r[20] > 0 else not m["hc"]
        tl = (rel(m["m02"], r[22]) < 1e-4 and rel(m["v2l"], r[23]) < 1e-3) if r[22] > 0 else not m["h2"]
        ok5 &= m["ok"] and cj and tl
        txt5.append("%s: CJT %s, two-loop %s" % (tag, "m(0) %.5f" % m["m0c"] if m["hc"] else "no mass",
                                                  "m(0) %.5f" % m["m02"] if m["h2"] else "no mass"))
    check("TP05-py", ok5, "Dirac-mass phase of mho_1 with a massless zeugon: CJT and two-loop masses (to 1e-4) and "
          "energies (to 1e-3) agree with Rust, and a mass is absent exactly where Rust finds none: " + "; ".join(txt5))
    check("TP06-py", out["A Feynman"]["vpair"] < 0.0 and out["A Landau"]["vpair"] < 0.0,
          "set A: the paired vacuum lies below the normal one with the full two-loop functional in both gauges "
          "(paired energy Feynman %.4e, Landau %.4e)" % (out["A Feynman"]["vpair"], out["A Landau"]["vpair"]))
    ok7 = all(out[t]["conv"] and not out[t]["paired"] and out[t]["r"][7] < 1e-10 and rel(out[t]["sig_c"], out[t]["r"][5]) < 1e-4
              for t in ("R Feynman", "Z Feynman"))
    check("TP07-py", ok7, "sets R and Z, Feynman gauge: the CJT pair amplitude (refined rule) agrees with Rust "
          "(%.1e, %.1e), and with the wave-function factors the pairing disappears in both programs (two-loop "
          "Sigma(0): Python %.1e and %.1e, Rust %.1e and %.1e)"
          % (rel(out["R Feynman"]["sig_c"], out["R Feynman"]["r"][5]), rel(out["Z Feynman"]["sig_c"], out["Z Feynman"]["r"][5]),
             out["R Feynman"]["sig_p"], out["Z Feynman"]["sig_p"], out["R Feynman"]["r"][7], out["Z Feynman"]["r"][7]))
    o = out["R Landau"]
    amp, en = agree(o)
    dsig, dv = rel(o["sig_c"], o["doc"][4]), rel(o["v_c"], o["doc"][6])
    check("TP08-py", o["conv"] and o["paired"] and amp < 1e-4 and en < 1e-3 and o["vpair"] > 0.0 and dsig > 1e-2,
          "set R, Landau gauge: amplitudes agree with Rust to %.1e and energies to %.1e; the paired vacuum lies ABOVE "
          "the normal one with the full two-loop functional (paired energy %.4e); and the CJT values of the refined rule "
          "differ from those of the plain rule of the condensation document by %.1e (Sigma(0)) and %.1e (V): the plain "
          "rule does not resolve the narrow peak of width M of the kernel for this small zeugon mass"
          % (amp, en, o["vpair"], dsig, dv))
    note("# SUMMARY %d PASS, %d FAIL; runtime %.1f s" % (npass, nfail, time.time() - t_start))
    with open(os.path.join(ROOT, "reports", "twoloop_python.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    return 0 if nfail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
