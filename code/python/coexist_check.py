#!/usr/bin/env python3
"""coexist_check.py -- PROJECT axion_composite: independent check, in a second language, of the coexistence program
(the Rust program `coexist`): can the pair condensate of the two dark-spinor species and dynamical Dirac masses be
present together in one vacuum?

WHY: the claim that no vacuum with both a pair condensate and a Dirac mass is reached is a negative claim, and the
author's rule E requires such a claim to be checked in two languages.  This program repeats the search by a different
route: the kernel is computed by NUMERICAL angular integration (no closed form of the angular average), on a different
grid, the one-loop logarithm L is taken from the quasi-particle masses E_+-, and the right-hand sides S_c are its
NUMERICAL derivatives (no closed-form derivative of the determinant); the equations are solved by damped Picard
iteration only (Rust: Picard, then Newton).  Standard library only.

UNITS AND CONVENTIONS (those of the condensation document): Euclidean momenta, sharp cutoff k^2 <= 1;
lambda = ladder coupling of the pair channel, kappa = contact coupling; Int = Int_0^1 dk^2 k^2 = Int dt k^4 with
t = ln k^2; energies V = Vt/(16 pi^2).

EQUATIONS (rainbow CJT; X = (Delta, m_1, m_2) at each momentum):
  quasi-particle masses  E_+-^2 = Delta^2 + s/2 +- r,  s = m_1^2 + m_2^2,  r = sqrt((m_1^2 - m_2^2)^2/4 + Delta^2 (m_1 - m_2)^2),
  with E_-^2 = q^2/E_+^2, q = Delta^2 + m_1 m_2 (their product), and L = 2 ln(1 + E_-^2/k^2) + 2 ln(1 + E_+^2/k^2);
  S_Delta = (1/8) dL/dDelta, S_1 = (1/4) dL/dm_1, S_2 = (1/4) dL/dm_2 (central differences);
  Delta(p) = Int [kappa + g_f lambda Dbar(p,k;M^2)] S_Delta(k),  m_1(p) = Int 2 g_f lambda Dbar S_1,
  m_2(p) = Int (g_f lambda/2) Dbar S_2,  g_f = 1 (Feynman) or 3/4 (Landau);
  energy V = (1/16 pi^2) Int [-L + (1/2)(Delta L_Delta + m_1 L_1 + m_2 L_2)].
  Dbar(p,k;M^2) = <1/((p-k)^2 + M^2)>, <f> = (2/pi) Int_0^pi dtheta sin^2(theta) f.

THE ZEUGON MASS: a vacuum with a pair condensate has the zeugon mass of the Higgs relation M^2 = 2 pi^2 lambda F^2.  This
program finds that mass ITSELF, without the Rust values: for each set and gauge it solves the pure paired vacuum (start
(0.3, 0, 0)) at a trial M^2 (first guess 0.005), computes F^2 of its own pair amplitude with the Pagels-Stokar formula
(the derivative of Delta from the Lagrange interpolant of each panel), and adjusts M^2 by the secant method until
M^2 = 2 pi^2 lambda F^2 to 1e-8 (the kernel is recomputed at every M^2).  If the pair amplitude dies at the first
trial mass, it is tried at M = 0; a set and gauge without a pure paired vacuum has none.  Every start with a pair
amplitude is then solved at this mass; a start that ends without a pair condensate is solved again with a massless
zeugon.  The Higgs relation is therefore imposed on the paired vacuum only: a coexistence vacuum would need its own
mass (assumption AS-COEXF of the documents fixes it from the pair amplitude alone), so a start that reached one would
be reported as a coexistence state at the paired mass.  CC04 compares the mass with Rust.

GRID: t = ln k^2 in [-23, 0], 14 panels of 8 Gauss-Legendre nodes (Rust: [-40, 0], 400 nodes).

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/coexist_python.txt):
  CC01  the identity E_-^2 E_+^2 = (Delta^2 + m_1 m_2)^2, the numerical S against the pure limits
        S_Delta = Delta/(k^2 + Delta^2) and S_1 = m_1/(k^2 + m_1^2) (1e-8), and the angular Dbar against its massless and
        p = 0 limits (1e-10)
  CC02  start by start, the kind of vacuum reached (normal, paired, mass, coexistence) equals the Rust kind, for every
        set and gauge
  CC03  no coexistence vacuum is reached from any start, in any set or gauge (the negative claim)
  CC04  every distinct vacuum: the values at zero momentum and the energy agree with Rust (tolerances 1e-4 and 1e-3,
        fixed before the run), and for paired vacua the zeugon mass found here from the Higgs relation agrees with
        Rust (1e-3)
  CC05  the lowest vacuum of each set and gauge is the one Rust finds, and it is a local minimum (largest eigenvalue of
        the linearized map below one, by power iteration)
RUN: python3 code/python/coexist_check.py   (a few minutes; uses the cores of the machine)
"""
import math
import os
import time
from multiprocessing import Pool

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
PI2 = math.pi * math.pi
T0, NPAN, NPER = -23.0, 14, 8
SETS = (("A", 0.9, 0.15), ("R", 0.45, 0.30), ("Z", 0.0, 0.30))
GAUGES = (("Feynman", 1.0), ("Landau", 0.75))
KINDS = ("normal", "paired", "mass", "coexistence")
STARTS = ((0.3, 1e-3, 1e-3), (1e-3, 0.3, 0.0), (0.1, 0.1, 0.03), (0.1, 0.3, 0.1), (1e-3, 0.0, 0.3), (0.3, 0.0, 0.0),
          (0.0, 0.3, 0.0), (0.0, 0.0, 0.0))  # the same eight starts as the Rust program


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
ANG = []  # angular panels graded towards theta = 0
_hi = math.pi
for _j in range(25):
    _lo = 0.0 if _j == 24 else 0.5 * _hi
    _c, _h = 0.5 * (_hi + _lo), 0.5 * (_hi - _lo)
    for _x, _w in zip(AX, AW):
        th = _c + _h * _x
        ANG.append((_h * _w * (2.0 / math.pi) * math.sin(th) ** 2, math.sin(0.5 * th) ** 2))
    _hi = _lo


def dbar(p2, k2, m2):
    """<1/((p-k)^2 + M^2)> by numerical angular integration, l^2 = (p - k)^2 + 4 p k sin^2(theta/2)"""
    p, k = math.sqrt(p2), math.sqrt(k2)
    return sum(w / ((p - k) ** 2 + 4.0 * p * k * sh2 + m2) for w, sh2 in ANG)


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
    """row i of M_ij = w_j k_j^4 Dbar(p_i, k_j), with product integration near k = p_i"""
    i, m2 = args
    p2 = K2[i]
    dr = [WK[j] * dbar(p2, K2[j], m2) for j in range(N)]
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
        wd = [0.0] * NPER
        for c0, c1 in zip(cuts[:-1], cuts[1:]):
            mid, half = 0.5 * (c0 + c1), 0.5 * (c1 - c0)
            for x, w in zip(GX, GW):
                tt = mid + half * x
                kk = math.exp(tt)
                base = half * w * kk * kk * dbar(p2, kk, m2)
                for j in range(NPER):
                    lj = 1.0
                    for m in range(NPER):
                        if m != j:
                            lj *= (tt - tn[m]) / (tn[j] - tn[m])
                    wd[j] += base * lj
        for j in range(NPER):
            dr[q * NPER + j] = wd[j]
    return dr


def kernel(pool, m2):
    dk = pool.map(row, [(i, m2) for i in range(N)])
    for i in range(N):  # symmetrize K_ij = M_ij / w_j
        for j in range(i + 1, N):
            ks = 0.5 * (dk[i][j] / WK[j] + dk[j][i] / WK[i])
            dk[i][j], dk[j][i] = ks * WK[j], ks * WK[i]
    return dk


# ------------------------------------------------------------------------------------------ local functions
def ell(k2, d, m1, m2):
    """L = 2 ln(1 + E_-^2/k^2) + 2 ln(1 + E_+^2/k^2)"""
    s = m1 * m1 + m2 * m2
    r = math.sqrt(0.25 * (m1 * m1 - m2 * m2) ** 2 + d * d * (m1 - m2) ** 2)
    ep = d * d + 0.5 * s + r
    q = d * d + m1 * m2
    em = q * q / ep if ep > 0.0 else 0.0
    return 2.0 * math.log1p(em / k2) + 2.0 * math.log1p(ep / k2)


CF = (0.125, 0.25, 0.25)


def lgrad(k2, x):
    """dL/dX by central differences (step 1e-6 of the size of the point)"""
    g = [0.0, 0.0, 0.0]
    h = 1e-6 * max(abs(x[0]), abs(x[1]), abs(x[2]), math.sqrt(k2), 1e-12)
    for c in range(3):
        up = list(x)
        dn = list(x)
        up[c] += h
        dn[c] -= h
        g[c] = (ell(k2, *up) - ell(k2, *dn)) / (2.0 * h)
    return g


def svec(x):
    """S_c at every node; x = [Delta list, m1 list, m2 list]"""
    out = []
    for j in range(N):
        xs = (x[0][j], x[1][j], x[2][j])
        if xs == (0.0, 0.0, 0.0):
            out.append((0.0, 0.0, 0.0))
            continue
        g = lgrad(K2[j], xs)
        out.append(tuple(CF[c] * g[c] for c in range(3)))
    return out


def rhs(dk, kappa, lk, x):
    s = svec(x)
    fac = (1.0, 2.0, 0.5)
    out = []
    for c in range(3):
        col = [s[j][c] for j in range(N)]
        if not any(col):
            out.append([0.0] * N)
            continue
        if c == 0:
            cw = [kappa * sum(WK[j] * col[j] for j in range(N))] * N
            out.append([cw[i] + lk * sum(a * b for a, b in zip(dk[i], col)) for i in range(N)])
        else:
            out.append([fac[c] * lk * sum(a * b for a, b in zip(dk[i], col)) for i in range(N)])
    return out


def picard(dk, kappa, lk, x, iters=80000, damp=0.5):
    for it in range(iters):
        m = rhs(dk, kappa, lk, x)
        diff = max(abs(m[c][i] - x[c][i]) for c in range(3) for i in range(N))
        size = max(max(abs(v) for v in x[c]) for c in range(3)) or 1e-12
        x = [[(1.0 - damp) * x[c][i] + damp * m[c][i] for i in range(N)] for c in range(3)]
        x = [[0.0 if abs(v) < 1e-14 else v for v in x[c]] for c in range(3)]
        if diff < 1e-11 * max(size, 1e-12):
            return x, it + 1, True
    return x, iters, False


def at0(kappa, lk, m2, x):
    """the values at zero momentum (Dbar(0, k) by the angular routine)"""
    s = svec(x)
    fac = (1.0, 2.0, 0.5)
    out = []
    for c in range(3):
        tot = 0.0
        for j in range(N):
            z = lk * dbar(0.0, K2[j], m2)
            tot += WK[j] * ((kappa + z) if c == 0 else fac[c] * z) * s[j][c]
        out.append(tot)
    return out


def energy(x):
    v = 0.0
    for j in range(N):
        xs = (x[0][j], x[1][j], x[2][j])
        if xs == (0.0, 0.0, 0.0):
            continue
        g = lgrad(K2[j], xs)
        v += WK[j] * (-ell(K2[j], *xs) + 0.5 * sum(xs[c] * g[c] for c in range(3)))
    return v / (16.0 * PI2)


def kind_of(a):
    tol = 1e-9
    pair, mass = abs(a[0]) > tol, abs(a[1]) > tol or abs(a[2]) > tol
    return (1 if pair else 0) + (2 if mass else 0)


def f2_ps(x):
    """Pagels-Stokar F^2 = (1/4 pi^2) Int dk^2 k^2 (Delta^2 - (k^2/4) dDelta^2/dk^2)/(k^2 + Delta^2)^2, with dDelta/dt from
    the derivative of the Lagrange interpolant of each panel in t = ln k^2"""
    d = x[0]
    f2 = 0.0
    for q in range(NPAN):
        tn = TG[q * NPER:(q + 1) * NPER]
        dn = d[q * NPER:(q + 1) * NPER]
        for a in range(NPER):
            ta = tn[a]
            der = 0.0
            for j in range(NPER):
                lp = 0.0
                for m in range(NPER):
                    if m == j:
                        continue
                    term = 1.0 / (tn[j] - tn[m])
                    for l in range(NPER):
                        if l != j and l != m:
                            term *= (ta - tn[l]) / (tn[j] - tn[l])
                    lp += term
                der += dn[j] * lp
            i = q * NPER + a
            k2 = K2[i]
            dd = d[i] * d[i]
            ddk = 2.0 * d[i] * der / k2  # d Delta^2 / dk^2
            f2 += WK[i] * (dd - 0.25 * k2 * ddk) / ((k2 + dd) ** 2)
    return f2 / (4.0 * PI2)


def top_eig(dk, kappa, lk, x, iters=1500):
    """largest eigenvalue of the linearized map T = K dS/dX: power iteration, T v by central differences of rhs"""
    n3 = 3 * N
    size = max(max(abs(v) for v in x[c]) for c in range(3)) or 1.0

    def tv(v):
        e = 1e-6 * size / max(max(abs(a) for a in v), 1e-300)
        xp = [[x[c][i] + e * v[c * N + i] for i in range(N)] for c in range(3)]
        xm = [[x[c][i] - e * v[c * N + i] for i in range(N)] for c in range(3)]
        mp, mm = rhs(dk, kappa, lk, xp), rhs(dk, kappa, lk, xm)
        return [(mp[c][i] - mm[c][i]) / (2.0 * e) for c in range(3) for i in range(N)]

    def power(shift):
        v = [1.0 + 0.1 * math.sin(0.7 * i) for i in range(n3)]
        mu = 0.0
        for _ in range(iters):
            w = tv(v)
            w = [w[i] + shift * v[i] for i in range(n3)]
            nv = sum(a * a for a in v)
            rq = sum(w[i] * v[i] for i in range(n3)) / nv
            nw = math.sqrt(sum(a * a for a in w))
            v = [a / nw for a in w]
            done = abs(rq - mu) < 1e-9 * abs(rq)
            mu = rq
            if done:
                break
        return mu - shift

    mu0 = power(0.0)
    return power(-1.05 * mu0) if mu0 < 0.0 else mu0


# ------------------------------------------------------------------------------------------ one start
def start_job(args):
    si, gi, st, m2pair, dk_m, dk_0 = args
    _, kappa, lam = SETS[si]
    lk = GAUGES[gi][1] * lam
    d, a, b = STARTS[st]
    x = [[d] * N, [a] * N, [b] * N]
    dk, m2 = (dk_m, m2pair) if (d > 0.0 and m2pair > 0.0) else (dk_0, 0.0)
    x, its, ok = picard(dk, kappa, lk, x)
    a0 = at0(kappa, lk, m2, x)
    if kind_of(a0) in (0, 2) and m2 > 0.0:  # the condensate died: no zeugon mass
        dk, m2 = dk_0, 0.0
        x, its2, ok = picard(dk, kappa, lk, x)
        its += its2
        a0 = at0(kappa, lk, m2, x)
    k = kind_of(a0)
    return {"si": si, "gi": gi, "start": st, "kind": k, "a0": a0, "v": energy(x), "m2": m2, "its": its, "conv": ok,
            "f2": f2_ps(x) if k in (1, 3) else 0.0, "x": x}


def eig_job(args):
    si, gi, dk, x = args
    _, kappa, lam = SETS[si]
    return top_eig(dk, kappa, GAUGES[gi][1] * lam, x)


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

    note("# coexist_check.py: independent check of the coexistence program (numerical angular kernel, numerical S, Picard)")
    note("# grid: t = ln k^2 in [%g, 0], %d panels of %d Gauss-Legendre nodes, %d nodes" % (T0, NPAN, NPER, N))
    rust = [[float(v) for v in ln.split(",")] for ln in
            open(os.path.join(ROOT, "data", "coexist", "solutions.csv")).read().splitlines()[1:]]
    rust = [r for r in rust if int(r[0]) == 400]  # the production grid

    # CC01
    e1 = 0.0
    for d, m1, m2 in ((0.2, 0.1, 0.05), (0.05, 0.2, -0.1), (0.3, 0.3, 0.3), (0.1, -0.2, 0.4)):
        s = m1 * m1 + m2 * m2
        r = math.sqrt(0.25 * (m1 * m1 - m2 * m2) ** 2 + d * d * (m1 - m2) ** 2)
        e1 = max(e1, abs((d * d + 0.5 * s + r) * (d * d + 0.5 * s - r) - (d * d + m1 * m2) ** 2))
    k2 = 0.3
    sd = CF[0] * lgrad(k2, (0.2, 0.0, 0.0))[0]
    s1 = CF[1] * lgrad(k2, (0.0, 0.25, 0.0))[1]
    e1s = max(abs(sd / (0.2 / (k2 + 0.04)) - 1.0), abs(s1 / (0.25 / (k2 + 0.0625)) - 1.0))
    e1k = 0.0
    for p2, kk in ((0.3, 0.7), (1e-6, 0.4), (0.2, 1e-8)):
        e1k = max(e1k, abs(dbar(p2, kk, 0.0) * max(p2, kk) - 1.0))
    for kk, m2 in ((0.3, 5e-3), (1e-4, 7e-3)):
        e1k = max(e1k, abs(dbar(0.0, kk, m2) * (kk + m2) - 1.0))
    check("CC01-py", e1 < 1e-15 and e1s < 1e-8 and e1k < 1e-10,
          "E_-^2 E_+^2 = (Delta^2 + m_1 m_2)^2 (deviation %.1e); the numerical S equals Delta/(k^2+Delta^2) and "
          "m_1/(k^2+m_1^2) in the pure limits (%.1e); the angular Dbar equals 1/max(p^2,k^2) (M = 0) and 1/(k^2+M^2) "
          "(p = 0) (%.1e)" % (e1, e1s, e1k))

    with Pool() as pool:
        kern = {0.0: kernel(pool, 0.0)}
        # the zeugon mass of the paired vacuum of each set and gauge, from the Higgs relation (secant method on M^2)
        m2p, higgs_txt = {}, []
        for si in range(3):
            for gi in range(2):
                _, kappa, lam = SETS[si]
                lk = GAUGES[gi][1] * lam
                xs = [[0.3] * N, [0.0] * N, [0.0] * N]

                def g_of(m2, xs):
                    if m2 not in kern:
                        kern[m2] = kernel(pool, m2)
                    x, _, _ = picard(kern[m2], kappa, lk, xs)
                    return x, 2.0 * PI2 * lam * f2_ps(x) - m2

                a = 0.005
                xa, fa = g_of(a, xs)
                if max(abs(v) for v in xa[0]) < 1e-12:  # no pair amplitude at the trial mass: try M = 0
                    x0, _ = g_of(0.0, xs)
                    if max(abs(v) for v in x0[0]) < 1e-12:
                        higgs_txt.append("%s %s: no paired vacuum" % (SETS[si][0], GAUGES[gi][0]))
                        continue
                    xa, a = x0, 0.0
                    fa = 2.0 * PI2 * lam * f2_ps(xa)
                b = max(a + fa, 1e-12)
                xb, fb = g_of(b, xa)
                for _ in range(30):
                    if abs(fb) <= 1e-8 * b or fb == fa:
                        break
                    c = max(b - fb * (b - a) / (fb - fa), 1e-14)
                    a, fa, xa = b, fb, xb
                    b = c
                    xb, fb = g_of(b, xa)
                if max(abs(v) for v in xb[0]) < 1e-12:
                    higgs_txt.append("%s %s: the pair amplitude dies at the Higgs mass" % (SETS[si][0], GAUGES[gi][0]))
                    continue
                m2p[(si, gi)] = b
                higgs_txt.append("%s %s: M_zeta = %.6e (Higgs relation to %.1e)" % (SETS[si][0], GAUGES[gi][0],
                                                                                    math.sqrt(b), abs(fb) / b))
        note("# zeugon mass of the paired vacuum found by this program: " + "; ".join(higgs_txt))
        jobs = []
        for si in range(3):
            for gi in range(2):
                m2 = m2p.get((si, gi), 0.0)
                for st in range(len(STARTS)):
                    jobs.append((si, gi, st, m2, kern[m2], kern[0.0]))
        res = pool.map(start_job, jobs)
        distinct = {}
        for o in res:
            dl = distinct.setdefault((o["si"], o["gi"]), [])
            sc = max(max(abs(v) for v in o["a0"]), 1e-12)
            if not any(o["kind"] == q["kind"] and all(abs(abs(o["a0"][c]) - abs(q["a0"][c])) <= 1e-6 * sc
                                                       for c in range(3)) for q in dl):
                dl.append(o)
        for dl in distinct.values():
            dl.sort(key=lambda o: o["v"])
        ejobs, ekeys = [], []
        for (si, gi), dl in distinct.items():
            for idx, o in enumerate(dl):
                ejobs.append((si, gi, kern[o["m2"]], o["x"]))
                ekeys.append((si, gi, idx))
        mus = pool.map(eig_job, ejobs)
        for (si, gi, idx), mu in zip(ekeys, mus):
            distinct[(si, gi)][idx]["mu"] = mu

    for o in res:
        note("SOLUTION set %s %-7s start %d: %-11s Delta(0) = %.6e, m1(0) = %.6e, m2(0) = %.6e, M_zeta = %.5e, "
             "V = %.8e, Picard iterations %d, converged %s" % (SETS[o["si"]][0], GAUGES[o["gi"]][0], o["start"],
                                                                 KINDS[o["kind"]], o["a0"][0], o["a0"][1], o["a0"][2],
                                                                 math.sqrt(o["m2"]), o["v"], o["its"], o["conv"]))

    # CC02 kinds start by start
    mism = []
    allconv = all(o["conv"] for o in res)
    for o in res:
        si, gi = o["si"], o["gi"]
        rr = [r for r in rust if int(r[1]) == si and (r[2] == 1.0) == (gi == 0) and int(r[5]) == o["start"]]
        if not rr or int(rr[0][6]) != o["kind"]:
            mism.append("%s %s start %d: Python %s, Rust %s" % (SETS[si][0], GAUGES[gi][0], o["start"],
                                                                 KINDS[o["kind"]], KINDS[int(rr[0][6])] if rr else "none"))
    check("CC02-py", not mism and allconv,
          "the vacuum reached from each of the eight starts has the same kind as in Rust, for the three sets in both "
          "gauges (48 starts; Picard converged for all: %s)%s" % (allconv, "; mismatches: " + "; ".join(mism) if mism else ""))

    # CC03 no coexistence
    coex = ["%s %s start %d" % (SETS[o["si"]][0], GAUGES[o["gi"]][0], o["start"]) for o in res if o["kind"] == 3]
    check("CC03-py", not coex,
          "no start reaches a vacuum with both a pair condensate and a Dirac mass, in any set or gauge%s" %
          ("; coexistence at: " + ", ".join(coex) if coex else ""))

    # CC04 values against Rust, and the Higgs relation
    worst_a = worst_v = worst_h = 0.0
    txt = []
    for (si, gi), dl in sorted(distinct.items()):
        for o in dl:
            if o["kind"] == 0:
                continue
            rr = [r for r in rust if int(r[1]) == si and (r[2] == 1.0) == (gi == 0) and int(r[6]) == o["kind"]]
            if not rr:
                worst_a = worst_v = 1.0
                txt.append("%s %s %s: not found by Rust" % (SETS[si][0], GAUGES[gi][0][0], KINDS[o["kind"]]))
                continue
            r = rr[0]
            sc = max(abs(v) for v in r[7:10])
            da = max(abs(abs(o["a0"][c]) - abs(r[7 + c])) for c in range(3)) / sc
            dv = abs(o["v"] - r[11]) / abs(r[11])
            worst_a, worst_v = max(worst_a, da), max(worst_v, dv)
            hz = ""
            if o["kind"] == 1:
                h = abs(math.sqrt(o["m2"]) / r[10] - 1.0)
                worst_h = max(worst_h, h)
                hz = ", zeugon mass %.1e" % h
            txt.append("%s %s %s: values %.1e, V %.1e%s" % (SETS[si][0], GAUGES[gi][0][0], KINDS[o["kind"]], da, dv, hz))
    check("CC04-py", worst_a < 1e-4 and worst_v < 1e-3 and worst_h < 1e-3,
          "every distinct vacuum against Rust (relative differences of the values at zero momentum and of V; for paired "
          "vacua the zeugon mass that this program finds from the Higgs relation M^2 = 2 pi^2 lambda F^2): %s; largest %.1e, %.1e, %.1e"
          % ("; ".join(txt), worst_a, worst_v, worst_h))

    # CC05 the lowest vacuum
    ok5 = True
    txt5 = []
    for (si, gi), dl in sorted(distinct.items()):
        lo = dl[0]
        rr = [r for r in rust if int(r[1]) == si and (r[2] == 1.0) == (gi == 0)]
        rlo = min(rr, key=lambda r: r[11])
        ok = lo["kind"] == int(rlo[6]) and lo["mu"] < 1.0
        ok5 &= ok
        others = ", ".join("%s mu %.3f" % (KINDS[o["kind"]], o["mu"]) for o in dl[1:])
        txt5.append("%s %s: lowest %s (Rust %s), mu %.3f; others: %s" % (SETS[si][0], GAUGES[gi][0], KINDS[lo["kind"]],
                                                                       KINDS[int(rlo[6])], lo["mu"], others or "none"))
    check("CC05-py", ok5, "the lowest vacuum of each set and gauge is the one Rust finds and is a local minimum: %s" %
          "; ".join(txt5))

    lines.append("# SUMMARY %d PASS, %d FAIL (every CHECK line of this report); runtime %.1f s" %
                 (npass, nfail, time.time() - t_start))
    print(lines[-1])
    with open(os.path.join(ROOT, "reports", "coexist_python.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
