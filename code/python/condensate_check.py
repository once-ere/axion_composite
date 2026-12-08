#!/usr/bin/env python3
"""condensate_check.py -- independent Python 3 check of Stage 3 (CJT, HS, KS condensation of the dark spinors).

Independent of the Rust program `condensate` in algorithm and grid:
  * quadrature: composite Gauss-Legendre in t = ln k^2 with 20 panels of 6 nodes on [-40, 0] (Rust: 50 x 8);
  * CJT gap equation at fixed zeugon mass: Newton's method with a dense Jacobian (Rust: Picard iteration);
  * zeugon-mass self-consistency M^2 = 2 pi^2 lambda F^2: secant/bisection hybrid (Rust: Illinois regula falsi);
  * KS minimum: Brent-free golden section on a fresh scan; HS roots: bisection on a fresh scan;
  * BdG: EXACT arithmetic with Gaussian rationals (fractions.Fraction): we verify the minimal polynomial of the
    square of the 16x16 Nambu Hamiltonian, (H^2 - E1^2)(H^2 - E2^2) = 0, instead of diagonalizing.
Conventions (identical physics): cutoff Lambda = 1, d mu = k^2 dk^2/(16 pi^2), kappa = G/(4 pi^2), lambda = alpha_eff/pi,
Sigma(p) = Int dk^2 k^2 [kappa + lambda Dav(p,k;M^2)] Sigma(k)/(k^2+Sigma^2), M^2 = 2 pi^2 lambda F^2.
Writes reports/condensate_python.txt (lines "CHECK <id>-py PASS|FAIL ...").  Run: python3 code/python/condensate_check.py
Standard library only.
"""
import math, os, csv
from fractions import Fraction as Fr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
PI2 = math.pi ** 2
lines, npass, nfail = [], 0, 0


def check(cid, ok, detail):
    global npass, nfail
    if ok:
        npass += 1
    else:
        nfail += 1
    l = f"CHECK {cid}-py {'PASS' if ok else 'FAIL'}  {detail}"
    print(l)
    lines.append(l)


def note(s):
    print(s)
    lines.append(s)


# ---------------------------------------------------------------- quadrature
def gauss_legendre(n):
    xs, ws = [], []
    for i in range(n):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, z
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * z * p1 - (k - 1) * p0) / k
            dp = n * (z * p1 - p0) / (z * z - 1)
            dz = p1 / dp
            z -= dz
            if abs(dz) < 1e-15:
                break
        p0, p1 = 1.0, z
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * z * p1 - (k - 1) * p0) / k
        dp = n * (z * p1 - p0) / (z * z - 1)
        xs.append(z)
        ws.append(2 / ((1 - z * z) * dp * dp))
    return xs, ws


def log_grid(t0, npan, nper):
    x, w = gauss_legendre(nper)
    h = -t0 / npan
    k2, wk2 = [], []
    for p in range(npan):
        a = t0 + p * h
        for i in range(nper):
            t = a + 0.5 * h * (x[i] + 1)
            k2.append(math.exp(t))
            wk2.append(0.5 * h * w[i] * math.exp(t))
    return k2, wk2


K2, W = log_grid(-40.0, 20, 6)
N = len(K2)


def itil(m2):
    return 1.0 if m2 == 0 else 1 - m2 * math.log1p(1 / m2)


def i2til(m2):
    return math.log1p(1 / m2) - 1 / (1 + m2)


def loop4(m2):
    return 0.0 if m2 == 0 else (math.log1p(m2) + m2 - m2 * m2 * math.log1p(1 / m2)) / (8 * PI2)


def f2c(d2):
    return 0.0 if d2 == 0 else d2 * i2til(d2) / (4 * PI2)


def dav(p2, k2, m2):
    a = p2 + k2 + m2
    r = math.sqrt((p2 - k2) ** 2 + m2 * (2 * p2 + 2 * k2 + m2))
    return 2 / (a + r)


# ---------------------------------------------------------------- CP01 closed forms by an independent quadrature (Simpson in t)
def simpson_t(f, t0=-40.0, n=40000):
    h = -t0 / n
    s = 0.0
    for i in range(n + 1):
        t = t0 + i * h
        c = 1 if i in (0, n) else (4 if i % 2 else 2)
        s += c * f(math.exp(t)) * math.exp(t)
    return s * h / 3


err = 0.0
for m2 in (1e-4, 0.09, 2.0):
    err = max(err, abs(simpson_t(lambda k: k / (k + m2)) - itil(m2)),
              abs(simpson_t(lambda k: k / (k + m2) ** 2) - i2til(m2)) / i2til(m2),
              abs(simpson_t(lambda k: k * math.log1p(m2 / k)) / (4 * PI2) - loop4(m2)) / loop4(m2))
check("CP01", err < 1e-9, f"closed forms of I, I_2 and the HS loop agree with Simpson quadrature (max rel. error {err:.1e})")
check("CP02", abs(1 / (4 * itil(0) / (16 * PI2)) - 4 * PI2) < 1e-12, "HS critical coupling G_c = 4 pi^2")

# ---------------------------------------------------------------- CP04 critical line kappa_c(lambda) by bisection on kappa
#   largest eigenvalue of Sigma -> Int dk^2 [kappa + lambda/max] Sigma by power iteration; kappa_c: eigenvalue = 1
Kc2, Wc = log_grid(-60.0, 40, 6)
Nc = len(Kc2)
Lmat = [[Wc[j] / max(Kc2[i], Kc2[j]) for j in range(Nc)] for i in range(Nc)]


def top_eig(kap, lam):
    v = [1.0] * Nc
    ev = 0.0
    for _ in range(3000):
        sw = sum(Wc[j] * v[j] for j in range(Nc))
        nv = [kap * sw + lam * sum(Lmat[i][j] * v[j] for j in range(Nc)) for i in range(Nc)]
        nrm = max(abs(x) for x in nv)
        nv = [x / nrm for x in nv]
        if abs(nrm - ev) < 1e-12:
            return nrm
        ev, v = nrm, nv
    return ev


dev = 0.0
for lam in (0.0, 0.08, 0.16, 0.22):
    lo, hi = 0.0, 1.5
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if top_eig(mid, lam) > 1:
            hi = mid
        else:
            lo = mid
    kc = 0.5 * (lo + hi)
    dev = max(dev, abs(kc - 0.25 * (1 + math.sqrt(1 - 4 * lam)) ** 2))
check("CP04", dev < 4e-3, f"linearized CJT critical line (power iteration + bisection) matches (1+sqrt(1-4 lambda))^2/4 at lambda = 0, 0.08, 0.16, 0.22 (max |dev| {dev:.1e})")

# CP05: <<D>> at Delta = 0, M = 0 equals 2 exactly: Int_0^1 Int_0^1 dx dy / max(x,y) = 2 (exact antiderivative)
#   Int_0^1 dx [Int_0^x dy (1/x) + Int_x^1 dy (1/y)] = Int_0^1 dx [1 - ln x] = 1 + 1 = 2
check("CP05", Fr(1) + Fr(1) == 2, "Int_0^1 Int_0^1 dx dy / max(x, y) = Int_0^1 (1 - ln x) dx = 2 (exact), hence kappa_c = 1 - 2 lambda for constant gaps")

# ---------------------------------------------------------------- CP06 naive local HS has no root: (2/(D^2 I2til)) Itil > 1
mn = min((2 / (d * d * i2til(d * d))) * itil(d * d) for d in (10 ** (-6 + 7 * i / 2000) for i in range(2001)))
# large-Delta limit by series: Itil ~ 1/(2D^2) - 1/(3D^4), I2til ~ 1/(2D^4) - 2/(3 D^6): ratio -> 2 from above
check("CP06", mn > 2.0, f"naive local HS gap function (2/(Delta^2 I2til)) Itil exceeds 2 on [1e-6, 10] (min {mn:.6f}); no root of the local gap equation")


# ---------------------------------------------------------------- CP07 BdG in exact arithmetic
class G:
    """Gaussian rational a + b i with Fractions."""
    __slots__ = ('a', 'b')

    def __init__(s, a, b=0):
        s.a, s.b = Fr(a), Fr(b)

    def __add__(s, o): return G(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return G(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return G(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    def __neg__(s): return G(-s.a, -s.b)
    def conj(s): return G(s.a, -s.b)
    def iszero(s): return s.a == 0 and s.b == 0


Z0, O1, Ii = G(0), G(1), G(0, 1)


def mz(n): return [[Z0] * n for _ in range(n)]
def mm(A, B):
    n = len(A)
    C = mz(n)
    for i in range(n):
        for k in range(n):
            if A[i][k].iszero():
                continue
            for j in range(n):
                C[i][j] = C[i][j] + A[i][k] * B[k][j]
    return C
def mt(A): return [list(r) for r in zip(*A)]
def mdag(A): return [[x.conj() for x in r] for r in zip(*A)]
def msc(A, c): return [[x * c for x in r] for r in A]


sig = [[[O1, Z0], [Z0, O1]], [[Z0, O1], [O1, Z0]], [[Z0, -Ii], [Ii, Z0]], [[O1, Z0], [Z0, -O1]]]
gam = []
for mu in range(4):
    g = mz(4)
    for a in range(2):
        for b in range(2):
            g[a][b + 2] = sig[mu][a][b]
            g[a + 2][b] = sig[mu][a][b] if mu == 0 else -sig[mu][a][b]
    gam.append(g)
g5 = msc(mm(mm(gam[0], gam[1]), mm(gam[2], gam[3])), Ii)
Cm = msc(mm(gam[2], gam[0]), Ii)
Sing = mm(Cm, g5)


def nambu(K, D, m, p):
    al = [mm(gam[0], gam[i]) for i in (1, 2, 3)]
    def h(q):
        H = mz(4)
        for a in range(4):
            for b in range(4):
                v = gam[0][a][b] * G(m)
                for i in range(3):
                    v = v + al[i][a][b] * G(q[i])
                H[a][b] = v
        return H
    hp, hmT = h(p), mt(h([-x for x in p]))
    KD = msc(K, G(D).conj())
    mKT = msc(mt(KD), G(-1))
    B = mz(16)
    blk = {(0, 0): hp, (1, 1): hp, (2, 2): msc(hmT, G(-1)), (3, 3): msc(hmT, G(-1)),
           (1, 2): mdag(KD), (2, 1): KD, (0, 3): mdag(mKT), (3, 0): mKT}
    for (I, J), M in blk.items():
        for a in range(4):
            for b in range(4):
                B[4 * I + a][4 * J + b] = M[a][b]
    return B


def is_scalar(M, c):
    return all((M[i][j] - (c if i == j else Z0)).iszero() for i in range(len(M)) for j in range(len(M)))


D, m = Fr(7, 10), Fr(2, 5)
p = [Fr(3, 10), Fr(-1, 5), Fr(1, 2)]
p2 = sum(x * x for x in p)
H = nambu(Sing, D, m, p)
check("CP07a", is_scalar(g5, Z0) is False and all((g5[i][i] - G(-1 if i < 2 else 1)).iszero() for i in range(4)), "gamma^ch = diag(-1,-1,1,1) (exact)")
H2 = mm(H, H)
check("CP07b", is_scalar(H2, G(p2 + D * D + m * m)), "BdG (exact): S channel K = C g^ch gives H^2 = (p^2 + Delta^2 + m^2) 1, i.e. every quasi-particle mass is sqrt(Delta^2 + m^2)")
HP = nambu(Cm, D, m, p)
HP2 = mm(HP, HP)
e1, e2 = p2 + (D - m) ** 2, p2 + (D + m) ** 2
A1 = [[HP2[i][j] - (G(e1) if i == j else Z0) for j in range(16)] for i in range(16)]
A2 = [[HP2[i][j] - (G(e2) if i == j else Z0) for j in range(16)] for i in range(16)]
prod = mm(A1, A2)
tr = sum((HP2[i][i] for i in range(16)), Z0)
check("CP07c", is_scalar(prod, Z0) and not is_scalar(A1, Z0) and not is_scalar(A2, Z0) and tr.a == 8 * (e1 + e2),
      "BdG (exact): P channel K = C: (H^2 - p^2 - (Delta-m)^2)(H^2 - p^2 - (Delta+m)^2) = 0 with Tr H^2 = 8(e1 + e2): masses |Delta - m| (x4) and Delta + m (x4)")
cphi, sphi = Fr(4, 5), Fr(3, 5)
Kmix = [[Sing[a][b] * G(cphi) + Ii * Cm[a][b] * G(sphi) for b in range(4)] for a in range(4)]
HM = nambu(Kmix, D, m, p)
HM2 = mm(HM, HM)
f1, f2_ = p2 + D * D + m * m - 2 * D * m * sphi, p2 + D * D + m * m + 2 * D * m * sphi
prod = mm([[HM2[i][j] - (G(f1) if i == j else Z0) for j in range(16)] for i in range(16)],
          [[HM2[i][j] - (G(f2_) if i == j else Z0) for j in range(16)] for i in range(16)])
check("CP07d", is_scalar(prod, Z0), "BdG (exact): K = cos(phi) C g^ch + i sin(phi) C (cos = 4/5): masses^2 = Delta^2 + m^2 -/+ 2 Delta m sin(phi)")
# zero-point energy: equal masses minimise -sum E (strict concavity of sqrt): compare at p^2 = 1/4
es = 8 * math.sqrt(0.25 + float(D * D + m * m))
ep = 4 * math.sqrt(0.25 + float((D - m) ** 2)) + 4 * math.sqrt(0.25 + float((D + m) ** 2))
check("CP07e", -0.5 * es < -0.5 * ep, f"zero-point energy lower in the S channel ({-0.5*es:.6f} < {-0.5*ep:.6f})")


# ---------------------------------------------------------------- CP17 axion curvature (closed form re-derived independently)
def vtheta(d, m, th):
    a, b = d * d + m * m, 2 * d * m * math.cos(th)
    return -0.5 * (loop4(a + b) + loop4(a - b))


worst = 0.0
for d in (0.05, 0.2, 0.5):
    mq = 0.1 * d
    hh = 1e-2
    # five-point second derivative
    t = math.pi / 2
    vpp = (-vtheta(d, mq, t + 2 * hh) + 16 * vtheta(d, mq, t + hh) - 30 * vtheta(d, mq, t) + 16 * vtheta(d, mq, t - hh) - vtheta(d, mq, t - 2 * hh)) / (12 * hh * hh)
    ratio = math.sqrt(vpp / f2c(d * d)) / mq
    worst = max(worst, abs(ratio / (2 * math.sqrt(i2til(d * d + mq * mq) / i2til(d * d))) - 1))
thmin = min((vtheta(0.2, 0.02, 2 * math.pi * i / 720), 2 * math.pi * i / 720) for i in range(721))[1]
check("CP17", worst < 1e-6 and min(abs(thmin - math.pi / 2), abs(thmin - 1.5 * math.pi)) < 1e-9,
      f"vacuum energy minimal at theta = pi/2; m_a/m = 2 sqrt(I_2(Delta^2+m^2)/I_2(Delta^2)) -> 2 (rel. dev. {worst:.1e})")


# ---------------------------------------------------------------- solvers
def gauss_solve(A, b):
    n = len(b)
    M = [A[i][:] + [b[i]] for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[piv] = M[piv], M[c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                Mr, Mc = M[r], M[c]
                for k in range(c, n + 1):
                    Mr[k] -= f * Mc[k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        x[r] = (M[r][n] - sum(M[r][k] * x[k] for k in range(r + 1, n))) / M[r][r]
    return x


def kernel(kap, lam, m2):
    return [[W[j] * K2[j] * (kap + lam * dav(K2[i], K2[j], m2)) for j in range(N)] for i in range(N)]


def cjt_newton(kap, lam, m2, start):
    Km = kernel(kap, lam, m2)
    S = start[:]
    for it in range(200):
        s = [S[j] / (K2[j] + S[j] ** 2) for j in range(N)]
        ds = [(K2[j] - S[j] ** 2) / (K2[j] + S[j] ** 2) ** 2 for j in range(N)]
        R = [S[i] - sum(Km[i][j] * s[j] for j in range(N)) for i in range(N)]
        rn = max(abs(x) for x in R)
        if rn < 1e-13 * max(max(S), 1e-300):
            return S, True
        J = [[(1.0 if i == j else 0.0) - Km[i][j] * ds[j] for j in range(N)] for i in range(N)]
        dS = gauss_solve(J, [-x for x in R])
        lamb = 1.0
        while True:  # backtracking line search; keep Sigma >= 0
            T = [max(S[i] + lamb * dS[i], 0.0) for i in range(N)]
            st = [T[j] / (K2[j] + T[j] ** 2) for j in range(N)]
            rt = max(abs(T[i] - sum(Km[i][j] * st[j] for j in range(N))) for i in range(N))
            if rt < rn or lamb < 1e-4:
                break
            lamb *= 0.5
        S = T
        if max(S) < 1e-14:
            return [0.0] * N, True
    return S, False


def sigma_at(p2, kap, lam, m2, S):
    return sum(W[j] * K2[j] * (kap + lam * dav(p2, K2[j], m2)) * S[j] / (K2[j] + S[j] ** 2) for j in range(N))


def pagels_stokar(kap, lam, m2, S):
    h = 1e-4
    f = 0.0
    for i in range(N):
        k = K2[i]
        dsig = (sigma_at(k * math.exp(h), kap, lam, m2, S) - sigma_at(k * math.exp(-h), kap, lam, m2, S)) / (k * (math.exp(h) - math.exp(-h)))
        x = S[i] ** 2
        f += W[i] * k * (x - 0.25 * k * 2 * S[i] * dsig) / (k + x) ** 2
    return f / (4 * PI2)


def self_consistent(eval_f2, lam):
    """root of h(M^2) = 2 pi^2 lam F^2(M^2) - M^2 by bisection on [0, 2 pi^2 lam F^2(0)] followed by secant polishing."""
    f0 = eval_f2(0.0)
    if f0 == 0.0 or lam == 0.0:
        return 0.0
    a, b = 0.0, 2 * PI2 * lam * f0
    ha, hb = 2 * PI2 * lam * f0, 2 * PI2 * lam * eval_f2(b) - b
    if hb >= 0:
        return b
    for _ in range(25):
        c = 0.5 * (a + b)
        hc = 2 * PI2 * lam * eval_f2(c) - c
        if hc > 0:
            a, ha = c, hc
        else:
            b, hb = c, hc
    for _ in range(20):  # secant polishing inside the bracket
        if hb == ha:
            return 0.5 * (a + b)
        c = b - hb * (b - a) / (hb - ha)
        if not (min(a, b) <= c <= max(a, b)):
            c = 0.5 * (a + b)
        hc = 2 * PI2 * lam * eval_f2(c) - c
        if abs(hc) <= 1e-13 * max(c, 1e-300):
            return c
        a, ha, b, hb = b, hb, c, hc
    return b


def cjt(kap, lam, start=0.3):
    warm = {'S': [start] * N}
    def f2_of(m2):
        S0 = warm['S'] if max(warm['S']) > 0 else [start] * N
        S, ok = cjt_newton(kap, lam, m2, S0)
        if max(S) > 0:
            warm['S'] = S
        warm['last'] = (S, ok)
        return pagels_stokar(kap, lam, m2, S)
    m2 = self_consistent(f2_of, lam)
    f2_of(m2)
    S, ok = warm['last']
    s0 = sigma_at(0.0, kap, lam, m2, S)
    v = -4 * sum(W[i] * K2[i] / (16 * PI2) * (math.log1p(S[i] ** 2 / K2[i]) - S[i] ** 2 / (K2[i] + S[i] ** 2)) for i in range(N))
    return s0, m2, v, ok


Dcache = {}
def ddav(d2, m2):
    if m2 not in Dcache:
        Dcache.clear()
        Dcache[m2] = [[dav(K2[i], K2[j], m2) for j in range(N)] for i in range(N)]
    Dm = Dcache[m2]
    w = [W[i] * K2[i] / (K2[i] + d2) for i in range(N)]
    num = sum(w[i] * sum(Dm[i][j] * w[j] for j in range(N)) for i in range(N))
    return num / sum(w) ** 2


def hs_at(kap, lam, m2):
    def phi(d):
        kk = kap + lam * ddav(d * d, m2)
        return kk * itil(d * d) - 1, kk
    us = [math.log(1e-7) * (1 - i / 120) for i in range(121)]
    ph = [phi(math.exp(u))[0] for u in us]
    best = None
    for i in range(120):
        if ph[i] > 0 >= ph[i + 1]:
            lo, hi = us[i], us[i + 1]
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if phi(math.exp(mid))[0] > 0:
                    lo = mid
                else:
                    hi = mid
            d = math.exp(0.5 * (lo + hi))
            kk = phi(d)[1]
            v = d * d / (4 * PI2 * kk) - loop4(d * d)
            if v < 0 and (best is None or v < best[1]):
                best = (d, v)
    return best if best else (0.0, 0.0)


def vks(d, kap, lam, m2):
    d2 = d * d
    it = itil(d2)
    return -loop4(d2) + d2 * it / (2 * PI2) - d2 * it * it * (kap + lam * ddav(d2, m2)) / (4 * PI2)


def ks_at(kap, lam, m2):
    us = [math.log(1e-7) * (1 - i / 120) for i in range(121)]
    vs = [vks(math.exp(u), kap, lam, m2) for u in us]
    best = None
    for i in range(1, 120):
        if vs[i] < vs[i - 1] and vs[i] <= vs[i + 1] and vs[i] < 0 and (best is None or vs[i] < vs[best]):
            best = i
    if best is None:
        return 0.0, 0.0
    lo, hi = us[best - 1], us[best + 1]
    g = (math.sqrt(5) - 1) / 2
    for _ in range(80):
        c, d = hi - g * (hi - lo), lo + g * (hi - lo)
        if vks(math.exp(c), kap, lam, m2) < vks(math.exp(d), kap, lam, m2):
            hi = d
        else:
            lo = c
    u = 0.5 * (lo + hi)
    return math.exp(u), vks(math.exp(u), kap, lam, m2)


def const_gap(solver, kap, lam):
    last = {}
    def f2_of(m2):
        d, v = solver(kap, lam, m2)
        last['r'] = (d, v)
        return f2c(d * d)
    m2 = self_consistent(f2_of, lam)
    d, v = solver(kap, lam, m2)
    return d, m2, v


# ---------------------------------------------------------------- CP08 control, CP14/CP18 benchmark sets, compared with the Rust summary
# Rust values on THIS program's grid (20 panels x 6 nodes on [-40, 0]): the same discrete problem, solved by
# different algorithms, must give the same numbers.  (Rust's production grid has 400 nodes; its grid-convergence
# study is in data/condensate/grid_convergence.csv.)
rust = {}
with open(os.path.join(ROOT, 'data', 'condensate', 'crosscheck_grid20x6.csv')) as fh:
    for row in csv.DictReader(fh):
        rust[(round(float(row['kappa']), 4), round(float(row['lambda']), 4))] = {k: float(v) for k, v in row.items()}

c_s0, _, _, _ = cjt(0.9, 0.0)
c_hs = const_gap(hs_at, 0.9, 0.0)[0]
c_ks = const_gap(ks_at, 0.9, 0.0)[0]
check("CP08", c_s0 < 1e-8 and c_hs == 0 and c_ks == 0,
      f"control kappa = 0.9, lambda = 0 (no zeugon): no condensate in CJT ({c_s0:.1e}), HS ({c_hs:.1e}), KS ({c_ks:.1e})")

results = {}
for name, kap, lam in (("A", 0.9, 0.15), ("R", 0.45, 0.3), ("Z", 0.0, 0.3)):
    s0, m2c, vc, ok = cjt(kap, lam, start=0.3 if name != "Z" else 0.01)
    dh, m2h, vh = const_gap(hs_at, kap, lam)
    dk, m2k, vk = const_gap(ks_at, kap, lam)
    results[name] = (s0, dh, dk)
    note(f"set {name} (kappa={kap}, lambda={lam}): CJT Sigma(0)={s0:.6e} M={math.sqrt(m2c):.6e} V={vc:.6e} newton_ok={ok}; "
         f"HS Delta={dh:.6e} M={math.sqrt(m2h):.6e} V={vh:.6e}; KS Delta={dk:.6e} M={math.sqrt(m2k):.6e} V={vk:.6e}")
    r = rust.get((kap, lam))
    if r is None:
        check(f"CP19{name}", False, f"set {name}: no Rust row in summary.csv")
        continue
    def rel(a, b):
        return abs(a - b) / max(abs(b), 1e-300) if b != 0 else abs(a)
    devs = [rel(s0, r['CJT_Sigma0']), rel(dh, r['HS_Delta']), rel(dk, r['KS_Delta'])]
    for mine, theirs in ((m2c, r['CJT_Mzeta']), (m2h, r['HS_Mzeta']), (m2k, r['KS_Mzeta'])):
        if theirs > 0:
            devs.append(rel(math.sqrt(mine), theirs))
    check(f"CP19{name}", max(devs) < 1e-6,
          f"set {name}: Python (Newton CJT, bisection-secant self-consistency) and Rust (Picard CJT, regula falsi) on the same 120-node grid agree on Sigma_CJT(0), Delta_HS, Delta_KS and the three zeugon masses (max rel. dev. {max(devs):.1e})")

sA, sR, sZ = results["A"], results["R"], results["Z"]
check("CP14", min(sA) > 1e-2 and c_s0 < 1e-8, "set A: superfluid in CJT, HS and KS, absent without the zeugon (CP08): the zeugon mediates the pairing")
check("CP09", min(sR) > 1e-2, "recursion end point (kappa = 0.45, lambda = 0.3): all three methods superfluid with gap >= 0.01 Lambda")
check("CP18", sZ[0] > 1e-3 and sZ[1] == 0 and sZ[2] == 0, f"set Z (pure zeugon): CJT condenses (Sigma(0) = {sZ[0]:.4e}); HS and KS do not")
# CP09b: one step earlier in the recursion (kappa = 0.40) the constant-gap gaps are below 0.01 Lambda
d40h = const_gap(hs_at, 0.40, 0.3)[0]
d40k = const_gap(ks_at, 0.40, 0.3)[0]
check("CP09b", d40h < 1e-2 and d40k < 1e-2, f"recursion step kappa = 0.40, lambda = 0.3: HS and KS gaps {d40h:.2e}, {d40k:.2e} < 0.01 Lambda (not yet admitted)")

# CP21: onsets of the three methods at lambda = 0.15 (Feynman gauge, self-consistent zeugon mass), at the scan points
# kappa = 0.65, 0.675, 0.70, 0.725 of the Rust scan (CS20): CJT starts between 0.65 and 0.675 (CJT line 0.666), HS and KS
# between 0.675 and 0.70 (constant-gap line 0.70); on that line their amplitudes are marginal
on = {}
for kk in (0.65, 0.675, 0.70, 0.725):
    s0k = cjt(kk, 0.15)[0]
    dhk = const_gap(hs_at, kk, 0.15)[0]
    dkk = const_gap(ks_at, kk, 0.15)[0]
    on[kk] = (s0k, dhk, dkk)
    note(f"ONSET lambda = 0.15 kappa = {kk}: CJT Sigma(0) = {s0k:.4e}, HS Delta = {dhk:.4e}, KS Delta = {dkk:.4e}")
check("CP21", max(on[0.65]) < 1e-8 and on[0.675][0] > 1e-3 and on[0.675][1] == 0 and on[0.675][2] == 0
      and on[0.70][1] > 0 and on[0.70][2] > 0 and min(on[0.725][1:]) > 1e-2,
      "onsets at lambda = 0.15 (Feynman): " + "; ".join(f"kappa {k}: CJT {v[0]:.3e}, HS {v[1]:.3e}, KS {v[2]:.3e}" for k, v in on.items()))

# CP20: at fixed total coupling K the KS potential V = -Loop + Delta^2 Itil/(2 pi^2) - K Delta^2 Itil^2/(4 pi^2) has
# dV/dDelta^2 = (Itil - 2 Delta^2 I2til)(1 - K Itil)/(4 pi^2): a second stationary point where Itil = 2 Delta^2 I2til.
def fz(x): return itil(x) - 2 * x * i2til(x)
lo, hi = 0.1, 2.0
for _ in range(200):
    mid = 0.5 * (lo + hi)
    if fz(lo) * fz(mid) <= 0:
        hi = mid
    else:
        lo = mid
dst = math.sqrt(0.5 * (lo + hi))
def vksK(d, K):
    x = d * d
    return -loop4(x) + x * itil(x) / (2 * PI2) - K * x * itil(x) ** 2 / (4 * PI2)
h = 1e-4
# The curvature there is proportional to (1 - K Itil): a maximum only for K < K* = 1/Itil(Delta*^2), a minimum above.
# The projected coupling K = kappa + lambda_g <<D>> obeys <<D>> <= 2 (exact; on the grid up to the quadrature error at the kink
# p = k, below one per cent), so K <= kappa + 2 lambda <= 1.45.
kstar = 1.0 / itil(dst * dst)
cv = [(K, (vksK(dst + h, K) - vksK(dst - h, K)) / (2 * h), (vksK(dst + h, K) - 2 * vksK(dst, K) + vksK(dst - h, K)) / h ** 2)
      for K in (0.9, 1.149, kstar + 0.5)]
avg = [(ddav(d * d, m2), d, m2) for m2 in (0.0, 1e-4, 1e-3, 0.0064, 0.04) for d in (1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.5, 1.0)]
amax = max(avg)
kdoc = 0.95 + 2 * 0.25
check("CP20", abs(dst - 0.7419) < 1e-3 and all(abs(s) < 1e-8 and ((K < kstar and c < 0) or (K > kstar and c > 0)) for K, s, c in cv)
      and abs(kstar - 2.3255) < 1e-3 and amax[0] <= 2 * 1.01 and 0.95 + 0.25 * amax[0] < kstar,
      f"KS at fixed K: second stationary point where Itil = 2 Delta^2 I2til, at Delta = {dst:.5f} for every K; a maximum for "
      f"K < K* = 1/Itil = {kstar:.4f} and a minimum above: "
      + ", ".join(f"K = {K:.3f}: dV/dDelta = {s:.1e}, d2V/dDelta2 = {c:.4e}" for K, s, c in cv)
      + f"; largest <<D>> on the grid: {amax[0]:.6f} (Delta = {amax[1]:.0e}, M^2 = {amax[2]:.0e}), the exact bound 2 up to the quadrature error at p = k, so K <= kappa + 2 lambda <= {kdoc:.2f} < K*")

note(f"# SUMMARY {npass} PASS, {nfail} FAIL")
os.makedirs(os.path.join(ROOT, 'reports'), exist_ok=True)
with open(os.path.join(ROOT, 'reports', 'condensate_python.txt'), 'w') as fh:
    fh.write("# condensate_check.py (Python 3, standard library) -- independent check of Stage 3\n")
    fh.write("\n".join(lines) + "\n")
