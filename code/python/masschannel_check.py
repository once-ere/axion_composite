#!/usr/bin/env python3
"""masschannel_check.py -- independent Python 3 check of the mass-channel competition and of the Landau-gauge
condensation (companion of the Rust program `masschannel`, PROJECT axion_composite).

Physics (same as the Rust program; restated here so that this file is self-contained):
  * The zeugon couples the species mho_1 (zeta charge 2) and mho_2 (charge -1).  In units of the pair-channel ladder
    coupling lambda (q_1 |q_2| = 2), the particle-antiparticle (Dirac mass) channels have couplings 2 lambda (mho_1,
    q_1^2 = 4) and lambda/2 (mho_2, q_2^2 = 1); the off-diagonal mass channel is repulsive; the contact term +G J_1.J_2
    does not enter the diagonal mass channels.
  * Landau gauge: for a Lorentz-scalar self-energy gamma_mu gamma_nu (delta - qhat qhat)_mu_nu = 3 against 4 in the
    Feynman gauge, so every zeugon kernel is multiplied by 3/4; the Higgs relation M^2 = 2 pi^2 lambda F^2 is not.
  * Two masses and S-channel pairing: per Euclidean momentum the fermion determinant is
        P = (k^2 + Delta^2 + s/2)^2 - d^2/4 - Delta^2 (m_1 - m_2)^2,  s = m_1^2 + m_2^2, d = m_1^2 - m_2^2,
    verified here in EXACT arithmetic: (H^2 - p^2)^2 - (2 Delta^2 + s)(H^2 - p^2) + Q = 0 for the 16x16 Nambu
    Hamiltonian H, with Q = (Delta^2 + s/2)^2 - d^2/4 - Delta^2 (m_1-m_2)^2 (both coefficients are rational).
  * Linear stability of the paired vacuum against masses: m_1(p) = Int dk^2 k^2 2 lam_k Dav [m_1/A - Delta^2 (m_1-m_2)/A^2],
    m_2(p) = Int dk^2 k^2 (lam_k/2) Dav [m_2/A + Delta^2 (m_1-m_2)/A^2], A = k^2 + Delta^2: stable iff the largest
    eigenvalue mu < 1.
Independent of the Rust program in: grid (20 panels x 6 Gauss-Legendre nodes on t = ln k^2 in [-40, 0]; Rust 50 x 8),
CJT solver (Newton with dense Jacobian; Rust Picard), Higgs root (bisection + secant; Rust Illinois), eigenvalue method
(power iteration with deflation-free shift; Rust Jacobi for the symmetric normal-vacuum operator), and the Nambu check
(exact Gaussian rationals; Rust floating-point diagonalization).
Also (MP09) the axion mass of the momentum-dependent CJT gap, m_ax^2 = 16 m^2 J/F^2, by finite differences of V(theta).
Also (MP10, MP11) the window of couplings of the Rust scan MC09: the excluded point (0.8, 0.10) and the eleven viable points,
with all four requirements recomputed by the Python solvers (the negative parts need a second language).
Writes reports/masschannel_python.txt.  Run: python3 code/python/masschannel_check.py   (standard library only)
"""
import math, os, csv, time
from fractions import Fraction as Fr

T0 = time.time()
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
PI2 = math.pi ** 2
lines, npass, nfail = [], 0, 0


def check(cid, ok, detail):
    global npass, nfail
    npass += bool(ok)
    nfail += (not ok)
    l = f"CHECK {cid}-py {'PASS' if ok else 'FAIL'}  {detail}"
    print(l, flush=True)
    lines.append(l)


def note(s):
    print(s, flush=True)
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


def itil(m2): return 1.0 if m2 == 0 else 1 - m2 * math.log1p(1 / m2)
def i2til(m2): return math.log1p(1 / m2) - 1 / (1 + m2)
def loop4(m2): return 0.0 if m2 == 0 else (math.log1p(m2) + m2 - m2 * m2 * math.log1p(1 / m2)) / (8 * PI2)
def f2c(d2): return 0.0 if d2 == 0 else d2 * i2til(d2) / (4 * PI2)


def dav(p2, k2, m2):
    a = p2 + k2 + m2
    r = math.sqrt((p2 - k2) ** 2 + m2 * (2 * p2 + 2 * k2 + m2))
    return 2 / (a + r)


DAV = {}
def dmat(m2):
    if m2 not in DAV:
        if len(DAV) > 4:
            DAV.clear()
        DAV[m2] = [[dav(K2[i], K2[j], m2) for j in range(N)] for i in range(N)]
    return DAV[m2]


# ---------------------------------------------------------------- linear algebra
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


def top_eig(T):
    """largest algebraic eigenvalue of a matrix with real spectrum: power iteration, then a shift if it is negative."""
    n = len(T)
    def power(shift):
        v = [1.0] * n
        mu = 0.0
        for _ in range(20000):
            w = [sum(T[i][j] * v[j] for j in range(n)) + shift * v[i] for i in range(n)]
            rq = sum(w[i] * v[i] for i in range(n)) / sum(x * x for x in v)
            nw = math.sqrt(sum(x * x for x in w))
            v = [x / nw for x in w]
            if abs(rq - mu) < 1e-13 * abs(rq):
                mu = rq
                break
            mu = rq
        return mu - shift
    mu = power(0.0)
    return power(-1.05 * mu) if mu < 0 else mu


# ---------------------------------------------------------------- CJT, HS, KS with kernel coupling lk, Higgs coupling lh
def cjt_newton(kap, lk, m2, start):
    D = dmat(m2)
    Km = [[W[j] * K2[j] * (kap + lk * D[i][j]) for j in range(N)] for i in range(N)]
    S = start[:]
    for _ in range(200):
        s = [S[j] / (K2[j] + S[j] ** 2) for j in range(N)]
        ds = [(K2[j] - S[j] ** 2) / (K2[j] + S[j] ** 2) ** 2 for j in range(N)]
        R = [S[i] - sum(Km[i][j] * s[j] for j in range(N)) for i in range(N)]
        rn = max(abs(x) for x in R)
        if rn < 1e-13 * max(max(S), 1e-300):
            return S, True
        J = [[(1.0 if i == j else 0.0) - Km[i][j] * ds[j] for j in range(N)] for i in range(N)]
        dS = gauss_solve(J, [-x for x in R])
        lamb = 1.0
        while True:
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


def sigma_at(p2, kap, lk, m2, S):
    return sum(W[j] * K2[j] * (kap + lk * dav(p2, K2[j], m2)) * S[j] / (K2[j] + S[j] ** 2) for j in range(N))


def pagels_stokar(kap, lk, m2, S):
    h = 1e-4
    f = 0.0
    for i in range(N):
        k = K2[i]
        dsig = (sigma_at(k * math.exp(h), kap, lk, m2, S) - sigma_at(k * math.exp(-h), kap, lk, m2, S)) / (k * (math.exp(h) - math.exp(-h)))
        x = S[i] ** 2
        f += W[i] * k * (x - 0.25 * k * 2 * S[i] * dsig) / (k + x) ** 2
    return f / (4 * PI2)


def self_consistent(eval_f2, lh):
    f0 = eval_f2(0.0)
    if f0 == 0.0 or lh == 0.0:
        return 0.0
    a, b = 0.0, 2 * PI2 * lh * f0
    ha, hb = 2 * PI2 * lh * f0, 2 * PI2 * lh * eval_f2(b) - b
    if hb >= 0:
        return b
    for _ in range(25):
        c = 0.5 * (a + b)
        hc = 2 * PI2 * lh * eval_f2(c) - c
        if hc > 0:
            a, ha = c, hc
        else:
            b, hb = c, hc
    for _ in range(20):
        if hb == ha:
            return 0.5 * (a + b)
        c = b - hb * (b - a) / (hb - ha)
        if not (min(a, b) <= c <= max(a, b)):
            c = 0.5 * (a + b)
        hc = 2 * PI2 * lh * eval_f2(c) - c
        if abs(hc) <= 1e-13 * max(c, 1e-300):
            return c
        a, ha, b, hb = b, hb, c, hc
    return b


def cjt(kap, lk, lh, start=0.3):
    warm = {'S': [start] * N}
    def f2_of(m2):
        S0 = warm['S'] if max(warm['S']) > 0 else [start] * N
        S, ok = cjt_newton(kap, lk, m2, S0)
        if max(S) > 0:
            warm['S'] = S
        warm['last'] = (S, ok)
        return pagels_stokar(kap, lk, m2, S)
    m2 = self_consistent(f2_of, lh)
    f2_of(m2)
    S, ok = warm['last']
    s0 = sigma_at(0.0, kap, lk, m2, S)
    v = -4 * sum(W[i] * K2[i] / (16 * PI2) * (math.log1p(S[i] ** 2 / K2[i]) - S[i] ** 2 / (K2[i] + S[i] ** 2)) for i in range(N))
    return S, s0, m2, v, ok


def ddav(d2, m2):
    D = dmat(m2)
    w = [W[i] * K2[i] / (K2[i] + d2) for i in range(N)]
    return sum(w[i] * sum(D[i][j] * w[j] for j in range(N)) for i in range(N)) / sum(w) ** 2


def hs_at(kap, lk, m2):
    def phi(d):
        kk = kap + lk * ddav(d * d, m2)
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
            v = d * d / (4 * PI2 * phi(d)[1]) - loop4(d * d)
            if v < 0 and (best is None or v < best[1]):
                best = (d, v)
    return best if best else (0.0, 0.0)


def vks(d, kap, lk, m2):
    d2 = d * d
    it = itil(d2)
    return -loop4(d2) + d2 * it / (2 * PI2) - d2 * it * it * (kap + lk * ddav(d2, m2)) / (4 * PI2)


def ks_at(kap, lk, m2):
    us = [math.log(1e-7) * (1 - i / 120) for i in range(121)]
    vs = [vks(math.exp(u), kap, lk, m2) for u in us]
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
        if vks(math.exp(c), kap, lk, m2) < vks(math.exp(d), kap, lk, m2):
            hi = d
        else:
            lo = c
    u = 0.5 * (lo + hi)
    return math.exp(u), vks(math.exp(u), kap, lk, m2)


def const_gap(solver, kap, lk, lh):
    m2 = self_consistent(lambda m2: f2c(solver(kap, lk, m2)[0] ** 2), lh)
    d, v = solver(kap, lk, m2)
    return d, m2, v


def mass_operator(lk, m2, gap):
    D = dmat(m2)
    c1, c2 = 2 * lk, 0.5 * lk
    T = [[0.0] * (2 * N) for _ in range(2 * N)]
    for j in range(N):
        a = K2[j] + gap[j] ** 2
        x = gap[j] ** 2 / a ** 2
        for i in range(N):
            w = W[j] * K2[j] * D[i][j]
            T[i][j] = c1 * w * (1 / a - x)
            T[i][N + j] = c1 * w * x
            T[N + i][j] = c2 * w * x
            T[N + i][N + j] = c2 * w * (1 / a - x)
    return T


def mass_phase(c):
    """pure mho_1 mass phase (massless zeugon): Newton on m = Int c Dav m/(k^2+m^2), energy -2 Int dmu[...]"""
    S, ok = cjt_newton(0.0, c, 0.0, [0.3] * N)
    m0 = sigma_at(0.0, 0.0, c, 0.0, S)
    v = -2 * sum(W[i] * K2[i] / (16 * PI2) * (math.log1p(S[i] ** 2 / K2[i]) - S[i] ** 2 / (K2[i] + S[i] ** 2)) for i in range(N))
    return m0, v, ok


note("# masschannel_check (Python 3, standard library): pairing versus Dirac mass; Landau gauge")
note(f"# grid: 20 x 6 Gauss-Legendre nodes in t = ln k^2 on [-40, 0] ({N} nodes)")

# ---------------------------------------------------------------- MP01 gauge algebra (Euclidean gammas, exact)
class G:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a, s.b = Fr(a), Fr(b)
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
def madd(A, B): return [[A[i][j] + B[i][j] for j in range(len(A))] for i in range(len(A))]
def mt(A): return [list(r) for r in zip(*A)]
def mdag(A): return [[x.conj() for x in r] for r in zip(*A)]
def msc(A, c): return [[x * c for x in r] for r in A]
def is_scalar(M, c): return all((M[i][j] - (c if i == j else Z0)).iszero() for i in range(len(M)) for j in range(len(M)))


sig = [[[O1, Z0], [Z0, O1]], [[Z0, O1], [O1, Z0]], [[Z0, -Ii], [Ii, Z0]], [[O1, Z0], [Z0, -O1]]]
gam = []
for mu in range(4):
    g = mz(4)
    for a in range(2):
        for b in range(2):
            g[a][b + 2] = sig[mu][a][b]
            g[a + 2][b] = sig[mu][a][b] if mu == 0 else -sig[mu][a][b]
    gam.append(g)
gE = [msc(gam[j], -Ii) for j in (1, 2, 3)] + [gam[0]]
q = [Fr(3), Fr(-1), Fr(2), Fr(5)]
qq = sum(x * x for x in q)
F, L = mz(4), mz(4)
for m_ in range(4):
    for n_ in range(4):
        gg = mm(gE[m_], gE[n_])
        dfe = Fr(1 if m_ == n_ else 0)
        F = madd(F, msc(gg, G(dfe)))
        L = madd(L, msc(gg, G(dfe - q[m_] * q[n_] / qq)))
check("MP01", is_scalar(F, G(4)) and is_scalar(L, G(3)),
      "exact: g_mu g_nu delta_mu_nu = 4, g_mu g_nu (delta - q q/q^2)_mu_nu = 3 (Euclidean gammas, q = (3,-1,2,5)): Landau kernel = 3/4 Feynman kernel")

# ---------------------------------------------------------------- MP04 two-mass Nambu spectrum (exact)
g5 = msc(mm(mm(gam[0], gam[1]), mm(gam[2], gam[3])), Ii)
Cm = msc(mm(gam[2], gam[0]), Ii)
Sing = mm(Cm, g5)


def nambu2(K, D, m1, m2, p):
    al = [mm(gam[0], gam[i]) for i in (1, 2, 3)]
    def h(qv, m):
        H = mz(4)
        for a in range(4):
            for b in range(4):
                v = gam[0][a][b] * G(m)
                for i in range(3):
                    v = v + al[i][a][b] * G(qv[i])
                H[a][b] = v
        return H
    mp = [-x for x in p]
    KD = msc(K, G(D).conj())
    mKT = msc(mt(KD), G(-1))
    B = mz(16)
    blk = {(0, 0): h(p, m1), (1, 1): h(p, m2), (2, 2): msc(mt(h(mp, m1)), G(-1)), (3, 3): msc(mt(h(mp, m2)), G(-1)),
           (1, 2): mdag(KD), (2, 1): KD, (0, 3): mdag(mKT), (3, 0): mKT}
    for (I, J), M in blk.items():
        for a in range(4):
            for b in range(4):
                B[4 * I + a][4 * J + b] = M[a][b]
    return B


ok04 = True
for D, m1, m2 in [(Fr(7, 10), Fr(2, 5), Fr(0)), (Fr(1, 2), Fr(1, 3), Fr(-1, 4)), (Fr(0), Fr(3, 5), Fr(1, 5))]:
    p = [Fr(3, 10), Fr(-1, 5), Fr(1, 2)]
    p2 = sum(x * x for x in p)
    H = nambu2(Sing, D, m1, m2, p)
    H2 = mm(H, H)
    X = [[H2[i][j] - (G(p2) if i == j else Z0) for j in range(16)] for i in range(16)]
    s, d = m1 * m1 + m2 * m2, m1 * m1 - m2 * m2
    c1 = 2 * D * D + s
    Q = (D * D + s / 2) ** 2 - d * d / 4 - D * D * (m1 - m2) ** 2
    poly = madd(madd(mm(X, X), msc(X, G(-c1))), [[G(Q) if i == j else Z0 for j in range(16)] for i in range(16)])
    ok04 &= is_scalar(poly, Z0)
check("MP04", ok04, "exact: (H^2 - p^2)^2 - (2 Delta^2 + s)(H^2 - p^2) + [(Delta^2 + s/2)^2 - d^2/4 - Delta^2 (m_1-m_2)^2] = 0 for the 16x16 Nambu "
      "Hamiltonian (three rational (Delta, m_1, m_2)): the fermion determinant per momentum is P = (k^2+Delta^2+s/2)^2 - d^2/4 - Delta^2 (m_1-m_2)^2")

# ---------------------------------------------------------------- MP05 curvature of L = 2 ln P (analytic derivative, exact rationals)
def Pexact(k2, D, m1, m2):
    s, d = m1 * m1 + m2 * m2, m1 * m1 - m2 * m2
    return (k2 + D * D + s / 2) ** 2 - d * d / 4 - D * D * (m1 - m2) ** 2
# second derivatives of ln P at m = 0 by exact polynomial coefficients: P = A^2 + A s - Delta^2 (m1-m2)^2 + O(m^4)
k2, D = Fr(1, 25), Fr(1, 5)
A = k2 + D * D
eps = Fr(1, 10 ** 6)
# ln P(eps,0) ~ 2 ln A + (A eps^2 - D^2 eps^2)/A^2 ; check P(eps, 0) - A^2 exactly against the quadratic form
q11 = (Pexact(k2, D, eps, Fr(0)) - A * A) / eps ** 2
q12 = (Pexact(k2, D, eps, eps) - Pexact(k2, D, eps, -eps) - Pexact(k2, D, -eps, eps) + Pexact(k2, D, -eps, -eps)) / (4 * eps ** 2)
want11 = A - D * D
want12 = 2 * D * D
check("MP05", abs(q11 - want11) < Fr(1, 10 ** 9) and q12 == want12,
      "exact: P = A^2 + A(m_1^2+m_2^2) - Delta^2 (m_1-m_2)^2 + O(m^4), so (1/4) dL/dm_1 = m_1/A - Delta^2 (m_1-m_2)/A^2 and (1/4) dL/dm_2 = m_2/A + Delta^2 (m_1-m_2)/A^2 at linear order")

# ---------------------------------------------------------------- MP06 normal-vacuum critical couplings
T0n = [[W[j] * dav(K2[i], K2[j], 0.0) for j in range(N)] for i in range(N)]
mu0 = top_eig(T0n)
check("MP06", abs(1 / mu0 - 0.25) < 0.012 and abs(1 / (0.75 * mu0) - 1 / 3) < 0.016,
      f"massless ladder on this grid: lam_c = {1/mu0:.5f} (continuum 1/4), Landau {1/(0.75*mu0):.5f} (continuum 1/3); "
      f"so 2 lambda mu: set A (lambda 0.15) Feynman {0.3*mu0:.4f}, Landau {0.225*mu0:.4f}; sets R, Z (0.30) Feynman {0.6*mu0:.4f}, Landau {0.45*mu0:.4f}")

# ---------------------------------------------------------------- Rust numbers (production grid) for comparison
rust = {}
fn = os.path.join(ROOT, 'data', 'masschannel', 'paired_stability.csv')
with open(fn) as fh:
    for r in csv.DictReader(fh):
        key = (int(float(r['set_index(0=A;1=R;2=Z)'])), float(r['gauge_factor']), int(float(r['method(0=CJT;1=HS;2=KS)'])))
        rust[key] = float(r['mu_mass_coherent'])

# ---------------------------------------------------------------- MP03 Landau-gauge backgrounds; MP07 stability; MP08 mass phase
res = {}
for si, (name, kap, lam) in enumerate([("A", 0.9, 0.15), ("R", 0.45, 0.30)]):
    for gf in (1.0, 0.75):
        lk = gf * lam
        S, s0, m2c, vc, okc = cjt(kap, lk, lam)
        dh, mh, vh = const_gap(hs_at, kap, lk, lam)
        dk, mk, vk = const_gap(ks_at, kap, lk, lam)
        res[(name, gf)] = (S, s0, m2c, vc, dh, mh, dk, mk)
        note(f"BG set {name} gauge factor {gf}: CJT Sigma(0) = {s0:.5e} (M = {math.sqrt(m2c):.4e}, V = {vc:.5e}, ok {okc}); HS Delta = {dh:.5e}; KS Delta = {dk:.5e}")
A_L, R_L = res[("A", 0.75)], res[("R", 0.75)]
check("MP03", min(A_L[1], A_L[4], A_L[6]) > 0.1 and R_L[4] == 0.0 and R_L[6] == 0.0 and R_L[1] < 0.02,
      f"Landau gauge: set A superfluid in CJT/HS/KS (gaps {A_L[1]:.4e}, {A_L[4]:.4e}, {A_L[6]:.4e}); set R: HS and KS have NO superfluid "
      f"solution and the CJT gap collapses to {R_L[1]:.3e} (Rust: 4.9e-3 on its grid)")

worst = 0.0
verdict_ok = True
for (name, gf), (S, s0, m2c, vc, dh, mh, dk, mk) in res.items():
    si = 0 if name == "A" else 1
    for mi, (gap, m2z) in enumerate([(S, m2c), ([dh] * N, mh), ([dk] * N, mk)]):
        if gap[0] == 0.0 and max(gap) == 0.0:
            continue
        mu = top_eig(mass_operator(gf * (0.15 if name == "A" else 0.30), m2z, gap))
        r = rust.get((si, gf, mi))
        dev = abs(mu - r) / r if r else float('nan')
        worst = max(worst, dev) if r else worst
        verdict_ok &= (r is None) or ((mu < 1) == (r < 1))
        note(f"PAIRED set {name} gf {gf} method {['CJT','HS','KS'][mi]}: mu = {mu:.5f} (Rust {r if r is None else round(r,5)}) -> {'stable' if mu < 1 else 'UNSTABLE'}")
check("MP07", verdict_ok and worst < 0.05,
      f"stability of the paired vacua against Dirac masses agrees with the Rust program in every case (set A stable, set R unstable); max relative difference of mu {worst:.1e} (different grids)")

mA_L = mass_phase(2 * 0.75 * 0.15)
mR_F = mass_phase(2 * 1.0 * 0.30)
mA_F = mass_phase(2 * 1.0 * 0.15)
note(f"MASS PHASE: set A Landau m(0) = {mA_L[0]:.3e}; set A Feynman m(0) = {mA_F[0]:.4e}, V = {mA_F[1]:.4e} (paired {res[('A',1.0)][3]:.4e}); "
     f"set R Feynman m(0) = {mR_F[0]:.4e}, V = {mR_F[1]:.4e} (paired {res[('R',1.0)][3]:.4e})")
check("MP08", mA_L[0] == 0.0 and mA_F[1] > res[('A', 1.0)][3] and mR_F[1] < res[('R', 1.0)][3],
      "set A: no mass phase in the Landau gauge, and in the Feynman gauge the mass phase lies far above the paired vacuum; set R: the mho_1 mass phase lies BELOW the paired vacuum")

# ---------------------------------------------------------------- MP10 the excluded point of the window, (0.8, 0.10)
# The Rust scan (MC09b) excludes (kappa, lambda) = (0.8, 0.10). Here the six (method, gauge) gaps are recomputed with the
# independent Python solvers: in the Landau gauge no method may have a gap (the negative claim); the Feynman-gauge
# values are reported (the point lies on the constant-gap critical line kappa = 1 - 2 lambda, so HS and KS are marginal).
g10 = {}
for gf in (1.0, 0.75):
    _, s0_10, _, _, _ = cjt(0.8, gf * 0.10, 0.10)
    dh10 = const_gap(hs_at, 0.8, gf * 0.10, 0.10)[0]
    dk10 = const_gap(ks_at, 0.8, gf * 0.10, 0.10)[0]
    g10[gf] = (s0_10, dh10, dk10)
    note(f"WINDOW point (0.8, 0.10) gauge factor {gf}: CJT Sigma(0) = {s0_10:.4e}, HS Delta = {dh10:.4e}, KS Delta = {dk10:.4e}")
check("MP10", max(g10[0.75]) <= 1e-6 and g10[1.0][0] > 1e-6,
      f"(kappa, lambda) = (0.8, 0.10): Landau gauge: no gap in CJT, HS or KS ({g10[0.75][0]:.2e}, {g10[0.75][1]:.2e}, {g10[0.75][2]:.2e}); "
      f"Feynman gauge: CJT Sigma(0) = {g10[1.0][0]:.4e}, HS Delta = {g10[1.0][1]:.3e}, KS Delta = {g10[1.0][2]:.3e} (Rust MC09b: 3.50e-2, 1.74e-3, 1.48e-3)")

# ---------------------------------------------------------------- MP11 the viable window in a second language
# The Rust scan (MC09) finds every point of the grid kappa in {0.8, 0.9, 0.95}, lambda in {0.10, 0.15, 0.20, 0.25} except
# (0.8, 0.10) viable.  Its statement contains negative parts (no instability towards a Dirac mass, no mass phase below the
# paired vacuum), which need a second language (rule E4; audit round 4, finding B3).  Here the eleven viable points are
# recomputed with the independent Python solvers on the Python grid, with the requirements of MC09 at each point:
#   (a) kappa < 1, so the contact term alone does not pair (its scalar channel is critical at kappa = 1);
#   (b) CJT, HS and KS paired in both gauges (gap above 1e-6);
#   (c) every one of these paired vacua stable against Dirac masses: largest eigenvalue mu of the mass operator below 1;
#   (d) the paired CJT vacuum below the pure mho_1 mass phase in both gauges.
# The verdicts are compared with the Rust file data/masschannel/viable_window.csv, and the largest mu with its column
# max_mu_mass (different grids: 120 nodes here, 400 in Rust, so the values agree only approximately).
rust_win = {}
with open(os.path.join(ROOT, 'data', 'masschannel', 'viable_window.csv')) as fh:
    for r in csv.DictReader(fh):
        rust_win[(round(float(r['kappa']), 2), round(float(r['lambda']), 2))] = (float(r['max_mu_mass']), float(r['viable']))
win_ok, win_dev, win_list, win_mumax, win_gmin = True, 0.0, [], 0.0, float('inf')
for kap in (0.8, 0.9, 0.95):
    for lam in (0.10, 0.15, 0.20, 0.25):
        if (kap, lam) == (0.8, 0.10):
            continue  # the excluded point: MP10
        ok_b, ok_d, mu_max, gmin = True, True, 0.0, float('inf')
        for gf in (1.0, 0.75):
            lk = gf * lam
            S, s0, m2c, vc, okc = cjt(kap, lk, lam)
            dh, mh, vh = const_gap(hs_at, kap, lk, lam)
            dk, mk, vk = const_gap(ks_at, kap, lk, lam)
            gmin = min(gmin, s0, dh, dk)
            if s0 <= 1e-6 or dh <= 1e-6 or dk <= 1e-6:
                ok_b = False
                continue
            for gap, m2z in ((S, m2c), ([dh] * N, mh), ([dk] * N, mk)):
                mu_max = max(mu_max, top_eig(mass_operator(lk, m2z, gap)))
            if mass_phase(2 * lk)[1] < vc:
                ok_d = False
        viable = kap < 1 and ok_b and mu_max < 1 and ok_d
        rmu, rviable = rust_win[(kap, lam)]
        win_dev = max(win_dev, abs(mu_max - rmu) / rmu)
        win_ok = win_ok and viable and rviable == 1.0
        win_mumax, win_gmin = max(win_mumax, mu_max), min(win_gmin, gmin)
        if viable:
            win_list.append(f"({kap}, {lam})")
        note(f"WINDOW kappa = {kap:.2f} lambda = {lam:.2f}: min gap over methods and gauges = {gmin:.4e}; max mass-channel mu = "
             f"{mu_max:.4f} (Rust {rmu:.4f}); paired below mass phase: {ok_d} -> {'VIABLE' if viable else 'excluded'}")
check("MP11", win_ok and len(win_list) == 11 and win_dev < 0.05,
      f"every one of the eleven points of the window that Rust finds viable is viable here too: [{', '.join(win_list)}]; "
      f"smallest gap over the points, methods and gauges {win_gmin:.4e}; largest mass-channel mu {win_mumax:.4f} < 1; "
      f"largest relative difference of mu from Rust {win_dev:.1e} (different grids)")

# ---------------------------------------------------------------- MP09 CJT axion mass from the momentum-dependent gap of set A
# V(theta) = -2 Int dmu sum_pm ln(1 + M_pm^2/k^2), M_pm^2 = Sigma^2 + m^2 -/+ 2 Sigma m cos(theta) (Sigma(k) frozen, leading
# order in m); m_ax^2 = V''(pi/2)/F^2, compared with the closed form 16 m^2 J/F^2, J = Int dmu Sigma^2/(k^2+Sigma^2)^2.
# Uses the Rust production grid (50 panels x 8 nodes on [-40, 0]) and the Rust profile data/condensate/cjt_sigma_setA.csv.
kg, wg = log_grid(-40.0, 50, 8)
prof = [tuple(map(float, r)) for r in list(csv.reader(open(os.path.join(ROOT, 'data', 'condensate', 'cjt_sigma_setA.csv'))))[1:]]
grid_ok = len(prof) == len(kg) and max(abs(a - b[0]) / a for a, b in zip(kg, prof)) < 1e-12
sigA = [b[1] for b in prof]
FA = None
with open(os.path.join(ROOT, 'data', 'condensate', 'summary.csv')) as fh:
    for r in csv.DictReader(fh):
        if abs(float(r['kappa']) - 0.9) < 1e-9:
            FA, ratioA = float(r['CJT_F']), float(r['CJT_ma_over_m'])
mA = 1e-4
def vth_rel(th):
    """V(theta) - V(pi/2), summed mode by mode in the numerically stable form
    ln(k^2 + M_pm^2(theta)) - ln(k^2 + M_0^2) = log1p((M_pm^2(theta) - M_0^2)/(k^2 + M_0^2)), M_0^2 = Sigma^2 + m^2."""
    v = 0.0
    for k, w, sg in zip(kg, wg, sigA):
        m02 = sg * sg + mA * mA
        for sgn in (1, -1):
            v += -2 * w * k / (16 * PI2) * math.log1p(-sgn * 2 * sg * mA * math.cos(th) / (k + m02))
    return v
h = 1e-2
vpp = (vth_rel(math.pi / 2 + h) + vth_rel(math.pi / 2 - h)) / h ** 2
Jint = sum(w * k / (16 * PI2) * sg * sg / (k + sg * sg) ** 2 for k, w, sg in zip(kg, wg, sigA))
r_fd = math.sqrt(vpp / FA ** 2) / mA
r_cf = 4 * math.sqrt(Jint) / FA
check("MP09", grid_ok and abs(r_fd - r_cf) / r_cf < 1e-4 and abs(r_cf - ratioA) / ratioA < 1e-6,
      f"set A, momentum-dependent CJT gap: m_ax/m from V''(pi/2)/F^2 by finite differences = {r_fd:.6f}; closed form 4 sqrt(J)/F = {r_cf:.6f}; Rust {ratioA:.6f}")

note(f"# SUMMARY: {npass} PASS, {nfail} FAIL; run time {time.time()-T0:.0f} s")
with open(os.path.join(ROOT, 'reports', 'masschannel_python.txt'), 'w') as fh:
    fh.write("\n".join(lines) + "\n")
