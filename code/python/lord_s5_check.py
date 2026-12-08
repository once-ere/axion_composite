#!/usr/bin/env python3
"""lord_s5_check.py -- PROJECT axion_composite, Stage 5: checks, in Python (standard library only), of the
equations of Sections 2, 3 and 5 of E. A. Lord, "General relativity from gauge invariance", Proc. Camb. Phil.
Soc. 69 (1971) 423, on which the Stage 5 document rests when it follows Lord from his gauge theory (Section 4)
to Einstein's equations (Section 5): the potentials of the linear spin-2 field (2.26)-(2.37), its interaction
(3.10)-(3.22), and every equation of Section 5 that the document uses.  The relations of Section 1, of Section 2
up to (2.25) and of Section 4 are checked by code/python/lord_check.py, code/rust/lord and
code/wolfram/lord_check.wl; the findings of this program are repeated in exact arithmetic by
code/wolfram/lord_s5_check.wl.

METHOD.  A field is stored by its Taylor coefficients at x = 0 up to the total degree 4 (a "jet").  Products,
inverses and derivatives of jets are exact up to rounding, except that each derivative makes the coefficients of
the highest remaining degree unreliable; a relation that contains k derivatives of the metric is therefore
compared on the coefficients of degree <= 4 - k (at x = 0 at least).  Two kinds of statement are tested:
  * exact relations, valid at every value of Lord's coupling g: the metric comes from random reference vectors
    h_a^mu(x) = delta_a^mu + (random polynomial), with g = 0.83;
  * relations "in the limit g -> 0" (Lord's (5.4)-(5.7), the limit of (5.14), and (5.16)): the reference
    vectors are h_a^mu = delta_a^mu + c g a_a^mu with a random field a_a^mu(x), and every quantity is computed at
    the imaginary coupling g = i*EPS with EPS = 1e-30.  A quantity that is analytic in g and vanishes at g = 0,
    divided by g, then equals its derivative at g = 0 up to a relative error of order EPS (the "complex-step"
    derivative), so the limits are obtained to rounding accuracy without any difference quotient.
A relation that holds is printed PASS with its largest residual (below 1e-9).  For an equation that, as printed,
does not follow from Lord's definitions, the check asserts BOTH the zero residual of the corrected form AND the
non-zero residual (above 1e-3) of the printed form; PASS then means "the finding is confirmed".

LORD'S CONVENTIONS (as in the other Stage 5 programs).  eta = diag(1,-1,-1,-1); h_a^mu are the reference vectors
(frame index a, coordinate index mu) and h_mu^a their inverse; g^(mu nu) = h_a^mu h^(a nu) (4.34) and g_(mu nu) its
inverse; d_a = h_a^mu d_mu.  The affine connection Gamma_(mu nu)^rho carries the direction of the derivative as its
SECOND lower index: D_nu v^rho = d_nu v^rho + Gamma_(mu nu)^rho v^mu (4.38) and D_nu v_mu = d_nu v_mu -
Gamma_(mu nu)^rho v_rho; with zero torsion it is the Christoffel symbol (4.43).  The curvature is Lord's (4.46),
R_(mu nu rho)^sigma = d_nu Gamma_(rho mu)^sigma - d_mu Gamma_(rho nu)^sigma + Gamma_(rho mu)^lambda
Gamma_(lambda nu)^sigma - Gamma_(rho nu)^lambda Gamma_(lambda mu)^sigma; R_(mu nu rho sigma) = R_(mu nu rho)^tau
g_(tau sigma); the Ricci tensor is R_(mu nu) = g^(rho sigma) R_(rho mu nu sigma) (5.17) and R = g^(mu nu) R_(mu nu).
In the "special gauge" of Section 5 the Pauli matrices sigma^a are the constant matrices (1, sigma_1, sigma_2,
sigma_3); sigmabar^a = (1, -sigma); gamma^a = [[0, sigma^a], [sigmabar^a, 0]]; gamma_a = eta_aa gamma^a;
gamma^ab = (1/2)[gamma^a, gamma^b]; the spinor connection is Gamma_a = (1/2) g a_abc gamma^bc as printed in (4.15).
ARRAY CONVENTIONS: h[a][mu] = h_a^mu; hi[mu][a] = h_mu^a; gam[m][n][r] = Gamma_(mn)^r; R[(m,n,r,s)] =
R_(mn r)^s; Rl[(m,n,r,s)] = R_(mnrs); C[b][a][e] = C_ba^e of (4.17); a3[a][b][c] = a_abc of (4.15).

CHECKS (one line each: CHECK <id>-py PASS|FAIL <text>):
  LD2.26 LD2.30 LD2.36 LD2.37            Section 2: potentials of the linear spin-2 field
  LD3.13 LD3.22 LD3.15                   Section 3: the trace of (3.10), its inversion (3.22), the cyclic identity (3.15)
  LD5.02 LD5.04 LD5.07 LD5.12 LD5.14 LD5.14L LD5.16 LD5.24 LD5.21 LD5.26 LD5.27 LD5.28 LD5.29 LD5.SG LD5.09
Run:    python3 code/python/lord_s5_check.py
Report: reports/lord_s5_python.txt
"""
import itertools
import os
import random
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DEG = 4                         # truncation degree of the jets
ETA = (1.0, -1.0, -1.0, -1.0)   # eta = diag(1, -1, -1, -1)
TOL = 1e-9                      # a relation holds when its residual is below TOL
BIG = 1e-3                      # a printed form fails when its residual is above BIG
EPS = 1e-30                     # imaginary step of the complex-step limits
R4 = range(4)

# ======================================================================================
# Monomials of total degree <= DEG in x^0..x^3, product and derivative tables
# ======================================================================================
MONS = []
for _d in range(DEG + 1):
    for _e0 in range(_d, -1, -1):
        for _e1 in range(_d - _e0, -1, -1):
            for _e2 in range(_d - _e0 - _e1, -1, -1):
                MONS.append((_e0, _e1, _e2, _d - _e0 - _e1 - _e2))
NM = len(MONS)
INDEX = {e: i for i, e in enumerate(MONS)}
DEGS = [sum(e) for e in MONS]
MBI = []   # MBI[i] = list of (j, k): monomial i times monomial j is monomial k (kept if degree <= DEG)
for _a in MONS:
    _lst = []
    for _j, _b in enumerate(MONS):
        _s = (_a[0] + _b[0], _a[1] + _b[1], _a[2] + _b[2], _a[3] + _b[3])
        if sum(_s) <= DEG:
            _lst.append((_j, INDEX[_s]))
    MBI.append(_lst)
DER = []   # DER[mu] = list of (i, k, f): d/dx^mu of monomial i is f times monomial k
for _mu in R4:
    _lst = []
    for _i, _a in enumerate(MONS):
        if _a[_mu]:
            _b = list(_a)
            _b[_mu] -= 1
            _lst.append((_i, INDEX[tuple(_b)], float(_a[_mu])))
    DER.append(_lst)


# ---------------- jets: lists of NM complex numbers ----------------
def jz():
    return [0j] * NM


def jc(z):
    r = [0j] * NM
    r[0] = complex(z)
    return r


def jadd(a, b):
    return [x + y for x, y in zip(a, b)]


def jsub(a, b):
    return [x - y for x, y in zip(a, b)]


def jsc(a, z):
    return [x * z for x in a]


def jmacc(r, a, b, s=1.0):
    """r += s * a * b (truncated product)"""
    for i, ai in enumerate(a):
        if ai:
            ai = ai * s
            for j, k in MBI[i]:
                r[k] += ai * b[j]


def jmul(a, b):
    r = [0j] * NM
    jmacc(r, a, b)
    return r


def jd(a, mu):
    r = [0j] * NM
    for i, k, f in DER[mu]:
        r[k] += f * a[i]
    return r


def jnorm(a, k=DEG):
    return max(abs(x) for x, d in zip(a, DEGS) if d <= k)


def jsum(terms):
    r = [0j] * NM
    for t in terms:
        for i, x in enumerate(t):
            r[i] += x
    return r


RNG = random.Random(19710819)


def rpoly(amp, dmin=0, dmax=DEG):
    """a real random polynomial, as a jet, with coefficients falling with the degree"""
    r = [0j] * NM
    for i, d in enumerate(DEGS):
        if dmin <= d <= dmax:
            r[i] = complex(amp * RNG.uniform(-1.0, 1.0) / (1.0 + d))
    return r


# ---------------- 4 x 4 matrices of jets and plain complex matrices ----------------
def mmul(A, B):
    R = []
    for i in range(len(A)):
        row = []
        for j in range(len(B[0])):
            s = [0j] * NM
            for k in range(len(B)):
                jmacc(s, A[i][k], B[k][j])
            row.append(s)
        R.append(row)
    return R


def ninv(A):
    """inverse of a plain complex matrix: Gauss-Jordan elimination with partial pivoting"""
    n = len(A)
    M = [list(map(complex, r)) + [1.0 + 0j if i == j else 0j for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]


def minv(A):
    """inverse of a matrix of jets by Newton iteration X -> X (2 - A X) from the inverse of its value at x = 0;
    the error I - A X starts at degree 1 and its degree doubles at each step, so 3 steps reach degree 7 > DEG"""
    n = len(A)
    X = [[jc(z) for z in row] for row in ninv([[A[i][j][0] for j in range(n)] for i in range(n)])]
    for _ in range(3):
        AX = mmul(A, X)
        T = [[jsub(jc(2.0), AX[i][j]) if i == j else jsc(AX[i][j], -1.0) for j in range(n)] for i in range(n)]
        X = mmul(X, T)
    return X


def nmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def nsub(A, B):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def nsc(A, z):
    return [[x * z for x in r] for r in A]


def ntr(A):
    return sum(A[i][i] for i in range(len(A)))


def nnorm(A):
    return max(abs(x) for r in A for x in r)


# ======================================================================================
# Report
# ======================================================================================
LINES = ["# lord_s5_check.py (Python): Sections 2, 3 and 5 of E. A. Lord (1971): the potentials of the linear "
         "spin-2 field, its interaction, the limit g -> 0 and Einstein's equations.",
         "# Jets of total degree 4 at x = 0; limits g -> 0 by the complex step g = i*1e-30; independent of "
         "code/wolfram/lord_s5_check.wl."]
NPASS = [0, 0]


def check(cid, ok, text):
    ok = bool(ok)
    NPASS[0 if ok else 1] += 1
    line = f"CHECK {cid}-py {'PASS' if ok else 'FAIL'} {text}"
    LINES.append(line)
    print(line, flush=True)


def e(x):
    return f"{x:.1e}"


def f3(x):
    return f"{x:.3f}"


def eta_(m, n):
    return ETA[m] if m == n else 0.0


# ======================================================================================
# Lord's Dirac matrices (constant: the special gauge of Section 5)
# ======================================================================================
SIG = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]
SIGB = [SIG[0]] + [[[-x for x in r] for r in s] for s in SIG[1:]]


def gamma_up(a):
    s, sb = SIG[a], SIGB[a]
    return [[0j, 0j, complex(s[0][0]), complex(s[0][1])], [0j, 0j, complex(s[1][0]), complex(s[1][1])],
            [complex(sb[0][0]), complex(sb[0][1]), 0j, 0j], [complex(sb[1][0]), complex(sb[1][1]), 0j, 0j]]


GU = [gamma_up(a) for a in R4]                                        # gamma^a
GD = [nsc(GU[a], ETA[a]) for a in R4]                                 # gamma_a
GUU = [[nsc(nsub(nmul(GU[a], GU[b]), nmul(GU[b], GU[a])), 0.5) for b in R4] for a in R4]   # gamma^ab
GDD = [[nsc(GUU[a][b], ETA[a] * ETA[b]) for b in R4] for a in R4]                          # gamma_ab


# ======================================================================================
# Geometry of reference vectors: metric, Christoffel connection, Lord's curvature
# ======================================================================================
def metric(h):
    """h[a][mu] = h_a^mu  ->  hi[mu][a] = h_mu^a, gup = g^(mu nu) = h_a^mu eta^ab h_b^nu, gdn = its inverse"""
    hi = minv(h)            # hi[mu][a]: sum_a hi[mu][a] h[a][nu] = delta_mu^nu
    gup = [[jsum(jsc(jmul(h[a][m], h[a][n]), ETA[a]) for a in R4) for n in R4] for m in R4]
    gdn = [[jsum(jsc(jmul(hi[m][a], hi[n][a]), ETA[a]) for a in R4) for n in R4] for m in R4]
    return hi, gup, gdn


def christoffel(gup, gdn):
    """Gamma_(mu nu)^rho = (1/2) g^(rho sigma)(d_nu g_(sigma mu) + d_mu g_(nu sigma) - d_sigma g_(mu nu)): Lord's
    (4.43) with zero torsion"""
    dg = [[[jd(gdn[m][n], k) for n in R4] for m in R4] for k in R4]      # dg[k][m][n] = d_k g_mn
    low = [[[jsc(jsub(jadd(dg[n][s][m], dg[m][n][s]), dg[s][m][n]), 0.5) for s in R4] for n in R4] for m in R4]
    return [[[jsum(jmul(gup[r][s], low[m][n][s]) for s in R4) for r in R4] for n in R4] for m in R4]


def curvature(gam, gdn, gup):
    """Lord's (4.46), its lowered form, the Ricci tensor (5.17) and the scalar"""
    dgam = [[[[jd(gam[m][n][r], k) for r in R4] for n in R4] for m in R4] for k in R4]   # dgam[k][m][n][r]
    R = {}
    for m, n, r, s in itertools.product(R4, R4, R4, R4):
        v = jsub(dgam[n][r][m][s], dgam[m][r][n][s])
        for l in R4:
            jmacc(v, gam[r][m][l], gam[l][n][s])
            jmacc(v, gam[r][n][l], gam[l][m][s], -1.0)
        R[(m, n, r, s)] = v
    Rl = {(m, n, r, s): jsum(jmul(R[(m, n, r, t)], gdn[t][s]) for t in R4)
          for m, n, r, s in itertools.product(R4, R4, R4, R4)}
    Ric = [[jsum(jmul(gup[r][s], Rl[(r, m, n, s)]) for r in R4 for s in R4) for n in R4] for m in R4]
    Rs = jsum(jmul(gup[m][n], Ric[m][n]) for m in R4 for n in R4)
    return R, Rl, Ric, Rs


def cov(T, rank, gam):
    """covariant derivative of a tensor with lower indices (a dict of jets): D_lam T_(i1..ir) = d_lam T -
    sum over the slots of Gamma_(i lam)^k T_(..k..); returned as a dict keyed (lam, i1, ..., ir)"""
    out = {}
    for lam in R4:
        for idx in itertools.product(R4, repeat=rank):
            v = jd(T[idx], lam)
            for slot in range(rank):
                for k in R4:
                    idx2 = idx[:slot] + (k,) + idx[slot + 1:]
                    jmacc(v, gam[idx[slot]][lam][k], T[idx2], -1.0)
            out[(lam,) + idx] = v
    return out


def weyl(Rl, Ric, Rs, gdn):
    """the bracket of Lord's (5.28)"""
    C = {}
    for m, n, r, s in itertools.product(R4, R4, R4, R4):
        v = list(Rl[(m, n, r, s)])
        jmacc(v, gdn[m][r], Ric[n][s], 0.5)
        jmacc(v, gdn[m][s], Ric[n][r], -0.5)
        jmacc(v, gdn[n][s], Ric[m][r], 0.5)
        jmacc(v, gdn[n][r], Ric[m][s], -0.5)
        gg = jsub(jmul(gdn[m][r], gdn[n][s]), jmul(gdn[m][s], gdn[n][r]))
        jmacc(v, Rs, gg, -1.0 / 6.0)
        C[(m, n, r, s)] = v
    return C


def random_frame(amp):
    """reference vectors h_a^mu = delta_a^mu + amp * (random polynomial of degree 1..4)"""
    return [[jadd(jc(1.0 if a == m else 0.0), rpoly(amp, 1, DEG)) for m in R4] for a in R4]


T0 = time.time()
P4 = list(itertools.product(R4, R4, R4, R4))
P3 = list(itertools.product(R4, R4, R4))

# ======================================================================================
# Section 2: the potentials of the linear spin-2 field (flat space, d_mu, eta)
# ======================================================================================
As = [[None] * 4 for _ in R4]                     # secondary potentials A_(mu nu) = A_(nu mu) (2.29)
for m in R4:
    for n in range(m, 4):
        As[m][n] = rpoly(1.0, 0, DEG)
        As[n][m] = As[m][n]
A3 = {(m, r, s): jsub(jd(As[r][m], s), jd(As[s][m], r)) for m, r, s in P3}                       # (2.32)
A4 = {(n, r, s, l): jsub(jd(A3[(r, s, l)], n), jd(A3[(n, s, l)], r)) for n, r, s, l in P4}       # (2.26)
r_pair = max(jnorm(jsub(A4[(m, n, r, s)], A4[(r, s, m, n)]), 2) for m, n, r, s in P4)
r_skew = max(jnorm(jadd(A4[(m, n, r, s)], A4[(m, n, s, r)]), 2) for m, n, r, s in P4)
r_cyc = max(jnorm(jsum([A4[(m, n, r, s)], A4[(n, r, m, s)], A4[(r, m, n, s)]]), 2) for m, n, r, s in P4)
r233 = max(jnorm(jsum([A3[(m, r, s)], A3[(r, s, m)], A3[(s, m, r)]]), 3) for m, r, s in P3)
r234 = max(jnorm(jsum([jd(A3[(m, r, s)], l), jd(A3[(m, s, l)], r), jd(A3[(m, l, r)], s)]), 2)
           for m, r, s, l in P4)
# a potential symmetric in its last two indices, put into (2.26)
Psym = {}
for r, s, l in P3:
    if s <= l:
        Psym[(r, s, l)] = rpoly(1.0, 0, DEG)
        Psym[(r, l, s)] = Psym[(r, s, l)]
A4s = {(n, r, s, l): jsub(jd(Psym[(r, s, l)], n), jd(Psym[(n, s, l)], r)) for n, r, s, l in P4}
s_sym = max(jnorm(jsub(A4s[(n, r, s, l)], A4s[(n, r, l, s)]), 3) for n, r, s, l in P4)
s_skw = max(jnorm(jadd(A4s[(n, r, s, l)], A4s[(n, r, l, s)]), 3) for n, r, s, l in P4)
check("LD2.26", r_pair < TOL and r_skew < TOL and r_cyc < TOL and r233 < TOL and r234 < TOL
      and s_sym < TOL and s_skw > BIG,
      f"(2.26) with the potential (2.32), A_(mu rho sigma) = d_sigma A_(rho mu) - d_rho A_(sigma mu) of a symmetric "
      f"A_(mu nu): A_(mu nu rho sigma) has the symmetries (2.19) (pair {e(r_pair)}, skew {e(r_skew)}) and the cyclic "
      f"symmetry (2.21) ({e(r_cyc)}); (2.33) ({e(r233)}) and (2.34) ({e(r234)}) hold; a potential symmetric in its "
      f"last two indices gives a tensor symmetric in its last pair (residual of the symmetry {e(s_sym)}, of the skew "
      f"symmetry {f3(s_skw)}): the potential of (2.26) is skew in its last two indices, A_(rho sigma lambda) = "
      f"-A_(rho lambda sigma)")
# (2.30): an identity for any A_(mu rho sigma) that is skew in its last two indices
Q = {}
for m, r, s in P3:
    if r < s:
        Q[(m, r, s)] = rpoly(1.0, 0, DEG)
        Q[(m, s, r)] = jsc(Q[(m, r, s)], -1.0)
    elif r == s:
        Q[(m, r, s)] = jz()


def qb(a, b, c):   # A_[ab]c = A_abc - A_bac
    return jsub(Q[(a, b, c)], Q[(b, a, c)])


r230 = max(jnorm(jsub(Q[(m, r, s)], jsc(jsum([qb(s, m, r), qb(m, r, s), jsc(qb(r, s, m), -1.0)]), 0.5)))
           for m, r, s in P3)
check("LD2.30", r230 < TOL,
      f"(2.30) read with the last index mu, A_(mu rho sigma) = (1/2)(A_([sigma mu] rho) + A_([mu rho] sigma) - "
      f"A_([rho sigma] mu)), is an identity for every A_(mu rho sigma) skew in (rho sigma): residual {e(r230)} (the "
      f"printed lambda is not one of the free indices)")
# (2.35), (2.36)
Bs = {(m, s, r): jsc(jadd(A3[(m, r, s)], jd(As[r][s], m)), 0.5) for m, s, r in P3}
r235a = max(jnorm(jsub(Bs[(m, s, r)], jsc(jsub(jadd(jd(As[r][m], s), jd(As[r][s], m)), jd(As[m][s], r)), 0.5)), 3)
            for m, s, r in P3)
r235b = max(jnorm(jsub(Bs[(m, s, r)], Bs[(s, m, r)]), 3) for m, s, r in P3)
r236c = max(jnorm(jsub(A4[(m, n, r, s)], jsc(jsub(jd(Bs[(n, s, r)], m), jd(Bs[(m, s, r)], n)), 2.0)), 2)
            for m, n, r, s in P4)
r236p = max(jnorm(jsub(A4[(m, n, r, s)], jsc(jsub(jd(Bs[(m, s, r)], n), jd(Bs[(n, s, r)], m)), 2.0)), 2)
            for m, n, r, s in P4)
sizeA4 = max(jnorm(A4[k], 2) for k in P4)
check("LD2.36", r235a < TOL and r235b < TOL and r236c < TOL and r236p > BIG,
      f"(2.35) holds ({e(r235a)}) and B_(mu sigma rho) is symmetric in (mu sigma) ({e(r235b)}); with (2.26): "
      f"A_(mu nu rho sigma) = 2(d_mu B_(nu sigma rho) - d_nu B_(mu sigma rho)) (residual {e(r236c)}); the printed "
      f"(2.36), 2(d_nu B_(mu sigma rho) - d_mu B_(nu sigma rho)), has the opposite sign (residual {f3(r236p)} = twice "
      f"the size {f3(sizeA4)} of the tensor)")
# (2.37): the trace eta^(mu sigma) A_(mu nu rho sigma) is the left side of (2.37)
trA = jsum(jsc(As[k][k], ETA[k]) for k in R4)
r237 = 0.0
for r, n in itertools.product(R4, R4):
    tr_ = jsum(jsc(A4[(m, n, r, m)], ETA[m]) for m in R4)
    box = jsum(jsc(jd(jd(As[r][n], k), k), ETA[k]) for k in R4)
    lhs = jsub(box, jsum(jsc(jadd(jd(jd(As[r][k], k), n), jd(jd(As[n][k], k), r)), ETA[k]) for k in R4))
    lhs = jadd(lhs, jd(jd(trA, r), n))
    r237 = max(r237, jnorm(jsub(tr_, lhs), 2))
check("LD2.37", r237 < TOL,
      f"(2.37): the trace eta^(mu sigma) A_(mu nu rho sigma) of the tensor (2.26) built from the secondary potentials "
      f"equals the left side of (2.37), so A is traceless exactly when (2.37) holds: residual {e(r237)}")

# ======================================================================================
# Section 3: the trace of (3.10) and its inversion (3.22); pure algebra with constant tensors
# ======================================================================================
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
S6 = [[0.0] * 6 for _ in range(6)]
for i in range(6):
    for j in range(i, 6):
        S6[i][j] = S6[j][i] = RNG.uniform(-1, 1)


def pidx(m, n):
    if m == n:
        return None, 0
    return (PAIRS.index((m, n)), 1) if m < n else (PAIRS.index((n, m)), -1)


W = {}
for m, n, r, s in P4:
    i, si = pidx(m, n)
    j, sj = pidx(r, s)
    W[(m, n, r, s)] = 0.0 if i is None or j is None else si * sj * S6[i][j]
K3 = {k: (W[k] + W[(k[1], k[2], k[0], k[3])] + W[(k[2], k[0], k[1], k[3])]) / 3.0 for k in P4}
W = {k: W[k] - K3[k] for k in P4}               # now with the cyclic symmetry


def eta_trace(X):
    """Lord's trace: X_(nu rho) = eta^(mu sigma) X_(mu nu rho sigma)"""
    return [[sum(ETA[m] * X[(m, n, r, m)] for m in R4) for r in R4] for n in R4]


def lord_322(B):
    """the right side of (3.22) for a tensor B with the Riemann symmetries"""
    Bt_ = eta_trace(B)
    Bs_ = sum(ETA[m] * Bt_[m][m] for m in R4)
    return {(m, n, r, s): B[(m, n, r, s)] + 0.5 * (eta_(m, r) * Bt_[n][s] - eta_(m, s) * Bt_[n][r]
                                                  + eta_(n, s) * Bt_[m][r] - eta_(n, r) * Bt_[m][s])
            - Bs_ / 6.0 * (eta_(m, r) * eta_(n, s) - eta_(m, s) * eta_(n, r)) for m, n, r, s in P4}


A0 = lord_322(W)                                    # a traceless tensor with the Riemann symmetries
tr0 = max(abs(x) for row in eta_trace(A0) for x in row)
jj = [[0.0] * 4 for _ in R4]
for m in R4:
    for n in range(m, 4):
        jj[m][n] = jj[n][m] = RNG.uniform(-1, 1)
jt = sum(ETA[m] * jj[m][m] for m in R4)
fL = 0.37
B310 = {(m, n, r, s): A0[(m, n, r, s)] + fL * (eta_(m, r) * jj[n][s] - eta_(n, r) * jj[m][s]
                                                + eta_(n, s) * jj[m][r] - eta_(m, s) * jj[n][r]) for m, n, r, s in P4}
Bt = eta_trace(B310)
r313 = max(abs(Bt[m][n] + fL * (2 * jj[m][n] + eta_(m, n) * jt)) for m in R4 for n in R4)
r319 = max(abs(Bt[m][n] + (2 * jj[m][n] + eta_(m, n) * jt)) for m in R4 for n in R4)
Bsc = sum(ETA[m] * Bt[m][m] for m in R4)
r320 = abs(Bsc + 6 * fL * jt)
r320p = abs(Bsc + 6 * jt)
r321 = max(abs(fL * jj[m][n] - 0.5 * (eta_(m, n) * Bsc / 6.0 - Bt[m][n])) for m in R4 for n in R4)
A322 = lord_322(B310)
r322 = max(abs(A322[k] - A0[k]) for k in P4)
check("LD3.13", tr0 < TOL and r313 < TOL and r320 < TOL and r319 > BIG and r320p > BIG,
      f"(3.10) with a traceless A (trace {e(tr0)}) and the coupling f = {fL}: B_(mu nu) = eta^(rho sigma) "
      f"B_(rho mu nu sigma) = -f(2 j_(mu nu) + eta_(mu nu) j) (3.13) (residual {e(r313)}) and B = -6 f j ({e(r320)}); "
      f"(3.19) and (3.20) as printed, without f, hold only for f = 1 (residuals {f3(r319)}, {f3(r320p)})")
check("LD3.22", r321 < TOL and r322 < TOL,
      f"(3.21) holds for f j_(mu nu): f j_(mu nu) = (1/2)(eta_(mu nu) B/6 - B_(mu nu)) ({e(r321)}); (3.22) recovers A "
      f"from B for every f ({e(r322)}), and applied to any tensor with the Riemann symmetries it gives a traceless "
      f"tensor ({e(tr0)})")

# ======================================================================================
# Section 3: the cyclic identity (3.15) of the tensor B of (3.10).  At a point the first derivatives of the
# fields are free numbers, and every step of Lord's argument for (3.15) is linear in them:
#   T[t] = d_t A_(m n r s), where A_(m n r s) ranges over the 10-dimensional space of tensors with the symmetries
#          (2.19)-(2.21) (pair symmetry, skew-symmetry, cyclic symmetry, zero trace), and
#   P[r][(s, n)] = d_r j_(s n) with j_(s n) symmetric (3.9).
# Hypotheses at the point: (3.1) with (3.7), eta^(t m) d_t A_(m n r s) = f (d_r j_(s n) - d_s j_(r n)): 24 equations.
# Claim (3.15): d_t B_(m n r s) + d_m B_(n t r s) + d_n B_(t m r s) = 0 with B of (3.10).
# The check: every solution of the hypotheses (a basis of the null space of the 24 x 80 system, found by Gaussian
# elimination) satisfies the claim; the claim fails for a general point of the 80-dimensional space, and it fails on
# the solutions if the terms of (3.10) that contain j are left out (so those terms are needed).
# ======================================================================================
RNG315 = random.Random(315)     # a separate generator, so that the random fields of the other checks are unchanged


def rand_riemann():
    """a random tensor with the symmetries of a Riemann tensor (pair symmetry, skew-symmetry, cyclic symmetry)"""
    s6 = [[0.0] * 6 for _ in range(6)]
    for i in range(6):
        for j in range(i, 6):
            s6[i][j] = s6[j][i] = RNG315.uniform(-1, 1)
    w = {}
    for m, n, r, s in P4:
        i, si = pidx(m, n)
        j, sj = pidx(r, s)
        w[(m, n, r, s)] = 0.0 if i is None or j is None else si * sj * s6[i][j]
    k3 = {k: (w[k] + w[(k[1], k[2], k[0], k[3])] + w[(k[2], k[0], k[1], k[3])]) / 3.0 for k in P4}
    return {k: w[k] - k3[k] for k in P4}


def null_space(rows, ncol, tol=1e-11):
    """basis of the null space of a real matrix (list of rows), by Gauss-Jordan elimination with partial pivoting;
    returns (basis, rank)"""
    a = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(ncol):
        if r == len(a):
            break
        p = max(range(r, len(a)), key=lambda i: abs(a[i][c]))
        if abs(a[p][c]) < tol:
            continue
        a[r], a[p] = a[p], a[r]
        pv = a[r][c]
        a[r] = [v / pv for v in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c] != 0.0:
                fct = a[i][c]
                a[i] = [vi - fct * vr for vi, vr in zip(a[i], a[r])]
        piv.append(c)
        r += 1
    basis = []
    for fc in (c for c in range(ncol) if c not in piv):
        v = [0.0] * ncol
        v[fc] = 1.0
        for i, pc in enumerate(piv):
            v[pc] = -a[i][fc]
        basis.append(v)
    return basis, len(piv)


# an orthonormal basis of the traceless tensors with the Riemann symmetries (the Weyl tensors); expected dimension 10
WB = []
for _ in range(16):
    v = lord_322(rand_riemann())
    vec = [v[k] for k in P4]
    for u in WB:
        cdot = sum(x * y for x, y in zip(vec, u))
        vec = [x - cdot * y for x, y in zip(vec, u)]
    nv = sum(x * x for x in vec) ** 0.5
    if nv > 1e-8:
        WB.append([x / nv for x in vec])
NW = len(WB)
KPOS = {k: i for i, k in enumerate(P4)}
SYMP = [(m, n) for m in R4 for n in range(m, 4)]          # the 10 components of a symmetric j_(mu nu)


def sym_index(m, n):
    return SYMP.index((m, n) if m <= n else (n, m))


NX = 4 * NW + 4 * len(SYMP)                               # 80 unknowns at the point


def unpack(x):
    """T[t][(m,n,r,s)] = d_t A_(mnrs) and P[r][m][n] = d_r j_(mn) from the vector of unknowns x"""
    T = [{k: sum(x[t * NW + i] * WB[i][KPOS[k]] for i in range(NW)) for k in P4} for t in R4]
    P = [[[x[4 * NW + r * len(SYMP) + sym_index(m, n)] for n in R4] for m in R4] for r in R4]
    return T, P


def hyp_315(x):
    T, P = unpack(x)
    return [sum(ETA[t] * T[t][(t, n, r, s)] for t in R4) - fL * (P[r][s][n] - P[s][r][n]) for n in R4 for r, s in PAIRS]


TRIPLES = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]


def claim_315(x, with_j=True):
    T, P = unpack(x)
    out = []
    for t, m, n in TRIPLES:
        for r, s in PAIRS:
            tot = 0.0
            for a, b, c in ((t, m, n), (m, n, t), (n, t, m)):           # d_a B_(b c r s), cyclic in (a b c)
                tot += T[a][(b, c, r, s)]
                if with_j:
                    tot += fL * (eta_(b, r) * P[a][c][s] - eta_(c, r) * P[a][b][s]
                                 + eta_(c, s) * P[a][b][r] - eta_(b, s) * P[a][c][r])
            out.append(tot)
    return out


UNIT = [[1.0 if i == j else 0.0 for i in range(NX)] for j in range(NX)]
HCOLS = [hyp_315(u) for u in UNIT]                         # columns of the 24 x 80 matrix of the hypotheses
HROWS = [[HCOLS[j][i] for j in range(NX)] for i in range(len(HCOLS[0]))]
NS, HRANK = null_space(HROWS, NX)
r315 = max(max(abs(q) for q in claim_315(v)) / max(abs(x) for x in v) for v in NS)
r315a = max(max(abs(q) for q in claim_315(v, with_j=False)) / max(abs(x) for x in v) for v in NS)
xr = [RNG315.uniform(-1, 1) for _ in range(NX)]
r315g = max(abs(q) for q in claim_315(xr))
check("LD3.15", NW == 10 and r315 < TOL and r315a > BIG and r315g > BIG,
      f"(3.15) at first order in the derivatives at a point: the {NX} first derivatives of A (in the {NW}-dimensional "
      f"space of traceless tensors with the Riemann symmetries) and of the symmetric j_(mu nu) obey the {len(HROWS)} "
      f"equations (3.1) with (3.7) on a subspace of dimension {len(NS)} (rank {HRANK}); on it the cyclic sum "
      f"d_(tau B_(mu nu)) rho sigma of (3.10) is zero (residual {e(r315)}, coupling f = {fL}); without the terms "
      f"of (3.10) that contain j it is not ({f3(r315a)}), nor at a general point of the {NX}-dimensional space "
      f"({f3(r315g)})")

# ======================================================================================
# Section 5, special gauge: the frame connection of (4.19) with constant gamma matrices (5.2)
# ======================================================================================
gL = 0.83
a3c = [[[0.0] * 4 for _ in R4] for _ in R4]
for a in R4:
    for b in R4:
        for c in range(b + 1, 4):
            a3c[a][b][c] = RNG.uniform(-1, 1)
            a3c[a][c][b] = -a3c[a][b][c]


def spin_conn_num(a3x, k):
    """Gamma_a = k g a_abc gamma^bc (plain numbers)"""
    out = []
    for a in R4:
        M = [[0j] * 4 for _ in R4]
        for b in R4:
            for c in R4:
                if a3x[a][b][c]:
                    M = [[x + k * gL * a3x[a][b][c] * y for x, y in zip(rm, rg)] for rm, rg in zip(M, GUU[b][c])]
        out.append(M)
    return out


def frame_conn_special(Gsp):
    """(4.19) with d_a gamma_b = 0: C_ba^e = -(1/4) tr([Gamma_a, gamma_b] gamma^e) (plain numbers)"""
    return [[[-0.25 * ntr(nmul(nsub(nmul(Gsp[a], GD[b]), nmul(GD[b], Gsp[a])), GU[e_])) for e_ in R4] for a in R4]
            for b in R4]


Gsp_ = spin_conn_num(a3c, 0.5)
Cn = frame_conn_special(Gsp_)
r419 = 0.0                                        # residual of (4.19) itself
for a in R4:
    for b in R4:
        M = nsub(nmul(Gsp_[a], GD[b]), nmul(GD[b], Gsp_[a]))
        for e_ in R4:
            M = [[x + Cn[b][a][e_] * y for x, y in zip(rm, rg)] for rm, rg in zip(M, GD[e_])]
        r419 = max(r419, nnorm(M))
r502a = max(abs(Cn[b][a][e_] * ETA[e_] - 2 * gL * a3c[a][b][e_]) for a in R4 for b in R4 for e_ in R4)
r502p = max(abs(Cn[b][a][e_] * ETA[e_] - gL * a3c[a][b][e_]) for a in R4 for b in R4 for e_ in R4)
Cq = frame_conn_special(spin_conn_num(a3c, 0.25))
r502q = max(abs(Cq[b][a][e_] * ETA[e_] - gL * a3c[a][b][e_]) for a in R4 for b in R4 for e_ in R4)
check("LD5.02", r419 < TOL and r502a < TOL and r502p > BIG and r502q < TOL,
      f"special gauge (constant gamma^a): (4.19) is solved by C_ba^e = -(1/4) tr([Gamma_a, gamma_b] gamma^e) "
      f"({e(r419)}); with (4.15) as printed C_bae = 2 g a_abe ({e(r502a)}); the printed (5.2), C_bae = g a_abe, holds "
      f"for Gamma_a = (1/4) g a_abc gamma^bc ({e(r502q)}) but not with (4.15) as printed ({f3(r502p)})")

# ======================================================================================
# Section 5: the reference vectors h_a^rho = delta + c g a_a^rho, (5.3)-(5.6)
# ======================================================================================
a2 = [[rpoly(1.0, 0, DEG) for r in R4] for a in R4]          # a_a^rho (frame index a, coordinate index rho)


def frame_c(cc, gv_):
    return [[jadd(jc(1.0 if a == r else 0.0), jsc(a2[a][r], cc * gv_)) for r in R4] for a in R4]


def a2_low(m, n):        # a_(mu nu) = a_mu^sigma eta_(sigma nu) at g -> 0 (frame and coordinate indices agree)
    return jsc(a2[m][n], ETA[n])


res504 = {}
for cc in (1.0, 0.5):
    gv0 = 1j * EPS
    hi_, gup_, gdn_ = metric(frame_c(cc, gv0))
    Alim = [[jsc(jsub(gdn_[m][n], jc(eta_(m, n))), 1.0 / gv0) for n in R4] for m in R4]
    r_lim = max(jnorm(jadd(Alim[m][n], jsc(jadd(a2_low(m, n), a2_low(n, m)), 0.5))) for m in R4 for n in R4)
    # (5.5) at the finite coupling g0, with Lord's a_(rho sigma) = h_rho^a a_a^mu g_(mu sigma); g0 is small enough
    # that h stays far from singular for both values of c
    g0 = 0.3
    hiA, gupA, gdnA = metric(frame_c(cc, g0 + 1j * EPS))
    hiB, gupB, gdnB = metric(frame_c(cc, g0))
    r55 = 0.0
    for rr in R4:
        for ss in R4:
            dgrs = [x.imag / EPS + 0j for x in gdnA[rr][ss]]
            ars = jsum(jmul(jmul(hiB[rr][a], a2[a][mu]), gdnB[mu][ss]) for a in R4 for mu in R4)
            asr = jsum(jmul(jmul(hiB[ss][a], a2[a][mu]), gdnB[mu][rr]) for a in R4 for mu in R4)
            r55 = max(r55, jnorm(jadd(dgrs, jsc(jadd(ars, asr), 0.5))))
    res504[cc] = (r_lim, r55)
check("LD5.04", res504[0.5][0] < TOL and res504[0.5][1] < TOL and res504[1.0][0] > BIG and res504[1.0][1] > BIG,
      f"with h_a^rho = delta_a^rho + (1/2) g a_a^rho, the change dh = (1/2) dg a of (5.4) holds by construction, "
      f"(5.5) holds exactly at g = 0.3 ({e(res504[0.5][1])}) and A_(mu nu) of (5.6) tends to -(1/2)(a_(mu nu) + "
      f"a_(nu mu)) ({e(res504[0.5][0])}); with (5.3) as printed, h = delta + g a, keeping a fixed gives dh = dg a, "
      f"and (5.5) and the limit of A fail ({f3(res504[1.0][1])}, {f3(res504[1.0][0])}): (5.4)-(5.7) follow from "
      f"h = delta + (1/2) g a")

# ======================================================================================
# (5.7): the affine connection (4.37) in the special gauge, to first order in g (no torsion assumed)
# ======================================================================================
a3 = [[[jz() for _ in R4] for _ in R4] for _ in R4]           # a_abc(x), skew in (b c)
for a in R4:
    for b in R4:
        for c in range(b + 1, 4):
            a3[a][b][c] = rpoly(1.0, 0, DEG)
            a3[a][c][b] = jsc(a3[a][b][c], -1.0)
# coefficient tensor of the special-gauge frame connection: C_ba^e = g sum_cd a_acd KC[b][e][c][d], with
# KC = -(1/4) tr([(1/2) gamma^cd, gamma_b] gamma^e) from (4.19) and (4.15) as printed
KC = [[[[-0.25 * ntr(nmul(nsub(nmul(nsc(GUU[c][d], 0.5), GD[b]), nmul(GD[b], nsc(GUU[c][d], 0.5))), GU[e_]))
         for d in R4] for c in R4] for e_ in R4] for b in R4]


def affine_437(h, hi, C):
    """Lord's (4.37): Gamma_(mu nu)^rho = h_mu^b h_nu^a (C_ba^e h_e^rho - d_a h_b^rho), d_a = h_a^kappa d_kappa"""
    dh_ = [[[jd(h[b][r], k) for k in R4] for r in R4] for b in R4]        # dh_[b][r][k] = d_k h_b^r
    inner = {}
    for b, a, r in P3:
        v = jsum(jmul(C[b][a][e_], h[e_][r]) for e_ in R4)
        for k in R4:
            jmacc(v, h[a][k], dh_[b][r][k], -1.0)
        inner[(b, a, r)] = v
    gam = [[[None] * 4 for _ in R4] for _ in R4]
    for m, n, r in P3:
        v = jz()
        for b in R4:
            for a in R4:
                jmacc(v, jmul(hi[m][b], hi[n][a]), inner[(b, a, r)])
        gam[m][n][r] = v
    return gam


gv = 1j * EPS
h57 = frame_c(0.5, gv)
hi57 = minv(h57)
C57 = [[[jsc(jsum(jsc(a3[a][c][d], KC[b][e_][c][d]) for c in R4 for d in R4), gv) for e_ in R4] for a in R4]
       for b in R4]
gam57 = affine_437(h57, hi57, C57)
# the same with the spinor connection Gamma_a = (1/4) g a_abc gamma^bc, i.e. half the frame connection
C57h = [[[jsc(C57[b][a][e_], 0.5) for e_ in R4] for a in R4] for b in R4]
gam57h = affine_437(h57, hi57, C57h)
r57c = r57p = r57q = r57h = r57hp = 0.0
for b, m, r in P3:
    lim = jsc(gam57[b][m][r], 1.0 / gv)                     # Gamma_(b mu)^rho / g as g -> 0
    limh = jsc(gam57h[b][m][r], 1.0 / gv)
    der = jsc(jd(a2[b][r], m), 0.5)
    corr = jsub(jsc(a3[m][b][r], 2.0 * ETA[r]), der)          # 2 a_(mu b)^rho - (1/2) d_mu a_b^rho
    prin = jsub(jsc(a3[b][m][r], ETA[r]), der)                # printed: a_(b mu)^rho - (1/2) d_mu a_b^rho
    half = jsub(jsc(a3[m][b][r], ETA[r]), der)                # a_(mu b)^rho - (1/2) d_mu a_b^rho
    r57c = max(r57c, jnorm(jsub(lim, corr), 3))
    r57p = max(r57p, jnorm(jsub(lim, prin), 3))
    r57q = max(r57q, jnorm(jsub(lim, half), 3))
    r57h = max(r57h, jnorm(jsub(limh, half), 3))
    r57hp = max(r57hp, jnorm(jsub(limh, prin), 3))
check("LD5.07", r57c < TOL and r57p > BIG and r57q > BIG and r57h < TOL and r57hp > BIG,
      f"(4.37) in the special gauge with h = delta + (1/2) g a_a^rho gives, as g -> 0, Gamma_(b mu)^rho = g[2 "
      f"a_(mu b)^rho - (1/2) d_mu a_b^rho] with (4.15) as printed (residual {e(r57c)}; the factor 1 in place of 2 "
      f"leaves {f3(r57q)}); with Gamma_a = (1/4) g a_abc gamma^bc it is g[a_(mu b)^rho - (1/2) d_mu a_b^rho] "
      f"({e(r57h)}); the printed (5.7), g[a_(b mu)^rho - (1/2) d_mu a_b^rho], fails with either normalization "
      f"({f3(r57p)}, {f3(r57hp)}): the first index of a is the direction of the derivative")

# ======================================================================================
# Exact relations of Section 5 for a random metric: (5.12), (5.14), (5.22)-(5.29), sign dictionary
# ======================================================================================
hE = random_frame(0.18)
hiE, gupE, gdnE = metric(hE)
gamE = christoffel(gupE, gdnE)
RE, RlE, RicE, RsE = curvature(gamE, gdnE, gupE)
AE = [[jsc(jsub(gdnE[m][n], jc(eta_(m, n))), 1.0 / gL) for n in R4] for m in R4]          # (5.6)
r512 = 0.0
for m, n, r in P3:
    Gl = jsum(jmul(gamE[m][n][s], gdnE[s][r]) for s in R4)
    rhs = jsc(jsub(jadd(jd(AE[r][m], n), jd(AE[n][r], m)), jd(AE[m][n], r)), 0.5)
    r512 = max(r512, jnorm(jsub(jsc(Gl, 1.0 / gL), rhs), 3))
check("LD5.12", r512 < TOL,
      f"(5.11), (5.12): with zero torsion and g_(mu nu) = eta_(mu nu) + g A_(mu nu) (5.6), B_(mu nu rho) = "
      f"Gamma_(mu nu rho)/g = (1/2)(d_nu A_(rho mu) + d_mu A_(nu rho) - d_rho A_(mu nu)) exactly, at g = {gL}: "
      f"residual {e(r512)}")
Bup = {(m, n, s): jsc(gamE[m][n][s], 1.0 / gL) for m, n, s in P3}       # B_(mu nu)^sigma
r514c = r514p = 0.0
for m, n, r, s in P4:
    lhs = jsc(RE[(m, n, r, s)], 2.0 / gL)
    quad = jz()
    for l in R4:
        jmacc(quad, Bup[(r, m, l)], Bup[(l, n, s)], 2.0 * gL)
        jmacc(quad, Bup[(r, n, l)], Bup[(l, m, s)], -2.0 * gL)
    corr = jadd(jsc(jsub(jd(Bup[(r, m, s)], n), jd(Bup[(r, n, s)], m)), 2.0), quad)
    prin = jadd(jsc(jsub(jd(Bup[(r, m, s)], n), jd(Bup[(r, n, s)], n)), 2.0), quad)
    r514c = max(r514c, jnorm(jsub(lhs, corr), 2))
    r514p = max(r514p, jnorm(jsub(lhs, prin), 2))
check("LD5.14", r514c < TOL and r514p > BIG,
      f"(5.13), (5.14): (2/g) R_(mu nu rho)^sigma = 2(d_nu B_(rho mu)^sigma - d_mu B_(rho nu)^sigma) + 2g(B_(rho "
      f"mu)^lambda B_(lambda nu)^sigma - B_(rho nu)^lambda B_(lambda mu)^sigma) exactly (residual {e(r514c)}); with "
      f"the printed d_nu B_(rho nu)^sigma in the second term it fails ({f3(r514p)})")

# LD5.14L: the limit g -> 0 of (5.13) is the A_(mu nu rho sigma) of (2.26) built from the limit of A_(mu nu)
hL = frame_c(0.5, gv)
hiL, gupL, gdnL = metric(hL)
gamL = christoffel(gupL, gdnL)
RL, RlL, RicL, RsL = curvature(gamL, gdnL, gupL)
AL = [[jsc(jsub(gdnL[m][n], jc(eta_(m, n))), 1.0 / gv) for n in R4] for m in R4]
A3L = {(m, r, s): jsub(jd(AL[r][m], s), jd(AL[s][m], r)) for m, r, s in P3}                  # (5.15)
A4L = {(n, r, s, l): jsub(jd(A3L[(r, s, l)], n), jd(A3L[(n, s, l)], r)) for n, r, s, l in P4}  # (2.26)
BL = {(m, s, r): jsc(jsub(jadd(jd(AL[r][m], s), jd(AL[r][s], m)), jd(AL[m][s], r)), 0.5) for m, s, r in P3}  # (2.35)
r514L = r514Lc = r514Lp = 0.0
for m, n, r, s in P4:
    lim = jsc(RlL[(m, n, r, s)], 2.0 / gv)
    r514L = max(r514L, jnorm(jsub(lim, A4L[(m, n, r, s)]), 2))
    c236 = jsc(jsub(jd(BL[(n, s, r)], m), jd(BL[(m, s, r)], n)), 2.0)
    p236 = jsc(jsub(jd(BL[(m, s, r)], n), jd(BL[(n, s, r)], m)), 2.0)
    r514Lc = max(r514Lc, jnorm(jsub(lim, c236), 2))
    r514Lp = max(r514Lp, jnorm(jsub(lim, p236), 2))
check("LD5.14L", r514L < TOL and r514Lc < TOL and r514Lp > BIG,
      f"as g -> 0 (h = delta + (1/2) g a), (2/g) R_(mu nu rho sigma) tends to the tensor (2.26) built from the "
      f"potentials (5.15) of the limit of A_(mu nu) ({e(r514L)}) and equals 2(d_mu B_(nu sigma rho) - d_nu "
      f"B_(mu sigma rho)) ({e(r514Lc)}), not the printed (2.36) ({f3(r514Lp)})")

# LD5.16: the limit of the torsion-free spinor connection a_abc against the potentials A_(nu mu rho)
dhL = [[[jd(hL[b][r], k) for k in R4] for r in R4] for b in R4]
CL = [[[None] * 4 for _ in R4] for _ in R4]
for b, a in itertools.product(R4, R4):
    gba = []
    for r in R4:
        v = jz()                                     # Gamma_ba^rho = h_b^mu h_a^nu Gamma_(mu nu)^rho
        for m in R4:
            for n in R4:
                jmacc(v, jmul(hL[b][m], hL[a][n]), gamL[m][n][r])
        for k in R4:
            jmacc(v, hL[a][k], dhL[b][r][k])         # + d_a h_b^rho
        gba.append(v)
    for e_ in R4:
        CL[b][a][e_] = jsum(jmul(gba[r], hiL[r][e_]) for r in R4)    # C_ba^e = (...) h_rho^e, from (4.37)
r424 = max(jnorm(jadd(jsc(CL[b][a][e_], ETA[e_]), jsc(CL[e_][a][b], ETA[b]))) for b in R4 for a in R4
           for e_ in R4) / EPS                                # relative to g = i*EPS, since C is of order g
GspL = []
for a in R4:
    M = [[jz() for _ in R4] for _ in R4]
    for b in R4:
        for e_ in R4:
            cbae = jsc(CL[b][a][e_], 0.25 * ETA[e_])
            for i in R4:
                for j in R4:
                    if GUU[b][e_][i][j]:
                        M[i][j] = jadd(M[i][j], jsc(cbae, GUU[b][e_][i][j]))
    GspL.append(M)
r419L = 0.0
for a in R4:
    for b in R4:
        for i in R4:
            for k in R4:
                v = jz()
                for j in R4:
                    v = jadd(v, jsub(jsc(GspL[a][i][j], GD[b][j][k]), jsc(GspL[a][j][k], GD[b][i][j])))
                for e_ in R4:
                    v = jadd(v, jsc(CL[b][a][e_], GD[e_][i][k]))
                r419L = max(r419L, jnorm(v) / EPS)
# a_abc = -(1/(4g)) tr(gamma_bc Gamma_a)  (LD4.15), in the limit
a3L = [[[jsc(jsum(jsc(GspL[a][i][j], GDD[b][c][j][i]) for i in R4 for j in R4), -1.0 / (4.0 * gv)) for c in R4]
        for b in R4] for a in R4]
r516c = r516p = r516n = 0.0
for n, m, r in P3:
    lhs = A3L[(n, m, r)]                                             # A_(nu mu rho) of (5.15)
    dC = jd(jsc(jsub(a2_low(r, m), a2_low(m, r)), 0.5), n)           # d_nu C_(mu rho), C = (1/2)(a_(rho mu) - a_(mu rho))
    corr = jsub(jsc(a3L[n][m][r], -4.0), dC)                         # -4 a_(nu mu rho) - d_nu C_(mu rho)
    prin = jadd(jsc(a3L[n][m][r], 2.0), dC)                          # printed: 2 a_(nu mu rho) + d_nu C_(mu rho)
    prin_q = jadd(jsc(a3L[n][m][r], 4.0), dC)                       # printed with a' = 2a: 2a' + dC
    r516c = max(r516c, jnorm(jsub(lhs, corr), 3))
    r516p = max(r516p, jnorm(jsub(lhs, prin), 3))
    r516n = max(r516n, jnorm(jsub(lhs, prin_q), 3))
check("LD5.16", r424 < TOL and r419L < TOL and r516c < TOL and r516p > BIG and r516n > BIG,
      f"zero torsion, special gauge, h = delta + (1/2) g a_a^rho: C_bae from (4.37) is skew in (b e) ({e(r424)} "
      f"relative to g), "
      f"Gamma_a = (1/4) C_bae gamma^be solves (4.19) ({e(r419L)} relative to g), and as g -> 0 the potentials (5.15) "
      f"are A_(nu mu rho) = -4 a_(nu mu rho) - d_nu C_(mu rho), C_(mu rho) = (1/2)(a_(rho mu) - a_(mu rho)), with "
      f"(4.15) as printed (residual {e(r516c)}), i.e. -2a'_(nu mu rho) - d_nu C_(mu rho) with Lord's normalization "
      f"a' = 2a of (5.2); the printed (5.16), 2 a_(nu mu rho) + d_nu C_(mu rho), fails with a ({f3(r516p)}) and with "
      f"a' ({f3(r516n)}): its sign is opposite")

# (5.21)-(5.24): the trace of B = (2/g) R and Einstein's equations
jE = [[None] * 4 for _ in R4]
for m in R4:
    for n in range(m, 4):
        jE[m][n] = rpoly(0.7, 0, DEG)
        jE[n][m] = jE[m][n]
jEt = jsum(jmul(gupE[m][n], jE[m][n]) for m in R4 for n in R4)
CwE = weyl(RlE, RicE, RsE, gdnE)
AW = {k: jsc(v, 2.0 / gL) for k, v in CwE.items()}                                     # traceless (LD5.28)
r522 = 0.0
for m, n in itertools.product(R4, R4):
    Bmn = jz()
    for r in R4:
        for s in R4:
            v = list(AW[(r, m, n, s)])
            jmacc(v, gdnE[r][n], jE[m][s], gL)
            jmacc(v, gdnE[m][n], jE[r][s], -gL)
            jmacc(v, gdnE[m][s], jE[r][n], gL)
            jmacc(v, gdnE[r][s], jE[m][n], -gL)
            jmacc(Bmn, gupE[r][s], v)
    rhs = jsc(jadd(jsc(jE[m][n], 2.0), jmul(gdnE[m][n], jEt)), -gL)
    r522 = max(r522, jnorm(jsub(Bmn, rhs), 2))
jR = [[jsc(jsub(RicE[m][n], jsc(jmul(gdnE[m][n], RsE), 1.0 / 6.0)), -1.0 / gL ** 2) for n in R4] for m in R4]
jRt = jsum(jmul(gupE[m][n], jR[m][n]) for m in R4 for n in R4)
r523 = max(jnorm(jsub(RicE[m][n], jsc(jadd(jR[m][n], jsc(jmul(gdnE[m][n], jRt), 0.5)), -gL ** 2)), 2)
           for m in R4 for n in R4)
r524 = max(jnorm(jsub(jsub(RicE[m][n], jsc(jmul(gdnE[m][n], RsE), 0.5)),
                      jsc(jsub(jR[m][n], jmul(gdnE[m][n], jRt)), -gL ** 2)), 2) for m in R4 for n in R4)
r521 = 0.0
for m, n, r, s in P4:
    v = jsc(RlE[(m, n, r, s)], 2.0 / gL)
    w = list(AW[(m, n, r, s)])
    jmacc(w, gdnE[m][r], jR[n][s], gL)
    jmacc(w, gdnE[n][r], jR[m][s], -gL)
    jmacc(w, gdnE[n][s], jR[m][r], gL)
    jmacc(w, gdnE[m][s], jR[n][r], -gL)
    r521 = max(r521, jnorm(jsub(v, w), 2))
sizeRic = max(jnorm(RicE[m][n], 2) for m in R4 for n in R4)
check("LD5.24", r522 < TOL and r523 < TOL and r524 < TOL and r521 < TOL and sizeRic > BIG,
      f"(5.21) with a traceless A gives (5.22), g^(rho sigma) B_(rho mu nu sigma) = -g(2 j_(mu nu) + g_(mu nu) j) "
      f"({e(r522)}); for a random metric (Ricci tensor of size {f3(sizeRic)}) the tensor j_(mu nu) = -(R_(mu nu) - "
      f"g_(mu nu) R/6)/g^2 satisfies (5.23) ({e(r523)}) and (5.24), R_(mu nu) - (1/2) g_(mu nu) R = -g^2(j_(mu nu) "
      f"- g_(mu nu) j) ({e(r524)}), and (2/g) R_(mu nu rho sigma) splits as (5.21) with A = (2/g) times the bracket "
      f"of (5.28) ({e(r521)})")
# (5.21) as printed: its third and fourth terms, g_(nu sigma) j_(nu rho) - g_(nu sigma) j_(nu rho), cancel and leave
# g(g_(mu rho) j_(nu sigma) - g_(nu rho) j_(mu sigma)).  The corrected bracket is the curved form of (3.10),
# g(g_(mu rho) j_(nu sigma) - g_(nu rho) j_(mu sigma) + g_(nu sigma) j_(mu rho) - g_(mu sigma) j_(nu rho)).
# The check: the corrected bracket has the symmetries of the Riemann tensor and its trace is (5.22); the printed one
# is not skew in (rho sigma) and its trace is not (5.22) (the field A is traceless, so the trace of B is that of
# the bracket).
def br521(m, n, r, s, full):
    v = jz()
    jmacc(v, gdnE[m][r], jE[n][s], gL)
    jmacc(v, gdnE[n][r], jE[m][s], -gL)
    if full:
        jmacc(v, gdnE[n][s], jE[m][r], gL)
        jmacc(v, gdnE[m][s], jE[n][r], -gL)
    else:                                       # the printed third and fourth terms, taken literally
        jmacc(v, gdnE[n][s], jE[n][r], gL)
        jmacc(v, gdnE[n][s], jE[n][r], -gL)
    return v


QF = {k: br521(*k, True) for k in P4}
QP = {k: br521(*k, False) for k in P4}


def sym_res(Q):
    """Largest residual of the skew symmetries, the pair symmetry and the cyclic symmetry of Q_(mu nu rho sigma)."""
    return max(max(jnorm(jadd(Q[(m, n, r, s)], Q[(n, m, r, s)]), 2),
                   jnorm(jadd(Q[(m, n, r, s)], Q[(m, n, s, r)]), 2),
                   jnorm(jsub(Q[(m, n, r, s)], Q[(r, s, m, n)]), 2),
                   jnorm(jsum([Q[(m, n, r, s)], Q[(n, r, m, s)], Q[(r, m, n, s)]]), 2)) for m, n, r, s in P4)


def skew_rs(Q):
    """Largest residual of the skew symmetry in the last pair."""
    return max(jnorm(jadd(Q[(m, n, r, s)], Q[(m, n, s, r)]), 2) for m, n, r, s in P4)


def tr_522(Q):
    """Largest residual of (5.22) for the bracket Q: g^(rho sigma) Q_(rho mu nu sigma) + g(2 j_(mu nu) + g_(mu nu) j)."""
    out = 0.0
    for m, n in itertools.product(R4, R4):
        t = jsum(jmul(gupE[r][s], Q[(r, m, n, s)]) for r in R4 for s in R4)
        rhs = jsc(jadd(jsc(jE[m][n], 2.0), jmul(gdnE[m][n], jEt)), -gL)
        out = max(out, jnorm(jsub(t, rhs), 2))
    return out


rq_sym, rq_tr, rp_skew, rp_tr = sym_res(QF), tr_522(QF), skew_rs(QP), tr_522(QP)
check("LD5.21", rq_sym < TOL and rq_tr < TOL and rp_skew > BIG and rp_tr > BIG,
      f"(5.21): its printed third and fourth terms, g_(nu sigma) j_(nu rho) - g_(nu sigma) j_(nu rho), cancel, "
      f"leaving g(g_(mu rho) j_(nu sigma) - g_(nu rho) j_(mu sigma)), which for the random metric and a random "
      f"symmetric j_(mu nu) is not skew in (rho sigma) ({f3(rp_skew)}) and whose trace misses (5.22) ({f3(rp_tr)}); "
      f"the bracket g(g_(mu rho) j_(nu sigma) - g_(nu rho) j_(mu sigma) + g_(nu sigma) j_(mu rho) - g_(mu sigma) "
      f"j_(nu rho)), the curved form of (3.10), has the symmetries of the Riemann tensor ({e(rq_sym)}) and gives "
      f"(5.22) ({e(rq_tr)})")
w_tr1 = max(jnorm(jsum(jmul(gupE[m][s], CwE[(m, n, r, s)]) for m in R4 for s in R4), 2) for n in R4 for r in R4)
w_tr2 = max(jnorm(jsum(jmul(gupE[m][r], CwE[(m, n, r, s)]) for m in R4 for r in R4), 2) for n in R4 for s in R4)
w_sym = max(max(jnorm(jadd(CwE[(m, n, r, s)], CwE[(n, m, r, s)]), 2),
                jnorm(jadd(CwE[(m, n, r, s)], CwE[(m, n, s, r)]), 2),
                jnorm(jsub(CwE[(m, n, r, s)], CwE[(r, s, m, n)]), 2),
                jnorm(jsum([CwE[(m, n, r, s)], CwE[(n, r, m, s)], CwE[(r, m, n, s)]]), 2)) for m, n, r, s in P4)
sizeW = max(jnorm(CwE[k], 2) for k in P4)
r_tr = max(jnorm(jsum(jmul(gupE[m][s], RlE[(m, n, r, s)]) for m in R4 for s in R4), 2) for n in R4 for r in R4)
check("LD5.28", w_tr1 < TOL and w_tr2 < TOL and w_sym < TOL and sizeW > BIG and r_tr > BIG,
      f"(5.28): for a random metric the bracket R_(mu nu rho sigma) + (1/2)(g_(mu rho) R_(nu sigma) - ...) - (1/6) "
      f"R (g_(mu rho) g_(nu sigma) - g_(mu sigma) g_(nu rho)) (size {f3(sizeW)}) is traceless in (mu sigma) "
      f"({e(w_tr1)}) and in (mu rho) ({e(w_tr2)}) and has the symmetries of the Riemann tensor ({e(w_sym)}): it is "
      f"the Weyl tensor (the Riemann tensor itself has the trace {f3(r_tr)})")
# sign dictionary: Lord's Ricci tensor against R^rho_(sigma mu nu) = d_mu Gamma^rho_(nu sigma) - d_nu
# Gamma^rho_(mu sigma) + Gamma^rho_(mu lambda) Gamma^lambda_(nu sigma) - Gamma^rho_(nu lambda) Gamma^lambda_(mu sigma),
# R_(sigma nu) = R^rho_(sigma rho nu) (the convention of Landau and Lifshitz); Gamma^rho_(mu nu) = gam[mu][nu][rho]
rsg = rsgp = 0.0
for s, n in itertools.product(R4, R4):
    v = jz()
    for r in R4:
        v = jadd(v, jsub(jd(gamE[n][s][r], r), jd(gamE[r][s][r], n)))
        for l in R4:
            jmacc(v, gamE[r][l][r], gamE[n][s][l])
            jmacc(v, gamE[n][l][r], gamE[r][s][l], -1.0)
    rsg = max(rsg, jnorm(jadd(RicE[s][n], v), 2))
    rsgp = max(rsgp, jnorm(jsub(RicE[s][n], v), 2))
check("LD5.SG", rsg < TOL and rsgp > BIG,
      f"sign dictionary: Lord's Ricci tensor (4.46), (5.17) is minus the Ricci tensor of Landau and Lifshitz, "
      f"R_(sigma nu) = R^rho_(sigma rho nu) with R^rho_(sigma mu nu) = d_mu Gamma^rho_(nu sigma) - d_nu "
      f"Gamma^rho_(mu sigma) + ... (residual of the sum {e(rsg)}, of the difference {f3(rsgp)}); so (5.24) reads "
      f"G_(mu nu) = +g^2(j_(mu nu) - g_(mu nu) j) with that convention")

# Covariant derivatives at x = 0: (5.25), (5.26), (5.27), (5.29), (5.30)
DR = cov(RlE, 4, gamE)                         # D_lam R_(mu nu rho sigma): exact to degree 1
Ric_d = {(m, n): RicE[m][n] for m, n in itertools.product(R4, R4)}
DRic = cov(Ric_d, 2, gamE)                     # D_lam R_(mu nu)
r526 = r526b = 0.0
for n, r, s in P3:
    lhs = jsum(jmul(gupE[l][m], DR[(l, m, n, r, s)]) for l in R4 for m in R4)
    rhs = jsub(DRic[(s, r, n)], DRic[(r, s, n)])
    r526 = max(r526, jnorm(jsub(lhs, rhs), 1))
    r526b = max(r526b, jnorm(jadd(lhs, rhs), 1))
r525 = 0.0
for n in R4:
    v = jsum(jmul(gupE[l][m], DRic[(l, m, n)]) for l in R4 for m in R4)
    v = jsub(v, jsc(jd(RsE, n), 0.5))
    r525 = max(r525, jnorm(v, 1))
check("LD5.26", r526 < TOL and r526b > BIG and r525 < TOL,
      f"(5.26) read as D^mu R_(mu nu rho sigma) = D_sigma R_(rho nu) - D_rho R_(sigma nu) (the printed R_(mu sigma) "
      f"carries the summed index mu): residual {e(r526)} (opposite sign {f3(r526b)}); the twice-contracted identity "
      f"D^mu(R_(mu nu) - (1/2) g_(mu nu) R) = 0 behind (5.25): residual {e(r525)}")
DA = cov(AW, 4, gamE)
jR_d = {(m, n): jR[m][n] for m, n in itertools.product(R4, R4)}
Dj = cov(jR_d, 2, gamE)
r527 = 0.0
j3 = {}
for n, r, s in P3:
    lhs = jsc(jsum(jmul(gupE[l][m], DA[(l, m, n, r, s)]) for l in R4 for m in R4), 1.0 / gL)
    j3[(n, r, s)] = lhs
    rhs = jsub(Dj[(r, s, n)], Dj[(s, r, n)])
    r527 = max(r527, jnorm(jsub(lhs, rhs), 1))
r525b = 0.0
for n in R4:
    v = jsum(jmul(gupE[l][m], Dj[(l, m, n)]) for l in R4 for m in R4)
    v = jsub(v, jd(jRt, n))
    r525b = max(r525b, jnorm(v, 1))
check("LD5.27", r527 < TOL and r525b < TOL,
      f"(5.19), (5.27): with A = (2/g) C and j_(mu nu) of (5.23), (1/g) D^mu A_(mu nu rho sigma) = D_rho j_(sigma nu) "
      f"- D_sigma j_(rho nu) (residual {e(r527)}); (5.25), D^mu(j_(mu nu) - g_(mu nu) j) = 0 ({e(r525b)})")
DC = cov(CwE, 4, gamE)
V3 = {(n, r, s): jsum(jmul(gupE[l][m], DC[(l, m, n, r, s)]) for l in R4 for m in R4) for n, r, s in P3}
DV = cov(V3, 3, gamE)
r529 = max(abs(jsum(jmul(gupE[k][n], DV[(k, n, r, s)]) for k in R4 for n in R4)[0]) for r in R4 for s in R4)
sizeDV = max(abs(DV[k][0]) for k in DV)
Dj3 = cov(j3, 3, gamE)
r530 = max(abs(jsum(jmul(gupE[k][n], Dj3[(k, n, r, s)]) for k in R4 for n in R4)[0]) for r in R4 for s in R4)
check("LD5.29", r529 < TOL and r530 < TOL and sizeDV > BIG,
      f"(5.29), (5.30) at x = 0: D^nu D^mu C_(mu nu rho sigma) = 0 (residual {e(r529)}; the single terms D_kappa "
      f"D^mu C_(mu nu rho sigma) reach {f3(sizeDV)}) and D^nu j_(nu rho sigma) = 0 ({e(r530)})")

# (5.9), (5.10): the cyclic covariant derivative of a skew tensor and the curl of a covector.  With
# D_mu f_(rho sigma) = d_mu f_(rho sigma) - G^t_(rho mu) f_(t sigma) - G^t_(sigma mu) f_(rho t) for an arbitrary
# connection G^t_(rho mu) (its last index is the direction of the derivative), the six connection terms of the cyclic
# sum pair into the torsion T_(mu nu)^rho = G^rho_(mu nu) - G^rho_(nu mu).  This is algebra at one point, in the values
# of G, f, A and of the first derivatives of f and A there; the numbers come from a separate generator.
RNG509 = random.Random(509)


def u509():
    return RNG509.uniform(-1.0, 1.0)


G509 = [[[u509() for _ in R4] for _ in R4] for _ in R4]                       # G509[t][r][m] = G^t_(r m)
G509s = [[[0.5 * (G509[t][r][m] + G509[t][m][r]) for m in R4] for r in R4] for t in R4]   # zero torsion
f509 = [[0.0] * 4 for _ in R4]
df509 = [[[0.0] * 4 for _ in R4] for _ in R4]                                 # df509[m][r][s] = d_m f_(r s)
for r in R4:
    for s in range(r + 1, 4):
        f509[r][s] = u509()
        f509[s][r] = -f509[r][s]
        for m in R4:
            df509[m][r][s] = u509()
            df509[m][s][r] = -df509[m][r][s]
A509 = [u509() for _ in R4]
dA509 = [[u509() for _ in R4] for _ in R4]                                    # dA509[m][n] = d_m A_n


def tor509(G):    # T_(m n)^r = G^r_(m n) - G^r_(n m), stored [m][n][r]
    return [[[G[r][m][n] - G[r][n][m] for r in R4] for n in R4] for m in R4]


def dskew509(G, m, r, s):
    return df509[m][r][s] - sum(G[t][r][m] * f509[t][s] + G[t][s][m] * f509[r][t] for t in R4)


r509g = r509z = size509 = r510 = 0.0
for m, r, s in P3:
    flat = df509[m][r][s] + df509[r][s][m] + df509[s][m][r]
    cyc_g = dskew509(G509, m, r, s) + dskew509(G509, r, s, m) + dskew509(G509, s, m, r)
    T = tor509(G509)
    rhs = flat - sum(T[r][m][t] * f509[t][s] + T[s][r][t] * f509[t][m] + T[m][s][t] * f509[t][r] for t in R4)
    r509g = max(r509g, abs(cyc_g - rhs))
    size509 = max(size509, abs(cyc_g - flat))
    cyc_z = dskew509(G509s, m, r, s) + dskew509(G509s, r, s, m) + dskew509(G509s, s, m, r)
    r509z = max(r509z, abs(cyc_z - flat))
T = tor509(G509)
for m in R4:
    for n in R4:
        curl = (dA509[m][n] - sum(G509[t][n][m] * A509[t] for t in R4)) - (dA509[n][m] - sum(G509[t][m][n] * A509[t] for t in R4))
        r510 = max(r510, abs(curl - (dA509[m][n] - dA509[n][m] - sum(T[n][m][t] * A509[t] for t in R4))))
check("LD5.09", r509g < TOL and r509z < TOL and r510 < TOL and size509 > BIG,
      f"(5.9), (5.10): for an arbitrary connection, D_(mu f_(rho sigma)) = d_(mu f_(rho sigma)) - T_(rho mu)^t f_(t sigma) "
      f"- T_(sigma rho)^t f_(t mu) - T_(mu sigma)^t f_(t rho) with T_(mu nu)^rho = G^rho_(mu nu) - G^rho_(nu mu) "
      f"(residual {e(r509g)}); with zero torsion D_(mu f_(rho sigma)) = d_(mu f_(rho sigma)) ({e(r509z)}), while the "
      f"torsion here changes it by up to {f3(size509)}; the curl D_mu A_nu - D_nu A_mu = d_mu A_nu - d_nu A_mu "
      f"- T_(nu mu)^t A_t ({e(r510)})")

LINES.append(f"# SUMMARY {NPASS[0]} PASS, {NPASS[1]} FAIL; run time {time.time() - T0:.1f} s")
print(LINES[-1])
with open(os.path.join(ROOT, "reports", "lord_s5_python.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(LINES) + "\n")
