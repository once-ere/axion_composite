#!/usr/bin/env python3
"""lord_check.py -- PROJECT axion_composite, Stage 5: an independent check, in Python (standard library
only), of the equations of Sections 1, 2 and 4 of E. A. Lord, "General relativity from gauge invariance",
Proc. Camb. Phil. Soc. 69 (1971) 423, against Lord's own definitions, and of the association of Lord's
group SL(2,C) with the unit bi-quaternions of the project.  It shares no code with the Rust program
(code/rust/lord) and makes different numerical choices:
    * truncated Taylor series ("jets") of total degree 3 at x = 0 (the Rust program uses degree 4);
    * another random-number generator and seed, other amplitudes, and the coupling g = 0.9 (Rust: 0.7);
    * the unimodular field S(x) is built as [[a, b], [c, (1 + b c)/a]] (Rust: a product of three
      unipotent factors); matrix inverses of jets by Newton iteration and, for unimodular 2 x 2
      matrices, by the adjugate (Rust: geometric series);
    * the frame connection C_ba^e is read off the upper-right 2 x 2 block of d_a gamma_b - [Gamma_a,
      gamma_b] (Rust: the 4 x 4 trace formula), and the lower-left block is then checked;
    * Lord's Lorentz matrix is computed from Lambda^a_b = (1/2) eta_bb tr(sigmabar^a L sigma^b L^dag)
      and its inverse from the Lorentz property (Rust: two matrix inversions).

METHOD.  A field is stored by its Taylor coefficients at x = 0 up to total degree 3.  Products, inverses
and derivatives of such jets are exact up to rounding, except that each derivative makes the
coefficients of the highest remaining degree unreliable; so relations with derivatives are compared on
the coefficients that are still exact (at x = 0 at least).  A relation that holds is printed PASS with
its largest residual (rounding level, below 1e-9).  For an equation that, as printed, does not follow
from Lord's definitions, the check asserts BOTH the zero residual of the corrected form AND the non-zero
residual (above 1e-3) of the printed form; PASS then means "the finding is confirmed".  The checks of
Section 2 are pointwise linear algebra: two systems of linear equations have the same solutions exactly
when their ranks agree with the rank of the two stacked together (ranks by Gaussian elimination).

Checks (one line each: CHECK <id>-py PASS|FAIL <text>):
    LD1.02 ... LD1.23   the Section 1 relations used by the Stage 5 document
    LD2.01, LD2.02      spin 1: the map (2.1) and the equivalence of the BW equation with (2.2)
    LD2.04              (2.2) is equivalent to (2.3) and (2.4) together
    LD2.07              spin 2: the maps (2.7) and the symmetries (2.8), (2.9), (2.13), (2.14); 5 components
    LD2.17              the BW equation (2.16) is equivalent to (2.17)
    LD2.22              (2.22), (2.23) for the real tensor A; (2.24), (2.25) and the cyclic form are equivalent
    LD4.01 ... LD4.51   every equation of Section 4 (the same identifiers as the Rust program)
    LA01 ... LA07       the association with the unit bi-quaternions of the project
    LA08                Lord's spinor connection as a field of pure bi-quaternions, and its gauge law
    LA09                the identification of each tangent space with M31 by the reference vectors

Run:    python3 code/python/lord_check.py
Report: reports/lord_python.txt
"""
import os
import random
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DEG = 3                         # truncation degree of the jets
ETA = (1.0, -1.0, -1.0, -1.0)   # eta = diag(1, -1, -1, -1)
TOL = 1e-9                      # a relation holds when its residual is below TOL
BIG = 1e-3                      # a printed form fails when its residual is above BIG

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
MBI = []   # MBI[i] = list of (j, k): monomial i times monomial j is monomial k
for _a in MONS:
    _lst = []
    for _j, _b in enumerate(MONS):
        _s = (_a[0] + _b[0], _a[1] + _b[1], _a[2] + _b[2], _a[3] + _b[3])
        if sum(_s) <= DEG:
            _lst.append((_j, INDEX[_s]))
    MBI.append(_lst)
DER = []   # DER[mu] = list of (i, k, f): d/dx^mu of monomial i is f times monomial k
for _mu in range(4):
    _lst = []
    for _i, _a in enumerate(MONS):
        if _a[_mu]:
            _b = list(_a)
            _b[_mu] -= 1
            _lst.append((_i, INDEX[tuple(_b)], float(_a[_mu])))
    DER.append(_lst)


# ---------------- jets (lists of NM complex numbers) ----------------
def jz():
    return [0j] * NM


def jc(z):
    r = [0j] * NM
    r[0] = complex(z)
    return r


def jvar(mu):
    r = [0j] * NM
    e = [0, 0, 0, 0]
    e[mu] = 1
    r[INDEX[tuple(e)]] = 1 + 0j
    return r


def jadd(a, b):
    return [x + y for x, y in zip(a, b)]


def jsub(a, b):
    return [x - y for x, y in zip(a, b)]


def jsc(a, z):
    return [x * z for x in a]


def jconj(a):
    return [x.conjugate() for x in a]


def jmacc(r, a, b):
    """r += a * b (truncated product)"""
    for i, ai in enumerate(a):
        if ai:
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


def jinv(a):
    """1/a by Newton iteration x -> x (2 - a x), exact for jets after 3 steps (degree <= 3)"""
    x = jc(1.0 / a[0])
    for _ in range(3):
        x = jmul(x, jsub(jc(2.0), jmul(a, x)))
    return x


# ---------------- matrices of jets (lists of rows) ----------------
def mz(n, m):
    return [[jz() for _ in range(m)] for _ in range(n)]


def mc(rows):
    return [[jc(z) for z in row] for row in rows]


def meye(n):
    return mc([[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)])


def mmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    R = []
    for i in range(n):
        row = []
        for j in range(p):
            s = [0j] * NM
            for k in range(m):
                jmacc(s, A[i][k], B[k][j])
            row.append(s)
        R.append(row)
    return R


def madd(A, B):
    return [[jadd(x, y) for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def msub(A, B):
    return [[jsub(x, y) for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def msc(A, z):
    return [[jsc(x, z) for x in r] for r in A]


def msj(A, f):
    return [[jmul(x, f) for x in r] for r in A]


def mT(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def mdag(A):
    return [[jconj(x) for x in r] for r in mT(A)]


def mtr(A):
    s = jz()
    for i in range(len(A)):
        s = jadd(s, A[i][i])
    return s


def md(A, mu):
    return [[jd(x, mu) for x in r] for r in A]


def mcomm(A, B):
    return msub(mmul(A, B), mmul(B, A))


def mnorm(A, k=DEG):
    return max(jnorm(x, k) for r in A for x in r)


def mval(A):
    return [[x[0] for x in r] for r in A]


def minv(A):
    """inverse by Newton iteration X -> X (2 - A X) from the numeric inverse of the value at x = 0"""
    X = mc(ninv(mval(A)))
    two = msc(meye(len(A)), 2.0)
    for _ in range(3):
        X = mmul(X, msub(two, mmul(A, X)))
    return X


def adj2(A):
    """adjugate of a 2 x 2 matrix: the inverse when det A = 1"""
    return [[A[1][1], jsc(A[0][1], -1)], [jsc(A[1][0], -1), A[0][0]]]


def det2(A):
    return jsub(jmul(A[0][0], A[1][1]), jmul(A[0][1], A[1][0]))


def mblk(a, b, c, d):
    """4 x 4 from 2 x 2 blocks [[a, b], [c, d]]"""
    return [a[0] + b[0], a[1] + b[1], c[0] + d[0], c[1] + d[1]]


# ---------------- numbers: plain complex matrices ----------------
def nmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def nadd(A, B):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def nsub(A, B):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def nsc(A, z):
    return [[x * z for x in r] for r in A]


def nT(A):
    return [list(r) for r in zip(*A)]


def ndag(A):
    return [[x.conjugate() for x in r] for r in nT(A)]


def ntr(A):
    return sum(A[i][i] for i in range(len(A)))


def nnorm(A):
    return max(abs(x) for r in A for x in r)


def neye(n):
    return [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]


def nzero(n, m):
    return [[0j] * m for _ in range(n)]


def nblk(a, b, c, d):
    return [a[0] + b[0], a[1] + b[1], c[0] + d[0], c[1] + d[1]]


def ninv(A):
    """Gauss-Jordan elimination with partial pivoting"""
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


def ndet(A):
    n = len(A)
    M = [list(map(complex, r)) for r in A]
    det = 1.0 + 0j
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return det


def nrank(rows, rel=1e-9):
    """rank of a complex matrix given as a list of rows (Gaussian elimination, relative tolerance)"""
    M = [list(r) for r in rows if any(abs(x) > 0 for x in r)]
    if not M:
        return 0
    scale = max(abs(x) for r in M for x in r)
    ncol = len(M[0])
    rank = 0
    for c in range(ncol):
        if rank == len(M):
            break
        p = max(range(rank, len(M)), key=lambda r: abs(M[r][c]))
        if abs(M[p][c]) <= rel * scale:
            continue
        M[rank], M[p] = M[p], M[rank]
        pv = M[rank][c]
        for r in range(rank + 1, len(M)):
            f = M[r][c] / pv
            if f != 0:
                M[r] = [x - f * y for x, y in zip(M[r], M[rank])]
        rank += 1
    return rank


def levi(*idx):
    """Levi-Civita symbol with eps_0123 = +1 (lower indices)"""
    if len(set(idx)) < 4:
        return 0.0
    s, p = 1.0, list(idx)
    for i in range(4):
        for j in range(3 - i):
            if p[j] > p[j + 1]:
                p[j], p[j + 1] = p[j + 1], p[j]
                s = -s
    return s


# ======================================================================================
# Random fields
# ======================================================================================
RNG = random.Random(19710101)


def ru():
    return RNG.uniform(-1.0, 1.0)


def rc():
    return complex(ru(), ru())


def rpoly(amp, dmax, cplx=True):
    r = jz()
    for i, d in enumerate(DEGS):
        if d <= dmax:
            r[i] = (rc() if cplx else complex(ru())) * amp / (1.0 + d)
    return r


# ======================================================================================
# Section 1 objects (numeric)
# ======================================================================================
PAULI = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]
PAULI = [[[complex(x) for x in r] for r in P] for P in PAULI]
EPS = [[0j, 1 + 0j], [-1 + 0j, 0j]]


def nbar(s):
    """sigmabar = -eps sigma^T eps (Lord's (1.2), (4.3))"""
    return nsc(nmul(nmul(EPS, nT(s)), EPS), -1)


def ngam(s):
    return nblk(nzero(2, 2), s, nbar(s), nzero(2, 2))


REPORT = []
NPASS = [0, 0]


def check(cid, ok, text):
    line = "CHECK %s-py %s %s" % (cid, "PASS" if ok else "FAIL", text)
    print(line)
    REPORT.append(line)
    NPASS[0 if ok else 1] += 1


def main():
    t0 = time.time()
    REPORT.append("# lord_check.py (Python): Sections 1, 2 and 4 of E. A. Lord (1971) and the association of Lord's SL(2,C)")
    REPORT.append("# with the unit bi-quaternions of the project.  Jets of total degree 3 at x = 0; independent of the Rust program.")
    SB = [nbar(P) for P in PAULI]
    one2, one4 = neye(2), neye(4)
    # ---------------- Section 1 ----------------
    e = max(nnorm(nsub(SB[m], PAULI[0] if m == 0 else nsc(PAULI[m], -1))) for m in range(4))
    check("LD1.02", e < TOL, "sigmabar^mu = -eps sigma^(mu T) eps = (1, -sigma): residual %.1e" % e)
    e = max(nnorm(nsub(nsc(nadd(nmul(PAULI[m], SB[n]), nmul(PAULI[n], SB[m])), 0.5),
                       nsc(one2, ETA[m] if m == n else 0))) for m in range(4) for n in range(4))
    check("LD1.03", e < TOL, "(1/2)(sigma^mu sigmabar^nu + sigma^nu sigmabar^mu) = eta^(mu nu): residual %.1e" % e)
    smn = [[nsc(nsub(nmul(PAULI[m], SB[n]), nmul(PAULI[n], SB[m])), 0.5) for n in range(4)] for m in range(4)]

    def et(a, b):
        return ETA[a] if a == b else 0.0
    e = 0.0
    for m in range(4):
        for n in range(4):
            for r in range(4):
                for s in range(4):
                    lhs = nsub(nmul(smn[m][n], smn[r][s]), nmul(smn[r][s], smn[m][n]))
                    rhs = nsc(nadd(nsub(nsc(smn[r][m], et(n, s)), nsc(smn[r][n], et(m, s))),
                                   nsub(nsc(smn[s][n], et(m, r)), nsc(smn[s][m], et(n, r)))), 2)
                    e = max(e, nnorm(nsub(lhs, rhs)))
    check("LD1.05", e < TOL, "commutator (1.5) of the sigma^(mu nu): residual %.1e" % e)
    e = em = 0.0
    for m in range(4):
        for n in range(4):
            low = nsc(smn[m][n], ETA[m] * ETA[n])
            dual = nzero(2, 2)
            for r in range(4):
                for s in range(4):
                    dual = nadd(dual, nsc(smn[r][s], 0.5j * levi(m, n, r, s)))
            e, em = max(e, nnorm(nsub(low, dual))), max(em, nnorm(nadd(low, dual)))
    check("LD1.07", e < TOL and em > BIG, "sigma_(mu nu) = (1/2) i eps_(mu nu rho sigma) sigma^(rho sigma) (self-dual, (1.6)-(1.7)): residual %.1e (anti-self-dual residual %.2f)" % (e, em))
    gL = [ngam(P) for P in PAULI]
    e = max(nnorm(nsub(nsc(nadd(nmul(gL[m], gL[n]), nmul(gL[n], gL[m])), 0.5), nsc(one4, et(m, n))))
            for m in range(4) for n in range(4))
    check("LD1.10", e < TOL, "(1/2){gamma^mu, gamma^nu} = eta^(mu nu): residual %.1e" % e)
    g5 = nsc(nmul(nmul(gL[0], gL[1]), nmul(gL[2], gL[3])), -1j)
    e1 = max(nnorm(nadd(nmul(gL[m], g5), nmul(g5, gL[m]))) for m in range(4))
    e2 = nnorm(nsub(nmul(g5, g5), one4))
    check("LD1.11", e1 < TOL and e2 < TOL, "gamma^mu gamma^5 + gamma^5 gamma^mu = 0, (gamma^5)^2 = 1: residuals %.1e, %.1e" % (e1, e2))
    g5b = nzero(4, 4)
    for m in range(4):
        for n in range(4):
            for r in range(4):
                for s in range(4):
                    lv = levi(m, n, r, s)
                    if lv:
                        g5b = nadd(g5b, nsc(nmul(nmul(gL[m], gL[n]), nmul(gL[r], gL[s])), lv))
    g5b = nsc(g5b, -1j / 24)
    G5X = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]
    e = max(nnorm(nsub(g5, g5b)), nnorm(nsub(g5, G5X)))
    check("LD1.13", e < TOL, "gamma^5 = -i gamma^0 gamma^1 gamma^2 gamma^3 = -(1/24) i eps gamma gamma gamma gamma = diag(1,1,-1,-1): residual %.1e" % e)
    CC = nblk(EPS, nzero(2, 2), nzero(2, 2), nsc(EPS, -1))
    CI = ninv(CC)
    e = max(nnorm(nadd(nmul(nmul(CC, gL[m]), CI), nT(gL[m]))) for m in range(4))
    check("LD1.14", e < TOL, "C gamma^mu C^-1 = -gamma^(mu T), C = diag(eps, -eps): residual %.1e" % e)
    gmn = [[nsc(nsub(nmul(gL[m], gL[n]), nmul(gL[n], gL[m])), 0.5) for n in range(4)] for m in range(4)]
    e = max(nnorm(nsub(gmn[m][n], nblk(smn[m][n], nzero(2, 2), nzero(2, 2), nsc(ndag(smn[m][n]), -1))))
            for m in range(4) for n in range(4))
    check("LD1.15", e < TOL, "gamma^(mu nu) = diag(sigma^(mu nu), -sigma^(mu nu dag)): residual %.1e" % e)
    e = 0.0
    for m in range(4):
        for n in range(4):
            low = nsc(gmn[m][n], ETA[m] * ETA[n])
            dual = nzero(4, 4)
            for r in range(4):
                for s in range(4):
                    dual = nadd(dual, nsc(gmn[r][s], 0.5j * levi(m, n, r, s)))
            e = max(e, nnorm(nsub(nmul(g5, low), dual)), nnorm(nsub(nmul(g5, low), nmul(low, g5))))
    check("LD1.17", e < TOL, "gamma_5 gamma_(mu nu) = gamma_(mu nu) gamma_5 = dual of gamma_(mu nu) (1.17): residual %.1e" % e)
    a0, b0, c0 = rc(), rc(), rc()
    Sc = [[a0, b0], [c0, (1 + b0 * c0) / a0]]
    e = nnorm(nsub(nmul(EPS, Sc), nmul(ninv(nT(Sc)), EPS)))
    check("LD1.23", e < TOL, "eps S = (S^T)^-1 eps for a unimodular S: residual %.1e" % e)
    lam = [[0.0] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(a + 1, 4):
            lam[a][b] = ru()
            lam[b][a] = -lam[a][b]

    def first_order(sig, sigb, coef):
        """residual of G sigma^a + sigma^a G^dag + eta^aa lambda_ab sigma^b, G = coef lambda_cd sigma^cd (jets)"""
        G = mz(2, 2)
        for c in range(4):
            for d in range(4):
                if lam[c][d]:
                    scd = msc(msub(mmul(sig[c], sigb[d]), mmul(sig[d], sigb[c])), 0.5)
                    G = madd(G, msc(scd, coef * lam[c][d]))
        err = 0.0
        for a in range(4):
            r = madd(mmul(G, sig[a]), mmul(sig[a], mdag(G)))
            for b in range(4):
                r = madd(r, msc(sig[b], ETA[a] * lam[a][b]))
            err = max(err, mnorm(r))
        return err
    pj = [mc(P) for P in PAULI]
    sbj = [mc(S) for S in SB]
    e, ew = first_order(pj, sbj, 0.25), first_order(pj, sbj, -0.25)
    check("LD1.08", e < TOL and ew > BIG, "L = 1 + (1/4) lambda_(mu nu) sigma^(mu nu) solves (1.8) to first order: residual %.1e (with -1/4: %.2f)" % (e, ew))

    # ---------------- Section 2 (pointwise linear algebra) ----------------
    gmn_low = [[nsc(gmn[m][n], ETA[m] * ETA[n]) for n in range(4)] for m in range(4)]
    CG = [[nmul(CC, gmn_low[m][n]) for n in range(4)] for m in range(4)]       # (C gamma_mu nu)^AB
    GC = [[nmul(gmn[m][n], CI) for n in range(4)] for m in range(4)]           # (gamma^mu nu C^-1)_AB

    def dual_first(t, rank4=False):
        """Lord's dual (1.6) on the first index pair: (1/2) i eps_(mu nu)^(rho sigma) t_(rho sigma ...)"""
        if not rank4:
            return [[sum(0.5j * levi(m, n, r, s) * ETA[r] * ETA[s] * t[r][s] for r in range(4) for s in range(4))
                     for n in range(4)] for m in range(4)]
        return [[[[sum(0.5j * levi(m, n, r, s) * ETA[r] * ETA[s] * t[r][s][p][q] for r in range(4) for s in range(4))
                   for q in range(4)] for p in range(4)] for n in range(4)] for m in range(4)]

    def dual_second(t):
        return [[[[sum(0.5j * levi(p, q, r, s) * ETA[r] * ETA[s] * t[m][n][r][s] for r in range(4) for s in range(4))
                   for q in range(4)] for p in range(4)] for n in range(4)] for m in range(4)]

    def unit2(a, b):
        t = [[0j] * 4 for _ in range(4)]
        t[a][b], t[b][a] = 1.0, -1.0
        return t
    # spin 1: self-dual basis
    sd = []
    for (a, b) in [(0, 1), (0, 2), (0, 3)]:
        u = unit2(a, b)
        du = dual_first(u)
        sd.append([[0.5 * (u[m][n] + du[m][n]) for n in range(4)] for m in range(4)])

    def psi_AB(t):   # (2.1): psi_AB = (1/2) psi_(mu nu) (gamma^(mu nu) C^-1)_AB
        r = nzero(4, 4)
        for m in range(4):
            for n in range(4):
                if t[m][n] != 0:
                    r = nadd(r, nsc(GC[m][n], 0.5 * t[m][n]))
        return r

    def psi_mn(P):   # (2.1): psi_(mu nu) = -(1/4) (C gamma_(mu nu))^AB psi_AB
        return [[-0.25 * sum(CG[m][n][A][B] * P[A][B] for A in range(4) for B in range(4)) for n in range(4)] for m in range(4)]
    e_sym = e_ch = e_rt = 0.0
    for t in sd:
        P = psi_AB(t)
        e_sym = max(e_sym, nnorm(nsub(P, nT(P))))
        e_ch = max(e_ch, nnorm(nsub(nmul(g5, P), P)))
        back = psi_mn(P)
        e_rt = max(e_rt, max(abs(back[m][n] - t[m][n]) for m in range(4) for n in range(4)))
    rk = nrank([[psi_AB(t)[A][B] for t in sd] for A in range(4) for B in range(4)])
    check("LD2.01", max(e_sym, e_ch, e_rt) < TOL and rk == 3,
          "(2.1): for self-dual psi_(mu nu), psi_AB = (1/2) psi^(mu nu)(gamma_(mu nu) C^-1)_AB is symmetric (%.1e) with gamma_5 psi = psi (%.1e), psi_(mu nu) = -(1/4)(C gamma_(mu nu))^AB psi_AB recovers it (%.1e), and the image has dimension %d (3)" % (e_sym, e_ch, e_rt, rk))
    # (2.2): gamma^(mu E)_A d_mu psi_EB = 0  <=>  d^mu psi_(mu nu) = 0, pointwise in the derivatives X[lam] = d_lam psi
    cols_s, cols_t = [], []
    for lam_ in range(4):
        for t in sd:
            P = psi_AB(t)
            out = nmul(gL[lam_], P)                     # gamma^lam psi (the A index of gamma contracted with E)
            cols_s.append([out[A][B] for A in range(4) for B in range(4)])
            cols_t.append([ETA[lam_] * t[lam_][n] for n in range(4)])   # eta^(lam lam) X[lam]_(lam nu)
    Ms, Mt = nT(cols_s), nT(cols_t)
    rs, rt, rb = nrank(Ms), nrank(Mt), nrank(Ms + Mt)
    check("LD2.02", rs == rt == rb == 4, "spin 1: the BW equation gamma^(mu E)_A d_mu psi_EB = 0 and (2.2) d^mu psi_(mu nu) = 0 have the same solutions: ranks %d, %d, stacked %d (4 equations)" % (rs, rt, rb))
    # (2.2) <=> (2.3) and (2.4): psi = f + fbar, f real
    cols_a, cols_b = [], []
    for lam_ in range(4):
        for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
            f = unit2(a, b)
            psi = [[f[m][n] + dual_first(f)[m][n] for n in range(4)] for m in range(4)]
            div = [ETA[lam_] * psi[lam_][n] for n in range(4)]
            cols_a.append([z.real for z in div] + [z.imag for z in div])
            divf = [ETA[lam_] * f[lam_][n] for n in range(4)]
            # cyclic d_(mu f_(rho sigma)) with X[lam] = d_lam f: lam = mu, rho or sigma
            cyc = []
            for (m, r, s) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
                v = 0.0
                v += f[r][s] if lam_ == m else 0.0
                v += f[s][m] if lam_ == r else 0.0
                v += f[m][r] if lam_ == s else 0.0
                cyc.append(v)
            cols_b.append([complex(z).real for z in divf] + [complex(z).real for z in cyc])
    Ma, Mb = nT(cols_a), nT(cols_b)
    ra_, rb_, rab = nrank(Ma), nrank(Mb), nrank(Ma + Mb)
    check("LD2.04", ra_ == rb_ == rab == 8, "spin 1: (2.2) for psi = f + fbar with f real is equivalent to (2.3) and (2.4) together: ranks %d, %d, stacked %d (8 real equations)" % (ra_, rb_, rab))
    # spin 2: totally symmetric spinors with gamma_5 = +1 (indices in {0, 1}), the tensors of (2.7)
    sp2 = []
    for k in range(5):
        P = [[[[1.0 + 0j if max(A, B, C, D) <= 1 and A + B + C + D == k else 0j for D in range(4)]
               for C in range(4)] for B in range(4)] for A in range(4)]
        sp2.append(P)

    def tensor_of(P):   # (2.7): psi_(mu nu rho sigma) = (1/16) psi_ABCD (C gamma_mu nu)^AB (C gamma_rho sigma)^CD
        Y = [[[[sum(CG[m][n][A][B] * P[A][B][C][D] for A in range(4) for B in range(4)) for D in range(4)]
               for C in range(4)] for n in range(4)] for m in range(4)]
        return [[[[sum(Y[m][n][C][D] * CG[r][s][C][D] for C in range(4) for D in range(4)) / 16.0
                   for s in range(4)] for r in range(4)] for n in range(4)] for m in range(4)]

    def spinor_of(T):   # (2.7): psi_ABCD = (1/4) psi_(mu nu rho sigma) (gamma^mu nu C^-1)_AB (gamma^rho sigma C^-1)_CD
        Y = [[[[sum(T[m][n][r][s] * GC[r][s][C][D] for r in range(4) for s in range(4)) for D in range(4)]
               for C in range(4)] for n in range(4)] for m in range(4)]
        return [[[[0.25 * sum(GC[m][n][A][B] * Y[m][n][C][D] for m in range(4) for n in range(4))
                   for D in range(4)] for C in range(4)] for B in range(4)] for A in range(4)]
    T2 = [tensor_of(P) for P in sp2]
    R4 = range(4)
    e8 = e9 = e14 = ert = 0.0
    for P, T in zip(sp2, T2):
        d1, d2 = dual_first(T, True), dual_second(T)
        for m in R4:
            for n in R4:
                for r in R4:
                    for s in R4:
                        e8 = max(e8, abs(T[m][n][r][s] - T[r][s][m][n]), abs(T[m][n][r][s] + T[m][n][s][r]))
                        e9 = max(e9, abs(d1[m][n][r][s] - T[m][n][r][s]), abs(d2[m][n][r][s] - T[m][n][r][s]))
                        e14 = max(e14, abs(T[m][n][r][s] + T[n][r][m][s] + T[r][m][n][s]))
        back = spinor_of(T)
        ert = max(ert, max(abs(back[A][B][C][D] - P[A][B][C][D]) for A in R4 for B in R4 for C in R4 for D in R4))
    e13 = 0.0
    for T in T2:
        for n in R4:
            for r in R4:
                e13 = max(e13, abs(sum(ETA[a] * T[a][n][r][a] for a in R4)))
    flat = [[T[m][n][r][s] for m in R4 for n in R4 for r in R4 for s in R4] for T in T2]
    rk2 = nrank(flat)
    check("LD2.07", max(e8, e9, e13, e14, ert) < TOL and rk2 == 5,
          "(2.7)-(2.15): the tensor of a symmetric spinor with gamma_5 = +1 has the symmetries (2.8) (%.1e), is self-dual in each pair (2.9) (%.1e), traceless (2.13) (%.1e), cyclic (2.14) (%.1e); the first line of (2.7) recovers the spinor (%.1e); %d independent components (5)" % (e8, e9, e13, e14, ert, rk2))
    # (2.16) <=> (2.17)
    cols_s, cols_t = [], []
    for lam_ in R4:
        for P, T in zip(sp2, T2):
            out = [sum(gL[lam_][A][E] * P[E][B][C][D] for E in R4) for A in R4 for B in R4 for C in R4 for D in R4]
            cols_s.append(out)
            cols_t.append([ETA[lam_] * T[lam_][n][r][s] for n in R4 for r in R4 for s in R4])
    Ms, Mt = nT(cols_s), nT(cols_t)
    rs, rt, rb = nrank(Ms), nrank(Mt), nrank(Ms + Mt)
    check("LD2.17", rs == rt == rb == 8, "spin 2: the BW equation (2.16) and (2.17) d^mu psi_(mu nu rho sigma) = 0 have the same solutions: ranks %d, %d, stacked %d (8 equations)" % (rs, rt, rb))
    # (2.18)-(2.25): the real tensor A = Re psi
    Areal = []
    for T in T2:
        for z in (1.0, 1j):
            Areal.append([[[[(z * T[m][n][r][s]).real for s in R4] for r in R4] for n in R4] for m in R4])
    e22 = e23 = 0.0
    for A in Areal:
        dd = dual_second(dual_first(A, True))
        for m in R4:
            for n in R4:
                for r in R4:
                    for s in R4:
                        e22 = max(e22, abs(dd[m][n][r][s] - A[m][n][r][s]))
    for T in T2:
        A = [[[[T[m][n][r][s].real for s in R4] for r in R4] for n in R4] for m in R4]
        d1 = dual_first(A, True)
        e23 = max(e23, max(abs(A[m][n][r][s] + d1[m][n][r][s] - T[m][n][r][s]) for m in R4 for n in R4 for r in R4 for s in R4))
    rkA = nrank([[A[m][n][r][s] for m in R4 for n in R4 for r in R4 for s in R4] for A in Areal])
    cols_d, cols_dd, cols_c = [], [], []
    for lam_ in R4:
        for A in Areal:
            d1 = dual_first(A, True)
            cols_d.append([ETA[lam_] * A[lam_][n][r][s] for n in R4 for r in R4 for s in R4])
            cols_dd.append([(ETA[lam_] * d1[lam_][n][r][s]).imag for n in R4 for r in R4 for s in R4])
            cyc = []
            for (m, n, r) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
                for s in R4:
                    for q in R4:
                        v = 0.0
                        v += A[n][r][s][q] if lam_ == m else 0.0
                        v += A[r][m][s][q] if lam_ == n else 0.0
                        v += A[m][n][s][q] if lam_ == r else 0.0
                        cyc.append(v)
            cols_c.append(cyc)
    Md, Mdd, Mc = nT(cols_d), nT(cols_dd), nT(cols_c)
    r1, r2, r3, r12, r13 = nrank(Md), nrank(Mdd), nrank(Mc), nrank(Md + Mdd), nrank(Md + Mc)
    check("LD2.22", e22 < TOL and e23 < TOL and rkA == 10 and r1 == r2 == r3 == r12 == r13 == 16,
          "real tensor A = Re psi (10 components, found %d): A with both pairs dualized is A (2.22) (%.1e); psi = A + A_(mu nu dual) (2.23) (%.1e); (2.24) d^mu A_(mu nu rho sigma) = 0, (2.25) d^mu A_(mu nu dual, rho sigma) = 0 and the cyclic form d_(mu A_(nu rho)) sigma lambda = 0 have the same solutions: ranks %d, %d, %d, stacked %d, %d (16 equations)" % (rkA, e22, e23, r1, r2, r3, r12, r13))

    # ---------------- Section 4 data ----------------
    g = 0.9

    def unimod(amp, dmax):
        a = jadd(jc(1.0), rpoly(amp, dmax))
        b, c = rpoly(amp, dmax), rpoly(amp, dmax)
        return [[a, b], [c, jmul(jadd(jc(1.0), jmul(b, c)), jinv(a))]]

    def bar(s):
        return msc(mmul(mmul(mc(EPS), mT(s)), mc(EPS)), -1)

    def gam(s):
        z = mz(2, 2)
        return mblk(z, s, bar(s), z)

    def ss4(S):   # diag(S, (S^dag)^-1) for unimodular S (adjugate)
        z = mz(2, 2)
        return mblk(S, z, z, adj2(mdag(S)))

    def da(h, a, f):
        s = jz()
        for mu in R4:
            jmacc(s, h[a][mu], jd(f, mu))
        return s

    def dam(h, a, M):
        return [[da(h, a, x) for x in r] for r in M]

    h = [[jadd(rpoly(0.2, 2, False), jc(1.0 if a == mu else 0.0)) for mu in R4] for a in R4]
    hi = minv(h)                                   # hi[mu][a] = h_mu^a
    S = unimod(0.4, 2)
    sig = [mmul(mmul(S, P), mdag(S)) for P in pj]  # sigma^a(x)
    sigb = [bar(s) for s in sig]
    gu = [gam(s) for s in sig]
    gd = [msc(gu[a], ETA[a]) for a in R4]
    gbu = [[msc(msub(mmul(gu[a], gu[b]), mmul(gu[b], gu[a])), 0.5) for b in R4] for a in R4]
    gbd = [[msc(gbu[a][b], ETA[a] * ETA[b]) for b in R4] for a in R4]
    aa = [[[jz() for _ in R4] for _ in R4] for _ in R4]
    for a in R4:
        for b in R4:
            for c in range(b + 1, 4):
                x = rpoly(0.6, 2, False)
                aa[a][b][c], aa[a][c][b] = x, jsc(x, -1)

    def spinconn(k):
        out = []
        for a in R4:
            M = mz(4, 4)
            for b in R4:
                for c in R4:
                    if b != c:
                        M = madd(M, msj(msc(gbu[b][c], k * g), aa[a][b][c]))
            out.append(M)
        return out
    gsp = spinconn(0.5)                            # Gamma_a = (1/2) g a_abc gamma^bc, as printed (4.15)
    dgam = [[dam(h, a, gd[b]) for b in R4] for a in R4]

    def solve_C(gs):
        """C_ba^e from the upper-right block: d_a gamma_b - [Gamma_a, gamma_b] = C_ba^e gamma_e"""
        C = [[[None] * 4 for _ in R4] for _ in R4]
        for b in R4:
            for a in R4:
                M = msub(dgam[a][b], mcomm(gs[a], gd[b]))
                UR = [[M[0][2], M[0][3]], [M[1][2], M[1][3]]]
                for e_ in R4:
                    C[b][a][e_] = jsc(mtr(mmul(UR, sigb[e_])), 0.5)   # tr(sigma_f sigmabar^e) = 2 delta
        return C
    Cc = solve_C(gsp)

    # (4.1)
    e = jnorm(jsub(det2(S), jc(1.0)))
    check("LD4.01", e < TOL, "S(x) unimodular: %.1e" % e)
    # (4.2)-(4.5)
    S2 = unimod(0.3, 2)
    sig2 = [mmul(mmul(S2, s), mdag(S2)) for s in sig]
    S2i = adj2(S2)
    e = max(mnorm(msub(bar(sig2[a]), mmul(mmul(adj2(mdag(S2)), sigb[a]), S2i))) for a in R4)
    check("LD4.04", e < TOL, "(4.2) with (4.3) gives (4.4): residual %.1e" % e)
    SS2 = ss4(S2)
    SS2i = mblk(S2i, mz(2, 2), mz(2, 2), mdag(S2))
    e = max(mnorm(msub(gam(sig2[a]), mmul(mmul(SS2, gu[a]), SS2i))) for a in R4)
    check("LD4.05", e < TOL, "(4.5): gamma^a -> S gamma^a S^-1 with S = diag(S, (S^dag)^-1): residual %.1e" % e)
    ecl = max(mnorm(msub(madd(mmul(gu[a], gu[b]), mmul(gu[b], gu[a])), msc(meye(4), 2 * et(a, b)))) for a in R4 for b in R4)
    herm = []
    for a in R4:
        X = [[rpoly(0.25, 2), rpoly(0.25, 2)], [rpoly(0.25, 2), rpoly(0.25, 2)]]
        herm.append(madd(msc(madd(X, mdag(X)), 0.5), pj[a]))
    hg = [gam(s) for s in herm]
    epol = dev = 0.0
    for a in R4:
        for b in R4:
            ac = madd(mmul(hg[a], hg[b]), mmul(hg[b], hg[a]))
            nab = jsub(jsub(det2(madd(herm[a], herm[b])), det2(herm[a])), det2(herm[b]))
            epol = max(epol, mnorm(msub(ac, msj(meye(4), nab))))
            dev = max(dev, jnorm(jsub(nab, jc(2 * et(a, b)))))
    check("LD4.05b", ecl < TOL and epol < TOL and dev > BIG,
          "frame fields: {gamma^a, gamma^b} = 2 eta^(ab) (%.1e); arbitrary Hermitian sigma^a: {gamma^a, gamma^b} = 2 N(sigma^a, sigma^b), N the polarized determinant (%.1e), which differs from eta^(ab) (%.2f)" % (ecl, epol, dev))
    # (4.6), (4.7), (4.7a) with abstract derivations d_a = H_a^mu d_mu
    H = [[jadd(rpoly(0.25, 2, False), jc(1.0 if a == mu else 0.0)) for mu in R4] for a in R4]
    Hi = minv(H)
    f1, f2 = rpoly(0.5, 3), rpoly(0.5, 3)
    e = 0.0
    for a in R4:
        e = max(e, jnorm(jsub(da(H, a, jmul(f1, f2)), jadd(jmul(da(H, a, f1), f2), jmul(f1, da(H, a, f2)))), DEG - 1),
                jnorm(da(H, a, jc(rc()))))
    check("LD4.06", e < TOL, "Leibniz rule and d_a(constant) = 0: residual %.1e" % e)
    X = [[[None] * 4 for _ in R4] for _ in R4]
    for a in R4:
        for b in R4:
            for c in R4:
                s = jz()
                for mu in R4:
                    jmacc(s, jsub(da(H, a, H[b][mu]), da(H, b, H[a][mu])), Hi[mu][c])
                X[a][b][c] = s
    e = 0.0
    for a in R4:
        for b in R4:
            lhs = jsub(da(H, a, da(H, b, f1)), da(H, b, da(H, a, f1)))
            rhs = jz()
            for c in R4:
                jmacc(rhs, X[a][b][c], da(H, c, f1))
            e = max(e, jnorm(jsub(lhs, rhs), DEG - 2))
    check("LD4.07", e < TOL, "[d_a, d_b] = X_ab^c d_c: residual %.1e" % e)
    e = 0.0
    for a in R4:
        for b in R4:
            for c in R4:
                for f in R4:
                    s = jz()
                    for (p, q, r) in [(a, b, c), (b, c, a), (c, a, b)]:
                        s = jadd(s, da(H, p, X[q][r][f]))
                        for e_ in R4:
                            jmacc(s, X[q][r][e_], X[p][e_][f])
                    e = max(e, jnorm(s, DEG - 2))
    check("LD4.07a", e < TOL, "Jacobi identity (4.7a): residual %.1e" % e)
    # (4.8)-(4.12)
    al, be, ga_ = rc() * 0.5, rc() * 0.5, rc() * 0.5
    L0 = [[1 + al, be], [ga_, (1 + be * ga_) / (1 + al)]]
    Lam = [[0.5 * ETA[b] * ntr(nmul(nmul(nbar(PAULI[a]), L0), nmul(PAULI[b], ndag(L0)))) for b in R4] for a in R4]
    elor = max(abs(sum(ETA[a] * Lam[a][b] * Lam[a][d] for a in R4) - et(b, d)) for b in R4 for d in R4)

    def linv(a, c):   # (Lambda^-1)_a^c = eta_aa eta_cc Lambda^a_c (Lorentz property)
        return ETA[a] * ETA[c] * Lam[a][c]
    elinv = max(abs(sum(Lam[a][b] * linv(a, c) for a in R4) - (1.0 if b == c else 0.0)) for b in R4 for c in R4)
    Si = adj2(S)
    Lx = mmul(mmul(S, mc(L0)), Si)
    e = 0.0
    for a in R4:
        r = mz(2, 2)
        for b in R4:
            r = madd(r, msc(mmul(mmul(Lx, sig[b]), mdag(Lx)), Lam[a][b]))
        e = max(e, mnorm(msub(r, sig[a])))
    check("LD4.08", e < TOL and elor < TOL and elinv < TOL, "(4.8) with L(x) = S L0 S^-1 and Lambda^a_b = (1/2) eta_bb tr(sigmabar^a L0 sigma^b L0^dag), a Lorentz matrix (%.1e, inverse %.1e): residual %.1e" % (elor, elinv, e))
    e, ew = first_order(sig, sigb, 0.25), first_order(sig, sigb, -0.25)
    check("LD4.09", e < TOL and ew > BIG, "(4.9): generators (1/4) lambda_ab sigma^ab(x): residual %.1e (with -1/4: %.2f)" % (e, ew))
    L4 = ss4(Lx)
    L4i = mblk(adj2(Lx), mz(2, 2), mz(2, 2), mdag(Lx))
    e = 0.0
    for a in R4:
        r = mz(4, 4)
        for b in R4:
            r = madd(r, msc(mmul(mmul(L4, gu[b]), L4i), Lam[a][b]))
        e = max(e, mnorm(msub(r, gu[a])))
    check("LD4.12a", e < TOL, "gamma^a = Lambda^a_b L gamma^b L^-1 (4.10), (4.12): residual %.1e" % e)
    psi = [[rpoly(0.5, 3)] for _ in R4]
    psit = mmul(L4, psi)

    def dnew(a, M):
        r = mz(len(M), len(M[0]))
        for b in R4:
            r = madd(r, msc(dam(h, b, M), linv(a, b)))
        return r
    lhs = mz(4, 1)
    for a in R4:
        lhs = madd(lhs, mmul(gu[a], dnew(a, psit)))
    free, anom = mz(4, 1), mz(4, 1)
    for b in R4:
        free = madd(free, mmul(gu[b], dam(h, b, psi)))
        anom = madd(anom, mmul(mmul(mmul(L4, gu[b]), L4i), mmul(dam(h, b, L4), psi)))
    e = mnorm(msub(msub(lhs, mmul(L4, free)), anom), 0)
    an = mnorm(anom, 0)
    check("LD4.12b", e < TOL and an > BIG, "(4.11) is not invariant under (4.12): the anomaly is L gamma^b L^-1 (d_b L) psi (%.1e), of size %.3f at x = 0" % (e, an))
    psib = [[rpoly(0.5, 3) for _ in R4]]
    e = 0.0
    for a in R4:
        lhs = madd(mmul(madd(dam(h, a, psib), mmul(psib, gsp[a])), psi), mmul(psib, msub(dam(h, a, psi), mmul(gsp[a], psi))))
        e = max(e, mnorm(msub(lhs, dam(h, a, mmul(psib, psi))), DEG - 1))
    check("LD4.13", e < TOL, "(4.13): D_a(psibar psi) = d_a(psibar psi): residual %.1e" % e)
    # (4.14)
    lgl = [mmul(mmul(L4, gsp[b]), L4i) for b in R4]
    dLL = [mmul(dam(h, b, L4), L4i) for b in R4]
    LdL = [mmul(L4, dam(h, b, L4i)) for b in R4]

    def lsum(v, a):
        r = mz(4, 4)
        for b in R4:
            r = madd(r, msc(v[b], linv(a, b)))
        return r
    g_corr = [madd(lsum(lgl, a), lsum(dLL, a)) for a in R4]
    g_pr = [madd(lsum(lgl, a), LdL[a]) for a in R4]
    g_pr2 = [madd(lsum(lgl, a), lsum(LdL, a)) for a in R4]
    g_nl = [madd(lsum(lgl, a), dLL[a]) for a in R4]

    def covres(gn):
        err = 0.0
        for a in R4:
            lhs = msub(dnew(a, psit), mmul(gn[a], psit))
            rhs = mz(4, 1)
            for b in R4:
                rhs = madd(rhs, msc(mmul(L4, msub(dam(h, b, psi), mmul(gsp[b], psi))), linv(a, b)))
            err = max(err, mnorm(msub(lhs, rhs), 0))
        return err
    rc_, rp, rp2, rn = covres(g_corr), covres(g_pr), covres(g_pr2), covres(g_nl)
    check("LD4.14", rc_ < TOL and min(rp, rp2, rn) > BIG,
          "covariance needs Gamma_a -> (Lambda^-1)_a^b [L Gamma_b L^-1 + (d_b L) L^-1] (%.1e); the printed + L d_a L^-1 read as L (d_a L^-1) fails (%.3f; with (Lambda^-1) %.3f); (d_a L) L^-1 without (Lambda^-1) fails (%.3f)" % (rc_, rp, rp2, rn))
    # (4.15), (4.16)
    e = max(jnorm(jsub(mtr(mmul(gbd[b][c], gsp[a])), jsc(aa[a][b][c], -4 * g))) for a in R4 for b in R4 for c in R4)
    check("LD4.15", e < TOL, "(4.15) as printed: tr(gamma_bc Gamma_a) = -4 g a_abc: residual %.1e" % e)
    r_c = r_p = r_two = r_coef = 0.0
    for a in R4:
        dl = lsum(dLL, a)
        for b in R4:
            for c in R4:
                anew = jsc(mtr(mmul(gbd[b][c], g_corr[a])), -0.25 / g)
                hom3, hom2 = jz(), jz()
                for e_ in R4:
                    for f in R4:
                        hom2 = jadd(hom2, jsc(aa[e_][f][c], linv(a, e_) * linv(b, f)))
                        for k in R4:
                            hom3 = jadd(hom3, jsc(aa[e_][f][k], linv(a, e_) * linv(b, f) * linv(c, k)))
                inh = mtr(mmul(gbd[b][c], dl))
                r_c = max(r_c, jnorm(jsub(anew, jsub(hom3, jsc(inh, 0.25 / g))), 0))
                r_p = max(r_p, jnorm(jsub(anew, jsub(hom2, jsc(mtr(mmul(gbd[b][c], LdL[a])), 1.0 / g))), 0))
                r_two = max(r_two, jnorm(jsub(anew, jsub(hom2, jsc(inh, 0.25 / g))), 0))
                r_coef = max(r_coef, jnorm(jsub(anew, jsub(hom3, jsc(inh, 1.0 / g))), 0))
    check("LD4.16", r_c < TOL and min(r_p, r_two, r_coef) > BIG,
          "a_abc -> (Lambda^-1)^3 a - (1/(4g)) tr[gamma_bc (d'_a L) L^-1] (%.1e); printed form fails (%.3f); two factors Lambda^-1 fail (%.3f); coefficient 1/g fails (%.3f)" % (r_c, r_p, r_two, r_coef))
    # (4.17), (4.18)
    v = [rpoly(0.5, 3, False) for _ in R4]
    w = [rpoly(0.5, 3, False) for _ in R4]
    e = 0.0
    for a in R4:
        tot, con = jz(), jz()
        for b in R4:
            dv, dw = da(h, a, v[b]), da(h, a, w[b])
            for e_ in R4:
                dv = jsub(dv, jmul(Cc[b][a][e_], v[e_]))
                dw = jadd(dw, jmul(Cc[e_][a][b], w[e_]))
            tot = jadd(tot, jadd(jmul(dv, w[b]), jmul(v[b], dw)))
            con = jadd(con, jmul(v[b], w[b]))
        e = max(e, jnorm(jsub(tot, da(h, a, con)), DEG - 1))
    check("LD4.18", e < TOL, "(4.17), (4.18): D_a(v_b w^b) = d_a(v_b w^b): residual %.1e" % e)
    # (4.19): the full 4 x 4 matrix (including the lower-left block) equals C_ba^e gamma_e
    e = 0.0
    for a in R4:
        for b in R4:
            r = msub(dgam[a][b], mcomm(gsp[a], gd[b]))
            for e_ in R4:
                r = msub(r, msj(gd[e_], Cc[b][a][e_]))
            e = max(e, mnorm(r, DEG - 1))
    check("LD4.19", e < TOL, "(4.19): C_ba^e read off the upper-right block also fits the lower-left block, D_a gamma_b = 0: residual %.1e" % e)
    trdg = [[[mtr(mmul(dgam[f][b], gu[e_])) for e_ in R4] for b in R4] for f in R4]
    r_c = r_p = 0.0
    for b in R4:
        for a in R4:
            for e_ in R4:
                ab = jsc(aa[a][b][e_], ETA[e_])
                r_c = max(r_c, jnorm(jsub(Cc[b][a][e_], jadd(jsc(ab, 2 * g), jsc(trdg[a][b][e_], 0.25))), DEG - 1))
                r_p = max(r_p, jnorm(jsub(Cc[b][a][e_], jadd(jsc(ab, g), jsc(trdg[a][b][e_], 0.5))), DEG - 1))
    gq = spinconn(0.25)
    Cq = solve_C(gq)
    r_q = max(jnorm(jsub(Cq[b][a][e_], jadd(jsc(aa[a][b][e_], g * ETA[e_]), jsc(trdg[a][b][e_], 0.25))), DEG - 1)
              for b in R4 for a in R4 for e_ in R4)
    check("LD4.20", r_c < TOL and r_q < TOL and r_p > BIG,
          "C_ba^e = 2 g a_ab^e + (1/4) tr[(d_a gamma_b) gamma^e] with (4.15) as printed (%.1e); g a_ab^e + (1/4) tr[...] with Gamma_a = (1/4) g a_abc gamma^bc (%.1e); the printed g a_ab^e + (1/2) tr[...] fails (%.3f)" % (r_c, r_q, r_p))
    # (4.21)-(4.23)
    r_id = r_pr = 0.0
    for a in R4:
        dl = lsum(dLL, a)
        for b in R4:
            for e_ in R4:
                lhs = jz()
                for f in R4:
                    lhs = jadd(lhs, jsc(trdg[f][b][e_], 0.5 * linv(a, f)))
                tens = jz()
                for f in R4:
                    for gg in R4:
                        for hh in R4:
                            tens = jadd(tens, jsc(trdg[f][gg][hh], 0.5 * linv(a, f) * linv(b, gg) * Lam[e_][hh]))
                gbe = msc(gbu[b][e_], ETA[b])
                r_id = max(r_id, jnorm(jsub(jsub(lhs, tens), mtr(mmul(gbe, dl))), 0))
                r_pr = max(r_pr, jnorm(jsub(jsub(lhs, tens), jsc(mtr(mmul(gbe, LdL[a])), 0.5)), 0))
    check("LD4.23", r_id < TOL and r_pr > BIG,
          "(4.21) = tensor part of (4.23) + (Lambda^-1)_a^f tr[gamma_b^e (d_f L) L^-1] (%.1e); the printed + (1/2) tr[gamma_b^e L d_a L^-1] fails (%.3f)" % (r_id, r_pr))
    e = 0.0
    for b in R4:
        for a in R4:
            M = msub(dnew(a, gd[b]), mcomm(g_corr[a], gd[b]))
            UR = [[M[0][2], M[0][3]], [M[1][2], M[1][3]]]
            for e_ in R4:
                cn = jsc(mtr(mmul(UR, sigb[e_])), 0.5)
                tl = jz()
                for f in R4:
                    for gg in R4:
                        for hh in R4:
                            tl = jadd(tl, jsc(Cc[f][gg][hh], linv(b, f) * linv(a, gg) * Lam[e_][hh]))
                e = max(e, jnorm(jsub(cn, tl), 0))
    check("LD4.23b", e < TOL, "C_ba^e is a tensor under (4.12): residual %.1e" % e)
    # (4.24), (4.25)
    e1 = etr = emat = 0.0
    for b in R4:
        for a in R4:
            for e_ in R4:
                e1 = max(e1, jnorm(jadd(jsc(Cc[b][a][e_], ETA[e_]), jsc(Cc[e_][a][b], ETA[b])), DEG - 1))
                M = madd(mmul(dgam[a][b], gd[e_]), mmul(gd[b], dgam[a][e_]))
                etr = max(etr, jnorm(mtr(M), DEG - 1))
                if b != e_:
                    emat = max(emat, mnorm(M, 0))
    check("LD4.24", e1 < TOL and etr < TOL and emat > BIG, "C_bae = -C_eab (%.1e); (d_a gamma_b) gamma_e + gamma_b d_a gamma_e: zero trace (%.1e), not the zero matrix (%.3f)" % (e1, etr, emat))
    e = 0.0
    for e_ in R4:
        trc = jz()
        for f in R4:
            trc = jadd(trc, Cc[f][e_][f])
        e = max(e, jnorm(trc, DEG - 1))
        for (a, b, c, d) in [(0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (2, 3, 0, 1)]:
            s = jz()
            for f in R4:
                s = jadd(s, jadd(jadd(jsc(Cc[a][e_][f], levi(f, b, c, d)), jsc(Cc[b][e_][f], levi(a, f, c, d))),
                                 jadd(jsc(Cc[c][e_][f], levi(a, b, f, d)), jsc(Cc[d][e_][f], levi(a, b, c, f)))))
            e = max(e, jnorm(s, DEG - 1))
    check("LD4.25", e < TOL, "(4.25): C_fe^f = 0 and the four C terms of D_e eps_abcd cancel: residual %.1e" % e)
    # (4.26)-(4.29)
    Cj, Cij = mc(CC), mc(CI)
    e_a = max(mnorm(madd(mmul(mmul(Cj, gu[a]), Cij), mT(gu[a]))) for a in R4)
    e_b = mnorm(msub(mmul(mmul(SS2, Cij), mT(SS2)), Cij))
    e_c = max(mnorm(madd(mmul(gsp[a], Cij), mmul(Cij, mT(gsp[a])))) for a in R4)
    e_d = 0.0
    Mbc = [[mmul(gbd[p][q], Cij) for q in R4] for p in R4]
    for a in R4:
        for b in R4:
            for c in R4:
                r = msub(msub(dam(h, a, Mbc[b][c]), mmul(gsp[a], Mbc[b][c])), mmul(Mbc[b][c], mT(gsp[a])))
                for e_ in R4:
                    r = msub(msub(r, msj(Mbc[e_][c], Cc[b][a][e_])), msj(Mbc[b][e_], Cc[c][a][e_]))
                e_d = max(e_d, mnorm(r, DEG - 1))
    check("LD4.26", max(e_a, e_b, e_c, e_d) < TOL, "C gamma^a(x) C^-1 = -gamma^a(x)^T (%.1e); S C^-1 S^T = C^-1 (%.1e); Gamma_a C^-1 + C^-1 Gamma_a^T = 0 (%.1e); D_a(gamma_bc C^-1) = 0 (%.1e)" % (e_a, e_b, e_c, e_d))
    # (4.26)-(4.29) at the point x = 0: the generalized BW equations, written with Lord's point-dependent
    # Dirac matrices gamma^a(x), his auxiliary fields and the derivative D_a, and their tensor forms.
    # Only the values and the first derivatives at x = 0 enter, so the jets are reduced to these numbers.
    I1 = [INDEX[tuple(1 if k == mu else 0 for k in range(4))] for mu in R4]
    h0 = [[h[a][mu][0] for mu in R4] for a in R4]

    def dfr(j, a):
        """(d_a f)(0) = h_a^mu(0) (d f / d x^mu)(0) for a jet f"""
        return sum(h0[a][mu] * j[I1[mu]] for mu in R4)
    G0 = [[[gsp[a][i][k][0] for k in R4] for i in R4] for a in R4]          # Gamma_a(0)
    C0 = [[[Cc[b][a][f][0] for f in R4] for a in R4] for b in R4]            # C_ba^f(0)
    gu0 = [[[gu[a][i][k][0] for k in R4] for i in R4] for a in R4]          # gamma^a(0)
    CG0 = [[nmul(CC, [[gbd[p][q][i][k][0] for k in R4] for i in R4]) for q in R4] for p in R4]   # (C gamma_pq)(0)
    dCG = [[[nmul(CC, [[dfr(gbd[p][q][i][k], e_) for k in R4] for i in R4]) for q in R4] for p in R4]
           for e_ in R4]                                                     # d_e (C gamma_pq) at 0
    e_re = max(abs(C0[b][a][f].imag) for b in R4 for a in R4 for f in R4)  # C_ba^f is real

    def fl4(X):
        return [X[a][b][c][d] for a in R4 for b in R4 for c in R4 for d in R4]

    def a4(*Xs):
        return [[[[sum(X[a][b][c][d] for X in Xs) for d in R4] for c in R4] for b in R4] for a in R4]

    def sc4(X, z):
        return [[[[z * X[a][b][c][d] for d in R4] for c in R4] for b in R4] for a in R4]

    def re4(X):
        return [[[[complex(X[a][b][c][d].real) for d in R4] for c in R4] for b in R4] for a in R4]

    def rl4(X):   # the real dual on the first pair, (1/2) eps_ab^pq X_pqcd: -i times Lord's dual (1.6)
        return sc4(dual_first(X, True), -1j)

    def sym4(v):  # totally symmetric spinor with gamma_5 = +1 from its 5 components (indices 0, 1)
        return [[[[v[A + B + C + D] if max(A, B, C, D) <= 1 else 0j for D in R4] for C in R4] for B in R4]
                for A in R4]

    def dspin4(a, P, dPa):
        """(D_a psi)_ABCD = d_a psi_ABCD - (Gamma_a)_A^E psi_EBCD - (Gamma_a)_B^E psi_AECD - ... (4.13)"""
        G = G0[a]
        return [[[[dPa[A][B][C][D] - sum(G[A][E] * P[E][B][C][D] + G[B][E] * P[A][E][C][D]
                                         + G[C][E] * P[A][B][E][D] + G[D][E] * P[A][B][C][E] for E in R4)
                   for D in R4] for C in R4] for B in R4] for A in R4]

    def tens4(P, M1, M2):
        """the map (2.7): (1/16) psi_ABCD (M1_pq)^AB (M2_rs)^CD"""
        Y = [[[[sum(M1[p][q][A][B] * P[A][B][C][D] for A in R4 for B in R4) for D in R4] for C in R4]
              for q in R4] for p in R4]
        return [[[[sum(Y[p][q][C][D] * M2[r][s][C][D] for C in R4 for D in R4) / 16.0 for s in R4]
                  for r in R4] for q in R4] for p in R4]

    def dframe4(e_, T, dTe):
        """D_e T_abcd = d_e T_abcd - C_ae^f T_fbcd - C_be^f T_afcd - C_ce^f T_abfd - C_de^f T_abcf (4.18)"""
        C = C0
        return [[[[dTe[a][b][c][d] - sum(C[a][e_][f] * T[f][b][c][d] + C[b][e_][f] * T[a][f][c][d]
                                         + C[c][e_][f] * T[a][b][f][d] + C[d][e_][f] * T[a][b][c][f]
                                         for f in R4)
                   for d in R4] for c in R4] for b in R4] for a in R4]
    # a random BW field of spin 2: five complex polynomial components, drawn from a separate generator so
    # that the random data of the later checks do not change
    rng4 = random.Random(19710427)

    def rpoly4(amp):
        r = jz()
        for i, d in enumerate(DEGS):
            r[i] = complex(rng4.uniform(-1.0, 1.0), rng4.uniform(-1.0, 1.0)) * amp / (1.0 + d)
        return r
    ps2 = [rpoly4(0.5) for _ in range(5)]
    P0 = sym4([p[0] for p in ps2])
    dP = [sym4([dfr(p, e_) for p in ps2]) for e_ in R4]
    T0 = tens4(P0, CG0, CG0)                                                  # psi_abcd(0)
    dT = [a4(tens4(dP[e_], CG0, CG0), tens4(P0, dCG[e_], CG0), tens4(P0, CG0, dCG[e_])) for e_ in R4]
    DT = [dframe4(e_, T0, dT[e_]) for e_ in R4]                               # D_e psi_abcd
    DP = [dspin4(e_, P0, dP[e_]) for e_ in R4]                                # D_e psi_ABCD
    e_map = max(abs(x - y) for e_ in R4 for x, y in zip(fl4(DT[e_]), fl4(tens4(DP[e_], CG0, CG0))))
    e_chi = 0.0
    for Xd in DP:
        for A in R4:
            for B in R4:
                for C in R4:
                    for D in R4:
                        if max(A, B, C, D) > 1:
                            e_chi = max(e_chi, abs(Xd[A][B][C][D]))
                        e_chi = max(e_chi, abs(Xd[A][B][C][D] - Xd[B][A][C][D]), abs(Xd[A][B][C][D] - Xd[A][C][B][D]),
                                    abs(Xd[A][B][C][D] - Xd[A][B][D][C]))
    # the real tensor A = Re psi, its dual, and their derivatives D_e
    A0 = re4(T0)
    DA = [dframe4(e_, A0, re4(dT[e_])) for e_ in R4]
    DsA = [dframe4(e_, rl4(A0), rl4(re4(dT[e_]))) for e_ in R4]
    e_dec = max(abs(x - y) for e_ in R4 for x, y in zip(fl4(DT[e_]), fl4(a4(DA[e_], sc4(DsA[e_], 1j)))))
    e_w = 0.0
    for Xd in DA:
        sX = rl4(Xd)
        rX = sc4(dual_second(Xd), -1j)
        for a in R4:
            for b in R4:
                for c in R4:
                    for d in R4:
                        e_w = max(e_w, abs(Xd[a][b][c][d] - Xd[c][d][a][b]), abs(Xd[a][b][c][d] + Xd[b][a][c][d]),
                                  abs(Xd[a][b][c][d] + Xd[b][c][a][d] + Xd[c][a][b][d]), abs(sX[a][b][c][d] - rX[a][b][c][d]))
        for b in R4:
            for c in R4:
                e_w = max(e_w, abs(sum(ETA[a] * Xd[a][b][c][a] for a in R4)))
    div = [[[sum(ETA[e_] * DA[e_][e_][b][c][d] for e_ in R4) for d in R4] for c in R4] for b in R4]
    sdiv = [[[sum(ETA[e_] * DsA[e_][e_][b][c][d] for e_ in R4) for d in R4] for c in R4] for b in R4]
    cyc = [[[[[DA[e_][p][q][c][d] + DA[p][q][e_][c][d] + DA[q][e_][p][c][d] for d in R4] for c in R4]
             for q in R4] for p in R4] for e_ in R4]
    e_al = e_b1 = e_b2 = 0.0
    for b in R4:
        for c in R4:
            for d in R4:
                rd = 0.5 * sum(levi(c, d, r, s) * ETA[r] * ETA[s] * div[b][r][s] for r in R4 for s in R4)
                rs_ = 0.5 * sum(levi(c, d, r, s) * ETA[r] * ETA[s] * sdiv[b][r][s] for r in R4 for s in R4)
                e_al = max(e_al, abs(sdiv[b][c][d] - rd), abs(div[b][c][d] + rs_))
                ec = sum(ETA[e_] * ETA[p] * ETA[q] * levi(e_, b, p, q) * cyc[e_][p][q][c][d]
                         for e_ in R4 for p in R4 for q in R4) / 6.0
                e_b1 = max(e_b1, abs(sdiv[b][c][d] - ec))
    for e_ in R4:
        for p in R4:
            for q in R4:
                for c in R4:
                    for d in R4:
                        e_b2 = max(e_b2, abs(cyc[e_][p][q][c][d] + sum(levi(e_, p, q, r) * ETA[r] * sdiv[r][c][d] for r in R4)))
    s_div = max(abs(x) for r1 in div for r2 in r1 for x in r2)
    s_cyc = max(abs(x) for r1 in cyc for r2 in r1 for r3 in r2 for r4 in r3 for x in r4)
    # the equations at the point as linear equations in X_a = D_a psi (each in the 5-dimensional space of
    # symmetric spinors with gamma_5 = +1): gamma^a(0)_A^E X_aEBCD = 0 against eta^ae T(X_e)_abcd = 0
    sp2b = [sym4([1.0 if i == k else 0.0 for i in range(5)]) for k in range(5)]
    cs_, ct_ = [], []
    for lam_ in R4:
        for Pb in sp2b:
            cs_.append([sum(gu0[lam_][A][E] * Pb[E][B][C][D] for E in R4) for A in R4 for B in R4 for C in R4 for D in R4])
            Tb = tens4(Pb, CG0, CG0)
            ct_.append([ETA[lam_] * Tb[lam_][n][r][s] for n in R4 for r in R4 for s in R4])
    Ms_, Mt_ = nT(cs_), nT(ct_)
    r2s, r2t, r2b = nrank(Ms_), nrank(Mt_), nrank(Ms_ + Mt_)
    check("LD4.27", max(e_re, e_map, e_chi, e_dec, e_w, e_al, e_b1, e_b2) < TOL and r2s == r2t == r2b == 8
          and min(s_div, s_cyc) > BIG,
          "(4.26)-(4.28) at x = 0 with the point-dependent gamma^a(x) and the auxiliary fields, for a random BW field of spin 2: D_e of the tensor (2.7) built with gamma_ab(x) is the tensor of D_e psi_ABCD (%.1e); D_e psi_ABCD is symmetric with gamma_5 = +1 (%.1e); C_ba^e is real (%.1e) and D_e psi_abcd = D_e A_abcd + i D_e(*A)_abcd for A = Re psi (%.1e); D_e A has the symmetries of A and *(D_e A) = (D_e A)* (%.1e); gamma^a(0)_A^E X_aEBCD = 0 and eta^ae T(X_e)_abcd = 0 have the same solutions (ranks %d, %d, stacked %d); with div_bcd = D^a A_abcd (size %.3f) the dual divergence D^a(*A)_abcd = (1/2) eps_cd^rs div_brs and div_bcd = -(1/2) eps_cd^rs D^a(*A)_ars (%.1e); D^a(*A)_abcd = (1/6) eps^e_b^pq D_(e A_pq)cd (%.1e) and D_(e A_pq)cd (size %.3f) = -eps_epq^r D^a(*A)_arcd (%.1e): (4.26) <=> (4.27) <=> (4.28)"
          % (e_map, e_chi, e_re, e_dec, e_w, r2s, r2t, r2b, s_div, e_al, e_b1, s_cyc, e_b2))
    # spin 1: (4.29)

    def sym2(v):
        return [[v[A + B] if max(A, B) <= 1 else 0j for B in R4] for A in R4]

    def dspin2(a, Q, dQa):
        G = G0[a]
        return [[dQa[A][B] - sum(G[A][E] * Q[E][B] + G[B][E] * Q[A][E] for E in R4) for B in R4] for A in R4]

    def tens2(Q, M):   # the map (2.1): psi_ab = -(1/4) (M_ab)^AB psi_AB
        return [[-0.25 * sum(M[a][b][A][B] * Q[A][B] for A in R4 for B in R4) for b in R4] for a in R4]

    def dframe2(e_, F, dFe):
        return [[dFe[a][b] - sum(C0[a][e_][f] * F[f][b] + C0[b][e_][f] * F[a][f] for f in R4) for b in R4] for a in R4]

    def add2(X, Y, z=1.0):
        return [[X[a][b] + z * Y[a][b] for b in R4] for a in R4]

    def rl2(X):   # the real dual (1/2) eps_ab^pq X_pq
        return [[0.5 * sum(levi(a, b, p, q) * ETA[p] * ETA[q] * X[p][q] for p in R4 for q in R4) for b in R4] for a in R4]

    def re2(X):
        return [[complex(X[a][b].real) for b in R4] for a in R4]
    ps1 = [rpoly4(0.5) for _ in range(3)]
    Q0 = sym2([p[0] for p in ps1])
    dQ = [sym2([dfr(p, e_) for p in ps1]) for e_ in R4]
    F0 = tens2(Q0, CG0)
    dF = [add2(tens2(dQ[e_], CG0), tens2(Q0, dCG[e_])) for e_ in R4]
    DF = [dframe2(e_, F0, dF[e_]) for e_ in R4]
    DQ = [dspin2(e_, Q0, dQ[e_]) for e_ in R4]
    e1_map = max(abs(DF[e_][a][b] - tens2(DQ[e_], CG0)[a][b]) for e_ in R4 for a in R4 for b in R4)
    f0 = re2(F0)
    Df = [dframe2(e_, f0, re2(dF[e_])) for e_ in R4]
    Dsf = [dframe2(e_, rl2(f0), rl2(re2(dF[e_]))) for e_ in R4]
    e1_dec = max(max(abs(F0[a][b] - f0[a][b] - 1j * rl2(f0)[a][b]) for a in R4 for b in R4),
                 max(abs(DF[e_][a][b] - Df[e_][a][b] - 1j * Dsf[e_][a][b]) for e_ in R4 for a in R4 for b in R4))
    div1 = [sum(ETA[e_] * Df[e_][e_][b] for e_ in R4) for b in R4]
    sdiv1 = [sum(ETA[e_] * Dsf[e_][e_][b] for e_ in R4) for b in R4]
    cyc1 = [[[Df[e_][p][q] + Df[p][q][e_] + Df[q][e_][p] for q in R4] for p in R4] for e_ in R4]
    e1_b1 = max(abs(sdiv1[b] - sum(ETA[e_] * ETA[p] * ETA[q] * levi(e_, b, p, q) * cyc1[e_][p][q]
                                   for e_ in R4 for p in R4 for q in R4) / 6.0) for b in R4)
    e1_b2 = max(abs(cyc1[e_][p][q] + sum(levi(e_, p, q, r) * ETA[r] * sdiv1[r] for r in R4))
                for e_ in R4 for p in R4 for q in R4)
    s1_div, s1_cyc = max(abs(x) for x in div1), max(abs(x) for r1 in cyc1 for r2 in r1 for x in r2)
    sp1b = [sym2([1.0 if i == k else 0.0 for i in range(3)]) for k in range(3)]
    cs_, ct_ = [], []
    for lam_ in R4:
        for Qb in sp1b:
            cs_.append([sum(gu0[lam_][A][E] * Qb[E][B] for E in R4) for A in R4 for B in R4])
            Fb = tens2(Qb, CG0)
            ct_.append([ETA[lam_] * Fb[lam_][n] for n in R4])
    Ms_, Mt_ = nT(cs_), nT(ct_)
    r1s, r1t, r1b = nrank(Ms_), nrank(Mt_), nrank(Ms_ + Mt_)
    check("LD4.29", max(e_re, e1_map, e1_dec, e1_b1, e1_b2) < TOL and r1s == r1t == r1b == 4 and min(s1_div, s1_cyc) > BIG,
          "(4.29) at x = 0, spin 1: D_e of the tensor (2.1) built with gamma_ab(x) is the tensor of D_e psi_AB (%.1e); psi_ab = f_ab + i (*f)_ab and D_e psi_ab = D_e f_ab + i D_e(*f)_ab for f = Re psi (%.1e); gamma^a(0)_A^E X_aEB = 0 and eta^ae T(X_e)_ab = 0 have the same solutions (ranks %d, %d, stacked %d); D^a(*f)_ab = (1/6) eps^e_b^pq D_(e f_pq) (%.1e) and D_(e f_pq) (size %.3f) = -eps_epq^r D^a(*f)_ar (%.1e), D^a f_ab of size %.3f: the generalized BW equation of spin 1 holds exactly when D^a f_ab = 0 and D_(a f_bc) = 0"
          % (e1_map, e1_dec, r1s, r1t, r1b, e1_b1, s1_cyc, e1_b2, s1_div))
    # (4.30)-(4.32)
    g5j = mc(g5)
    e = mnorm(msub(mmul(mmul(SS2, g5j), SS2i), g5j))
    check("LD4.30", e < TOL, "gamma^5 invariant under S = diag(S, (S^dag)^-1): residual %.1e" % e)
    gl_c = [madd(mmul(mmul(SS2, gsp[a]), SS2i), mmul(dam(h, a, SS2), SS2i)) for a in R4]
    gl_p = [madd(mmul(mmul(SS2, gsp[a]), SS2i), mmul(SS2, dam(h, a, SS2i))) for a in R4]
    psig = mmul(SS2, psi)

    def gres(gn):
        return max(mnorm(msub(msub(dam(h, a, psig), mmul(gn[a], psig)), mmul(SS2, msub(dam(h, a, psi), mmul(gsp[a], psi)))), DEG - 1) for a in R4)
    rc1, rp1 = gres(gl_c), gres(gl_p)
    check("LD4.31", rc1 < TOL and rp1 > BIG, "Gamma_a -> S Gamma_a S^-1 + (d_a S) S^-1 (%.1e); the printed + S (d_a S^-1) fails (%.3f)" % (rc1, rp1))
    r_c = r_po = r_pn = 0.0
    gbd2 = [[mmul(mmul(SS2, gbd[b][c]), SS2i) for c in R4] for b in R4]
    for a in R4:
        dss = mmul(dam(h, a, SS2), SS2i)
        sds = mmul(SS2, dam(h, a, SS2i))
        for b in R4:
            for c in R4:
                anew = jsc(mtr(mmul(gbd2[b][c], gl_c[a])), -0.25 / g)
                r_c = max(r_c, jnorm(jsub(anew, jsub(aa[a][b][c], jsc(mtr(mmul(gbd2[b][c], dss)), 0.25 / g))), DEG - 1))
                r_po = max(r_po, jnorm(jsub(anew, jsub(aa[a][b][c], jsc(mtr(mmul(gbd[b][c], sds)), 1.0 / g))), 0))
                r_pn = max(r_pn, jnorm(jsub(anew, jsub(aa[a][b][c], jsc(mtr(mmul(gbd2[b][c], sds)), 1.0 / g))), 0))
    check("LD4.32", r_c < TOL and min(r_po, r_pn) > BIG, "a_abc -> a_abc - (1/(4g)) tr[gamma'_bc (d_a S) S^-1] (%.1e); the printed - (1/g) tr[gamma_bc S d_a S^-1] fails (old gamma %.3f, new gamma %.3f)" % (r_c, r_po, r_pn))
    e = 0.0
    sig2b = [bar(s) for s in sig2]
    gd2 = [mmul(mmul(SS2, gd[b]), SS2i) for b in R4]
    for b in R4:
        for a in R4:
            M = msub(dam(h, a, gd2[b]), mcomm(gl_c[a], gd2[b]))
            UR = [[M[0][2], M[0][3]], [M[1][2], M[1][3]]]
            for e_ in R4:
                e = max(e, jnorm(jsub(jsc(mtr(mmul(UR, sig2b[e_])), 0.5), Cc[b][a][e_]), DEG - 1))
    check("LD4.32b", e < TOL, "C_ba^e invariant under the gauge group: residual %.1e" % e)
    # (4.33)-(4.38)
    gup = [[jz() for _ in R4] for _ in R4]
    gdn = [[jz() for _ in R4] for _ in R4]
    for m in R4:
        for n in R4:
            for a in R4:
                gup[m][n] = jadd(gup[m][n], jsc(jmul(h[a][m], h[a][n]), ETA[a]))
                gdn[m][n] = jadd(gdn[m][n], jsc(jmul(hi[m][a], hi[n][a]), ETA[a]))
    e = 0.0
    for a in R4:
        for b in R4:
            s = jz()
            for m in R4:
                for n in R4:
                    jmacc(s, jmul(h[a][m], gdn[m][n]), h[b][n])
            e = max(e, jnorm(jsub(s, jc(et(a, b)))))
    check("LD4.36", e < TOL, "(4.34), (4.36): eta_ab = h_a^mu h_b mu: residual %.1e" % e)

    def affine(hv, hiv, C, misprint=False, dd=None):
        """(4.37): Gamma_ba^rho = C_ba^e h_e^rho - d_a h_b^rho, Gamma_(mu nu)^rho = h_mu^b h_nu^a Gamma_ba^rho;
        derivations d_a = dd_a^mu d_mu (dd = hv unless given)"""
        dd = hv if dd is None else dd
        gba = [[[None] * 4 for _ in R4] for _ in R4]
        for b in R4:
            for a in R4:
                for r in R4:
                    s = jsc(da(dd, a, hv[a][r] if misprint else hv[b][r]), -1)
                    for e_ in R4:
                        jmacc(s, C[b][a][e_], hv[e_][r])
                    gba[b][a][r] = s
        G_ = [[[None] * 4 for _ in R4] for _ in R4]
        for m in R4:
            for n in R4:
                for r in R4:
                    s = jz()
                    for a in R4:
                        for b in R4:
                            jmacc(s, jmul(hiv[m][b], hiv[n][a]), gba[b][a][r])
                    G_[m][n][r] = s
        return G_
    GA = affine(h, hi, Cc)
    GAm = affine(h, hi, Cc, misprint=True)

    def metres(G_, k):
        err = 0.0
        for m in R4:
            for r in R4:
                for s in R4:
                    x = jd(gdn[r][s], m)
                    for l in R4:
                        x = jsub(x, jadd(jmul(G_[r][m][l], gdn[l][s]), jmul(G_[s][m][l], gdn[r][l])))
                    err = max(err, jnorm(x, k))
        return err
    vf = [rpoly(0.5, 3, False) for _ in R4]
    vr = [jz() for _ in R4]
    for r in R4:
        for e_ in R4:
            jmacc(vr[r], h[e_][r], vf[e_])
    e = 0.0
    for a in R4:
        for r in R4:
            lhs = da(h, a, vr[r])
            for m in R4:
                for n in R4:
                    jmacc(lhs, jmul(GA[m][n][r], h[a][n]), vr[m])
            rhs = jz()
            for b in R4:
                dvb = da(h, a, vf[b])
                for e_ in R4:
                    jmacc(dvb, Cc[e_][a][b], vf[e_])
                jmacc(rhs, h[b][r], dvb)
            e = max(e, jnorm(jsub(lhs, rhs), DEG - 1))
    em, emm = metres(GA, DEG - 1), metres(GAm, 0)
    check("LD4.37", e < TOL and em < TOL and emm > BIG, "(4.37) read with d_a h_b^rho and (4.38) read with D_a v^rho: (4.38) agrees with (4.18) (%.1e), D_mu g_(rho sigma) = 0 (%.1e); the printed d_a h_a^rho taken literally is not metric-compatible (%.3f)" % (e, em, emm))

    # (4.39)-(4.41): abstract d_a = H_a^mu d_mu, reference vectors h
    def dgr(m, f):
        s = jz()
        for a in R4:
            jmacc(s, hi[m][a], da(H, a, f))
        return s
    Y = [[[None] * 4 for _ in R4] for _ in R4]
    for m in R4:
        for n in R4:
            for r in R4:
                s = jz()
                for a in R4:
                    for b in R4:
                        for c in R4:
                            jmacc(s, jmul(jmul(hi[m][a], hi[n][b]), X[a][b][c]), h[c][r])
                    jmacc(s, jsub(dgr(m, hi[n][a]), dgr(n, hi[m][a])), h[a][r])
                Y[m][n][r] = s
    e = 0.0
    for m in R4:
        for n in R4:
            lhs = jsub(dgr(m, dgr(n, f1)), dgr(n, dgr(m, f1)))
            rhs = jz()
            for r in R4:
                jmacc(rhs, Y[m][n][r], dgr(r, f1))
            e = max(e, jnorm(jsub(lhs, rhs), DEG - 2))
    check("LD4.39", e < TOL, "(4.39): [d_mu, d_nu] = Y_(mu nu)^rho d_rho: residual %.1e" % e)
    Gm = [[jadd(rpoly(0.25, 2, False), jc(0.9 if m == n else 0.0)) for n in R4] for m in R4]
    Gmi = minv(Gm)
    detG = ndet(mval(Gm)).real
    hn = [[jz() for _ in R4] for _ in R4]
    for a in R4:
        for m in R4:
            for n in R4:
                jmacc(hn[a][m], Gm[m][n], h[a][n])
    hni = minv(hn)

    def dgr2(m, f):
        s = jz()
        for a in R4:
            jmacc(s, hni[m][a], da(H, a, f))
        return s
    W = [[[jsub(dgr(al_, Gm[r][la]), dgr(la, Gm[r][al_])) for la in R4] for al_ in R4] for r in R4]
    e = wsz = 0.0
    for m in R4:
        for n in R4:
            lhs = jsub(dgr2(m, dgr2(n, f1)), dgr2(n, dgr2(m, f1)))
            rhs = jz()
            for r in R4:
                y = jz()
                for al_ in R4:
                    for be_ in R4:
                        gg2 = jmul(Gmi[al_][m], Gmi[be_][n])
                        for c in R4:
                            jmacc(y, jmul(gg2, Gm[r][c]), Y[al_][be_][c])
                        y = jsub(y, jmul(gg2, W[r][al_][be_]))
                jmacc(rhs, y, dgr2(r, f1))
                wsz = max(wsz, jnorm(W[r][m][n], 0))
            e = max(e, jnorm(jsub(lhs, rhs), DEG - 2))
    check("LD4.41", e < TOL and wsz > BIG, "(4.40), (4.41): Y transforms as a tensor plus -(G^-1)(G^-1)(d_a G^rho_l - d_l G^rho_a) (%.1e; the bracket is %.3f here; det G = %.3f, not 1)" % (e, wsz, detG))
    # (4.42)-(4.44): change of coordinates y(x)
    yc = []
    for m in R4:
        y = rpoly(0.25, 3, False)
        y[0] = 0j
        yc.append(jadd(y, jsc(jvar(m), 1.1)))
    Gj = [[jd(yc[m], n) for n in R4] for m in R4]
    Gji = minv(Gj)
    detJ = ndet(mval(Gj)).real
    hc = [[jz() for _ in R4] for _ in R4]
    for a in R4:
        for m in R4:
            for n in R4:
                jmacc(hc[a][m], Gj[m][n], h[a][n])
    GN = affine(hc, minv(hc), Cc, dd=h)
    r42 = r44 = 0.0
    for m in R4:
        for n in R4:
            for r in R4:
                rhs = jz()
                for b_ in R4:
                    br = jz()
                    for a_ in R4:
                        for c_ in R4:
                            jmacc(br, jmul(Gji[a_][m], GA[a_][b_][c_]), Gj[r][c_])
                        jmacc(br, Gj[r][a_], jd(Gji[a_][m], b_))
                    jmacc(rhs, Gji[b_][n], br)
                r42 = max(r42, jnorm(jsub(GN[m][n][r], rhs), 0))
                tt = jz()
                for a_ in R4:
                    for b_ in R4:
                        for c_ in R4:
                            jmacc(tt, jmul(jmul(Gji[a_][m], Gji[b_][n]), Gj[r][c_]), jsub(GA[a_][b_][c_], GA[b_][a_][c_]))
                r44 = max(r44, jnorm(jsub(jsub(GN[m][n][r], GN[n][m][r]), tt), 0))
    check("LD4.42", r42 < TOL, "(4.42) with the summed upper index beta on the first factor: residual %.1e (det G = %.3f)" % (r42, detJ))
    check("LD4.44", r44 < TOL, "(4.44): the torsion is a tensor: residual %.1e" % r44)
    # torsion, curvature
    T = [[[jsub(GA[m][n][r], GA[n][m][r]) for r in R4] for n in R4] for m in R4]

    def curv(G_):
        Rr = [[[[None] * 4 for _ in R4] for _ in R4] for _ in R4]
        for m in R4:
            for n in R4:
                for p in R4:
                    for s in R4:
                        x = jsub(jd(G_[p][m][s], n), jd(G_[p][n][s], m))
                        for l in R4:
                            jmacc(x, G_[p][m][l], G_[l][n][s])
                            x = jsub(x, jmul(G_[p][n][l], G_[l][m][s]))
                        Rr[m][n][p][s] = x
        return Rr
    Rc = curv(GA)
    r43 = r43p = 0.0
    for m in R4:
        for n in R4:
            for r in R4:
                sym = jsc(jadd(GA[m][n][r], GA[n][m][r]), 0.5)
                chr_, tt = jz(), jz()
                for s in R4:
                    br = jsub(jadd(jd(gdn[s][m], n), jd(gdn[n][s], m)), jd(gdn[m][n], s))
                    jmacc(chr_, jsc(gup[r][s], 0.5), br)
                    tl = jz()
                    for l in R4:
                        jmacc(tl, T[n][s][l], gdn[l][m])
                        jmacc(tl, T[m][s][l], gdn[l][n])
                    jmacc(tt, jsc(gup[r][s], 0.5), tl)
                r43 = max(r43, jnorm(jsub(sym, jadd(chr_, tt)), DEG - 2))
                r43p = max(r43p, jnorm(jsub(sym, chr_), 0))
    check("LD4.43", r43 < TOL and r43p > BIG, "(4.43): symmetric part = Christoffel + (1/2) g^(rho sigma)(T_(nu sigma mu) + T_(mu sigma nu)) (%.1e); not the Christoffel symbol alone (%.3f)" % (r43, r43p))
    vc = [rpoly(0.5, 3, False) for _ in R4]
    Dv = [[None] * 4 for _ in R4]
    for n in R4:
        for p in R4:
            x = jd(vc[p], n)
            for s in R4:
                x = jsub(x, jmul(GA[p][n][s], vc[s]))
            Dv[n][p] = x
    DDv = [[[None] * 4 for _ in R4] for _ in R4]
    for m in R4:
        for n in R4:
            for p in R4:
                x = jd(Dv[n][p], m)
                for l in R4:
                    x = jsub(x, jadd(jmul(GA[n][m][l], Dv[l][p]), jmul(GA[p][m][l], Dv[n][l])))
                DDv[m][n][p] = x
    e = 0.0
    for m in R4:
        for n in R4:
            for p in R4:
                rhs = jz()
                for s in R4:
                    jmacc(rhs, Rc[m][n][p][s], vc[s])
                    jmacc(rhs, T[m][n][s], Dv[s][p])
                e = max(e, jnorm(jsub(jsub(DDv[m][n][p], DDv[n][m][p]), rhs), 0))
    check("LD4.45", e < TOL, "(4.45), (4.46): Ricci identity with torsion for a covector: residual %.1e" % e)
    gsg = []
    for m in R4:
        M = mz(4, 4)
        for a in R4:
            M = madd(M, msj(gsp[a], hi[m][a]))
        gsg.append(M)
    Dps = [msub(md(psi, n), mmul(gsg[n], psi)) for n in R4]

    def DDps(m, n):
        x = msub(md(Dps[n], m), mmul(gsg[m], Dps[n]))
        for l in R4:
            x = msub(x, msj(Dps[l], GA[n][m][l]))
        return x
    gco = [[None] * 4 for _ in R4]
    for al_ in R4:
        for be_ in R4:
            M = mz(4, 4)
            for a in R4:
                for b in R4:
                    if a != b:
                        M = madd(M, msj(gbu[a][b], jmul(h[a][al_], h[b][be_])))
            gco[al_][be_] = M
    r47 = r48c = r48p = 0.0
    for m in R4:
        for n in R4:
            F = madd(msub(md(gsg[m], n), md(gsg[n], m)), mcomm(gsg[m], gsg[n]))
            rhs = mmul(F, psi)
            for s in R4:
                rhs = madd(rhs, msj(Dps[s], T[m][n][s]))
            r47 = max(r47, mnorm(msub(msub(DDps(m, n), DDps(n, m)), rhs), 0))
            RG = mz(4, 4)
            for al_ in R4:
                for be_ in R4:
                    rl = jz()
                    for s in R4:
                        jmacc(rl, Rc[m][n][al_][s], gdn[s][be_])
                    RG = madd(RG, msj(gco[al_][be_], rl))
            r48c = max(r48c, mnorm(msub(F, msc(RG, 0.25)), 0))
            r48p = max(r48p, mnorm(msub(F, msc(RG, 0.5)), 0))
    check("LD4.47", r47 < TOL, "(4.47): [D_mu, D_nu] psi = F_(mu nu) psi + T_(mu nu)^sigma D_sigma psi, F the right side of (4.48): residual %.1e" % r47)
    check("LD4.48", r48c < TOL and r48p > BIG, "F_(mu nu) = (1/4) R_(mu nu alpha beta) gamma^(alpha beta) (%.1e); the printed 1/2 fails (%.3f)" % (r48c, r48p))

    def DDDv(l, m, n, p):
        x = jd(DDv[m][n][p], l)
        for k in R4:
            x = jsub(x, jadd(jadd(jmul(GA[m][l][k], DDv[k][n][p]), jmul(GA[n][l][k], DDv[m][k][p])), jmul(GA[p][l][k], DDv[m][n][k])))
        return x
    e = 0.0
    for (l, m, n) in [(0, 1, 2), (1, 2, 3), (3, 0, 2)]:
        for p in R4:
            s = jz()
            for (a, b, c) in [(l, m, n), (m, n, l), (n, l, m)]:
                s = jadd(s, jsub(jsub(DDDv(a, b, c, p), DDDv(a, c, b, p)), jsub(DDDv(b, c, a, p), DDDv(c, b, a, p))))
            e = max(e, jnorm(s, 0))
    check("LD4.49", e < TOL, "(4.49): Jacobi identity of the D_mu on a covector: residual %.1e" % e)
    genc = [[[rpoly(0.3, 3, False) for _ in R4] for _ in R4] for _ in R4]
    for tag, label, G_ in [("a", "general connection", genc), ("b", "connection (4.37)", GA)]:
        Tg = [[[jsub(G_[m][n][r], G_[n][m][r]) for r in R4] for n in R4] for m in R4]
        Rg = curv(G_)
        r50 = r51c = r51p = 0.0
        for (l, m, n) in [(0, 1, 2), (0, 1, 3), (1, 2, 3), (3, 2, 0)]:
            for s in R4:
                lhs, dt, tt = jz(), jz(), jz()
                for (a, b, c) in [(l, m, n), (m, n, l), (n, l, m)]:
                    lhs = jadd(lhs, Rg[a][b][c][s])
                    x = jd(Tg[b][c][s], a)
                    for k in R4:
                        x = jsub(x, jadd(jmul(G_[b][a][k], Tg[k][c][s]), jmul(G_[c][a][k], Tg[b][k][s])))
                        jmacc(x, G_[k][a][s], Tg[b][c][k])
                    dt = jadd(dt, x)
                    for k in R4:
                        jmacc(tt, Tg[a][b][k], Tg[c][k][s])
                r51c = max(r51c, jnorm(jsub(lhs, jadd(dt, tt)), 0))
                r51p = max(r51p, jnorm(jsub(lhs, jsc(jadd(dt, tt), -1)), 0))
                for p in R4:
                    dr, trr = jz(), jz()
                    for (a, b, c) in [(l, m, n), (m, n, l), (n, l, m)]:
                        x = jd(Rg[b][c][p][s], a)
                        for k in R4:
                            x = jsub(x, jadd(jadd(jmul(G_[b][a][k], Rg[k][c][p][s]), jmul(G_[c][a][k], Rg[b][k][p][s])), jmul(G_[p][a][k], Rg[b][c][k][s])))
                            jmacc(x, G_[k][a][s], Rg[b][c][p][k])
                        dr = jadd(dr, x)
                        for k in R4:
                            jmacc(trr, Tg[a][b][k], Rg[c][k][p][s])
                    r50 = max(r50, jnorm(jadd(dr, trr), 0))
        check("LD4.50" + tag, r50 < TOL, "%s: second Bianchi identity (4.50), D_(lambda R_(mu nu))rho^sigma = -T_(lambda mu)^alpha R_(nu)alpha rho^sigma: residual %.1e" % (label, r50))
        check("LD4.51" + tag, r51c < TOL and r51p > BIG, "%s: first Bianchi identity R_(lambda mu nu)^sigma = +D_(lambda T_(mu nu))^sigma + T_(lambda mu)^alpha T_(nu)alpha^sigma (%.1e); the printed signs fail (%.3f)" % (label, r51c, r51p))

    # ---------------- the association with the unit bi-quaternions ----------------
    # e_i e_j = -delta_ij + eps_ijk e_k
    def qmul(p, q):
        r = [p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3], 0j, 0j, 0j]
        for i in (1, 2, 3):
            r[i] += p[0] * q[i] + p[i] * q[0]
            for j in (1, 2, 3):
                for k in (1, 2, 3):
                    lv = levi(0, i, j, k)
                    if lv:
                        r[k] += lv * p[i] * q[j]
        return r

    def qstar(q):
        return [z.conjugate() for z in q]

    def qbar(q):
        return [q[0], -q[1], -q[2], -q[3]]

    def M(q):
        return nadd(nsc(PAULI[0], q[0]), nadd(nsc(PAULI[1], -1j * q[1]), nadd(nsc(PAULI[2], -1j * q[2]), nsc(PAULI[3], -1j * q[3]))))

    def unit():
        q = [rc(), rc(), rc(), rc()]
        n = (q[0] ** 2 + q[1] ** 2 + q[2] ** 2 + q[3] ** 2) ** 0.5
        return [z / n for z in q]
    E = EPS
    e1 = e2 = e3 = e5 = e6 = e7 = 0.0
    for _ in range(12):
        gq, hq = unit(), unit()
        Sg = M(qstar(gq))
        e1 = max(e1, nnorm(nsub(M(qmul(gq, hq)), nmul(M(gq), M(hq)))), abs(ndet(Sg) - 1),
                 nnorm(nsub(M(qstar(qmul(gq, hq))), nmul(Sg, M(qstar(hq))))))
        e2 = max(e2, nnorm(nsub(nblk(Sg, nzero(2, 2), nzero(2, 2), ninv(ndag(Sg))), nblk(M(qstar(gq)), nzero(2, 2), nzero(2, 2), M(gq)))))
        frames = [[1, 0, 0, 0], [0, 1j, 0, 0], [0, 0, 1j, 0], [0, 0, 0, 1j]]
        for mu in R4:
            f = [complex(z) for z in frames[mu]]
            gt = qstar(gq)
            e3 = max(e3, nnorm(nsub(M(f), PAULI[mu])),
                     nnorm(nsub(M(qmul(qmul(gt, f), qbar(qstar(gt)))), nmul(nmul(Sg, PAULI[mu]), ndag(Sg)))))
        b = [rc(), rc(), rc(), rc()]

        def psip(q):
            return nmul(ninv(E), nT(M(q)))
        e5 = max(e5, nnorm(nsub(psip(qmul(b, qbar(gq))), nmul(M(gq), psip(b)))), nnorm(nsub(psip(qmul(b, qbar(gq))), nmul(ninv(ndag(Sg)), psip(b)))))
        LamL = [[0.5 * ETA[bb] * ntr(nmul(nmul(nbar(PAULI[a]), Sg), nmul(PAULI[bb], ndag(Sg)))) for bb in R4] for a in R4]
        Mg = M(gq)
        LLL = [[0.5 * ntr(nmul(nmul(PAULI[m], Mg), nmul(PAULI[n], ndag(Mg)))).real for n in R4] for m in R4]
        e6 = max(e6, max(abs(LamL[m][n] - LLL[m][n]) for m in R4 for n in R4))
        u = [0j, rc(), rc(), rc()]
        Mu = M(u)
        dl = [[0.5 * ntr(nadd(nmul(nmul(PAULI[m], Mu), PAULI[n]), nmul(nmul(PAULI[m], PAULI[n]), ndag(Mu)))).real for n in R4] for m in R4]
        gen = nzero(2, 2)
        for r in R4:
            for n in R4:
                gen = nadd(gen, nsc(smn[r][n], 0.25 * ETA[r] * dl[r][n]))
        e7 = max(e7, nnorm(nsub(M(qstar(u)), gen)))
    check("LA01", e1 < TOL, "g -> M_LL(gtilde) is a homomorphism of the unit bi-quaternions onto unimodular matrices: residual %.1e" % e1)
    check("LA02", e2 < TOL, "Lord's diag(S, (S^dag)^-1) with S = M_LL(gtilde) is S_LL(g) = diag(M_LL(gtilde), M_LL(g)): residual %.1e" % e2)
    check("LA03", e3 < TOL, "sigma^mu = M_LL(f_mu) and S sigma^mu S^dag = M_LL(gtilde f_mu gtilde^dag): residual %.1e" % e3)
    gch = [[-1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    e4 = max(nnorm(nadd(g5, gch)), nnorm(nsub(nsc(nmul(gL[2], gL[0]), 1j), CC)))
    check("LA04", e4 < TOL, "gamma^5 = -gamma^ch_LL; C = i gamma^2 gamma^0 = C_LL: residual %.1e" % e4)
    check("LA05", e5 < TOL, "super-loop spinor charges psi'(b gbar) = M_LL(g) psi'(b) = (S^dag)^-1 psi'(b), Lord's chi law: residual %.1e" % e5)
    check("LA06", e6 < TOL, "Lord's Lambda for L = M_LL(gtilde) is the project's L_LL(g): residual %.1e" % e6)
    check("LA07", e7 < TOL, "generators: M_LL(utilde) = (1/4) lambda_(mu nu) sigma^(mu nu), lambda_(rho nu) = eta_rho rho dL_LL/dt: residual %.1e" % e7)

    # ---------------- LA08: Lord's spinor connection is a field of pure bi-quaternions ----------------
    # For a pure bi-quaternion u (xi_0 = 0) put Omega(u) = diag(M_LL(utilde), M_LL(u)).  (a) Omega(u) lies in the real
    # span of the generators: Omega(u) = (1/4) theta_bc gamma^bc_LL with REAL theta_bc = -(1/2) tr(gamma_bc Omega(u)).
    # (b) For a field g(x) of unit bi-quaternions, S_LL(g) = diag(M_LL(gtilde), M_LL(g)) = Omega(g) formally, and the
    # gauge law (4.31), Omega -> S Omega S^-1 + (d_a S) S^-1, maps Omega(u_a) to Omega(u'_a) with
    # u'_a = g u_a gbar + (d_a g) gbar, which is again pure.  The field g(x) is built from a random unimodular jet
    # S(x) = M_LL(gtilde(x)) (so N_LL(g) = 1 holds as jets); the derivations are Lord's d_a = H_a^mu d_mu.
    def jqmul(p, q):
        r = [jsub(jsub(jsub(jmul(p[0], q[0]), jmul(p[1], q[1])), jmul(p[2], q[2])), jmul(p[3], q[3])), jz(), jz(), jz()]
        for i in (1, 2, 3):
            r[i] = jadd(r[i], jadd(jmul(p[0], q[i]), jmul(p[i], q[0])))
            for j in (1, 2, 3):
                for k in (1, 2, 3):
                    lv = levi(0, i, j, k)
                    if lv:
                        r[k] = jadd(r[k], jsc(jmul(p[i], q[j]), lv))
        return r

    def jM(q):        # M_LL(q) = xi_0 sigma_0 - i xi_j sigma_j for a bi-quaternion field q (four jets)
        return [[jsub(q[0], jsc(q[3], 1j)), jsub(jsc(q[1], -1j), q[2])],
                [jadd(jsc(q[1], -1j), q[2]), jadd(q[0], jsc(q[3], 1j))]]

    def jqof(X):      # the bi-quaternion field of a 2 x 2 matrix field: xi_0 = tr X / 2, xi_j = (i/2) tr(sigma_j X)
        q = [jsc(jadd(X[0][0], X[1][1]), 0.5)]
        for j in (1, 2, 3):
            t = jz()
            for r in range(2):
                for c in range(2):
                    if PAULI[j][r][c] != 0:
                        t = jadd(t, jsc(X[c][r], PAULI[j][r][c]))
            q.append(jsc(t, 0.5j))
        return q

    def jqstar(q):    # complex conjugate of the coefficients (x is real)
        return [jconj(c) for c in q]

    def jqbar(q):     # quaternion conjugate
        return [q[0], jsc(q[1], -1), jsc(q[2], -1), jsc(q[3], -1)]

    def Om(q):        # diag(M_LL(qtilde), M_LL(q))
        z = mz(2, 2)
        return mblk(jM(jqstar(q)), z, z, jM(q))

    gup = [[nsc(nsub(nmul(gL[b], gL[c]), nmul(gL[c], gL[b])), 0.5) for c in R4] for b in R4]   # gamma^bc_LL
    e8a = e8b = e8c = e8d = e8e = 0.0
    for _ in range(6):                       # (a), at a point, for random pure bi-quaternions
        u0 = [0j, rc(), rc(), rc()]
        Om0 = nblk(M(qstar(u0)), nzero(2, 2), nzero(2, 2), M(u0))
        th = [[-0.5 * ntr(nmul(nsc(gup[b][c], ETA[b] * ETA[c]), Om0)) for c in R4] for b in R4]
        rec = nzero(4, 4)
        for b in R4:
            for c in R4:
                rec = nadd(rec, nsc(gup[b][c], 0.25 * th[b][c].real))
        e8a = max(e8a, nnorm(nsub(Om0, rec)), max(abs(th[b][c].imag) for b in R4 for c in R4))
    Sg8 = unimod(0.3, 3)                     # S(x) = M_LL(gtilde(x)), unimodular as jets
    gt8 = jqof(Sg8)
    g8 = jqstar(gt8)                         # the unit bi-quaternion field g(x)
    e8b = max(mnorm(msub(jM(gt8), Sg8)),
              jnorm(jsub(jadd(jadd(jmul(g8[0], g8[0]), jmul(g8[1], g8[1])), jadd(jmul(g8[2], g8[2]), jmul(g8[3], g8[3]))), jc(1.0))))
    S8 = Om(g8)                              # S_LL(g(x))
    S8i = minv(S8)
    for a in R4:
        ua = [jz(), rpoly(0.5, 3), rpoly(0.5, 3), rpoly(0.5, 3)]
        lhs = madd(mmul(mmul(S8, Om(ua)), S8i), mmul(dam(h, a, S8), S8i))
        dga = [da(h, a, c) for c in g8]
        upa = [jadd(x, y) for x, y in zip(jqmul(jqmul(g8, ua), jqbar(g8)), jqmul(dga, jqbar(g8)))]
        e8c = max(e8c, mnorm(msub(lhs, Om(upa)), DEG - 1))
        e8d = max(e8d, jnorm(upa[0], DEG - 1))
        e8e = max(e8e, mnorm(msub(mmul(S8, S8i), mc(neye(4)))))
    check("LA08", e8a < TOL and e8b < TOL and e8c < TOL and e8d < TOL and e8e < TOL,
          "Lord's spinor connection is a field of pure bi-quaternions: Omega(u) = diag(M_LL(utilde), M_LL(u)) = (1/4) theta_bc gamma^bc with real theta (%.1e); for a unit bi-quaternion field g(x) (%.1e) the gauge law (4.31) with S = S_LL(g) maps Omega(u_a) to Omega(g u_a gbar + (d_a g) gbar) (%.1e), whose scalar part is 0 (%.1e)"
          % (e8a, e8b, e8c, e8d))

    # ---------------- LA09: the identification of a tangent space with M31 by the reference vectors ----------------
    # At a point P: E^a_mu (Lord's h_mu^a, the inverse of the reference vectors E_a^mu), the frame of M31 that Lord's
    # matrices represent, f_a(P) = htilde f_a htilde^dag (sigma^a(P) = M_LL(f_a(P)), LA03), and
    # iota_P(V) = E^a_mu V^mu f_a(P) for a tangent vector V.  Checks: (i) iota_P(V) is a point of M31 (Hermitian);
    # (ii) N_LL(iota V, iota W) = g_mu nu V^mu W^nu with g_mu nu the inverse of g^mu nu = eta^ab E_a^mu E_b^nu (4.34);
    # (iii) iota_P(E_b) = f_b(P); (iv) a local change of representation by h' (S -> M_LL(h'tilde) S) turns the
    # identification by h'tilde: iota' = h'tilde iota h'tilde^dag; (v) a Lorentz rotation of the reference vectors,
    # E^a_mu -> L^a_b E^b_mu with L = L_LL(g0), turns it by k = htilde g0 htilde^-1: iota' = k iota k^dag.
    fr9 = [[complex(z) for z in f] for f in ([1, 0, 0, 0], [0, 1j, 0, 0], [0, 0, 1j, 0], [0, 0, 0, 1j])]
    e9 = 0.0
    for _ in range(8):
        Ein = [[complex((1.0 if a == m else 0.0) + 0.3 * ru()) for m in R4] for a in R4]   # E^a_mu, row a
        Eup = ninv(Ein)                                                                     # Eup[mu][a] = E_a^mu
        ginv = [[sum(ETA[a] * Eup[m][a] * Eup[n][a] for a in R4) for n in R4] for m in R4]
        gdn = ninv(ginv)
        ht = unit()
        fP = [qmul(qmul(ht, fr9[a]), qbar(qstar(ht))) for a in R4]

        def iota(V, Ea, fr):
            Va = [sum(Ea[a][m] * V[m] for m in R4) for a in R4]
            return [sum(Va[a] * fr[a][p] for a in R4) for p in range(4)]
        V = [complex(ru()) for _ in R4]
        W = [complex(ru()) for _ in R4]
        iV, iW = iota(V, Ein, fP), iota(W, Ein, fP)
        e9 = max(e9, nnorm(nsub(M(iV), ndag(M(iV)))))
        e9 = max(e9, abs(sum(x * y for x, y in zip(iV, iW)) - sum(gdn[m][n] * V[m] * W[n] for m in R4 for n in R4)))
        for b in R4:
            e9 = max(e9, max(abs(x - y) for x, y in zip(iota([Eup[m][b] for m in R4], Ein, fP), fP[b])))
        hpt = unit()
        hh = qmul(hpt, ht)
        fP2 = [qmul(qmul(hh, fr9[a]), qbar(qstar(hh))) for a in R4]
        e9 = max(e9, max(abs(x - y) for x, y in zip(iota(V, Ein, fP2), qmul(qmul(hpt, iV), qbar(qstar(hpt))))))
        g0 = unit()
        Mg0 = M(g0)
        L0 = [[0.5 * ntr(nmul(nmul(PAULI[m], Mg0), nmul(PAULI[n], ndag(Mg0)))).real for n in R4] for m in R4]
        Ein2 = [[sum(L0[a][b] * Ein[b][m] for b in R4) for m in R4] for a in R4]
        kq = qmul(qmul(ht, g0), qbar(ht))
        e9 = max(e9, max(abs(x - y) for x, y in zip(iota(V, Ein2, fP), qmul(qmul(kq, iV), qbar(qstar(kq))))))
    check("LA09", e9 < TOL,
          "the reference vectors identify the tangent space at a point with M31: iota_P(V) = E^a_mu V^mu htilde f_a htilde^dag is a point of M31, N_LL(iota V, iota W) = g_mu nu V^mu W^nu, iota_P(E_b) = f_b(P); a change of representation by h' turns it by h'tilde, a Lorentz rotation L_LL(g0) of the reference vectors by htilde g0 htilde^-1: residual %.1e" % e9)

    REPORT.append("# SUMMARY %d PASS, %d FAIL; run time %.1f s" % (NPASS[0], NPASS[1], time.time() - t0))
    print(REPORT[-1])
    with open(os.path.join(ROOT, "reports", "lord_python.txt"), "w") as fh:
        fh.write("\n".join(REPORT) + "\n")


if __name__ == "__main__":
    main()
