#!/usr/bin/env python3
"""coupling_check.py -- PROJECT axion_composite, Stage 5B: checks, in Python (standard library only), of the
coupling of the dark spinor to Lord's gauge field of gravitation: the covariant derivative and its covariance,
the current and the Dirac operator in a curved space-time, the square of the Dirac operator, the torsion of the
Einstein-Cartan connection and the four-fermion interaction it leaves behind, its Fierz form in the pair channels,
its mean value in a medium of dark spinors, the energy-momentum tensors, and the Einstein tensor of the two
examples (the spatially flat Friedmann-Lemaitre-Robertson-Walker universe and the static star).  The key findings
are repeated, independently, by code/wolfram/coupling_check.wl; the differential-algebraic examples are solved by
code/rust/coupling and code/wolfram/coupling_dae.wl.

CONVENTIONS (the same as the documents of the project).
  eta = diag(1,-1,-1,-1); epsilon_(0123) = +1, so epsilon^(0123) = -1.
  Chiral basis: gamma^a = [[0, sigma^a], [sigmabar^a, 0]], sigma^a = (1, sigma_1, sigma_2, sigma_3),
  sigmabar^a = (1, -sigma_1, -sigma_2, -sigma_3); gch = i gamma^0 gamma^1 gamma^2 gamma^3 = diag(-1,-1,1,1);
  C = i gamma^2 gamma^0; Sing = C gch; psibar = psi^dagger gamma^0; gamma^(ab) = (1/2)[gamma^a, gamma^b].
  Tetrad E^a_mu (array e[a][mu]), inverse E_a^mu (array ei[mu][a]); g_(mu nu) = eta_ab E^a_mu E^b_nu.
  Spin connection w_mu^a_b (array w[mu][a][b], frame indices moved with eta): for a frame vector
  nabla_mu V^a = d_mu V^a + w_mu^a_b V^b; for a Dirac spinor nabla_mu psi = d_mu psi + (1/4) w_(mu ab) gamma^(ab) psi.
  In Lord's notation (the Stage 5 dictionary) D_a psi = d_a psi - Omega^sp_a psi with Omega^sp_a =
  (1/4) g_gr omega_abc gamma^bc; the two agree with w_(abc) = -g_gr omega_(abc) (check GC02).
  Levi-Civita connection: w_mu^a_b = E^a_nu (d_mu E_b^nu + Gamma^nu_(mu lambda) E_b^lambda) with the Christoffel
  symbols Gamma^nu_(mu lambda) of g.  Curvature: R_(mu nu)^a_b = d_mu w_nu^a_b - d_nu w_mu^a_b + w_mu^a_c w_nu^c_b
  - w_nu^a_c w_mu^c_b, scalar R = E_a^mu E_b^nu R_(mu nu)^(ab).  This is the convention of Landau and Lifshitz:
  R^rho_(sigma mu nu) = d_mu Gamma^rho_(nu sigma) - ..., R_(sigma nu) = R^rho_(sigma rho nu) (check GC05a), for which
  the Einstein-Hilbert Lagrangian is -R/(2 kappa) and Einstein's equations read G_(mu nu) = +kappa T_(mu nu).
  A contortion K is added to the connection as w_mu^a_b -> w_mu^a_b + E^c_mu K_c^a_b (array K[c][a][b] = K_c^a_b,
  c the direction index).

METHOD.  A field is stored by its Taylor coefficients at x = 0 up to total degree 2 (a "jet", complex coefficients).
Products and inverses of jets are exact up to rounding in the coefficients of degree <= 2; each derivative lowers by
one the degree up to which a jet is exact, so a quantity with two derivatives of the tetrad is compared at x = 0.
The fields are random polynomials with fixed seeds.  A relation that holds is printed PASS with its largest residual
(below 1e-9 relative to the size of the terms).  Where a sign or a coefficient is determined, the check asserts both
the zero residual of the right value and a residual above 1e-3 for the wrong ones.  The Fierz forms use exact
Gaussian rationals.

CHECKS (one line each: CHECK <id>-py PASS|FAIL <text>):
  GC01  Lorentz generators: spinor and vector representations, [gamma^ab, gch] = 0, pair matrices invariant
  GC02  dictionary to Lord's notation (4.15), (4.17)-(4.20) with constant Dirac matrices
  GC03  covariance of the full covariant derivative under local SL(2,C), the torus cg = U(1)^4 and coordinate
        changes; GC03b: a pure-gauge connection on flat M31 has zero curvature
  GC04  divergence of the current in a curved space-time; the trace of the contortion
  GC05  (a) R from the spin connection equals the Landau-Lifshitz scalar from the Christoffel symbols;
        (b) the square of the Dirac operator (Lichnerowicz formula with the zeugon field strength)
  GC06  Einstein-Cartan: (a) R(w + K) = R(w) + 2 div + Q(K); (b) the Dirac field couples only to the totally
        antisymmetric part of the contortion; eliminating the contortion leaves L_HD = +(3 kappa/16) J5.J5
  GC07  Fierz form of the vector-vector and axial-axial operators in the particle-particle channels (two species and
        one species); C-parity of the vector and axial currents
  GC08  Hartree-Fock mean value: <J5.J5> = (1/2) J_V.J_V + n_s^2 for any spin-unpolarized medium; its limits
  GC09  energy-momentum tensor of the Dirac field: plane waves, trace, conservation; scalar field (Hilbert variation)
  GC10  Dirac operator in the flat FLRW universe and its conformal rescaling
  GC11  Einstein tensor of the flat FLRW metric and of the static spherical metric (Friedmann and TOV equations)
  GC12  strengths: gravity's share of the spin-zero pairing at the benchmarks of the project

Run:    python3 code/python/coupling_check.py
Report: reports/coupling_python.txt
"""
import cmath
import itertools
import math
import os
import random
import time
from fractions import Fraction as Fr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
T0 = time.time()
LINES = []


def check(cid, ok, text):
    """Record one check line in the format read by code/scripts/claims_gate.py."""
    LINES.append(f"CHECK {cid}-py {'PASS' if ok else 'FAIL'} {text}")
    print(LINES[-1], flush=True)


# ------------------------------------------------------------------------------------------------------------
# 1. Complex matrices (lists of lists of Python complex numbers)
# ------------------------------------------------------------------------------------------------------------
def mzero(n=4):
    return [[0j] * n for _ in range(n)]


def meye(n=4):
    return [[1 + 0j if i == j else 0j for j in range(n)] for i in range(n)]


def mmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def madd(*Ms):
    n, m = len(Ms[0]), len(Ms[0][0])
    return [[sum(M[i][j] for M in Ms) for j in range(m)] for i in range(n)]


def msub(A, B):
    return [[a - b for a, b in zip(r, s)] for r, s in zip(A, B)]


def msc(A, z):
    return [[z * a for a in r] for r in A]


def mT(A):
    return [list(r) for r in zip(*A)]


def mtr(A):
    return sum(A[i][i] for i in range(len(A)))


def mmax(A):
    return max(abs(x) for r in A for x in r)


def comm(A, B):
    return msub(mmul(A, B), mmul(B, A))


def acomm(A, B):
    return madd(mmul(A, B), mmul(B, A))


def minv(A):
    """Inverse by Gauss-Jordan elimination with partial pivoting."""
    n = len(A)
    M = [list(r) + [1 + 0j if i == j else 0j for j in range(n)] for i, r in enumerate(A)]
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


def mexp(A):
    """Matrix exponential: scaling and squaring with a Taylor series of 30 terms."""
    nrm = max(1e-300, mmax(A))
    s = max(0, int(math.ceil(math.log2(nrm))) + 2)
    B = msc(A, 2.0 ** (-s))
    E, T = meye(len(A)), meye(len(A))
    for k in range(1, 30):
        T = msc(mmul(T, B), 1.0 / k)
        E = madd(E, T)
    for _ in range(s):
        E = mmul(E, E)
    return E


def mvec(A, v):
    return [sum(A[i][k] * v[k] for k in range(len(v))) for i in range(len(A))]


def vdot(u, v):
    return sum(a * b for a, b in zip(u, v))


# ------------------------------------------------------------------------------------------------------------
# 2. Dirac matrices of the project
# ------------------------------------------------------------------------------------------------------------
I = 1j
s0 = [[1, 0], [0, 1]]
s1 = [[0, 1], [1, 0]]
s2 = [[0, -I], [I, 0]]
s3 = [[1, 0], [0, -1]]
SIG = [s0, s1, s2, s3]
SIGB = [s0] + [[[-x for x in r] for r in s] for s in (s1, s2, s3)]


def blk(a, b, c, d):
    """4 x 4 matrix from four 2 x 2 blocks [[a, b], [c, d]]."""
    return [[complex(x) for x in a[0] + b[0]], [complex(x) for x in a[1] + b[1]],
            [complex(x) for x in c[0] + d[0]], [complex(x) for x in c[1] + d[1]]]


Z2 = [[0, 0], [0, 0]]
GAM = [blk(Z2, SIG[m], SIGB[m], Z2) for m in range(4)]          # gamma^a (upper index)
ETA = [1, -1, -1, -1]
GAML = [msc(GAM[a], ETA[a]) for a in range(4)]                    # gamma_a (lower index)
GCH = msc(mmul(mmul(GAM[0], GAM[1]), mmul(GAM[2], GAM[3])), I)    # chirality matrix
CM = msc(mmul(GAM[2], GAM[0]), I)                                 # charge conjugation matrix
SING = mmul(CM, GCH)
ID4 = meye()
PL = msc(msub(ID4, GCH), 0.5)                                     # left-handed projector (gch = -1)
PR = msc(madd(ID4, GCH), 0.5)
G2 = [[msc(comm(GAM[a], GAM[b]), 0.5) for b in range(4)] for a in range(4)]   # gamma^(ab), upper indices


def eps_low(a, b, c, d):
    """epsilon_(abcd) with epsilon_(0123) = +1."""
    p = [a, b, c, d]
    if len(set(p)) < 4:
        return 0
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]:
                s = -s
    return s


def bar(psi):
    """Dirac adjoint of a c-number spinor (a list of 4 complex numbers), as a row."""
    return [sum(psi[k].conjugate() * GAM[0][k][j] for k in range(4)) for j in range(4)]


def bil(psi1, M, psi2):
    """psibar1 M psi2 for c-number spinors."""
    return vdot(bar(psi1), mvec(M, psi2))


def rand_spinor(rng):
    return [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(4)]


def slash(k):
    """k-slash = gamma^mu k_mu = gamma_mu k^mu for a vector k^mu with upper index."""
    return madd(*[msc(GAML[m], k[m]) for m in range(4)])


# ------------------------------------------------------------------------------------------------------------
# 3. Jets: truncated polynomials in x^0..x^3 of total degree <= DEG with complex coefficients
# ------------------------------------------------------------------------------------------------------------
DEG = 2
MONOS = sorted([e for e in itertools.product(range(DEG + 1), repeat=4) if sum(e) <= DEG], key=lambda e: (sum(e), e))
MIDX = {e: i for i, e in enumerate(MONOS)}
NM = len(MONOS)
MULT = [(i, j, MIDX[tuple(a + b for a, b in zip(MONOS[i], MONOS[j]))])
        for i in range(NM) for j in range(NM) if sum(MONOS[i]) + sum(MONOS[j]) <= DEG]
DERT = []
for _mu in range(4):
    _lst = []
    for _k, _e in enumerate(MONOS):
        if _e[_mu] > 0:
            _f = list(_e)
            _f[_mu] -= 1
            _lst.append((_k, _e[_mu], MIDX[tuple(_f)]))
    DERT.append(_lst)


class Jet:
    """A truncated polynomial; c[k] is the coefficient of the monomial MONOS[k]."""
    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = list(c) if c is not None else [0j] * NM

    @staticmethod
    def const(z):
        j = Jet()
        j.c[0] = complex(z)
        return j

    def __add__(s, o):
        if not isinstance(o, Jet):
            o = Jet.const(o)
        return Jet([a + b for a, b in zip(s.c, o.c)])

    __radd__ = __add__

    def __sub__(s, o):
        if not isinstance(o, Jet):
            o = Jet.const(o)
        return Jet([a - b for a, b in zip(s.c, o.c)])

    def __rsub__(s, o):
        return Jet.const(o) - s

    def __neg__(s):
        return Jet([-a for a in s.c])

    def __mul__(s, o):
        if not isinstance(o, Jet):
            return Jet([a * o for a in s.c])
        r = [0j] * NM
        sc, oc = s.c, o.c
        for i, j, k in MULT:
            r[k] += sc[i] * oc[j]
        return Jet(r)

    __rmul__ = __mul__

    def d(s, mu):
        """Partial derivative with respect to x^mu."""
        r = [0j] * NM
        for k, n, kk in DERT[mu]:
            r[kk] += n * s.c[k]
        return Jet(r)

    def conj(s):
        return Jet([a.conjugate() for a in s.c])

    def val(s):
        return s.c[0]


def jrand(rng, c0, amp1, amp2, cplx=False):
    """Random jet: constant c0, random linear (size amp1) and quadratic (size amp2) coefficients."""
    j = Jet()
    j.c[0] = complex(c0)
    for k, e in enumerate(MONOS):
        if sum(e) == 0:
            continue
        a = amp1 if sum(e) == 1 else amp2
        re = rng.uniform(-a, a)
        im = rng.uniform(-a, a) if cplx else 0.0
        j.c[k] = complex(re, im)
    return j


def jm_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    out = []
    for i in range(n):
        row = []
        for j in range(p):
            acc = Jet()
            for k in range(m):
                acc = acc + A[i][k] * B[k][j]
            row.append(acc)
        out.append(row)
    return out


def jm_inv(A):
    """Inverse of a matrix of jets: A = A0 + N, A^-1 = sum_k (-A0^-1 N)^k A0^-1 (finite: N has no constant term)."""
    n = len(A)
    A0 = [[A[i][j].val() for j in range(n)] for i in range(n)]
    A0i = minv(A0)
    A0iJ = [[Jet.const(A0i[i][j]) for j in range(n)] for i in range(n)]
    N = [[A[i][j] - A0[i][j] for j in range(n)] for i in range(n)]
    X = jm_mul([[-x for x in r] for r in A0iJ], N)
    term = A0iJ
    total = A0iJ
    for _ in range(DEG):
        term = jm_mul(X, term)
        total = [[a + b for a, b in zip(r, s)] for r, s in zip(total, term)]
    return total


def jm_det(A):
    """Determinant of a 4 x 4 matrix of jets by the permutation sum."""
    tot = Jet()
    for p in itertools.permutations(range(4)):
        s = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]:
                    s = -s
        tot = tot + A[0][p[0]] * A[1][p[1]] * A[2][p[2]] * A[3][p[3]] * s
    return tot


def cm_jv(M, v):
    """Constant complex matrix times a vector of jets."""
    return [sum((v[k] * M[i][k] for k in range(len(v)) if M[i][k] != 0), Jet()) for i in range(len(M))]


def jmv(M, v):
    """Matrix of jets times a vector of jets."""
    return [sum((M[i][k] * v[k] for k in range(len(v))), Jet()) for i in range(len(M))]


# ------------------------------------------------------------------------------------------------------------
# 4. Geometry from a tetrad of jets
# ------------------------------------------------------------------------------------------------------------
def christoffel(g, gi):
    """Gam[nu][mu][lam] = Gamma^nu_(mu lam) = (1/2) g^(nu rho) (d_mu g_(rho lam) + d_lam g_(rho mu) - d_rho g_(mu lam))."""
    dg = [[[g[m][n].d(r) for n in range(4)] for m in range(4)] for r in range(4)]   # dg[r][m][n] = d_r g_mn
    return [[[sum((gi[nu][rho] * (dg[mu][rho][lam] + dg[lam][rho][mu] - dg[rho][mu][lam]) for rho in range(4)),
                  Jet()) * 0.5 for lam in range(4)] for mu in range(4)] for nu in range(4)]


def geometry(e):
    """From E^a_mu (e[a][mu], jets): inverse tetrad ei[mu][a] = E_a^mu, metric g, inverse gi, Christoffel symbols,
    Levi-Civita spin connection w[mu][a][b] = w_mu^a_b and the determinant det E = sqrt(-g)."""
    ei = jm_inv(e)
    g = [[sum((e[a][m] * e[a][n] * ETA[a] for a in range(4)), Jet()) for n in range(4)] for m in range(4)]
    gi = jm_inv(g)
    Gam = christoffel(g, gi)
    w = [[[None] * 4 for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for a in range(4):
            for b in range(4):
                acc = Jet()
                for nu in range(4):
                    inner = ei[nu][b].d(mu)
                    for lam in range(4):
                        inner = inner + Gam[nu][mu][lam] * ei[lam][b]
                    acc = acc + e[a][nu] * inner
                w[mu][a][b] = acc
    return ei, g, gi, Gam, w, jm_det(e)


def curvature(w):
    """R[mu][nu][a][b] = R_(mu nu)^a_b of the spin connection w (jets)."""
    R = [[[[None] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            for a in range(4):
                for b in range(4):
                    acc = w[nu][a][b].d(mu) - w[mu][a][b].d(nu)
                    for c in range(4):
                        acc = acc + w[mu][a][c] * w[nu][c][b] - w[nu][a][c] * w[mu][c][b]
                    R[mu][nu][a][b] = acc
    return R


def scalar_R(R, ei):
    """R = E_a^mu E_b^nu R_(mu nu)^(ab), with R_(mu nu)^(ab) = R_(mu nu)^a_c eta^(cb); value at x = 0."""
    tot = 0j
    for mu in range(4):
        for nu in range(4):
            for a in range(4):
                for b in range(4):
                    tot += ei[mu][a].val() * ei[nu][b].val() * R[mu][nu][a][b].val() * ETA[b]
    return tot


def ricci_LL(gi, Gam):
    """Landau-Lifshitz: R^rho_(sigma mu nu) = d_mu Gam^rho_(nu sigma) - d_nu Gam^rho_(mu sigma)
    + Gam^rho_(mu lam) Gam^lam_(nu sigma) - Gam^rho_(nu lam) Gam^lam_(mu sigma); R_(sigma nu) = R^rho_(sigma rho nu).
    Returns the Ricci tensor and the scalar, values at x = 0."""
    Ric = [[0j] * 4 for _ in range(4)]
    for s in range(4):
        for n in range(4):
            acc = 0j
            for r in range(4):
                term = Gam[r][n][s].d(r).val() - Gam[r][r][s].d(n).val()
                for l in range(4):
                    term += Gam[r][r][l].val() * Gam[l][n][s].val() - Gam[r][n][l].val() * Gam[l][r][s].val()
                acc += term
            Ric[s][n] = acc
    Rs = sum(gi[s][n].val() * Ric[s][n] for s in range(4) for n in range(4))
    return Ric, Rs


def rand_tetrad(rng, amp0=0.25, amp1=0.3, amp2=0.3):
    """A random tetrad E^a_mu = delta + random constant + linear + quadratic terms (invertible at x = 0)."""
    return [[jrand(rng, (1.0 if a == m else 0.0) + rng.uniform(-amp0, amp0), amp1, amp2) for m in range(4)]
            for a in range(4)]


def spin_matrix(wmu):
    """(1/4) w_(mu ab) gamma^(ab) as a 4 x 4 matrix of jets, from w_mu^a_b (w_(mu ab) = eta_aa w_mu^a_b)."""
    M = [[Jet() for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            coef = wmu[a][b] * (ETA[a] * 0.25)
            for i in range(4):
                for j in range(4):
                    if G2[a][b][i][j] != 0:
                        M[i][j] = M[i][j] + coef * G2[a][b][i][j]
    return M


def add_contortion(w, e, K):
    """w_mu^a_b + E^c_mu K_c^a_b for a frame-constant contortion K[c][a][b] = K_c^a_b."""
    return [[[w[mu][a][b] + sum((e[c][mu] * K[c][a][b] for c in range(4)), Jet()) for b in range(4)]
             for a in range(4)] for mu in range(4)]


def rand_spinor_jet(rng):
    return [jrand(rng, complex(rng.uniform(-1, 1), rng.uniform(-1, 1)), 0.8, 0.6, cplx=True) for _ in range(4)]


def jbar_dot(phi, M, chi):
    """phibar M chi for spinors of jets: phi^dagger gamma^0 M chi (a jet)."""
    G0M = mmul(GAM[0], M)
    tot = Jet()
    for i in range(4):
        for j in range(4):
            if G0M[i][j] != 0:
                tot = tot + phi[i].conj() * chi[j] * G0M[i][j]
    return tot


def cov_spinor(psi, w, Z=None, gq=0.0):
    """D_mu psi = d_mu psi + (1/4) w_(mu ab) gamma^(ab) psi + i g q Z_mu psi, for each mu (lists of jets)."""
    out = []
    for mu in range(4):
        v = jmv(spin_matrix(w[mu]), psi)
        r = [psi[i].d(mu) + v[i] for i in range(4)]
        if Z is not None:
            r = [r[i] + Z[mu] * psi[i] * (1j * gq) for i in range(4)]
        out.append(r)
    return out


# ------------------------------------------------------------------------------------------------------------
# 5. Contortions: the 24 independent components K_(c ab), a < b
# ------------------------------------------------------------------------------------------------------------
def kidx():
    return [(c, a, b) for c in range(4) for a in range(4) for b in range(a + 1, 4)]


def K_from_vec(vec):
    """K_c^a_b (array [c][a][b]) from the 24 components K_(c ab), a < b (all indices lower)."""
    K = [[[0.0] * 4 for _ in range(4)] for _ in range(4)]
    for (c, a, b), v in zip(kidx(), vec):
        K[c][a][b] = ETA[a] * v
        K[c][b][a] = ETA[b] * (-v)
    return K


def K_axial(avec):
    """Totally antisymmetric contortion K_(cab) = eps_(cabd) a^d, returned as K_c^a_b."""
    return [[[ETA[a] * sum(eps_low(c, a, b, d) * avec[d] for d in range(4)) for b in range(4)] for a in range(4)]
            for c in range(4)]


def anti_part(K):
    """Totally antisymmetric part of K_(cab) (lowered middle index), returned as K_c^a_b."""
    low = [[[K[c][a][b] * ETA[a] for b in range(4)] for a in range(4)] for c in range(4)]
    out = [[[0.0] * 4 for _ in range(4)] for _ in range(4)]
    perms = (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((1, 0, 2), -1), ((0, 2, 1), -1), ((2, 1, 0), -1))
    for c in range(4):
        for a in range(4):
            for b in range(4):
                t = (c, a, b)
                acc = sum(s * low[t[p[0]]][t[p[1]]][t[p[2]]] for p, s in perms)
                out[c][a][b] = ETA[a] * acc / 6.0
    return out


def QK(K):
    """Q(K) = K_a^a_c K_b^(cb) - K_b^a_c K_a^(cb) (frame indices; K_c^a_b with c the direction)."""
    tot = 0.0
    for a in range(4):
        for b in range(4):
            for c in range(4):
                tot += K[a][a][c] * K[b][c][b] * ETA[b]
                tot -= K[b][a][c] * K[a][c][b] * ETA[b]
    return tot


def dirac_K_coupling(psi, K):
    """Change of the symmetrized Dirac Lagrangian (i/2)(psibar gamma^c nabla_c psi - (nabla_c psi)bar gamma^c psi)
    produced by a real contortion K in a flat frame: (i/2) psibar (gamma^c M_c + M_c gamma^c) psi with
    M_c = (1/4) K_(c ab) gamma^(ab), because (M_c psi)bar = -psibar M_c."""
    tot = 0j
    for c in range(4):
        M = mzero()
        for a in range(4):
            for b in range(4):
                if a != b:
                    M = madd(M, msc(G2[a][b], 0.25 * K[c][a][b] * ETA[a]))
        tot += 0.5j * (bil(psi, mmul(GAM[c], M), psi) + bil(psi, mmul(M, GAM[c]), psi))
    return tot


# ------------------------------------------------------------------------------------------------------------
# GC01: Lorentz generators
# ------------------------------------------------------------------------------------------------------------
def cp01():
    rng = random.Random(501)
    cl = max(mmax(msub(acomm(GAM[a], GAM[b]), msc(ID4, 2 * (ETA[a] if a == b else 0)))) for a in range(4) for b in range(4))
    gch_ok = mmax(msub(GCH, [[(-1 if i < 2 else 1) if i == j else 0 for j in range(4)] for i in range(4)]))
    # [gamma^ab, gamma^c] = 2 (eta^bc gamma^a - eta^ac gamma^b)
    r1 = 0.0
    for a in range(4):
        for b in range(4):
            for c in range(4):
                rhs = msub(msc(GAM[a], 2 * (ETA[b] if b == c else 0)), msc(GAM[b], 2 * (ETA[a] if a == c else 0)))
                r1 = max(r1, mmax(msub(comm(G2[a][b], GAM[c]), rhs)))
    # S = exp((1/4) th_(ab) gamma^(ab)) with random real th_(ab) = -th_(ba) (lower indices)
    th = [[0.0] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(a + 1, 4):
            v = rng.uniform(-0.8, 0.8)
            th[a][b], th[b][a] = v, -v
    Sgen = mzero()
    for a in range(4):
        for b in range(4):
            Sgen = madd(Sgen, msc(G2[a][b], 0.25 * th[a][b]))
    S = mexp(Sgen)
    Si = minv(S)
    Th = [[complex(ETA[a] * th[a][b]) for b in range(4)] for a in range(4)]     # Th^a_b = eta^aa th_(ab)
    Lam = mexp(Th)
    LamW = mexp(msc(Th, -1))
    rL, rLwrong = 0.0, 0.0
    for a in range(4):
        lhs = mmul(mmul(Si, GAM[a]), S)
        rL = max(rL, mmax(msub(lhs, madd(*[msc(GAM[b], Lam[a][b]) for b in range(4)]))))
        rLwrong = max(rLwrong, mmax(msub(lhs, madd(*[msc(GAM[b], LamW[a][b]) for b in range(4)]))))
    lor = max(abs(sum(Lam[c][a] * ETA[c] * Lam[c][b] for c in range(4)) - (ETA[a] if a == b else 0))
              for a in range(4) for b in range(4))
    rch = max(mmax(comm(G2[a][b], GCH)) for a in range(4) for b in range(4))
    rpair = max(mmax(msub(mmul(mmul(mT(S), SING), S), SING)), mmax(msub(mmul(mmul(mT(S), CM), S), CM)))
    ok = (cl < 1e-14 and gch_ok < 1e-14 and r1 < 1e-14 and rL < 1e-12 and rLwrong > 1e-3 and lor < 1e-12
          and rch < 1e-14 and rpair < 1e-12)
    check("GC01", ok,
          f"Lorentz generators: Clifford relation (residual {cl:.1e}), gch = diag(-1,-1,1,1) ({gch_ok:.1e}); "
          f"[gamma^ab, gamma^c] = 2(eta^bc gamma^a - eta^ac gamma^b) ({r1:.1e}); for random th_ab, S = exp((1/4) th_ab gamma^ab) "
          f"gives S^-1 gamma^a S = Lambda^a_b gamma^b with Lambda = exp(Th), Th^a_b = th^a_b (residual {rL:.1e}; with "
          f"exp(-Th) {rLwrong:.3f}), Lambda is a Lorentz matrix ({lor:.1e}); [gamma^ab, gch] = 0 ({rch:.1e}), so the chiral "
          f"phases of the torus cg commute with SL(2,C); S^T Sing S = Sing and S^T C S = C ({rpair:.1e})")


# ------------------------------------------------------------------------------------------------------------
# GC02: dictionary to Lord's notation (constant Dirac matrices)
# ------------------------------------------------------------------------------------------------------------
def cp02():
    rng = random.Random(502)
    ggr = 0.73
    om = [[[0.0] * 4 for _ in range(4)] for _ in range(4)]       # Lord's omega_(abc), skew in (b, c)
    for a in range(4):
        for b in range(4):
            for c in range(b + 1, 4):
                v = rng.uniform(-1, 1)
                om[a][b][c], om[a][c][b] = v, -v
    psi = rand_spinor(rng)
    dpsi = rand_spinor(rng)
    worst, worst_vec, worst_419 = 0.0, 0.0, 0.0
    for a in range(4):
        Om = mzero()
        Ws = mzero()
        for b in range(4):
            for c in range(4):
                Om = madd(Om, msc(G2[b][c], 0.25 * ggr * om[a][b][c]))        # Omega^sp_a = (1/4) g omega_abc gamma^bc
                Ws = madd(Ws, msc(G2[b][c], 0.25 * (-ggr * om[a][b][c])))     # (1/4) w_abc gamma^bc, w = -g omega
        lord = [x - y for x, y in zip(dpsi, mvec(Om, psi))]
        std = [x + y for x, y in zip(dpsi, mvec(Ws, psi))]
        worst = max(worst, max(abs(x - y) for x, y in zip(lord, std)))
        v = [rng.uniform(-1, 1) for _ in range(4)]
        for b in range(4):
            lordv = sum(ggr * om[a][e][b] * ETA[b] * v[e] for e in range(4))      # Xi_ea^b v^e = g omega_ae^b v^e
            stdv = sum(ETA[b] * (-ggr * om[a][b][e]) * v[e] for e in range(4))    # w_a^b_e v^e
            worst_vec = max(worst_vec, abs(lordv - stdv))
            Xi = [ggr * om[a][b][e] * ETA[e] for e in range(4)]                  # Xi_ba^e = g omega_ab^e
            res = msub(msc(comm(Om, GAML[b]), -1), madd(*[msc(GAML[e], Xi[e]) for e in range(4)]))
            worst_419 = max(worst_419, mmax(res))
    ok = worst < 1e-13 and worst_vec < 1e-13 and worst_419 < 1e-13
    check("GC02", ok,
          f"dictionary (g_gr = 0.73, random omega_abc, constant Dirac matrices): Lord's D_a psi = d_a psi - (1/4) g omega_abc "
          f"gamma^bc psi equals nabla_a psi = d_a psi + (1/4) w_abc gamma^bc psi with w_abc = -g omega_abc (residual "
          f"{worst:.1e}); Lord's D_a v^b = d_a v^b + Xi_ea^b v^e with (4.20) Xi_ba^e = g omega_ab^e equals nabla_a v^b = "
          f"d_a v^b + w_a^b_e v^e ({worst_vec:.1e}); (4.19) holds ({worst_419:.1e})")


# ------------------------------------------------------------------------------------------------------------
# GC03: covariance of the full covariant derivative
# ------------------------------------------------------------------------------------------------------------
def cp03():
    rng = random.Random(503)
    gens = [G2[a][b] for a in range(4) for b in range(a + 1, 4)]               # generators gamma^ab, a < b
    th0 = [rng.uniform(-0.7, 0.7) for _ in gens]
    th1 = [[rng.uniform(-0.7, 0.7) for _ in range(4)] for _ in gens]            # d_mu theta_k at the point
    facs = [mexp(msc(Gk, t)) for Gk, t in zip(gens, th0)]
    S = meye()
    for f in facs:
        S = mmul(S, f)
    dS = []                                                                      # d_mu S by the product rule
    for mu in range(4):
        tot = mzero()
        for k in range(len(gens)):
            pre, suf = meye(), meye()
            for f in facs[:k]:
                pre = mmul(pre, f)
            for f in facs[k + 1:]:
                suf = mmul(suf, f)
            tot = madd(tot, mmul(mmul(pre, msc(mmul(gens[k], facs[k]), th1[k][mu])), suf))
        dS.append(tot)
    Si = minv(S)
    Lam = [[mtr(mmul(mmul(mmul(Si, GAM[a]), S), GAML[b])) / 4 for b in range(4)] for a in range(4)]
    psi = rand_spinor(rng)
    dpsi = [rand_spinor(rng) for _ in range(4)]
    W = []
    for mu in range(4):
        M = mzero()
        for a in range(4):
            for b in range(a + 1, 4):
                M = madd(M, msc(G2[a][b], rng.uniform(-1, 1) * 0.5))
        W.append(M)
    AL = [rng.uniform(-1, 1) for _ in range(4)]           # gauge field of the left-handed phase
    AR = [rng.uniform(-1, 1) for _ in range(4)]           # gauge field of the right-handed phase
    alL, alR = rng.uniform(-1, 1), rng.uniform(-1, 1)
    dalL = [rng.uniform(-1, 1) for _ in range(4)]
    dalR = [rng.uniform(-1, 1) for _ in range(4)]
    E = [[(1.0 if a == m else 0.0) + rng.uniform(-0.3, 0.3) for m in range(4)] for a in range(4)]  # E^a_mu
    Ei = minv([[complex(x) for x in r] for r in E])                                                # E_a^mu = Ei[mu][a]

    def Dpsi(psi_, dpsi_, W_, AL_, AR_):
        out = []
        for mu in range(4):
            v = [x + y for x, y in zip(dpsi_[mu], mvec(W_[mu], psi_))]
            v = [x + y for x, y in zip(v, mvec(madd(msc(PL, I * AL_[mu]), msc(PR, I * AR_[mu])), psi_))]
            out.append(v)
        return out

    def kin(psi_, D_, Ei_):
        """psibar gamma^mu D_mu psi with gamma^mu = E_a^mu gamma^a."""
        tot = 0j
        for mu in range(4):
            Gmu = madd(*[msc(GAM[a], Ei_[mu][a]) for a in range(4)])
            tot += vdot(bar(psi_), mvec(Gmu, D_[mu]))
        return tot

    D0 = Dpsi(psi, dpsi, W, AL, AR)
    Uph = madd(msc(PL, cmath.exp(-I * alL)), msc(PR, cmath.exp(-I * alR)))
    U = mmul(Uph, S)
    dU = [madd(mmul(madd(msc(PL, -I * dalL[mu] * cmath.exp(-I * alL)), msc(PR, -I * dalR[mu] * cmath.exp(-I * alR))), S),
               mmul(Uph, dS[mu])) for mu in range(4)]
    psi2 = mvec(U, psi)
    dpsi2 = [[x + y for x, y in zip(mvec(dU[mu], psi), mvec(U, dpsi[mu]))] for mu in range(4)]
    W2 = [msub(mmul(mmul(S, W[mu]), Si), mmul(dS[mu], Si)) for mu in range(4)]   # w' = S w S^-1 - (dS) S^-1
    AL2 = [AL[mu] + dalL[mu] for mu in range(4)]
    AR2 = [AR[mu] + dalR[mu] for mu in range(4)]
    D2 = Dpsi(psi2, dpsi2, W2, AL2, AR2)
    rcov = max(abs(x - y) for mu in range(4) for x, y in zip(D2[mu], mvec(U, D0[mu])))
    W2w = [madd(mmul(mmul(S, W[mu]), Si), mmul(dS[mu], Si)) for mu in range(4)]
    D2w = Dpsi(psi2, dpsi2, W2w, AL2, AR2)
    rwrong = max(abs(x - y) for mu in range(4) for x, y in zip(D2w[mu], mvec(U, D0[mu])))
    # the tetrad transforms as E'^a_mu = Lambda^a_b E^b_mu, i.e. E'_a^mu = E_b^mu (Lambda^-1)^b_a
    Lami = minv(Lam)
    Ei2 = [[sum(Ei[mu][b] * Lami[b][a] for b in range(4)) for a in range(4)] for mu in range(4)]
    k1 = kin(psi, D0, Ei)
    rkin = abs(kin(psi2, D2, Ei2) - k1)
    m1 = vdot(bar(psi), psi)
    rmass_axial = abs(vdot(bar(psi2), psi2) - m1)
    Uv = mmul(msc(ID4, cmath.exp(-I * 0.37)), S)
    rmass_vec = abs(vdot(bar(mvec(Uv, psi)), mvec(Uv, psi)) - m1)
    # change of coordinates at the point: d'_mu = (J^-1)^nu_mu d_nu, E'_a^mu = J^mu_nu E_a^nu
    Jm = [[(1.0 if a == b else 0.0) + rng.uniform(-0.4, 0.4) for b in range(4)] for a in range(4)]
    Jmi = minv([[complex(x) for x in r] for r in Jm])
    D0c = [[sum(Jmi[nu][mu] * D0[nu][i] for nu in range(4)) for i in range(4)] for mu in range(4)]
    Eic = [[sum(Jm[mu][nu] * Ei[nu][a] for nu in range(4)) for a in range(4)] for mu in range(4)]
    rdiff = abs(kin(psi, D0c, Eic) - k1)
    ok = rcov < 1e-12 and rwrong > 1e-3 and rkin < 1e-12 and rmass_axial > 1e-3 and rmass_vec < 1e-12 and rdiff < 1e-12
    check("GC03", ok,
          f"covariance at a point (random S(x), the product of six exponentials of the generators gamma^ab, random left and "
          f"right phases of the torus cg, random fields): with w' = S w S^-1 - (dS) S^-1 and A'_L,R = A_L,R + d alpha_L,R, "
          f"D'(U psi) = U D psi for U = (e^(-i alpha_L) PL + e^(-i alpha_R) PR) S (residual {rcov:.1e}; with +(dS) S^-1 "
          f"{rwrong:.3f}); psibar gamma^mu D_mu psi with gamma^mu = E_a^mu gamma^a is invariant when the tetrad transforms as "
          f"E'^a_mu = Lambda^a_b E^b_mu ({rkin:.1e}) and under a change of coordinates ({rdiff:.1e}); psibar psi is invariant "
          f"under S and a vector phase ({rmass_vec:.1e}) but not under an axial phase ({rmass_axial:.3f})")
    # GC03b: pure gauge on flat M31, Omega_mu = -(d_mu S) S^-1 for D = d + Omega; jets of degree 2
    rngj = random.Random(5031)
    thj = [jrand(rngj, rngj.uniform(-0.6, 0.6), 0.5, 0.4) for _ in gens]

    def jexpG(Gk, th):
        """exp(theta(x) G) = exp(theta0 G) exp(dtheta(x) G), the second a finite sum on jets."""
        th0_ = th.val()
        dth = th - th0_
        E0 = mexp(msc(Gk, th0_))
        acc = [[Jet.const(1.0 if i == j else 0.0) for j in range(4)] for i in range(4)]
        term = [[Jet.const(1.0 if i == j else 0.0) for j in range(4)] for i in range(4)]
        for n in range(1, DEG + 1):
            term = jm_mul(term, [[dth * (Gk[i][j] / n) for j in range(4)] for i in range(4)])
            acc = [[a + b for a, b in zip(r, s)] for r, s in zip(acc, term)]
        return jm_mul([[Jet.const(E0[i][j]) for j in range(4)] for i in range(4)], acc)

    Sj = [[Jet.const(1.0 if i == j else 0.0) for j in range(4)] for i in range(4)]
    for Gk, th in zip(gens, thj):
        Sj = jm_mul(Sj, jexpG(Gk, th))
    Sji = jm_inv(Sj)
    Om = [jm_mul([[-Sj[i][j].d(mu) for j in range(4)] for i in range(4)], Sji) for mu in range(4)]
    Fmax, Omax = 0.0, 0.0
    for mu in range(4):
        for nu in range(4):
            Fm = jm_mul(Om[mu], Om[nu])
            Fn = jm_mul(Om[nu], Om[mu])
            for i in range(4):
                for j in range(4):
                    F = Om[nu][i][j].d(mu) - Om[mu][i][j].d(nu) + Fm[i][j] - Fn[i][j]
                    Fmax = max(Fmax, abs(F.val()))
                    Omax = max(Omax, abs(Om[mu][i][j].d(nu).val()))
    check("GC03b", Fmax < 1e-12 and Omax > 1e-2,
          f"on flat M31 a pure-gauge spinor connection Omega_mu = -(d_mu S) S^-1 (S(x) a random field of SL(2,C), jets of "
          f"degree 2) has zero curvature d_mu Omega_nu - d_nu Omega_mu + [Omega_mu, Omega_nu] (residual {Fmax:.1e}, while the "
          f"derivatives of Omega reach {Omax:.3f})")


# ------------------------------------------------------------------------------------------------------------
# GC04: divergence of the current
# ------------------------------------------------------------------------------------------------------------
def cp04():
    rng = random.Random(504)
    e = rand_tetrad(rng)
    ei, g, gi, Gam, w, det = geometry(e)
    psi = rand_spinor_jet(rng)
    Ja = [jbar_dot(psi, GAM[a], psi) for a in range(4)]
    Jmu = [sum((ei[mu][a] * Ja[a] for a in range(4)), Jet()) for mu in range(4)]
    div = sum(((det * Jmu[mu]).d(mu) for mu in range(4)), Jet()).val() / det.val()
    p0 = [x.val() for x in psi]

    def rhs_of(wc):
        """psibar gamma^mu nabla_mu psi + (nabla_mu psi)bar gamma^mu psi at x = 0 for the connection wc."""
        Dp = cov_spinor(psi, wc)
        tot = 0j
        for mu in range(4):
            Gmu = [[sum(ei[mu][a].val() * GAM[a][i][j] for a in range(4)) for j in range(4)] for i in range(4)]
            d0 = [x.val() for x in Dp[mu]]
            tot += vdot(bar(p0), mvec(Gmu, d0)) + vdot(bar(d0), mvec(Gmu, p0))
        return tot

    rhs = rhs_of(w)
    r_lc = abs(div - rhs)
    K = K_from_vec([rng.uniform(-1, 1) for _ in range(24)])
    dK = rhs_of(add_contortion(w, e, K)) - rhs
    Jv = [Ja[a].val() for a in range(4)]
    t = [sum(K[c][c][a] for c in range(4)) for a in range(4)]        # t_a = K_c^c_a, the trace of the contortion
    tJ = sum(t[a] * Jv[a] for a in range(4))
    r_plus, r_minus = abs(dK - tJ), abs(dK + tJ)
    Kax = K_axial([rng.uniform(-1, 1) for _ in range(4)])
    r_anti = abs(rhs_of(add_contortion(w, e, Kax)) - rhs)
    ok = r_lc < 1e-10 and r_plus < 1e-10 and r_minus > 1e-3 and r_anti < 1e-10
    check("GC04", ok,
          f"current in a curved space-time (random tetrad and spinor, jets of degree 2): (1/e) d_mu (e psibar gamma^mu psi) = "
          f"psibar gamma^mu nabla_mu psi + (nabla_mu psi)bar gamma^mu psi for the Levi-Civita connection (residual {r_lc:.1e}); "
          f"when a contortion K is added to the connection the right side grows by t_a J^a with t_a = K_c^c_a, the trace of "
          f"the contortion (residual {r_plus:.1e}; with the opposite sign {r_minus:.3f}), and a totally antisymmetric "
          f"contortion leaves it unchanged ({r_anti:.1e})")


# ------------------------------------------------------------------------------------------------------------
# GC05: curvature conventions and the square of the Dirac operator
# ------------------------------------------------------------------------------------------------------------
def cp05():
    rng = random.Random(505)
    e = rand_tetrad(rng)
    ei, g, gi, Gam, w, det = geometry(e)
    Rw = scalar_R(curvature(w), ei)
    Ric, RLL = ricci_LL(gi, Gam)
    r_conv = abs(Rw - RLL)
    check("GC05a", r_conv < 1e-10 and abs(RLL) > 1e-2,
          f"curvature conventions (random tetrad): R = E_a^mu E_b^nu R_(mu nu)^(ab) of the Levi-Civita spin connection equals "
          f"the scalar of Landau and Lifshitz from the Christoffel symbols, R = {RLL.real:.6f} (residual {r_conv:.1e})")
    psi = rand_spinor_jet(rng)
    Z = [jrand(rng, rng.uniform(-1, 1), 0.7, 0.5) for _ in range(4)]
    gq = 0.61 * 2                       # g_zeta q with q = 2
    Dp = cov_spinor(psi, w, Z, gq)
    phi = [Jet() for _ in range(4)]     # phi = gamma^nu D_nu psi
    for nu in range(4):
        for a in range(4):
            v = cm_jv(GAM[a], Dp[nu])
            phi = [phi[i] + ei[nu][a] * v[i] for i in range(4)]
    Dphi = cov_spinor(phi, w, Z, gq)
    lhs = [0j] * 4                      # (i gamma.D)^2 psi = - gamma^mu D_mu phi
    for mu in range(4):
        for a in range(4):
            v = mvec(GAM[a], [x.val() for x in Dphi[mu]])
            lhs = [lhs[i] - ei[mu][a].val() * v[i] for i in range(4)]
    box = [0j] * 4                      # g^(mu nu) (d_mu D_nu psi + Omega_mu D_nu psi + i g q Z_mu D_nu psi - Gamma^lam_(mu nu) D_lam psi)
    for mu in range(4):
        Om0 = [[x.val() for x in r] for r in spin_matrix(w[mu])]
        for nu in range(4):
            gmn = gi[mu][nu].val()
            t = [Dp[nu][i].d(mu).val() for i in range(4)]
            v = mvec(Om0, [x.val() for x in Dp[nu]])
            t = [t[i] + v[i] + 1j * gq * Z[mu].val() * Dp[nu][i].val() for i in range(4)]
            for lam in range(4):
                t = [t[i] - Gam[lam][mu][nu].val() * Dp[lam][i].val() for i in range(4)]
            box = [box[i] + gmn * t[i] for i in range(4)]
    p0 = [x.val() for x in psi]
    Zf = [[Z[nu].d(mu).val() - Z[mu].d(nu).val() for nu in range(4)] for mu in range(4)]   # Z_(mu nu)
    gmunu = mzero()
    for mu in range(4):
        for nu in range(4):
            for a in range(4):
                for b in range(4):
                    gmunu = madd(gmunu, msc(G2[a][b], ei[mu][a].val() * ei[nu][b].val() * Zf[mu][nu]))
    zterm = mvec(gmunu, p0)
    res = {}
    for sR in (1, -1):
        for sZ in (1, -1):
            rhs = [-box[i] + sR * RLL / 4 * p0[i] - sZ * 1j * gq / 2 * zterm[i] for i in range(4)]
            res[(sR, sZ)] = max(abs(x - y) for x, y in zip(lhs, rhs))
    good = res[(1, 1)]
    bad = min(v for k, v in res.items() if k != (1, 1))
    check("GC05b", good < 1e-9 and bad > 1e-3,
          f"square of the Dirac operator (random tetrad, spinor and zeugon field, g q = 1.22): (i gamma^mu D_mu)^2 psi = "
          f"[-g^(mu nu) D_mu D_nu + R/4 - (i g q/2) gamma^(mu nu) Z_(mu nu)] psi with the scalar R of Landau and Lifshitz "
          f"(residual {good:.1e}; the other three sign choices leave at least {bad:.3f})")


# ------------------------------------------------------------------------------------------------------------
# GC06: Einstein-Cartan connection, contortion, Hehl-Datta interaction
# ------------------------------------------------------------------------------------------------------------
def solve_real(A, b):
    """Solve A x = b for a real square system by Gauss-Jordan elimination."""
    n = len(b)
    M = [list(map(float, r)) + [float(v)] for r, v in zip(A, b)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[r][n] for r in range(n)]


def det_frac(A):
    """Exact determinant of a matrix of Fractions."""
    n = len(A)
    M = [list(r) for r in A]
    d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            if M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return d


def cp06():
    rng = random.Random(506)
    # (a) the curvature identity for a random tetrad and a frame-constant general contortion
    e = rand_tetrad(rng)
    ei, g, gi, Gam, w, det = geometry(e)
    R0 = scalar_R(curvature(w), ei)
    K = K_from_vec([rng.uniform(-1, 1) for _ in range(24)])
    RK = scalar_R(curvature(add_contortion(w, e, K)), ei)
    Vmu = [sum((ei[mu][a] * (K[b][a][b] * ETA[b]) for a in range(4) for b in range(4)), Jet()) for mu in range(4)]
    divV = sum(((det * Vmu[mu]).d(mu) for mu in range(4)), Jet()).val() / det.val()
    q = QK(K)
    ra = abs(RK - R0 - 2 * divV - q)
    rb_without = abs(RK - R0 - q)
    check("GC06a", ra < 1e-9 and rb_without > 1e-3,
          f"Einstein-Cartan curvature (random tetrad, random frame-constant contortion with all 24 components): "
          f"R(w + K) = R(w) + (2/e) d_mu(e E_a^mu K_b^(ab)) + K_a^a_c K_b^(cb) - K_b^a_c K_a^(cb) (residual {ra:.1e}; "
          f"without the divergence {rb_without:.3f})")
    # (b) quadratic form, coupling, stationary point
    n = 24
    basis = [[1.0 if i == j else 0.0 for i in range(n)] for j in range(n)]
    qb = [QK(K_from_vec(basis[i])) for i in range(n)]
    B = [[0.5 * (QK(K_from_vec([x + y for x, y in zip(basis[i], basis[j])])) - qb[i] - qb[j]) for j in range(n)]
         for i in range(n)]
    dB = det_frac([[Fr(B[i][j]).limit_denominator(8) for j in range(n)] for i in range(n)])
    a_ = [rng.uniform(-1, 1) for _ in range(4)]
    Kax = K_axial(a_)
    aa_dot = sum(ETA[d] * a_[d] ** 2 for d in range(4))
    sQ = QK(Kax) / aa_dot
    psi1, psi2 = rand_spinor(rng), rand_spinor(rng)
    J5 = [(bil(psi1, mmul(GAM[d], GCH), psi1) + bil(psi2, mmul(GAM[d], GCH), psi2)).real for d in range(4)]
    a_dot_J5 = sum(ETA[d] * a_[d] * J5[d] for d in range(4))
    c1 = (dirac_K_coupling(psi1, Kax) + dirac_K_coupling(psi2, Kax)) / a_dot_J5
    KA = anti_part(K)
    Kr = [[[K[c][a][b] - KA[c][a][b] for b in range(4)] for a in range(4)] for c in range(4)]
    dL_rest = abs(dirac_K_coupling(psi1, Kr) + dirac_K_coupling(psi2, Kr))
    kap = 0.37
    bcomp = [dirac_K_coupling(psi1, K_from_vec(basis[i])) + dirac_K_coupling(psi2, K_from_vec(basis[i])) for i in range(n)]
    bimag = max(abs(x.imag) for x in bcomp)
    bvec = [x.real for x in bcomp]
    sol = solve_real(B, bvec)                       # B^-1 b; the Lagrangian -Q(K)/(2 kappa) + b.K is stationary at kappa B^-1 b
    Lstar = 0.5 * kap * sum(x * y for x, y in zip(bvec, sol))
    J5sq = sum(ETA[d] * J5[d] ** 2 for d in range(4))
    coef = Lstar / (kap * J5sq)
    Kst = K_from_vec([kap * x for x in sol])
    KstA = anti_part(Kst)
    Kst_rest = max(abs(Kst[c][a][b] - KstA[c][a][b]) for c in range(4) for a in range(4) for b in range(4))
    Kpred = K_axial([kap * c1.real / 6.0 * J5[d] for d in range(4)])     # K*_cab = (kappa c1/6) eps_cabd J5^d
    rK = max(abs(Kst[c][a][b] - Kpred[c][a][b]) for c in range(4) for a in range(4) for b in range(4))
    Ksize = max(abs(Kst[c][a][b]) for c in range(4) for a in range(4) for b in range(4))
    ok = (abs(sQ - 6) < 1e-12 and abs(c1.imag) < 1e-12 and abs(abs(c1.real) - 1.5) < 1e-12 and dL_rest < 1e-12
          and bimag < 1e-12 and abs(coef - 3 / 16) < 1e-12 and dB != 0 and Kst_rest < 1e-12 and rK < 1e-12 and Ksize > 1e-3)
    check("GC06b", ok,
          f"elimination of the contortion (Lagrangian -R(w+K)/(2 kappa) + symmetrized Dirac Lagrangian of two random spinors, "
          f"kappa = 0.37): the quadratic form Q on the 24 components is non-degenerate (exact determinant {dB}); for "
          f"K_(cab) = eps_(cabd) a^d, Q = {sQ:.12f} a.a and the Dirac term is c1 a.J5 with c1 = {c1.real:+.12f}; a contortion "
          f"without totally antisymmetric part does not couple (|dL| = {dL_rest:.1e}); the stationary contortion is "
          f"K*_(cab) = (kappa c1/6) eps_(cabd) J5^d (residual {rK:.1e}, size {Ksize:.3f}, other parts {Kst_rest:.1e}), and the "
          f"remaining interaction is L_HD = {coef:.12f} kappa J5.J5 = +(3/16) kappa J5.J5, J5^a = sum_j psibar_j gamma^a gch psi_j")


# ------------------------------------------------------------------------------------------------------------
# GC07: Fierz form in the particle-particle channels (exact Gaussian rationals)
# ------------------------------------------------------------------------------------------------------------
class G:
    """A Gaussian rational a + i b with a, b Fractions."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o): return G(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return G(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return G(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    def __neg__(s): return G(-s.a, -s.b)
    def conj(s): return G(s.a, -s.b)
    def iszero(s): return s.a == 0 and s.b == 0
    def __eq__(s, o): return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def __repr__(s): return f"{s.a}" if s.b == 0 else (f"{s.b}i" if s.a == 0 else f"{s.a}+{s.b}i")


GZ, GO = G(0), G(1)


def gmm(A, B):
    n = len(A)
    return [[sum((A[i][k] * B[k][j] for k in range(n)), G()) for j in range(n)] for i in range(n)]


def gT(A): return [list(r) for r in zip(*A)]
def gH(A): return [[x.conj() for x in r] for r in gT(A)]
def gsc(A, z): return [[x * z for x in r] for r in A]
def gad(A, B): return [[x + y for x, y in zip(r, s)] for r, s in zip(A, B)]


def tog(M):
    """Exact Gaussian rationals from a float matrix whose entries are 0, +-1, +-i."""
    return [[G(Fr(x.real).limit_denominator(4), Fr(x.imag).limit_denominator(4)) for x in r] for r in M]


def cp07():
    g = [tog(GAM[m]) for m in range(4)]
    Idg = [[GO if i == j else GZ for j in range(4)] for i in range(4)]
    gch = tog(GCH)
    Cm = tog(CM)
    gam = [Idg, gch] + g + [gmm(g[m], gch) for m in range(4)]
    for m in range(4):
        for n in range(m + 1, 4):
            gam.append(gsc(gad(gmm(g[m], g[n]), gsc(gmm(g[n], g[m]), -GO)), G(0, Fr(1, 2))))
    names = ["C", "C gch"] + [f"C g{m}" for m in range(4)] + [f"C g{m} gch" for m in range(4)] + \
            [f"C s{m}{n}" for m in range(4) for n in range(m + 1, 4)]
    Q = [gmm(Cm, x) for x in gam]                               # pair matrices Q_X = C Gamma_X
    P = [gmm(gmm(g[0], gH(q)), gT(g[0])) for q in Q]            # conjugate pair matrices P_Y = gamma^0 Q_Y^dagger gamma^0T
    # orthogonality: tr(Q_X^dagger Q_X') = 4 delta, tr(P_Y^dagger P_Y') = 4 delta (exact)
    gram_ok = True
    for x in range(16):
        for y in range(16):
            tq = sum((Q[x][i][j].conj() * Q[y][i][j] for i in range(4) for j in range(4)), G())
            tp = sum((P[x][i][j].conj() * P[y][i][j] for i in range(4) for j in range(4)), G())
            want = G(4) if x == y else GZ
            gram_ok = gram_ok and tq == want and tp == want
    nzP = [[(c, a) for c in range(4) for a in range(4) if not P[y][c][a].iszero()] for y in range(16)]
    nzQ = [[(b, d) for b in range(4) for d in range(4) if not Q[x][b][d].iszero()] for x in range(16)]
    gA = [gmm(g[m], gch) for m in range(4)]
    eta = ETA

    def Tfun(Ms, antisym):
        """T_abcd = sum_m eta_mm Ms[m]_ab Ms[m]_cd, or for one Grassmann field its part (1/2)(T_abcd - T_adcb)."""
        def T(a, b, c, d):
            v = G()
            for m in range(4):
                if antisym:
                    v = v + (Ms[m][a][b] * Ms[m][c][d] - Ms[m][a][d] * Ms[m][c][b]) * G(Fr(eta[m], 2))
                else:
                    v = v + Ms[m][a][b] * Ms[m][c][d] * G(eta[m])
            return v
        return T

    def expand(T):
        """Coefficients s[Y][X] of T_abcd = sum s[Y][X] P_Y[c][a] Q_X[b][d], by orthogonal projection, and the exact
        reconstruction test over all 256 index tuples."""
        s = [[sum((P[y][c][a].conj() * Q[x][b][d].conj() * T(a, b, c, d) for (c, a) in nzP[y] for (b, d) in nzQ[x]), G())
              * G(Fr(1, 16)) for x in range(16)] for y in range(16)]
        rec = True
        for a, b, c, d in itertools.product(range(4), repeat=4):
            v = sum((s[y][x] * P[y][c][a] * Q[x][b][d] for y in range(16) if not P[y][c][a].iszero()
                     for x in range(16) if not Q[x][b][d].iszero()), G())
            rec = rec and v == T(a, b, c, d)
        return s, rec

    sV, recV = expand(Tfun(g, False))
    sA, recA = expand(Tfun(gA, False))
    diag = lambda s: [s[x][x] for x in range(16)]
    offz = lambda s: all(s[y][x].iszero() for y in range(16) for x in range(16) if x != y)
    want_V = [GO, GO] + [G(Fr(-1, 2) * eta[m]) for m in range(4)] * 2 + [GZ] * 6
    want_A = [GO, GO] + [G(Fr(1, 2) * eta[m]) for m in range(4)] * 2 + [GZ] * 6
    okV = recV and offz(sV) and diag(sV) == want_V
    okA = recA and offz(sA) and diag(sA) == want_A
    check("GC07a", gram_ok and okV and okA,
          "Fierz form in the particle-particle channels of two species (exact Gaussian rationals; channel basis Q_X = C Gamma_X, "
          "coefficient s_X of (pair X)^dagger (pair X), orthogonal projection with tr(Q^dagger Q') = 4 delta and exact "
          f"reconstruction of all 256 components: {recV and recA}): the vector product (psibar1 gamma^mu psi1)(psibar2 gamma_mu psi2) "
          "has s = 1 for C and C gch, -(1/2) eta_mumu for C gamma^mu and C gamma^mu gch, 0 for C sigma^munu (the Stage 2 values), "
          "no off-diagonal terms; the axial product (psibar1 gamma^mu gch psi1)(psibar2 gamma_mu gch psi2) has s = 1 for C and "
          "C gch (the spin-zero channel Sing = C gch included), +(1/2) eta_mumu for C gamma^mu and C gamma^mu gch, 0 for "
          f"C sigma^munu, no off-diagonal terms: {dict(zip(names, [str(x) for x in diag(sA)]))}")
    # one Grassmann field: only antisymmetric pair matrices survive
    anti = [x for x in range(16) if all((Q[x][i][j] + Q[x][j][i]).iszero() for i in range(4) for j in range(4))]
    sAs, recAs = expand(Tfun(gA, True))
    sVs, recVs = expand(Tfun(g, True))
    only_anti = all(sAs[y][x].iszero() and sVs[y][x].iszero() for y in range(16) for x in range(16)
                    if x not in anti or y not in anti)
    same_as_two = all(sAs[y][x] == sA[y][x] and sVs[y][x] == sV[y][x] for y in anti for x in anti)
    Cinv = minv(CM)
    cpar_v = max(mmax(madd(mT(mmul(mmul(Cinv, GAM[m]), CM)), GAM[m])) for m in range(4))
    cpar_a = max(mmax(msub(mT(mmul(mmul(Cinv, mmul(GAM[m], GCH)), CM)), mmul(GAM[m], GCH))) for m in range(4))
    okS = recAs and recVs and only_anti and same_as_two and cpar_v < 1e-14 and cpar_a < 1e-14
    check("GC07b", okS,
          f"one Grassmann field: the antisymmetric pair matrices are {[names[x] for x in anti]}; the part of "
          f"(psibar Gamma psi)(psibar Gamma psi) that survives the anticommutation, (1/2)(T_abcd - T_adcb), expands in these "
          f"channels only ({only_anti}, exact reconstruction {recAs and recVs}) with the same coefficients as for two species "
          f"({same_as_two}), for Gamma = gamma^mu gch and for gamma^mu; C-parity: (C^-1 gamma^mu C)^T = -gamma^mu (residual "
          f"{cpar_v:.1e}) and (C^-1 gamma^mu gch C)^T = +gamma^mu gch ({cpar_a:.1e})")
    return sA


# ------------------------------------------------------------------------------------------------------------
# GC08: Hartree-Fock mean value of the axial-axial operator
# ------------------------------------------------------------------------------------------------------------
def exchange(N):
    """-sum_mu eta_mumu tr[gamma^mu gch N gamma^mu gch N]: the exchange (Fock) term of <J5.J5> in a Gaussian state
    with <psibar_a psi_b> = N_ba."""
    return -sum(ETA[mu] * mtr(mmul(mmul(mmul(mmul(GAM[mu], GCH), N), mmul(GAM[mu], GCH)), N)) for mu in range(4))


def medium_N(m, p, fpart, fanti):
    """Density matrix of an isotropic medium: momenta of size p along +-x, +-y, +-z, occupation fpart per state for
    particles and fanti for antiparticles: N = sum_i [fpart (kslash_i + m) + fanti (-kslash_i + m)] / (2E)."""
    E = math.sqrt(p * p + m * m)
    N = mzero()
    for axis in range(3):
        for sgn in (1, -1):
            k = [E, 0.0, 0.0, 0.0]
            k[1 + axis] = sgn * p
            ks = slash(k)
            N = madd(N, msc(madd(ks, msc(ID4, m)), fpart / (2 * E)), msc(madd(msc(ks, -1), msc(ID4, m)), fanti / (2 * E)))
    return N, E


def cp08():
    rng = random.Random(508)
    worst = 0.0
    for _ in range(5):
        k = [rng.uniform(-2, 2) for _ in range(4)]
        A, Bc, m = rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(0.1, 2)
        N = madd(msc(slash(k), A), msc(ID4, Bc * m))
        lhs = madd(*[msc(mmul(mmul(mmul(GAM[mu], GCH), N), mmul(GAM[mu], GCH)), ETA[mu]) for mu in range(4)])
        worst = max(worst, mmax(msub(lhs, madd(msc(slash(k), -2 * A), msc(ID4, -4 * Bc * m)))))
    worst_b, worst_dir = 0.0, 0.0
    for _ in range(5):
        Nm = mzero()
        for i in range(6):
            k = [rng.uniform(-2, 2) for _ in range(4)]
            Nm = madd(Nm, madd(msc(slash(k), rng.uniform(-1, 1)), msc(ID4, rng.uniform(-1, 1) * 0.7)))
        JV = [mtr(mmul(GAM[mu], Nm)) for mu in range(4)]
        ns = mtr(Nm)
        formula = 0.5 * sum(ETA[mu] * JV[mu] ** 2 for mu in range(4)) + ns ** 2
        worst_b = max(worst_b, abs(exchange(Nm) - formula))
        worst_dir = max(worst_dir, max(abs(mtr(mmul(mmul(GAM[mu], GCH), Nm))) for mu in range(4)))
    m = 1.0
    cases = []
    for p, fa, label in ((1e-4, 0.0, "slow particles"), (1e4, 0.0, "fast particles"),
                         (1e4, 1.0, "fast, as many antiparticles"), (1e-4, 1.0, "slow, as many antiparticles")):
        N, E = medium_N(m, p, 1.0, fa)
        n = 12.0 * (1.0 + fa)                                   # 2 spin states x 6 momenta x (particles + antiparticles)
        jv0 = mtr(mmul(GAM[0], N)).real
        ns = mtr(N).real
        ok_j = abs(jv0 - 12.0 * (1.0 - fa)) < 1e-9 and abs(ns - 12.0 * (1.0 + fa) * m / E) < 1e-9
        cases.append((label, exchange(N).real / n ** 2, ok_j))
    want = [1.5, 0.5, 0.0, 1.0]
    lim_ok = all(abs(c[1] - wv) < 1e-6 and c[2] for c, wv in zip(cases, want))
    ok = worst < 1e-13 and worst_b < 1e-12 and worst_dir < 1e-13 and lim_ok
    check("GC08", ok,
          f"Hartree-Fock mean value of J5.J5 in a Gaussian (free-particle) state with <psibar_a psi_b> = N_ba: "
          f"sum_mu eta_mumu gamma^mu gch (A kslash + B m) gamma^mu gch = -2 A kslash - 4 B m (residual {worst:.1e}); for any "
          f"spin-unpolarized N = sum_i (A_i kslash_i + B_i m) the direct term tr(gamma^mu gch N) vanishes ({worst_dir:.1e}) and the "
          f"exchange term -tr[gamma^mu gch N gamma_mu gch N] equals (1/2) J_V.J_V + n_s^2 with J_V^mu = tr(gamma^mu N), "
          f"n_s = tr N (residual {worst_b:.1e}); for an isotropic medium (particles: A = B = f/2E; antiparticles: A = -f/2E, "
          f"B = +f/2E) <J5.J5>/n^2 = " + ", ".join(f"{c[1]:.6f} ({c[0]})" for c in cases)
          + ", n the total density: (1/2)(n_+ - n_-)^2 + n_s^2 per Dirac field")


# ------------------------------------------------------------------------------------------------------------
# GC09: energy-momentum tensors
# ------------------------------------------------------------------------------------------------------------
def dirac_u(k, m, xi):
    """Positive-energy spinor u = (kslash + m) xi, normalized to u^dagger u = 2E (k on shell)."""
    u = mvec(madd(slash(k), msc(ID4, m)), xi)
    nrm = math.sqrt(sum(abs(x) ** 2 for x in u))
    return [x * math.sqrt(2 * k[0]) / nrm for x in u]


def Tdirac(up, kp, uq, kq):
    """Contribution of (psibar from the wave up e^{+i kp.x}, psi from the wave uq e^{-i kq.x}) to
    T_mu nu = (i/4)[psibar gamma_mu d_nu psi + psibar gamma_nu d_mu psi - (d_mu psibar) gamma_nu psi - (d_nu psibar) gamma_mu psi]."""
    kpl = [ETA[mu] * kp[mu] for mu in range(4)]
    kql = [ETA[mu] * kq[mu] for mu in range(4)]
    return [[0.25j * (bil(up, GAML[mu], uq) * (-1j * kql[nu]) + bil(up, GAML[nu], uq) * (-1j * kql[mu])
                      - (1j * kpl[mu]) * bil(up, GAML[nu], uq) - (1j * kpl[nu]) * bil(up, GAML[mu], uq))
             for nu in range(4)] for mu in range(4)]


def cp09():
    rng = random.Random(509)
    m = 0.83
    worst_pw, worst_tr = 0.0, 0.0
    for _ in range(3):
        kv = [rng.uniform(-1.5, 1.5) for _ in range(3)]
        E = math.sqrt(m * m + sum(x * x for x in kv))
        k = [E] + kv
        u = dirac_u(k, m, rand_spinor(rng))
        dirac_res = max(abs(x) for x in mvec(msub(slash(k), msc(ID4, m)), u))
        kl = [ETA[mu] * k[mu] for mu in range(4)]
        Tm = Tdirac(u, k, u, k)                                  # the Lagrangian vanishes on shell
        dens = sum(abs(x) ** 2 for x in u)
        worst_pw = max(worst_pw, dirac_res,
                       max(abs(Tm[mu][nu] / dens - kl[mu] * kl[nu] / E) for mu in range(4) for nu in range(4)))
        worst_tr = max(worst_tr, abs(sum(ETA[mu] * Tm[mu][mu] for mu in range(4)) - m * bil(u, ID4, u)))
    waves = []
    for kv in ([0.3, -0.7, 0.4], [-0.5, 0.2, 0.9]):
        k = [math.sqrt(m * m + sum(x * x for x in kv))] + kv
        waves.append((dirac_u(k, m, rand_spinor(rng)), k))
    divT = [0j] * 4
    for up, kp in waves:
        for uq, kq in waves:
            t = Tdirac(up, kp, uq, kq)
            for nu in range(4):
                for mu in range(4):
                    divT[nu] += ETA[mu] * 1j * (ETA[mu] * kp[mu] - ETA[mu] * kq[mu]) * t[mu][nu]
    worst_cons = max(abs(x) for x in divT)
    # complex scalar: T_mu nu = (2/sqrt(-g)) d(sqrt(-g) L)/d g^(mu nu), L = Z g^(ab) dPhi*_a dPhi_b - V, at g = eta
    Zc, V = 0.7, 0.31
    dPhi = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(4)]

    def Ldens(mu, nu, epsv):
        gi = [[float(ETA[a]) if a == b else 0.0 for b in range(4)] for a in range(4)]
        gi[mu][nu] += epsv
        if mu != nu:
            gi[nu][mu] += epsv
        dgi = 0.0
        for p in itertools.permutations(range(4)):
            s = 1
            for i in range(4):
                for j in range(i + 1, 4):
                    if p[i] > p[j]:
                        s = -s
            dgi += s * gi[0][p[0]] * gi[1][p[1]] * gi[2][p[2]] * gi[3][p[3]]
        sq = math.sqrt(-1.0 / dgi)                               # sqrt(-det g) = (-1/det g^-1)^(1/2)
        kin = sum(gi[a][b] * (dPhi[a].conjugate() * dPhi[b]) for a in range(4) for b in range(4)).real
        return sq * (Zc * kin - V)

    worst_s = 0.0
    hh = 1e-6
    Lval = Zc * sum(ETA[a] * abs(dPhi[a]) ** 2 for a in range(4)) - V
    for mu in range(4):
        for nu in range(mu, 4):
            der = (Ldens(mu, nu, hh) - Ldens(mu, nu, -hh)) / (2 * hh)
            if mu != nu:
                der /= 2.0                                       # g^(mu nu) and g^(nu mu) were moved together
            Tform = (Zc * (dPhi[mu].conjugate() * dPhi[nu] + dPhi[nu].conjugate() * dPhi[mu])).real \
                - (ETA[mu] if mu == nu else 0) * Lval
            worst_s = max(worst_s, abs(2 * der - Tform))
    ok = worst_pw < 1e-12 and worst_tr < 1e-12 and worst_cons < 1e-12 and worst_s < 1e-8
    check("GC09", ok,
          f"energy-momentum tensors: for a positive-energy plane wave of the free Dirac field, T_mu nu = (i/4)[psibar gamma_mu "
          f"d_nu psi + psibar gamma_nu d_mu psi - (d_mu psibar) gamma_nu psi - (d_nu psibar) gamma_mu psi] - g_mu nu L equals "
          f"(psi^dagger psi) k_mu k_nu / E (residual {worst_pw:.1e}), its trace is m psibar psi ({worst_tr:.1e}), and for a "
          f"superposition of two plane waves d^mu T_mu nu = 0 ({worst_cons:.1e}); for a complex scalar with L = Z g^(mu nu) "
          f"dPhi*_mu dPhi_nu - V the Hilbert variation (2/sqrt(-g)) d(sqrt(-g) L)/d g^(mu nu) equals Z(dPhi*_mu dPhi_nu + "
          f"dPhi*_nu dPhi_mu) - g_mu nu L (central difference, {worst_s:.1e})")


# ------------------------------------------------------------------------------------------------------------
# GC10: Dirac operator in the flat FLRW universe
# ------------------------------------------------------------------------------------------------------------
def scale_jet(a0, a1, a2):
    """a(x^0) = a0 + a1 x^0 + a2 (x^0)^2 as a jet."""
    at = Jet()
    at.c[0] = a0
    at.c[MIDX[(1, 0, 0, 0)]] = a1
    at.c[MIDX[(2, 0, 0, 0)]] = a2
    return at


def cp10():
    rng = random.Random(510)
    a0, a1, a2 = 1.3, 0.47, -0.21
    at = scale_jet(a0, a1, a2)
    # cosmic time: E^0_0 = 1, E^i_j = a(t) delta^i_j
    e = [[Jet.const(1.0) if (a == 0 and m == 0) else (at if (a == m and a > 0) else Jet()) for m in range(4)] for a in range(4)]
    ei, g, gi, Gam, w, det = geometry(e)
    psi = rand_spinor_jet(rng)
    Dp = cov_spinor(psi, w)
    lhs = [0j] * 4
    for mu in range(4):
        for a in range(4):
            v = mvec(GAM[a], [x.val() for x in Dp[mu]])
            lhs = [lhs[i] + 1j * ei[mu][a].val() * v[i] for i in range(4)]
    H = a1 / a0
    p0 = [x.val() for x in psi]
    rhs = mvec(GAM[0], [1j * (psi[i].d(0).val() + 1.5 * H * p0[i]) for i in range(4)])
    for j in range(1, 4):
        v = mvec(GAM[j], [psi[i].d(j).val() for i in range(4)])
        rhs = [rhs[i] + 1j / a0 * v[i] for i in range(4)]
    r_cos = max(abs(x - y) for x, y in zip(lhs, rhs))
    # conformal time: E^a_mu = a(eta) delta^a_mu; psi = a^(-3/2) chi
    e2 = [[at if a == m else Jet() for m in range(4)] for a in range(4)]
    ei2, g2, gi2, Gam2, w2, det2 = geometry(e2)
    chi = rand_spinor_jet(rng)
    u = (at - a0) * (1.0 / a0)
    am32 = (1 - u * 1.5 + u * u * (15.0 / 8.0)) * (a0 ** -1.5)     # (1 + u)^(-3/2) to second order
    psi2 = [am32 * c for c in chi]
    Dp2 = cov_spinor(psi2, w2)
    mass = 0.77
    lhs2 = [-mass * psi2[i].val() for i in range(4)]
    for mu in range(4):
        for a in range(4):
            v = mvec(GAM[a], [x.val() for x in Dp2[mu]])
            lhs2 = [lhs2[i] + 1j * ei2[mu][a].val() * v[i] for i in range(4)]
    rhs2 = [-a0 * mass * chi[i].val() for i in range(4)]
    for a in range(4):
        v = mvec(GAM[a], [chi[i].d(a).val() for i in range(4)])
        rhs2 = [rhs2[i] + 1j * v[i] for i in range(4)]
    rhs2 = [x * a0 ** -2.5 for x in rhs2]
    r_conf = max(abs(x - y) for x, y in zip(lhs2, rhs2))
    ok = r_cos < 1e-12 and r_conf < 1e-12
    check("GC10", ok,
          f"Dirac operator in the flat FLRW universe (a(t) = 1.3 + 0.47 t - 0.21 t^2, random spinor): i gamma^mu nabla_mu psi = "
          f"i gamma^0 (d_t + (3/2) H) psi + (i/a) gamma^j d_j psi with H = adot/a (residual {r_cos:.1e}); in conformal time, with "
          f"psi = a^(-3/2) chi, (i gamma^mu nabla_mu - m) psi = a^(-5/2) (i gamma^a d_a chi - a m chi) ({r_conf:.1e}): for m = 0 "
          f"the equation of chi is the flat one")


# ------------------------------------------------------------------------------------------------------------
# GC11: Einstein tensor of the two examples
# ------------------------------------------------------------------------------------------------------------
def einstein_from_metric(gj):
    """G^mu_nu (mixed, values at x = 0) and R of a metric of jets, Landau-Lifshitz conventions."""
    gi = jm_inv(gj)
    Ric, Rs = ricci_LL(gi, christoffel(gj, gi))
    gi0 = [[gi[m][n].val() for n in range(4)] for m in range(4)]
    Gmix = [[sum(gi0[m][s] * Ric[s][n] for s in range(4)) - (0.5 * Rs if m == n else 0) for n in range(4)] for m in range(4)]
    return Gmix, Rs


def cp11():
    a0, a1, a2 = 1.3, 0.47, -0.21
    at = scale_jet(a0, a1, a2)
    gF = [[Jet.const(1.0) if (m == 0 and n == 0) else ((at * at) * -1.0 if (m == n and m > 0) else Jet())
           for n in range(4)] for m in range(4)]
    Gm, Rs = einstein_from_metric(gF)
    H = a1 / a0
    add = 2 * a2 / a0                                            # addot/a at t = 0
    r1 = abs(Gm[0][0] - 3 * H * H)
    r2 = max(abs(Gm[i][i] - (2 * add + H * H)) for i in range(1, 4))
    r3 = abs(Rs - (-6 * (add + H * H)))
    okF = r1 < 1e-12 and r2 < 1e-12 and r3 < 1e-12
    # static spherical metric: ds^2 = e^{2 Phi(r)} dt^2 - dr^2/(1 - 2 m(r)/r) - r^2 (dth^2 + sin^2 th dph^2), G = 1;
    # coordinates x^1 = r - r0, x^2 = th - pi/2
    r0 = 1.7
    P0, P1, P2 = 0.2, 0.31, -0.12
    M0, M1, M2 = 0.33, 0.41, 0.17
    xr = Jet()
    xr.c[MIDX[(0, 1, 0, 0)]] = 1.0
    xt = Jet()
    xt.c[MIDX[(0, 0, 1, 0)]] = 1.0
    Phi = xr * P1 + xr * xr * P2 + P0
    mm_ = xr * M1 + xr * xr * M2 + M0
    rr = xr + r0
    u2 = Phi * 2.0 - 2 * P0
    e2P = (1 + u2 + u2 * u2 * 0.5) * math.exp(2 * P0)          # exp(2 Phi) to second order
    f = 1 - mm_ * 2.0 * jm_inv([[rr]])[0][0]                   # 1 - 2m/r
    finv = jm_inv([[f]])[0][0]
    sin2 = 1 - xt * xt                                         # sin^2(pi/2 + x) = cos^2 x to second order
    gS = [[Jet() for _ in range(4)] for _ in range(4)]
    gS[0][0] = e2P
    gS[1][1] = -finv
    gS[2][2] = -(rr * rr)
    gS[3][3] = -(rr * rr * sin2)
    GmS, RsS = einstein_from_metric(gS)
    e_tt = 2 * M1 / r0 ** 2
    e_rr = -((2 * P1 / r0) * (1 - 2 * M0 / r0) - 2 * M0 / r0 ** 3)
    rs1 = abs(GmS[0][0] - e_tt)
    rs2 = abs(GmS[1][1] - e_rr)
    okS = rs1 < 1e-12 and rs2 < 1e-12
    check("GC11", okF and okS,
          f"Einstein tensor (Landau-Lifshitz conventions): flat FLRW, ds^2 = dt^2 - a^2 dx^2 with a = 1.3 + 0.47 t - 0.21 t^2: "
          f"G^0_0 = 3 H^2 ({r1:.1e}), G^i_i = 2 addot/a + H^2 ({r2:.1e}), R = -6(addot/a + H^2) ({r3:.1e}), so G^mu_nu = "
          f"kappa T^mu_nu with T^mu_nu = diag(rho, -p, -p, -p) gives 3 H^2 = kappa rho and 2 addot/a + H^2 = -kappa p; static "
          f"spherical metric e^(2 Phi) dt^2 - dr^2/(1 - 2m/r) - r^2 dOmega^2 at r = 1.7: G^t_t = 2 m'/r^2 ({rs1:.1e}) and "
          f"G^r_r = -[(2 Phi'/r)(1 - 2m/r) - 2m/r^3] ({rs2:.1e}), so G^t_t = 8 pi rho and G^r_r = -8 pi p (G = 1) give "
          f"m' = 4 pi r^2 rho and Phi' = (m + 4 pi r^3 p)/(r(r - 2m))")


# ------------------------------------------------------------------------------------------------------------
# GC12: strengths at the benchmarks
# ------------------------------------------------------------------------------------------------------------
def cp12(sA):
    MPL = 2.435e18                       # reduced Planck mass in GeV [CI-PDG]; kappa_E = 1/MPL^2 = 8 pi G
    kap4f = 0.9                          # contact coupling of set A
    DeltaHS = 0.1992                     # pair amplitude of set A in units of the cutoff (HS), M = Delta Lambda_UV
    cSA = float(sA[1][1].a)              # spin-zero channel Sing = C gch of the axial-axial product (GC07a)
    cSV = 1.0                            # the same channel of the vector-vector product (GC07a, Stage 2)
    # the inter-species term of (3 kappa_E/16)(J5_1 + J5_2)^2 is (3 kappa_E/8) J5_1.J5_2; its spin-zero coefficient is
    # (3 kappa_E/8) cSA, to be compared with G_4f cSV of the contact term; kappa = G Lambda_UV^2/(4 pi^2)
    coef = 3.0 * cSA / (32 * math.pi ** 2)
    def ratio(Lam):
        return (3.0 / (8 * MPL ** 2)) * cSA / ((4 * math.pi ** 2 * kap4f / Lam ** 2) * cSV)
    def kappa_grav(Lam):
        return (3.0 / (8 * MPL ** 2)) * cSA * Lam ** 2 / (4 * math.pi ** 2)
    bench = [("axion, m_a = 2e-20 eV", 6.1494e17), ("axion, m_a = 1e-5 eV", 1.8573e14), ("axion, m_a = 1 eV", 1.0445e13),
             ("axion, m_a = 100 eV", 3.3031e12), ("quasi-particle, xi_h = 0.8691", 1.1747e5),
             ("quasi-particle, xi_h = 0.5", 1.6196e5), ("quasi-particle, xi_h = 0.3", 2.1441e5),
             ("quasi-particles and zeugons, xi_h = 0.5", 1.9930e4)]
    # Lambda_UV = M/Delta_HS from the dark-matter program (dmde DM06, DE06) and the two-component program (zrelic ZR09-rs)
    parts = [f"{nm}: Lambda_UV = {L:.4e} GeV, ratio {ratio(L):.3e}, kappa_grav {kappa_grav(L):.3e}" for nm, L in bench]
    Lcrit = math.sqrt(1.0 / coef) * MPL
    at_planck = kappa_grav(MPL)
    M = 3.2269e4                         # quasi-particle mass of the benchmark xi_h = 0.5 (dmde DM06)
    NG = (M * M / (2 * math.pi ** 2)) * (3.0 / (8 * MPL ** 2)) * cSA
    hartree = 4 * math.pi ** 2 * kap4f * DeltaHS ** 2
    ok = (abs(ratio(MPL) - coef / kap4f) < 1e-15 and abs(Lcrit / MPL - math.sqrt(32 * math.pi ** 2 / (3 * cSA))) < 1e-12
          and at_planck < 1 and max(ratio(L) for _, L in bench) < 1e-3 and cSA == 1.0)
    check("GC12", ok,
          f"strength of the torsion interaction in the spin-zero pair channel relative to the contact coupling of set A "
          f"(kappa_4f = 0.9; spin-zero Fierz coefficients {cSA:g} for J5_1.J5_2 and {cSV:g} for V_1.V_2, same sign; reduced "
          f"Planck mass 2.435e18 GeV): ratio = (3/(32 pi^2 kappa_4f)) (Lambda_UV/M_Pl)^2 = {coef / kap4f:.5f} (Lambda_UV/M_Pl)^2; "
          + "; ".join(parts)
          + f"; gravity alone reaches the critical coupling kappa_c = 1 (lambda = 0) only for Lambda_UV >= sqrt(32 pi^2/3) M_Pl = "
          f"{Lcrit / MPL:.4f} M_Pl (at Lambda_UV = M_Pl its coupling is {at_planck:.5f}); in a degenerate gas of quasi-particles "
          f"of mass {M:.4e} GeV with mu ~ p_F ~ M (density of states mu p_F/(2 pi^2) per spin state) the weak-coupling BCS "
          f"exponent 1/(N(0) G) of the torsion term is {1 / NG:.3e}; for comparison the Hartree term of the contact "
          f"interaction, G_4f n_1 n_2, relative to M n at n ~ M^3 is G_4f M^2 = 4 pi^2 kappa_4f Delta^2 = {hartree:.4f} "
          f"(Delta = 0.1992)")
    return coef


def main():
    cp01()
    cp02()
    cp03()
    cp04()
    cp05()
    cp06()
    sA = cp07()
    cp08()
    cp09()
    cp10()
    cp11()
    cp12(sA)
    npass = sum(1 for l in LINES if " PASS " in l)
    nfail = sum(1 for l in LINES if " FAIL " in l)
    hdr = ["# coupling_check.py (Python): Stage 5B, the dark spinor in a curved space-time: covariant derivative, covariance, "
           "current, square of the Dirac operator, Einstein-Cartan torsion and the four-fermion interaction it leaves, Fierz "
           "form, Hartree-Fock mean value, energy-momentum tensors, FLRW and static Einstein tensors, strengths at the benchmarks.",
           "# Jets of total degree 2 at x = 0 with random fields (fixed seeds); exact Gaussian rationals for the Fierz forms; "
           "independent of code/wolfram/coupling_check.wl."]
    tail = [f"# SUMMARY {npass} PASS, {nfail} FAIL; run time {time.time() - T0:.1f} s"]
    with open(os.path.join(ROOT, "reports", "coupling_python.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(hdr + LINES + tail) + "\n")
    print(tail[0])


if __name__ == "__main__":
    main()
