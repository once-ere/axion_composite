#!/usr/bin/env python3
"""papers_check.py -- PROJECT axion_composite, Stage 6 (comparison of the project with the seven papers of
item [9]): independent Python 3 checks (standard library only) of the statements that the comparison adds.
It shares no code with the Wolfram Language program code/wolfram/papers_check.wl, which checks the same
statements by other methods.

Conventions (restated so that this file is self-contained).  The dark spinor has two species mho_1, mho_2.  In
the chiral basis the upper two components of a Dirac spinor are its left-handed part mho_L and the lower two its
right-handed part mho_R.  Under a Lorentz transformation with S in SL(2,C) the left-handed part goes to S mho_L
and the right-handed part to S_R mho_R with S_R = (S^dagger)^(-1).  A field of charge q under a U(1) with parameter
alpha goes to exp(-i q alpha) times itself.  The charges of the four chiral fields under the four U(1) factors of
the compact group cg (table of Section 4 of the Stage 2 document) are

            zeta   D3   PQ   A3
    1L        2     1    1    1
    1R        2     1   -1   -1
    2L       -1    -1    1   -1
    2R       -1    -1   -1    1

U(1)_zeta is gauged (its gauge boson is the zeugon); D3, PQ and A3 are global.  A product of fields carries the
sum of their charges and a hermitian conjugate the opposite charges.

Checks (one line each: CHECK <id>-py PASS|FAIL <text>):
  SP01a  exact: the Lorentz-invariant bilinears of two chiral fields.  For the seven placements (LL pair, RR pair,
         LR pair, L^dagger L, R^dagger L, L^dagger R, R^dagger R) the space of 2x2 matrices X that make the
         bilinear invariant under three exact SL(2,C) matrices has dimension 1, 1, 0, 0, 1, 1, 0: the Lorentz
         scalars are the LL and RR pairs (X = E = i sigma_2) and the Dirac-type products R^dagger L, L^dagger R
         (X = 1).
  SP01b  the charges of all ten Lorentz-scalar bilinears: every one carries PQ charge +2 or -2; eight carry a
         zeta charge; none carries a zeta charge with PQ charge 0.  The zeta-charged, PQ-neutral Lorentz scalars
         of lowest dimension are products of two bilinears (dimension 6), for example Delta_LL Delta_RR.
  SP01c  parity: for every zeta-charged bilinear B, its parity image has the same zeta charge and the opposite
         PQ charge, so a parity-invariant condensate of B breaks a two-dimensional subspace of (zeta, PQ): one
         phase is eaten by the zeugon and one is a physical Goldstone boson of PQ.  A zeta-neutral Dirac-type
         condensate mho_1bar mho_1 has one phase only.
  SP01d  the unbroken generators: the pair condensate leaves D3 and A3 unbroken (rank of the charge matrix 2);
         a second, zeta-neutral condensate <mho_1bar mho_1> (charges 0, 0, 2, 2) breaks A3 and leaves D3; with
         both condensates the unbroken internal group is U(1)_D3.
  SP02a  the axion phase: the configuration (theta_+, theta_ax + pi) is the zeugon gauge rotation by pi of
         (theta_+, theta_ax) (checked on 50 points), so the physical range of theta_ax is [0, pi).
  SP02b  the lowest term in the bare masses that the four U(1) allow is m_mho1 m_mho2 Delta_LL Delta_RR^*, of period pi
         in theta_ax (exhaustive search over small integer exponents); no term linear in the masses exists.
  SP02c  V(theta_ax) = 1 - cos(2 theta_ax) has exactly one minimum on [0, pi): domain-wall number N_DW = 1.
  SP03a  the pair condensate of set A: v = |<Delta_LL>| = Delta I~(Delta^2)/(8 pi^2) in units of the cutoff cubed,
         from the constant-gap (HS) pair amplitude of set A.
  SP03b  Planck-suppressed Peccei-Quinn violation: the operator Delta_LL Delta_RR^dagger (dimension 6, charges
         0, 0, 4, 0) with coefficient c / M_Pl^2 adds 8 |c| v^2 / (M_Pl^2 F^2) to m_ax^2; at the benchmark
         m_ax = 1e-5 eV it does not dominate the bare-mass contribution only if |c| < 3.0e-47.
  SP03c  the powers (Delta_LL Delta_RR^dagger)^j: the smallest j for which a coefficient of order one is harmless
         is j = 3 (dimension 18); j = 2 (dimension 12) needs |c| < 1e-17.
  SP03d  the bound of SP03b at the four benchmark masses 2e-20, 1e-5, 1 and 100 eV of Stage 4 (cutoffs of axion
         dark matter), and the first harmless power j at each.
  SP04a  the zeugon at low momentum (Fermi limit): -(g^2/2M^2) J.J with J = sum q_i J_i gives the coefficients
         +2 g^2/M^2 (J_1.J_2), -2 g^2/M^2 (J_1.J_1), -g^2/(2 M^2) (J_2.J_2).
  SP04b  exact gamma algebra: a vector coupling enters the scalar self-energy as gamma_mu X gamma_mu = 4 X
         (Feynman gauge), an axial-vector coupling as gamma_mu gamma5 X gamma_mu gamma5 = -4 X: vector exchange
         attracts in the spin-zero channel of two constituents with opposite charges, axial-vector exchange enters
         with the opposite sign.
  SP04c  the zeugon force channel by channel: attractive in the spin-zero pair channel mho_1 mho_2 (charge
         product -2) and in the Dirac-type channels mho_1bar mho_1 (-4) and mho_2bar mho_2 (-1); repulsive in
         the pairs mho_1 mho_1, mho_2 mho_2 and in the mixed Dirac-type channel.  Contact strengths in the units
         of kappa (critical value 1) at set A: 21.9, 43.8, 10.9; ladder couplings lambda, 2 lambda, lambda/2.
  SP04d  the zeugon's share of the projected pair coupling of set A (HS): K = 1.149, kappa = 0.9, share 0.249
         (21.7 per cent), against 96 per cent in the (invalid) contact limit.
  SP04e  the gauge algebra of the model is u(1): one gauge boson, the zeugon; no W+- analogs exist, because a
         charged pair of gauge bosons needs generators T+- with [T3, T+-] = +-T+-, impossible in an abelian
         algebra (checked: the commutator of the one generator with itself vanishes).
  SP05a  the anomaly coefficients of the gauged U(1)_zeta (zeta^3, zeta with two gravitons, zeta with two Standard
         Model gauge bosons) vanish: its gauging is consistent.
  SP05b  every dark Weyl field is a Standard Model singlet, so the anomaly coefficients of zeta, D3, PQ and A3 with
         two gluons, two SU(2)_L bosons or two hypercharge bosons vanish: the axion has no coupling to gluons and
         does not relax theta_QCD (it is an axion-like particle, not a QCD axion).  For contrast the same method
         gives the Dynkin index 1/2 of a colour triplet and a QCD coefficient 2 for PQ if the dark spinors were
         colour triplets.
  SP05c  the anomaly coefficients with two zeugons are 0, 0, 10, 6 for zeta, D3, PQ, A3, and with two gravitons
         0, 0, 4, 0.
  SP06a  exact Grassmann algebra: the Lorentz-scalar pair psi_a^T E psi_b of two species of left-handed Weyl spinor
         is symmetric in the species labels, so its antisymmetric (isospin-singlet) part vanishes identically: the
         spin-zero pair of one doublet of a gauged SU(2) is an isospin triplet.
  SP06b  exact: T(1).T(2) for one SU(2) doublet is +1/4 on the symmetric (triplet) and -3/4 on the antisymmetric
         (singlet) states, so the exchange of W/Z-type vectors repels the spin-zero pair of one doublet.
  SP06c  for any set of neutral massive vectors (2000 random rational sets of one to four vectors, exact), the
         contact strength of the mho_1 mho_2 pair never exceeds that of the stronger Dirac channel; equality only
         if every vector has q_1 = -q_2, when the pair is neutral.
  SP07a  dark charge conjugation (exact Grassmann algebra with Gaussian-rational coefficients): C = -i gamma^2 acting
         as psi -> C psi* maps the bilinears of each species as S -> +S, P -> +P, V -> -V, A -> +A, T -> -T; the
         contact term J_1.J_2 is C-even; the Lagrangian is C-invariant with the zeugon C-odd.
  SP07b  C maps Delta_LL to eta Delta_RR^dagger and Delta_RR to eta Delta_LL^dagger with the same eta: the vacuum is
         C-invariant up to a zeugon gauge rotation, the order parameter Delta_LL Delta_RR^dagger (the axion) is
         C-even and the eaten phase theta_+ is C-odd.
  SP07c  exact: at m_mho = 0 the mean-field mass matrix of the quasi-particles splits into a left-handed and a
         right-handed block, so the relative amplitude mode (C-odd) has the mass of the amplitude mode.
  SP07d  no state of C-even axions and amplitude modes has the C-parity of the zeugon, and every other C-odd state
         is heavier than the zeugon in set A: the zeugon is stable.
  SP07e  a stable zeugon in the axion scenario: the equilibrium yield at the start x0 = M_zeta/T_d stays below the
         observed density only for x0 >= 54.64 (T_d <= 2.81e11 GeV at m_ax = 1e-5 eV), after the same method
         reproduces the quasi-particle threshold x0 = 56.711 of Stage 4.
  SP08a  unequal bare masses (exact): the quasi-particle spectrum does not depend on the axion angle if m_mho1 = 0 or
         m_mho2 = 0.
  SP08b  the height of the axion potential is proportional to m_mho1 m_mho2 for small masses (four mass ratios), so
         m_ax -> 2 sqrt(m_mho1 m_mho2).
  SP09a  the bound on xi_h with the ACT DR6 values of N_eff (2.86 +/- 0.13; 2.89 +/- 0.11 with BBN data) by the rule
         of Stage 4: xi_h <= 0.6240 and 0.6024, against 0.8691 with the Planck value.
  SP10a  the strong-coupling ratio of naive dimensional analysis, g* = (pair amplitude)/F, for set A: Sigma(0)/F
         (CJT), Delta/F (HS) and Delta/F (KS) from the data file of Stage 3, each between 1 and 4 pi; for HS and KS
         the ratio equals the constant-gap closed form 2 pi / sqrt(I~_2(Delta^2)) of the Pagels-Stokar formula.
  SP10b  the one-loop running of the zeugon coupling with the two dark spinors as the only charged fields:
         d alpha/d ln(mu) = b alpha^2/(2 pi), b = (2/3) times the sum of zeta^2 over the four Weyl fields = 20/3;
         from alpha_zeta = (pi/2) lambda = 0.075 pi at the cutoff (set A), the coupling diverges (Landau pole) at
         ln(mu/Lambda) = 4 exactly, mu = e^4 Lambda = 54.6 Lambda.
  SP10c  the tuning of a hierarchy: with the constant-gap condition K I~(Delta^2) = 1, a pair amplitude Delta far
         below the cutoff needs K - 1 = u ln(1 + 1/u)/(1 - u ln(1 + 1/u)), u = (Delta/Lambda)^2, which is
         1.84e-7 for Delta = 1e-4 Lambda (closed form and log-space quadrature).
  SP11a  the coefficient of R Rtilde (two gravitons) in the divergence of the axion current does not depend on the
         admixture: the gravitational anomaly of PQ + a A3 + b D3 + c zeta is 4 for every rational a, b, c of a
         grid, because the gravitational anomalies of A3, D3 and zeta are 0; the coefficient with two zeugons, 10 + 6a,
         does depend on it, and 3 PQ - 5 A3 has zeugon coefficient 0 and gravity coefficient 12.
  SP11b  Kim's composite axion as the reviews describe it: fermions Q in (N,3) and q in (N,1) of SU(N) x SU(3)_c,
         each with a partner in the conjugate representation (left-handed content (N,3), (Nbar,3bar), (N,1),
         (Nbar,1)).  For N = 2 .. 10 (exact): the content is closed under conjugation (vector-like) and its SU(N)^3
         and SU(3)^3 anomalies are 0; the flavour-traceless axial current Qbar g g5 Q - 3 qbar g g5 q has anomaly
         coefficients 0 with two gravitons, 0 with two SU(N) bosons and N with two gluons; the flavour-singlet axial
         current has 8N, 4 and N.  The Dynkin indices are computed from explicit generator matrices.
  SP11c  PQ violation suppressed by the cutoff instead of the Planck mass: c Delta_LL Delta_RR^dag/Lambda_UV^2 + h.c.
         leaves the axion masses of the four benchmarks unchanged only if |c| is below the SP03d bounds times
         (Lambda_UV/M_Pl)^2; the first power (Delta_LL Delta_RR^dag)^j, with coefficient c/Lambda_UV^(6j-4), that is
         harmless with |c| = 1, computed directly in the cutoff units of set A.

Writes reports/papers_python.txt.   Run: python3 code/python/papers_check.py
"""
from fractions import Fraction as F
import csv
import math
import os
import time

T0 = time.time()
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
lines, npass, nfail = [], 0, 0


def check(cid, ok, detail):
    """Record one check line in the report and count it."""
    global npass, nfail
    npass += bool(ok)
    nfail += (not ok)
    line = f"CHECK {cid}-py {'PASS' if ok else 'FAIL'}  {detail}"
    print(line, flush=True)
    lines.append(line)


def note(text):
    """Record a line of the report that is not a check."""
    print(text, flush=True)
    lines.append(text)


# ----------------------------------------------------------------------------------------------------------------
# Exact Gaussian rationals a + i b, with a, b Fractions.
# ----------------------------------------------------------------------------------------------------------------
class G:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(s, o): return G(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return G(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return G(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    def __neg__(s): return G(-s.a, -s.b)
    def conj(s): return G(s.a, -s.b)
    def iszero(s): return s.a == 0 and s.b == 0

    def inv(s):
        n = s.a * s.a + s.b * s.b
        return G(s.a / n, -s.b / n)

    def __truediv__(s, o): return s * o.inv()
    def __eq__(s, o): return s.a == o.a and s.b == o.b


Z0, ONE, I1 = G(0), G(1), G(0, 1)


def mm(A, B):
    """Exact matrix product."""
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), G()) for j in range(len(B[0]))] for i in range(len(A))]


def tp(A): return [list(r) for r in zip(*A)]
def dg(A): return [[x.conj() for x in r] for r in tp(A)]
def meq(A, B): return all(x == y for r, t in zip(A, B) for x, y in zip(r, t))
def sc(A, z): return [[x * z for x in r] for r in A]
def madd(A, B): return [[x + y for x, y in zip(r, t)] for r, t in zip(A, B)]


def inv2(A):
    """Inverse of a 2x2 matrix of Gaussian rationals."""
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    di = det.inv()
    return [[A[1][1] * di, -A[0][1] * di], [-A[1][0] * di, A[0][0] * di]]


def rank(rows):
    """Exact rank by Gauss elimination (rows: list of lists of G)."""
    M = [r[:] for r in rows]
    rk, col, ncol = 0, 0, (len(M[0]) if M else 0)
    while rk < len(M) and col < ncol:
        piv = next((r for r in range(rk, len(M)) if not M[r][col].iszero()), None)
        if piv is None:
            col += 1
            continue
        M[rk], M[piv] = M[piv], M[rk]
        pinv = M[rk][col].inv()
        M[rk] = [x * pinv for x in M[rk]]
        for r in range(len(M)):
            if r != rk and not M[r][col].iszero():
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[rk])]
        rk += 1
        col += 1
    return rk


# ----------------------------------------------------------------------------------------------------------------
# SP01a: Lorentz-invariant bilinears.  Three exact SL(2,C) matrices S = [[a, b], [c, d]] with d = (1 + b c)/a.
# ----------------------------------------------------------------------------------------------------------------
def sl2(a, b, c):
    """The SL(2,C) matrix with entries a, b, c and d = (1 + b c)/a, so that det = 1."""
    return [[a, b], [c, (ONE + b * c) / a]]


SAMPLES = [sl2(G(2, 1), G(F(1, 3), -1), G(-1, F(1, 2))),
           sl2(G(1, -2), G(3, F(2, 5)), G(F(-2, 7), 1)),
           sl2(G(F(3, 2), F(1, 4)), G(-1, -1), G(2, F(-1, 3)))]
assert all(S[0][0] * S[1][1] - S[0][1] * S[1][0] == ONE for S in SAMPLES)


def invariance_rows(kind, S):
    """Rows of the linear map X -> A X B - X on the four entries of X, for one S and one placement."""
    SR = inv2(dg(S))
    A, B = {"LL": (tp(S), S), "RR": (tp(SR), SR), "LR": (tp(S), SR), "LdL": (dg(S), S),
            "RdL": (dg(SR), S), "LdR": (dg(S), SR), "RdR": (dg(SR), SR)}[kind]
    rows = []
    for (i, j) in ((0, 0), (0, 1), (1, 0), (1, 1)):          # entry (i, j) of A X B - X
        row = []
        for (k, l) in ((0, 0), (0, 1), (1, 0), (1, 1)):      # coefficient of X_kl in that entry
            v = A[i][k] * B[l][j]
            if (k, l) == (i, j):
                v = v - ONE
            row.append(v)
        rows.append(row)
    return rows


want = {"LL": 1, "RR": 1, "LR": 0, "LdL": 0, "RdL": 1, "LdR": 1, "RdR": 0}
dims = {}
for kind in want:
    allrows = []
    for S in SAMPLES:
        allrows += invariance_rows(kind, S)
    dims[kind] = 4 - rank(allrows)
E = [[Z0, ONE], [-ONE, Z0]]
Id2 = [[ONE, Z0], [Z0, ONE]]
okE = all(meq(mm(mm(tp(S), E), S), E) and meq(mm(mm(tp(inv2(dg(S))), E), inv2(dg(S))), E) for S in SAMPLES)
okI = all(meq(mm(mm(dg(inv2(dg(S))), Id2), S), Id2) for S in SAMPLES)
check("SP01a", dims == want and okE and okI,
      f"exact, three SL(2,C) matrices: dimension of the invariant matrices X for LL, RR, LR, L^dag L, R^dag L, "
      f"L^dag R, R^dag R = {[dims[k] for k in want]} (expected {list(want.values())}); X = E for the LL and RR "
      f"pairs and X = 1 for R^dag L: {okE and okI}")

# ----------------------------------------------------------------------------------------------------------------
# SP01b-d: charges of the Lorentz-scalar bilinears.
# ----------------------------------------------------------------------------------------------------------------
Q = {"1L": (2, 1, 1, 1), "1R": (2, 1, -1, -1), "2L": (-1, -1, 1, -1), "2R": (-1, -1, -1, 1)}


def add(*qs): return tuple(sum(x) for x in zip(*qs))
def neg(q): return tuple(-x for x in q)


# name: (charge, name of the parity image).  Pairs mho_a^T E mho_b; Dirac type mho_{iR}^dagger mho_{jL} with
# charge q(jL) - q(iR), whose parity image is mho_{iL}^dagger mho_{jR}.
BIL = {
    "LL11": (add(Q["1L"], Q["1L"]), "RR11"), "LL12": (add(Q["1L"], Q["2L"]), "RR12"),
    "LL22": (add(Q["2L"], Q["2L"]), "RR22"), "RR11": (add(Q["1R"], Q["1R"]), "LL11"),
    "RR12": (add(Q["1R"], Q["2R"]), "LL12"), "RR22": (add(Q["2R"], Q["2R"]), "LL22"),
    "D1R1L": (add(Q["1L"], neg(Q["1R"])), "D1L1R"), "D2R2L": (add(Q["2L"], neg(Q["2R"])), "D2L2R"),
    "D1R2L": (add(Q["2L"], neg(Q["1R"])), "D1L2R"), "D2R1L": (add(Q["1L"], neg(Q["2R"])), "D2L1R"),
}
IMAGE = {k: v[0] for k, v in BIL.items()}
IMAGE.update({"D1L1R": add(Q["1R"], neg(Q["1L"])), "D2L2R": add(Q["2R"], neg(Q["2L"])),
              "D1L2R": add(Q["2R"], neg(Q["1L"])), "D2L1R": add(Q["1R"], neg(Q["2L"]))})

names = list(BIL)
all_pq2 = all(abs(BIL[k][0][2]) == 2 for k in names)
zcharged = sorted(k for k in names if BIL[k][0][0] != 0)
bad = [k for k in names if BIL[k][0][0] != 0 and BIL[k][0][2] == 0]
prods = []                       # products of two bilinears (each possibly conjugated): zeta-charged, PQ-neutral
for i, a in enumerate(names):
    for b in names[i:]:
        for sa in (1, -1):
            for sb in (1, -1):
                qa = BIL[a][0] if sa == 1 else neg(BIL[a][0])
                qb = BIL[b][0] if sb == 1 else neg(BIL[b][0])
                qq = add(qa, qb)
                if qq[0] != 0 and qq[2] == 0:
                    prods.append((a + ("" if sa == 1 else "^dag") + "*" + b + ("" if sb == 1 else "^dag"), qq))
have_quartet = ("LL12*RR12", (2, 0, 0, 0)) in prods
note("# charges (zeta, D3, PQ, A3) of the ten Lorentz-scalar bilinears: "
     + "; ".join(f"{k} {BIL[k][0]}" for k in names))
check("SP01b", all_pq2 and not bad and len(zcharged) == 8 and have_quartet,
      f"every Lorentz-scalar bilinear has PQ charge +-2: {all_pq2}; zeta-charged: {zcharged}; zeta-charged with PQ 0: "
      f"{bad or 'none'}; {len(prods)} zeta-charged PQ-neutral products of two bilinears, among them "
      f"Delta_LL Delta_RR with charges (2, 0, 0, 0): {have_quartet}")

par_ok, par_detail = True, []
for k in zcharged:
    qk, p = BIL[k]
    qp = IMAGE[p]
    r = rank([[G(qk[0]), G(qk[2])], [G(qp[0]), G(qp[2])]])
    par_ok = par_ok and qp[0] == qk[0] and qp[2] == -qk[2] and r == 2
    par_detail.append(f"{k}->{p} rank {r}")
one_phase = IMAGE["D1L1R"] == neg(BIL["D1R1L"][0])     # the parity image is the hermitian conjugate
check("SP01c", par_ok and one_phase,
      "parity image of each zeta-charged bilinear: same zeta charge, opposite PQ charge, so the (zeta, PQ) charge "
      f"matrix of a parity-invariant condensate has rank 2 (one eaten phase, one physical Goldstone of PQ): "
      f"{'; '.join(par_detail)}; the zeta-neutral condensate mho_1bar mho_1 is its own parity partner up to "
      f"conjugation (one phase): {one_phase}")


def unbroken_dim(charge_rows):
    """Dimension of the generators t in span(zeta, D3, PQ, A3) with q.t = 0 for every condensate q."""
    return 4 - rank([[G(x) for x in qq] for qq in charge_rows])


def charge_under(qq, t): return sum(x * y for x, y in zip(qq, t))


un1 = unbroken_dim([BIL["LL12"][0], BIL["RR12"][0]])
un2 = unbroken_dim([BIL["LL12"][0], BIL["RR12"][0], BIL["D1R1L"][0]])
D3, A3 = (0, 1, 0, 0), (0, 0, 0, 1)
stage1_keeps = all(charge_under(BIL[k][0], t) == 0 for k in ("LL12", "RR12") for t in (D3, A3))
stage2_breaks_a3 = charge_under(BIL["D1R1L"][0], A3) != 0
stage2_keeps_d3 = charge_under(BIL["D1R1L"][0], D3) == 0
check("SP01d", un1 == 2 and un2 == 1 and stage1_keeps and stage2_breaks_a3 and stage2_keeps_d3,
      f"pair condensate (Delta_LL, Delta_RR): {un1} unbroken generators (D3 and A3: {stage1_keeps}); adding the "
      f"zeta-neutral <mho_1bar mho_1> with charges {BIL['D1R1L'][0]}: {un2} unbroken generator, A3 broken "
      f"({stage2_breaks_a3}), D3 kept ({stage2_keeps_d3})")

# ----------------------------------------------------------------------------------------------------------------
# SP02: the domain-wall number.
# ----------------------------------------------------------------------------------------------------------------
def pair_values(theta_p, theta_ax, v=1.0):
    """Delta_LL and Delta_RR for theta_L = theta_+ + theta_ax and theta_R = theta_+ - theta_ax."""
    return (v * complex(math.cos(theta_p + theta_ax), math.sin(theta_p + theta_ax)),
            v * complex(math.cos(theta_p - theta_ax), math.sin(theta_p - theta_ax)))


def zeta_rotation(dl, dr, alpha, qdelta=1):
    """Gauge rotation: a field of charge q goes to exp(-i q alpha) times itself; both pairs have q_Delta = 1."""
    ph = complex(math.cos(-qdelta * alpha), math.sin(-qdelta * alpha))
    return dl * ph, dr * ph


maxdev = 0.0
for n in range(50):
    tpl, tax = 0.37 * n - 4.1, (0.113 * n * n) % (2 * math.pi)
    a1, b1 = pair_values(tpl, tax + math.pi)
    a0, b0 = zeta_rotation(*pair_values(tpl, tax), math.pi)
    maxdev = max(maxdev, abs(a1 - a0), abs(b1 - b0))
check("SP02a", maxdev < 1e-12,
      f"(theta_+, theta_ax + pi) equals the zeugon rotation by alpha = pi of (theta_+, theta_ax) on 50 points "
      f"(max deviation {maxdev:.1e}): the physical range of theta_ax is [0, pi)")

# spurion search: m_mho1 carries minus the charges of mho_1R^dag mho_1L, m_mho2 likewise; terms m_mho1^a m_mho2^b Delta_LL^c
# Delta_RR^d (a negative exponent stands for the complex conjugate) that are neutral under all four U(1).
qm1, qm2 = neg(BIL["D1R1L"][0]), neg(BIL["D2R2L"][0])
sols = []
for a in range(-2, 3):
    for b in range(-2, 3):
        for c in range(-2, 3):
            for d in range(-2, 3):
                if (a, b) == (0, 0):
                    continue
                qq = tuple(a * x + b * y + c * z + d * w
                           for x, y, z, w in zip(qm1, qm2, BIL["LL12"][0], BIL["RR12"][0]))
                if qq == (0, 0, 0, 0):
                    sols.append((a, b, c, d))
order = min(abs(a) + abs(b) for a, b, c, d in sols)
lowest = sorted(sv for sv in sols if abs(sv[0]) + abs(sv[1]) == order)
linear = [sv for sv in sols if abs(sv[0]) + abs(sv[1]) == 1]
freqs = sorted({abs(c - d) for a, b, c, d in lowest})     # theta_ax enters as exp(i (c - d) theta_ax)
check("SP02b", order == 2 and not linear and (1, 1, 1, -1) in lowest and freqs == [2],
      f"lowest invariant terms in the masses (order {order}): {lowest}; terms linear in the masses: "
      f"{linear or 'none'}; theta_ax enters as exp(+-{freqs} i theta_ax): period pi")

N = 200000
vals = [1 - math.cos(2 * math.pi * k / N) for k in range(N)]          # theta = pi k / N on [0, pi)
minima = [k for k in range(N) if vals[k] <= vals[k - 1] and vals[k] < vals[(k + 1) % N]]
check("SP02c", len(minima) == 1 and minima[0] == 0,
      f"V(theta_ax) = 1 - cos 2 theta_ax on [0, pi) ({N} points, periodic): minima at theta = "
      f"{[round(math.pi * k / N, 6) for k in minima]}: N_DW = {len(minima)}")

# ----------------------------------------------------------------------------------------------------------------
# SP03: Planck-suppressed Peccei-Quinn violation (the quality of the PQ symmetry).
# ----------------------------------------------------------------------------------------------------------------
PI2 = math.pi ** 2
DELTA_HS_A = 0.1992          # set A, HS pair amplitude, Feynman gauge, units of the cutoff [C:CS-SETA]
F_PS_A = 0.04809             # set A, CJT decay constant, units of the cutoff [C:CS-SETA]
M_AX = 1e-14                 # GeV (1e-5 eV), the benchmark of the dark-matter analysis [C:DD-MISF]
F_AX = 8.933e12              # GeV, decay constant that gives Omega h^2 = 0.120 at m_ax = 1e-5 eV [C:DD-MISF]
M_PL = 2.435e18              # GeV, reduced Planck mass (cited value of Stage 4)
LAM = F_AX / F_PS_A          # GeV, the cutoff of the benchmark


def itil(m2):
    """16 pi^2 times the Euclidean integral of 1/(k^2 + m2) over k^2 <= 1 (cutoff units), closed form."""
    return 1.0 if m2 == 0 else 1.0 - m2 * math.log1p(1.0 / m2)


v_cut = DELTA_HS_A * itil(DELTA_HS_A ** 2) / (8 * PI2)
# independent midpoint quadrature of 2 Int d^4k/(2pi)^4 Delta/(k^2+Delta^2) = (1/(8 pi^2)) Int_0^1 dk^2 k^2 Delta/(k^2+Delta^2)
nq = 200000
quad = sum(((j + 0.5) / nq) * DELTA_HS_A / (((j + 0.5) / nq) + DELTA_HS_A ** 2) for j in range(nq)) / nq / (8 * PI2)
check("SP03a", abs(v_cut - quad) / v_cut < 1e-8 and abs(LAM - 1.857e14) / 1.857e14 < 1e-3,
      f"set A: v = |<Delta_LL>| = Delta I~(Delta^2)/(8 pi^2) = {v_cut:.6e} Lambda^3 (midpoint quadrature {quad:.6e}); "
      f"benchmark cutoff Lambda = F/F_PS = {LAM:.4e} GeV")

v_gev = v_cut * LAM ** 3
cmax = M_AX ** 2 * F_AX ** 2 * M_PL ** 2 / (8 * v_gev ** 2)
check("SP03b", 1e-48 < cmax < 1e-46,
      f"v = {v_gev:.4e} GeV^3; c Delta_LL Delta_RR^dag / M_Pl^2 + h.c. adds 8|c| v^2/(M_Pl^2 F^2) to m_ax^2; it stays "
      f"below m_ax^2 = (1e-5 eV)^2 only if |c| < {cmax:.3e}")

bounds = []
for j in (1, 2, 3, 4):
    dim = 6 * j
    lg = (2 * math.log10(M_AX) + 2 * math.log10(F_AX) + (dim - 4) * math.log10(M_PL)
          - math.log10(2 * (2 * j) ** 2) - 2 * j * math.log10(v_gev))
    bounds.append((j, dim, lg))
first_ok = min(j for j, d, lg in bounds if lg >= 0)
check("SP03c", first_ok == 3 and bounds[1][2] < -16,
      "powers (Delta_LL Delta_RR^dag)^j, dimension 6j, coefficient c/M_Pl^(6j-4): log10 of the largest harmless |c| = "
      + ", ".join(f"j={j} (dim {d}): {lg:.2f}" for j, d, lg in bounds) + f"; first j with |c| = 1 allowed: {first_ok}")

# SP03d: the same bound at the four benchmark masses of Stage 4, with the cutoffs Lambda_UV = F/F_PS of axion dark
# matter (psi_i = 1) [C:DD-LAMRANGE]; and the first power j of (Delta_LL Delta_RR^dag)^j that is harmless with |c| = 1.
BENCH = [(2e-29, 6.149e17), (1e-14, 1.857e14), (1e-9, 1.045e13), (1e-7, 3.303e12)]   # (m_ax in GeV, Lambda_UV in GeV)
rows3d = []
for m_b, lam_b in BENCH:
    f_b, v_b = F_PS_A * lam_b, v_cut * lam_b ** 3
    c_b = m_b ** 2 * f_b ** 2 * M_PL ** 2 / (8 * v_b ** 2)
    lgj = lambda j: (2 * math.log10(m_b) + 2 * math.log10(f_b) + (6 * j - 4) * math.log10(M_PL)
                     - math.log10(2 * (2 * j) ** 2) - 2 * j * math.log10(v_b))
    j_ok = next(j for j in range(1, 200) if lgj(j) >= 0)
    rows3d.append((m_b * 1e9, c_b, j_ok))
ok3d = (abs(rows3d[1][1] / cmax - 1) < 2e-3 and rows3d[0][1] < 1e-89 and 1e-33 < rows3d[2][1] < 1e-31
        and 1e-27 < rows3d[3][1] < 1e-25 and [r[2] for r in rows3d][1] == 3)
check("SP03d", ok3d,
      "largest harmless |c| of c Delta_LL Delta_RR^dag/M_Pl^2 at the four benchmarks (m_ax, psi_i = 1): "
      + "; ".join(f"{m:g} eV: {c:.2e}, first harmless power j = {j} (dimension {6 * j})" for m, c, j in rows3d))

# ----------------------------------------------------------------------------------------------------------------
# SP04: the zeugon as a four-fermion force (the W/Z-analog question).
# ----------------------------------------------------------------------------------------------------------------
q = {1: F(2), 2: F(-1)}
# -(g^2/(2 M^2)) (q1 J1 + q2 J2)^2: coefficient of J_i.J_j (the cross term counted once) in units of g^2/M^2
c12 = -2 * q[1] * q[2] / 2
c11 = -q[1] ** 2 / 2
c22 = -q[2] ** 2 / 2
check("SP04a", c12 == 2 and c11 == -2 and c22 == F(-1, 2),
      f"Fermi limit of one-zeugon exchange, in units of g^2/M^2: J1.J2 {c12}, J1.J1 {c11}, J2.J2 {c22} "
      f"(the J1.J2 term has the sign of the contact term +G_4f J1.J2 of V_ds)")

# Euclidean gamma matrices in the chiral basis: gamma_4 = gamma^0, gamma_j = i gamma^j; gamma5 = diag(-1,-1,1,1)
PAULI = [[[ONE, Z0], [Z0, ONE]], [[Z0, ONE], [ONE, Z0]], [[Z0, -I1], [I1, Z0]], [[ONE, Z0], [Z0, -ONE]]]
Z2 = [[Z0, Z0], [Z0, Z0]]


def blk(a, b, c, d):
    """The 4x4 matrix with 2x2 blocks [[a, b], [c, d]]."""
    return [a[0] + b[0], a[1] + b[1], c[0] + d[0], c[1] + d[1]]


g0 = blk(Z2, PAULI[0], PAULI[0], Z2)
gM = [blk(Z2, PAULI[j], sc(PAULI[j], -ONE), Z2) for j in (1, 2, 3)]        # Minkowski gamma^j
gE = [sc(x, I1) for x in gM] + [g0]                                         # Euclidean gamma_j = i gamma^j, gamma_4
g5 = [[(G(-1) if i < 2 else ONE) if i == j else Z0 for j in range(4)] for i in range(4)]
Id4 = [[ONE if i == j else Z0 for j in range(4)] for i in range(4)]
cliff = all(meq(madd(mm(gE[m], gE[n]), mm(gE[n], gE[m])), sc(Id4, G(2 if m == n else 0)))
            for m in range(4) for n in range(4))
anti5 = all(meq(madd(mm(gE[m], g5), mm(g5, gE[m])), sc(Id4, Z0)) for m in range(4))
vec, axv = sc(Id4, Z0), sc(Id4, Z0)
for m in range(4):
    vec = madd(vec, mm(mm(gE[m], Id4), gE[m]))
    axv = madd(axv, mm(mm(mm(mm(gE[m], g5), Id4), gE[m]), g5))
is4, ism4 = meq(vec, sc(Id4, G(4))), meq(axv, sc(Id4, G(-4)))
check("SP04b", cliff and anti5 and is4 and ism4,
      f"exact Euclidean gamma algebra: Clifford relation {cliff}, gamma5 anticommutes {anti5}; gamma_mu 1 gamma_mu = 4 "
      f"(vector coupling): {is4}; gamma_mu gamma5 1 gamma_mu gamma5 = -4 (axial-vector coupling): {ism4}")

LAMBDA_A, KAPPA_A, MZ_A, K_HS_A = 0.15, 0.9, 0.08276, 1.149          # set A [C:CS-SETA]
channels = [  # name, product of the charges of the two constituents (an antiparticle carries -q)
    ("pair mho1 mho2", q[1] * q[2]), ("pair mho1 mho1", q[1] * q[1]), ("pair mho2 mho2", q[2] * q[2]),
    ("Dirac mho1bar mho1", -q[1] * q[1]), ("Dirac mho2bar mho2", -q[2] * q[2]), ("Dirac mho1bar mho2", -q[1] * q[2]),
]
rows = []
for name, prod in channels:
    attractive = prod < 0
    kap = float(abs(prod)) * LAMBDA_A / (2 * MZ_A ** 2)   # |q_a q_b| g^2 Lambda^2/(4 pi^2 M^2) with g^2 = 2 pi^2 lambda
    ladder = float(abs(prod)) / 2                          # in units of lambda (pair channel mho1 mho2 = 1)
    rows.append((name, int(prod), attractive, kap, ladder))
note("# zeugon force by channel (set A): name, charge product, sign, contact strength in kappa units (critical 1), "
     "ladder coupling in units of lambda")
for r in rows:
    note(f"#   {r[0]:22s} {r[1]:+d}  {'attractive' if r[2] else 'repulsive '}  {r[3]:8.3f}  {r[4]:.2f}")
want_att = [True, False, False, True, True, False]
ok4c = ([r[2] for r in rows] == want_att and abs(rows[0][3] - 21.9) < 0.05 and abs(rows[3][3] - 43.8) < 0.1
        and abs(rows[4][3] - 10.95) < 0.05 and [r[4] for r in rows if r[2]] == [1.0, 2.0, 0.5])
check("SP04c", ok4c,
      "zeugon force in the spin-zero channels: attractive in the pair mho1 mho2 and in the Dirac channels mho1bar mho1, "
      f"mho2bar mho2; repulsive in the other three; contact strengths (kappa units, critical 1) {rows[0][3]:.1f}, {rows[3][3]:.1f}, "
      f"{rows[4][3]:.1f}; ladder couplings lambda, 2 lambda, lambda/2; the strongest attractive channel is the "
      "Dirac channel of mho_1")

share = (K_HS_A - KAPPA_A) / K_HS_A
contact_share = rows[0][3] / (rows[0][3] + KAPPA_A)
check("SP04d", abs(share - 0.2167) < 1e-3 and contact_share > 0.95,
      f"set A, HS projected pair coupling K = {K_HS_A} = kappa {KAPPA_A} + zeugon {K_HS_A - KAPPA_A:.3f}: zeugon share "
      f"{100 * share:.1f} per cent (the contact limit would give {100 * contact_share:.1f} per cent, but it holds only "
      f"for momenta below M_zeta = {MZ_A} Lambda, while the gap equation integrates up to Lambda)")

# The gauged algebra: one generator T (the zeta charge on (mho_1, mho_2)); its commutator with itself vanishes.  A W+-
# pair would need [T3, T+-] = +-T+- with T+- nonzero, i.e. a nonzero commutator inside the gauged algebra.
T = [[G(2), Z0], [Z0, G(-1)]]
comm = [[x - y for x, y in zip(r, t)] for r, t in zip(mm(T, T), mm(T, T))]
abelian = all(x.iszero() for r in comm for x in r)
check("SP04e", abelian,
      "the gauged algebra is u(1), spanned by the zeta charge diag(2, -1): [T, T] = 0, so the only gauge boson is "
      "the zeugon and no W+- analog (which needs [T3, T+-] = +-T+- != 0) exists")

# ----------------------------------------------------------------------------------------------------------------
# SP05: anomaly coefficients.  For three U(1) currents with charges X, Y, Z the triangle coefficient is the sum of
# X Y Z over the left-handed Weyl fields minus the same sum over the right-handed ones.  With two currents of a
# non-abelian group H it is the same signed sum of X T_H(r), where T_H(r) is the Dynkin index of the field's
# representation r of H (Tr t^a t^b = T_H(r) delta^ab), times the dimension of its representation under the other
# factors; with two gravitons it is the signed sum of X.  Every dark Weyl field is a singlet of the Standard Model
# group SU(3)_c x SU(2)_L x U(1)_Y (Stage 2: the dark spinor carries no Standard Model charge).
# ----------------------------------------------------------------------------------------------------------------
LEFT, RIGHT = ("1L", "2L"), ("1R", "2R")


def anomaly(fn):
    """Sum of fn over the left-handed Weyl fields minus the sum over the right-handed ones (exact)."""
    return sum(F(fn(k)) for k in LEFT) - sum(F(fn(k)) for k in RIGHT)


def dynkin(gens):
    """T(r) from Tr(t^1 t^1) for the representation matrices gens (exact): the index of the representation."""
    t = gens[0]
    tr = sum((mm(t, t)[i][i] for i in range(len(t))), G())
    return tr.a                                     # real for hermitian generators


HALF = G(F(1, 2))
LAMBDA1 = [[Z0, ONE, Z0], [ONE, Z0, Z0], [Z0, Z0, Z0]]                 # Gell-Mann lambda_1
T_FUND = dynkin([sc(LAMBDA1, HALF)])                                   # SU(3) triplet, t = lambda/2: T = 1/2
T_SING = dynkin([[[Z0]]])                                              # singlet: the 1x1 zero matrix, T = 0
# Standard Model data of each dark Weyl field: (T under SU(3)_c, dim under SU(3)_c, T under SU(2)_L,
# dim under SU(2)_L, hypercharge Y); all are singlets
SMD = {k: (T_SING, 1, T_SING, 1, F(0)) for k in Q}
U1 = ["zeta", "D3", "PQ", "A3"]
a_zz = [anomaly(lambda k, x=x: Q[k][x] * Q[k][0] ** 2) for x in range(4)]
a_gr = [anomaly(lambda k, x=x: Q[k][x]) for x in range(4)]
a_cc = [anomaly(lambda k, x=x: Q[k][x] * SMD[k][0] * SMD[k][3]) for x in range(4)]
a_ww = [anomaly(lambda k, x=x: Q[k][x] * SMD[k][2] * SMD[k][1]) for x in range(4)]
a_yy = [anomaly(lambda k, x=x: Q[k][x] * SMD[k][4] ** 2 * SMD[k][1] * SMD[k][3]) for x in range(4)]
# contrast: the same PQ charges carried by colour triplets would give a QCD coefficient 2 x (1/2) x 2 = 2 per species
a_cc_triplet = anomaly(lambda k: Q[k][2] * T_FUND)
check("SP05a", a_zz[0] == 0 and a_gr[0] == 0 and a_cc[0] == 0 and a_ww[0] == 0 and a_yy[0] == 0,
      f"the gauged U(1)_zeta is free of anomalies: zeta^3 {a_zz[0]}, zeta-gravity-gravity {a_gr[0]}, zeta with "
      f"SU(3)_c, SU(2)_L, U(1)_Y: {a_cc[0]}, {a_ww[0]}, {a_yy[0]} (the zeta charges are vector-like)")
check("SP05b", all(x == 0 for x in a_cc + a_ww + a_yy) and T_FUND == F(1, 2) and T_SING == 0 and a_cc_triplet == 2,
      f"anomaly coefficients of zeta, D3, PQ, A3 with two gluons {[str(x) for x in a_cc]}, two SU(2)_L bosons "
      f"{[str(x) for x in a_ww]}, two hypercharge bosons {[str(x) for x in a_yy]}: every dark spinor is a Standard "
      f"Model singlet (Dynkin index {T_SING}); the method gives T = {T_FUND} for a triplet, and colour-triplet dark "
      f"spinors would give a QCD coefficient {a_cc_triplet} for PQ; so the axion has no coupling to gluons and "
      f"does not relax theta_QCD")
check("SP05c", a_zz == [0, 0, 10, 6] and a_gr == [0, 0, 4, 0],
      "anomaly coefficients with two zeugons (zeta, D3, PQ, A3): "
      f"{[str(x) for x in a_zz]}; with two gravitons: {[str(x) for x in a_gr]}: the PQ rotation multiplies "
      "Z Ztilde and R Rtilde, the A3 rotation multiplies Z Ztilde only, D3 neither")

# ----------------------------------------------------------------------------------------------------------------
# SP06: which spin-zero channels a vector exchange can make attractive (the W/Z-analog question, second part).
# ----------------------------------------------------------------------------------------------------------------
# SP06a: exact Grassmann algebra.  Generators psi[a][i] (species a = 0, 1; spinor index i = 0, 1) anticommute.
# An element is a dict {sorted tuple of generator labels: Fraction}; the product sorts the labels and records the
# sign of the permutation; a repeated label gives zero.
def gmul(x, y):
    """Product of two elements of the Grassmann algebra."""
    out = {}
    for kx, cx in x.items():
        for ky, cy in y.items():
            if set(kx) & set(ky):
                continue
            lab = list(kx + ky)
            sign = 1
            for i in range(len(lab)):                  # bubble sort, counting transpositions
                for j in range(len(lab) - 1 - i):
                    if lab[j] > lab[j + 1]:
                        lab[j], lab[j + 1] = lab[j + 1], lab[j]
                        sign = -sign
            key = tuple(lab)
            out[key] = out.get(key, F(0)) + sign * cx * cy
    return {k: v for k, v in out.items() if v != 0}


def gadd(x, y, s=1):
    """x + s y in the Grassmann algebra."""
    out = dict(x)
    for k, v in y.items():
        out[k] = out.get(k, F(0)) + s * v
    return {k: v for k, v in out.items() if v != 0}


def gen(a, i):
    """The generator psi_{a, i} (species a, spinor index i)."""
    return {(2 * a + i,): F(1)}


EPS = [[0, 1], [-1, 0]]                                  # E = i sigma_2, antisymmetric


def pair(a, b):
    """The Lorentz-scalar pair psi_a^T E psi_b of two left-handed Weyl spinors."""
    tot = {}
    for i in range(2):
        for j in range(2):
            if EPS[i][j]:
                tot = gadd(tot, {k: EPS[i][j] * v for k, v in gmul(gen(a, i), gen(b, j)).items()})
    return tot


S01, S10, S00, S11 = pair(0, 1), pair(1, 0), pair(0, 0), pair(1, 1)
singlet = gadd(S01, S10, -1)                              # eps^{ab} S_ab = S_01 - S_10
check("SP06a", S01 == S10 and not singlet and S00 and S11,
      "exact Grassmann algebra: the Lorentz-scalar pair psi_a^T E psi_b of two species is symmetric in the species "
      f"labels (S_12 = S_21: {S01 == S10}); the antisymmetric (isospin-singlet) combination vanishes identically "
      f"({'0' if not singlet else singlet}); the same-species pairs are nonzero: so for one doublet of a gauged SU(2) "
      "the spin-zero pair is an isospin triplet")

# SP06b: SU(2) exchange between two members of one doublet: T(1).T(2) = sum_A (sigma_A/2) x (sigma_A/2) on C^2 x C^2,
# exactly; eigenvalue on the symmetric (triplet) and antisymmetric (singlet) states.
def kron(A, B):
    """Kronecker product of two square matrices of Gaussian rationals."""
    n, m = len(A), len(B)
    return [[A[i // m][j // m] * B[i % m][j % m] for j in range(n * m)] for i in range(n * m)]


PAULI3 = [PAULI[1], PAULI[2], PAULI[3]]
TT = [[Z0] * 4 for _ in range(4)]
for s in PAULI3:
    TT = madd(TT, kron(sc(s, HALF), sc(s, HALF)))
sym = [[ONE], [Z0], [Z0], [Z0]]                                  # |11>, symmetric
sym2 = [[Z0], [ONE], [ONE], [Z0]]                                # |12> + |21>, symmetric
anti = [[Z0], [ONE], [-ONE], [Z0]]                               # |12> - |21>, antisymmetric
ev_t = mm(TT, sym)[0][0]
ok_t = meq(mm(TT, sym2), sc(sym2, G(F(1, 4))))
ev_s = mm(TT, anti)[1][0]
ok_s = meq(mm(TT, anti), sc(anti, G(F(-3, 4))))
check("SP06b", ev_t == G(F(1, 4)) and ok_t and ev_s == G(F(-3, 4)) and ok_s,
      f"exact: T(1).T(2) of one SU(2) doublet is {ev_t.a} on the symmetric (triplet) states and {ev_s.a} on the "
      "antisymmetric (singlet) state; a vector exchange attracts a pair only where the product of the charges is "
      "negative (SP04c), so W/Z-type exchange repels the spin-zero pair of one doublet, which is a triplet (SP06a); an "
      "extra U(1) gives both members of a doublet the same charge q and adds q^2 > 0, again repulsive")

# SP06c: for any set of neutral massive vectors v with couplings g_v and charges (q_1v, q_2v), the contact strengths
# are C_12 = -sum g_v^2 q_1v q_2v / M_v^2 (pair mho_1 mho_2) and C_ii = sum g_v^2 q_iv^2 / M_v^2 (Dirac mho_ibar
# mho_i); Cauchy-Schwarz gives |C_12| <= sqrt(C_11 C_22) <= max(C_11, C_22).  Exact check on 2000 random rational
# sets of one to four vectors; equality only when q_1 = -q_2 for every vector (then the pair carries no charge).
import random
rng = random.Random(20261208)
worst, eq_cases, viol = F(0), 0, 0
for trial in range(2000):
    nv = 1 + trial % 4
    vecs = [(F(rng.randint(1, 9), rng.randint(1, 9)), F(rng.randint(-6, 6)), F(rng.randint(-6, 6))) for _ in range(nv)]
    c12 = -sum(w * a * b for w, a, b in vecs)
    c11 = sum(w * a * a for w, a, b in vecs)
    c22 = sum(w * b * b for w, a, b in vecs)
    if c12 * c12 > c11 * c22 or (c12 > 0 and c12 > max(c11, c22)):
        viol += 1
    if c12 > 0 and c12 == max(c11, c22) and c11 > 0:
        eq_cases += 1
        if not all(a == -b for w, a, b in vecs):
            viol += 1
check("SP06c", viol == 0,
      f"exact, 2000 random sets of one to four neutral vectors: the pair coupling never exceeds the stronger Dirac "
      f"channel ({viol} violations of C_12^2 <= C_11 C_22 and C_12 <= max C_ii); in the {eq_cases} cases of equality "
      "every vector has q_1 = -q_2, so the pair is neutral and cannot give a vector its mass: a vector exchange "
      "attracts the particle-antiparticle channel at least as strongly as any charged particle-particle pair")

# ----------------------------------------------------------------------------------------------------------------
# SP07: dark charge conjugation C and the stability of the zeugon.
# The Lagrangian of Stage 2, Section 5 (Dirac kinetic terms, the zeugon coupling g q_a Z_mu J_a^mu, the bare mass
# m psibar psi and the contact term -G_4f J_1.J_2) is invariant under C if the zeugon is C-odd.  We check this with
# an exact Grassmann algebra whose coefficients are Gaussian rationals.  Generators: psi_{a,n} (species a = 0, 1;
# Dirac index n = 0..3 of the chiral basis, n = 0, 1 left-handed) has the label 4a+n; psi*_{a,n}, the component n of
# psi_a^dagger, has the label 8+4a+n.  C acts as psi -> CM psi*, psi* -> CM^* psi with CM = -i gamma^2 (phase 1); it
# is linear and keeps the order of a product.  Normal ordering is implied: the c-number anticommutators that a
# reordering of operators would produce only shift the vacuum energy and are dropped.
# ----------------------------------------------------------------------------------------------------------------
def cmul(x, y):
    """Product of two elements of the Grassmann algebra with Gaussian-rational coefficients."""
    out = {}
    for kx, cx in x.items():
        for ky, cy in y.items():
            if set(kx) & set(ky):
                continue
            lab = list(kx + ky)
            sign = 1
            for i in range(len(lab)):                  # bubble sort, counting transpositions
                for j in range(len(lab) - 1 - i):
                    if lab[j] > lab[j + 1]:
                        lab[j], lab[j + 1] = lab[j + 1], lab[j]
                        sign = -sign
            key = tuple(lab)
            out[key] = out.get(key, Z0) + G(sign) * cx * cy
    return {k: v for k, v in out.items() if not v.iszero()}


def cadd(x, y, s=ONE):
    """x + s y."""
    out = dict(x)
    for k, v in y.items():
        out[k] = out.get(k, Z0) + s * v
    return {k: v for k, v in out.items() if not v.iszero()}


def csc(x, s):
    """s x for a Gaussian rational s."""
    return {k: v * s for k, v in x.items() if not (v * s).iszero()}


def ps(a, n): return {(4 * a + n,): ONE}           # psi_{a,n}
def pst(a, n): return {(8 + 4 * a + n,): ONE}      # psi*_{a,n}


def bil(a, b, gam):
    """The bilinear psibar_a gam psi_b = sum_{m,n} psi*_{a,m} (gamma^0 gam)_{mn} psi_{b,n}."""
    xm = mm(g0, gam)
    tot = {}
    for m_ in range(4):
        for n_ in range(4):
            if not xm[m_][n_].iszero():
                tot = cadd(tot, csc(cmul(pst(a, m_), ps(b, n_)), xm[m_][n_]))
    return tot


def cdag(x):
    """Hermitian conjugate: (c g_1 ... g_n)^dagger = c^* g_n^dagger ... g_1^dagger, with psi <-> psi*."""
    tot = {}
    for k, c in x.items():
        term = {(): c.conj()}
        for lab in reversed(k):
            term = cmul(term, {((lab + 8) % 16,): ONE})
        tot = cadd(tot, term)
    return tot


CM = sc(gM[1], -I1)                                      # -i gamma^2 (gM[1] is the Minkowski gamma^2)


def cimg_gen(lab):
    """The image under C of one generator."""
    a, n = (lab % 8) // 4, lab % 4
    out = {}
    for m_ in range(4):
        if not CM[n][m_].iszero():
            out = cadd(out, csc(pst(a, m_), CM[n][m_]) if lab < 8 else csc(ps(a, m_), CM[n][m_].conj()))
    return out


def cimg(x):
    """The image under C of an element (C is linear and keeps the order of a product)."""
    tot = {}
    for k, c in x.items():
        term = {(): c}
        for lab in k:
            term = cmul(term, cimg_gen(lab))
        tot = cadd(tot, term)
    return tot


gmink = [g0] + gM                                         # gamma^0 .. gamma^3 (Minkowski, chiral basis)
conj_m = lambda A: [[x.conj() for x in r] for r in A]
cm_ok = all(meq(mm(mm(CM, conj_m(gmu)), dg(CM)), sc(gmu, G(-1))) for gmu in gmink) and meq(mm(CM, dg(CM)), Id4)
par = {}
for a in (0, 1):
    s_, p_ = bil(a, a, Id4), bil(a, a, sc(g5, I1))
    v_ = [bil(a, a, gmu) for gmu in gmink]
    ax_ = [bil(a, a, mm(gmu, g5)) for gmu in gmink]
    t_ = [bil(a, a, sc(madd(mm(gmink[m_], gmink[n_]), sc(mm(gmink[n_], gmink[m_]), G(-1))), G(0, F(1, 2))))
          for m_ in range(4) for n_ in range(m_ + 1, 4)]
    par[a] = (cimg(s_) == s_, cimg(p_) == p_, all(cimg(x) == csc(x, G(-1)) for x in v_),
              all(cimg(x) == x for x in ax_), all(cimg(x) == csc(x, G(-1)) for x in t_))
ETA = [ONE, G(-1), G(-1), G(-1)]
j1j2 = {}
for mu in range(4):
    j1j2 = cadd(j1j2, csc(cmul(bil(0, 0, gmink[mu]), bil(1, 1, gmink[mu])), ETA[mu]))
contact_even = cimg(j1j2) == j1j2 and len(j1j2) > 0
check("SP07a", cm_ok and all(all(t) for t in par.values()) and contact_even,
      "exact Grassmann algebra: CM = -i gamma^2 obeys CM gamma^mu* CM^-1 = -gamma^mu and is unitary; under C the "
      "bilinears of each species go to psibar psi -> +, psibar i gamma5 psi -> +, psibar gamma^mu psi -> -, "
      "psibar gamma^mu gamma5 psi -> +, psibar sigma^{mu nu} psi -> - (all 2 x 15 components checked); the contact term "
      f"J_1.J_2 is C-even ({contact_even}); the coupling g q_a Z_mu J_a^mu is C-invariant only if Z_mu -> -Z_mu: the "
      "bare mass, the contact term and the gauge coupling respect C, the zeugon is C-odd, and the axial (PQ, A3) "
      "currents and the pseudoscalar densities are C-even")

DLL, DRR = {}, {}
for i in range(2):
    for j in range(2):
        if EPS[i][j]:
            DLL = cadd(DLL, csc(cmul(ps(0, i), ps(1, j)), G(EPS[i][j])))
            DRR = cadd(DRR, csc(cmul(ps(0, 2 + i), ps(1, 2 + j)), G(EPS[i][j])))


def ratio_to(x, y):
    """The number r with x = r y, or None if x is not a multiple of y."""
    if not y or set(x) != set(y):
        return None
    k0 = next(iter(y))
    r = x[k0] / y[k0]
    return r if all(x[k] == r * y[k] for k in y) else None


eta1, eta2 = ratio_to(cimg(DLL), cdag(DRR)), ratio_to(cimg(DRR), cdag(DLL))
order_par = cmul(DLL, cdag(DRR))                          # Delta_LL Delta_RR^dagger: charges (0, 0, 4, 0)
theta_plus = cmul(DLL, DRR)                               # Delta_LL Delta_RR: zeta charge 2, PQ 0
ok7b = (eta1 is not None and eta2 is not None and eta1 == eta2 and (eta1 * eta1.conj()) == ONE
        and cimg(order_par) == order_par and ratio_to(cimg(theta_plus), cdag(theta_plus)) == eta1 * eta2)
check("SP07b", ok7b,
      f"exact: C maps Delta_LL to eta Delta_RR^dagger and Delta_RR to eta' Delta_LL^dagger with eta = eta' = "
      f"{eta1.a}{'+' if eta1.b >= 0 else ''}{eta1.b}i; so C maps the vacuum (|Delta_LL| = |Delta_RR|) into a vacuum that "
      "differs only by a zeugon gauge rotation, the gauge-invariant order parameter Delta_LL Delta_RR^dagger, whose phase "
      "is twice the axion, is C-even (the axion is C-even), and Delta_LL Delta_RR goes to its conjugate times "
      "eta eta' (the eaten phase theta_+ is C-odd, like the zeugon)")


# SP07c: the masses of the quasi-particles at zero momentum.  Write all fields as left-handed Weyl spinors
# chi = (mho_1L, mho_2L, (mho_1R)^c, (mho_2R)^c); the mean-field mass terms are (1/2) chi^T M chi + h.c. with the
# complex symmetric matrix M below (the LL pair joins chi_1 chi_2, the RR pair chi_3 chi_4 through its conjugate,
# the bare masses join chi_1 chi_3 and chi_2 chi_4); the masses are the singular values of M.
def mfmat(dl, dr, m1, m2):
    """The mean-field Majorana mass matrix."""
    return [[Z0, dl, m1, Z0], [dl, Z0, Z0, m2], [m1, Z0, Z0, dr.conj()], [Z0, m2, dr.conj(), Z0]]


def charpoly(A):
    """Coefficients c_0..c_n of det(lambda - A), exact (Faddeev-LeVerrier)."""
    n = len(A)
    coef = [Z0] * (n + 1)
    coef[n] = ONE
    Mk = [[Z0] * n for _ in range(n)]
    for k in range(1, n + 1):
        Mk = madd(mm(A, Mk), sc(Id4, coef[n - k + 1])) if k > 1 else [r[:] for r in Id4]
        AM = mm(A, Mk)
        tr = sum((AM[i][i] for i in range(n)), Z0)
        coef[n - k] = tr * G(F(-1, k))
    return coef


def polymul(p, q_):
    out = [Z0] * (len(p) + len(q_) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q_):
            out[i + j] = out[i + j] + x * y
    return out


rng7 = random.Random(7)
ok7c = True
for _ in range(20):
    dl = G(F(rng7.randint(-9, 9), rng7.randint(1, 5)), F(rng7.randint(-9, 9), rng7.randint(1, 5)))
    dr = G(F(rng7.randint(-9, 9), rng7.randint(1, 5)), F(rng7.randint(-9, 9), rng7.randint(1, 5)))
    M0 = mfmat(dl, dr, Z0, Z0)
    nl, nr = dl * dl.conj(), dr * dr.conj()
    want = polymul(polymul([-nl, ONE], [-nl, ONE]), polymul([-nr, ONE], [-nr, ONE]))
    ok7c = ok7c and charpoly(mm(M0, dg(M0))) == want
check("SP07c", ok7c,
      "exact, 20 random complex pair amplitudes: at m_mho = 0 the characteristic polynomial of M M^dagger is "
      "(lambda - |D_L|^2)^2 (lambda - |D_R|^2)^2, so the left- and right-handed pairs decouple; with the contact "
      "weight |Delta_LL|^2 + |Delta_RR|^2 (no cross term) the mean-field potential is a sum of one function of |D_L| "
      "and the same function of |D_R|, so the relative amplitude mode (|D_L| - |D_R|, C-odd and P-odd) has the "
      "curvature, hence the mass, of the amplitude mode (|D_L| + |D_R|)")

SIGMA0_A = 0.2328            # set A, CJT Sigma(0) in units of the cutoff [C:CS-SETA]
msig = 2 * DELTA_HS_A        # amplitude mode m_sigma = 2 Delta under the assumption AS-DERIV
c_odd_other = {"relative amplitude mode (m_sigma = 2 Delta_HS)": msig, "two quasi-particles, HS (2 Delta)": 2 * DELTA_HS_A,
               "two quasi-particles, CJT (2 Sigma(0))": 2 * SIGMA0_A}
lightest = min(c_odd_other.values())
# C-parity of a state of n_a axions and n_s amplitude modes (all C-even): (+1)^(n_a + n_s); the zeugon has -1
allowed = [(na, ns) for na in range(9) for ns in range(9) if na + ns >= 2 and (+1) ** (na + ns) == -1]
check("SP07d", MZ_A < lightest and not allowed,
      f"set A: no final state of up to 8 axions and amplitude modes (all C-even) has the C-parity -1 of the zeugon "
      f"(allowed states found: {len(allowed)}); a C-allowed decay needs a C-odd daughter, and the C-odd states other "
      f"than the zeugon are heavier: " + ", ".join(f"{k} {v:.4f}" for k, v in c_odd_other.items())
      + f", against M_zeta = {MZ_A}; the zeugon is therefore stable (it is {lightest / MZ_A:.2f} times lighter than "
      "the lightest other C-odd state)")


# SP07e: a stable zeugon in the axion scenario.  A dark sector that starts in equilibrium at T_d = M_zeta/x0 with
# xi_h = 1 (dark entropy g_d = 9 at the hot epoch, Standard Model 106.75) leaves, without annihilation, the
# equilibrium yield of the zeugon at x0.  The method is first checked on the quasi-particles of Stage 4
# (M = 4.324e13 GeV, 8 states, x0 = 56.711 gives Omega h^2 = 0.120 [C:DD-HEAVYQP]).
def ekn(n, x):
    """exp(x) K_n(x) = Int_0^inf exp(-x (cosh t - 1)) cosh(n t) dt, Simpson rule."""
    tmax = math.acosh(1 + 80 / x)
    nn = 4000
    h = tmax / nn
    s = 0.0
    for k in range(nn + 1):
        t = k * h
        w = 1 if k in (0, nn) else (4 if k % 2 else 2)
        s += w * math.exp(-x * (math.cosh(t) - 1)) * math.cosh(n * t)
    return s * h / 3


def gs_mb(x):
    """Entropy degrees of freedom of one Maxwell-Boltzmann state of mass M at x = M/T: s/((2 pi^2/45) T^3)."""
    return 45 / (4 * math.pi ** 4) * x * x * (x * ekn(1, x) + 4 * ekn(2, x)) * math.exp(-x)


M_QP_AX, M_Z_AX = 4.324e13, 1.537e13      # GeV at m_ax = 1e-5 eV [C:DD-HEAVYQP] [C:DD-MRATIO]
S0_OVER_RHOC = 2891.2 / 1.05375e-5        # s_0/(rho_crit/h^2) in 1/GeV (entropy today, critical density) [R:CI-PDG]


def omega_start(x0, mass, gstates, x_of):
    """Omega h^2 of a species left at its equilibrium yield at x0 = mass/T_d (no annihilation)."""
    td = mass / x0
    xq, xz = x_of(x0)
    gds = 1 + 8 * gs_mb(xq) + 3 * gs_mb(xz) + gs_mb(2 * xq)     # axion + quasi-particles + zeugon + amplitude
    t_sm = (gds * td ** 3 / 9.0) ** (1 / 3)                      # s_d/s_SM = 9/106.75 at the hot epoch, g_s = 106.75
    s_sm = 2 * math.pi ** 2 / 45 * 106.75 * t_sm ** 3
    n_eq = gstates / (2 * math.pi ** 2) * mass ** 2 * td * ekn(2, x0) * math.exp(-x0)
    return mass * n_eq / s_sm * S0_OVER_RHOC


RZ = MZ_A / SIGMA0_A                                              # M_zeta/M (CJT, set A)
om_qp = omega_start(56.711, M_QP_AX, 8, lambda x0: (x0, RZ * x0))
lo, hi = 20.0, 120.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if omega_start(mid, M_Z_AX, 3, lambda x0: (x0 / RZ, x0)) > 0.120:
        lo = mid
    else:
        hi = mid
x0z = 0.5 * (lo + hi)
td_z = M_Z_AX / x0z
om_z_at_qp = omega_start(M_Z_AX / (M_QP_AX / 56.711), M_Z_AX, 3, lambda x0: (x0 / RZ, x0))
check("SP07e", abs(om_qp / 0.120 - 1) < 0.02 and 50 < x0z < 60 and om_z_at_qp > 1e10,
      f"the method reproduces the quasi-particle threshold of Stage 4 (x0 = 56.711 gives Omega h^2 = {om_qp:.4f}); a "
      f"stable zeugon (3 states, M_zeta = {M_Z_AX:.4g} GeV at m_ax = 1e-5 eV) left at its equilibrium yield gives "
      f"Omega h^2 <= 0.120 only for x0 = M_zeta/T_d >= {x0z:.3f}, i.e. T_d <= {td_z:.4e} GeV = M/{M_QP_AX / td_z:.1f}; at "
      f"the quasi-particle threshold T_d = M/56.711 = {M_QP_AX / 56.711:.4e} GeV the zeugons alone would give "
      f"Omega h^2 = {om_z_at_qp:.3e}")

# ----------------------------------------------------------------------------------------------------------------
# SP08: unequal bare masses m_mho1, m_mho2 of the two species.  The quasi-particle spectrum (SP07c matrix) depends on the
# axion angle only through the combination m_mho1 m_mho2 D_L D_R^*: exact, it does not depend on the angle when m_mho1 m_mho2 = 0.
# Numerically, the height of the axion potential (fermion loop with a sharp four-momentum cutoff 1) is proportional
# to m_mho1 m_mho2 for small masses, so with m_ax -> 2 m at equal masses [C:CS-AXMASS], m_ax -> 2 sqrt(m_mho1 m_mho2).
# ----------------------------------------------------------------------------------------------------------------
units = [G(F(3, 5), F(4, 5)), G(F(5, 13), F(12, 13)), G(F(-8, 17), F(15, 17)), G(F(7, 25), F(-24, 25))]
dlt = G(F(1, 5))
ok8a = True
for m1, m2 in ((G(F(1, 50)), Z0), (Z0, G(F(1, 30))), (Z0, Z0)):
    polys = [charpoly(mm(mfmat(dlt * u, dlt, m1, m2), dg(mfmat(dlt * u, dlt, m1, m2)))) for u in units]
    ok8a = ok8a and all(p == polys[0] for p in polys)
depends = len({tuple((c.a, c.b) for c in charpoly(mm(mfmat(dlt * u, dlt, G(F(1, 50)), G(F(1, 30))),
                                                      dg(mfmat(dlt * u, dlt, G(F(1, 50)), G(F(1, 30))))))) for u in units}) > 1


def det4(A):
    """Determinant of a 4 x 4 complex matrix (floats), Gaussian elimination with partial pivoting."""
    a = [r[:] for r in A]
    d = 1 + 0j
    for c in range(4):
        p = max(range(c, 4), key=lambda r: abs(a[r][c]))
        if abs(a[p][c]) == 0:
            return 0j
        if p != c:
            a[c], a[p] = a[p], a[c]
            d = -d
        d *= a[c][c]
        for r in range(c + 1, 4):
            f = a[r][c] / a[c][c]
            for k in range(c, 4):
                a[r][k] -= f * a[c][k]
    return d


def vtheta(th, delta, m1, m2, nq=400):
    """Theta-dependent fermion-loop energy -Int_0^1 dk2 k2 ln det(k2 + M M^dagger), up to a constant factor."""
    dl, dr = delta * complex(math.cos(2 * th), math.sin(2 * th)), complex(delta, 0)
    Mf = [[0, dl, m1, 0], [dl, 0, 0, m2], [m1, 0, 0, dr.conjugate()], [0, m2, dr.conjugate(), 0]]
    MMd = [[sum(Mf[i][k] * Mf[j][k].conjugate() for k in range(4)) for j in range(4)] for i in range(4)]
    tot = 0.0
    for j in range(nq):                                   # Gauss-Legendre would do; midpoint is enough for ratios
        k2 = (j + 0.5) / nq
        A = [[MMd[i][jj] + (k2 if i == jj else 0) for jj in range(4)] for i in range(4)]
        tot -= k2 * math.log(det4(A).real)
    return tot / nq


def height(delta, m1, m2):
    """Half the peak-to-peak height B of V = A - B cos(2 theta - phi) from four angles."""
    v = [vtheta(t, delta, m1, m2) for t in (0.0, math.pi / 4, math.pi / 2, 3 * math.pi / 4)]
    return 0.5 * math.hypot(v[2] - v[0], v[3] - v[1])


mref = 1e-3 * DELTA_HS_A
b_ref = height(DELTA_HS_A, mref, mref)
rat8 = {(a_, b_): height(DELTA_HS_A, a_ * mref, b_ * mref) / b_ref / (a_ * b_) for a_, b_ in ((1, 4), (4, 1), (2, 2), (1, 9))}
b_zero = height(DELTA_HS_A, mref, 0.0)
ok8b = all(abs(r - 1) < 2e-3 for r in rat8.values()) and b_zero < 1e-12 * b_ref
check("SP08a", ok8a and depends,
      "exact: the characteristic polynomial of M M^dagger is the same at four axion angles when m_mho1 = 0, when m_mho2 = 0 "
      f"and when both vanish ({ok8a}), and depends on the angle when both are nonzero ({depends}): the axion potential "
      "vanishes identically if either species is massless")
check("SP08b", ok8b,
      f"set A pair amplitude Delta_HS = {DELTA_HS_A}, masses of order 1e-3 Delta: the height of the axion potential "
      "divided by m_mho1 m_mho2 (relative to equal masses) is "
      + ", ".join(f"{r:.5f} at (m_mho1, m_mho2) = ({a_}, {b_}) m" for (a_, b_), r in rat8.items())
      + f"; with m_mho2 = 0 it is {b_zero / b_ref:.1e} of the equal-mass value; so m_ax^2 is proportional to m_mho1 m_mho2 and, "
      "with m_ax -> 2 m at equal masses [CS-AXMASS], m_ax -> 2 sqrt(m_mho1 m_mho2): equal masses are a choice, not a "
      "requirement, and either mass alone gives no axion mass")

# ----------------------------------------------------------------------------------------------------------------
# SP09: the bound on the dark temperature ratio xi_h with the newer N_eff of the ACT DR6 analysis [R:CI-ACTNEFF],
# by the rule of Stage 4 (Delta N_eff at most two standard deviations above the measured value, Standard Model value
# 3.044, Delta N_eff = (4/7)(9 x 10.75/106.75)^(4/3) xi_h^4 for a dark sector with 9 degrees of freedom at the hot
# epoch whose entropy ends in one light boson).
# ----------------------------------------------------------------------------------------------------------------
c9 = 4 / 7 * (9 * 10.75 / 106.75) ** (4 / 3)
xi_of = lambda neff, err: ((neff + 2 * err - 3.044) / c9) ** 0.25
xi_planck, xi_act, xi_actbbn = xi_of(2.99, 0.17), xi_of(2.86, 0.13), xi_of(2.89, 0.11)
check("SP09a", abs(xi_planck - 0.8691) < 1e-4 and abs(xi_act - 0.6240) < 1e-4 and abs(xi_actbbn - 0.6024) < 1e-4,
      f"Delta N_eff = {c9:.5f} xi_h^4; xi_h <= {xi_planck:.4f} (Planck 2.99 +/- 0.17), {xi_act:.4f} (ACT DR6 2.86 +/- 0.13), "
      f"{xi_actbbn:.4f} (ACT DR6 with BBN, 2.89 +/- 0.11)")

# ----------------------------------------------------------------------------------------------------------------
# SP10: three numbers that the comparison with the seven papers quotes.
# ----------------------------------------------------------------------------------------------------------------
# SP10a: naive dimensional analysis (one scale, one coupling) writes a decay constant as f = Lambda/g* with
# 1 < g* < 4 pi.  For set A the analogue of g* is the pair amplitude divided by F.  The values are read from the
# data file of Stage 3 (first row = set A); for the constant-gap methods HS and KS, F^2 = 4 Delta^2 I_2(Delta^2)
# with I_2 = I~_2/(16 pi^2) (Pagels-Stokar with d_PS = 1), so Delta/F = 2 pi/sqrt(I~_2(Delta^2)).
def itil2(m2):
    """16 pi^2 times the Euclidean integral of 1/(k^2 + m2)^2 over k^2 <= 1 (cutoff units), closed form."""
    return math.log1p(1.0 / m2) - 1.0 / (1.0 + m2)


with open(os.path.join(ROOT, "data", "condensate", "summary.csv"), newline="") as fh:
    rowA = next(csv.DictReader(fh))
assert abs(float(rowA["kappa"]) - 0.9) < 1e-12 and abs(float(rowA["lambda"]) - 0.15) < 1e-12
gstar = {"CJT": float(rowA["CJT_Sigma0"]) / float(rowA["CJT_F"]),
         "HS": float(rowA["HS_Delta"]) / float(rowA["HS_F"]),
         "KS": float(rowA["KS_Delta"]) / float(rowA["KS_F"])}
closed = {m: 2 * math.pi / math.sqrt(itil2(float(rowA[m + "_Delta"]) ** 2)) for m in ("HS", "KS")}
ok10a = (all(1 < g < 4 * math.pi for g in gstar.values())
         and all(abs(closed[m] / gstar[m] - 1) < 1e-4 for m in closed)
         and abs(gstar["CJT"] - 4.841) < 1e-3 and abs(gstar["HS"] - 4.140) < 1e-3 and abs(gstar["KS"] - 4.037) < 1e-3)
check("SP10a", ok10a,
      "set A: pair amplitude / F = " + ", ".join(f"{g:.4f} ({m})" for m, g in gstar.items())
      + f", all between 1 and 4 pi = {4 * math.pi:.4f}; constant-gap closed form 2 pi/sqrt(I~_2(Delta^2)) = "
      + ", ".join(f"{c:.4f} ({m})" for m, c in closed.items()))

# SP10b: one-loop running of alpha_zeta.  A Weyl fermion of charge q adds (2/3) q^2 to b in
# d alpha/d ln(mu) = b alpha^2/(2 pi) (a Dirac fermion of unit charge gives the familiar 2 alpha^2/(3 pi)).
# Exact rational arithmetic in units of pi: alpha/pi = lambda/2 at the cutoff (lambda = 2 alpha_zeta/pi).
ZETA_WEYL = (2, 2, -1, -1)                                   # zeta charges of 1L, 1R, 2L, 2R
b_run = sum(F(2, 3) * q * q for q in ZETA_WEYL)
alpha_over_pi = F(15, 100) / 2                               # set A: lambda = 0.15
t_pole = 2 / (b_run * alpha_over_pi)                         # ln(mu/Lambda) at which 1/alpha reaches 0
alpha_at = lambda t: float(alpha_over_pi) * math.pi / (1 - float(b_run * alpha_over_pi) * t / 2)
check("SP10b", b_run == F(20, 3) and t_pole == 4 and abs(math.exp(t_pole) - 54.598) < 1e-3,
      f"b = (2/3) sum_Weyl zeta^2 = {b_run}; alpha_zeta(Lambda) = {float(alpha_over_pi) * math.pi:.5f}; "
      f"1/alpha reaches zero at ln(mu/Lambda) = {t_pole} exactly, mu = e^4 Lambda = {math.exp(t_pole):.3f} Lambda "
      f"(alpha_zeta = {alpha_at(1.0):.4f} at e Lambda, {alpha_at(3.0):.4f} at e^3 Lambda)")

# SP10c: tuning.  I~(u) = Int_0^1 dx x/(x + u) = 1 - u ln(1 + 1/u); the gap condition K I~(Delta^2) = 1 gives
# K - 1 = (1 - I~)/I~.  Second method: 1 - I~(u) = Int_0^1 u/(x + u) dx, by Simpson's rule in y = ln x on [-80, 0].
def one_minus_itil_quad(u, n=40000):
    """Int_0^1 u/(x + u) dx with x = e^y (Simpson's rule, y from -80 to 0); the part below e^-80 is negligible."""
    a_, b_ = -80.0, 0.0
    h = (b_ - a_) / n
    f = lambda y: u * math.exp(y) / (math.exp(y) + u)
    s_ = f(a_) + f(b_) + sum((4 if j % 2 else 2) * f(a_ + j * h) for j in range(1, n))
    return s_ * h / 3


rows10c = []
for ratio in (1e-2, 1e-3, 1e-4):
    u = ratio ** 2
    om_closed = u * math.log1p(1 / u)
    om_quad = one_minus_itil_quad(u)
    rows10c.append((ratio, om_closed / (1 - om_closed), om_quad / (1 - om_quad), u * math.log(1 / u)))
ok10c = all(abs(r[2] / r[1] - 1) < 1e-6 for r in rows10c) and abs(rows10c[2][1] - 1.842e-7) < 1e-10
check("SP10c", ok10c,
      "K - 1 needed for a pair amplitude Delta far below the cutoff (constant gap): "
      + "; ".join(f"Delta = {r:g} Lambda: {k:.4e} (quadrature {kq:.4e}; leading term u ln(1/u) = {lead:.4e})"
                  for r, k, kq, lead in rows10c))

# ----------------------------------------------------------------------------------------------------------------
# SP11: the comparison with Kim's composite axion (1985), as three later accounts describe it, and the quality of PQ
# when the completion at the cutoff produces the PQ-violating operator.
# ----------------------------------------------------------------------------------------------------------------
# SP11a: the gravitational anomaly of the axion current with any admixture of A3, D3 and zeta.  The function
# anomaly() of SP05 sums over the left-handed Dirac components minus the right-handed ones, with the charges of the
# table at the top of this file; Q[k] = (zeta, D3, PQ, A3).
GRID11 = [F(n, 3) for n in range(-9, 10)]                     # a, b, c in {-3, -8/3, ..., 3}
grav_mix = {anomaly(lambda k, a=a, b=b, c=c: Q[k][2] + a * Q[k][3] + b * Q[k][1] + c * Q[k][0])
            for a in GRID11 for b in GRID11 for c in GRID11}
zz_mix = {a: anomaly(lambda k, a=a: (Q[k][2] + a * Q[k][3]) * Q[k][0] ** 2) for a in GRID11}
zz_3m5 = anomaly(lambda k: (3 * Q[k][2] - 5 * Q[k][3]) * Q[k][0] ** 2)
gr_3m5 = anomaly(lambda k: 3 * Q[k][2] - 5 * Q[k][3])
ok11a = (grav_mix == {4} and a_gr[0] == 0 and a_gr[1] == 0 and a_gr[3] == 0
         and all(zz_mix[a] == 10 + 6 * a for a in GRID11) and zz_3m5 == 0 and gr_3m5 == 12)
check("SP11a", ok11a,
      f"gravitational anomaly of PQ + a A3 + b D3 + c zeta over {len(GRID11) ** 3} rational (a, b, c): the set of values "
      f"is {sorted(str(x) for x in grav_mix)} (zeta, D3, A3 alone: {a_gr[0]}, {a_gr[1]}, {a_gr[3]}); the zeugon "
      f"coefficient of PQ + a A3 is 10 + 6a (checked on the grid); 3 PQ - 5 A3: zeugon {zz_3m5}, gravity {gr_3m5}")


# SP11b: Kim's model.  A left-handed Weyl field is described by (rep of SU(N), rep of SU(3)_c, axial charge); a rep is
# 'F' (fundamental), 'A' (antifundamental) or '1' (singlet).  The Dynkin index T(r) is Tr(t t) for one generator t
# in the representation, from an explicit matrix: t = diag(1/2, -1/2, 0, ..., 0) in the fundamental and -t^T in the
# antifundamental; the cubic index A(r) is +1 for F, -1 for A, 0 for the singlet.
def dynkin_n(rep, n):
    """Exact Dynkin index of rep of SU(n) from the explicit Cartan generator diag(1/2, -1/2, 0, ...)."""
    if rep == "1":
        return F(0)
    t = [F(1, 2), F(-1, 2)] + [F(0)] * (n - 2)
    if rep == "A":
        t = [-x for x in t]                        # -t^T of a diagonal matrix
    return sum(x * x for x in t)


def dim_rep(rep, n):
    """Dimension of rep of SU(n)."""
    return 1 if rep == "1" else n


CUBIC = {"F": 1, "A": -1, "1": 0}
CONJ = {"F": "A", "A": "F", "1": "1"}
rows11b, ok11b = [], True
for n_ax in range(2, 11):
    def kim_fields(x_q, x_l):
        """Left-handed content: Q_L (N,3), (Q_R)^c (Nbar,3bar) with charge x_q; q_L (N,1), (q_R)^c (Nbar,1) with x_l."""
        return [("F", "F", x_q), ("A", "A", x_q), ("F", "1", x_l), ("A", "1", x_l)]

    content = [(a, b) for a, b, _ in kim_fields(1, 1)]
    vectorlike = sorted(content) == sorted((CONJ[a], CONJ[b]) for a, b in content)
    cub_n = sum(CUBIC[a] * dim_rep(b, 3) for a, b in content)
    cub_3 = sum(CUBIC[b] * dim_rep(a, n_ax) for a, b in content)

    def anomalies(fields):
        """(gravity, SU(N)^2, SU(3)^2) coefficients: signed sums of X dim, X T_N dim_3, X T_3 dim_N."""
        gr = sum(x * dim_rep(a, n_ax) * dim_rep(b, 3) for a, b, x in fields)
        nn = sum(x * dynkin_n(a, n_ax) * dim_rep(b, 3) for a, b, x in fields)
        cc = sum(x * dynkin_n(b, 3) * dim_rep(a, n_ax) for a, b, x in fields)
        return gr, nn, cc

    trl = anomalies(kim_fields(1, -3))             # the axion current Qbar g g5 Q - 3 qbar g g5 q
    sgl = anomalies(kim_fields(1, 1))              # the flavour-singlet axial current
    ok11b = ok11b and vectorlike and cub_n == 0 and cub_3 == 0 and trl == (0, 0, n_ax) \
        and sgl == (8 * n_ax, 4, n_ax)
    rows11b.append((n_ax, vectorlike, trl, sgl))
check("SP11b", ok11b,
      "Kim's content (N,3)+(Nbar,3bar)+(N,1)+(Nbar,1): vector-like and free of SU(N)^3, SU(3)^3 anomalies for N = 2..10; "
      "(gravity, SU(N)^2, SU(3)^2) of the traceless axial current and of the singlet one: "
      + "; ".join(f"N={n}: {tuple(int(x) for x in t)}, {tuple(int(x) for x in s)}" for n, v, t, s in rows11b[:3])
      + f"; ... N=10: {tuple(int(x) for x in rows11b[-1][2])}, {tuple(int(x) for x in rows11b[-1][3])}")

# SP11c: suppression by the cutoff.  In units of the cutoff, F = F_PS_A Lambda and v = v_cut Lambda^3, so the largest
# harmless |c| of c (Delta_LL Delta_RR^dag)^j / Lambda^(6j-4) is m_ax^2 F_PS_A^2 / (2 (2j)^2 v_cut^(2j) Lambda^2),
# with m_ax and Lambda in GeV.  Second route for j = 1: the SP03d bound times (Lambda/M_Pl)^2.
rows11c = []
for (m_b, lam_b), (_, c_pl, _) in zip(BENCH, rows3d):
    lg_uv = lambda j: (2 * math.log10(m_b / lam_b) + 2 * math.log10(F_PS_A)
                       - math.log10(2 * (2 * j) ** 2) - 2 * j * math.log10(v_cut))
    c_uv = 10 ** lg_uv(1)
    c_route2 = c_pl * (lam_b / M_PL) ** 2
    j_uv = next(j for j in range(1, 400) if lg_uv(j) >= 0)
    rows11c.append((m_b * 1e9, c_uv, c_route2, j_uv))
ok11c = all(abs(r[1] / r[2] - 1) < 1e-9 for r in rows11c) and abs(rows11c[1][1] - 1.74e-55) / 1.74e-55 < 1e-2
check("SP11c", ok11c,
      "largest harmless |c| of c Delta_LL Delta_RR^dag/Lambda_UV^2 (m_ax, psi_i = 1): "
      + "; ".join(f"{m:g} eV: {c:.3e} (SP03d bound x (Lambda/M_Pl)^2 = {c2:.3e}), first harmless power j = {j} "
                  f"(dimension {6 * j})" for m, c, c2, j in rows11c))

note(f"# SUMMARY: {npass} PASS, {nfail} FAIL; run time {time.time() - T0:.1f} s")
os.makedirs(os.path.join(ROOT, "reports"), exist_ok=True)
with open(os.path.join(ROOT, "reports", "papers_python.txt"), "w") as fh:
    fh.write("# papers_check (Python 3, standard library): Stage 6 checks\n")
    fh.write("\n".join(lines) + "\n")
