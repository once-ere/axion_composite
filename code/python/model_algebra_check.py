#!/usr/bin/env python3
"""model_algebra_check.py -- PROJECT axion_composite, Stage 2: an independent check, in Python with
exact Gaussian-rational arithmetic (standard library only: fractions.Fraction), of the algebra of the
dark-spinor model.  It does not share any code with the Rust program (code/rust/model_algebra) or the
Wolfram Language program (code/wolfram/model_algebra.wl).

Checks (one line each: CHECK <id> PASS|FAIL <text>):
    MA03-py   parity of the scalar pair (Sing) and of the pseudoscalar pair (C)
    MA12-py   explicit forms C = diag(E, -E), Sing = diag(-E, -E), E = i sigma_2
    MA05-py   Fierz coefficients of the particle-particle channels, exactly: c_S = c_P = 1, no S-P cross term
    MA05c-py  every particle-particle coefficient: S, P = 1, vector/axial = -(1/2) eta, tensor = 0, off-diagonal 0
    MA05b-py  Fierz coefficients of the particle-antiparticle channels, exactly: k_SS = -1, k(gch,gch) = +1
    MA06-py   anomaly sums for the zeta charges q1 = +2, q2 = -1
    MA07-py   the single-Dirac-field statement, by exact algebra: anomaly freedom forces qR = qL
    MA08-py   rank of the charge matrix of the condensates (two U(1) broken, two unbroken)
    MA10-py   custodial selection rule and rho_zeta
    MA11-py   zeugon-photon mixing sum over all fermions of three generations
    MA13a-py  the old basis {zeta, D, D3, PQ} is redundant; the new basis {zeta, D3, PQ, A3} generates all chiral phases (finite kernel of order 8)
    MA13b-py  condensate and mass-term charges; unbroken subgroup U(1)_A3 x U(1)_D3 (A3 exact only at m = 0)
    MA13f-py  the unbroken group at m = 0 is (U(1)_A3 x U(1)_D3)/Z_2: A3(pi) = D3(pi) = -1 on every chiral field
    MA13c-py  all anomaly traces of the new basis; the zeta-anomaly-free axial combination 3 PQ - 5 A3
    MA13e-py  the remaining traces with D3: Tr zeta D3 PQ = 6 and Tr zeta D3 A3 = 2 are NOT zero; the unbroken
              A3 x D3 has no pure 't Hooft anomaly
    MA04-py   the PQ rotation: U = exp(+i a gch) gives U^T Sing U = cos 2a Sing + i sin 2a C, and U = exp(-i a gch)
              gives the opposite sign of the C term (exact, at the angles with (cos a, sin a) = (3/5, 4/5), (5/13, 12/13),
              (8/17, 15/17) and (0, 1), where every entry is a Gaussian rational)
    MA13d-py  same-species pairs are repulsive in the zeugon ladder; the custodial U(1)_D3 survives dynamically

Run:   python3 code/python/model_algebra_check.py
Report: reports/model_algebra_python.txt
"""
from fractions import Fraction as F
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


class G:
    """A Gaussian rational a + i b with a, b Fractions."""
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
        d = s.a * s.a + s.b * s.b
        return G(s.a / d, -s.b / d)
    def __eq__(s, o): return s.a == o.a and s.b == o.b
    def __repr__(s): return f"{s.a}+{s.b}i"


Z, O, I = G(0), G(1), G(0, 1)


def mm(A, B):
    n = len(A)
    return [[sum((A[i][k] * B[k][j] for k in range(n)), G()) for j in range(n)] for i in range(n)]


def tp(A): return [list(r) for r in zip(*A)]
def dg(A): return [[x.conj() for x in r] for r in tp(A)]
def sc(A, z): return [[x * z for x in r] for r in A]
def ad(A, B): return [[x + y for x, y in zip(r, s)] for r, s in zip(A, B)]
def eq(A, B): return all(x == y for r, s in zip(A, B) for x, y in zip(r, s))


def block(a, b, c, d):
    return [a[0] + b[0], a[1] + b[1], c[0] + d[0], c[1] + d[1]]


s0 = [[O, Z], [Z, O]]; s1 = [[Z, O], [O, Z]]; s2 = [[Z, -I], [I, Z]]; s3 = [[O, Z], [Z, -O]]
z2 = [[Z, Z], [Z, Z]]
neg = lambda m: [[-x for x in r] for r in m]
sig = [s0, s1, s2, s3]; sigb = [s0, neg(s1), neg(s2), neg(s3)]
g = [block(z2, sig[m], sigb[m], z2) for m in range(4)]
eta = [1, -1, -1, -1]
gch = sc(mm(mm(g[0], g[1]), mm(g[2], g[3])), I)
Cm = sc(mm(g[2], g[0]), I)
Sing = mm(Cm, gch)
Id = [[O if i == j else Z for j in range(4)] for i in range(4)]

lines = []


def check(cid, ok, text):
    lines.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'} {text}")
    print(lines[-1])


# MA12: explicit block forms used by the documents: C = diag(E, -E), Sing = diag(-E, -E), E = i sigma_2 = [[0,1],[-1,0]]
E2 = [[Z, O], [-O, Z]]
def blk2(a, d):
    return [[a[0][0], a[0][1], Z, Z], [a[1][0], a[1][1], Z, Z], [Z, Z, d[0][0], d[0][1]], [Z, Z, d[1][0], d[1][1]]]
negE2 = [[-x for x in r] for r in E2]
check("MA12-py", eq(Cm, blk2(E2, negE2)) and eq(Sing, blk2(negE2, negE2)),
      "explicit forms (exact): C = diag(E, -E) and Sing = C gch = diag(-E, -E) with E = i sigma_2 = [[0,1],[-1,0]]")

# MA04-py: PQ rotation, exactly; exp(i s a gch) = cos a + i s sin a gch because gch is diagonal with entries -1, +1
ok04 = True
for (ca, sa) in ((F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)), (F(8, 17), F(15, 17)), (F(0), F(1))):
    c2, s2 = ca * ca - sa * sa, 2 * sa * ca
    for sgn in (1, -1):
        U = [[(G(ca, sgn * sa * gch[j][j].a) if i == j else Z) for j in range(4)] for i in range(4)]
        lhs = mm(mm(tp(U), Sing), U)
        rhs = ad(sc(Sing, G(c2)), sc(Cm, G(0, sgn * s2)))
        ok04 = ok04 and eq(lhs, rhs)
check("MA04-py", ok04,
      "PQ rotation (exact, four angles): U = exp(+i a gch) gives U^T Sing U = cos 2a Sing + i sin 2a C (convention of the documents); "
      "U = exp(-i a gch) gives cos 2a Sing - i sin 2a C")

check("MA03-py", eq(mm(mm(tp(g[0]), Sing), g[0]), Sing) and eq(mm(mm(tp(g[0]), Cm), g[0]), sc(Cm, -O)),
      "g0^T Sing g0 = +Sing, g0^T C g0 = -C (exact)")

# ---- Fierz: build the 256 x 256 exact system and solve it by Gauss-Jordan elimination ----
gam = [Id, gch] + g + [mm(g[m], gch) for m in range(4)]
for m in range(4):
    for n in range(m + 1, 4):
        gam.append(sc(ad(mm(g[m], g[n]), sc(mm(g[n], g[m]), -O)), G(0, F(1, 2))))
Q = [mm(Cm, x) for x in gam]
P = [mm(mm(g[0], dg(q)), tp(g[0])) for q in Q]


def T(a, b, c, d):
    return sum((g[m][a][b] * g[m][c][d] * G(eta[m]) for m in range(4)), G())


def solve(rows, rhs):
    """Exact Gauss-Jordan elimination; rows is a list of lists of G; returns the solution or None."""
    n = len(rhs)
    A = [r[:] + [v] for r, v in zip(rows, rhs)]
    for col in range(n):
        piv = next((r for r in range(col, n) if not A[r][col].iszero()), None)
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        inv = A[col][col].inv()
        A[col] = [x * inv for x in A[col]]
        nz = [k for k in range(col, n + 1) if not A[col][k].iszero()]
        for r in range(n):
            if r != col and not A[r][col].iszero():
                f = A[r][col]
                for k in nz:
                    A[r][k] = A[r][k] - f * A[col][k]
    return [A[r][n] for r in range(n)]


idx = [(a, b, c, d) for a in range(4) for b in range(4) for c in range(4) for d in range(4)]
rows = [[P[y][c][a] * Q[x][b][d] for y in range(16) for x in range(16)] for (a, b, c, d) in idx]
sol = solve(rows, [T(*t) for t in idx])
cP, cS = sol[0], sol[17]
check("MA05-py", sol is not None and cS == O and cP == O and sol[1].iszero() and sol[16].iszero(),
      f"Fierz particle-particle (exact): c_S = {cS}, c_P = {cP}, S-P cross terms {sol[1]}, {sol[16]}")

# MA05c: every particle-particle coefficient, exactly (basis order 1, gch, g^mu, g^mu gch, sigma^{mu<nu})
want = [O, O] + [G(F(-1, 2) * eta[m]) for m in range(4)] + [G(F(-1, 2) * eta[m]) for m in range(4)] + [Z] * 6
diag_ok = all(sol[x * 17] == want[x] for x in range(16))
off_ok = all(sol[y * 16 + x].iszero() for y in range(16) for x in range(16) if x != y)
check("MA05c-py", diag_ok and off_ok,
      "all particle-particle coefficients of the contact operator, exactly: S, P = 1; vector, axial-vector = -(1/2) eta_mu_mu; "
      f"tensor = 0; off-diagonal 0 (diagonal: {[str(sol[x * 17]) for x in range(16)]})")

rows2 = [[-(gam[x][a][d] * gam[y][c][b]) for x in range(16) for y in range(16)] for (a, b, c, d) in idx]
sol2 = solve(rows2, [T(*t) for t in idx])
check("MA05b-py", sol2 is not None and sol2[0] == G(-1) and sol2[17] == O,
      f"Fierz particle-antiparticle (exact): k_SS = {sol2[0]}, k(gch,gch) = {sol2[17]}")

# ---- anomalies ----
q1, q2 = 2, -1
weyl_z = [q1, -q1, q2, -q2]       # Y1L, (Y1R)^c, Y2L, (Y2R)^c
weyl_pq = [1, 1, 1, 1]
a3 = sum(z ** 3 for z in weyl_z); a1 = sum(weyl_z)
apq = sum(p * z * z for p, z in zip(weyl_pq, weyl_z)); agr = sum(weyl_pq)
check("MA06-py", a3 == 0 and a1 == 0, f"Tr Q^3 = {a3}, Tr Q = {a1}; Tr PQ Q^2 = {apq}, Tr PQ = {agr}")

# ---- MA07 by exact algebra: LH Weyl charges (qL, -qR); the condensate psibar_R psi_L has the charge
#      qL - qR, which is the same number as the gravitational anomaly Tr Q = qL + (-qR).  Anomaly freedom
#      therefore makes the condensate neutral.  Checked as an identity on a dense set of exact rationals. ----
ok7 = True
for i in range(-40, 41):
    for j in range(-40, 41):
        qL, qR = F(i, 7), F(j, 7)
        trQ = qL + (-qR)
        cond_charge = qL - qR
        if cond_charge != trQ:
            ok7 = False
        if trQ == 0 and qL ** 3 + (-qR) ** 3 == 0 and qL * qR > 0 and cond_charge != 0:
            ok7 = False
check("MA07-py", ok7, "the condensate charge qL - qR equals the gravitational anomaly Tr Q; no solution on the grid (k/7)^2, |k| <= 40")

# ---- MA08: rank of the charge matrix (exact, 4 generators x 2 phases) ----
ch = [[q1 + q2, q1 + q2], [2, 2], [0, 0], [2, -2]]   # rows: zeta, D, D3, PQ ; columns: Delta_LL, Delta_RR


def rank(M):
    M = [[F(x) for x in r] for r in M]
    rk, col = 0, 0
    nr, nc = len(M), len(M[0])
    while rk < nr and col < nc:
        piv = next((r for r in range(rk, nr) if M[r][col] != 0), None)
        if piv is None:
            col += 1
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for r in range(nr):
            if r != rk and M[r][col] != 0:
                f = M[r][col] / M[rk][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[rk])]
        rk += 1
        col += 1
    return rk


rk = rank(ch)
check("MA08-py", rk == 2 and 4 - rk == 2, f"rank of the charge matrix = {rk}: 2 broken, {4 - rk} unbroken generators")

# ---- MA10 ----
d3 = {"11": 2, "22": -2, "12": 0}; zc = {"11": 2 * q1, "22": 2 * q2, "12": q1 + q2}
allowed = [k for k in d3 if d3[k] == 0]
rho = lambda v12, v11, v22: F(zc["12"] ** 2 * v12 ** 2 + zc["11"] ** 2 * v11 ** 2 + zc["22"] ** 2 * v22 ** 2,
                              (q1 + q2) ** 2 * (v12 ** 2 + v11 ** 2 + v22 ** 2))
check("MA10-py", allowed == ["12"] and rho(1, 0, 0) == 1 and rho(10, 1, 0) == F(116, 101),
      f"only the 12 pair is D3-neutral; rho_zeta = {rho(1, 0, 0)}; with v11 = v12/10: {rho(10, 1, 0)}")

# ---- MA11: list every fermion with (q_zeta, Q_em) and sum the products ----
fermions = [(q1, F(0)), (q2, F(0))] + [(0, qe) for qe in [F(2, 3), F(-1, 3), F(-1), F(0)] * 3]
mix = sum(F(qz) * qe for qz, qe in fermions)
check("MA11-py", mix == 0, f"Sum_f q_zeta Q_em = {mix} over {len(fermions)} fermion fields")

# ---- MA13: the corrected compact group cg = U(1)_zeta x U(1)_D3 x U(1)_PQ x U(1)_A3 (modulo a finite kernel) ----
# Charges on the chiral components (Y1L, Y1R, Y2L, Y2R); a field with charge c goes to e^{-i c angle}, the convention of the
# zeta gauge transformation Y -> e^{-i q alpha} Y; PQ with parameter a is Y -> e^{+i a gch} Y, so Y_L has PQ charge +1.
ZETA = [2, 2, -1, -1]; DD = [1, 1, 1, 1]; D3 = [1, 1, -1, -1]; PQ = [1, -1, 1, -1]; A3 = [1, -1, -1, 1]
# (a) the old basis {zeta, D, D3, PQ} is redundant: zeta = D/2 + 3 D3/2 on every field, and D - 2 zeta = -3 D3
red = all(F(z) == F(d, 2) + F(3 * t, 2) for z, d, t in zip(ZETA, DD, D3)) and all(d - 2 * z == -3 * t for z, d, t in zip(ZETA, DD, D3))
rk_old = rank([ZETA, DD, D3, PQ])
def det(M):
    M = [[F(x) for x in r] for r in M]; n = len(M); dt = F(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None: return F(0)
        if piv != c: M[c], M[piv] = M[piv], M[c]; dt = -dt
        dt *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]; M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return dt
dnew = det([ZETA, D3, PQ, A3])
# kernel of the action: angles (t_zeta, t_D3, t_PQ, t_A3) = 2 pi (n_1, ..., n_4)/8 that give every chiral field the phase 1
gens = (ZETA, D3, PQ, A3)
kern = [n for n in __import__('itertools').product(range(8), repeat=4)
        if all(sum(nn * g[f] for nn, g in zip(n, gens)) % 8 == 0 for f in range(4))]
ker = len(kern) == abs(dnew) and (0, 0, 4, 4) in kern
check("MA13a-py", red and rk_old == 3 and abs(dnew) == 8 and ker,
      f"old basis redundant (zeta = D/2 + 3 D3/2 on the fields, D - 2 zeta = -3 D3; rank {rk_old}); new basis zeta, D3, PQ, A3 on (Y1L, Y1R, Y2L, Y2R): "
      f"det = {dnew}, rank 4, so the four phases generate the whole torus of chiral phases U(1)^4, with a kernel of order {len(kern)} "
      f"(angles/(2 pi/8): {kern}); it contains (PQ, A3) = (pi, pi)")
# (b) condensate charges and the unbroken subgroup: Delta_LL = Y1L Y2L, Delta_RR = Y1R Y2R
def chg(gen, i, j): return gen[i] + gen[j]
cond = [[chg(g, 0, 2), chg(g, 1, 3)] for g in (ZETA, D3, PQ, A3)]
rk_c = rank(cond)
unb = [n for n, r in zip(("zeta", "D3", "PQ", "A3"), cond) if r == [0, 0]]
# (c) Dirac mass terms Ybar_R Y_L of each species: charge = c(L) - c(R)
mass = [[g[0] - g[1], g[2] - g[3]] for g in (ZETA, D3, PQ, A3)]
unb_m = [n for n, r, c in zip(("zeta", "D3", "PQ", "A3"), mass, cond) if r == [0, 0] and c == [0, 0]]
check("MA13b-py", rk_c == 2 and unb == ["D3", "A3"] and unb_m == ["D3"] and cond[2] == [2, -2] and cond[0] == [1, 1]
      and mass == [[0, 0], [0, 0], [2, 2], [2, -2]],
      f"condensate charges (zeta, D3, PQ, A3): Delta_LL {[r[0] for r in cond]}, Delta_RR {[r[1] for r in cond]}; broken: zeta, PQ; "
      f"Dirac-mass charges c(Y_iL) - c(Y_iR) (species 1, species 2): {mass}; "
      f"unbroken: {unb} (UNK = U(1)_A3, cust = U(1)_D3); with the Dirac mass also: {unb_m} (A3 is exact only at m = 0)")
# (b') the unbroken group at m = 0 as a subgroup of cg.  (b, beta3) in units of 2 pi -> phases -(A3_f b + D3_f beta3) of the
# four chiral fields.  Exact rational arithmetic: the kernel is found by solving the congruences on the lattice (Z/24)^2,
# which contains every element of order dividing 24 (the kernel has order 2 by the determinant of the restricted map);
# the stabilizer {phases with Delta_LL and Delta_RR invariant} = {(x, y, -x, -y)} is reached from every (x, y) by an exact
# rational preimage.  This shares no code with the Rust check MA13f-rs.
import random
rng = random.Random(8122026)
ker2 = [(n1, n2) for n1 in range(24) for n2 in range(24) if all((A3[f] * n1 + D3[f] * n2) % 24 == 0 for f in range(4))]
pi_a3 = [(-1) ** (c % 2) for c in A3]; pi_d3 = [(-1) ** (c % 2) for c in D3]
Mr = [[-A3[0], -D3[0]], [-A3[1], -D3[1]]]
det2 = Mr[0][0] * Mr[1][1] - Mr[0][1] * Mr[1][0]
def fr(t):
    t = t - (t.numerator // t.denominator)
    return t
ok_inv = True
for _ in range(500):
    x, y = F(rng.randrange(10 ** 6), 10 ** 6), F(rng.randrange(10 ** 6), 10 ** 6)
    b = (Mr[1][1] * x - Mr[0][1] * y) / det2
    bt = (-Mr[1][0] * x + Mr[0][0] * y) / det2
    ph = [-(A3[f] * b + D3[f] * bt) for f in range(4)]
    ok_inv = ok_inv and all(fr(p - t) == 0 for p, t in zip(ph, (x, y, -x, -y)))
# in the stabilizer the two condensate phases vanish identically: check on the image of a grid of angles
ok_img = all(fr(-(A3[0] * F(n1, 24) + D3[0] * F(n2, 24)) - (A3[2] * F(n1, 24) + D3[2] * F(n2, 24))) == 0
             and fr(-(A3[1] * F(n1, 24) + D3[1] * F(n2, 24)) - (A3[3] * F(n1, 24) + D3[3] * F(n2, 24))) == 0
             for n1 in range(24) for n2 in range(24))
check("MA13f-py", ker2 == [(0, 0), (12, 12)] and pi_a3 == [-1] * 4 and pi_d3 == [-1] * 4 and abs(det2) == 2 and ok_inv and ok_img,
      f"unbroken group at m = 0: kernel of U(1)_A3 x U(1)_D3 -> cg on the lattice 2 pi n/24: {ker2}, i.e. (0, 0) and (pi, pi); "
      f"A3(pi) = {pi_a3}, D3(pi) = {pi_d3} on (Y1L, Y1R, Y2L, Y2R); the image leaves both condensates invariant, and every element "
      f"(x, y, -x, -y) of their stabilizer has an exact rational preimage (500 points, determinant {det2}): the unbroken group is "
      f"(U(1)_A3 x U(1)_D3)/Z_2 and no other element of cg leaves the condensates invariant")
# (d) anomalies over left-handed Weyl fields (Y1L, (Y1R)^c, Y2L, (Y2R)^c): charges of (Y_R)^c are minus those of Y_R
def weyl(g): return [g[0], -g[1], g[2], -g[3]]
z, pq, a3, d3w = weyl(ZETA), weyl(PQ), weyl(A3), weyl(D3)
tr = lambda *vs: sum(F(1) * __import__('functools').reduce(lambda x, y: x * y, t) for t in zip(*vs))
anoms = {"zeta^3": tr(z, z, z), "zeta": tr(z), "PQ zeta^2": tr(pq, z, z), "A3 zeta^2": tr(a3, z, z), "D3 zeta^2": tr(d3w, z, z),
         "PQ": tr(pq), "A3": tr(a3), "zeta PQ^2": tr(z, pq, pq), "zeta A3^2": tr(z, a3, a3), "zeta PQ A3": tr(z, pq, a3)}
comb = 3 * anoms["PQ zeta^2"] - 5 * anoms["A3 zeta^2"]
check("MA13c-py", anoms["zeta^3"] == 0 and anoms["zeta"] == 0 and anoms["PQ zeta^2"] == 10 and anoms["A3 zeta^2"] == 6
      and anoms["D3 zeta^2"] == 0 and anoms["PQ"] == 4 and anoms["A3"] == 0 and anoms["zeta PQ^2"] == 0 and anoms["zeta A3^2"] == 0
      and anoms["zeta PQ A3"] == 0 and comb == 0,
      "anomalies (LH Weyl fields): " + ", ".join(f"Tr {k} = {v}" for k, v in anoms.items()) + "; the combination 3 PQ - 5 A3 has no zeta^2 anomaly")
# (d') the remaining traces with D3 and the 't Hooft traces of the unbroken group A3 x D3
one = [1, 1, 1, 1]
an_e = {"zeta D3^2": tr(z, d3w, d3w), "zeta D3 PQ": tr(z, d3w, pq), "zeta D3 A3": tr(z, d3w, a3), "D3": tr(d3w),
        "A3^3": tr(a3, a3, a3), "A3^2 D3": tr(a3, a3, d3w), "A3 D3^2": tr(a3, d3w, d3w), "D3^3": tr(d3w, d3w, d3w)}
check("MA13e-py", [an_e[k] for k in an_e] == [0, 6, 2, 0, 0, 0, 0, 0],
      "remaining traces: " + ", ".join(f"Tr {k} = {v}" for k, v in an_e.items())
      + "; two traces linear in zeta are NOT zero (zeta D3 PQ = 6, zeta D3 A3 = 2); the unbroken A3 x D3 has no pure 't Hooft anomaly")
# (e) same-species and mixed particle-particle channels: ladder attraction is proportional to -q_a q_b; contact only in (1,2)
qs = {1: 2, 2: -1}
sgn = {(a, b): -qs[a] * qs[b] for a, b in ((1, 1), (2, 2), (1, 2))}
pa = {(a, b): qs[a] * qs[b] for a, b in ((1, 1), (2, 2), (1, 2))}   # particle-antiparticle (mbar_a m_b): +q_a q_b
check("MA13d-py", sgn[(1, 1)] < 0 and sgn[(2, 2)] < 0 and sgn[(1, 2)] == 2 and pa[(1, 1)] == 4 and pa[(2, 2)] == 1 and pa[(1, 2)] == -2,
      f"particle-particle zeugon ladder strength -q_a q_b: (1,1) {sgn[(1,1)]}, (2,2) {sgn[(2,2)]} (repulsive), (1,2) {sgn[(1,2)]} (attractive); "
      f"particle-antiparticle strength +q_a q_b: (1,1) {pa[(1,1)]}, (2,2) {pa[(2,2)]} (attractive, twice and half the pair value 2), (1,2) {pa[(1,2)]} (repulsive)")

with open(os.path.join(ROOT, "reports", "model_algebra_python.txt"), "w") as f:
    f.write("model_algebra_check.py (Python, exact Gaussian rationals)\n" + "\n".join(lines) + "\n")
