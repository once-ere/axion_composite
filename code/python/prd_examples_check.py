#!/usr/bin/env python3
"""prd_examples_check.py -- checks of the worked examples of the manuscript "Toward Quantum Gravity".

The manuscript gives explicit worked examples of the objects it uses: the bi-octonions and their Moufang identities,
the failure of associativity, the Lorentz super-loop (bi-octonions of complex norm one), the spinor charges and their
Weyl isodoublets, an isovector (isospin triplet), and the spin-zero pair operator written in the eight complex
components of the two dark spinor species.  This program checks each of them numerically with random complex numbers
(fixed seed) using only the Python standard library.  The Wolfram Language program
code/wolfram/prd_examples_check.wl checks the same statements exactly and symbolically.

Output: reports/manuscript_examples_python.txt, one line "CHECK PXnn-py PASS|FAIL ..." per check.
Run:    python3 code/python/prd_examples_check.py
"""
import cmath
import os
import random

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
random.seed(20261209)
TOL = 1e-12

# ---------- bi-quaternions: b = sum_p xi_p e_p with complex xi_p; e_j e_k = sgn(j,k,l) e_l, e_j^2 = -1 ----------
def qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3,
            a0*b1 + a1*b0 + a2*b3 - a3*b2,
            a0*b2 - a1*b3 + a2*b0 + a3*b1,
            a0*b3 + a1*b2 - a2*b1 + a3*b0)
def qbar(a):  return (a[0], -a[1], -a[2], -a[3])          # conjugate: sign of xi_1..3
def qadd(a, b): return tuple(x + y for x, y in zip(a, b))
def qsub(a, b): return tuple(x - y for x, y in zip(a, b))
def qscal(s, a): return tuple(s*x for x in a)
def qnorm(a): return sum(x*x for x in a)                  # complex norm N_LL: squares, not moduli squared
def rq(): return tuple(complex(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(4))
E = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]

# ---------- bi-octonions: x = a + b e4, Cayley-Dickson product (a + b e4)(c + d e4) = (ac - dbar b) + (d a + b cbar) e4 ----------
def omul(x, y):
    a, b = x; c, d = y
    return (qsub(qmul(a, c), qmul(qbar(d), b)), qadd(qmul(d, a), qmul(b, qbar(c))))
def onorm(x): return qnorm(x[0]) + qnorm(x[1])
def osub(x, y): return (qsub(x[0], y[0]), qsub(x[1], y[1]))
def oabs(x): return max(abs(v) for v in x[0] + x[1])
def ro(): return (rq(), rq())

# ---------- 2x2 matrices ----------
def mm(A, B): return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def mT(A): return [[A[j][i] for j in range(2)] for i in range(2)]
def mdiff(A, B): return max(abs(A[i][j] - B[i][j]) for i in range(2) for j in range(2))
def det(A): return A[0][0]*A[1][1] - A[0][1]*A[1][0]
s1 = [[0, 1], [1, 0]]; s2 = [[0, -1j], [1j, 0]]; s3 = [[1, 0], [0, -1]]; s0 = [[1, 0], [0, 1]]
def M(b):  # M_LL(b) = xi_0 sigma_0 - i xi_j sigma_j
    return [[b[0]*s0[i][j] - 1j*(b[1]*s1[i][j] + b[2]*s2[i][j] + b[3]*s3[i][j]) for j in range(2)] for i in range(2)]
Emat = [[0, 1], [-1, 0]]; Einv = [[0, -1], [1, 0]]
def psi_prime(b): return mm(Einv, mT(M(b)))               # Weyl isodoublet of the spinor charge b e4

lines, allok = [], True
def report(cid, ok, text):
    global allok
    allok &= ok
    lines.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'} {text}")

# PX01: the three Moufang identities and the alternative laws hold for random bi-octonions
r1 = r2 = r3 = r4 = 0.0
for _ in range(200):
    x, y, z = ro(), ro(), ro()
    r1 = max(r1, oabs(osub(omul(z, omul(x, omul(z, y))), omul(omul(omul(z, x), z), y))))
    r2 = max(r2, oabs(osub(omul(omul(omul(x, z), y), z), omul(x, omul(z, omul(y, z))))))
    r3 = max(r3, oabs(osub(omul(omul(z, x), omul(y, z)), omul(omul(z, omul(x, y)), z))))
    r4 = max(r4, oabs(osub(omul(omul(x, x), y), omul(x, omul(x, y)))), oabs(osub(omul(omul(y, x), x), omul(y, omul(x, x)))))
report("PX01-py", max(r1, r2, r3, r4) < 1e-9,
       f"Moufang identities z(x(zy)) = ((zx)z)y ({r1:.1e}), ((xz)y)z = x(z(yz)) ({r2:.1e}), (zx)(yz) = (z(xy))z ({r3:.1e}) "
       f"and the alternative laws (xx)y = x(xy), (yx)x = y(xx) ({r4:.1e}) for 200 random triples of bi-octonions")

# PX02: associativity fails: (e1 e2) e4 = e3 e4 but e1 (e2 e4) = -e3 e4; random triples give an associator of size O(1)
zero = (0, 0, 0, 0)
o_e1, o_e2, o_e4 = (E[1], zero), (E[2], zero), (zero, E[0])
lhs = omul(omul(o_e1, o_e2), o_e4); rhs = omul(o_e1, omul(o_e2, o_e4))
e3e4 = (zero, E[3])
ok2 = oabs(osub(lhs, e3e4)) < TOL and oabs(osub(rhs, ((0,)*4, qscal(-1, E[3])))) < TOL
x, y, z = ro(), ro(), ro()
assoc = oabs(osub(omul(omul(x, y), z), omul(x, omul(y, z))))
# the bi-quaternions alone are associative
a, b, c = rq(), rq(), rq()
qa = max(abs(u - v) for u, v in zip(qmul(qmul(a, b), c), qmul(a, qmul(b, c))))
report("PX02-py", ok2 and assoc > 0.1 and qa < 1e-12,
       f"(e1 e2) e4 = e3 e4 and e1 (e2 e4) = -e3 e4; associator of a random triple of bi-octonions {assoc:.3f}; "
       f"associator of bi-quaternions {qa:.1e}")

# PX03: the complex norm is multiplicative, so the bi-octonions of complex norm 1 are closed under the product;
# every x with N(x) != 0 has the two-sided inverse xbar/N(x), and the unit e0 is the identity: a Moufang loop
rn = rinv = 0.0
for _ in range(200):
    x, y = ro(), ro()
    rn = max(rn, abs(onorm(omul(x, y)) - onorm(x)*onorm(y)))
    n = onorm(x); xb = (qscal(1/n, qbar(x[0])), qscal(-1/n, x[1]))   # conjugate of a + b e4 is abar - b e4
    one = (E[0], zero)
    rinv = max(rinv, oabs(osub(omul(x, xb), one)), oabs(osub(omul(xb, x), one)))
report("PX03-py", rn < 1e-9 and rinv < 1e-9,
       f"N(xy) = N(x) N(y) ({rn:.1e}); x (xbar/N(x)) = (xbar/N(x)) x = e0 ({rinv:.1e}); 200 random pairs")

# PX04: spinor charges b e4: the eight real elements e_p e4 and i e_p e4 are linearly independent over the reals
# (rank of the 8x16 real matrix of their components is 8); and the unit bi-quaternion g acts by b e4 -> (b gbar) e4,
# which keeps the product with any bi-octonion (the map phi_{g,e0} is an automorphism)
vecs = []
for p in range(4):
    for s in (1, 1j):
        b = qscal(s, E[p])
        comp = []
        for v in b: comp += [v.real, v.imag]
        vecs.append(comp)
def rank(rows):
    rows = [r[:] for r in rows]; rk = 0; ncol = len(rows[0])
    for col in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if abs(rows[i][col]) > 1e-12), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        for i in range(len(rows)):
            if i != rk and abs(rows[i][col]) > 1e-12:
                f = rows[i][col]/rows[rk][col]
                rows[i] = [u - f*w for u, w in zip(rows[i], rows[rk])]
        rk += 1
    return rk
def unit_q():
    q = rq(); n = cmath.sqrt(qnorm(q)); return qscal(1/n, q)
g = unit_q()
def phi(x): return (qmul(qmul(g, x[0]), qbar(g)), qmul(x[1], qbar(g)))
ra = 0.0
for _ in range(100):
    x, y = ro(), ro()
    ra = max(ra, oabs(osub(phi(omul(x, y)), omul(phi(x), phi(y)))))
rk = rank(vecs)
report("PX04-py", rk == 8 and ra < 1e-9,
       f"the eight spinor charges e_p e4, i e_p e4 (p = 0..3) have real rank {rk}; phi_g(a + b e4) = g a gbar + (b gbar) e4 "
       f"keeps the product for a random unit bi-quaternion g ({ra:.1e}); N(g) = {qnorm(g):.12f}")

# PX05: Weyl isodoublet psi'(b) = E^-1 M(b)^T: under b -> b gbar it becomes M(g) psi'(b), so each column is a
# right-handed two-component spinor; under the isospin rotation b -> v b (v a unit real quaternion) it becomes
# psi'(b) M(v)^T, which mixes the two columns with an SU(2) matrix: the two columns are an isodoublet
b = rq(); g = unit_q()
r5a = mdiff(psi_prime(qmul(b, qbar(g))), mm(M(g), psi_prime(b)))
vr = [random.gauss(0, 1) for _ in range(4)]; nv = sum(t*t for t in vr) ** 0.5; v = tuple(complex(t/nv) for t in vr)
Mv = M(v); MvT = mT(Mv)
r5b = mdiff(psi_prime(qmul(v, b)), mm(psi_prime(b), MvT))
unit = mdiff(mm(Mv, [[Mv[j][i].conjugate() for j in range(2)] for i in range(2)]), s0)
report("PX05-py", r5a < 1e-12 and r5b < 1e-12 and unit < 1e-12 and abs(det(M(g)) - 1) < 1e-12,
       f"psi'(b gbar) = M(g) psi'(b) ({r5a:.1e}); psi'(v b) = psi'(b) M(v)^T ({r5b:.1e}) with M(v) unitary ({unit:.1e}) "
       f"and det M(g) = 1 ({abs(det(M(g))-1):.1e})")

# PX06: isovector (isospin triplet): for a unit real quaternion v, u -> v u vbar on the pure real quaternions is a
# rotation R(v) in SO(3) (orthogonal, determinant +1), and R(v) = R(-v): SU(2) acts on the triplet through SO(3)
def R_of(v):
    cols = []
    for j in (1, 2, 3):
        w = qmul(qmul(v, E[j]), qbar(v)); cols.append([w[1].real, w[2].real, w[3].real])
    return [[cols[j][i] for j in range(3)] for i in range(3)]
R = R_of(v); Rm = R_of(qscal(-1, v))
orth = max(abs(sum(R[k][i]*R[k][j] for k in range(3)) - (1 if i == j else 0)) for i in range(3) for j in range(3))
d3 = (R[0][0]*(R[1][1]*R[2][2]-R[1][2]*R[2][1]) - R[0][1]*(R[1][0]*R[2][2]-R[1][2]*R[2][0]) + R[0][2]*(R[1][0]*R[2][1]-R[1][1]*R[2][0]))
same = max(abs(R[i][j] - Rm[i][j]) for i in range(3) for j in range(3))
report("PX06-py", orth < 1e-12 and abs(d3 - 1) < 1e-12 and same < 1e-15,
       f"R(v)^T R(v) = 1 ({orth:.1e}), det R(v) = {d3:.15f}, R(-v) = R(v) ({same:.1e})")

# PX07: the spin-zero pair operator in components.  With Sing = diag(-E, -E), E = [[0,1],[-1,0]], the bilinear form
# mho1^T Sing mho2 has the coefficient matrix with entries (1,2) = -1, (2,1) = +1, (3,4) = -1, (4,3) = +1, so
# Delta_S = -(m1_1 m2_2 - m1_2 m2_1) - (m1_3 m2_4 - m1_4 m2_3); the matrix is antisymmetric and S^T Sing S = Sing
# for the spinor matrix S = diag(M(gtilde), M(g)) of a random unit bi-quaternion
Sing = [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
want = {(0, 1): -1, (1, 0): 1, (2, 3): -1, (3, 2): 1}
okc = all(Sing[i][j] == want.get((i, j), 0) for i in range(4) for j in range(4))
anti = all(Sing[i][j] == -Sing[j][i] for i in range(4) for j in range(4))
g = unit_q(); gt = tuple(x.conjugate() for x in g)
A, B = M(gt), M(g)
S = [[A[0][0], A[0][1], 0, 0], [A[1][0], A[1][1], 0, 0], [0, 0, B[0][0], B[0][1]], [0, 0, B[1][0], B[1][1]]]
StSS = [[sum(S[k][i]*Sing[k][l]*S[l][j] for k in range(4) for l in range(4)) for j in range(4)] for i in range(4)]
rl = max(abs(StSS[i][j] - Sing[i][j]) for i in range(4) for j in range(4))
report("PX07-py", okc and anti and rl < 1e-12,
       f"Delta_S = -(m1_1 m2_2 - m1_2 m2_1) - (m1_3 m2_4 - m1_4 m2_3) from Sing = diag(-E,-E); Sing antisymmetric; "
       f"S^T Sing S = Sing for a random unit bi-quaternion ({rl:.1e})")

out = os.path.join(ROOT, "reports", "manuscript_examples_python.txt")
with open(out, "w", encoding="utf-8") as f:
    f.write("# prd_examples_check.py (Python): worked examples of the manuscript Toward Quantum Gravity.\n")
    f.write("# Random complex numbers with a fixed seed; standard library only; independent of code/wolfram/prd_examples_check.wl.\n")
    f.write("\n".join(lines) + "\n")
    f.write(f"SUMMARY {sum(1 for l in lines if ' PASS ' in l)}/{len(lines)} PASS\n")
print("\n".join(lines)); print("ALL PASS" if allok else "SOME FAIL")
