#!/usr/bin/env python3
"""onefield_check.py -- group-theory checks of the one-field model (Stage 2, revision 8).

The dark sector has ONE quantized Dirac field mho. Its left-handed part mho_L has zeugon charge qL = 2 and its
right-handed part mho_R has qR = 1. In the language of left-handed Weyl fields the field content is mho_L (charge qL)
and (mho_R)^c (charge -qR).  Checks (exact rational arithmetic):
  OF01  anomalies of U(1)_zeta: Tr Q^3 = qL^3 - qR^3 = 7 and Tr Q = qL - qR = 1 (both nonzero)
  OF02  charges of the three Lorentz-scalar pair fields under U(1)_L, U(1)_R and U(1)_zeta:
        Phi = conj(mho_R) mho_L : (1,-1), zeta 1;  D_L = mho_L mho_L : (2,0), zeta 4;  D_R = mho_R mho_R : (0,2), zeta 2
  OF03  Goldstone count: with Phi alone the charge matrix has rank 1 and the one broken direction is not orthogonal to
        zeta (it is eaten); with Phi, D_L, D_R the rank is 2: one direction eaten, one physical
  OF04  charge factors of one-zeugon exchange: Phi channel +qL qR = 2 (attractive); D_L channel -qL^2 = -4 and D_R channel
        -qR^2 = -1 (repulsive)
  OF05  gauge-invariant operators that change the dark-fermion number: the smallest has six fields, (nL, nR) = (2, -4),
        i.e. D_L conj(D_R)^2; the bare Dirac mass (charge 1) and the Majorana masses (charges 4, 2) are not invariant
  OF06  the quartic invariant conj(Phi)^2 D_L conj(D_R) has charge 0 under U(1)_L and U(1)_R (it locks the phases)
  OF07  the map U(1)_zeta x U(1)_V -> U(1)_L x U(1)_R, (a, b) -> (2a + b, a + b), has determinant 1: an isomorphism
  OF08  anomalies with the global dark-fermion number V (L: +1, R: +1): Tr V Q^2 = 3, Tr V^2 Q = 1, Tr V^3 = 0, Tr V = 0
  OF10  Cooper phase (D_L, D_R only): rank 2 and unbroken group Z_2 x Z_2 = {(0,0),(pi,0),(0,pi),(pi,pi)}
  OF09  the phase rotations (aL, aR) that leave Phi, D_L and D_R unchanged are (0, 0) and (pi, pi) only (a Z_2,
        fermion parity), found on a grid of 24 x 24 rotations by multiples of pi/12
"""
from fractions import Fraction as F
from itertools import product

qL, qR = 2, 1
res = []


def check(cid, ok, what):
    res.append((cid, ok))
    print("CHECK %s %s  %s" % (cid, "PASS" if ok else "FAIL", what))


weyl = [qL, -qR]
check("OF01", sum(q**3 for q in weyl) == 7 and sum(weyl) == 1, "Tr Q^3 = %d, Tr Q = %d" % (sum(q**3 for q in weyl), sum(weyl)))

pairs = {"Phi": (1, -1), "D_L": (2, 0), "D_R": (0, 2)}
zch = {k: v[0] * qL + v[1] * qR for k, v in pairs.items()}
check("OF02", zch == {"Phi": 1, "D_L": 4, "D_R": 2}, "zeta charges %s" % zch)


def rank(rows):
    m = [list(map(F, r)) for r in rows]
    r = 0
    for c in range(len(m[0])):
        p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c] / m[r][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        r += 1
    return r


r1 = rank([pairs["Phi"]])
r3 = rank(list(pairs.values()))
# the unbroken direction with Phi alone is (1,1) (dark-fermion number), which has zeta charge 0 on Phi: zeta is broken
check("OF03", r1 == 1 and zch["Phi"] != 0 and r3 == 2,
      "rank with Phi alone %d (eaten by zeta, no physical Goldstone); rank with Phi, D_L, D_R %d (one eaten, one physical)" % (r1, r3))

check("OF04", (qL * qR, -qL**2, -qR**2) == (2, -4, -1), "exchange factors Phi %d, D_L %d, D_R %d" % (qL * qR, -qL**2, -qR**2))

sols = sorted([(a, b) for a, b in product(range(-8, 9), repeat=2)
               if a * qL + b * qR == 0 and a + b != 0 and (abs(a) + abs(b)) % 2 == 0], key=lambda s: abs(s[0]) + abs(s[1]))
smallest = abs(sols[0][0]) + abs(sols[0][1])
check("OF05", smallest == 6 and (2, -4) in sols and qL - qR != 0 and 2 * qL != 0 and 2 * qR != 0,
      "smallest number-violating invariant has %d fields: %s" % (smallest, sols[:2]))

op = [-2 * x + y - z for x, y, z in zip(pairs["Phi"], pairs["D_L"], pairs["D_R"])]
check("OF06", op == [0, 0], "charges of conj(Phi)^2 D_L conj(D_R) under (L, R): %s" % op)

check("OF07", 2 * 1 - 1 * 1 == 1, "det [[2, 1], [1, 1]] = %d" % (2 * 1 - 1 * 1))
V = [1, -1]   # V charges of the left-handed Weyl fields mho_L and (mho_R)^c
tr = (sum(v * q * q for v, q in zip(V, weyl)), sum(v * v * q for v, q in zip(V, weyl)), sum(v**3 for v in V), sum(V))
check("OF08", tr == (3, 1, 0, 0), "Tr V Q^2, Tr V^2 Q, Tr V^3, Tr V = %s" % (tr,))
keep = [(a, b) for a in range(24) for b in range(24)
        if all((x * a + y * b) % 24 == 0 for x, y in pairs.values())]
check("OF09", keep == [(0, 0), (12, 12)], "unbroken rotations (in units of pi/12): %s" % keep)
# OF10 the Cooper phase of revision 9 (D_L and D_R condensed, Phi = 0): rank 2 (one eaten, one physical: the axion), and
# the unbroken rotations are (0,0), (pi,0), (0,pi), (pi,pi): Z_2 x Z_2 (fermion parity and the sign of mho_L alone)
coop = {k: v for k, v in pairs.items() if k != "Phi"}
keep2 = [(a, b) for a in range(24) for b in range(24) if all((x * a + y * b) % 24 == 0 for x, y in coop.values())]
check("OF10", rank(list(coop.values())) == 2 and keep2 == [(0, 0), (0, 12), (12, 0), (12, 12)],
      "Cooper phase: rank %d; unbroken rotations (units of pi/12): %s" % (rank(list(coop.values())), keep2))
n = sum(ok for _, ok in res)
print("%d/%d checks PASS" % (n, len(res)))
