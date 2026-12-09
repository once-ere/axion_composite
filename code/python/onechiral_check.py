#!/usr/bin/env python3
"""onechiral_check.py -- PROJECT axion_composite: independent check, in a second language, of the vacuum in which only
one chirality pairs (Delta_LL != 0, Delta_RR = 0), set A (kappa 0.9, lambda 0.15), within V_CJT.

WHY: the Rust program onechiral.rs rests on one structural statement and computes three numbers per gauge.  The
statement: with zero Dirac masses the left-handed and right-handed pair sectors separate, each carrying half of the
two-sector fermion determinant, and are coupled only through the zeugon mass.  This program checks the statement with
explicit 4x4 Dirac matrices (chiral basis, Euclidean), and recomputes the numbers with the grid, numerical angular
kernel and numerical derivatives of coexist_check.py (a different grid from Rust).  Standard library only.

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/onechiral_python.txt):
  OP01  sectors: for random Euclidean momenta and pair amplitudes, the determinant of the quadratic form with the pair matrix
        Delta_L C P_L + Delta_R C P_R (see ng_det) equals f(Delta_L) f(Delta_R) det(0), f(D) = ((k^2+D^2)/k^2)^2, so that a single
        sector carries ln f = (1/2) of the two-sector L = 2 ln(P/k^4) at Delta_L = Delta_R; and the vector ladder
        map M -> sum_mu gamma_mu^T S(k)^T M S(q) gamma_mu, with massless S, sends a left-handed pair matrix C P_L to a
        left-handed one (no right-handed or mixed part), to rounding (1e-12)
  OP02  the symmetric and one-chirality vacua (values at zero momentum, zeugon masses, energies) agree with
        data/onechiral/vacua.csv (relative 1e-4, fixed before the run; the two grids differ)
  OP03  energy order V(symmetric) < V(one chirality) < 0 in both gauges
  OP04  the one-chirality vacuum is unstable towards a small Delta_RR (largest eigenvalue of the pair operator of the
        normal sector at its zeugon mass above one), and agrees with Rust to 1e-2 (the infrared end of the grids differs)
RUN: python3 code/python/onechiral_check.py
"""
import csv
import math
import os
import random
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coexist_check as cxc  # noqa: E402
import samesp_check as ssc  # noqa: E402

ROOT = cxc.ROOT
KAP, LAM = 0.9, 0.15
GAUGES = (("Feynman", 1.0), ("Landau", 0.75))
N, WK, K2 = cxc.N, cxc.WK, cxc.K2


# ------------------------------------------------------------------------------------------ Dirac matrices
def mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def tr(a):
    return [list(r) for r in zip(*a)]


def dag(a):
    return [[complex(x).conjugate() for x in r] for r in zip(*a)]


def add(*ms):
    return [[sum(m[i][j] for m in ms) for j in range(len(ms[0][0]))] for i in range(len(ms[0]))]


def sc(c, a):
    return [[c * x for x in r] for r in a]


def det(a):
    n = len(a)
    m = [list(map(complex, r)) for r in a]
    d = 1.0 + 0j
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(m[r][c]))
        if abs(m[piv][c]) == 0.0:
            return 0j
        if piv != c:
            m[c], m[piv] = m[piv], m[c]
            d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            for k in range(c, n):
                m[r][k] -= f * m[c][k]
    return d


I2 = [[1, 0], [0, 1]]
SX = [[0, 1], [1, 0]]
SY = [[0, -1j], [1j, 0]]
SZ = [[1, 0], [0, -1]]
Z2 = [[0, 0], [0, 0]]


def blk(a, b, c, d):
    return [list(a[0]) + list(b[0]), list(a[1]) + list(b[1]), list(c[0]) + list(d[0]), list(c[1]) + list(d[1])]


# Euclidean chiral basis: gamma_j = [[0, -i s_j], [i s_j, 0]], gamma_4 = [[0, 1], [1, 0]], gamma_5 = diag(1, 1, -1, -1);
# all Hermitian, {gamma_mu, gamma_nu} = 2 delta_munu
GAM = [blk(Z2, sc(-1j, s), sc(1j, s), Z2) for s in (SX, SY, SZ)] + [blk(Z2, I2, I2, Z2)]
PL = blk(I2, Z2, Z2, Z2)  # projector on gamma_5 = +1, called left-handed here
PR = blk(Z2, Z2, Z2, I2)
# charge conjugation: C gamma_mu^T C^-1 = -gamma_mu, with C = gamma_2 gamma_4 (checked in OP01)
CC = mm(GAM[1], GAM[3])


def kslash(k):
    return add(*[sc(k[m], GAM[m]) for m in range(4)])


def ng_det(k, dl, dr):
    """determinant of the Euclidean quadratic form of psi_1(k), psi_2(-k) with the pair term psi_1^T Phi psi_2 + its
    conjugate psibar_2 Phibar psibar_1^T, Phi = dl C P_L + dr C P_R, Phibar = gamma_4 Phi^dagger gamma_4^T (psibar =
    psi^dagger gamma_4).  Rows (psibar_1, psi_2^T), columns (psi_1, psibar_2^T):
        [[ i kslash, -Phibar^T ], [ -Phi^T, i kslash^T ]]   (8 x 8)
    (the kinetic term of psi_2 at momentum -k, transposed, gives + i kslash^T)"""
    ks = kslash(k)
    g4 = GAM[3]
    phi = add(sc(dl, mm(CC, PL)), sc(dr, mm(CC, PR)))
    phib = mm(mm(g4, dag(phi)), tr(g4))
    a, b, c, d = sc(1j, ks), sc(-1, tr(phib)), sc(-1, tr(phi)), sc(1j, tr(ks))
    return det([ra + rb for ra, rb in zip(a, b)] + [rc + rd for rc, rd in zip(c, d)])


def op01():
    rnd = random.Random(20261209)
    worst_c, worst_f, worst_k = 0.0, 0.0, 0.0
    cinv = dag(CC)  # C is unitary
    for m in range(4):
        lhs = mm(mm(CC, tr(GAM[m])), cinv)
        worst_c = max(worst_c, max(abs(lhs[i][j] + GAM[m][i][j]) for i in range(4) for j in range(4)))
    for _ in range(12):
        k = [rnd.uniform(-1, 1) for _ in range(4)]
        k2 = sum(x * x for x in k)
        dl, dr = rnd.uniform(0.05, 0.6), rnd.uniform(0.05, 0.6)
        d0 = ng_det(k, 0.0, 0.0)

        def f(d):
            return ((k2 + d * d) / k2) ** 2

        r = ng_det(k, dl, dr) / d0
        worst_f = max(worst_f, abs(r / (f(dl) * f(dr)) - 1.0))
        # the ladder map keeps a left-handed pair matrix left-handed
        q = [rnd.uniform(-1, 1) for _ in range(4)]
        sk, sq = kslash(k), kslash(q)  # massless propagators up to scalar factors
        ml = mm(CC, PL)
        out = add(*[mm(mm(mm(mm(tr(GAM[m]), tr(sk)), ml), sq), GAM[m]) for m in range(4)])
        size = max(abs(x) for r in out for x in r)
        offl = add(out, sc(-1, mm(mm(PL, out), PL)))
        worst_k = max(worst_k, max(abs(x) for r in offl for x in r) / max(size, 1e-300))
        # the same map applied to C (both chiralities) has the same left-handed part as for C P_L
        outs = add(*[mm(mm(mm(mm(tr(GAM[m]), tr(sk)), CC), sq), GAM[m]) for m in range(4)])
        dlb = add(mm(mm(PL, outs), PL), sc(-1, out))
        worst_k = max(worst_k, max(abs(x) for r in dlb for x in r) / max(size, 1e-300))
    return worst_c, worst_f, worst_k


# ------------------------------------------------------------------------------------------ the vacua
def kern(m2):
    rows = [cxc.row((i, m2)) for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            ks = 0.5 * (rows[i][j] / WK[j] + rows[j][i] / WK[i])
            rows[i][j], rows[j][i] = ks * WK[j], ks * WK[i]
    return rows


def vac_job(args):
    gi, h = args
    lk = GAUGES[gi][1] * LAM

    def g_of(m2, xs):
        x, _ = ssc.picard_c(kern(m2), KAP, lk, (0.0, 0.0), xs)
        return x, 2.0 * cxc.PI2 * LAM * h * cxc.f2_ps(x) - m2

    a = 0.005 * h
    xa, fa = g_of(a, [[0.3] * N, [0.0] * N, [0.0] * N])
    b = max(a + fa, 1e-12)
    xb, fb = g_of(b, xa)
    for _ in range(30):
        if abs(fb) <= 1e-9 * b or fb == fa:
            break
        c = max(b - fb * (b - a) / (fb - fa), 1e-14)
        a, fa, xa = b, fb, xb
        b = c
        xb, fb = g_of(b, xa)
    s0 = cxc.at0(KAP, lk, b, xb)[0]
    v = h * cxc.energy(xb)
    # largest eigenvalue of the pair operator of an unpaired sector at this zeugon mass
    dk = kern(b)
    hh = 1e-7
    d = [cxc.CF[0] * (cxc.lgrad(K2[j], [hh, 0.0, 0.0])[0] - cxc.lgrad(K2[j], [-hh, 0.0, 0.0])[0]) / (2 * hh)
         for j in range(N)]
    jm = [[(KAP * WK[j] + lk * dk[i][j]) * d[j] for j in range(N)] for i in range(N)]
    vec = [1.0] * N
    mu = 0.0
    for _ in range(5000):
        w = [sum(jm[i][j] * vec[j] for j in range(N)) for i in range(N)]
        nw = max(abs(x) for x in w)
        new = sum(w[i] * vec[i] for i in range(N)) / sum(x * x for x in vec)
        vec = [x / nw for x in w]
        done = abs(new - mu) < 1e-13 * abs(new)
        mu = new
        if done:
            break
    return gi, h, s0, math.sqrt(b), v, mu, abs(fb) / b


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

    note("# onechiral_check.py: independent check of the one-chirality vacuum of set A (within V_CJT)")
    wc, wf, wk = op01()
    check("OP01-py", wc < 1e-12 and wf < 1e-12 and wk < 1e-12,
          "the chiral sectors separate: C gamma_mu^T C^-1 = -gamma_mu to %.1e; the Nambu-Gorkov determinant with "
          "Delta_L C P_L + Delta_R C P_R equals ((k^2+Delta_L^2)/k^2)^2 ((k^2+Delta_R^2)/k^2)^2 times its massless value "
          "to %.1e (12 random momenta and amplitudes), so one sector carries half of L = 2 ln(P/k^4) at equal amplitudes; "
          "the vector ladder map keeps a left-handed pair matrix left-handed, and gives C and C P_L the same left-handed "
          "part, to %.1e" % (wc, wf, wk))
    rs = {}
    with open(os.path.join(ROOT, "data", "onechiral", "vacua.csv")) as f:
        for r in csv.reader(f):
            if r[0] == "grid_nodes":
                continue
            r = [float(x) for x in r]
            if r[0] == 400.0:
                rs[(r[1], int(r[2]))] = r
    with Pool() as pool:
        res = pool.map(vac_job, [(gi, h) for gi in (0, 1) for h in (1.0, 0.5)])
    e2, t2, ok3, t3, ok4, t4 = 0.0, [], True, [], True, []
    byk = {(gi, h): (s0, m, v, mu, hr) for gi, h, s0, m, v, mu, hr in res}
    for gi in (0, 1):
        for h in (1.0, 0.5):
            s0, m, v, mu, hr = byk[(gi, h)]
            rr = rs[(GAUGES[gi][1], 2 if h == 1.0 else 1)]
            d = max(abs(s0 / rr[3] - 1), abs(m / rr[4] - 1), abs(v / rr[5] - 1))
            e2 = max(e2, d)
            t2.append("%s %s: Sigma(0) %.6e (Rust %.6e), M_zeta %.6e (Rust %.6e), V %.6e (Rust %.6e), Higgs residual %.0e"
                      % (GAUGES[gi][0], "both" if h == 1.0 else "one", s0, rr[3], m, rr[4], v, rr[5], hr))
        vs, vo = byk[(gi, 1.0)][2], byk[(gi, 0.5)][2]
        ok3 &= vs < vo < 0.0
        t3.append("%s: V(both) %.6e < V(one) %.6e < 0, ratio %.4f" % (GAUGES[gi][0], vs, vo, vo / vs))
        mu = byk[(gi, 0.5)][3]
        rr = rs[(GAUGES[gi][1], 1)]
        ok4 &= mu > 1.0 and abs(mu / rr[7] - 1) < 1e-2
        t4.append("%s: %.5f (Rust %.5f)" % (GAUGES[gi][0], mu, rr[7]))
    check("OP02-py", e2 < 1e-4, "the two vacua agree with Rust (largest relative difference %.1e): %s" % (e2, "; ".join(t2)))
    check("OP03-py", ok3, "energy order: %s" % "; ".join(t3))
    check("OP04-py", ok4, "the one-chirality vacuum is unstable towards pairing the other chirality (largest eigenvalue "
          "of the pair operator of the unpaired sector at its zeugon mass): %s" % "; ".join(t4))
    lines.append("# SUMMARY %d PASS, %d FAIL (every CHECK line of this report); runtime %.1f s" %
                 (npass, nfail, time.time() - t_start))
    print(lines[-1])
    with open(os.path.join(ROOT, "reports", "onechiral_python.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
