#!/usr/bin/env python3
"""samesp_check.py -- PROJECT axion_composite: independent check, in a second language, of the limits on four-fermion
terms of ONE species, G_11 J_1.J_1 and G_22 J_2.J_2 (r_i = -G_ii/G_4f), that set A (kappa 0.9, lambda 0.15) tolerates.

WHY: the Rust programs give two kinds of limits.  (1) The channels program (check CH10) finds, with a rank formula, the
r_i at which a pair of one species or a particle-antiparticle channel of one species becomes unstable in the normal
vacuum: the operator B_i = lam_i A + r_i kappa A_contact (lam_1 = lambda, lam_2 = lambda/4) reaches the eigenvalue
-1/2 or +1/2.  (2) The program samesp finds the r_i at which the paired vacuum becomes linearly unstable towards a Dirac
mass and at which the pure Dirac-mass phase reaches the energy of the paired vacuum.  This program repeats both by other
routes.  (1) On the small grid of the channel cross-check, with the operators built by channels_check.py, it finds the
limits by BISECTION on the eigenvalues of B_i(r) computed directly with the QR solver of channels_check.py (no rank
formula).  (2) With the grid, numerical angular kernel and numerical derivatives of coexist_check.py, it solves the
paired vacuum with its own zeugon mass (Higgs relation); it finds the stability limit from the rank-one form of the
constant mass kernel (the mass block of the linearized map is built column by column from central differences, and
the limit is c = 1/(w^T (1 - T0)^{-1} u), see stability_limit), where Rust bisects on the largest eigenvalue; and it
finds the energy limit by regula falsi on the energy of the pure mass phase, solved by damped iteration.  Standard
library only.

THE CONTACT KERNEL OF THE MASS CHANNEL: m_i(p) = Int dk^2 k^2 [c_i + f_i lam_k Dbar(p,k;M^2)] S_i(k), c_i = 2 r_i kappa,
f_1 = 2, f_2 = 1/2 (header of samesp.rs).

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/samesp_python.txt):
  SP01  the normal-vacuum windows (r_dn, r_up) of every channel, species and gauge (massless zeugon) on the small grid
        agree with data/channels/small_same_species_contact.csv (relative 1e-6; a limit above 1e6 in size in both
        programs counts as no limit), and B_i is inside the bounds that apply at r = 0
        (-1/2 for every channel, +1/2 for every channel but the Dirac masses J0-even and J0-even-g5)
  SP02  the stability limits of the paired vacuum for G_11 alone and G_22 alone, both gauges, agree with
        data/samesp/thresholds.csv (relative 1e-3, fixed before the run)
  SP03  the energy limits (the pure mass phase reaches the paired energy) agree with the same file (relative 1e-3)
  SP04  for every ray and gauge the energy limit lies below the stability limit (the first limit met is the energy)
  SP05  at 0.98 of the smaller limit the eight starts of the coexistence check reach no vacuum with both a pair
        amplitude and a mass, and the paired vacuum is the lowest (the Rust check SS05 in a second language)
RUN: python3 code/python/samesp_check.py   (a few minutes; uses the cores of the machine)
"""
import csv
import math
import os
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import channels_check as chc  # noqa: E402  (operators of the channels and the QR solver)
import coexist_check as cxc  # noqa: E402  (grid, angular kernel, local functions of the coexistence check)

ROOT = cxc.ROOT
KAP, LAM = 0.9, 0.15
GAUGES = (("Feynman", 1.0), ("Landau", 0.75))
RAYS = (("G_11 only", 1.0, 0.0), ("G_22 only", 0.0, 1.0))
N = cxc.N
WK, K2 = cxc.WK, cxc.K2


# ------------------------------------------------------------------------------------------ (1) normal-vacuum windows
def window_job(args):
    name, sp, xi, k2s, wk2s = args
    az, _ = chc.build_operator(name, k2s, wk2s, 0.0, xi, 16)
    ac, _ = chc.build_operator(name, k2s, wk2s, 0.0, 1.0, 16, contact=True)
    li = LAM if sp == 1 else 0.25 * LAM
    upper = not name.startswith('J0-even')

    def worst(r):
        """how far B(r) is outside: max over the bounds in use of (eigenvalue - 1/2) or (-1/2 - eigenvalue)"""
        b = [[li * x + r * KAP * y for x, y in zip(r1, r2)] for r1, r2 in zip(az, ac)]
        mx, mn = chc.real_extremes(b)
        v = -math.inf
        if mn is not None:
            v = max(v, -0.5 - mn)
        if upper and mx is not None:
            v = max(v, mx - 0.5)
        return v

    def edge(sign):
        if worst(0.0) >= 0.0:
            return None
        hi = 0.25
        while worst(sign * hi) < 0.0 and hi < 1e4:
            hi *= 2.0
        if worst(sign * hi) < 0.0:
            return sign * math.inf
        lo = 0.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if worst(sign * mid) < 0.0:
                lo = mid
            else:
                hi = mid
        return sign * 0.5 * (lo + hi)

    return name, sp, xi, worst(0.0), edge(-1.0), edge(1.0)


# ------------------------------------------------------------------------------------------ (2) the paired vacuum
def rhs_c(dk, kappa, lk, cm, x):
    """right-hand sides of the three gap equations with the constant mass kernels cm = (c_1, c_2)"""
    out = cxc.rhs(dk, kappa, lk, x)
    s = cxc.svec(x)
    for c in (1, 2):
        if cm[c - 1] != 0.0:
            add = cm[c - 1] * sum(WK[j] * s[j][c] for j in range(N))
            out[c] = [v + add for v in out[c]]
    return out


def picard_c(dk, kappa, lk, cm, x, iters=200000, damp=0.5, tol=1e-11):
    for it in range(iters):
        m = rhs_c(dk, kappa, lk, cm, x)
        diff = max(abs(m[c][i] - x[c][i]) for c in range(3) for i in range(N))
        size = max(max(abs(v) for v in x[c]) for c in range(3)) or 1e-12
        x = [[(1.0 - damp) * x[c][i] + damp * m[c][i] for i in range(N)] for c in range(3)]
        x = [[0.0 if abs(v) < 1e-14 else v for v in x[c]] for c in range(3)]
        if diff < tol * max(size, 1e-12):
            return x, True
    return x, False


def mass_block(dk, kappa, lk, x):
    """the mass block T0 (2N x 2N) of the linearized map at the paired vacuum without contact terms, by central
    differences of rhs_c column by column, and the derivatives dS_c/dm_e (c, e = 1, 2) at every node"""
    size = max(abs(v) for v in x[0])
    h = 1e-7 * size
    cols = []
    for e in (1, 2):
        for j in range(N):
            xp = [list(x[0]), list(x[1]), list(x[2])]
            xm = [list(x[0]), list(x[1]), list(x[2])]
            xp[e][j] += h
            xm[e][j] -= h
            mp, mm = rhs_c(dk, kappa, lk, (0.0, 0.0), xp), rhs_c(dk, kappa, lk, (0.0, 0.0), xm)
            cols.append([(mp[c][i] - mm[c][i]) / (2.0 * h) for c in (1, 2) for i in range(N)])
    t0 = [[cols[col][row] for col in range(2 * N)] for row in range(2 * N)]
    ds = []
    for j in range(N):
        g = []
        for c in (1, 2):
            for e in (1, 2):
                xs = [x[0][j], x[1][j], x[2][j]]
                up, dn = list(xs), list(xs)
                up[e] += h
                dn[e] -= h
                gu, gd = cxc.lgrad(K2[j], up), cxc.lgrad(K2[j], dn)
                g.append(cxc.CF[c] * (gu[c] - gd[c]) / (2.0 * h))
        ds.append(g)
    return t0, ds


def solve_lin(a, b):
    """solve a x = b by Gaussian elimination with partial pivoting"""
    n = len(a)
    m = [list(r) + [bb] for r, bb in zip(a, b)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(m[r][c]))
        m[c], m[piv] = m[piv], m[c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            if f != 0.0:
                for k in range(c, n + 1):
                    m[r][k] -= f * m[c][k]
    x = [0.0] * n
    for c in range(n - 1, -1, -1):
        x[c] = (m[c][n] - sum(m[c][k] * x[k] for k in range(c + 1, n))) / m[c][c]
    return x


def stability_limit(t0, ds, species):
    """the constant kernel c of one species adds the rank-one term u w^T to the mass block: u = 1 on the rows of that
    species, w = (WK_j dS_c/dm_1, WK_j dS_c/dm_2); 1 is an eigenvalue of T0 + c u w^T exactly when
    c = 1/(w^T (1 - T0)^{-1} u)"""
    c = species - 1
    u = [1.0 if (row // N) == c else 0.0 for row in range(2 * N)]
    w = [WK[j] * ds[j][2 * c + 0] for j in range(N)] + [WK[j] * ds[j][2 * c + 1] for j in range(N)]
    a = [[(1.0 if i == j else 0.0) - t0[i][j] for j in range(2 * N)] for i in range(2 * N)]
    y = solve_lin(a, u)
    return 1.0 / sum(wi * yi for wi, yi in zip(w, y))


def paired_job(args):
    """the paired vacuum of set A in one gauge, with the zeugon mass of the Higgs relation (secant on M^2)"""
    gi, = args
    lk = GAUGES[gi][1] * LAM
    cache = {}

    def kern(m2):
        if m2 not in cache:
            rows = [cxc.row((i, m2)) for i in range(N)]
            for i in range(N):
                for j in range(i + 1, N):
                    ks = 0.5 * (rows[i][j] / WK[j] + rows[j][i] / WK[i])
                    rows[i][j], rows[j][i] = ks * WK[j], ks * WK[i]
            cache[m2] = rows
        return cache[m2]

    def g_of(m2, xs):
        x, _ = picard_c(kern(m2), KAP, lk, (0.0, 0.0), xs)
        return x, 2.0 * cxc.PI2 * LAM * cxc.f2_ps(x) - m2

    a = 0.005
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
    return gi, b, xb, cxc.energy(xb), kern(b), kern(0.0)


def limit_job(args):
    """stability and energy limits of one gauge and ray"""
    gi, ray, m2, x, v_pair, dk_m, dk_0 = args
    lk = GAUGES[gi][1] * LAM
    a, b = RAYS[ray][1], RAYS[ray][2]
    t0, ds = mass_block(dk_m, KAP, lk, x)
    species = 1 if a > 0 else 2
    t_stab = stability_limit(t0, ds, species) / (2.0 * KAP)

    def cm(t):
        return (2.0 * KAP * t * a, 2.0 * KAP * t * b)

    x0 = [[0.0] * N, [0.3 if a > 0 else 0.0] * N, [0.0 if a > 0 else 0.3] * N]

    def dv(t):
        xm, ok = picard_c(dk_0, KAP, lk, cm(t), x0)
        return (v_pair - cxc.energy(xm)) / abs(v_pair)

    # bracket, then the Illinois variant of regula falsi
    lo, flo = 0.0, dv(0.0)
    hi = 0.25
    fhi = dv(hi)
    while fhi < 0.0 and hi < 64.0:
        lo, flo = hi, fhi
        hi *= 2.0
        fhi = dv(hi)
    side = 0
    t_en = hi
    for _ in range(60):
        t_en = (lo * fhi - hi * flo) / (fhi - flo)
        f = dv(t_en)
        if abs(f) < 1e-9 or (hi - lo) < 1e-9 * hi:
            break
        if f < 0.0:
            lo, flo = t_en, f
            if side == -1:
                fhi *= 0.5
            side = -1
        else:
            hi, fhi = t_en, f
            if side == 1:
                flo *= 0.5
            side = 1
    return gi, ray, t_stab, t_en


def coexist_job(args):
    """the eight starts of the coexistence check at strength t of one ray: (kinds reached, energies)"""
    gi, ray, t, m2, dk_m, dk_0 = args
    lk = GAUGES[gi][1] * LAM
    cm = (2.0 * KAP * t * RAYS[ray][1], 2.0 * KAP * t * RAYS[ray][2])
    out = []
    for st, (d, a, b) in enumerate(cxc.STARTS):
        x = [[d] * N, [a] * N, [b] * N]
        dk, mm = (dk_m, m2) if d > 0.0 else (dk_0, 0.0)
        x, ok = picard_c(dk, KAP, lk, cm, x)
        a0 = at0_c(KAP, lk, mm, cm, x)
        if cxc.kind_of(a0) in (0, 2) and mm > 0.0:
            x, ok = picard_c(dk_0, KAP, lk, cm, x)
            mm = 0.0
            a0 = at0_c(KAP, lk, mm, cm, x)
        out.append((st, cxc.kind_of(a0), cxc.energy(x), ok))
    return gi, ray, t, out


def at0_c(kappa, lk, m2, cm, x):
    a0 = cxc.at0(kappa, lk, m2, x)
    s = cxc.svec(x)
    for c in (1, 2):
        a0[c] += cm[c - 1] * sum(WK[j] * s[j][c] for j in range(N))
    return a0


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

    note("# samesp_check.py: independent check of the limits on four-fermion terms of one species (set A)")
    with open(os.path.join(ROOT, "data", "channels", "small_grid.csv")) as f:
        rows = list(csv.DictReader(f))
    k2s = [float(r['k2']) for r in rows]
    wk2s = [float(r['wk2']) for r in rows]
    with open(os.path.join(ROOT, "data", "channels", "small_same_species_contact.csv")) as f:
        rs = {(r['channel'], int(r['species']), float(r['xi'])): (float(r['r_dn']), float(r['r_up']))
              for r in csv.DictReader(f)}
    with open(os.path.join(ROOT, "data", "samesp", "thresholds.csv")) as f:
        th = [[float(v) for v in ln.split(",")] for ln in f.read().splitlines()[1:]]
    th = {(r[1], int(r[2])): (r[3], r[4]) for r in th if r[0] == 400.0}

    with Pool() as pool:
        wjobs = [(name, sp, xi, k2s, wk2s) for name in chc.CHANNELS for sp in (1, 2) for xi in (1.0, 0.0)]
        wres = pool.map(window_job, wjobs)
        pres = pool.map(paired_job, [(0,), (1,)])
        ljobs = []
        for gi, m2, x, v, dkm, dk0 in pres:
            note("# paired vacuum, %s gauge: Sigma(0) %.6e, M_zeta %.6e (Higgs relation solved here), V %.8e" %
                 (GAUGES[gi][0], cxc.at0(KAP, GAUGES[gi][1] * LAM, m2, x)[0], math.sqrt(m2), v))
            for ray in range(2):
                ljobs.append((gi, ray, m2, x, v, dkm, dk0))
        lres = pool.map(limit_job, ljobs)
        pmap = {gi: (m2, dkm, dk0) for gi, m2, x, v, dkm, dk0 in pres}
        cjobs = []
        for gi, ray, ts, te in lres:
            m2, dkm, dk0 = pmap[gi]
            cjobs.append((gi, ray, 0.98 * min(ts, te), m2, dkm, dk0))
        cres = pool.map(coexist_job, cjobs)

    # SP01
    worst, inside, txt = 0.0, True, []
    for name, sp, xi, w0, dn, up in wres:
        rdn, rup = rs[(name, sp, xi)]
        inside &= w0 < 0.0
        for p, r in ((dn, rdn), (up, rup)):
            # no crossing: Python returns +-inf; the rank formula of Rust returns 1/(kappa nu) with nu zero up to
            # rounding, a number above 1e6 in size; both mean that no r of any reasonable size reaches the bound
            if abs(r) > 1e6 and (p is None or abs(p) > 1e6):
                continue
            d = abs(p - r) / max(abs(r), 1e-300) if p is not None else math.inf
            if d > worst:
                worst = d
                txt = ["%s species %d xi=%g: Python %.8e, Rust %.8e" % (name, sp, xi, p if p is not None else math.nan, r)]
    lo1 = max(r[4] for r in wres if r[1] == 1)
    up1 = min(r[5] for r in wres if r[1] == 1)
    lo2 = max(r[4] for r in wres if r[1] == 2)
    up2 = min(r[5] for r in wres if r[1] == 2)
    check("SP01-py", worst < 1e-6 and inside,
          "normal-vacuum windows on the small grid (massless zeugon, both gauges, 12 channels, 2 species) found by "
          "bisection on the QR eigenvalues of B_i(r) agree with the rank formula of Rust: largest relative difference "
          "%.1e (%s); B_i(0) inside the bounds that apply to each channel (-1/2 for all, +1/2 for all but the Dirac masses J0-even, J0-even-g5) everywhere: %s; small-grid windows r_1 in (%.4f, %.4f), r_2 in (%.4f, %.4f)"
          % (worst, "; ".join(txt) or "none", inside, lo1, up1, lo2, up2))

    # SP02, SP03, SP04
    e2 = e3 = 0.0
    t2, t3, ok4, t4 = [], [], True, []
    for gi, ray, ts, te in sorted(lres):
        rst, ren = th[(GAUGES[gi][1], ray)]
        d2, d3 = abs(ts / rst - 1.0), abs(te / ren - 1.0)
        e2, e3 = max(e2, d2), max(e3, d3)
        t2.append("%s %s: %.5f (Rust %.5f)" % (GAUGES[gi][0], RAYS[ray][0], ts, rst))
        t3.append("%s %s: %.5f (Rust %.5f)" % (GAUGES[gi][0], RAYS[ray][0], te, ren))
        ok4 &= te < ts
        t4.append("%s %s: energy %.4f < stability %.4f" % (GAUGES[gi][0], RAYS[ray][0], te, ts))
    check("SP02-py", e2 < 1e-3, "stability limit of the paired vacuum towards a Dirac mass (largest eigenvalue one): %s; "
          "largest relative difference %.1e" % ("; ".join(t2), e2))
    check("SP03-py", e3 < 1e-3, "energy limit (the pure Dirac-mass phase reaches the energy of the paired vacuum): %s; "
          "largest relative difference %.1e" % ("; ".join(t3), e3))
    check("SP04-py", ok4, "the energy limit is met first: %s" % "; ".join(t4))
    ok5, t5 = True, []
    for gi, ray, t, out in sorted(cres, key=lambda r: (r[0], r[1])):
        kinds = [k for _, k, _, _ in out]
        vmin = min(out, key=lambda o: o[2])
        ok5 &= 3 not in kinds and vmin[1] == 1 and all(o[3] for o in out)
        t5.append("%s %s at t = %.4f: kinds %s, lowest %s" % (GAUGES[gi][0], RAYS[ray][0], t,
                                                           ",".join(cxc.KINDS[k] for k in kinds), cxc.KINDS[vmin[1]]))
    check("SP05-py", ok5, "at 0.98 of the smaller limit of each ray and gauge the eight starts of the coexistence check "
          "end in the paired vacuum, a mass phase or the normal vacuum, never in a vacuum with both a pair amplitude and "
          "a mass, and the paired vacuum is the lowest (all iterations converged): %s" % "; ".join(t5))
    lines.append("# SUMMARY %d PASS, %d FAIL (every CHECK line of this report); runtime %.1f s" %
                 (npass, nfail, time.time() - t_start))
    print(lines[-1])
    with open(os.path.join(ROOT, "reports", "samesp_python.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
