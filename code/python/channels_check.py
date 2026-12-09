#!/usr/bin/env python3
"""channels_check.py -- independent Python 3 check of the pairing-channel competition (program `channels`, Rust).

WHAT IS CHECKED
  The Rust program builds, for every O(4) channel J = 0, 1, 2 of the pair of dark spinors mho_1 mho_2, the discretized
  linearized ladder operator of zeugon exchange
      A[(i,a),(j,b)] = (1/4) wk2_b  sum_l Ginv_il < K_lj(p_a, k_b) >,
      K_lj(p,k) = sum_free tr( T_l(phat)^dagger  sum_{mu nu} gamma_mu khat T_j(khat) khat gamma_nu D_{mu nu}(q) ),
      D_{mu nu}(q) = [delta_{mu nu} - (1 - xi) q_mu q_nu / q^2] / (q^2 + M^2),  q = p - k,
      < . > = Int_0^pi dpsi (2/pi) sin^2 psi ( . ),  p = |p| e_4,  k = |k| (sin psi, 0, 0, cos psi),
      G_il = sum_free tr(T_i^dagger T_l) (the Gram matrix), T_i = the covariant structures of the channel,
  wk2_b = the weight of d(k^2) at grid node b.  The Rust program evaluates the numerator of the propagator through four
  precomputed angular tables (the Feynman part and the three pieces of q Y q).  THIS program evaluates instead, at every
  (|p|, |k|, psi), the full double sum over mu, nu with the explicit tensor D_{mu nu}(q), with its own Dirac matrices,
  its own structure lists and its own Gauss-Legendre nodes, and compares every matrix element of A on the small grid
  that Rust exported (xi = 0.3, M^2 = 0.01, 16 psi nodes; grid nodes in data/channels/small_grid.csv); the Dirac
  traces of the 16 terms (mu, nu) are formed once per angle node, and the double sum with D_{mu nu}(q) at every
  (|p|, |k|, psi).  It then
  computes the largest real eigenvalue of each small operator by the power method on A + s I, for both matrices.
  CHP4 does the same for the contact (four-fermion) operator, the current-current operator whose ladder kernel is the
  one above with D_{mu nu} = delta_{mu nu} (no momentum dependence), exported as data/channels/small_contact_<channel>.csv.
  CHP5 and CHP6 check the channels that the competition of the mixed pairs does not contain.  In the ladder the kernel
  of an off-diagonal self-energy between two fields is the kernel of the mixed pair (mho_1 with mho_2c) times the ratio
  of the products of their couplings, so that, with A the zeugon operator and A_contact the contact operator of a
  channel:  (a) a pair of ONE species has the operator -2 A (mho_1 mho_1) or -A/2 (mho_2 mho_2) and no contact part, and
  is unstable when A has the real eigenvalue -1/(2 lambda); (b) a mixed particle-antiparticle channel has the operator
  -(lambda A + kappa A_contact), unstable when lambda A + kappa A_contact has the real eigenvalue -1; (c) a
  particle-antiparticle channel of one species other than the Dirac mass (J0-even) has the zeugon operator 2 A (mho_1)
  or A/2 (mho_2), unstable when A has the real eigenvalue 1/(2 lambda).  CHP5: all eigenvalues of the Python operators
  are computed with this program's own QR eigenvalue solver (elmhes + hqr), and the largest and the most negative real
  eigenvalues agree with those Rust wrote to data/channels/small_extremes.csv for the zeugon operator at
  (xi, M2) = (0.3, 0.01), (1, 0), (0, 0) and for the operator 0.15 A + 0.9 A_contact of set A at (1, 0), (0, 0);
  extremes below 0.05 in size belong to clusters of ill-conditioned eigenvalues near zero and are compared only as
  small (every instability threshold is at least 1 in size).
  CHP6: with these Python eigenvalues, (a), (b) and (c) are stable at the couplings of set A (kappa 0.9, lambda 0.15) in
  both gauges with a massless zeugon on the small grid.
  CHP7: every structure list is closed under the ladder kernel (the completeness that Rust checks in CH01), with this
  program's own structures, kernel and three-sphere quadrature (function closure_residuals).

NAMES: M2 -> M_zeta^2 (zeugon mass squared, cutoff units); xi -> gauge parameter; gE[m] -> Euclidean Dirac matrices
  gamma^E_{m+1} built from the chiral basis gamma^mu_LL (gamma^E_4 = gamma^0_LL, gamma^E_j = -i gamma^j_LL);
  g5 = gamma^E_1 gamma^E_2 gamma^E_3 gamma^E_4; SIG[m][n] = sigma_{mn} = (i/2)[gamma_m, gamma_n].
OUTPUT: reports/channels_python.txt (lines "CHECK <id>-py PASS|FAIL ...").
RUN:    python3 code/python/channels_check.py   (run the Rust program `channels` first; standard library only)
"""
import csv
import math
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DDIR = os.path.join(ROOT, 'data', 'channels')
lines, npass, nfail = [], 0, 0


def check(cid, ok, detail):
    global npass, nfail
    if ok:
        npass += 1
    else:
        nfail += 1
    l = f"CHECK {cid}-py {'PASS' if ok else 'FAIL'}  {detail}"
    print(l)
    lines.append(l)


def note(s):
    print(s)
    lines.append(s)


# ---------------------------------------------------------------- 4x4 complex matrices (lists of lists)
def Z():
    return [[0j] * 4 for _ in range(4)]


def I4():
    return [[1 + 0j if i == j else 0j for j in range(4)] for i in range(4)]


def mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def add(*ms):
    return [[sum(m[i][j] for m in ms) for j in range(4)] for i in range(4)]


def sc(a, s):
    return [[a[i][j] * s for j in range(4)] for i in range(4)]


def trdag(a, b):
    return sum(a[i][j].conjugate() * b[i][j] for i in range(4) for j in range(4))


# chiral basis, Minkowski: gamma^0 = [[0,1],[1,0]], gamma^j = [[0, sigma_j],[-sigma_j, 0]]
pauli = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]


def gamma_LL(mu):
    g = Z()
    for i in range(2):
        for j in range(2):
            g[i][j + 2] = complex(pauli[mu][i][j])
            g[i + 2][j] = complex(pauli[mu][i][j]) * (1 if mu == 0 else -1)
    return g


gE = [sc(gamma_LL(1), -1j), sc(gamma_LL(2), -1j), sc(gamma_LL(3), -1j), gamma_LL(0)]
g5 = mul(mul(gE[0], gE[1]), mul(gE[2], gE[3]))
SIG = [[sc(add(mul(gE[m], gE[n]), sc(mul(gE[n], gE[m]), -1)), 0.5j) for n in range(4)] for m in range(4)]


def slash(v):
    return add(*[sc(gE[m], v[m]) for m in range(4)])


def levi(idx):
    if len(set(idx)) < 4:
        return 0
    s, w = 1, list(idx)
    for i in range(4):
        for j in range(3 - i):
            if w[j] > w[j + 1]:
                w[j], w[j + 1] = w[j + 1], w[j]
                s = -s
    return s


def delta(a, b):
    return 1.0 if a == b else 0.0


# ---------------------------------------------------------------- the structure lists, written independently
def base_structures(kind, p):
    """List of structures; each structure is a list of 4x4 matrices over the free-index components."""
    one, ps = I4(), slash(p)
    p2 = sum(x * x for x in p)

    def sp(nu):  # sigma_{nu rho} p_rho
        return add(*[sc(SIG[nu][r], p[r]) for r in range(4)])

    pairs = [(nu, la) for nu in range(4) for la in range(4)]
    if kind == 'J0e':
        return [[one]]
    if kind == 'J0o':
        return [[ps]]
    if kind == 'J1e':
        return [[sc(one, p[n]) for n in range(4)], [sp(n) for n in range(4)]]
    if kind == 'J1o':
        return [[gE[n] for n in range(4)], [sc(ps, p[n]) for n in range(4)]]
    if kind == 'J2ae':
        return [[SIG[n][l] for n, l in pairs], [add(sc(sp(l), p[n]), sc(sp(n), -p[l])) for n, l in pairs]]
    if kind == 'J2ao':
        s1 = [add(sc(gE[l], p[n]), sc(gE[n], -p[l])) for n, l in pairs]
        s2 = []
        for n, l in pairs:
            terms = [sc(mul(gE[b], g5), levi((n, l, a, b)) * p[a]) for a in range(4) for b in range(4) if levi((n, l, a, b))]
            s2.append(add(*terms) if terms else Z())
        return [s1, s2]
    if kind == 'J2se':
        return [[sc(one, p[n] * p[l] - 0.25 * delta(n, l) * p2) for n, l in pairs],
                [add(sc(sp(l), p[n]), sc(sp(n), p[l])) for n, l in pairs]]
    if kind == 'J2so':
        return [[add(sc(gE[l], p[n]), sc(gE[n], p[l]), sc(ps, -0.5 * delta(n, l))) for n, l in pairs],
                [sc(ps, p[n] * p[l] - 0.25 * delta(n, l) * p2) for n, l in pairs]]
    raise ValueError(kind)


# name -> (kind, multiply by g5 on the right, append the g5 duals)
CHANNELS = {
    'J0-even': ('J0e', False, False), 'J0-even-g5': ('J0e', True, False),
    'J0-odd': ('J0o', False, False), 'J0-odd-g5': ('J0o', True, False),
    'J1-even': ('J1e', False, True), 'J1-odd': ('J1o', False, False), 'J1-odd-g5': ('J1o', True, False),
    'J2a-even': ('J2ae', False, True), 'J2a-odd': ('J2ao', False, False),
    'J2s-even': ('J2se', False, True), 'J2s-odd': ('J2so', False, False), 'J2s-odd-g5': ('J2so', True, False),
}


def structures(name, p):
    kind, right_g5, duals = CHANNELS[name]
    t = base_structures(kind, p)
    if right_g5:
        t = [[mul(m, g5) for m in s] for s in t]
    if duals:
        t = t + [[mul(m, g5) for m in s] for s in t]
    return t


def gauss_legendre(n):
    xs, ws = [], []
    for i in range(n):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(200):
            p0, p1 = 1.0, z
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * z * p1 - (k - 1) * p0) / k
            dp = n * (z * p1 - p0) / (z * z - 1)
            dz = p1 / dp
            z -= dz
            if abs(dz) < 1e-16:
                break
        p0, p1 = 1.0, z
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * z * p1 - (k - 1) * p0) / k
        dp = n * (z * p1 - p0) / (z * z - 1)
        xs.append(z)
        ws.append(2 / ((1 - z * z) * dp * dp))
    return xs, ws


def inverse(a):
    n = len(a)
    m = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(a)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(m[r][c]))
        m[c], m[piv] = m[piv], m[c]
        d = m[c][c]
        m[c] = [x / d for x in m[c]]
        for r in range(n):
            if r != c:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [row[n:] for row in m]


def build_operator(name, k2s, wk2s, m2, xi, npsi, contact=False):
    ph = [0.0, 0.0, 0.0, 1.0]
    tp = structures(name, ph)
    n = len(tp)
    ncomp = len(tp[0])
    G = [[sum(trdag(tp[i][c], tp[l][c]) for c in range(ncomp)).real for l in range(n)] for i in range(n)]
    Gi = inverse(G)
    xs, ws = gauss_legendre(npsi)
    angles = []
    for x, w in zip(xs, ws):
        psi = 0.5 * math.pi * (x + 1)
        kh = [math.sin(psi), 0.0, 0.0, math.cos(psi)]
        tk = structures(name, kh)
        khs = slash(kh)
        Y = [[mul(mul(khs, tk[j][c]), khs) for c in range(ncomp)] for j in range(n)]
        angles.append((0.5 * math.pi * w * (2 / math.pi) * math.sin(psi) ** 2, kh, Y))
    # The trace is linear in D_{mu nu}: for every angle node and every pair (mu, nu) the number
    #     TR[j][i][mu][nu] = sum_free tr( T_i(phat)^dagger gamma_mu khat T_j(khat) khat gamma_nu )
    # is computed once; at every (|p|, |k|, psi) the full double sum over mu, nu with the explicit tensor D_{mu nu}(q)
    # is then a sum of numbers (before revision 3 the same sum was formed from 4x4 matrices at every (|p|, |k|, psi),
    # which gives identical values and took about ten times longer).
    tr_tabs = []
    for w, kh, Y in angles:
        TR = [[[[0j] * 4 for _ in range(4)] for _ in range(n)] for _ in range(n)]
        for j in range(n):
            for c in range(ncomp):
                for mu in range(4):
                    gy = mul(gE[mu], Y[j][c])
                    for nu in range(4):
                        gyg = mul(gy, gE[nu])
                        for i in range(n):
                            TR[j][i][mu][nu] += trdag(tp[i][c], gyg)
        tr_tabs.append(TR)
    N = len(k2s)
    A = [[0.0] * (n * N) for _ in range(n * N)]
    imag = 0.0
    for a in range(N):
        pm = math.sqrt(k2s[a])
        p = [0.0, 0.0, 0.0, pm]
        for b in range(N):
            km = math.sqrt(k2s[b])
            K = [[0.0] * n for _ in range(n)]
            for (w, kh, Y), TR in zip(angles, tr_tabs):
                q = [p[m] - km * kh[m] for m in range(4)]
                q2 = sum(x * x for x in q)
                if contact:  # current-current contact operator: D_{mu nu} = delta_{mu nu}
                    D = [[delta(mu, nu) for nu in range(4)] for mu in range(4)]
                else:
                    D = [[(delta(mu, nu) - (1 - xi) * q[mu] * q[nu] / q2) / (q2 + m2) for nu in range(4)] for mu in range(4)]
                pairs = [(mu, nu, D[mu][nu]) for mu in range(4) for nu in range(4) if D[mu][nu] != 0.0]
                for j in range(n):
                    for i in range(n):
                        t = TR[j][i]
                        z = sum(d * t[mu][nu] for mu, nu, d in pairs)
                        K[i][j] += w * z.real
                        imag = max(imag, abs(w * z.imag))
            for i in range(n):
                for j in range(n):
                    A[i * N + a][j * N + b] = 0.25 * wk2s[b] * sum(Gi[i][l] * K[l][j] for l in range(n))
    return A, imag


def eigenvalues_general(a0):
    """All eigenvalues (re, im) of a real general matrix.

    Step 1 reduces the matrix to upper Hessenberg form by Gaussian elimination with pivoting (EISPACK elmhes); step 2
    runs the Francis double-shift QR iteration on it (EISPACK hqr).  Both follow W. H. Press et al., Numerical Recipes in
    C, 2nd ed. (1992), Sections 11.5 and 11.6; the arrays are padded by one row and one column so that the 1-based
    indices of that text can be kept.
    """
    n = len(a0)
    a = [[0.0] * (n + 1)] + [[0.0] + [float(x) for x in row] for row in a0]
    # ---- elmhes: for m = 2 .. n-1, eliminate the elements below the subdiagonal in column m-1
    for m in range(2, n):
        x, i = 0.0, m
        for j in range(m, n + 1):
            if abs(a[j][m - 1]) > abs(x):
                x, i = a[j][m - 1], j
        if i != m:
            for j in range(m - 1, n + 1):
                a[i][j], a[m][j] = a[m][j], a[i][j]
            for j in range(1, n + 1):
                a[j][i], a[j][m] = a[j][m], a[j][i]
        if x != 0.0:
            for i2 in range(m + 1, n + 1):
                y = a[i2][m - 1]
                if y != 0.0:
                    y /= x
                    a[i2][m - 1] = y
                    for j in range(m, n + 1):
                        a[i2][j] -= y * a[m][j]
                    for j in range(1, n + 1):
                        a[j][m] += y * a[j][i2]
    for i in range(1, n + 1):          # the multipliers left below the subdiagonal are not part of the Hessenberg form
        for j in range(1, i - 1):
            a[i][j] = 0.0
    # ---- hqr
    wr = [0.0] * (n + 1)
    wi = [0.0] * (n + 1)
    anorm = 0.0
    for i in range(1, n + 1):
        for j in range(max(i - 1, 1), n + 1):
            anorm += abs(a[i][j])
    nn, t = n, 0.0
    while nn >= 1:
        its = 0
        while True:
            l = 1
            for ll in range(nn, 1, -1):   # look for a single small subdiagonal element
                s = abs(a[ll - 1][ll - 1]) + abs(a[ll][ll])
                if s == 0.0:
                    s = anorm
                if abs(a[ll][ll - 1]) + s == s:
                    a[ll][ll - 1] = 0.0
                    l = ll
                    break
            x = a[nn][nn]
            if l == nn:                    # one root found
                wr[nn], wi[nn] = x + t, 0.0
                nn -= 1
            else:
                y = a[nn - 1][nn - 1]
                w = a[nn][nn - 1] * a[nn - 1][nn]
                if l == nn - 1:            # two roots found
                    p = 0.5 * (y - x)
                    q = p * p + w
                    z = math.sqrt(abs(q))
                    x += t
                    if q >= 0.0:           # a real pair
                        z = p + (z if p >= 0.0 else -z)
                        wr[nn - 1] = wr[nn] = x + z
                        if z != 0.0:
                            wr[nn] = x - w / z
                        wi[nn - 1] = wi[nn] = 0.0
                    else:                  # a complex pair
                        wr[nn - 1] = wr[nn] = x + p
                        wi[nn - 1], wi[nn] = -z, z
                    nn -= 2
                else:                      # no root yet: a double-shift QR step
                    if its == 60:
                        raise RuntimeError("too many iterations in hqr")
                    if its == 10 or its == 20:   # exceptional shift
                        t += x
                        for i in range(1, nn + 1):
                            a[i][i] -= x
                        s = abs(a[nn][nn - 1]) + abs(a[nn - 1][nn - 2])
                        y = x = 0.75 * s
                        w = -0.4375 * s * s
                    its += 1
                    m = nn - 2
                    while True:            # look for two consecutive small subdiagonal elements
                        z = a[m][m]
                        r = x - z
                        s = y - z
                        p = (r * s - w) / a[m + 1][m] + a[m][m + 1]
                        q = a[m + 1][m + 1] - z - r - s
                        r = a[m + 2][m + 1]
                        s = abs(p) + abs(q) + abs(r)
                        p, q, r = p / s, q / s, r / s
                        if m == l:
                            break
                        u = abs(a[m][m - 1]) * (abs(q) + abs(r))
                        v = abs(p) * (abs(a[m - 1][m - 1]) + abs(z) + abs(a[m + 1][m + 1]))
                        if u + v == v:
                            break
                        m -= 1
                    for i in range(m + 2, nn + 1):
                        a[i][i - 2] = 0.0
                        if i != m + 2:
                            a[i][i - 3] = 0.0
                    for k in range(m, nn):     # the double QR step on rows l .. nn and columns m .. nn
                        if k != m:
                            p = a[k][k - 1]
                            q = a[k + 1][k - 1]
                            r = a[k + 2][k - 1] if k != nn - 1 else 0.0
                            x = abs(p) + abs(q) + abs(r)
                            if x != 0.0:
                                p, q, r = p / x, q / x, r / x
                        s = math.sqrt(p * p + q * q + r * r)
                        if p < 0.0:
                            s = -s
                        if s != 0.0:
                            if k == m:
                                if l != m:
                                    a[k][k - 1] = -a[k][k - 1]
                            else:
                                a[k][k - 1] = -s * x
                            p += s
                            x, y, z = p / s, q / s, r / s
                            q, r = q / p, r / p
                            for j in range(k, nn + 1):
                                p = a[k][j] + q * a[k + 1][j]
                                if k != nn - 1:
                                    p += r * a[k + 2][j]
                                    a[k + 2][j] -= p * z
                                a[k + 1][j] -= p * y
                                a[k][j] -= p * x
                            mmin = nn if nn < k + 3 else k + 3
                            for i in range(l, mmin + 1):
                                p = x * a[i][k] + y * a[i][k + 1]
                                if k != nn - 1:
                                    p += z * a[i][k + 2]
                                    a[i][k + 2] -= p * r
                                a[i][k + 1] -= p * q
                                a[i][k] -= p
            if not (l < nn - 1):
                break
    return [(wr[i], wi[i]) for i in range(1, n + 1)]


def real_extremes(A):
    """The largest and the smallest real eigenvalue of A (None, None if A has no real eigenvalue).  An eigenvalue counts
    as real when its imaginary part is below 1e-10 times the largest eigenvalue modulus."""
    ev = eigenvalues_general(A)
    scale = max(max(abs(e[0]), abs(e[1])) for e in ev)
    re = [e[0] for e in ev if abs(e[1]) <= 1e-10 * max(scale, 1e-300)]
    if not re:
        return None, None
    return max(re), min(re)


def leading_power(A):
    """Largest real eigenvalue by the power method on A + s I (s = maximal absolute row sum)."""
    n = len(A)
    s = max(sum(abs(x) for x in row) for row in A)
    v = [1.0 / math.sqrt(n)] * n
    mu, last = 0.0, None
    for it in range(200000):
        w = [s * v[i] + sum(A[i][j] * v[j] for j in range(n)) for i in range(n)]
        lam = sum(v[i] * w[i] for i in range(n))
        nr = math.sqrt(sum(x * x for x in w))
        v = [x / nr for x in w]
        mu = lam - s
        if last is not None and abs(mu - last) < 1e-15 * (1 + abs(mu)) and it > 100:
            break
        last = mu
    return mu


def closure_residuals(names, samples, npsi=8, nth=6, nph=12, drop=None):
    """CHP7: is each structure list closed under the ladder kernel?  (Rust check CH01; audit round 4, finding B3.)

    For p = |p| e_4 and every input structure T_j of a channel, the kernel output integrated over the full three-sphere
    of directions khat of k,
        R_j = < sum_mu gamma_mu Y gamma_mu - (1 - xi) qslash Y qslash / q^2 > / (q^2 + M^2),  Y = khat T_j(khat) khat,
    (q = p - |k| khat; the weight sin^2 psi dpsi d(cos theta) dphi / (2 pi^2)) is projected on the structures T_l(e_4)
    with their Gram matrix, and the residual R_j - sum_l c_l T_l(e_4) is measured relative to the integrated size of
    the integrand (the larger of the size of the full integrand and of 4 |Y|, as in Rust, so that an input whose image
    vanishes identically is not judged by rounding noise).  The quadrature is a product rule independent of the Rust
    one (Rust: 40 x 10 x 20 points; here Gauss-Legendre in psi with npsi nodes, Gauss-Legendre in cos theta with nth
    nodes, the trapezoidal rule in phi with nph points).  For fixed psi the integrand is a polynomial of degree at
    most 6 in the components of the unit three-vector (sin theta cos phi, sin theta sin phi, cos theta), which these
    rules in theta and phi integrate exactly; so a complete list gives a residual at the level of rounding for any npsi.
    `drop` (channel name, index of a base structure) removes one structure, as a control that the test can fail.
    Returns {name: (worst residual, largest relative output size)}."""
    xps, wps = gauss_legendre(npsi)
    xts, wts = gauss_legendre(nth)
    out = {}
    for name in names:
        tp = structures(name, [0.0, 0.0, 0.0, 1.0])
        keep = list(range(len(tp)))
        if drop is not None and drop[0] == name:
            keep.remove(drop[1])
        tp_k = [tp[i] for i in keep]
        n, ncomp = len(tp), len(tp[0])
        G = [[sum(trdag(tp_k[i][c], tp_k[l][c]) for c in range(ncomp)).real for l in range(len(keep))] for i in range(len(keep))]
        Gi = inverse(G)
        ns = len(samples)
        acc = [[[Z() for _ in range(ncomp)] for _ in range(n)] for _ in range(ns)]
        aref = [[0.0] * n for _ in range(ns)]
        aref2 = [[0.0] * n for _ in range(ns)]
        wsum = 0.0
        for xp, wp in zip(xps, wps):
            psi = 0.5 * math.pi * (xp + 1.0)
            for xt, wt in zip(xts, wts):
                st = math.sqrt(1.0 - xt * xt)
                for c in range(nph):
                    ph = 2.0 * math.pi * c / nph
                    w = 0.5 * math.pi * wp * math.sin(psi) ** 2 * wt * (2.0 * math.pi / nph) / (2.0 * math.pi ** 2)
                    wsum += w
                    kh = [math.sin(psi) * st * math.cos(ph), math.sin(psi) * st * math.sin(ph), math.sin(psi) * xt, math.cos(psi)]
                    tk = structures(name, kh)
                    khs = slash(kh)
                    qd = []
                    for (pm, km, m2, xi) in samples:
                        q = [-km * kh[0], -km * kh[1], -km * kh[2], pm - km * kh[3]]
                        q2 = sum(x * x for x in q)
                        qd.append((slash(q), q2, m2, xi))
                    for j in range(n):
                        for cc in range(ncomp):
                            Y = mul(mul(khs, tk[j][cc]), khs)
                            Sg = add(*[mul(mul(gE[m], Y), gE[m]) for m in range(4)])
                            ny = math.sqrt(trdag(Y, Y).real)
                            for si, (qs, q2, m2, xi) in enumerate(qd):
                                L = add(Sg, sc(mul(mul(qs, Y), qs), -(1.0 - xi) / q2))
                                f = w / (q2 + m2)
                                acc[si][j][cc] = add(acc[si][j][cc], sc(L, f))
                                aref[si][j] += f * math.sqrt(trdag(L, L).real)
                                aref2[si][j] += f * 4.0 * ny
        # Gauss-Legendre in psi does not integrate sin^2 psi exactly: with 8 nodes the weights sum to 1 - 9e-11; the
        # normalization cancels in the relative residual.
        assert abs(wsum - 1.0) < 1e-8, wsum
        worst, osize = 0.0, 0.0
        for si in range(ns):
            for j in range(n):
                R = acc[si][j]
                b = [sum(trdag(tp_k[i][cc], R[cc]) for cc in range(ncomp)).real for i in range(len(keep))]
                coef = [sum(Gi[i][l] * b[l] for l in range(len(keep))) for i in range(len(keep))]
                res = nrm = 0.0
                for cc in range(ncomp):
                    proj = add(*[sc(tp_k[i][cc], coef[i]) for i in range(len(keep))])
                    d = add(R[cc], sc(proj, -1.0))
                    res += trdag(d, d).real
                    nrm += trdag(R[cc], R[cc]).real
                den = max(aref[si][j], aref2[si][j])
                worst = max(worst, math.sqrt(res) / den)
                osize = max(osize, math.sqrt(nrm) / den)
        out[name] = (worst, osize)
    return out


def main():
    note("# channels_check (Python 3): independent kernel of the channel competition on the small grid")
    with open(os.path.join(DDIR, 'small_grid.csv')) as f:
        rows = list(csv.DictReader(f))
    k2s = [float(r['k2']) for r in rows]
    wk2s = [float(r['wk2']) for r in rows]
    # independent grid: composite Gauss-Legendre in t = ln k^2 on [-8, 0], 4 panels x 4 nodes, weight of d(k^2)
    xs, ws = gauss_legendre(4)
    mine = []
    for pnl in range(4):
        a0 = -8.0 + 2.0 * pnl
        for x, w in zip(xs, ws):
            t = a0 + (x + 1.0)
            mine.append((math.exp(t), w * math.exp(t)))
    dk = max(min(abs(k - m[0]) / k for m in mine) for k in k2s)
    dw = max(min(abs(w - m[1]) / w for m in mine) for w in wk2s)
    check('CHP0', dk < 1e-13 and dw < 1e-13 and len(mine) == len(k2s),
          f"the exported grid equals an independently built Gauss-Legendre grid (max relative node/weight difference {dk:.1e}/{dw:.1e})")
    worst, wname, imag_all, eig_worst = 0.0, '', 0.0, 0.0
    zops = {}   # (channel, xi, M2) -> the Python zeugon operator on the small grid
    for name in CHANNELS:
        with open(os.path.join(DDIR, f'small_{name}.csv')) as f:
            R = [[float(x) for x in row.split(',')] for row in f.read().strip().split('\n')]
        A, imag = build_operator(name, k2s, wk2s, 0.01, 0.3, 16)
        zops[(name, 0.3, 0.01)] = A
        imag_all = max(imag_all, imag)
        scale = max(abs(x) for row in R for x in row)
        d = max(abs(A[i][j] - R[i][j]) for i in range(len(R)) for j in range(len(R)))
        mu_p, mu_r = leading_power(A), leading_power(R)
        de = abs(mu_p - mu_r) / max(abs(mu_r), 1e-300)
        note(f"  {name:12} max |A_py - A_rs| / max|A_rs| = {d / scale:.1e};  leading eigenvalue py {mu_p:.12e}  rs {mu_r:.12e}")
        if d / scale > worst:
            worst, wname = d / scale, name
        if mu_r > 1e-6:
            eig_worst = max(eig_worst, de)
    cworst, cname = 0.0, ''
    cops = {}   # channel -> the Python contact operator on the small grid
    for name in CHANNELS:
        with open(os.path.join(DDIR, f'small_contact_{name}.csv')) as f:
            R = [[float(x) for x in row.split(',')] for row in f.read().strip().split('\n')]
        A, _ = build_operator(name, k2s, wk2s, 0.0, 1.0, 16, contact=True)
        cops[name] = A
        # an operator that vanishes identically (the contact kernel of some channels) is compared on the absolute scale
        # of the grid weights (the scalar contact operator has entries wk2 <= 1)
        scale = max(max(abs(x) for row in R for x in row), max(wk2s))
        d = max(abs(A[i][j] - R[i][j]) for i in range(len(R)) for j in range(len(R)))
        note(f"  contact {name:12} max |A_py - A_rs| / max|A_rs| = {d / scale:.1e}")
        if d / scale > cworst:
            cworst, cname = d / scale, name
    check('CHP4', cworst < 1e-12, f"every element of every contact (four-fermion) operator agrees with Rust (worst relative difference {cworst:.1e}, {cname})")
    check('CHP1', worst < 1e-12, f"every element of every channel operator agrees with Rust (worst relative difference {worst:.1e}, {wname}; xi = 0.3, M2 = 0.01)")
    check('CHP2', imag_all < 1e-12, f"the projected kernels are real in the Python evaluation (largest imaginary part {imag_all:.1e})")
    check('CHP3', eig_worst < 1e-9, f"leading eigenvalues of the attractive small operators agree (worst relative difference {eig_worst:.1e})")

    # ---- CHP5, CHP6: the channels outside the competition of the mixed pairs (docstring)
    with open(os.path.join(DDIR, 'small_extremes.csv')) as f:
        rx = {(r['operator'], r['channel'], float(r['xi']), float(r['M2'])): (float(r['mu_max']), float(r['mu_min']))
              for r in csv.DictReader(f)}
    for name in CHANNELS:
        for xi in (1.0, 0.0):
            zops[(name, xi, 0.0)], _ = build_operator(name, k2s, wk2s, 0.0, xi, 16)

    def agree(x, y):
        # Near zero the eigenvalues form clusters (in J2a-even the whole spectrum lies within 0.07 of zero) whose
        # members are ill-conditioned: two solvers may return different members, or call a member real in one case and
        # complex in the other.  Values below 0.05 in size are therefore compared only as "small"; every instability
        # threshold of (a), (b), (c) is at least 1 in size, twenty times larger.
        if x is None or y is None:
            return (x is None or abs(x) < 0.05) and (y is None or abs(y) < 0.05)
        return abs(x - y) <= 1e-9 * max(abs(y), 1.0) or (abs(x) < 0.05 and abs(y) < 0.05)

    ext_ok, ext_bad = True, []
    py_ext = {}
    for (op, name, xi, m2), (mx_r, mn_r) in sorted(rx.items()):
        A = zops[(name, xi, m2)]
        if op == 'setA':
            A = [[0.15 * x + 0.9 * y for x, y in zip(r1, r2)] for r1, r2 in zip(A, cops[name])]
        mx_p, mn_p = real_extremes(A)
        py_ext[(op, name, xi, m2)] = (mx_p, mn_p)
        ok = agree(mx_p, mx_r) and agree(mn_p, mn_r)
        fx = (lambda v: 'none' if v is None else f"{v:.10e}")
        note(f"  {op:6} {name:12} xi={xi} M2={m2}: mu_max py {fx(mx_p)} rs {mx_r:.10e};  mu_min py {fx(mn_p)} rs {mn_r:.10e}")
        if not ok:
            ext_ok = False
            ext_bad.append(f"{op} {name} xi={xi} M2={m2}")
    check('CHP5', ext_ok and len(rx) == 60,
          f"largest and most negative real eigenvalues of the 36 zeugon operators (xi, M2 = 0.3, 0.01; 1, 0; 0, 0) and the 24 "
          f"set-A operators 0.15 A + 0.9 A_contact (1, 0; 0, 0) on the small grid, from the Python operators and the Python "
          f"QR solver, agree with Rust (relative 1e-9; values below 0.05 in size, members of clusters near zero, compared as small){'' if ext_ok else ': ' + ', '.join(ext_bad)}")
    l11, l11w, pa, paw, lpa, lpaw = math.inf, '', math.inf, '', math.inf, ''
    for name in CHANNELS:
        for xi in (1.0, 0.0):
            mx, mn = py_ext[('zeugon', name, xi, 0.0)]
            if mn is not None and mn < 0.0 and 0.5 / (-mn) < l11:
                l11, l11w = 0.5 / (-mn), f"{name} xi={xi}"
            if not name.startswith('J0-even') and mx is not None and mx > 0.0 and 1.0 / mx < lpa:
                lpa, lpaw = 1.0 / mx, f"{name} xi={xi}"
            mxa, mna = py_ext[('setA', name, xi, 0.0)]
            if mna is not None and mna < pa:
                pa, paw = mna, f"{name} xi={xi}"
    check('CHP6', l11 > 0.15 and pa > -1.0 and 0.5 * lpa > 0.15,
          f"small grid, massless zeugon, both gauges, set A (kappa 0.9, lambda 0.15): (a) a pair of one species needs "
          f"lambda >= {l11:.4f} ({l11w}); (b) the lowest eigenvalue of 0.15 A + 0.9 A_contact is {pa:.4e} > -1 ({paw}); "
          f"(c) a particle-antiparticle channel of one species other than the Dirac mass needs lambda >= {0.5 * lpa:.4f} ({lpaw})")
    # ---- CHP7: closure of every structure list under the kernel (Rust CH01), in a second language (docstring of
    # closure_residuals); samples (|p|, |k|, M2, xi) different from the three of Rust; a control with one structure
    # removed from the J1-odd list must fail.
    samples = [(0.5, 0.25, 0.02, 1.0), (0.15, 0.8, 0.0064, 0.0), (0.4, 0.42, 0.04, 0.3)]
    clo = closure_residuals(list(CHANNELS), samples)
    for name, (r, o) in clo.items():
        note(f"  closure {name:12} residual {r:.1e} (largest output size {o:.2e} relative to the integrated integrand)")
    cworst_name = max(clo, key=lambda k: clo[k][0])
    ctrl = closure_residuals(['J1-odd'], samples, drop=('J1-odd', 1))['J1-odd'][0]
    note(f"  control: J1-odd without its second structure (phat_nu phat-slash): residual {ctrl:.2e}")
    check('CHP7', clo[cworst_name][0] < 1e-9 and ctrl > 1e-3,
          f"every structure list of the twelve channels is closed under the kernel: worst residual {clo[cworst_name][0]:.1e} "
          f"({cworst_name}) relative to the integrated size of the integrand, for 3 samples of (|p|, |k|, M2, xi) other than those of "
          f"Rust and a product rule of 8 x 6 x 12 points on the three-sphere that is exact in the two polar angles; the control "
          f"without the second structure of J1-odd has the residual {ctrl:.2e}")
    note(f"# {npass} PASS, {nfail} FAIL")
    with open(os.path.join(ROOT, 'reports', 'channels_python.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
