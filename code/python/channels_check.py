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
  that Rust exported (xi = 0.3, M^2 = 0.01, 16 psi nodes; grid nodes in data/channels/small_grid.csv).  It then
  computes the largest real eigenvalue of each small operator by the power method on A + s I, for both matrices.
  CHP4 does the same for the contact (four-fermion) operator, the current-current operator whose ladder kernel is the
  one above with D_{mu nu} = delta_{mu nu} (no momentum dependence), exported as data/channels/small_contact_<channel>.csv.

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
    N = len(k2s)
    A = [[0.0] * (n * N) for _ in range(n * N)]
    imag = 0.0
    for a in range(N):
        pm = math.sqrt(k2s[a])
        p = [0.0, 0.0, 0.0, pm]
        for b in range(N):
            km = math.sqrt(k2s[b])
            K = [[0.0] * n for _ in range(n)]
            for w, kh, Y in angles:
                q = [p[m] - km * kh[m] for m in range(4)]
                q2 = sum(x * x for x in q)
                if contact:  # current-current contact operator: D_{mu nu} = delta_{mu nu}
                    D = [[delta(mu, nu) for nu in range(4)] for mu in range(4)]
                else:
                    D = [[(delta(mu, nu) - (1 - xi) * q[mu] * q[nu] / q2) / (q2 + m2) for nu in range(4)] for mu in range(4)]
                for j in range(n):
                    for c in range(ncomp):
                        out = Z()
                        for mu in range(4):
                            gy = mul(gE[mu], Y[j][c])
                            for nu in range(4):
                                if D[mu][nu] != 0.0:
                                    out = add(out, sc(mul(gy, gE[nu]), D[mu][nu]))
                        for i in range(n):
                            z = trdag(tp[i][c], out)
                            K[i][j] += w * z.real
                            imag = max(imag, abs(w * z.imag))
            for i in range(n):
                for j in range(n):
                    A[i * N + a][j * N + b] = 0.25 * wk2s[b] * sum(Gi[i][l] * K[l][j] for l in range(n))
    return A, imag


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
    for name in CHANNELS:
        with open(os.path.join(DDIR, f'small_{name}.csv')) as f:
            R = [[float(x) for x in row.split(',')] for row in f.read().strip().split('\n')]
        A, imag = build_operator(name, k2s, wk2s, 0.01, 0.3, 16)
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
    for name in CHANNELS:
        with open(os.path.join(DDIR, f'small_contact_{name}.csv')) as f:
            R = [[float(x) for x in row.split(',')] for row in f.read().strip().split('\n')]
        A, _ = build_operator(name, k2s, wk2s, 0.0, 1.0, 16, contact=True)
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
    note(f"# {npass} PASS, {nfail} FAIL")
    with open(os.path.join(ROOT, 'reports', 'channels_python.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
