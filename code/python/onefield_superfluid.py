#!/usr/bin/env python3
"""onefield_superfluid.py -- Stage 3 (revision 11): the superfluid of the ONE dark spinor field in the Cooper phase.

Model (Stage 2 revision 9): one Dirac field mho, zeugon charges q_L = 2, q_R = 1, contact term +G_V J.J (J = mhobar gamma mho),
six-field term G_6 (D_L (D_R^dag)^2 + h.c.).  Fierz (OF-J5): G_V J.J = G_V (2 D_L^dag D_L + 2 D_R^dag D_R - 4 Phi^dag Phi).
Units: sharp Euclidean cutoff Lambda_UV = 1.  Couplings: kappa = 2 G_V Lambda^2/(4 pi^2) (Cooper channels; contact alone
condenses for kappa > 1); lam = 2 alpha_zeta/pi (zeugon); lam_g = lam (Feynman) or 3 lam/4 (Landau).
Channel kernels: L: kappa - 2 lam_g Dbar, R: kappa - lam_g/2 Dbar, Phi: -kappa + lam_g Dbar.
Gaps Delta_L, Delta_R are the Majorana masses of the Weyl fields mho_L and (mho_R)^c.

Three methods:
  CJT  momentum-dependent ladder, 64 Gauss-Legendre nodes in ln k^2 on [1e-6, 1], full 2x2 mass matrix (OF-CJT program)
  HS   constant gaps, auxiliary fields, zeugon projected: K_X = kappa + f_X lam_g <<Dbar>>, f_L = -2, f_R = -1/2;
       V_HS = sum_X (1/2)[Delta_X^2/(4 pi^2 K_X) - Loop(Delta_X^2)], gap condition K_X Itilde(Delta_X^2) = 1
  KS   constant-gap reference system in the CJT functional (exact exchange):
       V_KS = sum_X (1/2)[-Loop + Delta^2 Itilde/(2 pi^2) - K_X Delta^2 Itilde^2/(4 pi^2)], minimized on 0 < Delta <= 1
Decay constants (Pagels-Stokar for one Majorana fermion): F_X^2 = (1/8pi^2) int dk^2 k^2 (D^2 - k^2 D D'/2)/(k^2+D^2)^2,
constant gap: F_X^2 = Delta^2 Itilde_2(Delta^2)/(8 pi^2).  Zeugon (Higgs): M_z^2 = g^2 (16 F_L^2 + 4 F_R^2), g^2 = 2 pi^2 lam,
solved self-consistently.  Axion: f_a = F_L F_R / sqrt(F_R^2 + 4 F_L^2); condensates v_X = (1/8pi^2) int dk^2 k^2 D/(k^2+D^2);
m_a^2 = 2 g6 v_L v_R^2 (F_R^2 + 4 F_L^2)/(F_L^2 F_R^2), g6 = G_6 Lambda^5 (first order in g6).
Preskill bound on the cutoff: Lambda_P = 64 pi^3 M_z / (g^3 |Tr Q^3|), Tr Q^3 = 7.
"""
import math, sys

N = 64
def gl(n):
    xs = []; ws = []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1): p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1); dx = p1 / dp; x -= dx
            if abs(dx) < 1e-15: break
        xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws
_xs, _ws = gl(N); _xs, _ws = map(list, zip(*sorted(zip(_xs, _ws))))
A, B = math.log(1e-6), 0.0
K2 = [math.exp((B - A) / 2 * x + (B + A) / 2) for x in _xs]
W = [(B - A) / 2 * w * k for w, k in zip(_ws, K2)]          # weights of dk^2
PI2 = math.pi ** 2

def Dbar(p2, k2, mz2):
    om = p2 + k2 + mz2; return 2 / (om + math.sqrt(max(om * om - 4 * p2 * k2, 0.0)))
def It(d2): return 1 - d2 * math.log1p(1 / d2) if d2 > 0 else 1.0
def I2t(d2): return math.log1p(1 / d2) - 1 / (1 + d2)
def Loop(m2):                                               # 4 int_k ln(1 + m2/k^2), cutoff 1
    if m2 <= 0: return 0.0
    return (math.log1p(m2) + m2 - m2 * m2 * math.log1p(1 / m2)) / (8 * PI2)
FX = {'L': -2.0, 'R': -0.5, 'M': 1.0}

# ---------------- constant-gap methods ----------------
_DM = {}
def Dmat(mz2):
    if mz2 not in _DM:
        if len(_DM) > 50: _DM.clear()
        _DM[mz2] = [[Dbar(p, k, mz2) for k in K2] for p in K2]
    return _DM[mz2]
def dbl(d, mz2):
    w = [k / (k + d * d) for k in K2]; D = Dmat(mz2); u = [W[i] * w[i] for i in range(N)]
    num = sum(u[i] * sum(D[i][j] * u[j] for j in range(N)) for i in range(N))
    den = sum(W[i] * w[i] for i in range(N))
    return num / den ** 2
def Kproj(ch, d, kap, lam, mz2, landau):
    return kap + FX[ch] * lam * (0.75 if landau else 1.0) * dbl(d, mz2)
def VHS1(d, K): return 0.5 * (d * d / (4 * PI2 * K) - Loop(d * d))
def VKS1(d, K):
    i = It(d * d); return 0.5 * (-Loop(d * d) + d * d * i / (2 * PI2) - K * d * d * i * i / (4 * PI2))
def hs_gap(ch, kap, lam, mz2, landau):
    f = lambda d: Kproj(ch, d, kap, lam, mz2, landau) * It(d * d) - 1
    lo, hi = 1e-7, 1.0
    if f(lo) <= 0: return 0.0
    if f(hi) > 0: return hi
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)
def ks_gap(ch, kap, lam, mz2, landau):
    grid = [10 ** (-7 + 7 * i / 200) for i in range(201)]
    v = [VKS1(d, Kproj(ch, d, kap, lam, mz2, landau)) for d in grid]
    best = None
    for i in range(1, 200):
        if v[i] < v[i - 1] and v[i] <= v[i + 1] and v[i] < 0 and (best is None or v[i] < v[best]): best = i
    if best is None: return 0.0
    a, b = grid[best - 1], grid[best + 1]; g = (math.sqrt(5) - 1) / 2
    F = lambda d: VKS1(d, Kproj(ch, d, kap, lam, mz2, landau))
    c, e = b - g * (b - a), a + g * (b - a)
    for _ in range(50):
        if F(c) < F(e): b = e
        else: a = c
        c, e = b - g * (b - a), a + g * (b - a)
    return (a + b) / 2
def F2const(d): return d * d * I2t(d * d) / (8 * PI2) if d > 0 else 0.0
def vconst(d): return d * It(d * d) / (8 * PI2)              # (1/8pi^2) int dk^2 k^2 d/(k^2+d^2)
def selfcons_const(method, kap, lam, landau, it=60):
    mz2 = 0.0; gapf = hs_gap if method == 'HS' else ks_gap
    for n in range(it):
        dL = gapf('L', kap, lam, mz2, landau); dR = gapf('R', kap, lam, mz2, landau)
        new = 2 * PI2 * lam * (16 * F2const(dL) + 4 * F2const(dR))
        if abs(new - mz2) < 1e-12: mz2 = new; break
        mz2 = 0.5 * mz2 + 0.5 * new
    dL = gapf('L', kap, lam, mz2, landau); dR = gapf('R', kap, lam, mz2, landau)
    KL = Kproj('L', dL, kap, lam, mz2, landau); KR = Kproj('R', dR, kap, lam, mz2, landau)
    V = (VHS1 if method == 'HS' else VKS1)
    vac = (V(dL, KL) if dL > 0 else 0) + (V(dR, KR) if dR > 0 else 0)
    return dict(dL=dL, dR=dR, mz2=mz2, FL2=F2const(dL), FR2=F2const(dR), vL=vconst(dL), vR=vconst(dR), V=vac, KL=KL, KR=KR)

# ---------------- CJT ----------------
def kernels(kap, lam, mz2, landau):
    lg = lam * (0.75 if landau else 1.0)
    ker = {}
    for ch, kc in (('M', -kap), ('L', kap), ('R', kap)):
        ker[ch] = [[(kc + FX[ch] * lg * Dbar(p, k, mz2)) * W[j] for j, k in enumerate(K2)] for p in K2]
    return ker
def smat(M, L, R, k2):
    a11 = k2 + L * L + M * M; a12 = L * M + M * R; a22 = k2 + M * M + R * R
    det = a11 * a22 - a12 * a12; i11, i12, i22 = a22 / det, -a12 / det, a11 / det
    return L * i11 + M * i12, (L * i12 + M * i22 + M * i11 + R * i12) / 2, M * i12 + R * i22
def cjt_solve(ker, M, L, R, it=4000, tol=1e-11):
    # X(p) = sum_j ker[p][j] * k_j^2 * s_X(k_j)
    for n in range(it):
        S = [smat(M[j], L[j], R[j], K2[j]) for j in range(N)]
        kS = [(K2[j] * S[j][0], K2[j] * S[j][1], K2[j] * S[j][2]) for j in range(N)]
        nM = [sum(r[j] * kS[j][1] for j in range(N)) for r in ker['M']]
        nL = [sum(r[j] * kS[j][0] for j in range(N)) for r in ker['L']]
        nR = [sum(r[j] * kS[j][2] for j in range(N)) for r in ker['R']]
        err = max(max(abs(x - y) for x, y in zip(a, b)) for a, b in ((nM, M), (nL, L), (nR, R)))
        M = [(x + y) / 2 for x, y in zip(nM, M)]; L = [(x + y) / 2 for x, y in zip(nL, L)]; R = [(x + y) / 2 for x, y in zip(nR, R)]
        if err < tol: break
    return M, L, R
def cjt_energy(ker, M, L, R):                                 # 16 pi^2 V_CJT
    S = [smat(M[j], L[j], R[j], K2[j]) for j in range(N)]; v = 0.0
    for j in range(N):
        k2 = K2[j]; m, l, r = M[j], L[j], R[j]
        trln = math.log((k2 * k2 + k2 * (l * l + r * r + 2 * m * m) + (l * r - m * m) ** 2) / (k2 * k2))
        s11, s12, s22 = S[j]; v += W[j] * k2 * (-2 * trln + 4 * (l * s11 + 2 * m * s12 + r * s22))
    for i in range(N):
        s11, s12, s22 = S[i]
        KM = sum(ker['M'][i][j] * K2[j] * S[j][1] for j in range(N)); KL = sum(ker['L'][i][j] * K2[j] * S[j][0] for j in range(N))
        KR = sum(ker['R'][i][j] * K2[j] * S[j][2] for j in range(N))
        v -= 2 * W[i] * K2[i] * (s11 * KL + 2 * s12 * KM + s22 * KR)
    return v
def gap_at(ch, p2, kap, lam, mz2, landau, S):
    lg = lam * (0.75 if landau else 1.0); kc = -kap if ch == 'M' else kap; idx = {'L': 0, 'M': 1, 'R': 2}[ch]
    return sum((kc + FX[ch] * lg * Dbar(p2, K2[j], mz2)) * W[j] * K2[j] * S[j][idx] for j in range(N))
def F2_PS(ch, X, kap, lam, mz2, landau, M, L, R):
    S = [smat(M[j], L[j], R[j], K2[j]) for j in range(N)]; h = 1e-4; tot = 0.0
    for j in range(N):
        k2 = K2[j]; d = X[j]
        dp = gap_at(ch, k2 * math.exp(h), kap, lam, mz2, landau, S); dm = gap_at(ch, k2 * math.exp(-h), kap, lam, mz2, landau, S)
        dd = (dp - dm) / (2 * h) / k2                           # dDelta/dk^2
        tot += W[j] * k2 * (d * d - k2 * d * dd / 2) / (k2 + d * d) ** 2
    return tot / (8 * PI2)
def vPS(X): return sum(W[j] * K2[j] * X[j] / (K2[j] + X[j] ** 2) for j in range(N)) / (8 * PI2)
def selfcons_cjt(kap, lam, landau, it=40, start=(0.0, 0.3, 0.3)):
    mz2 = 0.0; M = [start[0]] * N; L = [start[1]] * N; R = [start[2]] * N
    for n in range(it):
        ker = kernels(kap, lam, mz2, landau); M, L, R = cjt_solve(ker, M, L, R)
        FL2 = F2_PS('L', L, kap, lam, mz2, landau, M, L, R); FR2 = F2_PS('R', R, kap, lam, mz2, landau, M, L, R)
        new = 2 * PI2 * lam * (16 * FL2 + 4 * FR2)
        if abs(new - mz2) < 1e-10: mz2 = new; break
        mz2 = 0.5 * mz2 + 0.5 * new
    ker = kernels(kap, lam, mz2, landau); M, L, R = cjt_solve(ker, M, L, R)
    FL2 = F2_PS('L', L, kap, lam, mz2, landau, M, L, R); FR2 = F2_PS('R', R, kap, lam, mz2, landau, M, L, R)
    return dict(dL=abs(L[0]), dR=abs(R[0]), dM=abs(M[0]), mz2=mz2, FL2=FL2, FR2=FR2, vL=abs(vPS(L)), vR=abs(vPS(R)),
                V=cjt_energy(ker, M, L, R) / (16 * PI2), arrays=(M, L, R))

def derived(r, lam, g6=1.0):
    FL2, FR2 = r['FL2'], r['FR2']
    fa = math.sqrt(FL2 * FR2 / (FR2 + 4 * FL2)) if FL2 > 0 and FR2 > 0 else 0.0
    ma2 = 2 * g6 * r['vL'] * r['vR'] ** 2 * (FR2 + 4 * FL2) / (FL2 * FR2) if fa > 0 else 0.0
    g = math.sqrt(2 * PI2 * lam); Mz = math.sqrt(r['mz2'])
    LamP = 64 * math.pi ** 3 * Mz / (g ** 3 * 7) if lam > 0 else float('inf')
    return dict(fa=fa, ma2_over_g6=ma2, Mz=Mz, LamP=LamP)

res = []
def check(cid, ok, what):
    res.append(ok); print("CHECK %s %s  %s" % (cid, "PASS" if ok else "FAIL", what)); sys.stdout.flush()

if __name__ == "__main__":
    KAP, LAM = 1.3, 0.05                                      # benchmark set C (Section 8 of Stage 3)
    x = dbl(1e-4, 0.0)
    check("SF01", abs(x - 2) < 0.02, "<<Dbar>>(1e-4, 0) = %.4f (limit 2): constant-gap lines kappa_c,L = 1 + 4 lam_g, kappa_c,R = 1 + lam_g" % x)
    ok = True; out = []
    for ch, c in (('L', 8), ('R', 2)):
        for lam in (0.05, 0.1):
            pred = (1 + math.sqrt(1 + c * lam)) ** 2 / 4
            def has(k):
                ker = kernels(k, lam, 0.0, False)
                st = ([0.0] * N, ([0.05] * N if ch == 'L' else [0.0] * N), ([0.05] * N if ch == 'R' else [0.0] * N))
                M, L, R = cjt_solve(ker, *st, it=6000, tol=1e-13)
                return abs((L if ch == 'L' else R)[0]) > 1e-6
            ok_ch = has(pred + 0.02) and not has(pred - 0.02); ok &= ok_ch; out.append("%s lam %.2f kc %.4f %s" % (ch, lam, pred, ok_ch))
    check("SF02", ok, "CJT critical lines, massless zeugon: " + "; ".join(out))
    table = {}
    for landau in (False, True):
        for meth in ('CJT', 'HS', 'KS'):
            table[(meth, landau)] = selfcons_cjt(KAP, LAM, landau) if meth == 'CJT' else selfcons_const(meth, KAP, LAM, landau)
    ok = all(r['dL'] > 1e-4 and r['dR'] > 1e-4 and r['V'] < 0 for r in table.values())
    check("SF03", ok, "set C (kappa 1.3, lam 0.05): " + "; ".join("%s %s dL %.4f dR %.4f Mz %.4f V %.3e" % (m, "Lan" if l else "Fey", r['dL'], r['dR'], math.sqrt(r['mz2']), r['V']) for (m, l), r in table.items()))
    check("SF04", all(r['dL'] < r['dR'] for r in table.values()), "Delta_L < Delta_R in all six")
    ok = True; txt = []
    for landau in (False, True):
        r = table[('CJT', landau)]; ker = kernels(KAP, LAM, r['mz2'], landau); best = None
        for st in ((0.3, 0, 0), (0, 0.3, 0.3), (0, 0.3, -0.3), (0.3, 0.3, 0.3), (0.3, 0.3, -0.3), (0.2, 0.1, 0.1), (0.2, 0.1, -0.1)):
            M, L, R = cjt_solve(ker, [st[0]] * N, [st[1]] * N, [st[2]] * N)
            v = cjt_energy(ker, M, L, R)
            if best is None or v < best[0]: best = (v, M[0], L[0], R[0])
        good = abs(best[1]) < 1e-4 and abs(best[2]) > 1e-4 and abs(best[3]) > 1e-4; ok &= good
        txt.append("%s vacuum (Phi, DL, DR) = (%.4f, %.4f, %.4f)" % ("Landau" if landau else "Feynman", best[1], best[2], best[3]))
    check("SF05", ok, "; ".join(txt))
    r = table[('HS', False)]; ok = True; txt = []
    for ch in ('L', 'R'):
        d = r['d' + ch]; K = r['K' + ch]; h = 1e-4 * d
        vpp = (VHS1(d + h, K) - 2 * VHS1(d, K) + VHS1(d - h, K)) / h ** 2
        Z = I2t(d * d) / (16 * PI2); ms = math.sqrt(vpp / (2 * Z)); ok &= abs(ms / (2 * d) - 1) < 1e-3; txt.append("%s m_sigma/(2 Delta) = %.5f" % (ch, ms / (2 * d)))
    check("SF06", ok, "HS amplitude modes, frozen K: " + "; ".join(txt))
    r = table[('KS', False)]; txt = []; ok = True
    for ch in ('L', 'R'):
        d = r['d' + ch]; h = 2e-3 * d
        Fv = lambda x: VKS1(x, Kproj(ch, x, KAP, LAM, r['mz2'], False))
        vpp = (Fv(d + h) - 2 * Fv(d) + Fv(d - h)) / h ** 2; Z = I2t(d * d) / (16 * PI2)
        ms = math.sqrt(vpp / (2 * Z)) if vpp > 0 else float('nan'); ok &= vpp > 0; txt.append("%s m_sigma = %.4f (Delta %.4f)" % (ch, ms, d))
    check("SF07", ok, "KS amplitude modes, K(Delta) varying, Feynman: " + "; ".join(txt))
    ok = True; txt = []
    for meth in ('CJT', 'HS', 'KS'):
        r = table[(meth, False)]; d = derived(r, LAM); ok &= d['fa'] > 0 and d['LamP'] > 1
        txt.append("%s F_L %.5f F_R %.5f f_a %.5f M_z %.5f v_L %.3e v_R %.3e m_a^2/g6 %.4e Lambda_P %.1f" % (meth, math.sqrt(r['FL2']), math.sqrt(r['FR2']), d['fa'], d['Mz'], r['vL'], r['vR'], d['ma2_over_g6'], d['LamP']))
    check("SF08", ok, "Feynman: " + "; ".join(txt) + " (cutoff 1 lies below the Preskill bound)")
    # SF10 KS: the second stationary point, Itilde = 2 Delta^2 Itilde_2, at Delta_* = 0.74187, is a maximum for K < K_* = 1/Itilde(Delta_*^2);
    # every projected coupling used here is at most kappa <= 1.4 < K_*
    lo, hi = 0.5, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if It(mid * mid) - 2 * mid * mid * I2t(mid * mid) > 0: lo = mid
        else: hi = mid
    dst = (lo + hi) / 2; Kst = 1 / It(dst * dst)
    Kmax = max(max(r['KL'], r['KR']) for (m, l), r in table.items() if m != 'CJT')
    check("SF10", abs(dst - 0.74187) < 1e-4 and Kst > 1.4 and Kmax <= 1.4, "Delta_* = %.5f, K_* = %.4f, largest K used %.4f" % (dst, Kst, Kmax))
    # SF11 CJT potential along the scaled family Sigma_X = t Delta_X(k): V(0) = 0, minimum at t = 1 (Mexican hat), and the
    # amplitude-mode masses m_sigma_X^2 = V_tt / F_X^2
    ok = True; txt = []
    for landau in (False, True):
        r = table[('CJT', landau)]; M, L, R = r['arrays']; ker = kernels(KAP, LAM, r['mz2'], landau)
        for ch in ('L', 'R'):
            def V(t):
                LL = [t * x for x in L] if ch == 'L' else L; RR = [t * x for x in R] if ch == 'R' else R
                return cjt_energy(ker, M, LL, RR) / (16 * PI2)
            h = 1e-3; v0, v1, vp, vm = V(0.0), V(1.0), V(1 + h), V(1 - h)
            vtt = (vp - 2 * v1 + vm) / h ** 2; ms = math.sqrt(vtt / r['F' + ch + '2']) if vtt > 0 else float('nan')
            grid = [V(0.1 * i) for i in range(17)]; imin = min(range(17), key=lambda i: grid[i])
            good = vtt > 0 and imin == 10 and abs((vp - vm) / (2 * h)) < 1e-3 * abs(vtt); ok &= good
            txt.append("%s %s m_sigma %.4f (2 Sigma(0) = %.4f)" % ("Lan" if landau else "Fey", ch, ms, 2 * abs((L if ch == 'L' else R)[0])))
    check("SF11", ok, "CJT scaled family: minimum at t = 1, " + "; ".join(txt))
    import os
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "reports", "onefield_superfluid_table.txt")
    with open(out, "w") as f:
        f.write("method gauge Delta_L Delta_R M_z F_L F_R f_a v_L v_R m_a^2/g6 V Lambda_P (cutoff units, kappa 1.3, lam 0.05)\n")
        for (m, l), r in table.items():
            d = derived(r, LAM)
            f.write("%s %s %.6f %.6f %.6f %.6f %.6f %.6f %.6e %.6e %.6e %.6e %.2f\n" % (m, "Landau" if l else "Feynman", r['dL'], r['dR'], d['Mz'], math.sqrt(r['FL2']), math.sqrt(r['FR2']), d['fa'], r['vL'], r['vR'], d['ma2_over_g6'], r['V'], d['LamP']))
    print("%d/%d checks PASS" % (sum(res), len(res)))
