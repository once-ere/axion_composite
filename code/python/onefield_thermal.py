"""Thermal quasi-particles as dark matter in the one-field model (set C), Python, standard library only.

THE SCENARIO.  The dark sector was once in equilibrium with itself at a temperature T' = xi_h T fixed at the hot epoch,
when it held the two Weyl fields of the dark spinor and the massless zeugon (g_d = 2 x 2 x 7/8 + 2 = 5.5), while the
Standard Model had g_s = 106.75.  After condensation the Majorana quasi-particles Psi_L, Psi_R (masses Delta_L, Delta_R)
annihilate into the light bosons of the dark sector and freeze out; the zeugons decay into axions (Stage 4), so all dark
entropy ends in the massless axion.  Psi_L and Psi_R are stable separately (Z_2 x Z_2), and Psi_L Psi_R cannot annihilate.

LAGRANGIAN of one species X (Weyl field xi of charge q, Majorana Psi = (xi, xi^dagger), chiral representation,
gamma5 = diag(-1, -1, 1, 1), metric (+,-,-,-), unitary gauge theta_X = c_X a):
    (1/2) Psibar i dslash Psi - (1/2) Delta (1 + sigma/F) Psibar (cos theta + i gamma5 sin theta) Psi
    + (q g/2) Z_mu Psibar gamma^mu gamma5 Psi
    + B sigma (da)^2 + A sigma Z.da + C sigma Z.Z     (B = F c^2, A = 4 F c q g, C = 4 F q^2 g^2; Stage 4)
Feynman rules (Majorana: a term -(1/2) Psibar L Psi gives the vertex -i L; outgoing bosons, d -> +i k):
    sigma Psi Psi: -i Delta/F;  a Psi Psi: Delta c gamma5;  a a Psi Psi: i Delta c^2;  Z Psi Psi: i q g eslash gamma5;
    sigma a a: -2 i B k1.k2;  sigma Z a: -A e.k_a;  sigma Z Z: 2 i C e1.e2;
    fermion propagator i(qslash + m)/(q^2 - m^2);  sigma propagator i/(s - m_s^2 + i m_s Gamma_s), Gamma_s from Stage 4.
For Psi(p1) Psi(p2) -> B1(k1) B2(k2), iM = vbar(p2) G u(p1) with t-, u- and s-channel and contact terms, and
    sum over spins |M|^2 = Tr[(p2slash - m) G (p1slash + m) gamma0 G^dagger gamma0].
Equivalent rule after the rotation xi -> e^{i theta/2} xi (derivative coupling, no contact term):  a Psi Psi: -(c/2) kslash gamma5.
Eaten phase G (for the equivalence theorem): theta_X = c_X a + d_X G, d_X = 2 q_X g/M_zeta; its rules follow from those of a
    with c -> d, the contact term a G Psi Psi: i Delta c d, sigma G a: -2 i F c d k_G.k_a, sigma G G: -2 i F d^2 k1.k2.

CROSS-SECTION AND THERMAL AVERAGE.  sigma(s) = S p_f/(64 pi^2 s p_i) Int dOmega (1/4) sum |M|^2, S = 1/2 for identical
bosons; Gondolo-Gelmini for two particles of mass m at temperature T', with k_n(x) = e^x K_n(x) and sqrt(s) = 2 m + z T':
    <sigma v> = [1/(8 m^4 T' k_2(m/T')^2)] Int_0^oo dz e^{-z} sigma (s - 4 m^2) sqrt(s) k_1(sqrt(s)/T') 2 sqrt(s) T'.
BOLTZMANN EQUATION.  Y = n/s_SM; clock tau' = -ln T'; the Standard Model temperature follows from conservation of the dark
entropy, T = T' (g_sd(T')/5.5)^(1/3)/xi_h, with g_sd(T') the entropy degrees of freedom of axion, zeugon and both
quasi-particles (the broad amplitude modes are left out); then
    dY/dtau' = -(s_SM <sigma v>/H) (Y^2 - Y_eq^2) [1 + (1/3) dln g_sd/dln T'],
    H^2 = (pi^2/90)(106.75 T^4 + g_sd(T') T'^4)/Mbar^2  (the dark energy density counted with g_sd),
solved with the backward Euler rule (a quadratic per step) and Richardson extrapolation from two step sizes.
Omega h^2 = m Y S0_RHOC with m in GeV.

CHECKS (reports/onefield_thermal_python.txt)
  TH01  the two forms of the axion coupling give the same sum |M|^2 for a a and Z a (field redefinition)
  TH02  equivalence theorem: |M(Z_L Z_L)|^2 -> |M(G G)|^2 and |M(Z_L a)|^2 -> |M(G a)|^2 as s grows
  TH03  near threshold the s-wave of Psi Psi -> a a vanishes (CP: sigma v grows as v^2); sigma v by channel, all rows
  TH04  thermal averages at x' = m/T' = 10, 20, 30; two quadratures agree
  TH05  Boltzmann equation: two step sizes agree; yields at one cutoff; a standard particle of 100 GeV with
        <sigma v> = 2.2e-26 cm^3/s gives Omega h^2 near 0.1 with this solver
  TH07  at high energy sum |M(a a)|^2 stays bounded, and grows like s if the sign of the sigma exchange is reversed
  TH06  Lambda_UV for which the two quasi-particles give Omega h^2 = 0.120, at xi_h = 1, the ACT bound, 0.5 and 0.3, and
        Delta N_eff = (4/7)(5.5 x 10.75/106.75)^(4/3) xi_h^4
"""
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []


def check(cid, ok, msg):
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")
    print(OUT[-1], flush=True)


G_Z = math.sqrt(2 * math.pi**2 * 0.05)
MPL = 2.435e18
S0_RHOC = 2891.2 / 1.05375e-5
GSM = 106.75
GHOT = 5.5

with open(os.path.join(ROOT, "reports", "onefield_superfluid_table.txt")) as f:
    TAB = [ln.split() for ln in f.read().splitlines()[1:] if ln.strip()]


def table_row(meth, gauge):
    r = next(p for p in TAB if p[0] == meth and p[1] == gauge)
    v = [float(x) for x in r[2:8]]
    return dict(dl=v[0], dr=v[1], mz=v[2], fl=v[3], fr=v[4], fa=v[5])


# amplitude-mode masses (checks SF06, SF07, SF11); HS: 2 Delta_X
MSIG = {("CJT", "Feynman"): (0.360223, 0.462403), ("KS", "Feynman"): (0.345993, 0.458528),
        ("CJT", "Landau"): (0.403361, 0.468487)}


def species(meth, gauge):
    """the parameters of Psi_L and Psi_R for one row (units Lambda_UV)"""
    r = table_row(meth, gauge)
    ms = MSIG.get((meth, gauge), (2 * r["dl"], 2 * r["dr"]))
    out = []
    for x, m, F, c, q, msg in (("L", r["dl"], r["fl"], r["fa"] / r["fl"]**2, 2, ms[0]),
                               ("R", r["dr"], r["fr"], -2 * r["fa"] / r["fr"]**2, 1, ms[1])):
        B, A, C = F * c * c, 4 * F * c * q * G_Z, 4 * F * q * q * G_Z**2
        M = r["mz"]
        gam = (B * B * msg**3 / (32 * math.pi) + A * A * (msg**2 - M**2) ** 3 / (64 * math.pi * msg**3 * M**2)
               + C * C / (8 * math.pi * msg) * math.sqrt(1 - 4 * M**2 / msg**2) * (2 + (msg**2 - 2 * M**2) ** 2 / (4 * M**4)))
        out.append(dict(name=x, m=m, F=F, c=c, q=q, B=B, A=A, C=C, M=M, ms=msg, gs=gam, d=2 * q * G_Z / M))
    return out


# ---------------------------------------------------------------- Dirac algebra (4 x 4 complex, chiral representation)
def cmat(rows):
    return [[complex(x) for x in r] for r in rows]


I4 = cmat([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
Z4 = cmat([[0] * 4] * 4)
G0 = cmat([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
G1 = cmat([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]])
G2 = cmat([[0, 0, 0, -1j], [0, 0, 1j, 0], [0, 1j, 0, 0], [-1j, 0, 0, 0]])
G3 = cmat([[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]])
G5 = cmat([[-1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])


def mm(a, b):
    return [[a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j] + a[i][3] * b[3][j] for j in range(4)] for i in range(4)]


def add(*ms):
    return [[sum(m[i][j] for m in ms) for j in range(4)] for i in range(4)]


def scal(z, a):
    return [[z * a[i][j] for j in range(4)] for i in range(4)]


def slash(p):
    return [[p[0] * G0[i][j] - p[1] * G1[i][j] - p[2] * G2[i][j] - p[3] * G3[i][j] for j in range(4)] for i in range(4)]


def dot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def vadd(a, b):
    return [a[i] + b[i] for i in range(4)]


def vsub(a, b):
    return [a[i] - b[i] for i in range(4)]


def bar(a):
    """gamma0 a^dagger gamma0"""
    ad = [[a[j][i].conjugate() for j in range(4)] for i in range(4)]
    return mm(G0, mm(ad, G0))


def spinsum(G, p1, p2, m):
    """sum over spins of |vbar(p2) G u(p1)|^2"""
    a = add(slash(p2), scal(-m, I4))
    b = add(slash(p1), scal(m, I4))
    t = mm(mm(a, G), mm(b, bar(G)))
    return (t[0][0] + t[1][1] + t[2][2] + t[3][3]).real


def prop(q, m):
    return scal(1j / (dot(q, q) - m * m), add(slash(q), scal(m, I4)))


def pols(k, M):
    """three real polarization vectors of a vector boson of mass M and momentum k (contravariant), the last longitudinal"""
    kk = math.sqrt(k[1]**2 + k[2]**2 + k[3]**2)
    n = [k[1] / kk, k[2] / kk, k[3] / kk]
    a = [1.0, 0.0, 0.0] if abs(n[0]) < 0.9 else [0.0, 1.0, 0.0]
    pr = a[0] * n[0] + a[1] * n[1] + a[2] * n[2]
    e1 = [a[i] - pr * n[i] for i in range(3)]
    l1 = math.sqrt(sum(x * x for x in e1))
    e1 = [x / l1 for x in e1]
    e2 = [n[1] * e1[2] - n[2] * e1[1], n[2] * e1[0] - n[0] * e1[2], n[0] * e1[1] - n[1] * e1[0]]
    return [[0.0] + e1, [0.0] + e2, [kk / M] + [k[0] / M * x for x in n]]


# ---------------------------------------------------------------- amplitudes
def g_matrix(sp, final, p1, p2, k1, k2, e1=None, e2=None, form="nonderiv"):
    """G with iM = vbar(p2) G u(p1); final in aa, Za, ZZ, GG, Ga; e1, e2 polarizations of the vector bosons"""
    m, F, c, q, d = sp["m"], sp["F"], sp["c"], sp["q"], sp["d"]
    pt = vadd(p1, p2)
    s = dot(pt, pt)
    ps = 1j / (s - sp["ms"]**2 + 1j * sp["ms"] * sp["gs"])
    ys = -1j * m / F

    def va(k, cc):
        return scal(m * cc, G5) if form == "nonderiv" else scal(-cc / 2, mm(slash(k), G5))

    def vz(e):
        return scal(1j * q * G_Z, mm(slash(e), G5))

    if final == "aa":
        v1, v2 = va(k1, c), va(k2, c)
        cont = scal(1j * m * c * c, I4) if form == "nonderiv" else Z4
        sv = -2j * sp["B"] * dot(k1, k2)
    elif final == "GG":
        v1, v2 = va(k1, d), va(k2, d)
        cont = scal(1j * m * d * d, I4)
        sv = -2j * F * d * d * dot(k1, k2)
    elif final == "Ga":
        v1, v2 = va(k1, d), va(k2, c)
        cont = scal(1j * m * c * d, I4)
        sv = -2j * F * c * d * dot(k1, k2)
    elif final == "Za":
        v1, v2 = vz(e1), va(k2, c)
        cont = Z4
        sv = -sp["A"] * dot(e1, k2)
    else:
        v1, v2 = vz(e1), vz(e2)
        cont = Z4
        sv = 2j * sp["C"] * dot(e1, e2)
    t = mm(v2, mm(prop(vsub(p1, k1), m), v1))
    u = mm(v1, mm(prop(vsub(p1, k2), m), v2))
    return add(t, u, cont, scal(ys * ps * sv, I4))


def kinematics(sqs, m, m1, m2, cth, phi=0.3):
    pi = math.sqrt(sqs * sqs / 4 - m * m)
    pf = math.sqrt((sqs * sqs - (m1 + m2) ** 2) * (sqs * sqs - (m1 - m2) ** 2)) / (2 * sqs)
    p1 = [sqs / 2, 0.0, 0.0, pi]
    p2 = [sqs / 2, 0.0, 0.0, -pi]
    sth = math.sqrt(max(0.0, 1 - cth * cth))
    n = [sth * math.cos(phi), sth * math.sin(phi), cth]
    k1 = [math.sqrt(pf * pf + m1 * m1)] + [pf * x for x in n]
    k2 = [math.sqrt(pf * pf + m2 * m2)] + [-pf * x for x in n]
    return p1, p2, k1, k2, pi, pf


MASSES = {"aa": (0, 0), "Za": (1, 0), "ZZ": (1, 1)}


def sumsq(sp, final, sqs, cth, form="nonderiv"):
    """sum over spins and polarizations of |M|^2"""
    m1 = sp["M"] * MASSES[final][0]
    m2 = sp["M"] * MASSES[final][1]
    p1, p2, k1, k2, _, _ = kinematics(sqs, sp["m"], m1, m2, cth)
    if final == "aa":
        return spinsum(g_matrix(sp, "aa", p1, p2, k1, k2, form=form), p1, p2, sp["m"])
    if final == "Za":
        return sum(spinsum(g_matrix(sp, "Za", p1, p2, k1, k2, e, form=form), p1, p2, sp["m"]) for e in pols(k1, sp["M"]))
    return sum(spinsum(g_matrix(sp, "ZZ", p1, p2, k1, k2, e, f), p1, p2, sp["m"])
               for e in pols(k1, sp["M"]) for f in pols(k2, sp["M"]))


def gauss_legendre(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


GLX, GLW = gauss_legendre(16)


def sigma_pi2(sp, final, sqs):
    """sigma(s) p_i^2 of one channel (finite at threshold)"""
    m1 = sp["M"] * MASSES[final][0]
    m2 = sp["M"] * MASSES[final][1]
    if sqs <= m1 + m2:
        return 0.0
    _, _, _, _, pi, pf = kinematics(sqs, sp["m"], m1, m2, 0.0)
    ang = 2 * math.pi * sum(w * sumsq(sp, final, sqs, x) for x, w in zip(GLX, GLW)) / 4
    S = 0.5 if final in ("aa", "ZZ") else 1.0
    return S * pf * pi * ang / (64 * math.pi**2 * sqs * sqs)


def sv_threshold(sp, final, v=1e-4):
    """sigma v_rel (v_rel = 2 v, v the speed of each particle in the centre-of-mass frame)"""
    m = sp["m"]
    pi = m * v / math.sqrt(1 - v * v)
    sqs = 2 * math.sqrt(m * m + pi * pi)
    return sigma_pi2(sp, final, sqs) / (pi * pi) * 2 * v


# ---------------------------------------------------------------- TH01 field redefinition
sps = species("CJT", "Feynman")
dev = 0.0
for sp in sps:
    for fin in ("aa", "Za"):
        for sqs, cth in ((2.05 * sp["m"], 0.3), (2.6 * sp["m"], -0.7), (5.0 * sp["m"], 0.9)):
            a = sumsq(sp, fin, sqs, cth, "nonderiv")
            b = sumsq(sp, fin, sqs, cth, "deriv")
            dev = max(dev, abs(a / b - 1))
check("TH01", dev < 1e-10, f"sum |M|^2 for a a and Z a with the non-derivative and the derivative axion coupling, 12 points: "
      f"largest relative difference {dev:.1e}")


# ---------------------------------------------------------------- TH02 equivalence theorem
def long_vs_goldstone(sp, final, sqs, cth):
    m1 = sp["M"]
    m2 = sp["M"] if final == "ZZ" else 0.0
    p1, p2, k1, k2, _, _ = kinematics(sqs, sp["m"], m1, m2, cth)
    if final == "ZZ":
        gz = g_matrix(sp, "ZZ", p1, p2, k1, k2, pols(k1, m1)[2], pols(k2, m2)[2])
        gg = g_matrix(sp, "GG", p1, p2, k1, k2)
    else:
        gz = g_matrix(sp, "Za", p1, p2, k1, k2, pols(k1, m1)[2])
        gg = g_matrix(sp, "Ga", p1, p2, k1, k2)
    return spinsum(gz, p1, p2, sp["m"]) / spinsum(gg, p1, p2, sp["m"])


eq = []
for sp in sps:
    for fin in ("ZZ", "Za"):
        r = [long_vs_goldstone(sp, fin, f * sp["m"], 0.37) for f in (10.0, 30.0, 300.0)]
        eq.append((sp["name"], fin, r))
# Z a: equal at every energy; Z Z: the ratio tends to 1 as s grows
ok2 = all((max(abs(x - 1) for x in r) < 1e-9) if f == "Za" else (abs(r[2] - 1) < abs(r[1] - 1) < abs(r[0] - 1) and abs(r[2] - 1) < 1e-4)
          for _, f, r in eq)
check("TH02", ok2, "; ".join(f"Psi_{n} -> {f}: |M(longitudinal)|^2/|M(Goldstone)|^2 = {r[0]:.6f}, {r[1]:.6f}, {r[2]:.8f} at "
                             f"sqrt(s) = 10, 30, 300 m" for n, f, r in eq))

# ---------------------------------------------------------------- TH07 sign of the s-channel amplitude mode
# at s >> m_sigma^2 the sigma exchange tends to -i Delta c^2 and cancels the contact term, so sum |M(a a)|^2 stays bounded;
# with the opposite sign of the sigma exchange it grows like s.  TH01 and TH02 are blind to this sign.
def aa_he(sp, sqs, flip):
    p1, p2, k1, k2, _, _ = kinematics(sqs, sp["m"], 0.0, 0.0, 0.37)
    g = g_matrix(sp, "aa", p1, p2, k1, k2)
    if flip:
        s_ = dot(vadd(p1, p2), vadd(p1, p2))
        ps = 1j / (s_ - sp["ms"]**2 + 1j * sp["ms"] * sp["gs"])
        g = add(g, scal(-2 * (-1j * sp["m"] / sp["F"]) * ps * (-2j * sp["B"] * dot(k1, k2)), I4))
    return spinsum(g, p1, p2, sp["m"])


he = [(sp["name"], [aa_he(sp, f * sp["m"], False) for f in (10.0, 100.0, 1000.0)],
       [aa_he(sp, f * sp["m"], True) for f in (10.0, 100.0, 1000.0)]) for sp in sps]
check("TH07", all(abs(a[2] / a[1] - 1) < 0.05 and b[2] / b[1] > 50 for _, a, b in he),
      "; ".join(f"Psi_{n} -> a a, sum |M|^2 at sqrt(s) = 10, 100, 1000 m: {a[0]:.4e}, {a[1]:.4e}, {a[2]:.4e} (bounded); with the "
                f"sigma exchange of opposite sign {b[0]:.4e}, {b[1]:.4e}, {b[2]:.4e} (grows like s)" for n, a, b in he))

# ---------------------------------------------------------------- TH03 threshold
rows3, ok3 = [], True
for meth, gauge in (("CJT", "Feynman"), ("HS", "Feynman"), ("KS", "Feynman"), ("CJT", "Landau")):
    for sp in species(meth, gauge):
        sv = {f: sv_threshold(sp, f) for f in ("aa", "Za", "ZZ")}
        rat = {f: sv_threshold(sp, f, 2e-4) / sv[f] for f in ("aa", "Za", "ZZ")}
        ok3 &= abs(rat["aa"] - 4) < 0.01 and abs(rat["Za"] - 4) < 0.01 and abs(rat["ZZ"] - 1) < 0.01
        rows3.append(f"{meth} {gauge} Psi_{sp['name']}: m^2 sigma v = aa {sv['aa'] * sp['m']**2:.3e} (ratio {rat['aa']:.4f}), "
                     f"Za {sv['Za'] * sp['m']**2:.3e} ({rat['Za']:.4f}), ZZ {sv['ZZ'] * sp['m']**2:.5e} ({rat['ZZ']:.4f})")
check("TH03", ok3, "v = 1e-4 (speed of each particle), ratio = sigma v(2e-4)/sigma v(1e-4): 4 for a a and Z a (p-wave only, "
      "the s-wave vanishes), 1 for Z Z (s-wave); " + "; ".join(rows3))


# ---------------------------------------------------------------- TH04 thermal averages
def kscaled(n, x, N=400):
    """k_n(x) = e^x K_n(x) = Int_0^oo exp(-x (cosh t - 1)) cosh(n t) dt"""
    tmax = math.acosh(1 + 60 / x)
    h = tmax / N
    tot = 0.5 * (1.0 + math.exp(-x * (math.cosh(tmax) - 1)) * math.cosh(n * tmax))
    for i in range(1, N):
        t = i * h
        tot += math.exp(-x * (math.cosh(t) - 1)) * math.cosh(n * t)
    return tot * h


def w_table(sp):
    """sigma p_i^2 by channel on a grid in u = p_i/m; zero at u = 0"""
    us = [0.0] + [0.01 * 1.1**i for i in range(60) if 0.01 * 1.1**i < 3.0]
    vals = [[0.0, 0.0, 0.0]] + [[sigma_pi2(sp, f, 2 * sp["m"] * math.sqrt(1 + u * u)) for f in ("aa", "Za", "ZZ")] for u in us[1:]]
    return us, vals


def interp(tab, u):
    us, vals = tab
    if u >= us[-1]:
        return vals[-1]
    lo, hi = 0, len(us) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if us[mid] <= u:
            lo = mid
        else:
            hi = mid
    w = (u - us[lo]) / (us[hi] - us[lo])
    return [vals[lo][j] + w * (vals[hi][j] - vals[lo][j]) for j in range(3)]


def sigv(sp, tab, xp, N=200):
    """<sigma v> by channel at x' = m/T'; z = w^2, Simpson in w"""
    m = sp["m"]
    tp = m / xp
    k2 = kscaled(2, xp)
    wmax = math.sqrt(50.0)
    tot = [0.0, 0.0, 0.0]
    for i in range(1, N + 1):
        w = wmax * i / N
        z = w * w
        sqs = 2 * m + z * tp
        u = math.sqrt(max(sqs * sqs / (4 * m * m) - 1, 0.0))
        sp2 = interp(tab, u)
        fac = math.exp(-z) * 4 * kscaled(1, sqs / tp) * sqs * 2 * sqs * tp * 2 * w     # (s - 4 m^2) = 4 p_i^2, dz = 2 w dw
        wt = (1 if i == N else (4 if i % 2 else 2)) * wmax / N / 3
        for j in range(3):
            tot[j] += wt * fac * sp2[j]
    return [t / (8 * m**4 * tp * k2 * k2) for t in tot]


tabs = [w_table(sp) for sp in sps]
avg = {(sp["name"], x): sigv(sp, tab, x) for sp, tab in zip(sps, tabs) for x in (10.0, 20.0, 30.0)}
qdev = max(abs(sum(sigv(sp, tab, x, 400)) / sum(avg[(sp["name"], x)]) - 1) for sp, tab in zip(sps, tabs) for x in (10.0, 30.0))
check("TH04", qdev < 1e-4, "; ".join(f"Psi_{sp['name']} x' = {int(x)}: m^2 <sigma v> = aa {avg[(sp['name'], x)][0] * sp['m']**2:.4e}, "
                                     f"Za {avg[(sp['name'], x)][1] * sp['m']**2:.4e}, ZZ {avg[(sp['name'], x)][2] * sp['m']**2:.4e}"
                                     for sp in sps for x in (10.0, 20.0, 30.0))
      + f"; Simpson with 200 and 400 nodes agree to {qdev:.1e}")


# ---------------------------------------------------------------- dark entropy and the Boltzmann equation
def s_dof(x, fermion):
    """entropy of one degree of freedom of mass m at x = m/T, in units of a massless boson"""
    if x > 60:
        return 0.0
    N, pmax = 600, 40.0 + x
    tot = 0.0
    for i in range(1, N):
        p = pmax * i / N
        e = math.sqrt(p * p + x * x)
        f = 1 / (math.exp(e) + (1 if fermion else -1))
        tot += p * p * (e + p * p / (3 * e)) * f
    return tot * pmax / N / (2 * math.pi**2) / (2 * math.pi**2 / 45)


XG = [0.01 * 1.08**i for i in range(110)]
SB = [s_dof(x, False) for x in XG]
SF = [s_dof(x, True) for x in XG]


def s_interp(tab, x):
    if x <= XG[0]:
        return tab[0]
    if x >= XG[-1]:
        return 0.0
    k = int(math.log(x / XG[0]) / math.log(1.08))
    w = (x - XG[k]) / (XG[k + 1] - XG[k])
    return tab[k] + w * (tab[k + 1] - tab[k])


def g_sd(tp, sps):
    return 1 + 3 * s_interp(SB, sps[0]["M"] / tp) + sum(2 * s_interp(SF, sp["m"] / tp) for sp in sps)


def freeze(sp, gfun, svt, lam, xi, nstep):
    """relic yield of one species: backward Euler in tau' = -ln T' from x' = 3 to 3000, units GeV"""
    m = sp["m"] * lam
    lx = [math.log(3.0) + (math.log(3000.0) - math.log(3.0)) * i / nstep for i in range(nstep + 1)]
    h = lx[1] - lx[0]

    def coeffs(l):
        xp = math.exp(l)
        tp = m / xp
        gs = gfun(tp / lam)
        gs2 = gfun(tp * math.exp(0.01) / lam)
        jac = 1 + (math.log(gs2) - math.log(gs)) / 0.01 / 3
        t = tp * (gs / GHOT) ** (1 / 3) / xi
        ssm = 2 * math.pi**2 / 45 * GSM * t**3
        hub = math.sqrt(math.pi**2 / 90 * (GSM * t**4 + gs * tp**4)) / MPL
        sv = svt(xp) / lam**2
        yeq = m * m * tp * math.exp(-xp) * kscaled(2, xp, 120) / math.pi**2 / ssm
        return ssm * sv / hub * jac, yeq

    lmb, yeq = coeffs(lx[0])
    y = yeq
    for l in lx[1:]:
        lmb, yeq = coeffs(l)
        a = h * lmb
        rhs = y + a * yeq * yeq
        y = 2 * rhs / (1 + math.sqrt(1 + 4 * a * rhs))
    return y


def sv_interp_factory(sp, tab):
    xs = [3.0 * 1.25**i for i in range(32) if 3.0 * 1.25**i < 3500]
    vs = [math.log(sum(sigv(sp, tab, x))) for x in xs]

    def f(x):
        if x >= xs[-1]:
            return math.exp(vs[-1])
        k = 0
        while xs[k + 1] < x:
            k += 1
        w = (math.log(x) - math.log(xs[k])) / (math.log(xs[k + 1]) - math.log(xs[k]))
        return math.exp(vs[k] + w * (vs[k + 1] - vs[k]))
    return f


svf = [sv_interp_factory(sp, tab) for sp, tab in zip(sps, tabs)]


def omega(lam, xi, nstep=1000):
    ys = [freeze(sp, lambda t: g_sd(t, sps), f, lam, xi, nstep) for sp, f in zip(sps, svf)]
    return sum(sp["m"] * lam * y * S0_RHOC for sp, y in zip(sps, ys)), ys


def omega_rich(lam, xi):
    o1, y1 = omega(lam, xi, 1000)
    o2, y2 = omega(lam, xi, 2000)
    return 2 * o2 - o1, abs(o2 / o1 - 1), [2 * b - a for a, b in zip(y1, y2)]


o5, d5, y5 = omega_rich(1e5, 1.0)
o5b = 2 * omega(1e5, 1.0, 4000)[0] - omega(1e5, 1.0, 2000)[0]
# the same solver for a standard self-conjugate particle: m = 100 GeV, <sigma v> = 2.2e-26 cm^3/s = 2.2e-26/1.1673e-17 GeV^-2,
# g_sd = 5.5 constant so that T' = T at xi_h = 1
wimp = [freeze(dict(m=100.0), lambda t: GHOT, lambda x: 2.2e-26 / 1.1673e-17, 1.0, 1.0, n) for n in (2000, 4000)]
om_w = 100.0 * (2 * wimp[1] - wimp[0]) * S0_RHOC
check("TH05", abs(o5b / o5 - 1) < 1e-3 and 0.09 < om_w < 0.11,
      f"Lambda_UV = 1e5 GeV, xi_h = 1: Y_L = {y5[0]:.4e}, Y_R = {y5[1]:.4e}, Omega h^2 = {o5:.4f}; steps 1000 and 2000 differ by "
      f"{d5:.1e} (backward Euler, first order); Richardson values from (1000, 2000) and (2000, 4000) steps {o5:.5f}, {o5b:.5f}; the same solver gives Omega h^2 = {om_w:.4f} for a "
      f"self-conjugate particle of 100 GeV with <sigma v> = 2.2e-26 cm^3/s, g_s = 106.75 and 106.75 + 5.5 in the Hubble rate")

# ---------------------------------------------------------------- TH06 the cutoff for Omega h^2 = 0.120
dn_coef = 4 / 7 * (GHOT * 10.75 / GSM) ** (4 / 3)
xi_act = ((2.86 + 2 * 0.13 - 3.044) / dn_coef) ** 0.25
res = []
for xi in (1.0, xi_act, 0.5, 0.3):
    lo, hi = math.log(1e3), math.log(1e8)
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if omega_rich(math.exp(mid), xi)[0] > 0.120:
            hi = mid
        else:
            lo = mid
    lam = math.exp(0.5 * (lo + hi))
    om, dd, ys = omega_rich(lam, xi)
    res.append((xi, lam, om, sps[0]["m"] * lam, sps[0]["m"] * ys[0] / (sps[0]["m"] * ys[0] + sps[1]["m"] * ys[1]),
                dn_coef * xi**4))
# the thermal axions today: T_a/T_gamma = (5.5 xi_h^3 x 3.909/106.75)^(1/3); n_a = (zeta(3)/pi^2) T_a^3 (one state);
# n_gamma = 410.7 cm^-3 for two states; rho_crit/h^2 = 1.05375e4 eV cm^-3
ta_rel = (GHOT * 3.909 / GSM) ** (1 / 3)
na = 410.7 / 2 * ta_rel**3
oma = na / 1.05375e4
check("TH06", all(abs(r[2] / 0.120 - 1) < 1e-4 for r in res),
      f"Delta N_eff = {dn_coef:.4f} xi_h^4 (axions light, m_a well below 0.1 eV); ACT bound xi_h <= {xi_act:.4f}; thermal axions "
      f"today: T_a = {ta_rel:.4f} xi_h T_gamma, n_a = {na:.2f} xi_h^3 cm^-3, Omega_a h^2 = {oma:.3e} xi_h^3 (m_a/eV), all the dark "
      f"matter at m_a = {0.120 / oma:.1f} eV for xi_h = 1; " +
      "; ".join(f"xi_h = {r[0]:.4f}: Omega h^2 = 0.120 at Lambda_UV = {r[1]:.4e} GeV (Delta_L = {r[3]:.4e} GeV, Psi_L fraction "
                f"{r[4]:.3f}, Richardson value {r[2]:.4f}), Delta N_eff = {r[5]:.4f}" for r in res))

with open(os.path.join(ROOT, "reports", "onefield_thermal_python.txt"), "w") as f:
    f.write("Thermal quasi-particles as dark matter, one-field set C, Python\n" + "\n".join(OUT) + "\n")
    f.write(f"{sum(x.split()[2] == 'PASS' for x in OUT)}/{len(OUT)} checks PASS\n")
