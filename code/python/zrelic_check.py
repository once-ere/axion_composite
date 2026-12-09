#!/usr/bin/env python3
"""zrelic_check.py -- PROJECT axion_composite, revision 8 of Stage 4 (dark matter): independent check, standard
library only, of the relic densities of the quasi-particles and of the stable zeugon in the scenario of a dark sector
that was once hot.

WHAT IS CHECKED.  The Rust program zrelic computes the two tree-level processes that remove zeugons once the dark
sector is colder than their mass (annihilation zeta zeta -> a a and conversion zeta Psi -> Psi a on the relic
quasi-particles), the process that makes them (annihilation of the quasi-particles, Psi Psibar -> zeta zeta and
-> zeta a), their thermal averages, the widths of the amplitude modes and the Sommerfeld factors, and then solves the
Boltzmann equations with CVODE.  This program recomputes everything that needs no differential equation, with
methods that share no code and, where possible, no algorithm with the Rust program:

    Rust                                          this program
    explicit polarization vectors (zeta zeta)     covariant polarization sums  -g + p p/M_z^2
    traces Tr[(p3/ + M) Gamma (p2/ + M) ...]      explicit Dirac spinors u(p) = (sqrt(p.sigma) xi, sqrt(p.sigmabar) xi)
    angular rule graded towards both ends         Gauss-Legendre in ln(E2 + p cos theta) (resolves the u-channel peak)
    W(s) tabulated, cubic spline                  W(s) evaluated directly at every node
    thermal average: Gauss-Legendre panels in y   double-exponential (exp-sinh) rule in z = (sqrt(s) - m1 - m2)/T
    K_n(x) from Int exp(-x cosh t) cosh(n t) dt   K_n(x) from Int_1^oo exp(-x t) (t^2 - 1)^(n - 1/2) dt (Laguerre)
    Sommerfeld: CVODE on the radial equation      Chebyshev collocation (a linear system, no time stepping)

Near threshold W(s) is not a smooth function of z: for zeta zeta -> a a the width of sigma contains
sqrt(1 - 4 M_z^2/s), which opens at the same threshold s = 4 M_z^2, and for a constant cross-section W = sigma p
itself is proportional to sqrt(z).  The double-exponential rule integrates such end-point behaviour without loss.

The Boltzmann equations themselves are checked in the Wolfram Language with the IDA integrator.

THE MODEL (every mass in units of the quasi-particle mass M = Delta of the HS vacuum of set A; metric (+,-,-,-)).
  Bosons: axion a (massless), zeugon Z (mass M_z = g F), amplitude modes sigma and chi (masses m_s = m_c).  Couplings
  in unitary gauge:  (1/F) sigma (da)^2 + (M_z^2/F) sigma Z.Z - (2 M_z/F) chi Z.da.
  Quasi-particle Psi (mass M):  g Psibar gamma^mu (QV - QA gamma5) Psi Z_mu - i y a Psibar gamma5 Psi
  - y (sigma + chi) Psibar Psi,  QV = 3/2, QA = 1/2, y = M/F.
  Eaten phase G (theory without the gauge field): -i y G Psibar gamma5 Psi + (1/F) sigma (dG)^2 + (2/F) chi dG.da
  + (y/F) G a Psibar Psi.
  Amplitudes (iM = i times the amplitudes below):
    zeta(p1,e1) zeta(p2,e2) -> a(k1) a(k2):  M = (4 M_z^2/F^2) [ (k1.k2)(e1.e2) D(s) + (e1.k1)(e2.k2)/(t - m_c^2)
                                                                  + (e1.k2)(e2.k1)/(u - m_c^2) ],
      D(s) = 1/(s - m_s^2) at tree level, or 1/(s - m_s^2 + i Im Pi(s)) with
      Im Pi(s) = (s^2/(32 pi F^2)) [1 + sqrt(1 - 4r)(1 - 4r + 12 r^2) theta(1 - 4r)],  r = M_z^2/s;
    G G -> a a:  M = -(4/F^2) [ (p1.p2)(k1.k2)/(s - m_s^2) + (p1.k1)(p2.k2)/(t - m_c^2) + (p1.k2)(p2.k1)/(u - m_c^2) ];
    zeta(p1,e) Psi(p2) -> Psi(p3) a(k):  M = ubar(p3) Gamma u(p2) (up to a phase),
      Gamma = -g y [ gamma5 (Ps/ + M) e/ Q/(s - M^2) + e/ Q (Pu/ + M) gamma5/(u - M^2) ] + (2 M_z/F) y (e.k)/(t - m_c^2),
      Q = QV - QA gamma5, Ps = p1 + p2, Pu = p2 - k; the antiparticle of Psi: QV -> -QV;
    G(p1) Psi(p2) -> Psi(p3) a(k):  Gamma_G = y^2 [ gamma5 (Ps/ + M) gamma5/(s - M^2) + gamma5 (Pu/ + M) gamma5/(u - M^2) ]
      + (2/F) y (p1.k)/(t - m_c^2) + y/F.
  W(s) = sigma(s) p(s):  zeta zeta: W = (p_f/(64 pi^2 s)) 2 pi Int dcos (Sum|M|^2/9)(1/2), p_f = sqrt(s)/2;
                         zeta Psi:  W = (p_f/(64 pi^2 s)) 2 pi Int dcos (Sum|M|^2/6),   p_f = (s - M^2)/(2 sqrt(s)).
  Thermal average (Maxwell-Boltzmann, Moller velocity), with sqrt(s) = m1 + m2 + z T and k_n(x) = e^x K_n(x):
      <sigma v> = [1/(m1^2 m2^2 k2(m1/T) k2(m2/T))] Int_0^oo dz e^-z s W(s) p(s) k1(sqrt(s)/T).

NAMES (program -> symbols of the dark-matter document, Section 7).  As in the Rust program, the program writes
  D = d - i g Z and the document D = d + i g_zeta Z (the same operator), so the program's Z is the NEGATIVE of the
  document's zeugon field, and every coupling with an odd number of zeugon fields has the opposite sign in the
  document; the axion a and the eaten phase G are the same fields in both, and the factor of the Ward identity is
  -i per longitudinal zeugon here and +i for the zeugon field of the document.
  M -> M (the quasi-particle mass); M_z -> M_zeta; m_s -> m_sigma; m_c -> m_rel; g -> g_zeta; y -> y_qp;
  Z -> -Z_mu; a -> a_ax; G -> G_eat (the eaten phase); sigma -> s_amp; chi -> s_rel; Psi, Psibar -> Psi_qp,
  Psibar_qp; gamma5 -> gamma^ch; Q = QV - QA gamma5 -> 3/2 - (1/2) gamma^ch; Gamma, Gamma_G -> the Dirac matrices
  between the spinors of the conversion amplitudes (not widths); p.sigma, p.sigmabar -> p_mu sigma^mu and
  p_mu sigmabar^mu with the Pauli matrices; xi in u(p) -> a two-component spin state (not the ratio xi_h);
  Gamma(chi -> zeta a) -> Gamma_rel (the width of s_rel);
  s, t, u -> the Mandelstam variables s-hat, t-hat, u-hat; r -> M_zeta^2/s-hat in Im Pi(s), and
  r_zeta = M_zeta^2/m_sigma^2 in the widths; sigma(s) and sigma v -> a cross-section; e, e1, e2 -> the polarization
  vectors epsilon_1, epsilon_2; T in the thermal averages -> T_d; m1, m2 -> the masses of the two colliding
  particles; mu -> m_red; K_n -> K_n; k_n(x) -> e^x K_n(x); Sommerfeld: alpha -> alpha_sigma; kappa -> b_Som (not
  kappa_4f of the condensation programs); S -> S_Som; phi -> the radial function of the zero-energy scattering state.

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/zrelic_python.txt)
  ZR01-py  tools: generalized Gauss-Laguerre rules integrate z^(alpha+k) e^-z exactly; Gauss-Legendre exact for
           polynomials; K0, K1 against the Wronskian I0 K1 + I1 K0 = 1/x (power series of I_n) and against the
           asymptotic expansion; Dirac spinors obey (p/ - M) u = 0 and Sum u ubar = p/ + M; Chebyshev differentiation.
  ZR02-py  zeta zeta -> a a with covariant polarization sums: closed form at threshold; threshold sigma v of the full
           annihilation and of the s-channel alone, and the change by the width of sigma, against Rust; covariant sum
           = explicit polarization vectors; Goldstone equivalence at sqrt(s) = 2e4 M_z on light-like momenta; the
           offset 4 M_z^2/F^2 on the massive momenta.
  ZR03-py  zeta Psi -> Psi a with explicit spinors: Ward identity for every spin pair (polarization p1/M_z gives the
           Goldstone amplitude), particle and antiparticle; CP (equal summed |M|^2); Goldstone equivalence at
           sqrt(s) = 3000 M; threshold sigma v against Rust.
  ZR04-py  thermal averages: constant cross-section against 4/sqrt(pi x)(1 - 25/(16 x)) (equal masses) and against
           sqrt(8 T/(pi mu))[1 + T (3/(8(m1 + m2)) - 7/(8 mu))] (unequal masses), both derived from the expansion of
           the Bessel functions to first order in T; the three Rust tables (pairs, pairs with the s-channel alone,
           conversion) at seven temperatures; two step sizes of the rule agree.
  ZR10-py  widths of the amplitude mode from covariant polarization sums against the closed form; the numbers in units
           of the cutoff, the width at the zeugon threshold and the unitarity bound against Rust.
  ZR11-py  Sommerfeld factors at zero velocity by Chebyshev collocation: the first two orders of the weak-coupling
           expansion solved by the same collocation give phi'(oo) = 1 - kappa + (1 - ln 2) kappa^2, hence
           S = 1 + 2 kappa + (1 + 2 ln 2) kappa^2 (the first-order solution is known in closed form); the two
           factors against Rust.
  ZR14-py  width of the relative amplitude mode, chi -> zeta a, from the covariant polarization sum against the closed
           form (m^2 - M_z^2)^3/(16 pi F^2 m^3) = 2 Gamma(sigma -> a a)(1 - r)^3 and against Rust; the limit of a light
           zeugon against the eaten phase; the decay into two quasi-particles, which closes at m_chi = 2M.
  ZR15-py  annihilation of the quasi-particles at tree level, Psi Psibar -> zeta zeta and -> zeta a, with explicit u and
           v spinors and covariant polarization sums (Rust: traces and explicit polarization vectors): the two-photon
           limit pi alpha^2/M^2; at threshold the result does not depend on the direction of the final state; the
           matrix of zeta a equals the crossed conversion matrix of ZR03-py; Psi Psibar -> a a with the pseudoscalar
           coupling and its contact vertex equals the derivative coupling, and is zero at threshold; sigma v at
           threshold against the closed forms used by the Boltzmann equations,
             zeta zeta: g^4 (1 - r)^{3/2} (QV^2 + QA^2)^2/(4 pi (2 - r)^2) + 2 g^4 (1 - r)^{5/2} QV^2 QA^2/(pi r (2 - r)^2),
             zeta a:    g^2 y^2 QV^2 (4 - r)/(32 pi),   r = M_z^2/M^2,
           and against Rust; the ratio to the estimate pi (2 alpha_zeta)^2/M^2; the fractions of the two channels and
           the zeugons per annihilation against Rust.
CITED INPUTS: K_n(x) = [sqrt(pi) (x/2)^n/Gamma(n + 1/2)] Int_1^oo e^(-x t)(t^2 - 1)^(n - 1/2) dt, the Wronskian
  I_n K_(n+1) + I_(n+1) K_n = 1/x, the series of I_n and the asymptotic series of K_n (Abramowitz & Stegun, Handbook of
  Mathematical Functions, 1964, 9.6.23, 9.6.15, 9.6.10, 9.7.2); Dirac spinors in the chiral representation (Peskin &
  Schroeder, An Introduction to Quantum Field Theory, 1995, Section 3.3); Chebyshev differentiation matrices
  (Trefethen, Spectral Methods in MATLAB, 2000, Chapter 6); thermal average (Gondolo & Gelmini, Nucl. Phys. B 360
  (1991) 145; Edsjo & Gondolo, Phys. Rev. D 56 (1997) 1879); hbar c = 1.97326980e-14 GeV cm, 1 GeV = 1.78266192e-24 g,
  c = 2.99792458e5 km/s.
INPUTS FROM THE PROJECT: data/condensate/summary.csv (HS vacuum of set A); reports/zrelic_rust.txt (the Rust values
  compared here); data/zrelic/sigmav_tables.csv (the Rust tables); reports/dmde_rust.txt (the benchmark mass).
RUN: python3 code/python/zrelic_check.py   (from any folder; about one minute)
"""
import csv
import math
import os
import re
import time

T_START = time.time()
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []
NPASS = NFAIL = 0


def check(cid, ok, msg):
    """Record one check line."""
    global NPASS, NFAIL
    if ok:
        NPASS += 1
    else:
        NFAIL += 1
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")


with open(os.path.join(ROOT, "reports", "zrelic_rust.txt")) as fh:
    REP = fh.read()
with open(os.path.join(ROOT, "reports", "dmde_rust.txt")) as fh:
    REP_DMDE = fh.read()


def rust(pattern, text=None, group=1):
    """A number printed by Rust, found by a regular expression."""
    m = re.search(pattern, REP if text is None else text)
    if m is None:
        raise SystemExit(f"pattern not found in the Rust report: {pattern}")
    return float(m.group(group))


# ----------------------------------------------------------------------------------------------- the model
with open(os.path.join(ROOT, "data", "condensate", "summary.csv")) as fh:
    HS = {k: float(v) for k, v in next(csv.DictReader(fh)).items()}
DELTA, F_L, MZ_L, MS_L = HS["HS_Delta"], HS["HS_F"], HS["HS_Mzeta"], HS["HS_msigma"]
M = 1.0                       # quasi-particle mass (unit)
MZ = MZ_L / DELTA             # zeugon mass
F = F_L / DELTA               # decay constant
MS = MS_L / DELTA             # amplitude mode sigma
MC = MS_L / DELTA             # relative amplitude mode chi (same mass)
G = MZ_L / F_L                # zeugon coupling, M_z = g F
Y = DELTA / F_L               # Yukawa coupling y = M/F
QV, QA = 1.5, 0.5             # vector and axial zeugon charges of Psi = (mho1_L, conj(mho2_L)); charges 2 and 1
HBARC, GEV_IN_G, C_KM_S = 1.97326980e-14, 1.78266192e-24, 2.99792458e5


# ----------------------------------------------------------------------------------------------- quadrature
def gauss_legendre(n):
    """Nodes and weights of the n-point Gauss-Legendre rule on [-1, 1] (Newton iteration on P_n)."""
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
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def gauss_laguerre(n, alf):
    """Nodes and weights of the n-point generalized Gauss-Laguerre rule for Int_0^oo z^alf e^-z f(z) dz: Newton
    iteration on L_n^(alf) from the three-term recurrence; starting values from the empirical spacing of the roots."""
    xs, ws = [], []
    z = 0.0
    for i in range(n):
        if i == 0:
            z = (1 + alf) * (3 + 0.92 * alf) / (1 + 2.4 * n + 1.8 * alf)
        elif i == 1:
            z += (15 + 6.25 * alf) / (1 + 0.9 * alf + 2.5 * n)
        else:
            ai = i - 1
            z += ((1 + 2.55 * ai) / (1.9 * ai) + 1.26 * ai * alf / (1 + 3.5 * ai)) * (z - xs[i - 2]) / (1 + 0.3 * alf)
        for _ in range(200):
            p1, p2 = 1.0, 0.0
            for j in range(n):            # (j + 1) L_{j+1} = (2j + 1 + alf - z) L_j - (j + alf) L_{j-1}
                p3, p2 = p2, p1
                p1 = ((2 * j + 1 + alf - z) * p2 - (j + alf) * p3) / (j + 1)
            pp = (n * p1 - (n + alf) * p2) / z   # derivative: z L_n' = n L_n - (n + alf) L_{n-1}
            z1, z = z, z - p1 / pp
            if abs(z - z1) <= 1e-15 * max(1.0, abs(z)):
                break
        xs.append(z)
        ws.append(-math.exp(math.lgamma(alf + n) - math.lgamma(n)) / (pp * n * p2))
    return xs, ws


LAG_BM = list(zip(*gauss_laguerre(96, -0.5)))   # Bessel K0
LAG_BP = list(zip(*gauss_laguerre(96, 0.5)))    # Bessel K1
GL_ANG = list(zip(*gauss_legendre(40)))         # angular integrals
GL_THR = list(zip(*gauss_legendre(24)))         # angular integrals at threshold (polynomial in cos theta)


# ----------------------------------------------------------------------------------------------- Bessel functions
def k0s(x):
    """e^x K0(x) = (2x)^(-1/2) Int_0^oo w^(-1/2) e^-w (1 + w/(2x))^(-1/2) dw  (t = 1 + w/x in the cited integral)."""
    return sum(w * (1 + z / (2 * x)) ** -0.5 for z, w in LAG_BM) / math.sqrt(2 * x)


def k1s(x):
    """e^x K1(x) = (2/x)^(1/2) Int_0^oo w^(1/2) e^-w (1 + w/(2x))^(1/2) dw."""
    return math.sqrt(2 / x) * sum(w * math.sqrt(1 + z / (2 * x)) for z, w in LAG_BP)


def k2s(x):
    """e^x K2(x) = e^x K0(x) + (2/x) e^x K1(x)."""
    return k0s(x) + 2 / x * k1s(x)


def i_series(n, x):
    """I_n(x) from its power series (all terms positive, no cancellation)."""
    t = (x / 2) ** n / math.factorial(n)
    s, k = t, 0
    while t > 1e-18 * s:
        k += 1
        t *= (x * x / 4) / (k * (k + n))
        s += t
    return s


# ----------------------------------------------------------------------------------------------- vectors, Dirac algebra
def dot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def vadd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])


def vscale(a, r):
    return (a[0] * r, a[1] * r, a[2] * r, a[3] * r)


def slash_plus(p, m):
    """The matrix p/ + m = gamma^0 p^0 - gamma^k p^k + m in the chiral representation
    gamma^0 = [[0, 1], [1, 0]], gamma^k = [[0, sigma^k], [-sigma^k, 0]], gamma5 = diag(-1, -1, 1, 1)."""
    e, px, py, pz = p
    a = [[e - pz, -(px - 1j * py)], [-(px + 1j * py), e + pz]]     # p.sigma    = E - p.sigma_vec
    b = [[e + pz, px - 1j * py], [px + 1j * py, e - pz]]           # p.sigmabar = E + p.sigma_vec
    return [[m, 0, a[0][0], a[0][1]], [0, m, a[1][0], a[1][1]],
            [b[0][0], b[0][1], m, 0], [b[1][0], b[1][1], 0, m]]


def matvec(mat, v):
    return [mat[i][0] * v[0] + mat[i][1] * v[1] + mat[i][2] * v[2] + mat[i][3] * v[3] for i in range(4)]


def g5v(v):
    return [-v[0], -v[1], v[2], v[3]]


def qv_apply(v, qv):
    """(QV - QA gamma5) v = diag(QV + QA, QV + QA, QV - QA, QV - QA) v."""
    return [(qv + QA) * v[0], (qv + QA) * v[1], (qv - QA) * v[2], (qv - QA) * v[3]]


def spinors(p, m):
    """u(p) = (sqrt(p.sigma) xi, sqrt(p.sigmabar) xi) for xi = (1, 0), (0, 1), with
    sqrt(p.sigma) = (p.sigma + m)/sqrt(2(E + m)) and sqrt(p.sigmabar) = (p.sigmabar + m)/sqrt(2(E + m))."""
    e, px, py, pz = p
    nrm = 1 / math.sqrt(2 * (e + m))
    a = [[e + m - pz, -(px - 1j * py)], [-(px + 1j * py), e + m + pz]]
    b = [[e + m + pz, px - 1j * py], [px + 1j * py, e + m - pz]]
    out = []
    for xi in ((1, 0), (0, 1)):
        top = [nrm * (a[0][0] * xi[0] + a[0][1] * xi[1]), nrm * (a[1][0] * xi[0] + a[1][1] * xi[1])]
        bot = [nrm * (b[0][0] * xi[0] + b[0][1] * xi[1]), nrm * (b[1][0] * xi[0] + b[1][1] * xi[1])]
        out.append(top + bot)
    return out


def ubar_dot(u, v):
    """ubar v = u^dagger gamma^0 v."""
    return (u[0].conjugate() * v[2] + u[1].conjugate() * v[3] + u[2].conjugate() * v[0] + u[3].conjugate() * v[1])


def pcm(s, m1, m2):
    """Centre-of-mass momentum of masses m1, m2 at s."""
    return math.sqrt(max((s - (m1 + m2) ** 2) * (s - (m1 - m2) ** 2), 0.0)) / (2 * math.sqrt(s))


# ----------------------------------------------------------------------------------------------- zeta zeta -> a a
def im_pi(s):
    r = MZ * MZ / s
    zz = math.sqrt(1 - 4 * r) * (1 - 4 * r + 12 * r * r) if 4 * r < 1 else 0.0
    return s * s / (32 * math.pi * F * F) * (1 + zz)


def d_sigma(s, width):
    return 1 / complex(s - MS * MS, im_pi(s) if width else 0.0)


def kin_zz(s, c, mass=None):
    """zeta(p1) zeta(p2) -> a(k1) a(k2) in the centre-of-mass frame, p1 along +z, k1 at polar angle theta (cos = c);
    mass = 0 gives light-like initial momenta at the same s (the eaten phase)."""
    m = MZ if mass is None else mass
    e = math.sqrt(s) / 2
    p = math.sqrt(max(e * e - m * m, 0.0))
    sn = math.sqrt(max(1 - c * c, 0.0))
    return (e, 0.0, 0.0, p), (e, 0.0, 0.0, -p), (e, e * sn, 0.0, e * c), (e, -e * sn, 0.0, -e * c)


def tensor_zz(p1, p2, k1, k2, s_only, width):
    """T^{mu nu} with M = e1_mu e2_nu T^{mu nu} (upper indices)."""
    s, t, u = dot(vadd(p1, p2), vadd(p1, p2)), dot(vsub(p1, k1), vsub(p1, k1)), dot(vsub(p1, k2), vsub(p1, k2))
    c = 4 * MZ * MZ / (F * F)
    eta = (1.0, -1.0, -1.0, -1.0)
    ds = d_sigma(s, width) * dot(k1, k2)
    T = [[c * ds * (eta[a] if a == b else 0.0) for b in range(4)] for a in range(4)]
    if not s_only:
        ct, cu = c / (t - MC * MC), c / (u - MC * MC)
        for a in range(4):
            for b in range(4):
                T[a][b] += ct * k1[a] * k2[b] + cu * k2[a] * k1[b]
    return T


def projector(p, m):
    """Polarization sum with lower indices: P_{mu rho} = -eta_{mu rho} + p_mu p_rho/m^2."""
    pl = (p[0], -p[1], -p[2], -p[3])
    eta = (1.0, -1.0, -1.0, -1.0)
    return [[(-eta[a] if a == b else 0.0) + pl[a] * pl[b] / (m * m) for b in range(4)] for a in range(4)]


def sumsq_cov(T, P1, P2):
    """Sum over polarizations of |e1_mu e2_nu T^{mu nu}|^2 = T^{mu nu} T^{rho sig}* P1_{mu rho} P2_{nu sig}."""
    X = [[sum(T[a][n] * P2[n][b] for n in range(4)) for b in range(4)] for a in range(4)]
    tot = 0.0
    for a in range(4):
        for r in range(4):
            if P1[a][r] != 0.0:
                tot += (P1[a][r] * sum(X[a][b] * T[r][b].conjugate() for b in range(4))).real
    return tot


def sumsq_zz(s, c, s_only=False, width=False):
    p1, p2, k1, k2 = kin_zz(s, c)
    return sumsq_cov(tensor_zz(p1, p2, k1, k2, s_only, width), projector(p1, MZ), projector(p2, MZ))


def w_zz(s, s_only=False, width=True):
    """W = sigma p for zeta zeta -> a a (average over the 9 initial polarizations, 1/2 for identical axions)."""
    rule = GL_THR if s - 4 * MZ * MZ < 1e-12 else GL_ANG
    acc = sum(w * sumsq_zz(s, c, s_only, width) for c, w in rule)
    return (math.sqrt(s) / 2) / (64 * math.pi ** 2 * s) * 2 * math.pi * acc / 9 * 0.5


def pols(p, m):
    """Real polarization vectors of a massive vector boson with momentum p along +z or -z: two transverse and the
    longitudinal (|p|, 0, 0, E sign)/m."""
    e, pz = p[0], p[3]
    sgn = 1.0 if pz >= 0 else -1.0
    return [(0.0, 1.0, 0.0, 0.0), (0.0, 0.0, 1.0, 0.0), (abs(pz) / m, 0.0, 0.0, sgn * e / m)]


def amp_zz_explicit(p1, p2, k1, k2, e1, e2, width=False):
    s, t, u = dot(vadd(p1, p2), vadd(p1, p2)), dot(vsub(p1, k1), vsub(p1, k1)), dot(vsub(p1, k2), vsub(p1, k2))
    c = 4 * MZ * MZ / (F * F)
    return c * (dot(k1, k2) * dot(e1, e2) * d_sigma(s, width) + dot(e1, k1) * dot(e2, k2) / (t - MC * MC)
                + dot(e1, k2) * dot(e2, k1) / (u - MC * MC))


def amp_gg(p1, p2, k1, k2):
    s, t, u = dot(vadd(p1, p2), vadd(p1, p2)), dot(vsub(p1, k1), vsub(p1, k1)), dot(vsub(p1, k2), vsub(p1, k2))
    return -(4 / (F * F)) * (dot(p1, p2) * dot(k1, k2) / (s - MS * MS) + dot(p1, k1) * dot(p2, k2) / (t - MC * MC)
                             + dot(p1, k2) * dot(p2, k1) / (u - MC * MC))


# ----------------------------------------------------------------------------------------------- zeta Psi -> Psi a
def kin_conv(s, c):
    """zeta(p1, +z) Psi(p2, -z) -> Psi(p3) a(k), axion at polar angle theta from the zeugon (cos = c)."""
    rs = math.sqrt(s)
    p = pcm(s, MZ, M)
    e1, e2 = math.sqrt(p * p + MZ * MZ), math.sqrt(p * p + M * M)
    k0 = (s - M * M) / (2 * rs)
    sn = math.sqrt(max(1 - c * c, 0.0))
    p1, p2, k = (e1, 0.0, 0.0, p), (e2, 0.0, 0.0, -p), (k0, k0 * sn, 0.0, k0 * c)
    return p1, p2, vsub(vadd(p1, p2), k), k


def gamma_u(u, p1, p2, k, e, qv, goldstone=False):
    """The vector Gamma u (zeugon with polarization e, or the eaten phase), built from matrix-vector products."""
    ps, pu = vadd(p1, p2), vsub(p2, k)
    s, t, uu = dot(ps, ps), dot(vsub(p1, k), vsub(p1, k)), dot(pu, pu)
    sp, su = slash_plus(ps, M), slash_plus(pu, M)
    if goldstone:
        a = g5v(matvec(sp, g5v(u)))
        b = g5v(matvec(su, g5v(u)))
        cst = 2 / F * Y * dot(p1, k) / (t - MC * MC) + Y / F
        return [Y * Y * (a[i] / (s - M * M) + b[i] / (uu - M * M)) + cst * u[i] for i in range(4)]
    es = slash_plus(e, 0.0)
    a = g5v(matvec(sp, matvec(es, qv_apply(u, qv))))
    b = matvec(es, qv_apply(matvec(su, g5v(u)), qv))
    cst = 2 * MZ / F * Y * dot(e, k) / (t - MC * MC)
    return [-G * Y * (a[i] / (s - M * M) + b[i] / (uu - M * M)) + cst * u[i] for i in range(4)]


def sumsq_conv(s, c, anti=False):
    """Sum over the 3 polarizations and the 2 x 2 spins of |ubar(p3) Gamma u(p2)|^2 (explicit spinors)."""
    p1, p2, p3, k = kin_conv(s, c)
    u2, u3 = spinors(p2, M), spinors(p3, M)
    qv = -QV if anti else QV
    tot = 0.0
    for e in pols(p1, MZ):
        for ua in u2:
            gu = gamma_u(ua, p1, p2, k, e, qv)
            for ub in u3:
                tot += abs(ubar_dot(ub, gu)) ** 2
    return tot


def w_conv(s):
    """W = sigma p for zeta Psi -> Psi a (average over 3 x 2 initial states).  Above threshold the angular integral
    is taken in v = ln(E2 + p cos theta), which turns the u-channel factor 1/(u - M^2) = -1/(2 k0 (E2 + p cos theta))
    into a smooth function of v; at threshold (p -> 0) in cos theta."""
    p = pcm(s, MZ, M)
    e2 = math.sqrt(p * p + M * M)
    pf = (s - M * M) / (2 * math.sqrt(s))
    if p < 1e-3 * e2:
        acc = sum(w * sumsq_conv(s, c) for c, w in GL_THR)
    else:
        va, vb = math.log(e2 - p), math.log(e2 + p)
        acc = 0.0
        for xg, w in GL_ANG:
            v = 0.5 * (va + vb) + 0.5 * (vb - va) * xg
            c = (math.exp(v) - e2) / p
            acc += 0.5 * (vb - va) * w * math.exp(v) / p * sumsq_conv(s, max(-1.0, min(1.0, c)))
    return pf / (64 * math.pi ** 2 * s) * 2 * math.pi * acc / 6


def de_nodes(h):
    """Exp-sinh rule for Int_0^oo g(z) dz: z = exp((pi/2) sinh t), trapezoidal rule in t with step h, from
    z = 1e-30 (the integrands vanish like z^(1/2) or faster there) to z = 100 (the factor e^-z is below 4e-44)."""
    t_lo = math.asinh(math.log(1e-30) / (math.pi / 2))
    t_hi = math.asinh(math.log(100.0) / (math.pi / 2))
    out = []
    k = math.floor(t_lo / h)
    while k * h <= t_hi:
        t = k * h
        z = math.exp(math.pi / 2 * math.sinh(t))
        out.append((z, h * math.pi / 2 * math.cosh(t) * z))
        k += 1
    return out


DE_FINE = de_nodes(1 / 24)
DE_COARSE = de_nodes(1 / 16)


def thermal_avg(wfun, m1, m2, temp, rule=None):
    """<sigma v> = [1/(m1^2 m2^2 k2 k2)] Int_0^oo dz e^-z s W p k1(sqrt(s)/T), sqrt(s) = m1 + m2 + z T, by the
    exp-sinh rule."""
    tot = 0.0
    for z, w in (DE_FINE if rule is None else rule):
        rs = m1 + m2 + z * temp
        s = rs * rs
        tot += w * math.exp(-z) * s * wfun(s) * pcm(s, m1, m2) * k1s(rs / temp)
    return tot / (m1 * m1 * m2 * m2 * k2s(m1 / temp) * k2s(m2 / temp))


def cheb(n):
    """Chebyshev points x_j = cos(pi j/n) and the differentiation matrix."""
    x = [math.cos(math.pi * j / n) for j in range(n + 1)]
    c = [(2.0 if j in (0, n) else 1.0) * (-1) ** j for j in range(n + 1)]
    d = [[0.0] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        for j in range(n + 1):
            if i != j:
                d[i][j] = c[i] / c[j] / (x[i] - x[j])
        d[i][i] = -sum(d[i][j] for j in range(n + 1) if j != i)
    return x, d


# ================================================================================================ ZR01-py tools
lag_err = 0.0
for n_, alf_ in ((96, -0.5), (96, 0.5)):
    xs_, ws_ = gauss_laguerre(n_, alf_)
    for kk in range(40):
        lag_err = max(lag_err, abs(sum(w * x ** kk for x, w in zip(xs_, ws_)) / math.gamma(alf_ + kk + 1) - 1))
gl_err = 0.0
for kk in range(80):
    num = sum(w * x ** kk for x, w in GL_ANG)
    gl_err = max(gl_err, abs(num - (2 / (kk + 1) if kk % 2 == 0 else 0.0)))
wr_err = 0.0
for x in (1.0, 1.25, 2.0, 5.0, 10.0, 20.0):
    k0v, k1v = k0s(x) * math.exp(-x), k1s(x) * math.exp(-x)
    wr_err = max(wr_err, abs((i_series(0, x) * k1v + i_series(1, x) * k0v) * x - 1))
as_err = 0.0
for x in (1e3, 1e4, 1e5):
    for nu, val in ((0, k0s(x)), (1, k1s(x))):
        mu4 = 4 * nu * nu
        term, ser = 1.0, 1.0
        for j in range(1, 8):   # A&S 9.7.2: prod_(i<=j) (mu - (2i - 1)^2)/(j! (8x)^j)
            term *= (mu4 - (2 * j - 1) ** 2) / (j * 8 * x)
            ser += term
        as_err = max(as_err, abs(val / (math.sqrt(math.pi / (2 * x)) * ser) - 1))
dirac_err = 0.0
for p in ((1.3, 0.2, -0.4, 0.7), (25.0, 3.0, 4.0, -24.4)):
    m = math.sqrt(dot(p, p))
    us = spinors(p, m)
    sp = slash_plus(p, m)
    for uu in us:   # (p/ - m) u = 0
        r = matvec(slash_plus(p, -m), uu)
        dirac_err = max(dirac_err, max(abs(z) for z in r) / p[0])
    g0 = (2, 3, 0, 1)
    for i in range(4):   # Sum_s u_i ubar_j = (p/ + m)_ij, ubar = u^dagger gamma^0
        for j in range(4):
            val = sum(uu[i] * uu[g0[j]].conjugate() for uu in us)
            dirac_err = max(dirac_err, abs(val - sp[i][j]) / p[0])
xc, dc = cheb(24)
cheb_err = max(abs(sum(dc[i][j] * xc[j] ** 7 for j in range(25)) - 7 * xc[i] ** 6) for i in range(25))
check("ZR01-py", lag_err < 1e-11 and gl_err < 1e-13 and wr_err < 1e-11 and as_err < 1e-12 and dirac_err < 1e-13
      and cheb_err < 1e-11,
      f"tools: generalized Gauss-Laguerre (n = 96; alpha = -1/2, 1/2) integrates z^(alpha+k) e^-z, k < 40, to "
      f"{lag_err:.1e}; Gauss-Legendre (40 points) exact for x^k, k < 80, to {gl_err:.1e}; e^x K0, e^x K1 from the integral "
      f"over t (Laguerre, 96 points) obey the Wronskian I0 K1 + I1 K0 = 1/x at x = 1 ... 20 to {wr_err:.1e} and the "
      f"asymptotic series at x = 1e3 ... 1e5 to {as_err:.1e}; Dirac spinors in the chiral representation: (p/ - M) u = 0 "
      f"and Sum u ubar = p/ + M to {dirac_err:.1e}; Chebyshev differentiation of x^7 (24 points) exact to {cheb_err:.1e}")

# ================================================================================================ ZR02-py zeta zeta -> a a
s_thr = 4 * MZ * MZ
avg_thr = 0.5 * sum(w * sumsq_zz(s_thr, c) for c, w in GL_THR)
aa = 2 * MZ * MZ / (MS * MS - 4 * MZ * MZ)
bb = 2 * MZ * MZ / (MZ * MZ + MC * MC)
closed = 16 * MZ ** 4 / F ** 4 * (3 * aa * aa + 2 * aa * bb + bb * bb)
sv0 = 2 * w_zz(s_thr, False, False) / MZ
sv0s = 2 * w_zz(s_thr, True, False) / MZ
sv0s_closed = MZ ** 6 / (3 * math.pi * F ** 4 * (MS * MS - 4 * MZ * MZ) ** 2)
dw = 2 * w_zz(s_thr, False, True) / MZ / sv0 - 1
dws = 2 * w_zz(s_thr, True, True) / MZ / sv0s - 1
r_sv0 = rust(r"threshold sigma v = ([0-9.e+-]+)/M\^2 \(closed form")
r_sv0s = rust(r"s-channel alone ([0-9.e+-]+) \(M_z\^6")
r_dw = rust(r"changes the threshold value by ([0-9.e+-]+) \(s-channel alone")
r_dws = rust(r"changes the threshold value by [0-9.e+-]+ \(s-channel alone ([0-9.e+-]+)\)")
cov_err = 0.0
for s in (s_thr * 1.3, 2.0, 7.5, 40.0):
    for c in (-0.8, 0.1, 0.6):
        p1, p2, k1, k2 = kin_zz(s, c)
        expl = sum(abs(amp_zz_explicit(p1, p2, k1, k2, e1, e2, True)) ** 2 for e1 in pols(p1, MZ) for e2 in pols(p2, MZ))
        cov_err = max(cov_err, abs(sumsq_zz(s, c, False, True) / expl - 1))
eqv, offs, a_hi = 0.0, 0.0, 0.0
lim = (MS * MS + 2 * MC * MC) / (F * F)
off_ref = 4 * MZ * MZ / (F * F)
s_hi = (2e4 * MZ) ** 2
for c in (-0.7, -0.2, 0.3, 0.8):
    p1, p2, k1, k2 = kin_zz(s_hi, c)
    al = amp_zz_explicit(p1, p2, k1, k2, pols(p1, MZ)[2], pols(p2, MZ)[2]).real
    q1, q2, _, _ = kin_zz(s_hi, c, 0.0)
    eqv = max(eqv, abs(al / amp_gg(q1, q2, k1, k2) + 1))
    offs = max(offs, abs((al + amp_gg(p1, p2, k1, k2)) / off_ref - 1))
    a_hi = max(a_hi, abs(al))
check("ZR02-py", abs(avg_thr / closed - 1) < 1e-12 and abs(sv0 / r_sv0 - 1) < 1e-7 and abs(sv0s / r_sv0s - 1) < 1e-7
      and abs(sv0s / sv0s_closed - 1) < 1e-12 and abs(dw - r_dw) < 6e-6 and abs(dws - r_dws) < 6e-6 and cov_err < 1e-12
      and eqv < 1e-6 and offs < 1e-5 and abs(a_hi / lim - 1) < 1e-5,
      f"zeta zeta -> a a with covariant polarization sums: angle-averaged sum at threshold {avg_thr:.10e} against "
      f"16 M_z^4/F^4 (3A^2+2AB+B^2) = {closed:.10e}; threshold sigma v = {sv0:.8e}/M^2 (Rust {r_sv0:.8e}), s-channel alone "
      f"{sv0s:.8e} (Rust {r_sv0s:.8e}; closed form {sv0s_closed:.8e}); the width of sigma changes them by {dw:.3e} and "
      f"{dws:.3e} (Rust {r_dw:.2e}, {r_dws:.2e}); covariant sum = explicit polarization vectors (with the width) to "
      f"{cov_err:.1e} at 12 points; at sqrt(s) = 2e4 M_z the longitudinal amplitude is -(Goldstone amplitude on "
      f"light-like momenta) to {eqv:.1e}, |M_LL| = {a_hi:.6f} against (m_s^2 + 2 m_c^2)/F^2 = {lim:.6f}, and on the "
      f"massive momenta M_LL + M_GG = 4 M_z^2/F^2 = {off_ref:.6f} to {offs:.1e}")

# ================================================================================================ ZR03-py zeta Psi -> Psi a
ward = 0.0
for q in (1e-3, 0.1, 0.5, 2.0, 8.0, 100.0):
    s = (math.sqrt(q * q + MZ * MZ) + math.sqrt(q * q + M * M)) ** 2
    for c in (-0.9, -0.3, 0.4, 0.95):
        p1, p2, p3, k = kin_conv(s, c)
        ep = vscale(p1, 1 / MZ)
        for qv in (QV, -QV):
            for ua in spinors(p2, M):
                gz = gamma_u(ua, p1, p2, k, ep, qv)
                gg = gamma_u(ua, p1, p2, k, ep, qv, goldstone=True)
                for ub in spinors(p3, M):
                    a_z, a_g = ubar_dot(ub, gz), ubar_dot(ub, gg)
                    ward = max(ward, abs(a_z - a_g) / max(abs(a_g), 1e-300))
cp = 0.0
for q in (1e-3, 0.1, 0.5, 2.0, 8.0):
    s = (math.sqrt(q * q + MZ * MZ) + math.sqrt(q * q + M * M)) ** 2
    for c in (-0.9, -0.3, 0.4, 0.95):
        cp = max(cp, abs(sumsq_conv(s, c) / sumsq_conv(s, c, anti=True) - 1))
eqc = {}
for rs in (30.0, 3000.0):
    worst = 0.0
    for c in (-0.6, -0.1, 0.5, 0.9):
        p1, p2, p3, k = kin_conv(rs * rs, c)
        tl, tg = 0.0, 0.0
        for ua in spinors(p2, M):
            gl_ = gamma_u(ua, p1, p2, k, pols(p1, MZ)[2], QV)
            gg = gamma_u(ua, p1, p2, k, None, QV, goldstone=True)
            for ub in spinors(p3, M):
                tl += abs(ubar_dot(ub, gl_)) ** 2
                tg += abs(ubar_dot(ub, gg)) ** 2
        worst = max(worst, abs(tl / tg - 1))
    eqc[rs] = worst
svc0 = w_conv((MZ + M) ** 2) * (M + MZ) / (M * MZ)
r_svc0 = rust(r"threshold sigma v = ([0-9.e+-]+)/M\^2, [0-9.]+ times")
r_ratio = rust(r"threshold sigma v = [0-9.e+-]+/M\^2, ([0-9.]+) times")
check("ZR03-py", ward < 1e-11 and cp < 1e-11 and eqc[3000.0] < 1e-6 and eqc[30.0] < 1e-2
      and abs(svc0 / r_svc0 - 1) < 2e-6 and abs(svc0 / sv0 / r_ratio - 1) < 1e-5,
      f"zeta Psi -> Psi a with explicit Dirac spinors: Ward identity for every spin pair (polarization p1/M_z against "
      f"the eaten phase with the contact vertex (y/F) G a Psibar Psi), quasi-particle and antiparticle, 24 points from "
      f"q = 1e-3 to 100 M: {ward:.1e}; summed |M|^2 on the particle and the antiparticle agree to {cp:.1e}; longitudinal "
      f"zeugon / eaten phase summed over spins: {eqc[30.0]:.2e} at sqrt(s) = 30 M and {eqc[3000.0]:.2e} at 3000 M; "
      f"threshold sigma v = {svc0:.7e}/M^2 (Rust {r_svc0:.7e}), {svc0 / sv0:.4f} times the pair value (Rust {r_ratio})")
t_zr03 = time.time() - T_START

# ================================================================================================ ZR04-py thermal averages
xb = 1e4
tc = thermal_avg(lambda s_: pcm(s_, 1.0, 1.0), 1.0, 1.0, 1 / xb)
tc_ref = 4 / math.sqrt(math.pi * xb) * (1 - 25 / (16 * xb))
mu_r = MZ * M / (MZ + M)
tu = 1 / xb
tcu = thermal_avg(lambda s_: pcm(s_, MZ, M), MZ, M, tu)
tcu_ref = math.sqrt(8 * tu / (math.pi * mu_r)) * (1 + tu * (3 / (8 * (MZ + M)) - 7 / (8 * mu_r)))
with open(os.path.join(ROOT, "data", "zrelic", "sigmav_tables.csv")) as fh:
    rows_t = list(csv.DictReader(fh))
dev = {"zz": 0.0, "zz_s": 0.0, "conv": 0.0}
parts = []
de_conv = 0.0
for x in (3.0, 30.0, 3000.0):   # the two step sizes of the exp-sinh rule
    for fn, m1_, m2_ in ((lambda s_: w_zz(s_, False, True), MZ, MZ), (w_conv, MZ, M)):
        de_conv = max(de_conv, abs(thermal_avg(fn, m1_, m2_, 1 / x, DE_COARSE) / thermal_avg(fn, m1_, m2_, 1 / x) - 1))
for i in (24, 185, 332, 493, 800, 1108, 1440):
    row = rows_t[i]
    x = float(row["x"])
    temp = 1 / x
    a = thermal_avg(lambda s_: w_zz(s_, False, True), MZ, MZ, temp)
    b = thermal_avg(lambda s_: w_zz(s_, True, True), MZ, MZ, temp)
    cc = thermal_avg(w_conv, MZ, M, temp)
    dev["zz"] = max(dev["zz"], abs(a / float(row["M2_sv_zz"]) - 1))
    dev["zz_s"] = max(dev["zz_s"], abs(b / float(row["M2_sv_zz_s_only"]) - 1))
    dev["conv"] = max(dev["conv"], abs(cc / float(row["M2_sv_conv"]) - 1))
    parts.append(f"x = {x:.4g}: {a:.6e}, {b:.6e}, {cc:.6e}")
check("ZR04-py", abs(tc / tc_ref - 1) < 1e-6 and abs(tcu / tcu_ref - 1) < 1e-6 and max(dev.values()) < 2e-6
      and de_conv < 1e-10,
      f"thermal averages (exp-sinh rule in z with steps 1/16 and 1/24, which agree to {de_conv:.1e}; W evaluated "
      f"directly; K_n from the integral over t): constant sigma at "
      f"x = 1e4, equal masses {tc:.9e} against 4/sqrt(pi x)(1 - 25/(16 x)) = {tc_ref:.9e}; masses M_z and M "
      f"{tcu:.9e} against sqrt(8T/(pi mu))[1 + T(3/(8(m1+m2)) - 7/(8 mu))] = {tcu_ref:.9e}; M^2 <sigma v> (pairs; pairs, "
      f"s-channel alone; conversion) at {'; '.join(parts)}; largest relative difference from the Rust tables: "
      f"{dev['zz']:.1e}, {dev['zz_s']:.1e}, {dev['conv']:.1e}")
t_zr04 = time.time() - T_START

# ================================================================================================ ZR10-py widths
m = MS
e = m / 2
pz = math.sqrt(e * e - MZ * MZ)
p1, p2 = (e, 0.0, 0.0, pz), (e, 0.0, 0.0, -pz)
eta4 = (1.0, -1.0, -1.0, -1.0)
vert = 2 * MZ * MZ / F
Tw = [[complex(vert * (eta4[a] if a == b else 0.0)) for b in range(4)] for a in range(4)]  # M = vert e1.e2
sum_pol = sumsq_cov(Tw, projector(p1, MZ), projector(p2, MZ))
g_zz_pol = 0.5 * pz / (8 * math.pi * m * m) * sum_pol
rr = (MZ / m) ** 2
g_aa = m ** 3 / (32 * math.pi * F * F)
g_zz = g_aa * math.sqrt(1 - 4 * rr) * (1 - 4 * rr + 12 * rr * rr)
r_gzz = rust(r"gives Gamma\(sigma -> zeta zeta\) = ([0-9.e+-]+) M against")
cut_pat = (r"in units of the cutoff Gamma\(sigma -> a a\) = ([0-9.]+), Gamma\(sigma -> zeta zeta\) = ([0-9.]+) "
           r"\(([0-9.]+) of the former\), total ([0-9.]+), Gamma/m_sigma = ([0-9.]+)")
cut_txt = re.search(cut_pat, REP).groups()
r_cut = [float(v) for v in cut_txt]
mine_cut = [g_aa * DELTA, g_zz * DELTA, g_zz / g_aa, (g_aa + g_zz) * DELTA, (g_aa + g_zz) / m]
cut_ok = all(abs(a - b) <= 0.51 * 10 ** -len(t.split(".")[1]) for a, b, t in zip(mine_cut, r_cut, cut_txt))
wcorr = (im_pi(4 * MZ * MZ) / (MS * MS - 4 * MZ * MZ)) ** 2
r_wcorr = rust(r"at the zeugon threshold by ([0-9.e+-]+);")
mb = rust(r"DM2 xi_h = 0\.5000: Omega h\^2 = 0\.12000 for M = ([0-9.e+-]+) GeV", REP_DMDE)
kq = 0.5 * mb * 1000 / C_KM_S
sig_max = 4 * math.pi / kq ** 2 * HBARC ** 2 / (mb * GEV_IN_G)
r_kq = rust(r"\(k = ([0-9.]+) GeV")
r_sig = rust(r"4 pi/\(k\^2 M\) = ([0-9.e+-]+) cm\^2/g")
check("ZR10-py", abs(g_zz_pol / g_zz - 1) < 1e-13 and abs(g_zz_pol / r_gzz - 1) < 1e-11 and cut_ok
      and abs(wcorr / r_wcorr - 1) < 0.01 and abs(kq / r_kq - 1) < 1e-4 and abs(sig_max / r_sig - 1) < 1e-3,
      f"amplitude mode: covariant polarization sum Gamma(sigma -> zeta zeta) = {g_zz_pol:.12e} M against the closed "
      f"form {g_zz:.12e} M (Rust {r_gzz:.12e}); in units of the cutoff Gamma_aa = {mine_cut[0]:.5f}, Gamma_zz = "
      f"{mine_cut[1]:.5f} ({mine_cut[2]:.5f} of Gamma_aa), total {mine_cut[3]:.5f}, Gamma/m_sigma = {mine_cut[4]:.4f} "
      f"(Rust {', '.join(cut_txt)}); width correction at the zeugon threshold {wcorr:.3e} (Rust {r_wcorr:.1e}); "
      f"unitarity at 1000 km/s for M = {mb:.5e} GeV: k = {kq:.4f} GeV, sigma/M <= {sig_max:.4e} cm^2/g (Rust {r_kq}, "
      f"{r_sig:.3e})")


# ================================================================================================ ZR11-py Sommerfeld factors
def solve_dense(a, b):
    """Gaussian elimination with partial pivoting."""
    n = len(b)
    a = [row[:] for row in a]
    b = b[:]
    for col in range(n):
        piv = max(range(col, n), key=lambda r_: abs(a[r_][col]))
        a[col], a[piv] = a[piv], a[col]
        b[col], b[piv] = b[piv], b[col]
        for r_ in range(col + 1, n):
            f_ = a[r_][col] / a[col][col]
            if f_ != 0.0:
                ar, ac = a[r_], a[col]
                for c_ in range(col, n):
                    ar[c_] -= f_ * ac[c_]
                b[r_] -= f_ * b[col]
    xsol = [0.0] * n
    for r_ in range(n - 1, -1, -1):
        xsol[r_] = (b[r_] - sum(a[r_][c_] * xsol[c_] for c_ in range(r_ + 1, n))) / a[r_][r_]
    return xsol


R_OUT = 40.0   # e^-40 = 4e-18: beyond rho = 40 the solution is a straight line


class Colloc:
    """Chebyshev collocation on [0, R], rho = R (1 - x)/2, for phi'' + kappa V(rho) phi = f(rho),
    V = e^-rho/rho, phi(0) = 0, phi'(0) = given: the two conditions at rho = 0 replace the collocation equations at
    both ends of the interval."""

    def __init__(self, n):
        x, d = cheb(n)
        self.n = n
        self.rho = [R_OUT * (1 - xi) / 2 for xi in x]
        self.dr = [[-2 / R_OUT * v for v in row] for row in d]
        self.d2 = [[sum(self.dr[i][k] * self.dr[k][j] for k in range(n + 1)) for j in range(n + 1)]
                   for i in range(n + 1)]

    def v(self, j):
        return math.exp(-self.rho[j]) / self.rho[j]

    def solve(self, kap, rhs, slope0):
        n = self.n
        a = [row[:] for row in self.d2]
        b = [0.0] + [rhs[j] for j in range(1, n)] + [slope0]
        a[0] = [1.0] + [0.0] * n                 # phi(0) = 0
        a[n] = self.dr[0][:]                     # phi'(0) = slope0
        for j in range(1, n):
            a[j][j] += kap * self.v(j)
        phi = solve_dense(a, b)
        return phi, sum(self.dr[n][k] * phi[k] for k in range(n + 1))

    def sommerfeld(self, kap):
        """S = 1/phi'(R)^2 for phi'' = -kappa V phi, phi'(0) = 1."""
        return 1 / self.solve(kap, [0.0] * (self.n + 1), 1.0)[1] ** 2

    def orders(self):
        """phi = rho + kappa phi1 + kappa^2 phi2 + ...:  phi1'' = -V rho, phi2'' = -V phi1, phi_n(0) = phi_n'(0) = 0;
        returns phi1'(R), phi2'(R) and the largest deviation of phi1 from its closed form 1 - rho - e^-rho."""
        n = self.n
        phi1, a1 = self.solve(0.0, [-self.v(j) * self.rho[j] if j > 0 else 0.0 for j in range(n + 1)], 0.0)
        phi2, a2 = self.solve(0.0, [-self.v(j) * phi1[j] if j > 0 else 0.0 for j in range(n + 1)], 0.0)
        dev1 = max(abs(phi1[j] - (1 - self.rho[j] - math.exp(-self.rho[j]))) for j in range(n + 1))
        return a1, a2, dev1


a_zz = G * G / (4 * math.pi)
k_zz = 2 * (0.5 * MZ) * a_zz / MS
a_zp = G * Y / (4 * math.pi)
k_zp = 2 * (M * MZ / (M + MZ)) * a_zp / MS
col96, col128 = Colloc(96), Colloc(128)
s96 = [col96.sommerfeld(kk) for kk in (k_zz, k_zp)]
s128 = [col128.sommerfeld(kk) for kk in (k_zz, k_zp)]
conv_s = max(abs(a / b - 1) for a, b in zip(s96, s128))
a1, a2, dev1 = col128.orders()
c2 = 3 * a1 * a1 - 2 * a2          # S = (1 + a1 kappa + a2 kappa^2)^-2 = 1 - 2 a1 kappa + (3 a1^2 - 2 a2) kappa^2
r_c2 = rust(r"extrapolated to kappa = 0 is ([0-9.]+) against")
r_szz = rust(r"kappa = [0-9.]+\): S = ([0-9.]+) \(Born 1 \+ 2 kappa")
r_szp = rust(r"zeugon on quasi-particle \(alpha = [0-9.]+, kappa = [0-9.]+\): S = ([0-9.]+)")
# the round-off floor of the 129-point collocation is a few times 1e-11 (the 96- and 128-point solutions agree to that
# level), so the closed forms are compared at 1e-9
check("ZR11-py", conv_s < 1e-9 and abs(a1 + 1) < 1e-9 and abs(a2 - (1 - math.log(2))) < 1e-9 and dev1 < 1e-9
      and abs(r_c2 - c2) < 1e-4 and abs(s128[0] / r_szz - 1) < 1e-5 and abs(s128[1] / r_szp - 1) < 1e-5,
      f"Sommerfeld factors at zero velocity by Chebyshev collocation on [0, 40] (96 and 128 points agree to "
      f"{conv_s:.1e}); the first two orders in kappa by the same collocation: phi1 = 1 - rho - e^-rho to {dev1:.1e}, "
      f"phi1'(oo) = {a1:.13f} (exact -1), phi2'(oo) = {a2:.13f} (exact 1 - ln 2 = {1 - math.log(2):.13f}), so "
      f"S = 1 + 2 kappa + {c2:.11f} kappa^2 (1 + 2 ln 2 = {1 + 2 * math.log(2):.11f}; Rust's extrapolation "
      f"{r_c2}); zeugon pairs alpha = {a_zz:.4f}, kappa = {k_zz:.5f}, S = {s128[0]:.6f} (Rust {r_szz}); zeugon on "
      f"quasi-particle alpha = {a_zp:.4f}, kappa = {k_zp:.5f}, S = {s128[1]:.6f} (Rust {r_szp})")

# ================================================================================================ ZR14-py width of chi
# chi (rest frame, mass m_c) -> zeta(k, e) a(q) through the coupling -(2 M_z/F) chi Z.da: M = (2 M_z/F) e(k).q up to a
# phase.  The sum over the three polarizations uses the covariant projector P_{mu rho} = -eta_{mu rho} + k_mu k_rho/M_z^2
# contracted with the contravariant q (Rust: explicit polarization vectors); Gamma = (|k|/(8 pi m^2)) Sum|M|^2 for two
# different particles.  chi is odd under charge conjugation and has no coupling to a a or to Z Z.
def width_chi(m, mz):
    """Gamma(chi -> zeta a) for a chi of mass m and a zeugon of mass mz, at the decay constant F."""
    kk = (m * m - mz * mz) / (2 * m)
    kvec = ((m * m + mz * mz) / (2 * m), 0.0, 0.0, kk)
    qvec = (kk, 0.0, 0.0, -kk)
    pp = projector(kvec, mz)
    ssum = (2 * mz / F) ** 2 * sum(pp[a][b] * qvec[a] * qvec[b] for a in range(4) for b in range(4))
    return kk / (8 * math.pi * m * m) * ssum


m = MC
g_rel_cov = width_chi(m, MZ)
g_rel = (m * m - MZ * MZ) ** 3 / (16 * math.pi * F * F * m ** 3)
r14 = (MZ / m) ** 2
g_aa14 = m ** 3 / (32 * math.pi * F * F)
# equivalence: a zeugon of mass 1e-6 m at the same F against the eaten phase G, coupled by (2/F) chi dG.da;
# G and a are massless, so k.q = m^2/2 and M = (2/F)(m^2/2)
g_small = width_chi(m, 1e-6 * m)
g_gold = (m / 2) / (8 * math.pi * m * m) * ((2 / F) * (m * m / 2)) ** 2
# chi -> Psi Psibar for the quasi-particles of both pairs (Yukawa couplings -y chi and +y chi): 2 y^2 m beta^3/(8 pi)
beta2 = 1 - 4 * M * M / (m * m)
g_qq = 2 * Y * Y * m * beta2 ** 1.5 / (8 * math.pi) if beta2 > 0 else 0.0
r_grel = rust(r"gives Gamma\(chi -> zeta a\) = ([0-9.e+-]+) M against")
cut14_txt = re.search(r"in units of the cutoff Gamma\(chi -> zeta a\) = ([0-9.]+), Gamma/m_chi = ([0-9.]+);", REP).groups()
mine14 = [g_rel * DELTA, g_rel / m]
cut14_ok = all(abs(a - b) <= 0.51 * 10 ** -len(t.split(".")[1]) for a, b, t in zip(mine14, map(float, cut14_txt), cut14_txt))
r_gqq = rust(r"\(the exact HS value\), gives ([0-9.e+-]+) M at")
check("ZR14-py", abs(g_rel_cov / g_rel - 1) < 1e-13 and abs(g_rel / (2 * g_aa14 * (1 - r14) ** 3) - 1) < 1e-13
      and abs(g_rel_cov / r_grel - 1) < 1e-11 and cut14_ok and abs(g_small / g_gold - 1) < 1e-9
      and abs(g_qq / r_gqq - 1) < 0.01 and g_qq < 1e-9 * g_rel,
      f"relative amplitude mode: covariant polarization sum Gamma(chi -> zeta a) = {g_rel_cov:.12e} M against the "
      f"closed form (m^2 - M_z^2)^3/(16 pi F^2 m^3) = {g_rel:.12e} M = 2 Gamma(sigma -> a a)(1 - r)^3 "
      f"(r = {r14:.5f}; Rust {r_grel:.12e}); in units of the cutoff {mine14[0]:.5f}, Gamma/m_chi = {mine14[1]:.5f} "
      f"(Rust {', '.join(cut14_txt)}); with M_z = 1e-6 m the width is {g_small:.10e} M and the eaten phase gives "
      f"{g_gold:.10e} M; chi -> Psi Psibar at the computed m_chi = {m:.9f} M: {g_qq:.3e} M (Rust {r_gqq:.2e}), "
      f"{g_qq / g_rel:.1e} of the width")

# ================================================================================================ ZR15-py annihilation
# Psi(p1) Psibar(p2) -> zeta(k1) zeta(k2) and -> zeta(k1) a(k2) at tree level (couplings in the docstring above):
#   zeta zeta:  Gamma = -g^2 [ e2/ Q (p1/ - k1/ + M) e1/ Q/(t - M^2) + e1/ Q (p1/ - k2/ + M) e2/ Q/(u - M^2) ]
#                       + 2 y (M_z^2/F) (e1.e2) D_sigma(s);
#   zeta a:     Gamma = -g y [ gamma5 (p1/ - k1/ + M) e/ Q/(t - M^2) + e/ Q (p1/ - k2/ + M) gamma5/(u - M^2) ]
#                       + (2 M_z/F) y (e.k2) D_chi(s);
# M = vbar(p2) Gamma u(p1) up to a phase.  The amplitudes are computed with the polarization vectors replaced by the
# unit vectors e_(alpha) (upper components) and contracted with the polarization sums P^{alpha gamma} =
# -eta^{alpha gamma} + k^alpha k^gamma/M_z^2.  At threshold (s = 4 M^2) sigma v = p_f |Mbar|^2 S/(32 pi M^3) with
# |Mbar|^2 = (1/4) Sum|M|^2 and S = 1/2 for two zeugons.
def projector_up(p, m):
    """Polarization sum with upper indices: P^{mu rho} = -eta^{mu rho} + p^mu p^rho/m^2."""
    eta = (1.0, -1.0, -1.0, -1.0)
    return [[(-eta[a] if a == b else 0.0) + p[a] * p[b] / (m * m) for b in range(4)] for a in range(4)]


def vspinors(p, m):
    """v(p) = (sqrt(p.sigma) eta, -sqrt(p.sigmabar) eta) for eta = (1, 0), (0, 1)."""
    return [u[:2] + [-u[2], -u[3]] for u in spinors(p, m)]


def q_apply(v, qv, qa):
    """(qv - qa gamma5) v with gamma5 = diag(-1, -1, 1, 1)."""
    return [(qv + qa) * v[0], (qv + qa) * v[1], (qv - qa) * v[2], (qv - qa) * v[3]]


def unit(a):
    return tuple(1.0 if b == a else 0.0 for b in range(4))


def ann_sumsq(s, c, par, final, width=True):
    """Sum over spins and polarizations of |M|^2 for Psi Psibar -> zeta zeta (final = 'zz') or zeta a ('za') at s and
    cos theta = c, with the couplings and masses in par; also returns the momenta."""
    g, y, mz, f, qv, qa, ms, mc = (par[k] for k in ("g", "y", "mz", "f", "qv", "qa", "ms", "mc"))
    m2 = mz if final == "zz" else 0.0
    rs, pa, kf = math.sqrt(s), pcm(s, M, M), pcm(s, mz, m2)
    sn = math.sqrt(max(1 - c * c, 0.0))
    p1, p2 = (rs / 2, 0.0, 0.0, pa), (rs / 2, 0.0, 0.0, -pa)
    k1 = (math.sqrt(kf * kf + mz * mz), kf * sn, 0.0, kf * c)
    k2 = (math.sqrt(kf * kf + m2 * m2), -kf * sn, 0.0, -kf * c)
    pt, pu = vsub(p1, k1), vsub(p1, k2)
    t, uu = dot(pt, pt), dot(pu, pu)
    spt, spu = slash_plus(pt, M), slash_plus(pu, M)
    r = mz * mz / s
    im_s = s * s / (32 * math.pi * f * f) * (1 + (math.sqrt(1 - 4 * r) * (1 - 4 * r + 12 * r * r) if 4 * r < 1 else 0.0))
    d_s = 1 / complex(s - ms * ms, im_s if width else 0.0)
    d_c = 1 / complex(s - mc * mc, (s - mz * mz) ** 3 / (16 * math.pi * f * f * s) if width else 0.0)
    P1 = projector_up(k1, mz)
    tot = 0.0
    for u1 in spinors(p1, M):
        for v2 in vspinors(p2, M):
            if final == "zz":
                tab = [[0j] * 4 for _ in range(4)]
                for a in range(4):
                    e1s = slash_plus(unit(a), 0.0)
                    for b in range(4):
                        e2s = slash_plus(unit(b), 0.0)
                        x1 = matvec(e2s, q_apply(matvec(spt, matvec(e1s, q_apply(u1, qv, qa))), qv, qa))
                        x2 = matvec(e1s, q_apply(matvec(spu, matvec(e2s, q_apply(u1, qv, qa))), qv, qa))
                        cs = 2 * y * mz * mz / f * dot(unit(a), unit(b)) * d_s
                        gu = [-g * g * (x1[i] / (t - M * M) + x2[i] / (uu - M * M)) + cs * u1[i] for i in range(4)]
                        tab[a][b] = ubar_dot(v2, gu)
                tot += sumsq_cov(tab, P1, projector_up(k2, mz))
            else:
                amp = []
                for a in range(4):
                    es = slash_plus(unit(a), 0.0)
                    x1 = g5v(matvec(spt, matvec(es, q_apply(u1, qv, qa))))
                    x2 = matvec(es, q_apply(matvec(spu, g5v(u1)), qv, qa))
                    cc = 2 * mz / f * y * dot(unit(a), k2) * d_c
                    gu = [-g * y * (x1[i] / (t - M * M) + x2[i] / (uu - M * M)) + cc * u1[i] for i in range(4)]
                    amp.append(ubar_dot(v2, gu))
                tot += sum((P1[a][b] * amp[a] * amp[b].conjugate()).real for a in range(4) for b in range(4))
    return tot, p1, p2, k1, k2


PAR = {"g": G, "y": Y, "mz": MZ, "f": F, "qv": QV, "qa": QA, "ms": MS, "mc": MC}
# the two-photon limit: a vector boson of mass 1e-3 M with QV = 1, QA = 0 and coupling 0.3
par_qed = {"g": 0.3, "y": 0.0, "mz": 1e-3, "f": 1.0, "qv": 1.0, "qa": 0.0, "ms": 3.0, "mc": 3.0}
a_qed = 0.3 ** 2 / (4 * math.pi)
sv_qed = math.sqrt(1 - 1e-6) * ann_sumsq(4.0, 0.37, par_qed, "zz")[0] / 4 * 0.5 / (32 * math.pi)
qed15 = sv_qed / (math.pi * a_qed ** 2)
# threshold values and their independence of the direction of the final state
szz = [ann_sumsq(4.0, c, PAR, "zz")[0] for c in (0.3, -0.8, 0.7)]
sza = [ann_sumsq(4.0, c, PAR, "za")[0] for c in (0.3, -0.8, 0.7)]
iso15 = max(abs(v / szz[0] - 1) for v in szz) + max(abs(v / sza[0] - 1) for v in sza)
sv_zz15 = math.sqrt(1 - MZ * MZ) * szz[0] / 4 * 0.5 / (32 * math.pi)
sv_za15 = (4 - MZ * MZ) / 4 * sza[0] / 4 / (32 * math.pi)
# the estimate pi (2 alpha_zeta)^2/M^2, alpha_zeta = g^2/(4 pi), and the closed forms used by the Boltzmann equations
sv_est15 = math.pi * (2 * G * G / (4 * math.pi)) ** 2
r15 = MZ * MZ
cf_zz15 = (G ** 4 * (1 - r15) ** 1.5 * (QV * QV + QA * QA) ** 2 / (4 * math.pi * (2 - r15) ** 2)
           + 2 * G ** 4 * (1 - r15) ** 2.5 * QV * QV * QA * QA / (math.pi * r15 * (2 - r15) ** 2))
cf_za15 = G * G * Y * Y * QV * QV * (4 - r15) / (32 * math.pi)
dev_cf15 = max(abs(sv_zz15 / cf_zz15 - 1), abs(sv_za15 / cf_za15 - 1))
# crossing: away from threshold, vbar(p2) Gamma u(p1) of zeta a equals the conversion matrix of ZR03-py with
# zeta(p1) -> zeta(-k1) and ubar(p3) -> vbar(p2), summed over spins and polarizations (tree-level propagators)
cross15 = 0.0
for sq, c in ((4.7, 0.4), (7.0, -0.6), (25.0, 0.85)):
    tot_a, p1, p2, k1, k2 = ann_sumsq(sq, c, PAR, "za", width=False)
    mk1 = vscale(k1, -1.0)
    tot_b = 0.0
    for u1 in spinors(p1, M):
        for v2 in vspinors(p2, M):
            amp = [ubar_dot(v2, gamma_u(u1, mk1, p1, k2, unit(a), QV)) for a in range(4)]
            P1 = projector_up(k1, MZ)
            tot_b += sum((P1[a][b] * amp[a] * amp[b].conjugate()).real for a in range(4) for b in range(4))
    cross15 = max(cross15, abs(tot_a / tot_b - 1))
# Psi Psibar -> a a: the pseudoscalar coupling with the contact vertex (y/F) of the second-order term
# (y/(2F)) a^2 Psibar Psi of the mass term, against the derivative coupling (d_mu a/(2F)) Psibar gamma^mu gamma5 Psi
# that the field redefinition Psi -> exp(-i a gamma5/(2F)) Psi gives; the s-channel sigma is the same in both.
def aa_amps(s, c, deriv):
    """The four spin amplitudes vbar(p2) Gamma u(p1) of Psi Psibar -> a a at s and cos theta = c."""
    rs, pa = math.sqrt(s), pcm(s, M, M)
    sn = math.sqrt(max(1 - c * c, 0.0))
    p1, p2 = (rs / 2, 0.0, 0.0, pa), (rs / 2, 0.0, 0.0, -pa)
    k1, k2 = (rs / 2, rs / 2 * sn, 0.0, rs / 2 * c), (rs / 2, -rs / 2 * sn, 0.0, -rs / 2 * c)
    pt, pu = vsub(p1, k1), vsub(p1, k2)
    t, uu = dot(pt, pt), dot(pu, pu)
    spt, spu = slash_plus(pt, M), slash_plus(pu, M)
    cs = -2 * Y * dot(k1, k2) / F * d_sigma(s, True)
    k1s, k2s = slash_plus(k1, 0.0), slash_plus(k2, 0.0)
    out = []
    for u1 in spinors(p1, M):
        for v2 in vspinors(p2, M):
            if deriv:
                x1 = matvec(k2s, g5v(matvec(spt, matvec(k1s, g5v(u1)))))
                x2 = matvec(k1s, g5v(matvec(spu, matvec(k2s, g5v(u1)))))
                gu = [(x1[i] / (t - M * M) + x2[i] / (uu - M * M)) / (4 * F * F) + cs * u1[i] for i in range(4)]
            else:
                x1 = g5v(matvec(spt, g5v(u1)))
                x2 = g5v(matvec(spu, g5v(u1)))
                gu = [Y * Y * (x1[i] / (t - M * M) + x2[i] / (uu - M * M)) + (Y / F + cs) * u1[i] for i in range(4)]
            out.append(ubar_dot(v2, gu))
    return out


deriv15 = 0.0
for sq, c in ((4.7, 0.4), (7.0, -0.6), (25.0, 0.85)):
    a_ps, a_dv = aa_amps(sq, c, False), aa_amps(sq, c, True)
    deriv15 = max(deriv15, max(abs(x - y) for x, y in zip(a_ps, a_dv)) / max(abs(y) for y in a_dv))
sv_aa15 = 0.5 / (4 * 32 * math.pi) * sum(abs(x) ** 2 for x in aa_amps(4.0, 0.3, False))
b_zz15 = sv_zz15 / (sv_zz15 + sv_za15)
n_zeta15 = 2 * b_zz15 + (1 - b_zz15)
r15f = re.search(r"fractions ([0-9.]+) \(zeta zeta\) and ([0-9.]+) \(zeta a\), so ([0-9.]+) zeugons", REP).groups()
r15 = {k: re.search(pat, REP).group(1) for k, pat in (
    ("zz", r"threshold sigma v: Psi Psibar -> zeta zeta ([0-9.]+)/M\^2"),
    ("za", r"Psi Psibar -> zeta a ([0-9.]+)/M\^2"),
    ("tot", r"together c_ann = ([0-9.]+)/M\^2"),
    ("x", r"; ([0-9.]+) times the estimate"))}
dec_ok = lambda val, txt: abs(val - float(txt)) <= 0.51 * 10 ** -len(txt.split(".")[1])
ok15 = (dec_ok(sv_zz15, r15["zz"]) and dec_ok(sv_za15, r15["za"]) and dec_ok(sv_zz15 + sv_za15, r15["tot"])
        and dec_ok((sv_zz15 + sv_za15) / sv_est15, r15["x"]) and dec_ok(b_zz15, r15f[0]) and dec_ok(1 - b_zz15, r15f[1])
        and dec_ok(n_zeta15, r15f[2]))
check("ZR15-py", abs(qed15 - 1) < 1e-5 and iso15 < 1e-12 and cross15 < 1e-12 and deriv15 < 1e-12
      and sv_aa15 < 1e-12 * (sv_zz15 + sv_za15) and dev_cf15 < 1e-12 and ok15,
      f"annihilation of the quasi-particles at tree level with explicit u, v spinors and covariant polarization sums: "
      f"two-photon limit (QV = 1, QA = 0, mass 1e-3 M) sigma v = {qed15:.8f} pi alpha^2/M^2; at threshold the summed "
      f"|M|^2 depends on the direction of the final state by {iso15:.1e}; the zeta a matrix equals the crossed "
      f"conversion matrix to {cross15:.1e}; the a a amplitudes with the pseudoscalar coupling and its contact vertex "
      f"equal those with the derivative coupling to {deriv15:.1e}; threshold sigma v: zeta zeta {sv_zz15:.7f}/M^2, "
      f"zeta a {sv_za15:.7f}/M^2, a a {sv_aa15:.1e}/M^2 (the closed forms agree to {dev_cf15:.1e}), together "
      f"c_ann = {sv_zz15 + sv_za15:.7f}/M^2 = {(sv_zz15 + sv_za15) / sv_est15:.5f} times the estimate "
      f"pi (2 alpha_zeta)^2/M^2 = {sv_est15:.7f}/M^2; fractions {b_zz15:.5f} and "
      f"{1 - b_zz15:.5f}, {n_zeta15:.5f} zeugons per annihilation (Rust {r15['zz']}, {r15['za']}, {r15['tot']}, "
      f"{r15['x']}; {', '.join(r15f)})")

OUT.append(f"# timing: ZR01-ZR03 {t_zr03:.1f} s, ZR04 {t_zr04 - t_zr03:.1f} s, total {time.time() - T_START:.1f} s")
OUT.append(f"# SUMMARY {NPASS} PASS, {NFAIL} FAIL")
with open(os.path.join(ROOT, "reports", "zrelic_python.txt"), "w") as fh:
    fh.write("# zrelic_check.py (Python, standard library) -- revision 8 of Stage 4, relic densities of the "
             "quasi-particles and of the zeugon\n"
             + "\n".join(OUT) + "\n")
print("\n".join(OUT))
