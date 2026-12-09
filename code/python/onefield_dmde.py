"""Stage 4, revision 9: dark matter and dark energy of the one-field superfluid (set C).

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/onefield_dmde_python.txt)
  DM01  misalignment factor C(theta_i) of theta'' + 3/(2x) theta' + sin theta = 0: the harmonic limit
        C/theta_i^2 -> Gamma(5/4)^2 sqrt(2)/pi, and C(1)
  DM02  axion dark matter (theta_i = 1): f_a, Lambda_UV = f_a/(f_a/Lambda), g6, M_zeta, Delta_L at four axion masses
  DM03  Lambda_UV <= M_Pl at theta_i = 1 for every m_a above the Lyman-alpha bound; smallest theta_i at that bound
  DM04  vacuum energy: zero-point (one Dirac field, a massless zeugon) plus condensation, sign and size / rho_DE
  DM05  axion as dark energy with Lambda_UV <= M_Pl: least m_a/H0 and the hilltop eta parameter
  DM06  hilltop start theta_i = pi - eps that gives Omega_DE today: one such eps in 1e-35 ... 1e-5 at each
        m_a/H0 = 57.6, 58, 60, 100; its w0; the largest m_a/H0 with w0 <= -0.9

Integrator: the adaptive embedded Dormand-Prince 5(4) method with error control (dopri below, standard library only),
never the classical fourth-order method.
Units: GeV unless stated; cosmology in units H0 = 1, reduced Planck mass = 1 for DM05, DM06.
"""
import math
import os


ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []


def check(cid, ok, msg):
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")
    print(OUT[-1])


# ---------------------------------------------------------------- inputs
TAB = {}
with open(os.path.join(ROOT, "reports", "onefield_superfluid_table.txt")) as f:
    next(f)
    for line in f:
        p = line.split()
        TAB[(p[0], p[1])] = [float(x) for x in p[2:]]
DL, DR, MZ, FL, FR, FA, VL, VR, MA2G6, VMIN, LP = TAB[("CJT", "Feynman")]

# cited constants (CI-PDG, CI-PLANCK, CI-LYA, CI-GSTAR)
MPL = 2.435e18
H = 0.674
H0 = 2.1332e-42 * H
HBARC = 1.97326980e-14
RHOC_H2 = 1.05375e-5 * HBARC**3
S0 = 2891.2 * HBARC**3
T0 = 8.617333262e-14 * 2.7255
OM = 0.315
NEFF_SM = 3.044
M_LYA = 2e-20
STEPS = [(3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75)]

OMR = math.pi**2 / 15 * T0**4 * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * NEFF_SM) / (RHOC_H2 * H * H)
ODE = 1 - OM - OMR
RHO_DE = ODE * RHOC_H2 * H * H


def gstar_both(t):
    g, gs, prev = 3.36, 3.91, (3.36, 3.91)
    for tt, gv in STEPS:
        w = 0.5 * (1 + math.tanh(math.log(t / tt) / 0.25))
        g += w * (gv - prev[0])
        gs += w * (gv - prev[1])
        prev = (gv, gv)
    return g, gs


# ---------------------------------------------------------------- integrator
A_ = [[], [1/5], [3/40, 9/40], [44/45, -56/15, 32/9], [19372/6561, -25360/2187, 64448/6561, -212/729],
      [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656], [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84]]
C_ = [0, 1/5, 3/10, 4/5, 8/9, 1, 1]
B5 = [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]
B4 = [5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40]


def dopri(f, x0, x1, y0, rtol, atol, hook=None):
    """Adaptive Dormand-Prince 5(4); hook(x_old, y_old, x_new, y_new) is called after each accepted step."""
    x, y, h = x0, list(y0), (x1 - x0) * 1e-6
    n = len(y)
    while x < x1:
        h = min(h, x1 - x)
        k = []
        for i in range(7):
            yi = [y[j] + h * sum(A_[i][m] * k[m][j] for m in range(i)) for j in range(n)]
            k.append(f(x + C_[i] * h, yi))
        y5 = [y[j] + h * sum(B5[m] * k[m][j] for m in range(7)) for j in range(n)]
        y4 = [y[j] + h * sum(B4[m] * k[m][j] for m in range(7)) for j in range(n)]
        err = max(abs(y5[j] - y4[j]) / (atol + rtol * max(abs(y[j]), abs(y5[j]))) for j in range(n))
        if err <= 1.0:
            if hook:
                hook(x, y, x + h, y5)
            x, y = x + h, y5
        h *= min(5.0, max(0.2, 0.9 * (err + 1e-300) ** -0.2))
    return y


# ---------------------------------------------------------------- DM01
def c_mis(th):
    """lim x^(3/2) [theta'^2/2 + 1 - cos theta] for theta'' + 3/(2x) theta' + sin theta = 0, start at rest."""
    x0 = 1e-3
    c = -math.sin(th) / 5
    y0 = [th + c * x0 * x0, 2 * c * x0]
    f = lambda x, y: [y[1], -1.5 / x * y[1] - math.sin(y[0])]
    acc = [0.0]
    g = lambda x, y: (0.5 * y[1] ** 2 + 1 - math.cos(y[0])) * x**1.5

    def hook(xa, ya, xb, yb):
        if xa >= 300.0:
            acc[0] += 0.5 * (g(xa, ya) + g(xb, yb)) * (xb - xa)

    y300 = dopri(f, x0, 300.0, y0, 1e-11, 1e-13)
    dopri(f, 300.0, 400.0, y300, 1e-11, 1e-13, hook)
    return acc[0] / 100.0


CH = math.gamma(1.25) ** 2 * math.sqrt(2) / math.pi
c_small = c_mis(0.01) / 1e-4
C1 = c_mis(1.0)
check("DM01", abs(c_small / CH - 1) < 2e-3 and 0.35 < C1 < 0.45,
      f"C(0.01)/0.01^2 = {c_small:.5f}, harmonic Gamma(5/4)^2 sqrt2/pi = {CH:.5f}; C(1) = {C1:.5f}, C(1)/1 = {C1 / CH:.4f} of harmonic")


# ---------------------------------------------------------------- DM02
def t_osc(ma):
    t = math.sqrt(ma * MPL)
    for _ in range(60):
        g, _ = gstar_both(t)
        t = math.sqrt(ma * MPL / math.sqrt(math.pi**2 * g / 90))
    return t


def omega(ma, f, c):
    g, gs = gstar_both(t_osc(ma))
    a = 2 * math.sqrt(math.pi**2 * g / 90)
    nos = f * f * c * ma**-0.5 * MPL**-1.5 * a**1.5 / (2 * math.pi**2 / 45 * gs)
    return ma * nos * S0 / RHOC_H2


def f_req(ma_ev, c=C1):
    return math.sqrt(0.120 / omega(ma_ev * 1e-9, 1.0, c))


rows = []
for m in (2e-20, 1e-5, 1.0, 100.0):
    fa = f_req(m)
    lam = fa / FA
    g6 = (m * 1e-9 / lam) ** 2 / MA2G6
    rows.append((m, fa, lam, g6, MZ * lam, DL * lam, LP * lam))
ok2 = all(r[1] < MPL for r in rows) and rows[0][2] > rows[-1][2] and all(r[2] * r[3] ** -0.2 > MPL for r in rows)
check("DM02", ok2, "theta_i = 1, Omega h^2 = 0.120: " + "; ".join(
    f"m_a = {r[0]:.0e} eV: f_a = {r[1]:.4e}, Lambda_UV = {r[2]:.4e}, g6 = {r[3]:.3e}, M_zeta = {r[4]:.3e}, Delta_L = {r[5]:.3e}, Lambda_P = {r[6]:.3e} GeV, M6 = Lambda_UV g6^(-1/5) = {r[2] * r[3] ** -0.2:.3e} GeV = {r[2] * r[3] ** -0.2 / MPL:.3e} M_Pl"
    for r in rows))

# ---------------------------------------------------------------- DM03
lo, hi = math.log10(M_LYA), 2.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if f_req(10**mid) / FA > MPL:
        lo = mid
    else:
        hi = mid
m_min = 10**hi
need_c = C1 * (f_req(M_LYA) / FA / MPL) ** 2
tlo, thi = 0.0, 1.0
if need_c > C1:
    tlo, thi = 1.0, 3.0
for _ in range(50):
    tm = 0.5 * (tlo + thi)
    if c_mis(tm) < need_c:
        tlo = tm
    else:
        thi = tm
th_min = thi
lam_lya = f_req(M_LYA) / FA / MPL
check("DM03", lam_lya < 1 and abs(m_min / M_LYA - 1) < 1e-6 and 0 < th_min < 1,
      f"Lambda_UV = f_a/{FA} decreases with m_a and is {lam_lya:.4f} M_Pl at the Lyman-alpha bound, so Lambda_UV < M_Pl at "
      f"theta_i = 1 for every m_a >= 2e-20 eV (bisection gives the lower end {m_min:.4e} eV); at 2e-20 eV "
      f"Lambda_UV(theta_i = 1) = {f_req(M_LYA) / FA / MPL:.4f} M_Pl, and Lambda_UV <= M_Pl needs theta_i >= {th_min:.5f}")

# ---------------------------------------------------------------- DM04
czp = (2 - 4) / (16 * math.pi**2)
ctot = czp + VMIN
ovs = [abs(ctot) * r[2] ** 4 / RHO_DE for r in rows]
check("DM04", ctot < 0 and czp < 0 and VMIN < 0,
      f"zero-point (2 zeugon - 4 fermion states) {czp:.6e} + condensation {VMIN:.6e} = {ctot:.6e} Lambda_UV^4 < 0; "
      f"rho_DE = {RHO_DE:.4e} GeV^4; |rho_vac|/rho_DE = " + ", ".join(f"{o:.3e}" for o in ovs)
      + " at the four Lambda_UV of DM02")

# ---------------------------------------------------------------- DM05
fmax = FA  # f_a/M_Pl at Lambda_UV = M_Pl
rmin = math.sqrt(1.5 * ODE) / fmax
eta = 1 / (2 * fmax**2)
check("DM05", rmin > 50 and eta > 1000,
      f"Omega_DE = {ODE:.5f}; top of V_a = 2 m_a^2 f_a^2 >= rho_DE = 3 Omega_DE H0^2 M_Pl^2 with f_a <= {fmax} M_Pl needs "
      f"m_a/H0 >= {rmin:.3f}; |eta| = M_Pl^2 |V''|/V at the top = M_Pl^2/(2 f_a^2) >= {eta:.1f}")


# ---------------------------------------------------------------- DM06
def evolve(r, leps, f=fmax):
    """d = pi - theta as a function of N = ln a, from a = 1e-6 at rest at d = 10^leps (so that d can be far below
    the spacing of double-precision numbers near pi); returns (rho_a(today)/3, w0)."""
    m2 = r * r
    rm, rr = 3 * OM, 3 * OMR

    def hub(n, d, u):
        a = math.exp(n)
        return (rm / a**3 + rr / a**4 + f * f * m2 * (1 + math.cos(d))) / (3 - f * f * u * u / 2)

    def rhs(n, y):
        d, u = y
        h2 = hub(n, d, u)
        a = math.exp(n)
        hp = -(rm / a**3 + 4 / 3 * rr / a**4 + f * f * h2 * u * u) / (2 * h2)
        return [u, -(3 + hp) * u + m2 / h2 * math.sin(d)]

    d, u = dopri(rhs, math.log(1e-6), 0.0, [10.0**leps, 0.0], 1e-10, 1e-300)
    h2 = hub(0.0, d, u)
    kin = 0.5 * f * f * h2 * u * u
    v = f * f * m2 * (1 + math.cos(d))
    return (kin + v) / 3, (kin - v) / (kin + v)


def roots(r, lo_le=-35.0, hi_le=-5.0, n=200):
    out, prev = [], None
    for i in range(n + 1):
        le = lo_le + (hi_le - lo_le) * i / n
        om = evolve(r, le)[0]
        if prev is not None and (prev[1] - ODE) * (om - ODE) < 0:
            a, b, fa_ = prev[0], le, prev[1] - ODE
            for _ in range(40):
                mid = 0.5 * (a + b)
                if (evolve(r, mid)[0] - ODE) * fa_ > 0:
                    a = mid
                else:
                    b = mid
            le0 = 0.5 * (a + b)
            out.append((le0,) + evolve(r, le0))
        prev = (le, om)
    return out


res = [(r, roots(r)) for r in (57.6, 58.0, 60.0, 100.0)]
lo_r, hi_r = 57.6, 58.0
for _ in range(20):
    mid = 0.5 * (lo_r + hi_r)
    rt = roots(mid, -30.0, -15.0, 30)
    if rt and rt[0][2] <= -0.9:
        lo_r = mid
    else:
        hi_r = mid
r09 = lo_r
check("DM06", all(len(x[1]) == 1 and abs(x[1][0][1] / ODE - 1) < 1e-4 for x in res) and rmin < r09 < 58.0,
      "start at rest at theta_i = pi - eps at a = 1e-6, f_a = 0.017616 M_Pl, H(today) = H0; one eps in 1e-35 ... 1e-5 at each mass: "
      + "; ".join(f"m_a/H0 = {x[0]}: log10 eps = {x[1][0][0]:.3f}, w0 = {x[1][0][2]:.4f}" for x in res)
      + f"; w0 <= -0.9 needs {rmin:.3f} <= m_a/H0 <= {r09:.3f}")

with open(os.path.join(ROOT, "reports", "onefield_dmde_python.txt"), "w") as f:
    f.write("Stage 4 revision 9, one-field set C (CJT, Feynman), Python\n")
    f.write("\n".join(OUT) + "\n")
    n = sum("PASS" in x.split()[2] for x in OUT)
    f.write(f"{n}/{len(OUT)} checks PASS\n")
print(f"{sum('PASS' in x.split()[2] for x in OUT)}/{len(OUT)}")
