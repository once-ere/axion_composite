"""Decay of the zeugon into three axions in the one-field superfluid (set C), Python, standard library only.

The effective Lagrangian of the condensed phase (Stage 3, revision 11; manuscript Section 5.3), with the pair fields
phi_X = (Delta_X + sigma_X/sqrt(2 Z_X)) exp(i theta_X), Z_X = F_X^2/(2 Delta_X^2), X = L, R, has the kinetic part
    sum_X (1/2) F_X^2 (1 + sigma_X/F_X)^2 (d theta_X + 2 q_X g Z)^2,      q_L = 2, q_R = 1.
In the unitary gauge theta_L = c_L a, theta_R = c_R a with c_L = f_a/F_L^2, c_R = -2 f_a/F_R^2 (the axion is orthogonal
to the eaten phase). Expanding to first order in sigma gives the only vertices with one zeugon:
    A_X sigma_X Z.da,   A_L = 8 g f_a/F_L,  A_R = -8 g f_a/F_R,
and the vertices sigma_X (da)^2 with B_L = f_a^2/F_L^3, B_R = 4 f_a^2/F_R^3. There is no Z a a vertex.
With massless axions (m_a is proportional to g6 and negligible here) the amplitude of Z(P, eps) -> a(p1) a(p2) a(p3) is
    M = eps.V,  V = -sum_i F(s_jk) p_i,   F(s) = sum_X A_X B_X s/(s - m_sigmaX^2),
and the width is Gamma = (1/3!)(1/3) (2 pi)^-3 (32 M^3)^-1 int ds12 ds23 sum_pol |M|^2, sum_pol |M|^2 = -V.V + (V.P)^2/M^2.

CHECKS (reports/onefield_zdecay_python.txt)
  ZD01  unitary gauge: c_L, c_R give a canonical axion orthogonal to the eaten phase; M_zeta^2 = g^2 (16 F_L^2 + 4 F_R^2)
        reproduces the zeugon mass of the table, g^2 = 4 pi alpha_zeta, alpha_zeta = pi lam/2, lam = 0.05
  ZD02  the expansion of the kinetic term has no Z a a vertex (coefficient computed on monomials), and
        Z -> a a is also excluded by Bose symmetry with angular momentum 1
  ZD03  kinematics: M_zeta < m_sigmaL, m_sigmaR and M_zeta < 2 Delta_L in every row, so Z -> a sigma and Z -> two
        quasi-particles are closed and Z -> 3a is open
  ZD04  Gamma(Z -> 3a)/M_zeta for the rows CJT, HS, KS (Feynman) and CJT (Landau); positivity of sum_pol |M|^2; the
        widths with sigma_L alone and sigma_R alone, which show that the two amplitudes nearly cancel
  ZD05  lifetime in seconds at Lambda_UV = 1e13 and 2e18 GeV for the smallest width of ZD04, shorter than 1 s (decay
        before nucleosynthesis), and the temperature T_dec at which Gamma = H
"""
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []


def check(cid, ok, msg):
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")
    print(OUT[-1])


TAB = {}
with open(os.path.join(ROOT, "reports", "onefield_superfluid_table.txt")) as f:
    next(f)
    for line in f:
        p = line.split()
        TAB[(p[0], p[1])] = [float(x) for x in p[2:]]

# amplitude-mode masses (Stage 3, checks SF06, SF07, SF11): HS 2 Delta, KS and CJT computed
MSIG = {
    ("CJT", "Feynman"): (0.3602, 0.4624),
    ("HS", "Feynman"): (2 * TAB[("HS", "Feynman")][0], 2 * TAB[("HS", "Feynman")][1]),
    ("KS", "Feynman"): (0.3460, 0.4585),
    ("CJT", "Landau"): (0.4034, 0.4685),
}
LAM = 0.05
ALPHA = math.pi * LAM / 2
G = math.sqrt(4 * math.pi * ALPHA)
HBAR = 6.582119569e-25  # GeV s (CI-PDG)
MPL = 2.435e18  # reduced Planck mass, GeV (CI-PDG)
GSTAR = 106.75


def params(key):
    dl, dr, mz, fl, fr, fa = TAB[key][:6]
    cl, cr = fa / fl**2, -2 * fa / fr**2
    a = (8 * G * fa / fl, -8 * G * fa / fr)
    b = (fa**2 / fl**3, 4 * fa**2 / fr**3)
    return dict(dl=dl, dr=dr, mz=mz, fl=fl, fr=fr, fa=fa, cl=cl, cr=cr, a=a, b=b, ms=MSIG[key])


# ---------------------------------------------------------------- ZD01
ok1, txt1 = True, []
for key in MSIG:
    p = params(key)
    norm = p["fl"] ** 2 * p["cl"] ** 2 + p["fr"] ** 2 * p["cr"] ** 2
    orth = 2 * p["fl"] ** 2 * p["cl"] + p["fr"] ** 2 * p["cr"]
    axdir = p["cl"] - 2 * p["cr"] - 1 / p["fa"]
    mz2 = G * G * (16 * p["fl"] ** 2 + 4 * p["fr"] ** 2)
    ok1 &= abs(norm - 1) < 1e-3 and abs(orth) < 1e-12 and abs(axdir * p["fa"]) < 1e-3 and abs(math.sqrt(mz2) / p["mz"] - 1) < 1e-4
    txt1.append(f"{key[0]} {key[1]}: F^2 c^2 sum = {norm:.6f}, orthogonality {orth:.1e}, sqrt(g^2(16F_L^2+4F_R^2)) = {math.sqrt(mz2):.6f} vs M_z {p['mz']:.6f}")
check("ZD01", ok1, f"g = {G:.6f}; " + "; ".join(txt1))


# ---------------------------------------------------------------- ZD02
# Expand (1/2) F^2 (1 + s/F)^2 (c da + 2 q g Z)^2 as a polynomial in the formal symbols s, da, Z and collect the
# coefficient of each monomial; the coefficient of Z da da (cubic vertex with one zeugon and two axions) must be 0.
def poly_mul(p1, p2):
    out = {}
    for k1, v1 in p1.items():
        for k2, v2 in p2.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            out[k] = out.get(k, 0.0) + v1 * v2
    return out


def kinetic_poly(F, c, q):
    # monomial exponents (s, da, Z)
    one_s = {(0, 0, 0): 1.0, (1, 0, 0): 1 / F}
    cur = {(0, 1, 0): c, (0, 0, 1): 2 * q * G}
    return {k: 0.5 * F * F * v for k, v in poly_mul(poly_mul(one_s, one_s), poly_mul(cur, cur)).items()}


ok2, coeffs = True, []
for key in MSIG:
    p = params(key)
    tot = {}
    for F, c, q in ((p["fl"], p["cl"], 2), (p["fr"], p["cr"], 1)):
        for k, v in kinetic_poly(F, c, q).items():
            tot[k] = tot.get(k, 0.0) + v
    zaa = tot.get((0, 2, 1), 0.0)
    zda = tot.get((0, 1, 1), 0.0)
    ok2 &= zaa == 0.0 and abs(zda) < 1e-12
    coeffs.append(f"{key[0]} {key[1]}: Z.da {zda:.1e}, Z da da {zaa:.1e}")
check("ZD02", ok2, "kinetic term has no Z.da mixing and no Z a a monomial (both 0 to rounding); " + "; ".join(coeffs)
      + "; two identical spin-0 bosons in a state of angular momentum 1 are antisymmetric, so Z -> a a is excluded")

# ---------------------------------------------------------------- ZD03
ok3, txt3 = True, []
for key in MSIG:
    p = params(key)
    ok3 &= p["mz"] < min(p["ms"]) and p["mz"] < 2 * p["dl"]
    txt3.append(f"{key[0]} {key[1]}: M_z {p['mz']:.4f} < m_sigma ({p['ms'][0]:.4f}, {p['ms'][1]:.4f}), 2 Delta_L {2 * p['dl']:.4f}")
check("ZD03", ok3, "; ".join(txt3))


# ---------------------------------------------------------------- ZD04
def width(p, n=400, only=None):
    M2 = p["mz"] ** 2
    sel = [0, 1] if only is None else [only]

    def Ff(s):
        return sum(p["a"][x] * p["b"][x] * s / (s - p["ms"][x] ** 2) for x in sel)

    def msq(s12, s23):
        s13 = M2 - s12 - s23
        c1, c2, c3 = -Ff(s23), -Ff(s13), -Ff(s12)
        # p_i.p_j = s_ij/2 for massless axions
        vv = c1 * c2 * s12 + c1 * c3 * s13 + c2 * c3 * s23
        vp = 0.5 * (c1 * (s12 + s13) + c2 * (s12 + s23) + c3 * (s13 + s23))
        return -vv + vp * vp / M2

    # composite midpoint rule on s12 in [0, M2], s23 = (M2 - s12) u, u in [0, 1]
    tot, mn = 0.0, float("inf")
    for i in range(n):
        s12 = (i + 0.5) / n * M2
        w = M2 - s12
        for j in range(n):
            s23 = (j + 0.5) / n * w
            v = msq(s12, s23)
            mn = min(mn, v)
            tot += v * w
    integral = tot * (M2 / n) / n
    gam = integral / 6 / 3 / ((2 * math.pi) ** 3 * 32 * p["mz"] ** 3)
    return gam, mn


ok4, txt4, GAM = True, [], {}
for key in MSIG:
    p = params(key)
    g1, mn = width(p, 200)
    g2, _ = width(p, 400)
    GAM[key] = g2
    gl, _ = width(p, 200, 0)
    gr, _ = width(p, 200, 1)
    ok4 &= mn >= 0 and abs(g1 / g2 - 1) < 1e-3 and g2 > 0
    txt4.append(f"{key[0]} {key[1]}: Gamma/M_z = {g2 / p['mz']:.4e} (grid 200: {g1 / p['mz']:.4e}), Gamma = {g2:.4e} Lambda_UV; sigma_L alone {gl / p['mz']:.4e}, sigma_R alone {gr / p['mz']:.4e}")
check("ZD04", ok4, "sum_pol |M|^2 >= 0 on the Dalitz plot; " + "; ".join(txt4))

# ---------------------------------------------------------------- ZD05
g = min(GAM.values())
rows5 = []
for lam in (1e13, 2e18):
    gam = g * lam
    tau = HBAR / gam
    tdec = math.sqrt(gam * MPL / math.sqrt(math.pi**2 * GSTAR / 90))
    rows5.append((lam, gam, tau, tdec))
check("ZD05", all(r[2] < 1.0 for r in rows5),
      f"smallest width {g:.4e} Lambda_UV (CJT Feynman): " + "; ".join(f"Lambda_UV = {r[0]:.0e} GeV: Gamma = {r[1]:.3e} GeV, lifetime {r[2]:.3e} s, Gamma = H at T = {r[3]:.3e} GeV = {r[3] / r[0]:.3e} Lambda_UV (g* = {GSTAR})" for r in rows5))

with open(os.path.join(ROOT, "reports", "onefield_zdecay_python.txt"), "w") as f:
    f.write("Zeugon decay into three axions, one-field set C, Python\n")
    f.write("\n".join(OUT) + "\n")
    f.write(f"{sum(x.split()[2] == 'PASS' for x in OUT)}/{len(OUT)} checks PASS\n")
print(f"{sum(x.split()[2] == 'PASS' for x in OUT)}/{len(OUT)}")
