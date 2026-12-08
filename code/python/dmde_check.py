#!/usr/bin/env python3
"""dmde_check.py -- PROJECT axion_composite, Stage 4 (dark matter and dark energy).

Independent Python check (standard library only) of the parts of the Rust program `dmde` that need no differential
equation: the vacuum-energy budget, the shape of the axion potential, the Planck-scale requirement of axion
quintessence, the self-interaction of quasi-particle dark matter, the dark-radiation bound and the width of the
amplitude mode.  The differential equations are checked independently in the Wolfram Language with the IDA
integrator (code/wolfram/dmde_check.wl).

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/dmde_python.txt)
  DP01  rho_DE from the cited cosmological parameters, and 3 H0^2 M_Pl^2 = rho_crit.
  DP02  zero-point coefficient (n_B - n_F)/(16 pi^2) with n_B = 2, n_F = 8, plus the CJT condensation energy of set A:
        negative; the cutoffs at which |rho| = rho_DE.
  DP03  the zero-point energy per bosonic degree of freedom with a three-momentum cutoff,
        Int d^3k/(2 pi)^3 |k|/2 = Lambda^4/(16 pi^2), by Gauss-Legendre quadrature.
  DP04  axion potential: for m/Delta = 0.01 the computed V(theta) equals (m_a^2 F^2/4)(1 - cos 2 psi) to 1e-3 of its
        height (closed-form loop function of Stage 3).
  DP05  axion quintessence needs (m_a/H0)(F/M_Pl) >= sqrt(6 Omega_DE) (top of the potential) and, with F = F_CJT
        Lambda_UV, Lambda_UV >= M_Pl/F_CJT when F >= M_Pl.
  DP06  quasi-particle dark matter at xi = 0.5: Born transfer cross-section per mass at 1000 km/s below 1 cm^2/g.
  DP07  dark radiation: Delta N_eff = 1.263 xi^4 and xi <= 0.690.
  DP08  amplitude-mode width Gamma = m_sigma^3/(32 pi F^2) and Gamma/m_sigma for HS, set A.
  DP09  the Standard Model counted as massless (n_B = 28, n_F = 90) added to the dark sector: the total coefficient, the
        cutoff at which |rho| = rho_DE, and the overshoot when the cutoff is the reduced Planck mass (as the Rust note).
  DP10  the dark-sector vacuum energy |rho| = 0.038054 Lambda_UV^4 at the cutoffs of the two dark-matter scenarios
        (axion misalignment at m_a = 1e-5 eV, psi_i = 1: Lambda_UV = F/F_CJT; quasi-particles at xi = 0.5) in units of
        rho_DE.
RUN: python3 code/python/dmde_check.py   (from any folder)
"""
import csv
import math
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []
NPASS = NFAIL = 0


def check(cid, ok, msg):
    global NPASS, NFAIL
    if ok:
        NPASS += 1
    else:
        NFAIL += 1
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")


# cited constants (GeV units) -- the same cited values as the Rust program
MPL = 2.435e18
H = 0.674
H0 = 2.1332e-42 * H
HBARC = 1.97326980e-14          # GeV cm
RHOC_H2 = 1.05375e-5 * HBARC**3  # GeV^4
T0 = 8.617333262e-14 * 2.7255   # GeV
OM = 0.315
NEFF_SM, NEFF_OBS, NEFF_ERR = 3.044, 2.99, 0.17
GEV_IN_G = 1.78266192e-24

# Stage 3 inputs (set A)
with open(os.path.join(ROOT, "data", "condensate", "summary.csv")) as f:
    rows = list(csv.DictReader(f))
A = {k: float(v) for k, v in rows[0].items()}

# Rust values to compare with
REP = open(os.path.join(ROOT, "reports", "dmde_rust.txt")).read()


def rust(pattern):
    return float(re.search(pattern, REP).group(1))


# DP01
om_r = math.pi**2 / 15 * T0**4 * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * NEFF_SM) / (RHOC_H2 * H * H)
om_de = 1 - OM - om_r
rhoc = RHOC_H2 * H * H
rho_de = om_de * rhoc * 1e36  # eV^4
check("DP01", abs(3 * H0**2 * MPL**2 / rhoc - 1) < 2e-3 and abs(rho_de / 2.5191e-11 - 1) < 1e-3,
      f"rho_crit = {rhoc:.5e} GeV^4, 3 H0^2 M_Pl^2 = {3*H0**2*MPL**2:.5e} GeV^4; Omega_DE = {om_de:.5f}; "
      f"rho_DE = {rho_de:.4e} eV^4 = ({rho_de**0.25*1e3:.4f} meV)^4")

# DP02
czp = (2 - 8) / (16 * math.pi**2)
ctot = czp + A["CJT_Vmin"]
l_cond = (rho_de / abs(A["CJT_Vmin"])) ** 0.25 * 1e3
l_tot = (rho_de / abs(ctot)) ** 0.25 * 1e3
rl1 = rust(r"\|rho_cond\| = rho_DE for Lambda = ([0-9.]+) meV")
rl2 = rust(r"\|zero-point \+ condensation\| = rho_DE for Lambda = ([0-9.]+) meV")
check("DP02", ctot < 0 and abs(l_cond / rl1 - 1) < 1e-3 and abs(l_tot / rl2 - 1) < 1e-3,
      f"zero-point {czp:.6e} + condensation {A['CJT_Vmin']:.6e} = {ctot:.6e} Lambda^4 < 0; |rho| = rho_DE at "
      f"Lambda = {l_cond:.4f} meV (condensation alone) and {l_tot:.4f} meV (total); Rust {rl1}, {rl2}")


# DP03: Gauss-Legendre on [0, 1] for Int_0^1 k^2 dk * 4 pi/(2 pi)^3 * k/2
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
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


gx, gw = gauss_legendre(20)
zp = sum(w * 0.5 * (0.5 * (x + 1)) ** 3 / 2 * 4 * math.pi / (2 * math.pi) ** 3 for x, w in zip(gx, gw))
check("DP03", abs(zp * 16 * math.pi**2 - 1) < 1e-12,
      f"Int_|k|<1 d^3k/(2 pi)^3 |k|/2 = {zp:.12e} = 1/(16 pi^2) x {zp*16*math.pi**2:.12f}")


# DP04: axion potential shape (Stage 3 closed forms, cutoff 1)
def loop4(m2):
    return 0.0 if m2 == 0 else (math.log1p(m2) + m2 - m2 * m2 * math.log1p(1 / m2)) / (8 * math.pi**2)


def i2t(m2):
    return math.log1p(1 / m2) - 1 / (1 + m2)


def v_th(d, m, th):
    a, b = d * d + m * m, 2 * d * m * math.cos(th)
    return -0.5 * (loop4(a + b) + loop4(a - b))


d, m = 0.2, 0.002
f2 = d * d * i2t(d * d) / (4 * math.pi**2)
ma2 = 4 * m * m * i2t(d * d + m * m) / i2t(d * d)
vmin = v_th(d, m, math.pi / 2)
dev = max(abs(v_th(d, m, math.pi / 2 + ps) - vmin - ma2 * f2 / 4 * (1 - math.cos(2 * ps))) / (ma2 * f2 / 2)
          for ps in [-math.pi / 2 + math.pi * k / 200 for k in range(201)])
check("DP04", dev < 1e-3, f"m/Delta = 0.01: max |V - (m_a^2 F^2/4)(1 - cos 2 psi)|/(m_a^2 F^2/2) = {dev:.3e}")

# DP05
need = math.sqrt(6 * om_de)
lam_min = 1 / A["CJT_F"]
check("DP05", abs(need - rust(r"sqrt\(6 Omega_DE\) = ([0-9.]+)")) < 1e-3 and abs(lam_min - rust(r"Lambda_UV >= ([0-9.]+) M_Pl")) < 1e-2,
      f"top of the potential (m_a^2 F^2/2 = rho_DE = 3 Omega_DE H0^2 M_Pl^2): (m_a/H0)(F/M_Pl) >= sqrt(6 Omega_DE) = {need:.4f}; "
      f"F = F_CJT Lambda_UV >= M_Pl needs Lambda_UV >= {lam_min:.2f} M_Pl (F_CJT = {A['CJT_F']:.5e})")

# DP06: Born transfer cross-section, xi = 0.5
M = rust(r"xi = 0\.5 \(largest scanned value allowed by N_eff, DM07\): M = ([0-9.e+-]+) GeV")
aeff = 0.15 * math.pi
lam_uv = M / A["HS_Delta"]
mz = A["HS_Mzeta"] * lam_uv
v = 1000 / 2.99792458e5
r = M * v / mz
sig = 8 * math.pi * aeff**2 / (M * M * v**4) * (math.log(1 + r * r) - r * r / (1 + r * r))
som = sig / M * HBARC**2 / GEV_IN_G
som_rust = rust(r"Born sigma_T/M at 1000 km/s = ([0-9.e+-]+) cm\^2/g")
check("DP06", som < 1.0 and abs(som / som_rust - 1) < 1e-3,
      f"M = {M:.4e} GeV, Lambda_UV = {lam_uv:.4e} GeV, M_zeta = {mz:.4e} GeV, sigma_T/M = {som:.4e} cm^2/g (Rust {som_rust:.4e}) < 1 cm^2/g")


# DP07
def gstar_s(t):
    steps = [(3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75)]
    gs, prev = 3.91, 3.91
    for tt, gv in steps:
        w = 0.5 * (1 + math.tanh(math.log(t / tt) / 0.25))
        gs += w * (gv - prev)
        prev = gv
    return gs


gd = 7 / 8 * 16 + 3 + 1
coef = 4 / 7 * (11 / 4) ** (4 / 3) * ((gd * 3.91 / gstar_s(1e4)) ** (1 / 3)) ** 4
dmax = NEFF_OBS + 2 * NEFF_ERR - NEFF_SM
ximax = (dmax / coef) ** 0.25
check("DP07", abs(coef - 1.263) < 2e-3 and abs(ximax - 0.690) < 2e-3,
      f"g_dark = {gd} (16 fermionic and 4 bosonic degrees of freedom), Delta N_eff = {coef:.4f} xi^4; bound {dmax:.3f}; xi <= {ximax:.4f}")

# DP08
gam = A["HS_msigma"] ** 3 / (32 * math.pi * A["HS_F"] ** 2)
check("DP08", abs(gam / A["HS_msigma"] - 0.682) < 2e-3,
      f"m_sigma = {A['HS_msigma']:.4f}, F = {A['HS_F']:.4f}: Gamma = {gam:.4f}, Gamma/m_sigma = {gam/A['HS_msigma']:.4f}")

# DP09
csm = (28 - 90) / (16 * math.pi**2)
c_all = csm + ctot
l_all = (rho_de / abs(c_all)) ** 0.25 * 1e3
over = abs(c_all) * (MPL * 1e9) ** 4 / rho_de
r_l = rust(r"\|rho\| = rho_DE at Lambda = ([0-9.]+) meV; a cutoff")
r_o = rust(r"overshoots by a factor ([0-9.e+-]+)")
check("DP09", c_all < 0 and abs(l_all / r_l - 1) < 1e-3 and abs(over / r_o - 1) < 1e-3,
      f"with the Standard Model (28 bosonic, 90 fermionic degrees of freedom): coefficient {c_all:.6e} Lambda^4 < 0; "
      f"|rho| = rho_DE at Lambda = {l_all:.4f} meV; a cutoff at M_Pl overshoots rho_DE by {over:.3e} (Rust {r_l}, {r_o:.3e})")

# DP10
lam_ax = rust(r"DM1 at m_a = 1e-5 eV, psi_i = 1: Lambda_UV = F/F_CJT = ([0-9.e+-]+) GeV")
over_ax = abs(ctot) * (lam_ax * 1e9) ** 4 / rho_de
over_qp = abs(ctot) * (lam_uv * 1e9) ** 4 / rho_de
check("DP10", over_ax > 1e100 and over_qp > 1e50,
      f"|rho_dark| / rho_DE = {over_ax:.3e} for Lambda_UV = {lam_ax:.4e} GeV (axion dark matter, m_a = 1e-5 eV) and "
      f"{over_qp:.3e} for Lambda_UV = {lam_uv:.4e} GeV (quasi-particle dark matter, xi = 0.5); the sign is negative in both")

OUT.append(f"# SUMMARY {NPASS} PASS, {NFAIL} FAIL")
with open(os.path.join(ROOT, "reports", "dmde_python.txt"), "w") as f:
    f.write("# dmde_check.py (Python, standard library) -- Stage 4 cross-check\n" + "\n".join(OUT) + "\n")
print("\n".join(OUT))
