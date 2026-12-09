#!/usr/bin/env python3
"""dmde_check.py -- PROJECT axion_composite, Stage 4 (dark matter and dark energy).

Independent Python check (standard library only) of the parts of the Rust program `dmde` that need no differential
equation: the vacuum-energy budget, the shape of the axion potential, the Planck-scale requirement of axion
quintessence, the self-interaction of quasi-particle dark matter, the dark-radiation bound and the width of the
amplitude mode.  The differential equations are checked independently in the Wolfram Language with the IDA
integrator (code/wolfram/dmde_check.wl).

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/dmde_python.txt)
  DP01  rho_DE from the cited cosmological parameters (with the radiation density Omega_r), and 3 H0^2 M_Pl^2 = rho_crit.
  DP02  zero-point coefficient (n_B - n_F)/(16 pi^2) with n_B = 2, n_F = 8, plus the CJT condensation energy of set A:
        negative; the cutoffs at which |rho| = rho_DE.
  DP03  the zero-point energy per bosonic degree of freedom with a three-momentum cutoff,
        Int d^3k/(2 pi)^3 |k|/2 = Lambda^4/(16 pi^2), by Gauss-Legendre quadrature.
  DP04  axion potential: for m/Delta = 0.01 the computed V(theta) equals (m_a^2 F^2/4)(1 - cos 2 psi) to 1e-3 of its
        height (closed-form loop function of Stage 3).
  DP05  axion quintessence needs (m_a/H0)(F/M_Pl) >= sqrt(6 Omega_DE) (top of the potential) and, with F = F_CJT
        Lambda_UV, Lambda_UV >= M_Pl/F_CJT when F >= M_Pl.
  DP06  quasi-particle dark matter at the benchmark xi_h = 0.5: Born transfer cross-section per mass at 1000 km/s below
        1 cm^2/g for the Yukawa potential of zeugon exchange between the vector charges, alpha_V = alpha_zeta QV^2
        (mass from the Rust report).
  DP07  dark radiation (revision 4): with xi_h = T_d/T fixed when the dark sector is uncondensed (g_d = 9) and the
        Standard Model has g_s = 106.75, Delta N_eff = (4/7)(9 x 10.75/106.75)^(4/3) xi_h^4 = 0.5012 xi_h^4, so
        xi_h <= 0.8691; the dark temperature at last scattering.
  DP08  amplitude-mode width Gamma = m_sigma^3/(32 pi F^2) and Gamma/m_sigma for HS, set A.
  DP09  the Standard Model counted as massless (n_B = 28, n_F = 90) added to the dark sector: the total coefficient, the
        cutoff at which |rho| = rho_DE, and the overshoot when the cutoff is the reduced Planck mass (as the Rust note).
  DP10  the dark-sector vacuum energy |rho| = 0.038054 Lambda_UV^4 at the cutoffs of the two benchmarks (axion
        misalignment at m_a = 1e-5 eV, psi_i = 1: Lambda_UV = F/F_CJT; quasi-particles at xi_h = 0.5) in units of rho_DE.
  (revision 4)
  DP11  the axion is lighter than twice the zeugon at every mass of the scan 1e-24 eV ... 100 eV (psi_i = 1, set A
        ratios), with F from this program's own relic formula (second language for DD-ZEUGHEAVY).
  DP12  over the computed range: the cutoff Lambda_UV, m_mho/Lambda_UV and the overshoot |rho_vac|/rho_DE of the axion
        scenario at 2e-20, 1e-5, 1 and 100 eV, and of the quasi-particle scenario at xi_h = 0.8691, 0.5 and 0.3; the bare
        mass and the zeugon mass at m_a = 1e-5 eV.
  DP13  the smallest initial angle that keeps F below the reduced Planck mass at the Lyman-alpha bound.
  DP14  free-gas thermodynamics of the condensed dark sector (Simpson quadrature and a numerical derivative, an
        independent method) and e^x K_2(x), against the sample values printed by Rust.
  DP15  (revision 8) the annihilation coefficient c_ann of <sigma v> = c_ann/M^2, the threshold (s-wave) value of the
        tree-level annihilation of a quasi-particle and its own antiparticle, from the closed forms
          c_tt = g^4 (1 - r)^{3/2} (QV^2 + QA^2)^2/(4 pi (2 - r)^2),
          c_tl = 2 g^4 (1 - r)^{5/2} QV^2 QA^2/(pi r (2 - r)^2),   c_za = g^2 y^2 QV^2 (4 - r)/(32 pi),
        r = M_zeta^2/M^2, g = M_zeta/F, y = M/F, QV = 3/2, QA = 1/2, for the HS and CJT ratios of set A, against the Rust
        note; multiplicity: <sigma v> at the benchmark mass in cm^3/s and its ratio to the calibration value
        2.2e-26 cm^3/s; the calibration value Omega h^2 = 0.1092 from the cited fit.
  DP16  the free-particle g_* (top quark, W, Z, Higgs boson) at the oscillation temperature for m_a = 1e-5 eV and the
        change of the required F.
  DP17  the largest F/Lambda_UV of a constant pair amplitude (grid and parabola) and the axion masses that dark energy
        needs with a sub-Planckian cutoff.
  DP18  heavy quasi-particles in the axion scenario: at the starting point x0_min found by Rust, annihilation is
        negligible and 4 M Y_eq(x0_min) s0/rho_crit = 0.120 (a semi-analytic check of the CVODE result).
  DP19  the dark-sector temperature at freeze-out: from the Rust values of M and x_f, the separate conservation of the
        two entropies (g_ds T_d^3/(g_s T^3) = 9 xi_h^3/106.75) gives T_d/T, compared with the Rust values.
CITED INPUTS added in revision 4: z_* = 1089.9 (Planck 2018 VI, Table 2); m_t = 172.60, m_W = 80.3625, m_Z = 91.1879,
m_H = 125.13 GeV (Particle Data Group, pdgLive, 2026 release); the fit 1e27 <sigma v> Omega h^2 = 2.0 + 0.3 log10(1e27
<sigma v>) of Steigman, Dasgupta and Beacom, Phys. Rev. D 86, 023506 (2012), Eq. (25).
NAMES (program -> symbols of the dark-matter document): th -> theta = pi/2 - theta_ax, the shifted variable;
ps -> psi = theta_ax = pi/2 - theta, the axion phase measured from the vacuum; d, m -> Delta and m_mho in units of the
cutoff; ma2, f2 -> m_ax^2 and F^2 in units of the cutoff; i2t(x) -> 16 pi^2 I_2(x), with I_2 the cutoff integral of
Section 5 of the document.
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
      f"rho_crit = {rhoc:.5e} GeV^4, 3 H0^2 M_Pl^2 = {3*H0**2*MPL**2:.5e} GeV^4; Omega_r = {om_r:.5e} "
      f"(Omega_r h^2 = {om_r*H*H:.4e}, photons and N_eff = 3.044 neutrinos); Omega_DE = {om_de:.5f}; "
      f"rho_DE = {rho_de:.4e} eV^4 = ({rho_de**0.25*1e3:.4f} meV)^4")

# DP02
czp = (2 - 8) / (16 * math.pi**2)
ctot = czp + A["CJT_Vmin"]
l_cond = (rho_de / abs(A["CJT_Vmin"])) ** 0.25 * 1e3
l_tot = (rho_de / abs(ctot)) ** 0.25 * 1e3
rl1 = rust(r"\|rho_cond\| = rho_DE for Lambda = ([0-9.]+) meV")
rl2 = rust(r"\|zero-point \+ condensation\| = rho_DE for Lambda = ([0-9.]+) meV")
rat_cz = abs(A["CJT_Vmin"]) / abs(czp)          # size of the condensation relative to the zero-point energy
rrat = rust(r"\|condensation\|/\|zero-point\| = ([0-9.e+-]+)")
check("DP02", ctot < 0 and abs(l_cond / rl1 - 1) < 1e-3 and abs(l_tot / rl2 - 1) < 1e-3 and abs(rat_cz / rrat - 1) < 1e-3,
      f"zero-point {czp:.6e} + condensation {A['CJT_Vmin']:.6e} = {ctot:.6e} Lambda^4 < 0; |rho| = rho_DE at "
      f"Lambda = {l_cond:.4f} meV (condensation alone) and {l_tot:.4f} meV (total); Rust {rl1}, {rl2}; "
      f"|condensation|/|zero-point| = {rat_cz:.4e}, one part in {1 / rat_cz:.0f} (Rust {rrat:.4e})")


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
dev = max(abs(v_th(d, m, math.pi / 2 - ps) - vmin - ma2 * f2 / 4 * (1 - math.cos(2 * ps))) / (ma2 * f2 / 2)
          for ps in [-math.pi / 2 + math.pi * k / 200 for k in range(201)])
check("DP04", dev < 1e-3, f"m/Delta = 0.01: max |V - (m_a^2 F^2/4)(1 - cos 2 psi)|/(m_a^2 F^2/2) = {dev:.3e}")

# DP05
need = math.sqrt(6 * om_de)
lam_min = 1 / A["CJT_F"]
check("DP05", abs(need - rust(r"sqrt\(6 Omega_DE\) = ([0-9.]+)")) < 1e-3 and abs(lam_min - rust(r"Lambda_UV >= ([0-9.]+) M_Pl")) < 1e-2,
      f"top of the potential (m_a^2 F^2/2 = rho_DE = 3 Omega_DE H0^2 M_Pl^2): (m_a/H0)(F/M_Pl) >= sqrt(6 Omega_DE) = {need:.4f}; "
      f"F = F_CJT Lambda_UV >= M_Pl needs Lambda_UV >= {lam_min:.2f} M_Pl (F_CJT = {A['CJT_F']:.5e})")

# DP06: Born transfer cross-section, xi = 0.5, for zeugon exchange between the vector charges QV = 3/2
M = rust(r"xi_h = 0\.5 \(benchmark\): M = ([0-9.e+-]+) GeV")
QV, QA = 1.5, 0.5
alpha_zeta = (A["HS_Mzeta"] / A["HS_F"]) ** 2 / (4 * math.pi)
alpha_v = alpha_zeta * QV**2
lam_uv = M / A["HS_Delta"]
mz = A["HS_Mzeta"] * lam_uv
v = 1000 / 2.99792458e5
r = M * v / mz
sig = 8 * math.pi * alpha_v**2 / (M * M * v**4) * (math.log(1 + r * r) - r * r / (1 + r * r))
som = sig / M * HBARC**2 / GEV_IN_G
som_rust = rust(r"Born sigma_T/M at 1000 km/s = ([0-9.e+-]+) cm\^2/g")
check("DP06", som < 1.0 and abs(som / som_rust - 1) < 1e-3,
      f"M = {M:.4e} GeV, Lambda_UV = {lam_uv:.4e} GeV, M_zeta = {mz:.4e} GeV, alpha_V = alpha_zeta QV^2 = {alpha_v:.6f}, "
      f"sigma_T/M = {som:.4e} cm^2/g (Rust {som_rust:.4e}) < 1 cm^2/g")


# DP07 (revision 4)
STEPS = [(3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75)]


def gstar_both(t):
    """(g, g_s) of the Standard Model: cited plateaus joined by tanh steps of width 0.25 in ln T (the step model)."""
    g, gs, prev = 3.36, 3.91, (3.36, 3.91)
    for tt, gv in STEPS:
        w = 0.5 * (1 + math.tanh(math.log(t / tt) / 0.25))
        g += w * (gv - prev[0])
        gs += w * (gv - prev[1])
        prev = (gv, gv)
    return g, gs


def gstar_s(t):
    return gstar_both(t)[1]


G_DARK_HOT, G_SM_HOT, G_SM_NUDEC = 9.0, 106.75, 10.75
c9 = 4 / 7 * (G_DARK_HOT * G_SM_NUDEC / G_SM_HOT) ** (4 / 3)
dmax = NEFF_OBS + 2 * NEFF_ERR - NEFF_SM
ximax = (dmax / c9) ** 0.25
Z_STAR = 1089.9
td_rec = (G_DARK_HOT * G_SM_NUDEC / G_SM_HOT) ** (1 / 3) * (4 / 11) ** (1 / 3) * T0 * (1 + Z_STAR) * 1e9  # eV per xi_h
r_c9 = rust(r"\(4/7\) \(9 x 10\.75/106\.75\)\^\(4/3\) xi_h\^4 = ([0-9.]+) xi_h\^4")
r_xm = rust(r"exceeds the Standard Model value 3\.044 by [0-9.]+, so xi_h <= ([0-9.]+);")
r_tr = rust(r"at last scattering \(z = 1089\.9\) is ([0-9.e+-]+) xi_h eV")
check("DP07", abs(c9 - r_c9) < 1e-4 and abs(ximax - r_xm) < 1e-4 and abs(td_rec / r_tr - 1) < 1e-4 and c9 > dmax,
      f"g_d = 9 at the hot epoch: Delta N_eff = {c9:.5f} xi_h^4 (Rust {r_c9}); bound {dmax:.3f}; xi_h <= {ximax:.5f} "
      f"(Rust {r_xm}); xi_h = 1 excluded; T_d at last scattering = {td_rec:.5e} xi_h eV (Rust {r_tr:.5e})")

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
check("DP10", over_ax > 1e100 and over_qp > 1e50 and abs(lam_uv / rust(r"Lambda_UV = M/Delta_HS = ([0-9.e+-]+) GeV") - 1) < 1e-3,
      f"|rho_dark| / rho_DE = {over_ax:.3e} for Lambda_UV = {lam_ax:.4e} GeV (axion dark matter, m_a = 1e-5 eV) and "
      f"{over_qp:.3e} for Lambda_UV = {lam_uv:.4e} GeV (quasi-particle dark matter, xi_h = 0.5); the sign is negative in both")


# ======================================================================== revision 4
MPL_ = MPL
S0 = 2891.2 * HBARC**3
RHOC_H2_ = RHOC_H2
G54 = math.gamma(1.25)


def t_osc(ma):
    t = math.sqrt(ma * MPL_)
    for _ in range(60):
        g, _ = gstar_both(t)
        t = math.sqrt(ma * MPL_ / math.sqrt(math.pi**2 * g / 90))
    return t


def omega_mis(ma, f, c):
    """Omega h^2 of misalignment axions: n/s = F^2 C m^(-1/2) (2H)^(3/2)/s, evaluated at T_osc (H = m)."""
    g, gs = gstar_both(t_osc(ma))
    a = 2 * math.sqrt(math.pi**2 * g / 90)
    nos = f * f * c * ma**-0.5 * MPL_**-1.5 * a**1.5 / (2 * math.pi**2 / 45 * gs)
    return ma * nos * S0 / RHOC_H2_


C1 = rust(r"DM1 psi_i = 1\.00: C = ([0-9.e+-]+),")
FCJT, MAOM, MZCJT = A["CJT_F"], A["CJT_ma_over_m"], A["CJT_Mzeta"]


def f_req(ma_ev, c=None):
    return math.sqrt(0.120 / omega_mis(ma_ev * 1e-9, 1.0, C1 if c is None else c))


# DP11: m_a < 2 M_zeta on the whole scan
worst = 0.0
for k in range(121):
    ma_ev = 10 ** (-24 + 26 * k / 120)
    lam = f_req(ma_ev) / FCJT
    worst = max(worst, ma_ev * 1e-9 / (2 * MZCJT * lam))
check("DP11", worst < 1e-10,
      f"axion scan 1e-24 eV ... 100 eV (psi_i = 1, M_zeta = {MZCJT:.5f} Lambda_UV, Lambda_UV = F/F_CJT): the largest "
      f"m_a/(2 M_zeta) is {worst:.3e}, so the axion cannot decay into two zeugons")

# DP12: ranges
lam_of = lambda m: f_req(m) / FCJT
rat_of = lambda m: m * 1e-9 / MAOM / lam_of(m)
masses = [2e-20, 1e-5, 1.0, 100.0]
lams = [lam_of(m) for m in masses]
rats = [rat_of(m) for m in masses]
r_lams = [float(x) for x in re.search(r"Lambda_UV = ([0-9.e+-]+) GeV at 2e-20 eV, ([0-9.e+-]+) GeV at 1e-5 eV, ([0-9.e+-]+) GeV at 1 eV, ([0-9.e+-]+) GeV at 100 eV", REP).groups()]
r_rats = [float(x) for x in re.search(r"m_mho/Lambda_UV = ([0-9.e+-]+) \(2e-20 eV\), ([0-9.e+-]+) \(1e-5 eV\), ([0-9.e+-]+) \(1 eV\), ([0-9.e+-]+) \(100 eV\)", REP).groups()]
cvac = abs(ctot)
ovs = [cvac * (l * 1e9) ** 4 / rho_de for l in lams]
m_qp = [float(x) for x in re.search(r"Omega h\^2 = 0\.120 for M = ([0-9.e+-]+), ([0-9.e+-]+), ([0-9.e+-]+), ([0-9.e+-]+), ([0-9.e+-]+) GeV at xi_h", REP).groups()]
lam_qp = [m / A["HS_Delta"] for m in (m_qp[1], m_qp[3], m_qp[4])]
ov_qp = [cvac * (l * 1e9) ** 4 / rho_de for l in lam_qp]
r_range = [float(x) for x in re.search(r"range ([0-9.e+-]+) to ([0-9.e+-]+)", REP).groups()]
# bare mass and zeugon mass at the reference axion mass 1e-5 eV (m_mho = m_a/(m_a/m_mho), M_zeta = (M_zeta/Lambda) Lambda_UV)
mmho_ref = 1e-5 / MAOM
mz_ref = MZCJT * lams[1]
r_mm = [float(x) for x in re.search(r"at 1e-5 eV m_mho = ([0-9.e+-]+) eV and M_zeta = ([0-9.e+-]+) GeV", REP).groups()]
ok12 = all(abs(a / b - 1) < 2e-4 for a, b in zip(lams, r_lams)) and all(abs(a / b - 1) < 2e-3 for a, b in zip(rats, r_rats)) \
    and abs(ov_qp[0] / r_range[0] - 1) < 5e-3 and abs(ovs[0] / r_range[1] - 1) < 5e-3 \
    and abs(mmho_ref / r_mm[0] - 1) < 2e-4 and abs(mz_ref / r_mm[1] - 1) < 2e-4
check("DP12", ok12,
      f"axion (psi_i = 1): Lambda_UV = {lams[0]:.4e}, {lams[1]:.4e}, {lams[2]:.4e}, {lams[3]:.4e} GeV at 2e-20, 1e-5, 1, 100 eV; "
      f"m_mho/Lambda_UV = {rats[0]:.3e}, {rats[1]:.3e}, {rats[2]:.3e}, {rats[3]:.3e}; |rho_vac|/rho_DE = {ovs[0]:.3e}, {ovs[1]:.3e}, "
      f"{ovs[2]:.3e}, {ovs[3]:.3e}; quasi-particles (HS, xi_h = 0.8691, 0.5, 0.3): Lambda_UV = {lam_qp[0]:.4e}, {lam_qp[1]:.4e}, "
      f"{lam_qp[2]:.4e} GeV, overshoot {ov_qp[0]:.3e}, {ov_qp[1]:.3e}, {ov_qp[2]:.3e}; range {ov_qp[0]:.2e} to {ovs[0]:.2e} (Rust {r_range[0]:.2e} to {r_range[1]:.2e}); "
      f"at 1e-5 eV m_mho = {mmho_ref:.4e} eV and M_zeta = {mz_ref:.4e} GeV (Rust {r_mm[0]:.4e}, {r_mm[1]:.4e})")

# DP13: smallest initial angle at the Lyman-alpha bound
ch1 = G54**2 * math.sqrt(2) / math.pi
psi_min = f_req(2e-20, ch1) / MPL_
r_psi = rust(r"so F < M_Pl needs psi_i > ([0-9.e+-]+);")
check("DP13", abs(psi_min / r_psi - 1) < 2e-4,
      f"harmonic C = psi_i^2 Gamma(5/4)^2 sqrt(2)/pi: at 2e-20 eV F = {f_req(2e-20, ch1):.4e} GeV/psi_i, so F < M_Pl needs psi_i > {psi_min:.5e} (Rust {r_psi})")


# DP14: free-gas thermodynamics by Simpson's rule
def simpson(f, a, b, n=4000):
    h = (b - a) / n
    acc = f(a) + f(b)
    for i in range(1, n):
        acc += (4 if i % 2 else 2) * f(a + i * h)
    return acc * h / 3


def free_dof_py(r, fermion):
    sg = 1.0 if fermion else -1.0
    ymax = math.sqrt(140 * r + 4900)

    def occ(e):
        ex = math.exp(-e)
        return ex / (1 + sg * ex)

    def frho(y):
        if y == 0.0:
            return 0.0
        e = math.sqrt(y * y + r * r)
        return y * y * e * occ(e)

    def fs(y):
        if y == 0.0:
            return 0.0
        e = math.sqrt(y * y + r * r)
        return (y * y * e + y**4 / (3 * e)) * occ(e)

    return 15 / math.pi**4 * simpson(frho, 0.0, ymax), 45 / (4 * math.pi**4) * simpson(fs, 0.0, ymax)


def dark_py(x, mu_z, mu_s, n_amp=1.0):
    q, z, a_ = free_dof_py(x, True), free_dof_py(mu_z * x, False), free_dof_py(mu_s * x, False)
    return 8 * q[1] + 3 * z[1] + n_amp * a_[1] + 1, 8 * q[0] + 3 * z[0] + n_amp * a_[0] + 1


MU_Z, MU_S = A["HS_Mzeta"] / A["HS_Delta"], A["HS_msigma"] / A["HS_Delta"]
worst14 = 0.0
lines14 = []
for x in (1.0, 3.0, 10.0, 30.0):
    gs, gr = dark_py(x, MU_Z, MU_S)
    eps = 1e-4
    dg = -(dark_py(x * (1 + eps), MU_Z, MU_S)[0] - dark_py(x * (1 - eps), MU_Z, MU_S)[0]) / (math.log1p(eps) - math.log1p(-eps))
    m = re.search(r"x = " + f"{x:g}" + r": g_ds = ([0-9.e+-]+), g_drho = ([0-9.e+-]+), dg_ds/dlnT_d = ([0-9.e+-]+),", REP)
    rg, rr_, rd = (float(v) for v in m.groups())
    worst14 = max(worst14, abs(gs / rg - 1), abs(gr / rr_ - 1), abs(dg / rd - 1))
    lines14.append(f"x = {x:g}: g_ds = {gs:.8e}, g_drho = {gr:.8e}, dg/dlnT_d = {dg:.6e}")


def k2s_py(x):
    tmax = math.acosh(1 + 80 / x)
    return simpson(lambda t: math.exp(-x * (math.cosh(t) - 1)) * math.cosh(2 * t), 0.0, tmax, 2000)


k2r = [float(v) for v in re.search(r"x = 3: ([0-9.e+-]+); x = 20: ([0-9.e+-]+); x = 100: ([0-9.e+-]+)", REP).groups()]
k2p = [k2s_py(x) for x in (3.0, 20.0, 100.0)]
asym20 = math.sqrt(math.pi / 40) * (1 + 15 / 160 + 105 / (128 * 400) - 315 / (1024 * 8000))
worst14 = max([worst14] + [abs(a / b - 1) for a, b in zip(k2p, k2r)])
check("DP14", worst14 < 1e-6,
      "Simpson quadrature and a numerical derivative against the Gauss-Legendre values and analytic derivative of Rust: "
      + "; ".join(lines14) + f"; e^x K_2(x) = {k2p[0]:.10e}, {k2p[1]:.10e}, {k2p[2]:.10e} at x = 3, 20, 100 (asymptotic series at 20: "
      f"{asym20:.6e}); largest relative difference {worst14:.2e}")

# DP15: the annihilation coefficient (closed forms), multiplicity and calibration
def c_ann_parts(m, mzeta, f):
    """(c_tt, c_tl, c_za, c_ann) of <sigma v> = c_ann/M^2 at threshold, tree level (closed forms of the docstring)."""
    rr, g, y = (mzeta / m) ** 2, mzeta / f, m / f
    tt = g**4 * (1 - rr) ** 1.5 * (QV**2 + QA**2) ** 2 / (4 * math.pi * (2 - rr) ** 2)
    tl = 2 * g**4 * (1 - rr) ** 2.5 * QV**2 * QA**2 / (math.pi * rr * (2 - rr) ** 2)
    za = g**2 * y**2 * QV**2 * (4 - rr) / (32 * math.pi)
    return tt, tl, za, tt + tl + za


ann_hs = c_ann_parts(A["HS_Delta"], A["HS_Mzeta"], A["HS_F"])
ann_cjt = c_ann_parts(A["CJT_Sigma0"], A["CJT_Mzeta"], A["CJT_F"])
r_ann = [float(x) for x in re.search(r"c_tt = ([0-9.]+), c_tl = ([0-9.]+), c_za = ([0-9.]+), c_ann = ([0-9.]+) \(fraction "
                                     r"into zeta zeta ([0-9.]+);", REP).groups()]
r_ann_cjt = rust(r"CJT \(M = Sigma\(0\)\) r = [0-9.]+, g = [0-9.]+, y = [0-9.]+: c_ann = ([0-9.]+)")
ok_ann = all(abs(a - b) <= 5e-7 for a, b in zip(list(ann_hs) + [(ann_hs[0] + ann_hs[1]) / ann_hs[3]], r_ann)) \
    and abs(ann_cjt[3] - r_ann_cjt) <= 5e-7
mb = rust(r"xi_h = 0\.5 \(benchmark\): M = ([0-9.e+-]+) GeV")
sv_cm3s = ann_hs[3] / mb**2 * HBARC**2 * 2.99792458e10
r_sv = rust(r"<sigma v> = ([0-9.e+-]+) cm\^3/s give Omega")
om_sdb = (2.0 + 0.3 * math.log10(22.0)) / 22.0
r_cal = rust(r"gives Omega h\^2 = ([0-9.]+); the fit of Steigman")
check("DP15", ok_ann and abs(sv_cm3s / r_sv - 1) < 1e-3 and abs(om_sdb - 0.1092) < 1e-4 and abs(r_cal / om_sdb - 1) < 0.03,
      f"c_ann (HS) = {ann_hs[0]:.7f} + {ann_hs[1]:.7f} + {ann_hs[2]:.7f} = {ann_hs[3]:.7f}, fraction into zeta zeta "
      f"{(ann_hs[0] + ann_hs[1]) / ann_hs[3]:.7f} (Rust {', '.join(f'{x:.6f}' for x in r_ann)}); c_ann (CJT) = {ann_cjt[3]:.7f} "
      f"(Rust {r_ann_cjt:.6f}); <sigma v> = c_ann/M^2 = {sv_cm3s:.4e} cm^3/s at M = {mb:.5e} GeV (Rust {r_sv:.4e}), "
      f"{sv_cm3s/2.2e-26:.3f} times 2.2e-26; "
      f"four two-state species each need about the cross-section of one self-conjugate species for a quarter of the density; "
      f"the fit gives Omega h^2 = {om_sdb:.4f} for 2.2e-26 cm^3/s, Rust's calibration {r_cal}")

# DP16: free-particle g_* at T_osc
MASSES = [(172.60, 12.0, True), (80.3625, 6.0, False), (91.1879, 3.0, False), (125.13, 1.0, False)]
tq = t_osc(1e-14)
g_st, gs_st = gstar_both(tq)
g_fr, gs_fr = 106.75, 106.75
for mm, n, ferm in MASSES:
    r0 = free_dof_py(0.0, ferm)
    r1 = free_dof_py(mm / tq, ferm)
    g_fr -= n * (r0[0] - r1[0])
    gs_fr -= n * (r0[1] - r1[1])
shift = math.sqrt((gs_fr / g_fr**0.75) / (gs_st / g_st**0.75)) - 1
r_shift = rust(r"the required F changes by ([0-9.e+-]+) per cent")
check("DP16", abs(100 * shift - r_shift) < 2e-3,
      f"T_osc = {tq:.3f} GeV: step model g = {g_st:.3f}; free particles g = {g_fr:.3f}, g_s = {gs_fr:.3f}; F changes by {100*shift:.3f} per cent (Rust {r_shift})")

# DP17: the largest F/Lambda_UV of a constant pair amplitude
fpair = lambda d_: d_ * math.sqrt(i2t(d_ * d_)) / (2 * math.pi)
grid = [0.01 + 4.99 * k / 20000 for k in range(20001)]
kbest = max(range(1, 20000), key=lambda k: fpair(grid[k]))
x1, x2, x3 = grid[kbest - 1], grid[kbest], grid[kbest + 1]
y1, y2, y3 = fpair(x1), fpair(x2), fpair(x3)
dstar = x2 - 0.5 * ((x2 - x1)**2 * (y2 - y3) - (x2 - x3)**2 * (y2 - y1)) / ((x2 - x1) * (y2 - y3) - (x2 - x3) * (y2 - y1))
fmax = fpair(dstar)
need = math.sqrt(6 * om_de)
r_f = rust(r"is largest, ([0-9.]+), at Delta")
r_h = rust(r"needs m_a >= ([0-9.]+) H0 \(")
check("DP17", abs(fmax - r_f) < 1e-5 and abs(need / fmax - r_h) < 1e-2,
      f"F/Lambda_UV = Delta sqrt(I2til(Delta^2))/(2 pi) is largest, {fmax:.6f}, at Delta = {dstar:.5f}; dark energy with Lambda_UV <= M_Pl "
      f"needs m_a >= {need/fmax:.3f} H0 (set A: {need/A['CJT_F']:.3f} H0); Rust {r_f}, {r_h}")

# DP18: heavy quasi-particles at the starting point found by Rust
m_heavy = rust(r"M = Sigma\(0\) Lambda_UV = ([0-9.e+-]+) GeV")
x0m = rust(r"only for x0 >= ([0-9.]+) ")
mu_zc = A["CJT_Mzeta"] / A["CJT_Sigma0"]
gds0, _ = dark_py(x0m, mu_zc, 2.0)
td0 = m_heavy / x0m
ratio = G_DARK_HOT / G_SM_HOT  # xi_h = 1
t_sm = (gds0 * td0**3 / ratio / gstar_s(1e12)) ** (1 / 3)
s_sm = 2 * math.pi**2 / 45 * gstar_s(t_sm) * t_sm**3
lnneq = math.log(2 / (2 * math.pi**2)) + 2 * math.log(m_heavy) + math.log(td0) + math.log(k2s_py(x0m)) - x0m
om18 = 4 * m_heavy * math.exp(lnneq) / s_sm * S0 / RHOC_H2_
check("DP18", abs(om18 / 0.120 - 1) < 0.02,
      f"M = {m_heavy:.4e} GeV, start at x0 = {x0m} (T_d = {td0:.4e} GeV, T = {t_sm:.4e} GeV, g_ds = {gds0:.4f}): without "
      f"annihilation 4 M Y_eq s0/rho_crit = {om18:.4f}, against 0.120 from the CVODE solution")


# DP19: T_d/T at freeze-out from the entropy relation
m13 = re.search(r"T_d/T = ([0-9.]+), ([0-9.]+), ([0-9.]+), ([0-9.]+), ([0-9.]+) \(x_f = ([0-9.]+), ([0-9.]+), ([0-9.]+), ([0-9.]+), ([0-9.]+)\)", REP)
r_ratio = [float(v) for v in m13.groups()[:5]]
r_xf = [float(v) for v in m13.groups()[5:]]
xis19 = [1.0, ximax, 0.7, 0.5, 0.3]
worst19, parts19 = 0.0, []
for xi, mm, xf, rr in zip(xis19, m_qp, r_xf, r_ratio):
    td = mm / xf
    gds_f = dark_py(xf, MU_Z, MU_S)[0]
    t = td / xi
    for _ in range(200):  # g_s(T) T^3 = g_ds T_d^3 x 106.75/(9 xi^3), fixed point
        t = (gds_f * td**3 * G_SM_HOT / (G_DARK_HOT * xi**3) / gstar_s(t)) ** (1 / 3)
    worst19 = max(worst19, abs(td / t / rr - 1))
    parts19.append(f"xi_h = {xi:.4g}: g_ds(x_f) = {gds_f:.4f}, T_d/T = {td/t:.4f} (Rust {rr})")
check("DP19", worst19 < 2e-3,
      "from M and x_f of Rust and g_ds T_d^3/(g_s T^3) = 9 xi_h^3/106.75: " + "; ".join(parts19) +
      f"; largest relative difference {worst19:.1e}")

OUT.append(f"# SUMMARY {NPASS} PASS, {NFAIL} FAIL")
with open(os.path.join(ROOT, "reports", "dmde_python.txt"), "w") as f:
    f.write("# dmde_check.py (Python, standard library) -- Stage 4 cross-check\n" + "\n".join(OUT) + "\n")
print("\n".join(OUT))
