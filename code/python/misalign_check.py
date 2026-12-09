#!/usr/bin/env python3
"""misalign_check.py -- PROJECT axion_composite: the axion as dark matter through misalignment.

Independent Python check (standard library only, no differential equation is integrated) of the Rust program
`misalign`.  The differential equations themselves are checked in the Wolfram Language with the IDA integrator
(code/wolfram/misalign_check.wl); this program checks what follows from exact formulas.

PHYSICS: the homogeneous axion field a_ax = F psi has the potential V = (m_ax^2 F^2/4)(1 - cos 2 psi); with
tau = m_ax t the field equation is psi'' + (k/tau) psi' + (1/2) sin 2 psi = 0, k = 3/2 in the radiation era and k = 2 in
the matter era (a_sf^3 proportional to tau^k).  E_ax = psi'^2/2 + sin^2(psi)/2 and P_ax = psi'^2/2 - sin^2(psi)/2 in
units of m_ax^2 F^2.

CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/misalign_python.txt)
  MY01  series near tau = 0, with exact fractions: the recursion c_j = -c_(j-1)/(2j(2j - 1 + k)) of the linearized
        equation gives -1/5, 1/90, -1/3510 (k = 3/2), equal to the power series of Gamma(5/4)(tau/2)^(-1/4) J_(1/4)(tau),
        and -1/6, 1/120 (k = 2), equal to that of sin(tau)/tau; for the full equation the coefficients
        -sin(2psi_i)/(4(1+k)) and sin(4psi_i)/(8(1+k)(12+4k)) leave a residual of order tau^4.
  MY02  the late-time constants of the exact solutions: tau^(3/2)<E_ax> -> psi_i^2 Gamma(5/4)^2 sqrt(2)/pi from the
        amplitude Gamma(5/4) 2^(1/4) sqrt(2/pi) of the Bessel solution (radiation era), tau^2 <E_ax> -> psi_i^2/2 for
        sin(tau)/tau (matter era); both agree with the Rust windows for psi_i = 1e-4.
  MY03  anharmonic oscillation in V = sin^2(psi)/2 (the potential is a pendulum in the angle 2 psi), exact through the
        complete elliptic integrals K and E (arithmetic-geometric mean, and a separate quadrature): angular frequency
        omega = pi/(2 K(sin A)), cycle-averaged equation of state <w> = <psi'^2>/E_ax - 1 and number per energy
        n/E_ax = I_act/(2 pi E_ax), I_act = 4[E - (1 - kk^2) K] with the modulus kk = sin A; the leading terms
        -A^2/8, 1 - A^2/4 and 1 + A^2/8 hold to 1e-3 at A = 0.01; at the amplitude of the last Rust window <w>
        agrees with Rust to 2 per cent, and omega does too once the Hubble shift (3/32)/tau^2 of the zero spacing
        (McMahon's expansion of the zeros of J_(1/4): spacing pi(1 - (3/32)/tau^2)) is added, averaged over the window
        as (3/32)/(z_a z_b).
  MY04  relic density: T_osc and the decay constant F for Omega_c h^2 = 0.120 at the 121 masses of the Rust scan,
        with C_N from the Rust windows, agree with the Rust file relic.csv; F decreases with m_ax and stays below the
        reduced Planck mass for psi_i = 0.3, 1 and 1.5 at the Lyman-alpha bound 2e-20 eV itself (which is not a mass
        of the scan) and at every scanned mass above it, up to 100 eV; the largest F/M_Pl is printed with the place
        where it occurs, and the largest over the scanned masses alone.
  MY05  matter-radiation equality and T_osc at the Lyman-alpha bound agree with Rust (MS07).
  MY06  self-interaction: lambda_4 = -4 m_ax^2/F^2 from the exact Taylor coefficient of 1 - cos 2x, whose odd
        coefficients (x, x^3, x^5) are exactly 0, so the potential has no cubic term; for slow axions,
        a = (B e^(-i m t) + c.c.)/sqrt(2 m) with the number density n = |B|^2, the average of a^4 over one
        oscillation is (3/2) n^2/m^2 (the term C(4,2) |B|^4 of the binomial expansion, also by Simpson quadrature),
        so the average quartic energy density (lambda_4/24) <a^4> = lambda_4 n^2/(16 m^2) is negative: the axions
        attract each other; sigma/m_ax = m_ax/(8 pi F^4) in cm^2/g agrees with relic.csv to 1e-11 (the file keeps 13
        significant digits and sigma is proportional to F^-4) and stays below 1e-30 cm^2/g for 2e-20 eV <= m_ax <=
        100 eV, more than 50 orders of magnitude below the bound 1 cm^2/g.
  MY07  decay kinematics: m_ax/(2M) and m_ax/(2 M_zeta) (set A, Lambda_UV = F/F_CJT) stay below 1e-15 and agree with
        Rust (MS11); the axion mass is below the thresholds 2M and 2 M_zeta of a decay into two quasi-particles or two
        zeugons by a factor of at least 5e18.
  MY08  matter era: the window average of tau^2 E_ax of sin(tau)/tau over the Rust window (Simpson quadrature with the
        exact derivative) agrees with the Rust value for psi_i = 1e-4.
  MY09  the table of decay constants of the explanation and its worked example: T_osc, g_*, g_*s and F for psi_i = 0.3,
        1, 1.5 at m_ax = 2e-20, 1e-5, 1 and 100 eV agree with the Rust line MS08 to its printed precision; for
        m_ax = 1e-5 eV and psi_i = 1 the intermediate numbers n_ax/F^2 = 2^(3/2) m_ax C_N, s(T_osc), s_0/(rho_crit/h^2)
        and Omega h^2/F^2 are printed; between 1 and 100 eV (g_* constant) F falls by the factor 100^(-1/4).
  MY10  onset: the first zero of J_(1/4), from its power series and bisection, agrees with the Rust value and with the
        first passage tau_1 of the integrated field at psi_i = 1e-4; H/m_ax = 1/(2 tau_1) there; the Rust values of
        tau_1 grow with psi_i; the force (1/2) sin 2psi at psi = 1.5 is (1/2) sin 3, against 1.5 for the parabola.
  MY11  the power series of the virial remainder r_vir = psi sin(2 psi)/4 - sin^2(psi)/2, with exact fractions from the
        Taylor series of sin and cos: -psi^4/6 + 2 psi^6/45 - psi^8/210 (the psi^2 terms cancel), equal to the function
        itself at small psi; with <cos^4> = 3/8 and <E_ax> = A^2/2 it gives the leading <w> = -A^2/8 exactly.
  MY12  the cited cosmological inputs: Omega_c = Omega_c h^2/h^2 and Omega_c/Omega_m (the share of the matter that is
        not made of atoms); after the annihilation of electrons and positrons, for photons and three species of
        neutrinos that decouple instantly, g_* = 2 + (7/8) 6 (4/11)^(4/3) and g_*s = 2 + (7/8) 6 (4/11) = 43/11 (exact
        fraction), against the cited 3.36 and 3.91, and (2 pi^2/45)(43/11) T0^3 against the cited s0; with
        N_eff = 3.044, g_* = 2 + (7/8) 2 N_eff (4/11)^(4/3); the decay constants of MY04 at the Lyman-alpha bound and
        the scanned masses above it, recomputed with this g_* below the first step of g_*, are lower, and the largest
        relative change agrees with Rust (MS13).
INPUTS: reports/misalign_rust.txt, data/misalign/windows.csv, data/misalign/matter.csv, data/misalign/relic.csv,
  data/condensate/summary.csv.
NAMES (program -> symbols of the explanation): psi_i -> psi_i; k -> gamma_H (= 3Ht); tau -> tau; A, amp -> psi_amp
  (the amplitude of psi); kk -> the elliptic modulus sin psi_amp; kval, eval_ -> K_ell, E_ell; action -> I_act (the
  action of one oscillation); cn -> C_N; t_osc -> T_osc; lam4 -> lambda_ax; j1 -> tau_1 (the first zero of J_(1/4)).
RUN: python3 code/python/misalign_check.py   (from the top folder)
"""
import cmath
import csv
import math
import os
import re
from fractions import Fraction

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = []
NPASS = 0
NFAIL = 0


def check(cid, ok, msg):
    global NPASS, NFAIL
    if ok:
        NPASS += 1
    else:
        NFAIL += 1
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")


def rel(a, b):
    return abs(a - b) / abs(b)


def read_csv(name):
    with open(os.path.join(ROOT, "data", "misalign", name), newline="") as f:
        rows = list(csv.reader(f))
    hdr = rows[0]
    return hdr, [[float(x) for x in r] for r in rows[1:]]


def row_of(hdr, rows, psi, window):
    for r in rows:
        if abs(r[0] - psi) <= 1e-12 * psi and round(r[hdr.index("window")]) == window:
            return dict(zip(hdr, r))
    raise KeyError((psi, window))


with open(os.path.join(ROOT, "reports", "misalign_rust.txt")) as f:
    REP = f.read()
NUM = r"([-+0-9.e]+)"


def grab(pattern):
    m = re.search(pattern, REP)
    if m is None:
        raise KeyError(pattern)
    return float(m.group(1))


W_HDR, W_ROWS = read_csv("windows.csv")
M_HDR, M_ROWS = read_csv("matter.csv")
R_HDR, R_ROWS = read_csv("relic.csv")

# ---------------------------------------------------------------- cited constants (GeV units unless stated)
MPL = 2.435e18
H_LITTLE = 0.674
RHOC_H2 = 1.05375e-5 * 1.97326980e-14 ** 3  # GeV^4
S0 = 2891.2 * 1.97326980e-14 ** 3  # GeV^3
T0 = 2.7255 * 8.617333262e-14  # GeV
HBARC = 1.97326980e-14  # GeV cm
GEV_G = 1.78266192e-24  # g per GeV
OMEGA_M = 0.315
NEFF = 3.044
OC_H2 = 0.120
LYA = 2e-20  # eV
G54 = math.gamma(1.25)
CH1 = G54 ** 2 * math.sqrt(2.0) / math.pi  # C_harm/psi_i^2

# ================================================================ MY01 series near tau = 0
def frob(k, n):
    """coefficients c_j of the even power series of the linearized equation u'' + (k/tau) u' + u = 0, u(0) = 1"""
    c = [Fraction(1)]
    for j in range(1, n + 1):
        c.append(-c[-1] / (2 * j * (2 * j - 1 + k)))
    return c


rad = frob(Fraction(3, 2), 3)
mat = frob(Fraction(2), 3)
# power series of Gamma(5/4)(tau/2)^(-1/4) J_(1/4)(tau): (-1/4)^j / (j! (5/4)_j)
bess = []
for j in range(4):
    poch = Fraction(1)
    for i in range(1, j + 1):
        poch *= Fraction(i) + Fraction(1, 4)
    bess.append(Fraction(-1, 4) ** j / (math.factorial(j) * poch))
sinc = [Fraction((-1) ** j, math.factorial(2 * j + 1)) for j in range(4)]


def residual(psi_i, k, tau):
    """residual of the field equation for the truncated series psi_i + a2 tau^2 + a4 tau^4"""
    a2 = -math.sin(2 * psi_i) / (4 * (1 + k))
    a4 = math.sin(4 * psi_i) / (8 * (1 + k) * (12 + 4 * k))
    psi = psi_i + a2 * tau ** 2 + a4 * tau ** 4
    d1 = 2 * a2 * tau + 4 * a4 * tau ** 3
    d2 = 2 * a2 + 12 * a4 * tau ** 2
    return d2 + k / tau * d1 + 0.5 * math.sin(2 * psi)


ratios = []
for psi_i in (0.5, 1.0, 1.5):
    for k in (1.5, 2.0):
        r1, r2 = residual(psi_i, k, 0.05), residual(psi_i, k, 0.1)
        ratios.append(r2 / r1)
ok1 = (rad == bess and mat == sinc and rad[1:3] == [Fraction(-1, 5), Fraction(1, 90)]
       and mat[1:3] == [Fraction(-1, 6), Fraction(1, 120)] and all(abs(q / 16 - 1) < 0.02 for q in ratios))
check("MY01", ok1,
      f"recursion, k = 3/2: {', '.join(str(x) for x in rad[1:])} (Bessel series: {', '.join(str(x) for x in bess[1:])}); "
      f"k = 2: {', '.join(str(x) for x in mat[1:])} (sin(tau)/tau: {', '.join(str(x) for x in sinc[1:])}); full equation: "
      f"residual(tau = 0.1)/residual(tau = 0.05) = {', '.join(f'{q:.3f}' for q in ratios)} for psi_i = 0.5, 1, 1.5 and "
      "k = 3/2, 2 (order tau^4 gives 16)")

# ================================================================ MY02 late-time constants of the exact solutions
amp = G54 * 2 ** 0.25 * math.sqrt(2 / math.pi)
c_from_amp = 0.5 * amp ** 2
w2 = row_of(W_HDR, W_ROWS, 1e-4, 2)
m1 = row_of(M_HDR, M_ROWS, 1e-4, 1)
d_rad = rel(w2["C"] / 1e-8, CH1)
d_mat = rel(m1["C"] / 1e-8, 0.5)
check("MY02", rel(c_from_amp, CH1) < 1e-14 and d_rad < 1 / w2["z_a"] ** 2 and d_mat < 1 / m1["z_a"] ** 2,
      f"radiation era: (1/2)[Gamma(5/4) 2^(1/4) sqrt(2/pi)]^2 = {c_from_amp:.15f} = Gamma(5/4)^2 sqrt(2)/pi = {CH1:.15f}; "
      f"Rust C/psi_i^2 (psi_i = 1e-4, window from {w2['z_a']:.2f}) differs by {d_rad:.1e}; matter era: Rust tau^2<E_ax>/psi_i^2 = "
      f"{m1['C'] / 1e-8:.10f} (exact 1/2, difference {d_mat:.1e}); bound 1/tau^2")

# ================================================================ MY03 anharmonic oscillation (pendulum in 2 psi)
def ellip_agm(kk):
    """complete elliptic integrals K(k) and E(k) by the arithmetic-geometric mean"""
    a, b, c = 1.0, math.sqrt(1 - kk * kk), kk
    s = 0.5 * c * c
    p = 1.0
    for _ in range(60):  # quadratic convergence: a few steps; stop at rounding level (a and b may stay 1 ulp apart)
        if abs(c) <= 1e-16 * a:
            break
        a, b, c = 0.5 * (a + b), math.sqrt(a * b), 0.5 * (a - b)
        p *= 2.0
        s += 0.5 * p * c * c
    kval = math.pi / (2 * a)
    return kval, kval * (1 - s)


def ellip_quad(kk, n=400):
    """the same integrals by the midpoint rule on [0, pi/2] (the integrands are smooth and periodic: spectral accuracy)"""
    h = (math.pi / 2) / n
    kq = eq = 0.0
    for i in range(n):
        ph = (i + 0.5) * h
        d = math.sqrt(1 - (kk * math.sin(ph)) ** 2)
        kq += h / d
        eq += h * d
    return kq, eq


def oscillation(a):
    """exact cycle averages of the conservative oscillation of amplitude a in V = sin^2(psi)/2"""
    kk = math.sin(a)
    kval, eval_ = ellip_agm(kk)
    omega = math.pi / (2 * kval)
    period = 4 * kval
    action = 4 * (eval_ - (1 - kk * kk) * kval)  # I_act = closed integral of psi' dpsi over one oscillation
    energy = 0.5 * kk * kk
    w = action / period / energy - 1  # <P> = <psi'^2> - E
    n_over_e = action / (2 * math.pi) / energy
    return omega, w, n_over_e


kq_dev = max(max(rel(x, y) for x, y in zip(ellip_agm(kk), ellip_quad(kk))) for kk in (0.01, 0.3, 0.8, 0.99))
om, w, ne = oscillation(0.01)
lead = (rel(1 - om, 0.01 ** 2 / 4), rel(-w, 0.01 ** 2 / 8), rel(ne - 1, 0.01 ** 2 / 8))
parts = []
worst_w = worst_om = 0.0
for psi_i in (0.3, 0.5, 1.0, 1.3, 1.5):
    r = row_of(W_HDR, W_ROWS, psi_i, 2)
    om_c, w_c, _ = oscillation(r["amplitude_mid"])
    hub = 3 / 32 / (r["z_a"] * r["z_b"])  # Hubble shift of the zero spacing, averaged over the window
    worst_w = max(worst_w, rel(r["w_avg"], w_c))
    worst_om = max(worst_om, abs(r["omega"] - (om_c + hub)) / (1 - om_c))
    parts.append(f"psi_i = {psi_i}: A = {r['amplitude_mid']:.4e}, omega {r['omega']:.8f} (exact {om_c:.8f} + Hubble "
                 f"{hub:.2e}), <w> {r['w_avg']:.4e} (exact {w_c:.4e})")
check("MY03", kq_dev < 1e-13 and max(lead) < 1e-3 and worst_w < 0.02 and worst_om < 0.02,
      f"K and E by AGM and by quadrature agree to {kq_dev:.1e}; at A = 0.01: (1 - omega)/(A^2/4) - 1 = {lead[0]:.1e}, "
      f"<w>/(-A^2/8) - 1 = {lead[1]:.1e}, (n/E - 1)/(A^2/8) - 1 = {lead[2]:.1e}; last Rust window (tau in (550, 650]) "
      f"against the exact oscillation at the amplitude of its middle half-period: {'; '.join(parts)}; largest relative "
      f"difference {worst_w:.1e} (<w>) and {worst_om:.1e} (1 - omega); the window average over a shrinking amplitude "
      "explains differences of order 1e-2")

# ================================================================ MY04 relic density
STEPS = ((3.0e-4, 10.75), (0.12, 17.25), (0.2, 61.75), (0.6, 75.75), (1.5, 86.25), (20.0, 96.25), (45.0, 106.75))


G_LOW, GS_LOW = 3.36, 3.91  # g_* and g_*s below the first step (photons and three species of neutrinos)


def gstar(t, g0=G_LOW):
    """g_* and g_*s at the temperature t (GeV); g0 is the value of g_* below the first step (MY12 varies it)"""
    g, gs = g0, GS_LOW
    prev = (g0, GS_LOW)
    for tt, gv in STEPS:
        w_ = 0.5 * (1 + math.tanh(math.log(t / tt) / 0.25))
        g += w_ * (gv - prev[0])
        gs += w_ * (gv - prev[1])
        prev = (gv, gv)
    return g, gs


def t_osc(ma, g0=G_LOW):
    t = math.sqrt(ma * MPL)
    for _ in range(80):
        t = math.sqrt(ma * MPL / math.sqrt(math.pi ** 2 * gstar(t, g0)[0] / 90))
    return t


def f_required(ma, c, g0=G_LOW):
    t = t_osc(ma, g0)
    g, gs = gstar(t, g0)
    h = math.sqrt(math.pi ** 2 * g / 90) * t * t / MPL
    n_per_f2 = 2 ** 1.5 * c * h ** 1.5 / math.sqrt(ma)  # n/F^2 at T_osc
    s = 2 * math.pi ** 2 / 45 * gs * t ** 3
    omega_per_f2 = ma * n_per_f2 / s * S0 / RHOC_H2
    return math.sqrt(OC_H2 / omega_per_f2)


CN = {p: row_of(W_HDR, W_ROWS, p, 2)["C_N"] for p in (0.3, 1.0, 1.5)}
cols = {0.3: "F_GeV_psi0.3", 1.0: "F_GeV_psi1.0", 1.5: "F_GeV_psi1.5"}
dt = df = 0.0
fgrid_ratio = 0.0  # largest F/M_Pl over the scanned masses m_ax >= 2e-20 eV, psi_i = 0.3, 1, 1.5
n_above = 0  # number of scanned masses at or above the Lyman-alpha bound
m_first = None  # the smallest scanned mass at or above the bound
monotone = True
prev = None
for r in R_ROWS:
    d = dict(zip(R_HDR, r))
    ma = d["m_ax_eV"] * 1e-9
    dt = max(dt, rel(t_osc(ma), d["T_osc_GeV"]))
    fs = []
    for p, col in cols.items():
        fp = f_required(ma, CN[p])
        df = max(df, rel(fp, d[col]))
        fs.append(fp)
    if prev is not None and any(a >= b for a, b in zip(fs, prev)):
        monotone = False
    prev = fs
    if d["m_ax_eV"] >= LYA * (1 - 1e-9):
        n_above += 1
        m_first = d["m_ax_eV"] if m_first is None else m_first
        fgrid_ratio = max(fgrid_ratio, max(fs) / MPL)
f_lya = f_required(LYA * 1e-9, CN[1.0])
f03_lya = f_required(LYA * 1e-9, CN[0.3])
f15_lya = f_required(LYA * 1e-9, CN[1.5])
# the bound itself is not a mass of the scan: include it, since F decreases with m_ax the largest F is there
fmax_ratio = max(fgrid_ratio, f03_lya / MPL, f_lya / MPL, f15_lya / MPL)
at_bound = fmax_ratio == f03_lya / MPL
check("MY04", dt < 1e-12 and df < 1e-9 and monotone and fmax_ratio < 1 and at_bound,
      f"121 masses from 1e-24 eV to 100 eV, psi_i = 0.3, 1, 1.5: T_osc agrees with relic.csv to {dt:.1e}, F to {df:.1e}; "
      f"F decreases with m_ax: {monotone}; at the Lyman-alpha bound F = {f03_lya:.5e} GeV (psi_i = 0.3) and "
      f"{f_lya:.5e} GeV (psi_i = 1); largest F/M_Pl at the bound 2e-20 eV and the {n_above} scanned masses above it, "
      f"up to 100 eV, psi_i = 0.3, 1, 1.5: {fmax_ratio:.4e} (at the bound, psi_i = 0.3: {at_bound}); over the scanned "
      f"masses alone: {fgrid_ratio:.4e} (the first of them is {m_first:.4e} eV)")

# ================================================================ MY05 the axion does not change the expansion
omega_r = math.pi ** 2 / 15 * T0 ** 4 * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * NEFF) / (RHOC_H2 * H_LITTLE ** 2)
a_eq = omega_r / OMEGA_M
t_eq = T0 / a_eq
ratio = t_osc(LYA * 1e-9) / t_eq
r_aeq = grab(r"a_eq = Omega_r/Omega_m = " + NUM)
r_teq = grab(r"T_eq = " + NUM + " eV")
check("MY05", rel(a_eq, r_aeq) < 1e-4 and rel(t_eq * 1e9, r_teq) < 1e-4 and ratio > 100,
      f"Omega_r = {omega_r:.5e}, a_eq = {a_eq:.5e} (Rust {r_aeq:.4e}), T_eq = {t_eq * 1e9:.5e} eV (Rust {r_teq:.4e}); "
      f"T_osc at the Lyman-alpha bound = {ratio:.0f} T_eq")

# ================================================================ MY06 self-interaction
# 1 - cos 2x = sum_n (-1)^(n+1) (2x)^(2n)/(2n)!, coefficient of x^4: -(2^4)/4!
c4 = -Fraction(2 ** 4, math.factorial(4))
lam4_over = 24 * Fraction(1, 4) * c4  # lambda_4 in units of m_ax^2/F^2 (V = (m^2 F^2/4)(1 - cos(2a/F)))


def sigma_over_m(ma, f):
    lam4 = float(lam4_over) * ma * ma / (f * f)
    sigma = lam4 ** 2 / (128 * math.pi * ma * ma)  # GeV^-2
    return sigma * HBARC ** 2 / (ma * GEV_G)  # cm^2/g


# the Taylor coefficients g_n of g(x) = 1 - cos 2x, computed from the function itself by the Cauchy integral
# g_n = (1/(2 pi i)) contour integral of g(z) z^(-n-1) dz over |z| = 1/2 (trapezoidal rule, 64 points, exact to rounding
# for this entire function): the odd ones (x, x^3, x^5) are 0 to rounding, so the potential has no cubic term, and
# g_4 = -2/3, so lambda_4 = 24 (1/4) g_4 = -4 in units of m_ax^2/F^2
NC, RC = 64, 0.5
gco = [sum((1 - cmath.cos(2 * RC * cmath.exp(2j * math.pi * q / NC))) * cmath.exp(-2j * math.pi * n * q / NC)
           for q in range(NC)) / (NC * RC ** n) for n in range(6)]
odd = [abs(gco[n]) for n in (1, 3, 5)]
no_odd = max(odd) < 1e-14 and abs(gco[4] - (-2 / 3)) < 1e-14 and abs(gco[2] - 2) < 1e-14
# slow axions: a = (B e^(-i m t) + c.c.)/sqrt(2m); the non-oscillating part of (x + conj(x))^4 is C(4,2) |x|^4,
# so <a^4> = 6 |B|^4/(2m)^2 = (3/2) n^2/m^2 with n = |B|^2, checked also by Simpson quadrature over one period
avg4 = Fraction(math.comb(4, 2), 4)  # <a^4> in units of n^2/m^2
phi_abs, phase, m_ = 0.7, 0.4, 1.3
nq = 2000
hq = 2 * math.pi / m_ / nq
simp = sum((1 if j in (0, nq) else (4 if j % 2 else 2))
           * (2 * phi_abs * math.cos(m_ * j * hq - phase) / math.sqrt(2 * m_)) ** 4 for j in range(nq + 1)) * hq / 3
avg4_num = simp / (2 * math.pi / m_) / (phi_abs ** 4 / m_ ** 2)
quartic = lam4_over * Fraction(1, 24) * avg4  # (lambda_4/24) <a^4> in units of (m_ax^2/F^2) n^2/m_ax^2
dsm = 0.0
smax = 0.0
for r in R_ROWS:
    d = dict(zip(R_HDR, r))
    ma = d["m_ax_eV"] * 1e-9
    dsm = max(dsm, rel(sigma_over_m(ma, d["F_GeV_psi1.0"]), d["sigma_over_m_cm2_per_g_psi1"]))
    if d["m_ax_eV"] >= LYA:
        for col in cols.values():
            smax = max(smax, sigma_over_m(ma, d[col]))
orders = math.log10(1.0 / smax)  # orders of magnitude below the bound 1 cm^2/g
check("MY06", lam4_over == -4 and no_odd and avg4 == Fraction(3, 2) and abs(avg4_num - 1.5) < 1e-12
      and quartic == Fraction(-1, 4) and dsm < 1e-11 and smax < 1e-30 and orders > 50,
      f"coefficient of x^4 in 1 - cos 2x = {c4}, so lambda_4 = {lam4_over} m_ax^2/F^2; coefficients of x, x^3, x^5: "
      f"{', '.join(f'{c:.1e}' for c in odd)} in absolute value (Cauchy integral; no cubic term), coefficient of x^4 "
      f"by the same integral {gco[4].real:.15f}; slow axions a = (B e^(-i m t) + c.c.)/sqrt(2 m), n = |B|^2: "
      f"<a^4> = {avg4} n^2/m^2 (Simpson quadrature over one period: {avg4_num:.15f}), so (lambda_4/24) <a^4> = "
      f"lambda_4 n^2/(16 m^2) = {quartic} n^2/F^2 < 0 (attractive); sigma/m_ax agrees with relic.csv to "
      f"{dsm:.1e}; largest sigma/m_ax for m_ax >= 2e-20 eV and psi_i = 0.3, 1, 1.5: {smax:.3e} cm^2/g, "
      f"{orders:.2f} orders of magnitude below the bound 1 cm^2/g")

# ================================================================ MY07 decay kinematics
with open(os.path.join(ROOT, "data", "condensate", "summary.csv"), newline="") as f:
    srows = list(csv.reader(f))
S = dict(zip(srows[0], (float(x) for x in srows[1])))
rmax = 0.0
for r in R_ROWS:
    d = dict(zip(R_HDR, r))
    if d["m_ax_eV"] < LYA:
        continue
    ma = d["m_ax_eV"] * 1e-9
    lam = d["F_GeV_psi1.0"] / S["CJT_F"]
    rmax = max(rmax, ma / (2 * S["CJT_Sigma0"] * lam), ma / (2 * S["CJT_Mzeta"] * lam))
r_rust = grab(r"two zeugons \(largest ratio " + NUM)
check("MY07", rmax < 1e-15 and rel(rmax, r_rust) < 2e-3 and 1.0 / rmax > 5e18,
      f"set A: Sigma(0) = {S['CJT_Sigma0']:.6f}, F_CJT = {S['CJT_F']:.6f}, M_zeta = {S['CJT_Mzeta']:.6f} (units of Lambda_UV); "
      f"largest of m_ax/(2M), m_ax/(2 M_zeta) for 2e-20 eV <= m_ax <= 100 eV, psi_i = 1: {rmax:.4e} (Rust {r_rust:.3e}); "
      f"the axion mass is below the thresholds 2M and 2 M_zeta of a decay into two quasi-particles or two zeugons "
      f"by a factor of at least {1.0 / rmax:.4e}")

# ================================================================ MY08 matter era by quadrature
def tau2e(t):
    u = math.sin(t) / t
    du = math.cos(t) / t - math.sin(t) / t ** 2
    return t * t * 0.5 * (du * du + u * u)


m_win = row_of(M_HDR, M_ROWS, 1e-4, 1)
za = math.pi * round(m_win["z_a"] / math.pi)
zb = math.pi * round(m_win["z_b"] / math.pi)
n = 200000
h = (zb - za) / n
simpson = tau2e(za) + tau2e(zb) + sum((4 if i % 2 else 2) * tau2e(za + i * h) for i in range(1, n))
avg = simpson * h / 3 / (zb - za)
check("MY08", abs(za - m_win["z_a"]) < 1e-6 and abs(zb - m_win["z_b"]) < 1e-6 and rel(m_win["C"] / 1e-8, avg) < 1e-8,
      f"zeros of sin(tau): {za:.8f}, {zb:.8f} (Rust {m_win['z_a']:.8f}, {m_win['z_b']:.8f}); window average of tau^2 E_ax "
      f"of sin(tau)/tau: {avg:.12f}; Rust (psi_i = 1e-4, divided by psi_i^2): {m_win['C'] / 1e-8:.12f}; "
      f"difference {rel(m_win['C'] / 1e-8, avg):.1e}")

# ================================================================ MY09 the table of decay constants, worked example
ms08 = re.findall(r"m_ax = " + NUM + r" eV: T_osc = " + NUM + r" GeV \(g_\* = " + NUM + r", g_\*s = " + NUM
                  + r"\), F = " + NUM + " / " + NUM + " / " + NUM + " GeV", REP)
dev9 = 0.0  # largest relative difference of T_osc and F from the printed Rust numbers (5 significant digits)
dg9 = 0.0  # largest absolute difference of g_* and g_*s from the printed Rust numbers (3 decimals)
f_tab = {}
for row in ms08:
    m_ev, t_r, g_r, gs_r, f03, f1, f15 = (float(x) for x in row)
    ma = m_ev * 1e-9
    t = t_osc(ma)
    g, gs = gstar(t)
    fs = [f_required(ma, CN[p]) for p in (0.3, 1.0, 1.5)]
    f_tab[m_ev] = fs
    dev9 = max(dev9, rel(t, t_r), rel(fs[0], f03), rel(fs[1], f1), rel(fs[2], f15))
    dg9 = max(dg9, abs(g - g_r), abs(gs - gs_r))
ma = 1e-14  # GeV: the worked example, m_ax = 1e-5 eV, psi_i = 1
t9 = t_osc(ma)
g9, gs9 = gstar(t9)
n9 = 2 ** 1.5 * ma * CN[1.0]  # n_ax/F^2 at H = m_ax, GeV
s9 = 2 * math.pi ** 2 / 45 * gs9 * t9 ** 3  # GeV^3
conv9 = S0 / RHOC_H2  # s_0/(rho_crit/h^2), GeV^-1
om9 = ma * n9 / s9 * conv9  # Omega h^2 per (F/GeV)^2
f9 = math.sqrt(OC_H2 / om9)
scal9 = f_tab[100.0][1] / f_tab[1.0][1]
g_1, _ = gstar(t_osc(1e-9))
g_100, _ = gstar(t_osc(1e-7))
check("MY09", len(ms08) == 4 and dev9 < 5e-5 and dg9 <= 5e-4 and rel(f9, f_required(ma, CN[1.0])) < 1e-12
      and abs(scal9 - 100 ** -0.25) < 1e-9 and g_1 == g_100,
      f"T_osc and F (psi_i = 0.3, 1, 1.5) at m_ax = 2e-20, 1e-5, 1, 100 eV agree with the Rust line MS08 to {dev9:.1e} "
      f"(it prints 5 significant digits), g_* and g_*s to {dg9:.1e} (3 decimals); worked example m_ax = 1e-5 eV, psi_i = 1 (C_N = {CN[1.0]:.6f}): "
      f"T_osc = {t9:.5g} GeV, g_* = {g9:.3f}, g_*s = {gs9:.3f}, n_ax/F^2 = 2^(3/2) m_ax C_N = {n9:.5g} GeV, "
      f"s = {s9:.5g} GeV^3, s_0/(rho_crit/h^2) = {conv9:.5g} GeV^-1, Omega h^2 = {om9:.5g} (F/GeV)^2, "
      f"F = {f9:.5g} GeV for Omega h^2 = 0.120; F(100 eV)/F(1 eV) = {scal9:.6f}, 100^(-1/4) = {100 ** -0.25:.6f} "
      f"(g_* = {g_1:.3f} at both)")

# ================================================================ MY10 onset: the first zero of J_(1/4)
def j14(x, terms=40):
    """J_(1/4)(x) by its power series sum_k (-1)^k (x/2)^(2k + 1/4)/(k! Gamma(k + 5/4))"""
    return sum((-1) ** kk * (x / 2) ** (2 * kk + 0.25) / (math.factorial(kk) * math.gamma(kk + 1.25)) for kk in range(terms))


lo, hi = 2.5, 3.0
assert j14(lo) > 0 > j14(hi)
for _ in range(200):
    mid = 0.5 * (lo + hi)
    if j14(mid) > 0:
        lo = mid
    else:
        hi = mid
    if hi - lo < 1e-14:
        break
j1 = 0.5 * (lo + hi)
j_rust = grab(r"first zero of J_\(1/4\): j = " + NUM)
taus = [float(x) for x in re.findall(r"psi_i = [0-9.]+: tau_1 = " + NUM, REP)]
force15 = 0.5 * math.sin(3.0)
check("MY10", rel(j1, j_rust) < 1e-10 and len(taus) == 6 and rel(taus[0], j1) < 1e-6
      and all(a < b for a, b in zip(taus, taus[1:])),
      f"first zero of J_(1/4) (power series, bisection) = {j1:.10f} (Rust {j_rust:.10f}); H/m_ax = 1/(2 tau_1) = "
      f"{1 / (2 * j1):.5f}; Rust tau_1 at psi_i = 1e-4: {taus[0]:.6f} (relative difference {rel(taus[0], j1):.1e}); "
      f"Rust tau_1 for psi_i = 1e-4, 0.3, 0.5, 1, 1.3, 1.5 increase: {', '.join(f'{x:.6f}' for x in taus)}; "
      f"force at psi = 1.5: (1/2) sin 3 = {force15:.5f} against 1.5 for the parabola (ratio {force15 / 1.5:.4f})")

# ================================================================ MY11 the series of the virial remainder
def rvir_coeff(n):
    """coefficient of psi^n (n even) in r_vir = psi sin(2 psi)/4 - sin^2(psi)/2, exact:
    psi sin(2 psi)/4 = sum_k (-1)^k 2^(2k+1) psi^(2k+2)/(4 (2k+1)!) and
    sin^2(psi)/2 = (1 - cos 2 psi)/4 = sum_(k>=1) (-1)^(k+1) 2^(2k) psi^(2k)/(4 (2k)!)"""
    j = n // 2
    a = Fraction((-1) ** (j - 1) * 2 ** (n - 1), 4 * math.factorial(n - 1))
    b = Fraction((-1) ** (j + 1) * 2 ** n, 4 * math.factorial(n))
    return a - b


rco = {n: rvir_coeff(n) for n in (2, 4, 6, 8)}
x11 = 0.05
r_exact = x11 * math.sin(2 * x11) / 4 - math.sin(x11) ** 2 / 2
r_series = sum(float(c) * x11 ** n for n, c in rco.items())
cos4 = Fraction(math.comb(4, 2), 2 ** 4)  # <cos^4> over a period: the non-oscillating term of (e^(i t) + e^(-i t))^4/16
w_lead = rco[4] * cos4 / Fraction(1, 2)  # <r_vir>/<E_ax> at leading order, in units of A^2
check("MY11", rco == {2: 0, 4: Fraction(-1, 6), 6: Fraction(2, 45), 8: Fraction(-1, 210)}
      and rel(r_series, r_exact) < 1e-10 and cos4 == Fraction(3, 8) and w_lead == Fraction(-1, 8),
      f"r_vir = psi sin(2 psi)/4 - sin^2(psi)/2 = {rco[2]} psi^2 + ({rco[4]}) psi^4 + ({rco[6]}) psi^6 + ({rco[8]}) psi^8 + ... "
      f"(exact fractions); at psi = 0.05 the series and the function agree to {rel(r_series, r_exact):.1e} (relative); "
      f"<cos^4> = {cos4}, so <w> = ({rco[4]}) ({cos4}) A^4/(A^2/2) = {w_lead} A^2 at leading order")

# ================================================================ MY12 the cited cosmological inputs
omega_c = OC_H2 / H_LITTLE ** 2
frac_c = omega_c / OMEGA_M
g3 = 2 + 7 / 8 * 6 * (4 / 11) ** (4 / 3)
gs3 = 2 + Fraction(7, 8) * 6 * Fraction(4, 11)  # exact: 43/11
gneff = 2 + 7 / 8 * 2 * NEFF * (4 / 11) ** (4 / 3)
s0_calc = 2 * math.pi ** 2 / 45 * float(gs3) * T0 ** 3 / HBARC ** 3  # cm^-3
allowed12 = [LYA * 1e-9] + [dict(zip(R_HDR, r))["m_ax_eV"] * 1e-9 for r in R_ROWS
                            if dict(zip(R_HDR, r))["m_ax_eV"] >= LYA * (1 - 1e-9)]
d12 = []
lower12 = True
fmax12 = 0.0
for ma in allowed12:
    for p in (0.3, 1.0, 1.5):
        f0 = f_required(ma, CN[p])
        f1 = f_required(ma, CN[p], gneff)
        lower12 = lower12 and f1 <= f0
        d12.append((rel(f1, f0), ma * 1e9))
        fmax12 = max(fmax12, f1 / MPL)
dmax12, at12 = max(d12)
dhi12 = max(d for d, m in d12 if m >= 1e-15)
r_d13 = grab(r"are lower \(true\) by at most " + NUM)
r_fm13 = grab(r"and the largest F/M_Pl " + NUM)
check("MY12", frac_c > 0.8 and abs(g3 - G_LOW) < 5e-3 and gs3 == Fraction(43, 11) and abs(float(gs3) - GS_LOW) < 5e-3
      and rel(s0_calc, 2891.2) < 1e-4 and lower12 and dmax12 < 3e-3 and rel(dmax12, r_d13) < 1e-3
      and rel(fmax12, r_fm13) < 1e-4,
      f"Omega_c = {omega_c:.5f} = {frac_c:.5f} Omega_m; g_* = 2 + (7/8) 6 (4/11)^(4/3) = {g3:.5f} (cited 3.36), "
      f"g_*s = 2 + (7/8) 6 (4/11) = {gs3} = {float(gs3):.5f} (cited 3.91), (2 pi^2/45)(43/11) T0^3 = {s0_calc:.2f} cm^-3 "
      f"(cited s0 = 2891.2); with N_eff = 3.044: g_* = {gneff:.5f}; with it below the first step the decay constants at "
      f"the Lyman-alpha bound and the {len(allowed12) - 1} scanned masses above it (psi_i = 0.3, 1, 1.5) are lower "
      f"({lower12}) by at most {dmax12:.4e} (at m_ax = {at12:.4g} eV; Rust {r_d13:.4e}), at most {dhi12:.1e} for "
      f"m_ax >= 1e-15 eV; largest F/M_Pl {fmax12:.4e} (Rust {r_fm13:.4e})")

OUT.append(f"# SUMMARY {NPASS} PASS, {NFAIL} FAIL")
with open(os.path.join(ROOT, "reports", "misalign_python.txt"), "w") as f:
    f.write("# misalign_check.py (Python, standard library) -- cross-check of the misalignment program\n" + "\n".join(OUT) + "\n")
print("\n".join(OUT))
