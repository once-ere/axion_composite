"""Decays of the amplitude modes sigma_L, sigma_R of the one-field superfluid (set C), Python, standard library only.

MODEL (Stage 4, zeugon decay).  phi_X = (Delta_X + sigma_X/sqrt(2 Z_X)) e^{i theta_X}, F_X^2 = 2 Z_X Delta_X^2; the kinetic
term (1/2) F_X^2 (1 + sigma_X/F_X)^2 (d theta_X + 2 q_X g Z)^2 in unitary gauge, theta_L = c_L a, theta_R = c_R a with
c_L = f_a/F_L^2, c_R = -2 f_a/F_R^2, q_L = 2, q_R = 1, g = sqrt(2 pi^2 lam), lam = 0.05.  To first order in sigma_X:
    B_X sigma_X (da)^2 + A_X sigma_X Z.da + C_X sigma_X Z.Z,
    B_X = F_X c_X^2,  A_X = 4 F_X c_X q_X g,  C_X = 4 F_X q_X^2 g^2   (so sum_X C_X F_X = M_zeta^2).
Two-body widths (m = m_sigma, M = M_zeta), metric (+,-,-,-):
    sigma -> a a : B^2 m^3/(32 pi)
    sigma -> Z a : A^2 (m^2 - M^2)^3/(64 pi m^3 M^2)
    sigma -> Z Z : (C^2/(8 pi m)) sqrt(1 - 4 M^2/m^2) [2 + (m^2 - 2 M^2)^2/(4 M^4)]
    sigma_X -> quasi-particle pair: needs m_sigma > 2 Delta_X.
Amplitude-mode masses (units Lambda_UV) from reports/onefield_superfluid_wolfram.txt, checks SF06, SF07, SF11.

CHECKS (reports/onefield_sigdecay_python.txt)
  SD01  the coefficients equal those of the zeugon-decay vertices (8 g f_a/F_L, f_a^2/F_L^3, 4 f_a^2/F_R^3) and
        sum_X C_X F_X = M_zeta^2 of the table
  SD02  the three closed forms against explicit polarization vectors and two-body phase space, all rows and modes
  SD03  widths for the four rows; which channels are open; decay into quasi-particle pairs closed (HS at threshold)
  SD04  lifetimes at Lambda_UV = 1e13 and 2e18 GeV, and the temperature at which the decay rate equals the expansion rate
"""
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []


def check(cid, ok, msg):
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")
    print(OUT[-1])


G = math.sqrt(2 * math.pi**2 * 0.05)
with open(os.path.join(ROOT, "reports", "onefield_superfluid_table.txt")) as f:
    TAB = [ln.split() for ln in f.read().splitlines()[1:] if ln.strip()]


def row(meth, gauge):
    r = next(p for p in TAB if p[0] == meth and p[1] == gauge)
    v = [float(x) for x in r[2:8]]
    return dict(dl=v[0], dr=v[1], mz=v[2], fl=v[3], fr=v[4], fa=v[5])


HS = row("HS", "Feynman")
ROWS = [("CJT Feynman", row("CJT", "Feynman"), (0.360223, 0.462403)),
        ("HS Feynman", HS, (2 * HS["dl"], 2 * HS["dr"])),
        ("KS Feynman", row("KS", "Feynman"), (0.345993, 0.458528)),
        ("CJT Landau", row("CJT", "Landau"), (0.403361, 0.468487))]


def coeffs(r):
    out = {}
    for x, F, c, q in (("L", r["fl"], r["fa"] / r["fl"]**2, 2), ("R", r["fr"], -2 * r["fa"] / r["fr"]**2, 1)):
        out[x] = dict(B=F * c * c, A=4 * F * c * q * G, C=4 * F * q * q * G * G, F=F)
    return out


def g_aa(B, m):
    return B * B * m**3 / (32 * math.pi)


def g_za(A, m, M):
    return A * A * (m * m - M * M) ** 3 / (64 * math.pi * m**3 * M * M) if m > M else 0.0


def g_zz(C, m, M):
    if m <= 2 * M:
        return 0.0
    return C * C / (8 * math.pi * m) * math.sqrt(1 - 4 * M * M / (m * m)) * (2 + (m * m - 2 * M * M) ** 2 / (4 * M**4))


ETA = (1.0, -1.0, -1.0, -1.0)


def dot(a, b):
    return sum(ETA[i] * a[i] * b[i] for i in range(4))


def pols(E, pz, M):
    """the three real polarization vectors of a vector boson of mass M moving along z with momentum pz"""
    s = 1.0 if pz >= 0 else -1.0
    return [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [abs(pz) / M, 0.0, 0.0, s * E / M]]


def numeric(A, B, C, m, M):
    """the three widths from explicit amplitudes in the rest frame of sigma; Gamma = S |M|^2 p/(8 pi m^2)"""
    k = m / 2
    w_aa = 0.5 * (2 * B * dot([k, 0, 0, k], [k, 0, 0, -k])) ** 2 * k / (8 * math.pi * m * m)
    p = (m * m - M * M) / (2 * m)
    ka = [p, 0.0, 0.0, -p]
    s = sum(dot(e, ka) ** 2 for e in pols(math.sqrt(p * p + M * M), p, M))
    w_za = A * A * s * p / (8 * math.pi * m * m)
    w_zz = 0.0
    if m > 2 * M:
        q = math.sqrt(m * m / 4 - M * M)
        s = sum((2 * C * dot(e1, e2)) ** 2 for e1 in pols(m / 2, q, M) for e2 in pols(m / 2, -q, M))
        w_zz = 0.5 * s * q / (8 * math.pi * m * m)
    return w_aa, w_za, w_zz


# ------------------------------------------------ SD01
r0 = ROWS[0][1]
c0 = coeffs(r0)
sumcf = sum(c0[x]["C"] * c0[x]["F"] for x in "LR")
check("SD01", abs(c0["L"]["A"] / (8 * G * r0["fa"] / r0["fl"]) - 1) < 1e-12
      and abs(c0["L"]["B"] / (r0["fa"]**2 / r0["fl"]**3) - 1) < 1e-12
      and abs(c0["R"]["B"] / (4 * r0["fa"]**2 / r0["fr"]**3) - 1) < 1e-12 and abs(sumcf / r0["mz"]**2 - 1) < 2e-4,
      f"CJT Feynman: A_L = {c0['L']['A']:.6f} = 8 g f_a/F_L, A_R = {c0['R']['A']:.6f}, B_L = {c0['L']['B']:.6f}, "
      f"B_R = {c0['R']['B']:.6f}, C_L = {c0['L']['C']:.6f}, C_R = {c0['R']['C']:.6f}; sum_X C_X F_X = {sumcf:.6f}, "
      f"M_zeta^2 = {r0['mz']**2:.6f}")

# ------------------------------------------------ SD02
devs = []
for name, r, ms in ROWS:
    c = coeffs(r)
    for x, m in zip("LR", ms):
        cl = (g_aa(c[x]["B"], m), g_za(c[x]["A"], m, r["mz"]), g_zz(c[x]["C"], m, r["mz"]))
        nu = numeric(c[x]["A"], c[x]["B"], c[x]["C"], m, r["mz"])
        devs += [abs(a / b - 1) for a, b in zip(cl, nu) if b > 0]
check("SD02", max(devs) < 1e-10, f"closed forms against explicit polarization vectors, {len(devs)} widths: largest relative "
      f"difference {max(devs):.1e}")

# ------------------------------------------------ SD03
txt, ok, gmin, smin = [], True, 1e9, None
for name, r, ms in ROWS:
    c = coeffs(r)
    parts = []
    for x, m, d in zip("LR", ms, (r["dl"], r["dr"])):
        w = (g_aa(c[x]["B"], m), g_za(c[x]["A"], m, r["mz"]), g_zz(c[x]["C"], m, r["mz"]))
        tot = sum(w)
        if tot / m < gmin:
            gmin, smin = tot / m, (name, x, m)
        ok &= tot > 0 and m <= 2 * d * (1 + 1e-9) and m > 2 * r["mz"]
        parts.append(f"sigma_{x} m = {m:.4f} (2 Delta = {2 * d:.4f}, 2 M_zeta = {2 * r['mz']:.4f}): Gamma/m = {tot / m:.4e}, "
                     f"fractions aa {w[0] / tot:.4f}, Z a {w[1] / tot:.4f}, Z Z {w[2] / tot:.4f}")
    txt.append(f"{name}: " + "; ".join(parts))
check("SD03", ok, " | ".join(txt) + "; the pair channel is closed in every row (HS exactly at threshold)")

# ------------------------------------------------ SD04
HBAR = 6.582119569e-25
MPL, GSTAR = 2.435e18, 106.75
lt = [HBAR / (gmin * smin[2] * lam) for lam in (1e13, 2e18)]
ratio = [gmin * smin[2] * lam / (math.sqrt(math.pi**2 * GSTAR / 90) * (smin[2] * lam) ** 2 / MPL) for lam in (1e13, 2e18)]
# Gamma/H grows like 1/T^2 in radiation domination, so Gamma = H at T_d = m_sigma sqrt(Gamma/H at T = m_sigma)
tdec = [math.sqrt(x) for x in ratio]
check("SD04", gmin > 0.1 and all(t > 0.1 for t in tdec),
      f"slowest: {smin[0]} sigma_{smin[1]}, Gamma/m = {gmin:.4e} (every mode is a broad resonance, Gamma/m between "
      f"{gmin:.2f} and the largest of SD03); lifetime {lt[0]:.3e} s at Lambda_UV = 1e13 GeV and {lt[1]:.3e} s at 2e18 GeV; "
      f"Gamma/H at T = m_sigma (g* = 106.75) = {ratio[0]:.3e} and {ratio[1]:.3e}, so Gamma = H at T = {tdec[0]:.3e} m_sigma "
      f"and {tdec[1]:.4f} m_sigma: the modes decay while still about as abundant as radiation and leave no relic")

with open(os.path.join(ROOT, "reports", "onefield_sigdecay_python.txt"), "w") as f:
    f.write("Decays of the amplitude modes, one-field set C, Python\n" + "\n".join(OUT) + "\n")
    f.write(f"{sum(x.split()[2] == 'PASS' for x in OUT)}/{len(OUT)} checks PASS\n")
