"""Isocurvature bound on the Hubble rate during inflation for the one-field axion dark matter, Python, standard library only.

If U(1)_V is broken during inflation and not restored afterwards, the axion angle theta = a/f_a has, at the start of
misalignment, quantum fluctuations of size delta theta = H_I/(2 pi f_a) around theta_i. The axion density is proportional to
C(theta_i) (check DM01 of Stage 4), so its relative fluctuation is S = (C'(theta_i)/C(theta_i)) delta theta, an isocurvature
fluctuation of the dark matter uncorrelated with the adiabatic one. With P_S = S^2 and the adiabatic amplitude A_s, the
isocurvature fraction beta = P_S/(P_S + A_s) must satisfy beta < 0.038 (CI-ISO), i.e. P_S < (0.038/0.962) A_s, which gives
    H_I < 2 pi f_a sqrt(0.038 A_s/0.962) C(theta_i)/C'(theta_i).
The tensor-to-scalar ratio is r = 2 H_I^2/(pi^2 Mbar^2 A_s) (single-field slow roll).

CHECKS (reports/onefield_iso_python.txt)
  IS01  C(theta)/C'(theta) at theta_i = 1 and 0.814 from the misalignment equation (Dormand-Prince 5(4), central differences);
        harmonic limit C/C' -> theta/2
  IS02  the largest H_I at the four axion masses of DM02 (theta_i = 1), and the tensor-to-scalar ratio it allows
  IS03  the largest H_I is far below the gap of the dark sector, so the condensate exists during inflation
"""
import math
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []


def check(cid, ok, msg):
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")
    print(OUT[-1])


BETA = 0.038         # CI-ISO, Planck 2018 X, 95 per cent, uncorrelated CDM isocurvature, k = 0.05/Mpc
AS = math.exp(3.044) * 1e-10   # CI-ISO, Planck 2018 VI, ln(1e10 A_s) = 3.044
MPL = 2.435e18       # CI-PDG
FA_LAM = 0.017616    # f_a/Lambda_UV, set C, CJT Feynman (OF-SF)
DL = 0.180901        # Delta_L/Lambda_UV (OF-SF)

with open(os.path.join(ROOT, "reports", "onefield_dmde_python.txt")) as f:
    dm02 = [ln for ln in f if ln.startswith("CHECK DM02")][0]
FAS = [float(x) for x in re.findall(r"f_a = ([0-9.e+\-]+),", dm02)]
MAS = [2e-20, 1e-5, 1.0, 100.0]

A_ = [[], [1/5], [3/40, 9/40], [44/45, -56/15, 32/9], [19372/6561, -25360/2187, 64448/6561, -212/729],
      [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656], [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84]]
C_ = [0, 1/5, 3/10, 4/5, 8/9, 1, 1]
B5 = [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]
B4 = [5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40]


def dopri(f, x0, x1, y0, rtol, atol, hook=None):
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


def c_mis(th):
    x0 = 1e-3
    c = -math.sin(th) / 5
    y0 = [th + c * x0 * x0, 2 * c * x0]
    f = lambda x, y: [y[1], -1.5 / x * y[1] - math.sin(y[0])]
    acc = [0.0]
    g = lambda x, y: (0.5 * y[1] ** 2 + 1 - math.cos(y[0])) * x**1.5

    def hook(xa, ya, xb, yb):
        acc[0] += 0.5 * (g(xa, ya) + g(xb, yb)) * (xb - xa)

    y300 = dopri(f, x0, 300.0, y0, 1e-11, 1e-13)
    dopri(f, 300.0, 400.0, y300, 1e-11, 1e-13, hook)
    return acc[0] / 100.0


def ratio(th, h=1e-3):
    return c_mis(th) / ((c_mis(th + h) - c_mis(th - h)) / (2 * h))


R1, R814, R01 = ratio(1.0), ratio(0.814), ratio(0.1)
check("IS01", abs(R01 / 0.05 - 1) < 0.01 and R1 < 0.5,
      f"C/C' = {R1:.5f} at theta_i = 1, {R814:.5f} at 0.814, {R01:.5f} at 0.1 (harmonic theta/2 = 0.05)")

PS = BETA / (1 - BETA) * AS
rows = []
for m, fa in zip(MAS, FAS):
    hi = 2 * math.pi * fa * math.sqrt(PS) * R1
    r = 2 * hi * hi / (math.pi**2 * MPL**2 * AS)
    rows.append((m, fa, hi, r))
check("IS02", len(FAS) == 4 and all(r[2] > 0 for r in rows),
      f"A_s = {AS:.4e}, P_S < {PS:.4e}; theta_i = 1: " + "; ".join(
          f"m_a = {r[0]:.0e} eV, f_a = {r[1]:.4e} GeV: H_I < {r[2]:.3e} GeV, r < {r[3]:.2e}" for r in rows))

ok3 = all(r[2] < 1e-4 * DL * (r[1] / FA_LAM) for r in rows)
check("IS03", ok3, "H_I/Delta_L < " + ", ".join(f"{r[2] / (DL * r[1] / FA_LAM):.2e}" for r in rows)
      + ": the Gibbons-Hawking temperature H_I/(2 pi) is far below the gap, so the condensate and the broken U(1)_V survive inflation")

with open(os.path.join(ROOT, "reports", "onefield_iso_python.txt"), "w") as f:
    f.write("Isocurvature bound for the one-field axion dark matter, Python\n" + "\n".join(OUT) + "\n")
    f.write(f"{sum(x.split()[2] == 'PASS' for x in OUT)}/{len(OUT)} checks PASS\n")
