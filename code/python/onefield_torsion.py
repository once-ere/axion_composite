"""Torsion in the pair channels of the one-field model, set C, Python, standard library only.

Torsion adds L_HD = +(3/(16 Mbar^2)) J5.J5, and for one Dirac field J5.J5 = 2|D_L|^2 + 2|D_R|^2 + 4|Phi|^2 (OF-J5), while the
contact term G_V J.J = G_V (2|D_L|^2 + 2|D_R|^2 - 4|Phi|^2). With c = 3/(16 Mbar^2) and kappa = G_V Lambda^2/(2 pi^2):
  each Cooper coupling 2 G_V -> 2 (G_V + c), the Phi coupling -4 G_V -> -4 (G_V - c),
  fraction r_tor = c/G_V = 3 (Lambda/Mbar)^2/(32 pi^2 kappa);
  Phi becomes attractive only for r_tor > 1, i.e. Lambda/Mbar > sqrt(32 pi^2 kappa/3);
  torsion alone gives the Cooper channel kappa_tor = 2 c Lambda^2/(4 pi^2) = 3 (Lambda/Mbar)^2/(32 pi^2), which reaches the
  critical value 1 of the contact term alone at Lambda/Mbar = sqrt(32 pi^2/3).

CHECKS (reports/onefield_torsion_python.txt)
  TO01  the channel coefficients: the Fierz vectors (2, 2, -4) and (2, 2, 4) give the shifts above, computed on vectors
  TO02  r_tor/(Lambda/Mbar)^2 at kappa = 1.3, and r_tor at the largest cutoff of Stage 4, Lambda = 0.80214 Mbar
  TO03  the cutoff above which Phi is attracted, and the cutoff at which torsion alone binds a Cooper pair
"""
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []


def check(cid, ok, msg):
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")
    print(OUT[-1])


KAPPA = 1.3
LMAX = 0.80214  # largest cutoff of Stage 4 in units of Mbar (check DM03, Lyman-alpha bound, theta_i = 1)
JJ = (2, 2, -4)   # coefficients of |D_L|^2, |D_R|^2, |Phi|^2 in J.J (OF-J5)
J5 = (2, 2, 4)    # in J5.J5 (OF-J5)

# TO01: G_V J.J + c J5.J5 channel by channel, with G_V = 1 and c = x
x = 0.25
tot = [JJ[i] + x * J5[i] for i in range(3)]
ok1 = tot[0] == 2 * (1 + x) and tot[1] == 2 * (1 + x) and tot[2] == -4 * (1 - x)
check("TO01", ok1, f"G_V = 1, c = {x}: channel couplings {tot} = (2(1+c), 2(1+c), -4(1-c)); the fraction c/G_V is the same in all three channels")

# TO02
coef = 3 / (32 * math.pi**2 * KAPPA)
rmax = coef * LMAX**2
check("TO02", abs(coef - 0.0073068) < 1e-7 and rmax < 0.005,
      f"r_tor = 3 (Lambda/Mbar)^2/(32 pi^2 kappa) = {coef:.7f} (Lambda/Mbar)^2 at kappa = {KAPPA}; at Lambda = {LMAX} Mbar r_tor = {rmax:.5f}")

# TO03
lphi = math.sqrt(32 * math.pi**2 * KAPPA / 3)
lbind = math.sqrt(32 * math.pi**2 / 3)
check("TO03", lphi > LMAX and lbind > LMAX,
      f"Phi is attracted only above Lambda = {lphi:.4f} Mbar; torsion alone reaches the critical coupling 1 of a Cooper channel at Lambda = {lbind:.4f} Mbar; both above the largest cutoff {LMAX} Mbar of Stage 4")

with open(os.path.join(ROOT, "reports", "onefield_torsion_python.txt"), "w") as f:
    f.write("Torsion in the pair channels of the one field, set C, Python\n" + "\n".join(OUT) + "\n")
    f.write(f"{sum(x.split()[2] == 'PASS' for x in OUT)}/{len(OUT)} checks PASS\n")
