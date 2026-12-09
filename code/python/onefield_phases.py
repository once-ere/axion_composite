#!/usr/bin/env python3
"""onefield_phases.py -- mean-field phases of the one-field model (Stage 3 rebuild, first computation).

One Dirac field, constant gaps: Dirac mass M (pair Phi), Majorana gaps DL, DR (pairs D_L, D_R); one-loop potential in
units of the cutoff, multiplied by 16 pi^2: V = 2M^2/kP + DL^2/kL + DR^2/kR - l(m1^2) - l(m2^2), with m1, m2 the singular
values of the 2x2 mass matrix of the Weyl fields mho_L and (mho_R)^c, l(s) = int_0^1 x ln(1 + s/x) dx.  Zeugon exchange in the
Fermi limit: kP = kG + 2 lam, kL = kD - 4 lam, kR = kD - lam (exchange factors of OF-EXCH).  Checks:
  OP01  Dirac channel alone: no gap at kP = 0.9, a gap at kP = 1.2 (critical coupling 1)
  OP02  lam = 0.05, kG = 1.2: Phi phase at kD = 1.41, Cooper phase at kD = 1.42, no point of the scan 1.40..1.65 with all three gaps
  OP03  equal couplings kP = kL = kR = 1.5, lam = 0: the mixed minimum and the Dirac-only minimum have the same V (to 1e-9)
"""
import math, itertools
def ell(s):
    if s<=0: return 0.0
    return (1-s*s)/2*math.log(1+s)+s/2+s*s/2*math.log(s)
def V(x,kP,kL,kR):
    M,DL,DR,psi=x
    a=DL*DL+DR*DR+2*M*M
    det2=DL*DL*DR*DR+M**4-2*DL*DR*M*M*math.cos(psi)
    d=math.sqrt(max(a*a-4*det2,0))
    return 2*M*M/kP+DL*DL/kL+DR*DR/kR-(ell((a+d)/2)+ell(max((a-d)/2,0)))
def minimize(kP,kL,kR):
    g=[i*0.04 for i in range(21)]
    best=None
    for psi in (0.0,math.pi):
        for M,DL,DR in itertools.product(g,g,g):
            v=V((M,DL,DR,psi),kP,kL,kR)
            if best is None or v<best[0]: best=(v,[M,DL,DR,psi])
    v,x=best; st=0.02
    while st>1e-5:
        imp=False
        for i in range(3):
            for sgn in (1,-1):
                y=x[:]; y[i]=max(0,y[i]+sgn*st); w=V(y,kP,kL,kR)
                if w<v-1e-14: v,x,imp=w,y,True
        if not imp: st/=2
    return v,x
res = []
def check(cid, ok, what):
    res.append(ok); print("CHECK %s %s  %s" % (cid, "PASS" if ok else "FAIL", what))
a = minimize(0.9, 1e-9, 1e-9)[1][0]; b = minimize(1.2, 1e-9, 1e-9)[1][0]
check("OP01", a < 1e-3 and b > 0.1, "Dirac gap at kP 0.9: %.4f, at 1.2: %.4f" % (a, b))
lam, kG = 0.05, 1.2
both = []; phase = {}
for i in range(26):
    kD = 1.40 + 0.01 * i
    x = minimize(kG + 2 * lam, kD - 4 * lam, kD - lam)[1]
    on = tuple(t > 1e-3 for t in x[:3]); phase[round(kD, 2)] = on
    if all(on): both.append(kD)
check("OP02", phase[1.41] == (True, False, False) and phase[1.42] == (False, True, True) and not both,
      "phase at 1.41 %s, at 1.42 %s, points with all three gaps: %d" % (phase[1.41], phase[1.42], len(both)))
v1 = minimize(1.5, 1.5, 1.5)[0]; v2 = minimize(1.5, 1e-9, 1e-9)[0]
check("OP03", abs(v1 - v2) < 1e-9, "V mixed %.10f, V Dirac-only %.10f" % (v1, v2))
print("%d/%d checks PASS" % (sum(res), len(res)))
