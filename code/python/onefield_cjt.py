#!/usr/bin/env python3
"""onefield_cjt.py -- momentum-dependent gap equations of the ONE dark spinor field (Stage 3 rebuild).

Weyl fields chi1 = mho_L (zeugon charge 2) and chi2 = (mho_R)^c (charge -1); Lorentz-scalar mass matrix
Mm(p) = [[DL(p), M(p)], [M(p), DR(p)]] (M: Dirac gap, pair Phi; DL, DR: Cooper gaps, pairs D_L, D_R), real.
Ladder (rainbow) gap equations, Euclidean, cutoff 1, k^2 on 64 Gauss-Legendre nodes in ln k^2 on [1e-6, 1]:
  X(p) = int dk^2 k^2 [kappa_X + (f_X/2) lam_g Dbar(p,k;Mz^2)] s_X(k),   s = Mm (k^2 + Mm^2)^-1,
with f_Phi = 2, f_L = -4, f_R = -1 (OF-EXCH), kappa_Phi = kG, kappa_L = kappa_R = kD, lam_g = lam (Feynman) or 3 lam/4
(Landau), Dbar the angle-averaged zeugon propagator.  CJT energy (times 16 pi^2):
  V = int dk^2 k^2 [-2 tr ln(1 + Mm^2/k^2) + 4 tr(Mm s)] - 2 sum_ij int dp^2 p^2 s_ij (K s)_ij,
stationary exactly on the gap equations.  Gap values are reported at the smallest momentum node. Every solution is found by damped iteration from seven starting points; the
vacuum is the solution of lowest V.  Checks:
  OC01  contact alone (lam = 0): Dirac gap at kG = 1.05, none at kG = 0.95 (critical coupling 1)
  OC02  lam = 0.05, kG = 1.2, massless zeugon, Feynman and Landau: for kD from 1.30 to 1.54 the vacuum is Phi-only below
        a boundary and Cooper-only (D_L and D_R) above it; every stationary point with Phi and a Cooper gap lies higher in V
  OC03  the same with Mz^2 = 0.04 (kD 1.26 to 1.50)
  OC04  lam = 0.25, kG = 0, kD = 1.3, Feynman: the vacuum has D_R alone (the zeugon repels D_L four times more)
"""
import math
N=64
# Gauss-Legendre nodes on t=ln k^2 in [ln 1e-6, 0]
def gl(n):
    xs=[];ws=[]
    for i in range(1,n+1):
        x=math.cos(math.pi*(i-0.25)/(n+0.5))
        for _ in range(100):
            p0,p1=1.0,x
            for k in range(2,n+1): p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            dp=n*(x*p1-p0)/(x*x-1); dx=p1/dp; x-=dx
            if abs(dx)<1e-15: break
        xs.append(x); ws.append(2/((1-x*x)*dp*dp))
    return xs,ws
xs,ws=gl(N); xs,ws=map(list,zip(*sorted(zip(xs,ws)))); a,b=math.log(1e-6),0.0  # ascending k^2: index 0 is the infrared end
K2=[math.exp((b-a)/2*x+(b+a)/2) for x in xs]; W=[(b-a)/2*w*k for w,k in zip(ws,K2)]  # dk^2 = k^2 dt
def Dbar(p2,k2,mz2):
    om=p2+k2+mz2; return 2/(om+math.sqrt(max(om*om-4*p2*k2,0)))
def setup(kG,kD,lam,mz2,landau):
    lg=lam*(0.75 if landau else 1.0)
    D=[[Dbar(p,k,mz2) for k in K2] for p in K2]
    # kernel per channel: 'M' f=2, 'L' f=-4, 'R' f=-1, times lg/2
    ker={}
    for ch,kc,f in (('M',kG,2),('L',kD,-4),('R',kD,-1)):
        ker[ch]=[[ (kc+lg*f/2*D[i][j])*W[j]*K2[j] for j in range(N)] for i in range(N)]
    return ker
def smat(M,L,R,k2):
    # s = Mm (k2 + Mm^2)^-1 for real symmetric Mm=[[L,M],[M,R]]
    a11=k2+L*L+M*M; a12=L*M+M*R; a22=k2+M*M+R*R
    det=a11*a22-a12*a12
    i11,i12,i22=a22/det,-a12/det,a11/det
    s11=L*i11+M*i12; s12=L*i12+M*i22; s21=M*i11+R*i12; s22=M*i12+R*i22
    return s11,(s12+s21)/2,s22
def solve(ker,start,it=3000,tol=1e-11):
    M=[start[0]]*N; L=[start[1]]*N; R=[start[2]]*N
    for n in range(it):
        S=[smat(M[j],L[j],R[j],K2[j]) for j in range(N)]
        nM=[sum(ker['M'][i][j]*S[j][1] for j in range(N)) for i in range(N)]
        nL=[sum(ker['L'][i][j]*S[j][0] for j in range(N)) for i in range(N)]
        nR=[sum(ker['R'][i][j]*S[j][2] for j in range(N)) for i in range(N)]
        err=max(max(abs(x-y) for x,y in zip(nM,M)),max(abs(x-y) for x,y in zip(nL,L)),max(abs(x-y) for x,y in zip(nR,R)))
        M,L,R=[0.5*x+0.5*y for x,y in zip(nM,M)],[0.5*x+0.5*y for x,y in zip(nL,L)],[0.5*x+0.5*y for x,y in zip(nR,R)]
        if err<tol: break
    return M,L,R,n,err
def energy(ker,M,L,R):
    # 16 pi^2 V_CJT
    v=0
    S=[smat(M[j],L[j],R[j],K2[j]) for j in range(N)]
    for j in range(N):
        k2=K2[j]; m,l,r=M[j],L[j],R[j]
        tr2=l*l+r*r+2*m*m; det=l*r-m*m
        # tr ln(1+Mm^2/k2) = ln det(1+Mm^2/k2) = ln((k2^2 + k2*tr2 + det^2)/k2^2)
        trln=math.log((k2*k2+k2*tr2+det*det)/(k2*k2))
        s11,s12,s22=S[j]; trMs=l*s11+2*m*s12+r*s22
        v+=W[j]*k2*(-2*trln+4*trMs)
    for i in range(N):
        s11,s12,s22=S[i]
        KM=sum(ker['M'][i][j]*S[j][1] for j in range(N)); KL=sum(ker['L'][i][j]*S[j][0] for j in range(N)); KR=sum(ker['R'][i][j]*S[j][2] for j in range(N))
        v-=2*W[i]*K2[i]*(s11*KL+2*s12*KM+s22*KR)
    return v
STARTS = ((0.3, 0, 0), (0, 0.3, 0.3), (0, 0.3, -0.3), (0.3, 0.3, 0.3), (0.3, 0.3, -0.3), (0.2, 0.1, 0.1), (0.2, 0.1, -0.1))
def allsol(kG, kD, lam, mz2, landau):
    ker = setup(kG, kD, lam, mz2, landau); out = []
    for st in STARTS:
        M, L, R, n, err = solve(ker, st, it=2000, tol=1e-10)
        out.append((energy(ker, M, L, R), M[0], L[0], R[0]))
    out.sort(); return out
on = lambda x: abs(x) > 1e-4
res = []
def check(cid, ok, what):
    res.append(ok); print("CHECK %s %s  %s" % (cid, "PASS" if ok else "FAIL", what)); sys.stdout.flush()
import sys
a = allsol(1.05, 0.5, 0.0, 0.0, False)[0][1]; b = allsol(0.95, 0.5, 0.0, 0.0, False)[0][1]
check("OC01", on(a) and not on(b), "Dirac gap M(0) at kG 1.05: %.4f, at 0.95: %.2e" % (a, b))
def boundary(mz2, landau, kd0):
    seq = []; okmix = True
    for i in range(13):
        kD = kd0 + 0.02 * i; s = allsol(1.2, kD, 0.05, mz2, landau); v, m, l, r = s[0]
        seq.append("M" if on(m) and not on(l) and not on(r) else ("LR" if on(l) and on(r) and not on(m) else "?"))
        okmix &= all(x[0] > v + 1e-9 for x in s if on(x[1]) and (on(x[2]) or on(x[3])))
    k = seq.index("LR") if "LR" in seq else -1
    ok = k > 0 and all(t == "M" for t in seq[:k]) and all(t == "LR" for t in seq[k:]) and okmix
    return ok, "%s boundary at kD %.2f, phases %s, mixed points higher: %s" % ("Landau" if landau else "Feynman", kd0 + 0.02 * k, "".join(t[0] for t in seq), okmix)
okF, wF = boundary(0.0, False, 1.30); okL, wL = boundary(0.0, True, 1.30)
check("OC02", okF and okL, wF + "; " + wL)
okF, wF = boundary(0.04, False, 1.26); okL, wL = boundary(0.04, True, 1.26)
check("OC03", okF and okL, wF + "; " + wL)
v, m, l, r = allsol(0.0, 1.3, 0.25, 0.0, False)[0]
check("OC04", not on(m) and not on(l) and on(r), "vacuum M %.4f L %.4f R %.4f" % (m, l, r))
print("%d/%d checks PASS" % (sum(res), len(res)))
