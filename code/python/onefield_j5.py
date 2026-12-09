#!/usr/bin/env python3
"""onefield_j5.py -- the one dark spinor field with the attractive current-current four-fermion interactions.

The torsion of Einstein-Cartan gravity leaves the axial-axial term +(3 kappa/16) J5.J5 (Hehl and Datta; Stage 5B, GC-HD);
the vector-vector term J.J is the other current-current contact term.  For ONE Dirac field this program
  (1) Fierz-rearranges both products into the three Lorentz-scalar pair channels with an exact Grassmann-algebra
      computation (up to two-fermion terms): J.J = 2|D_L|^2 + 2|D_R|^2 - 4|Phi|^2,  J5.J5 = 2|D_L|^2 + 2|D_R|^2 + 4|Phi|^2;
      per ordered pair of the Weyl fields (mho_L, (mho_R)^c) these are equal couplings in all channels for J5.J5 (it is
      invariant under the U(2) that mixes the two Weyl fields) and opposite sign in the Phi channel for J.J;
  (2) solves the momentum-dependent CJT ladder of code/python/onefield_cjt.py with contact couplings
      kappa_Phi = kappa_L = kappa_R = k (J5.J5) or kappa_Phi = -k, kappa_L = kappa_R = k (J.J), plus the zeugon.
Checks:
  OJ01  the two Fierz identities, with no remainder
  OJ02  J5.J5 without the zeugon (k = 1.3): the Phi-only and the Cooper-only solutions have the same energy (degenerate)
  OJ03  J5.J5 with the zeugon, lam = 0.02, 0.05, 0.1 and k = 1.1, 1.3, 1.5, Feynman and Landau: the vacuum is Phi only
  OJ04  J.J with the zeugon, lam = 0.05, k = 1.3, Feynman and Landau: the vacuum has D_L and D_R and no Phi
"""
import sys
# Grassmann engine: generators 0..3 = psi_n, 4..7 = psi^dag_n (treated as independent anticommuting symbols;
# identities hold up to two-fermion terms, which do not affect the four-fermion channel couplings)
from fractions import Fraction as Fr
import itertools
def mul(A,B):
    out={}
    for ka,va in A.items():
        for kb,vb in B.items():
            if set(ka)&set(kb): continue
            seq=list(ka+kb); sgn=1
            # bubble sort counting swaps
            for i in range(len(seq)):
                for j in range(len(seq)-1-i):
                    if seq[j]>seq[j+1]: seq[j],seq[j+1]=seq[j+1],seq[j]; sgn=-sgn
            k=tuple(seq); out[k]=out.get(k,0)+sgn*va*vb
    return {k:v for k,v in out.items() if v!=0}
def add(A,B,c=1):
    out=dict(A)
    for k,v in B.items(): out[k]=out.get(k,0)+c*v
    return {k:v for k,v in out.items() if v!=0}
psi=lambda n:{(n,):1}; dag=lambda n:{(4+n,):1}
I=1j
s0=[[1,0],[0,1]]; s1=[[0,1],[1,0]]; s2=[[0,-I],[I,0]]; s3=[[1,0],[0,-1]]
sig=[s0,s1,s2,s3]; sigb=[s0]+[[[-x for x in r] for r in m] for m in (s1,s2,s3)]
def blk(A,B):
    Z=[[0]*4 for _ in range(4)]
    for i in range(2):
        for j in range(2): Z[i][j]=A[i][j]; Z[2+i][2+j]=B[i][j]
    return Z
def bil(G):
    out={}
    for a in range(4):
        for b in range(4):
            if G[a][b]!=0: out=add(out,mul(dag(a),psi(b)),G[a][b])
    return out
eta=[1,-1,-1,-1]
def neg(m): return [[-x for x in r] for r in m]
JV=[bil(blk(sigb[mu],sig[mu])) for mu in range(4)]          # psibar gamma^mu psi, chiral basis, L upper
J5=[bil(blk(neg(sigb[mu]),sig[mu])) for mu in range(4)]     # psibar gamma^mu gamma^ch psi, gamma^ch = diag(-1,-1,1,1)
def sq(J):
    out={}
    for mu in range(4): out=add(out,mul(J[mu],J[mu]),eta[mu])
    return out
DL=add(mul(psi(0),psi(1)),mul(psi(1),psi(0)),-1)   # psi_L^T E psi_L, E=[[0,1],[-1,0]]
DR=add(mul(psi(2),psi(3)),mul(psi(3),psi(2)),-1)
DLd=add(mul(dag(1),dag(0)),mul(dag(0),dag(1)),-1)  # (psi_a psi_b)^dag = psi^dag_b psi^dag_a
DRd=add(mul(dag(3),dag(2)),mul(dag(2),dag(3)),-1)
Phi={}; Phid={}
for a in range(2):
    Phi=add(Phi,mul(dag(2+a),psi(a)))     # psi_R^dag psi_L
    Phid=add(Phid,mul(dag(a),psi(2+a)))   # psi_L^dag psi_R
cands = {"DLdDL": mul(DLd, DL), "DRdDR": mul(DRd, DR), "PhidPhi": mul(Phid, Phi)}
def decompose(O):
    res = {}
    for name, C in cands.items():
        k = next(iter(C)); res[name] = O.get(k, 0) / C[k]
    rec = {}
    for name, C in cands.items(): rec = add(rec, C, res[name])
    resid = {k: v for k, v in add(O, rec, -1).items() if abs(v) > 1e-12}
    return {k: complex(v).real for k, v in res.items()}, len(resid)
src = open(__file__.replace("onefield_j5.py", "onefield_cjt.py")).read()
exec(src.split("on = lambda")[0])
on = lambda x: abs(x) > 1e-4
res = []
def check(cid, ok, what):
    res.append(ok); print("CHECK %s %s  %s" % (cid, "PASS" if ok else "FAIL", what)); sys.stdout.flush()
fv, rv = decompose(sq(JV)); f5, r5 = decompose(sq(J5))
check("OJ01", fv == {"DLdDL": 2.0, "DRdDR": 2.0, "PhidPhi": -4.0} and f5 == {"DLdDL": 2.0, "DRdDR": 2.0, "PhidPhi": 4.0} and rv == 0 and r5 == 0,
      "J.J -> %s, J5.J5 -> %s, remainders %d, %d" % (fv, f5, rv, r5))
ker = setup(1.3, 1.3, 0.0, 0.0, False)
vP = energy(ker, *solve(ker, (0.3, 0, 0), it=3000, tol=1e-11)[:3]); vC = energy(ker, *solve(ker, (0, 0.3, 0.3), it=3000, tol=1e-11)[:3])
check("OJ02", abs(vP - vC) < 1e-8 and vP < -1e-3, "V Phi-only %.10f, V Cooper-only %.10f" % (vP, vC))
ok3 = True; worst = ""
for landau in (False, True):
    for lam in (0.02, 0.05, 0.1):
        for k in (1.1, 1.3, 1.5):
            v, m, l, r = allsol(k, k, lam, 0.0, landau)[0]
            good = on(m) and not on(l) and not on(r); ok3 &= good
            if not good: worst += " (%s,%g,%g)" % (landau, lam, k)
check("OJ03", ok3, "Phi-only vacuum at all 18 points" + (worst if worst else ""))
ok4 = True; vals = []
for landau in (False, True):
    v, m, l, r = allsol(-1.3, 1.3, 0.05, 0.0, landau)[0]; ok4 &= (not on(m)) and on(l) and on(r); vals.append((round(m, 4), round(l, 4), round(r, 4)))
check("OJ04", ok4, "vacua (M, DL, DR) Feynman, Landau: %s" % vals)
print("%d/%d checks PASS" % (sum(res), len(res)))
