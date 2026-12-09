(* ::Package:: *)
(* twoloop_kernels.wl -- PROJECT axion_composite: exact (symbolic) checks of the full two-loop functional of the
   condensation of the two dark-spinor species, the functional of which the CJT potential of the condensation
   document keeps only the pairing part.  Companion of the Rust program `twoloop`
   (code/rust/condensate/src/bin/twoloop.rs) and of code/python/twoloop_check.py.

   THE PROBLEM (repeated here so that this file is self-contained)
     Euclidean momenta, sharp cutoff k^2 <= 1.  Nambu-Gorkov field Psi = (mho_1, mho_2^c) with zeugon charges
     q1 = 2 and qbar2 = -q2 = 1.  The Lorentz-scalar pair (spin zero, even parity) is (mho_2^c)bar gamma5 mho_1.
     Inverse propagator with the pair amplitude Sigma and the wave-function factors A1, A2 (no Dirac mass):
         S^{-1}(k) = [[ i kslash A1, Sigma gamma5 ], [ -Sigma gamma5, i kslash A2 ]],   W = k^2 A1 A2 + Sigma^2.
     Two-loop exchange of one zeugon (all components):
         Phi = -(g^2/2) Int_p Int_k tr[gamma_mu Q S(k) gamma_nu Q S(p)] D_munu(p - k),
         D_munu(l) = [delta_munu - (1 - xi) l_mu l_nu/(l^2 + xi M^2)]/(l^2 + M^2)   (xi = 1 Feynman, 0 Landau).
     Its pairing part is the interaction term of the CJT potential; its normal part Phi_NN is new here:
         Phi_NN = 2 g^2 Sum_a q_a^2 Int Int v_a(k) v_a(p) T(k,p),   T = (2 k_mu p_nu - delta_munu k.p) D_munu,
     v1 = A2/W, v2 = A1/W (the coefficients of -i kslash in the normal blocks of S).

   WHAT THIS PROGRAM CHECKS (every check prints "CHECK <id> PASS|FAIL <text>")
     TLW1  Euclidean gamma matrices (gamma_4 = gamma^0, gamma_j = i gamma^j, chiral basis) obey the Clifford algebra;
           gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3 = diag(-1,-1,1,1) anticommutes with them and squares to one
     TLW2  the Nambu-Gorkov blocks S11 = -i kslash A2/W, S22 = -i kslash A1/W, S12 = -gamma5 Sigma/W,
           S21 = +gamma5 Sigma/W invert S^{-1} exactly, and det S^{-1} = W^4
     TLW3  Dirac traces: tr[gamma_mu S12(k) gamma_nu S21(p)] = 4 s(k) s(p) delta_munu (s = Sigma/W);
           tr[gamma_mu (-i kslash) gamma_nu (-i pslash)] = -4 (k_mu p_nu + k_nu p_mu - delta_munu k.p);
           T = -2 k.p/(l^2+M^2) (Feynman) and T = [-k.p - 2 (k.l)(p.l)/l^2]/(l^2+M^2) (Landau)
     TLW4  angular averages (weight (2/Pi) sin^2 theta on [0, Pi], |p| = P, |k| = K):
           <1/(a - 2PK c)> = Dbar(a) = 2/(a + sqrt(a^2 - 4P^2K^2)), <c/(a - 2PK c)> = (a Dbar - 1)/(2PK),
           <(k.l)(p.l)/(a - 2PK c)> = G(a) = a/4 - b/2 + (a b/2 - a^2/4 - P^2 K^2) Dbar(a), b = P^2 + K^2; hence
           the kernels t_F = -(w Dbar(w) - 1) and t_L = -(w Dbar(w) - 1)/2 - (2/M^2)(G(b) - G(w)), w = b + M^2,
           and the forms used by the Rust program, which have no cancellation (every term is positive, so t_F <= 0
           and t_L > 0 for M > 0):
           t_F = -P^2 K^2 Dbar(w)^2,
           t_L = M^2/(w + u) { 4 P^2 K^2 dl/(mx [(u + dl)^2 - M^4]) + [2 mn + 4 P^2 K^2/(w + u)]/(u + dl) },
           mx = max(P^2, K^2), mn = min(P^2, K^2), dl = mx - mn, u = sqrt(dl^2 + M^2 (2b + M^2)),
           (u + dl)^2 - M^4 = (dl + (dl^2 + 2 b M^2)/(u + M^2)) (u + dl + M^2);
           all four agree with the direct 30-digit angular integral of T at 5 points
     TLW5  t_L = 0 identically for a massless zeugon (both orderings of P and K): in the Landau gauge with a massless
           zeugon the normal part of the exchange vanishes for every propagator, so A = 1 is exact there; and the
           first order in M^2 is t_L = (3/2) M^2 K^2/(P^2 (P^2 - K^2)) for P > K (positive)
     TLW6  Feynman gauge, massless zeugon, first order: A(p) = 1 + (lambda_a/4)(1/2 + ln(1/p^2))
     TLW7  the functional in the variables s, v1, v2: its gradient gives the gap equations (Sigma = K s and
           A_a = 1 - lambda_a (T v_a)/(4 k^2)), and its value at a stationary point is
           Int [-4 ln(W/k^2) + 4 - 2 k^2 (A1 + A2)/W]; the same for the Dirac-mass phase,
           Int [-2 ln(W1/k^2) + 2 - 2 k^2 A1/W1], W1 = k^2 A1^2 + B1^2
     TLW8  dimensional regularization: (2/d - 1) Int k^2/(k^2+m^2)^2 = m^2 Int 1/(k^2+m^2)^2 exactly in d dimensions,
           so the paired loop at zero momentum gives the zeugon the mass^2 4 g^2 (q1 - qbar2)^2 Sigma^2 I2 (with
           F^2 = 4 Sigma^2 I2 for a constant gap this is g^2 F^2, the Higgs relation, q_Delta = q1 - qbar2 = 1); with
           the 4-d sharp cutoff the normal part carries the extra 2 g^2 (q1^2 + qbar2^2) Sigma^4 J,
           J = Int_k 1/(k^2 (k^2+Sigma^2)^2), which does not vanish for q1 = qbar2
     TLW9  the zeugon's own energy Gamma_Z(M) = (n/2) Int_l [ln(1 + M^2/l^2) - M^2/(l^2+M^2)]
           = n [ln(1+M^2) - M^2 + M^4 ln(1+1/M^2)]/(64 Pi^2) (sharp cutoff l^2 <= 1)
     TLW10 the sharp cutoff gives the normal vacuum the spurious zeugon mass^2 -10 g^2/(16 Pi^2): the 4-d average
           <2 k_mu k_nu - delta_munu k^2> = -(k^2/2) delta_munu, Int_k 1/k^2 = 1/(16 Pi^2), q1^2 + qbar2^2 = 5

   HOW TO RUN:  wolframscript -file code/wolfram/twoloop_kernels.wl
   It writes reports/twoloop_wolfram.txt.
*)

root = FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
out = {"# twoloop_kernels.wl (Wolfram Language) -- exact checks of the full two-loop functional"};
check[id_, ok_, text_] := (AppendTo[out, "CHECK " <> id <> " " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text];
   Print[Last[out]]);
t0 = AbsoluteTime[];
zeroRat[e_] := Union[Flatten[{Together[e]}]] === {0};   (* exact zero test for rational functions *)
(* zero test for expressions with logarithms of POSITIVE quantities: under the stated assumptions every argument of
   Log is positive, so Log[x/y] = Log[x] - Log[y] (PowerExpand) is valid *)
logZero[e_, as_] := Simplify[PowerExpand[e /. Log[z_] :> Log[Together[z]]], as] === 0;

(* ---------------------------------------------------------------- TLW1 gamma matrices *)
pauli = {IdentityMatrix[2], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
z2 = ConstantArray[0, {2, 2}];
gM[0] = ArrayFlatten[{{z2, pauli[[1]]}, {pauli[[1]], z2}}];            (* Minkowski gamma^0, chiral basis *)
gM[j_] := ArrayFlatten[{{z2, pauli[[j + 1]]}, {-pauli[[j + 1]], z2}}];  (* Minkowski gamma^j *)
gE = {I gM[1], I gM[2], I gM[3], gM[0]};                                  (* Euclidean gamma_1..3, gamma_4 *)
g5 = I gM[0].gM[1].gM[2].gM[3];
id4 = IdentityMatrix[4];
cliff = And @@ Flatten[Table[gE[[m]].gE[[n]] + gE[[n]].gE[[m]] == 2 KroneckerDelta[m, n] id4, {m, 4}, {n, 4}]];
g5ok = g5 == DiagonalMatrix[{-1, -1, 1, 1}] && g5.g5 == id4 && And @@ Table[gE[[m]].g5 + g5.gE[[m]] == 0 id4, {m, 4}];
check["TLW1", cliff && g5ok,
  "exact: Euclidean gammas (gamma_4 = gamma^0, gamma_j = i gamma^j, chiral basis) obey {gamma_mu, gamma_nu} = 2 delta; gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3 = diag(-1,-1,1,1) anticommutes with them and squares to 1"];

(* ---------------------------------------------------------------- TLW2 Nambu-Gorkov inverse *)
kv = {k1, k2, k3, k4}; pv = {p1, p2, p3, p4};
slash[v_] := Sum[v[[m]] gE[[m]], {m, 4}];
ksq = kv.kv;
W = ksq A1 A2 + Sg^2;
Sinv = ArrayFlatten[{{I A1 slash[kv], Sg g5}, {-Sg g5, I A2 slash[kv]}}];
S11c = -I slash[kv] A2/W; S22c = -I slash[kv] A1/W; S12c = -g5 Sg/W; S21c = g5 Sg/W;
Sc = ArrayFlatten[{{S11c, S12c}, {S21c, S22c}}];
invOK = zeroRat[Sinv.Sc - IdentityMatrix[8]];
detOK = Expand[Det[Sinv] - W^4] === 0;
check["TLW2", invOK && detOK,
  "exact (symbolic k, A1, A2, Sigma): S11 = -i kslash A2/W, S22 = -i kslash A1/W, S12 = -gamma5 Sigma/W, S21 = +gamma5 Sigma/W invert S^{-1} = [[i kslash A1, Sigma gamma5], [-Sigma gamma5, i kslash A2]], and det S^{-1} = W^4, W = k^2 A1 A2 + Sigma^2"];

(* ---------------------------------------------------------------- TLW3 traces and the contraction T *)
(* anomalous blocks at two momenta: S12(k) = -gamma5 sk, S21(p) = +gamma5 sp *)
trAA = Table[Tr[gE[[m]].(-g5 sk).gE[[n]].(g5 sp)], {m, 4}, {n, 4}];
aaOK = zeroRat[trAA - 4 sk sp id4];
trNN = Table[Tr[gE[[m]].(-I slash[kv]).gE[[n]].(-I slash[pv])], {m, 4}, {n, 4}];
kp = kv.pv;
nnOK = zeroRat[trNN + 4 (Outer[Times, kv, pv] + Outer[Times, pv, kv] - kp id4)];
lv = pv - kv; lsq = lv.lv;
Dmn[xi_] := (id4 - (1 - xi) Outer[Times, lv, lv]/(lsq + xi MM))/(lsq + MM);
Tof[xi_] := Sum[(2 kv[[m]] pv[[n]] - KroneckerDelta[m, n] kp) Dmn[xi][[m, n]], {m, 4}, {n, 4}];
tFok = zeroRat[Tof[1] - (-2 kp/(lsq + MM))];
tLok = zeroRat[Tof[0] - (-kp - 2 (kv.lv) (pv.lv)/lsq)/(lsq + MM)];
(* and the normalization: -(g^2/2) times the trace of the normal blocks gives +2 g^2 q^2 v v T *)
normOK = zeroRat[Sum[-(1/2) trNN[[m, n]] Dmn[1][[m, n]], {m, 4}, {n, 4}] - 2 Tof[1]] &&
   zeroRat[Sum[-(1/2) trNN[[m, n]] Dmn[0][[m, n]], {m, 4}, {n, 4}] - 2 Tof[0]];
check["TLW3", aaOK && nnOK && tFok && tLok && normOK,
  "exact: tr[gamma_mu S12(k) gamma_nu S21(p)] = 4 s(k) s(p) delta_munu; tr[gamma_mu(-i kslash)gamma_nu(-i pslash)] = -4(k_mu p_nu + k_nu p_mu - delta k.p); T = -2 k.p/(l^2+M^2) (Feynman), [-k.p - 2(k.l)(p.l)/l^2]/(l^2+M^2) (Landau); -(1/2) tr D = 2 T in both gauges"];

(* ---------------------------------------------------------------- TLW4 angular averages and the kernels *)
avg[f_] := Integrate[(2/Pi) Sin[th]^2 f, {th, 0, Pi}, Assumptions -> Pp > 0 && Kk > 0 && a > 2 Pp Kk];
DbarS[a_] := 2/(a + Sqrt[a^2 - 4 Pp^2 Kk^2]);
av0 = avg[1/(a - 2 Pp Kk Cos[th])];
av1 = avg[Cos[th]/(a - 2 Pp Kk Cos[th])];
av0ok = Simplify[av0 - DbarS[a], Pp > 0 && Kk > 0 && a > 2 Pp Kk] === 0;
av1ok = Simplify[av1 - (a DbarS[a] - 1)/(2 Pp Kk), Pp > 0 && Kk > 0 && a > 2 Pp Kk] === 0;
(* (k.l)(p.l) with |p| = Pp, |k| = Kk, k.p = Pp Kk c:  (Pp Kk c - Kk^2)(Pp^2 - Pp Kk c);  x = 2 Pp Kk c *)
bb = Pp^2 + Kk^2;
numN = Expand[(Pp Kk c - Kk^2) (Pp^2 - Pp Kk c)];
numX = Expand[numN /. c -> x/(2 Pp Kk)];
{quo, rem} = PolynomialQuotientRemainder[numX, a - x, x];
(* <x> = 0, so <N/(a - x)> = <quo> + rem <1/(a-x)>, quo linear in x *)
quoMean = quo /. x -> 0;
Gsym[aa_] := aa/4 - bb/2 + (aa bb/2 - aa^2/4 - Pp^2 Kk^2) DbarS[aa];
gOK = Simplify[quoMean + rem DbarS[a] - Gsym[a]] === 0 && Exponent[quo, x] == 1;
(* the closed kernels, and the forms of the Rust program, against the direct angular integral of T *)
dbN[aa_, p2_, k2_] := 2/(aa + Sqrt[aa^2 - 4 p2 k2]);
tFc[p2_, k2_, m2_] := Module[{w = p2 + k2 + m2}, -(w dbN[w, p2, k2] - 1)];
Gn[aa_, p2_, k2_] := aa/4 - (p2 + k2)/2 + (aa (p2 + k2)/2 - aa^2/4 - p2 k2) dbN[aa, p2, k2];
tLc[p2_, k2_, m2_] := Module[{w = p2 + k2 + m2, b = p2 + k2},
   -(w dbN[w, p2, k2] - 1)/2 - (2/m2) (Gn[b, p2, k2] - Gn[w, p2, k2])];
tFr[p2_, k2_, m2_] := -p2 k2 dbN[p2 + k2 + m2, p2, k2]^2;
tLr[p2_, k2_, m2_] := Module[{mx = Max[p2, k2], mn = Min[p2, k2], b = p2 + k2, w, dl, u, q},
   w = b + m2; dl = mx - mn; u = Sqrt[dl^2 + m2 (2 b + m2)];
   q = (dl + (dl^2 + 2 b m2)/(u + m2)) (u + dl + m2);       (* (u + dl)^2 - m2^2 without cancellation *)
   m2/(w + u) (4 p2 k2 dl/(mx q) + (2 mn + 4 p2 k2/(w + u))/(u + dl))];
direct[p2_, k2_, m2_, xi_] := Module[{pp = {Sqrt[p2], 0, 0, 0}, kk, ll, f},
   kk = {Sqrt[k2] Cos[th], Sqrt[k2] Sin[th], 0, 0}; ll = pp - kk;
   f = If[xi == 1, -2 kk.pp/(ll.ll + m2), (-kk.pp - 2 (kk.ll) (pp.ll)/(ll.ll))/(ll.ll + m2)];
   NIntegrate[(2/Pi) Sin[th]^2 f, {th, 0, Pi}, WorkingPrecision -> 30, PrecisionGoal -> 20, MaxRecursion -> 30]];
pts = {{3/10, 7/10, 69/1000}, {1/100, 1/2, 4843/1000000}, {1/2, 1/2, 1/100}, {9/10, 1/1000, 1/50}, {1/20, 3/40, 1/5}};
dirF = Table[direct[q[[1]], q[[2]], q[[3]], 1], {q, pts}];
dirL = Table[direct[q[[1]], q[[2]], q[[3]], 0], {q, pts}];
devF = Max[Table[Abs[dirF[[i]] - N[tFc @@ pts[[i]], 30]], {i, Length[pts]}]];
devL = Max[Table[Abs[dirL[[i]] - N[tLc @@ pts[[i]], 30]], {i, Length[pts]}]];
devFr = Max[Table[Abs[dirF[[i]] - N[tFr @@ pts[[i]], 30]], {i, Length[pts]}]];
devLr = Max[Table[Abs[dirL[[i]] - N[tLr @@ pts[[i]], 30]], {i, Length[pts]}]];
devAll = Max[devF, devL, devFr, devLr];
tLpos = And @@ Table[N[tLr @@ q, 30] > 0, {q, pts}];
check["TLW4", av0ok && av1ok && gOK && devAll < 10^-18 && tLpos,
  "exact: <1/(a-2PKc)> = Dbar(a) = 2/(a+sqrt(a^2-4P^2K^2)), <c/(a-2PKc)> = (a Dbar-1)/(2PK), <(k.l)(p.l)/(a-2PKc)> = G(a) = a/4 - b/2 + (ab/2 - a^2/4 - P^2K^2) Dbar(a); the kernels t_F = -(w Dbar(w)-1), t_L = -(w Dbar(w)-1)/2 - (2/M^2)(G(b)-G(w)) (w = b + M^2) equal the direct 30-digit angular integrals of T at 5 points to better than 1e-18; the Rust forms t_F = -P^2K^2 Dbar(w)^2 and t_L = M^2/(w+u){4P^2K^2 dl/(mx[(u+dl)^2-M^4]) + [2mn + 4P^2K^2/(w+u)]/(u+dl)} (u = sqrt(dl^2 + M^2(2b+M^2)), dl = |P^2-K^2|) have no cancellation, and t_L > 0"];

(* ---------------------------------------------------------------- TLW5 t_L = 0 for a massless zeugon *)
tLsym = -(w DbarS[w] - 1)/2 - (2/mz) (Gsym[bb] - Gsym[w]) /. w -> bb + mz;
lim1 = Simplify[Limit[tLsym, mz -> 0, Assumptions -> Pp > Kk > 0], Pp > Kk > 0];
lim2 = Simplify[Limit[tLsym, mz -> 0, Assumptions -> Kk > Pp > 0], Kk > Pp > 0];
lim3 = Simplify[Limit[tLsym/mz, mz -> 0, Assumptions -> Pp > Kk > 0] - (3/2) Kk^2/(Pp^2 (Pp^2 - Kk^2)), Pp > Kk > 0];
check["TLW5", lim1 === 0 && lim2 === 0 && lim3 === 0,
  "exact: lim_{M->0} t_L = 0 for P > K and for K > P: with a massless zeugon in the Landau gauge the normal part of the exchange vanishes for every propagator (A = 1 exactly); first order: t_L = (3/2) M^2 K^2/(P^2(P^2-K^2)) + O(M^4) for P > K (positive, so the Landau-gauge A is below 1)"];

(* ---------------------------------------------------------------- TLW6 first-order Feynman wave-function factor *)
(* t_F at M = 0 is -min/max; v = 1/k^2: A - 1 = (lambda_a/(4 p^2)) Int_0^1 dk2 k2 (min/max)/k2 *)
aFirst = (la/(4 pp2)) (Integrate[kk2/pp2, {kk2, 0, pp2}, Assumptions -> 0 < pp2 < 1] +
     Integrate[pp2/kk2, {kk2, pp2, 1}, Assumptions -> 0 < pp2 < 1]);
check["TLW6", Simplify[aFirst - (la/4) (1/2 + Log[1/pp2]), 0 < pp2 < 1] === 0,
  "exact: Feynman gauge, massless zeugon, first order: A(p) = 1 + (lambda_a/4)(1/2 + ln(1/p^2)) (t_F = -min/max, v = 1/k^2)"];

(* ---------------------------------------------------------------- TLW7 gradient and stationary value *)
asP = kq > 0 && A1 > 0 && A2 > 0 && Element[Sg, Reals];
fS = 4 Log[kq (kq v1 v2 + s^2)] + 8 - 4 kq (v1 + v2);
Wq = kq A1 A2 + Sg^2;
sub = {s -> Sg/Wq, v1 -> A2/Wq, v2 -> A1/Wq};
g1 = zeroRat[(D[fS, s]/8 /. sub) - Sg];                 (* Sigma = K s *)
g2 = zeroRat[(D[fS, v1]/(4 kq) /. sub) + 1 - A1];      (* d/dv1: 4 k^2 (A1 - 1) + lambda_1 T v1 = 0 *)
g3 = zeroRat[(D[fS, v2]/(4 kq) /. sub) + 1 - A2];
stat = logZero[(fS - 4 s Sg - 2 kq (v1 (A1 - 1) + v2 (A2 - 1)) /. sub) - (-4 Log[Wq/kq] + 4 - 2 kq (A1 + A2)/Wq), asP];
(* Dirac-mass phase of one species: f = 2 ln(k^2 (k^2 v^2 + u^2)) + 4 - 4 k^2 v, u = B/W1, v = A/W1 *)
asM = kq > 0 && Aa > 0 && Element[Bb, Reals];
fM = 2 Log[kq (kq vv^2 + uu^2)] + 4 - 4 kq vv;
W1 = kq Aa^2 + Bb^2;
subM = {uu -> Bb/W1, vv -> Aa/W1};
mA = zeroRat[(D[fM, uu]/4 /. subM) - Bb];                (* 4 B = lambda_1 (d u) *)
mB = zeroRat[(D[fM, vv]/(4 kq) /. subM) + 1 - Aa];
statM = logZero[(fM - 2 kq vv (Aa - 1) - 2 uu Bb /. subM) - (-2 Log[W1/kq] + 2 - 2 kq Aa/W1), asM];
check["TLW7", g1 && g2 && g3 && stat && mA && mB && statM,
  "exact: with s = Sigma/W, v1 = A2/W, v2 = A1/W the gradient of f = 4 ln(k^2(k^2 v1 v2 + s^2)) + 8 - 4k^2(v1+v2) gives Sigma = K s and A_a = 1 - lambda_a (T v_a)/(4k^2), and the stationary value is -4 ln(W/k^2) + 4 - 2k^2(A1+A2)/W; Dirac-mass phase: B = (lambda_a/4)(d u), value -2 ln(W1/k^2) + 2 - 2k^2 A1/W1"];

(* ---------------------------------------------------------------- TLW8 dimensional regularization and the Meissner mass *)
(* Int d^dk/(2pi)^d (k^2)^aa/(k^2+m^2)^bb = Gamma(bb-aa-d/2) Gamma(aa+d/2)/((4pi)^(d/2) Gamma(bb) Gamma(d/2)) (m^2)^(d/2+aa-bb) *)
Idr[aa_, bb_] := Gamma[bb - aa - d/2] Gamma[aa + d/2]/((4 Pi)^(d/2) Gamma[bb] Gamma[d/2]) (m2s)^(d/2 + aa - bb);
dimOK = FullSimplify[(2/d - 1) Idr[1, 2] - m2s Idr[0, 2], m2s > 0 && 0 < d < 4] === 0;
qa = 2; qb = 1;
chargeOK = 4 (qa^2 + qb^2) - 8 qa qb == 4 (qa - qb)^2 == 4;
(* sharp 4-d cutoff, constant gap: the normal part of the loop at zero momentum is 10 g^2 Int_k [1/k^2 - k^2/(k^2+S^2)^2] *)
sharpNN = Integrate[kk2 (1/kk2 - kk2/(kk2 + S2)^2), {kk2, 0, 1}, Assumptions -> S2 > 0];
I2t = Integrate[kk2/(kk2 + S2)^2, {kk2, 0, 1}, Assumptions -> S2 > 0];
Jt = Integrate[kk2/(kk2 (kk2 + S2)^2), {kk2, 0, 1}, Assumptions -> S2 > 0];
sharpOK = Simplify[sharpNN - (2 S2 I2t + S2^2 Jt), S2 > 0] === 0;
check["TLW8", dimOK && chargeOK && sharpOK,
  "exact: (2/d-1) Int k^2/(k^2+m^2)^2 = m^2 Int 1/(k^2+m^2)^2 in d dimensions, so the zero-momentum loop is 4 g^2 (q1^2+qbar2^2) S^2 I2 - 8 g^2 q1 qbar2 S^2 I2 = 4 g^2 (q1-qbar2)^2 S^2 I2 (= g^2 F^2 with F^2 = 4 S^2 I2 for a constant gap); with the sharp 4-d cutoff Int [1/k^2 - k^2/(k^2+S^2)^2] = 2 S^2 I2 + S^4 J, an extra term that does not vanish for q1 = qbar2"];

(* ---------------------------------------------------------------- TLW9 the zeugon's own energy *)
gz = Integrate[x (Log[1 + M2/x] - M2/(x + M2)), {x, 0, 1}, Assumptions -> M2 > 0];
gzOK = Simplify[gz - (1/2) (Log[1 + M2] - M2 + M2^2 Log[1 + 1/M2]), M2 > 0] === 0;
check["TLW9", gzOK,
  "exact: Int_0^1 dl^2 l^2 [ln(1+M^2/l^2) - M^2/(l^2+M^2)] = [ln(1+M^2) - M^2 + M^4 ln(1+1/M^2)]/2, so Gamma_Z(M) = n [ln(1+M^2) - M^2 + M^4 ln(1+1/M^2)]/(64 pi^2) for n polarizations (sharp cutoff l^2 <= 1)"];

(* ---------------------------------------------------------------- TLW10 the spurious zeugon mass of the sharp cutoff *)
(* <k_mu k_nu> = delta k^2/4 in 4 dimensions *)
kkavg = Integrate[(2/Pi) Sin[th]^2 Cos[th]^2, {th, 0, Pi}];  (* <khat_1^2> = 1/4 *)
spur = 4 (2 kkavg - 1);                                        (* the factor of delta_munu k^2 in tr[gamma k gamma k] *)
check["TLW10", kkavg == 1/4 && spur == -2 && (-1/2) 4 (qa^2 + qb^2) == -10,
  "exact: <khat_mu khat_nu> = delta/4 in 4 dimensions, so the normal part of the loop at zero momentum is -2 g^2 Sum_a q_a^2 Int_k k^2 v_a^2; in the normal vacuum (v = 1/k^2) this is -10 g^2 Int_k 1/k^2 = -10 g^2/(16 pi^2): a spurious, tachyonic zeugon mass^2 of the sharp cutoff (zero in a gauge-invariant regularization)"];

npass = Count[out, z_String /; StringContainsQ[z, " PASS "]];
nfail = Count[out, z_String /; StringContainsQ[z, " FAIL "]];
AppendTo[out, "# SUMMARY " <> ToString[npass] <> " PASS, " <> ToString[nfail] <> " FAIL; " <>
   ToString[Round[AbsoluteTime[] - t0, 0.1]] <> " s"];
Print[Last[out]];
Export[FileNameJoin[{root, "reports", "twoloop_wolfram.txt"}], StringRiffle[out, "\n"] <> "\n", "Text"];
