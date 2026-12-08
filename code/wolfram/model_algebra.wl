(* ::Package:: *)
(* model_algebra.wl -- PROJECT axion_composite, Stage 2: the exact algebra of the model.

   WHAT THIS PROGRAM CHECKS (every check prints "CHECK <id> PASS|FAIL <text>")
     MA01  the Dirac matrices of the chiral basis obey the Clifford relation, and the chirality
           matrix is gch = i g0 g1 g2 g3 = diag(-1,-1,1,1)
     MA02  the pair matrices Sing = C.gch and C are antisymmetric and Lorentz invariant:
           S^T.Sing.S = Sing and S^T.C.S = C for exact elements S of SL(2,C)
     MA03  parity: g0^T.Sing.g0 = +Sing (the pair Y1^T Sing Y2 is a scalar, 0^+) and
           g0^T.C.g0 = -C (the pair Y1^T C Y2 is a pseudoscalar, 0^-)
     MA04  the Peccei-Quinn rotation Y -> exp(-i a gch) Y turns Sing into
           cos(2a) Sing - i sin(2a) C: it rotates the scalar pair into the pseudoscalar pair;
           with the convention of the documents, Y -> exp(+i a gch) Y, the sign of the C term is +
     MA05  Fierz rearrangement of the current-current product (Yb1 g^mu Y1)(Yb2 g_mu Y2) into
           particle-particle channels: the coefficients of the scalar (Sing) and pseudoscalar (C)
           channels are equal and positive, so that one-zeugon exchange,
           L_eff = -(g^2 q1 q2 / M^2) (Yb1 g Y1)(Yb2 g Y2), is ATTRACTIVE in the spin-zero pair
           channel exactly when q1 q2 < 0
     MA06  gauge and gravitational anomalies of U(1)_zeta with charges q1 = +2, q2 = -1 (both
           vector-like): Tr Q^3 = 0, Tr Q = 0 over the left-handed Weyl fields; the mixed anomaly
           of the global U(1)_PQ with U(1)_zeta^2 and with gravity is NOT zero (values printed)
     MA07  the single-Dirac-field theorem: for one Dirac field with chiral charges (qL, qR) under
           one U(1), the three requirements (i) no anomaly, (ii) attraction in the pair channel
           psibar_R psi_L (qL qR > 0), (iii) a charged condensate (qL - qR != 0) have no common
           solution, so at least two Dirac fields are needed
     MA08  the breaking pattern: the condensates Delta_LL = Y1L^T E Y2L and Delta_RR carry the
           charges (zeta, D, D3, PQ) = (1, 2, 0, +2) and (1, 2, 0, -2); the generators that leave
           them invariant span a 2-dimensional space (D3 and D - 2 zeta): two of the four U(1)s
           are broken, one Goldstone mode is eaten by the zeugon and one (the axion) remains
     MA09  parity exchanges Delta_LL and Delta_RR, so the axion direction theta_L - theta_R is
           parity-odd (a pseudoscalar) and the eaten direction theta_L + theta_R is parity-even
     MA10  custodial selection rule: the unbroken U(1)_D3 forbids the same-species condensates
           Y1^T Sing Y1 and Y2^T Sing Y2 (D3 charge +2 and -2); the only allowed spin-zero
           condensate has zeta-charge q1 + q2 = 1, so the zeugon mass is fixed by it alone and
           rho_zeta = 1; a same-species admixture would change rho_zeta (value printed)
     MA13  corrected group {zeta, D3, PQ, A3}: redundancy of the old basis, kernel, unbroken subgroup, anomalies,
           same-species repulsion; MA13e: the remaining traces with D3 (Tr zeta D3 PQ = 6, Tr zeta D3 A3 = 2 are
           NOT zero) and the 't Hooft traces of the unbroken A3 x D3 (all zero)
     MA11  darkness: the zeugon-photon kinetic mixing at one loop is proportional to
           Sum_f q_zeta(f) Q_em(f) over all fermions; it is exactly zero (the dark spinors have no
           electric charge and the fermions of the Standard Model have no zeta charge)

   HOW TO RUN
       wolframscript -file code/wolfram/model_algebra.wl
   It writes reports/model_algebra_wolfram.txt.  Everything is exact (rational and Gaussian
   rational arithmetic, symbolic trigonometry); no floating-point number is used.
*)

out = {};
check[id_, ok_, text_] := AppendTo[out, "CHECK " <> id <> " " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text];
note[text_] := AppendTo[out, "  " <> text];

(* ---------- the conventions of the project: chiral Dirac matrices ---------- *)
s0 = IdentityMatrix[2]; s1 = {{0, 1}, {1, 0}}; s2 = {{0, -I}, {I, 0}}; s3 = {{1, 0}, {0, -1}};
sig = {s0, s1, s2, s3}; sigbar = {s0, -s1, -s2, -s3};
blk[a_, b_, c_, d_] := ArrayFlatten[{{a, b}, {c, d}}];
z2 = ConstantArray[0, {2, 2}];
g = Table[blk[z2, sig[[m]], sigbar[[m]], z2], {m, 4}];          (* g[[1]] = gamma^0, ... *)
eta = DiagonalMatrix[{1, -1, -1, -1}];
gch = I g[[1]].g[[2]].g[[3]].g[[4]];
Cm = I g[[3]].g[[1]];                                            (* C = i gamma^2 gamma^0 *)
Sing = Cm.gch;
id4 = IdentityMatrix[4];
zero4 = ConstantArray[0, {4, 4}];

check["MA01", And @@ Flatten[Table[g[[m]].g[[n]] + g[[n]].g[[m]] == 2 eta[[m, n]] id4, {m, 4}, {n, 4}]] &&
   gch == DiagonalMatrix[{-1, -1, 1, 1}],
  "Clifford relation {g^m,g^n} = 2 eta^mn and gch = diag(-1,-1,1,1)"];

(* exact elements of SL(2,C) with Gaussian-rational entries (determinant checked) *)
Mlist = {{{2, 1}, {1, 1}}, {{1, I}, {0, 1}}, {{1 + I, 0}, {0, (1 - I)/2}}, {{3, 2 + I}, {1 - I, (4 - I)/3}}};
Mlist = Select[Mlist, Simplify[Det[#]] == 1 &];
Sof[M_] := blk[Inverse[ConjugateTranspose[M]], z2, z2, M];     (* S = diag(M~, M) *)
check["MA02",
  Length[Mlist] >= 3 && Transpose[Sing] == -Sing && Transpose[Cm] == -Cm &&
   And @@ Table[Simplify[Transpose[Sof[M]].Sing.Sof[M] - Sing] == zero4 &&
      Simplify[Transpose[Sof[M]].Cm.Sof[M] - Cm] == zero4, {M, Mlist}],
  "Sing and C antisymmetric; S^T Sing S = Sing, S^T C S = C for " <> ToString[Length[Mlist]] <> " exact SL(2,C) elements"];

check["MA03", Transpose[g[[1]]].Sing.g[[1]] == Sing && Transpose[g[[1]]].Cm.g[[1]] == -Cm,
  "parity: g0^T Sing g0 = +Sing (scalar pair), g0^T C g0 = -C (pseudoscalar pair)"];

U[a_] := MatrixExp[-I a gch];
(* the documents write the PQ rotation as Uplus[a] = exp(+i a gch); it gives the opposite sign of the C term *)
Uplus[a_] := MatrixExp[I a gch];
check["MA04", Simplify[Transpose[U[a]].Sing.U[a] - (Cos[2 a] Sing - I Sin[2 a] Cm)] == zero4 &&
   Simplify[Transpose[Uplus[a]].Sing.Uplus[a] - (Cos[2 a] Sing + I Sin[2 a] Cm)] == zero4,
  "PQ rotation: U = exp(-i a gch) gives U^T Sing U = cos(2a) Sing - i sin(2a) C; U = exp(+i a gch) (convention of the documents) gives cos(2a) Sing + i sin(2a) C"];

(* ---------- MA05: Fierz rearrangement into particle-particle channels ----------
   Grassmann monomials are ordered as psibar1_a psi1_b psibar2_c psi2_d.
   LHS: (psibar1 g^mu psi1)(psibar2 g_mu psi2)  -> T[a,b,c,d] = Sum_mu eta_mumu g^mu_ab g^mu_cd.
   Channel X: Delta_X = psi1^T Q_X psi2, Delta_X^dagger = psibar2 P_X psibar1^T with
   P_X = g0 . ConjugateTranspose[Q_X] . Transpose[g0] (from psi^dagger = psibar g0).
   Delta_Y^dagger Delta_X = Sum (P_Y)_ca (Q_X)_bd psibar2_c psibar1_a psi1_b psi2_d and the
   reordering to psibar1_a psi1_b psibar2_c psi2_d needs an even number of exchanges (sign +).
   We solve T = Sum_{X,Y} c[Y,X] (P_Y)_ca (Q_X)_bd for the 256 coefficients c, exactly. *)
sigmn = Flatten[Table[I/2 (g[[m]].g[[n]] - g[[n]].g[[m]]), {m, 4}, {n, m + 1, 4}], 1];
Gam = Join[{id4, gch}, g, Table[g[[m]].gch, {m, 4}], sigmn];
Q = Table[Cm.G, {G, Gam}];
P = Table[g[[1]].ConjugateTranspose[q].Transpose[g[[1]]], {q, Q}];
T = Table[Sum[eta[[m, m]] g[[m, a, b]] g[[m, c, d]], {m, 4}], {a, 4}, {b, 4}, {c, 4}, {d, 4}];
cs = Array[cc, {16, 16}];
rhs = Table[Sum[cc[y, x] P[[y, c, a]] Q[[x, b, d]], {x, 16}, {y, 16}], {a, 4}, {b, 4}, {c, 4}, {d, 4}];
sol = Solve[Flatten[T] == Flatten[rhs], Flatten[cs]];
csol = cs /. First[sol];
(* index 1 = C (pseudoscalar pair, Gam = 1), index 2 = C gch = Sing (scalar pair) *)
cP = csol[[1, 1]]; cS = csol[[2, 2]];
crossSP = {csol[[1, 2]], csol[[2, 1]]};
check["MA05", Length[sol] == 1 && cS == cP && cS > 0 && crossSP == {0, 0},
  "Fierz: coefficient of Delta_S^+ Delta_S = coefficient of Delta_P^+ Delta_P = " <> ToString[InputForm[cS]] <>
   ", no S-P cross term; one-zeugon exchange attracts in the spin-0 channel iff q1 q2 < 0"];
note["nonzero Fierz coefficients {Y, X, c[Y,X]} (1:C, 2:Sing, 3-6:C g^mu, 7-10:C g^mu gch, 11-16:C sigma^mn): " <>
   ToString[InputForm[Select[Flatten[Table[{y, x, csol[[y, x]]}, {y, 16}, {x, 16}], 1], #[[3]] =!= 0 &]]]];

(* ---------- MA05b: the same bookkeeping for the particle-antiparticle channel ----------
   Validation of the sign rules: (psibar1 G_X psi2)(psibar2 G_Y psi1) has the monomial
   psibar1_a psi2_d psibar2_c psi1_b, whose reordering to psibar1_a psi1_b psibar2_c psi2_d is odd
   (sign -1).  For one species (psi1 = psi2 = psi) the coefficient of (psibar psi)(psibar psi) must come
   out NEGATIVE (k_SS = -1, the textbook Fierz coefficient with the Grassmann sign), so that
   L_eff = -(g^2 q^2/(2 M^2)) (psibar g psi)^2 contains +(g^2 q^2/(2 M^2)) (psibar psi)^2: vector exchange
   ATTRACTS a particle and an antiparticle of the same species, whatever the sign of q (as the Coulomb
   force attracts an electron and a positron).  This is the known result that the sign rules must give. *)
ks = Array[kk, {16, 16}];
rhs2 = Table[Sum[-kk[x, y] Gam[[x, a, d]] Gam[[y, c, b]], {x, 16}, {y, 16}], {a, 4}, {b, 4}, {c, 4}, {d, 4}];
sol2 = Solve[Flatten[T] == Flatten[rhs2], Flatten[ks]];
ksol = ks /. First[sol2];
check["MA05b", Length[sol2] == 1 && ksol[[1, 1]] == -1 && ksol[[2, 2]] == 1,
  "particle-antiparticle Fierz: k_SS = " <> ToString[ksol[[1, 1]]] <> ", k(gch,gch) = " <> ToString[ksol[[2, 2]]] <>
   " (i.e. -[(psibar psi)^2 - (psibar gch psi)^2]): vector exchange attracts particle and antiparticle; sign rules validated"];

(* ---------- MA06: anomalies ---------- *)
q1 = 2; q2 = -1;
(* left-handed Weyl fields: Y1L, (Y1R)^c, Y2L, (Y2R)^c ; charges {zeta, D, D3, PQ} *)
weyl = {{q1, 1, 1, 1}, {-q1, -1, -1, 1}, {q2, 1, -1, 1}, {-q2, -1, 1, 1}};
zt = weyl[[All, 1]]; pq = weyl[[All, 4]];
anZ3 = Total[zt^3]; anZ = Total[zt]; anPQZZ = Total[pq zt^2]; anPQ = Total[pq]; anZPQPQ = Total[zt pq^2];
check["MA06", anZ3 == 0 && anZ == 0 && anZPQPQ == 0,
  "U(1)_zeta anomaly-free: Tr Q^3 = " <> ToString[anZ3] <> ", Tr Q = " <> ToString[anZ] <>
   ", Tr Q PQ^2 = " <> ToString[anZPQPQ] <> "; global PQ anomalies: Tr PQ Q^2 = " <> ToString[anPQZZ] <>
   ", Tr PQ (gravity) = " <> ToString[anPQ]];

(* ---------- MA07: one Dirac field cannot do it ---------- *)
(* LH Weyl charges a = qL, b = -qR.  (i) a^3 + b^3 == 0 && a + b == 0; (ii) qL qR > 0; (iii) qL != qR *)
r7 = Reduce[aa^3 + (-bb)^3 == 0 && aa - bb == 0 && aa bb > 0 && aa != bb, {aa, bb}, Reals];
check["MA07", r7 === False,
  "one Dirac field, one U(1): anomaly freedom + attraction (qL qR > 0) + charged condensate (qL != qR) has no solution"];

(* ---------- MA08: breaking pattern ---------- *)
chLL = {q1 + q2, 2, 0, 2}; chRR = {q1 + q2, 2, 0, -2};    (* charges of Delta_LL, Delta_RR under {zeta,D,D3,PQ} *)
Mch = Transpose[{chLL, chRR}];                               (* 4 generators x 2 phases *)
unbroken = NullSpace[Transpose[Mch]];
check["MA08", MatrixRank[Mch] == 2 && Length[unbroken] == 2,
  "rank of the charge matrix = " <> ToString[MatrixRank[Mch]] <> " (two U(1) broken), unbroken combinations " <>
   ToString[unbroken] <> " in the basis {zeta, D, D3, PQ} (D3 and D - 2 zeta)"];

(* ---------- MA09: parity of the two Goldstone directions ---------- *)
Ppar = {{0, 1}, {1, 0}};                                     (* Delta_LL <-> Delta_RR *)
axionDir = {1, -1}; eatenDir = {1, 1};
(* a generator with charges (cL, cR) on (Delta_LL, Delta_RR) shifts the phases by (cL, cR);
   the zeta generator (1,1) must be orthogonal to the axion direction, and the PQ generator (2,-2)
   orthogonal to the eaten direction *)
check["MA09", Ppar.axionDir == -axionDir && Ppar.eatenDir == eatenDir &&
   {chLL[[1]], chRR[[1]]}.axionDir == 0 && {chLL[[4]], chRR[[4]]}.eatenDir == 0,
  "parity-odd axion direction theta_L - theta_R (shifted by PQ only); parity-even eaten direction theta_L + theta_R (shifted by zeta)"];

(* ---------- MA10: custodial selection rule and rho_zeta ---------- *)
d3 = {2, -2, 0}; zch = {2 q1, 2 q2, q1 + q2};                (* pairs Y1Y1, Y2Y2, Y1Y2 *)
allowed = Pick[zch, d3, 0];
rho[v12_, v11_, v22_] := (zch[[3]]^2 v12^2 + zch[[1]]^2 v11^2 + zch[[2]]^2 v22^2)/((q1 + q2)^2 (v12^2 + v11^2 + v22^2));
check["MA10", allowed == {q1 + q2} && rho[1, 0, 0] == 1 && rho[1, 1/10, 0] != 1,
  "U(1)_D3 allows only the Y1Y2 condensate (zeta charge " <> ToString[q1 + q2] <> "): rho_zeta = 1; with a same-species admixture v11 = v12/10: rho_zeta = " <>
   ToString[InputForm[rho[1, 1/10, 0]]]];

(* ---------- MA11: zeugon-photon kinetic mixing ---------- *)
smQem = {2/3, -1/3, -1, 0, 2/3, -1/3, -1, 0, 2/3, -1/3, -1, 0};   (* three generations: u, d, e, nu *)
fields = Join[{{q1, 0}, {q2, 0}}, Table[{0, qq}, {qq, smQem}]];
mix = Total[fields[[All, 1]] fields[[All, 2]]];
check["MA11", mix == 0, "Sum_f q_zeta(f) Q_em(f) = " <> ToString[mix] <> ": no zeugon-photon mixing at one loop"];

(* ---------- MA13: corrected compact group, basis {zeta, D3, PQ, A3} on (Y1L, Y1R, Y2L, Y2R) ---------- *)
gZ = {2, 2, -1, -1}; gD = {1, 1, 1, 1}; gD3 = {1, 1, -1, -1}; gPQ = {1, -1, 1, -1}; gA3 = {1, -1, -1, 1};
red13 = (gZ == gD/2 + 3 gD3/2) && (gD - 2 gZ == -3 gD3);
M13 = {gZ, gD3, gPQ, gA3};
ker13 = Select[Tuples[Range[0, 7], 4], AllTrue[Mod[# . M13, 8], # == 0 &] &];
check["MA13a", red13 && MatrixRank[{gZ, gD, gD3, gPQ}] == 3 && Abs[Det[M13]] == 8 && Length[ker13] == 8 && MemberQ[ker13, {0, 0, 4, 4}],
  "old basis {zeta, D, D3, PQ} has rank " <> ToString[MatrixRank[{gZ, gD, gD3, gPQ}]] <> " on the fields (zeta = D/2 + 3 D3/2); det{zeta, D3, PQ, A3} = " <>
   ToString[Det[M13]] <> ": the four phases generate the torus of chiral phases with a kernel of order " <> ToString[Length[ker13]]];
cond13 = Table[{g[[1]] + g[[3]], g[[2]] + g[[4]]}, {g, M13}];
mass13 = Table[{g[[1]] - g[[2]], g[[3]] - g[[4]]}, {g, M13}];
unb13 = NullSpace[Transpose[cond13]];
unbM13 = NullSpace[Transpose[Join[cond13, mass13, 2]]];
check["MA13b", MatrixRank[cond13] == 2 && Sort[unb13] == Sort[{{0, 1, 0, 0}, {0, 0, 0, 1}}] && unbM13 == {{0, 1, 0, 0}},
  "condensate charges " <> ToString[cond13] <> "; unbroken combinations " <> ToString[unb13] <> " (D3 and A3); with the Dirac mass " <> ToString[unbM13] <> " (D3 only)"];
wl13[g_] := {g[[1]], -g[[2]], g[[3]], -g[[4]]};
{zw, pw, aw, dw} = wl13 /@ {gZ, gPQ, gA3, gD3};
an13 = {Total[zw^3], Total[zw], Total[pw zw^2], Total[aw zw^2], Total[dw zw^2], Total[pw], Total[aw], Total[zw pw^2], Total[zw aw^2], Total[zw pw aw]};
comb13 = Solve[x Total[pw zw^2] + y Total[aw zw^2] == 0 && x == 3, {x, y}];
check["MA13c", an13 == {0, 0, 10, 6, 0, 4, 0, 0, 0, 0} && (y /. First[comb13]) == -5,
  "Tr {zeta^3, zeta, PQ zeta^2, A3 zeta^2, D3 zeta^2, PQ, A3, zeta PQ^2, zeta A3^2, zeta PQ A3} = " <> ToString[an13] <> "; zeta^2-anomaly-free axial combination 3 PQ - 5 A3"];
an13e = {Total[zw dw^2], Total[zw dw pw], Total[zw dw aw], Total[dw], Total[aw^3], Total[aw^2 dw], Total[aw dw^2], Total[dw^3]};
check["MA13e", an13e == {0, 6, 2, 0, 0, 0, 0, 0},
  "Tr {zeta D3^2, zeta D3 PQ, zeta D3 A3, D3, A3^3, A3^2 D3, A3 D3^2, D3^3} = " <> ToString[an13e] <>
   ": two traces linear in zeta are not zero (zeta D3 PQ = 6, zeta D3 A3 = 2); the unbroken A3 x D3 has no pure 't Hooft anomaly"];
st13 = {-q1 q1, -q2 q2, -q1 q2};
pa13 = {q1 q1, q2 q2, q1 q2};
check["MA13d", st13[[1]] < 0 && st13[[2]] < 0 && st13[[3]] == 2 && pa13 == {4, 1, -2},
  "particle-particle zeugon ladder strength -q_a q_b (11, 22, 12) = " <> ToString[st13] <> ": same-species pairs repulsive, mixed pair attractive; particle-antiparticle strength +q_a q_b = " <> ToString[pa13]];

Export[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "reports", "model_algebra_wolfram.txt"}],
  StringRiffle[Join[{"model_algebra.wl  (" <> $Version <> ")", DateString[]}, out], "\n"], "Text"];
Print[StringRiffle[out, "\n"]];
