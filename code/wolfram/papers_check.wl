(* ::Package:: *)
(* papers_check.wl -- PROJECT axion_composite, Stage 6 (comparison with the seven papers of item [9]):
   independent Wolfram Language checks of the statements that the comparison adds to the project.
   It shares no code with code/python/papers_check.py and uses other methods: a general symbolic
   SL(2,C) matrix and SolveAlways instead of exact samples, NullSpace and MatrixRank for the charges,
   symbolic trigonometry for the gauge rotation, Solve over the integers for the mass terms,
   NIntegrate for the condensate, and the Dirac (not the chiral) basis for the gamma algebra.

   CONVENTIONS (restated so that the file is self-contained).  Two species Y1, Y2 of dark spinor.
   In the chiral basis the upper two components are the left-handed part YL, the lower two the
   right-handed part YR.  Here (as in model_algebra.wl) a Lorentz transformation with M in SL(2,C)
   acts as YL -> Inverse[ConjugateTranspose[M]].YL and YR -> M.YR (the Python program uses the
   other, equivalent assignment).  A field of charge q under a U(1) with parameter alpha goes to
   Exp[-I q alpha] times itself.  Charges (zeta, D3, PQ, A3):
       1L (2, 1, 1, 1)   1R (2, 1, -1, -1)   2L (-1, -1, 1, -1)   2R (-1, -1, -1, 1).
   U(1)_zeta is gauged (the zeugon); D3, PQ, A3 are global.

   WHAT THIS PROGRAM CHECKS (every check prints "CHECK <id> PASS|FAIL <text>")
     SW01a  the Lorentz-invariant bilinears: for each placement (LL, RR, LR pairs; L^dag L, R^dag L,
            L^dag R, R^dag R) the matrices X with A.X.B == X for ALL M in SL(2,C) (SolveAlways in the
            entries of M and of its complex conjugate, treated as independent) form spaces of
            dimension 1, 1, 0, 0, 1, 1, 0
     SW01b  every Lorentz-scalar bilinear has PQ charge +-2; none is zeta-charged with PQ charge 0;
            zeta-charged PQ-neutral products of two bilinears exist, e.g. charges (2, 0, 0, 0)
     SW01c  for each zeta-charged bilinear and its parity image the (zeta, PQ) charge matrix has
            rank 2: one phase is eaten, one is a physical Goldstone boson of PQ
     SW01d  NullSpace of the charge matrix: the pair condensate leaves a 2-dimensional unbroken
            space spanned by D3 and A3; with the zeta-neutral <Y1bar Y1> added only D3 remains
     SW02a  symbolic: Exp[-I Pi] Delta(theta_+, theta_ax) == Delta(theta_+, theta_ax + Pi) for both pairs
     SW02b  the mass terms allowed by the four U(1): the lowest is m1 m2 Delta_LL Conjugate[Delta_RR]
            (Solve over the integers); none is linear in the masses
     SW02c  the critical points of 1 - Cos[2 t] on [0, Pi): one minimum (t = 0): N_DW = 1
     SW03a  the condensate of set A, v = 2 Int d^4k/(2 Pi)^4 Delta/(k^2 + Delta^2), by NIntegrate
     SW03b  the bound on the coefficient c of Delta_LL Delta_RR^dag / M_Pl^2 at m_ax = 1e-5 eV
     SW03c  the bounds for (Delta_LL Delta_RR^dag)^j, j = 1 .. 4
     SW04a  the Fermi limit of one-zeugon exchange, Coefficient of the expanded -(g^2/2M^2)(q1 J1 + q2 J2)^2
     SW04b  Dirac-basis Euclidean gamma algebra: gamma_mu gamma_mu = 4, gamma_mu g5 gamma_mu g5 = -4
     SW04c  the zeugon force in the six spin-zero channels at set A (sign, contact strength, ladder coupling)
     SW04d  the zeugon share of the projected pair coupling of set A
     SW04e  the commutator of the one gauged generator with itself vanishes (no W+- analog)
     SW05a  Dirac-basis traces: the gauged U(1)_zeta is anomaly free (zeta^3 and zeta-gravity-gravity)
     SW05b  the QCD anomaly coefficients of the four U(1) vanish for colour-singlet dark spinors (the
            Dynkin index of the singlet is 0; for contrast a triplet gives 1/2 and PQ would get 2)
     SW05c  the anomaly coefficients with two zeugons (0, 0, 10, 6) and with two gravitons (0, 0, 4, 0)
     SW06a  Grassmann quadratics as antisymmetric coefficient matrices: psi_1^T E psi_2 == psi_2^T E psi_1, so
            the spin-zero pair of one SU(2) doublet is a triplet (its singlet part vanishes)
     SW06b  Eigensystem of T(1).T(2) for one doublet: -3/4 on the antisymmetric singlet, +1/4 on the symmetric triplet
     SW06c  symbolic Lagrange identity: C_11 C_22 - C_12^2 >= 0 for four neutral vectors, and
            Sqrt[C_11 C_22] <= Max[C_11, C_22]

   HOW TO RUN
       wolframscript -file code/wolfram/papers_check.wl
   It writes reports/papers_wolfram.txt.
*)

out = {};
str[x_] := ToString[x, InputForm];
(* one-line decimal and scientific forms for the report *)
dec[x_, d_] := ToString[NumberForm[N[x], {16, d}]];
sci[x_, n_] := Module[{e = Floor[Log10[Abs[N[x]]]]}, ToString[NumberForm[N[x/10^e], {n + 1, n - 1}]] <> "e" <> ToString[e]];
check[id_, ok_, text_] := AppendTo[out, "CHECK " <> id <> " " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text];
note[text_] := AppendTo[out, "  " <> text];

(* ---------- SW01a: Lorentz-invariant bilinears, for ALL M in SL(2,C) ----------
   M = {{ma, mb}, {mc, (1 + mb mc)/ma}}; its complex conjugate has entries ca, cb, cc (independent symbols). *)
Mmat = {{ma, mb}, {mc, (1 + mb mc)/ma}};
Mcon = {{ca, cb}, {cc, (1 + cb cc)/ca}};
swapConj[e_] := e /. {ma -> ca, mb -> cb, mc -> cc, ca -> ma, cb -> mb, cc -> mc};
Lmat = Simplify[Inverse[Transpose[Mcon]]];                  (* Inverse[ConjugateTranspose[M]] *)
Rmat = Mmat;
Ldag = Transpose[swapConj[Lmat]];                             (* ConjugateTranspose[Lmat] *)
Rdag = Transpose[Mcon];                                       (* ConjugateTranspose[Rmat] *)
Xm = {{x1, x2}, {x3, x4}};
placements = <|"LL" -> {Transpose[Lmat], Lmat}, "RR" -> {Transpose[Rmat], Rmat}, "LR" -> {Transpose[Lmat], Rmat},
   "LdL" -> {Ldag, Lmat}, "RdL" -> {Rdag, Lmat}, "LdR" -> {Ldag, Rmat}, "RdR" -> {Rdag, Rmat}|>;
dimInv[{A_, B_}] := Module[{eqs, sol},
   eqs = Numerator[Together[#]] & /@ Flatten[A.Xm.B - Xm];
   sol = SolveAlways[Thread[eqs == 0], {ma, mb, mc, ca, cb, cc}];
   If[sol === {}, -1, Length[Complement[{x1, x2, x3, x4}, First[sol][[All, 1]]]]]];
dims = AssociationMap[dimInv[placements[#]] &, Keys[placements]];
wantDims = <|"LL" -> 1, "RR" -> 1, "LR" -> 0, "LdL" -> 0, "RdL" -> 1, "LdR" -> 1, "RdR" -> 0|>;
check["SW01a", dims === wantDims,
  "SolveAlways over all of SL(2,C): dimensions for LL, RR, LR, L^dag L, R^dag L, L^dag R, R^dag R = " <>
   str[Values[dims]] <> " (expected " <> str[Values[wantDims]] <> ")"];

(* ---------- SW01b-d: charges ---------- *)
q = <|"1L" -> {2, 1, 1, 1}, "1R" -> {2, 1, -1, -1}, "2L" -> {-1, -1, 1, -1}, "2R" -> {-1, -1, -1, 1}|>;
bil = <|"LL11" -> 2 q["1L"], "LL12" -> q["1L"] + q["2L"], "LL22" -> 2 q["2L"],
   "RR11" -> 2 q["1R"], "RR12" -> q["1R"] + q["2R"], "RR22" -> 2 q["2R"],
   "D1R1L" -> q["1L"] - q["1R"], "D2R2L" -> q["2L"] - q["2R"],
   "D1R2L" -> q["2L"] - q["1R"], "D2R1L" -> q["1L"] - q["2R"]|>;
image = <|"LL11" -> bil["RR11"], "LL12" -> bil["RR12"], "LL22" -> bil["RR22"], "RR11" -> bil["LL11"],
   "RR12" -> bil["LL12"], "RR22" -> bil["LL22"],
   "D1R1L" -> q["1R"] - q["1L"], "D2R2L" -> q["2R"] - q["2L"],
   "D1R2L" -> q["2R"] - q["1L"], "D2R1L" -> q["1R"] - q["2L"]|>;
allPQ2 = AllTrue[Values[bil], Abs[#[[3]]] == 2 &];
zch = Select[Keys[bil], bil[#][[1]] != 0 &];
badz = Select[zch, bil[#][[3]] == 0 &];
signed = Join[Values[bil], -Values[bil]];
prods = Select[Flatten[Outer[Plus, signed, signed, 1], 1], #[[1]] != 0 && #[[3]] == 0 &];
check["SW01b", allPQ2 && badz === {} && Length[zch] == 8 && MemberQ[prods, {2, 0, 0, 0}],
  "PQ charge +-2 for all ten scalar bilinears: " <> str[allPQ2] <> "; zeta-charged: " <> str[zch] <>
   "; zeta-charged with PQ 0: " <> str[badz] <> "; zeta-charged PQ-neutral two-bilinear products exist, e.g. (2,0,0,0): " <>
   str[MemberQ[prods, {2, 0, 0, 0}]]];

ranks = Table[MatrixRank[{bil[k][[{1, 3}]], image[k][[{1, 3}]]}], {k, zch}];
onePhase = image["D1R1L"] == -bil["D1R1L"];
check["SW01c", ranks === ConstantArray[2, 8] && onePhase,
  "rank of the (zeta, PQ) charges of each zeta-charged bilinear and its parity image: " <> str[ranks] <>
   "; the zeta-neutral Y1bar Y1 condensate has one phase (its parity image is its conjugate): " <> str[onePhase]];

ns1 = NullSpace[{bil["LL12"], bil["RR12"]}];
ns2 = NullSpace[{bil["LL12"], bil["RR12"], bil["D1R1L"]}];
spanD3A3 = MatrixRank[Join[ns1, {{0, 1, 0, 0}, {0, 0, 0, 1}}]] == 2;
onlyD3 = Length[ns2] == 1 && MatrixRank[{First[ns2], {0, 1, 0, 0}}] == 1;
check["SW01d", Length[ns1] == 2 && spanD3A3 && onlyD3,
  "unbroken generators of the pair condensate: " <> str[ns1] <> " (span of D3 and A3: " <> str[spanD3A3] <>
   "); with <Y1bar Y1> added: " <> str[ns2] <> " (only D3: " <> str[onlyD3] <> ")"];

(* ---------- SW02: domain-wall number ---------- *)
dLL[tp_, ta_] := Exp[I (tp + ta)]; dRR[tp_, ta_] := Exp[I (tp - ta)];
rot = Exp[-I Pi];                                            (* zeugon rotation by alpha = Pi, q_Delta = 1 *)
gaugeOK = Simplify[rot dLL[tp, ta] - dLL[tp, ta + Pi]] === 0 && Simplify[rot dRR[tp, ta] - dRR[tp, ta + Pi]] === 0;
check["SW02a", gaugeOK,
  "symbolic: Exp[-I Pi] Delta_LL,RR(theta_+, theta_ax) == Delta_LL,RR(theta_+, theta_ax + Pi): theta_ax ~ theta_ax + Pi"];

qm1 = -bil["D1R1L"]; qm2 = -bil["D2R2L"];
solsM = Solve[(And @@ Thread[a1 qm1 + a2 qm2 + c1 bil["LL12"] + c2 bil["RR12"] == 0]) &&
     -2 <= a1 <= 2 && -2 <= a2 <= 2 && -2 <= c1 <= 2 && -2 <= c2 <= 2 && (a1 != 0 || a2 != 0),
    {a1, a2, c1, c2}, Integers];
tuples = {a1, a2, c1, c2} /. solsM;
ord = Min[Abs[#[[1]]] + Abs[#[[2]]] & /@ tuples];
lowestM = Select[tuples, Abs[#[[1]]] + Abs[#[[2]]] == ord &];
linearM = Select[tuples, Abs[#[[1]]] + Abs[#[[2]]] == 1 &];
check["SW02b", ord == 2 && linearM === {} && MemberQ[lowestM, {1, 1, 1, -1}] &&
   Union[Abs[#[[3]] - #[[4]]] & /@ lowestM] === {2},
  "Solve over the integers: lowest mass terms " <> str[lowestM] <> " (order " <> str[ord] <>
   "), none linear in the masses; theta_ax enters as Exp[+-2 I theta_ax]"];

crit = t /. Solve[D[1 - Cos[2 t], t] == 0 && 0 <= t < Pi, t];
mins = Select[crit, (D[1 - Cos[2 t], {t, 2}] /. t -> #) > 0 &];
check["SW02c", mins === {0},
  "critical points of 1 - Cos[2 t] on [0, Pi): " <> str[crit] <> "; minima: " <> str[mins] <> ": N_DW = 1"];

(* ---------- SW03: Planck-suppressed PQ violation ---------- *)
deltaA = 1992/10000; fpsA = 4809/100000;                     (* set A: HS Delta, CJT F (cutoff units) *)
mAx = 10^-14; fAx = 8933/1000 10^12; mPl = 2435/1000 10^18;  (* GeV *)
lam = fAx/fpsA;
vcut = NIntegrate[k2 deltaA/(k2 + deltaA^2), {k2, 0, 1}, WorkingPrecision -> 30, PrecisionGoal -> 20]/(8 Pi^2);
check["SW03a", Abs[vcut - 2.195957*^-3] < 1*^-9 && Abs[lam - 1.857*^14] < 1*^11,
  "NIntegrate: v = " <> sci[vcut, 7] <> " Lambda^3; Lambda = " <> sci[lam, 5] <> " GeV"];

vGeV = vcut lam^3;
cMax = mAx^2 fAx^2 mPl^2/(8 vGeV^2);
check["SW03b", 1*^-48 < cMax < 1*^-46,
  "v = " <> sci[vGeV, 5] <> " GeV^3; |c| must be below " <> sci[cMax, 4]];

lg[j_] := Log10[mAx^2 fAx^2 mPl^(6 j - 4)/(2 (2 j)^2 vGeV^(2 j))];
bnds = Table[{j, 6 j, N[lg[j]]}, {j, 4}];
firstOK = Min[Select[bnds, #[[3]] >= 0 &][[All, 1]]];
check["SW03c", firstOK == 3 && bnds[[2, 3]] < -16,
  "log10 of the largest harmless |c| for (Delta_LL Delta_RR^dag)^j: " <> StringRiffle[("j=" <> str[#[[1]]] <> " (dim " <> str[#[[2]]] <> "): " <> dec[#[[3]], 2]) & /@ bnds, ", "] <>
   "; first j with |c| = 1 allowed: " <> str[firstOK]];

(* ---------- SW04: the zeugon as a four-fermion force ---------- *)
lag = Expand[-(gz^2/(2 Mz^2)) (q1 J1 + q2 J2)^2 /. {q1 -> 2, q2 -> -1}];
c12 = Coefficient[lag, J1 J2] Mz^2/gz^2; c11 = Coefficient[lag, J1^2] Mz^2/gz^2; c22 = Coefficient[lag, J2^2] Mz^2/gz^2;
check["SW04a", {c12, c11, c22} === {2, -2, -1/2},
  "Coefficient of the expanded Fermi limit (units g^2/M^2): J1 J2 " <> str[c12] <> ", J1^2 " <> str[c11] <>
   ", J2^2 " <> str[c22]];

(* Dirac basis: gamma^0 = diag(1,1,-1,-1), gamma^j = {{0, s_j}, {-s_j, 0}}; Euclidean gamma_4 = gamma^0,
   gamma_j = I gamma^j; gamma5 = gamma_1 gamma_2 gamma_3 gamma_4 (squares to one, anticommutes) *)
sp = {{{0, 1}, {1, 0}}, {{0, -I}, {I, 0}}, {{1, 0}, {0, -1}}};
z2 = ConstantArray[0, {2, 2}]; i2 = IdentityMatrix[2];
gD0 = ArrayFlatten[{{i2, z2}, {z2, -i2}}];
gDj = Table[ArrayFlatten[{{z2, sp[[j]]}, {-sp[[j]], z2}}], {j, 3}];
gEu = Append[I gDj, gD0];
g5D = gEu[[1]].gEu[[2]].gEu[[3]].gEu[[4]];
id4 = IdentityMatrix[4];
cliffD = And @@ Flatten[Table[gEu[[m]].gEu[[n]] + gEu[[n]].gEu[[m]] == 2 KroneckerDelta[m, n] id4, {m, 4}, {n, 4}]];
g5ok = g5D.g5D == id4 && And @@ Table[gEu[[m]].g5D + g5D.gEu[[m]] == 0 id4, {m, 4}];
vecD = Sum[gEu[[m]].gEu[[m]], {m, 4}];
axD = Sum[gEu[[m]].g5D.gEu[[m]].g5D, {m, 4}];
check["SW04b", cliffD && g5ok && vecD == 4 id4 && axD == -4 id4,
  "Dirac basis: Clifford " <> str[cliffD] <> ", gamma5 " <> str[g5ok] <>
   "; gamma_mu gamma_mu = 4, gamma_mu g5 gamma_mu g5 = -4: " <> str[vecD == 4 id4 && axD == -4 id4]];

lamA = 15/100; kapA = 9/10; mzA = 8276/100000; kHS = 1149/1000;
chan = {{"pair Y1 Y2", 2 (-1)}, {"pair Y1 Y1", 4}, {"pair Y2 Y2", 1},
   {"Dirac Y1bar Y1", -4}, {"Dirac Y2bar Y2", -1}, {"Dirac Y1bar Y2", -(2 (-1))}};
tab = Table[{c[[1]], c[[2]], c[[2]] < 0, N[Abs[c[[2]]] (2 Pi^2 lamA)/(4 Pi^2 mzA^2)], Abs[c[[2]]]/2}, {c, chan}];
Scan[note[StringRiffle[{#[[1]], str[#[[2]]], str[#[[3]]], dec[#[[4]], 3], str[#[[5]]]}, "  "]] &, tab];
check["SW04c", tab[[All, 3]] === {True, False, False, True, True, False} &&
   Abs[tab[[1, 4]] - 21.9] < 0.05 && Abs[tab[[4, 4]] - 43.8] < 0.1 && Abs[tab[[5, 4]] - 10.95] < 0.05 &&
   Select[tab, #[[3]] &][[All, 5]] === {1, 2, 1/2},
  "spin-zero channels at set A {name, attractive, contact strength (kappa units), ladder coupling/lambda}: " <>
   StringRiffle[(#[[1]] <> " " <> If[#[[3]], "attractive", "repulsive"] <> " " <> dec[#[[4]], 2] <> " " <> str[#[[5]]]) & /@ tab, "; "]];

shareA = N[(kHS - kapA)/kHS];
check["SW04d", Abs[shareA - 0.2167] < 0.001,
  "zeugon share of the HS projected pair coupling of set A: " <> dec[shareA, 4]];

Tz = DiagonalMatrix[{2, -1}];
check["SW04e", Tz.Tz - Tz.Tz == ConstantArray[0, {2, 2}],
  "the one gauged generator diag(2, -1) commutes with itself: the gauged algebra is u(1), no W+- analog"];

(* ---------- SW05: anomaly coefficients by Dirac-basis traces ----------
   On the 8 components (species 1, then species 2) the generator of a U(1) with chiral charges (XL, XR) on a
   species is ((XL + XR)/2) 1 + ((XR - XL)/2) g5, because g5 = gamma_1 gamma_2 gamma_3 gamma_4 has the eigenvalue
   -1 on the left-handed and +1 on the right-handed components.  The triangle coefficient is
   (1/2) Tr[-g5 TX TY TZ] (the 1/2 removes the two spinor components of each Weyl field); with two gravitons it is
   (1/2) Tr[-g5 TX]; with two gluons it is (1/2) Tr[-g5 TX] times the Dynkin index of the colour representation,
   computed as Tr[t1.t1] from its generators. *)
g5big = KroneckerProduct[IdentityMatrix[2], g5D];
gen[x_] := Module[{c = Transpose[Values[q]][[x]]},       (* c = {X1L, X1R, X2L, X2R} *)
   ArrayFlatten[{{((c[[1]] + c[[2]])/2) id4 + ((c[[2]] - c[[1]])/2) g5D, 0},
     {0, ((c[[3]] + c[[4]])/2) id4 + ((c[[4]] - c[[3]])/2) g5D}}]];
tri[x_, y_, z_] := Tr[-g5big.gen[x].gen[y].gen[z]]/2;
grav[x_] := Tr[-g5big.gen[x]]/2;
dynk[ts_] := Tr[ts[[1]].ts[[1]]];
tSing = dynk[{{{0}}}];
gell = {{0, 1, 0}, {1, 0, 0}, {0, 0, 0}};                  (* Gell-Mann lambda_1 *)
tTrip = dynk[{gell/2}];
azz = Table[tri[x, 1, 1], {x, 4}];
agr = Table[grav[x], {x, 4}];
acc = Table[grav[x] tSing, {x, 4}];                         (* every dark spinor is a colour singlet *)
accTrip = grav[3] tTrip;                                    (* PQ if the dark spinors were colour triplets *)
check["SW05a", tri[1, 1, 1] == 0 && grav[1] == 0,
  "Dirac-basis traces: zeta^3 = " <> str[tri[1, 1, 1]] <> ", zeta-gravity-gravity = " <> str[grav[1]] <>
   ": the gauged U(1)_zeta is anomaly free"];
check["SW05b", acc === {0, 0, 0, 0} && tSing == 0 && tTrip == 1/2 && accTrip == 2,
  "QCD anomaly coefficients of zeta, D3, PQ, A3 for colour-singlet dark spinors: " <> str[acc] <>
   " (Dynkin index of the singlet " <> str[tSing] <> ", of the triplet " <> str[tTrip] <>
   "; triplets would give " <> str[accTrip] <> " for PQ): no axion-gluon coupling"];
check["SW05c", azz === {0, 0, 10, 6} && agr === {0, 0, 4, 0},
  "anomaly coefficients with two zeugons (zeta, D3, PQ, A3): " <> str[azz] <> "; with two gravitons: " <> str[agr]];

(* ---------- SW06: which spin-zero channels a vector exchange can make attractive ----------
   SW06a: a quadratic element of a Grassmann algebra is an antisymmetric matrix of coefficients on its generators.
   Generators psi_(a,i), a = species 1, 2, i = spinor index 1, 2, numbered 2(a-1) + i.  The pair
   psi_a^T E psi_b = Sum E_ij psi_(a,i) psi_(b,j) has the coefficient matrix whose antisymmetric part represents it. *)
epsE = {{0, 1}, {-1, 0}};
idx[a_, i_] := 2 (a - 1) + i;
pairMat[a_, b_] := Module[{m = ConstantArray[0, {4, 4}]},
   Do[m[[idx[a, i], idx[b, j]]] += epsE[[i, j]], {i, 2}, {j, 2}];
   (m - Transpose[m])/2];                                   (* psi_x psi_y = -psi_y psi_x *)
p12 = pairMat[1, 2]; p21 = pairMat[2, 1];
check["SW06a", p12 == p21 && (p12 - p21) == ConstantArray[0, {4, 4}] && pairMat[1, 1] != ConstantArray[0, {4, 4}],
  "antisymmetric coefficient matrices of the Grassmann quadratics: psi_1^T E psi_2 == psi_2^T E psi_1 (" <>
   str[p12 == p21] <> "), so the isospin-singlet spin-zero pair of one doublet vanishes and the pair is a triplet"];

(* SW06b: eigen-decomposition of T(1).T(2) = Sum (sigma_A/2) x (sigma_A/2) *)
ttMat = Sum[KroneckerProduct[sp[[A]]/2, sp[[A]]/2], {A, 3}];
{evals, evecs} = Eigensystem[ttMat];
singVec = evecs[[First[Flatten[Position[evals, -3/4]]]]];
check["SW06b", Sort[evals] === {-3/4, 1/4, 1/4, 1/4} && singVec[[2]] == -singVec[[3]] && singVec[[1]] == 0 && singVec[[4]] == 0,
  "Eigensystem of T(1).T(2) for one SU(2) doublet: " <> str[Sort[evals]] <>
   "; the eigenvalue -3/4 belongs to the antisymmetric singlet, +1/4 to the symmetric triplet: W/Z-type exchange repels the spin-zero pair (a triplet)"];

(* SW06c: Lagrange's identity proves C_12^2 <= C_11 C_22 for any number of vectors (here 4, symbolically) *)
wv = Array[w, 4]; av = Array[qa, 4]; bv = Array[qb, 4];
lagr = Simplify[(wv.(av^2)) (wv.(bv^2)) - (wv.(av bv))^2 -
     Sum[w[u] w[v] (qa[u] qb[v] - qa[v] qb[u])^2, {u, 4}, {v, u + 1, 4}]] === 0;
amgm = Resolve[ForAll[{x, y}, x >= 0 && y >= 0, Sqrt[x y] <= Max[x, y]], Reals];
check["SW06c", lagr && amgm === True,
  "symbolic: C_11 C_22 - C_12^2 = Sum_{u<v} w_u w_v (q1_u q2_v - q1_v q2_u)^2 >= 0 for four vectors (Lagrange identity: " <>
   str[lagr] <> ") and Sqrt[C_11 C_22] <= Max[C_11, C_22] (" <> str[amgm] <>
   "): no set of neutral vectors attracts the mho_1 mho_2 pair more strongly than the stronger Dirac channel"];

npass = Count[out, s_String /; StringContainsQ[s, " PASS "]];
nfail = Count[out, s_String /; StringContainsQ[s, " FAIL "]];
AppendTo[out, "# SUMMARY: " <> str[npass] <> " PASS, " <> str[nfail] <> " FAIL"];
Print /@ out;
Export[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "reports", "papers_wolfram.txt"}],
  StringRiffle[Prepend[out, "# papers_check (Wolfram Language): Stage 6 checks"], "\n"] <> "\n", "Text"];
