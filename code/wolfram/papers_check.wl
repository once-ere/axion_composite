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
     SW03d  the same bound at the four benchmark masses 2e-20, 1e-5, 1, 100 eV, and the first harmless power j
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
     SW07a  dark charge conjugation in the Dirac basis by the coefficient-matrix rule X -> -Transpose[U^dag.X.U]:
            C-parities S +, P +, V -, A +, T -; the Lagrangian is C-invariant with the zeugon C-odd
     SW07b  the pairs psi_1^T Cc P_L,R psi_2 are Lorentz scalars and C maps Delta_LL -> eta Delta_RR^dag,
            Delta_RR -> eta Delta_LL^dag with one eta of modulus one: the axion is C-even, theta_+ C-odd
     SW07c  CharacteristicPolynomial of the mean-field mass matrix at m_mho = 0: the L and R pairs decouple
     SW07d  C-parities of states of axions and amplitude modes; the zeugon is the lightest C-odd state
     SW07e  BesselK and FindRoot: the stable zeugon of the axion scenario needs x0 = M_zeta/T_d >= 54.64, after
            the same method reproduces the quasi-particle start x0 = 56.711
     SW08a  symbolic: the spectrum does not depend on the axion angle if m_mho1 = 0 or m_mho2 = 0
     SW08b  NIntegrate at 30 digits: the height of the axion potential is proportional to m_mho1 m_mho2
     SW09a  Solve: xi_h bounds for the Planck and ACT DR6 values of N_eff
     SW10a  Import of the Stage 3 data file: pair amplitude / F for set A (CJT, HS, KS), each between 1 and
            4 Pi; for HS and KS equal to 2 Pi / Sqrt[I2t] with I2t = NIntegrate[x/(x + Delta^2)^2, {x, 0, 1}]
     SW10b  DSolve of d alpha/dt = b alpha^2/(2 Pi), b = Total[(2/3) zeta^2] over the four Weyl fields: the
            Landau pole of the zeugon coupling of set A lies at t = ln(mu/Lambda) = 4 (Solve)
     SW10c  Integrate (symbolic) of x/(x + u) on [0, 1] and the gap condition K I~ = 1: K - 1 at
            Delta/Lambda = 1e-2, 1e-3, 1e-4 at 30 digits, and its leading term u Log[1/u] (Series)
     SW11a  symbolic a, b, c: the gravitational anomaly coefficient of PQ + a A3 + b D3 + c zeta is 4 and the
            coefficient with two zeugons is 10 + 6 a; 3 PQ - 5 A3 has zeugon coefficient 0 and gravitational 12
     SW11b  Kim's content (N,3) + (Nbar,3bar) + (N,1) + (Nbar,1) with symbolic N: vector-like; no SU(N)^3 or SU(3)^3
            anomaly (explicit diagonal generators, N = 3 .. 10); the coefficients (gravity, SU(N)^2, SU(3)^2) of the
            traceless axial current are (0, 0, N), of the flavour-singlet current (8 N, 4, N)
     SW11c  the bound of SW03d with Lambda_UV in place of M_Pl at the four benchmarks: it equals the Planck bound times
            (Lambda_UV/M_Pl)^2; the first harmless power j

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

(* SW03d: the four benchmark masses (GeV) with their cutoffs Lambda_UV (GeV) of axion dark matter, psi_i = 1 *)
bench = {{2*^-29, 6.149*^17}, {10^-14, 1.857*^14}, {10^-9, 1.045*^13}, {10^-7, 3.303*^12}};
rows3d = Table[Module[{fb = N[fpsA] b[[2]], vb = vcut b[[2]]^3, cb, jj},
    cb = b[[1]]^2 fb^2 mPl^2/(8 vb^2);
    jj = SelectFirst[Range[200], Log10[b[[1]]^2 fb^2 mPl^(6 # - 4)/(2 (2 #)^2 vb^(2 #))] >= 0 &];
    {b[[1]] 10^9, cb, jj}], {b, bench}];
check["SW03d", Abs[rows3d[[2, 2]]/cMax - 1] < 2*^-3 && rows3d[[1, 2]] < 10^-89 && 10^-33 < rows3d[[3, 2]] < 10^-31 &&
   10^-27 < rows3d[[4, 2]] < 10^-25 && rows3d[[2, 3]] == 3,
  "largest harmless |c| at the four benchmarks {m_ax (eV), |c|, first harmless j}: " <>
   StringRiffle[(sci[#[[1]], 2] <> " eV: " <> sci[#[[2]], 3] <> ", j = " <> str[#[[3]]]) & /@ rows3d, "; "]];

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

(* ---------- SW07: dark charge conjugation and the stability of the zeugon ----------
   Method: the Dirac basis and the transformation rule of coefficient matrices (no Grassmann polynomials).
   Charge conjugation acts as psi -> U psi*, psi* -> U* psi with U = Cc.Transpose[gamma^0], where Cc = I gamma^2 gamma^0
   obeys Cc.Transpose[gamma^mu].Inverse[Cc] = -gamma^mu.  A bilinear psi*^T X psi (X = gamma^0 Gamma for psibar Gamma psi)
   goes to -psi*^T Transpose[U^dagger.X.U] psi, because psi_c psi*_d = -psi*_d psi_c (normal ordering implied). *)
gM0 = gD0; gMj = gDj;                                      (* Minkowski gamma^0, gamma^j of the Dirac basis *)
gmink = Prepend[gMj, gM0];
Cc = I gMj[[2]].gM0;
ccOK = And @@ Table[Cc.Transpose[gmink[[mu]]].Inverse[Cc] == -gmink[[mu]], {mu, 4}] && Transpose[Cc] == -Cc;
Uc = Cc.Transpose[gM0];
imgX[x_] := -Transpose[ConjugateTranspose[Uc].x.Uc];
etaOf[gam_] := Module[{x = gM0.gam, y, pos},
   y = imgX[x]; pos = FirstPosition[x, e_ /; e =!= 0, Missing["none"], {2}, Heads -> False];
   With[{r = Extract[y, pos]/Extract[x, pos]}, If[Simplify[y - r x] == 0 x, r, "none"]]];
g5M = I gM0.gMj[[1]].gMj[[2]].gMj[[3]];
sigM = Flatten[Table[(I/2) (gmink[[m]].gmink[[n]] - gmink[[n]].gmink[[m]]), {m, 4}, {n, m + 1, 4}], 1];
etas = {etaOf[id4], etaOf[I g5M], etaOf /@ gmink, etaOf[#.g5M] & /@ gmink, etaOf /@ sigM};
check["SW07a", ccOK && etas === {1, 1, {-1, -1, -1, -1}, {1, 1, 1, 1}, ConstantArray[-1, 6]},
  "Dirac basis, coefficient-matrix rule X -> -Transpose[U^dag.X.U]: C-parities of S, P, V^mu, A^mu, T^{mu nu} = " <>
   str[etas] <> "; so J_1.J_2 (product of two C-odd currents) and the mass term are C-even, the gauge coupling needs the zeugon C-odd, and the axial currents and pseudoscalar densities are C-even"];

(* SW07b: pairs as antisymmetric coefficient matrices on the 8 components (species 1, then 2); the left-handed pair
   psi_1^T Cc PL psi_2 and the right-handed pair with PR = (1 + g5)/2, PL = (1 - g5)/2 (g5 has eigenvalue -1 on the
   left-handed components).  Lorentz invariance: Transpose[sigma].Cc + Cc.sigma = 0 for all six generators. *)
PL = (id4 - g5M)/2; PR = (id4 + g5M)/2;
lorOK = And @@ (Transpose[#].Cc + Cc.# == 0 id4 & /@ sigM) && And @@ (#.g5M == g5M.# & /@ sigM);
z4 = ConstantArray[0, {4, 4}];
antis[m_] := (m - Transpose[m])/2;
pLL = antis[ArrayFlatten[{{z4, Cc.PL}, {z4, z4}}]]; pRR = antis[ArrayFlatten[{{z4, Cc.PR}, {z4, z4}}]];
Ubig = ArrayFlatten[{{Uc, z4}, {z4, Uc}}];
imgPair[p_] := antis[Transpose[Ubig].p.Ubig];             (* psi^T p psi -> psi*^T (U^T p U) psi* *)
daggerPair[p_] := antis[-Conjugate[p]];                    (* (psi^T p psi)^dag = psi*^T (-Conjugate[p]) psi* *)
ratioOf[x_, y_] := Module[{pos = FirstPosition[y, e_ /; e =!= 0, Missing["none"], {2}, Heads -> False], r},
   r = Extract[x, pos]/Extract[y, pos]; If[Simplify[x - r y] == 0 x, r, "none"]];
e1 = ratioOf[imgPair[pLL], daggerPair[pRR]]; e2 = ratioOf[imgPair[pRR], daggerPair[pLL]];
check["SW07b", lorOK && pLL != 0 pLL && NumericQ[e1] && e1 == e2 && Abs[e1] == 1,
  "Dirac basis: the pairs psi_1^T Cc P_L,R psi_2 are Lorentz scalars (" <> str[lorOK] <> "); C maps Delta_LL -> " <>
   str[e1] <> " Delta_RR^dag and Delta_RR -> " <> str[e2] <> " Delta_LL^dag: equal factors of modulus one, so Delta_LL Delta_RR^dag (the axion) is C-even and the vacuum is C-invariant up to a zeugon gauge rotation"];

(* SW07c, SW08a: the mean-field Majorana mass matrix of chi = (Y1L, Y2L, (Y1R)^c, (Y2R)^c), symbolically;
   dl, dlc, dr, drc stand for D_L, D_L^*, D_R, D_R^* and are treated as independent symbols. *)
mf[dl_, dr_, m1_, m2_] := {{0, dl, m1, 0}, {dl, 0, 0, m2}, {m1, 0, 0, Conjugate[dr]}, {0, m2, Conjugate[dr], 0}};
mfs = {{0, dl, m1, 0}, {dl, 0, 0, m2}, {m1, 0, 0, drc}, {0, m2, drc, 0}};
mfsDag = {{0, dlc, m1, 0}, {dlc, 0, 0, m2}, {m1, 0, 0, dr}, {0, m2, dr, 0}};
cp0 = Factor[CharacteristicPolynomial[(mfs.mfsDag) /. {m1 -> 0, m2 -> 0}, lmb]];
check["SW07c", Expand[cp0 - (lmb - dl dlc)^2 (lmb - dr drc)^2] === 0,
  "symbolic: at m_mho = 0 CharacteristicPolynomial[M.M^dag] = " <> str[cp0] <>
   ": the left- and right-handed pairs decouple, so the relative amplitude mode has the mass of the amplitude mode"];

mzA7 = 8276/100000; sig0A = 2328/10000; dHS = 1992/10000;
oddOthers = {2 dHS, 2 dHS, 2 sig0A};                        (* relative amplitude mode (2 Delta, AS-DERIV), 2 Delta, 2 Sigma(0) *)
cProducts = Union[Flatten[Table[(+1)^(na + ns), {na, 0, 8}, {ns, 0, 8}]]];
check["SW07d", cProducts === {1} && mzA7 < Min[oddOthers],
  "C-parities of all states of up to 8 axions and amplitude modes: " <> str[cProducts] <>
   " (never -1); M_zeta = " <> dec[mzA7, 5] <> " < " <> str[N[oddOthers]] <> " (relative amplitude mode, two quasi-particles HS, CJT): the zeugon is the lightest C-odd state and is stable"];

(* SW07e: the zeugon of the axion scenario, with BesselK; the same method on the quasi-particles first *)
gsMB[x_] := 45/(4 Pi^4) x^2 (x BesselK[1, x] + 4 BesselK[2, x]);
omStart[x0_?NumericQ, mass_, gst_, xq_, xz_] := Module[{td = mass/x0, gds, tsm, ssm, neq},
   gds = 1 + 8 gsMB[xq] + 3 gsMB[xz] + gsMB[2 xq];
   tsm = (gds td^3/9)^(1/3); ssm = 2 Pi^2/45 106.75 tsm^3;
   neq = gst/(2 Pi^2) mass^2 td BesselK[2, x0];
   mass neq/ssm 2891.2/1.05375*^-5];
mQP = 4.324*^13; mZ = 1.537*^13; rz = N[mzA7/sig0A];
omQP = omStart[56.711, mQP, 8, 56.711, rz 56.711];
x0zW = x /. FindRoot[Log[omStart[x, mZ, 3, x/rz, x]/0.120] == 0, {x, 50, 30, 90}];
check["SW07e", Abs[omQP/0.120 - 1] < 0.02 && Abs[x0zW - 54.641] < 0.01,
  "BesselK: the quasi-particle start x0 = 56.711 gives Omega h^2 = " <> dec[omQP, 4] <>
   "; a stable zeugon (M_zeta = 1.537e13 GeV) needs x0 = M_zeta/T_d >= " <> dec[x0zW, 3] <> ", T_d <= " <>
   sci[mZ/x0zW, 4] <> " GeV"];

cpm = CharacteristicPolynomial[mfs.mfsDag, lmb];
dth = D[cpm /. {dl -> d Exp[I th], dlc -> d Exp[-I th], dr -> d, drc -> d}, th];
check["SW08a", Simplify[dth /. m1 -> 0] === 0 && Simplify[dth /. m2 -> 0] === 0 && Simplify[dth] =!= 0,
  "symbolic: the derivative of CharacteristicPolynomial[M.M^dag] with respect to the axion angle vanishes identically for m_mho1 = 0 and for m_mho2 = 0 and not otherwise: either massless species leaves the axion massless"];

vTh[th_?NumericQ, dd_, a1_, a2_] := Module[{mm = mf[dd Exp[2 I th], dd, a1, a2], m0 = mf[dd, dd, a1, a2]},
   -NIntegrate[k2 Log[Re[Det[k2 IdentityMatrix[4] + mm.ConjugateTranspose[mm]]]/Re[Det[k2 IdentityMatrix[4] + m0.ConjugateTranspose[m0]]]],
     {k2, 0, 1}, WorkingPrecision -> 30, PrecisionGoal -> 12]];
hgt[dd_, a1_, a2_] := Module[{v = vTh[#, dd, a1, a2] & /@ {0, Pi/4, Pi/2, 3 Pi/4}}, Sqrt[(v[[3]] - v[[1]])^2 + (v[[4]] - v[[2]])^2]/2];
dW = 1992/10000; mW = dW/1000;
bRef = hgt[dW, mW, mW];
rat = Table[hgt[dW, p[[1]] mW, p[[2]] mW]/bRef/(p[[1]] p[[2]]), {p, {{1, 4}, {4, 1}, {2, 2}, {1, 9}}}];
check["SW08b", Max[Abs[rat - 1]] < 2*^-3 && hgt[dW, mW, 0] < 10^-20 bRef,
  "NIntegrate (30 digits): height of the axion potential / (m_mho1 m_mho2), relative to equal masses: " <>
   StringRiffle[dec[#, 5] & /@ rat, ", "] <> " at (m_mho1, m_mho2) = (1,4), (4,1), (2,2), (1,9) x 1e-3 Delta; zero for m_mho2 = 0: m_ax -> 2 sqrt(m_mho1 m_mho2)"];

(* ---------- SW09a: xi_h with the ACT DR6 values of N_eff, by Solve on the quartic ---------- *)
c9W = 4/7 (9 1075/10675)^(4/3);
xiW[ne_, er_] := xx /. First[Solve[c9W xx^4 == ne + 2 er - 3044/1000 && xx > 0, xx, Reals]];
xiVals = N[{xiW[299/100, 17/100], xiW[286/100, 13/100], xiW[289/100, 11/100]}];
check["SW09a", Max[Abs[xiVals - {0.8691, 0.6240, 0.6024}]] < 1*^-4,
  "Solve: xi_h <= " <> StringRiffle[dec[#, 4] & /@ xiVals, ", "] <> " for N_eff = 2.99 +/- 0.17 (Planck), 2.86 +/- 0.13 (ACT DR6), 2.89 +/- 0.11 (ACT DR6 with BBN)"];

(* ---------- SW10a: pair amplitude / F of set A (the strong-coupling ratio of naive dimensional analysis) ---------- *)
csvA = Import[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "data", "condensate", "summary.csv"}], "CSV"];
hdr = First[csvA]; rowW = csvA[[2]];
colW[name_] := rowW[[First[First[Position[hdr, name]]]]];
gW = {colW["CJT_Sigma0"]/colW["CJT_F"], colW["HS_Delta"]/colW["HS_F"], colW["KS_Delta"]/colW["KS_F"]};
i2t[d_] := NIntegrate[x/(x + d^2)^2, {x, 0, 1}, WorkingPrecision -> 30, PrecisionGoal -> 15];
closedW = {2 Pi/Sqrt[i2t[colW["HS_Delta"]]], 2 Pi/Sqrt[i2t[colW["KS_Delta"]]]};
check["SW10a", colW["kappa"] == 0.9 && colW["lambda"] == 0.15 && And @@ Thread[1 < gW < 4 Pi] &&
   Max[Abs[closedW/gW[[2 ;; 3]] - 1]] < 1*^-4 && Max[Abs[gW - {4.841, 4.140, 4.037}]] < 1*^-3,
  "Import of summary.csv, set A: pair amplitude / F = " <> StringRiffle[dec[#, 4] & /@ gW, ", "] <>
   " (CJT, HS, KS), all in (1, 4 Pi); 2 Pi/Sqrt[NIntegrate I~_2] = " <> StringRiffle[dec[#, 4] & /@ closedW, ", "] <> " (HS, KS)"];

(* ---------- SW10b: the Landau pole of U(1)_zeta at one loop ---------- *)
bW = Total[(2/3) {2, 2, -1, -1}^2];
solA = First[DSolve[{al'[t] == bW al[t]^2/(2 Pi), al[0] == 3 Pi/40}, al, t]];
tPole = t /. First[Solve[1/(al[t] /. solA) == 0, t]];
check["SW10b", bW === 20/3 && tPole === 4,
  "DSolve: alpha_zeta(t) = " <> str[Simplify[al[t] /. solA]] <> " with b = " <> str[bW] <>
   "; Solve[1/alpha == 0] gives t = ln(mu/Lambda) = " <> str[tPole] <> ", mu = E^4 Lambda = " <> dec[E^4, 3] <> " Lambda"];

(* ---------- SW10c: tuning of the contact coupling for a pair amplitude far below the cutoff ---------- *)
itW[u_] = Integrate[x/(x + u), {x, 0, 1}, Assumptions -> u > 0];
kmin1[u_] := 1/itW[u] - 1;
tuneW = Table[N[kmin1[r^2], 30], {r, {1/100, 1/1000, 1/10000}}];
leadW = Normal[Series[kmin1[u], {u, 0, 1}]];
check["SW10c", Abs[tuneW[[3]] - 1.8421*^-7] < 1*^-11 && (Simplify[leadW - (u Log[1/u])] === 0 || Simplify[leadW - (-u Log[u])] === 0),
  "Integrate: I~(u) = " <> str[Simplify[itW[u]]] <> "; K - 1 = " <> StringRiffle[sci[#, 5] & /@ tuneW, ", "] <>
   " at Delta/Lambda = 1e-2, 1e-3, 1e-4; leading term (Series) " <> str[leadW]];

(* ---------- SW11a: no mixture of the global U(1) with PQ removes the gravitational anomaly of PQ ----------
   genMix is the generator of PQ + a A3 + b D3 + c zeta with the symbols aMix, bMix, cMix.  Its gravitational
   coefficient is (1/2) Tr[-g5 genMix]; its coefficient with two zeugons is (1/2) Tr[-g5 genMix T_zeta T_zeta]. *)
genMix = gen[3] + aMix gen[4] + bMix gen[2] + cMix gen[1];
grMix = Simplify[Tr[-g5big.genMix]/2];
zzMix = Simplify[Tr[-g5big.genMix.gen[1].gen[1]]/2];
gen35 = 3 gen[3] - 5 gen[4];
zz35 = Tr[-g5big.gen35.gen[1].gen[1]]/2;
gr35 = Tr[-g5big.gen35]/2;
check["SW11a", grMix === 4 && Simplify[zzMix - (10 + 6 aMix)] === 0 && zz35 == 0 && gr35 == 12,
  "symbolic a, b, c: gravitational coefficient of PQ + a A3 + b D3 + c zeta = " <> str[grMix] <>
   "; with two zeugons " <> str[zzMix] <> "; 3 PQ - 5 A3: two zeugons " <> str[zz35] <> ", two gravitons " <> str[gr35]];

(* ---------- SW11b: anomaly coefficients of the axial currents of Kim's composite-axion model ----------
   The model's left-handed Weyl fields, each written {SU(N) representation, SU(3) representation, axial charge}:
   (N, 3) and (Nbar, 3bar) with charge xQ, (N, 1) and (Nbar, 1) with charge xq.  The traceless current
   Qbar gamma gamma5 Q - 3 qbar gamma gamma5 q has xQ = 1, xq = -3; the flavour-singlet current has xQ = xq = 1.
   The SU(N) indices come from the 2 x 2 block diag(1/2, -1/2) of a fundamental generator (an antifundamental
   generator is minus the transpose); the SU(3) indices from the Gell-Mann matrix lambda_3/2; the dimension N of
   the SU(N) representations stays the symbol nN.  Coefficients: gravity Sum x dimN dim3, SU(N)^2 Sum x T_N dim3,
   SU(3)^2 Sum x T_3 dimN.  The cubic anomalies use explicit traceless diagonal generators for N = 3 .. 10
   (SU(2) has no cubic invariant: Tr of the cube of diag(1, -1) is 0). *)
tF = {{1/2, 0}, {0, -1/2}};
idxN = <|"F" -> Tr[tF.tF], "A" -> Tr[(-Transpose[tF]).(-Transpose[tF])]|>;
l3 = DiagonalMatrix[{1, -1, 0}]/2;
idx3 = <|"3" -> Tr[l3.l3], "3b" -> Tr[(-Transpose[l3]).(-Transpose[l3])], "1" -> 0|>;
dim3 = <|"3" -> 3, "3b" -> 3, "1" -> 1|>;
kimW[xQ_, xq_] := {{"F", "3", xQ}, {"A", "3b", xQ}, {"F", "1", xq}, {"A", "1", xq}};
anomW[fs_] := Simplify[{Total[(#[[3]] nN dim3[#[[2]]]) & /@ fs], Total[(#[[3]] idxN[#[[1]]] dim3[#[[2]]]) & /@ fs],
    Total[(#[[3]] idx3[#[[2]]] nN) & /@ fs]}];
conjR[{r1_, r2_}] := {r1 /. {"F" -> "A", "A" -> "F"}, r2 /. {"3" -> "3b", "3b" -> "3"}};
vecW = Sort[kimW[1, -3][[All, 1 ;; 2]]] === Sort[conjR /@ kimW[1, -3][[All, 1 ;; 2]]];
tnW[n_] := DiagonalMatrix[Append[ConstantArray[1, n - 1], 1 - n]];
t8W = DiagonalMatrix[{1, 1, -2}];
repN[r_, n_] := If[r === "F", tnW[n], -Transpose[tnW[n]]];
rep3[r_] := Switch[r, "3", t8W, "3b", -Transpose[t8W], "1", ConstantArray[0, {1, 1}]];
cubicN[fs_, n_] := Total[(dim3[#[[2]]] Tr[MatrixPower[repN[#[[1]], n], 3]]) & /@ fs];
cubic3[fs_, n_] := Total[(n Tr[MatrixPower[rep3[#[[2]]], 3]]) & /@ fs];
cubics = Table[{cubicN[kimW[1, -3], n], cubic3[kimW[1, -3], n]}, {n, 3, 10}];
chiralN = Table[cubicN[{{"F", "3", 1}}, n], {n, 3, 10}];           (* contrast: (N, 3) alone is not anomaly free *)
anTL = anomW[kimW[1, -3]]; anSG = anomW[kimW[1, 1]];
check["SW11b", vecW && Union[Flatten[cubics]] === {0} && FreeQ[chiralN, 0] && anTL === {0, 0, nN} &&
   anSG === {8 nN, 4, nN} && idxN["F"] == 1/2 && idx3["3"] == 1/2,
  "Kim's content (N,3)+(Nbar,3bar)+(N,1)+(Nbar,1) is vector-like (" <> str[vecW] <> "); its SU(N)^3 and SU(3)^3 " <>
   "anomalies vanish for N = 3..10 (a lone (N,3) gives " <> str[chiralN[[1 ;; 3]]] <> " at N = 3, 4, 5); " <>
   "(gravity, SU(N)^2, SU(3)^2) of the traceless current: " <> str[anTL] <> "; of the singlet current: " <> str[anSG] <>
   " (N = nN symbolic)"];

(* ---------- SW11c: PQ violation suppressed by the cutoff Lambda_UV instead of the Planck mass ----------
   For c Delta_LL Delta_RR^dag / Lambda_UV^2 with Delta = v Lambda_UV^3 and f = F Lambda_UV (v and F in cutoff units)
   the largest harmless |c| is m_ax^2 F^2 / (8 v^2 Lambda_UV^2); it must equal the Planck bound of SW03d times
   (Lambda_UV/M_Pl)^2.  For (Delta_LL Delta_RR^dag)^j / Lambda_UV^(6 j - 4) the bound is
   m_ax^2 F^2 / (2 (2 j)^2 v^(2 j) Lambda_UV^2); the first harmless j is the first with a bound of at least 1. *)
rows11 = Table[Module[{bb = bench[[i]], cuv, viaPl, juv},
    cuv = bb[[1]]^2 N[fpsA]^2/(8 vcut^2 bb[[2]]^2);
    viaPl = rows3d[[i, 2]] (bb[[2]]/mPl)^2;
    juv = SelectFirst[Range[400], bb[[1]]^2 N[fpsA]^2/(2 (2 #)^2 vcut^(2 #) bb[[2]]^2) >= 1 &];
    {bb[[1]] 10^9, cuv, viaPl, juv}], {i, 4}];
dev11 = Max[Abs[rows11[[All, 2]]/rows11[[All, 3]] - 1]];
check["SW11c", dev11 < 1*^-9 && rows11[[All, 4]] === {19, 12, 10, 9} && Abs[rows11[[2, 2]]/1.738*^-55 - 1] < 1*^-3,
  "cutoff-suppressed bound {m_ax, |c|, first harmless j}: " <>
   StringRiffle[(sci[#[[1]], 2] <> " eV: " <> sci[#[[2]], 3] <> ", j = " <> str[#[[4]]] <> " (dimension " <>
      str[6 #[[4]]] <> ")") & /@ rows11, "; "] <>
   "; largest relative difference from the Planck bound times (Lambda_UV/M_Pl)^2: " <> sci[dev11, 2]];

npass = Count[out, s_String /; StringContainsQ[s, " PASS "]];
nfail = Count[out, s_String /; StringContainsQ[s, " FAIL "]];
AppendTo[out, "# SUMMARY: " <> str[npass] <> " PASS, " <> str[nfail] <> " FAIL"];
Print /@ out;
Export[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "reports", "papers_wolfram.txt"}],
  StringRiffle[Prepend[out, "# papers_check (Wolfram Language): Stage 6 checks"], "\n"] <> "\n", "Text"];
