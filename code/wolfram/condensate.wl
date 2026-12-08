(* ::Package:: *)
(* condensate.wl -- PROJECT axion_composite, Stage 3: exact (symbolic) checks of the condensation formulas
   used by the Rust program `condensate` and the Python program `condensate_check.py`, and the figures.

   CONVENTIONS: Euclidean cutoff Lambda = 1; dmu = k^2 dk^2/(16 pi^2); kappa = G/(4 pi^2); lambda = alpha_eff/pi.

   WHAT THIS PROGRAM CHECKS (every check prints "CHECK <id> PASS|FAIL <text>")
     CW01  the closed forms I(M) = (1/16pi^2)[1 - M^2 ln(1+1/M^2)], I_2(M) = (1/16pi^2)[ln(1+1/M^2) - 1/(1+M^2)]
           and Loop(M) = 4 Int dmu ln(1+M^2/k^2) = (1/8pi^2)[ln(1+M^2) + M^2 - M^4 ln(1+1/M^2)] (exact integration)
     CW02  HS: dLoop/dM^2 = 4 I, so the gap equation of V_HS = M^2/G - Loop is 1 = 4 G I(M), G_c = 4 pi^2
     CW03  HS: at the gap, V''(Delta) = 16 Delta^2 I_2, so m_sigma^2 = V''/(4 I_2) = 4 Delta^2 (amplitude mode)
     CW04  CJT ladder at threshold: Sigma(x) = x^(-a_-), a_- = (1 - sqrt(1-4 lambda))/2, solves the linearized gap
           equation Sigma(x) = Int_0^1 dy [kappa + lambda/max(x,y)] Sigma(y) exactly when kappa = (1+sqrt(1-4 lambda))^2/4
     CW05  constant-gap projection at Delta = 0, M = 0: Int_0^1 Int_0^1 dx dy / max(x,y) = 2, so kappa_c = 1 - 2 lambda
     CW06  naive local HS: the gap function (2/(Delta^2 I2til)) Itil tends to 2 + 4/(3 Delta^2) + ... (> 2) for large
           Delta, diverges for Delta -> 0, and its minimum on (0, 10] exceeds 2: no root of the local gap equation
     CW07  BdG (16x16 Nambu matrix, symbolic p, Delta, m, phi): H^2 has the minimal polynomial
           (H^2 - p^2 - M_-^2)(H^2 - p^2 - M_+^2) with M_pm^2 = Delta^2 + m^2 pm 2 Delta m sin(phi)
     CW08  axion: V(theta) = -(1/2)[Loop(a+b) + Loop(a-b)], a = Delta^2+m^2, b = 2 Delta m cos(theta):
           V''(pi/2) = Delta^2 m^2 I2til(a)/pi^2, so m_a^2/m^2 = 4 I_2(Delta^2+m^2)/I_2(Delta^2) -> 4 (m_a = 2 m)
     CW09  Pagels-Stokar for a constant gap equals 4 Delta^2 I_2 (the decay constant F of both phases)
     CW10  the CJT functional V = Sum_i w_i[-4 ln(1+S_i^2/k_i^2) + 8 S_i^2/(k_i^2+S_i^2)] - 4 Sum_ij w_i s_i K_ij w_j s_j
           (symmetric K) is stationary exactly on the gap equation S_i = Sum_j K_ij w_j s_j, s = S/(k^2+S^2)
     CW11  KS = HS at a stationary point for a constant coupling: V_KS = -Loop + D^2 Itil/(2 pi^2) - D^2 Itil^2 K/(4 pi^2)
           equals V_HS = D^2/(4 pi^2 K) - Loop when K Itil = 1
   FIGURES (colour-blind-safe Okabe-Ito palette) from the CSV files written by the Rust program, in figures/condensate/.

   HOW TO RUN:  wolframscript -file code/wolfram/condensate.wl
   It writes reports/condensate_wolfram.txt.
*)

root = FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
out = {"# condensate.wl (Wolfram Language) -- Stage 3 symbolic checks and figures"};
check[id_, ok_, text_] := (AppendTo[out, "CHECK " <> id <> " " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text];
   Print[Last[out]]);

Itil[m2_] := 1 - m2 Log[1 + 1/m2];
I2til[m2_] := Log[1 + 1/m2] - 1/(1 + m2);
loop[m2_] := (Log[1 + m2] + m2 - m2^2 Log[1 + 1/m2])/(8 Pi^2);

(* CW01 *)
iI = Integrate[k2/(k2 + m2), {k2, 0, 1}, Assumptions -> m2 > 0];
iI2 = Integrate[k2/(k2 + m2)^2, {k2, 0, 1}, Assumptions -> m2 > 0];
iL = 4/(16 Pi^2) Integrate[k2 Log[1 + m2/k2], {k2, 0, 1}, Assumptions -> m2 > 0];
check["CW01", And @@ (Simplify[#, m2 > 0] === 0 & /@ {iI - Itil[m2], iI2 - I2til[m2], iL - loop[m2]}) ||
   And @@ (Abs[N[# /. m2 -> #2, 30]] < 10^-25 & @@@ Tuples[{{iI - Itil[m2], iI2 - I2til[m2], iL - loop[m2]}, {1/100, 1/3, 7/2}}]),
  "closed forms of I, I_2 and the HS loop (exact integration)"];

(* CW02 *)
check["CW02", Simplify[D[loop[m2], m2] - 4 Itil[m2]/(16 Pi^2), m2 > 0] === 0 && Simplify[1/(4 Limit[Itil[m2], m2 -> 0, Direction -> "FromAbove"]/(16 Pi^2))] === 4 Pi^2,
  "dLoop/dM^2 = 4 I(M); G_c = 1/(4 I(0)) = 4 Pi^2"];

(* CW03 *)
vhs[d_, g_] := d^2/g - loop[d^2];
vpp = D[vhs[d, g], {d, 2}] /. g -> 1/(4 Itil[d^2]/(16 Pi^2));
check["CW03", Simplify[vpp - 16 d^2 I2til[d^2]/(16 Pi^2), d > 0] === 0 &&
   Simplify[(16 d^2 I2til[d^2]/(16 Pi^2))/(4 I2til[d^2]/(16 Pi^2))] === 4 d^2,
  "HS: V''(Delta) at the gap = 16 Delta^2 I_2, m_sigma^2 = 4 Delta^2"];

(* CW04 *)
am = (1 - Sqrt[1 - 4 lam])/2; ap = (1 + Sqrt[1 - 4 lam])/2;
sig[x_] := x^(-am);
rhs = kap Integrate[sig[y], {y, 0, 1}, Assumptions -> 0 < lam < 1/4] +
   lam (1/x Integrate[sig[y], {y, 0, x}, Assumptions -> 0 < lam < 1/4 && 0 < x < 1] +
      Integrate[sig[y]/y, {y, x, 1}, Assumptions -> 0 < lam < 1/4 && 0 < x < 1]);
res = Simplify[(rhs - sig[x]) /. kap -> ap^2, 0 < lam < 1/4 && 0 < x < 1];
resn = Quiet@Max[Abs[N[(rhs - sig[x]) /. kap -> ap^2 /. {lam -> #[[1]], x -> #[[2]]}, 30]] & /@ {{1/10, 1/7}, {1/5, 1/2}, {6/25, 1/1000}}];
check["CW04", res === 0 || resn < 10^-20,
  "ladder threshold: Sigma = x^(-a_-) solves the linearized CJT equation iff kappa = (1+Sqrt[1-4 lambda])^2/4 (numerical residual at three (lambda, x) points below 10^-20: " <> ToString[TrueQ[resn < 10^-20]] <> ")"];

(* CW05 *)
dd = Integrate[Integrate[1/Max[x, y], {y, 0, 1}, Assumptions -> 0 < x < 1], {x, 0, 1}];
check["CW05", dd === 2, "Int_0^1 Int_0^1 dx dy/max(x,y) = " <> ToString[dd] <> ", hence kappa_c = 1 - 2 lambda for constant gaps"];

(* CW06 *)
gfun[d_] := (2/(d^2 I2til[d^2])) Itil[d^2];
ser = Normal[Series[gfun[1/u], {u, 0, 4}]];
lim0 = Limit[gfun[d], d -> 0, Direction -> "FromAbove"];
mn = NMinimize[{gfun[d], 10^-6 <= d <= 10}, d, WorkingPrecision -> 30];
check["CW06", Simplify[ser - (2 + 4 u^2/3 + 8 u^4/9)] === 0 || Simplify[Coefficient[ser, u, 0]] == 2 && Simplify[Coefficient[ser, u, 2]] > 0,
  "naive HS gap function at large Delta: " <> ToString[InputForm[Simplify[ser]]] <> " with u = 1/Delta"];
check["CW06b", lim0 === Infinity && mn[[1]] > 2,
  "naive HS gap function -> Infinity as Delta -> 0 and its minimum on [1e-6, 10] is " <> ToString[N[mn[[1]], 8]] <> " > 2: no root"];

(* CW07 BdG, symbolic *)
pa = {{{1, 0}, {0, 1}}, {{0, 1}, {1, 0}}, {{0, -I}, {I, 0}}, {{1, 0}, {0, -1}}};
gam = Table[ArrayFlatten[{{0, pa[[mu]]}, {If[mu == 1, pa[[1]], -pa[[mu]]], 0}}], {mu, 4}];
g5 = I gam[[1]].gam[[2]].gam[[3]].gam[[4]];
cc = I gam[[3]].gam[[1]];
sing = cc.g5;
al = Table[gam[[1]].gam[[i]], {i, 2, 4}];
h[q_, mm_] := mm gam[[1]] + Sum[q[[i]] al[[i]], {i, 3}];
nambu[K_, dl_, mm_, q_] := Module[{hp = h[q, mm], hmT = Transpose[h[-q, mm]], KD = K dl, mKT},
   mKT = -Transpose[KD];
   ArrayFlatten[{{hp, 0, 0, ConjugateTranspose[mKT]}, {0, hp, ConjugateTranspose[KD], 0}, {0, KD, -hmT, 0}, {mKT, 0, 0, -hmT}}]];
(* Delta real and positive; phi real; momenta real *)
q = {p1, p2, p3};
assum = Element[{p1, p2, p3, dl, mm, phi}, Reals] && dl > 0 && mm > 0;
kmix = Cos[phi] sing + I Sin[phi] cc;
HH = nambu[kmix, dl, mm, q];
herm = Simplify[ComplexExpand[HH - ConjugateTranspose[HH]], assum];
H2 = Simplify[ComplexExpand[HH.HH], assum];
pp = p1^2 + p2^2 + p3^2;
em = pp + dl^2 + mm^2 - 2 dl mm Sin[phi]; ep = pp + dl^2 + mm^2 + 2 dl mm Sin[phi];
minpoly = Simplify[ComplexExpand[(H2 - em IdentityMatrix[16]).(H2 - ep IdentityMatrix[16])], assum];
check["CW07", herm === ConstantArray[0, {16, 16}] && minpoly === ConstantArray[0, {16, 16}] &&
   Simplify[Tr[H2] - 8 (em + ep), assum] === 0,
  "BdG: Nambu matrix Hermitian; (H^2 - p^2 - M_-^2)(H^2 - p^2 - M_+^2) = 0, M_pm^2 = Delta^2 + m^2 pm 2 Delta m sin(phi); S channel (phi = 0): one mass sqrt(Delta^2+m^2)"];
check["CW07b", Diagonal[g5] === {-1, -1, 1, 1} && Simplify[(g5 - DiagonalMatrix[Diagonal[g5]])] === ConstantArray[0, {4, 4}],
  "gamma^ch = i g0 g1 g2 g3 = diag(-1,-1,1,1)"];

(* CW08 axion *)
vth[th_] := -(1/2) (loop[a + 2 dl mm Cos[th]] + loop[a - 2 dl mm Cos[th]]);
vpp8 = D[vth[th], {th, 2}] /. th -> Pi/2;
check["CW08", Simplify[vpp8 - dl^2 mm^2 I2til[a]/Pi^2, a > 0] === 0 &&
   Limit[4 I2til[dl^2 + mm^2]/I2til[dl^2], mm -> 0] === 4,
  "V''(pi/2) = Delta^2 m^2 I2til(Delta^2+m^2)/pi^2; with F^2 = Delta^2 I2til(Delta^2)/(4 pi^2): m_a^2/m^2 = 4 I_2(Delta^2+m^2)/I_2(Delta^2) -> 4"];

(* CW09 Pagels-Stokar at constant gap *)
ps = 1/(4 Pi^2) Integrate[k2 dl^2/(k2 + dl^2)^2, {k2, 0, 1}, Assumptions -> dl > 0];
check["CW09", Simplify[ps - 4 dl^2 I2til[dl^2]/(16 Pi^2), dl > 0] === 0, "Pagels-Stokar F^2 at constant gap = 4 Delta^2 I_2"];

(* CW10 CJT stationarity (three-point discretization, symmetric kernel) *)
nn = 3;
Ss = Array[S, nn]; ks = Array[kk, nn]; ws = Array[w, nn];
Km = Table[If[i <= j, K[i, j], K[j, i]], {i, nn}, {j, nn}];
sv = Ss/(ks + Ss^2);
Vf = Sum[ws[[i]] (-4 Log[1 + Ss[[i]]^2/ks[[i]]] + 8 Ss[[i]]^2/(ks[[i]] + Ss[[i]]^2)), {i, nn}] -
   4 Sum[ws[[i]] sv[[i]] Km[[i, j]] ws[[j]] sv[[j]], {i, nn}, {j, nn}];
okCW10 = And @@ Table[Simplify[D[Vf, Ss[[i]]] -
       8 ws[[i]] (ks[[i]] - Ss[[i]]^2)/(ks[[i]] + Ss[[i]]^2)^2 (Ss[[i]] - Sum[Km[[i, j]] ws[[j]] sv[[j]], {j, nn}])] === 0, {i, nn}];
check["CW10", okCW10, "dV_CJT/dSigma_i = 8 w_i (k_i^2 - Sigma_i^2)/(k_i^2+Sigma_i^2)^2 (Sigma_i - Sum_j K_ij w_j s_j): stationary exactly on the gap equation"];

(* CW11 *)
vks = -loop[d^2] + d^2 Itil[d^2]/(2 Pi^2) - d^2 Itil[d^2]^2 kk1/(4 Pi^2);
vhs1 = d^2/(4 Pi^2 kk1) - loop[d^2];
check["CW11", Simplify[(vks - vhs1) /. kk1 -> 1/Itil[d^2], d > 0] === 0, "V_KS = V_HS when K Itil(Delta^2) = 1 (constant coupling)"];

(* ---------------------------------------------------------------------------------------------- figures *)
oi = {RGBColor[0, 114/255, 178/255], RGBColor[213/255, 94/255, 0], RGBColor[0, 158/255, 115/255],
   RGBColor[204/255, 121/255, 167/255], RGBColor[230/255, 159/255, 0], RGBColor[86/255, 180/255, 233/255], Black};
dataDir = FileNameJoin[{root, "data", "condensate"}];
figDir = FileNameJoin[{root, "figures", "condensate"}];
rd[f_] := Rest[Import[FileNameJoin[{dataDir, f}], "CSV"]];
style = {Frame -> True, ImageSize -> 420, BaseStyle -> {FontFamily -> "DejaVu Sans", FontSize -> 11}};
(* Labels use the symbols of the documents: the cutoff is always Lambda_UV (never a bare Lambda). *)
lUV = Subscript["\[CapitalLambda]", "UV"];

(* F1: momentum-dependent CJT gap *)
f1 = ListLogLogPlot[{rd["cjt_sigma_setA.csv"], rd["cjt_sigma_setR.csv"], rd["cjt_sigma_setZ.csv"]},
   Joined -> True, PlotStyle -> {{oi[[1]], Thick}, {oi[[2]], Thick, Dashed}, {oi[[3]], Thick, DotDashed}},
   FrameLabel -> {Row[{"p^2 / ", Superscript[lUV, 2]}], Row[{"\[CapitalSigma](p) / ", lUV}]},
   PlotLegends -> Placed[{"set A: \[Kappa]=0.9, \[Lambda]=0.15", "set R: \[Kappa]=0.45, \[Lambda]=0.3", "set Z: \[Kappa]=0, \[Lambda]=0.3"}, {Left, Bottom}],
   PlotRange -> {{10^-12, 1}, {10^-5, 1}}, Evaluate[Sequence @@ style]];
Export[FileNameJoin[{figDir, "fig_cjt_gap_profiles.pdf"}], f1];

(* F2: critical lines *)
cl = rd["critical_lines.csv"];
f2 = Legended[Show[
    Plot[{(1 + Sqrt[1 - 4 l])^2/4, 1 - 2 l}, {l, 0, 0.25}, PlotStyle -> {{oi[[1]], Thick}, {oi[[2]], Thick, Dashed}}],
    ListPlot[cl[[All, {1, 2}]], PlotStyle -> oi[[1]], PlotMarkers -> {"\[FilledCircle]", 7}],
    Graphics[{Gray, Dashed, Line[{{0.25, -0.05}, {0.25, 1.05}}],
      oi[[3]], PointSize[0.025], Point[{0.15, 0.9}], Text[Style["A", 11, oi[[3]]], {0.15, 0.9}, {-2, -0.2}],
      oi[[4]], PointSize[0.025], Point[{0.30, 0.45}], Text[Style["R", 11, oi[[4]]], {0.30, 0.45}, {-2, -0.2}],
      oi[[5]], PointSize[0.025], Point[{0.30, 0.0}], Text[Style["Z", 11, oi[[5]]], {0.30, 0.0}, {-2, -0.6}],
      Black, Text[Style["\[Lambda] > 1/4: CJT condenses for every \[Kappa]", 9], {0.262, 0.62}, {0, 0}, {0, 1}]}],
    Evaluate[Sequence @@ style], Axes -> False, ImageSize -> 460, PlotRange -> {{0, 0.33}, {-0.05, 1.05}},
    FrameLabel -> {Row[{"\[Lambda] = ", Subscript["\[Alpha]", "eff"], "/\[Pi]"}], Row[{"\[Kappa] = ", Subscript["G", "4f"], Superscript[lUV, 2], "/(4\[Pi]^2)"}]}],
   Placed[LineLegend[{Directive[oi[[1]], Thick], Directive[oi[[2]], Thick, Dashed]},
     {"CJT ladder: (1+\[Sqrt](1-4\[Lambda]))^2/4  (dots: numerical)", "constant gap (HS, KS): 1-2\[Lambda]"}], Below]];
Export[FileNameJoin[{figDir, "fig_critical_lines.pdf"}], f2];

(* F3: HS and KS potentials *)
pa3 = rd["potentials_setA.csv"]; pr3 = rd["potentials_setR.csv"];
f3 = GraphicsRow[{
    ListPlot[{pa3[[All, {1, 2}]], pa3[[All, {1, 3}]]}, Joined -> True, PlotStyle -> {{oi[[1]], Thick}, {oi[[2]], Thick, Dashed}},
     PlotLegends -> Placed[{Subscript["V", "HS"], Subscript["V", "KS"]}, {Left, Top}], FrameLabel -> {Row[{"\[CapitalDelta] / ", lUV}], Row[{"V / ", Superscript[lUV, 4]}]},
     PlotLabel -> "set A", Evaluate[Sequence @@ style]],
    ListPlot[{pr3[[All, {1, 2}]], pr3[[All, {1, 3}]]}, Joined -> True, PlotStyle -> {{oi[[1]], Thick}, {oi[[2]], Thick, Dashed}},
     PlotLegends -> Placed[{Subscript["V", "HS"], Subscript["V", "KS"]}, {Left, Top}], FrameLabel -> {Row[{"\[CapitalDelta] / ", lUV}], Row[{"V / ", Superscript[lUV, 4]}]},
     PlotLabel -> "set R", Evaluate[Sequence @@ style]]}, ImageSize -> 840];
Export[FileNameJoin[{figDir, "fig_hs_ks_potentials.pdf"}], f3];

(* F4: gap versus contact coupling at lambda = 0.15 *)
gk = rd["gap_vs_kappa_lambda015.csv"];
f4 = ListPlot[{gk[[All, {1, 2}]], gk[[All, {1, 3}]], gk[[All, {1, 4}]]}, Joined -> True,
   PlotMarkers -> {{"\[FilledCircle]", 7}, {"\[FilledSquare]", 7}, {"\[FilledDiamond]", 8}},
   PlotStyle -> {oi[[1]], oi[[2]], oi[[3]]}, PlotLegends -> Placed[{"CJT  \[CapitalSigma](0)", "HS  \[CapitalDelta]", "KS  \[CapitalDelta]"}, {Left, Top}],
   FrameLabel -> {"\[Kappa] (contact coupling, \[Lambda] = 0.15)", Row[{"pair amplitude / ", lUV}]},
   GridLines -> {{1}, None}, Evaluate[Sequence @@ style]];
Export[FileNameJoin[{figDir, "fig_gap_vs_kappa.pdf"}], f4];

(* F5: axion potential *)
ap5 = rd["axion_potential_D0.2_m0.02.csv"];
f5 = ListPlot[ap5, Joined -> True, PlotStyle -> {oi[[1]], Thick},
   FrameLabel -> {Row[{"\[Theta] = \[Pi]/2 - ", Subscript["\[Theta]", "ax"], " (shifted variable; ", Subscript["\[Theta]", "ax"], " = axion phase)"}], Row[{"V(\[Theta]) - V(\[Pi]/2)  [", Superscript[lUV, 4], "]"}]},
   FrameTicks -> {{Automatic, None}, {{{0, "0"}, {Pi/2, "\[Pi]/2"}, {Pi, "\[Pi]"}, {3 Pi/2, "3\[Pi]/2"}, {2 Pi, "2\[Pi]"}}, None}},
   PlotLabel -> Row[{"\[CapitalDelta] = 0.2 ", lUV, ",  ", Subscript["m", "\[Mho]"], " = 0.02 ", lUV}], Evaluate[Sequence @@ style]];
Export[FileNameJoin[{figDir, "fig_axion_potential.pdf"}], f5];

(* F6: naive local HS gap function *)
nh = rd["naive_hs_gap_function.csv"];
f6 = ListLogLogPlot[nh, Joined -> True, PlotStyle -> {oi[[2]], Thick}, GridLines -> {None, {1, 2}},
   FrameLabel -> {Row[{"\[CapitalDelta] / ", lUV}], Row[{"left side K ", OverTilde["I"], " of the gap condition (a root needs 1)"}]},
   PlotLabel -> "naive local HS: no root", Evaluate[Sequence @@ style]];
Export[FileNameJoin[{figDir, "fig_naive_hs.pdf"}], f6];

(* F7: the parameter recursion *)
rl = rd["recursion_log.csv"];
f7 = ListLogPlot[{Select[rl[[All, {1, 3}]], #[[2]] > 0 &], Select[rl[[All, {1, 4}]], #[[2]] > 0 &], Select[rl[[All, {1, 5}]], #[[2]] > 0 &]},
   Joined -> True, PlotMarkers -> {{"\[FilledCircle]", 7}, {"\[FilledSquare]", 7}, {"\[FilledDiamond]", 8}},
   PlotStyle -> {oi[[1]], oi[[2]], oi[[3]]}, PlotLegends -> Placed[{"CJT", "HS", "KS"}, {Left, Top}],
   GridLines -> {None, {0.01}}, FrameLabel -> {"\[Kappa] (recursion step, \[Lambda] = 0.3)", Row[{"pair amplitude / ", lUV}]},
   Evaluate[Sequence @@ style]];
Export[FileNameJoin[{figDir, "fig_recursion.pdf"}], f7];
AppendTo[out, "# figures written: " <> StringRiffle[FileNames["*.pdf", figDir] /. s_String :> FileNameTake[s], ", "]];

npass = Count[out, s_String /; StringContainsQ[s, " PASS "]];
nfail = Count[out, s_String /; StringContainsQ[s, " FAIL "]];
AppendTo[out, "# SUMMARY " <> ToString[npass] <> " PASS, " <> ToString[nfail] <> " FAIL"];
Print[Last[out]];
Export[FileNameJoin[{root, "reports", "condensate_wolfram.txt"}], StringRiffle[out, "\n"] <> "\n", "Text"];
