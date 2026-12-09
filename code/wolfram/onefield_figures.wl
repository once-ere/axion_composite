(* onefield_figures.wl -- figures of Stage 3 (revision 11): uses the functions of onefield_superfluid.wl (set C, kappa 1.3,
   lam 0.05, Feynman gauge). Writes figures/onefield/*.pdf. *)
src = Import["code/wolfram/onefield_superfluid.wl", "Text"];
ToExpression[StringTake[src, StringPosition[src, "res = {};"][[1, 1]] - 1]];
kap0 = 1.3; lam0 = 0.05;
hs = scconst["HS", kap0, lam0, False]; ks = scconst["KS", kap0, lam0, False]; cj = sccjt[kap0, lam0, False];
mz = hs["mz2"];
pl = Plot[Evaluate[{vhs[d, kproj["L", d, kap0, lam0, mz, False]], vhs[d, kproj["R", d, kap0, lam0, mz, False]],
     vks[d, kproj["L", d, kap0, lam0, ks["mz2"], False]], vks[d, kproj["R", d, kap0, lam0, ks["mz2"], False]]}], {d, 0.005, 0.5},
   PlotStyle -> {Black, Gray, Directive[Black, Dashed], Directive[Gray, Dashed]}, Frame -> True,
   FrameLabel -> {"\[CapitalDelta] (units of \[CapitalLambda])", "V (units of \[CapitalLambda]^4)"},
   PlotLegends -> {"HS, channel L", "HS, channel R", "KS, channel L", "KS, channel R"}, ImageSize -> 420];
Export["figures/onefield/fig_potentials.pdf", pl];
cjfull = sccjt[kap0, lam0, False];
sol = Module[{ker = kern[kap0, lam0, cjfull["mz2"], False]}, cjtsolve[ker, {ConstantArray[0., n], ConstantArray[0.3, n], ConstantArray[0.3, n]}]];
p2 = ListLogLinearPlot[{Transpose[{Sqrt[k2], Abs[sol[[2]]]}], Transpose[{Sqrt[k2], Abs[sol[[3]]]}]}, Joined -> True,
   PlotStyle -> {Black, Gray}, Frame -> True, FrameLabel -> {"k (units of \[CapitalLambda])", "\[CapitalSigma](k)"},
   PlotLegends -> {"\[CapitalSigma]_L", "\[CapitalSigma]_R"}, ImageSize -> 420];
Export["figures/onefield/fig_cjt_gaps.pdf", p2];
p3 = Plot[{1 + 4 l, (1 + Sqrt[1 + 8 l])^2/4, 1 + l, (1 + Sqrt[1 + 2 l])^2/4}, {l, 0, 0.12},
   PlotStyle -> {Directive[Black, Dashed], Black, Directive[Gray, Dashed], Gray}, Frame -> True,
   FrameLabel -> {"\[Lambda] (Feynman gauge)", "critical \[Kappa]"},
   PlotLegends -> {"constant gap, L", "CJT, L", "constant gap, R", "CJT, R"},
   Epilog -> {PointSize[0.02], Point[{0.05, 1.3}], Text["set C", {0.05, 1.33}]}, ImageSize -> 420];
Export["figures/onefield/fig_critical_lines.pdf", p3];
ker = kern[kap0, lam0, cjfull["mz2"], False];
vt[t_, ch_] := cjtenergy[ker, If[ch == "L", {sol[[1]], t sol[[2]], sol[[3]]}, {sol[[1]], sol[[2]], t sol[[3]]}]]/(16 Pi^2);
p4 = ListLinePlot[{Table[{t, vt[t, "L"]}, {t, 0, 1.6, 0.05}], Table[{t, vt[t, "R"]}, {t, 0, 1.6, 0.05}]}, PlotStyle -> {Black, Gray},
   Frame -> True, FrameLabel -> {"t (\[CapitalSigma]_X = t \[CapitalSigma]_X^sol)", "V_CJT (units of \[CapitalLambda]^4)"},
   PlotLegends -> {"scale \[CapitalSigma]_L", "scale \[CapitalSigma]_R"}, ImageSize -> 420];
Export["figures/onefield/fig_cjt_hat.pdf", p4];
Print["figures written"];
