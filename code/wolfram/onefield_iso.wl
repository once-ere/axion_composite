(* onefield_iso.wl -- checks IS01-IS03 of code/python/onefield_iso.py in the Wolfram Language, computed independently:
   C(theta) by NDSolve and NIntegrate, its derivative by the derivative of an interpolation over theta (not by central
   differences), the cited constants of CI-ISO and CI-PDG.  Run from the repository root:
   wolframscript -file code/wolfram/onefield_iso.wl > reports/onefield_iso_wolfram.txt *)
res = {}; chk[id_, ok_, wh_] := (AppendTo[res, TrueQ[ok]]; Print["CHECK ", id, " ", If[TrueQ[ok], "PASS", "FAIL"], "  ", wh]);
beta = 0.038; as = Exp[3.044] 10^-10; mpl = 2.435*^18; faLam = 0.017616; dl = 0.180901;
dm02 = First[Select[ReadList["reports/onefield_dmde_python.txt", String], StringStartsQ[#, "CHECK DM02"] &]];
fas = ToExpression[StringReplace[#, "e+" -> "*^"]] & /@ StringCases[dm02, "f_a = " ~~ x : (DigitCharacter | "." | "e" | "+" | "-") .. ~~ "," :> x];
mas = {2*^-20, 1*^-5, 1, 100};
cmis[th_?NumericQ] := Module[{x0 = 10.^-3, c = -Sin[th]/5, s, y},
  s = NDSolve[{y''[x] + 1.5/x y'[x] + Sin[y[x]] == 0, y[x0] == th + c x0^2, y'[x0] == 2 c x0}, y, {x, x0, 400.},
    PrecisionGoal -> 11, AccuracyGoal -> 13, MaxSteps -> 10^6];
  NIntegrate[((y'[x]^2/2 + 1 - Cos[y[x]]) x^1.5) /. First[s], {x, 300., 400.}, MaxRecursion -> 40]/100.];
tab = Table[{t, cmis[t]}, {t, 0.05, 1.2, 0.025}];
ci = Interpolation[tab, InterpolationOrder -> 5];
rat[t_] := ci[t]/ci'[t];
r1 = rat[1.]; r814 = rat[0.814]; r01 = rat[0.1];
chk["IS01", Abs[r01/0.05 - 1] < 0.01 && r1 < 0.5,
  "C/C' = " <> ToString[r1] <> " at theta_i = 1, " <> ToString[r814] <> " at 0.814, " <> ToString[r01] <> " at 0.1 (harmonic 0.05)"];
ps = beta/(1 - beta) as;
rows = Table[With[{h = 2 Pi fas[[i]] Sqrt[ps] r1}, {mas[[i]], fas[[i]], h, 2 h^2/(Pi^2 mpl^2 as)}], {i, Length[fas]}];
chk["IS02", Length[fas] == 4, "A_s = " <> ToString[CForm[as]] <> ", P_S < " <> ToString[CForm[ps]] <> "; theta_i = 1: " <>
  StringRiffle[("m_a = " <> ToString[CForm[N[#[[1]]]]] <> " eV: H_I < " <> ToString[CForm[#[[3]]]] <> " GeV, r < " <> ToString[CForm[#[[4]]]]) & /@ rows, "; "]];
chk["IS03", AllTrue[rows, #[[3]] < 10^-4 dl #[[2]]/faLam &], "H_I/Delta_L = " <> ToString[CForm[rows[[1, 3]]/(dl rows[[1, 2]]/faLam)]]];
Print[Count[res, True], "/", Length[res], " checks PASS"];
