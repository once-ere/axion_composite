(* onefield_phases.wl -- checks OP01-OP03 of code/python/onefield_phases.py in the Wolfram Language (NMinimize by differential
   evolution on the box [0,1]^3, both values 0 and Pi of the relative phase). *)
ell[s_?NumericQ] := If[s <= 0, 0., (1 - s^2)/2 Log[1 + s] + s/2 + s^2/2 Log[s]];
vv[m_, dl_, dr_, psi_, kP_, kL_, kR_] := Module[{a = dl^2 + dr^2 + 2 m^2, d2, d},
  d2 = dl^2 dr^2 + m^4 - 2 dl dr m^2 Cos[psi]; d = Sqrt[Max[a^2 - 4 d2, 0]];
  2 m^2/kP + dl^2/kL + dr^2/kR - ell[(a + d)/2] - ell[Max[(a - d)/2, 0]]];
mini[kP_, kL_, kR_] := Module[{r, best = {Infinity, {}}},
  Do[r = Quiet@NMinimize[{vv[m, l, rr, psi, kP, kL, kR], 0 <= m <= 1 && 0 <= l <= 1 && 0 <= rr <= 1}, {m, l, rr},
       Method -> "DifferentialEvolution"];
     If[r[[1]] < best[[1]], best = {r[[1]], {m, l, rr} /. r[[2]]}], {psi, {0, Pi}}]; best];
res = {}; chk[id_, ok_, w_] := (AppendTo[res, ok]; Print["CHECK ", id, " ", If[ok, "PASS", "FAIL"], "  ", w]);
a = mini[0.9, 10.^-9, 10.^-9][[2, 1]]; b = mini[1.2, 10.^-9, 10.^-9][[2, 1]];
chk["OP01", a < 10.^-3 && b > 0.1, "Dirac gap " <> ToString[{a, b}]];
lam = 0.05; kG = 1.2;
ph = Table[kD -> Map[# > 10.^-3 &, mini[kG + 2 lam, kD - 4 lam, kD - lam][[2]]], {kD, 1.40, 1.65, 0.01}];
all3 = Count[ph[[All, 2]], {True, True, True}];
chk["OP02", ph[[2, 2]] == {True, False, False} && ph[[3, 2]] == {False, True, True} && all3 == 0,
  "phases at 1.41, 1.42: " <> ToString[{ph[[2, 2]], ph[[3, 2]]}] <> ", points with all three: " <> ToString[all3]];
v1 = mini[1.5, 1.5, 1.5][[1]]; v2 = mini[1.5, 10.^-9, 10.^-9][[1]];
chk["OP03", Abs[v1 - v2] < 10.^-8, "V " <> ToString[{v1, v2}]];
Print[Count[res, True], "/", Length[res], " checks PASS"];
