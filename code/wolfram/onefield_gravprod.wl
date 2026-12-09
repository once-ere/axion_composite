(* Graviton-exchange production SM SM -> chi chi, Wolfram cross-check of code/python/onefield_gravprod.py.
   Independent route: the final-pair spin sum is a Dirac trace with explicit 4x4 gamma matrices,
     sum |M|^2 = sum over initial states of Ttilde_i^{mu nu} Ttilde_i^{a b *} X_{mu nu a b},
     X^{mu nu a b} = (1/16) Tr[(p1slash + M)(gamma^mu q^nu + gamma^nu q^mu)(p2slash - M)(gamma^a q^b + gamma^b q^a)],
   and the angular integral is done by NIntegrate.
   WG01  sigma(s)/(M^2/Mbar^4) at s/M^2 = 5, 10, 100 against the Python GP01 values
   WG02  massless limit: sigma = a s/Mbar^4 for a Dirac pair; the Boltzmann rate of one Majorana species is
         2 gamma = 24 a T^8/(pi^4 Mbar^4) (int_0^inf x^6 K1(x) dx = 384); against Python GP02 (2 x its T = 10 M value)
   Report: reports/onefield_gravprod_wolfram.txt *)
root = DirectoryName[DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]]];
eta = DiagonalMatrix[{1, -1, -1, -1}];
s0 = {{0, 1}, {1, 0}}; s1 = {{0, -I}, {I, 0}}; s2 = {{1, 0}, {0, -1}};
z2 = ConstantArray[0, {2, 2}]; id2 = IdentityMatrix[2];
g0 = ArrayFlatten[{{z2, id2}, {id2, z2}}];
gi = ArrayFlatten[{{z2, #}, {-#, z2}}] & /@ {s0, s1, s2};
gam = Prepend[gi, g0];                                  (* gamma^mu, upper index *)
slash[p_] := Sum[eta[[m, m]] p[[m]] gam[[m]], {m, 4}];
dot[a_, b_] := a . eta . b;

finalX[p1_, p2_, mm_] := Module[{q = p1 - p2, A, B, G},
  G = Table[gam[[m]] q[[n]] + gam[[n]] q[[m]], {m, 4}, {n, 4}];
  A = slash[p1] + mm IdentityMatrix[4]; B = slash[p2] - mm IdentityMatrix[4];
  Table[Tr[A . G[[m, n]] . B . G[[a, b]]]/16, {m, 4}, {n, 4}, {a, 4}, {b, 4}]];

ttilde2[t_] := t - (1/2) Inverse[eta] Sum[eta[[m, m]] t[[m, m]], {m, 4}];
ttilde4[T_] := Module[{R},
  R = T - (1/2) Table[Inverse[eta][[m, n]] Sum[eta[[k, k]] T[[k, k, a, b]], {k, 4}], {m, 4}, {n, 4}, {a, 4}, {b, 4}];
  R - (1/2) Table[Inverse[eta][[a, b]] Sum[eta[[k, k]] R[[m, n, k, k]], {k, 4}], {m, 4}, {n, 4}, {a, 4}, {b, 4}]];
outer[t_] := Table[t[[m, n]] Conjugate[t[[a, b]]], {m, 4}, {n, 4}, {a, 4}, {b, 4}];
low4[T_] := Table[eta[[m, m]] eta[[n, n]] eta[[a, a]] eta[[b, b]] T[[m, n, a, b]], {m, 4}, {n, 4}, {a, 4}, {b, 4}];

initial[e_] := Module[{k1 = {e, 0, 0, e}, k2 = {e, 0, 0, -e}, ts, tf, pols, vt = 0, f1, f2, t},
  ts = Table[k1[[m]] k2[[n]] + k2[[m]] k1[[n]] - Inverse[eta][[m, n]] dot[k1, k2], {m, 4}, {n, 4}];
  tf = ttilde4[finalX[k1, k2, 0]];
  pols = {{0, 1, 0, 0}, {0, 0, 1, 0}};
  Do[f1 = Outer[Times, k1, e1] - Outer[Times, e1, k1]; f2 = Outer[Times, k2, e2] - Outer[Times, e2, k2];
     t = f1 . eta . Transpose[f2] + f2 . eta . Transpose[f1] - (1/2) Inverse[eta] Tr[f1 . eta . Transpose[f2] . eta];
     vt += outer[ttilde2[t]], {e1, pols}, {e2, pols}];
  4 (1/2) outer[ttilde2[ts]] + (45/2) tf + 12 (1/2) vt];

sigmaHat[x_, mm_] := Module[{e = Sqrt[x]/2, I0, beta, pf, amp},
  I0 = N[initial[e]]; beta = Sqrt[1 - 4 mm^2/x]; pf = e beta;
  amp[c_?NumericQ] := Module[{sn = Sqrt[1 - c^2]},
    Re[Total[Flatten[I0 low4[N[finalX[{e, pf sn, 0, pf c}, {e, -pf sn, 0, -pf c}, mm]]]]]]];
  NIntegrate[amp[c], {c, -1, 1}, PrecisionGoal -> 10]/x^2/(2 x) beta/(32 Pi^2) 2 Pi];

num[str_] := ToExpression[StringReplace[str, "e" -> "*^"]];
lines = StringSplit[Import[FileNameJoin[{root, "reports", "onefield_gravprod_python.txt"}], "Text"], "\n"];
gp01 = First[Select[lines, StringStartsQ[#, "CHECK GP01"] &]];
pyvals = num /@ StringSplit[StringTrim[Last[StringSplit[gp01, "100: "]]], ", "];
gp02 = First[Select[lines, StringStartsQ[#, "CHECK GP02"] &]];
pyb = num[First[StringCases[gp02, RegularExpression["([0-9.]+e[+\\-][0-9]+) at T = 10 M"] -> "$1"]]];

out = {};
chk[id_, ok_, msg_] := (AppendTo[out, "CHECK " <> id <> If[ok, " PASS  ", " FAIL  "] <> msg]; Print[Last[out]]);
wv = sigmaHat[#, 1] & /@ {5, 10, 100};
rel = Abs[wv/pyvals[[2 ;; 4]] - 1];
chk["WG01", Max[rel] < 1*^-4, "sigma/(M^2/Mbar^4) at s/M^2 = 5, 10, 100: " <>
   StringRiffle[ToString[NumberForm[#, 6]] & /@ wv, ", "] <> "; largest relative difference from Python " <>
   ToString[CForm[Max[rel]]]];
a = sigmaHat[1, 0];
b2 = 24 a/Pi^4;
chk["WG02", Abs[b2/(2 pyb) - 1] < 0.01, "massless Dirac pair: sigma = " <> ToString[NumberForm[a, 6]] <>
   " s/Mbar^4; Majorana Boltzmann rate 2 gamma = " <> ToString[NumberForm[b2, 6]] <> " T^8/Mbar^4; Python at T = 10 M " <>
   ToString[NumberForm[2 pyb, 6]] <> " (the mass lowers it by about 1 per cent)"];
Export[FileNameJoin[{root, "reports", "onefield_gravprod_wolfram.txt"}],
  "Graviton-exchange production of the heavy quasi-particles, Wolfram cross-check\n" <> StringRiffle[out, "\n"] <> "\n" <>
   ToString[Count[out, _?(StringContainsQ[#, " PASS "] &)]] <> "/" <> ToString[Length[out]] <> " checks PASS\n", "Text"];
