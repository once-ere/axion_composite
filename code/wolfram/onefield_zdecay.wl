(* onefield_zdecay.wl -- checks ZD01-ZD05 of code/python/onefield_zdecay.py in the Wolfram Language, computed independently:
   the vertices by a symbolic series expansion of the kinetic term, and the width in the rest frame of the zeugon with three
   explicit polarization vectors and explicit momenta, integrated over the axion energies with NIntegrate.
   Run from the repository root:
   wolframscript -file code/wolfram/onefield_zdecay.wl > reports/onefield_zdecay_wolfram.txt *)
tab = Rest[ReadList["reports/onefield_superfluid_table.txt", Word, RecordLists -> True]];
rowOf[m_, g_] := ToExpression /@ StringReplace[Drop[First[Select[tab, #[[1]] == m && #[[2]] == g &]], 2], "e" -> "*^"];
keys = {{"CJT", "Feynman"}, {"HS", "Feynman"}, {"KS", "Feynman"}, {"CJT", "Landau"}};
msig[{"CJT", "Feynman"}] = {0.3602, 0.4624}; msig[{"KS", "Feynman"}] = {0.3460, 0.4585};
msig[{"CJT", "Landau"}] = {0.4034, 0.4685}; msig[{"HS", "Feynman"}] = 2 Take[rowOf["HS", "Feynman"], 2];
lam = 0.05; alpha = Pi lam/2; g = Sqrt[4 Pi alpha]; hbar = 6.582119569*^-25; mpl = 2.435*^18; gstar = 106.75;
res = {}; chk[id_, ok_, wh_] := (AppendTo[res, TrueQ[ok]]; Print["CHECK ", id, " ", If[TrueQ[ok], "PASS", "FAIL"], "  ", wh]);
fmt[x_] := ToString[NumberForm[Chop[x, 10^-15], 6]];

(* symbolic kinetic term: X = L, R with charges 2, 1; theta_X = cX a; sigma_X; derivative symbols da (4-vector dot products
   are kept as formal products of the scalar symbols da and Z, enough to read the vertex coefficients) *)
kin = Sum[1/2 FX[x]^2 (1 + sX[x]/FX[x])^2 (cX[x] da + 2 qX[x] gg Z)^2, {x, {1, 2}}] /. {qX[1] -> 2, qX[2] -> 1};
sub[{dl_, dr_, mz_, fl_, fr_, fa_, ___}] := {FX[1] -> fl, FX[2] -> fr, cX[1] -> fa/fl^2, cX[2] -> -2 fa/fr^2, gg -> g};
coef[expr_, mon_] := Coefficient[Expand[expr], mon];

ok1 = True; t1 = {};
Do[r = rowOf @@ k; s = sub[r];
  norm = coef[kin, da^2] /. sX[_] -> 0 /. s; mix = coef[coef[kin, da], Z] /. sX[_] -> 0 /. s;
  axd = (cX[1] - 2 cX[2] /. s) r[[6]]; mz2 = coef[kin, Z^2] /. sX[_] -> 0 /. s;
  ok1 = ok1 && Abs[2 norm - 1] < 10^-3 && Abs[mix] < 10^-12 && Abs[axd - 1] < 10^-3 && Abs[Sqrt[2 mz2]/r[[3]] - 1] < 10^-4;
  AppendTo[t1, k[[1]] <> " " <> k[[2]] <> ": axion norm " <> fmt[2 norm] <> ", Z.da " <> fmt[mix] <> ", M_z from Z^2 term " <> fmt[Sqrt[2 mz2]] <> " vs " <> fmt[r[[3]]]], {k, keys}];
chk["ZD01", ok1, "g = " <> fmt[g] <> "; " <> StringRiffle[t1, "; "]];

ok2 = True; t2 = {};
Do[s = sub[rowOf @@ k]; zaa = coef[coef[kin, da^2], Z] /. sX[_] -> 0 /. s;
  avL = coef[coef[coef[kin, sX[1]], da], Z] /. sX[_] -> 0 /. s; avR = coef[coef[coef[kin, sX[2]], da], Z] /. sX[_] -> 0 /. s;
  ok2 = ok2 && zaa == 0 && Abs[avL - 8 g fa/fl /. Thread[{fa, fl} -> (rowOf @@ k)[[{6, 4}]]]] < 10^-12;
  AppendTo[t2, k[[1]] <> " " <> k[[2]] <> ": Z da da " <> fmt[zaa] <> ", sigma Z da " <> fmt[avL] <> ", " <> fmt[avR]], {k, keys}];
chk["ZD02", ok2, "no Z a a monomial (exact 0); " <> StringRiffle[t2, "; "] <> "; Z -> a a also excluded by Bose symmetry at angular momentum 1"];

ok3 = True; t3 = {};
Do[r = rowOf @@ k; ok3 = ok3 && r[[3]] < Min[msig[k]] && r[[3]] < 2 r[[1]];
  AppendTo[t3, k[[1]] <> " " <> k[[2]] <> ": M_z " <> fmt[r[[3]]] <> " < " <> fmt[msig[k]] <> ", 2 Delta_L " <> fmt[2 r[[1]]]], {k, keys}];
chk["ZD03", ok3, StringRiffle[t3, "; "]];

(* width in the rest frame: E1, E2 axion energies, p1 along z, p2 in the xz plane *)
width[k_, only_: {1, 2}] := Module[{r = rowOf @@ k, s, A, B, ms, M, Ff, amp2, e3, c12},
  s = sub[r]; ms = msig[k]; M = r[[3]];
  A = Table[coef[coef[coef[kin, sX[x]], da], Z] /. sX[_] -> 0 /. s, {x, 2}];
  B = Table[coef[coef[kin, sX[x]], da^2] /. sX[_] -> 0 /. s, {x, 2}];
  Ff[sq_] := Sum[A[[x]] B[[x]] sq/(sq - ms[[x]]^2), {x, only}];
  amp2[e1_?NumericQ, e2_?NumericQ] := Module[{e3 = M - e1 - e2, c, p1, p2, p3, v},
    c = (e3^2 - e1^2 - e2^2)/(2 e1 e2);
    p1 = {0, 0, e1}; p2 = e2 {Sqrt[Max[0, 1 - c^2]], 0, c}; p3 = -p1 - p2;
    (* s_jk = (p_j + p_k)^2 = (M - E_i)^2 - |p_i|^2 = M^2 - 2 M E_i *)
    v = -(Ff[M^2 - 2 M e1] p1 + Ff[M^2 - 2 M e2] p2 + Ff[M^2 - 2 M e3] p3);
    v.v];  (* sum over the three rest-frame polarization vectors of |eps.V|^2 *)
  NIntegrate[amp2[e1, e2], {e1, 0, M/2}, {e2, M/2 - e1, M/2}, PrecisionGoal -> 8, MaxRecursion -> 30]/(64 Pi^3 M)/3/6];
ok4 = True; t4 = {}; gam = <||>;
Do[r = rowOf @@ k; w = width[k]; gam[k] = w; wl = width[k, {1}]; wr = width[k, {2}];
  ok4 = ok4 && w > 0;
  AppendTo[t4, k[[1]] <> " " <> k[[2]] <> ": Gamma/M_z = " <> ToString[CForm[w/r[[3]]]] <> ", sigma_L alone " <> ToString[CForm[wl/r[[3]]]] <> ", sigma_R alone " <> ToString[CForm[wr/r[[3]]]]], {k, keys}];
chk["ZD04", ok4, StringRiffle[t4, "; "]];

gmin = Min[Values[gam]];
r5 = Table[With[{G = gmin L}, {L, G, hbar/G, Sqrt[G mpl/Sqrt[Pi^2 gstar/90]]}], {L, {1.*^13, 2.*^18}}];
chk["ZD05", And @@ (#[[3]] < 1 & /@ r5), "smallest width " <> ToString[CForm[gmin]] <> " Lambda_UV: " <>
  StringRiffle[("Lambda_UV = " <> ToString[CForm[#[[1]]]] <> " GeV: lifetime " <> ToString[CForm[#[[3]]]] <> " s, Gamma = H at T = " <> ToString[CForm[#[[4]]]] <> " GeV") & /@ r5, "; "]];

Print[Count[res, True], "/", Length[res], " checks PASS"];
