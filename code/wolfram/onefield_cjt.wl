(* onefield_cjt.wl -- checks OC01-OC04 of code/python/onefield_cjt.py in the Wolfram Language: the momentum-dependent
   ladder gap equations of the one dark spinor field (Dirac gap M, Cooper gaps DL, DR), CJT energy, seven starting points; gap values reported at the smallest momentum node. *)
n = 64; Needs["NumericalDifferentialEquationAnalysis`"];
{a, b} = {Log[10.^-6], 0.};
gq = GaussianQuadratureWeights[n, a, b, 30];
k2 = N[Exp[gq[[All, 1]]]]; w = N[gq[[All, 2]] k2];
dbar[p_, k_, mz2_] := With[{om = p + k + mz2}, 2/(om + Sqrt[Max[om^2 - 4 p k, 0]])];
setup[kG_, kD_, lam_, mz2_, landau_] := Module[{lg = lam If[landau, 3/4, 1], dm},
  dm = Outer[dbar[#1, #2, mz2] &, k2, k2];
  <|"M" -> ((kG + lg dm) . DiagonalMatrix[w k2] // N), "L" -> ((kD - 2 lg dm) . DiagonalMatrix[w k2] // N),
    "R" -> ((kD - lg/2 dm) . DiagonalMatrix[w k2] // N)|>];
smat[m_, l_, r_, k_] := Module[{a11 = k + l^2 + m^2, a12 = l m + m r, a22 = k + m^2 + r^2, det},
  det = a11 a22 - a12^2; {(l a22 - m a12)/det, ((-l a12 + m a11) + (m a22 - r a12))/(2 det), (-m a12 + r a11)/det}];
solve[ker_, st_] := Module[{m = ConstantArray[st[[1]], n], l = ConstantArray[st[[2]], n], r = ConstantArray[st[[3]], n], s, nm, nl, nr, err = 1., it = 0},
  While[err > 10.^-10 && it < 2000, it++;
   s = Transpose[MapThread[smat, {m, l, r, k2}]];
   nm = ker["M"] . s[[2]]; nl = ker["L"] . s[[1]]; nr = ker["R"] . s[[3]];
   err = Max[Abs[{nm - m, nl - l, nr - r}]]; m = (nm + m)/2; l = (nl + l)/2; r = (nr + r)/2]; {m, l, r}];
energy[ker_, {m_, l_, r_}] := Module[{s = Transpose[MapThread[smat, {m, l, r, k2}]], tr2, det, trln, trms},
  tr2 = l^2 + r^2 + 2 m^2; det = l r - m^2; trln = Log[(k2^2 + k2 tr2 + det^2)/k2^2];
  trms = l s[[1]] + 2 m s[[2]] + r s[[3]];
  Total[w k2 (-2 trln + 4 trms)] - 2 Total[w k2 (s[[1]] (ker["L"] . s[[1]]) + 2 s[[2]] (ker["M"] . s[[2]]) + s[[3]] (ker["R"] . s[[3]]))]];
starts = {{0.3, 0, 0}, {0, 0.3, 0.3}, {0, 0.3, -0.3}, {0.3, 0.3, 0.3}, {0.3, 0.3, -0.3}, {0.2, 0.1, 0.1}, {0.2, 0.1, -0.1}};
allsol[kG_, kD_, lam_, mz2_, landau_] := Module[{ker = setup[kG, kD, lam, mz2, landau]},
  SortBy[Table[With[{sol = solve[ker, st]}, {energy[ker, sol], sol[[1, 1]], sol[[2, 1]], sol[[3, 1]]}], {st, starts}], First]];
on[x_] := Abs[x] > 10.^-4;
res = {}; chk[id_, ok_, wh_] := (AppendTo[res, ok]; Print["CHECK ", id, " ", If[ok, "PASS", "FAIL"], "  ", wh]);
a1 = allsol[1.05, 0.5, 0., 0., False][[1, 2]]; b1 = allsol[0.95, 0.5, 0., 0., False][[1, 2]];
chk["OC01", on[a1] && ! on[b1], "Dirac gap at 1.05, 0.95: " <> ToString[{a1, b1}]];
boundary[mz2_, landau_, kd0_] := Module[{seq = {}, okmix = True, s, k},
  Do[s = allsol[1.2, kd0 + 0.02 i, 0.05, mz2, landau];
   AppendTo[seq, Which[on[s[[1, 2]]] && ! on[s[[1, 3]]] && ! on[s[[1, 4]]], "M", ! on[s[[1, 2]]] && on[s[[1, 3]]] && on[s[[1, 4]]], "L", True, "?"]];
   okmix = okmix && AllTrue[Select[s, on[#[[2]]] && (on[#[[3]]] || on[#[[4]]]) &], #[[1]] > s[[1, 1]] + 10.^-9 &], {i, 0, 12}];
  k = FirstPosition[seq, "L", {0}][[1]];
  {k > 1 && AllTrue[seq[[;; k - 1]], # == "M" &] && AllTrue[seq[[k ;;]], # == "L" &] && okmix,
   If[landau, "Landau", "Feynman"] <> " boundary at kD " <> ToString[kd0 + 0.02 (k - 1)] <> ", phases " <> StringJoin[seq] <> ", mixed points higher: " <> ToString[okmix]}];
{o1, w1} = boundary[0., False, 1.30]; {o2, w2} = boundary[0., True, 1.30];
chk["OC02", o1 && o2, w1 <> "; " <> w2];
{o1, w1} = boundary[0.04, False, 1.26]; {o2, w2} = boundary[0.04, True, 1.26];
chk["OC03", o1 && o2, w1 <> "; " <> w2];
s4 = allsol[0., 1.3, 0.25, 0., False][[1]];
chk["OC04", ! on[s4[[2]]] && ! on[s4[[3]]] && on[s4[[4]]], "vacuum " <> ToString[s4[[2 ;;]]]];
Print[Count[res, True], "/", Length[res], " checks PASS"];
