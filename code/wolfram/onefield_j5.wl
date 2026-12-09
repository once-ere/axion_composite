(* onefield_j5.wl -- checks OJ01-OJ04 of code/python/onefield_j5.py in the Wolfram Language: Fierz form of J.J and
   J5.J5 for one Dirac field (exact Grassmann algebra; generators 1..4 = psi, 5..8 = psi^dag), and the momentum-dependent
   CJT ladder of code/wolfram/onefield_cjt.wl with the corresponding contact couplings plus the zeugon. *)
gmul[a_Association, b_Association] := Module[{out = <||>},
  KeyValueMap[Function[{ka, va}, KeyValueMap[Function[{kb, vb},
      If[Intersection[ka, kb] === {}, With[{seq = Join[ka, kb]},
        With[{sgn = Signature[seq], k = Sort[seq]}, out[k] = Lookup[out, Key[k], 0] + sgn va vb]]]], b]], a];
  Select[out, # =!= 0 &]];
gadd[a_, b_, c_: 1] := Select[Merge[{a, (c #) & /@ b}, Total], Chop[#] =!= 0 &];
ps[n_] := <|{n} -> 1|>; dg[n_] := <|{4 + n} -> 1|>;
s = {IdentityMatrix[2], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
sb = {IdentityMatrix[2], -PauliMatrix[1], -PauliMatrix[2], -PauliMatrix[3]};
eta = {1, -1, -1, -1};
bil[g_] := Fold[gadd[#1, gmul[dg[#2[[1]]], ps[#2[[2]]]], g[[#2[[1]], #2[[2]]]]] &, <||>, Select[Tuples[Range[4], 2], g[[#[[1]], #[[2]]]] =!= 0 &]];
jv = Table[bil[ArrayFlatten[{{sb[[m]], 0}, {0, s[[m]]}}]], {m, 4}];
j5 = Table[bil[ArrayFlatten[{{-sb[[m]], 0}, {0, s[[m]]}}]], {m, 4}];
sq[j_] := Fold[gadd[#1, gmul[j[[#2]], j[[#2]]], eta[[#2]]] &, <||>, Range[4]];
dL = gadd[gmul[ps[1], ps[2]], gmul[ps[2], ps[1]], -1]; dR = gadd[gmul[ps[3], ps[4]], gmul[ps[4], ps[3]], -1];
dLd = gadd[gmul[dg[2], dg[1]], gmul[dg[1], dg[2]], -1]; dRd = gadd[gmul[dg[4], dg[3]], gmul[dg[3], dg[4]], -1];
phi = gadd[gmul[dg[3], ps[1]], gmul[dg[4], ps[2]]]; phid = gadd[gmul[dg[1], ps[3]], gmul[dg[2], ps[4]]];
cands = {gmul[dLd, dL], gmul[dRd, dR], gmul[phid, phi]};
decomp[o_] := Module[{c = Table[With[{k = First[Keys[cd]]}, Lookup[o, Key[k], 0]/cd[k]], {cd, cands}], rest},
  rest = Fold[gadd[#1, #2[[1]], -#2[[2]]] &, o, Transpose[{cands, c}]]; {c, Length[rest]}];
src = Import["code/wolfram/onefield_cjt.wl", "Text"];
ToExpression[StringTake[src, StringPosition[src, "res = {};"][[1, 1]] - 1]];
res = {}; chk[id_, ok_, wh_] := (AppendTo[res, ok]; Print["CHECK ", id, " ", If[ok, "PASS", "FAIL"], "  ", wh]);
{fv, rv} = decomp[sq[jv]]; {f5, r5} = decomp[sq[j5]];
chk["OJ01", fv == {2, 2, -4} && f5 == {2, 2, 4} && rv == 0 && r5 == 0,
  "J.J -> (DL, DR, Phi) " <> ToString[fv] <> ", J5.J5 -> " <> ToString[f5] <> ", remainders " <> ToString[{rv, r5}]];
ker = setup[1.3, 1.3, 0., 0., False];
vP = energy[ker, solve[ker, {0.3, 0, 0}]]; vC = energy[ker, solve[ker, {0, 0.3, 0.3}]];
chk["OJ02", Abs[vP - vC] < 10.^-8 && vP < -10.^-3, "V Phi-only " <> ToString[NumberForm[vP, 10]] <> ", V Cooper-only " <> ToString[NumberForm[vC, 10]]];
bad = Select[Tuples[{{False, True}, {0.02, 0.05, 0.1}, {1.1, 1.3, 1.5}}],
   With[{v = allsol[#[[3]], #[[3]], #[[2]], 0., #[[1]]][[1]]}, ! (on[v[[2]]] && ! on[v[[3]]] && ! on[v[[4]]])] &];
chk["OJ03", bad === {}, "Phi-only vacuum at all 18 points" <> If[bad === {}, "", " except " <> ToString[bad]]];
v4 = Table[allsol[-1.3, 1.3, 0.05, 0., g][[1, 2 ;;]], {g, {False, True}}];
chk["OJ04", AllTrue[v4, ! on[#[[1]]] && on[#[[2]]] && on[#[[3]]] &], "vacua (M, DL, DR) Feynman, Landau: " <> ToString[Round[v4, 0.0001]]];
Print[Count[res, True], "/", Length[res], " checks PASS"];
