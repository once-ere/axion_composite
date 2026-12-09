(* onefield_check.wl -- the checks OF01-OF10 of code/python/onefield_check.py, in the Wolfram Language.
   One Dirac field mho with zeugon charges qL = 2 (left-handed part) and qR = 1 (right-handed part). *)
qL = 2; qR = 1; res = {};
chk[id_, ok_, what_] := (AppendTo[res, ok]; Print["CHECK ", id, " ", If[ok, "PASS", "FAIL"], "  ", what]);
weyl = {qL, -qR};
chk["OF01", Total[weyl^3] == 7 && Total[weyl] == 1, "Tr Q^3 = " <> ToString[Total[weyl^3]] <> ", Tr Q = " <> ToString[Total[weyl]]];
pairs = <|"Phi" -> {1, -1}, "DL" -> {2, 0}, "DR" -> {0, 2}|>;
z = Map[#.{qL, qR} &, pairs];
chk["OF02", Values[z] == {1, 4, 2}, "zeta charges " <> ToString[Normal[z]]];
r1 = MatrixRank[{pairs["Phi"]}]; r3 = MatrixRank[Values[pairs]];
chk["OF03", r1 == 1 && z["Phi"] != 0 && r3 == 2, "ranks " <> ToString[{r1, r3}]];
chk["OF04", {qL qR, -qL^2, -qR^2} == {2, -4, -1}, "exchange factors " <> ToString[{qL qR, -qL^2, -qR^2}]];
sols = SortBy[Select[Tuples[Range[-8, 8], 2], #[[1]] qL + #[[2]] qR == 0 && Total[#] != 0 && EvenQ[Total[Abs[#]]] &], Total[Abs[#]] &];
chk["OF05", Total[Abs[First[sols]]] == 6 && MemberQ[sols, {2, -4}], "smallest number-violating invariant " <> ToString[Take[sols, 2]]];
op = -2 pairs["Phi"] + pairs["DL"] - pairs["DR"];
chk["OF06", op == {0, 0}, "charges of conj(Phi)^2 DL conj(DR): " <> ToString[op]];
chk["OF07", Det[{{2, 1}, {1, 1}}] == 1, "det = " <> ToString[Det[{{2, 1}, {1, 1}}]]];
V = {1, -1}; tr = {Total[V weyl^2], Total[V^2 weyl], Total[V^3], Total[V]};
chk["OF08", tr == {3, 1, 0, 0}, "Tr V Q^2, Tr V^2 Q, Tr V^3, Tr V = " <> ToString[tr]];
keep = Select[Tuples[Range[0, 23], 2], AllTrue[Values[pairs], Function[c, Mod[c.#, 24] == 0]] &];
chk["OF09", keep == {{0, 0}, {12, 12}}, "unbroken rotations (units of pi/12): " <> ToString[keep]];
coop = KeyDrop[pairs, "Phi"];
keep2 = Select[Tuples[Range[0, 23], 2], AllTrue[Values[coop], Function[c, Mod[c.#, 24] == 0]] &];
chk["OF10", MatrixRank[Values[coop]] == 2 && keep2 == {{0, 0}, {0, 12}, {12, 0}, {12, 12}}, "Cooper phase: rank " <> ToString[MatrixRank[Values[coop]]] <> "; unbroken rotations (units of pi/12): " <> ToString[keep2]];
Print[Count[res, True], "/", Length[res], " checks PASS"];
