(* onefield_torsion.wl -- checks TO01-TO03 of code/python/onefield_torsion.py in the Wolfram Language, exactly where possible.
   Run from the repository root:
   wolframscript -file code/wolfram/onefield_torsion.wl > reports/onefield_torsion_wolfram.txt *)
res = {}; chk[id_, ok_, wh_] := (AppendTo[res, TrueQ[ok]]; Print["CHECK ", id, " ", If[TrueQ[ok], "PASS", "FAIL"], "  ", wh]);
kappa = 13/10; lmax = 0.80214;
jj = {2, 2, -4}; j5 = {2, 2, 4};
tot = gV jj + c j5;
chk["TO01", Simplify[tot == {2 (gV + c), 2 (gV + c), -4 (gV - c)}],
  "G_V J.J + c J5.J5 -> " <> ToString[Factor /@ tot, InputForm] <> " (exact, symbolic G_V and c)"];
(* fraction c/G_V with c = 3/(16 Mbar^2), G_V = 2 pi^2 kappa/Lambda^2 *)
r = Simplify[(3/(16 mb^2))/(2 Pi^2 kappa/L^2)];
coef = r /. {L -> 1, mb -> 1};
chk["TO02", Simplify[r - coef L^2/mb^2] === 0 && Abs[N[coef] - 0.0073068] < 10^-7 && N[coef lmax^2] < 0.005,
  "r_tor = " <> ToString[coef, InputForm] <> " (Lambda/Mbar)^2 = " <> ToString[N[coef, 8]] <> " (Lambda/Mbar)^2; at " <> ToString[lmax] <> " Mbar: " <> ToString[N[coef lmax^2]]];
lphi = x /. First[Solve[coef x^2 == 1 && x > 0, x]];
lbind = x /. First[Solve[(2 (3/16)/(4 Pi^2)) x^2 == 1 && x > 0, x]];
chk["TO03", N[lphi] > lmax && N[lbind] > lmax,
  "Phi attracted above Lambda = " <> ToString[lphi, InputForm] <> " = " <> ToString[N[lphi, 6]] <> " Mbar; torsion alone binds a Cooper pair at " <>
   ToString[lbind, InputForm] <> " = " <> ToString[N[lbind, 6]] <> " Mbar"];
Print[Count[res, True], "/", Length[res], " checks PASS"];
