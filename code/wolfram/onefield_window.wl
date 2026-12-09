(* onefield_window.wl -- check SF09 of code/python/onefield_window.py (window of couplings); functions as in onefield_superfluid.wl.
   Original header of the functions: checks SF01-SF08 of code/python/onefield_superfluid.py in the Wolfram Language: the Cooper-phase
   superfluid of the one dark spinor field by CJT (momentum dependent), HS and KS (constant gaps), Feynman and Landau gauges,
   self-consistent zeugon mass, decay constants, axion and Preskill bound.  Conventions as in the Python program. *)
Needs["NumericalDifferentialEquationAnalysis`"];
n = 64; {a0, b0} = {Log[10.^-6], 0.}; gq = GaussianQuadratureWeights[n, a0, b0, 30];
k2 = N[Exp[gq[[All, 1]]]]; w = N[gq[[All, 2]] k2];
dbar[p_, k_, mz2_] := With[{om = p + k + mz2}, 2/(om + Sqrt[Max[om^2 - 4 p k, 0.]])];
it[d2_] := If[d2 > 0, 1 - d2 Log[1 + 1/d2], 1.]; i2t[d2_] := Log[1 + 1/d2] - 1/(1 + d2);
loop[m2_] := If[m2 <= 0, 0., (Log[1 + m2] + m2 - m2^2 Log[1 + 1/m2])/(8 Pi^2)];
fx = <|"L" -> -2., "R" -> -0.5, "M" -> 1.|>;
dmat[mz2_] := dmat[mz2] = Outer[dbar[#1, #2, mz2] &, k2, k2];
dbl[d_, mz2_] := Module[{wv = k2/(k2 + d^2), dm = dmat[mz2]}, ((w wv) . dm . (w wv))/Total[w wv]^2];
kproj[ch_, d_, kap_, lam_, mz2_, lan_] := kap + fx[ch] lam If[lan, 0.75, 1.] dbl[d, mz2];
vhs[d_, k_] := 0.5 (d^2/(4 Pi^2 k) - loop[d^2]);
vks[d_, k_] := 0.5 (-loop[d^2] + d^2 it[d^2]/(2 Pi^2) - k d^2 it[d^2]^2/(4 Pi^2));
hsgap[ch_, kap_, lam_, mz2_, lan_] := Module[{f, lo = 10.^-7, hi = 1., mid},
  f[d_] := kproj[ch, d, kap, lam, mz2, lan] it[d^2] - 1;
  If[f[lo] <= 0, Return[0.]]; If[f[hi] > 0, Return[hi]];
  Do[mid = Sqrt[lo hi]; If[f[mid] > 0, lo = mid, hi = mid], {40}]; Sqrt[lo hi]];
ksgap[ch_, kap_, lam_, mz2_, lan_] := Module[{grid = Table[10.^(-7 + 7 i/200), {i, 0, 200}], v, cand, best, fv},
  fv[d_] := vks[d, kproj[ch, d, kap, lam, mz2, lan]];
  v = fv /@ grid;
  cand = Select[Range[2, 200], v[[#]] < v[[# - 1]] && v[[#]] <= v[[# + 1]] && v[[#]] < 0 &];
  If[cand === {}, Return[0.]]; best = First[MinimalBy[cand, v[[#]] &]];
  Module[{a = grid[[best - 1]], b = grid[[best + 1]], g = (Sqrt[5.] - 1)/2, c, e},
   c = b - g (b - a); e = a + g (b - a);
   Do[If[fv[c] < fv[e], b = e, a = c]; c = b - g (b - a); e = a + g (b - a), {50}]; (a + b)/2]];
f2c[d_] := If[d > 0, d^2 i2t[d^2]/(8 Pi^2), 0.]; vc[d_] := d it[d^2]/(8 Pi^2);
scconst[meth_, kap_, lam_, lan_] := Module[{mz2 = 0., gf = If[meth == "HS", hsgap, ksgap], dl, dr, new, kl, kr, vf},
  Do[dl = gf["L", kap, lam, mz2, lan]; dr = gf["R", kap, lam, mz2, lan];
   new = 2 Pi^2 lam (16 f2c[dl] + 4 f2c[dr]); If[Abs[new - mz2] < 10.^-12, mz2 = new; Break[]]; mz2 = (mz2 + new)/2, {60}];
  dl = gf["L", kap, lam, mz2, lan]; dr = gf["R", kap, lam, mz2, lan];
  kl = kproj["L", dl, kap, lam, mz2, lan]; kr = kproj["R", dr, kap, lam, mz2, lan]; vf = If[meth == "HS", vhs, vks];
  <|"dL" -> dl, "dR" -> dr, "mz2" -> mz2, "FL2" -> f2c[dl], "FR2" -> f2c[dr], "vL" -> vc[dl], "vR" -> vc[dr],
    "V" -> If[dl > 0, vf[dl, kl], 0] + If[dr > 0, vf[dr, kr], 0], "KL" -> kl, "KR" -> kr|>];
(* CJT *)
kern[kap_, lam_, mz2_, lan_] := Module[{lg = lam If[lan, 0.75, 1.], dm = dmat[mz2]},
  <|"M" -> (-kap + lg dm) . DiagonalMatrix[w k2], "L" -> (kap - 2 lg dm) . DiagonalMatrix[w k2], "R" -> (kap - lg/2 dm) . DiagonalMatrix[w k2]|>];
smat[m_, l_, r_, k_] := Module[{a11 = k + l^2 + m^2, a12 = l m + m r, a22 = k + m^2 + r^2, det},
  det = a11 a22 - a12^2; {(l a22 - m a12)/det, ((-l a12 + m a11) + (m a22 - r a12))/(2 det), (-m a12 + r a11)/det}];
cjtsolve[ker_, {m0_, l0_, r0_}] := Module[{m = m0, l = l0, r = r0, s, nm, nl, nr, err = 1., c = 0},
  While[err > 10.^-11 && c < 4000, c++; s = Transpose[MapThread[smat, {m, l, r, k2}]];
   nm = ker["M"] . s[[2]]; nl = ker["L"] . s[[1]]; nr = ker["R"] . s[[3]];
   err = Max[Abs[{nm - m, nl - l, nr - r}]]; m = (nm + m)/2; l = (nl + l)/2; r = (nr + r)/2]; {m, l, r}];
cjtenergy[ker_, {m_, l_, r_}] := Module[{s = Transpose[MapThread[smat, {m, l, r, k2}]], trln, trms},
  trln = Log[(k2^2 + k2 (l^2 + r^2 + 2 m^2) + (l r - m^2)^2)/k2^2]; trms = l s[[1]] + 2 m s[[2]] + r s[[3]];
  Total[w k2 (-2 trln + 4 trms)] - 2 Total[w k2 (s[[1]] (ker["L"] . s[[1]]) + 2 s[[2]] (ker["M"] . s[[2]]) + s[[3]] (ker["R"] . s[[3]]))]];
gapat[ch_, p_, kap_, lam_, mz2_, lan_, s_] := Module[{lg = lam If[lan, 0.75, 1.], kc = If[ch == "M", -kap, kap], idx = <|"L" -> 1, "M" -> 2, "R" -> 3|>[ch]},
  Total[(kc + fx[ch] lg (dbar[p, #, mz2] & /@ k2)) w k2 s[[idx]]]];
f2ps[ch_, x_, kap_, lam_, mz2_, lan_, {m_, l_, r_}] := Module[{s = Transpose[MapThread[smat, {m, l, r, k2}]], h = 10.^-4, dd},
  dd = Table[(gapat[ch, k2[[j]] Exp[h], kap, lam, mz2, lan, s] - gapat[ch, k2[[j]] Exp[-h], kap, lam, mz2, lan, s])/(2 h k2[[j]]), {j, n}];
  Total[w k2 (x^2 - k2 x dd/2)/(k2 + x^2)^2]/(8 Pi^2)];
vps[x_] := Total[w k2 x/(k2 + x^2)]/(8 Pi^2);
sccjt[kap_, lam_, lan_] := Module[{mz2 = 0., sol = {ConstantArray[0., n], ConstantArray[0.3, n], ConstantArray[0.3, n]}, ker, fl, fr, new},
  Do[ker = kern[kap, lam, mz2, lan]; sol = cjtsolve[ker, sol];
   fl = f2ps["L", sol[[2]], kap, lam, mz2, lan, sol]; fr = f2ps["R", sol[[3]], kap, lam, mz2, lan, sol];
   new = 2 Pi^2 lam (16 fl + 4 fr); If[Abs[new - mz2] < 10.^-10, mz2 = new; Break[]]; mz2 = (mz2 + new)/2, {40}];
  ker = kern[kap, lam, mz2, lan]; sol = cjtsolve[ker, sol];
  fl = f2ps["L", sol[[2]], kap, lam, mz2, lan, sol]; fr = f2ps["R", sol[[3]], kap, lam, mz2, lan, sol];
  <|"dL" -> Abs[sol[[2, 1]]], "dR" -> Abs[sol[[3, 1]]], "mz2" -> mz2, "FL2" -> fl, "FR2" -> fr, "vL" -> Abs[vps[sol[[2]]]], "vR" -> Abs[vps[sol[[3]]]],
    "V" -> cjtenergy[ker, sol]/(16 Pi^2)|>];
derived[r_, lam_] := Module[{fl = r["FL2"], fr = r["FR2"], fa, g = Sqrt[2 Pi^2 lam]},
  fa = Sqrt[fl fr/(fr + 4 fl)]; <|"fa" -> fa, "ma2" -> 2 r["vL"] r["vR"]^2 (fr + 4 fl)/(fl fr), "Mz" -> Sqrt[r["mz2"]], "LamP" -> 64 Pi^3 Sqrt[r["mz2"]]/(g^3 7)|>];
res = {}; chk[id_, ok_, wh_] := (AppendTo[res, ok]; Print["CHECK ", id, " ", If[ok, "PASS", "FAIL"], "  ", wh]);
win = Select[Tuples[{{1.1, 1.2, 1.3, 1.4}, {0.02, 0.05, 0.1}}],
   Function[p, AllTrue[Tuples[{{False, True}, {"HS", "KS"}}], With[{q = scconst[#[[2]], p[[1]], p[[2]], #[[1]]]}, q["dL"] > 10.^-4 && q["dR"] > 10.^-4] &]]];
chk["SF09", win == {{1.1, 0.02}, {1.2, 0.02}, {1.2, 0.05}, {1.3, 0.02}, {1.3, 0.05}, {1.4, 0.02}, {1.4, 0.05}, {1.4, 0.1}}, "window (both gaps, HS and KS, both gauges): " <> ToString[win]];
Print[Count[res, True], "/", Length[res], " checks PASS"];
