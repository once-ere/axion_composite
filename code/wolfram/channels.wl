(* ::Package:: *)
(* channels.wl -- PROJECT axion_composite: Wolfram Language checks of the pairing-channel competition computed by the
   Rust program `channels` (code/rust/condensate/src/bin/channels.rs) and cross-checked by code/python/channels_check.py.

   THE PROBLEM (repeated here so that this file is self-contained)
     Two dark-spinor species mho_1 (zeta charge +2) and mho_2 (zeta charge -1) exchange the zeugon, a massive vector
     boson of mass M (M2 = M^2, in units of the cutoff Lambda_UV = 1).  The pair amplitude obeys, in the linearized
     ladder approximation (Euclidean momenta),
         Sigma(p) = (lambda/4) Int dk^2 k^2 < gamma_mu khat Sigma(k) khat gamma_nu D_{mu nu}(p - k) >,
         D_{mu nu}(q) = [delta_{mu nu} - (1 - xi) q_mu q_nu / q^2]/(q^2 + M^2),
     lambda = lambda_zeta the zeugon coupling, xi the gauge parameter (1 Feynman, 0 Landau), < > the average over the
     directions of k.  Sigma is expanded in the covariant structures of one O(4) channel (spin J = 0, 1, 2); the
     discretized equation is Sigma = lambda A Sigma, so the pair forms at lambda_c = 1/mu_max, mu_max the largest real
     eigenvalue of A.  The smallest lambda_c is the leading pairing instability.

   WHAT THIS PROGRAM CHECKS (every check prints "CHECK <id> PASS|FAIL <text>")
     CHW1  exact angular average: Int_0^Pi dpsi (2/Pi) Sin[psi]^2 / (p^2 + k^2 - 2 p k Cos[psi]) = 1/Max[p^2, k^2]
           (this is why the massless scalar ladder is the kernel 1/max(x, y) of the condensation program)
     CHW2  exact Dirac algebra of the scalar channel: Sum_{mu nu} gamma_mu gamma_nu (numerator of D_{mu nu}) = 4 (Feynman),
           3 (Landau), i.e. 4 - (1 - xi); with the normalization 1/4 this gives the ratio 4/3 between the massless
           limits 1/3 (Landau) and 1/4 (Feynman) of the scalar critical coupling
     CHW3  the largest real eigenvalue of every exported operator (xi = 1, M2 = 0.0064, 180-node grid), computed here
           with the Wolfram eigenvalue solver, equals the Rust value in data/channels/critical_couplings.csv
     CHW4  the Lorentz-scalar gap channel J0-even has the smallest lambda_c among the exported operators
     CHW5  benchmark set A (contact coupling kappa = 0.9 AND zeugon lambda = 0.15): the eigenvalues of the 12 exported
           combined operators kappa A_contact + lambda A_zeugon equal Rust, and the scalar gap channel leads with
           mu_max > 1 while every other channel has mu_max < 1 (the contact operator is the current-current operator, the zeugon kernel with D_{mu nu} = delta)
   FIGURE (colour-blind-safe Okabe-Ito palette): figures/channels/fig_channel_ranking.pdf, the critical coupling of every
     channel for both gauges and M2 = 0, 0.0064, 0.04, read from data/channels/critical_couplings.csv.

   HOW TO RUN:  wolframscript -file code/wolfram/channels.wl   (after the Rust program `channels`)
   It writes reports/channels_wolfram.txt.
*)

root = FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
out = {"# channels.wl (Wolfram Language) -- checks of the pairing-channel competition"};
check[id_, ok_, text_] := (AppendTo[out, "CHECK " <> id <> " " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text];
   Print[Last[out]]);
dataDir = FileNameJoin[{root, "data", "channels"}];
sci[x_, d_] := ToString[NumberForm[N[x], {d, d}, ExponentFunction -> (If[-3 <= # <= 3, Null, #] &), NumberFormat -> (If[#3 == "", #1, #1 <> "e" <> #3] &)]];

(* CHW1 *)
avg = Integrate[(2/Pi) Sin[s]^2/(p^2 + k^2 - 2 p k Cos[s]), {s, 0, Pi}, Assumptions -> p > 0 && k > 0 && p != k];
a1 = Simplify[avg - 1/k^2, 0 < p < k];
a2 = Simplify[avg - 1/p^2, 0 < k < p];
check["CHW1", a1 === 0 && a2 === 0,
  "exact: Int_0^Pi (2/Pi) sin^2(psi)/(p^2+k^2-2pk cos psi) dpsi = 1/max(p^2,k^2)"];

(* CHW2: Euclidean gammas from the chiral basis *)
pauli = {IdentityMatrix[2], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
z2 = ConstantArray[0, {2, 2}];
gLL[0] = ArrayFlatten[{{z2, pauli[[1]]}, {pauli[[1]], z2}}];
gLL[j_] := ArrayFlatten[{{z2, pauli[[j + 1]]}, {-pauli[[j + 1]], z2}}];
gE = Join[Table[-I gLL[j], {j, 1, 3}], {gLL[0]}];
cliff = And @@ Flatten[Table[gE[[m]].gE[[n]] + gE[[n]].gE[[m]] == 2 KroneckerDelta[m, n] IdentityMatrix[4], {m, 4}, {n, 4}]];
qv = {q1, q2, q3, q4}; qq = qv.qv;
numer[xi_] := Simplify[Sum[gE[[m]].gE[[n]] (KroneckerDelta[m, n] - (1 - xi) qv[[m]] qv[[n]]/qq), {m, 4}, {n, 4}]];
check["CHW2", cliff && numer[1] === 4 IdentityMatrix[4] && numer[0] === 3 IdentityMatrix[4],
  "exact: Clifford algebra of the Euclidean gammas; gamma_mu gamma_nu (numerator of D_mu_nu) = 4 (Feynman), 3 (Landau)"];

(* CHW3, CHW4 *)
cc = Import[FileNameJoin[{dataDir, "critical_couplings.csv"}], "CSV"];
hdr = First[cc]; rows = Rest[cc];
col[name_] := First[FirstPosition[hdr, name]];
rustMu[ch_] := Select[rows, #[[col["channel"]]] == ch && #[[col["xi"]]] == 1 && Abs[#[[col["M2"]]] - 0.0064] < 10^-12 &][[1, col["mu_max"]]];
files = Select[FileNames["operator_*_xi1_M2_0.0064.csv", dataDir], ! StringStartsQ[FileNameTake[#], "operator_setA_"] &];
res = Table[
   Module[{ch, a, ev, re, mu},
    ch = StringReplace[FileNameTake[f], {"operator_" -> "", "_xi1_M2_0.0064.csv" -> ""}];
    a = N[Import[f, "CSV"]];
    ev = Eigenvalues[a];
    re = Select[ev, Abs[Im[#]] <= 10^-10 Max[Abs[ev]] &];
    mu = Max[Re[re]];
    {ch, mu, rustMu[ch], Max[Re[ev]]}], {f, files}];
Do[AppendTo[out, "  " <> r[[1]] <> ": mu_max Wolfram = " <> sci[r[[2]], 13] <>
    ", Rust = " <> sci[r[[3]], 13] <> ", largest real part of any eigenvalue " <> sci[r[[4]], 6]];
  Print[Last[out]], {r, res}];
binding = Select[res, #[[3]] > 10^-2 &];
dev = Max[Abs[#[[2]] - #[[3]]]/Abs[#[[3]]] & /@ binding];
check["CHW3", Length[files] == 12 && dev < 10^-9,
  "Wolfram eigenvalues of the 12 exported channel operators (xi = 1, M2 = 0.0064) equal the Rust values for every binding channel (mu_max > 0.01; worst relative difference " <>
   sci[dev, 2] <> ")"];
lead = First[SortBy[Select[res, #[[2]] > 0 &], -#[[2]] &]];
check["CHW4", StringStartsQ[lead[[1]], "J0-even"],
  "the largest mu_max (smallest critical coupling) belongs to " <> lead[[1]] <> " (lambda_c = " <> ToString[NumberForm[1/lead[[2]], 6]] <> ")"];

(* CHW5: benchmark set A with contact AND zeugon (Feynman gauge, M2 = 0.0064) *)
cs = Import[FileNameJoin[{dataDir, "combined_sets.csv"}], "CSV"];
ch2 = First[cs]; rows2 = Rest[cs];
c2[name_] := First[FirstPosition[ch2, name]];
filesA = FileNames["operator_setA_*_xi1_M2_0.0064.csv", dataDir];
resA = Table[Module[{ch, ev, mu, rr},
    ch = StringReplace[FileNameTake[f], {"operator_setA_" -> "", "_xi1_M2_0.0064.csv" -> ""}];
    ev = Eigenvalues[N[Import[f, "CSV"]]];
    mu = Max[Re[Select[ev, Abs[Im[#]] <= 10^-10 Max[Abs[ev]] &]]];
    rr = Select[rows2, #[[c2["set"]]] == "A" && #[[c2["xi"]]] == 1 && Abs[#[[c2["M2"]]] - 0.0064] < 10^-12 && #[[c2["channel"]]] == ch &][[1, c2["mu_max"]]];
    {ch, mu, rr}], {f, filesA}];
Do[AppendTo[out, "  set A " <> r[[1]] <> ": mu_max Wolfram = " <> sci[r[[2]], 13] <> ", Rust = " <> sci[r[[3]], 13]]; Print[Last[out]], {r, resA}];
devA = Max[Abs[#[[2]] - #[[3]]]/Abs[#[[3]]] & /@ Select[resA, #[[3]] > 10^-2 &]];
leadA = First[SortBy[resA, -#[[2]] &]];
othersA = Select[resA, ! StringStartsQ[#[[1]], "J0-even"] &];
check["CHW5", Length[filesA] == 12 && devA < 10^-9 && StringStartsQ[leadA[[1]], "J0-even"] && leadA[[2]] > 1 && Max[othersA[[All, 2]]] < 1,
  "set A (kappa 0.9, lambda 0.15, contact + zeugon, Feynman, M2 = 0.0064): Wolfram eigenvalues equal Rust (worst relative difference " <> sci[devA, 2] <>
   "); the leading channel is " <> leadA[[1]] <> " with mu_max = " <> sci[leadA[[2]], 6] <> " > 1 (unstable: it pairs); every other channel has mu_max < 1 (largest " <> sci[Max[othersA[[All, 2]]], 6] <> ")"];

(* FIGURE: ranking of the channels *)
oi = {RGBColor[0, 114/255, 178/255], RGBColor[213/255, 94/255, 0], RGBColor[0, 158/255, 115/255],
   RGBColor[204/255, 121/255, 167/255], RGBColor[230/255, 159/255, 0], RGBColor[86/255, 180/255, 233/255], Black};
figDir = FileNameJoin[{root, "figures", "channels"}];
If[! DirectoryQ[figDir], CreateDirectory[figDir, CreateIntermediateDirectories -> True]];
chans = {"J0-even", "J0-odd", "J1-even", "J1-odd", "J2a-even", "J2a-odd", "J2s-even", "J2s-odd"};
lc[ch_, xi_, m2_] := Module[{r = Select[rows, #[[col["channel"]]] == ch && #[[col["xi"]]] == xi && Abs[#[[col["M2"]]] - m2] < 10^-12 &]},
   If[r === {}, Missing[], With[{v = r[[1, col["mu_max"]]]}, If[v > 10^-2, 1/v, Missing[]]]]];
panel[xi_, title_] := ListLogPlot[
   Table[DeleteCases[Table[{i, lc[chans[[i]], xi, m2]}, {i, Length[chans]}], {_, _Missing}], {m2, {0., 0.0064, 0.04}}],
   PlotStyle -> {oi[[1]], oi[[2]], oi[[3]]}, PlotMarkers -> {{"\[FilledCircle]", 9}, {"\[FilledSquare]", 9}, {"\[FilledDiamond]", 10}},
   Frame -> True, FrameTicks -> {{Automatic, None}, {Table[{i, Rotate[chans[[i]], Pi/2]}, {i, Length[chans]}], None}},
   FrameLabel -> {{Row[{"critical coupling ", Subscript["\[Lambda]", "c"]}], None}, {None, title}}, PlotRange -> {{0.5, Length[chans] + 0.5}, {0.1, 100}},
   GridLines -> {None, {0.15}}, GridLinesStyle -> Directive[Gray, Dashed], ImageSize -> 360, ImagePadding -> {{55, 10}, {75, 30}},
   BaseStyle -> {FontFamily -> "DejaVu Sans", FontSize -> 10},
   PlotLegends -> Placed[{Row[{Subsuperscript["M", "\[Zeta]", 2], " = 0"}], Row[{Subsuperscript["M", "\[Zeta]", 2], " = 0.0064"}], Row[{Subsuperscript["M", "\[Zeta]", 2], " = 0.04"}]}, Below]];
fig = Grid[{{panel[1, "Feynman gauge (\[Xi] = 1)"], panel[0, "Landau gauge (\[Xi] = 0)"]}}, Spacings -> 2];
Export[FileNameJoin[{figDir, "fig_channel_ranking.pdf"}], fig];
AppendTo[out, "# figure written: figures/channels/fig_channel_ranking.pdf (channels with mu_max <= 0.01 do not bind and are not drawn; dashed line: lambda = 0.15 of benchmark set A)"];

npass = Count[out, s_String /; StringContainsQ[s, " PASS "]];
nfail = Count[out, s_String /; StringContainsQ[s, " FAIL "]];
AppendTo[out, "# SUMMARY " <> ToString[npass] <> " PASS, " <> ToString[nfail] <> " FAIL"];
Print[Last[out]];
Export[FileNameJoin[{root, "reports", "channels_wolfram.txt"}], StringRiffle[out, "\n"] <> "\n", "Text"];
