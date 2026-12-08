(* dmde_figures.wl -- PROJECT axion_composite, Stage 4: one figure for each prediction about dark matter and dark
   energy, drawn from the tables written by the Rust program dmde (data/dmde/*.csv) and the Stage 3 summary.
   Colours: Okabe-Ito palette (safe for the common forms of colour blindness); curves are also told apart by
   dashing and markers, so that no information is carried by colour alone.
   OUTPUT: figures/dmde/fig_*.pdf     RUN: wolframscript -file code/wolfram/dmde_figures.wl                        *)
root = DirectoryName[$InputFileName, 3];
dd = FileNameJoin[{root, "data", "dmde"}]; fd = FileNameJoin[{root, "figures", "dmde"}];
rd[f_] := Rest[Import[FileNameJoin[{dd, f}], "CSV"]];
oi = {RGBColor[0, 114/255, 178/255], RGBColor[213/255, 94/255, 0], RGBColor[0, 158/255, 115/255],
   RGBColor[204/255, 121/255, 167/255], RGBColor[230/255, 159/255, 0], RGBColor[86/255, 180/255, 233/255], Black};
dash = {{}, Dashed, DotDashed, Dotted};
st = {Frame -> True, BaseStyle -> {FontFamily -> "DejaVu Sans", FontSize -> 11}, ImageSize -> 480};
MPl = 2.435*^18;
(* Labels use the symbols of the Stage 4 document: m_ax (axion mass), M_Pl, Lambda_UV, rho_DE, H_0, T_d, w_0, w_a. *)
sub[a_, b_] := Subscript[a, b];
psiI = sub["\[Psi]", "i"]; mPl = sub["M", "Pl"]; mAx = sub["m", "ax"];
num[x_] := If[x == Round[x], ToString[Round[x]], ToString[x]];   (* 1. -> "1", 2.5 -> "2.5" *)

(* F1 misalignment: decay constant required for Omega h^2 = 0.120 *)
mis = rd["misalignment_F_required.csv"];
f1 = Show[ListLogLogPlot[{mis[[All, {1, 2}]], mis[[All, {1, 3}]], mis[[All, {1, 4}]], mis[[All, {1, 5}]]}, Joined -> True,
    PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, 4}],
    PlotLegends -> Placed[{Row[{psiI, " = 0.3"}], Row[{psiI, " = 1"}], Row[{psiI, " = 1.5"}], Row[{"average over ", psiI}]}, {0.75, 0.75}],
    FrameLabel -> {Row[{"axion mass ", mAx, " (eV)"}], Row[{"decay constant F (GeV) for \[CapitalOmega]", Superscript["h", 2], " = 0.120"}]},
    GridLines -> {{2*^-20}, {MPl}}, GridLinesStyle -> Directive[Gray, Dashed], Evaluate[Sequence @@ st]],
   Graphics[{Text[Style[mPl, 10], Scaled[{0.08, 0.93}]], Text[Style["Lyman-\[Alpha] bound", 10], {Log[4*^-20], Log[1*^11]}, {-1, 0}]}]];
Export[FileNameJoin[{fd, "fig_misalignment.pdf"}], f1];

(* F2 vacuum energy: |rho| against the cutoff *)
cjtV = -5.832611535009*^-5; czp = (2 - 8)/(16 Pi^2); rhoDE = 2.5191*^-11; (* eV^4 *)
f2 = LogLogPlot[{Abs[cjtV] (L 1*^-3)^4, Abs[czp + cjtV] (L 1*^-3)^4, rhoDE}, {L, 0.5, 200},
   PlotStyle -> {Directive[oi[[1]], Thick], Directive[oi[[2]], Thick, Dashed], Directive[Black, Dotted, Thick]},
   PlotLegends -> Placed[{"|condensation energy| (negative)", "|zero-point + condensation| (negative)", Row[{"observed ", sub["\[Rho]", "DE"], " (positive)"}]}, {0.4, 0.82}],
   FrameLabel -> {Row[{"cutoff ", sub["\[CapitalLambda]", "UV"], " (meV)"}], Row[{"energy density (", Superscript["eV", 4], ")"}]}, Evaluate[Sequence @@ st]];
Export[FileNameJoin[{fd, "fig_vacuum_energy.pdf"}], f2];

(* F3 quintessence: w(a) for three solutions and (w0, wa) against DESI *)
wa = rd["quintessence_w_of_a.csv"];
keys = DeleteDuplicates[wa[[All, {1, 2}]]];
f3a = ListLogLinearPlot[Table[Select[wa, #[[{1, 2}]] == k &][[All, {3, 4}]], {k, keys}], Joined -> True,
   PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, Length[keys]}], PlotRange -> {{1*^-2, 1}, {-1.05, 0}},
   PlotLegends -> Placed[(Row[{"F = ", num[#[[1]]], " ", mPl, ",  ", mAx, " = ", num[#[[2]]], " ", sub["H", "0"]}]) & /@ keys, {0.4, 0.75}],
   FrameLabel -> {"scale factor a", "equation of state w"}, Evaluate[Sequence @@ st]];
qs = Select[rd["quintessence_scan.csv"], NumberQ[#[[4]]] &];
desi = {-0.752, -0.86};
f3b = Show[ListPlot[{Select[qs, #[[1]] <= 1 &][[All, {4, 5}]], Select[qs, #[[1]] > 1 &][[All, {4, 5}]]},
    PlotStyle -> {Directive[oi[[3]], PointSize[0.018]], Directive[oi[[2]], PointSize[0.012]]}, PlotMarkers -> {"\[FilledSquare]", "\[EmptyCircle]"},
    PlotLegends -> Placed[{Row[{"F \[LessEqual] ", mPl}], Row[{"F > ", mPl}]}, {0.8, 0.85}], PlotRange -> {{-1.1, 0.2}, {-2.2, 0.4}},
    FrameLabel -> {sub["w", "0"], sub["w", "a"]}, Evaluate[Sequence @@ st]],
   Graphics[{Black, Thick, Circle[desi, {2 0.057, 2 0.215}], Text[Style[Column[{"DESI DR2:", "two standard deviations", "(diagonal errors)"}, Alignment -> Center], 9], desi + {0., -0.72}], PointSize[0.012], Point[desi]}]];
Export[FileNameJoin[{fd, "fig_quintessence.pdf"}], GraphicsRow[{f3a, f3b}, ImageSize -> 960]];

(* F4 freeze-out of quasi-particles *)
fo = rd["freezeout_omega.csv"]; xis = DeleteDuplicates[fo[[All, 1]]];
f4 = ListLogLogPlot[Table[Select[fo, #[[1]] == x && NumberQ[#[[3]]] &][[All, {2, 3}]], {x, xis}], Joined -> True,
   PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, Length[xis]}],
   PlotLegends -> Placed[(Row[{"\[Xi] = ", sub["T", "d"], "/T = ", ToString[#]}]) & /@ xis, {0.25, 0.8}],
   GridLines -> {None, {0.120}}, GridLinesStyle -> Directive[Black, Dotted],
   FrameLabel -> {"quasi-particle mass M (GeV)", Row[{"\[CapitalOmega]", Superscript["h", 2]}]}, Evaluate[Sequence @@ st]];
Export[FileNameJoin[{fd, "fig_freezeout.pdf"}], f4];

(* F5 dark radiation *)
dn = rd["delta_neff.csv"];
f5 = Show[ListPlot[dn, Joined -> True, PlotStyle -> Directive[oi[[1]], Thick],
    FrameLabel -> {Row[{"\[Xi] = ", sub["T", "d"], "/T"}], Row[{"\[CapitalDelta]", sub["N", "eff"]}]}, GridLines -> {{0.690}, {0.286}},
    GridLinesStyle -> Directive[oi[[2]], Dashed], Evaluate[Sequence @@ st]],
   Graphics[{Text[Style["Planck bound (two standard deviations): 0.286", 10], {0.3, 0.33}], Text[Style["\[Xi] = 0.690", 10], {0.69, 1.1}, {1.1, 0}]}]];
Export[FileNameJoin[{fd, "fig_delta_neff.pdf"}], f5];
Print["figures written"];
