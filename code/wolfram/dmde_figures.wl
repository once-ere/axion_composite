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

(* F1 misalignment: decay constant required for Omega h^2 = 0.120 *)
mis = rd["misalignment_F_required.csv"];
f1 = Show[ListLogLogPlot[{mis[[All, {1, 2}]], mis[[All, {1, 3}]], mis[[All, {1, 4}]], mis[[All, {1, 5}]]}, Joined -> True,
    PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, 4}],
    PlotLegends -> Placed[{"\[Psi]_i = 0.3", "\[Psi]_i = 1", "\[Psi]_i = 1.5", "average over \[Psi]_i"}, {0.75, 0.75}],
    FrameLabel -> {"axion mass m_a (eV)", "decay constant F (GeV) for \[CapitalOmega]h^2 = 0.120"},
    GridLines -> {{2*^-20}, {MPl}}, GridLinesStyle -> Directive[Gray, Dashed], Evaluate[Sequence @@ st]],
   Graphics[{Text[Style["M_Pl", 10], Scaled[{0.08, 0.93}]], Text[Style["Lyman-\[Alpha] bound", 10], {Log[4*^-20], Log[1*^11]}, {-1, 0}]}]];
Export[FileNameJoin[{fd, "fig_misalignment.pdf"}], f1];

(* F2 vacuum energy: |rho| against the cutoff *)
cjtV = -5.832611535009*^-5; czp = (2 - 8)/(16 Pi^2); rhoDE = 2.5191*^-11; (* eV^4 *)
f2 = LogLogPlot[{Abs[cjtV] (L 1*^-3)^4, Abs[czp + cjtV] (L 1*^-3)^4, rhoDE}, {L, 0.5, 200},
   PlotStyle -> {Directive[oi[[1]], Thick], Directive[oi[[2]], Thick, Dashed], Directive[Black, Dotted, Thick]},
   PlotLegends -> Placed[{"|condensation energy| (negative)", "|zero-point + condensation| (negative)", "observed \[Rho]_DE (positive)"}, {0.4, 0.82}],
   FrameLabel -> {"cutoff \[CapitalLambda]_UV (meV)", "energy density (eV^4)"}, Evaluate[Sequence @@ st]];
Export[FileNameJoin[{fd, "fig_vacuum_energy.pdf"}], f2];

(* F3 quintessence: w(a) for three solutions and (w0, wa) against DESI *)
wa = rd["quintessence_w_of_a.csv"];
keys = DeleteDuplicates[wa[[All, {1, 2}]]];
f3a = ListLogLinearPlot[Table[Select[wa, #[[{1, 2}]] == k &][[All, {3, 4}]], {k, keys}], Joined -> True,
   PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, Length[keys]}], PlotRange -> {{1*^-2, 1}, {-1.05, 0}},
   PlotLegends -> Placed[("F = " <> ToString[#[[1]]] <> " M_Pl, m_a = " <> ToString[#[[2]]] <> " H0") & /@ keys, {0.4, 0.75}],
   FrameLabel -> {"scale factor a", "equation of state w"}, Evaluate[Sequence @@ st]];
qs = Select[rd["quintessence_scan.csv"], NumberQ[#[[4]]] &];
desi = {-0.752, -0.86};
f3b = Show[ListPlot[{Select[qs, #[[1]] <= 1 &][[All, {4, 5}]], Select[qs, #[[1]] > 1 &][[All, {4, 5}]]},
    PlotStyle -> {Directive[oi[[3]], PointSize[0.018]], Directive[oi[[2]], PointSize[0.012]]}, PlotMarkers -> {"\[FilledSquare]", "\[EmptyCircle]"},
    PlotLegends -> Placed[{"F \[LessEqual] M_Pl", "F > M_Pl"}, {0.8, 0.85}], PlotRange -> {{-1.1, 0.2}, {-2.2, 0.4}},
    FrameLabel -> {"w0", "wa"}, Evaluate[Sequence @@ st]],
   Graphics[{Black, Thick, Circle[desi, {2 0.057, 2 0.215}], Text[Style["DESI DR2 (2\[Sigma], diagonal)", 10], desi + {0.02, -0.55}], PointSize[0.012], Point[desi]}]];
Export[FileNameJoin[{fd, "fig_quintessence.pdf"}], GraphicsRow[{f3a, f3b}, ImageSize -> 960]];

(* F4 freeze-out of quasi-particles *)
fo = rd["freezeout_omega.csv"]; xis = DeleteDuplicates[fo[[All, 1]]];
f4 = ListLogLogPlot[Table[Select[fo, #[[1]] == x && NumberQ[#[[3]]] &][[All, {2, 3}]], {x, xis}], Joined -> True,
   PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, Length[xis]}],
   PlotLegends -> Placed[("\[Xi] = T_dark/T = " <> ToString[#]) & /@ xis, {0.25, 0.8}],
   GridLines -> {None, {0.120}}, GridLinesStyle -> Directive[Black, Dotted],
   FrameLabel -> {"quasi-particle mass M (GeV)", "\[CapitalOmega]h^2"}, Evaluate[Sequence @@ st]];
Export[FileNameJoin[{fd, "fig_freezeout.pdf"}], f4];

(* F5 dark radiation *)
dn = rd["delta_neff.csv"];
f5 = Show[ListPlot[dn, Joined -> True, PlotStyle -> Directive[oi[[1]], Thick],
    FrameLabel -> {"\[Xi] = T_dark/T", "\[CapitalDelta]N_eff"}, GridLines -> {{0.690}, {0.286}},
    GridLinesStyle -> Directive[oi[[2]], Dashed], Evaluate[Sequence @@ st]],
   Graphics[{Text[Style["Planck 2\[Sigma] bound 0.286", 10], {0.3, 0.33}], Text[Style["\[Xi] = 0.690", 10], {0.69, 1.1}, {1.1, 0}]}]];
Export[FileNameJoin[{fd, "fig_delta_neff.pdf"}], f5];
Print["figures written"];
