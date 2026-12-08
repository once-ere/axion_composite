(* masschannel_figures.wl -- PROJECT axion_composite: figures of the mass-channel competition.

   INPUTS (written by the Rust program `masschannel`):
     data/masschannel/paired_stability.csv   largest eigenvalue mu (epsilon_m in the documents) of the linear Dirac-mass operator in each paired vacuum
     data/masschannel/viable_window.csv      scan of (kappa, lambda): which points meet every requirement
   OUTPUTS (colour-blind-safe Okabe-Ito palette, distinguished also by marker shape and line style):
     figures/masschannel/fig_mass_channel_stability.pdf
     figures/masschannel/fig_viable_window.pdf
   RUN: wolframscript -file code/wolfram/masschannel_figures.wl
*)
root = DirectoryName[DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]]];
rd[f_] := Rest[Import[FileNameJoin[{root, "data", "masschannel", f}], "CSV"]];
figDir = FileNameJoin[{root, "figures", "masschannel"}];
oi = {RGBColor[0, 114/255, 178/255], RGBColor[213/255, 94/255, 0], RGBColor[0, 158/255, 115/255],
   RGBColor[204/255, 121/255, 167/255], RGBColor[230/255, 159/255, 0], RGBColor[86/255, 180/255, 233/255], Black};
style = {Frame -> True, BaseStyle -> {FontFamily -> "DejaVu Sans", FontSize -> 11}};

(* F1: mu for every paired vacuum.  columns: set(0 A,1 R,2 Z), gauge factor, method(0 CJT,1 HS,2 KS), gap0, Mzeta, mu, mu_naive *)
ps = rd["paired_stability.csv"];
lab[r_] := StringJoin[{"A", "R", "Z"}[[Round[r[[1]]] + 1]], " ", If[r[[2]] == 1., "F", "L"], " ", {"CJT", "HS", "KS"}[[Round[r[[3]]] + 1]]];
bars = Table[Style[r[[6]], If[r[[6]] < 1, oi[[3]], oi[[2]]]], {r, ps}];
f1 = BarChart[bars, ChartLabels -> Placed[Rotate[#, Pi/2] & /@ (lab /@ ps), Below],
   ChartStyle -> (If[#[[6]] < 1, Directive[oi[[3]], EdgeForm[Black]], Directive[oi[[2]], EdgeForm[Black], HatchFilling[]]] & /@ ps),
   GridLines -> {None, {{1, Directive[Black, Dashed, Thick]}}}, PlotRange -> {0, 2.1},
   FrameLabel -> {None, Row[{"largest eigenvalue ", Subscript["\[CurlyEpsilon]", "m"], " of the Dirac-mass operator"}]}, ImageSize -> 520, ImagePadding -> {{60, 10}, {75, 20}},
   Epilog -> {Text[Style[Row[{Subscript["\[CurlyEpsilon]", "m"], " = 1: threshold"}], 10], Scaled[{0.82, 0.5}]]},
   PlotLabel -> Style[Row[{"paired vacua: stable (solid, ", Subscript["\[CurlyEpsilon]", "m"], " < 1) or unstable to a mass (hatched)"}], 10], Evaluate[Sequence @@ style]];
Export[FileNameJoin[{figDir, "fig_mass_channel_stability.pdf"}], f1];

(* F2: viable window.  columns: kappa, lambda, min_gap, max_mu_mass, paired_below_mass_phase, viable *)
vw = rd["viable_window.csv"];
via = Select[vw, #[[6]] == 1 &][[All, {2, 1}]]; exc = Select[vw, #[[6]] == 0 &][[All, {2, 1}]];
f2 = Legended[Show[
    Plot[{(1 + Sqrt[1 - 4 l])^2/4, 1 - 2 l, 1 - 2 (3/4) l}, {l, 0, 0.32}, PlotStyle -> {{oi[[1]], Thick}, {oi[[2]], Thick, Dashed}, {oi[[6]], Thick, DotDashed}}],
    ListPlot[{via, exc}, PlotStyle -> {oi[[3]], oi[[2]]}, PlotMarkers -> {{"\[FilledCircle]", 9}, {"\[EmptySquare]", 11}}],
    Graphics[{oi[[7]], Text[Style["A", 12, Bold], {0.15, 0.9}, {-1.6, -1}], Text[Style["R", 12, Bold], {0.30, 0.45}, {-1.6, -1}],
      Text[Style["Z", 12, Bold], {0.30, 0.0}, {-1.6, -1}], PointSize[0.02], Point[{{0.30, 0.45}, {0.30, 0.0}}],
      Gray, Dashed, Line[{{0.0, 1.0}, {0.32, 1.0}}], Text[Style["\[Kappa] = 1: contact alone condenses", 9], {0.16, 1.0}, {0, -1}]}],
    Evaluate[Sequence @@ style], Axes -> False, ImageSize -> 480, PlotRange -> {{0, 0.32}, {-0.05, 1.1}},
    FrameLabel -> {Row[{"\[Lambda] = ", Subscript["\[Alpha]", "eff"], "/\[Pi]"}], Row[{"\[Kappa] = ", Subscript["G", "4f"], Superscript[Subscript["\[CapitalLambda]", "UV"], 2], "/(4\[Pi]^2)"}]}],
   Placed[Column[{PointLegend[{oi[[3]], oi[[2]]}, {"viable: 3 methods x 2 gauges paired, stable to masses", "excluded"},
       LegendMarkers -> {{"\[FilledCircle]", 9}, {"\[EmptySquare]", 11}}],
     LineLegend[{Directive[oi[[1]], Thick], Directive[oi[[2]], Thick, Dashed], Directive[oi[[6]], Thick, DotDashed]},
       {"CJT ladder (Feynman)", "constant gap, Feynman: 1-2\[Lambda]", "constant gap, Landau: 1-3\[Lambda]/2"}]}], Below]];
Export[FileNameJoin[{figDir, "fig_viable_window.pdf"}], f2];
Print["figures written"];
