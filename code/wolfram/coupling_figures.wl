(* coupling_figures.wl -- PROJECT axion_composite, Stage 5B: the figures of the coupling of the dark spinor to gravity,
   drawn from the tables written by the Rust program coupling (data/coupling/*.csv).
   Colours: Okabe-Ito palette (safe for the common forms of colour blindness); curves are also told apart by dashing,
   so that no information is carried by colour alone.
   FIGURES
     fig_gc_flrw.pdf    the flat FLRW universe with the Standard Model and the dark sector (IDA): (a) T_d/T against
                        x = M/T_d, with the freeze-out of Stage 4 marked; (b) |u|/rho, the Hartree-Fock energy of the
                        torsion four-fermion term over the total energy density.
     fig_gc_beta.pdf    gravitational production in the radiation era: |beta_k|^2 against kappa = k/sqrt(a1 M), with the
                        limits 1/2 - sqrt(pi/8) kappa (small kappa) and 1/(16 kappa^4) (large kappa).
     fig_gc_relic.pdf   Omega h^2 of gravitational production alone against M, with Omega h^2 = 0.120 and the Stage 4
                        benchmark mass.
     fig_gc_star.pdf    (a) mass against radius of stars of the free degenerate gas of one species (TOV), no torsion;
                        (b) the relative change of the mass per unit eps = (M/Mbar)^2 caused by the torsion term, for
                        eps = 0.005, 0.01, 0.02 (far above any physical value, to measure the coefficient).
   OUTPUT: figures/coupling/fig_gc_*.pdf     RUN: wolframscript -file code/wolfram/coupling_figures.wl              *)
root = DirectoryName[$InputFileName, 3];
dd = FileNameJoin[{root, "data", "coupling"}]; fd = FileNameJoin[{root, "figures", "coupling"}];
If[! DirectoryQ[fd], CreateDirectory[fd]];
rd[f_] := Rest[Import[FileNameJoin[{dd, f}], "CSV"]];
oi = {RGBColor[0, 114/255, 178/255], RGBColor[213/255, 94/255, 0], RGBColor[0, 158/255, 115/255],
   RGBColor[204/255, 121/255, 167/255], RGBColor[230/255, 159/255, 0], RGBColor[86/255, 180/255, 233/255], Black};
dash = {{}, Dashed, DotDashed, Dotted};
st = {Frame -> True, BaseStyle -> {FontFamily -> "DejaVu Sans", FontSize -> 11}, ImageSize -> 480};
sub[a_, b_] := Subscript[a, b];

(* ---- F1 the FLRW background: columns N, x, T/M, T_d/M, H/H_M, tH_M, u/rho ---- *)
fl = rd["flrw_dae.csv"];
xfo = 30.292;
f1a = ListLogLinearPlot[{Transpose[{fl[[All, 2]], fl[[All, 4]]/fl[[All, 3]]}]},
   Joined -> True, PlotStyle -> {Directive[oi[[1]], Thick]}, PlotRange -> All,
   Epilog -> {Directive[Gray, Dashed], Line[{{Log[xfo], 0}, {Log[xfo], 10}}],
     Text[Style["freeze-out of Stage 4", 9, Background -> White], {Log[xfo], 0.75}, {-1.05, 0}]},
   FrameLabel -> {Row[{"x = M/", sub["T", "d"]}], Row[{sub["T", "d"], "/T"}]},
   PlotLabel -> "(a) dark temperature over Standard Model temperature", Evaluate[Sequence @@ st]];
f1b = ListLogLinearPlot[{Transpose[{fl[[All, 2]], Log10[Abs[fl[[All, 7]]]]}]}, Joined -> True,
   PlotStyle -> {Directive[oi[[2]], Thick, Dashed]}, PlotRange -> All,
   FrameLabel -> {Row[{"x = M/", sub["T", "d"]}], Row[{Subscript["log", "10"], "(|u|/\[Rho])"}]},
   PlotLabel -> "(b) torsion energy over total energy density", Evaluate[Sequence @@ st]];
Export[FileNameJoin[{fd, "fig_gc_flrw.pdf"}], GraphicsColumn[{f1a, f1b}, ImageSize -> 480]];

(* ---- F2 |beta|^2: columns kappa, raw40, late20, late30, late40, modes40 ---- *)
pb = SortBy[rd["production_beta.csv"], First];
f2 = Show[ListLogLogPlot[{pb[[All, {1, 5}]]}, Joined -> True, PlotStyle -> {Directive[oi[[1]], Thick]},
    PlotRange -> {{0.01, 10}, {1*^-6, 1}},
    PlotLegends -> Placed[{"computed (CVODE, late-time value)"}, {0.3, 0.2}],
    FrameLabel -> {Row[{"\[Kappa] = k/", Sqrt[Row[{sub["a", "1"], " M"}]]}], Row[{"|", sub["\[Beta]", "k"], Superscript["|", 2]}]},
    Evaluate[Sequence @@ st]],
   LogLogPlot[{1/2 - Sqrt[Pi/8] k, 1/(16 k^4)}, {k, 0.01, 10}, PlotStyle -> {Directive[oi[[2]], Dashed], Directive[oi[[3]], DotDashed]},
    PlotLegends -> Placed[{Row[{"1/2 \[Minus] ", Sqrt["\[Pi]/8"], " \[Kappa]"}], Row[{"1/(16 ", Superscript["\[Kappa]", 4], ")"}]}, {0.3, 0.38}]]];
Export[FileNameJoin[{fd, "fig_gc_beta.pdf"}], f2];

(* ---- F3 relic: columns M_GeV, Y, Omega_h2, T_at_H_eq_M ---- *)
po = rd["production_omega.csv"];
f3 = ListLogLogPlot[{po[[All, {1, 3}]]}, Joined -> True, PlotStyle -> {Directive[oi[[1]], Thick]},
   PlotRange -> {{100, 1*^14}, {1*^-15, 1*^5}},
   Epilog -> {Directive[oi[[2]], Dashed], Line[{{Log[100], Log[0.12]}, {Log[1*^14], Log[0.12]}}],
     Text[Style[Row[{"\[CapitalOmega] ", Superscript["h", 2], " = 0.120"}], 9, Background -> White], {Log[1*^3], Log[0.12]}, {0, -1.3}],
     Directive[Gray, Dotted], Line[{{Log[3.2269*^4], Log[1*^-15]}, {Log[3.2269*^4], Log[1*^5]}}],
     Text[Style["benchmark of Stage 4", 9, Background -> White], {Log[3.2269*^4], Log[1*^-12]}, {-1.05, 0}]},
   FrameLabel -> {"M (GeV)", Row[{"\[CapitalOmega] ", Superscript["h", 2], " of gravitational production alone"}]},
   Evaluate[Sequence @@ st]];
Export[FileNameJoin[{fd, "fig_gc_relic.pdf"}], f3];

(* ---- F4 stars: columns x_c, mass, radius, eps ---- *)
tv = rd["tov_mr.csv"];
epsl = {0., 0.005, 0.01, 0.02};
byE[e_] := SortBy[Select[tv, Abs[#[[4]] - e] < 1*^-9 &], First];
base = byE[0.];
f4a = ListLogLinearPlot[{base[[All, {3, 2}]]}, Joined -> True, PlotStyle -> {Directive[oi[[1]], Thick]},
   PlotRange -> {{1, 200}, {0, 0.42}},
   FrameLabel -> {Row[{"radius (", sub["M", "Pl"], "/", Superscript["M", 2], ")"}], Row[{"mass (", Superscript[sub["M", "Pl"], 3], "/", Superscript["M", 2], ")"}]},
   PlotLabel -> "(a) stars of the free degenerate gas, no torsion", Evaluate[Sequence @@ st]];
rel[e_] := Module[{b = Association[Rule @@@ base[[All, {1, 2}]]]},
   {#[[1]], (#[[2]] - b[#[[1]]])/b[#[[1]]]/e} & /@ byE[e]];
f4b = ListLogLinearPlot[Table[rel[e], {e, Rest[epsl]}], Joined -> True, PlotMarkers -> Automatic,
   PlotStyle -> Table[Directive[oi[[i + 1]], dash[[i + 1]]], {i, 3}],
   PlotLegends -> Placed[{"\[Epsilon] = 0.005", "\[Epsilon] = 0.01", "\[Epsilon] = 0.02"}, {0.8, 0.35}],
   FrameLabel -> {Row[{"central Fermi momentum ", sub["x", "c"], " (units of M)"}], Row[{"(", sub["M", "\[Epsilon]"], " \[Minus] ", sub["M", "0"], ")/(", sub["M", "0"], " \[Epsilon])"}]},
   PlotLabel -> "(b) relative change of the mass per unit \[Epsilon] = (M/Mbar\!\(\*SuperscriptBox[\(\), \(2\)]\))", Evaluate[Sequence @@ st]];
Export[FileNameJoin[{fd, "fig_gc_star.pdf"}], GraphicsColumn[{f4a, f4b}, ImageSize -> 480]];
Print["figures written: ", FileNames["fig_gc_*.pdf", fd]];
