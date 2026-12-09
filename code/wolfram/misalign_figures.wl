(* misalign_figures.wl -- PROJECT axion_composite: the figures of the explanation "the axion works as dark matter
   through misalignment", drawn from the tables written by the Rust program misalign (data/misalign/*.csv).
   Colours: Okabe-Ito palette (safe for the common forms of colour blindness); curves are also told apart by dashing
   and markers, so that no information is carried by colour alone.
   FIGURES
     fig_ms_potential.pdf  the potential V/(m_ax^2 F^2) = (1 - cos 2psi)/4 with its harmonic approximation psi^2/2 and
                           the initial angles psi_i = 0.3, 1, 1.5 (field released at rest); psi and psi + pi are the
                           same physical state (the zeugon gauge rotation by pi), so the minima at 0 and +-pi are one
                           vacuum, labelled "vacuum" and "same vacuum".
     fig_ms_field.pdf      psi/psi_i against tau = m_ax t (lower axis) and H/m_ax = 1/(2 tau) (upper axis), radiation
                           era, psi_i = 1e-4, 1, 1.5; points: the exact small-angle solution Gamma(5/4)(tau/2)^(-1/4)
                           J_(1/4)(tau).
     fig_ms_eos.pdf        (a) equation of state w = P_ax/E_ax at each instant and averaged over half-periods, psi_i = 1;
                           (b) tau^(3/2) E_ax/C_N (energy per comoving volume divided by C_N, the value that it
                           approaches at late times): it grows like tau^(3/2) while the field is frozen and becomes
                           nearly constant once it oscillates.
     fig_ms_relic.pdf      (a) decay constant F that gives Omega_c h^2 = 0.120 against m_ax, psi_i = 0.3, 1, 1.5, with the
                           Lyman-alpha bound and M_Pl; (b) temperature T_osc at which H = m_ax, against the temperature
                           T_eq of matter-radiation equality.
   OUTPUT: figures/misalign/fig_ms_*.pdf     RUN: wolframscript -file code/wolfram/misalign_figures.wl              *)
root = DirectoryName[$InputFileName, 3];
dd = FileNameJoin[{root, "data", "misalign"}]; fd = FileNameJoin[{root, "figures", "misalign"}];
If[! DirectoryQ[fd], CreateDirectory[fd]];
rd[f_] := Rest[Import[FileNameJoin[{dd, f}], "CSV"]];
oi = {RGBColor[0, 114/255, 178/255], RGBColor[213/255, 94/255, 0], RGBColor[0, 158/255, 115/255],
   RGBColor[204/255, 121/255, 167/255], RGBColor[230/255, 159/255, 0], RGBColor[86/255, 180/255, 233/255], Black};
dash = {{}, Dashed, DotDashed, Dotted};
st = {Frame -> True, BaseStyle -> {FontFamily -> "DejaVu Sans", FontSize -> 11}, ImageSize -> 480};
MPl = 2.435*^18; tEqGeV = 8.0359*^-10; lyaEV = 2*^-20;
sub[a_, b_] := Subscript[a, b];
psiI = sub["\[Psi]", "i"]; mAx = sub["m", "ax"]; mPl = sub["M", "Pl"]; eAx = sub["E", "ax"]; cN = sub["C", "N"];
tOsc = sub["T", "osc"]; tEq = sub["T", "eq"];

(* ---- F1 the potential ---- *)
f1 = Show[Plot[{(1 - Cos[2 x])/4, x^2/2}, {x, -Pi, Pi},
    PlotStyle -> {Directive[oi[[1]], Thick], Directive[Gray, Dashed]}, PlotRange -> {-0.03, 0.62},
    PlotLegends -> Placed[{Row[{"V/(", Superscript[mAx, 2], Superscript["F", 2], ") = (1 \[Minus] cos 2\[Psi])/4"}],
       Row[{"harmonic approximation ", Superscript["\[Psi]", 2], "/2"}]}, Below],
    FrameTicks -> {{Automatic, None}, {{{-Pi, "\[Minus]\[Pi]"}, {-Pi/2, "\[Minus]\[Pi]/2"}, {0, "0"}, {Pi/2, "\[Pi]/2"}, {Pi, "\[Pi]"}}, None}},
    FrameLabel -> {"axion phase \[Psi] (measured from the vacuum)", Row[{"potential V/(", Superscript[mAx, 2], Superscript["F", 2], ")"}]},
    Evaluate[Sequence @@ st]],
   Graphics[Table[{oi[[i + 1]], PointSize[0.022], Point[{{0.3, 1.0, 1.5}[[i]], (1 - Cos[2 {0.3, 1.0, 1.5}[[i]]])/4}],
      Text[Style[Row[{psiI, " = ", {"0.3", "1", "1.5"}[[i]]}], 10, Background -> White], {{0.5, 0.012}, {1.12, 0.30}, {1.62, 0.56}}[[i]], {-1, 0}]}, {i, 3}]],
   Graphics[{Text[Style["vacuum", 9, Background -> White], {-0.45, -0.018}, {0, 0}], Text[Style["same vacuum", 9, Background -> White], {Pi - 0.5, -0.018}, {0, 0}],
     Text[Style["same vacuum", 9, Background -> White], {-Pi + 0.5, -0.018}, {0, 0}],
     Text[Style[Column[{Row[{"points: initial angle ", psiI}], "(field released at rest)"}], 9, Background -> White], {-1.9, 0.56}, {0, 0}]}]];
Export[FileNameJoin[{fd, "fig_ms_potential.pdf"}], f1];

(* ---- data of the field: columns tau, u_Bessel, then (u, E, w) for psi_i = 1e-4, 0.3, 0.5, 1, 1.3, 1.5 ---- *)
fld = rd["field.csv"];
cu[j_] := 3 + 3 j; cE[j_] := 4 + 3 j; cw[j_] := 5 + 3 j;   (* j = 0 ... 5 *)
jOf = <|10.^-4 -> 0, 0.3 -> 1, 0.5 -> 2, 1.0 -> 3, 1.3 -> 4, 1.5 -> 5|>;
topTicks = {{0.005, "100"}, {0.05, "10"}, {0.5, "1"}, {5, "0.1"}};

(* ---- F2 the field ---- *)
f2 = Show[ListLogLinearPlot[Table[fld[[All, {1, cu[jOf[p]]}]], {p, {10.^-4, 1.0, 1.5}}], Joined -> True,
    PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, 3}], PlotRange -> {{2*^-3, 40}, {-0.75, 1.05}},
    PlotLegends -> Placed[{Row[{psiI, " = ", Superscript["10", "\[Minus]4"]}], Row[{psiI, " = 1"}], Row[{psiI, " = 1.5"}]}, {0.25, 0.33}],
    FrameTicks -> {{Automatic, None}, {Automatic, topTicks}},
    FrameLabel -> {{Row[{"\[Psi]/", psiI}], None}, {Row[{"\[Tau] = ", mAx, " t"}], Row[{"H/", mAx}]}},
    Evaluate[Sequence @@ st]],
   ListLogLinearPlot[fld[[1 ;; -1 ;; 12, {1, 2}]], PlotStyle -> Directive[Black, PointSize[0.008]], PlotMarkers -> {"\[EmptyCircle]", 7},
    PlotLegends -> Placed[{Row[{"exact small-angle solution ", Superscript["(\[Tau]/2)", "\[Minus]1/4"], sub["J", "1/4"], "(\[Tau])"}]}, {0.3, 0.13}]],
   Graphics[{Gray, Dashed, Line[{{Log[0.5], -0.75}, {Log[0.5], 1.05}}], Text[Style[Row[{"H = ", mAx}], 9], {Log[0.5], -0.6}, {-1.1, 0}]}]];
Export[FileNameJoin[{fd, "fig_ms_field.pdf"}], f2];

(* ---- F3 equation of state and energy per comoving volume ---- *)
hp = rd["halfperiods.csv"];
win = rd["windows.csv"];
cNfin[p_] := First[Select[win, Abs[#[[1]] - p] <= 1*^-12 p && Round[#[[3]]] == 2 &]][[12]];
hpOf[p_] := Select[hp, Abs[#[[1]] - p] <= 1*^-12 p &];
f3a = Show[ListLogLinearPlot[fld[[All, {1, cw[jOf[1.0]]}]], Joined -> True, PlotStyle -> Directive[oi[[1]], Thick],
    PlotRange -> {{2*^-3, 40}, {-1.08, 1.08}}, PlotLegends -> Placed[{"w at each instant"}, {0.27, 0.92}],
    FrameTicks -> {{Automatic, None}, {Automatic, topTicks}},
    FrameLabel -> {{"equation of state w", None}, {Row[{"\[Tau] = ", mAx, " t"}], Row[{"H/", mAx}]}},
    PlotLabel -> Row[{"(a)  ", psiI, " = 1"}], Evaluate[Sequence @@ st]],
   ListLogLinearPlot[Select[hpOf[1.0], #[[2]] <= 40 &][[All, {2, 3}]], PlotStyle -> Directive[oi[[2]], PointSize[0.014]],
    PlotMarkers -> {"\[FilledSquare]", 8}, PlotLegends -> Placed[{"average over each half-period"}, {0.33, 0.8}]],
   Graphics[{Text[Style["frozen: w \[TildeTilde] \[Minus]1", 10, Background -> White], {Log[0.004], -0.86}, {-1, 0}],
     Text[Style[Column[{"oscillating: w swings between", "\[Minus]1 and +1; its average is close to 0"}], 10, Background -> White], {Log[0.004], 0.35}, {-1, 0}]}]];
f3b = Show[ListLogLogPlot[
    Table[Join[Select[fld, #[[1]] <= 20 &][[All, {1, cE[jOf[p]]}]] /. {t_, e_} :> {t, t^(3/2) e/cNfin[p]},
       Select[hpOf[p], #[[2]] > 20 &][[All, {2, 4}]] /. {t_, c_} :> {t, c/cNfin[p]}], {p, {10.^-4, 1.0, 1.5}}],
    Joined -> True, PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, 3}], PlotRange -> {{2*^-3, 650}, {1*^-4, 3}},
    PlotLegends -> Placed[{Row[{psiI, " = ", Superscript["10", "\[Minus]4"]}], Row[{psiI, " = 1"}], Row[{psiI, " = 1.5"}]}, {0.75, 0.3}],
    FrameLabel -> {Row[{"\[Tau] = ", mAx, " t"}], Row[{Superscript["\[Tau]", "3/2"], " ", eAx, "/", cN}]},
    PlotLabel -> "(b)  energy per comoving volume", Evaluate[Sequence @@ st]],
   Graphics[{Gray, Dashed, Line[{{Log[2*^-3], Log[1.]}, {Log[650], Log[1.]}}],
     Text[Style[Row[{"frozen: grows like ", Superscript["\[Tau]", "3/2"]}], 10, Background -> White], {Log[0.003], Log[0.05]}, {-1, 0}],
     Text[Style["oscillating: nearly constant (cold matter)", 10, Background -> White], {Log[0.003], Log[1.7]}, {-1, 0}]}]];
Export[FileNameJoin[{fd, "fig_ms_eos.pdf"}], Grid[{{f3a, f3b}}, Spacings -> 2]];

(* ---- F4 relic density ---- *)
rel = rd["relic.csv"];
f4a = Show[ListLogLogPlot[{rel[[All, {1, 3}]], rel[[All, {1, 4}]], rel[[All, {1, 5}]]}, Joined -> True,
    PlotStyle -> Table[Directive[oi[[i]], Thick, dash[[i]]], {i, 3}],
    PlotLegends -> Placed[{Row[{psiI, " = 0.3"}], Row[{psiI, " = 1"}], Row[{psiI, " = 1.5"}]}, {0.82, 0.6}],
    FrameLabel -> {Row[{"axion mass ", mAx, " (eV)"}], Row[{"F (GeV) for \[CapitalOmega]", Superscript["h", 2], " = 0.120"}]},
    GridLines -> {{lyaEV}, {MPl}}, GridLinesStyle -> Directive[Gray, Dashed], PlotLabel -> "(a)  decay constant",
    PlotRange -> {{1*^-24, 100}, {1*^10, 1*^19}}, Evaluate[Sequence @@ st]],
   Graphics[{Text[Style[Row[{mPl, " (reduced Planck mass)"}], 10, Background -> White], {Log[1*^-9], Log[1.1*^18]}, {-1, 0}],
     Text[Style["Lyman-\[Alpha] bound", 10, Background -> White], {Log[4*^-20], Log[3*^11]}, {-1, 0}],
     Opacity[0.12], Gray, Rectangle[{Log[1*^-24], Log[1*^10]}, {Log[lyaEV], Log[1*^19]}]}]];
f4b = Show[ListLogLogPlot[rel[[All, {1, 2}]], Joined -> True, PlotStyle -> Directive[oi[[1]], Thick],
    FrameLabel -> {Row[{"axion mass ", mAx, " (eV)"}], Row[{tOsc, " (GeV), where H = ", mAx}]},
    GridLines -> {{lyaEV}, None}, GridLinesStyle -> Directive[Gray, Dashed], PlotRange -> {{1*^-24, 100}, {1*^-11, 1*^7}},
    PlotLabel -> "(b)  start of the oscillation", Evaluate[Sequence @@ st]],
   Graphics[{Gray, Dashed, Line[{{Log[1*^-24], Log[tEqGeV]}, {Log[100], Log[tEqGeV]}}],
     Text[Style[Row[{tEq, " = 0.80 eV (matter-radiation equality)"}], 10, Background -> White], {Log[1*^-15], Log[4*^-9]}, {-1, 0}],
     Text[Style[Column[{Row[{"every mass above the bound: ", tOsc, " > ", Superscript["10", "4"], " ", tEq}], "(oscillation starts in the radiation era)"}], 10, Background -> White],
      {Log[3*^-23], Log[3*^4]}, {-1, 0}],
     Opacity[0.12], Gray, Rectangle[{Log[1*^-24], Log[1*^-11]}, {Log[lyaEV], Log[1*^7]}]}]];
Export[FileNameJoin[{fd, "fig_ms_relic.pdf"}], Grid[{{f4a, f4b}}, Spacings -> 2]];
Print["figures written: ", FileNames["fig_ms_*.pdf", fd]];
