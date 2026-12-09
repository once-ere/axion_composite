(* onefield_dmde_figures.wl -- figures of Stage 4, revision 9 (one field, set C, CJT, Feynman gauge), with the functions of
   onefield_dmde.wl (checks DM01-DM06):
   figures/onefield/fig_dm_cutoff.pdf   the cutoff Lambda_UV = f_a/0.017616 that makes the axion all of the dark matter,
                                        against the axion mass, for theta_i = 0.814, 1 and 2, with the reduced Planck mass;
   figures/onefield/fig_de_hilltop.pdf  w0 of the hilltop axion that is the whole dark energy, against m_a/H0.
   NDSolve may warn that its step size is effectively zero within 1e-35 of the end point n = 0; the values at n = 0 are
   then taken from that point, which changes them by far less than the tolerance.
   Run from the repository root. *)
Get["code/wolfram/onefield_dmde.wl"];
cs = {#, cmis[#]} & /@ {0.814, 1., 2.};
pts = Table[{Log10[m], Log10[freq[m, c[[2]]]/fa]}, {c, cs}, {m, 10.^Range[-20 + Log10[2.], 2, 0.25]}];
p1 = ListLinePlot[pts, PlotStyle -> {Directive[Gray, Dashed], Black, Directive[Black, Dotted]},
   Frame -> True, Axes -> False, FrameLabel -> {"log10(m_a / eV)", "log10(Lambda_UV / GeV)"},
   Epilog -> {Gray, Line[{{-20, Log10[mpl]}, {2, Log10[mpl]}}], Text["reduced Planck mass", {-4, Log10[mpl] + 0.3}],
     Line[{{Log10[mlya], 12.5}, {Log10[mlya], 19}}]},
   PlotLegends -> Placed[{"theta_i = 0.814", "theta_i = 1", "theta_i = 2"}, {0.75, 0.75}], PlotRange -> {{-20.5, 2.5}, {12.5, 19}}, ImageSize -> 420];
Export["figures/onefield/fig_dm_cutoff.pdf", p1];
ws = Table[With[{rt = roots[r, -30., -15., 30]}, If[rt === {}, Nothing, {r, rt[[1, 3]]}]], {r, Join[Range[57.55, 58.0, 0.025], Range[58.25, 62, 0.25]]}];
p2 = ListLinePlot[ws, Mesh -> All, PlotStyle -> Black, Frame -> True, Axes -> False, FrameLabel -> {"m_a / H0", "w0"},
   Epilog -> {Gray, Dashed, Line[{{57.5, -0.9}, {62, -0.9}}], Line[{{rmin, -1}, {rmin, 1}}]}, PlotRange -> {-1, 1}, ImageSize -> 420];
Export["figures/onefield/fig_de_hilltop.pdf", p2];
Print["figures written: ", Length[ws], " hilltop points"];
