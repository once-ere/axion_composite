(* onefield_dmde.wl -- checks DM01-DM06 of code/python/onefield_dmde.py in the Wolfram Language: dark matter and dark energy
   of the one-field superfluid, set C (CJT, Feynman gauge).  Differential equations by NDSolve (its default adaptive methods,
   not the classical fourth-order Runge-Kutta method).  Cited constants as in the Python program (CI-PDG, CI-PLANCK, CI-LYA,
   CI-GSTAR).  Run from the repository root. *)
tab = Rest[ReadList["reports/onefield_superfluid_table.txt", Word, RecordLists -> True]];
row = ToExpression /@ StringReplace[Drop[First[Select[tab, #[[1]] == "CJT" && #[[2]] == "Feynman" &]], 2], "e" -> "*^"];
{dl, dr, mz, fl, fr, fa, vl, vr, ma2g6, vmin, lp} = row;
mpl = 2.435*^18; h = 0.674; hbarc = 1.97326980*^-14; rhoch2 = 1.05375*^-5 hbarc^3; s0 = 2891.2 hbarc^3;
t0 = 8.617333262*^-14 2.7255; om = 0.315; neff = 3.044; mlya = 2.*^-20;
steps = {{3.0*^-4, 10.75}, {0.12, 17.25}, {0.2, 61.75}, {0.6, 75.75}, {1.5, 86.25}, {20.0, 96.25}, {45.0, 106.75}};
omr = Pi^2/15 t0^4 (1 + 7/8 (4/11)^(4/3) neff)/(rhoch2 h h); ode = 1 - om - omr; rhode = ode rhoch2 h h;
gboth[t_] := Module[{g = 3.36, gs = 3.91, prev = {3.36, 3.91}, w},
  Do[w = 0.5 (1 + Tanh[Log[t/st[[1]]]/0.25]); g += w (st[[2]] - prev[[1]]); gs += w (st[[2]] - prev[[2]]); prev = {st[[2]], st[[2]]}, {st, steps}]; {g, gs}];
res = {}; chk[id_, ok_, wh_] := (AppendTo[res, TrueQ[ok]]; Print["CHECK ", id, " ", If[TrueQ[ok], "PASS", "FAIL"], "  ", wh]);

(* DM01 *)
cmis[th_?NumericQ] := Module[{x0 = 10.^-3, c = -Sin[th]/5, s, y},
  s = NDSolve[{y''[x] + 1.5/x y'[x] + Sin[y[x]] == 0, y[x0] == th + c x0^2, y'[x0] == 2 c x0}, y, {x, x0, 400.},
    WorkingPrecision -> MachinePrecision, PrecisionGoal -> 11, AccuracyGoal -> 13, MaxSteps -> 10^6];
  NIntegrate[((y'[x]^2/2 + 1 - Cos[y[x]]) x^1.5) /. First[s], {x, 300., 400.}, MaxRecursion -> 40, Method -> "Trapezoidal"]/100.];
ch = Gamma[5/4]^2 Sqrt[2.]/Pi; csmall = cmis[0.01]/10.^-4; c1 = cmis[1.];
chk["DM01", Abs[csmall/ch - 1] < 2*^-3 && 0.35 < c1 < 0.45,
  "C(0.01)/0.01^2 = " <> ToString[csmall] <> ", harmonic " <> ToString[ch] <> "; C(1) = " <> ToString[c1]];

(* DM02 *)
tosc[ma_] := Module[{t = Sqrt[ma mpl]}, Do[t = Sqrt[ma mpl/Sqrt[Pi^2 gboth[t][[1]]/90]], {60}]; t];
omega[ma_, f_, c_] := Module[{gg = gboth[tosc[ma]], a}, a = 2 Sqrt[Pi^2 gg[[1]]/90];
   ma f^2 c ma^-0.5 mpl^-1.5 a^1.5/(2 Pi^2/45 gg[[2]]) s0/rhoch2];
freq[maev_, c_: Automatic] := Sqrt[0.120/omega[maev 10.^-9, 1., If[c === Automatic, c1, c]]];
rows = Table[With[{f = freq[m]}, {m, f, f/fa, (m 10.^-9/(f/fa))^2/ma2g6, mz f/fa, dl f/fa, lp f/fa}], {m, {2.*^-20, 1.*^-5, 1., 100.}}];
chk["DM02", AllTrue[rows, #[[2]] < mpl && #[[3]] #[[4]]^(-1/5) > mpl &] && rows[[1, 3]] > rows[[-1, 3]],
  "theta_i = 1: " <> StringRiffle[Table["m_a = " <> ToString[CForm[r[[1]]]] <> " eV: f_a = " <> ToString[CForm[r[[2]]]] <>
      ", Lambda_UV = " <> ToString[CForm[r[[3]]]] <> " GeV, g6 = " <> ToString[CForm[r[[4]]]] <> ", M6/M_Pl = " <> ToString[CForm[r[[3]] r[[4]]^(-1/5)/mpl]], {r, rows}], "; "]];

(* DM03 *)
lamlya = freq[mlya]/fa/mpl; needc = c1 lamlya^2;
thmin = Module[{lo = 0., hi = 1., m}, Do[m = (lo + hi)/2; If[cmis[m] < needc, lo = m, hi = m], {40}]; hi];
chk["DM03", lamlya < 1 && 0 < thmin < 1,
  "Lambda_UV at 2e-20 eV, theta_i = 1: " <> ToString[lamlya] <> " M_Pl; Lambda_UV <= M_Pl needs theta_i >= " <> ToString[thmin]];

(* DM04 *)
czp = (2 - 4)/(16 Pi^2); ctot = czp + vmin; ovs = Abs[ctot] rows[[All, 3]]^4/rhode;
chk["DM04", ctot < 0 && czp < 0 && vmin < 0,
  "zero-point " <> ToString[N[czp]] <> " + condensation " <> ToString[vmin] <> " = " <> ToString[ctot] <> " Lambda_UV^4; |rho_vac|/rho_DE = " <> StringRiffle[ToString[CForm[#]] & /@ ovs, ", "]];

(* DM05 *)
fmax = fa; rmin = Sqrt[1.5 ode]/fmax; eta = 1/(2 fmax^2);
chk["DM05", rmin > 50 && eta > 1000, "Omega_DE = " <> ToString[ode] <> "; m_a/H0 >= " <> ToString[rmin] <> "; |eta| >= " <> ToString[eta]];

(* DM06: d = pi - theta as a function of N = ln a *)
evolve[r_?NumericQ, leps_?NumericQ] := Module[{m2 = r^2, rm = 3 om, rr = 3 omr, f = fmax, e = 10.^leps, hub, s, y, u, d, h2, kin, v},
  (* y = d/eps, so that the start y = 1 is far from the spacing of machine numbers *)
  hub[n_, dd_, uu_] := (rm Exp[-3 n] + rr Exp[-4 n] + f^2 m2 (1 + Cos[dd]))/(3 - f^2 uu^2/2);
  s = NDSolve[{y'[n] == u[n],
      u'[n] == -(3 - (rm Exp[-3 n] + 4/3 rr Exp[-4 n] + f^2 hub[n, e y[n], e u[n]] e^2 u[n]^2)/(2 hub[n, e y[n], e u[n]])) u[n] +
        m2/hub[n, e y[n], e u[n]] Sin[e y[n]]/e,
      y[Log[10.^-6]] == 1., u[Log[10.^-6]] == 0}, {y, u}, {n, Log[10.^-6], 0.},
    PrecisionGoal -> 10, AccuracyGoal -> 10, MaxSteps -> 10^7];
  {d, u} = e {y[0.], u[0.]} /. First[s];
  h2 = hub[0., d, u]; kin = f^2 h2 u^2/2; v = f^2 m2 (1 + Cos[d]); {(kin + v)/3, (kin - v)/(kin + v)}];
roots[r_, lo_: -35., hi_: -5., nn_: 200] := Module[{out = {}, prev = None, le, o, a, b, fa0, mid},
  Do[le = lo + (hi - lo) i/nn; o = evolve[r, le][[1]];
   If[prev =!= None && (prev[[2]] - ode) (o - ode) < 0,
    {a, b, fa0} = {prev[[1]], le, prev[[2]] - ode};
    Do[mid = (a + b)/2; If[(evolve[r, mid][[1]] - ode) fa0 > 0, a = mid, b = mid], {40}];
    AppendTo[out, Join[{(a + b)/2}, evolve[r, (a + b)/2]]]];
   prev = {le, o}, {i, 0, nn}]; out];
rs = Table[{r, roots[r]}, {r, {57.6, 58.0, 60.0, 100.0}}];
r09 = Module[{lo = 57.6, hi = 58.0, m, rt}, Do[m = (lo + hi)/2; rt = roots[m, -30., -15., 30];
    If[rt =!= {} && rt[[1, 3]] <= -0.9, lo = m, hi = m], {20}]; lo];
chk["DM06", AllTrue[rs, Length[#[[2]]] == 1 && Abs[#[[2, 1, 2]]/ode - 1] < 10.^-4 &] && rmin < r09 < 58.0,
  StringRiffle[Table["m_a/H0 = " <> ToString[x[[1]]] <> ": log10 eps = " <> ToString[x[[2, 1, 1]]] <> ", w0 = " <> ToString[x[[2, 1, 3]]], {x, rs}], "; "] <>
   "; w0 <= -0.9 needs " <> ToString[rmin] <> " <= m_a/H0 <= " <> ToString[r09]];
Print[Count[res, True], "/", Length[res], " checks PASS"];
