(* dmde_check.wl -- PROJECT axion_composite, Stage 4 (dark matter and dark energy).
   Independent Wolfram Language check of the Rust program dmde.  Every differential equation is integrated with
   NDSolve, Method -> {"IDA"} (the SUNDIALS IDA integrator inside the Wolfram Language); the Runge-Kutta method of
   order 4 is never used.  The equations are written here again from the physics, not copied from the Rust source.

   CHECKS (each prints "CHECK <id> PASS|FAIL ..." to reports/dmde_wolfram.txt)
     WD01  misalignment in the harmonic limit: the comoving energy constant C(psi_i) of
           psi'' + (3/(2 tau)) psi' + (1/2) sin 2 psi = 0 (radiation era, tau = m_a t) equals the exact Bessel value
           psi_i^2 Gamma(5/4)^2 sqrt(2)/pi.
     WD02  anharmonic factors C/C_harm at psi_i = 0.3, 1.0, 1.5 agree with the Rust values (1e-3 relative).
     WD03  the decay constant that gives Omega h^2 = 0.120 at m_a = 1e-5 eV, psi_i = 1, agrees with Rust.
     WD04  vacuum energy: rho_DE, the zero-point coefficient (n_B - n_F)/(16 pi^2) and the two cutoffs at which
           |rho| = rho_DE agree with Rust; the sum is negative.
     WD05  axion quintessence at F = 2 M_Pl, m_a = 2 H0: shooting on psi_i for Omega_DE today, w0 and wa of the CPL fit
           agree with Rust (2e-3 absolute).
     WD13  (revision 4) axion quintessence at F = 0.5 M_Pl, m_a = 5 H0, the scanned solution with m_a >= 4 H0 whose
           equation of state today is lowest in Rust: w(today) agrees with Rust (2e-3 absolute) and is above -0.23.
     (revision 4)
     WD06  Boltzmann freeze-out written as a differential-algebraic system in N = ln a and integrated with IDA: the
           unknowns are ln Y, ln T and ln T_d, and the two algebraic equations are the separate conservation of the
           Standard-Model and dark entropies.  (Revision 8) <sigma v> = c_ann/M^2, the threshold value of the tree-level
           annihilation of a quasi-particle and its own antiparticle, from the closed forms (r = M_zeta^2/M^2,
           g = M_zeta/F, y = M/F, QV = 3/2, QA = 1/2)
             c_ann = g^4 (1 - r)^{3/2} (QV^2 + QA^2)^2/(4 pi (2 - r)^2) + 2 g^4 (1 - r)^{5/2} QV^2 QA^2/(pi r (2 - r)^2)
                     + g^2 y^2 QV^2 (4 - r)/(32 pi),
           written here as exact expressions in r, g and y, against the Rust values (HS and CJT ratios).  Calibration (100 GeV Majorana fermion, sigma v = 2.2e-26 cm^3/s) agrees
           with Rust within 2e-3; the benchmark xi_h = 0.5 with the Rust mass gives Omega h^2 = 0.120 within 1e-3; the
           total-yield form (g = 8, <sigma v>/4) gives the same relic within 1e-3.
     WD07  dark radiation: Delta N_eff = (4/7)(9 x 10.75/106.75)^(4/3) xi_h^4, the bound on xi_h and T_d at last
           scattering agree with Rust.
     WD08  heavy quasi-particles in the axion scenario (M = Sigma(0) Lambda_UV from the Rust report, CJT ratios,
           xi_h = 1): Omega h^2 from x0 = 3 agrees with Rust within 2e-3; from x0 = x0_min it is 0.120 within 2e-3.
     WD09  CJT ratios at xi_h = 0.5: the Rust mass gives Omega h^2 = 0.120 within 1e-3.
     WD10  HS ratios at xi_h = 1 and 0.3: the Rust masses give Omega h^2 = 0.120 within 1e-3.
     WD11  thermodynamics of the condensed dark sector from the Bessel series: massless limits 1 and 7/8; g_ds and
           g_drho at x = 3, 10, 30 agree with the Rust quadrature to 1e-8 and d g_ds/d ln T_d to 1e-6; the spline
           used in WD06-WD10 reproduces the series to 1e-7.
     WD12  every IDA solve of WD06-WD10 reaches x = 1e5; the number that needed looser error goals is reported.
     (round 4)
     WD14  when an axion of 27.39 H0 or 42.15 H0 (the masses that dark energy needs with a cutoff below the Planck mass)
           starts to oscillate in flat LambdaCDM: H = m_a, 3H = m_a and the first passage of a small field through its
           minimum (IDA), and the number of passages by today, agree with the Rust check DE11 (2e-4 relative).
     WD15  the CPL fits of the solution of WD05 on the ranges a >= 1/2, 1/3, 1/4 agree with the Rust check DE12 (the
           numbers of points exactly, w0 and wa to 2e-3).
     WD16  the quintessence scan of 49 points repeated: the same points have a solution as in Rust; psi_i, w0, wa and
           the diagonal chi2 agree point by point; the smallest chi2 of each fit range, over all points and over
           F <= M_Pl, and where it lies agree with the Rust checks DE04 and DE12.
   INPUTS: data/condensate/summary.csv (Stage 3, set A), reports/dmde_rust.txt (Rust values to compare with).
   NAMES (program -> symbols of the dark-matter document): psi0, ps -> the initial value psi_i of the axion phase
     psi = theta_ax = pi/2 - theta measured from the vacuum; phi (quint) -> the axion field a_ax = F psi in units of the
     reduced Planck mass; ph (oscW) -> the same field near the minimum of its potential, in arbitrary units;
     mu -> m_ax/H0; f -> F/M_Pl; nn, n -> N = ln a; Om, OmR, OmDE -> Omega_m, Omega_r, Omega_DE;
     i2t[x] -> 16 pi^2 I_2(x), with I_2 the cutoff integral of Section 5 of the document; fpairW -> F/Lambda_UV of a
     constant pair amplitude.
   RUN:  wolframscript -file code/wolfram/dmde_check.wl  (from the top folder)                                   *)

root = DirectoryName[$InputFileName, 3];
out = {}; np = 0; nf = 0;
check[id_, ok_, msg_] := (If[TrueQ[ok], np++, nf++];
   AppendTo[out, "CHECK " <> id <> " " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> msg]);
note[s_] := AppendTo[out, s];
fe[x_] := ToString[ScientificForm[N[x], 6, NumberFormat -> (If[#3 == "", #1, #1 <> "e" <> #3] &)]];

(* ---- cited constants (the same cited values as the Rust program; GeV units) ---- *)
MPl = 2.435*^18; hl = 0.674; rhocH2 = 1.05375*^-5; s0cm = 2891.2; T0K = 2.7255;
kB = 8.617333262*^-14; hbarc = 1.97326980*^-14; Om = 0.315; Oc = 0.120; NeffSM = 3.044; NeffObs = 2.99; NeffErr = 0.17;
rhocPerH2 = rhocH2 hbarc^3;  (* GeV cm^-3 -> GeV^4 *)
s0 = s0cm hbarc^3; T0 = kB T0K;
OmR = (Pi^2/15 T0^4 (1 + 7/8 (4/11)^(4/3) NeffSM))/(rhocPerH2 hl^2);
gstar[t_?NumericQ] := Module[{st = {{3.0*^-4, 10.75}, {0.12, 17.25}, {0.2, 61.75}, {0.6, 75.75}, {1.5, 86.25}, {20., 96.25}, {45., 106.75}},
    g = 3.36, gs = 3.91, prev = {3.36, 3.91}, w},
   Do[w = 0.5 (1 + Tanh[Log[t/s[[1]]]/0.25]); g += w (s[[2]] - prev[[1]]); gs += w (s[[2]] - prev[[2]]); prev = {s[[2]], s[[2]]}, {s, st}];
   {g, gs}];

(* ---- Stage 3 inputs, set A ---- *)
sum = Import[FileNameJoin[{root, "data", "condensate", "summary.csv"}], "CSV"];
hdr = sum[[1]]; rowA = sum[[2]]; col[n_] := rowA[[Position[hdr, n][[1, 1]]]];
cjtV = col["CJT_Vmin"];

(* ---- Rust reference values from reports/dmde_rust.txt ---- *)
repText = Import[FileNameJoin[{root, "reports", "dmde_rust.txt"}], "Text"];
num[s_String] := ToExpression[StringReplace[s, {"e" -> "*^"}]];
grab[pat_] := First[StringCases[repText, pat]];
nstr = (DigitCharacter | "." | "-" | "e" | "+") ..;
rustAnh[ps_String] := num[grab["DM1 psi_i = " <> ps <> ": C = " ~~ Except[","] .. ~~ ", anharmonic factor C/C_harmonic = " ~~ x : nstr :> x]];

(* ---- WD01, WD02: misalignment constant C(psi_i) with IDA ---- *)
mis[psi0_?NumericQ] := Module[{t0 = 10^-3, s, sol, y, tt},
   s = Sin[2 psi0]/2;
   sol = NDSolve[{y''[tt] + 3/(2 tt) y'[tt] + Sin[2 y[tt]]/2 == 0, y[t0] == psi0 - s t0^2/5, y'[t0] == -2 s t0/5}, y,
     {tt, t0, 600}, Method -> {"IDA"}, AccuracyGoal -> 13, PrecisionGoal -> 11, MaxSteps -> 10^7][[1]];
   Mean[Table[tt^(3/2) (y'[tt]^2/2 + (1 - Cos[2 y[tt]])/4) /. sol, {tt, 500., 600., 100./1999}]]];
cHarm[p_] := p^2 Gamma[5/4]^2 Sqrt[2]/Pi;
c1m3 = mis[10.^-3];
check["WD01", Abs[c1m3/cHarm[10.^-3] - 1] < 2*^-3,
  "IDA misalignment, psi_i = 1e-3: C = " <> fe[c1m3] <> ", exact Bessel value " <> fe[cHarm[10.^-3]] <>
   " (rel. dev. " <> fe[Abs[c1m3/cHarm[10.^-3] - 1]] <> ")"];
anh = Table[{p, mis[ToExpression[p]]/cHarm[ToExpression[p]], rustAnh[p]}, {p, {"0.30", "1.00", "1.50"}}];
check["WD02", Max[Abs[anh[[All, 2]]/anh[[All, 3]] - 1]] < 1*^-3,
  "anharmonic factors (IDA / Rust CVODE): " <> StringRiffle[(#[[1]] <> ": " <> fe[#[[2]]] <> " / " <> fe[#[[3]]]) & /@ anh, "; "]];

(* ---- WD03: decay constant for Omega h^2 = 0.120 ---- *)
tosc[ma_] := Module[{t = Sqrt[ma MPl]}, Do[t = Sqrt[ma MPl/Sqrt[Pi^2 gstar[t][[1]]/90]], {60}]; t];
omegaMis[ma_, f_, c_] := Module[{g, gs, a, nos}, {g, gs} = gstar[tosc[ma]]; a = 2 Sqrt[Pi^2 g/90];
   nos = f^2 c ma^(-1/2) MPl^(-3/2) a^(3/2)/(2 Pi^2/45 gs); ma nos s0/rhocPerH2];
c1 = mis[1.0];
fRef = Sqrt[Oc/omegaMis[1.*^-14, 1, c1]];
fRust = num[grab["GeV for psi_i = 1.5), " ~~ x : nstr ~~ " GeV at m_a = 1e-5 eV" :> x]];
check["WD03", Abs[fRef/fRust - 1] < 2*^-3,
  "Omega h^2 = 0.120 at m_a = 1e-5 eV, psi_i = 1: F = " <> fe[fRef] <> " GeV (Rust " <> fe[fRust] <> " GeV); T_osc = " <> fe[tosc[1.*^-14]] <> " GeV"];

(* ---- WD04: vacuum energy ---- *)
rhoDE = (1 - Om - OmR) rhocPerH2 hl^2 1.*^36; (* eV^4 *)
czp = (2 - 8)/(16 Pi^2); ctot = czp + cjtV;
lamCond = (rhoDE/Abs[cjtV])^(1/4) 1*^3; lamTot = (rhoDE/Abs[ctot])^(1/4) 1*^3;
rustLc = num[grab["|rho_cond| = rho_DE for Lambda = " ~~ x : nstr ~~ " meV" :> x]];
rustLt = num[grab["|zero-point + condensation| = rho_DE for Lambda = " ~~ x : nstr ~~ " meV" :> x]];
check["WD04", ctot < 0 && Abs[rhoDE/2.5191*^-11 - 1] < 1*^-3 && Abs[lamCond/rustLc - 1] < 1*^-3 && Abs[lamTot/rustLt - 1] < 1*^-3,
  "rho_DE = " <> fe[rhoDE] <> " eV^4; zero-point coefficient " <> fe[czp] <> " + condensation " <> fe[cjtV] <> " = " <> fe[ctot] <>
   " Lambda^4 < 0; |rho| = rho_DE at Lambda = " <> fe[lamCond] <> " meV (condensation) and " <> fe[lamTot] <> " meV (total); Rust " <>
   fe[rustLc] <> ", " <> fe[rustLt]];

(* ---- WD05: axion quintessence in N = ln a, H0 = M_Pl = 1 ---- *)
quint[mu_, f_, psi0_?NumericQ] := Module[{phi, nn, rr, rm, vv, h2, sol, n0 = Log[10.^-6]},
   rr[n_] := 3 OmR Exp[-4 n]; rm[n_] := 3 Om Exp[-3 n];
   vv[p_] := mu^2 f^2/4 (1 - Cos[2 p/f]);
   h2[n_, p_, v_] := (rr[n] + rm[n] + vv[p])/(3 - v^2/2);
   sol = NDSolve[{phi''[nn] == -(3 - (rm[nn] + 4/3 rr[nn] + h2[nn, phi[nn], phi'[nn]] phi'[nn]^2)/(2 h2[nn, phi[nn], phi'[nn]])) phi'[nn] -
        mu^2 f/2 Sin[2 phi[nn]/f]/h2[nn, phi[nn], phi'[nn]], phi[n0] == f psi0, phi'[n0] == 0}, phi, {nn, n0, 0},
     Method -> {"IDA"}, AccuracyGoal -> 12, PrecisionGoal -> 10, MaxSteps -> 10^7][[1]];
   {h2[0, phi[0], phi'[0]] /. sol,
    Function[n, Module[{p = phi[n] /. sol, v = phi'[n] /. sol, k}, k = h2[n, p, v] v^2/2; (k - vv[p])/(k + vv[p])]]}];
psiQ = Module[{lo = 0.3, hi = 1.2, mid}, Do[mid = (lo + hi)/2; If[quint[2, 2, mid][[1]] > 1, hi = mid, lo = mid], {45}]; (lo + hi)/2];
wq = quint[2, 2, psiQ][[2]];
aa = Select[Exp[Log[10.^-6] (1 - Range[400]/400)], # >= 1/3 &];
fit = LinearModelFit[Table[{1 - a, wq[Log[a]]}, {a, aa}], xx, xx];
{w0q, waq} = fit["BestFitParameters"];
rustQ = First[StringCases[repText, "DE2 f = 2, m_a/H0 = 2:" ~~ Shortest[___] ~~ "CPL fit w0 = " ~~ a : nstr ~~ ", wa = " ~~ b : nstr ~~ "," :> {num[a], num[b]}]];
check["WD05", Abs[w0q - rustQ[[1]]] < 2*^-3 && Abs[waq - rustQ[[2]]] < 2*^-3,
  "quintessence F = 2 M_Pl, m_a = 2 H0: psi_i = " <> fe[psiQ] <> ", w0 = " <> fe[w0q] <> ", wa = " <> fe[waq] <> " (Rust " <>
   fe[rustQ[[1]]] <> ", " <> fe[rustQ[[2]]] <> ")"];

(* ---- WD13: the scanned quintessence solution with m_a >= 4 H0 that has the lowest w today in Rust ----
   F = 0.5 M_Pl, m_a = 5 H0: shoot psi_i in (1, pi/2) so that H^2 today = 1 (H0 = M_Pl = 1), then read w at N = 0. *)
psiH = Module[{lo = 1.0, hi = Pi/2 - 1.*^-6, mid},
   If[!(quint[5, 0.5, lo][[1]] < 1 && quint[5, 0.5, hi][[1]] > 1), $Failed,
    Do[mid = (lo + hi)/2; If[quint[5, 0.5, mid][[1]] > 1, hi = mid, lo = mid], {45}]; (lo + hi)/2]];
wTodayH = If[psiH === $Failed, Indeterminate, quint[5, 0.5, psiH][[2]][0.]];
rustWH = First[StringCases[repText, "DE2 f = 0.5, m_a/H0 = 5:" ~~ Shortest[___] ~~ "w(today) = " ~~ a : nstr ~~ "," :> num[a]]];
check["WD13", NumericQ[wTodayH] && Abs[wTodayH - rustWH] < 2*^-3 && wTodayH > -0.23,
  "quintessence F = 0.5 M_Pl, m_a = 5 H0 (lowest w today among the Rust solutions with m_a >= 4 H0): psi_i = " <>
   fe[psiH] <> ", w(today) = " <> fe[wTodayH] <> " (Rust " <> fe[rustWH] <> ") > -0.23"];

(* ---- WD14 (round 4, finding A3): when an axion of the masses that a sub-Planckian cutoff needs for dark energy
   starts to oscillate.  The masses are computed here: m_a/H0 = sqrt(6 Omega_DE)/F, with F the largest decay constant
   of a constant pair amplitude, max over Delta of Delta sqrt(I2til(Delta^2))/(2 pi), and with F of set A (CJT).  In
   flat LambdaCDM (Omega_DE = 1 - Omega_m - Omega_r) FindRoot gives the redshifts at which H = m_a and 3H = m_a; the
   field of small amplitude, phi'' + (3 + d ln H/dN) phi' + (m_a/H)^2 phi = 0 in N = ln a, released at rest at
   a = 1e-4, is integrated with IDA, and its zeros are bracketed on a grid of 20000 steps and refined with FindRoot. *)
OmDE = 1 - Om - OmR;
i2t[d2_] := Log[1 + 1/d2] - 1/(1 + d2);
fpairW[d_?NumericQ] := d Sqrt[i2t[d^2]]/(2 Pi);
fmaxW = First[FindMaximum[fpairW[d], {d, 0.68}, WorkingPrecision -> 30]];
needW = Sqrt[6 OmDE];
h2L[n_] := OmR Exp[-4 n] + Om Exp[-3 n] + OmDE;
dlnhL[n_] := -(4 OmR Exp[-4 n] + 3 Om Exp[-3 n])/(2 h2L[n]);
zOf[target_] := Exp[lz /. FindRoot[Log[h2L[-lz]] == 2 Log[target], {lz, 1, 4}]];  (* machine precision, default goals: the cited inputs are machine numbers *)
oscW[mu_] := Module[{ph, nn, sol, n0 = Log[10.^-4], grid, br, zs},
   sol = NDSolve[{ph''[nn] == -(3 + dlnhL[nn]) ph'[nn] - mu^2/h2L[nn] ph[nn], ph[n0] == 1, ph'[n0] == 0}, ph,
      {nn, n0, 0}, Method -> {"IDA"}, AccuracyGoal -> 12, PrecisionGoal -> 10, MaxSteps -> 10^7][[1]];
   grid = Table[{n, ph[n] /. sol}, {n, n0, 0, -n0/20000}];
   br = Select[Partition[grid, 2, 1], #[[1, 2]] #[[2, 2]] < 0 &];
   zs = Table[nn /. FindRoot[(ph[nn] /. sol) == 0, {nn, b[[1, 1]], b[[2, 1]]}], {b, br}];
   {Exp[-First[zs]], Length[zs]}];
massesW = {needW/fmaxW, needW/col["CJT_F"]};
oscRes = Table[Join[{m, zOf[m], zOf[m/3]}, oscW[m]], {m, massesW}];
rustOsc = First[StringCases[repText, "CHECK DE11 PASS" ~~ Shortest[___] ~~ "H = m_a at 1 + z = " ~~ a : nstr ~~
     " and 3H = m_a at 1 + z = " ~~ b : nstr ~~ "; an axion" ~~ Shortest[___] ~~ "minimum at 1 + z = " ~~ c : nstr ~~
     " and passes it " ~~ d : DigitCharacter .. ~~ " times by today; for m_a = " ~~ nstr ~~ " H0: " ~~ e : nstr ~~ ", " ~~
     f : nstr ~~ ", " ~~ g : nstr ~~ ", " ~~ k : DigitCharacter .. ~~ " times" :>
     {{num[a], num[b], num[c], ToExpression[d]}, {num[e], num[f], num[g], ToExpression[k]}}]];
check["WD14", Max[Abs[oscRes[[All, 2 ;; 4]]/rustOsc[[All, 1 ;; 3]] - 1]] < 2*^-4 && oscRes[[All, 5]] == rustOsc[[All, 4]],
  "m_a = " <> fe[massesW[[1]]] <> " H0 and " <> fe[massesW[[2]]] <> " H0 (sqrt(6 Omega_DE)/F with F = " <> fe[fmaxW] <>
   " and the set A value): H = m_a at 1 + z = " <> fe[oscRes[[1, 2]]] <> ", " <> fe[oscRes[[2, 2]]] <> "; 3H = m_a at " <>
   fe[oscRes[[1, 3]]] <> ", " <> fe[oscRes[[2, 3]]] <> "; first passage through the minimum at " <> fe[oscRes[[1, 4]]] <>
   ", " <> fe[oscRes[[2, 4]]] <> "; passages by today " <> ToString[oscRes[[1, 5]]] <> ", " <> ToString[oscRes[[2, 5]]] <>
   " (Rust " <> StringRiffle[fe /@ Flatten[rustOsc[[All, 1 ;; 3]]], ", "] <> "; " <> ToString[rustOsc[[1, 4]]] <> ", " <>
   ToString[rustOsc[[2, 4]]] <> ")"];

(* ---- WD15 (round 4, finding D2): the CPL fits of the solution F = 2 M_Pl, m_a = 2 H0 of WD05 on the three ranges
   a >= 1/2, 1/3, 1/4 of the Rust check DE12, with the same points (the integration grid of 400 points equally spaced
   in ln a from a = 1e-6) and unweighted least squares (LinearModelFit). *)
fitW[amin_] := Module[{pts = Select[Exp[Log[10.^-6] (1 - Range[400]/400)], # >= amin &]},
   {Length[pts], LinearModelFit[Table[{1 - a, wq[Log[a]]}, {a, pts}], xx, xx]["BestFitParameters"]}];
fitsW = fitW /@ {1/2, 1/3, 1/4};
rustFits = First[StringCases[repText, "CHECK DE12 PASS" ~~ Shortest[___] ~~ "a_min = 1/2: " ~~ n1 : DigitCharacter .. ~~
     " points" ~~ Shortest[___] ~~ "(production): " ~~ n2 : DigitCharacter .. ~~ " points" ~~ Shortest[___] ~~
     "a_min = 1/4: " ~~ n3 : DigitCharacter .. ~~ " points" ~~ Shortest[___] ~~ "the fits give (w0, wa) = (" ~~ a1 : nstr ~~
     ", " ~~ b1 : nstr ~~ "), (" ~~ a2 : nstr ~~ ", " ~~ b2 : nstr ~~ "), (" ~~ a3 : nstr ~~ ", " ~~ b3 : nstr ~~ ")" :>
     {ToExpression /@ {n1, n2, n3}, {{num[a1], num[b1]}, {num[a2], num[b2]}, {num[a3], num[b3]}}}]];
check["WD15", fitsW[[All, 1]] == rustFits[[1]] && Max[Abs[fitsW[[All, 2]] - rustFits[[2]]]] < 2*^-3,
  "quintessence F = 2 M_Pl, m_a = 2 H0: CPL fits on a >= 1/2, 1/3, 1/4 (" <> StringRiffle[ToString /@ fitsW[[All, 1]], ", "] <>
   " points): (w0, wa) = " <> StringRiffle[("(" <> fe[#[[1]]] <> ", " <> fe[#[[2]]] <> ")") & /@ fitsW[[All, 2]], ", "] <>
   " (Rust " <> StringRiffle[("(" <> fe[#[[1]]] <> ", " <> fe[#[[2]]] <> ")") & /@ rustFits[[2]], ", "] <> ")"];

(* ---- WD16 (round 4, finding D2): the quintessence scan of the Rust checks DE04 and DE12, repeated here on the same
   49 points (F/M_Pl, m_a/H0).  A point has a solution when H^2 today - 1 (H0 = M_Pl = 1) changes sign as psi_i runs over
   (1e-4, pi/2 - 1e-9); psi_i is then found with Brent's method.  For each solution the CPL fits on the three ranges of
   WD15 give the diagonal chi2 against the DESI DR2 values (w0 = -0.752 +- 0.057, wa = -0.86 +0.23 -0.20; DESI DR2 with
   the microwave background and the DES year-5 supernovae, arXiv:2503.14738), with the upper error of wa when the fitted
   wa lies above the DESI value and the lower error otherwise.  The result is compared with the Rust table
   data/dmde/quintessence_scan.csv point by point (which points have a solution; psi_i, w0, wa and chi2 of the range
   a >= 1/3) and with the smallest chi2 of each range, over all points and over F <= M_Pl, that DE04 and DE12 report. *)
desiW0 = -0.752; desiW0e = 0.057; desiWa = -0.86; desiWaUp = 0.23; desiWaDn = 0.20;
chi2W[{w0_, wa_}] := ((w0 - desiW0)/desiW0e)^2 + ((wa - desiWa)/If[wa > desiWa, desiWaUp, desiWaDn])^2;
nsW = Log[10.^-6] (1 - Range[400]/400);
fScan = {0.5, 0.75, 1, 1.5, 2, 3, 5}; muScan = {1, 1.5, 2, 2.5, 3, 4, 5};
scanPt[f_, mu_] := Module[{g, pp, ps, wf, fits},
   g[x_?NumericQ] := quint[mu, f, x][[1]] - 1;
   If[!(g[1.*^-4] < 0 && g[Pi/2 - 1.*^-9] > 0), {f, mu, None},
    ps = pp /. FindRoot[g[pp], {pp, 1.*^-4, Pi/2 - 1.*^-9}, Method -> "Brent", AccuracyGoal -> 12, PrecisionGoal -> 12];
    wf = quint[mu, f, ps][[2]];
    fits = Table[LinearModelFit[Table[{1 - Exp[n], wf[n]}, {n, Select[nsW, Exp[#] >= amin &]}], xx, xx]["BestFitParameters"],
      {amin, {1/2, 1/3, 1/4}}];
    {f, mu, ps, fits, chi2W /@ fits}]];
scanW = Flatten[Table[scanPt[f, mu], {f, fScan}, {mu, muScan}], 1];
rustScan = Import[FileNameJoin[{root, "data", "dmde", "quintessence_scan.csv"}], "CSV"][[2 ;;]];
solW = (#[[3]] =!= None) & /@ scanW; solR = NumberQ[#[[3]]] & /@ rustScan;
pairs = Select[Transpose[{scanW, rustScan}], #[[1, 3]] =!= None && NumberQ[#[[2, 3]]] &];
dPsi = Max[Abs[#[[1, 3]]/#[[2, 3]] - 1] & /@ pairs];
dW = Max[Flatten[Abs[#[[1, 4, 2]] - #[[2, 4 ;; 5]]] & /@ pairs]];
dChi = Max[Abs[#[[1, 5, 2]] - #[[2, 6]]] & /@ pairs];
solsW = Select[scanW, #[[3]] =!= None &];
minOf[list_, r_] := First[SortBy[{#[[5, r]], #[[1]], #[[2]]} & /@ list, First]];
bestW = Table[{minOf[solsW, r], minOf[Select[solsW, #[[1]] <= 1 &], r]}, {r, 3}];
de12 = First[Select[StringSplit[repText, "\n"], StringStartsQ[#, "CHECK DE12 PASS"] &]];
bestR = Partition[First /@ Partition[StringCases[de12, x : nstr ~~ " at F = " ~~ f1 : nstr ~~ " M_Pl, m_a = " ~~ m1 : nstr ~~ " H0" :>
       {num[x], num[f1], num[m1]}], 1], 2];
nsolR = ToExpression[First[StringCases[repText, "axion quintessence: " ~~ k : DigitCharacter .. ~~ " of 49 scanned" :> k]]];
check["WD16", solW == solR && Count[solW, True] == nsolR && dPsi < 1*^-6 && dW < 2*^-3 && dChi < 1*^-2 &&
   Max[Abs[bestW[[All, All, 1]] - bestR[[All, All, 1]]]] < 6*^-3 && bestW[[All, All, 2 ;; 3]] == bestR[[All, All, 2 ;; 3]],
  "quintessence scan of 49 points: " <> ToString[Count[solW, True]] <> " solutions, the same points as Rust (" <>
   ToString[nsolR] <> "); largest relative difference of psi_i " <> fe[dPsi] <> ", of w0 and wa " <> fe[dW] <>
   ", of chi2 (a >= 1/3) " <> fe[dChi] <> "; smallest chi2 (all; F <= M_Pl) for a >= 1/2, 1/3, 1/4: " <>
   StringRiffle[Table[StringRiffle[(ToString[NumberForm[#[[1]], {3, 2}]] <> " at F = " <> ToString[#[[2]]] <> " M_Pl, m_a = " <>
         ToString[#[[3]]] <> " H0") & /@ bestW[[r]], "; "], {r, 3}], " | "] <> " (Rust: " <>
   StringRiffle[Table[StringRiffle[(ToString[NumberForm[#[[1]], {3, 2}]] <> " at (" <> ToString[#[[2]]] <> ", " <> ToString[#[[3]]] <> ")") & /@ bestR[[r]], "; "], {r, 3}], " | "] <> ")"];

(* ---- WD06 - WD11 (revision 4): freeze-out of the quasi-particles as a differential-algebraic system ----
   Independent variable N = ln a.  Unknowns: w = ln Y (Y = n/s per species, s the Standard-Model entropy density),
   lt = ln T, ltd = ln T_d.  Differential equation:  dw/dN = -(s <sigma v>/H) (e^w - e^(2 w_eq - w)).  Algebraic
   equations:  g_s(T) T^3 = C1 e^(-3N)  and  g_ds(M/T_d) T_d^3 = C2 e^(-3N)  (the Standard-Model and the dark entropies
   are conserved separately).  The Rust program instead uses x = M/T_d as the independent variable and solves the
   entropy relation by fixed-point iteration.  The Standard-Model g and g_s are the cited plateaus joined by tanh steps
   (the model of gstar above), written as functions of ln T so that IDA receives exact derivatives. *)
stT = {3.0*^-4, 0.12, 0.2, 0.6, 1.5, 20., 45.}; stG = {10.75, 17.25, 61.75, 75.75, 86.25, 96.25, 106.75};
th[l_, i_] := 0.5 (1 + Tanh[(l - Log[stT[[i]]])/0.25]);
gL[l_] := 3.36 + (10.75 - 3.36) th[l, 1] + Sum[(stG[[i]] - stG[[i - 1]]) th[l, i], {i, 2, 7}];
gsL[l_] := 3.91 + (10.75 - 3.91) th[l, 1] + Sum[(stG[[i]] - stG[[i - 1]]) th[l, i], {i, 2, 7}];

(* Free-gas thermodynamics per degree of freedom from the Bessel series (r = m/T; sgn = +1 bosons, -1 fermions):
     rho/T^4 = (1/2 pi^2) Sum_k sgn^(k+1) [3 r^2 K_2(k r)/k^2 + r^3 K_1(k r)/k],
     p/T^4   = (1/2 pi^2) Sum_k sgn^(k+1) r^2 K_2(k r)/k^2,
   from 1/(e^y -+ 1) = Sum_k (+-1)^(k+1) e^(-k y); g_rho = rho/(pi^2 T^4/30), g_s = (rho + p)/(2 pi^2 T^4/45).
   Terms with k r > 600 are smaller than 1e-260 and are dropped (this also avoids machine underflow). *)
bessDof[r_, sgn_] := Module[{rho = 0. r, p = 0. r, kr, mask, k1, k2},
   Do[kr = k r; mask = UnitStep[600. - kr]; kr = Clip[kr, {1.*^-6, 600.}]; k2 = BesselK[2, kr]; k1 = BesselK[1, kr];
    rho += mask sgn^(k + 1) (3 r^2 k2/k^2 + r^3 k1/k)/(2 Pi^2); p += mask sgn^(k + 1) r^2 k2/k^2/(2 Pi^2), {k, 80}];
   {30/Pi^2 rho, 45/(2 Pi^2) (rho + p)}];
(* the condensed dark sector at x = M/T_d: 8 fermionic degrees of freedom of mass M, the zeugon (3, mass mu_z M), one
   amplitude mode (mass mu_s M) and the massless axion (1); returns {g_ds, g_drho} *)
darkDof[x_, {muz_, mus_}] := Module[{q = bessDof[x, -1], z = bessDof[muz x, 1], a = bessDof[mus x, 1]},
   {8 q[[2]] + 3 z[[2]] + a[[2]] + 1, 8 q[[1]] + 3 z[[1]] + a[[1]] + 1}];
(* splines in u = ln x on 2 <= x <= 2e5, used inside the differential-algebraic system *)
uGrid = Subdivide[Log[2.], Log[2.*^5], 6000];
darkInterp[mu_] := Module[{tab = darkDof[Exp[uGrid], mu]},
   {Interpolation[Transpose[{uGrid, tab[[1]]}], Method -> "Spline"], Interpolation[Transpose[{uGrid, tab[[2]]}], Method -> "Spline"]}];
muHS = {col["HS_Mzeta"]/col["HS_Delta"], col["HS_msigma"]/col["HS_Delta"]};
muCJT = {col["CJT_Mzeta"]/col["CJT_Sigma0"], 2.};
specHS = darkInterp[muHS]; specCJT = darkInterp[muCJT];

(* NDSolve with IDA.  If the error test cannot be met (this happens at the start of the second segment of the
   calibration with goals 12/10), the same problem is solved again with looser goals: absolute 1e-11 and relative
   1e-9, then 1e-10 and 1e-8.  The solves and the loosened solves are counted and reported in WD12. *)
nSolve = 0; nLoose = 0; nFail = 0;
idaSolve[eqs_, vars_, {nv_, a_, b_}] := Module[{sol = $Failed, k = 0, goals = {{12, 10}, {11, 9}, {10, 8}}},
   nSolve++;
   While[sol === $Failed && k < Length[goals], k++;
    sol = Quiet[NDSolve[eqs, vars, {nv, a, b}, Method -> {"IDA"}, AccuracyGoal -> goals[[k, 1]],
        PrecisionGoal -> goals[[k, 2]], MaxSteps -> 10^7], {NDSolve::nderr, NDSolve::mxst}];
    If[Head[sol] =!= List || (First[vars] /. sol[[1]])["Domain"][[1, 2]] < b - 1*^-9 (Abs[b] + 1), sol = $Failed]];
   If[k > 1, nLoose++]; If[sol === $Failed, nFail++];
   If[sol === $Failed, $Failed, sol[[1]]]];

(* Y at x = 1e5 for a particle of mass m (GeV), cross-section sv (GeV^-2), internal states gq, starting in equilibrium
   at x0.  spec = None: the particle is in the Standard-Model bath (T_d = T, the calibration); otherwise spec holds the
   dark-sector splines and xi is T_d/T at the hot epoch, where the entropy ratio is s_d/s_SM = 9 xi^3/106.75.
   Segment 1 runs to x = 200 with the equilibrium term; segment 2 runs to x = 1e5 without it (there (Y_eq/Y)^2 is
   below e^-300, and dropping it avoids machine underflow). *)
foDAE[m_?NumericQ, sv_?NumericQ, xi_?NumericQ, gq_?NumericQ, spec_, x0_?NumericQ] := Module[
   {lnM = Log[m], mode, gdsI, gdrI, w, lt, ltd, n, tdE, sE, hE, weqE, cons, vars, lt0, ltd0, lnC1, lnC2 = 0., w0,
    nOf, n1, n2, sol1, sol2, st1, l},
   mode = If[spec === None, 0, 1];
   If[mode == 1, {gdsI, gdrI} = spec];
   ltd0 = Log[m/x0];
   lt0 = If[mode == 0, ltd0,
     l /. FindRoot[Log[gsL[l]] + 3 l == Log[gdsI[Log[x0]]] + 3 ltd0 - Log[9 xi^3/106.75], {l, ltd0 - Log[xi]},
       AccuracyGoal -> 15, PrecisionGoal -> 15]];
   lnC1 = Log[gsL[lt0]] + 3 lt0;
   If[mode == 1, lnC2 = Log[gdsI[Log[x0]]] + 3 ltd0];
   tdE = If[mode == 0, lt[n], ltd[n]];
   sE = 2 Pi^2/45 gsL[lt[n]] Exp[3 lt[n]];
   hE = Sqrt[Pi^2/90 (gL[lt[n]] Exp[4 lt[n]] + If[mode == 0, 0, gdrI[lnM - ltd[n]] Exp[4 ltd[n]]])]/MPl;
   (* n_eq = gq/(2 pi^2) m^2 T_d K_2(m/T_d) (Maxwell-Boltzmann statistics) *)
   weqE = Log[gq/(2 Pi^2)] + 2 lnM + tdE + Log[BesselK[2, m Exp[-tdE]]] - Log[sE];
   cons = If[mode == 0, {Log[gsL[lt[n]]] + 3 lt[n] == lnC1 - 3 n},
     {Log[gsL[lt[n]]] + 3 lt[n] == lnC1 - 3 n, Log[gdsI[lnM - ltd[n]]] + 3 ltd[n] == lnC2 - 3 n}];
   vars = If[mode == 0, {w, lt}, {w, lt, ltd}];
   (* the N at which x = m/T_d takes the value xx, from the entropy equation of the bath that sets T_d *)
   nOf[xx_] := If[mode == 0, (lnC1 - Log[gsL[lnM - Log[xx]]] - 3 (lnM - Log[xx]))/3,
     (lnC2 - Log[gdsI[Log[xx]]] - 3 (lnM - Log[xx]))/3];
   n1 = nOf[200.]; n2 = nOf[1.*^5];
   w0 = weqE /. {lt[n] -> lt0, ltd[n] -> ltd0};
   sol1 = idaSolve[Join[{w'[n] == -sE sv/hE (Exp[w[n]] - Exp[2 weqE - w[n]])}, cons,
       {w[0] == w0, lt[0] == lt0}, If[mode == 0, {}, {ltd[0] == ltd0}]], vars, {n, 0, n1}];
   If[sol1 === $Failed, Return[$Failed, Module]];
   st1 = Through[(vars /. sol1)[n1]];
   (* the interpolated temperatures at n1 satisfy the entropy equations only to about 1e-11, which IDA rejects as an
      inconsistent start; solve the algebraic equations at n1 again *)
   st1[[2]] = l /. FindRoot[Log[gsL[l]] + 3 l == lnC1 - 3 n1, {l, st1[[2]]}, AccuracyGoal -> 15, PrecisionGoal -> 15];
   If[mode == 1, st1[[3]] = l /. FindRoot[Log[gdsI[lnM - l]] + 3 l == lnC2 - 3 n1, {l, st1[[3]]}, AccuracyGoal -> 15,
       PrecisionGoal -> 15]];
   sol2 = idaSolve[Join[{w'[n] == -sE sv/hE Exp[w[n]]}, cons, Thread[Through[vars[n1]] == st1]], vars, {n, n1, n2}];
   If[sol2 === $Failed, Return[$Failed, Module]];
   Exp[w[n2] /. sol2]];

s0O = s0/rhocPerH2;  (* Omega h^2 = (mass in GeV) x (yield) x s0O *)
svCal = 2.2*^-26/(hbarc^2 2.99792458*^10);
(* revision 8: the threshold value of the tree-level annihilation, <sigma v> = c_ann/M^2, for each vacuum *)
cAnnExpr = gg^4 (1 - rr)^(3/2) (qV^2 + qA^2)^2/(4 Pi (2 - rr)^2) + 2 gg^4 (1 - rr)^(5/2) qV^2 qA^2/(Pi rr (2 - rr)^2) +
   gg^2 yy^2 qV^2 (4 - rr)/(32 Pi) /. {qV -> 3/2, qA -> 1/2};
cAnnOf[m_, mz_, f_] := cAnnExpr /. {rr -> (mz/m)^2, gg -> mz/f, yy -> m/f};
cAnnHS = cAnnOf[col["HS_Delta"], col["HS_Mzeta"], col["HS_F"]];
cAnnCJT = cAnnOf[col["CJT_Sigma0"], col["CJT_Mzeta"], col["CJT_F"]];
rAnn = num[grab["c_za = " ~~ nstr ~~ ", c_ann = " ~~ x : nstr ~~ " (fraction" :> x]];
rAnnCJT = num[grab["CJT (M = Sigma(0)) r = " ~~ nstr ~~ ", g = " ~~ nstr ~~ ", y = " ~~ nstr ~~ ": c_ann = " ~~ x : nstr :> x]];
svQP[m_] := cAnnHS/m^2; svQPc[m_] := cAnnCJT/m^2;

(* WD06: calibration and benchmark *)
omCal = 100. foDAE[100., svCal, 1., 2., None, 3.] s0O;
rustCal = num[grab["gives Omega h^2 = " ~~ x : nstr ~~ "; the fit of Steigman" :> x]];
mB = num[grab["xi_h = 0.5 (benchmark): M = " ~~ x : nstr ~~ " GeV" :> x]];
omB = 4 mB foDAE[mB, svQP[mB], 0.5, 2., specHS, 3.] s0O;
omBtot = mB foDAE[mB, svQP[mB]/4, 0.5, 8., specHS, 3.] s0O;
check["WD06", Abs[omCal/rustCal - 1] < 2*^-3 && Abs[omB/0.120 - 1] < 1*^-3 && Abs[omBtot/omB - 1] < 1*^-3 &&
   Abs[cAnnHS - rAnn] <= 5*^-7 && Abs[cAnnCJT - rAnnCJT] <= 5*^-7,
  "IDA differential-algebraic freeze-out in N = ln a: calibration Omega h^2 = " <> fe[omCal] <> " (Rust " <> fe[rustCal] <>
   "); c_ann = " <> fe[cAnnHS] <> " (HS) and " <> fe[cAnnCJT] <> " (CJT) from the closed form (Rust " <> fe[rAnn] <> ", " <>
   fe[rAnnCJT] <> "); benchmark xi_h = 0.5, M = " <> fe[mB] <> " GeV (Rust): four species with g = 2 give " <> fe[omB] <>
   ", the total yield with g = 8 and <sigma v>/4 gives " <> fe[omBtot]];

(* WD07: dark radiation *)
coef = 4/7 (9 10.75/106.75)^(4/3);
dmax = NeffObs + 2 NeffErr - NeffSM; ximax = (dmax/coef)^(1/4);
tdRec = (9 10.75/106.75)^(1/3) (4/11)^(1/3) T0 (1 + 1089.9) 1*^9;  (* eV per unit xi_h *)
rCoef = num[grab["(4/7) (9 x 10.75/106.75)^(4/3) xi_h^4 = " ~~ x : nstr ~~ " xi_h^4" :> x]];
rXi = num[grab["so xi_h <= " ~~ x : nstr ~~ ";" :> x]];
rTd = num[grab["at last scattering (z = 1089.9) is " ~~ x : nstr ~~ " xi_h eV" :> x]];
check["WD07", Abs[coef - rCoef] < 1*^-4 && Abs[ximax - rXi] < 1*^-4 && Abs[tdRec/rTd - 1] < 1*^-4 && coef > dmax,
  "Delta N_eff = " <> fe[coef] <> " xi_h^4 (Rust " <> fe[rCoef] <> "); bound " <> fe[dmax] <> " gives xi_h <= " <> fe[ximax] <>
   " (Rust " <> fe[rXi] <> "); T_d at z = 1089.9 is " <> fe[tdRec] <> " xi_h eV (Rust " <> fe[rTd] <> ")"];

(* WD08: heavy quasi-particles in the axion scenario *)
mH = num[grab["M = Sigma(0) Lambda_UV = " ~~ x : nstr ~~ " GeV" :> x]];
x0m = num[grab["only for x0 >= " ~~ x : nstr ~~ " (xi_h = 1)" :> x]];
rH3 = num[grab["would leave Omega h^2 = " ~~ x : nstr ~~ " (xi_h = 1)" :> x]];
omH3 = 4 mH foDAE[mH, svQPc[mH], 1., 2., specCJT, 3.] s0O;
omHm = 4 mH foDAE[mH, svQPc[mH], 1., 2., specCJT, x0m] s0O;
check["WD08", Abs[omH3/rH3 - 1] < 2*^-3 && Abs[omHm/0.120 - 1] < 2*^-3,
  "M = " <> fe[mH] <> " GeV, CJT ratios, xi_h = 1: from x0 = 3 Omega h^2 = " <> fe[omH3] <> " (Rust " <> fe[rH3] <>
   "); from x0 = " <> fe[x0m] <> " Omega h^2 = " <> fe[omHm]];

(* WD09: CJT ratios at the benchmark *)
mC = num[grab["Omega h^2 = 0.12000 needs M = " ~~ x : nstr ~~ " GeV" :> x]];
omC = 4 mC foDAE[mC, svQPc[mC], 0.5, 2., specCJT, 3.] s0O;
check["WD09", Abs[omC/0.120 - 1] < 1*^-3, "CJT ratios, xi_h = 0.5, M = " <> fe[mC] <> " GeV (Rust): Omega h^2 = " <> fe[omC]];

(* WD10: HS ratios at xi_h = 1 and 0.3 *)
mList = First[StringCases[repText, "Omega h^2 = 0.120 for M = " ~~ a : nstr ~~ ", " ~~ b : nstr ~~ ", " ~~ c : nstr ~~ ", " ~~
     d : nstr ~~ ", " ~~ e : nstr ~~ " GeV at xi_h" :> num /@ {a, b, c, d, e}]];
om1 = 4 mList[[1]] foDAE[mList[[1]], svQP[mList[[1]]], 1., 2., specHS, 3.] s0O;
om03 = 4 mList[[5]] foDAE[mList[[5]], svQP[mList[[5]]], 0.3, 2., specHS, 3.] s0O;
check["WD10", Abs[om1/0.120 - 1] < 1*^-3 && Abs[om03/0.120 - 1] < 1*^-3,
  "HS ratios: xi_h = 1, M = " <> fe[mList[[1]]] <> " GeV gives " <> fe[om1] <> "; xi_h = 0.3, M = " <> fe[mList[[5]]] <>
   " GeV gives " <> fe[om03]];

(* WD11: the Bessel-series thermodynamics against the Rust quadrature *)
lim = {bessDof[1.*^-6, 1], bessDof[1.*^-6, -1]};
rDM2 = Table[First[StringCases[repText, "x = " <> ToString[xx] <> ": g_ds = " ~~ a : nstr ~~ ", g_drho = " ~~ b : nstr ~~
       ", dg_ds/dlnT_d = " ~~ c : nstr ~~ "," :> num /@ {a, b, c}]], {xx, {3, 10, 30}}];
wDM2 = Table[Module[{v = darkDof[xx, muHS], ep = 1.*^-4},
    {v[[1]], v[[2]], (darkDof[xx Exp[-ep], muHS][[1]] - darkDof[xx Exp[ep], muHS][[1]])/(2 ep),
     specHS[[1]][Log[xx]]/v[[1]] - 1}], {xx, {3., 10., 30.}}];
devT = Max[Abs[wDM2[[All, 1]]/rDM2[[All, 1]] - 1], Abs[wDM2[[All, 2]]/rDM2[[All, 2]] - 1]];
devD = Max[Abs[wDM2[[All, 3]]/rDM2[[All, 3]] - 1]];
devS = Max[Abs[wDM2[[All, 4]]]];
devL = Max[Abs[lim[[1]] - 1], Abs[lim[[2]] - 7/8]];
check["WD11", devL < 1*^-5 && devT < 1*^-8 && devD < 1*^-6 && devS < 1*^-7,
  "Bessel series: massless boson (g_rho, g_s) = (" <> fe[lim[[1, 1]]] <> ", " <> fe[lim[[1, 2]]] <> "), fermion (" <>
   fe[lim[[2, 1]]] <> ", " <> fe[lim[[2, 2]]] <> "); HS dark sector at x = 3, 10, 30: g_ds = " <>
   StringRiffle[fe /@ wDM2[[All, 1]], ", "] <> "; largest relative difference from the Rust quadrature " <> fe[devT] <>
   " (g_ds, g_drho) and " <> fe[devD] <> " (d g_ds/d ln T_d, central difference); spline error " <> fe[devS]];

check["WD12", nFail == 0,
  "IDA bookkeeping for WD06-WD10: " <> ToString[nSolve] <> " solves, " <> ToString[nFail] <> " failed, " <> ToString[nLoose] <>
   " needed looser goals (absolute 1e-11 / relative 1e-9, or 1e-10 / 1e-8)"];

note["# SUMMARY " <> ToString[np] <> " PASS, " <> ToString[nf] <> " FAIL"];
Export[FileNameJoin[{root, "reports", "dmde_wolfram.txt"}], StringRiffle[Prepend[out, "# dmde_check.wl (Wolfram Language, NDSolve IDA) -- Stage 4 cross-check"], "\n"], "Text"];
Print[StringRiffle[out, "\n"]];
