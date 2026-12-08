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
     WD06  Boltzmann freeze-out: calibration (100 GeV Majorana, sigma v = 2.2e-26 cm^3/s) and the quasi-particle relic
           at xi = 0.5, M = 1.3794e4 GeV, agree with Rust (Omega h^2 within 1 per cent of the Rust value / of 0.120).
     WD07  dark radiation: Delta N_eff(xi) coefficient and xi_max agree with Rust.
   INPUTS: data/condensate/summary.csv (Stage 3, set A), reports/dmde_rust.txt (Rust values to compare with).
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

(* ---- WD06: freeze-out, W = ln Y, x = M/T_dark ---- *)
foOmega[m_, sv_, xi_, gq_, nspec_] := Module[{lam, weq, w, x, sol, x0 = 3.},
   lam[xx_?NumericQ] := Module[{td = m/xx, t, g, gs, s, h}, t = td/xi; {g, gs} = gstar[t]; s = 2 Pi^2/45 gs t^3;
     h = Sqrt[Pi^2 g/90] t^2/MPl; s sv/(xx h)];
   weq[xx_?NumericQ] := Module[{td = m/xx, t, gs}, t = td/xi; gs = gstar[t][[2]]; Log[gq] + 3/2 Log[m td/(2 Pi)] - xx - Log[2 Pi^2/45 gs t^3]];
   sol = NDSolve[{w'[x] == -lam[x] (Exp[w[x]] - Exp[2 weq[x] - w[x]]), w[x0] == weq[x0]}, w, {x, x0, 1000},
     Method -> {"IDA"}, AccuracyGoal -> 12, PrecisionGoal -> 10, MaxSteps -> 10^7][[1]];
   nspec m Exp[w[1000] /. sol] s0/rhocPerH2];
svCal = 2.2*^-26/(hbarc^2 2.99792458*^10);
omCal = foOmega[100., svCal, 1., 2., 1];
aeff = 0.15 Pi;
omQP = foOmega[1.3794*^4, Pi aeff^2/(1.3794*^4)^2, 0.5, 2., 4];
rustCal = num[grab["gives Omega h^2 = " ~~ x : nstr ~~ " (expected" :> x]];
check["WD06", Abs[omCal/rustCal - 1] < 1*^-2 && Abs[omQP/0.120 - 1] < 1*^-2,
  "IDA Boltzmann: calibration Omega h^2 = " <> fe[omCal] <> " (Rust " <> fe[rustCal] <> "); quasi-particles at xi = 0.5, M = 1.3794e4 GeV: Omega h^2 = " <> fe[omQP]];

(* ---- WD07: Delta N_eff ---- *)
gdHigh = 7/8 16 + 3 + 1; gsHi = gstar[1.*^4][[2]];
coef = 4/7 (11/4)^(4/3) ((gdHigh)^(1/3) (3.91/gsHi)^(1/3))^4;
dmax = NeffObs + 2 NeffErr - NeffSM; ximax = (dmax/coef)^(1/4);
check["WD07", Abs[coef - 1.263] < 2*^-3 && Abs[ximax - 0.690] < 2*^-3,
  "Delta N_eff = " <> fe[coef] <> " xi^4; two-sigma bound " <> fe[dmax] <> " gives xi <= " <> fe[ximax]];

note["# SUMMARY " <> ToString[np] <> " PASS, " <> ToString[nf] <> " FAIL"];
Export[FileNameJoin[{root, "reports", "dmde_wolfram.txt"}], StringRiffle[Prepend[out, "# dmde_check.wl (Wolfram Language, NDSolve IDA) -- Stage 4 cross-check"], "\n"], "Text"];
Print[StringRiffle[out, "\n"]];
