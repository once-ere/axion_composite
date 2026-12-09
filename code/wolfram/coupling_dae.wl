(* ::Package:: *)
(* coupling_dae.wl -- PROJECT axion_composite, Stage 5B: independent checks, in the Wolfram Language, of the numbers of
   the Rust program code/rust/coupling (checks CP14 to CP17 of reports/coupling_rust.txt).

   WHY A SECOND PROGRAM.  The Rust program integrates every equation with CVODE or IDA (BDF).  This program uses other
   methods wherever it can:
     * CP14: the scalar density of a fermionic degree of freedom and its bound r/24, by exact integration;
     * CP15: the mode equations of the massive dark spinor in the radiation era solved EXACTLY by parabolic cylinder
       functions, u_A = c1 D_nu(z) + c2 D_nu(-z), z = (1 + i) tau, nu = -i kap^2/2, evaluated in 40-digit arithmetic;
       the late-time |beta|^2 from the asymptotic form of D_nu, and C1 by NIntegrate of that closed form;
     * CP16, CP17: the TOV equations by NDSolve with the BDF method, and the largest mass by FindMaximum.
   RUN: /Applications/WolframScript.app/Contents/MacOS/wolframscript -file code/wolfram/coupling_dae.wl *)

root = FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
t0 = AbsoluteTime[];
out = {"# coupling_dae.wl (Wolfram Language): Stage 5B, independent checks of the Rust program coupling: scalar density, exact gravitational production (parabolic cylinder functions), TOV star with and without the torsion term"};
npass = 0; nfail = 0;
check[id_, ok_, text_] := (If[TrueQ[ok], npass++, nfail++];
   AppendTo[out, "CHECK " <> id <> "-wl " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text]; Print[Last[out]]);
sci[x_, d_: 3] := ToString[NumberForm[N[x], {d + 1, d}, NumberFormat -> (Row[{#1, If[#3 === "", "", "e" <> #3]}] &)]];
fix[x_, d_: 6] := ToString[NumberForm[N[x], {12, d}]];

(* ------------------------------------------------------------------ CP14: scalar density *)
lead = Integrate[y/(Exp[y] + 1), {y, 0, Infinity}]/(2 Pi^2);
nsNum[r_?NumericQ] := NIntegrate[y^2 (r/Sqrt[y^2 + r^2])/(Exp[Sqrt[y^2 + r^2]] + 1), {y, 0, Infinity}, WorkingPrecision -> 30]/(2 Pi^2);
ratios = Table[nsNum[r]/(r/24), {r, {1/10, 1, 3, 10, 30}}];
check["CP14", Simplify[lead - 1/24] === 0 && AllTrue[ratios, # < 1 &] && Max[Abs[ratios - Sort[ratios, Greater]]] == 0,
  "the scalar density of one fermionic degree of freedom, (1/(2 pi^2)) Int y^2 (r/E)/(e^E + 1) dy, is r/24 to leading order in r = M/T (exact: Int y/(e^y + 1) dy/(2 pi^2) = " <> ToString[InputForm[lead]] <> "); since r/E <= r/y it never exceeds r/24: ratios " <> StringRiffle[sci[#, 4] & /@ ratios, ", "] <> " at r = 0.1, 1, 3, 10, 30, decreasing"];

(* ------------------------------------------------------------------ CP15: exact production *)
wp = 40;
pcd[nu_, z_] := ParabolicCylinderD[nu, z];
dpcd[nu_, z_] := z/2 pcd[nu, z] - pcd[nu + 1, z];          (* d/dz D_nu(z) *)
coeffs[kap_] := Module[{nu = -I kap^2/2, c1, c2},
   (* u_A(0) = 1/Sqrt[2], u_A'(0) = -i kap/Sqrt[2] (positive-frequency massless spinor at tau = 0) *)
   {c1, c2} = LinearSolve[{{pcd[nu, 0], pcd[nu, 0]}, {(1 + I) dpcd[nu, 0], -(1 + I) dpcd[nu, 0]}},
      {1/Sqrt[2], -I kap/Sqrt[2]}];
   {nu, c1, c2}];
beta2Exact[kap_, tau_] := Module[{nu, c1, c2, z = (1 + I) tau, ua, dua, ub, w},
   {nu, c1, c2} = coeffs[kap];
   ua = c1 pcd[nu, z] + c2 pcd[nu, -z];
   dua = (1 + I) (c1 dpcd[nu, z] - c2 dpcd[nu, -z]);
   ub = (I dua - tau ua)/kap;
   w = Sqrt[kap^2 + tau^2];
   N[1/2 - tau/(2 w) (Abs[ua]^2 - Abs[ub]^2) - kap/w Re[ua Conjugate[ub]], wp]];
(* late time: D_nu(-z) dominates the negative-frequency part; |beta_oo|^2 = |c2|^2 (e^(pi kap^2/4) - e^(-3 pi kap^2/4)) *)
beta2Late[kap_] := Module[{nu, c1, c2}, {nu, c1, c2} = coeffs[kap];
   N[Abs[c2]^2 (Exp[Pi kap^2/4] - Exp[-3 Pi kap^2/4]), wp]];

rust = Import[FileNameJoin[{root, "data", "coupling", "production_beta.csv"}], "CSV"];
hdr = First[rust]; rows = Rest[rust];
col[name_] := Position[hdr, name][[1, 1]];
kaps = Rationalize[#, 0] & /@ rows[[All, col["kappa"]]];
raw40 = rows[[All, col["beta2_raw_tau40"]]];
late40 = rows[[All, col["beta2_late_tau40"]]];
sel = Range[1, Length[kaps], 7];                       (* every seventh node: 8 of the 50 *)
exact40 = Table[beta2Exact[SetPrecision[kaps[[i]], wp], 40], {i, sel}];
dRaw = Max[Abs[exact40 - raw40[[sel]]]];
check["CP15a", dRaw < 10^-7,
  "exact solution of the mode equations (parabolic cylinder functions, 40 digits) at tau = 40 for 8 of the 50 nodes of Rust, kappa from " <> fix[Min[kaps[[sel]]], 4] <> " to " <> fix[Max[kaps[[sel]]], 4] <> ": |beta|^2 agrees with the raw CVODE value of Rust to " <> sci[dRaw, 1]];
lateW = Table[beta2Late[SetPrecision[kaps[[i]], wp]], {i, sel}];
dLate = Max[Abs[lateW - late40[[sel]]]];
dLate400 = Max[Abs[Table[beta2Exact[SetPrecision[kaps[[i]], wp], 400] - beta2Late[SetPrecision[kaps[[i]], wp]], {i, sel[[;; 4]]}]]];
check["CP15b", dLate < 10^-7 && dLate400 < dLate,
  "late-time limit: the asymptotic form |c2|^2 (e^(pi kap^2/4) - e^(-3 pi kap^2/4)) agrees with the exact |beta|^2 at tau = 400 to " <> sci[dLate400, 1] <> " (first 4 nodes) and with the adiabatically corrected late-time values of Rust to " <> sci[dLate, 1]];
slope = (1/2 - beta2Late[SetPrecision[10^-6, wp]])/10^-6;
large = 10^4 beta2Late[SetPrecision[10, wp]];
c1W = NIntegrate[k^2 beta2Late[k], {k, 0, 10, 40}, WorkingPrecision -> 20, PrecisionGoal -> 10, MaxRecursion -> 20] +
   1/640;  (* Int_40^oo kappa^2/(16 kappa^4) dkappa: the closed form itself overflows there; at kappa = 10 the
              integrand is already within 1.5e-4 of 1/(16 kappa^2), and the relative distance falls with kappa *)
c1R = ToExpression[StringCases[Import[FileNameJoin[{root, "reports", "coupling_rust.txt"}], "Text"],
     "dkappa = " ~~ a : NumberString ~~ " (tau = 20), " ~~ b : NumberString ~~ " (30), " ~~ c : NumberString ~~ " (40)" :> c][[1]]];
check["CP15c", Abs[slope - Sqrt[Pi/8]] < 10^-4 && Abs[large - 1/16]/(1/16) < 10^-3 && Abs[c1W - c1R]/c1R < 10^-5,
  "from the closed form: (1/2 - |beta|^2)/kappa = " <> fix[slope, 6] <> " at kappa = 1e-6 (Sqrt[pi/8] = " <> fix[Sqrt[Pi/8], 6] <> "); kappa^4 |beta|^2 = " <> fix[large, 6] <> " at kappa = 10 (1/16 = 0.0625); C1 = Int_0^oo kappa^2 |beta|^2 dkappa = " <> fix[c1W, 8] <> " with the tail beyond kappa = 40 from 1/(16 kappa^4) (Rust: " <> fix[c1R, 8] <> ", tail beyond kappa = 10; relative difference " <> sci[Abs[c1W - c1R]/c1R, 1] <> ")"];

(* ------------------------------------------------------------------ CP16, CP17: TOV by NDSolve (BDF) *)
cg = 1/Pi^2;
rhoF[x_] := cg/8 (x (1 + 2 x^2) Sqrt[1 + x^2] - ArcSinh[x]);
pF[x_] := cg/24 (x (2 x^2 - 3) Sqrt[1 + x^2] + 3 ArcSinh[x]);
nF[x_] := cg x^3/3;
nsF[x_] := cg/2 (x Sqrt[1 + x^2] - ArcSinh[x]);
uT[x_, e_] := -(3 e/16) (nF[x]^2/2 + nsF[x]^2);
pT[x_, e_] := -(3 e/16) (nF[x]^2/2 + 2 nF[x] nsF[x]/Sqrt[1 + x^2] - nsF[x]^2);
(* thermodynamic consistency of the torsion pressure: p = n du/dn - u, exactly *)
consist = Simplify[pT[x, e] - (nF[x] D[uT[x, e], x]/D[nF[x], x] - uT[x, e]), x > 0];
dpT[x_, e_] = D[pT[x, e], x];
starW[xc_?NumericQ, e_?NumericQ] := Module[{x0 = xc (1 - 10^-6), rc, pc, p0, r0, m0, rr, mm, ph, s, sol, rho, pr, dpx},
   rho[x_] := rhoF[x] + uT[x, e]; pr[x_] := pF[x] + pT[x, e];
   dpx[x_] := cg x^4/(3 Sqrt[1 + x^2]) + dpT[x, e];
   {rc, pc, p0} = {rho[xc], pr[xc], pr[x0]};
   r0 = Sqrt[(pc - p0)/((2 Pi/3) (rc + pc) (rc + 3 pc))]; m0 = 4 Pi/3 rc r0^3;
   sol = NDSolve[{
       rr'[s] == (dpx[x0 - s]/(rho[x0 - s] + pr[x0 - s])) rr[s] (rr[s] - 2 mm[s])/(mm[s] + 4 Pi rr[s]^3 pr[x0 - s]),
       mm'[s] == 4 Pi rr[s]^2 rho[x0 - s] rr'[s],
       ph'[s] == dpx[x0 - s]/(rho[x0 - s] + pr[x0 - s]),
       rr[0] == r0, mm[0] == m0, ph[0] == (pc - p0)/(rc + pc)}, {rr, mm, ph}, {s, 0, x0 (1 - 10^-7)},
     Method -> "BDF", AccuracyGoal -> 12, PrecisionGoal -> 11, MaxSteps -> 10^6];
   {mm[x0 (1 - 10^-7)], rr[x0 (1 - 10^-7)], ph[x0 (1 - 10^-7)]} /. First[sol]];
objM[t_?NumericQ, e_?NumericQ] := starW[Exp[t], e][[1]];
mmax[e_] := Module[{f, t}, f = FindMaximum[objM[t, e], {t, Log[0.8], Log[0.6], Log[1.1]},
      AccuracyGoal -> 9, PrecisionGoal -> 9]; {f[[1]], Exp[t /. f[[2]]]}];
{m0W, x0W} = mmax[0];
klein = Max[Table[Abs[starW[xc, 0][[3]] - Log[1 + xc^2]/2], {xc, {1/2, 2, 5}}]];
mR = ToExpression[StringCases[Import[FileNameJoin[{root, "reports", "coupling_rust.txt"}], "Text"],
     "the largest mass " ~~ a : NumberString ~~ " M_Pl" :> a][[1]]];
check["CP16", Abs[m0W - mR] < 10^-5 && klein < 10^-7 && consist === 0,
  "TOV star of the free degenerate gas (NDSolve, BDF; FindMaximum): the largest mass " <> fix[m0W, 6] <> " M_Pl^3/M^2 at x_c = " <> fix[x0W, 4] <> " (Rust: " <> fix[mR, 6] <> "); the surface redshift (1/2) ln(1 + x_c^2) holds to " <> sci[klein, 1] <> " at x_c = 1/2, 2, 5; the torsion pressure equals n du/dn - u exactly"];
{m1W, x1W} = mmax[1/100];
slopeW = Log[m1W/m0W]/(1/100);
check["CP17", Abs[slopeW - (-0.0241)] < 5 10^-4 && slopeW < 0,
  "torsion term with eps = 0.01: largest mass " <> fix[m1W, 6] <> ", so d ln M_max/d eps = " <> fix[slopeW, 4] <> " (Rust: -0.0241); the attraction lowers the largest mass"];

AppendTo[out, "# SUMMARY " <> ToString[npass] <> " PASS, " <> ToString[nfail] <> " FAIL; run time " <> ToString[Round[AbsoluteTime[] - t0, 0.1]] <> " s"];
Print[Last[out]];
Export[FileNameJoin[{root, "reports", "coupling_dae_wolfram.txt"}], StringRiffle[out, "\n"] <> "\n", "Text"];
