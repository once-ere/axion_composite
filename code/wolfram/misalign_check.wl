(* misalign_check.wl -- PROJECT axion_composite: independent Wolfram Language check of the Rust program misalign,
   which computes why the axion works as dark matter through misalignment.  Every differential equation is integrated
   with NDSolve, Method -> {"IDA"} (the SUNDIALS IDA integrator inside the Wolfram Language); the Runge-Kutta method of
   order 4 is never used.  The equations are written here again from the physics, not copied from the Rust source.

   PHYSICS: the homogeneous axion field a_ax = F psi with potential V = (m_ax^2 F^2/4)(1 - cos 2 psi) obeys, with
   tau = m_ax t, u = psi/psi_i and k = 3/2 (radiation era) or 2 (matter era),
       u'' + (k/tau) u' + sin(2 psi_i u)/(2 psi_i) = 0,   u(0) = 1, u'(0) = 0.
   Energy density and pressure in units of m_ax^2 F^2: E_ax = psi'^2/2 + sin^2(psi)/2, P_ax = psi'^2/2 - sin^2(psi)/2.
   Running integrals (divided by psi_i^2): P' = tau^k P_ax, R' = tau^k E_ax, Q' = tau^k g(psi) with
   g = psi V'(psi)/2 - V(psi) = psi sin(2psi)/4 - sin^2(psi)/2.  Over whole half-periods between zeros z_a < z_b of psi:
   <w> = Delta P/Delta R, C = psi_i^2 Delta R/(z_b - z_a), omega = pi N/(z_b - z_a) (N half-periods),
   C_N = psi_i^2 (Delta R + Delta P)/((z_b - z_a) omega) (the number of axions per comoving volume).

   CHECKS (each prints "CHECK <id> PASS|FAIL ..." to reports/misalign_wolfram.txt)
     MW01  the series start psi = psi_i - sin(2psi_i)/(4(1+k)) tau^2 + sin(4psi_i)/(8(1+k)(12+4k)) tau^4 solves the field
           equation through order tau^2 (symbolic, any k).
     MW02  exact solutions of the linearized equation: Gamma(5/4)(tau/2)^(-1/4) J_(1/4)(tau) (k = 3/2) and sin(tau)/tau
           (k = 2) solve it with u(0) = 1, u'(0) = 0 (symbolic, and numerically to 30 digits); the first zero of
           J_(1/4) (BesselJZero) agrees with the Rust value.
     MW03  IDA at psi_i = 1e-4 equals the Bessel solution on (0, 40] (radiation era) and sin(tau)/tau (matter era).
     MW04  the first passage through the minimum, tau_1, for psi_i = 0.3, 0.5, 1, 1.3, 1.5 agrees with Rust.
     MW05  C_N/C_harm (C_harm = psi_i^2 Gamma(5/4)^2 sqrt(2)/pi) in the window tau in (550, 650] agrees with Rust for
           psi_i = 1e-4, 0.3, 0.5, 1, 1.3, 1.5; for psi_i = 1e-4 C/C_harm = 1 to 1/tau^2.
     MW06  virial identity: d/dtau [P - Q - tau^k u u'/2] = 0 on solutions (symbolic); IDA: the combination stays
           constant; <w> = Delta Q/Delta R; <w> in the last window agrees with Rust; |<w>| < 1e-9 for psi_i = 1e-4; the
           power series of g = psi sin(2psi)/4 - sin^2(psi)/2 is -psi^4/6 + 2 psi^6/45 - psi^8/210 + O(psi^10) (symbolic).
     MW07  matter era: C_N is the same in (300, 350] and (550, 650] for psi_i = 1e-4, 1, 1.5 and agrees with Rust;
           tau^2 <E_ax> = psi_i^2/2 for psi_i = 1e-4.
     MW08  relic density: T_osc and the decay constant F for Omega h^2 = 0.120 at the 121 masses of the Rust scan
           (psi_i = 0.3, 1, 1.5), with the C_N of MW05, agree with Rust; F < M_Pl for psi_i = 1; the largest F/M_Pl at
           the Lyman-alpha bound itself (not a mass of the scan) and the scanned masses above it, psi_i = 0.3, 1, 1.5.
     MW09  matter-radiation equality and the share of the axion energy at H = m_ax agree with Rust (MS07).
     MW10  self-interaction: the coefficient of a^4 in V gives lambda_4 = -4 m_ax^2/F^2 and the coefficients of a and a^3
           are 0 (symbolic: no cubic term); for slow axions a = (B e^(-i m t) + c.c.)/sqrt(2 m) the average of a^4 over
           one period is (3/2) |B|^4/m^2 (symbolic integral), so the average quartic energy (lambda_4/24) <a^4> =
           lambda_4 n^2/(16 m^2) with n = |B|^2 is negative; sigma/m_ax = m_ax/(8 pi F^4) over 2e-20 eV <= m_ax <=
           100 eV and psi_i = 0.3, 1, 1.5 stays below 1e-30 cm^2/g.
     MW11  decay kinematics: m_ax/(2M) and m_ax/(2 M_zeta) with Lambda_UV = F/F_CJT (set A) stay below 1e-15.
     MW12  the late-time form of the small-angle solution: for 50 <= tau <= 2000 the largest
           tau^(3/2) |J_(1/4)(tau) - sqrt(2/(pi tau)) cos(tau - 3 pi/8)| (BesselJ) equals the size (3/32) sqrt(2/pi) of the
           next term of the asymptotic expansion to 1 per cent; the IDA solution at psi_i = 1e-4 equals the Bessel
           solution on [40, 650] and differs from A tau^(-3/4) cos(tau - 3 pi/8), A = Gamma(5/4) 2^(1/4) sqrt(2/pi), by
           A (3/32) tau^(-7/4) at most (to 1 per cent); A^2/2 = C_harm/psi_i^2 (symbolic).
     MW13  the cited cosmological inputs: Omega_c = Omega_c h^2/h^2 and Omega_c/Omega_m; after the annihilation of
           electrons and positrons, for photons and three species of neutrinos that decouple instantly,
           g_* = 2 + (7/8) 6 (4/11)^(4/3) and g_*s = 2 + (7/8) 6 (4/11) = 43/11 (exact) against the cited 3.36 and 3.91,
           and (2 pi^2/45)(43/11) T0^3 against the cited s0; with N_eff = 3.044, g_* = 2 + (7/8) 2 N_eff (4/11)^(4/3);
           the decay constants of MW08 at the Lyman-alpha bound and the scanned masses above it, recomputed with this
           g_* below the first step of g_*, are lower, and the largest relative change agrees with Rust (MS13).
   INPUTS: reports/misalign_rust.txt, data/misalign/windows.csv, data/misalign/matter.csv, data/misalign/relic.csv
     (Rust values to compare with); data/condensate/summary.csv (set A of the condensation).
   NAMES (program -> symbols of the explanation): p -> psi_i; k -> gamma_H = 3Ht; t -> tau; u -> psi/psi_i;
     cN -> C_N; cHarm -> C_harm; tosc -> T_osc; lam4, lambda_4 -> lambda_ax; P, R, Q -> the integrals of
     tau^gamma_H P_ax, tau^gamma_H E_ax and tau^gamma_H r_vir (divided by psi_i^2).
   RUN:  wolframscript -file code/wolfram/misalign_check.wl  (from the top folder)                                   *)

root = DirectoryName[$InputFileName, 3];
out = {}; np = 0; nf = 0;
check[id_, ok_, msg_] := (If[TrueQ[ok], np++, nf++];
   AppendTo[out, "CHECK " <> id <> " " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> msg]);
note[s_] := AppendTo[out, s];
fe[x_] := ToString[ScientificForm[N[x], 6, NumberFormat -> (If[#3 == "", #1, #1 <> "e" <> #3] &)]];
relErr[a_, b_] := Abs[a - b]/Abs[b];
wall0 = AbsoluteTime[];

(* ---- cited constants (GeV units unless stated) ---- *)
MPl = 2.435*^18; hl = 0.674; rhocH2 = 1.05375*^-5; s0cm = 2891.2; T0K = 2.7255;
kB = 8.617333262*^-14; hbarc = 1.97326980*^-14; gevInG = 1.78266192*^-24; Om = 0.315; Oc = 0.120; NeffSM = 3.044;
lya = 2*^-20; sidm = 1.0;
rhocPerH2 = rhocH2 hbarc^3; s0 = s0cm hbarc^3; T0 = kB T0K;
(* g0 is the value of g_* below the first step, after the annihilation of electrons and positrons (MW13 varies it) *)
gstar[t_?NumericQ, g0_ : 3.36] := Module[{st = {{3.0*^-4, 10.75}, {0.12, 17.25}, {0.2, 61.75}, {0.6, 75.75}, {1.5, 86.25},
     {20., 96.25}, {45., 106.75}}, g = g0, gs = 3.91, prev = {g0, 3.91}, w},
   Do[w = (1 + Tanh[Log[t/s[[1]]]/0.25])/2; g += w (s[[2]] - prev[[1]]); gs += w (s[[2]] - prev[[2]]);
     prev = {s[[2]], s[[2]]}, {s, st}];
   {g, gs}];
cHarm1 = Gamma[5/4]^2 Sqrt[2]/Pi;

(* ---- Rust values ---- *)
repText = Import[FileNameJoin[{root, "reports", "misalign_rust.txt"}], "Text"];
num[s_String] := ToExpression[StringReplace[s, {"e" -> "*^"}]];
nstr = (DigitCharacter | "." | "-" | "e" | "+") ..;
grab[pat_] := num[First[StringCases[repText, pat]]];
rustJ = grab["first zero of J_(1/4): j = " ~~ x : nstr :> x];
rustTau1[ps_String] := grab["psi_i = " <> ps <> ": tau_1 = " ~~ x : nstr :> x];
csvRows[name_] := Module[{d = Import[FileNameJoin[{root, "data", "misalign", name}], "CSV"]}, {First[d], Rest[d]}];
{wHdr, wDat} = csvRows["windows.csv"]; {mHdr, mDat} = csvRows["matter.csv"]; {rHdr, rDat} = csvRows["relic.csv"];
colOf[hdr_, name_] := Position[hdr, name][[1, 1]];
rowOf[dat_, p_, j_] := First[Select[dat, Abs[#[[1]] - p] <= 1*^-12 p && Round[#[[3]]] == j &]];

(* ---- MW01: the series start ---- *)
Module[{ps, c2, c4, kk, tt, expr, ser, sol, d2, d4},
  ps = pp + c2 tt^2 + c4 tt^4;
  expr = D[ps, {tt, 2}] + kk/tt D[ps, tt] + Sin[2 ps]/2;
  ser = Series[expr, {tt, 0, 2}];
  sol = First[Solve[{SeriesCoefficient[ser, 0] == 0, SeriesCoefficient[ser, 2] == 0}, {c2, c4}]];
  d2 = Simplify[TrigExpand[(c2 /. sol) + Sin[2 pp]/(4 (1 + kk))]];
  d4 = Simplify[TrigExpand[(c4 /. sol) - Sin[4 pp]/(8 (1 + kk) (12 + 4 kk))]];
  check["MW01", d2 === 0 && d4 === 0,
   "the coefficients of tau^2 and tau^4 that make the field equation hold through order tau^2 are -sin(2psi_i)/(4(1+k)) and sin(4psi_i)/(8(1+k)(12+4k)) (symbolic differences " <>
    ToString[d2] <> ", " <> ToString[d4] <> "); k = 3/2: -sin(2psi_i)/10 and sin(4psi_i)/360"]];

(* ---- MW02: exact solutions of the linearized equation ---- *)
uB[t_] := Gamma[5/4] (t/2)^(-1/4) BesselJ[1/4, t];
Block[{t, resB, resM, serB, serM, numB, numM, jW},
  resB = FullSimplify[D[uB[t], {t, 2}] + 3/(2 t) D[uB[t], t] + uB[t], t > 0];
  resM = FullSimplify[D[Sin[t]/t, {t, 2}] + 2/t D[Sin[t]/t, t] + Sin[t]/t, t > 0];
  (* behaviour at tau = 0: the power series (it gives u(0) = 1, u'(0) = 0 and the coefficients -1/5, 1/90; -1/6, 1/120) *)
  serB = FullSimplify[FunctionExpand[Normal[Series[uB[t], {t, 0, 4}]]], t > 0];
  serM = Normal[Series[Sin[t]/t, {t, 0, 4}]];
  (* the residuals at 40-digit input precision: zero to the precision that is left after cancellation *)
  numB = Max[Table[Abs[(D[uB[t], {t, 2}] + 3/(2 t) D[uB[t], t] + uB[t]) /. t -> SetPrecision[x, 40]], {x, {7/10, 31/10, 173/10}}]];
  numM = Max[Table[Abs[(D[Sin[t]/t, {t, 2}] + 2/t D[Sin[t]/t, t] + Sin[t]/t) /. t -> SetPrecision[x, 40]], {x, {7/10, 31/10, 173/10}}]];
  jW = N[BesselJZero[1/4, 1], 20];
  check["MW02", resB === 0 && resM === 0 && Expand[serB - (1 - t^2/5 + t^4/90)] === 0 && Expand[serM - (1 - t^2/6 + t^4/120)] === 0 &&
    numB < 10^-25 && numM < 10^-25 && Abs[jW - rustJ] < 1*^-9,
   "Gamma(5/4)(tau/2)^(-1/4) J_(1/4)(tau): residual " <> ToString[resB] <> " (symbolic), " <> fe[numB] <>
    " (40-digit input), series " <> ToString[InputForm[serB]] <> " (so u(0) = 1, u'(0) = 0); sin(tau)/tau: series " <> ToString[InputForm[serM]] <> ", residual " <>
    ToString[resM] <> ", " <> fe[numM] <> "; first zero of J_(1/4) = " <> ToString[NumberForm[jW, 15]] <>
    " (Rust " <> ToString[NumberForm[rustJ, 12]] <> ")"]];

(* ---- the IDA solver ---- *)
solveField[p_?NumericQ, k_?NumericQ, tmax_] := Module[{t0 = 10^-3, a2, a4, u0, v0, sol, u, P, R, Q, t, r0},
   a2 = -Sin[2 p]/(4 (1 + k) p); a4 = Sin[4 p]/(8 (1 + k) (12 + 4 k) p);
   u0 = 1 + a2 t0^2 + a4 t0^4; v0 = 2 a2 t0 + 4 a4 t0^3; r0 = t0^(k + 1)/(k + 1) Sin[p]^2/(2 p^2);
   sol = NDSolve[{u''[t] + k/t u'[t] + Sin[2 p u[t]]/(2 p) == 0,
      P'[t] == t^k (u'[t]^2/2 - Sin[p u[t]]^2/(2 p^2)),
      R'[t] == t^k (u'[t]^2/2 + Sin[p u[t]]^2/(2 p^2)),
      Q'[t] == t^k (u[t] Sin[2 p u[t]]/(4 p) - Sin[p u[t]]^2/(2 p^2)),
      u[t0] == u0, u'[t0] == v0, P[t0] == -r0, R[t0] == r0, Q[t0] == 0}, {u, P, R, Q}, {t, t0, tmax},
     Method -> {"IDA"}, AccuracyGoal -> 13, PrecisionGoal -> 12, MaxSteps -> 10^8][[1]];
   {u /. sol, P /. sol, R /. sol, Q /. sol}];
zerosOf[u_, lo_, hi_] := Module[{ts = Range[lo, hi, 1/50], vals, idx, x},
   vals = u /@ N[ts];
   idx = Flatten[Position[Partition[vals, 2, 1], {a_, b_} /; a b < 0]];
   Table[x /. FindRoot[u[x], {x, N[ts[[i]]], N[ts[[i + 1]]]}, Method -> "Brent", AccuracyGoal -> 12, PrecisionGoal -> 12], {i, idx}]];
winW[{u_, P_, R_, Q_}, p_, lo_, hi_] := Module[{z = zerosOf[u, lo, hi], za, zb, nh, dt, dp, dr, dq, om},
   za = First[z]; zb = Last[z]; nh = Length[z] - 1; dt = zb - za;
   dp = P[zb] - P[za]; dr = R[zb] - R[za]; dq = Q[zb] - Q[za]; om = Pi nh/dt;
   <|"za" -> za, "zb" -> zb, "nh" -> nh, "w" -> dp/dr, "wq" -> dq/dr, "C" -> p^2 dr/dt, "CN" -> p^2 (dr + dp)/dt/om|>];
virialDrift[{u_, P_, R_, Q_}, k_, tmax_] := Module[{ts = Range[1/100, tmax, 1/10], d},
   d = Table[P[x] - Q[x] - x^k u[x] u'[x]/2, {x, N[ts]}]; Max[Abs[d - First[d]]]];

psis = {10.^-4, 0.3, 0.5, 1.0, 1.3, 1.5}; psiStr = {"0.0001", "0.3", "0.5", "1", "1.3", "1.5"};
sols = Association[Table[p -> solveField[p, 3/2, 650.], {p, psis}]];
solsM = Association[Table[p -> solveField[p, 2, 650.], {p, {10.^-4, 1.0, 1.5}}]];
note["# IDA solves done in " <> ToString[Round[AbsoluteTime[] - wall0, 0.1]] <> " s"];

(* ---- MW03: the small-angle limit ---- *)
Module[{uR = sols[10.^-4][[1]], uM = solsM[10.^-4][[1]], ts, dB, dM},
  ts = N[Range[1/100, 40, 1/50]];
  dB = Max[Abs[(uR /@ ts) - (uB /@ ts)]];
  dM = Max[Abs[(uM /@ ts) - (Sin[#]/# & /@ ts)]];
  check["MW03", dB < 1*^-7 && dM < 1*^-7,
   "IDA at psi_i = 1e-4, 0.01 <= tau <= 40: max |u - Gamma(5/4)(tau/2)^(-1/4) J_(1/4)(tau)| = " <> fe[dB] <>
    " (radiation era), max |u - sin(tau)/tau| = " <> fe[dM] <> " (matter era)"]];

(* ---- MW04: onset of the oscillation ---- *)
Module[{t1, dev, txt},
  t1 = Table[First[zerosOf[sols[p][[1]], 1/10, 20]], {p, psis}];
  dev = Max[Table[Abs[t1[[i]] - rustTau1[psiStr[[i]]]], {i, 2, Length[psis]}]];
  txt = StringRiffle[Table["psi_i = " <> psiStr[[i]] <> ": " <> ToString[NumberForm[t1[[i]], 8]] <> " (Rust " <>
       ToString[NumberForm[rustTau1[psiStr[[i]]], 8]] <> ")", {i, Length[psis]}], "; "];
  check["MW04", dev < 2*^-6 && relErr[t1[[1]], N[BesselJZero[1/4, 1]]] < 1*^-7 && OrderedQ[t1],
   "first zero tau_1 of psi (IDA): " <> txt <> "; largest difference " <> fe[dev] <> " (Rust prints 6 decimals); tau_1(1e-4)/j - 1 = " <>
    fe[t1[[1]]/N[BesselJZero[1/4, 1]] - 1] <> "; tau_1 grows with psi_i"]];

(* ---- MW05 and MW06: windows in the radiation era ---- *)
winsW = Association[Table[p -> {winW[sols[p], p, 300, 350], winW[sols[p], p, 550, 650]}, {p, psis}]];
cN = Association[Table[p -> winsW[p][[2]]["CN"], {p, psis}]];
Module[{rows, devN, txt, harm},
  rows = Table[{p, cN[p]/(p^2 cHarm1), rowOf[wDat, p, 2][[colOf[wHdr, "C_N_over_Charm"]]]}, {p, psis}];
  devN = Max[relErr[#[[2]], #[[3]]] & /@ rows];
  harm = relErr[winsW[10.^-4][[2]]["C"]/10.^-8, cHarm1];
  txt = StringRiffle[(ToString[#[[1]]] <> ": " <> ToString[NumberForm[#[[2]], 8]] <> " / " <> ToString[NumberForm[#[[3]], 8]]) & /@ rows, "; "];
  check["MW05", devN < 1*^-6 && harm < 1/550.^2,
   "C_N/C_harm in (550, 650], IDA / Rust CVODE: " <> txt <> "; largest relative difference " <> fe[devN] <>
    "; psi_i = 1e-4: C/C_harm - 1 = " <> fe[harm] <> " (bound 1/550^2 = " <> fe[1/550.^2] <> ")"]];
Module[{t, k, u, P, Q, ode, dD, drift, wdev, wq, small, txt, x, gser},
  gser = Normal[Series[x Sin[2 x]/4 - Sin[x]^2/2, {x, 0, 9}]];
  (* symbolic: on solutions of the field equation the combination P - Q - t^k u u'/2 does not change *)
  ode = u''[t] -> -k/t u'[t] - Sin[2 p u[t]]/(2 p);
  dD = Simplify[TrigExpand[(t^k (u'[t]^2/2 - Sin[p u[t]]^2/(2 p^2)) - t^k (u[t] Sin[2 p u[t]]/(4 p) - Sin[p u[t]]^2/(2 p^2)) -
        D[t^k u[t] u'[t]/2, t]) /. ode]];
  drift = Max[Table[virialDrift[sols[p], 3/2, 650], {p, psis}]];
  wdev = Max[Table[relErr[winsW[p][[2]]["w"], rowOf[wDat, p, 2][[colOf[wHdr, "w_avg"]]]], {p, Rest[psis]}]];
  wq = Max[Table[relErr[winsW[p][[2]]["w"], winsW[p][[2]]["wq"]], {p, Rest[psis]}]];
  small = Max[Abs[{winsW[10.^-4][[1]]["w"], winsW[10.^-4][[2]]["w"]}]];
  txt = StringRiffle[Table[ToString[p] <> ": " <> fe[winsW[p][[2]]["w"]], {p, psis}], ", "];
  check["MW06", dD === 0 && drift < 1*^-7 && wdev < 1*^-3 && wq < 1*^-3 && small < 1*^-9 &&
    Expand[gser - (-x^4/6 + 2 x^6/45 - x^8/210)] === 0,
   "d/dtau[P - Q - tau^k u u'/2] on solutions = " <> ToString[dD] <> " (symbolic); IDA drift of the combination over 0.01 <= tau <= 650: " <>
    fe[drift] <> "; <w> in (550, 650]: " <> txt <> "; relative difference from Rust " <> fe[wdev] <> ", from Delta Q/Delta R " <>
    fe[wq] <> " (psi_i >= 0.3); |<w>| for psi_i = 1e-4: " <> fe[small] <> "; series of psi sin(2psi)/4 - sin^2(psi)/2 to order 9: " <>
    ToString[InputForm[gser /. x -> Symbol["psi"]]]]];

(* ---- MW07: matter era ---- *)
Module[{rows, dev, cons, half, txt},
  rows = Table[Module[{w1 = winW[solsM[p], p, 300, 350], w2 = winW[solsM[p], p, 550, 650]},
      {p, w1["CN"], w2["CN"], rowOf[mDat, p, 1][[colOf[mHdr, "C_N"]]], w2["C"]}], {p, {10.^-4, 1.0, 1.5}}];
  cons = Max[relErr[#[[2]], #[[3]]] & /@ rows];
  dev = Max[relErr[#[[3]], #[[4]]] & /@ rows];
  half = relErr[rows[[1, 5]]/10.^-8, 1/2];
  txt = StringRiffle[(ToString[#[[1]]] <> ": " <> fe[#[[2]]] <> ", " <> fe[#[[3]]]) & /@ rows, "; "];
  check["MW07", cons < 2*^-5 && dev < 1*^-6 && half < 1/550.^2,
   "matter era, C_N in (300, 350] and (550, 650]: " <> txt <> "; largest change " <> fe[cons] <> "; difference from Rust " <>
    fe[dev] <> "; psi_i = 1e-4: tau^2 <E_ax>/psi_i^2 - 1/2 relative " <> fe[half]]];

(* ---- MW08: relic density ---- *)
tosc[ma_, g0_ : 3.36] := Module[{t = Sqrt[ma MPl]}, Do[t = Sqrt[ma MPl/Sqrt[Pi^2 gstar[t, g0][[1]]/90]], {80}]; t];
omegaW[ma_, f_, c_, g0_ : 3.36] := Module[{t = tosc[ma, g0], g, gs, h, n, s},
   {g, gs} = gstar[t, g0]; h = Sqrt[Pi^2 g/90] t^2/MPl;
   n = 2^(3/2) f^2 c h^(3/2) ma^(-1/2); s = 2 Pi^2/45 gs t^3;
   ma (n/s) s0/rhocPerH2];
fReq[ma_, c_, g0_ : 3.36] := Sqrt[Oc/omegaW[ma, 1, c, g0]];
Module[{dT, dF, fmax, iF, allowed, fpl, fplB},
  iF = {colOf[rHdr, "F_GeV_psi0.3"], colOf[rHdr, "F_GeV_psi1.0"], colOf[rHdr, "F_GeV_psi1.5"]};
  (* the allowed masses: the Lyman-alpha bound itself (not a mass of the scan) and the scanned masses above it *)
  allowed = Prepend[Select[rDat[[All, 1]], # >= lya &], lya];
  fpl = Max[Table[fReq[m 10^-9, cN[p]]/MPl, {m, allowed}, {p, {0.3, 1.0, 1.5}}]];
  fplB = fReq[lya 10^-9, cN[0.3]]/MPl;
  dT = Max[Table[relErr[tosc[r[[1]] 10^-9], r[[2]]], {r, rDat}]];
  dF = Max[Table[Max[MapThread[relErr[fReq[r[[1]] 10^-9, cN[#1]], r[[#2]]] &, {{0.3, 1.0, 1.5}, iF}]], {r, rDat}]];
  fmax = Max[Table[fReq[r[[1]] 10^-9, cN[1.0]], {r, rDat}]];
  check["MW08", dT < 1*^-10 && dF < 1*^-6 && fmax < MPl && fpl < 1 && fpl == fplB,
   "121 masses 1e-24 eV to 100 eV: T_osc agrees with Rust to " <> fe[dT] <> ", F (psi_i = 0.3, 1, 1.5, C_N from IDA) to " <> fe[dF] <>
    "; largest F for psi_i = 1: " <> fe[fmax] <> " GeV (M_Pl = 2.435e18 GeV); at the Lyman-alpha bound F = " <>
    fe[fReq[lya 10^-9, cN[1.0]]] <> " GeV (psi_i = 1); largest F/M_Pl at the bound and the " <> ToString[Length[allowed] - 1] <>
    " scanned masses above it, psi_i = 0.3, 1, 1.5: " <> fe[fpl] <> ", at the bound for psi_i = 0.3 (" <> fe[fplB] <> ")"]];

(* ---- MW09: the axion does not change the expansion ---- *)
Module[{OmR, aEq, tEq, tl, ratio, rustA, rustT, rustR},
  OmR = (Pi^2/15 T0^4 (1 + 7/8 (4/11)^(4/3) NeffSM))/(rhocPerH2 hl^2);
  aEq = OmR/Om; tEq = T0/aEq; tl = tosc[lya 10^-9];
  ratio = Max[Table[fReq[m 10^-9, cN[p]]^2 Sin[p]^2/2/(3 MPl^2),
     {m, Append[Select[rDat[[All, 1]], # >= lya &], lya]}, {p, {0.3, 1.0, 1.5}}]];
  rustA = grab["a_eq = Omega_r/Omega_m = " ~~ x : nstr :> x];
  rustT = grab["T_eq = " ~~ x : nstr ~~ " eV" :> x];
  rustR = grab["fraction F^2 E_ax(0)/(3 M_Pl^2) of the total: at most " ~~ x : nstr :> x];
  check["MW09", relErr[aEq, rustA] < 1*^-4 && relErr[tEq 10^9, rustT] < 1*^-4 && relErr[ratio, rustR] < 1*^-2 && ratio < 1*^-4 && tl/tEq > 100,
   "Omega_r = " <> fe[OmR] <> ", a_eq = " <> fe[aEq] <> " (Rust " <> fe[rustA] <> "), T_eq = " <> fe[tEq 10^9] <> " eV (Rust " <> fe[rustT] <>
    "); T_osc at the Lyman-alpha bound = " <> fe[tl 10^9] <> " eV = " <> fe[tl/tEq] <> " T_eq; largest F^2 E_ax(0)/(3 M_Pl^2) = " <>
    fe[ratio] <> " (Rust " <> fe[rustR] <> ")"]];

(* ---- MW10: self-interaction ---- *)
Block[{a, m, f, lam4, sig, smax, c1, c3, avg4, t, r, ph},
  lam4 = 24 SeriesCoefficient[(m^2 f^2/4) (1 - Cos[2 a/f]), {a, 0, 4}];
  {c1, c3} = Table[SeriesCoefficient[(m^2 f^2/4) (1 - Cos[2 a/f]), {a, 0, j}], {j, {1, 3}}];
  (* slow axions: a = (B e^(-i m t) + c.c.)/sqrt(2 m) = 2 r cos(m t - ph)/sqrt(2 m) with B = r e^(i ph) *)
  avg4 = Simplify[m/(2 Pi) Integrate[(2 r Cos[m t - ph]/Sqrt[2 m])^4, {t, 0, 2 Pi/m}], m > 0];
  sig[ma_, ff_] := (4 ma^2/ff^2)^2/(128 Pi ma^2)/ma hbarc^2/gevInG;   (* sigma/m_ax in cm^2/g *)
  smax = Max[Table[sig[r[[1]] 10^-9, fReq[r[[1]] 10^-9, cN[p]]], {r, Select[rDat, #[[1]] >= lya &]}, {p, {0.3, 1.0, 1.5}}]];
  check["MW10", Simplify[lam4 + 4 m^2/f^2] === 0 && c1 === 0 && c3 === 0 && Simplify[avg4 - 3 r^4/(2 m^2)] === 0 &&
    Simplify[lam4/24 avg4 - lam4 r^4/(16 m^2)] === 0 && smax < 1*^-30 sidm,
   "coefficients of a and a^3 in V: " <> ToString[InputForm[c1]] <> ", " <> ToString[InputForm[c3]] <> " (no cubic term); " <>
    "slow axions a = (B e^(-i m t) + c.c.)/sqrt(2 m), |B| = r: <a^4> = " <> ToString[InputForm[avg4]] <>
    " = (3/2) n^2/m^2 with n = r^2, so (lambda_4/24) <a^4> = lambda_4 n^2/(16 m^2) = " <> ToString[InputForm[Simplify[lam4/24 avg4]]] <>
    " < 0 (attractive); 24 x (coefficient of a^4 in (m_ax^2 F^2/4)(1 - cos(2a/F))) = " <> ToString[InputForm[lam4]] <>
    "; sigma/m_ax = lambda_4^2/(128 pi m_ax^3) = m_ax/(8 pi F^4): largest value for 2e-20 eV <= m_ax <= 100 eV, psi_i = 0.3, 1, 1.5: " <>
    fe[smax] <> " cm^2/g (bound 1 cm^2/g)"]];

(* ---- MW11: decay kinematics ---- *)
Module[{sum, hdr, row, col, sig0, fcjt, mz, rmax},
  sum = Import[FileNameJoin[{root, "data", "condensate", "summary.csv"}], "CSV"]; hdr = sum[[1]]; row = sum[[2]];
  col[n_] := row[[Position[hdr, n][[1, 1]]]];
  {sig0, fcjt, mz} = {col["CJT_Sigma0"], col["CJT_F"], col["CJT_Mzeta"]};
  rmax = Max[Table[Module[{ma = r[[1]] 10^-9, lam}, lam = fReq[ma, cN[1.0]]/fcjt; Max[ma/(2 sig0 lam), ma/(2 mz lam)]],
     {r, Select[rDat, #[[1]] >= lya &]}]];
  check["MW11", rmax < 1*^-15,
   "set A (Sigma(0) = " <> fe[sig0] <> ", F_CJT = " <> fe[fcjt] <> ", M_zeta = " <> fe[mz] <>
    " in units of Lambda_UV), psi_i = 1, 2e-20 eV <= m_ax <= 100 eV: largest of m_ax/(2M) and m_ax/(2 M_zeta) = " <> fe[rmax]]];

(* ---- MW12: the late-time form of the small-angle solution ---- *)
Module[{amp, hank, leadJ, leadU, late, uR = sols[10.^-4][[1]]},
  amp = Gamma[5/4] 2^(1/4) Sqrt[2/Pi]; hank = 3/32 Sqrt[2/Pi];
  leadJ = Max[Table[x^(3/2) Abs[BesselJ[1/4, x] - Sqrt[2/(Pi x)] Cos[x - 3 Pi/8]], {x, N[Range[50, 2000, 1/8]]}]];
  leadU = Max[Table[x^(7/4) Abs[uR[x] - N[amp] x^(-3/4) Cos[x - 3 Pi/8]], {x, N[Range[50, 650, 1/8]]}]];
  late = Max[Table[Abs[uR[x] - uB[x]], {x, N[Range[40, 650, 1/8]]}]];
  check["MW12", Abs[leadJ/N[hank] - 1] < 1*^-2 && Abs[leadU/N[amp 3/32] - 1] < 1*^-2 && late < 1*^-7 &&
    Simplify[amp^2/2 - cHarm1] === 0,
   "50 <= tau <= 2000: largest tau^(3/2) |J_(1/4)(tau) - sqrt(2/(pi tau)) cos(tau - 3 pi/8)| = " <> fe[leadJ] <>
    " against (3/32) sqrt(2/pi) = " <> fe[hank] <> "; IDA at psi_i = 1e-4: max |u - Gamma(5/4)(tau/2)^(-1/4) J_(1/4)(tau)| = " <>
    fe[late] <> " on [40, 650], largest tau^(7/4) |u - A tau^(-3/4) cos(tau - 3 pi/8)| = " <> fe[leadU] <> " on [50, 650] against A (3/32) = " <>
    fe[amp 3/32] <> " with A = Gamma(5/4) 2^(1/4) sqrt(2/pi) = " <> fe[amp] <> "; A^2/2 - C_harm/psi_i^2 = " <>
    ToString[Simplify[amp^2/2 - cHarm1]] <> " (symbolic)"]];

(* ---- MW13: the cited cosmological inputs ---- *)
Module[{omc, frac, g3, gs3, gN, s0c, allowed, rows, dmax, atM, dHi, fmx, lower, rustD, rustF},
  omc = Oc/hl^2; frac = omc/Om;
  g3 = 2 + 7/8 6 (4/11)^(4/3); gs3 = 2 + 7/8 6 4/11;   (* gs3 is the exact fraction 43/11 *)
  gN = 2 + 7/8 2 NeffSM (4/11)^(4/3);
  s0c = 2 Pi^2/45 gs3 T0^3/hbarc^3;   (* cm^-3 *)
  allowed = Prepend[Select[rDat[[All, 1]], # >= lya &], lya];
  rows = Flatten[Table[Module[{f0 = fReq[m 10^-9, cN[p]], f1 = fReq[m 10^-9, cN[p], gN]}, {relErr[f1, f0], m, f1 <= f0, f1/MPl}],
     {m, allowed}, {p, {0.3, 1.0, 1.5}}], 1];
  dmax = Max[rows[[All, 1]]]; atM = First[MaximalBy[rows, First]][[2]];
  dHi = Max[Select[rows, #[[2]] >= 1*^-15 &][[All, 1]]];
  fmx = Max[rows[[All, 4]]]; lower = And @@ rows[[All, 3]];
  rustD = grab["are lower (true) by at most " ~~ x : nstr :> x];
  rustF = grab["and the largest F/M_Pl " ~~ x : nstr :> x];
  check["MW13", frac > 0.8 && Abs[N[g3] - 3.36] < 5*^-3 && gs3 === 43/11 && relErr[s0c, s0cm] < 1*^-4 && lower &&
    dmax < 3*^-3 && relErr[dmax, rustD] < 1*^-3 && relErr[fmx, rustF] < 1*^-4,
   "Omega_c = " <> fe[omc] <> " = " <> fe[frac] <> " Omega_m; g_* = 2 + (7/8) 6 (4/11)^(4/3) = " <> fe[g3] <>
    " (cited 3.36), g_*s = 2 + (7/8) 6 (4/11) = " <> ToString[InputForm[gs3]] <> " = " <> fe[gs3] <>
    " (cited 3.91), (2 pi^2/45)(43/11) T0^3 = " <> fe[s0c] <> " cm^-3 (cited s0 = 2891.2); with N_eff = 3.044: g_* = " <>
    fe[gN] <> "; with it below the first step the decay constants at the Lyman-alpha bound and the " <>
    ToString[Length[allowed] - 1] <> " scanned masses above it (psi_i = 0.3, 1, 1.5, C_N from IDA) are lower (" <>
    ToString[lower] <> ") by at most " <> fe[dmax] <> " (at m_ax = " <> fe[atM] <> " eV; Rust " <> fe[rustD] <>
    "), at most " <> fe[dHi] <> " for m_ax >= 1e-15 eV; largest F/M_Pl " <> fe[fmx] <> " (Rust " <> fe[rustF] <> ")"]];

note["# SUMMARY " <> ToString[np] <> " PASS, " <> ToString[nf] <> " FAIL; runtime " <> ToString[Round[AbsoluteTime[] - wall0, 0.1]] <> " s"];
Export[FileNameJoin[{root, "reports", "misalign_wolfram.txt"}],
  StringRiffle[Prepend[out, "# misalign_check.wl (Wolfram Language, NDSolve IDA) -- cross-check of the misalignment program"], "\n"], "Text"];
Print[StringRiffle[out, "\n"]];
