(* eft_equations.wl -- PROJECT axion_composite, Stage 3: the effective field equations of the condensed phase.

   WHAT IT CHECKS (each line of the report reads "CHECK <id> PASS|FAIL <description>")
     EF01  The Euler-Lagrange equation of
              L = Zd (D_mu Delta)^conj (D^mu Delta) - V(Delta^conj Delta) - (1/4) Z_{mu nu} Z^{mu nu},
              D_mu = d_mu + i g q Z_mu  (metric diag(1,-1,-1,-1))
           with respect to Delta^conj is  Zd D_mu D^mu Delta + Delta V'(Delta^conj Delta) = 0.
     EF02  The Euler-Lagrange equation with respect to Z_nu is
              d_mu Z^{mu nu} = i g q Zd (Delta^conj D^nu Delta - Delta (D^nu Delta)^conj).
     EF03  In the unitary gauge with a constant real condensate Delta = rho the zeugon equation becomes the Proca
           equation d_mu Z^{mu nu} + M^2 Z^nu = 0 with M^2 = 2 g^2 q^2 Zd rho^2; with Zd = 2 I_2 and the
           Pagels-Stokar constant F^2 = 4 rho^2 I_2 this is M^2 = g^2 q^2 F^2 (the Higgs mechanism of the zeugon).
     EF04  With Delta = rho e^{i phi}: Zd |d Delta|^2 = Zd (d rho)^2 + Zd rho^2 (d phi)^2; the phase term equals
           (1/2) F^2 (d phi)^2 exactly when Zd = 2 I_2, and the small oscillations of rho about a minimum rho0 of
           U(rho) have m_sigma^2 = U''(rho0)/(2 Zd) = U''(rho0)/(4 I_2).
     EF05  Axion: L_ax = (1/2) F^2 (d theta)^2 - V(theta) gives F^2 box theta + V'(theta) = 0, and about a minimum
           theta0 the mass m_a^2 = V''(theta0)/F^2.
     EF06  The parity-odd and parity-even phases of (Delta_LL, Delta_RR) have the same kinetic coefficient.
     EF07  Delta_S, Delta_P in terms of theta_ax, and the map theta = pi/2 - theta_ax between the shifted variable theta and the axion phase theta_ax.

   INPUTS: none.   OUTPUT: reports/eft_equations_wolfram.txt.
   RUN:    wolframscript -file code/wolfram/eft_equations.wl   (from any folder)
*)
Needs["VariationalMethods`"];
root = DirectoryName[DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]]];
out = {};
emit[id_, ok_, txt_] := (AppendTo[out, "CHECK " <> id <> If[TrueQ[ok], " PASS ", " FAIL "] <> txt];
   Print[Last[out]]);
lhs[e_] := First[e] /. Equal[a_, b_] :> a - b;

X = {t, x, y, z};
eta = DiagonalMatrix[{1, -1, -1, -1}];
Zf = {Z0 @@ X, Z1 @@ X, Z2 @@ X, Z3 @@ X};
(* covariant derivative: s = +1 for Delta (charge q), s = -1 for its conjugate *)
Df[f_, s_] := Table[D[f, X[[m]]] + s I g q Zf[[m]] f, {m, 4}];
del = dd @@ X; delc = dc @@ X;          (* Delta and Delta^* treated as independent fields *)
Fmn = Table[D[Zf[[n]], X[[m]]] - D[Zf[[m]], X[[n]]], {m, 4}, {n, 4}];
Fup = eta . Fmn . eta;
Lag = Zd (Df[delc, -1] . eta . Df[del, 1]) - V[delc del] - (1/4) Total[Flatten[Fmn Fup]];

(* EF01 *)
el1 = lhs[EulerEquations[Lag, dc[t, x, y, z], X]];
DDel = Sum[eta[[m, m]] (D[Df[del, 1][[m]], X[[m]]] + I g q Zf[[m]] Df[del, 1][[m]]), {m, 4}];
want1 = Zd DDel + del V'[delc del];
emit["EF01", Simplify[Expand[el1 - want1]] === 0 || Simplify[Expand[el1 + want1]] === 0,
  "Euler-Lagrange equation for Delta^*: Zd D_mu D^mu Delta + Delta V'(|Delta|^2) = 0"];

(* EF02 *)
Dup[f_, s_] := eta . Df[f, s];
ok2 = And @@ Table[
    Module[{el, divF, cur},
     el = lhs[EulerEquations[Lag, Zf[[n]], X]];
     divF = Sum[D[Fup[[m, n]], X[[m]]], {m, 4}];
     cur = I g q Zd (delc Dup[del, 1][[n]] - del Dup[delc, -1][[n]]);
     Simplify[Expand[el - (divF - cur)]] === 0 || Simplify[Expand[el + (divF - cur)]] === 0],
    {n, 4}];
emit["EF02", ok2, "Euler-Lagrange equation for Z_nu: d_mu Z^{mu nu} = i g q Zd (Delta^* D^nu Delta - Delta (D^nu Delta)^*)"];

(* EF03: unitary gauge, constant real rho *)
curU = Table[I g q Zd (delc Dup[del, 1][[n]] - del Dup[delc, -1][[n]]), {n, 4}] /. {dd -> (rho &), dc -> (rho &)};
ok3 = (Simplify[curU + 2 g^2 q^2 Zd rho^2 (eta . Zf)] === {0, 0, 0, 0}) &&
   Simplify[(2 g^2 q^2 Zd rho^2 /. Zd -> 2 I2) - g^2 q^2 (4 rho^2 I2)] === 0;
emit["EF03", ok3, "unitary gauge: current = -M^2 Z^nu, so d_mu Z^{mu nu} + M^2 Z^nu = 0, with M^2 = 2 g^2 q^2 Zd rho^2 = g^2 q^2 F^2 for Zd = 2 I_2, F^2 = 4 rho^2 I_2"];

(* EF04: polar decomposition, phase stiffness and radial mass *)
r = rr @@ X; ph = pp @@ X;
kin = Zd Sum[eta[[m, m]] D[r Exp[-I ph], X[[m]]] D[r Exp[I ph], X[[m]]], {m, 4}];
pol = Zd Sum[eta[[m, m]] (D[r, X[[m]]]^2 + r^2 D[ph, X[[m]]]^2), {m, 4}];
okA = Simplify[ExpandAll[kin - pol]] === 0;
okB = Simplify[(Zd r^2 /. Zd -> 2 I2) - (1/2) (4 r^2 I2)] === 0;
Lr = Zd Sum[eta[[m, m]] D[r, X[[m]]]^2, {m, 4}] - U[r];
elr = lhs[EulerEquations[Lr, rr[t, x, y, z], X]];
lin1 = Coefficient[Expand[Normal[Series[elr /. rr -> Function[{t, x, y, z}, rho0 + eps sf[t, x, y, z]], {eps, 0, 1}]] /. U'[rho0] -> 0], eps];
disp = Simplify[(lin1 /. sf -> Function[{t, x, y, z}, Exp[-I w t]]) / Exp[-I w t]];
wsol = w2 /. First[Solve[(disp /. w -> Sqrt[w2]) == 0, w2]];
okC = Simplify[wsol - U''[rho0]/(2 Zd)] === 0 && Simplify[(wsol /. Zd -> 2 I2) - U''[rho0]/(4 I2)] === 0;
emit["EF04", okA && okB && okC,
  "polar form: Zd|dDelta|^2 = Zd(d rho)^2 + Zd rho^2 (d phi)^2; phase term = F^2/2 (d phi)^2 iff Zd = 2 I_2; m_sigma^2 = U''/(2 Zd) = U''/(4 I_2)"];

(* EF05: axion *)
th = tt @@ X;
La = (F^2/2) Sum[eta[[m, m]] D[th, X[[m]]]^2, {m, 4}] - Va[th];
ela = lhs[EulerEquations[La, tt[t, x, y, z], X]];
boxth = Sum[eta[[m, m]] D[th, {X[[m]], 2}], {m, 4}];
okD = Simplify[ela + F^2 boxth + Va'[th]] === 0 || Simplify[ela - F^2 boxth - Va'[th]] === 0;
lina = Coefficient[Expand[Normal[Series[ela /. tt -> Function[{t, x, y, z}, th0 + eps sf[t, x, y, z]], {eps, 0, 1}]] /. Va'[th0] -> 0], eps];
dispa = Simplify[(lina /. sf -> Function[{t, x, y, z}, Exp[-I w t]]) / Exp[-I w t]];
wa = w2 /. First[Solve[(dispa /. w -> Sqrt[w2]) == 0, w2]];
emit["EF05", okD && Simplify[wa - Va''[th0]/F^2] === 0,
  "axion: F^2 box theta + V'(theta) = 0; about a minimum m_a^2 = V''(theta0)/F^2"];

(* EF06: two phase modes of Delta_LL = v e^{i thL}, Delta_RR = v e^{i thR} with thL = thp + thax, thR = thp - thax:
   Zd (|d Delta_LL|^2 + |d Delta_RR|^2) = 2 Zd v^2 ((d thp)^2 + (d thax)^2): the parity-odd phase (axion) and the
   parity-even phase (eaten by the zeugon) have the same kinetic coefficient, hence the same decay constant. *)
Clear[thp, thax, vv];
kin6 = Module[{dLL, dRR}, dLL = D[vv Exp[I (thp[s] + thax[s])], s]; dRR = D[vv Exp[I (thp[s] - thax[s])], s];
   Simplify[ComplexExpand[Zd (dLL Conjugate[dLL] + dRR Conjugate[dRR])], Element[vv, Reals]]];
emit["EF06", Simplify[kin6 - 2 Zd vv^2 (thp'[s]^2 + thax'[s]^2)] === 0,
  "Zd(|dDelta_LL|^2 + |dDelta_RR|^2) = 2 Zd v^2 ((d theta_+)^2 + (d theta_ax)^2): the axion phase and the eaten phase have equal decay constants"];

(* EF07: Delta_S = -(Delta_LL + Delta_RR) = -2 v e^{i thp} cos thax, Delta_P = Delta_LL - Delta_RR = 2 i v e^{i thp} sin thax;
   the BdG masses of K = cos(phi) Sing + i sin(phi) C are Delta^2 + m^2 -/+ 2 Delta m |sin phi|, those of the
   condensation document Delta^2 + m^2 -/+ 2 Delta m cos(theta): the two agree for theta = pi/2 - theta_ax. *)
dS = -(vv Exp[I (thp0 + thax0)] + vv Exp[I (thp0 - thax0)]); dP = vv Exp[I (thp0 + thax0)] - vv Exp[I (thp0 - thax0)];
ok7 = Simplify[ExpToTrig[dS + 2 vv Exp[I thp0] Cos[thax0]]] === 0 && Simplify[ExpToTrig[dP - 2 I vv Exp[I thp0] Sin[thax0]]] === 0 &&
   Simplify[Cos[Pi/2 - thax0] - Sin[thax0]] === 0;
emit["EF07", ok7, "Delta_S = -2 v e^{i theta_+} cos(theta_ax), Delta_P = 2 i v e^{i theta_+} sin(theta_ax); with cos(theta) = sin(theta_ax) the mass formulas agree: theta = pi/2 - theta_ax"];


np = Count[out, z_ /; StringContainsQ[z, " PASS "]]; nf = Length[out] - np;

AppendTo[out, "# SUMMARY " <> ToString[np] <> " PASS, " <> ToString[nf] <> " FAIL"];
Export[FileNameJoin[{root, "reports", "eft_equations_wolfram.txt"}],
  StringRiffle[Join[{"# eft_equations.wl (Wolfram Language " <> $Version <> ") -- Stage 3 effective field equations"}, out], "\n"] <> "\n", "Text"];
Print[Last[out]];
