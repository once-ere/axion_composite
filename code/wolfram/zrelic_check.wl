(* zrelic_check.wl -- PROJECT axion_composite, revision 8 of Stage 4 (dark matter): Wolfram Language check of the
   relic densities of the quasi-particles and of the stable zeugon in the scenario of a dark sector that was once hot.  It is the third language, after the Rust program
   zrelic and the Python check zrelic_check.py, and the second one (after Rust) that integrates the Boltzmann
   equations.  Every differential equation is integrated with NDSolve, Method -> {"IDA"} (the SUNDIALS IDA integrator
   inside the Wolfram Language); the Runge-Kutta method of order 4 is never used.

   WHAT THIS PROGRAM DOES DIFFERENTLY FROM THE OTHER TWO
     * The effective Lagrangian of the condensed phase is DERIVED here by symbolic algebra from the two pair fields and
       the mass term of the quasi-particle; the other two programs start from it.
     * The amplitudes are BUILT from vertex factors read off that Lagrangian (i times the coupling; a derivative gives
       -i p for an incoming and +i k for an outgoing momentum) and from the propagators i/(q^2 - m^2) and
       i (q/ + M)/(q^2 - M^2), instead of being typed in as finished formulas.
     * Threshold cross-sections, widths and the high-energy limits of the equivalence theorem are obtained in closed
       form (symbolic algebra and series in 1/sqrt(s)).
     * The Ward identity of the conversion amplitude is verified at 50 significant digits.
     * Angular integrals by adaptive Gauss-Kronrod quadrature (NIntegrate) with break points towards the u-channel
       peak; thermal averages by adaptive NIntegrate in y = sqrt(z) (the momentum grows like sqrt(z) at the
       threshold; z = y^2 makes the integrand smooth); e^x K_n(x) from the built-in BesselK below x = 500 and from
       the asymptotic series above.
     * The coupled Boltzmann equations as a differential-algebraic system in N = ln a, integrated with IDA: unknowns
       ln Y_q, ln Y_z, ln T and ln T_d; the two algebraic equations are the separate conservation of the Standard-Model
       and the dark entropies (the Rust program uses x = M/T_d as the variable and fixed-point iteration for T).
     * The Sommerfeld factors from the zero-energy radial equation integrated with IDA.

   THE MODEL (every mass in units of the quasi-particle mass M = Delta of the HS vacuum of set A; metric (+,-,-,-)).
     Two pair fields of zeugon charge 1, Phi_L = ((v + h_L)/sqrt2) exp[i (G + a)/F] and
     Phi_R = ((v + h_R)/sqrt2) exp[i (G - a)/F], covariant derivative D = d - i g Z, kinetic terms |D Phi_L|^2 +
     |D Phi_R|^2, F = sqrt2 v, M_z = g F; sigma = (h_L + h_R)/sqrt2 and chi = (h_L - h_R)/sqrt2 are the amplitude
     modes (masses m_s = m_c), a the axion, G the phase eaten by the zeugon Z.  The quasi-particle
     Psi = (mho1_L, conjugate of mho2_L) carries the zeugon charges diag(2, 2, 1, 1) = QV - QA gamma5 (chiral
     representation, gamma5 = diag(-1, -1, 1, 1)), with the coupling g Psibar gamma^mu (QV - QA gamma5) Psi Z_mu and the
     mass term -M Psibar exp[i (G + a) gamma5/F] Psi (1 + h_L/v), M = y F.
     Expanded (checked in ZR01-wl): in unitary gauge (G = 0)
         (1/F) sigma (da)^2 + (M_z^2/F) sigma Z.Z - (2 M_z/F) chi Z.da,
     without the gauge field (Z = 0)
         (1/F) sigma (dG)^2 + (1/F) sigma (da)^2 + (2/F) chi dG.da,
     and for the quasi-particle  -i y (G + a) Psibar gamma5 Psi - y (sigma + chi) Psibar Psi + (y/F) G a Psibar Psi
     + ..., the last term being the contact vertex of the second order of the exponential.
   THE PROCESSES.  zeta zeta -> a a (sigma in the s-channel, chi in the t- and u-channels) and the conversion
     zeta Psi -> Psi a on the relic quasi-particles (Psi in the s- and u-channels, chi in the t-channel).  The
     propagator of sigma carries its one-loop width, Im Pi(s) = (s^2/(32 pi F^2)) [1 + sqrt(1 - 4r)(1 - 4r + 12 r^2)
     theta(1 - 4r)], r = M_z^2/s, because the pole of sigma lies inside the physical region of zeta zeta -> a a.
     W(s) = sigma(s) p(s):  zeta zeta: W = (p_f/(64 pi^2 s)) 2 pi Int dcos (Sum|M|^2/9)(1/2), p_f = sqrt(s)/2;
                            zeta Psi:  W = (p_f/(64 pi^2 s)) 2 pi Int dcos (Sum|M|^2/6),   p_f = (s - M^2)/(2 sqrt(s)).
     Polarization sums -g^{mu nu} + p^mu p^nu/M_z^2 (covariant); spin sums by traces Tr[(p3/ + M) X (p2/ + M) Xbar].
     Thermal average (Maxwell-Boltzmann statistics, Moller velocity), sqrt(s) = m1 + m2 + z T, k_n(x) = e^x K_n(x):
         <sigma v> = [1/(m1^2 m2^2 k2(m1/T) k2(m2/T))] Int_0^oo dz e^-z s W(s) p(s) k1(sqrt(s)/T).
   THE BOLTZMANN SYSTEM in N = ln a, with Y = n/s (s the Standard-Model entropy density), x = M/T_d, R = Y_z/Y_z,eq,
   Q_zz = Y_q^2 - Y_q,eq^2 R^2, Q_za = Y_q^2 - Y_q,eq^2 R (Psi Psibar <-> zeta zeta and <-> zeta a, the axions in
   equilibrium, the inverse rates by detailed balance), b the fraction of the annihilations into two zeugons:
         d ln Y_q/dN = -(s <sigma v>_q/H) [b Q_zz + (1 - b) Q_za]/Y_q,
         d ln Y_z/dN = -(s <sigma v>_zz/H) (Y_z - Y_z,eq^2/Y_z) - (s <sigma v>_c/H) 4 Y_q (1 - Y_z,eq/Y_z)
                       + 2 (s <sigma v>_q/H) [2 b Q_zz + (1 - b) Q_za]/Y_z,
         ln[g_s(T) T^3] = C1 - 3N,   ln[g_ds(x) T_d^3] = C2 - 3N,
     Y_q the yield of ONE of the four two-state quasi-particle species (each annihilates only with its own
     antiparticle; two particle-antiparticle pairs of species, two zeugons per annihilation into zeta zeta, one into
     zeta a), <sigma v>_q = c_ann/M^2 with the threshold value c_ann of the tree-level annihilation (closed forms of
     ZR15-wl), Y_z the yield of the zeugon (3 states, its own antiparticle).  Without the zeugons made by annihilation
     (switch src = 0) the two equations reduce to d ln Y_q/dN = -(s <sigma v>_q/H) (Y_q - Y_q,eq^2/Y_q) and to the
     first two terms of the second; Y_eq = g/(2 pi^2) m^2 T_d K2(m/T_d)/s; H^2 = (pi^2/90)(g_* T^4 + g_drho T_d^4)/M_Pl^2; the dark
     sector is an ideal gas of 8 fermionic states of mass M, the zeugon, two amplitude modes and the axion; the ratio
     of the dark to the Standard-Model entropy is 9 xi_h^3/106.75 (xi_h = T_d/T at the hot epoch).  Start at x = 3 in
     equilibrium; segment 1 to x = 200 with the equilibrium terms, segment 2 to x = 1e5 without them (there
     Y_eq/Y < 1e-20 and the terms would underflow).  Omega_q h^2 = 4 M Y_q s0/rho_c, Omega_z h^2 = M_z Y_z s0/rho_c.

   NAMES (program -> symbols of the dark-matter document, Section 7).  As in the Rust program, the program writes
     D = d - i g Z and the document D = d + i g_zeta Z (the same operator), so the program's Z is the NEGATIVE of the
     document's zeugon field, and every coupling with an odd number of zeugon fields has the opposite sign in the
     document; the axion a and the eaten phase G are the same fields in both, so the Ward identity of ZR03-wl, with
     the factor -i per longitudinal zeugon here, has the factor +i for the zeugon field of the document.
     M -> M (the quasi-particle mass); M_z -> M_zeta; m_s -> m_sigma; m_c -> m_rel; g -> g_zeta (g in Y_eq is the
     number of internal states g); y -> y_qp; v -> F/sqrt2; Z -> -Z_mu; a -> a_ax (a in N = ln a is the scale
     factor); G -> G_eat (the eaten phase); h_L, h_R -> sqrt2 times the changes of the moduli of Phi_L, Phi_R;
     sigma -> s_amp; chi -> s_rel; Psi, Psibar -> Psi_qp, Psibar_qp; gamma5 -> gamma^ch;
     QV - QA gamma5 -> 3/2 - (1/2) gamma^ch; s, t, u in the amplitudes, in W(s) and in Pi(s) -> the Mandelstam
     variables s-hat, t-hat, u-hat (s in Y = n/s and in s <sigma v> is the entropy density s); r -> M_zeta^2/s-hat in
     Im Pi(s), and r_zeta = M_zeta^2/m_sigma^2 in the widths; Gamma(chi -> zeta a) -> Gamma_rel; Y_q, Y_z, Y_eq -> Y_qp, Y_zeta and their equilibrium
     values; x -> M/T_d; Omega_q, Omega_z -> the relic density of the quasi-particles and Omega_zeta; s0, rho_c ->
     s_0 and rho_crit; K2 -> K_2; k_n(x) -> e^x K_n(x); Sommerfeld: kappa -> b_Som (not kappa_4f of the condensation
     programs); S -> S_Som; rho -> m_sigma r, the scaled distance (not an energy density).

   CHECKS (lines "CHECK <id> PASS|FAIL ..." in reports/zrelic_wolfram.txt)
     ZR01-wl  derivation of the effective Lagrangian (quadratic and cubic parts, unitary gauge, theory without the gauge
              field), the charges QV = 3/2 and QA = 1/2, gauge invariance of the mass term exactly when G -> G + F alpha
              (2 QA = 1), the contact vertex (y/F) G a Psibar Psi and the Yukawa coupling y (sigma + chi); Clifford
              algebra; e^x K_n(x) against 40-digit values.
     ZR02-wl  zeta zeta -> a a from the vertex factors: angle-independent polarization sum at threshold equal to
              16 M_z^4/F^4 (3A^2 + 2AB + B^2) exactly; threshold sigma v = M_z^2 (3A^2 + 2AB + B^2)/(36 pi F^4) and
              s-channel alone M_z^6/(3 pi F^4 (m_s^2 - 4 M_z^2)^2) exactly, numerically against Rust; limits at
              sqrt(s) -> oo by series: M_LL -> (m_s^2 + 2 m_c^2)/F^2, the Goldstone amplitude on light-like momenta
              -> -(m_s^2 + 2 m_c^2)/F^2, and M_LL + M_GG -> 4 M_z^2/F^2 on the massive momenta.
     ZR03-wl  zeta Psi -> Psi a from the vertex factors: Ward identity p1_mu M^mu = -i M_z M_G between on-shell spinors
              at 50 digits, for the quasi-particle and its antiparticle, with the contact vertex (and its failure
              without it); CP (equal summed |M|^2); isotropy and value of the threshold sigma v against Rust; the
              compiled fast functions used below equal the vertex construction.
     ZR04-wl  thermal averages: direct (angular and thermal integrals nested, no table) at seven temperatures for the
              three Rust tables (pairs, pairs with the s-channel alone, conversion); the tables of W(q) used for the
              Boltzmann equations against direct values between their nodes; the Wolfram tables of M^2 <sigma v>(x)
              against all 1441 rows of the Rust tables.
     ZR05-wl  quasi-particle relic Omega_q h^2 = 0.120 at the five Rust masses (xi_h = 1, 0.8691, 0.7, 0.5, 0.3), with
              and without the conversion and in the full system, against Rust.
     ZR06-wl  zeugon relic from the annihilation of zeugons alone (no conversion, no zeugons made by annihilation) at
              the five masses (benchmark xi_h = 0.5, M = 3.22690e4 GeV), against Rust.
     ZR07-wl  zeugon relic WITH the conversion (no zeugons made by annihilation) and in the FULL system (conversion and
              the zeugons made by annihilation) at the five masses, against Rust; the trajectories ln Y_q(x), ln Y_z(x)
              at the benchmark against the Rust trajectories; the bookkeeping of the new terms in exact algebra: with
              the removal of zeugons switched off, 4 Y_q' + Y_z' = 0 if every annihilation gives two zeugons and
              2 Y_q' + Y_z' = 0 if it gives one.
     ZR08-wl  the conversion factors at which the zeugons of the full system make 100, 10 and 1 per cent of the
              observed density (Rust) give these fractions here.
     ZR09-wl  two-component dark matter: at the five Rust masses of the full system, without the zeugons made by
              annihilation and without the conversion, quasi-particles and zeugons together give Omega h^2 = 0.120;
              IDA bookkeeping.
     ZR10-wl  widths of the amplitude mode from covariant polarization sums in closed form; numbers in units of the
              cutoff against Rust; the unitarity bound 4 pi/(k^2 M) on the self-scattering of the quasi-particles at
              1000 km/s.
     ZR11-wl  Sommerfeld factors at zero velocity from the zero-energy radial equation (IDA) against Rust; the
              weak-coupling coefficient 1 + 2 ln 2.
     ZR12-wl  the couplings g, alpha_zeta, y and y^2/(4 pi) of the vacuum against the values printed by Rust.
     ZR13-wl  what the two-component solution implies, recomputed here: the cutoffs Lambda_UV = M/Delta; the observed
              dark-energy density and the overshoot |c_vac| Lambda_UV^4/rho_DE of the vacuum energy of the dark sector;
              the bounds on xi_h from the ACT DR6 values of N_eff (Solve on the quartic) and, with IDA, the relic at the
              Rust masses there (two-component and quasi-particles alone); the zeugon mass, the decay constant, the
              unitarity bounds on the scattering of two quasi-particles, of two zeugons and of a zeugon on a
              quasi-particle and the Born transfer cross-section of zeugon exchange between the vector charges
              (alpha_V = alpha_zeta QV^2) at the two-component benchmark;
              with IDA, the relic at the Rust mass obtained with the zero-velocity Sommerfeld factors on both rates
              (factors compared with ZR11-wl); from the IDA relics of ZR09-wl, the share of the dark entropy that the
              relic quasi-particles and zeugons keep when the microwave background is released (bound: the
              Sackur-Tetrode entropy of a non-relativistic gas at the dark temperature), against Rust.
     ZR14-wl  width of the relative amplitude mode, chi -> zeta a, from the covariant polarization sum in closed form,
              (m^2 - M_z^2)^3/(16 pi F^2 m^3) = 2 Gamma(sigma -> a a)(1 - M_z^2/m^2)^3; its limit for a massless
              zeugon equals the width computed from the eaten phase; the numbers against Rust.
     ZR15-wl  annihilation of a quasi-particle and its antiparticle at rest, Psi Psibar -> zeta zeta and -> zeta a, in
              closed form (symbolic traces): the s-channel amplitude modes drop out at threshold; the two-photon limit
              pi alpha^2/M^2; Psi Psibar -> a a is zero at threshold, with the pseudoscalar coupling and its contact
              vertex and with the derivative coupling; sigma v in the vacuum of set A against the closed forms used
              by the Boltzmann equations and against Rust, the fractions of the two channels and the zeugons per
              annihilation against Rust; with IDA, the relic of the quasi-particles alone at the Rust masses obtained
              with this cross-section and with the estimate pi (2 alpha_zeta)^2/M^2.
   CITED INPUTS: the asymptotic series of K_n (Abramowitz & Stegun, Handbook of Mathematical Functions, 1964, 9.7.2);
     Dirac matrices in the chiral representation (Peskin & Schroeder, An Introduction to Quantum Field Theory, 1995,
     Section 3.2); thermal average (Gondolo & Gelmini, Nucl. Phys. B 360 (1991) 145); reduced Planck mass
     2.435e18 GeV, s0 = 2891.2 cm^-3, rho_c/h^2 = 1.05375e-5 GeV cm^-3, hbar c = 1.97326980e-14 GeV cm,
     1 GeV = 1.78266192e-24 g, c = 299792.458 km/s, T0 = 2.7255 K (Review of Particle Physics, PDG 2024,
     Astrophysical constants); h = 0.674, Omega_m = 0.315 (Planck 2018 VI, A&A 641 A6); k_B = 8.617333262e-5 eV/K
     (exact in the SI); Standard Model N_eff = 3.044 (Bennett et al., JCAP 04 (2021) 073); N_eff = 2.86 +- 0.13, and
     2.89 +- 0.11 with BBN data (Calabrese et al., ACT DR6 extended models, arXiv:2503.14454); redshift of last
     scattering z_* = 1089.9 (Planck 2018 VI, Table 2); Born transfer
     cross-section of a Yukawa potential (Feng, Kaplinghat & Yu, Phys. Rev. Lett. 104 (2010) 151301); the
     Standard-Model g and g_s as cited plateaus joined by tanh steps (the model of the Stage 4 freeze-out).
   INPUTS FROM THE PROJECT: data/condensate/summary.csv (HS vacuum and CJT condensation energy of set A);
     reports/zrelic_rust.txt and the tables data/zrelic/*.csv of the Rust program (compared here).
   OUTPUT: reports/zrelic_wolfram.txt; figures/dmde/fig_zeugon_yields.pdf.
   RUN:  wolframscript -file code/wolfram/zrelic_check.wl   (from any folder)                                       *)

root = DirectoryName[$InputFileName, 3];
tStart = AbsoluteTime[];
lap[what_] := Print["[time] " <> what <> " done at " <> ToString[Round[AbsoluteTime[] - tStart, 0.1]] <> " s"];
out = {"# zrelic_check.wl (Wolfram Language, NDSolve IDA) -- revision 8 of Stage 4: relic densities of the quasi-particles and of the stable zeugon"};
np = 0; nf = 0;
check[id_, ok_, msg_] := (If[TrueQ[ok], np++, nf++];
   AppendTo[out, "CHECK " <> id <> " " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> msg]);
note[s_] := AppendTo[out, s];
(* a number with d significant digits (trailing zeros kept) in the form 1.234e-5 *)
fe[x_, d_: 6] := Module[{v = N[x], e, m},
   If[v == 0, Return["0", Module]];
   e = Floor[Log10[Abs[v]]]; m = v/10.^e;
   If[Abs[Round[m, 10.^(1 - d)]] >= 10, e++; m = v/10.^e];
   ToString[NumberForm[m, {d, d - 1}]] <> "e" <> ToString[e]];
(* upper bound of |x| for a number of fixed precision: a zero that carries only an accuracy is bounded by
   10^-accuracy *)
ub[x_] := If[TrueQ[x == 0], 10.^-Accuracy[x], N[Abs[x]]];
fl[l_, d_: 6] := StringRiffle[fe[#, d] & /@ l, ", "];
tf[b_] := If[TrueQ[b], "True", "False"];

(* ---------------------------------------------------------------------------------------------- inputs *)
toNum[x_String] := ToExpression[StringReplace[x, {"e" -> "*^", "E" -> "*^"}]];
toNum[x_] := x;
sum = Import[FileNameJoin[{root, "data", "condensate", "summary.csv"}], "CSV"];
hdr = sum[[1]]; rowA = toNum /@ sum[[2]]; col[nm_] := rowA[[Position[hdr, nm][[1, 1]]]];
{delta, fL, mzL, msL} = col /@ {"HS_Delta", "HS_F", "HS_Mzeta", "HS_msigma"};
repText = Import[FileNameJoin[{root, "reports", "zrelic_rust.txt"}], "Text"];
nstr = (DigitCharacter | "." | "-" | "e" | "+") ..;
grab[pat_] := toNum[First[StringCases[repText, pat]]];
rdCSV[f_] := Map[toNum, Rest[Import[FileNameJoin[{root, "data", "zrelic", f}], "CSV"]], {2}];

(* parameters in units of M (machine precision) *)
mQ = 1.; mZ = mzL/delta; fF = fL/delta; mS = msL/delta; mC = mS; gZ = mZ/fF; yY = mQ/fF; qV = 3/2; qA = 1/2;
note["# HS vacuum of set A in units of M = Delta: M_z = " <> fe[mZ] <> ", F = " <> fe[fF] <> ", m_sigma = m_chi = " <>
   fe[mS, 9] <> ", g = M_z/F = " <> fe[gZ] <> ", y = M/F = " <> fe[yY]];

(* ---------------------------------------------------------------------------------------------- Dirac algebra *)
id4 = IdentityMatrix[4]; z2 = ConstantArray[0, {2, 2}];
gm0 = ArrayFlatten[{{z2, IdentityMatrix[2]}, {IdentityMatrix[2], z2}}];
gmi[k_] := ArrayFlatten[{{z2, PauliMatrix[k]}, {-PauliMatrix[k], z2}}];
gms = {gm0, gmi[1], gmi[2], gmi[3]};
gm5 = I gm0 . gmi[1] . gmi[2] . gmi[3];
eta = DiagonalMatrix[{1, -1, -1, -1}];
mdot[a_, b_] := a . eta . b;
slash[p_] := p[[1]] gm0 - p[[2]] gmi[1] - p[[3]] gmi[2] - p[[4]] gmi[3];
projV[p_, mz_] := -eta + Outer[Times, p, p]/mz^2;     (* Sum over polarizations of e^mu e^nu*, upper indices *)
cliffOK = (And @@ Flatten[Table[gms[[i]] . gms[[j]] + gms[[j]] . gms[[i]] == 2 eta[[i, j]] id4, {i, 4}, {j, 4}]]) &&
   (And @@ Table[gm5 . gms[[i]] + gms[[i]] . gm5 == 0 id4, {i, 4}]) && gm5 . gm5 == id4 &&
   gm5 == DiagonalMatrix[{-1, -1, 1, 1}];

(* scaled Bessel functions k_n(x) = e^x K_n(x) *)
kAsym[nn_, x_] := Sqrt[Pi/(2 x)] Sum[Product[4 nn^2 - (2 j - 1)^2, {j, 1, kk}]/(kk! (8 x)^kk), {kk, 0, 16}];
kSc[nn_, x_?NumericQ] := If[x < 500, Exp[x] BesselK[nn, x], kAsym[nn, x]];
kDev = Max[Table[Abs[kSc[nn, x]/N[Exp[SetPrecision[x, 40]] BesselK[nn, SetPrecision[x, 40]], 20] - 1],
    {nn, 1, 2}, {x, {0.3, 1., 3., 10., 100., 499., 501., 1000., 1.*^4, 1.*^5}}]];

(* ================================================================== ZR01-wl  the effective Lagrangian *)
cvec[nm_] := Table[Symbol[nm <> ToString[i]], {i, 0, 3}];
{dsg, dch, dax, dgo, zv} = cvec /@ {"dsg", "dch", "dax", "dgo", "zv"};
hL = (sg + ch)/Sqrt[2]; hR = (sg - ch)/Sqrt[2]; dhL = (dsg + dch)/Sqrt[2]; dhR = (dsg - dch)/Sqrt[2];
(* D Phi times the inverse of its phase factor (the factor drops out of |D Phi|^2) *)
dPhiL = dhL/Sqrt[2] + I (vv + hL)/Sqrt[2] ((dgo + dax)/ff - gg zv);
dPhiR = dhR/Sqrt[2] + I (vv + hR)/Sqrt[2] ((dgo - dax)/ff - gg zv);
lagB = Expand[ComplexExpand[Conjugate[dPhiL] . eta . dPhiL + Conjugate[dPhiR] . eta . dPhiR] /. {vv -> ff/Sqrt[2], gg -> mz/ff}];
scl = Join[{sg -> ep sg, ch -> ep ch}, Thread[dsg -> ep dsg], Thread[dch -> ep dch], Thread[dax -> ep dax],
   Thread[dgo -> ep dgo], Thread[zv -> ep zv]];
lagE = Expand[lagB /. scl];
bv = dgo - mz zv;    (* F B with B = dG/F - g Z *)
tg2 = (mdot[dsg, dsg] + mdot[dch, dch] + mdot[dax, dax] + mdot[bv, bv])/2;
tg3 = sg (mdot[bv, bv] + mdot[dax, dax])/ff + 2 ch mdot[bv, dax]/ff;
okL = Expand[Coefficient[lagE, ep, 0]] === 0 && Expand[Coefficient[lagE, ep, 1]] === 0 &&
   Expand[Coefficient[lagE, ep, 2] - tg2] === 0 && Expand[Coefficient[lagE, ep, 3] - tg3] === 0;
okUni = Expand[(tg3 /. Thread[dgo -> 0]) - (sg mdot[dax, dax]/ff + mz^2 sg mdot[zv, zv]/ff - 2 mz ch mdot[zv, dax]/ff)] === 0 &&
   Expand[(tg2 /. Thread[dgo -> 0]) - (mdot[dsg, dsg] + mdot[dch, dch] + mdot[dax, dax] + mz^2 mdot[zv, zv])/2] === 0;
okGol = Expand[(tg3 /. Thread[zv -> 0]) - (sg mdot[dgo, dgo]/ff + sg mdot[dax, dax]/ff + 2 ch mdot[dgo, dax]/ff)] === 0;
(* the quasi-particle *)
qsol = Solve[Thread[Flatten[DiagonalMatrix[{2, 2, 1, 1}] - (qvs id4 - qas gm5)] == 0], {qvs, qas}];
okQ = qsol === {{qvs -> 3/2, qas -> 1/2}};
qmS = DiagonalMatrix[{2, 2, 1, 1}];
gaugeT[cc_] := Simplify[gm0 . MatrixExp[-I al qmS] . gm0 . MatrixExp[I (th + cc al) gm5] . MatrixExp[I al qmS] -
     MatrixExp[I th gm5]];
zero44 = ConstantArray[0, {4, 4}];
okGauge = gaugeT[1] === zero44 && gaugeT[0] =!= zero44 && gaugeT[2] =!= zero44;
okSer = Simplify[Normal[Series[MatrixExp[I th gm5], {th, 0, 2}]] - (id4 + I th gm5 - th^2/2 id4)] === zero44;
massPart[k_] := Expand[-(yy ff) th^k/k! /. th -> (gfd + afd)/ff];   (* order k of -M exp(i theta gamma5), with I^k gamma5^k *)
okContact = Coefficient[massPart[2] (I)^2, gfd afd] === yy/ff;       (* (y/F) G a Psibar Psi *)
okPseudo = Coefficient[massPart[1] I, afd] === -I yy;               (* -i y a Psibar gamma5 Psi *)
okYuk = Coefficient[Expand[-(yy ff) (1 + hL/vv) /. vv -> ff/Sqrt[2]], sg] === -yy;   (* -y (sigma + chi) Psibar Psi *)
check["ZR01-wl", cliffOK && kDev < 1*^-13 && okL && okUni && okGol && okQ && okGauge && okSer && okContact && okPseudo && okYuk,
  "effective Lagrangian derived symbolically from |D Phi_L|^2 + |D Phi_R|^2 (F = sqrt2 v, M_z = g F): no constant or " <>
   "linear term, quadratic part (1/2)[(dsigma)^2 + (dchi)^2 + (da)^2 + (dG - M_z Z)^2], cubic part (1/F) sigma [(dG - " <>
   "M_z Z)^2 + (da)^2] + (2/F) chi (dG - M_z Z).da: " <> tf[okL] <> "; unitary gauge (1/F) sigma (da)^2 + (M_z^2/F) " <>
   "sigma Z.Z - (2 M_z/F) chi Z.da with the zeugon mass term (1/2) M_z^2 Z.Z: " <> tf[okUni] <> "; without the gauge " <>
   "field (1/F) sigma (dG)^2 + (1/F) sigma (da)^2 + (2/F) chi dG.da: " <> tf[okGol] <> "; zeugon charges diag(2,2,1,1) = " <>
   "QV - QA gamma5 gives QV = 3/2, QA = 1/2: " <> tf[okQ] <> "; the mass term -M Psibar exp[i (G + a) gamma5/F] Psi is " <>
   "invariant under Psi -> exp(i alpha Q) Psi exactly when G -> G + F alpha (shift coefficient 2 QA = 1; 0 and 2 fail): " <>
   tf[okGauge] <> "; its first and second orders give -i y a Psibar gamma5 Psi and the contact vertex (y/F) G a Psibar Psi, " <>
   "and M (1 + h_L/v) gives -y (sigma + chi) Psibar Psi: " <> tf[okSer && okContact && okPseudo && okYuk] <>
   "; Clifford algebra and gamma5 = diag(-1,-1,1,1): " <> tf[cliffOK] <> "; e^x K_n(x) (built-in below 500, asymptotic " <>
   "series above) against 40-digit values for n = 1, 2 and x = 0.3 to 1e5: " <> fe[kDev, 2]];
lap["ZR01"];

(* ================================================================== vertex factors and amplitudes *)
(* zeta zeta -> a a.  Vertex factors from the unitary-gauge Lagrangian (i x coupling; d a -> +i k for an outgoing
   axion): sigma Z Z: 2 i (M_z^2/F) eta_{mu nu} (two ways to attach the zeugons); sigma a a: 2 i (1/F)(i k1).(i k2);
   chi Z a: i (-2 M_z/F)(i k)_mu.  The matrix iT_{mu nu} gives iM = e1^mu iT_{mu nu} e2^nu. *)
iTensZZ[{p1_, p2_, k1_, k2_}, {mz_, ms_, mc_, f_}, propSig_, tu_] := Module[{s, t, u, vSZZ, vSaa, vCZa},
   s = mdot[p1 + p2, p1 + p2]; t = mdot[p1 - k1, p1 - k1]; u = mdot[p1 - k2, p1 - k2];
   vSZZ = 2 I mz^2/f eta; vSaa = 2 I (1/f) mdot[I k1, I k2]; vCZa[k_] := I (-2 mz/f) (eta . (I k));
   vSZZ propSig[s] vSaa + tu (Outer[Times, vCZa[k1], vCZa[k2]] I/(t - mc^2) + Outer[Times, vCZa[k2], vCZa[k1]] I/(u - mc^2))];
(* G G -> a a in the theory without the gauge field: sigma G G: 2 i (1/F)(-i p1).(-i p2); chi G a: i (2/F)(-i p).(i k) *)
ampGG[{p1_, p2_, k1_, k2_}, {mz_, ms_, mc_, f_}] := Module[{s, t, u, vSGG, vSaa, vCGa},
   s = mdot[p1 + p2, p1 + p2]; t = mdot[p1 - k1, p1 - k1]; u = mdot[p1 - k2, p1 - k2];
   vSGG = 2 I (1/f) mdot[-I p1, -I p2]; vSaa = 2 I (1/f) mdot[I k1, I k2]; vCGa[p_, k_] := I (2/f) mdot[-I p, I k];
   -I (vSGG I/(s - ms^2) vSaa + vCGa[p1, k1] I/(t - mc^2) vCGa[p2, k2] + vCGa[p1, k2] I/(u - mc^2) vCGa[p2, k1])];

(* ================================================================== ZR02-wl  zeta zeta -> a a *)
symP = {mzs, mss, mcs, fs};
treeS[ms_] := (I/(# - ms^2) &);
(* threshold: p1 = p2 = (M_z, 0), axions back to back with energy M_z at polar angle theta *)
kinThr = {{mzs, 0, 0, 0}, {mzs, 0, 0, 0}, {mzs, mzs sn, 0, mzs cs}, {mzs, -mzs sn, 0, -mzs cs}};
sumThr[tu_] := Module[{tt = -I iTensZZ[kinThr, symP, treeS[mss], tu]},
   Simplify[Tr[tt . projV[kinThr[[2]], mzs] . Transpose[tt] . projV[kinThr[[1]], mzs]] /. sn -> Sqrt[1 - cs^2]]];
aA = 2 mzs^2/(mss^2 - 4 mzs^2); bB = 2 mzs^2/(mzs^2 + mcs^2);
sThr = sumThr[1]; sThrS = sumThr[0];
okThr = Simplify[sThr - 16 mzs^4/fs^4 (3 aA^2 + 2 aA bB + bB^2)] === 0 && FreeQ[sThr, cs];
(* W at threshold and sigma v = W (m1 + m2)/(m1 m2) = 2 W/M_z *)
svOf[sig_] := 2/mzs (mzs/(64 Pi^2 4 mzs^2)) 2 Pi Integrate[sig/9/2, {cs, -1, 1}];
svSym = Simplify[svOf[sThr]]; svSymS = Simplify[svOf[sThrS]];
okSvSym = Simplify[svSym - mzs^2 (3 aA^2 + 2 aA bB + bB^2)/(36 Pi fs^4)] === 0 &&
   Simplify[svSymS - mzs^6/(3 Pi fs^4 (mss^2 - 4 mzs^2)^2)] === 0;
numP = {mzs -> mZ, mss -> mS, mcs -> mC, fs -> fF};
svZZthr = svSym /. numP; svZZthrS = svSymS /. numP;
rSvZZ = grab["threshold sigma v = " ~~ x : nstr ~~ "/M^2 (closed form" :> x];
rSvZZs = grab["s-channel alone " ~~ x : nstr ~~ " (M_z^6" :> x];
devSv = Max[Abs[svZZthr/rSvZZ - 1], Abs[svZZthrS/rSvZZs - 1]];
(* high energy: E = sqrt(s)/2 = 1/dl, series in dl *)
pzE = Sqrt[1 - mzs^2 dl^2]/dl; enE = 1/dl;
kinHE = {{enE, 0, 0, pzE}, {enE, 0, 0, -pzE}, {enE, enE sn, 0, enE cs}, {enE, -enE sn, 0, -enE cs}};
kinLight = {{enE, 0, 0, enE}, {enE, 0, 0, -enE}, kinHE[[3]], kinHE[[4]]};
eL1 = {pzE, 0, 0, enE}/mzs; eL2 = {pzE, 0, 0, -enE}/mzs;    (* longitudinal polarizations *)
mLL = eL1 . (-I iTensZZ[kinHE, symP, treeS[mss], 1]) . eL2;
serLim[ex_] := Simplify[Normal[Series[ex /. sn -> Sqrt[1 - cs^2], {dl, 0, 0}]], Assumptions -> {-1 < cs < 1, mzs > 0, fs > 0}];
limLL = serLim[mLL]; limGGl = serLim[ampGG[kinLight, symP]]; limSum = serLim[mLL + ampGG[kinHE, symP]];
okHE = Simplify[limLL - (mss^2 + 2 mcs^2)/fs^2] === 0 && Simplify[limGGl + (mss^2 + 2 mcs^2)/fs^2] === 0 &&
   Simplify[limSum - 4 mzs^2/fs^2] === 0;
check["ZR02-wl", okThr && okSvSym && devSv < 2*^-8 && okHE,
  "zeta zeta -> a a built from the vertex factors: at threshold the polarization sum is independent of the angle and " <>
   "equals 16 M_z^4/F^4 (3A^2 + 2AB + B^2), A = 2M_z^2/(m_s^2 - 4M_z^2), B = 2M_z^2/(M_z^2 + m_c^2): " <> tf[okThr] <>
   "; threshold sigma v = M_z^2 (3A^2 + 2AB + B^2)/(36 pi F^4) and, s-channel alone, M_z^6/(3 pi F^4 (m_s^2 - 4M_z^2)^2) " <>
   "exactly: " <> tf[okSvSym] <> "; numerically " <> fe[svZZthr, 9] <> "/M^2 and " <> fe[svZZthrS, 9] <> "/M^2 (Rust " <>
   fe[rSvZZ, 9] <> ", " <> fe[rSvZZs, 9] <> "; largest relative difference " <> fe[devSv, 2] <> "); series at sqrt(s) -> " <>
   "oo: longitudinal amplitude -> (m_s^2 + 2 m_c^2)/F^2, Goldstone amplitude on light-like momenta -> -(m_s^2 + 2 m_c^2)/F^2 " <>
   "(factor (-i)^2 = -1 for two longitudinal zeugons), and on the massive momenta M_LL + M_GG -> 4 M_z^2/F^2: " <> tf[okHE]];
lap["ZR02"];

(* ================================================================== ZR03-wl  zeta Psi -> Psi a *)
(* vertex factors read off the Lagrangian; the global parameters are read at call time (Block below sets 50 digits) *)
qmat[anti_] := If[anti, -qV, qV] id4 - qA gm5;
propF[pp_] := I (slash[pp] + mQ id4)/(mdot[pp, pp] - mQ^2);
propC[q2_] := I/(q2 - mC^2);
vZpsi[e_, anti_] := I gZ slash[e] . qmat[anti];       (* g Psibar gamma^mu (QV - QA gamma5) Psi Z_mu *)
vApsi[] := yY gm5;                                     (* -i y a Psibar gamma5 Psi *)
vGpsi[] := yY gm5;                                     (* -i y G Psibar gamma5 Psi *)
vCpsi[] := -I yY;                                      (* -y chi Psibar Psi *)
vCZa1[e_, k_] := I (-2 mZ/fF) mdot[e, I k];            (* -(2 M_z/F) chi Z.da, outgoing axion *)
vCGa1[p_, k_] := I (2/fF) mdot[-I p, I k];             (* (2/F) chi dG.da, incoming G, outgoing axion *)
vGApsi[] := I yY/fF;                                   (* (y/F) G a Psibar Psi *)
(* iM = ubar(p3) X u(p2): s-channel (absorb the zeugon, then emit the axion), u-channel, chi in the t-channel *)
xZ[{p1_, p2_, p3_, k_}, e_, anti_] := vApsi[] . propF[p1 + p2] . vZpsi[e, anti] + vZpsi[e, anti] . propF[p2 - k] . vApsi[] +
   vCZa1[e, k] propC[mdot[p1 - k, p1 - k]] vCpsi[] id4;
xG[{p1_, p2_, p3_, k_}, contact_] := vApsi[] . propF[p1 + p2] . vGpsi[] + vGpsi[] . propF[p2 - k] . vApsi[] +
   vCGa1[p1, k] propC[mdot[p1 - k, p1 - k]] vCpsi[] id4 + contact vGApsi[] id4;
pcm[s_, m1_, m2_] := Sqrt[Max[(s - (m1 + m2)^2) (s - (m1 - m2)^2), 0]]/(2 Sqrt[s]);
sOfQ[q_, m1_, m2_] := (Sqrt[q^2 + m1^2] + Sqrt[q^2 + m2^2])^2;
(* kinematics from the centre-of-mass momentum q of the initial particles (zeugon along +z) and the cosine c of the
   axion direction.  Built from q, not from s, so that q = 0 is exact: recomputing q = sqrt(...)/(2 sqrt(s)) from s at
   the threshold takes the square root of a rounded zero and halves the number of correct digits *)
kinConvQ[q_, c_] := Module[{e1 = Sqrt[q^2 + mZ^2], e2 = Sqrt[q^2 + mQ^2], rs, k0, sn1},
   rs = e1 + e2; k0 = (rs^2 - mQ^2)/(2 rs); sn1 = Sqrt[1 - c^2];
   {{e1, 0, 0, q}, {e2, 0, 0, -q}, {rs - k0, -k0 sn1, 0, -k0 c}, {k0, k0 sn1, 0, k0 c}}];
kinConv[s_, c_] := kinConvQ[pcm[s, mZ, mQ], c];
barM[x_] := gm0 . ConjugateTranspose[x] . gm0;
(* summed |M|^2 with the covariant polarization sum: P^{mu nu} Tr[(p3/ + M) X_mu (p2/ + M) Xbar_nu] *)
sumConvKin[kin_, anti_] := Module[{a3, a2, xs, xb, pr},
   a3 = slash[kin[[3]]] + mQ id4; a2 = slash[kin[[2]]] + mQ id4;
   xs = Table[xZ[kin, UnitVector[4, i], anti], {i, 4}]; xb = barM /@ xs; pr = projV[kin[[1]], mZ];
   Re[Sum[pr[[i, j]] Tr[a3 . xs[[i]] . a2 . xb[[j]]], {i, 4}, {j, 4}]]];
sumConvGen[s_, c_, anti_] := sumConvKin[kinConv[s, c], anti];
sumConvGenQ[q_, c_, anti_] := sumConvKin[kinConvQ[q, c], anti];
wp = 50;
{delta50, fL50, mzL50, msL50} = SetPrecision[{delta, fL, mzL, msL}, wp];
with50[expr_] := Block[{mQ = SetPrecision[1, wp], mZ = mzL50/delta50, fF = fL50/delta50, mS = msL50/delta50,
     mC = msL50/delta50, gZ = mzL50/fL50, yY = delta50/fL50, qV = 3/2, qA = 1/2}, expr];
SetAttributes[with50, HoldAll];
wardDev[contact_] := with50[Max[Flatten[Table[
      Module[{kin = kinConvQ[SetPrecision[q, wp], SetPrecision[c, wp]], a3, a2, gz, gg},
       a3 = slash[kin[[3]]] + mQ id4; a2 = slash[kin[[2]]] + mQ id4;
       gg = a3 . (-I xG[kin, contact]) . a2;
       gz = a3 . xZ[kin, kin[[1]]/mZ, anti] . a2;
       Max[Abs[Flatten[gz - gg]]]/Max[Abs[Flatten[gg]]]],
      {q, {1/1000, 1/10, 1/2, 2, 8, 100}}, {c, {-9/10, -3/10, 2/5, 19/20}}, {anti, {False, True}}]]]];
ward1 = wardDev[1]; ward0 = wardDev[0];
cpDev = with50[Max[Table[Abs[sumConvGenQ[SetPrecision[q, wp], SetPrecision[c, wp], False]/
        sumConvGenQ[SetPrecision[q, wp], SetPrecision[c, wp], True] - 1], {q, {1/1000, 1/2, 8}}, {c, {-9/10, 2/5}}]]];
(* threshold: q = 0 exactly; the summed |M|^2 does not depend on the direction of the axion *)
{svCVthr, isoDev} = with50[Module[{s0t = (mQ + mZ)^2, sig, pf},
    sig = sumConvGenQ[0, SetPrecision[-9/10, wp], False];
    pf = (s0t - mQ^2)/(2 Sqrt[s0t]);
    {pf/(64 Pi^2 s0t) 2 Pi 2 sig/6 (mQ + mZ)/(mQ mZ), Abs[sumConvGenQ[0, SetPrecision[2/5, wp], False]/sig - 1]}]];
rSvCV = grab["(Goldstone equivalence); threshold sigma v = " ~~ x : nstr ~~ "/M^2" :> x];
rRatio = grab["/M^2, " ~~ x : nstr ~~ " times the threshold sigma v of zeugon pairs" :> x];
(* longitudinal zeugon against the eaten phase, summed over spins, at sqrt(s) = 1e4 M and 1e8 M.  The longitudinal
   polarization differs from p1/M_z by a vector of order M_z/E, so the ratio approaches 1 with corrections of order
   M_z/sqrt(s) or smaller; the check asks that the deviation is below 1e-6 at 1e8 M and falls by at least a factor 1e3
   between the two energies *)
eqDevAt[rs_] := with50[Module[{kin = kinConv[SetPrecision[rs, wp]^2, SetPrecision[1/2, wp]], a3, a2, eL, xl, xg},
    a3 = slash[kin[[3]]] + mQ id4; a2 = slash[kin[[2]]] + mQ id4;
    eL = {kin[[1, 4]], 0, 0, kin[[1, 1]]}/mZ;
    xl = xZ[kin, eL, False]; xg = xG[kin, 1];
    Abs[Re[Tr[a3 . xl . a2 . barM[xl]]]/Re[Tr[a3 . xg . a2 . barM[xg]]] - 1]]];
eqDev = eqDevAt /@ {10^4, 10^8};
lap["ZR03 (50 digits)"];

(* compiled versions of the two summed |M|^2 (machine precision), for the angular integrals *)
gmsC = N[gms] + 0. I; gm5C = N[gm5] + 0. I; idC = N[id4] + 0. I;
sumConvC = With[{gl = gmsC, g5 = gm5C, id = idC, et = {1., -1., -1., -1.}, mz = N[mZ], mq = N[mQ], mc = N[mC], f = N[fF],
     gz = N[gZ], y = N[yY], qv = N[qV], qa = N[qA]},
   Compile[{{s, _Real}, {c, _Real}, {sgnv, _Real}},
    Module[{rs, pa, e1, e2, k0, sn1, p1, p2, p3, k, ps, pu, pt, t, u, sps, spu, sp2, sp3, qm, xs, xb, pr, tot, d, g0},
     rs = Sqrt[s];
     pa = Sqrt[Max[(s - (mz + mq)^2) (s - (mz - mq)^2), 0.]]/(2. rs);
     e1 = Sqrt[pa^2 + mz^2]; e2 = Sqrt[pa^2 + mq^2]; k0 = (s - mq^2)/(2. rs); sn1 = Sqrt[Max[1. - c^2, 0.]];
     p1 = {e1, 0., 0., pa}; p2 = {e2, 0., 0., -pa}; p3 = {rs - k0, -k0 sn1, 0., -k0 c}; k = {k0, k0 sn1, 0., k0 c};
     ps = p1 + p2; pu = p2 - k; pt = p1 - k;
     t = pt[[1]]^2 - pt[[2]]^2 - pt[[3]]^2 - pt[[4]]^2; u = pu[[1]]^2 - pu[[2]]^2 - pu[[3]]^2 - pu[[4]]^2;
     sps = ps[[1]] gl[[1]] - ps[[2]] gl[[2]] - ps[[3]] gl[[3]] - ps[[4]] gl[[4]] + mq id;
     spu = pu[[1]] gl[[1]] - pu[[2]] gl[[2]] - pu[[3]] gl[[3]] - pu[[4]] gl[[4]] + mq id;
     sp2 = p2[[1]] gl[[1]] - p2[[2]] gl[[2]] - p2[[3]] gl[[3]] - p2[[4]] gl[[4]] + mq id;
     sp3 = p3[[1]] gl[[1]] - p3[[2]] gl[[2]] - p3[[3]] gl[[3]] - p3[[4]] gl[[4]] + mq id;
     qm = sgnv qv id - qa g5; g0 = gl[[1]];
     (* X_mu for the polarization basis vector of index mu: e-slash = eta_{mu mu} gamma^mu, e.k = eta_{mu mu} k^mu *)
     xs = Table[-gz y (g5 . sps . (et[[i]] gl[[i]]) . qm/(s - mq^2) + (et[[i]] gl[[i]]) . qm . spu . g5/(u - mq^2)) +
        (2. mz/f) y et[[i]] k[[i]]/(t - mc^2) id, {i, 4}];
     xb = Table[g0 . Conjugate[Transpose[xs[[j]]]] . g0, {j, 4}];
     pr = Table[If[i == j, -et[[i]], 0.] + p1[[i]] p1[[j]]/mz^2, {i, 4}, {j, 4}];
     tot = 0. + 0. I;
     Do[If[pr[[i, j]] != 0., d = sp3 . xs[[i]] . sp2 . xb[[j]]; tot += pr[[i, j]] (d[[1, 1]] + d[[2, 2]] + d[[3, 3]] + d[[4, 4]])],
      {i, 4}, {j, 4}];
     Re[tot]]]];
sumZZC = With[{et = {1., -1., -1., -1.}, mz = N[mZ], ms = N[mS], mc = N[mC], f = N[fF]},
   Compile[{{s, _Real}, {c, _Real}, {width, _Real}, {tu, _Real}},
    Module[{e, pa, sn1, p1, p2, k1, k2, pt, pv, t, u, r, ipi, ds, cc, kk, tt, pr1, pr2, d},
     e = Sqrt[s]/2.; pa = Sqrt[Max[e^2 - mz^2, 0.]]; sn1 = Sqrt[Max[1. - c^2, 0.]];
     p1 = {e, 0., 0., pa}; p2 = {e, 0., 0., -pa}; k1 = {e, e sn1, 0., e c}; k2 = {e, -e sn1, 0., -e c};
     pt = p1 - k1; pv = p1 - k2;
     t = pt[[1]]^2 - pt[[2]]^2 - pt[[3]]^2 - pt[[4]]^2; u = pv[[1]]^2 - pv[[2]]^2 - pv[[3]]^2 - pv[[4]]^2;
     r = mz^2/s;
     ipi = width s^2/(32. Pi f^2) (1. + If[4. r < 1., Sqrt[1. - 4. r] (1. - 4. r + 12. r^2), 0.]);
     ds = 1./(s - ms^2 + I ipi);
     cc = 4. mz^2/f^2;
     kk = k1[[1]] k2[[1]] - k1[[2]] k2[[2]] - k1[[3]] k2[[3]] - k1[[4]] k2[[4]];
     tt = Table[cc kk ds If[i == j, et[[i]], 0.] + cc tu (et[[i]] k1[[i]] et[[j]] k2[[j]]/(t - mc^2) +
          et[[i]] k2[[i]] et[[j]] k1[[j]]/(u - mc^2)), {i, 4}, {j, 4}];
     pr1 = Table[If[i == j, -et[[i]], 0.] + p1[[i]] p1[[j]]/mz^2, {i, 4}, {j, 4}];
     pr2 = Table[If[i == j, -et[[i]], 0.] + p2[[i]] p2[[j]]/mz^2, {i, 4}, {j, 4}];
     d = tt . pr2 . Conjugate[Transpose[tt]] . pr1;
     Re[d[[1, 1]] + d[[2, 2]] + d[[3, 3]] + d[[4, 4]]]]]];
(* the compiled functions against the vertex construction (machine precision) *)
imPi[s_] := Module[{r = mZ^2/s}, s^2/(32 Pi fF^2) (1 + If[4 r < 1, Sqrt[1 - 4 r] (1 - 4 r + 12 r^2), 0])];
kinZZ[s_, c_] := Module[{e = Sqrt[s]/2, pa, sn1}, pa = Sqrt[Max[e^2 - mZ^2, 0]]; sn1 = Sqrt[1 - c^2];
   {{e, 0, 0, pa}, {e, 0, 0, -pa}, {e, e sn1, 0, e c}, {e, -e sn1, 0, -e c}}];
sumZZGen[s_, c_, width_, tu_] := Module[{kin = kinZZ[s, c], tt},
   tt = -I iTensZZ[kin, {mZ, mS, mC, fF}, If[width, (I/(# - mS^2 + I imPi[#]) &), (I/(# - mS^2) &)], tu];
   Re[Tr[tt . projV[kin[[2]], mZ] . ConjugateTranspose[tt] . projV[kin[[1]], mZ]]]];
cmpDev = Max[Join[
    Flatten[Table[Abs[sumConvC[sOfQ[q, mZ, mQ], c, sg1]/sumConvGen[sOfQ[q, mZ, mQ], c, sg1 < 0] - 1],
      {q, {0.01, 0.7, 5.}}, {c, {-0.95, 0.1, 0.8}}, {sg1, {1., -1.}}]],
    Flatten[Table[Abs[sumZZC[sOfQ[q, mZ, mZ], c, w, tu]/sumZZGen[sOfQ[q, mZ, mZ], c, w == 1., tu] - 1],
      {q, {0.01, 0.7, 5.}}, {c, {-0.95, 0.1, 0.8}}, {w, {0., 1.}}, {tu, {0., 1.}}]]]];
check["ZR03-wl", ub[ward1] < 1*^-40 && ward0 > 1*^-3 && ub[cpDev] < 1*^-40 && ub[isoDev] < 1*^-40 && Abs[svCVthr/rSvCV - 1] < 2*^-6 &&
   Abs[svCVthr/svZZthr/rRatio - 1] < 1*^-5 && eqDev[[2]] < 1*^-6 && eqDev[[2]] < eqDev[[1]]/1000 && cmpDev < 1*^-11,
  "zeta Psi -> Psi a built from the vertex factors: Ward identity p1_mu M^mu = -i M_z M_G between on-shell spinors " <>
   "(polarization replaced by p1/M_z against the eaten phase, 48 points from threshold to q = 100 M, quasi-particle " <>
   "and antiparticle) at 50 digits: at most " <> fe[ub[ward1], 2] <> " with the contact vertex (y/F) G a Psibar Psi, " <>
   fe[ward0, 2] <> " without it; the factor -i per longitudinal zeugon agrees with (-i)^2 = -1 of ZR02-wl; CP (summed " <>
   "|M|^2 on a quasi-particle and on its antiparticle): at most " <> fe[ub[cpDev], 2] <> "; at threshold the summed " <>
   "|M|^2 does not depend on the axion direction (at most " <> fe[ub[isoDev], 2] <> ") and sigma v = " <> fe[svCVthr, 10] <>
   "/M^2 (Rust " <>
   fe[rSvCV, 7] <> "), " <> fe[svCVthr/svZZthr, 7] <> " times the pair value (Rust " <> fe[rRatio, 6] <> "); " <>
   "longitudinal zeugon / eaten phase, summed over spins, differs from 1 by " <> fe[eqDev[[1]], 2] <> " at sqrt(s) = " <>
   "1e4 M and by " <> fe[eqDev[[2]], 2] <> " at 1e8 M (equivalence theorem); the compiled " <>
   "functions used for the integrals equal the vertex construction to " <> fe[cmpDev, 2]];
lap["ZR03"];

(* ================================================================== ZR04-wl  thermal averages *)
fZZ[s_?NumericQ, c_?NumericQ, w_, tu_] := sumZZC[s, c, w, tu];
fCV[s_?NumericQ, c_?NumericQ] := sumConvC[s, c, 1.];
(* W(s); pg is the relative precision goal of the angular integral *)
wZZ[s_?NumericQ, w_, tu_, pg_: 11] := Sqrt[s]/2/(64 Pi^2 s) 2 Pi NIntegrate[fZZ[s, c, w, tu], {c, -1, 0, 1},
     Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}, PrecisionGoal -> pg, AccuracyGoal -> Infinity, MaxRecursion -> 40]/9/2;
wCV[s_?NumericQ, pg_: 11] := (s - mQ^2)/(2 Sqrt[s])/(64 Pi^2 s) 2 Pi NIntegrate[fCV[s, c],
     {c, -1, -1 + 10^-6, -1 + 10^-4, -1 + 10^-2, -1/2, 0, 1/2, 1},
     Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}, PrecisionGoal -> pg, AccuracyGoal -> Infinity, MaxRecursion -> 40]/6;
(* <sigma v> = [1/(m1^2 m2^2 k2(m1/T) k2(m2/T))] Int dz e^-z s W p k1(sqrt(s)/T), sqrt(s) = m1 + m2 + z T, written
   with z = y^2, dz = 2 y dy, y from 0 to sqrt(zmax) *)
thermalAvg[wf_, m1_, m2_, temp_, zmax_, pg_: 10] := NIntegrate[
     With[{rs = m1 + m2 + y^2 temp}, 2 y Exp[-y^2] rs^2 wf[rs^2] pcm[rs^2, m1, m2] kSc[1, rs/temp]],
     {y, 0, 1, 2, Sqrt[zmax]},
     Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}, PrecisionGoal -> pg, AccuracyGoal -> Infinity, MaxRecursion -> 40]/
   (m1^2 m2^2 kSc[2, m1/temp] kSc[2, m2/temp]);
rt = rdCSV["sigmav_tables.csv"];     (* x, M^2 <sigma v>: pairs, pairs (s-channel), conversion *)
rtX = rt[[All, 1]];
pickRow[xt_] := First[Ordering[Abs[Log[rtX] - Log[xt]], 1]];
rows = pickRow /@ {3., 10., 25., 60., 150., 1000., 1.*^4};
(* direct values: angular integrals to 1e-10 inside thermal integrals to 1e-9 (the Rust tables carry about 5e-7) *)
direct = Table[With[{x = rtX[[i]]},
     {thermalAvg[wZZ[#, 1., 1., 10] &, mZ, mZ, 1/x, 64., 9], thermalAvg[wZZ[#, 1., 0., 10] &, mZ, mZ, 1/x, 64., 9],
      thermalAvg[wCV[#, 10] &, mZ, mQ, 1/x, 64., 9]}], {i, rows}];
devDirect = Max[Abs[direct/rt[[rows, 2 ;; 4]] - 1]];
lap["ZR04 direct thermal averages"];
(* tables of W against the centre-of-mass momentum q of the initial particles (q = 16 (i/960)^2, cubic spline), for
   the Boltzmann equations, tested against direct values between the nodes to 1e-6.  The spline error falls as the
   fourth power of the node spacing: a first run with 481 nodes (spacing up to 0.067 M) gave 1.3e-6, above the
   tolerance; 961 nodes (spacing up to 0.033 M) reduce it by about 16 *)
qNodes = Table[16. (i/960)^2, {i, 0, 960}];
wzzTab = Interpolation[Transpose[{qNodes, wZZ[sOfQ[#, mZ, mZ], 1., 1.] & /@ qNodes}], Method -> "Spline"];
wcvTab = Interpolation[Transpose[{qNodes, wCV[sOfQ[#, mZ, mQ]] & /@ qNodes}], Method -> "Spline"];
qMid = Table[16. ((i + 0.5)/960)^2, {i, 8, 952, 48}];
devWtab = Max[Join[Abs[wzzTab[#]/wZZ[sOfQ[#, mZ, mZ], 1., 1.] - 1] & /@ qMid, Abs[wcvTab[#]/wCV[sOfQ[#, mZ, mQ]] - 1] & /@ qMid]];
zCap[m1_, m2_, x_] := Min[(Sqrt[sOfQ[16., m1, m2]] - m1 - m2) x, 64.];
svFromTab[tab_, m1_, m2_, x_] := thermalAvg[tab[pcm[#, m1, m2]] &, m1, m2, 1/x, zCap[m1, m2, x]];
(* tables of M^2 <sigma v> against u = ln x (cubic spline).  A first run with 121 nodes gave 5.3e-5 against the Rust
   tables: <sigma v> of zeugon pairs falls fastest where the broad sigma resonance leaves the thermal window (x of a
   few to 20); 481 nodes (spacing 0.022 in ln x) reduce the spline error, which falls as the fourth power of the
   spacing, by about 256 *)
uNodes = Subdivide[Log[2.5], Log[1.2*^5], 480];
svZZu = Interpolation[Transpose[{uNodes, svFromTab[wzzTab, mZ, mZ, Exp[#]] & /@ uNodes}], Method -> "Spline"];
svCVu = Interpolation[Transpose[{uNodes, svFromTab[wcvTab, mZ, mQ, Exp[#]] & /@ uNodes}], Method -> "Spline"];
devUall = Max /@ Transpose[{Abs[svZZu[Log[rtX]]/rt[[All, 2]] - 1], Abs[svCVu[Log[rtX]]/rt[[All, 4]] - 1]}];
devUtab = Max[devUall]; xUmax = rtX[[First[Ordering[devUall, -1]]]];
check["ZR04-wl", devDirect < 1*^-6 && devWtab < 1*^-6 && devUtab < 1*^-5,
  "thermal averages (adaptive Gauss-Kronrod quadrature in the angle with break points towards the u-channel peak, " <>
   "inside adaptive quadrature in y = sqrt(z), no table): M^2 <sigma v> at x = M/T_d = " <>
   fl[rtX[[rows]], 4] <> ": pairs " <> fl[direct[[All, 1]], 8] <> "; pairs, s-channel alone " <> fl[direct[[All, 2]], 8] <>
   "; conversion " <> fl[direct[[All, 3]], 8] <> "; largest relative difference from the Rust tables " <> fe[devDirect, 2] <>
   "; the tables of W(q) used below (961 nodes, cubic spline) against direct values between the nodes: " <> fe[devWtab, 2] <>
   "; the Wolfram tables of M^2 <sigma v> against u = ln x (481 nodes, cubic spline) against all 1441 rows of the Rust tables: " <>
   fe[devUtab, 2] <> " (largest at x = " <> fe[xUmax, 4] <> ")"];
lap["ZR04"];

(* ================================================================== Boltzmann equations with IDA *)
MPl = 2.435*^18; rhocH2 = 1.05375*^-5; s0cm = 2891.2; hbarc = 1.97326980*^-14;
rhocPerH2 = rhocH2 hbarc^3; s0 = s0cm hbarc^3; s0O = s0/rhocPerH2;
(* the annihilation of a quasi-particle and its own antiparticle: the threshold value of the tree level, sigma v =
   c_ann/M^2, from the closed forms (r = M_z^2/M^2, g = M_z/F, y = M/F; compared with the symbolic traces in ZR15-wl)
     two transverse zeugons g^4 (1 - r)^{3/2} (QV^2 + QA^2)^2/(4 pi (2 - r)^2),
     one transverse and one longitudinal 2 g^4 (1 - r)^{5/2} QV^2 QA^2/(pi r (2 - r)^2),
     zeta a with a transverse zeugon g^2 y^2 QV^2 (4 - r)/(32 pi);
   bAnnW is the fraction into two zeugons *)
cAnnParts = Module[{r = mZ^2}, {gZ^4 (1 - r)^(3/2) (qV^2 + qA^2)^2/(4 Pi (2 - r)^2),
     2 gZ^4 (1 - r)^(5/2) qV^2 qA^2/(Pi r (2 - r)^2), gZ^2 yY^2 qV^2 (4 - r)/(32 Pi)}];
cAnnW = Total[cAnnParts]; bAnnW = Total[cAnnParts[[1 ;; 2]]]/cAnnW;
svQ[m_] := cAnnW/m^2;
stT = {3.0*^-4, 0.12, 0.2, 0.6, 1.5, 20., 45.}; stG = {10.75, 17.25, 61.75, 75.75, 86.25, 96.25, 106.75};
th1[l_, i_] := 0.5 (1 + Tanh[(l - Log[stT[[i]]])/0.25]);
gL[l_] := 3.36 + (10.75 - 3.36) th1[l, 1] + Sum[(stG[[i]] - stG[[i - 1]]) th1[l, i], {i, 2, 7}];
gsL[l_] := 3.91 + (10.75 - 3.91) th1[l, 1] + Sum[(stG[[i]] - stG[[i - 1]]) th1[l, i], {i, 2, 7}];
(* free-gas thermodynamics per degree of freedom from the Bessel series (r = m/T; sgn = +1 bosons, -1 fermions):
   rho/T^4 = (1/2 pi^2) Sum_k sgn^(k+1) [3 r^2 K_2(k r)/k^2 + r^3 K_1(k r)/k], p/T^4 = (1/2 pi^2) Sum_k sgn^(k+1) r^2 K_2(k r)/k^2;
   g_rho = rho/(pi^2 T^4/30), g_s = (rho + p)/(2 pi^2 T^4/45); terms with k r > 600 are below 1e-260 and dropped *)
bessDof[r_, sgn_] := Module[{rho = 0. r, p = 0. r, kr, mask, k1, k2},
   Do[kr = k r; mask = UnitStep[600. - kr]; kr = Clip[kr, {1.*^-6, 600.}]; k2 = BesselK[2, kr]; k1 = BesselK[1, kr];
    rho += mask sgn^(k + 1) (3 r^2 k2/k^2 + r^3 k1/k)/(2 Pi^2); p += mask sgn^(k + 1) r^2 k2/k^2/(2 Pi^2), {k, 80}];
   {30/Pi^2 rho, 45/(2 Pi^2) (rho + p)}];
(* the condensed dark sector at x = M/T_d: 8 fermionic states of mass M, the zeugon (3 states), TWO amplitude modes
   (sigma and chi) and the massless axion; returns {g_ds, g_drho} *)
darkDof2[x_, {muz_, mus_}] := Module[{q = bessDof[x, -1], zz = bessDof[muz x, 1], a = bessDof[mus x, 1]},
   {8 q[[2]] + 3 zz[[2]] + 2 a[[2]] + 1, 8 q[[1]] + 3 zz[[1]] + 2 a[[1]] + 1}];
uGrid = Subdivide[Log[2.], Log[2.*^5], 6000];
specZ = Module[{tab = darkDof2[Exp[uGrid], {mZ, mS}]},
   {Interpolation[Transpose[{uGrid, tab[[1]]}], Method -> "Spline"], Interpolation[Transpose[{uGrid, tab[[2]]}], Method -> "Spline"]}];
lap["dark-sector thermodynamics"];
nSolve = 0; nLoose = 0; nFail = 0; lnInvAll = {};
idaSolve[eqs_, vars_, {nv_, a_, b_}] := Module[{sol = $Failed, k = 0, goals = {{12, 10}, {11, 9}, {10, 8}}},
   nSolve++;
   While[sol === $Failed && k < Length[goals], k++;
    sol = Quiet[NDSolve[eqs, vars, {nv, a, b}, Method -> {"IDA"}, AccuracyGoal -> goals[[k, 1]],
        PrecisionGoal -> goals[[k, 2]], MaxSteps -> 10^7], {NDSolve::nderr, NDSolve::mxst}];
    If[Head[sol] =!= List || (First[vars] /. sol[[1]])["Domain"][[1, 2]] < b - 1*^-9 (Abs[b] + 1), sol = $Failed]];
   If[k > 1, nLoose++]; If[sol === $Failed, nFail++];
   If[sol === $Failed, $Failed, sol[[1]]]];
lnYeq[gq_, mass_, ltdv_, ltv_] := Log[gq/(2 Pi^2)] + 2 Log[mass] + ltdv + Log[BesselK[2, mass Exp[-ltdv]]] -
   Log[2 Pi^2/45 gsL[ltv] Exp[3 ltv]];
(* one coupled integration for the quasi-particle mass m (GeV), xi_h, the factor fc on the conversion rate, the
   factor fz on the annihilation rate of zeugon pairs (1 unless given), src = 1 with the zeugons made by the
   annihilation of quasi-particles (and the inverse reactions), 0 without them (1 unless given), and the fraction bz
   of these annihilations into two zeugons (bAnnW unless given) *)
relic[m_?NumericQ, xi_?NumericQ, fc_?NumericQ, fz_: 1., src_: 1, bz_: bAnnW] := Module[
   {lnM = Log[m], x0 = 3., gdsI, gdrI, wq, wz, lt, ltd, n, sE, hE, wqE, wzE, rq, rz, rc, cons, vars, lt0, ltd0, lnC1,
    lnC2, nOf, n1, n2, sol1, sol2, st1, l, ic},
   {gdsI, gdrI} = specZ;
   ltd0 = Log[m/x0];
   lt0 = l /. FindRoot[Log[gsL[l]] + 3 l == Log[gdsI[Log[x0]]] + 3 ltd0 - Log[9 xi^3/106.75], {l, ltd0 - Log[xi]},
       AccuracyGoal -> 15, PrecisionGoal -> 15];
   lnC1 = Log[gsL[lt0]] + 3 lt0; lnC2 = Log[gdsI[Log[x0]]] + 3 ltd0;
   sE = 2 Pi^2/45 gsL[lt[n]] Exp[3 lt[n]];
   hE = Sqrt[Pi^2/90 (gL[lt[n]] Exp[4 lt[n]] + gdrI[lnM - ltd[n]] Exp[4 ltd[n]])]/MPl;
   wqE = lnYeq[2, m, ltd[n], lt[n]]; wzE = lnYeq[3, mZ m, ltd[n], lt[n]];
   rq = sE svQ[m]/hE; rz = fz sE svZZu[lnM - ltd[n]]/(m^2 hE); rc = fc sE svCVu[lnM - ltd[n]]/(m^2 hE);
   cons = {Log[gsL[lt[n]]] + 3 lt[n] == lnC1 - 3 n, Log[gdsI[lnM - ltd[n]]] + 3 ltd[n] == lnC2 - 3 n};
   vars = {wq, wz, lt, ltd};
   nOf[xx_] := (lnC2 - Log[gdsI[Log[xx]]] - 3 (lnM - Log[xx]))/3;
   n1 = nOf[200.]; n2 = nOf[1.*^5];
   ic = {wq[0] == lnYeq[2, m, ltd0, lt0], wz[0] == lnYeq[3, mZ m, ltd0, lt0], lt[0] == lt0, ltd[0] == ltd0};
   sol1 = idaSolve[Join[If[src == 0,
       {wq'[n] == -rq (Exp[wq[n]] - Exp[2 wqE - wq[n]]),
        wz'[n] == -rz (Exp[wz[n]] - Exp[2 wzE - wz[n]]) - 4 rc Exp[wq[n]] (1 - Exp[wzE - wz[n]])},
       (* Q_zz/Y_q, Q_za/Y_q in the first equation; Q_zz/Y_z, Q_za/Y_z in the second *)
       {wq'[n] == -rq (bz (Exp[wq[n]] - Exp[2 wqE - wq[n] + 2 (wz[n] - wzE)]) +
            (1 - bz) (Exp[wq[n]] - Exp[2 wqE - wq[n] + wz[n] - wzE])),
        wz'[n] == -rz (Exp[wz[n]] - Exp[2 wzE - wz[n]]) - 4 rc Exp[wq[n]] (1 - Exp[wzE - wz[n]]) +
          2 rq (2 bz (Exp[2 wq[n] - wz[n]] - Exp[2 wqE + wz[n] - 2 wzE]) +
            (1 - bz) (Exp[2 wq[n] - wz[n]] - Exp[2 wqE - wzE]))}], cons, ic], vars, {n, 0, n1}];
   If[sol1 === $Failed, Return[$Failed, Module]];
   st1 = Through[(vars /. sol1)[n1]];
   (* the interpolated temperatures at n1 meet the entropy equations only to about 1e-11, which IDA rejects as an
      inconsistent start; solve the algebraic equations at n1 again *)
   st1[[3]] = l /. FindRoot[Log[gsL[l]] + 3 l == lnC1 - 3 n1, {l, st1[[3]]}, AccuracyGoal -> 15, PrecisionGoal -> 15];
   st1[[4]] = l /. FindRoot[Log[gdsI[lnM - l]] + 3 l == lnC2 - 3 n1, {l, st1[[4]]}, AccuracyGoal -> 15, PrecisionGoal -> 15];
   (* beyond x = 200 the inverse reactions are dropped: their size relative to the forward reactions at x = 200,
      (Y_q,eq R/Y_q)^2 and Y_q,eq^2 R/Y_q^2, is recorded in lnInvAll (natural logarithm) and reported in ZR09-wl; the
      annihilation still makes (1 + b) zeugons on average if src = 1 *)
   If[src == 1, Module[{wq1 = lnYeq[2, m, st1[[4]], st1[[3]]], wz1 = lnYeq[3, mZ m, st1[[4]], st1[[3]]]},
     AppendTo[lnInvAll, Max[2 (wq1 - st1[[1]] + st1[[2]] - wz1), 2 wq1 - 2 st1[[1]] + st1[[2]] - wz1]]]];
   sol2 = idaSolve[Join[{wq'[n] == -rq Exp[wq[n]],
       wz'[n] == -rz Exp[wz[n]] - 4 rc Exp[wq[n]] + src 2 rq (1 + bz) Exp[2 wq[n] - wz[n]]}, cons,
       Thread[Through[vars[n1]] == st1]], vars, {n, n1, n2}];
   If[sol2 === $Failed, Return[$Failed, Module]];
   <|"Oq" -> 4 m Exp[wq[n2] /. sol2] s0O, "Oz" -> mZ m Exp[wz[n2] /. sol2] s0O, "sol1" -> sol1, "sol2" -> sol2,
     "vars" -> vars, "n1" -> n1, "n2" -> n2, "nOf" -> nOf, "m" -> m|>];
(* {x, ln Y_q, ln Y_z, ln T, ln T_d} at N *)
stateAt[res_, nn_] := Module[{v = Through[(res["vars"] /. If[nn <= res["n1"], res["sol1"], res["sol2"]])[nn]]},
   {res["m"] Exp[-v[[4]]], v[[1]], v[[2]], v[[3]], v[[4]]}];
stateAtX[res_, xx_] := stateAt[res, res["nOf"][xx]];

rNC = rdCSV["relic_noconv.csv"]; rCV = rdCSV["relic_conv.csv"]; rTR = rdCSV["traj_benchmark.csv"];
r2C = rdCSV["two_component.csv"];
bIdx = First[Flatten[Position[rCV[[All, 1]], _?(Abs[# - 0.5] < 1*^-9 &)]]];
mB = rCV[[bIdx, 2]]; xiB = 0.5;
(* the five quasi-particle masses of the Rust tables (xi_h = 1, 0.8691, 0.7, 0.5, 0.3), without and with the
   conversion (no zeugons made by annihilation, src = 0) and the full system (src = 1); the benchmark is the row
   xi_h = 0.5 *)
resAllNC = Table[relic[rNC[[i, 2]], rNC[[i, 1]], 0., 1., 0], {i, Length[rNC]}];
resAllCV = Table[relic[rCV[[i, 2]], rCV[[i, 1]], 1., 1., 0], {i, Length[rCV]}];
resAllFull = Table[relic[rCV[[i, 2]], rCV[[i, 1]], 1., 1., 1], {i, Length[rCV]}];
resNC = resAllNC[[bIdx]]; resCV = resAllCV[[bIdx]]; resFull = resAllFull[[bIdx]];
oqNC = #["Oq"] & /@ resAllNC; oqCV = #["Oq"] & /@ resAllCV; ozNC = #["Oz"] & /@ resAllNC; ozCV = #["Oz"] & /@ resAllCV;
oqFull = #["Oq"] & /@ resAllFull; ozFull = #["Oz"] & /@ resAllFull;
lap["relics at the five Rust masses"];

(* ZR05-wl: the quasi-particles *)
devQ = Max[Abs[oqNC/rNC[[All, 3]] - 1], Abs[oqCV/rCV[[All, 3]] - 1], Abs[oqFull/rCV[[All, 8]] - 1]];
devQC = Max[Abs[oqCV/oqNC - 1]]; devQF = Max[Abs[oqFull/oqNC - 1]];
check["ZR05-wl", Max[Abs[oqNC/0.12 - 1]] < 1*^-4 && devQ < 2*^-5 && devQC < 1*^-7 && devQF < 1*^-5,
  "quasi-particle relic (IDA, four species, two amplitude modes in the dark entropy, <sigma v> = c_ann/M^2 with " <>
   "c_ann = " <> fe[cAnnW, 7] <> ") at the Rust masses M = " <>
   fl[rNC[[All, 2]], 6] <> " GeV for xi_h = " <> fl[rNC[[All, 1]], 4] <> ": Omega_q h^2 = " <> fl[oqNC, 8] <>
   " (Rust " <> fl[rNC[[All, 3]], 8] <> "; largest relative difference, with and without the conversion and in the " <>
   "full system, " <> fe[devQ, 2] <> "); unchanged by the conversion to " <> fe[devQC, 2] <> " and by the zeugons made " <>
   "by annihilation (full system) to " <> fe[devQF, 2]];
(* ZR06-wl, ZR07-wl: the zeugons *)
devNC = Max[Abs[ozNC/rNC[[All, 6]] - 1]]; devCV = Max[Abs[ozCV/rCV[[All, 4]] - 1]];
check["ZR06-wl", devNC < 1*^-4,
  "zeugon relic from the annihilation of zeugons alone (WITHOUT the conversion and without the zeugons made by " <>
   "annihilation; temperature-dependent <sigma v> of zeta zeta -> a a with the width of sigma, " <>
   "IDA in N = ln a) at the same masses and xi_h: Omega_z h^2 = " <> fl[ozNC, 8] <> " against Rust " <>
   fl[rNC[[All, 6]], 8] <> " (largest relative difference " <> fe[devNC, 2] <> "); at the benchmark xi_h = 0.5, " <>
   "M = " <> fe[mB] <> " GeV, " <> fe[ozNC[[bIdx]]/0.12, 4] <> " times the observed density 0.120"];
trX = {10., 30., 60., 100., 300., 1000., 1.*^4};
trIdx = First[Ordering[Abs[Log[rTR[[All, 1]]] - Log[#]], 1]] & /@ trX;
trDev = Max[Flatten[Table[Module[{sc = stateAtX[resCV, rTR[[i, 1]]], sn0 = stateAtX[resNC, rTR[[i, 1]]],
       sf = stateAtX[resFull, rTR[[i, 1]]]},
      {Abs[sc[[2]] - rTR[[i, 2]]], Abs[sc[[3]] - rTR[[i, 4]]], Abs[sn0[[3]] - rTR[[i, 6]]], Abs[sf[[2]] - rTR[[i, 7]]],
       Abs[sf[[3]] - rTR[[i, 8]]]}], {i, trIdx}]]];
devFull = Max[Abs[ozFull/rCV[[All, 9]] - 1]];
(* the bookkeeping of the new terms in exact algebra: with the removal of zeugons switched off (rz = rc = 0) the
   right sides of the first segment give w Y_q' + Y_z' = w e^wq wq' + e^wz wz' = 0, w = 4 for b = 1 and 2 for b = 0 *)
bookRhs[bb_] := Module[{wqS, wzS, wqES, wzES, rqS},
   {-rqS (bb (Exp[wqS] - Exp[2 wqES - wqS + 2 (wzS - wzES)]) + (1 - bb) (Exp[wqS] - Exp[2 wqES - wqS + wzS - wzES])),
    2 rqS (2 bb (Exp[2 wqS - wzS] - Exp[2 wqES + wzS - 2 wzES]) + (1 - bb) (Exp[2 wqS - wzS] - Exp[2 wqES - wzES]))} /.
    {wqS -> Log[yq], wzS -> Log[yz], wqES -> Log[yqe], wzES -> Log[yze]}];
(* one call per value of b, so that both right sides carry the same rate symbol *)
okBook = With[{r1 = bookRhs[1], r0 = bookRhs[0]},
   Simplify[4 yq r1[[1]] + yz r1[[2]], Assumptions -> {yq > 0, yz > 0, yqe > 0, yze > 0}] === 0 &&
    Simplify[2 yq r0[[1]] + yz r0[[2]], Assumptions -> {yq > 0, yz > 0, yqe > 0, yze > 0}] === 0];
check["ZR07-wl", devCV < 1*^-4 && devFull < 1*^-4 && trDev < 1*^-4 && okBook,
  "zeugon relic WITH the conversion zeta Psi -> Psi a on the relic quasi-particles (no zeugons made by annihilation), " <>
   "at the same masses and xi_h: Omega_z h^2 = " <> fl[ozCV, 8] <> " against Rust " <> fl[rCV[[All, 4]], 8] <>
   " (largest relative difference " <> fe[devCV, 2] <> "); the FULL system (the conversion and the zeugons made by " <>
   "Psi Psibar -> zeta zeta, zeta a with the inverse reactions, b = " <> fe[bAnnW, 6] <> "): Omega_z h^2 = " <>
   fl[ozFull, 8] <> " against Rust " <> fl[rCV[[All, 9]], 8] <> " (largest relative difference " <> fe[devFull, 2] <>
   "); at the benchmark " <> fe[ozFull[[bIdx]]/0.12, 4] <> " times the observed density; ln Y_q and ln Y_z (with and " <>
   "without the conversion, and in the full system) at x = " <> fl[rTR[[trIdx, 1]], 4] <> " agree with the Rust " <>
   "trajectories within " <> fe[trDev, 2] <> " (absolute); bookkeeping in exact algebra (removal of zeugons switched " <>
   "off): 4 Y_q' + Y_z' = 0 for b = 1 and 2 Y_q' + Y_z' = 0 for b = 0: " <> tf[okBook]];
lap["ZR05-ZR07"];

(* ZR08-wl: conversion factors for 100, 10 and 1 per cent *)
fPc = {grab["100 per cent at f = " ~~ x : nstr :> x], grab["; 10 per cent at f = " ~~ x : nstr :> x],
   grab["; 1 per cent at f = " ~~ x : nstr :> x]};
ozPc = (relic[mB, xiB, #]["Oz"] & /@ fPc)/(0.12 {1, 0.1, 0.01});
check["ZR08-wl", Max[Abs[ozPc - 1]] < 1*^-3,
  "full system at the benchmark: the conversion factors f = " <> fl[fPc, 5] <> " (Rust, for 100, 10 and 1 per cent of the observed " <>
   "density) give Omega_z h^2/(0.120 x fraction) = " <> fl[ozPc, 6] <> " (f printed by Rust with 5 digits)"];
lap["ZR08"];

(* ZR09-wl: two-component dark matter at the Rust masses.  Columns of two_component.csv: xi_h; M, Omega_q, Omega_z,
   Lambda_UV of the full system; M, Omega_q, Omega_z without the zeugons made by annihilation; M, Omega_q, Omega_z
   without the conversion *)
tot2 = Table[Module[{rf = relic[r2C[[i, 2]], r2C[[i, 1]], 1., 1., 1], rs = relic[r2C[[i, 6]], r2C[[i, 1]], 1., 1., 0],
      rn = relic[r2C[[i, 9]], r2C[[i, 1]], 0., 1., 1]},
     {rf["Oq"] + rf["Oz"], rs["Oq"] + rs["Oz"], rn["Oq"] + rn["Oz"], rf["Oz"]/(rf["Oq"] + rf["Oz"])}], {i, Length[r2C]}];
dev2 = Max[Abs[tot2[[All, 1 ;; 3]]/0.12 - 1]];
check["ZR09-wl", dev2 < 2*^-4 && nFail == 0 && Max[lnInvAll] < Log[1*^-30],
  "quasi-particles and zeugons together at the Rust masses M = " <> fl[r2C[[All, 2]], 6] <> " GeV of the FULL system " <>
   "(xi_h = " <> fl[r2C[[All, 1]], 4] <> "): Omega h^2 = " <> fl[tot2[[All, 1]], 8] <> ", zeugon fraction " <>
   fl[tot2[[All, 4]], 4] <> "; at M = " <> fl[r2C[[All, 6]], 6] <> " GeV (no zeugons made by annihilation): " <>
   fl[tot2[[All, 2]], 8] <> "; at M = " <> fl[r2C[[All, 9]], 6] <> " GeV (no conversion): " <> fl[tot2[[All, 3]], 8] <>
   "; largest relative difference from 0.120: " <> fe[dev2, 2] <> "; beyond x = 200, where the inverse reactions of " <>
   "the annihilation are dropped, they are at most 10^" <> ToString[Ceiling[Max[lnInvAll]/Log[10.]]] <>
   " of the forward reactions (" <> ToString[Length[lnInvAll]] <> " solves with the zeugons made by annihilation); " <>
   "IDA bookkeeping: " <> ToString[nSolve] <>
   " solves, " <> ToString[nFail] <> " failed, " <> ToString[nLoose] <> " needed looser goals (absolute 1e-11 / relative " <>
   "1e-9, or 1e-10 / 1e-8)"];
lap["ZR09"];

(* ================================================================== ZR10-wl  widths of the amplitude mode *)
qqW = Sqrt[msy^2/4 - mzy^2];
k1w = {msy/2, 0, 0, qqW}; k2w = {msy/2, 0, 0, -qqW};
vSw = 2 mzy^2/fy eta;      (* sigma -> zeta zeta: M = e1^mu (2 M_z^2/F) eta_{mu nu} e2^nu (the factor i dropped) *)
sumW = Simplify[Tr[vSw . projV[k2w, mzy] . vSw . projV[k1w, mzy]]];
gamZZs = qqW/(8 Pi msy^2) sumW/2;
okW = Simplify[gamZZs - msy^3/(32 Pi fy^2) Sqrt[1 - 4 rr] (1 - 4 rr + 12 rr^2) /. rr -> mzy^2/msy^2,
     Assumptions -> {msy > 2 mzy, mzy > 0, fy > 0}] === 0;
gamAAs = (msy/2)/(8 Pi msy^2) (2 (1/fy) (msy^2/2))^2/2;      (* sigma -> a a: |M| = 2 (k1.k2)/F, k1.k2 = m^2/2 *)
okWa = Simplify[gamAAs - msy^3/(32 Pi fy^2)] === 0;
wNum = {gamAAs, gamZZs} /. {msy -> msL, mzy -> mzL, fy -> fL};
rGam = {grab["Gamma(sigma -> a a) = " ~~ x : nstr :> x],
   grab["Gamma(sigma -> a a) = " ~~ nstr ~~ ", Gamma(sigma -> zeta zeta) = " ~~ x : nstr :> x], grab["Gamma/m_sigma = " ~~ x : nstr :> x]};
wVals = {wNum[[1]], wNum[[2]], Total[wNum]/msL};
(* unitarity: one partial wave limits the cross-section of two quasi-particles at relative velocity v to
   4 pi/k^2, with k = (M/2)(v/c) the momentum of each in the centre-of-mass frame; per unit mass in cm^2/g with
   (hbar c)^2 and 1 GeV = 1.78266192e-24 g *)
gramPerGeV = 1.78266192*^-24; cKms = 299792.458;
kU = mB/2 1000./cKms; sigU = 4 Pi/(kU^2 mB) hbarc^2/gramPerGeV;
rKU = grab["(k = " ~~ x : nstr ~~ " GeV" :> x]; rSigU = grab["4 pi/(k^2 M) = " ~~ x : nstr ~~ " cm^2/g" :> x];
check["ZR10-wl", okW && okWa && Max[Abs[wVals/rGam - 1]] < 5*^-4 && Abs[kU/rKU - 1] < 5*^-5 && Abs[sigU/rSigU - 1] < 5*^-4,
  "widths of the amplitude mode from the covariant polarization sum in closed form: Gamma(sigma -> zeta zeta) = " <>
   "(m^3/(32 pi F^2)) sqrt(1 - 4r)(1 - 4r + 12r^2) and Gamma(sigma -> a a) = m^3/(32 pi F^2): " <> tf[okW && okWa] <>
   "; in units of the cutoff " <> fl[wNum, 5] <> " and Gamma/m_sigma = " <> fe[wVals[[3]], 5] <> " (Rust " <>
   fl[rGam, 4] <> "); unitarity at 1000 km/s for the benchmark M = " <> fe[mB] <> " GeV: k = " <> fe[kU, 6] <>
   " GeV and sigma/M <= 4 pi/(k^2 M) = " <> fe[sigU, 5] <> " cm^2/g (Rust " <> fe[rKU, 5] <> " GeV, " <> fe[rSigU, 4] <> " cm^2/g)"];

(* ================================================================== ZR11-wl  Sommerfeld factors with IDA *)
somm[kap_] := Module[{ph, r, r0 = 1.*^-6, sol},
   sol = NDSolve[{ph''[r] == -kap Exp[-r] ph[r]/r, ph[r0] == r0 - kap r0^2/2, ph'[r0] == 1 - kap r0}, ph, {r, r0, 60},
      Method -> {"IDA"}, AccuracyGoal -> 14, PrecisionGoal -> 13, MaxSteps -> 10^7];
   1/(ph'[60] /. sol[[1]])^2];
kapZZ = 2 (mZ/2) (gZ^2/(4 Pi))/mS; kapZQ = 2 (mZ mQ/(mZ + mQ)) (gZ yY/(4 Pi))/mS;
sZZ = somm[kapZZ]; sZQ = somm[kapZQ];
rS = {grab["zeugon pairs (alpha = " ~~ Shortest[__] ~~ "): S = " ~~ x : nstr :> x],
   grab["zeugon on quasi-particle (alpha = " ~~ Shortest[__] ~~ "): S = " ~~ x : nstr :> x]};
cw[k_] := (somm[k] - 1 - 2 k)/k^2;
c2 = 2 cw[1.*^-3] - cw[2.*^-3];      (* removes the term linear in kappa *)
check["ZR11-wl", Max[Abs[{sZZ, sZQ}/rS - 1]] < 1*^-5 && Abs[c2 - (1 + 2 Log[2])] < 1*^-3,
  "Sommerfeld factors at zero velocity from phi'' = -kappa e^-rho phi/rho (IDA, rho to 60), S = 1/phi'(oo)^2: zeugon " <>
   "pairs kappa = " <> fe[kapZZ, 5] <> ", S = " <> fe[sZZ, 7] <> "; zeugon on quasi-particle kappa = " <> fe[kapZQ, 5] <>
   ", S = " <> fe[sZQ, 7] <> " (Rust " <> fl[rS, 6] <> "); weak coupling (S - 1 - 2 kappa)/kappa^2 extrapolated to " <>
   "kappa = 0: " <> fe[c2, 6] <> " against 1 + 2 ln 2 = " <> fe[1 + 2 Log[2], 7]];
(* ================================================================== ZR12-wl  couplings of the vacuum *)
(* a value agrees with a printed decimal string when it rounds to it *)
decOK[val_, str_String] := Abs[val - toNum[str]] <= 0.5 10.^-StringLength[Last[StringSplit[str, "."]]] (1 + 1*^-9);
grabS[pat_] := First[StringCases[repText, pat]];
cpl = {gZ, gZ^2/(4 Pi), yY, yY^2/(4 Pi)};
cplS = {grabS["g = M_zeta/F = " ~~ x : nstr :> x], grabS["(alpha_zeta = " ~~ x : nstr :> x],
   grabS["y = M/F = " ~~ x : nstr :> x], grabS["(y^2/(4 pi) = " ~~ x : nstr :> x]};
check["ZR12-wl", And @@ MapThread[decOK, {cpl, cplS}],
  "couplings of the HS vacuum of set A: g = M_z/F = " <> fe[gZ, 7] <> ", alpha_zeta = g^2/(4 pi) = " <> fe[cpl[[2]], 6] <>
   ", y = M/F = " <> fe[yY, 7] <> ", y^2/(4 pi) = " <> fe[cpl[[4]], 5] <> " (larger than one: strong coupling), " <>
   "g y/(4 pi) = " <> fe[gZ yY/(4 Pi), 5] <> "; each rounds to the value printed by Rust (" <> StringRiffle[cplS, ", "] <> ")"];
lap["ZR10-ZR12"];

(* ================================================================== ZR13-wl  what the two-component solution implies *)
(* the observed dark-energy density rho_DE = (1 - Omega_m - Omega_r) rho_crit, with Omega_r of the photons and of
   N_eff = 3.044 relativistic neutrinos at T0; the vacuum energy of the dark sector is c_vac Lambda_UV^4 with
   c_vac = (n_B - n_F)/(16 pi^2) + V_min: the zero-point energy of n_B = 2 bosonic (the massless zeugon before the
   breaking) and n_F = 8 fermionic (two Dirac dark spinors) degrees of freedom with a three-momentum cutoff, plus the
   condensation energy V_min of set A (CJT, units of the cutoff) *)
hLit = 0.674; omM = 0.315; t0 = 2.7255 8.617333262*^-14;
rhoC = rhocPerH2 hLit^2;
omR = Pi^2/15 t0^4 (1 + 7/8 (4/11)^(4/3) 3.044)/rhoC;
rhoDE = (1 - omM - omR) rhoC 10.^36;      (* GeV^4 -> eV^4 *)
cVac = (2 - 8)/(16 Pi^2) + col["CJT_Vmin"];
overF[lam_] := Abs[cVac] (lam 10.^9)^4/rhoDE;
(* the largest xi_h for which Delta N_eff = (4/7)(9 x 10.75/106.75)^(4/3) xi_h^4 stays two standard deviations above
   a measured N_eff = n +- e (Standard Model 3.044 subtracted), by Solve on the quartic *)
c9 = 4/7 (9 10.75/106.75)^(4/3);
xiOf[nn_, ee_] := xx /. First[Solve[c9 xx^4 == nn + 2 ee - 3.044 && xx > 0, xx, Reals]];
xiAct = {xiOf[2.86, 0.13], xiOf[2.89, 0.11]};
(* the Rust table: case, both (1: quasi-particles and zeugons together give 0.120; 0: quasi-particles alone), xi_h,
   factor on the conversion, factor on the pair annihilation, M (GeV), Omega_q h^2, Omega_z h^2, Lambda_UV (GeV),
   overshoot; cases 1-5 are the two-component masses of ZR09 (full system), 6-7 two-component at the ACT bounds (full
   system), 8-9 quasi-particles alone there (no zeugons made by annihilation), 10 the benchmark with the Sommerfeld
   factors (full system) *)
r2X = rdCSV["two_component_extra.csv"];
lamW = r2X[[All, 6]]/delta; ovW = overF[lamW];
devLam = Max[Abs[lamW/r2X[[All, 9]] - 1]]; devOv = Max[Abs[ovW/r2X[[All, 10]] - 1]];
devXi = Max[Abs[r2X[[6 ;; 9, 3]] - Join[xiAct, xiAct]]];
devSf = Max[Abs[r2X[[10, {4, 5}]]/{sZQ, sZZ} - 1]];
(* IDA at the Rust masses of cases 6-10 *)
res13 = Table[Module[{rw = r2X[[i]], rs}, rs = relic[rw[[6]], rw[[3]], rw[[4]], rw[[5]], If[rw[[2]] == 1, 1, 0]];
     {If[rw[[2]] == 1, rs["Oq"] + rs["Oz"], rs["Oq"]], rs["Oz"]/(rs["Oq"] + rs["Oz"])}], {i, 6, 10}];
dev13 = Max[Abs[res13[[All, 1]]/0.12 - 1]];
(* the two-component benchmark xi_h = 0.5: zeugon mass, decay constant, one partial wave at 1000 km/s *)
mB2 = r2C[[First[Flatten[Position[r2C[[All, 1]], _?(Abs[# - 0.5] < 1*^-9 &)]]], 2]];
kU2 = mB2/2 1000./cKms; sigU2 = 4 Pi/(kU2^2 mB2) hbarc^2/gramPerGeV;
(* the zeugons, most of this dark matter: two identical zeugons (k = M_zeta v/2), whose symmetrized
   amplitude is at most twice that of one partial wave, sigma <= 16 pi/k^2; a zeugon on a quasi-particle (k = mu v,
   mu = M M_zeta/(M + M_zeta)), sigma <= 4 pi/k^2; both per unit mass of the zeugon, the lighter partner *)
mzB2 = mZ mB2; kZZ = mzB2/2 1000./cKms; sigZZ = 16 Pi/(kZZ^2 mzB2) hbarc^2/gramPerGeV;
muZQ = mB2 mzB2/(mB2 + mzB2); kZQ = muZQ 1000./cKms; sigZQ = 4 Pi/(kZQ^2 mzB2) hbarc^2/gramPerGeV;
(* the Born transfer cross-section of zeugon exchange between the vector charges of two quasi-particles,
   sigma_T = (8 pi alpha_V^2/(M^2 v^4)) [ln(1 + R^2) - R^2/(1 + R^2)], alpha_V = alpha_zeta QV^2 = g^2 QV^2/(4 pi),
   R = M v/M_zeta = v/(M_zeta/M), per unit mass in cm^2/g; R^2 is about 6e-5, so the bracket (about R^4/2) is evaluated
   with 30 digits to avoid the cancellation *)
aV = gZ^2 qV^2/(4 Pi);
bornW[m_] := Module[{v = SetPrecision[1000/cKms, 30], r2, mm = SetPrecision[m, 30], ae = SetPrecision[aV, 30]},
   r2 = (v/SetPrecision[mZ, 30])^2;
   N[8 Pi ae^2/(mm^2 v^4) (Log[1 + r2] - r2/(1 + r2))/mm SetPrecision[hbarc, 30]^2/SetPrecision[gramPerGeV, 30]]];
bornB2 = bornW[mB2]; bornQ = bornW[mB];
(* a value agrees with a printed number in the form 1.234e5 when it rounds to it *)
sciOK[val_, str_String] := Module[{p = StringSplit[str, "e"]},
   Abs[val - toNum[str]] <= 0.5 10.^(toNum[p[[2]]] - StringLength[Last[StringSplit[p[[1]], "."]]]) (1 + 1*^-9)];
z12 = First[Select[StringSplit[repText, "\n"], StringStartsQ[#, "CHECK ZR12-rs"] &]];
g12[pat_] := First[StringCases[z12, pat]];
p12 = <|
   "lam" -> StringSplit[g12["Lambda_UV = M/Delta = " ~~ x : Shortest[__] ~~ " GeV at xi_h" :> x], ", "],
   "rho" -> g12["rho_DE = " ~~ x : nstr ~~ " eV^4" :> x],
   "ov" -> StringSplit[g12["in size by " ~~ x : Shortest[__] ~~ " (rho_DE" :> x], ", "],
   "xi" -> {g12["xi_h <= " ~~ x : nstr ~~ " (N_eff = 2.86" :> x], g12["and " ~~ x : nstr ~~ " (2.89" :> x]},
   "mz" -> g12["M_zeta = " ~~ x : nstr ~~ " GeV, F" :> x], "fd" -> g12["GeV, F = " ~~ x : nstr ~~ " GeV, one" :> x],
   "k" -> g12["(k = " ~~ x : nstr ~~ " GeV)" :> x], "sig" -> g12["sigma/M <= " ~~ x : nstr ~~ " cm^2/g" :> x],
   "kzz" -> g12["for two zeugons (k = " ~~ x : nstr ~~ " GeV" :> x],
   "szz" -> g12["16 pi/k^2) sigma/M_zeta <= " ~~ x : nstr ~~ " cm^2/g" :> x],
   "kzq" -> g12["on a quasi-particle (k = " ~~ x : nstr ~~ " GeV" :> x],
   "szq" -> g12["reduced mass) sigma/M_zeta <= " ~~ x : nstr ~~ " cm^2/g" :> x],
   "fr" -> {g12["(zeugon fraction " ~~ x : nstr ~~ ", " :> x], g12["(zeugon fraction " ~~ nstr ~~ ", " ~~ x : nstr ~~ ";" :> x],
     g12["of the tree-level value, zeugon fraction " ~~ x : nstr ~~ ")" :> x]},
   "rat" -> g12["GeV (" ~~ x : nstr ~~ " of the tree-level value" :> x],
   "born" -> g12["sigma_T/M = " ~~ x : nstr ~~ " cm^2/g" :> x], "bpar" -> g12["alpha_V M/M_zeta = " ~~ x : nstr ~~ ";" :> x],
   "aV" -> g12["alpha_V = alpha_zeta QV^2 = " ~~ x : nstr ~~ "," :> x],
   "bornQ" -> g12["GeV " ~~ x : nstr ~~ " cm^2/g, as printed" :> x],
   "tRec" -> g12["T = " ~~ x : nstr ~~ " eV, g_s" :> x], "nrat" -> g12["number at most " ~~ x : nstr ~~ " times the axions" :> x],
   "frac" -> g12["keep at most the fraction " ~~ x : nstr ~~ " of the dark" :> x],
   "fracs" -> StringSplit[g12["per solution " ~~ x : Shortest[__] ~~ ")" ~~ EndOfString :> x], ", "]|>;
okPrint = And[
   And @@ MapThread[sciOK, {lamW[[1 ;; 5]], p12["lam"]}], sciOK[rhoDE, p12["rho"]],
   And @@ MapThread[sciOK, {ovW[[1 ;; 5]], p12["ov"]}], And @@ MapThread[decOK, {xiAct, p12["xi"]}],
   sciOK[mZ mB2, p12["mz"]], sciOK[fF mB2, p12["fd"]], decOK[kU2, p12["k"]], sciOK[sigU2, p12["sig"]],
   decOK[r2X[[10, 6]]/mB2, p12["rat"]], sciOK[bornB2, p12["born"]], decOK[aV/mZ, p12["bpar"]], decOK[aV, p12["aV"]],
   sciOK[bornQ, p12["bornQ"]],
   (* the zeugon fractions come from two different integrations (IDA here, CVODE in Rust): agreement to 1e-6
      beyond the printed 4 digits *)
   And @@ MapThread[Abs[#1 - toNum[#2]] <= 0.5*^-4 + 1*^-6 &, {res13[[{1, 2, 5}, 2]], p12["fr"]}]];
(* the share of the dark entropy that the relic quasi-particles and zeugons keep.  Delta N_eff = 0.5012 xi_h^4 counts
   the whole dark entropy in the axion; the relic particles, once out of equilibrium, keep at most the entropy of the
   same non-relativistic gas in equilibrium at the dark temperature, n [5/2 + ln(g (m T_d/(2 pi))^(3/2)/n)]
   (Sackur-Tetrode), which grows as T_d falls; evaluated at the release of the microwave background (z_* = 1089.9),
   with T_d from g_ds T_d^3/(g_s T^3) = 9 xi_h^3/106.75 and g_ds = 1.  The relic densities are those of the IDA
   solves of ZR09-wl at the five two-component masses (full system). *)
tRec = t0 (1 + 1089.9); gsRec = gsL[Log[tRec]]; sRec = 2 Pi^2/45 gsRec tRec^3;
entW = Table[Module[{m = r2C[[i, 2]], rat = 9 r2C[[i, 1]]^3/106.75, oq, oz, yq, yz, td, st},
     oq = tot2[[i, 1]] (1 - tot2[[i, 4]]); oz = tot2[[i, 1]] tot2[[i, 4]];
     yq = oq/(4 m s0O); yz = oz/(mZ m s0O); td = tRec (gsRec rat)^(1/3);
     st[y_, g_, mass_] := y sRec (5/2 + Log[g (mass td/(2 Pi))^(3/2)/(y sRec)]);
     {(4 yq + yz) sRec/(Zeta[3]/Pi^2 td^3), (4 st[yq, 2, m] + st[yz, 3, mZ m])/(rat sRec)}], {i, Length[r2C]}];
(* agreement with a printed number 1.234e-9 to half a unit of its last digit, plus 1e-6 of the value for the
   different integrators (IDA here, CVODE in Rust) *)
relOK[val_, str_String] := Module[{p = StringSplit[str, "e"]},
   Abs[val - toNum[str]] <= 0.5 10.^(toNum[p[[2]]] - StringLength[Last[StringSplit[p[[1]], "."]]]) + 1*^-6 Abs[val]];
entOK = And[Max[entW[[All, 2]]] < 1*^-6, relOK[tRec 10.^9, p12["tRec"]], relOK[Max[entW[[All, 1]]], p12["nrat"]],
   relOK[Max[entW[[All, 2]]], p12["frac"]], Length[p12["fracs"]] == 5, And @@ MapThread[relOK, {entW[[All, 2]], p12["fracs"]}]];
okUZ = And[decOK[kZZ, p12["kzz"]], sciOK[sigZZ, p12["szz"]], decOK[kZQ, p12["kzq"]], sciOK[sigZQ, p12["szq"]],
   sigU2 < 1, sigZZ < 1, sigZQ < 1];
check["ZR13-wl", okUZ && devLam < 1*^-9 && devOv < 1*^-8 && devXi < 1*^-9 && devSf < 1*^-5 && dev13 < 2*^-4 && okPrint && nFail == 0 && cVac < 0 && bornB2 < 1 && entOK,
  "two-component dark matter (full system): Lambda_UV = M/Delta = " <> fl[lamW[[1 ;; 5]], 6] <> " GeV; rho_DE = " <>
   fe[rhoDE, 5] <> " eV^4; the vacuum energy " <> fe[cVac, 5] <> " Lambda_UV^4 exceeds it in size by " <> fl[ovW[[1 ;; 5]], 4] <>
   "; ACT DR6 (Solve on the quartic): xi_h <= " <> fl[xiAct, 6] <> "; with IDA at the Rust masses there, quasi-particles " <>
   "and zeugons together give " <> fl[res13[[1 ;; 2, 1]], 8] <> " (M = " <> fl[r2X[[6 ;; 7, 6]], 6] <> " GeV, zeugon fraction " <>
   fl[res13[[1 ;; 2, 2]], 5] <> "; Lambda_UV = " <> fl[lamW[[6 ;; 7]], 5] <> " GeV, overshoot " <> fl[ovW[[6 ;; 7]], 4] <>
   ") and the quasi-particles alone " <> fl[res13[[3 ;; 4, 1]], 8] <> " (M = " <> fl[r2X[[8 ;; 9, 6]], 6] <> " GeV); benchmark M = " <>
   fe[mB2, 6] <> " GeV: M_zeta = " <> fe[mZ mB2, 6] <> " GeV, F = " <> fe[fF mB2, 6] <> " GeV, k = " <> fe[kU2, 6] <>
   " GeV at 1000 km/s, sigma/M <= " <> fe[sigU2, 6] <> " cm^2/g; two zeugons: k = " <> fe[kZZ, 6] <> " GeV, " <>
   "sigma/M_zeta <= 16 pi/(k^2 M_zeta) = " <> fe[sigZZ, 6] <> " cm^2/g; a zeugon on a quasi-particle: k = " <> fe[kZQ, 6] <>
   " GeV, sigma/M_zeta <= 4 pi/(k^2 M_zeta) = " <> fe[sigZQ, 6] <> " cm^2/g (Rust " <> p12["szz"] <> ", " <> p12["szq"] <>
   "): " <> tf[okUZ] <> "; Born transfer cross-section of zeugon exchange " <>
   "sigma_T/M = " <> fe[bornB2, 6] <> " cm^2/g (alpha_V = alpha_zeta QV^2 = " <> fe[aV, 6] <> ", Born parameter " <>
   "alpha_V M/M_zeta = " <> fe[aV/mZ, 6] <> "; at M = " <>
   fe[mB, 6] <> " GeV " <> fe[bornQ, 6] <> " cm^2/g); with the Sommerfeld factors of ZR11-wl on both rates (" <>
   fl[{sZQ, sZZ}, 7] <> "; Rust used " <> fl[r2X[[10, {4, 5}]], 7] <> ") the relic at the Rust mass " <> fe[r2X[[10, 6]], 6] <>
   " GeV is " <> fe[res13[[5, 1]], 8] <> " (zeugon fraction " <> fe[res13[[5, 2]], 5] <> "); largest relative differences " <>
   "from the Rust table: Lambda_UV " <> fe[devLam, 2] <> ", overshoot " <> fe[devOv, 2] <> ", xi_h " <> fe[devXi, 2] <>
   " (absolute); from 0.120: " <> fe[dev13, 2] <> "; every number printed by Rust in ZR12-rs is reproduced: " <> tf[okPrint] <>
   "; when the microwave background is released (T = " <> fe[tRec 10.^9, 5] <> " eV, g_s = " <> fe[gsRec, 5] <> ") the relic " <>
   "quasi-particles and zeugons of the IDA solutions number at most " <> fe[Max[entW[[All, 1]]], 4] <> " times the axions and " <>
   "keep at most the fraction " <> fe[Max[entW[[All, 2]]], 4] <> " of the dark entropy (per solution " <> fl[entW[[All, 2]], 4] <>
   "; Rust " <> p12["nrat"] <> ", " <> p12["frac"] <> "): " <> tf[entOK]];
lap["ZR13"];

(* ================================================================== ZR14-wl  width of the relative amplitude mode *)
(* chi (rest frame, mass m) -> zeta(k, e) a(q) through the coupling -(2 M_z/F) chi Z.da of ZR01-wl:
   M = (2 M_z/F) e(k).q (the factor i and the sign dropped).  The sum over the three polarizations of the zeugon is
   q_mu P^{mu nu} q_nu with the projector projV (upper indices) and q_mu = eta.q; Gamma = (|k|/(8 pi m^2)) Sum|M|^2
   for two different particles.  chi is odd under charge conjugation, so it has no coupling to a a or to Z Z. *)
kkR = (mcy^2 - mzy^2)/(2 mcy);
kvR = {(mcy^2 + mzy^2)/(2 mcy), 0, 0, kkR}; qvR = {kkR, 0, 0, -kkR};
sumR = (2 mzy/fy)^2 (eta . qvR) . projV[kvR, mzy] . (eta . qvR);
gamRel = kkR/(8 Pi mcy^2) sumR;
okR = Simplify[gamRel - (mcy^2 - mzy^2)^3/(16 Pi fy^2 mcy^3), Assumptions -> {mcy > mzy > 0, fy > 0}] === 0;
okR2 = Simplify[gamRel - 2 mcy^3/(32 Pi fy^2) (1 - mzy^2/mcy^2)^3, Assumptions -> {mcy > mzy > 0, fy > 0}] === 0;
(* equivalence: for a massless zeugon at fixed F the width equals the one computed from the eaten phase G, coupled by
   (2/F) chi dG.da; G and a are massless, so k.q = m^2/2 and M = (2/F)(m^2/2) *)
gamGold = (mcy/2)/(8 Pi mcy^2) ((2/fy) mcy^2/2)^2;
okRG = Simplify[Limit[gamRel, mzy -> 0] - gamGold, Assumptions -> {mcy > 0, fy > 0}] === 0;
relM = gamRel /. {mcy -> mC, mzy -> mZ, fy -> fF};           (* units of M; m_chi = m_sigma *)
relNum = gamRel /. {mcy -> msL, mzy -> mzL, fy -> fL};       (* units of the cutoff *)
rRelM = grab["gives Gamma(chi -> zeta a) = " ~~ x : nstr ~~ " M against" :> x];
rRelS = {First[StringCases[repText, "in units of the cutoff Gamma(chi -> zeta a) = " ~~ x : nstr ~~ "," :> x]],
   First[StringCases[repText, "Gamma/m_chi = " ~~ x : nstr ~~ ";" :> x]]};
check["ZR14-wl", okR && okR2 && okRG && Abs[relM/rRelM - 1] < 1*^-11 && decOK[relNum, rRelS[[1]]] && decOK[relNum/msL, rRelS[[2]]],
  "relative amplitude mode: the covariant polarization sum gives, in closed form, Gamma(chi -> zeta a) = " <>
   "(m^2 - M_z^2)^3/(16 pi F^2 m^3) = 2 Gamma(sigma -> a a)(1 - M_z^2/m^2)^3: " <> tf[okR && okR2] <> "; its limit for " <>
   "a massless zeugon equals the width computed from the eaten phase, (2/F) chi dG.da: " <> tf[okRG] <> "; " <>
   fe[relM, 13] <> " M (Rust " <> fe[rRelM, 13] <> "); in units of the cutoff " <> fe[relNum, 6] <> " and Gamma/m_chi = " <>
   fe[relNum/msL, 6] <> " (Rust " <> StringRiffle[rRelS, ", "] <> ")"];
lap["ZR14"];

(* ================================================================== ZR15-wl  annihilation of the quasi-particles *)
(* Psi(p1) Psibar(p2) -> zeta(k1) zeta(k2) and -> zeta(k1) a(k2) with both quasi-particles at rest (M = 1), in closed
   form.  The matrices of the amplitudes vbar(p2) Gamma u(p1), from the couplings of ZR01-wl:
     zeta zeta:  -g^2 [ e2/ Q (p1/ - k1/ + 1) e1/ Q/(t - 1) + e1/ Q (p1/ - k2/ + 1) e2/ Q/(u - 1) ] + cS (e1.e2),
     zeta a:     -g y [ gamma5 (p1/ - k1/ + 1) e/ Q/(t - 1) + e/ Q (p1/ - k2/ + 1) gamma5/(u - 1) ] + cC (e.k2),
   Q = qv - qa gamma5; cS and cC stand for the s-channel sigma and chi (coupling times propagator, complex) and are
   kept as symbols, to show that they drop out at threshold.  Sum over spins: Tr[(p1/ - 1) Gamma (p1/ + 1) Gammabar],
   Gammabar = gamma0 Gamma^dagger gamma0 (the other symbols are real).  Explicit polarization vectors along z: two
   transverse and the longitudinal (|k|, 0, 0, +-E)/M_z.  sigma v = p_f |Mbar|^2 S/(32 pi), |Mbar|^2 = (1/4) Sum|M|^2,
   S = 1/2 for two zeugons. *)
pT = {1, 0, 0, 0};
qM = qvs id4 - qas gm5;
lpT = slash[pT] - id4; rpT = slash[pT] + id4;
conjM[mat_] := gm0 . ((Transpose[mat] /. Complex[a_, b_] :> Complex[a, -b]) /. {cS -> cSc, cC -> cCc}) . gm0;
spinSum[mat_] := Simplify[Tr[lpT . mat . rpT . conjM[mat]], Assumptions -> {0 < mzs < 1}];
kfZ = Sqrt[1 - mzs^2]; k1Z = {1, 0, 0, kfZ}; k2Z = {1, 0, 0, -kfZ};
gamZZ[e1_, e2_] := -gs^2 (slash[e2] . qM . (slash[pT - k1Z] + id4) . slash[e1] . qM/(mdot[pT - k1Z, pT - k1Z] - 1) +
      slash[e1] . qM . (slash[pT - k2Z] + id4) . slash[e2] . qM/(mdot[pT - k2Z, pT - k2Z] - 1)) + cS mdot[e1, e2] id4;
polZ1 = {{0, 1, 0, 0}, {0, 0, 1, 0}, {kfZ, 0, 0, 1}/mzs}; polZ2 = {{0, 1, 0, 0}, {0, 0, 1, 0}, {kfZ, 0, 0, -1}/mzs};
tabZZ = Table[spinSum[gamZZ[polZ1[[i]], polZ2[[j]]]], {i, 3}, {j, 3}];
e1A = (4 + mzs^2)/4; kfA = (4 - mzs^2)/4; k1A = {e1A, 0, 0, kfA}; k2A = {kfA, 0, 0, -kfA};
gamZA[e_] := -gs ys (gm5 . (slash[pT - k1A] + id4) . slash[e] . qM/(mdot[pT - k1A, pT - k1A] - 1) +
      slash[e] . qM . (slash[pT - k2A] + id4) . gm5/(mdot[pT - k2A, pT - k2A] - 1)) + cC mdot[e, k2A] id4;
polA = {{0, 1, 0, 0}, {0, 0, 1, 0}, {kfA, 0, 0, e1A}/mzs};
tabZA = Table[spinSum[gamZA[polA[[i]]]], {i, 3}];
okSch = FreeQ[{tabZZ, tabZA}, cS | cSc | cC | cCc];
(* the parts of sigma v: two transverse zeugons, one transverse and one longitudinal, two longitudinal; zeta a with a
   transverse and with a longitudinal zeugon *)
svZZparts = Simplify[kfZ/(4 32 Pi) (1/2) {Total[tabZZ[[1 ;; 2, 1 ;; 2]], 2], Total[tabZZ[[1 ;; 2, 3]]] +
       Total[tabZZ[[3, 1 ;; 2]]], tabZZ[[3, 3]]}, Assumptions -> {0 < mzs < 1}];
svZAparts = Simplify[kfA/(4 32 Pi) {tabZA[[1]] + tabZA[[2]], tabZA[[3]]}, Assumptions -> {0 < mzs < 1}];
(* the two-photon limit: qa = 0, M_z -> 0 gives pi alpha^2 with alpha = g^2/(4 pi) *)
okQED = Simplify[Limit[Total[svZZparts] /. {qas -> 0, qvs -> 1}, mzs -> 0] - Pi (gs^2/(4 Pi))^2] === 0;
(* Psi Psibar -> a(k1) a(k2) at rest: with the pseudoscalar coupling y gamma5 and the contact vertex y/F = y^2 (F = 1/y
   in units of M) of the second-order term of the mass term, and with the derivative coupling
   (d_mu a/(2F)) Psibar gamma^mu gamma5 Psi of the redefined field (vertex -(y/2) k/ gamma5); cS stands for the
   s-channel sigma.  Both spin sums must vanish: the pair at rest is in an s wave, which two axions cannot be. *)
k1a = {1, 0, 0, 1}; k2a = {1, 0, 0, -1};
gamAAps = ys^2 (gm5 . (slash[pT - k1a] + id4) . gm5/(mdot[pT - k1a, pT - k1a] - 1) +
      gm5 . (slash[pT - k2a] + id4) . gm5/(mdot[pT - k2a, pT - k2a] - 1)) + (ys^2 + cS) id4;
gamAAdv = (ys^2/4) (slash[k2a] . gm5 . (slash[pT - k1a] + id4) . slash[k1a] . gm5/(mdot[pT - k1a, pT - k1a] - 1) +
      slash[k1a] . gm5 . (slash[pT - k2a] + id4) . slash[k2a] . gm5/(mdot[pT - k2a, pT - k2a] - 1)) + cS id4;
svAA = {spinSum[gamAAps], spinSum[gamAAdv]};
okAA = svAA === {0, 0};
(* the model: y = M/F and M_z = g F, so y = g/M_z in units of M *)
svModel = Simplify[{svZZparts, svZAparts} /. ys -> gs/mzs, Assumptions -> {0 < mzs < 1}];
numZZ = svZZparts /. {gs -> gZ, mzs -> mZ, qvs -> qV, qas -> qA};
numZA = svZAparts /. {gs -> gZ, ys -> yY, mzs -> mZ, qvs -> qV, qas -> qA};
svTree = Total[numZZ] + Total[numZA];
(* the closed forms used by the Boltzmann equations (cAnnParts) against the symbolic traces *)
devCF = Max[Abs[{numZZ[[1]], numZZ[[2]], Total[numZA]}/cAnnParts - 1]];
(* the estimate pi (2 alpha_zeta)^2/M^2, alpha_zeta = g^2/(4 pi) *)
svEst = Pi (2 gZ^2/(4 Pi))^2; xTree = svTree/svEst;
rZZs = First[StringCases[repText, "threshold sigma v: Psi Psibar -> zeta zeta " ~~ x : nstr ~~ "/M^2" :> x]];
rZZparts = First[StringCases[repText, "(two transverse zeugons " ~~ a : nstr ~~ ", one transverse and one longitudinal " ~~
      b : nstr ~~ "," :> {a, b}]];
rZAs = First[StringCases[repText, "Psi Psibar -> zeta a " ~~ x : nstr ~~ "/M^2" :> x]];
rTot = First[StringCases[repText, "together c_ann = " ~~ x : nstr ~~ "/M^2 (the dark-matter program prints " ~~ Shortest[__] ~~
      "; " ~~ y : nstr ~~ " times the estimate" :> {x, y}]];
(* the fractions of the two channels and the zeugons made per annihilation at rest *)
bZZ = Total[numZZ]/svTree; bZA = Total[numZA]/svTree; nZeta = 2 bZZ + bZA;
rFrac = First[StringCases[repText, "fractions " ~~ a : nstr ~~ " (zeta zeta) and " ~~ b : nstr ~~ " (zeta a), so " ~~
      c : nstr ~~ " zeugons" :> {a, b, c}]];
okNum = decOK[Total[numZZ], rZZs] && decOK[numZZ[[1]], rZZparts[[1]]] && decOK[numZZ[[2]], rZZparts[[2]]] &&
   decOK[Total[numZA], rZAs] && decOK[svTree, rTot[[1]]] && decOK[xTree, rTot[[2]]] && Abs[numZZ[[3]]] < 1*^-12 &&
   Abs[numZA[[2]]] < 1*^-12 && decOK[bZZ, rFrac[[1]]] && decOK[bZA, rFrac[[2]]] && decOK[nZeta, rFrac[[3]]];
(* the quasi-particles alone at xi_h = 0.5 (no zeugons made by annihilation): the Rust masses must give Omega h^2 =
   0.120 (IDA) with the tree-level value and with the estimate *)
mTreeStr = First[StringCases[repText, "Omega h^2 = 0.120 at M = " ~~ x : nstr ~~ " GeV with the threshold value of the tree level" :> x]];
mEstStr = First[StringCases[repText, "and at M = " ~~ x : nstr ~~ " GeV with the estimate" :> x]];
oqTree = relic[toNum[mTreeStr], 0.5, 0., 1., 0]["Oq"];
oqEst = Block[{svQ = Function[mm, svEst/mm^2]}, relic[toNum[mEstStr], 0.5, 0., 1., 0]]["Oq"];
check["ZR15-wl", okSch && okQED && okAA && okNum && devCF < 1*^-12 && Abs[oqTree/0.12 - 1] < 1*^-4 && Abs[oqEst/0.12 - 1] < 1*^-4,
  "annihilation of the quasi-particles at rest in closed form (units of M): the s-channel sigma and chi drop out at " <>
   "threshold: " <> tf[okSch] <> "; the two-photon limit (QA = 0, M_z -> 0) is pi alpha^2: " <> tf[okQED] <>
   "; the spin sums of a a at threshold (pseudoscalar coupling with contact vertex, derivative coupling) = " <>
   ToString[InputForm[svAA]] <>
   "; sigma v of zeta zeta {two transverse, one longitudinal, two longitudinal} = " <> ToString[InputForm[svZZparts]] <>
   "; of zeta a {transverse, longitudinal} = " <> ToString[InputForm[svZAparts]] <> "; with y = g M/M_z: " <>
   ToString[InputForm[svModel]] <> "; in the vacuum of set A " <> fl[numZZ, 7] <> " and " <> fl[numZA, 7] <>
   ", together c_ann = " <> fe[svTree, 7] <> "/M^2, equal to the closed forms used by the Boltzmann equations to " <>
   fe[devCF, 2] <> ", " <> fe[xTree, 6] <> " times the estimate pi (2 alpha_zeta)^2/M^2 = " <> fe[svEst, 6] <> "/M^2 (Rust " <> rZZs <> ", " <>
   StringRiffle[rZZparts, ", "] <> ", " <> rZAs <> ", " <> StringRiffle[rTot, ", "] <> "); fractions " <> fe[bZZ, 6] <>
   " and " <> fe[bZA, 6] <> ", " <> fe[nZeta, 6] <> " zeugons per annihilation (Rust " <> StringRiffle[rFrac, ", "] <>
   "); the quasi-particles alone at " <>
   "xi_h = 0.5 and the Rust mass " <> mTreeStr <> " GeV with this cross-section: Omega_q h^2 = " <> fe[oqTree, 8] <>
   "; at the Rust mass " <> mEstStr <> " GeV with the estimate: " <> fe[oqEst, 8] <> " (IDA)"];
lap["ZR15"];

(* ================================================================== figure: yields at the benchmark *)
(* the full system (conversion and the zeugons made by annihilation) and, for comparison, the zeugons from their own
   annihilation alone (no conversion, no zeugons made by annihilation) *)
oi = {RGBColor[0, 114/255, 178/255], RGBColor[213/255, 94/255, 0], RGBColor[0, 158/255, 115/255],
   RGBColor[204/255, 121/255, 167/255], RGBColor[230/255, 159/255, 0], RGBColor[86/255, 180/255, 233/255], Black};
sub[a_, b_] := Subscript[a, b];
nGrid[res_] := Subdivide[0., res["n2"], 700];
curves = Module[{stC = stateAt[resFull, #] & /@ nGrid[resFull], stN = stateAt[resNC, #] & /@ nGrid[resNC], eqC},
   (* equilibrium yields only where they are on the plot (x below xmax), so that no exponential underflows *)
   eqC[gq_, mass_, xmax_] := With[{pts = Select[stC, #[[1]] < xmax &]},
     Transpose[{pts[[All, 1]], Exp[lnYeq[gq, mass, #[[5]], #[[4]]] & /@ pts]}]];
   {Transpose[{stC[[All, 1]], Exp[stC[[All, 2]]]}], eqC[2, mB, 60],
    Transpose[{stC[[All, 1]], Exp[stC[[All, 3]]]}],
    Transpose[{stN[[All, 1]], Exp[stN[[All, 3]]]}], eqC[3, mZ mB, 150]}];
rustPts = With[{tr = rTR[[1 ;; -1 ;; 25]]}, {Transpose[{tr[[All, 1]], Exp[tr[[All, 7]]]}],
    Transpose[{tr[[All, 1]], Exp[tr[[All, 8]]]}], Transpose[{tr[[All, 1]], Exp[tr[[All, 6]]]}]}];
rustMk = {{"\[EmptyCircle]", 9}, {"\[EmptySquare]", 9}, {"\[EmptyDiamond]", 9}};
(* every axis label as a power of ten; unlabelled minor ticks at each decade (x) *)
xTk = Join[Table[{10.^k, Superscript[10, k]}, {k, 1, 5}], Flatten[Table[{j 10.^k, "", {0.006, 0}}, {k, 0, 4}, {j, 2, 9}], 1]];
yTk = Join[Table[{10.^k, Superscript[10, k]}, {k, -15, -3, 3}],
   Table[{10.^k, "", {0.006, 0}}, {k, Complement[Range[-16, -2], Range[-15, -3, 3]]}]];
fig = Show[
   ListLogLogPlot[curves, Joined -> True, PlotRange -> {{3, 1.*^5}, {1.*^-16, 1.*^-2}},
    PlotStyle -> {Directive[oi[[1]], Thick], Directive[oi[[1]], Dotted], Directive[oi[[2]], Thick],
      Directive[oi[[3]], Thick, Dashed], Directive[oi[[2]], Dotted]},
    PlotLegends -> Placed[LineLegend[{"quasi-particles (one species)", "quasi-particles, equilibrium",
        "zeugons, full system", "zeugons, own annihilation only", "zeugons, equilibrium"}], {0.72, 0.74}],
    Frame -> True, FrameTicks -> {{yTk, None}, {xTk, None}}, FrameLabel -> {Row[{"x = M/", sub["T", "d"]}], "yield Y = n/s"},
    BaseStyle -> {FontFamily -> "DejaVu Sans", FontSize -> 11}, ImageSize -> 520],
   ListLogLogPlot[rustPts, PlotStyle -> Black, PlotMarkers -> rustMk,
    PlotLegends -> Placed[PointLegend[{Black, Black, Black}, {"Rust: quasi-particles", "Rust: zeugons, full system",
        "Rust: zeugons, own annihilation only"}, LegendMarkers -> rustMk], {0.72, 0.42}]]];
figPath = FileNameJoin[{root, "figures", "dmde", "fig_zeugon_yields.pdf"}];
Export[figPath, fig];
note["# figure: figures/dmde/fig_zeugon_yields.pdf (lines: Wolfram IDA; open markers: every 25th point of the Rust trajectories)"];
lap["figure"];

note["# run time " <> ToString[Round[AbsoluteTime[] - tStart, 0.1]] <> " s"];
AppendTo[out, "# SUMMARY " <> ToString[np] <> " PASS, " <> ToString[nf] <> " FAIL"];
Export[FileNameJoin[{root, "reports", "zrelic_wolfram.txt"}], StringRiffle[out, "\n"] <> "\n", "Text"];
Print[StringRiffle[out, "\n"]];
