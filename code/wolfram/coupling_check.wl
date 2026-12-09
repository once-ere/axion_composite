(* ::Package:: *)
(* coupling_check.wl -- PROJECT axion_composite, Stage 5B: exact checks, in the Wolfram Language, of the coupling of
   the dark spinor to Lord's gauge field of gravitation: the covariant derivative and its covariance, the current, the
   square of the Dirac operator, the Einstein-Cartan torsion and the four-fermion interaction it leaves, its Fierz form
   in the pair channels, its Hartree-Fock mean value, the energy-momentum tensors, the Dirac operator in the flat
   Friedmann-Lemaitre-Robertson-Walker (FLRW) universe and the Einstein tensor of the two examples.

   WHY A SECOND PROGRAM.  code/python/coupling_check.py checks the same statements in floating-point arithmetic at
   random points.  This program repeats them in EXACT arithmetic and, where it can, as identities in symbols:
     * Lorentz generators: the infinitesimal transformation with symbolic parameters; the finite one by the Cayley
       transform S = (1 + X)(1 - X)^-1 of a rational element X of the Lie algebra (Python: the matrix exponential);
     * covariance and the pure gauge: the Cayley transform with exact rational data and the closed formula
       Omega_mu = -2 (1 - X)^-1 (d_mu X) (1 + X)^-1 (Python: products of exponentials on jets);
     * the curved-space checks: exact Taylor polynomials of degree 2 with rational coefficients (Python: floating
       point); the decoupling of the non-axial contortion and the elimination of the contortion as polynomial
       identities in the symbols of two spinors (Python: random spinors);
     * the Fierz forms: the full 256 x 256 linear system solved by LinearSolve (Python: orthogonal projection);
     * Hartree-Fock, energy-momentum tensors, FLRW and static Einstein tensors: identities in symbols, with the scale
       factor, the potential and the mass function as undetermined functions; and the sign of the Friedmann equation
       from the minisuperspace action.
   A relation PASSES only if its residual is exactly 0; where a sign is determined, the wrong sign must leave an exactly
   non-zero residual.

   CONVENTIONS (the same as the Python program).  eta = diag(1,-1,-1,-1), epsilon_(0123) = +1; chiral basis
   gamma^a = [[0, sigma^a], [sigmabar^a, 0]]; gch = i gamma^0 gamma^1 gamma^2 gamma^3 = diag(-1,-1,1,1);
   C = i gamma^2 gamma^0; Sing = C gch; gamma^(ab) = (1/2)[gamma^a, gamma^b].  Indices run 1..4 for 0..3.
   e[[a, mu]] = E^a_mu, ei[[mu, a]] = E_a^mu; w[[mu, a, b]] = w_mu^a_b with nabla_mu V^a = d_mu V^a + w_mu^a_b V^b and
   nabla_mu psi = d_mu psi + (1/4) w_(mu ab) gamma^(ab) psi; chr[[nu, mu, lam]] = Gamma^nu_(mu lam).  Curvature of
   Landau and Lifshitz: R^rho_(sigma mu nu) = d_mu Gamma^rho_(nu sigma) - ..., R_(sigma nu) = R^rho_(sigma rho nu).
   A contortion K[[c, a, b]] = K_c^a_b enters as w_mu^a_b -> w_mu^a_b + E^c_mu K_c^a_b.

   CHECKS (each line "CHECK <id>-wl PASS|FAIL <text>"; the identifiers are those of the Python program):
     GC01 GC02 GC03 GC03b GC04 GC05a GC05b GC06a GC06b GC07a GC07b GC08 GC09 GC10 GC11 GC11b GC12
   HOW TO RUN:  wolframscript -file code/wolfram/coupling_check.wl        (writes reports/coupling_wolfram.txt)
*)

root = FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
t0 = AbsoluteTime[];
out = {"# coupling_check.wl (Wolfram Language): Stage 5B, exact checks of the coupling of the dark spinor to gravity: covariant derivative, covariance, current, square of the Dirac operator, Einstein-Cartan torsion and the Hehl-Datta interaction, Fierz form, Hartree-Fock mean value, energy-momentum tensors, FLRW and static Einstein tensors, strengths",
   "# Exact arithmetic: identities in symbols, Cayley transforms, exact Taylor polynomials of degree 2, LinearSolve for the Fierz forms; independent of code/python/coupling_check.py"};
npass = 0; nfail = 0;
check[id_, ok_, text_] := (If[TrueQ[ok], npass++, nfail++];
   AppendTo[out, "CHECK " <> id <> "-wl " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text]; Print[Last[out]]);
zz[e_] := AllTrue[Flatten[{e}], Simplify[#] === 0 &];                     (* exactly zero *)
nz[e_] := Max[Abs[N[Flatten[{e}]]]];                                       (* size of an exact residual *)
fmt[x_] := ToString[NumberForm[N[x], {6, 3}]];                             (* an O(1) number, three decimals *)
sci[x_] := Module[{ex = Floor[Log10[Abs[N[x]]]]},                          (* a number as m.mmme-k, one line *)
   ToString[NumberForm[N[x/10^ex], {4, 3}]] <> "e" <> ToString[ex]];
lin[x_] := ToString[x, InputForm];                                          (* exact numbers and lists, one line *)

(* ---------------------------------------------------------------- Dirac matrices *)
eta = DiagonalMatrix[{1, -1, -1, -1}];
sig = {IdentityMatrix[2], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
sigb = {IdentityMatrix[2], -PauliMatrix[1], -PauliMatrix[2], -PauliMatrix[3]};
gam = Table[ArrayFlatten[{{0, sig[[m]]}, {sigb[[m]], 0}}], {m, 4}];
gaml = Table[eta[[m, m]] gam[[m]], {m, 4}];
id4 = IdentityMatrix[4];
gch = I gam[[1]].gam[[2]].gam[[3]].gam[[4]];
cm = I gam[[3]].gam[[1]];
sing = cm.gch;
pl = (id4 - gch)/2; pr = (id4 + gch)/2;
g2 = Table[(gam[[a]].gam[[b]] - gam[[b]].gam[[a]])/2, {a, 4}, {b, 4}];
comm[a_, b_] := a.b - b.a;
cj[e_] := e /. Complex[p_, q_] :> Complex[p, -q];                         (* complex conjugate; the variables are real *)
dbar[psi_] := cj[psi].gam[[1]];
epsl[a_, b_, c_, d_] := Signature[{a, b, c, d}];                           (* epsilon_(abcd), epsilon_(0123) = +1 *)

(* ================================================================ GC01: Lorentz generators *)
cl = Table[gam[[a]].gam[[b]] + gam[[b]].gam[[a]] - 2 eta[[a, b]] id4, {a, 4}, {b, 4}];
r1 = Table[comm[g2[[a, b]], gam[[c]]] - 2 (eta[[b, c]] gam[[a]] - eta[[a, c]] gam[[b]]), {a, 4}, {b, 4}, {c, 4}];
thf[a_, b_] := Which[a < b, th[a, b], a > b, -th[b, a], True, 0];
Xs = Sum[thf[a, b] g2[[a, b]]/4, {a, 4}, {b, 4}];                         (* X = (1/4) th_ab gamma^ab, symbols *)
rinf = Table[comm[gam[[c]], Xs] - Sum[eta[[c, c]] thf[c, d] gam[[d]], {d, 4}], {c, 4}];
rinfw = Table[comm[gam[[c]], Xs] + Sum[eta[[c, c]] thf[c, d] gam[[d]], {d, 4}], {c, 4}];
SeedRandom[5101];
thr = Association[Flatten[Table[{a, b} -> RandomInteger[{-9, 9}]/10, {a, 4}, {b, a + 1, 4}]]];
Xr = Xs /. th[a_, b_] :> thr[{a, b}];
Sc = (id4 + Xr).Inverse[id4 - Xr];                                          (* Cayley transform: exact element *)
Sci = Inverse[Sc];                                                           (* (the name Si is the built-in SinIntegral) *)
Lam = Table[Tr[Sci.gam[[a]].Sc.gaml[[b]]]/4, {a, 4}, {b, 4}];
rL = Table[Sci.gam[[a]].Sc - Sum[Lam[[a, b]] gam[[b]], {b, 4}], {a, 4}];
lor = Transpose[Lam].eta.Lam - eta;
rch = Table[comm[g2[[a, b]], gch], {a, 4}, {b, 4}];
rpair = {Transpose[Sc].sing.Sc - sing, Transpose[Sc].cm.Sc - cm};
rdag = gam[[1]].ConjugateTranspose[Sc].gam[[1]] - Sci;
check["GC01", zz[cl] && zz[gch - DiagonalMatrix[{-1, -1, 1, 1}]] && zz[r1] && zz[rinf] && ! zz[rinfw] && zz[rL] &&
   zz[lor] && zz[rch] && zz[rpair] && zz[rdag] && ! zz[Lam - IdentityMatrix[4]],
  "Lorentz generators, exact: Clifford relation, gch = diag(-1,-1,1,1), [gamma^ab, gamma^c] = 2(eta^bc gamma^a - eta^ac gamma^b); with symbolic th_ab and X = (1/4) th_ab gamma^ab, [gamma^c, X] = th^c_d gamma^d (the opposite sign fails), so S^-1 gamma^c S = Lambda^c_d gamma^d to first order with Lambda = 1 + Th; for the Cayley transform S = (1 + X)(1 - X)^-1 of a rational X, S^-1 gamma^a S = Lambda^a_b gamma^b exactly with Lambda^T eta Lambda = eta, gamma^0 S^dagger gamma^0 = S^-1, S^T Sing S = Sing, S^T C S = C; [gamma^ab, gch] = 0"];

(* ================================================================ GC02: dictionary to Lord's notation *)
omf[a_, b_, c_] := Which[b < c, om[a, b, c], b > c, -om[a, c, b], True, 0];
psS = {p1, p2, p3, p4}; dpsS = {q1, q2, q3, q4}; vS = {v1, v2, v3, v4};
rd1 = Table[(dpsS - Sum[gg omf[a, b, c] g2[[b, c]]/4, {b, 4}, {c, 4}].psS) -
     (dpsS + Sum[(-gg omf[a, b, c]) g2[[b, c]]/4, {b, 4}, {c, 4}].psS), {a, 4}];
rd2 = Table[Sum[gg omf[a, e, b] eta[[b, b]] vS[[e]], {e, 4}] - Sum[eta[[b, b]] (-gg omf[a, b, e]) vS[[e]], {e, 4}], {a, 4}, {b, 4}];
rd3 = Table[-comm[Sum[gg omf[a, b, c] g2[[b, c]]/4, {b, 4}, {c, 4}], gaml[[bb]]] -
     Sum[gg omf[a, bb, e] eta[[e, e]] gaml[[e]], {e, 4}], {a, 4}, {bb, 4}];
check["GC02", zz[rd1] && zz[rd2] && zz[rd3],
  "dictionary as identities in the 24 symbols omega_abc (skew in b, c) and the coupling g: Lord's D_a psi = d_a psi - (1/4) g omega_abc gamma^bc psi equals nabla_a psi = d_a psi + (1/4) w_abc gamma^bc psi with w_abc = -g omega_abc; Lord's D_a v^b = d_a v^b + Xi_ea^b v^e with (4.20) Xi_ba^e = g omega_ab^e (constant Dirac matrices) equals nabla_a v^b = d_a v^b + w_a^b_e v^e; (4.19) d_a gamma_b - [Omega^sp_a, gamma_b] - Xi_ba^e gamma_e = 0 holds"];

(* ================================================================ GC03: covariance (exact Cayley data) *)
SeedRandom[5103];
rr[] := RandomInteger[{-7, 7}]/10;
rc[] := RandomInteger[{-5, 5}]/5 + I RandomInteger[{-5, 5}]/5;
prs = Flatten[Table[{a, b}, {a, 4}, {b, a + 1, 4}], 1];
gen[k_] := g2[[prs[[k, 1]], prs[[k, 2]]]];
th0 = Table[rr[], {6}]; th1 = Table[rr[], {6}, {4}];
th2 = Table[With[{v = Table[rr[], {4}, {4}]}, (v + Transpose[v])/2], {6}];
X0 = Sum[th0[[k]] gen[k]/2, {k, 6}];                                        (* (1/4) th_ab gamma^ab = (1/2) sum_{a<b} *)
dX = Table[Sum[th1[[k, mu]] gen[k]/2, {k, 6}], {mu, 4}];
ddX = Table[Sum[th2[[k, mu, nu]] gen[k]/2, {k, 6}], {mu, 4}, {nu, 4}];
Am = Inverse[id4 - X0]; Bm = Inverse[id4 + X0];
S0 = (id4 + X0).Am; S0i = Inverse[S0];
dS = Table[2 Am.dX[[mu]].Am, {mu, 4}];                                      (* d_mu S = 2 (1-X)^-1 dX (1-X)^-1 *)
Lam3 = Table[Tr[S0i.gam[[a]].S0.gaml[[b]]]/4, {a, 4}, {b, 4}];
psi = Table[rc[], {4}]; dpsi = Table[rc[], {4}, {4}];
W = Table[Sum[rr[] g2[[a, b]], {a, 4}, {b, a + 1, 4}], {4}];
AL = Table[rr[], {4}]; AR = Table[rr[], {4}];
alL = 2/5; alR = -3/7; dalL = Table[rr[], {4}]; dalR = Table[rr[], {4}];
E3 = Table[If[a == m, 1, 0] + rr[]/3, {a, 4}, {m, 4}]; Ei3 = Inverse[E3];   (* Ei3[[mu, a]] = E_a^mu *)
Dpsi[ps_, dps_, w_, al_, ar_] := Table[dps[[mu]] + w[[mu]].ps + (I al[[mu]] pl + I ar[[mu]] pr).ps, {mu, 4}];
kin[ps_, dl_, ei_] := Sum[dbar[ps].Sum[ei[[mu, a]] gam[[a]], {a, 4}].dl[[mu]], {mu, 4}];
D0 = Dpsi[psi, dpsi, W, AL, AR];
Uph = Exp[-I alL] pl + Exp[-I alR] pr;
U = Uph.S0;
dU = Table[(-I dalL[[mu]] Exp[-I alL] pl - I dalR[[mu]] Exp[-I alR] pr).S0 + Uph.dS[[mu]], {mu, 4}];
psi2 = U.psi;
dpsi2 = Table[dU[[mu]].psi + U.dpsi[[mu]], {mu, 4}];
W2 = Table[S0.W[[mu]].S0i - dS[[mu]].S0i, {mu, 4}];
W2w = Table[S0.W[[mu]].S0i + dS[[mu]].S0i, {mu, 4}];
D2 = Dpsi[psi2, dpsi2, W2, AL + dalL, AR + dalR];
D2w = Dpsi[psi2, dpsi2, W2w, AL + dalL, AR + dalR];
rcov = Table[D2[[mu]] - U.D0[[mu]], {mu, 4}];
rcovw = Table[D2w[[mu]] - U.D0[[mu]], {mu, 4}];
Ei3b = Ei3.Inverse[Lam3];                                                   (* E'_a^mu = E_b^mu (Lambda^-1)^b_a *)
rkin = kin[psi2, D2, Ei3b] - kin[psi, D0, Ei3];
rmassA = dbar[psi2].psi2 - dbar[psi].psi;
Uv = Exp[-I 37/100] S0;
rmassV = dbar[Uv.psi].(Uv.psi) - dbar[psi].psi;
Jm = Table[If[a == b, 1, 0] + rr[]/2, {a, 4}, {b, 4}]; Jmi = Inverse[Jm];
D0c = Table[Sum[Jmi[[nu, mu]] D0[[nu]], {nu, 4}], {mu, 4}];
Eic = Jm.Ei3;                                                                (* E'_a^mu = J^mu_nu E_a^nu *)
rdiff = kin[psi, D0c, Eic] - kin[psi, D0, Ei3];
check["GC03", zz[rcov] && ! zz[rcovw] && zz[rkin] && zz[rmassV] && ! zz[rmassA] && zz[rdiff],
  "covariance, exact, at a point: S(x) the Cayley transform of X(x) = (1/2) sum_(a<b) th_ab(x) gamma^ab with rational th and d_mu th, chiral phases alpha_L, alpha_R of the torus cg with rational derivatives, rational fields: with w' = S w S^-1 - (dS) S^-1 and A'_L,R = A_L,R + d alpha_L,R, D'(U psi) = U D psi for U = (e^(-i alpha_L) PL + e^(-i alpha_R) PR) S exactly (with +(dS) S^-1 it fails by " <> fmt[nz[rcovw]] <> "); psibar gamma^mu D_mu psi is invariant when E'^a_mu = Lambda^a_b E^b_mu and under a change of coordinates; psibar psi is invariant under S and a vector phase and changes under an axial phase by " <> fmt[nz[rmassA]]];
(* GC03b: pure gauge on flat M31, Omega_mu = -(d_mu S) S^-1 = -2 (1 - X)^-1 (d_mu X) (1 + X)^-1 *)
Om3 = Table[-2 Am.dX[[nu]].Bm, {nu, 4}];
dOm3 = Table[-2 (Am.dX[[mu]].Am.dX[[nu]].Bm + Am.ddX[[mu, nu]].Bm - Am.dX[[nu]].Bm.dX[[mu]].Bm), {mu, 4}, {nu, 4}];
F3 = Table[dOm3[[mu, nu]] - dOm3[[nu, mu]] + Om3[[mu]].Om3[[nu]] - Om3[[nu]].Om3[[mu]], {mu, 4}, {nu, 4}];
check["GC03b", zz[F3] && ! zz[dOm3] && zz[Table[Om3[[nu]] + dS[[nu]].S0i, {nu, 4}]],
  "on flat M31 the pure-gauge spinor connection Omega_mu = -(d_mu S) S^-1 = -2 (1 - X)^-1 (d_mu X)(1 + X)^-1 of a Cayley field S(x) with rational first and second derivatives of th_ab has exactly zero curvature d_mu Omega_nu - d_nu Omega_mu + [Omega_mu, Omega_nu], while d_mu Omega_nu reaches " <> fmt[nz[dOm3]]];

(* ================================================================ exact Taylor polynomials of degree 2 *)
xs = {x0, x1, x2, x3};
at0 = Thread[xs -> 0];
trunc[e_List] := Map[trunc, e];
trunc[e_] := Module[{p = Expand[e /. Thread[xs -> tt xs]]}, Coefficient[p, tt, 0] + Coefficient[p, tt, 1] + Coefficient[p, tt, 2]];
jinv[m_] := Module[{m0 = m /. at0, a0i, xm, term, tot},
   a0i = Inverse[m0]; xm = -a0i.(m - m0); term = a0i; tot = a0i;
   Do[term = trunc[xm.term]; tot = tot + term, {2}]; trunc[tot]];
(* determinant to degree 2: det(m0 (1 + M)) = det(m0) [1 + tr M + ((tr M)^2 - tr(M^2))/2], M = m0^-1 (m - m0) *)
jdet[m_] := Module[{m0 = m /. at0, mm1, t1, t2},
   mm1 = trunc[Inverse[m0].(m - m0)]; t1 = Tr[mm1]; t2 = Tr[trunc[mm1.mm1]];
   trunc[Det[m0] (1 + t1 + (t1^2 - t2)/2)]];
rpoly[c0_] := c0 + Sum[rr[] xs[[i]], {i, 4}] + Sum[rr[] xs[[i]] xs[[j]], {i, 4}, {j, i, 4}];
rpolyc[] := rc[] + Sum[rc[] xs[[i]], {i, 4}] + Sum[rc[] xs[[i]] xs[[j]], {i, 4}, {j, i, 4}];
geom[e_] := Module[{ei, g, gi, dg, chr, w},
   ei = jinv[e]; g = trunc[Transpose[e].eta.e]; gi = jinv[g];
   dg = Table[D[g, xs[[r]]], {r, 4}];
   chr = Table[trunc[Sum[gi[[nu, rho]] (dg[[mu, rho, lam]] + dg[[lam, rho, mu]] - dg[[rho, mu, lam]]), {rho, 4}]/2], {nu, 4}, {mu, 4}, {lam, 4}];
   w = Table[trunc[Sum[e[[a, nu]] (D[ei[[nu, b]], xs[[mu]]] + Sum[chr[[nu, mu, lam]] ei[[lam, b]], {lam, 4}]), {nu, 4}]], {mu, 4}, {a, 4}, {b, 4}];
   {ei, g, gi, chr, w}];
curv0[w_] := Table[(D[w[[nu, a, b]], xs[[mu]]] - D[w[[mu, a, b]], xs[[nu]]] + Sum[w[[mu, a, c]] w[[nu, c, b]] - w[[nu, a, c]] w[[mu, c, b]], {c, 4}]) /. at0, {mu, 4}, {nu, 4}, {a, 4}, {b, 4}];
scal0[rcv_, ei_] := Sum[(ei[[mu, a]] ei[[nu, b]] /. at0) rcv[[mu, nu, a, b]] eta[[b, b]], {mu, 4}, {nu, 4}, {a, 4}, {b, 4}];
ricLL0[gi_, chr_] := Module[{ric},
   ric = Table[Sum[D[chr[[r, n, s]], xs[[r]]] - D[chr[[r, r, s]], xs[[n]]] + Sum[chr[[r, r, l]] chr[[l, n, s]] - chr[[r, n, l]] chr[[l, r, s]], {l, 4}], {r, 4}] /. at0, {s, 4}, {n, 4}];
   {ric, Sum[(gi[[s, n]] /. at0) ric[[s, n]], {s, 4}, {n, 4}]}];
spinm[wmu_] := Sum[If[a != b, eta[[a, a]] wmu[[a, b]]/4 g2[[a, b]], 0], {a, 4}, {b, 4}];
cov[ps_, w_] := Table[trunc[D[ps, xs[[mu]]] + spinm[w[[mu]]].ps], {mu, 4}];
covZ[ps_, w_, z_, gq_] := Table[trunc[D[ps, xs[[mu]]] + spinm[w[[mu]]].ps + I gq z[[mu]] ps], {mu, 4}];
kidx = Flatten[Table[{c, a, b}, {c, 4}, {a, 4}, {b, a + 1, 4}], 2];        (* the 24 triples (c, a < b) *)
Kfrom[vec_] := Module[{k = ConstantArray[0, {4, 4, 4}]},
   Do[With[{c = kidx[[i, 1]], a = kidx[[i, 2]], b = kidx[[i, 3]]}, k[[c, a, b]] = eta[[a, a]] vec[[i]]; k[[c, b, a]] = -eta[[b, b]] vec[[i]]], {i, 24}]; k];
Kax[av_] := Table[eta[[a, a]] Sum[epsl[c, a, b, d] av[[d]], {d, 4}], {c, 4}, {a, 4}, {b, 4}];
addK[w_, e_, k_] := Table[trunc[w[[mu, a, b]] + Sum[e[[c, mu]] k[[c, a, b]], {c, 4}]], {mu, 4}, {a, 4}, {b, 4}];
antiK[k_] := Module[{low = Table[k[[c, a, b]] eta[[a, a]], {c, 4}, {a, 4}, {b, 4}]},
   Table[eta[[a, a]] (low[[c, a, b]] + low[[a, b, c]] + low[[b, c, a]] - low[[a, c, b]] - low[[c, b, a]] - low[[b, a, c]])/6, {c, 4}, {a, 4}, {b, 4}]];
QK[k_] := Sum[k[[a, a, c]] k[[b, c, b]] eta[[b, b]] - k[[b, a, c]] k[[a, c, b]] eta[[b, b]], {a, 4}, {b, 4}, {c, 4}];

(* ================================================================ GC04: current *)
SeedRandom[5104];
e4 = Table[rpoly[If[a == m, 1, 0] + rr[]/3], {a, 4}, {m, 4}];
{ei4, g4, gi4, chr4, w4} = geom[e4];
psi4 = Table[rpolyc[], {4}];
det4 = jdet[e4];
Ja4 = Table[trunc[dbar[psi4].gam[[a]].psi4], {a, 4}];
Jmu4 = Table[trunc[Sum[ei4[[mu, a]] Ja4[[a]], {a, 4}]], {mu, 4}];
div4 = (Sum[D[trunc[det4 Jmu4[[mu]]], xs[[mu]]], {mu, 4}] /. at0)/(det4 /. at0);
rhs4[wc_] := Module[{dp = cov[psi4, wc], p0 = psi4 /. at0},
   Sum[With[{gm = Sum[(ei4[[mu, a]] /. at0) gam[[a]], {a, 4}], d0 = dp[[mu]] /. at0}, dbar[p0].gm.d0 + dbar[d0].gm.p0], {mu, 4}]];
base4 = rhs4[w4];
K4 = Kfrom[Table[rr[], {24}]];
t4 = Table[Sum[K4[[c, c, a]], {c, 4}], {a, 4}];
tJ4 = Sum[t4[[a]] (Ja4[[a]] /. at0), {a, 4}];
dK4 = rhs4[addK[w4, e4, K4]] - base4;
dA4 = rhs4[addK[w4, e4, Kax[Table[rr[], {4}]]]] - base4;
check["GC04", zz[div4 - base4] && zz[dK4 - tJ4] && ! zz[dK4 + tJ4] && zz[dA4],
  "current, exact Taylor polynomials of degree 2 (rational tetrad, Gaussian-rational spinor): (1/e) d_mu(e psibar gamma^mu psi) = psibar gamma^mu nabla_mu psi + (nabla_mu psi)bar gamma^mu psi with the Levi-Civita connection; a contortion K adds t_a J^a, t_a = K_c^c_a, exactly (the opposite sign fails by " <> fmt[nz[dK4 + tJ4]] <> "); a totally antisymmetric contortion adds nothing"];

(* ================================================================ GC05: curvature conventions, square of the Dirac operator *)
SeedRandom[5105];
e5 = Table[rpoly[If[a == m, 1, 0] + rr[]/3], {a, 4}, {m, 4}];
{ei5, g5, gi5, chr5, w5} = geom[e5];
R5 = scal0[curv0[w5], ei5];
{ric5, RLL5} = ricLL0[gi5, chr5];
check["GC05a", zz[R5 - RLL5] && ! zz[RLL5],
  "curvature conventions, exact (rational tetrad, Taylor polynomials of degree 2): R = E_a^mu E_b^nu R_(mu nu)^(ab) of the Levi-Civita spin connection equals the scalar of Landau and Lifshitz, R = " <> fmt[RLL5] <> " (an exact rational)"];
psi5 = Table[rpolyc[], {4}];
z5 = Table[rpoly[rr[]], {4}];
gq5 = 61/50;
Dp5 = covZ[psi5, w5, z5, gq5];
phi5 = trunc[Sum[ei5[[nu, a]] gam[[a]].Dp5[[nu]], {nu, 4}, {a, 4}]];
Dphi5 = covZ[phi5, w5, z5, gq5];
lhs5 = -Sum[(ei5[[mu, a]] /. at0) gam[[a]].(Dphi5[[mu]] /. at0), {mu, 4}, {a, 4}];
box5 = Sum[(gi5[[mu, nu]] /. at0) ((D[Dp5[[nu]], xs[[mu]]] /. at0) + (spinm[w5[[mu]]] /. at0).(Dp5[[nu]] /. at0) +
       I gq5 (z5[[mu]] /. at0) (Dp5[[nu]] /. at0) - Sum[(chr5[[lam, mu, nu]] /. at0) (Dp5[[lam]] /. at0), {lam, 4}]), {mu, 4}, {nu, 4}];
zf5 = Table[(D[z5[[nu]], xs[[mu]]] - D[z5[[mu]], xs[[nu]]]) /. at0, {mu, 4}, {nu, 4}];
gz5 = Sum[(ei5[[mu, a]] ei5[[nu, b]] /. at0) zf5[[mu, nu]] g2[[a, b]], {mu, 4}, {nu, 4}, {a, 4}, {b, 4}];
p05 = psi5 /. at0;
res5[sR_, sZ_] := lhs5 - (-box5 + sR RLL5/4 p05 - sZ I gq5/2 gz5.p05);
check["GC05b", zz[res5[1, 1]] && ! zz[res5[-1, 1]] && ! zz[res5[1, -1]] && ! zz[res5[-1, -1]],
  "square of the Dirac operator, exact (rational tetrad, Gaussian-rational spinor and zeugon field, g q = 61/50): (i gamma^mu D_mu)^2 psi = [-g^(mu nu) D_mu D_nu + R/4 - (i g q/2) gamma^(mu nu) Z_(mu nu)] psi; each of the three other sign choices leaves an exactly non-zero residual (the smallest " <> fmt[Min[nz[res5[-1, 1]], nz[res5[1, -1]], nz[res5[-1, -1]]]] <> ")"];

(* ================================================================ GC06: Einstein-Cartan, Hehl-Datta *)
SeedRandom[5106];
e6 = Table[rpoly[If[a == m, 1, 0] + rr[]/3], {a, 4}, {m, 4}];
{ei6, g6, gi6, chr6, w6} = geom[e6];
det6 = jdet[e6];
K6 = Kfrom[Table[rr[], {24}]];
R60 = scal0[curv0[w6], ei6];
R6K = scal0[curv0[addK[w6, e6, K6]], ei6];
V6 = Table[trunc[Sum[ei6[[mu, a]] K6[[b, a, b]] eta[[b, b]], {a, 4}, {b, 4}]], {mu, 4}];
div6 = (Sum[D[trunc[det6 V6[[mu]]], xs[[mu]]], {mu, 4}] /. at0)/(det6 /. at0);
check["GC06a", zz[R6K - R60 - 2 div6 - QK[K6]] && ! zz[R6K - R60 - QK[K6]],
  "Einstein-Cartan curvature, exact (rational tetrad, rational frame-constant contortion with all 24 components): R(w + K) = R(w) + (2/e) d_mu(e E_a^mu K_b^(ab)) + K_a^a_c K_b^(cb) - K_b^a_c K_a^(cb); without the divergence the residual is " <> fmt[nz[R6K - R60 - QK[K6]]]];
(* (b) symbolic: 24 contortion symbols, two spinors with 16 real symbols *)
kv = Array[kk, 24];
KS = Kfrom[kv];
Bq = D[QK[KS], {kv, 2}]/2;                                                  (* Q = kv.Bq.kv *)
detB = Det[Bq];
avS = {a0, a1, a2, a3};
sQ = Cancel[Expand[QK[Kax[avS]]]/Expand[avS.eta.avS]];
spA = Table[ur[i] + I ui[i], {i, 4}]; spB = Table[vr[i] + I vi[i], {i, 4}];
diracK[ps_, k_] := Sum[With[{mc = Sum[If[a != b, k[[c, a, b]] eta[[a, a]]/4 g2[[a, b]], 0], {a, 4}, {b, 4}]},
     I/2 (dbar[ps].gam[[c]].mc.ps + dbar[ps].mc.gam[[c]].ps)], {c, 4}];
J5S = Table[Expand[dbar[spA].gam[[d]].gch.spA + dbar[spB].gam[[d]].gch.spB], {d, 4}];
cpl = Expand[diracK[spA, KS] + diracK[spB, KS]];
Kr = KS - antiK[KS];
rest = Expand[diracK[spA, Kr] + diracK[spB, Kr]];
c1v = Cancel[Expand[diracK[spA, Kax[avS]] + diracK[spB, Kax[avS]]]/Expand[avS.eta.J5S]];
bS = D[cpl, {kv}];                                                          (* coupling vector, quadratic in the spinors *)
Lst = Expand[(kap/2) bS.LinearSolve[Bq, bS]];                                (* value at the stationary point of -Q/(2 kap) + b.K *)
rHD = Expand[Lst - 3/16 kap J5S.eta.J5S];
Kst = kap LinearSolve[Bq, bS];
rKst = Expand[Flatten[Kfrom[Kst] - Kax[kap c1v/6 J5S]]];
check["GC06b", detB =!= 0 && sQ === 6 && c1v === -3/2 && rest === 0 && rHD === 0 && AllTrue[rKst, # === 0 &],
  "elimination of the contortion as identities in the 24 contortion symbols and the 16 real symbols of two spinors: the quadratic form Q has determinant " <> lin[detB] <> " (non-degenerate); Q(eps a) = " <> lin[sQ] <> " a.a; the symmetrized Dirac Lagrangian couples through c1 a.J5 with c1 = " <> lin[c1v] <> " and the part of the contortion without totally antisymmetric part does not couple (identically zero); the stationary contortion is K*_(cab) = (kappa c1/6) eps_(cabd) J5^d and the remaining interaction is exactly L_HD = +(3/16) kappa J5.J5, J5 the sum of the two axial currents"];

(* ================================================================ GC07: Fierz forms by LinearSolve *)
sgm = Flatten[Table[I/2 (gam[[m]].gam[[n]] - gam[[n]].gam[[m]]), {m, 4}, {n, m + 1, 4}], 1];
gB = Join[{id4, gch}, gam, Table[gam[[m]].gch, {m, 4}], sgm];
names = Join[{"C", "C gch"}, Table["C g" <> ToString[m - 1], {m, 4}], Table["C g" <> ToString[m - 1] <> " gch", {m, 4}],
   Flatten[Table["C s" <> ToString[m - 1] <> ToString[n - 1], {m, 4}, {n, m + 1, 4}]]];
Qm = Table[cm.x, {x, gB}];
Pm = Table[gam[[1]].ConjugateTranspose[q].Transpose[gam[[1]]], {q, Qm}];
idx = Tuples[Range[4], 4];
rows = SparseArray[Table[With[{a = t[[1]], b = t[[2]], c = t[[3]], d = t[[4]]},
     Flatten[Table[Pm[[y, c, a]] Qm[[x, b, d]], {y, 16}, {x, 16}]]], {t, idx}]];
gA = Table[gam[[m]].gch, {m, 4}];
TV = Table[Sum[eta[[m, m]] gam[[m, t[[1]], t[[2]]]] gam[[m, t[[3]], t[[4]]]], {m, 4}], {t, idx}];
TA = Table[Sum[eta[[m, m]] gA[[m, t[[1]], t[[2]]]] gA[[m, t[[3]], t[[4]]]], {m, 4}], {t, idx}];
TAs = Table[Sum[eta[[m, m]]/2 (gA[[m, t[[1]], t[[2]]]] gA[[m, t[[3]], t[[4]]]] - gA[[m, t[[1]], t[[4]]]] gA[[m, t[[3]], t[[2]]]]), {m, 4}], {t, idx}];
TVs = Table[Sum[eta[[m, m]]/2 (gam[[m, t[[1]], t[[2]]]] gam[[m, t[[3]], t[[4]]]] - gam[[m, t[[1]], t[[4]]]] gam[[m, t[[3]], t[[2]]]]), {m, 4}], {t, idx}];
solM = Normal[LinearSolve[rows, Transpose[{TV, TA, TAs, TVs}]]];
sV = Partition[solM[[All, 1]], 16]; sA = Partition[solM[[All, 2]], 16];
sAs = Partition[solM[[All, 3]], 16]; sVs = Partition[solM[[All, 4]], 16];
offz[s_] := AllTrue[Flatten[Table[If[x != y, s[[y, x]], 0], {y, 16}, {x, 16}]], # === 0 &];
wantV = Join[{1, 1}, Table[-eta[[m, m]]/2, {m, 4}], Table[-eta[[m, m]]/2, {m, 4}], ConstantArray[0, 6]];
wantA = Join[{1, 1}, Table[eta[[m, m]]/2, {m, 4}], Table[eta[[m, m]]/2, {m, 4}], ConstantArray[0, 6]];
okV = offz[sV] && zz[Diagonal[sV] - wantV] && zz[Normal[rows].solM[[All, 1]] - TV];
okA = offz[sA] && zz[Diagonal[sA] - wantA] && zz[Normal[rows].solM[[All, 2]] - TA];
check["GC07a", okV && okA,
  "Fierz form in the particle-particle channels of two species, exact (the 256 x 256 system T_abcd = sum s[Y,X] P_Y[c,a] Q_X[b,d], Q_X = C Gamma_X, P_Y = gamma^0 Q_Y^dagger gamma^0T, solved by LinearSolve): (psibar1 gamma^mu psi1)(psibar2 gamma_mu psi2) has s = 1 for C and C gch, -(1/2) eta_mumu for C gamma^mu and C gamma^mu gch, 0 for C sigma^munu, no off-diagonal terms; (psibar1 gamma^mu gch psi1)(psibar2 gamma_mu gch psi2) has s = " <> lin[Diagonal[sA][[2]]] <> " in the spin-zero channel Sing = C gch, " <> lin[Diagonal[sA][[1]]] <> " for C, +(1/2) eta_mumu for C gamma^mu and C gamma^mu gch, 0 for C sigma^munu, no off-diagonal terms"];
anti = Select[Range[16], zz[Qm[[#]] + Transpose[Qm[[#]]]] &];
onlyA[s_] := AllTrue[Flatten[Table[If[MemberQ[anti, x] && MemberQ[anti, y], 0, s[[y, x]]], {y, 16}, {x, 16}]], # === 0 &];
sameA = AllTrue[Flatten[Table[{sAs[[y, x]] - sA[[y, x]], sVs[[y, x]] - sV[[y, x]]}, {y, anti}, {x, anti}]], # === 0 &];
cpv = Table[Transpose[Inverse[cm].gam[[m]].cm] + gam[[m]], {m, 4}];
cpa = Table[Transpose[Inverse[cm].gam[[m]].gch.cm] - gam[[m]].gch, {m, 4}];
check["GC07b", onlyA[sAs] && onlyA[sVs] && sameA && zz[cpv] && zz[cpa],
  "one Grassmann field, exact: the antisymmetric pair matrices are " <> StringRiffle[names[[anti]], ", "] <> "; the surviving part (1/2)(T_abcd - T_adcb) of the axial and of the vector product expands in these channels only, with the coefficients of the two-species case; C-parity: (C^-1 gamma^mu C)^T = -gamma^mu and (C^-1 gamma^mu gch C)^T = +gamma^mu gch"];

(* ================================================================ GC08: Hartree-Fock *)
ksl[k_] := Sum[gaml[[m]] k[[m]], {m, 4}];
kS = {k0, k1, k2, k3}; lS = {l0, l1, l2, l3};
NA = AA ksl[kS] + BB mm id4;
r8a = Expand[Sum[eta[[m, m]] gam[[m]].gch.NA.gam[[m]].gch, {m, 4}] - (-2 AA ksl[kS] - 4 BB mm id4)];
NN = A1 ksl[kS] + B1 mm id4 + A2 ksl[lS] + B2 mm id4;
exch[n_] := -Sum[eta[[m, m]] Tr[gam[[m]].gch.n.gam[[m]].gch.n], {m, 4}];
JVS = Table[Tr[gam[[m]].NN], {m, 4}]; nsS = Tr[NN];
r8b = Expand[exch[NN] - (1/2 Sum[eta[[m, m]] JVS[[m]]^2, {m, 4}] + nsS^2)];
r8d = Expand[Table[Tr[gam[[m]].gch.NN], {m, 4}]];
(* isotropic medium: momenta p along +-x, +-y, +-z; particles A = B = fp/2E, antiparticles A = -fa/2E, B = fa/2E *)
Ep = Sqrt[pp^2 + mm^2];
Nmed = Sum[With[{k = ReplacePart[{Ep, 0, 0, 0}, (1 + ax) -> sg pp]}, fp/(2 Ep) (ksl[k] + mm id4) + fa/(2 Ep) (-ksl[k] + mm id4)], {ax, 3}, {sg, {1, -1}}];
nmed = 12 (fp + fa);
ratio8 = Simplify[exch[Nmed]/nmed^2, pp > 0 && mm > 0 && fp > 0 && fa >= 0];
form8 = 1/2 ((fp - fa)/(fp + fa))^2 + mm^2/(pp^2 + mm^2);
lims = {Limit[ratio8 /. fa -> 0, pp -> 0], Limit[ratio8 /. fa -> 0, pp -> Infinity], Limit[ratio8 /. fa -> fp, pp -> Infinity], Limit[ratio8 /. fa -> fp, pp -> 0]};
check["GC08", zz[r8a] && zz[r8b] && zz[r8d] && zz[ratio8 - form8] && lims === {3/2, 1/2, 0, 1},
  "Hartree-Fock mean value of J5.J5, identities in symbols: sum_mu eta_mumu gamma^mu gch (A kslash + B m) gamma^mu gch = -2 A kslash - 4 B m; for N = A1 kslash + B1 m + A2 lslash + B2 m (all cross terms) the direct term tr(gamma^mu gch N) vanishes and -tr[gamma^mu gch N gamma_mu gch N] = (1/2) J_V.J_V + n_s^2; for an isotropic medium <J5.J5>/n^2 = (1/2)((n_+ - n_-)/n)^2 + m^2/E^2, with the limits " <> lin[lims] <> " for slow particles, fast particles, a fast and a slow gas with as many antiparticles"];

(* ================================================================ GC09: energy-momentum tensors *)
m9 = 4; ka = {5, 1, 2, 2}; kb = {5, 2, 1, 2};                               (* on shell: 25 - 9 = 16 *)
uspin[k_, xi_] := (ksl[k] + m9 id4).xi;
ua = uspin[ka, {1 + I, 2, -I, 1/2}]; ub = uspin[kb, {1/3, -1 + 2 I, 1, I}];
Tpq[up_, kp_, uq_, kq_] := Module[{kpl = eta.kp, kql = eta.kq},
   Table[I/4 (dbar[up].gaml[[mu]].uq (-I kql[[nu]]) + dbar[up].gaml[[nu]].uq (-I kql[[mu]]) - I kpl[[mu]] dbar[up].gaml[[nu]].uq - I kpl[[nu]] dbar[up].gaml[[mu]].uq), {mu, 4}, {nu, 4}]];
Ta = Tpq[ua, ka, ua, ka];
r9a = Ta/(cj[ua].ua) - Outer[Times, eta.ka, eta.ka]/ka[[1]];
r9t = Sum[eta[[mu, mu]] Ta[[mu, mu]], {mu, 4}] - m9 dbar[ua].ua;
r9d = (ksl[ka] - m9 id4).ua;
waves = {{ua, ka}, {ub, kb}};
divT = Sum[With[{t = Tpq[w1[[1]], w1[[2]], w2[[1]], w2[[2]]], dl = I (eta.w1[[2]] - eta.w2[[2]])}, Table[Sum[eta[[mu, mu]] dl[[mu]] t[[mu, nu]], {mu, 4}], {nu, 4}]], {w1, waves}, {w2, waves}];
gU = Table[If[i <= j, gu[i, j], gu[j, i]], {i, 4}, {j, 4}];
dP = Table[pr0[i] + I pi0[i], {i, 4}];
Lsc = Sqrt[-1/Det[gU]] (Zc Sum[gU[[i, j]] cj[dP[[i]]] dP[[j]], {i, 4}, {j, 4}] - Vc);
at9 = Flatten[Table[gu[i, j] -> eta[[i, j]], {i, 4}, {j, i, 4}]];
Lval = Zc Sum[eta[[i, i]] cj[dP[[i]]] dP[[i]], {i, 4}] - Vc;
r9s = Table[Simplify[(2 D[Lsc, gu[i, j]] If[i == j, 1, 1/2] /. at9) - (Zc (cj[dP[[i]]] dP[[j]] + cj[dP[[j]]] dP[[i]]) - eta[[i, j]] Lval)], {i, 4}, {j, i, 4}];
check["GC09", zz[r9a] && zz[r9t] && zz[r9d] && zz[divT] && zz[r9s],
  "energy-momentum tensors, exact: for the on-shell plane wave k = (5, 1, 2, 2), m = 4, T_mu nu = (i/4)[psibar gamma_mu d_nu psi + psibar gamma_nu d_mu psi - (d_mu psibar) gamma_nu psi - (d_nu psibar) gamma_mu psi] equals (psi^dagger psi) k_mu k_nu/E, its trace is m psibar psi, and for the superposition with k = (5, 2, 1, 2) d^mu T_mu nu = 0; for a complex scalar the Hilbert variation of sqrt(-g)(Z g^(mu nu) dPhi*_mu dPhi_nu - V) with respect to a symbolic symmetric g^(mu nu), at g = eta, is Z(dPhi*_mu dPhi_nu + dPhi*_nu dPhi_mu) - g_mu nu L"];

(* ================================================================ GC10: Dirac operator in flat FLRW, symbolic a *)
xx = {tt0, xx1, xx2, xx3};
geomS[e_] := Module[{ei, g, gi, chr, w},
   ei = Simplify[Inverse[e]]; g = Simplify[Transpose[e].eta.e]; gi = Simplify[Inverse[g]];
   chr = Table[Simplify[Sum[gi[[nu, rho]] (D[g[[rho, lam]], xx[[mu]]] + D[g[[rho, mu]], xx[[lam]]] - D[g[[mu, lam]], xx[[rho]]]), {rho, 4}]/2], {nu, 4}, {mu, 4}, {lam, 4}];
   w = Table[Simplify[Sum[e[[a, nu]] (D[ei[[nu, b]], xx[[mu]]] + Sum[chr[[nu, mu, lam]] ei[[lam, b]], {lam, 4}]), {nu, 4}]], {mu, 4}, {a, 4}, {b, 4}];
   {ei, g, gi, chr, w}];
dirS[ps_, ei_, w_] := Sum[I ei[[mu, a]] gam[[a]].(D[ps, xx[[mu]]] + spinm[w[[mu]]].ps), {mu, 4}, {a, 4}];
eF = DiagonalMatrix[{1, sa[tt0], sa[tt0], sa[tt0]}];
{eiF, gF, giF, chrF, wF} = geomS[eF];
psF = Table[fpsi[i] @@ xx, {i, 4}];
r10a = Simplify[dirS[psF, eiF, wF] - (I gam[[1]].(D[psF, tt0] + 3/2 sa'[tt0]/sa[tt0] psF) + I/sa[tt0] Sum[gam[[j]].D[psF, xx[[j]]], {j, 2, 4}])];
eC = sa[tt0] id4;
{eiC, gC, giC, chrC, wC} = geomS[eC];
chC = Table[fchi[i] @@ xx, {i, 4}];
psC = sa[tt0]^(-3/2) chC;
r10b = Simplify[(dirS[psC, eiC, wC] - mmass psC) - sa[tt0]^(-5/2) (Sum[I gam[[a]].D[chC, xx[[a]]], {a, 4}] - sa[tt0] mmass chC)];
check["GC10", zz[r10a] && zz[r10b],
  "Dirac operator in the flat FLRW universe, identities with an undetermined scale factor a and undetermined spinor functions: i gamma^mu nabla_mu psi = i gamma^0 (d_t + (3/2) adot/a) psi + (i/a) gamma^j d_j psi; in conformal time with psi = a^(-3/2) chi, (i gamma^mu nabla_mu - m) psi = a^(-5/2)(i gamma^a d_a chi - a m chi)"];

(* ================================================================ GC11: Einstein tensors, symbolic *)
einsteinS[gm_, crd_] := Module[{gi, chr, ric, rs},
   gi = Simplify[Inverse[gm]];
   chr = Table[Simplify[Sum[gi[[nu, rho]] (D[gm[[rho, lam]], crd[[mu]]] + D[gm[[rho, mu]], crd[[lam]]] - D[gm[[mu, lam]], crd[[rho]]]), {rho, 4}]/2], {nu, 4}, {mu, 4}, {lam, 4}];
   ric = Table[Simplify[Sum[D[chr[[r, n, s]], crd[[r]]] - D[chr[[r, r, s]], crd[[n]]] + Sum[chr[[r, r, l]] chr[[l, n, s]] - chr[[r, n, l]] chr[[l, r, s]], {l, 4}], {r, 4}]], {s, 4}, {n, 4}];
   rs = Simplify[Sum[gi[[s, n]] ric[[s, n]], {s, 4}, {n, 4}]];
   {Simplify[gi.ric - rs/2 IdentityMatrix[4]], rs}];
crdF = {tt0, xx1, xx2, xx3};
{GF, RF} = einsteinS[DiagonalMatrix[{1, -sa[tt0]^2, -sa[tt0]^2, -sa[tt0]^2}], crdF];
Hs = sa'[tt0]/sa[tt0]; addS = sa''[tt0]/sa[tt0];
okF = zz[GF[[1, 1]] - 3 Hs^2] && zz[Table[GF[[i, i]] - (2 addS + Hs^2), {i, 2, 4}]] && zz[RF + 6 (addS + Hs^2)] &&
   zz[Table[If[i != j, GF[[i, j]], 0], {i, 4}, {j, 4}]];
crdS = {tt0, rr0, thv, phv};
{GS, RS} = einsteinS[DiagonalMatrix[{Exp[2 phif[rr0]], -1/(1 - 2 mf[rr0]/rr0), -rr0^2, -rr0^2 Sin[thv]^2}], crdS];
okS = zz[GS[[1, 1]] - 2 mf'[rr0]/rr0^2] && zz[GS[[2, 2]] + ((2 phif'[rr0]/rr0) (1 - 2 mf[rr0]/rr0) - 2 mf[rr0]/rr0^3)] && zz[GS[[3, 3]] - GS[[4, 4]]];
check["GC11", okF && okS,
  "Einstein tensor in symbols (Landau-Lifshitz conventions): ds^2 = dt^2 - a(t)^2 dx^2 gives G^0_0 = 3 H^2, G^i_i = 2 addot/a + H^2, no off-diagonal terms, R = -6(addot/a + H^2); ds^2 = e^(2 Phi(r)) dt^2 - dr^2/(1 - 2m(r)/r) - r^2 dOmega^2 gives G^t_t = 2 m'/r^2, G^r_r = -[(2 Phi'/r)(1 - 2m/r) - 2m/r^3] and G^theta_theta = G^phi_phi"];
(* GC11b: the sign of the Friedmann equation from the minisuperspace action sqrt(-g)[-R/(2 kap) + phidot^2/(2 N^2) - V] *)
{GN, RN} = einsteinS[DiagonalMatrix[{nl[tt0]^2, -sa[tt0]^2, -sa[tt0]^2, -sa[tt0]^2}], crdF];
Lmini = nl[tt0] sa[tt0]^3 (-RN/(2 kap) + phis'[tt0]^2/(2 nl[tt0]^2) - Vp[phis[tt0]]);
eln = D[Lmini, nl[tt0]] - D[D[Lmini, nl'[tt0]], tt0] + D[D[Lmini, nl''[tt0]], {tt0, 2}];
fr = Simplify[eln /. {Derivative[k_][nl][tt0] :> 0} /. {nl[tt0] -> 1}];
rhoS = phis'[tt0]^2/2 + Vp[phis[tt0]];
sgnF = Which[zz[fr - (sa[tt0]^3/kap) (3 Hs^2 - kap rhoS)], 1, zz[fr + (sa[tt0]^3/kap) (3 Hs^2 - kap rhoS)], -1, True, 0];
check["GC11b", sgnF != 0 && ! zz[fr - (sa[tt0]^3/kap) (3 Hs^2 + kap rhoS)] && ! zz[fr + (sa[tt0]^3/kap) (3 Hs^2 + kap rhoS)],
  "sign of the coupling: for ds^2 = N(t)^2 dt^2 - a(t)^2 dx^2 the Euler-Lagrange equation of N for the Lagrangian sqrt(-g)[-R/(2 kappa) + phidot^2/(2 N^2) - V], at N = 1, is " <> If[sgnF == 1, "+", "-"] <> "(a^3/kappa)[3 H^2 - kappa(phidot^2/2 + V)] = 0: 3 H^2 = kappa rho with rho = phidot^2/2 + V, as G^mu_nu = +kappa T^mu_nu requires (with +kappa rho replaced by -kappa rho the equation fails)"];

(* ================================================================ GC12: strengths *)
MPL = 2435/1000 10^18; kap4 = 9/10; cSA = Diagonal[sA][[2]];
coef12 = 3 cSA/(32 Pi^2);
ratio12[L_] := (3/(8 MPL^2)) cSA/(4 Pi^2 kap4/L^2);                       (* G_grav/G_4f, G_4f = 4 pi^2 kappa_4f/Lambda^2 *)
bench = {{"axion, m_a = 2e-20 eV", 6.1494*^17}, {"axion, m_a = 1e-5 eV", 1.8573*^14}, {"axion, m_a = 1 eV", 1.0445*^13},
   {"axion, m_a = 100 eV", 3.3031*^12}, {"quasi-particle, xi_h = 0.8691", 1.1747*^5}, {"quasi-particle, xi_h = 0.5", 1.6196*^5},
   {"quasi-particle, xi_h = 0.3", 2.1441*^5}, {"quasi-particles and zeugons, xi_h = 0.5", 1.9930*^4}};
(* Lambda_UV = M/Delta_HS from the dark-matter program (dmde DM06, DE06) and the two-component program (zrelic ZR09-rs) *)
Lcrit = Sqrt[1/coef12];
check["GC12", cSA === 1 && Abs[N[ratio12[MPL]] - N[coef12/kap4]] < 10^-15 && Abs[N[Lcrit] - N[Sqrt[32 Pi^2/3]]] < 10^-12,
  "strengths: the spin-zero coefficient of J5_1.J5_2 is " <> lin[cSA] <> " (that of V_1.V_2 is 1, same sign), so the inter-species part (3 kappa_E/8) J5_1.J5_2 of L_HD adds kappa_grav = (3/(32 pi^2)) (Lambda_UV/M_Pl)^2 = " <> sci[coef12] <> " (Lambda_UV/M_Pl)^2 to the contact coupling kappa_4f = 0.9 (ratio " <> sci[coef12/kap4] <> " (Lambda_UV/M_Pl)^2); at the benchmarks the ratio is " <> StringRiffle[(#[[1]] <> ": " <> sci[ratio12[#[[2]]]]) & /@ bench, "; "] <> "; gravity alone would need Lambda_UV >= sqrt(32 pi^2/3) M_Pl = " <> fmt[Lcrit] <> " M_Pl to reach kappa_c = 1"];

AppendTo[out, "# SUMMARY " <> ToString[npass] <> " PASS, " <> ToString[nfail] <> " FAIL; run time " <> ToString[Round[AbsoluteTime[] - t0, 0.1]] <> " s"];
Print[Last[out]];
Export[FileNameJoin[{root, "reports", "coupling_wolfram.txt"}], StringRiffle[out, "\n"] <> "\n", "Text"];
