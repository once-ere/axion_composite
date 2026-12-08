(* ::Package:: *)
(* lord_s5_check.wl -- PROJECT axion_composite, Stage 5: exact checks, in the Wolfram Language, of the equations of
   Sections 2, 3 and 5 of E. A. Lord, "General relativity from gauge invariance", Proc. Camb. Phil. Soc. 69 (1971)
   423, on which the Stage 5 document rests when it follows Lord from his gauge theory (Section 4) to Einstein's
   equations (Section 5): the potentials of the linear spin-2 field (2.26)-(2.37), its interaction (3.10)-(3.22), and
   Section 5 from the special gauge (5.2) to Einstein's equations (5.24) and the Weyl tensor (5.28)-(5.30).

   WHY A SECOND PROGRAM.  The Python program code/python/lord_s5_check.py checks the same equations in floating-point
   arithmetic (residuals at the rounding level; limits g -> 0 by a complex step).  This program repeats every check in
   EXACT arithmetic and by different means, so that each finding that an equation as printed does not follow from
   Lord's definitions rests on two independent computations:
     * Sections 2 and 3: polynomial fields with random rational coefficients (fixed seed) and exact derivatives;
       (2.30) and (3.13)-(3.22) as identities in symbols (proofs, not tests at a point);
     * (5.2): an identity in the 24 symbols a_abc;
     * (5.4), (5.5): a random rational matrix a_a^rho with the coupling g kept as a symbol (rational functions of g);
     * the limits g -> 0 ((5.6), (5.7), the limit of (5.13), (5.16)): polynomial fields, g kept as a symbol, every
       product expanded and cut after the first power of g, and the coefficient of g read off exactly;
     * (5.13), (5.14): a random polynomial connection, g a symbol;
     * the exact relations of a curved metric ((5.12), (5.21)-(5.30), the sign dictionary): the metric of random
       polynomial reference vectors, stored as its Taylor polynomial at x = 0 cut at the total degree 4, with exact
       rational coefficients; a relation that contains k derivatives of the metric is compared on the coefficients of
       degree <= 4 - k, and the covariant derivatives of (5.26), (5.27), (5.29), (5.30) at x = 0.
   A relation PASSES only if its residual is exactly 0; a printed form is shown to fail by an exactly non-zero residual,
   whose largest coefficient is printed.

   LORD'S CONVENTIONS.  eta = diag(1,-1,-1,-1); h_a^mu are the reference vectors and h_mu^a their inverse;
   g^(mu nu) = h_a^mu eta^ab h_b^nu (4.34) and g_(mu nu) its inverse; d_a = h_a^mu d_mu.  The affine connection
   Gamma_(mu nu)^rho carries the direction of the derivative as its SECOND lower index: D_nu v^rho = d_nu v^rho +
   Gamma_(mu nu)^rho v^mu (4.38) and D_nu v_mu = d_nu v_mu - Gamma_(mu nu)^rho v_rho; with zero torsion it is the
   Christoffel symbol (4.43).  The curvature is (4.46): R_(mu nu rho)^sigma = d_nu Gamma_(rho mu)^sigma - d_mu
   Gamma_(rho nu)^sigma + Gamma_(rho mu)^lambda Gamma_(lambda nu)^sigma - Gamma_(rho nu)^lambda Gamma_(lambda mu)^sigma;
   R_(mu nu rho sigma) = R_(mu nu rho)^tau g_(tau sigma); R_(mu nu) = g^(rho sigma) R_(rho mu nu sigma) (5.17);
   R = g^(mu nu) R_(mu nu).  In the special gauge of Section 5: sigma^a = (1, sigma_1, sigma_2, sigma_3), constant;
   sigmabar^a = -eps (sigma^a)^T eps = (1, -sigma_1, -sigma_2, -sigma_3) with eps = [[0, 1], [-1, 0]];
   gamma^a = [[0, sigma^a], [sigmabar^a, 0]]; gamma_a = eta_aa gamma^a; gamma^ab = (1/2)[gamma^a, gamma^b]; the spinor
   connection is Gamma_a = (1/2) g a_abc gamma^bc as printed in (4.15), and the frame connection C_ba^e is defined by
   (4.19), d_a gamma_b - [Gamma_a, gamma_b] - C_ba^e gamma_e = 0.
   INDEX PLACEMENT IN THE CODE (indices run 1..4 for 0..3): h[[a, mu]] = h_a^mu; hi[[mu, a]] = h_mu^a;
   gam[[m, n, r]] = Gamma_(mn)^r; riem[[m, n, r, s]] = R_(mn r)^s; rl[[m, n, r, s]] = R_(mnrs); c[[b, a, e]] = C_ba^e;
   a3[[a, b, c]] = a_abc of (4.15); a2[[a, mu]] = a_a^mu of (5.3).

   CHECKS (each line "CHECK <id>-wl PASS|FAIL <text>"; the identifiers are those of the Python program):
     LD2.26 LD2.30 LD2.36 LD2.37 | LD3.13 LD3.22 LD3.15 | LD5.02 LD5.04 LD5.07 LD5.12 LD5.14 LD5.14L LD5.16 LD5.24 LD5.21
     LD5.26 LD5.27 LD5.28 LD5.29 LD5.SG LD5.09
   HOW TO RUN:  wolframscript -file code/wolfram/lord_s5_check.wl        (writes reports/lord_s5_wolfram.txt)
*)

root = FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
t0 = AbsoluteTime[];
out = {"# lord_s5_check.wl (Wolfram Language): exact checks of Sections 2, 3 and 5 of E. A. Lord (1971): the potentials of the linear spin-2 field, its interaction, the limit g -> 0 and Einstein's equations",
   "# Exact arithmetic: symbols for the identities, the coupling g as a symbol for the limits g -> 0, Taylor polynomials of degree 4 for the curved metric; independent of code/python/lord_s5_check.py"};
npass = 0; nfail = 0;
check[id_, ok_, text_] := (If[TrueQ[ok], npass++, nfail++];
   AppendTo[out, "CHECK " <> id <> "-wl " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text]; Print[Last[out]]);
zp[e_] := AllTrue[Flatten[{e}], Expand[#] === 0 &];                        (* exactly zero: polynomials *)
zq[e_] := AllTrue[Flatten[{e}], Together[#] === 0 &];                      (* exactly zero: rational functions *)
cof[e_, v_] := Flatten[CoefficientList[Expand[e], v]];
sz[e_, v_] := Max[Abs[N[Flatten[cof[#, v] & /@ Flatten[{e}]]]]];          (* largest coefficient of a residual *)
fmt[x_] := ToString[NumberForm[N[x], {6, 3}]];

xs = {x0, x1, x2, x3};
et = {1, -1, -1, -1}; eta = DiagonalMatrix[et]; id4 = IdentityMatrix[4];
ed[m_, n_] := If[m == n, et[[m]], 0];                                     (* eta_(mn) *)
dd[f_, k_] := D[f, xs[[k]]];                                              (* d/dx^(k-1) *)
$MessagePrePrint = (Short[#, 2] &);   (* keep any message short: never print a whole polynomial *)
SeedRandom[19710819];
rq[] := RandomInteger[{-6, 6}]/RandomInteger[{3, 8}];
monos[d_] := Union[Flatten[Outer[Times, ##] & @@ ConstantArray[Prepend[xs, 1], d]]];   (* monomials of degree <= d *)
rpoly[amp_, d_] := Sum[amp rq[] mo, {mo, monos[d]}];                      (* random polynomial of degree <= d *)
rpoly1[amp_, d_] := Sum[amp rq[] mo, {mo, DeleteCases[monos[d], 1]}];   (* the same without constant term *)

(* ============================ Section 2: potentials of the linear spin-2 field ============================ *)
as2 = ConstantArray[0, {4, 4}];                                           (* secondary potentials A_(mu nu) (2.29) *)
Do[If[m <= n, With[{p = rpoly[1, 3]}, as2[[m, n]] = p; as2[[n, m]] = p]], {m, 4}, {n, 4}];
a3f = Table[Expand[dd[as2[[r, m]], s] - dd[as2[[s, m]], r]], {m, 4}, {r, 4}, {s, 4}];            (* (2.32) *)
a4f = Table[Expand[dd[a3f[[r, s, l]], n] - dd[a3f[[n, s, l]], r]], {n, 4}, {r, 4}, {s, 4}, {l, 4}];   (* (2.26) *)
pairR = Table[a4f[[m, n, r, s]] - a4f[[r, s, m, n]], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
skewR = Table[a4f[[m, n, r, s]] + a4f[[m, n, s, r]], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
cycR = Table[a4f[[m, n, r, s]] + a4f[[n, r, m, s]] + a4f[[r, m, n, s]], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
r233 = Table[a3f[[m, r, s]] + a3f[[r, s, m]] + a3f[[s, m, r]], {m, 4}, {r, 4}, {s, 4}];
r234 = Table[dd[a3f[[m, r, s]], l] + dd[a3f[[m, s, l]], r] + dd[a3f[[m, l, r]], s], {m, 4}, {r, 4}, {s, 4}, {l, 4}];
psym = ConstantArray[0, {4, 4, 4}];                                       (* a potential symmetric in its last pair *)
Do[If[s <= l, With[{p = rpoly[1, 3]}, psym[[r, s, l]] = p; psym[[r, l, s]] = p]], {r, 4}, {s, 4}, {l, 4}];
a4s = Table[Expand[dd[psym[[r, s, l]], n] - dd[psym[[n, s, l]], r]], {n, 4}, {r, 4}, {s, 4}, {l, 4}];
symS = Table[a4s[[n, r, s, l]] - a4s[[n, r, l, s]], {n, 4}, {r, 4}, {s, 4}, {l, 4}];
skwS = Table[a4s[[n, r, s, l]] + a4s[[n, r, l, s]], {n, 4}, {r, 4}, {s, 4}, {l, 4}];
check["LD2.26", zp[pairR] && zp[skewR] && zp[cycR] && zp[r233] && zp[r234] && zp[symS] && ! zp[skwS],
  "(2.26) with the potential (2.32), A_(mu rho sigma) = d_sigma A_(rho mu) - d_rho A_(sigma mu) of a symmetric A_(mu nu) (random polynomials of degree 3): A_(mu nu rho sigma) has exactly the symmetries (2.19) and the cyclic symmetry (2.21), and (2.33), (2.34) hold exactly; a potential symmetric in its last two indices gives a tensor exactly symmetric in its last pair, whose skew-symmetry (2.19) fails by coefficients up to " <> fmt[sz[skwS, xs]] <> ": the potential of (2.26) is skew in its last two indices, A_(rho sigma lambda) = -A_(rho lambda sigma)"];

qS[m_, r_, s_] := Which[r < s, q[m, r, s], r > s, -q[m, s, r], True, 0];   (* 24 symbols, skew in (r s) *)
qb[a_, b_, c_] := qS[a, b, c] - qS[b, a, c];                                (* A_[ab]c *)
r230 = Table[qS[m, r, s] - (qb[s, m, r] + qb[m, r, s] - qb[r, s, m])/2, {m, 4}, {r, 4}, {s, 4}];
check["LD2.30", zp[r230],
  "(2.30) read with the last index mu, A_(mu rho sigma) = (1/2)(A_([sigma mu] rho) + A_([mu rho] sigma) - A_([rho sigma] mu)), is an identity in the 24 symbols of a tensor A_(mu rho sigma) skew in (rho sigma) (the printed lambda is not one of the free indices)"];

bs = Table[(a3f[[m, r, s]] + dd[as2[[r, s]], m])/2, {m, 4}, {s, 4}, {r, 4}];   (* bs[[m, s, r]] = B_(mu sigma rho), (2.35) *)
r235a = Table[bs[[m, s, r]] - (dd[as2[[r, m]], s] + dd[as2[[r, s]], m] - dd[as2[[m, s]], r])/2, {m, 4}, {s, 4}, {r, 4}];
r235b = Table[bs[[m, s, r]] - bs[[s, m, r]], {m, 4}, {s, 4}, {r, 4}];
r236c = Table[a4f[[m, n, r, s]] - 2 (dd[bs[[n, s, r]], m] - dd[bs[[m, s, r]], n]), {m, 4}, {n, 4}, {r, 4}, {s, 4}];
r236p = Table[a4f[[m, n, r, s]] - 2 (dd[bs[[m, s, r]], n] - dd[bs[[n, s, r]], m]), {m, 4}, {n, 4}, {r, 4}, {s, 4}];
check["LD2.36", zp[r235a] && zp[r235b] && zp[r236c] && ! zp[r236p] && zp[r236p - 2 a4f],
  "(2.35) holds and B_(mu sigma rho) is symmetric in (mu sigma); with (2.26), A_(mu nu rho sigma) = 2(d_mu B_(nu sigma rho) - d_nu B_(mu sigma rho)) exactly; the printed (2.36), 2(d_nu B_(mu sigma rho) - d_mu B_(nu sigma rho)), is exactly -A_(mu nu rho sigma) (its residual is twice the tensor, coefficients up to " <> fmt[sz[r236p, xs]] <> ")"];

trA = Sum[et[[k]] as2[[k, k]], {k, 4}];
r237 = Table[Sum[et[[m]] a4f[[m, n, r, m]], {m, 4}] - (Sum[et[[k]] dd[dd[as2[[r, n]], k], k], {k, 4}] -
      Sum[et[[k]] (dd[dd[as2[[r, k]], k], n] + dd[dd[as2[[n, k]], k], r]), {k, 4}] + dd[dd[trA, r], n]), {n, 4}, {r, 4}];
check["LD2.37", zp[r237],
  "(2.37): the trace eta^(mu sigma) A_(mu nu rho sigma) of the tensor (2.26) equals exactly the left side of (2.37), so the tensor is traceless exactly when (2.37) holds"];

(* ============================ Section 3: the interaction, as identities in symbols ============================ *)
pairs = {{1, 2}, {1, 3}, {1, 4}, {2, 3}, {2, 4}, {3, 4}};
pidx[m_, n_] := Which[m == n, {0, 0}, m < n, {First[FirstPosition[pairs, {m, n}]], 1}, True, {First[FirstPosition[pairs, {n, m}]], -1}];
wsS[i_, j_] := If[i <= j, ws[i, j], ws[j, i]];                              (* 21 symbols *)
w0 = Table[With[{pi = pidx[m, n], pj = pidx[r, s]}, If[pi[[1]] == 0 || pj[[1]] == 0, 0, pi[[2]] pj[[2]] wsS[pi[[1]], pj[[1]]]]], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
w = Table[w0[[m, n, r, s]] - (w0[[m, n, r, s]] + w0[[n, r, m, s]] + w0[[r, m, n, s]])/3, {m, 4}, {n, 4}, {r, 4}, {s, 4}];   (* the Riemann symmetries *)
etr[x_] := Table[Sum[et[[m]] x[[m, n, r, m]], {m, 4}], {n, 4}, {r, 4}];    (* eta^(mu sigma) X_(mu nu rho sigma) *)
lord322[b_] := Module[{bt = etr[b], bsc}, bsc = Sum[et[[m]] bt[[m, m]], {m, 4}];
   Table[b[[m, n, r, s]] + (ed[m, r] bt[[n, s]] - ed[m, s] bt[[n, r]] + ed[n, s] bt[[m, r]] - ed[n, r] bt[[m, s]])/2 -
     bsc/6 (ed[m, r] ed[n, s] - ed[m, s] ed[n, r]), {m, 4}, {n, 4}, {r, 4}, {s, 4}]];
a0 = lord322[w];                                                           (* the general traceless tensor *)
jsS = Table[If[m <= n, js[m, n], js[n, m]], {m, 4}, {n, 4}];                (* 10 symbols j_(mu nu) *)
jt = Sum[et[[m]] jsS[[m, m]], {m, 4}];
b310 = Table[a0[[m, n, r, s]] + fS (ed[m, r] jsS[[n, s]] - ed[n, r] jsS[[m, s]] + ed[n, s] jsS[[m, r]] - ed[m, s] jsS[[n, r]]), {m, 4}, {n, 4}, {r, 4}, {s, 4}];   (* (3.10), coupling f *)
bt = etr[b310]; bsc = Sum[et[[m]] bt[[m, m]], {m, 4}];
r313 = Table[bt[[m, n]] + fS (2 jsS[[m, n]] + ed[m, n] jt), {m, 4}, {n, 4}];
r319 = Table[bt[[m, n]] + (2 jsS[[m, n]] + ed[m, n] jt), {m, 4}, {n, 4}];
f319 = Table[r319[[m, n]] - (1 - fS) (2 jsS[[m, n]] + ed[m, n] jt), {m, 4}, {n, 4}];
r320 = bsc + 6 fS jt; r320p = bsc + 6 jt;
check["LD3.13", zp[etr[a0]] && zp[r313] && zp[r320] && ! zp[r319] && zp[f319] && zp[r320p - 6 (1 - fS) jt],
  "(3.10) with the general traceless A (21 symbols) and symbols f, j_(mu nu): B_(mu nu) = -f(2 j_(mu nu) + eta_(mu nu) j) (3.13) and B = -6 f j identically; (3.19) and (3.20) as printed, without f, leave exactly (1 - f)(2 j_(mu nu) + eta_(mu nu) j) and 6(1 - f) j, which are zero only for f = 1"];
r321 = Table[fS jsS[[m, n]] - (ed[m, n] bsc/6 - bt[[m, n]])/2, {m, 4}, {n, 4}];
check["LD3.22", zp[r321] && zp[lord322[b310] - a0] && zp[lord322[a0] - a0],
  "(3.21), f j_(mu nu) = (1/2)(eta_(mu nu) B/6 - B_(mu nu)), and (3.22), which recovers A from B, hold identically in the symbols f, j_(mu nu) and the 21 symbols of the tensor; (3.22) applied to a tensor with the Riemann symmetries gives a traceless tensor and leaves a traceless one unchanged"];

(* (3.15): the cyclic identity of the tensor B of (3.10), at first order in the derivatives at a point, exactly.
   tA[[t]] = d_t A_(mnrs): for each t the general traceless tensor with the Riemann symmetries (a0, its 21 symbols
   renamed wt[t, i, j]); pJ[[r, m, n]] = d_r j_(mn): 10 symbols pj[r, m, n] for each r.  Hypotheses: (3.1) with (3.7),
   eta^(t m) d_t A_(m n r s) = f (d_r j_(s n) - d_s j_(r n)).  The linear system is solved exactly for some of the
   symbols, and the cyclic sum d_t B_(m n r s) + d_m B_(n t r s) + d_n B_(t m r s) of (3.10) must then be identically
   zero; without the terms of (3.10) that contain j, and without the hypotheses, it must not be. *)
tA = Table[a0 /. ws[i_, j_] :> wt[t, i, j], {t, 4}];
pJ = Table[If[m <= n, pj[r, m, n], pj[r, n, m]], {r, 4}, {m, 4}, {n, 4}];
hyp315 = Flatten[Table[Sum[et[[t]] tA[[t, t, n, r, s]], {t, 4}] - fS (pJ[[r, s, n]] - pJ[[s, r, n]]), {n, 4}, {r, 4}, {s, 4}]];
vars315 = Union[Cases[{tA, pJ}, _wt | _pj, Infinity]];
cyc315s[withJ_] := Flatten[Table[Sum[With[{a = abc[[1]], b = abc[[2]], c = abc[[3]]},
      tA[[a, b, c, r, s]] + withJ fS (ed[b, r] pJ[[a, c, s]] - ed[c, r] pJ[[a, b, s]] + ed[c, s] pJ[[a, b, r]] - ed[b, s] pJ[[a, c, r]])],
      {abc, {{t, m, n}, {m, n, t}, {n, t, m}}}], {t, 4}, {m, 4}, {n, 4}, {r, 4}, {s, 4}]];
sol315 = Quiet[Solve[Thread[hyp315 == 0], vars315], Solve::svars];   (* an underdetermined linear system: Solve keeps free symbols *)
res315 = cyc315s[1] /. First[sol315];
res315a = cyc315s[0] /. First[sol315];
check["LD3.15", Length[sol315] == 1 && zq[res315] && ! zq[res315a] && ! zq[cyc315s[1]],
  "(3.15) at first order in the derivatives at a point, exactly: with d_t A_(mnrs) the general traceless tensor with the Riemann symmetries for each t and symbols d_r j_(mn) (symmetric), the general solution of (3.1) with (3.7) (" <> ToString[Length[vars315]] <> " symbols, " <> ToString[Length[DeleteCases[Expand[hyp315], 0]]] <> " non-trivial equations, the coupling f a symbol) makes the cyclic sum d_(tau B_(mu nu)) rho sigma of (3.10) identically zero; without the terms of (3.10) that contain j it is not zero on the solutions, nor without the hypotheses"];

(* ============================ Section 5: the special gauge (5.2), in symbols ============================ *)
pauli = {IdentityMatrix[2], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
eps2 = {{0, 1}, {-1, 0}};
bar[s_] := -eps2 . Transpose[s] . eps2;
gamM[s_] := ArrayFlatten[{{0, s}, {bar[s], 0}}];
comm[m1_, m2_] := m1 . m2 - m2 . m1;
gu = gamM /@ pauli;                                                         (* gamma^a, constant *)
gd = Table[et[[a]] gu[[a]], {a, 4}];                                        (* gamma_a *)
guu = Table[comm[gu[[a]], gu[[b]]]/2, {a, 4}, {b, 4}];                       (* gamma^ab *)
gdd = Table[et[[a]] et[[b]] guu[[a, b]], {a, 4}, {b, 4}];                    (* gamma_ab *)
aS[a_, b_, c_] := Which[b < c, aq[a, b, c], b > c, -aq[a, c, b], True, 0];   (* 24 symbols a_abc *)
spinS[k_] := Table[k gs Sum[aS[a, b, c] guu[[b, c]], {b, 4}, {c, 4}], {a, 4}];
cfr[gsp_] := Table[-1/4 Tr[comm[gsp[[a]], gd[[b]]] . gu[[e]]], {b, 4}, {a, 4}, {e, 4}];   (* C_ba^e from (4.19) *)
gsH = spinS[1/2]; cH = cfr[gsH];
r419 = Table[comm[gsH[[a]], gd[[b]]] + Sum[cH[[b, a, e]] gd[[e]], {e, 4}], {a, 4}, {b, 4}];
r502a = Table[cH[[b, a, e]] et[[e]] - 2 gs aS[a, b, e], {a, 4}, {b, 4}, {e, 4}];
r502p = Table[cH[[b, a, e]] et[[e]] - gs aS[a, b, e], {a, 4}, {b, 4}, {e, 4}];
cQ = cfr[spinS[1/4]];
r502q = Table[cQ[[b, a, e]] et[[e]] - gs aS[a, b, e], {a, 4}, {b, 4}, {e, 4}];
check["LD5.02", zp[r419] && zp[r502a] && ! zp[r502p] && zp[r502q],
  "special gauge (constant gamma^a), identically in the 24 symbols a_abc and g: (4.19) is solved by C_ba^e = -(1/4) tr([Gamma_a, gamma_b] gamma^e); with (4.15) as printed C_bae = 2 g a_abe; the printed (5.2), C_bae = g a_abe, holds for Gamma_a = (1/4) g a_abc gamma^bc and not with (4.15) as printed"];

(* ============================ (5.3)-(5.6): reference vectors h = delta + c g a ============================ *)
a2c = Table[rq[]/2, {4}, {4}];                                               (* a_a^rho, a random rational matrix *)
alow = Table[a2c[[m, n]] et[[n]], {m, 4}, {n, 4}];                           (* a_(mu nu) at g -> 0 *)
res504 = <||>;
Do[Module[{h, hi, gdn, alim, ars},
   h = id4 + cc gs a2c; hi = Inverse[h]; gdn = Together[hi . eta . Transpose[hi]];
   alim = D[gdn, gs] /. gs -> 0;                                            (* lim (g_(mu nu) - eta_(mu nu))/g *)
   ars = hi . a2c . gdn;                                                    (* Lord's a_(rho sigma) = h_rho^a a_a^mu g_(mu sigma) *)
   res504[cc] = {alim + (alow + Transpose[alow])/2, Together[D[gdn, gs] + (ars + Transpose[ars])/2]}], {cc, {1/2, 1}}];
check["LD5.04", zq[res504[1/2]] && ! zq[res504[1][[1]]] && ! zq[res504[1][[2]]],
  "with h_a^rho = delta_a^rho + (1/2) g a_a^rho, (5.5), dg_(rho sigma)/dg = -(1/2)(a_(rho sigma) + a_(sigma rho)), holds identically in g (exact rational functions) and A_(mu nu) of (5.6) tends to -(1/2)(a_(mu nu) + a_(nu mu)); with (5.3) as printed, h = delta + g a, both fail (residuals up to " <> fmt[Max[Abs[N[Flatten[res504[1][[1]]]]]]] <> " in the limit and " <> fmt[Max[Abs[N[Flatten[res504[1][[2]] /. gs -> 3/10]]]]] <> " at g = 3/10): (5.4)-(5.7) follow from h = delta + (1/2) g a"];

(* ============================ limits g -> 0 with polynomial fields ============================ *)
o1[e_] := With[{x = Expand[e]}, Coefficient[x, gs, 0] + gs Coefficient[x, gs, 1]];   (* cut after the first power of g *)
c1[e_] := Coefficient[Expand[e], gs, 1];                                      (* the coefficient of g *)
a2p = Table[rpoly[1, 2], {4}, {4}];                                          (* a_a^rho(x) *)
a3p = ConstantArray[0, {4, 4, 4}];                                            (* a_abc(x), skew in (b c) *)
Do[If[b < c, With[{p = rpoly[1, 2]}, a3p[[a, b, c]] = p; a3p[[a, c, b]] = -p]], {a, 4}, {b, 4}, {c, 4}];
hL = id4 + gs a2p/2; hiL = id4 - gs a2p/2;                                    (* h_mu^a exact to first order in g *)

(* (5.7): the affine connection (4.37) in the special gauge, Gamma_(mn)^r = h_m^b h_n^a (C_ba^e h_e^r - d_a h_b^r) *)
kc = Table[-1/4 Tr[comm[guu[[c, d]]/2, gd[[b]]] . gu[[e]]], {b, 4}, {e, 4}, {c, 4}, {d, 4}];
c57 = Table[gs Sum[a3p[[a, c, d]] kc[[b, e, c, d]], {c, 4}, {d, 4}], {b, 4}, {a, 4}, {e, 4}];   (* (4.15) as printed *)
affine437[h_, hi_, cc_] := Module[{inner},
   inner = Table[Sum[cc[[b, a, e]] h[[e, r]], {e, 4}] - Sum[h[[a, k]] dd[h[[b, r]], k], {k, 4}], {b, 4}, {a, 4}, {r, 4}];
   Table[o1[Sum[hi[[m, b]] hi[[n, a]] inner[[b, a, r]], {b, 4}, {a, 4}]], {m, 4}, {n, 4}, {r, 4}]];
lim57 = Map[c1, affine437[hL, hiL, c57], {3}];
lim57h = Map[c1, affine437[hL, hiL, c57/2], {3}];                             (* Gamma_a = (1/4) g a gamma *)
r57c = Table[lim57[[b, m, r]] - (2 a3p[[m, b, r]] et[[r]] - dd[a2p[[b, r]], m]/2), {b, 4}, {m, 4}, {r, 4}];
r57p = Table[lim57[[b, m, r]] - (a3p[[b, m, r]] et[[r]] - dd[a2p[[b, r]], m]/2), {b, 4}, {m, 4}, {r, 4}];
r57q = Table[lim57[[b, m, r]] - (a3p[[m, b, r]] et[[r]] - dd[a2p[[b, r]], m]/2), {b, 4}, {m, 4}, {r, 4}];
r57h = Table[lim57h[[b, m, r]] - (a3p[[m, b, r]] et[[r]] - dd[a2p[[b, r]], m]/2), {b, 4}, {m, 4}, {r, 4}];
r57hp = Table[lim57h[[b, m, r]] - (a3p[[b, m, r]] et[[r]] - dd[a2p[[b, r]], m]/2), {b, 4}, {m, 4}, {r, 4}];
check["LD5.07", zp[r57c] && ! zp[r57p] && ! zp[r57q] && zp[r57h] && ! zp[r57hp],
  "(4.37) in the special gauge with h = delta + (1/2) g a_a^rho gives exactly, as g -> 0, Gamma_(b mu)^rho = g[2 a_(mu b)^rho - (1/2) d_mu a_b^rho] with (4.15) as printed, and g[a_(mu b)^rho - (1/2) d_mu a_b^rho] with Gamma_a = (1/4) g a_abc gamma^bc; the printed (5.7), g[a_(b mu)^rho - (1/2) d_mu a_b^rho], fails with either normalization (coefficients up to " <> fmt[sz[r57p, xs]] <> " and " <> fmt[sz[r57hp, xs]] <> "): the first index of a is the direction of the derivative"];

(* the limit of the curvature (5.13)-(5.15) and the potentials (5.16) *)
gdnL = Map[o1, hiL . eta . Transpose[hiL], {2}];
gupL = Map[o1, Transpose[hL] . eta . hL, {2}];
christ[gup_, gdn_] := Module[{low},
   low = Table[(dd[gdn[[s, m]], n] + dd[gdn[[n, s]], m] - dd[gdn[[m, n]], s])/2, {m, 4}, {n, 4}, {s, 4}];
   Table[o1[Sum[gup[[r, s]] low[[m, n, s]], {s, 4}]], {m, 4}, {n, 4}, {r, 4}]];
riem4[gm_] := Table[dd[gm[[r, m, s]], n] - dd[gm[[r, n, s]], m] +
     Sum[gm[[r, m, l]] gm[[l, n, s]] - gm[[r, n, l]] gm[[l, m, s]], {l, 4}], {m, 4}, {n, 4}, {r, 4}, {s, 4}];   (* (4.46) *)
gamL = christ[gupL, gdnL];
riemL = Map[o1, riem4[gamL], {4}];
rlL = Table[o1[Sum[riemL[[m, n, r, t]] gdnL[[t, s]], {t, 4}]], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
aL = Map[c1, gdnL, {2}];                                                      (* the limit of A_(mu nu) *)
p3L = Table[dd[aL[[r, m]], s] - dd[aL[[s, m]], r], {m, 4}, {r, 4}, {s, 4}];       (* (5.15) *)
p4L = Table[dd[p3L[[r, s, l]], n] - dd[p3L[[n, s, l]], r], {n, 4}, {r, 4}, {s, 4}, {l, 4}];   (* (2.26) *)
bL = Table[(dd[aL[[r, m]], s] + dd[aL[[r, s]], m] - dd[aL[[m, s]], r])/2, {m, 4}, {s, 4}, {r, 4}];   (* (2.35) *)
limR = Map[2 c1[#] &, rlL, {4}];                                               (* lim (2/g) R_(mu nu rho sigma) *)
r514L = limR - p4L;
r514Lc = Table[limR[[m, n, r, s]] - 2 (dd[bL[[n, s, r]], m] - dd[bL[[m, s, r]], n]), {m, 4}, {n, 4}, {r, 4}, {s, 4}];
r514Lp = Table[limR[[m, n, r, s]] - 2 (dd[bL[[m, s, r]], n] - dd[bL[[n, s, r]], m]), {m, 4}, {n, 4}, {r, 4}, {s, 4}];
check["LD5.14L", zp[r514L] && zp[r514Lc] && ! zp[r514Lp],
  "as g -> 0 (h = delta + (1/2) g a, polynomial fields), (2/g) R_(mu nu rho sigma) tends exactly to the tensor (2.26) built from the potentials (5.15) of the limit of A_(mu nu), and equals 2(d_mu B_(nu sigma rho) - d_nu B_(mu sigma rho)), not the printed (2.36) (coefficients up to " <> fmt[sz[r514Lp, xs]] <> ")"];

aLow[m_, n_] := a2p[[m, n]] et[[n]];
cL = Table[o1[Sum[(Sum[hL[[b, m]] hL[[a, n]] gamL[[m, n, r]], {m, 4}, {n, 4}] + Sum[hL[[a, k]] dd[hL[[b, r]], k], {k, 4}]) hiL[[r, e]], {r, 4}]], {b, 4}, {a, 4}, {e, 4}];   (* C_ba^e from (4.37) *)
r424 = Table[cL[[b, a, e]] et[[e]] + cL[[e, a, b]] et[[b]], {b, 4}, {a, 4}, {e, 4}];
gspL = Table[Sum[cL[[b, a, e]] et[[e]]/4 guu[[b, e]], {b, 4}, {e, 4}], {a, 4}];   (* Gamma_a = (1/4) C_bae gamma^be *)
r419L = Table[Map[o1, comm[gspL[[a]], gd[[b]]] + Sum[cL[[b, a, e]] gd[[e]], {e, 4}], {2}], {a, 4}, {b, 4}];
asL = Table[-1/4 c1[Tr[gdd[[b, c]] . gspL[[a]]]], {a, 4}, {b, 4}, {c, 4}];        (* a_abc = -(1/(4g)) tr(gamma_bc Gamma_a) *)
cmr = Table[(aLow[r, m] - aLow[m, r])/2, {m, 4}, {r, 4}];                         (* C_(mu rho) *)
r56 = Table[aL[[m, n]] + (aLow[m, n] + aLow[n, m])/2, {m, 4}, {n, 4}];
r516c = Table[p3L[[n, m, r]] - (-4 asL[[n, m, r]] - dd[cmr[[m, r]], n]), {n, 4}, {m, 4}, {r, 4}];
r516p = Table[p3L[[n, m, r]] - (2 asL[[n, m, r]] + dd[cmr[[m, r]], n]), {n, 4}, {m, 4}, {r, 4}];
r516n = Table[p3L[[n, m, r]] - (4 asL[[n, m, r]] + dd[cmr[[m, r]], n]), {n, 4}, {m, 4}, {r, 4}];
check["LD5.16", zp[r424] && zp[r419L] && zp[r56] && zp[r516c] && ! zp[r516p] && ! zp[r516n],
  "zero torsion, special gauge, h = delta + (1/2) g a_a^rho with polynomial a, to first order in g: C_bae from (4.37) is skew in (b e), Gamma_a = (1/4) C_bae gamma^be solves (4.19), A_(mu nu) tends to -(1/2)(a_(mu nu) + a_(nu mu)), and the potentials (5.15) are exactly A_(nu mu rho) = -4 a_(nu mu rho) - d_nu C_(mu rho), C_(mu rho) = (1/2)(a_(rho mu) - a_(mu rho)), with (4.15) as printed, i.e. -2 a'_(nu mu rho) - d_nu C_(mu rho) with a' = 2a; the printed (5.16), 2 a_(nu mu rho) + d_nu C_(mu rho), fails with a and with a' (coefficients up to " <> fmt[sz[r516p, xs]] <> ", " <> fmt[sz[r516n, xs]] <> ")"];

(* (5.13), (5.14) with a random polynomial connection Gamma = g B *)
bp = Table[rpoly[1, 2], {4}, {4}, {4}];
rp = riem4[gs bp];
quad[m_, n_, r_, s_] := 2 gs Sum[bp[[r, m, l]] bp[[l, n, s]] - bp[[r, n, l]] bp[[l, m, s]], {l, 4}];
r514c = Table[2 rp[[m, n, r, s]]/gs - (2 (dd[bp[[r, m, s]], n] - dd[bp[[r, n, s]], m]) + quad[m, n, r, s]), {m, 4}, {n, 4}, {r, 4}, {s, 4}];
r514p = Table[2 rp[[m, n, r, s]]/gs - (2 (dd[bp[[r, m, s]], n] - dd[bp[[r, n, s]], n]) + quad[m, n, r, s]), {m, 4}, {n, 4}, {r, 4}, {s, 4}];
check["LD5.14", zp[r514c] && ! zp[r514p],
  "(5.13), (5.14) for a random polynomial connection Gamma = g B and a symbol g: (2/g) R_(mu nu rho)^sigma = 2(d_nu B_(rho mu)^sigma - d_mu B_(rho nu)^sigma) + 2g(B_(rho mu)^lambda B_(lambda nu)^sigma - B_(rho nu)^lambda B_(lambda mu)^sigma) identically; with the printed d_nu B_(rho nu)^sigma in the second term it fails (coefficients up to " <> fmt[sz[r514p, Append[xs, gs]]] <> ")"];

(* ============================ exact relations of a curved metric: Taylor polynomials of degree 4 ============================ *)
kJ = 4;
tsub = Thread[xs -> tt xs];
tr[p_, k_] := Total[Take[CoefficientList[Expand[p /. tsub], tt], UpTo[k + 1]]];   (* the part of degree <= k *)
truncArr[arr_, k_] := Map[tr[#, k] &, arr, {ArrayDepth[arr]}];   (* truncate every entry of an array *)
mm[a_, b_, k_] := Table[tr[Sum[a[[i, l]] b[[l, j]], {l, 4}], k], {i, 4}, {j, 4}];
v0[p_] := p /. Thread[xs -> 0];
gL = 83/100;                                                                  (* Lord's coupling *)
hE = id4 + Table[rpoly1[1/5, kJ], {4}, {4}];                                  (* reference vectors h_a^mu *)
nE = hE - id4; n2 = mm[nE, nE, kJ]; n3 = mm[n2, nE, kJ]; n4 = mm[n3, nE, kJ];
hiE = id4 - nE + n2 - n3 + n4;                                                (* h_mu^a, exact to degree 4 *)
gupE = mm[Transpose[hE], mm[eta, hE, kJ], kJ];                                (* g^(mu nu) *)
gdnE = mm[hiE, mm[eta, Transpose[hiE], kJ], kJ];                              (* g_(mu nu) *)
setupOK = zp[mm[hE, hiE, kJ] - id4] && zp[mm[gupE, gdnE, kJ] - id4];
lowE = Table[(dd[gdnE[[s, m]], n] + dd[gdnE[[n, s]], m] - dd[gdnE[[m, n]], s])/2, {m, 4}, {n, 4}, {s, 4}];
gamE = Table[tr[Sum[gupE[[r, s]] lowE[[m, n, s]], {s, 4}], 3], {m, 4}, {n, 4}, {r, 4}];   (* exact to degree 3 *)
gam2 = truncArr[gamE, 2]; gam1 = truncArr[gamE, 1]; gdn2 = truncArr[gdnE, 2]; gup2 = truncArr[gupE, 2]; gup1 = truncArr[gupE, 1];
riemE = Table[tr[dd[gamE[[r, m, s]], n] - dd[gamE[[r, n, s]], m] + Sum[gam2[[r, m, l]] gam2[[l, n, s]] - gam2[[r, n, l]] gam2[[l, m, s]], {l, 4}], 2], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
rlE = Table[tr[Sum[riemE[[m, n, r, t]] gdn2[[t, s]], {t, 4}], 2], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
ricE = Table[tr[Sum[gup2[[r, s]] rlE[[r, m, n, s]], {r, 4}, {s, 4}], 2], {m, 4}, {n, 4}];
rsE = tr[Sum[gup2[[m, n]] ricE[[m, n]], {m, 4}, {n, 4}], 2];

aE = (gdnE - eta)/gL;
r512 = Table[tr[Sum[gamE[[m, n, s]] gdnE[[s, r]], {s, 4}]/gL - (dd[aE[[r, m]], n] + dd[aE[[n, r]], m] - dd[aE[[m, n]], r])/2, 3], {m, 4}, {n, 4}, {r, 4}];
check["LD5.12", setupOK && zp[r512],
  "(5.11), (5.12): for the metric of random polynomial reference vectors with g = 83/100, B_(mu nu rho) = Gamma_(mu nu rho)/g = (1/2)(d_nu A_(rho mu) + d_mu A_(nu rho) - d_rho A_(mu nu)) exactly (Taylor coefficients of degree <= 3)"];

jE = ConstantArray[0, {4, 4}];
Do[If[m <= n, With[{p = rpoly[7/10, 2]}, jE[[m, n]] = p; jE[[n, m]] = p]], {m, 4}, {n, 4}];
jEt = tr[Sum[gup2[[m, n]] jE[[m, n]], {m, 4}, {n, 4}], 2];
weylE = Table[tr[rlE[[m, n, r, s]] + (gdn2[[m, r]] ricE[[n, s]] - gdn2[[m, s]] ricE[[n, r]] + gdn2[[n, s]] ricE[[m, r]] - gdn2[[n, r]] ricE[[m, s]])/2 -
      rsE/6 (gdn2[[m, r]] gdn2[[n, s]] - gdn2[[m, s]] gdn2[[n, r]]), 2], {m, 4}, {n, 4}, {r, 4}, {s, 4}];   (* the bracket of (5.28) *)
aW = 2 weylE/gL;
r522 = Table[tr[Sum[gup2[[r, s]] (aW[[r, m, n, s]] + gL (gdn2[[r, n]] jE[[m, s]] - gdn2[[m, n]] jE[[r, s]] + gdn2[[m, s]] jE[[r, n]] - gdn2[[r, s]] jE[[m, n]])), {r, 4}, {s, 4}] +
      gL (2 jE[[m, n]] + gdn2[[m, n]] jEt), 2], {m, 4}, {n, 4}];
jR = Table[tr[-(ricE[[m, n]] - gdn2[[m, n]] rsE/6)/gL^2, 2], {m, 4}, {n, 4}];
jRt = tr[Sum[gup2[[m, n]] jR[[m, n]], {m, 4}, {n, 4}], 2];
r523 = Table[tr[ricE[[m, n]] + gL^2 (jR[[m, n]] + gdn2[[m, n]] jRt/2), 2], {m, 4}, {n, 4}];
r524 = Table[tr[ricE[[m, n]] - gdn2[[m, n]] rsE/2 + gL^2 (jR[[m, n]] - gdn2[[m, n]] jRt), 2], {m, 4}, {n, 4}];
r521 = Table[tr[2 rlE[[m, n, r, s]]/gL - (aW[[m, n, r, s]] + gL (gdn2[[m, r]] jR[[n, s]] - gdn2[[n, r]] jR[[m, s]] + gdn2[[n, s]] jR[[m, r]] - gdn2[[m, s]] jR[[n, r]])), 2], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
check["LD5.24", zp[r522] && zp[r523] && zp[r524] && zp[r521] && ! zp[ricE],
  "(5.21) with a traceless A gives (5.22), g^(rho sigma) B_(rho mu nu sigma) = -g(2 j_(mu nu) + g_(mu nu) j), exactly; for the random metric (Ricci tensor with coefficients up to " <> fmt[sz[ricE, xs]] <> ") the tensor j_(mu nu) = -(R_(mu nu) - g_(mu nu) R/6)/g^2 satisfies (5.23) and (5.24), R_(mu nu) - (1/2) g_(mu nu) R = -g^2(j_(mu nu) - g_(mu nu) j), and (2/g) R_(mu nu rho sigma) splits exactly as (5.21) with A = (2/g) times the bracket of (5.28) (Taylor coefficients of degree <= 2)"];

(* (5.21) as printed: its third and fourth terms, g_(nu sigma) j_(nu rho) - g_(nu sigma) j_(nu rho), cancel and leave
   g(g_(mu rho) j_(nu sigma) - g_(nu rho) j_(mu sigma)); the corrected bracket is the curved form of (3.10).  The corrected
   bracket has exactly the symmetries of the Riemann tensor and the trace (5.22); the printed one is not skew in (rho sigma)
   and its trace is not (5.22) (A is traceless, so the trace of B is that of the bracket). *)
brF = Table[tr[gL (gdn2[[m, r]] jE[[n, s]] - gdn2[[n, r]] jE[[m, s]] + gdn2[[n, s]] jE[[m, r]] - gdn2[[m, s]] jE[[n, r]]), 2], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
brP = Table[tr[gL (gdn2[[m, r]] jE[[n, s]] - gdn2[[n, r]] jE[[m, s]] + gdn2[[n, s]] jE[[n, r]] - gdn2[[n, s]] jE[[n, r]]), 2], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
symQ[q_] := Table[{q[[m, n, r, s]] + q[[n, m, r, s]], q[[m, n, r, s]] + q[[m, n, s, r]], q[[m, n, r, s]] - q[[r, s, m, n]],
     q[[m, n, r, s]] + q[[n, r, m, s]] + q[[r, m, n, s]]}, {m, 4}, {n, 4}, {r, 4}, {s, 4}];
skQ[q_] := Table[q[[m, n, r, s]] + q[[m, n, s, r]], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
trQ[q_] := Table[tr[Sum[gup2[[r, s]] q[[r, m, n, s]], {r, 4}, {s, 4}] + gL (2 jE[[m, n]] + gdn2[[m, n]] jEt), 2], {m, 4}, {n, 4}];
check["LD5.21", zp[symQ[brF]] && zp[trQ[brF]] && ! zp[skQ[brP]] && ! zp[trQ[brP]],
  "(5.21): its printed third and fourth terms, g_(nu sigma) j_(nu rho) - g_(nu sigma) j_(nu rho), cancel, leaving g(g_(mu rho) j_(nu sigma) - g_(nu rho) j_(mu sigma)), which for the random metric and a random symmetric j_(mu nu) is not skew in (rho sigma) (coefficients up to " <> fmt[sz[skQ[brP], xs]] <> ") and whose trace misses (5.22) (coefficients up to " <> fmt[sz[trQ[brP], xs]] <> "); the bracket g(g_(mu rho) j_(nu sigma) - g_(nu rho) j_(mu sigma) + g_(nu sigma) j_(mu rho) - g_(mu sigma) j_(nu rho)), the curved form of (3.10), has exactly the symmetries of the Riemann tensor and gives (5.22) exactly"];

wtr1 = Table[tr[Sum[gup2[[m, s]] weylE[[m, n, r, s]], {m, 4}, {s, 4}], 2], {n, 4}, {r, 4}];
wtr2 = Table[tr[Sum[gup2[[m, r]] weylE[[m, n, r, s]], {m, 4}, {r, 4}], 2], {n, 4}, {s, 4}];
wsym = Table[{weylE[[m, n, r, s]] + weylE[[n, m, r, s]], weylE[[m, n, r, s]] + weylE[[m, n, s, r]], weylE[[m, n, r, s]] - weylE[[r, s, m, n]],
     weylE[[m, n, r, s]] + weylE[[n, r, m, s]] + weylE[[r, m, n, s]]}, {m, 4}, {n, 4}, {r, 4}, {s, 4}];
rtr = Table[tr[Sum[gup2[[m, s]] rlE[[m, n, r, s]], {m, 4}, {s, 4}], 2], {n, 4}, {r, 4}];
check["LD5.28", zp[wtr1] && zp[wtr2] && zp[wsym] && ! zp[weylE] && ! zp[rtr],
  "(5.28): for the random metric the bracket R_(mu nu rho sigma) + (1/2)(g_(mu rho) R_(nu sigma) - ...) - (1/6) R (g_(mu rho) g_(nu sigma) - g_(mu sigma) g_(nu rho)) (coefficients up to " <> fmt[sz[weylE, xs]] <> ") is exactly traceless in (mu sigma) and in (mu rho) and has the symmetries of the Riemann tensor: it is the Weyl tensor (the Riemann tensor itself has a trace with coefficients up to " <> fmt[sz[rtr, xs]] <> ")"];

vE = Table[tr[Sum[dd[gamE[[n, s, r]], r] - dd[gamE[[r, s, r]], n], {r, 4}] + Sum[gam2[[r, l, r]] gam2[[n, s, l]] - gam2[[n, l, r]] gam2[[r, s, l]], {r, 4}, {l, 4}], 2], {s, 4}, {n, 4}];
check["LD5.SG", zp[ricE + vE] && ! zp[ricE - vE],
  "sign dictionary: for the random metric Lord's Ricci tensor (4.46), (5.17) is exactly minus the Ricci tensor of Landau and Lifshitz, R_(sigma nu) = R^rho_(sigma rho nu) with R^rho_(sigma mu nu) = d_mu Gamma^rho_(nu sigma) - d_nu Gamma^rho_(mu sigma) + Gamma^rho_(mu lambda) Gamma^lambda_(nu sigma) - Gamma^rho_(nu lambda) Gamma^lambda_(mu sigma) (the difference has coefficients up to " <> fmt[sz[ricE - vE, xs]] <> ")"];

(* covariant derivatives at x = 0 (cov0) and as Taylor polynomials of degree <= 1 (covj) *)
g0 = Map[v0, gamE, {3}]; gup0 = Map[v0, gupE, {2}];
cov0[tj_, l_, idx_] := v0[dd[Extract[tj, idx], l]] - Sum[g0[[idx[[sl]], l, k]] v0[Extract[tj, ReplacePart[idx, sl -> k]]], {sl, Length[idx]}, {k, 4}];
covj[tj_, l_, idx_] := tr[dd[Extract[tj, idx], l] - Sum[gam1[[idx[[sl]], l, k]] Extract[tj, ReplacePart[idx, sl -> k]], {sl, Length[idx]}, {k, 4}], 1];
drl0 = Table[cov0[rlE, l, {m, n, r, s}], {l, 4}, {m, 4}, {n, 4}, {r, 4}, {s, 4}];
dric0 = Table[cov0[ricE, l, {m, n}], {l, 4}, {m, 4}, {n, 4}];
divR = Table[Sum[gup0[[l, m]] drl0[[l, m, n, r, s]], {l, 4}, {m, 4}], {n, 4}, {r, 4}, {s, 4}];
r526 = Table[divR[[n, r, s]] - (dric0[[s, r, n]] - dric0[[r, s, n]]), {n, 4}, {r, 4}, {s, 4}];
r526b = Table[divR[[n, r, s]] + (dric0[[s, r, n]] - dric0[[r, s, n]]), {n, 4}, {r, 4}, {s, 4}];
r525 = Table[Sum[gup0[[l, m]] dric0[[l, m, n]], {l, 4}, {m, 4}] - v0[dd[rsE, n]]/2, {n, 4}];
check["LD5.26", zq[r526] && ! zq[r526b] && zq[r525],
  "(5.26) read as D^mu R_(mu nu rho sigma) = D_sigma R_(rho nu) - D_rho R_(sigma nu) holds exactly at x = 0 for the random metric (the printed R_(mu sigma) carries the summed index mu; the opposite sign leaves " <> fmt[Max[Abs[N[Flatten[r526b]]]]] <> "); the twice-contracted identity D^mu(R_(mu nu) - (1/2) g_(mu nu) R) = 0 behind (5.25) holds exactly"];

daw0 = Table[cov0[aW, l, {m, n, r, s}], {l, 4}, {m, 4}, {n, 4}, {r, 4}, {s, 4}];
dj0 = Table[cov0[jR, l, {m, n}], {l, 4}, {m, 4}, {n, 4}];
r527 = Table[Sum[gup0[[l, m]] daw0[[l, m, n, r, s]], {l, 4}, {m, 4}]/gL - (dj0[[r, s, n]] - dj0[[s, r, n]]), {n, 4}, {r, 4}, {s, 4}];
r525b = Table[Sum[gup0[[l, m]] dj0[[l, m, n]], {l, 4}, {m, 4}] - v0[dd[jRt, n]], {n, 4}];
check["LD5.27", zq[r527] && zq[r525b],
  "(5.19), (5.27): with A = (2/g) times the Weyl bracket and j_(mu nu) of (5.23), (1/g) D^mu A_(mu nu rho sigma) = D_rho j_(sigma nu) - D_sigma j_(rho nu) exactly at x = 0; (5.25), D^mu(j_(mu nu) - g_(mu nu) j) = 0, exactly"];

dcw = Table[covj[weylE, l, {m, n, r, s}], {l, 4}, {m, 4}, {n, 4}, {r, 4}, {s, 4}];   (* D_l C_(mnrs), degree <= 1 *)
v3 = Table[tr[Sum[gup1[[l, m]] dcw[[l, m, n, r, s]], {l, 4}, {m, 4}], 1], {n, 4}, {r, 4}, {s, 4}];
dv0 = Table[cov0[v3, k, {n, r, s}], {k, 4}, {n, 4}, {r, 4}, {s, 4}];
r529 = Table[Sum[gup0[[k, n]] dv0[[k, n, r, s]], {k, 4}, {n, 4}], {r, 4}, {s, 4}];
djj = Table[covj[jR, l, {m, n}], {l, 4}, {m, 4}, {n, 4}];
j3 = Table[djj[[r, s, n]] - djj[[s, r, n]], {n, 4}, {r, 4}, {s, 4}];               (* j_(nu rho sigma) of (5.27) *)
dj30 = Table[cov0[j3, k, {n, r, s}], {k, 4}, {n, 4}, {r, 4}, {s, 4}];
r530 = Table[Sum[gup0[[k, n]] dj30[[k, n, r, s]], {k, 4}, {n, 4}], {r, 4}, {s, 4}];
check["LD5.29", zq[r529] && zq[r530] && ! zq[dv0],
  "(5.29), (5.30) at x = 0 for the random metric: D^nu D^mu C_(mu nu rho sigma) = 0 exactly (the single terms D_kappa D^mu C_(mu nu rho sigma) reach " <> fmt[Max[Abs[N[Flatten[dv0]]]]] <> "), and D^nu j_(nu rho sigma) = 0 exactly with j_(nu rho sigma) = D_rho j_(sigma nu) - D_sigma j_(rho nu)"];

(* (5.9), (5.10): the cyclic covariant derivative of a skew tensor and the curl of a covector, as identities in symbols.
   D_mu f_(rho sigma) = d_mu f_(rho sigma) - G^t_(rho mu) f_(t sigma) - G^t_(sigma mu) f_(rho t), with an arbitrary
   connection G^t_(rho mu) = gc[t, r, m] (the last index is the direction of the derivative); the torsion is
   T_(mu nu)^rho = G^rho_(mu nu) - G^rho_(nu mu).  The values of f, A and of their first derivatives at a point are symbols. *)
fs[r_, s_] := Which[r < s, fsym[r, s], r > s, -fsym[s, r], True, 0];
dfs[m_, r_, s_] := Which[r < s, dfsym[m, r, s], r > s, -dfsym[m, s, r], True, 0];
tor509[g_, m_, n_, r_] := g[r, m, n] - g[r, n, m];
dskew509[g_, m_, r_, s_] := dfs[m, r, s] - Sum[g[t, r, m] fs[t, s] + g[t, s, m] fs[r, t], {t, 4}];
cycg[g_, m_, r_, s_] := dskew509[g, m, r, s] + dskew509[g, r, s, m] + dskew509[g, s, m, r];
flat509[m_, r_, s_] := dfs[m, r, s] + dfs[r, s, m] + dfs[s, m, r];
gsym[t_, r_, m_] := (gc[t, r, m] + gc[t, m, r])/2;                           (* a connection without torsion *)
r509g = Table[cycg[gc, m, r, s] - (flat509[m, r, s] - Sum[tor509[gc, r, m, t] fs[t, s] + tor509[gc, s, r, t] fs[t, m]
      + tor509[gc, m, s, t] fs[t, r], {t, 4}]), {m, 4}, {r, 4}, {s, 4}];
r509z = Table[cycg[gsym, m, r, s] - flat509[m, r, s], {m, 4}, {r, 4}, {s, 4}];
r509t = Table[cycg[gc, m, r, s] - flat509[m, r, s], {m, 4}, {r, 4}, {s, 4}];
r510 = Table[(dA[m, n] - Sum[gc[t, n, m] av[t], {t, 4}]) - (dA[n, m] - Sum[gc[t, m, n] av[t], {t, 4}])
     - (dA[m, n] - dA[n, m] - Sum[tor509[gc, n, m, t] av[t], {t, 4}]), {m, 4}, {n, 4}];
check["LD5.09", zp[r509g] && zp[r509z] && ! zp[r509t] && zp[r510],
  "(5.9), (5.10) as identities in symbols: for an arbitrary connection, D_(mu f_(rho sigma)) = d_(mu f_(rho sigma)) - T_(rho mu)^t f_(t sigma) - T_(sigma rho)^t f_(t mu) - T_(mu sigma)^t f_(t rho) with T_(mu nu)^rho = G^rho_(mu nu) - G^rho_(nu mu); with zero torsion D_(mu f_(rho sigma)) = d_(mu f_(rho sigma)), and not with torsion; the curl D_mu A_nu - D_nu A_mu = d_mu A_nu - d_nu A_mu - T_(nu mu)^t A_t"];

AppendTo[out, "# SUMMARY " <> ToString[npass] <> " PASS, " <> ToString[nfail] <> " FAIL; run time " <> ToString[Round[AbsoluteTime[] - t0, 0.1]] <> " s"];
Print[Last[out]];
Export[FileNameJoin[{root, "reports", "lord_s5_wolfram.txt"}], StringRiffle[out, "\n"] <> "\n", "Text"];
