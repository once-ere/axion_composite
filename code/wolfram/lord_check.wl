(* ::Package:: *)
(* lord_check.wl -- PROJECT axion_composite, Stage 5: exact checks, in the Wolfram Language, of the findings on
   E. A. Lord, "General relativity from gauge invariance", Proc. Camb. Phil. Soc. 69 (1971) 423 (Sections 1 and 4),
   and of the association of Lord's group SL(2,C) with the unit bi-quaternions of the project.

   WHY A THIRD PROGRAM.  The Rust program code/rust/lord and the Python program code/python/lord_check.py check every
   equation of Section 4 in floating-point arithmetic, where "zero" means a residual at the rounding level.  This
   program repeats, in EXACT arithmetic, the checks of every equation that does not follow from Lord's definitions as
   printed, together with the relations those findings rest on.  All fields are polynomials in x^0..x^3 with rational
   or Gaussian-rational coefficients chosen at random (fixed seed); their derivatives are taken symbolically; every
   quantity is then evaluated at the rational point p0, and the derivatives at p0 of the composite quantities (the
   frame connection C, the affine connection, the spinor connection in coordinates) are assembled from those of their
   factors by the product rule.  A corrected relation PASSES only if its residual is exactly 0; a printed form is shown
   to fail by an exactly non-zero residual, whose size is printed.  The algebraic statements LD1.08, LD4.05b, LD4.15 and
   LA01-LA08 are proved as identities in symbols (Expand, ComplexExpand), not only at a point; LA09 is an identity
   in the symbols of the reference vectors and of two tangent vectors, at random exact bi-quaternions.

   LORD'S CONVENTIONS USED HERE: eta = diag(1,-1,-1,-1); sigma^mu = (1, sigma_1, sigma_2, sigma_3); eps = i sigma_2;
   sigmabar = -eps sigma^T eps; gamma^a = [[0, sigma^a], [sigmabar^a, 0]]; gamma^5 = -i gamma^0 gamma^1 gamma^2 gamma^3;
   C = diag(eps, -eps); eps_0123 = +1; gamma^ab = (1/2)[gamma^a, gamma^b]; d_a = h_a^mu d/dx^mu; Gamma_a = (1/2) g a_abc
   gamma^bc as printed in (4.15); Lambda^a_b is defined by Lambda^a_b L sigma^b L^dag = sigma^a.  As Lord states on
   p. 435, the Lorentz matrices of vectors are constants: the local transformation is L(x) = S(x) L0 S(x)^-1 with L0
   constant, where sigma^a(x) = S(x) sigma^a S(x)^dag.
   INDEX PLACEMENT IN THE CODE: cv[[b,a,e]] = C_ba^e; gav[[m,n,r]] = Gamma_(mn)^r with the derivative index second,
   D_n v^r = d_n v^r + Gamma_(mn)^r v^m; linv[a,c] = (Lambda^-1)_a^c; h[[a,mu]] = h_a^mu; hi[[mu,a]] = h_mu^a;
   a derivative at p0 carries its direction as the LAST index (gad[[m,n,r,k]] = d_k Gamma_(mn)^r).

   CHECKS (each line "CHECK <id>-wl PASS|FAIL <text>"; the identifiers are those of the Rust and Python programs):
     LD1.07 LD1.08 LD1.13 | LD4.05b LD4.08 LD4.09 LD4.12b LD4.14 LD4.15 LD4.16 LD4.19 LD4.20 LD4.23 LD4.24 LD4.31
     LD4.32 LD4.37 LD4.39 LD4.41 LD4.42 LD4.43 LD4.48 LD4.51a LD4.51b | LA01 ... LA09

   HOW TO RUN:  wolframscript -file code/wolfram/lord_check.wl        (writes reports/lord_wolfram.txt)
*)

root = FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
t0 = AbsoluteTime[];
out = {"# lord_check.wl (Wolfram Language): exact checks of the findings on E. A. Lord (1971), Sections 1 and 4, and of the association of Lord's SL(2,C) with the unit bi-quaternions"};
npass = 0; nfail = 0;
check[id_, ok_, text_] := (If[TrueQ[ok], npass++, nfail++];
   AppendTo[out, "CHECK " <> id <> "-wl " <> If[TrueQ[ok], "PASS", "FAIL"] <> " " <> text]; Print[Last[out]]);
zq[e_] := AllTrue[Flatten[{e}], Together[#] === 0 &];                     (* exactly zero *)
zs[e_] := AllTrue[Flatten[{e}], Expand[ComplexExpand[#]] === 0 &];       (* identically zero; symbols are real *)
sz[e_] := Max[Abs[N[Flatten[{e}]]]];                                      (* size of a non-zero residual *)
fmt[x_] := ToString[NumberForm[N[x], {6, 3}]];

(* ======================= Lord's Section 1 objects (constant matrices) ======================= *)
et = {1, -1, -1, -1};
eta = DiagonalMatrix[et];
pauli = {IdentityMatrix[2], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
eps = {{0, 1}, {-1, 0}};
id2 = IdentityMatrix[2]; id4 = IdentityMatrix[4];
cj[ex_] := ex /. Complex[u1_, u2_] :> Complex[u1, -u2];     (* conjugates the coefficients; the x^mu are real *)
dag[m_] := Transpose[cj[m]];
bar[s_] := -eps . Transpose[s] . eps;                        (* Lord's (1.2), (4.3) *)
gam[s_] := ArrayFlatten[{{0, s}, {bar[s], 0}}];               (* Lord's (1.9), (4.5) *)
blk[m1_, m2_] := ArrayFlatten[{{m1, 0}, {0, m2}}];
comm[m1_, m2_] := m1 . m2 - m2 . m1;
lc[i_, j_, k_, l_] := Signature[{i, j, k, l}];               (* eps_(mu nu rho sigma), eps_0123 = +1, indices shifted by one *)
adj2[m_] := {{m[[2, 2]], -m[[1, 2]]}, {-m[[2, 1]], m[[1, 1]]}};   (* the inverse of a unimodular 2 x 2 matrix *)

(* LD1.07: self-duality of sigma_(mu nu) with Lord's factor i in the dual (1.6) *)
smn = Table[(pauli[[m]] . bar[pauli[[n]]] - pauli[[n]] . bar[pauli[[m]]])/2, {m, 4}, {n, 4}];
low = Table[et[[m]] et[[n]] smn[[m, n]], {m, 4}, {n, 4}];
dual = Table[Sum[I/2 lc[m, n, r, s] smn[[r, s]], {r, 4}, {s, 4}], {m, 4}, {n, 4}];
check["LD1.07", zq[low - dual] && ! zq[low + dual],
  "(1.6), (1.7): sigma_(mu nu) = (1/2) i eps_(mu nu rho sigma) sigma^(rho sigma) holds exactly (self-dual with the factor i); the anti-self-dual sign leaves a residual of size " <> fmt[sz[low + dual]]];

(* LD1.08: the generators, identically in six real symbols lm[a,b] *)
lam = Table[Which[a < b, lm[a, b], a > b, -lm[b, a], True, 0], {a, 4}, {b, 4}];
firstOrder[sg_, coef_] := Module[{gg},
   gg = coef Sum[lam[[c, d]] (sg[[c]] . bar[sg[[d]]] - sg[[d]] . bar[sg[[c]]])/2, {c, 4}, {d, 4}];
   Table[Expand[gg . sg[[a]] + sg[[a]] . dag[gg] + Sum[et[[a]] lam[[a, b]] sg[[b]], {b, 4}]], {a, 4}]];
check["LD1.08", zq[firstOrder[pauli, 1/4]] && ! zq[firstOrder[pauli, -1/4]],
  "(1.8): L = 1 + (1/4) lambda_(mu nu) sigma^(mu nu) with Lambda = 1 + lambda solves Lambda^a_b L sigma^b L^dag = sigma^a to first order, identically in the six real lambda_(mu nu); the coefficient -1/4 does not"];

(* LD1.13: gamma^5 *)
gL = gam /@ pauli;
g5 = -I gL[[1]] . gL[[2]] . gL[[3]] . gL[[4]];
g5b = -I/24 Sum[lc[m, n, r, s] gL[[m]] . gL[[n]] . gL[[r]] . gL[[s]], {m, 4}, {n, 4}, {r, 4}, {s, 4}];
check["LD1.13", zq[g5 - DiagonalMatrix[{1, 1, -1, -1}]] && zq[g5 - g5b] && zq[Table[gL[[m]] . g5 + g5 . gL[[m]], {m, 4}]],
  "(1.13): gamma^5 = -i gamma^0 gamma^1 gamma^2 gamma^3 = -(1/24) i eps_(mu nu rho sigma) gamma^mu gamma^nu gamma^rho gamma^sigma = diag(1, 1, -1, -1), and it anticommutes with every gamma^mu (exact)"];

(* ======================= Section 4: polynomial fields with exact coefficients ======================= *)
xs = {x0, x1, x2, x3};
p0 = {1/3, -1/4, 2/5, -1/7};                                   (* the rational point of evaluation *)
at[ex_] := ex /. Thread[xs -> p0];
SeedRandom[19710423];
rq[] := RandomInteger[{-6, 6}]/RandomInteger[{3, 8}];
rcq[] := rq[] + I rq[];
monos[d_] := Union[Flatten[Outer[Times, ##] & @@ ConstantArray[Prepend[xs, 1], d]]];   (* monomials of degree <= d *)
rpoly[amp_, d_, cplx_] := Sum[amp If[cplx, rcq[], rq[]] mo, {mo, monos[d]}];
lw[p_] := {{1, 0}, {p, 1}}; up[q_] := {{1, q}, {0, 1}};          (* unipotent factors: polynomial inverses *)
inv1[nn_] := id4 - nn + nn . nn - nn . nn . nn;                   (* (1 + nn)^-1 for a nilpotent 4 x 4 matrix *)
g = 4/5;                                                          (* the coupling constant of (4.15) *)

(* the unimodular S(x) of (4.1) and the frame sigma^a(x) = S sigma^a S^dag of (4.2) *)
{pA, pB, pC} = {rpoly[1/2, 1, True], rpoly[1/2, 1, True], rcq[]};
sS = Expand[up[pA] . lw[pB] . up[pC]];
sSi = Expand[up[-pC] . lw[-pB] . up[-pA]];
sig = Table[Expand[sS . pauli[[a]] . dag[sS]], {a, 4}];
sigb = bar /@ sig;
gu = gam /@ sig;                                                  (* gamma^a(x) *)
gd = Table[et[[a]] gu[[a]], {a, 4}];                              (* gamma_a(x) *)
gbu = Table[Expand[comm[gu[[a]], gu[[b]]]/2], {a, 4}, {b, 4}];    (* gamma^ab *)
gbd = Table[et[[a]] et[[b]] gbu[[a, b]], {a, 4}, {b, 4}];         (* gamma_ab *)
(* the auxiliary fields a_abc (antisymmetric in bc) and the spinor connection (4.15) *)
aa = ConstantArray[0, {4, 4, 4}];
Do[If[b < c, With[{pl = rpoly[3/5, 1, False]}, aa[[a, b, c]] = pl; aa[[a, c, b]] = -pl]], {a, 4}, {b, 4}, {c, 4}];
spinconn[k_] := Table[Expand[Sum[k g aa[[a, b, c]] gbu[[b, c]], {b, 4}, {c, 4}]], {a, 4}];
gsp = spinconn[1/2];
(* the derivations d_a = h_a^mu d_mu of (4.6) and the reference vectors of (4.33): h = (1 + upper)(1 + lower) *)
nU = Table[If[j > i, rpoly[1/4, 1, False], 0], {i, 4}, {j, 4}];
nL = Table[If[j < i, rpoly[1/4, 1, False], 0], {i, 4}, {j, 4}];
h = Expand[(id4 + nU) . (id4 + nL)];
hi = Expand[inv1[nL] . inv1[nU]];
da[f_, a_] := Sum[h[[a, mu]] D[f, xs[[mu]]], {mu, 4}];

(* values and derivatives at p0 *)
hv = at[h]; hiv = at[hi];
hdk = Table[at[D[h, xs[[k]]]], {k, 4}];                             (* hdk[[k, a, mu]] = d_k h_a^mu *)
hdd = Table[at[D[h, xs[[m]], xs[[k]]]], {m, 4}, {k, 4}];
hidk = Table[at[D[hi, xs[[k]]]], {k, 4}];
sigv = at[sig]; sigbv = at[sigb]; guv = at[gu]; gdv = at[gd]; gbuv = at[gbu]; gbdv = at[gbd]; gspv = at[gsp]; aav = at[aa];
gspd = Table[at[D[gsp[[a]], xs[[k]]]], {a, 4}, {k, 4}];
sigbd = Table[at[D[sigb[[e]], xs[[k]]]], {e, 4}, {k, 4}];
gdx = Table[at[D[gd[[b]], xs[[mu]]]], {b, 4}, {mu, 4}];
gdxx = Table[at[D[gd[[b]], xs[[mu]], xs[[k]]]], {b, 4}, {mu, 4}, {k, 4}];
dg = Table[Sum[hv[[a, mu]] gdx[[b, mu]], {mu, 4}], {a, 4}, {b, 4}];   (* dg[[a, b]] = d_a gamma_b *)
check["LD4.01", zq[Expand[Det[sS]] - 1] && zq[Expand[sS . sSi] - id2] && zq[Expand[h . hi] - id4],
  "set-up: S(x) is unimodular for all x, and the polynomial inverses of S and of h are exact"];

(* C_ba^e from the upper-right block of d_a gamma_b - [Gamma_a, gamma_b] = C_ba^e gamma_e (4.19) *)
ur[m_] := m[[1 ;; 2, 3 ;; 4]];
mM[gs_] := Table[dg[[a, b]] - comm[gs[[a]], gdv[[b]]], {b, 4}, {a, 4}];
cOf[mm_] := Table[Tr[ur[mm[[b, a]]] . sigbv[[e]]]/2, {b, 4}, {a, 4}, {e, 4}];
mv = mM[gspv]; cv = cOf[mv];
mdk = Table[Sum[hdk[[k, a, mu]] gdx[[b, mu]] + hv[[a, mu]] gdxx[[b, mu, k]], {mu, 4}] - comm[gspd[[a, k]], gdv[[b]]] -
     comm[gspv[[a]], gdx[[b, k]]], {b, 4}, {a, 4}, {k, 4}];
cd = Table[(Tr[ur[mdk[[b, a, k]]] . sigbv[[e]]] + Tr[ur[mv[[b, a]]] . sigbd[[e, k]]])/2, {b, 4}, {a, 4}, {e, 4}, {k, 4}];
check["LD4.19", zq[Table[mv[[b, a]] - Sum[cv[[b, a, e]] gdv[[e]], {e, 4}], {b, 4}, {a, 4}]],
  "(4.19): C_ba^e read off the upper-right block also fits the lower-left block, so D_a gamma_b = d_a gamma_b - [Gamma_a, gamma_b] - C_ba^e gamma_e = 0 exactly"];

(* LD4.05b: arbitrary Hermitian sigma^a (16 real symbols) versus frame fields *)
hm = Table[Sum[cs[a, mu] pauli[[mu]], {mu, 4}], {a, 4}];
pol[m1_, m2_] := Det[m1 + m2] - Det[m1] - Det[m2];                 (* the polarized determinant *)
r05 = Table[Expand[gam[hm[[a]]] . gam[hm[[b]]] + gam[hm[[b]]] . gam[hm[[a]]] - pol[hm[[a]], hm[[b]]] id4], {a, 4}, {b, 4}];
hmNum = Table[Sum[rq[] pauli[[mu]], {mu, 4}] + pauli[[a]], {a, 4}];
devN = Table[pol[hmNum[[a]], hmNum[[b]]] - 2 eta[[a, b]], {a, 4}, {b, 4}];
r05f = Table[guv[[a]] . guv[[b]] + guv[[b]] . guv[[a]] - 2 eta[[a, b]] id4, {a, 4}, {b, 4}];
check["LD4.05b", zq[r05] && zq[r05f] && ! zq[devN],
  "p. 426: for arbitrary Hermitian sigma^a, {gamma^a, gamma^b} = 2 N(sigma^a, sigma^b) with N the polarized determinant, identically in the 16 real entries; the frame fields sigma^a(x) = S sigma^a S^dag give 2 eta^(ab) exactly, a random Hermitian set does not (deviation " <> fmt[sz[devN]] <> ")"];

(* LD4.15: tr(gamma_bc Gamma_a) = -4 g a_abc, identically in 24 symbols aS[a,b,c] *)
asym = Table[Which[b < c, aS[a, b, c], b > c, -aS[a, c, b], True, 0], {a, 4}, {b, 4}, {c, 4}];
gsym = Table[Sum[g asym[[a, b, c]] gbuv[[b, c]]/2, {b, 4}, {c, 4}], {a, 4}];
check["LD4.15", zq[Table[Expand[Tr[gbdv[[b, c]] . gsym[[a]]] + 4 g asym[[a, b, c]]], {a, 4}, {b, 4}, {c, 4}]],
  "(4.15) as printed, Gamma_a = (1/2) g a_abc gamma^bc, gives tr(gamma_bc Gamma_a) = -4 g a_abc identically in the a_abc"];

(* ---------------- the local Lorentz transformation (4.8)-(4.12) ---------------- *)
{al, be, ga0} = {rcq[]/2, rcq[]/2, rcq[]/2};
l0 = {{1 + al, be}, {ga0, (1 + be ga0)/(1 + al)}};
lam0 = Table[et[[b]] Tr[bar[pauli[[a]]] . l0 . pauli[[b]] . dag[l0]]/2, {a, 4}, {b, 4}];
linv[a_, c_] := et[[a]] et[[c]] lam0[[a, c]];
lx = Expand[sS . l0 . sSi]; lxi = Expand[sS . adj2[l0] . sSi];
lxv = at[lx];
e08 = Table[Sum[lam0[[a, b]] lxv . sigv[[b]] . dag[lxv], {b, 4}] - sigv[[a]], {a, 4}];
check["LD4.08", zq[e08] && zq[Transpose[lam0] . eta . lam0 - eta] && zq[Table[Sum[lam0[[a, b]] linv[a, c], {a, 4}] - KroneckerDelta[b, c], {b, 4}, {c, 4}]],
  "(4.8): with L(x) = S L0 S^-1 and the constant Lorentz matrix Lambda^a_b = (1/2) eta_bb tr(sigmabar^a L0 sigma^b L0^dag), Lambda^a_b L sigma^b L^dag = sigma^a exactly"];
check["LD4.09", zq[firstOrder[sigv, 1/4]] && ! zq[firstOrder[sigv, -1/4]],
  "(4.9): the generators (1/4) lambda_ab sigma^ab(x) of the frame fields solve (4.8) to first order identically in the lambda_ab; -1/4 does not"];
l4 = blk[lx, dag[lxi]]; l4i = blk[lxi, dag[lx]];
l4v = at[l4]; l4iv = at[l4i];
dl4 = Table[at[da[l4, b]], {b, 4}]; dl4i = Table[at[da[l4i, b]], {b, 4}];
psi = Table[{rpoly[1/2, 2, True]}, {4}];
psiv = at[psi];
dpsi = Table[at[da[psi, b]], {b, 4}];
dpsit = Table[at[da[l4 . psi, b]], {b, 4}];                        (* d_b (L psi), differentiating the product *)
dnew[v_] := Table[Sum[linv[a, b] v[[b]], {b, 4}], {a, 4}];          (* d'_a = (Lambda^-1)_a^b d_b *)
dnpsit = dnew[dpsit];
lhs12 = Sum[guv[[a]] . dnpsit[[a]], {a, 4}];
free = Sum[guv[[b]] . dpsi[[b]], {b, 4}];
anom = Sum[l4v . guv[[b]] . l4iv . dl4[[b]] . psiv, {b, 4}];
check["LD4.12b", zq[lhs12 - l4v . free - anom] && ! zq[anom] && zq[Table[Sum[lam0[[a, b]] l4v . guv[[b]] . l4iv, {b, 4}] - guv[[a]], {a, 4}]],
  "(4.10)-(4.12): gamma^a = Lambda^a_b L gamma^b L^-1 exactly, and gamma^a d'_a (L psi) = L gamma^b d_b psi + L gamma^b L^-1 (d_b L) psi: (4.11) is not invariant, the anomaly has size " <> fmt[sz[anom]]];

(* LD4.14 *)
lgl = Table[l4v . gspv[[b]] . l4iv, {b, 4}];
dLL = Table[dl4[[b]] . l4iv, {b, 4}];
LdL = Table[l4v . dl4i[[b]], {b, 4}];
gCorr = dnew[lgl] + dnew[dLL]; gPr = dnew[lgl] + LdL; gPr2 = dnew[lgl] + dnew[LdL]; gNl = dnew[lgl] + dLL;
psitv = l4v . psiv;
covres[gn_] := Table[dnpsit[[a]] - gn[[a]] . psitv - Sum[linv[a, b] l4v . (dpsi[[b]] - gspv[[b]] . psiv), {b, 4}], {a, 4}];
check["LD4.14", zq[covres[gCorr]] && ! zq[covres[gPr]] && ! zq[covres[gPr2]] && ! zq[covres[gNl]],
  "D_a psi = d_a psi - Gamma_a psi is covariant exactly when Gamma_a -> (Lambda^-1)_a^b [L Gamma_b L^-1 + (d_b L) L^-1]; the printed + L d_a L^-1 read as L (d_a L^-1) fails (" <> fmt[sz[covres[gPr]]] <> "; with (Lambda^-1) " <> fmt[sz[covres[gPr2]]] <> "), and (d_a L) L^-1 without (Lambda^-1) fails (" <> fmt[sz[covres[gNl]]] <> ")"];

(* LD4.16 *)
anew = Table[-Tr[gbdv[[b, c]] . gCorr[[a]]]/(4 g), {a, 4}, {b, 4}, {c, 4}];
hom3 = Table[Sum[linv[a, e] linv[b, f] linv[c, k] aav[[e, f, k]], {e, 4}, {f, 4}, {k, 4}], {a, 4}, {b, 4}, {c, 4}];
hom2 = Table[Sum[linv[a, e] linv[b, f] aav[[e, f, c]], {e, 4}, {f, 4}], {a, 4}, {b, 4}, {c, 4}];
dl = dnew[dLL];
inh = Table[Tr[gbdv[[b, c]] . dl[[a]]], {a, 4}, {b, 4}, {c, 4}];
r16c = anew - (hom3 - inh/(4 g));
r16p = anew - (hom2 - Table[Tr[gbdv[[b, c]] . LdL[[a]]], {a, 4}, {b, 4}, {c, 4}]/g);
r16two = anew - (hom2 - inh/(4 g));
r16coef = anew - (hom3 - inh/g);
check["LD4.16", zq[r16c] && ! zq[r16p] && ! zq[r16two] && ! zq[r16coef],
  "a_abc -> (Lambda^-1)_a^e (Lambda^-1)_b^f (Lambda^-1)_c^g a_efg - (1/(4g)) tr[gamma_bc (d'_a L) L^-1] exactly; the printed form fails (" <> fmt[sz[r16p]] <> "), two factors Lambda^-1 fail (" <> fmt[sz[r16two]] <> "), the coefficient 1/g fails (" <> fmt[sz[r16coef]] <> ")"];

(* LD4.20 *)
trdg = Table[Tr[dg[[f, b]] . guv[[e]]], {f, 4}, {b, 4}, {e, 4}];      (* tr[(d_f gamma_b) gamma^e] *)
r20c = Table[cv[[b, a, e]] - (2 g et[[e]] aav[[a, b, e]] + trdg[[a, b, e]]/4), {b, 4}, {a, 4}, {e, 4}];
cq = cOf[mM[gspv/2]];
r20q = Table[cq[[b, a, e]] - (g et[[e]] aav[[a, b, e]] + trdg[[a, b, e]]/4), {b, 4}, {a, 4}, {e, 4}];
r20p = Table[cv[[b, a, e]] - (g et[[e]] aav[[a, b, e]] + trdg[[a, b, e]]/2), {b, 4}, {a, 4}, {e, 4}];
check["LD4.20", zq[r20c] && zq[r20q] && ! zq[r20p],
  "C_ba^e = 2 g a_ab^e + (1/4) tr[(d_a gamma_b) gamma^e] exactly with (4.15) as printed; C_ba^e = g a_ab^e + (1/4) tr[...] exactly with Gamma_a = (1/4) g a_abc gamma^bc; the printed g a_ab^e + (1/2) tr[...] fails (" <> fmt[sz[r20p]] <> ")"];

(* LD4.23 *)
lhs23 = Table[Sum[linv[a, f] trdg[[f, b, e]], {f, 4}]/2, {a, 4}, {b, 4}, {e, 4}];
tens23 = Table[Sum[linv[a, f] linv[b, gg] lam0[[e, hh]] trdg[[f, gg, hh]], {f, 4}, {gg, 4}, {hh, 4}]/2, {a, 4}, {b, 4}, {e, 4}];
gbe = Table[et[[b]] gbuv[[b, e]], {b, 4}, {e, 4}];                     (* gamma_b^e *)
r23 = Table[lhs23[[a, b, e]] - tens23[[a, b, e]] - Tr[gbe[[b, e]] . dl[[a]]], {a, 4}, {b, 4}, {e, 4}];
r23p = Table[lhs23[[a, b, e]] - tens23[[a, b, e]] - Tr[gbe[[b, e]] . LdL[[a]]]/2, {a, 4}, {b, 4}, {e, 4}];
check["LD4.23", zq[r23] && ! zq[r23p],
  "(4.21) equals the tensor part of (4.23) plus (Lambda^-1)_a^f tr[gamma_b^e (d_f L) L^-1] exactly; the printed + (1/2) tr[gamma_b^e L d_a L^-1] fails (" <> fmt[sz[r23p]] <> ")"];

(* LD4.24 *)
r24a = Table[et[[e]] cv[[b, a, e]] + et[[b]] cv[[e, a, b]], {b, 4}, {a, 4}, {e, 4}];
r24t = Table[Tr[dg[[a, b]] . gdv[[e]] + gdv[[b]] . dg[[a, e]]], {a, 4}, {b, 4}, {e, 4}];
r24m = Table[If[b != e, dg[[a, b]] . gdv[[e]] + gdv[[b]] . dg[[a, e]], 0], {a, 4}, {b, 4}, {e, 4}];
check["LD4.24", zq[r24a] && zq[r24t] && ! zq[r24m],
  "(4.24): C_bae = -C_eab exactly; (d_a gamma_b) gamma_e + gamma_b d_a gamma_e has zero trace but is not the zero matrix (" <> fmt[sz[r24m]] <> ")"];

(* ---------------- the gauge group (4.30)-(4.32) ---------------- *)
{pD, pE, pF} = {rpoly[2/5, 1, True], rpoly[2/5, 1, True], rcq[]};
s2 = Expand[lw[pD] . up[pE] . lw[pF]]; s2i = Expand[lw[-pF] . up[-pE] . lw[-pD]];
ss2 = blk[s2, dag[s2i]]; ss2i = blk[s2i, dag[s2]];
ss2v = at[ss2]; ss2iv = at[ss2i];
dss2 = Table[at[da[ss2, a]], {a, 4}]; dss2i = Table[at[da[ss2i, a]], {a, 4}];
glC = Table[ss2v . gspv[[a]] . ss2iv + dss2[[a]] . ss2iv, {a, 4}];
glP = Table[ss2v . gspv[[a]] . ss2iv + ss2v . dss2i[[a]], {a, 4}];
dpsig = Table[at[da[ss2 . psi, a]], {a, 4}];
psigv = ss2v . psiv;
gres[gn_] := Table[dpsig[[a]] - gn[[a]] . psigv - ss2v . (dpsi[[a]] - gspv[[a]] . psiv), {a, 4}];
check["LD4.31", zq[gres[glC]] && ! zq[gres[glP]],
  "(4.31): Gamma_a -> S Gamma_a S^-1 + (d_a S) S^-1 keeps D_a psi covariant exactly; the printed + S (d_a S^-1) fails (" <> fmt[sz[gres[glP]]] <> ")"];
gbd2 = Table[ss2v . gbdv[[b, c]] . ss2iv, {b, 4}, {c, 4}];
an2 = Table[-Tr[gbd2[[b, c]] . glC[[a]]]/(4 g), {a, 4}, {b, 4}, {c, 4}];
r32c = an2 - Table[aav[[a, b, c]] - Tr[gbd2[[b, c]] . dss2[[a]] . ss2iv]/(4 g), {a, 4}, {b, 4}, {c, 4}];
r32po = an2 - Table[aav[[a, b, c]] - Tr[gbdv[[b, c]] . ss2v . dss2i[[a]]]/g, {a, 4}, {b, 4}, {c, 4}];
r32pn = an2 - Table[aav[[a, b, c]] - Tr[gbd2[[b, c]] . ss2v . dss2i[[a]]]/g, {a, 4}, {b, 4}, {c, 4}];
check["LD4.32", zq[r32c] && ! zq[r32po] && ! zq[r32pn],
  "(4.32): a_abc -> a_abc - (1/(4g)) tr[gamma'_bc (d_a S) S^-1] exactly; the printed - (1/g) tr[gamma_bc S d_a S^-1] fails (old gamma " <> fmt[sz[r32po]] <> ", new gamma " <> fmt[sz[r32pn]] <> ")"];

(* ---------------- the affine connection (4.37) and its derivatives at p0 ---------------- *)
dh = Table[Sum[hv[[a, mu]] hdk[[mu, b, r]], {mu, 4}], {b, 4}, {r, 4}, {a, 4}];                (* d_a h_b^r *)
ddh = Table[Sum[hdk[[k, a, mu]] hdk[[mu, b, r]] + hv[[a, mu]] hdd[[mu, k, b, r]], {mu, 4}], {b, 4}, {r, 4}, {a, 4}, {k, 4}];
g2v = Table[Sum[cv[[b, a, e]] hv[[e, r]], {e, 4}] - dh[[b, r, a]], {b, 4}, {a, 4}, {r, 4}];  (* Gamma_ba^r *)
g2d = Table[Sum[cd[[b, a, e, k]] hv[[e, r]] + cv[[b, a, e]] hdk[[k, e, r]], {e, 4}] - ddh[[b, r, a, k]], {b, 4}, {a, 4}, {r, 4}, {k, 4}];
gav = Table[Sum[hiv[[m, b]] hiv[[n, a]] g2v[[b, a, r]], {a, 4}, {b, 4}], {m, 4}, {n, 4}, {r, 4}];
gad = Table[Sum[(hidk[[k, m, b]] hiv[[n, a]] + hiv[[m, b]] hidk[[k, n, a]]) g2v[[b, a, r]] + hiv[[m, b]] hiv[[n, a]] g2d[[b, a, r, k]],
     {a, 4}, {b, 4}], {m, 4}, {n, 4}, {r, 4}, {k, 4}];
gdn = hiv . eta . Transpose[hiv];                                     (* g_(mu nu) at p0 *)
gup = Transpose[hv] . eta . hv;                                       (* g^(mu nu) at p0 *)
gdnd = Table[hidk[[k]] . eta . Transpose[hiv] + hiv . eta . Transpose[hidk[[k]]], {k, 4}];   (* d_k g_(mu nu) *)

(* LD4.37 *)
metres[gv_] := Table[gdnd[[m, r, s]] - Sum[gv[[r, m, l]] gdn[[l, s]] + gv[[s, m, l]] gdn[[r, l]], {l, 4}], {m, 4}, {r, 4}, {s, 4}];
dhlit = Table[Sum[hv[[a, mu]] hdk[[mu, a, r]], {mu, 4}], {r, 4}, {a, 4}];       (* the literal d_a h_a^r, no sum *)
galit = Table[Sum[hiv[[m, b]] hiv[[n, a]] (Sum[cv[[b, a, e]] hv[[e, r]], {e, 4}] - dhlit[[r, a]]), {a, 4}, {b, 4}], {m, 4}, {n, 4}, {r, 4}];
vf = Table[rpoly[1/2, 2, False], {4}];
vr = Expand[Transpose[h] . vf];                                       (* v^rho = h_e^rho v^e *)
lhs38 = Table[at[da[vr[[r]], a]] + Sum[gav[[m, n, r]] hv[[a, n]] at[vr[[m]]], {m, 4}, {n, 4}], {a, 4}, {r, 4}];
rhs18 = Table[Sum[hv[[b, r]] (at[da[vf[[b]], a]] + Sum[cv[[e, a, b]] at[vf[[e]]], {e, 4}]), {b, 4}], {a, 4}, {r, 4}];
check["LD4.37", zq[lhs38 - rhs18] && zq[metres[gav]] && zq[gup . gdn - id4] && ! zq[metres[galit]],
  "(4.37) read with d_a h_b^rho, and (4.38) read with D_a v^rho: (4.38) agrees with (4.18) and D_mu g_(rho sigma) = 0 exactly; the printed d_a h_a^rho taken literally is not metric-compatible (" <> fmt[sz[metres[galit]]] <> ")"];

(* LD4.43 *)
tv = Table[gav[[m, n, r]] - gav[[n, m, r]], {m, 4}, {n, 4}, {r, 4}];
symv = Table[(gav[[m, n, r]] + gav[[n, m, r]])/2, {m, 4}, {n, 4}, {r, 4}];
chr = Table[Sum[gup[[r, s]] (gdnd[[n, s, m]] + gdnd[[m, n, s]] - gdnd[[s, m, n]])/2, {s, 4}], {m, 4}, {n, 4}, {r, 4}];
tor = Table[Sum[gup[[r, s]] Sum[tv[[n, s, l]] gdn[[l, m]] + tv[[m, s, l]] gdn[[l, n]], {l, 4}]/2, {s, 4}], {m, 4}, {n, 4}, {r, 4}];
check["LD4.43", zq[symv - chr - tor] && ! zq[symv - chr],
  "(4.43): the symmetric part of Gamma is the Christoffel symbol plus (1/2) g^(rho sigma)(T_(nu sigma mu) + T_(mu sigma nu)) exactly; the Christoffel symbol alone fails when the torsion is not zero (" <> fmt[sz[symv - chr]] <> ")"];

(* LD4.48 *)
gsgv = Table[Sum[hiv[[m, a]] gspv[[a]], {a, 4}], {m, 4}];             (* Gamma_mu = h_mu^a Gamma_a *)
gsgd = Table[Sum[hidk[[k, m, a]] gspv[[a]] + hiv[[m, a]] gspd[[a, k]], {a, 4}], {m, 4}, {k, 4}];
fF = Table[gsgd[[m, n]] - gsgd[[n, m]] + comm[gsgv[[m]], gsgv[[n]]], {m, 4}, {n, 4}];
curv[gv_, gder_] := Table[gder[[p, m, s, n]] - gder[[p, n, s, m]] + Sum[gv[[p, m, l]] gv[[l, n, s]] - gv[[p, n, l]] gv[[l, m, s]], {l, 4}],
   {m, 4}, {n, 4}, {p, 4}, {s, 4}];
rv = curv[gav, gad];
gco = Table[Sum[gbuv[[a, b]] hv[[a, al1]] hv[[b, be1]], {a, 4}, {b, 4}], {al1, 4}, {be1, 4}];   (* gamma^(alpha beta) *)
rg = Table[Sum[gco[[al1, be1]] Sum[rv[[m, n, al1, s]] gdn[[s, be1]], {s, 4}], {al1, 4}, {be1, 4}], {m, 4}, {n, 4}];
check["LD4.48", zq[fF - rg/4] && ! zq[fF - rg/2],
  "(4.47), (4.48): the spinor curvature d_nu Gamma_mu - d_mu Gamma_nu + [Gamma_mu, Gamma_nu] equals (1/4) R_(mu nu alpha beta) gamma^(alpha beta) exactly; the printed 1/2 fails (" <> fmt[sz[fF - rg/2]] <> ")"];

(* LD4.51: first Bianchi identity, for a general connection and for (4.37) *)
cyc[l_, m_, n_] := {{l, m, n}, {m, n, l}, {n, l, m}};
bianchi1[gv_, gder_] := Module[{tt, td, rr, lhs, dt, tq},
   tt = Table[gv[[m, n, r]] - gv[[n, m, r]], {m, 4}, {n, 4}, {r, 4}];
   td = Table[gder[[m, n, r, k]] - gder[[n, m, r, k]], {m, 4}, {n, 4}, {r, 4}, {k, 4}];
   rr = curv[gv, gder];
   lhs = Table[Sum[rr[[t[[1]], t[[2]], t[[3]], s]], {t, cyc[l, m, n]}], {l, 4}, {m, 4}, {n, 4}, {s, 4}];
   dt = Table[Sum[With[{a = t[[1]], b = t[[2]], c = t[[3]]},
        td[[b, c, s, a]] - Sum[gv[[b, a, k]] tt[[k, c, s]] + gv[[c, a, k]] tt[[b, k, s]] - gv[[k, a, s]] tt[[b, c, k]], {k, 4}]],
       {t, cyc[l, m, n]}], {l, 4}, {m, 4}, {n, 4}, {s, 4}];
   tq = Table[Sum[With[{a = t[[1]], b = t[[2]], c = t[[3]]}, Sum[tt[[a, b, k]] tt[[c, k, s]], {k, 4}]], {t, cyc[l, m, n]}],
     {l, 4}, {m, 4}, {n, 4}, {s, 4}];
   {lhs - dt - tq, lhs + dt + tq}];
genc = Table[rpoly[3/10, 2, False], {4}, {4}, {4}];
gcv = at[genc];
gcd = Table[at[D[genc[[m, n, r]], xs[[k]]]], {m, 4}, {n, 4}, {r, 4}, {k, 4}];
{b1c, b1p} = bianchi1[gcv, gcd];
check["LD4.51a", zq[b1c] && ! zq[b1p],
  "general connection: R_(lambda mu nu)^sigma summed cyclically = + D_(lambda T_(mu nu))^sigma + T_(lambda mu)^alpha T_(nu alpha)^sigma, both summed cyclically, exactly; the printed signs fail (" <> fmt[sz[b1p]] <> ")"];
{b2c, b2p} = bianchi1[gav, gad];
check["LD4.51b", zq[b2c] && ! zq[b2p],
  "connection (4.37): the same first Bianchi identity holds exactly; the printed signs fail (" <> fmt[sz[b2p]] <> ")"];

(* ---------------- (4.39)-(4.41): abstract derivations and a GL(4,R) change of reference vectors ---------------- *)
hU = Table[If[j > i, rpoly[1/4, 1, False], 0], {i, 4}, {j, 4}];
hL = Table[If[j < i, rpoly[1/4, 1, False], 0], {i, 4}, {j, 4}];
bigH = Expand[(id4 + hU) . (id4 + hL)];                         (* d_a = H_a^mu d/dx^mu, the abstract derivations *)
bigHi = Expand[inv1[hL] . inv1[hU]];
dH[f_, a_] := Sum[bigH[[a, mu]] D[f, xs[[mu]]], {mu, 4}];
xXv = at[Table[Sum[(dH[bigH[[b, mu]], a] - dH[bigH[[a, mu]], b]) bigHi[[mu, c]], {mu, 4}], {a, 4}, {b, 4}, {c, 4}]];   (* X_ab^c *)
dgr[m_, f_] := Sum[hi[[m, a]] dH[f, a], {a, 4}];                (* d_mu = h_mu^a d_a *)
dgrHi = Table[at[dgr[m, hi[[n, a]]]], {m, 4}, {n, 4}, {a, 4}];
yYv = Table[Sum[hiv[[m, a]] hiv[[n, b]] xXv[[a, b, c]] hv[[c, r]], {a, 4}, {b, 4}, {c, 4}] +
     Sum[(dgrHi[[m, n, a]] - dgrHi[[n, m, a]]) hv[[a, r]], {a, 4}], {m, 4}, {n, 4}, {r, 4}];
f1 = rpoly[1/2, 3, False];
lhs39 = Table[at[dgr[m, dgr[n, f1]] - dgr[n, dgr[m, f1]]], {m, 4}, {n, 4}];
rhs39 = Table[Sum[yYv[[m, n, r]] at[dgr[r, f1]], {r, 4}], {m, 4}, {n, 4}];
check["LD4.39", zq[lhs39 - rhs39],
  "(4.39): [d_mu, d_nu] = Y_(mu nu)^rho d_rho exactly, with Y_(mu nu)^rho = h_mu^a h_nu^b X_ab^c h_c^rho + (d_mu h_nu^a - d_nu h_mu^a) h_a^rho"];
dG = DiagonalMatrix[{6/5, 9/10, 11/10, 4/5}];
nG = Table[If[j > i, rpoly[1/4, 1, False], 0], {i, 4}, {j, 4}];
gG = Expand[dG . (id4 + nG)];                                    (* G^mu_nu(x); det G is constant and not 1 *)
gGi = Expand[inv1[nG] . Inverse[dG]];
hni = Expand[Transpose[gGi] . hi];                               (* h'_mu^a of h'_a^mu = G^mu_nu h_a^nu *)
dgr2[m_, f_] := Sum[hni[[m, a]] dH[f, a], {a, 4}];
wW = Table[at[dgr[al1, gG[[r, la]]] - dgr[la, gG[[r, al1]]]], {r, 4}, {al1, 4}, {la, 4}];
gGv = at[gG]; gGiv = at[gGi];
lhs41 = Table[at[dgr2[m, dgr2[n, f1]] - dgr2[n, dgr2[m, f1]]], {m, 4}, {n, 4}];
yNew = Table[Sum[gGiv[[al1, m]] gGiv[[be1, n]] (Sum[gGv[[r, c]] yYv[[al1, be1, c]], {c, 4}] - wW[[r, al1, be1]]), {al1, 4}, {be1, 4}],
   {m, 4}, {n, 4}, {r, 4}];
rhs41 = Table[Sum[yNew[[m, n, r]] at[dgr2[r, f1]], {r, 4}], {m, 4}, {n, 4}];
detG = Det[gGv];
check["LD4.41", zq[Expand[gG . gGi] - id4] && zq[lhs41 - rhs41] && detG =!= 1 && ! zq[wW],
  "(4.40), (4.41): under h_a^mu -> G^mu_nu h_a^nu, Y transforms as a tensor plus -(G^-1)^alpha_mu (G^-1)^beta_nu (d_alpha G^rho_beta - d_beta G^rho_alpha), exactly; here det G = " <> ToString[detG, InputForm] <> " (not 1), so GL(4,R) suffices; the bracket has size " <> fmt[sz[wW]]];

(* ---------------- (4.42): change of coordinates y(x) ---------------- *)
cY = {11/10, 9/10, 6/5, 4/5};
yMap = Table[cY[[m]] xs[[m]] + If[m < 4, Sum[rq[]/4 mo, {mo, Select[monos[3], (# =!= 1 && FreeQ[#, Alternatives @@ xs[[1 ;; m]]]) &]}], 0], {m, 4}];
gJ = Table[D[yMap[[m]], xs[[n]]], {m, 4}, {n, 4}];               (* G^mu_nu = d y^mu / d x^nu, upper triangular *)
nJ = Expand[Inverse[DiagonalMatrix[cY]] . gJ - id4];
gJi = Expand[inv1[nJ] . Inverse[DiagonalMatrix[cY]]];
hc = Expand[h . Transpose[gJ]];                                  (* the y-components of the reference vectors *)
hci = Expand[Transpose[gJi] . hi];
hcv = at[hc]; hciv = at[hci];
dhc = Table[at[da[hc[[b, r]], a]], {b, 4}, {r, 4}, {a, 4}];
gnv = Table[Sum[hciv[[m, b]] hciv[[n, a]] (Sum[cv[[b, a, e]] hcv[[e, r]], {e, 4}] - dhc[[b, r, a]]), {a, 4}, {b, 4}], {m, 4}, {n, 4}, {r, 4}];
gJv = at[gJ]; gJiv = at[gJi];
dgJi = Table[at[D[gJi[[a, m]], xs[[b]]]], {a, 4}, {m, 4}, {b, 4}];
rhs42 = Table[Sum[gJiv[[b, n]] (Sum[gJiv[[a, m]] gav[[a, b, c]] gJv[[r, c]], {a, 4}, {c, 4}] + Sum[gJv[[r, a]] dgJi[[a, m, b]], {a, 4}]), {b, 4}],
   {m, 4}, {n, 4}, {r, 4}];
check["LD4.42", zq[Expand[gJ . gJi] - id4] && zq[gnv - rhs42],
  "(4.42) with the summed upper index beta on the first factor: the connection (4.37) built from the y-components equals (G^-1)^beta_nu [(G^-1)^alpha_mu Gamma_(alpha beta)^gamma G^rho_gamma + G^rho_alpha d_beta (G^-1)^alpha_mu] exactly (det G = " <> ToString[Det[gJv], InputForm] <> ")"];

(* ======================= the association with the unit bi-quaternions (identities in symbols) ======================= *)
qmul[p_, q_] := Join[{p[[1]] q[[1]] - p[[2]] q[[2]] - p[[3]] q[[3]] - p[[4]] q[[4]]},
   Table[p[[1]] q[[k + 1]] + p[[k + 1]] q[[1]] + Sum[Signature[{i, j, k}] p[[i + 1]] q[[j + 1]], {i, 3}, {j, 3}], {k, 3}]];   (* e_i e_j = -delta_ij + eps_ijk e_k *)
mq[q_] := q[[1]] pauli[[1]] - I (q[[2]] pauli[[2]] + q[[3]] pauli[[3]] + q[[4]] pauli[[4]]);   (* M_LL(q) *)
symq[s_] := Table[s[1, i] + I s[2, i], {i, 4}];        (* a bi-quaternion with real symbols s[1,i], s[2,i] *)
qstar[q_] := ComplexExpand[Conjugate[q]];               (* qtilde: conjugate complex coefficients *)
qbar[q_] := {q[[1]], -q[[2]], -q[[3]], -q[[4]]};        (* quaternion conjugate *)
ctr[m_] := ComplexExpand[ConjugateTranspose[m]];
gq = symq[qa]; hq = symq[qb]; bq = symq[qc];
check["LA01", zs[mq[qmul[gq, hq]] - mq[gq] . mq[hq]] && zs[Det[mq[gq]] - gq . gq] &&
   zs[mq[qstar[qmul[gq, hq]]] - mq[qstar[gq]] . mq[qstar[hq]]] && MatrixRank[Flatten /@ {pauli[[1]], -I pauli[[2]], -I pauli[[3]], -I pauli[[4]]}] == 4,
  "M_LL(gh) = M_LL(g) M_LL(h), det M_LL(g) = g.g, M_LL((gh)tilde) = M_LL(gtilde) M_LL(htilde), identically, and M_LL is a linear bijection: g -> M_LL(gtilde) maps the unit bi-quaternions isomorphically onto SL(2,C)"];
check["LA02", zs[ctr[mq[qstar[gq]]] . mq[gq] - (gq . gq) id2],
  "M_LL(gtilde)^dag M_LL(g) = (g.g) 1 identically, so for unit g Lord's diag(S, (S^dag)^-1) with S = M_LL(gtilde) is S_LL(g) = diag(M_LL(gtilde), M_LL(g))"];
fq = {{1, 0, 0, 0}, {0, I, 0, 0}, {0, 0, I, 0}, {0, 0, 0, I}};
gt = qstar[gq];
check["LA03", AllTrue[Range[4], zq[mq[fq[[#]]] - pauli[[#]]] &] &&
   AllTrue[Range[4], zs[mq[qmul[qmul[gt, fq[[#]]], qbar[qstar[gt]]]] - mq[gt] . pauli[[#]] . ctr[mq[gt]]] &],
  "sigma^mu = M_LL(f_mu) with f_0 = 1, f_k = i e_k, and S sigma^mu S^dag = M_LL(gtilde f_mu gtilde^dag) identically: Lord's change of frame is the project's turning of the frames"];
check["LA04", zq[g5 + DiagonalMatrix[{-1, -1, 1, 1}]] && zq[I gL[[3]] . gL[[1]] - blk[eps, -eps]],
  "Lord's gamma^5 = -gamma^ch_LL with gamma^ch_LL = i gamma^0 gamma^1 gamma^2 gamma^3 = diag(-1, -1, 1, 1), and Lord's C = i gamma^2 gamma^0 = C_LL (exact)"];
psip[q_] := Inverse[eps] . Transpose[mq[q]];
check["LA05", zs[psip[qmul[bq, qbar[gq]]] - mq[gq] . psip[bq]],
  "super-loop spinor charges psi'(b) = E^-1 M_LL(b)^T: psi'(b gbar) = M_LL(g) psi'(b) identically, which by LA02 is (S^dag)^-1 psi'(b), Lord's law for chi"];
lamOf[l_] := Table[et[[b]] Tr[bar[pauli[[a]]] . l . pauli[[b]] . ctr[l]]/2, {a, 4}, {b, 4}];
lLL[m_] := Table[ComplexExpand[Re[Tr[pauli[[mu]] . m . pauli[[nu]] . ctr[m]]/2]], {mu, 4}, {nu, 4}];
check["LA06", zs[lamOf[mq[qstar[gq]]] - lLL[mq[gq]]],
  "Lord's Lambda^a_b = (1/2) eta_bb tr(sigmabar^a L sigma^b L^dag) for L = M_LL(gtilde) equals the project's L_LL(g) = (1/2) Re tr(sigma_mu M_LL(g) sigma_nu M_LL(g)^dag), identically in g"];
uq = {0, u[1] + I v[1], u[2] + I v[2], u[3] + I v[3]};
mU7 = mq[uq];
dl7 = Table[ComplexExpand[Re[Tr[pauli[[m]] . mU7 . pauli[[n]] + pauli[[m]] . pauli[[n]] . ctr[mU7]]/2]], {m, 4}, {n, 4}];
gen7 = Sum[et[[r]] dl7[[r, n]] smn[[r, n]]/4, {r, 4}, {n, 4}];
check["LA07", zs[mq[qstar[uq]] - gen7],
  "generators: for a pure bi-quaternion u, M_LL(utilde) = (1/4) lambda_(mu nu) sigma^(mu nu) with lambda_(rho nu) = eta_(rho rho) dL_LL/dt, identically in u"];

(* LA08: Lord's spinor connection as a field of pure bi-quaternions, and its gauge law, as identities in symbols.
   omq[q] = diag(M_LL(qtilde), M_LL(q)); for a pure u, omq[u] = (1/4) lambda_rn gamma^rn with the real lambda of LA07;
   S_LL(g) = omq[g]; omq[gbar] omq[g] = diag(N(g)^* 1, N(g) 1), so for a unit g omq[gbar] = S_LL(g)^-1; with dg an
   independent symbol (the derivative of g along any derivation), S omq[u] S^-1 + (dS) S^-1 = omq[g u gbar + dg gbar]
   identically, and the scalar part of g u gbar + dg gbar is N(dg, g) = (1/2) d N(g), which is 0 for a unit g. *)
omq[q_] := blk[mq[qstar[q]], mq[q]];
gup = Table[(gL[[b]] . gL[[c]] - gL[[c]] . gL[[b]])/2, {b, 4}, {c, 4}];
okA8 = zs[omq[uq] - Sum[et[[r]] dl7[[r, n]] gup[[r, n]]/4, {r, 4}, {n, 4}]];
dgq = symq[qd];
sg8 = omq[gq]; sgb8 = omq[qbar[gq]]; nrm8 = gq . gq;
okB8 = zs[sgb8 . sg8 - blk[ComplexExpand[Conjugate[nrm8]] id2, nrm8 id2]];
upq8 = qmul[qmul[gq, uq], qbar[gq]] + qmul[dgq, qbar[gq]];
okC8 = zs[sg8 . omq[uq] . sgb8 + omq[dgq] . sgb8 - omq[upq8]];
okD8 = zs[upq8[[1]] - dgq . gq];
check["LA08", okA8 && okB8 && okC8 && okD8,
  "Lord's spinor connection is a field of pure bi-quaternions: diag(M_LL(utilde), M_LL(u)) = (1/4) lambda_rn gamma^rn with real lambda; with S = S_LL(g) and S^-1 = diag(M_LL(gbar tilde), M_LL(gbar)) for a unit g, S Omega(u) S^-1 + (dS) S^-1 = Omega(g u gbar + (dg) gbar), and the scalar part of g u gbar + (dg) gbar is N_LL(dg, g) = (1/2) d N_LL(g): identities in symbols"];

(* LA09: the identification of the tangent space at a point P with M31 by the reference vectors:
   iota_P(V) = E^a_mu V^mu f_a(P), f_a(P) = htilde f_a htilde^dag.  Identities in the 16 symbols E^a_mu and the 8 symbols
   V^mu, W^mu, for random exact Gaussian-rational bi-quaternions htilde, h'tilde, g0 (the factors |N(htilde)|^2 below
   equal 1 for unit bi-quaternions). *)
rbq[] := Table[rq[] + I rq[], {4}];
einS = Table[ee[a, m], {a, 4}, {m, 4}]; vS = Table[vv[m], {m, 4}]; wS = Table[ww[m], {m, 4}];
ht9 = rbq[]; hp9 = rbq[]; g09 = rbq[];
frP[t_] := Table[qmul[qmul[t, fq[[a]]], qbar[qstar[t]]], {a, 4}];
iota9[v_, ein_, fr_] := Sum[(ein . v)[[a]] fr[[a]], {a, 4}];
fP9 = frP[ht9];
iv9 = iota9[vS, einS, fP9]; iw9 = iota9[wS, einS, fP9];
nh9 = ComplexExpand[(ht9 . ht9) Conjugate[ht9 . ht9]];
ok9a = zs[qbar[qstar[iv9]] - iv9];
ok9b = zs[iv9 . iw9 - nh9 (einS . vS) . DiagonalMatrix[et] . (einS . wS)];
ok9c = zs[iota9[vS, einS, frP[qmul[hp9, ht9]]] - qmul[qmul[hp9, iv9], qbar[qstar[hp9]]]];
l09 = lLL[mq[g09]];
k9 = qmul[qmul[ht9, g09], qbar[ht9]];
ok9d = zs[nh9 iota9[vS, l09 . einS, fP9] - qmul[qmul[k9, iv9], qbar[qstar[k9]]]];
check["LA09", ok9a && ok9b && ok9c && ok9d,
  "the reference vectors identify the tangent space at a point with M31: iota_P(V) = E^a_mu V^mu htilde f_a htilde^dag is a point of M31 and N_LL(iota V, iota W) = |N(htilde)|^2 eta_ab E^a_mu E^b_nu V^mu W^nu; a change of representation by h' turns it by h'tilde; a Lorentz rotation E -> L_LL(g0) E turns it by htilde g0 htilde^-1: identities in E, V, W"];

AppendTo[out, "# SUMMARY " <> ToString[npass] <> " PASS, " <> ToString[nfail] <> " FAIL; run time " <> ToString[Round[AbsoluteTime[] - t0, 0.1]] <> " s"];
Print[Last[out]];
Export[FileNameJoin[{root, "reports", "lord_wolfram.txt"}], StringRiffle[out, "\n"] <> "\n", "Text"];
