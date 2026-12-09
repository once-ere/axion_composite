(* prd_examples_check.wl -- exact, symbolic checks of the worked examples of the manuscript "Toward Quantum Gravity".
   Independent of code/python/prd_examples_check.py, which checks the same statements with random numbers.
   Bi-quaternions are lists {x0,x1,x2,x3} of symbols; bi-octonions are pairs {a,b} meaning a + b e4 with the
   Cayley-Dickson product (a + b e4)(c + d e4) = (a c - dbar b) + (d a + b cbar) e4.
   Output: reports/manuscript_examples_wolfram.txt, one line "CHECK PXnn-wl PASS|FAIL ..." per check.
   Run: wolframscript -file code/wolfram/prd_examples_check.wl *)
root = DirectoryName[DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]]];
qmul[{a0_,a1_,a2_,a3_},{b0_,b1_,b2_,b3_}] := {a0 b0-a1 b1-a2 b2-a3 b3, a0 b1+a1 b0+a2 b3-a3 b2,
   a0 b2-a1 b3+a2 b0+a3 b1, a0 b3+a1 b2-a2 b1+a3 b0};
qbar[{a0_,a1_,a2_,a3_}] := {a0,-a1,-a2,-a3};
qnorm[a_] := a . a;
omul[{a_,b_},{c_,d_}] := {qmul[a,c]-qmul[qbar[d],b], qmul[d,a]+qmul[b,qbar[c]]};
onorm[{a_,b_}] := qnorm[a]+qnorm[b];
sym[s_] := Table[Symbol[s<>ToString[k]], {k,0,3}];
X = {sym["xa"], sym["xb"]}; Y = {sym["ya"], sym["yb"]}; Z = {sym["za"], sym["zb"]};
zeroQ[e_] := AllTrue[Flatten[{Expand[e]}], # === 0 &];
lines = {};
report[id_, ok_, text_] := AppendTo[lines, "CHECK " <> id <> If[TrueQ[ok], " PASS ", " FAIL "] <> text];

(* PX01: Moufang identities and alternative laws, as polynomial identities in 24 symbols *)
m1 = zeroQ[omul[Z, omul[X, omul[Z, Y]]] - omul[omul[omul[Z, X], Z], Y]];
m2 = zeroQ[omul[omul[omul[X, Z], Y], Z] - omul[X, omul[Z, omul[Y, Z]]]];
m3 = zeroQ[omul[omul[Z, X], omul[Y, Z]] - omul[omul[Z, omul[X, Y]], Z]];
al = zeroQ[omul[omul[X, X], Y] - omul[X, omul[X, Y]]] && zeroQ[omul[omul[Y, X], X] - omul[Y, omul[X, X]]];
report["PX01-wl", m1 && m2 && m3 && al,
  "the three Moufang identities and both alternative laws hold identically for symbolic bi-octonions (24 complex symbols)"];

(* PX02: (e1 e2) e4 = e3 e4, e1 (e2 e4) = -e3 e4; the associator of symbolic bi-octonions is not identically zero;
   bi-quaternions are associative *)
e[p_] := UnitVector[4, p+1]; z0 = {0,0,0,0};
lhs = omul[omul[{e[1], z0}, {e[2], z0}], {z0, e[0]}]; rhs = omul[{e[1], z0}, omul[{e[2], z0}, {z0, e[0]}]];
assocZero = zeroQ[omul[omul[X, Y], Z] - omul[X, omul[Y, Z]]];
qassoc = zeroQ[qmul[qmul[X[[1]], Y[[1]]], Z[[1]]] - qmul[X[[1]], qmul[Y[[1]], Z[[1]]]]];
report["PX02-wl", lhs === {z0, e[3]} && rhs === {z0, -e[3]} && !assocZero && qassoc,
  "(e1 e2) e4 = e3 e4, e1 (e2 e4) = -e3 e4; the associator of symbolic bi-octonions is not identically zero; bi-quaternions are associative"];

(* PX03: N(xy) = N(x) N(y) identically; xbar = (abar, -b) gives x xbar = xbar x = N(x) e0 *)
nm = zeroQ[onorm[omul[X, Y]] - onorm[X] onorm[Y]];
xb = {qbar[X[[1]]], -X[[2]]};
inv = zeroQ[omul[X, xb] - {onorm[X] e[0], z0}] && zeroQ[omul[xb, X] - {onorm[X] e[0], z0}];
report["PX03-wl", nm && inv, "N(xy) = N(x) N(y) and x xbar = xbar x = N(x) e0, identically: the bi-octonions of complex norm 1 form a Moufang loop"];

(* PX04: eight spinor charges independent over the reals; phi_g keeps the product for g with N(g) = 1 *)
basis = Flatten[Table[{s e[p]}, {p,0,3}, {s,{1,I}}], 2];
realrows = Flatten[{Re[#], Im[#]}] & /@ basis;
G = sym["g"]; phi[{a_,b_}] := {qmul[qmul[G,a],qbar[G]], qmul[b,qbar[G]]};
autom = Expand[phi[omul[X,Y]] - omul[phi[X],phi[Y]]];
(* every component is a multiple of (N(g) - 1) *)
autoOK = AllTrue[Flatten[autom], PolynomialReduce[#, {qnorm[G] - 1}, Join[G, Flatten[{X, Y}]]][[2]] === 0 &];
report["PX04-wl", MatrixRank[realrows] == 8 && autoOK,
  "the eight spinor charges e_p e4, i e_p e4 have real rank 8; phi_g(a + b e4) = g a gbar + (b gbar) e4 keeps the product modulo N(g) = 1"];

(* PX05: Weyl isodoublet psi'(b) = E^-1 M(b)^T *)
sig = {IdentityMatrix[2], PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
Mq[b_] := b[[1]] sig[[1]] - I (b[[2]] sig[[2]] + b[[3]] sig[[3]] + b[[4]] sig[[4]]);
Em = {{0,1},{-1,0}}; psiP[b_] := Inverse[Em] . Transpose[Mq[b]];
B = sym["b"]; V = sym["v"];
r5a = Expand[psiP[qmul[B, qbar[G]]] - Mq[G] . psiP[B]];
ok5a = AllTrue[Flatten[r5a], PolynomialReduce[#, {qnorm[G] - 1}, Join[G, B]][[2]] === 0 &];
ok5b = zeroQ[psiP[qmul[V, B]] - psiP[B] . Transpose[Mq[V]]];
detOK = Expand[Det[Mq[G]] - qnorm[G]] === 0;
report["PX05-wl", ok5a && ok5b && detOK,
  "psi'(b gbar) = M(g) psi'(b) modulo N(g) = 1; psi'(v b) = psi'(b) M(v)^T identically; det M(g) = N(g)"];

(* PX06: isovector: u -> v u vbar on pure quaternions is in SO(3) for v real with N(v) = 1 *)
vr = Table[Symbol["r"<>ToString[k]], {k,0,3}];
Rv = Transpose[Table[qmul[qmul[vr, e[j]], qbar[vr]][[2;;4]], {j,1,3}]];
orth = Expand[Transpose[Rv] . Rv - (vr . vr)^2 IdentityMatrix[3]];
dt = Expand[Det[Rv] - (vr . vr)^3];
report["PX06-wl", zeroQ[orth] && dt === 0 && Expand[Rv - (Transpose[Table[qmul[qmul[-vr, e[j]], qbar[-vr]][[2;;4]], {j,1,3}]])] === ConstantArray[0,{3,3}],
  "R(v)^T R(v) = N(v)^2 and det R(v) = N(v)^3 identically, so R(v) is in SO(3) when N(v) = 1; R(-v) = R(v)"];

(* PX07: the spin-zero pair operator in components; S^T Sing S = Sing for S = diag(M(gtilde), M(g)) with N(g) = 1 *)
Sing = ArrayFlatten[{{-Em, 0}, {0, -Em}}];
m1v = Array[Symbol["m1x"<>ToString[#]] &, 4]; m2v = Array[Symbol["m2x"<>ToString[#]] &, 4];
form = Expand[m1v . Sing . m2v];
want = Expand[-(m1v[[1]] m2v[[2]] - m1v[[2]] m2v[[1]]) - (m1v[[3]] m2v[[4]] - m1v[[4]] m2v[[3]])];
(* exact check of the Lorentz invariance with a rational unit bi-quaternion (a boost) *)
g0 = {5/3, 4 I/3, 0, 0}; g0n = qnorm[g0];
Smat = ArrayFlatten[{{Mq[Conjugate[g0]], 0}, {0, Mq[g0]}}];
lor = Simplify[Transpose[Smat] . Sing . Smat - Sing];
report["PX07-wl", form === want && Sing === -Transpose[Sing] && g0n == 1 && lor === ConstantArray[0, {4,4}],
  "Delta_S = -(m1_1 m2_2 - m1_2 m2_1) - (m1_3 m2_4 - m1_4 m2_3) as a bilinear form; Sing antisymmetric; S^T Sing S = Sing exactly for the boost g = (5/3, 4i/3, 0, 0), N(g) = 1"];

out = FileNameJoin[{root, "reports", "manuscript_examples_wolfram.txt"}];
Export[out, StringRiffle[Join[{"# prd_examples_check.wl (Wolfram Language): worked examples of the manuscript Toward Quantum Gravity, exact and symbolic."},
   lines, {"SUMMARY " <> ToString[Count[lines, _?(StringContainsQ[#, " PASS "] &)]] <> "/" <> ToString[Length[lines]] <> " PASS"}], "\n"] <> "\n", "Text"];
Print /@ lines;
