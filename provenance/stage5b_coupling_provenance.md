---
title: "Provenance of the document on the dark spinor coupled to gravity"
subtitle: "Stage 5B of PROJECT axion_composite"
date: "2026-12-09"
gate: process
---

# 1. What was asked

Task item 7, parts (v) and (vi). Part (v) asks for the coupling of the dark spinor to Lord's connection and to the gauge
fields of XXX, its covariance, the field equation in a curved space-time, the square of the Dirac operator, the
energy-momentum tensor of the dark spinor and of its condensate, and Einstein's equations with them as source. It asks
for at least the flat FLRW universe and one static example. Part (vi) asks for an analysis: what the coupling predicts,
the role of torsion, whether gravity can contribute to the pairing, and what is classical and what is quantum.

# 2. Programs and their results (2026-12-09)

- `code/python/coupling_check.py` (16/16) and `code/wolfram/coupling_check.wl` (17/17): the identities GC01 to GC12.
- `code/rust/coupling` (13/13): GC13 FLRW as a DAE (IDA), GC14 torsion in FLRW, GC15 gravitational production (CVODE),
  GC16 TOV star, GC17 torsion in the star.
- `code/wolfram/coupling_dae.wl` (6/6): independent checks of GC14 to GC17. Production is solved exactly with parabolic
  cylinder functions; the star uses NDSolve with the BDF method.
- `code/wolfram/coupling_figures.wl`: the four figures.

# 3. Failures on the way, and what was changed

1. GC13a failed by 1.2e-2 near 60 GeV with the smoothed plateau steps of the Standard Model taken from Stage 4. Those
   steps move g and g_s together, which violates rho + p = T s. The program now uses ideal gases of the top, W, Z and
   Higgs below the plateau. T_d/T at the Stage 4 freeze-out changed from Stage 4's 1.0396 to 1.03949.
2. GC13a first read the derivative of an algebraic variable from IDA, which is not under its error control. It now uses
   a central difference on the output grid.
3. GC15 first failed its limit and convergence tests. At a finite time |beta|^2 oscillates by a few per cent. The late-time
   value now uses the first-order adiabatic correction, and Wolfram confirms it against the exact solution.
4. GC16 first failed with 0/0 at the surface of the star. The program now uses the limit x of (dp/dx)/(rho + p).
5. The check IDs of the coupling programs were CP01 to CP12, which collided with the condensate Python report. They
   were renamed GC everywhere and all programs were rerun.
6. GC12 still used the cutoffs of an earlier Stage 4 revision (4.6789e4 GeV at xi_h = 0.5). It now uses 1.6196e5 GeV
   (dmde DE06). The two-component benchmark of zrelic (1.9930e4 GeV) was added.
7. The design notes gave the Stage 4 benchmark as M = 9.32244e3 GeV. That value is stale: the current dmde report gives
   3.2269e4 GeV at xi_h = 0.5, which is used here.

# 4. Choices made without the owner

- The static example is a star of one species with a free degenerate equation of state; pairing is left out of the
  equation of state.
- Gravitational production assumes radiation domination from eta = 0, a conformal vacuum and an unheated dark sector
  (assumption AS-GRAVPROD).
- The benchmark is the quasi-particle-only benchmark of Stage 4. The two-component benchmark of zrelic (M = 3.97e3 GeV)
  makes the torsion and production effects smaller still, since both grow with M.

# 5. The independent audit (2026-12-09)

An independent reader checked the numbers against the reports and recomputed the relic, the unit conversions and the
torsion coefficients by hand; all agreed. Its fourteen findings were acted on as follows.

1. The torsion mean value holds for a normal gas; the paired phase adds an anomalous term, now stated and estimated
   (Section 3), not computed.
2. The sentence that R/4 makes a massive spinor feel the expansion was wrong (R equals 0 in the radiation era); it now
   says that R/4 is the conformal coupling and the mass term couples the spinor to the expansion.
3. The field equation in curved space-time is now written with the contact term and the cubic term of Hehl and Datta;
   the source of Einstein's equations now names the zeugon and the torsion term.
4. GC-TMUNU is now stated for free fields on their mass shell in flat space-time; the claim that the superfluid
   interacts only through gravity and the zeugon was replaced by the assumption AS-NOSM.
5. The gravitational-production relic is now stated as the alternative cosmology of a never-heated dark sector, and
   the dependence of C1 on the assumed onset (about a fifth of C1 above kappa = 3) is stated.
6. The pairing is attributed to the contact term together with the zeugon, not to the zeugon alone.
7. The solar-mass ratio was removed from the ledger and is shown in the text as an arithmetic step; the unit
   conversions are printed in a note line of the Rust report, not in a CHECK line (left as is).
8. The agreement of T_d/T with Stage 4 is now called a check of consistency.
9. "Redshift of the surface" was corrected to the difference of the potential between surface and centre.
10. The star bound is now 6e-10 of the mass of the Sun.
11. The difference between the CVODE and the exact C1 (1.4e-6) and the 8-node comparison are stated.
12. The qualifiers (symmetrized Lagrangian, relative change of H, large kappa) were added.
13. An appendix of the terms from the earlier stages was added; H_M was removed; the mode variable is kappa_k throughout.
14. The literature on the torsion contact term (Hehl and Datta; Kerlick; Poplawski) is now compared.

# Revision 2: one dark spinor field (2026-12-09)

[Def] A Section 0 was added. It states which parts of revision 1 hold for the one field (Sections 2, 4, 5 and 6, with one
species), gives the torsion term in the pair channels of the one field from the exact Fierz form of claim OF-J5
(code/python/onefield_j5.py, code/wolfram/onefield_j5.wl), the fraction $3(\Lambda_{\rm UV}/\bar M_{\rm Pl})^2/(32\pi^2\kappa)$ by
which torsion strengthens the Cooper couplings and weakens the repulsion of $\Phi$, its values at the cutoffs of Stage 4,
revision 9 (claim OF-DMDE), and the statements of revision 1 that belong to the withdrawn model.
