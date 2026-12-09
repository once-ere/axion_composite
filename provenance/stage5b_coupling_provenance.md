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

# 5. Not yet done

The independent audit of this document.
