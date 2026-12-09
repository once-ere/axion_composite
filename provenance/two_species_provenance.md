---
title: "Provenance of the note on the two species"
subtitle: "docs/two_species.md"
date: "2026-12-09"
gate: process
---

# Request

[Def] On 2026-12-09 the author asked, in the project thread, what "two species of the dark spinor" means exactly, and
whether the species are made by applying the creation operator twice to the vacuum. He asked for the answer to be
documented in full, with provenance.

# Sources of each statement

- Definition of the species, equal masses: docs/stage2_model.md, Section 2, paragraph *Species*; ledger AS-EQMASS.
- Charges $2$ and $-1$, anomaly freedom: docs/stage2_model.md, Sections 4 and 8; ledger MA-ANOM (Rust, Wolfram,
  Python).
- Why one species is not enough: docs/stage2_model.md, Section 8; ledger MA-SINGLE (Rust, Wolfram, Python).
- Charge factors of the pair channels: ledger MA-SAMESP (Rust, Wolfram, Python).
- Contact term with one current of each species: ledger AS-NOSAME. No Standard Model charge: ledger AS-NOSM.
- The plane-wave expansion, the anticommutation relations and the Pauli principle are the standard quantization of a
  free Dirac field. They are stated as definitions ([Def]); the note does not compute them.

# New symbols

$\hat c_i(\mathbf p,s)$ and $\hat d_i(\mathbf p,s)$, the annihilation operators of the particle and the antiparticle of
species $i$, with $E_p$ and $u$, $v$. They are added to provenance/MASTER_symbols.md. The letters c and d avoid the
bi-quaternion $\mathbf b$ of the other documents.

# Build

[Def] code/scripts/build_docs.sh ran the claims gate (0 problems) and XeLaTeX.
