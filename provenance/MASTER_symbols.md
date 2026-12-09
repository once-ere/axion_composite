---
title: "MASTER provenance of the symbols of PROJECT axion_composite"
subtitle: "Every input file, the symbols it uses, every collision between them, and the one meaning that each symbol has in this project"
date: "2026-12-09"
gate: process
---

# 1. Purpose of this document, and how to use it

The project folder holds thirty-six input files: published papers, scanned papers, Wolfram notebooks, printouts of
e-mails and of web pages, a long document of conventions, and the text of the task. These files were written at
different times, by different authors, for different purposes, and they often use **the same glyph for different
objects**. For example, the Greek letter $\kappa$ is a space-time index in one file and the coupling of Einstein's
equations in another, and the project needs a letter for the coupling of a four-fermion interaction; the letter
$\Lambda$ is a Lorentz matrix, a cosmological constant, a momentum cutoff and the scale of quantum chromodynamics,
depending on the file.

This document removes that ambiguity completely. It does four things.

1. It identifies every input file (Section 3) and discusses each one (Section 6): what it is, whether and how it
   is relevant to the project, the notation it uses, which of its symbols collide with symbols of other files or of
   the project, and the remedy adopted.
2. It states the conventions of the project in full (Section 4).
3. It gives the **registry** of the project (Section 5): every symbol that the documents, programs and manuscript of
   the project use, each with exactly one meaning.
4. It lists every collision glyph by glyph, with its resolution (Section 7), and states how the unique symbols are
   promulgated and enforced (Section 8).

Everything that a reader needs is in this document; it does not send the reader to any other file. Where an input
file is named, it is named because it is the subject being discussed, not as a source of definitions: every
definition used by the project is written out here.

This is a record of the process. It states no physical result. The physical results of the project are stated in
the documents where they are derived, each with the identifier of the program check that tests it.

# 2. How the survey was made

**The program.** The program `code/scripts/survey_inputs.py` (Python 3, standard library and the `pdftotext` and
`pdfinfo` utilities) reads every input file in the project folder and writes two tables:

* `data/survey/inputs.csv`: for each file its kind (PDF, notebook, text), its size in bytes, its number of pages (PDF),
  its SHA-256 fingerprint and the number of characters of text that could be extracted;
* `data/survey/glyph_counts.csv`: for each file, the number of occurrences of each of 64 candidate glyphs (the 24
  Greek capitals, the 24 Greek small letters, the variant forms such as $\varkappa$, $\vartheta$, $\varphi$, and the
  Hebrew-like letters and $\mho$). Three spellings are counted: the Unicode character itself, the Wolfram named
  character (for example `\[Kappa]` inside a notebook), and the LaTeX macro (for example `\kappa`, counted only when
  the next character is not a letter, so that `\eta` is not counted inside `\zeta` or `\beta`).

The program writes **only counts and fingerprints**; it writes no text of any input, because the inputs are
copyrighted or private.

**Run.** `python3 code/scripts/survey_inputs.py` (a few seconds). The outputs are committed with the program.

**Reading what the program cannot read.** Several PDF files are scanned images, or set their mathematics in
symbol fonts that `pdftotext` cannot decode; in them the program finds no glyph at all, although the papers are
full of mathematics. Their notation was read from the page images: the 1968 and 1971 papers of E. A. Lord (the 1971 paper
was read in full, all twenty pages), the 1963 paper of P. A. M. Dirac, the 1984, 1985 and 1990 papers of the author,
and the mathematical papers of R. L. Bryant, of R. Harvey and H. B. Lawson, and of R. B. Brown and A. Gray.

**Reading the notebooks.** The Wolfram notebooks were opened with the Wolfram Engine, and the definitions
(assignments `name := ...` and `name = ...`) of every input cell were listed; the symbols below were read from those
lists. The lists themselves stay outside the repository.

**Privacy.** Several printouts (of e-mails and of web pages) and the cover sheet of one scanned paper carry an e-mail
address or a postal address. Such details are never copied into any file of the project, into a commit, or into a
message; this document mentions only that they exist.

**Fingerprint of the 1971 paper of Lord.** The task gives the SHA-256 fingerprint of the file *General relativity from
gauge invariance.pdf*; the fingerprint computed by the survey program agrees with it (Section 3). The file is
copyrighted and is never committed.

# 3. The inputs

The thirty-six input files, with their kind, size, number of pages (PDF) and the first sixteen hexadecimal digits
of their SHA-256 fingerprint (the complete fingerprints are in `data/survey/inputs.csv`). None of these files is
committed to the repository.

| no. | file | kind | bytes | pages | SHA-256 (first 16) |
|:--|:--|:--|--:|--:|:--|
| I1 | `4+4.nb` | notebook | 9348656 | — | 740023233eaa0cd2 |
| I2 | `6dim dirac.pdf` | pdf | 3242945 | 14 | 8d2a2c77c7d0fa0a |
| I3 | `7+1.nb` | notebook | 2127641 | — | 41d252f9852f210c |
| I4 | `A Remarkable Representation.pdf` | pdf | 1033419 | 10 | 56e95fadec54e9b7 |
| I5 | `A new spin-half.pdf` | pdf | 369795 | 5 | 8eddd3a6a63d3853 |
| I6 | `Bessel product.nb` | notebook | 475405 | — | 5e3d97c18050178f |
| I7 | `Bryant-octon-17-2-185-txt.pdf` | pdf | 2325213 | 48 | 85a8fe5049e60b5b |
| I8 | `Calibrated geometries.pdf` | pdf | 4922289 | 111 | af0befdd8949c78c |
| I9 | `Dirac_Einstein-Lovelock_4+4_Nash.nb` | notebook | 1753600 | — | cdbb6a2c0b31ffd6 |
| I10 | `Dirac_Nash_Identity.nb` | notebook | 5011298 | — | 66267b2bf43dc711 |
| I11 | `Einstein-Lovelock-4+4-Nash.nb` | notebook | 1706520 | — | e749997952af0ba6 |
| I12 | `Einstein-Lovelock-7+1-Nash.nb` | notebook | 1835306 | — | af47a11d9a5d9f56 |
| I13 | `Einstein-Lovelock-Eternal.nb` | notebook | 1675561 | — | a0e01b0101bcad8e |
| I14 | `General relativity from gauge invariance.pdf` | pdf | 1092133 | 20 | c928b11e5721bb37 |
| I15 | `Generalized _Kronecker_Delta_4+4.nb` | notebook | 1915427 | — | 23bb4e0c70943e76 |
| I16 | `Gmail - Chiral Anomaly.pdf` | pdf | 572123 | 24 | 603a147948cc606b |
| I17 | `Gmail - Re_ Chiral Anomaly.pdf` | pdf | 1853141 | 36 | 587947c98f019c99 |
| I18 | `Gmail - axion from neutrino.pdf` | pdf | 2291863 | 16 | e6039eee4a59c9a9 |
| I19 | `Identities satisfied.pdf` | pdf | 446962 | 6 | 197d18bfe1891737 |
| I20 | `On the structure of the split octonion algebra.pdf` | pdf | 533895 | 11 | 27fbbfb90522fecb |
| I21 | `Pair_Creation_of_Universes_WaveFunctionOfUniverse-4+4-Einstein-Lovelock-Nash.nb` | notebook | 24489589 | — | 5ee5cb2a95146136 |
| I22 | `Second gravity.pdf` | pdf | 346339 | 27 | 7be828aad7e05b17 |
| I23 | `Vector cross products.pdf` | pdf | 645901 | 15 | a436b29fd6b0e0d8 |
| I24 | `WaveFunctionUniverse-4+4-Einstein-Lovelock-Nash.nb` | notebook | 6065840 | — | d06875b70d0926bd |
| I25 | `WaveFunctionUniverse-4+4-Einstein-Lovelock.nb` | notebook | 6663858 | — | 3e0ef380cc36198c |
| I26 | `axion as composite.pdf` | pdf | 123099263 | 145 | faa67d2c35a9044d |
| I27 | `axion quantum numbers and the labels for its quantum states , in elementary particle physics.pdf` | pdf | 1460746 | 34 | 5f1523fe9b289c57 |
| I28 | `chiral anomaly.pdf` | pdf | 355475 | 19 | b7ab17812730d7fc |
| I29 | `context_M31.md` | text | 171749 | — | 4126ae868a40d438 |
| I30 | `det-g.nb` | notebook | 138767 | — | afca8dcfd94394eb |
| I31 | `field_equations.nb` | notebook | 2032842 | — | 3bd90c1b93aa29c5 |
| I32 | `prompt_axion-00.txt` | text | 117869 | — | cb91672d569076e2 |
| I33 | `prompt_axion-01.txt` | text | 114540 | — | 773d88e941fa6058 |
| I34 | `prompt_axion.txt` | text | 114528 | — | 45a4b33a4a154fa5 |
| I35 | `ref.txt` | text | 3866 | — | 4d6e4ad7273cba59 |
| I36 | `An Automatic Invisible Axion In The SUSY Preon Model.pdf` | pdf | 516450 | 16 | 6609c4b23c96a9cb |

The labels I1 to I36 are used in the rest of this document. The author placed I36 in the folder on 2026-12-08,
after the first survey, in place of entry 7 of the list of task item 9 (Section 6.21). The survey was run again on
that day; the size and fingerprint of I34, the task text, which the author extends as the work proceeds, are
those of that run.

# 4. The conventions of the project

The project adopts the conventions of the conventions document I29 wherever they exist, and adds what the
project needs. They are stated here in full.

**Units.** $c=\hbar=1$. In the condensation programs the momentum cutoff is also the unit of mass:
$\Lambda_{\rm UV}=1$.

**Numbers.** $\mathbb R$, $\mathbb C$, $\mathbb Q$, $\mathbb Z$ are the real, complex and rational numbers and the
integers; $i^2=-1$; $z^*$ is the complex conjugate of $z$.

**Indices.** Greek indices $\mu,\nu,\rho,\sigma$ run over $0,1,2,3$ (coordinates of space-time) and are summed when
they stand twice in one term, once up and once down. Latin indices $a,b,c,d,e$ that stand on a vierbein or on a
quantity referred to a vierbein (Section 5.6) also run over $0,1,2,3$ and are raised and lowered with $\eta$; the
same letters used for the rows and columns of a matrix (as in $[X]_{ab}$) are labels and are not moved by $\eta$.
Latin $j,k,l$ run over $1,2,3$ (directions of space). The letters $\kappa$ and $\lambda$ are **never** used as indices
in the project (they are indices in I29; see Section 7).

**Metric.** $\eta_{\mu\nu}=\mathrm{diag}(1,-1,-1,-1)$; $v\cdot w=\eta_{\mu\nu}v^\mu w^\nu$.

**Pauli matrices.** $\sigma_0=1_2$, $\sigma_1=\begin{pmatrix}0&1\\1&0\end{pmatrix}$,
$\sigma_2=\begin{pmatrix}0&-i\\i&0\end{pmatrix}$, $\sigma_3=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$; the index of
$\sigma_\mu$ is a label, $\sigma^\mu=\sigma_\mu$, and $\bar\sigma^\mu=(\sigma_0,-\sigma_1,-\sigma_2,-\sigma_3)$.
$\mathsf E_{\rm LL}=i\sigma_2$.

**Dirac matrices (chiral basis).** [Def] In block form,

$$\begin{gathered}\gamma^\mu_{\rm LL}=\begin{pmatrix}0&\sigma^\mu\\ \bar\sigma^\mu&0\end{pmatrix},\qquad
\gamma^{\rm ch}_{\rm LL}=i\gamma^0_{\rm LL}\gamma^1_{\rm LL}\gamma^2_{\rm LL}\gamma^3_{\rm LL}=\mathrm{diag}(-1,-1,1,1),\\
C_{\rm LL}=i\gamma^2_{\rm LL}\gamma^0_{\rm LL},\qquad \mathsf{Sing}=C_{\rm LL}\gamma^{\rm ch}_{\rm LL}.\end{gathered}$$

[Def] These matrices obey $\{\gamma^\mu_{\rm LL},\gamma^\nu_{\rm LL}\}=2\eta^{\mu\nu}1_4$. The suffix LL marks the
matrices of this fixed basis; in the documents of the project the suffix may be dropped **only** for $\gamma^\mu$,
$\gamma^{\rm ch}$ and $C$, and only after the document has said so. The spin matrices are
$\Sigma^{\mu\nu}=\tfrac i4[\gamma^\mu_{\rm LL},\gamma^\nu_{\rm LL}]$ (I29) and the generators used with gravity are
$\gamma^{\mu\nu}=\tfrac12(\gamma^\mu_{\rm LL}\gamma^\nu_{\rm LL}-\gamma^\nu_{\rm LL}\gamma^\mu_{\rm LL})$, so that
$\Sigma^{\mu\nu}=\tfrac i2\gamma^{\mu\nu}$.

**Levi-Civita symbol in four dimensions.** $\epsilon_{\mu\nu\rho\sigma}$ is totally antisymmetric with
$\epsilon_{0123}=+1$ (hence $\epsilon^{0123}=-1$). In three dimensions the symbol is written
$\mathrm{sgn}(j,k,l)$ (I29).

**Fonts.** Bold lowercase letters are elements of the algebras of quaternions and octonions and points of
space-time; sans-serif letters are matrices of fixed meaning ($\mathsf L$, $\mathsf S$, $\mathsf{Sing}$) and momenta
($\mathsf k$, $\mathsf p$); a hat marks an operator on a Hilbert space; a symbol without a hat is a number, a matrix or
a classical field. **A label written as a subscript or superscript in upright type (such as LL, UV, cc, ax, 4f, Lo)
is part of the name of the symbol**: $\kappa_{\rm 4f}$ and $\kappa_{\rm E}$ are two different symbols, and neither is
the bare letter $\kappa$.

**Commutator and anticommutator.** $[X,Y]=XY-YX$, $\{X,Y\}=XY+YX$.

# 5. The registry of the project

Every symbol used by the documents, programs and manuscript of the project, with its single meaning. A document
of the project repeats, in its own text, the definition of every symbol it uses (the author's rule that every file
be self-contained); the definition it repeats is the one given here.

## 5.1 Numbers, indices and operations

| symbol | meaning |
|:--|:--|
| $\mu,\nu,\rho,\sigma$ | space-time indices, values 0 to 3 |
| $a,b,c,d,e$ | vierbein (frame) indices, values 0 to 3; also row and column labels of a matrix (stated each time) |
| $j,k,l$ | space indices, values 1 to 3 |
| $\eta_{\mu\nu}$, $\eta_{ab}$ | Minkowski metric $\mathrm{diag}(1,-1,-1,-1)$ |
| $\epsilon_{\mu\nu\rho\sigma}$ | four-dimensional Levi-Civita symbol, $\epsilon_{0123}=+1$ |
| $\mathrm{sgn}(j,k,l)$ | three-dimensional Levi-Civita symbol |
| $\delta^\mu_\nu$, $\delta_{ab}$ | Kronecker symbol |
| $\mathrm{tr}$, $\det$, $X^{\mathsf T}$, $X^*$, $X^\dagger$, $1_n$ | trace, determinant, transpose, complex conjugate, Hermitian conjugate, unit matrix |
| $i$ | the imaginary unit, $i^2=-1$ |
| $\langle\cdot\rangle$ | an average, of one kind in each use, which the document states: the expectation value in a quantum state, as in $\langle\Delta_{\rm LL}\rangle$; a thermal average, as in $\langle\sigma_{\rm ann}v_{\rm rel}\rangle$; or the average over time of a classical field, as in $\langle w\rangle$ of the document on misalignment (Section 5.11) |
| $\mathrm{Tr}$ | (1) the sum over the four left-handed Weyl fields of a product of their charges, as in $\mathrm{Tr}\,\mathrm{PQ}\,Q_\zeta^2$ (model and comparison documents); (2) the trace over momenta and all components of the paired fields in the CJT functional (condensation and comparison documents); the argument tells them apart |
| $\mathsf k$, $\mathsf p$ | momenta (four-vectors); after the rotation to Euclidean momenta, $\mathsf k^2$, $\mathsf p^2\ge0$ |
| $\int_{\mathsf k}$ | the Euclidean loop integral $\int d^4\mathsf k/(2\pi)^4$; for an integrand that does not depend on the direction of $\mathsf k$ it equals $\int\mathsf k^2\,d\mathsf k^2/(16\pi^2)$ (before revision 3 written $\int d\mu(\mathsf k^2)$, which clashed with the index $\mu$) |
| $\mathcal I$, $\mathcal I_2$ | the two basic loop integrals of the condensation, $\mathcal I(M^2)=\int_{\mathsf k}(\mathsf k^2+M^2)^{-1}$ and $\mathcal I_2(M^2)=\int_{\mathsf k}(\mathsf k^2+M^2)^{-2}$, with $M^2\ge0$ a squared mass (before revision 3 the first was written $\mathcal I_1$; the programs write `I1`, the claims ledger I_1) |

## 5.2 Groups and charges

| symbol | meaning |
|:--|:--|
| M31 | flat space-time with one time and three space dimensions |
| $\mathrm{SL}(2,\mathbb C)$ | the group of complex $2\times2$ matrices of determinant 1 (the spin group of M31) |
| $\mathsf S_{\rm LL}(\mathbf g)$ | the $4\times4$ spinor matrix of the element $\mathbf g$ of $\mathrm{SL}(2,\mathbb C)$ |
| $\mathsf L$ | an element of the Lorentz group $\mathrm O(3,1)$ (a $4\times4$ real matrix) |
| $\mathrm{cg}$ | the compact factor of the gauge group of the task, $\mathrm{cg}\rtimes\mathrm{ncg}$ |
| $\mathrm{ncg}$ | the non-compact factor; it contains the Poincare group |
| $\mathrm{XXX}$ | the group with $\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\rtimes\mathrm{XXX}$ (the name used by the task); it is the normal subgroup $\mathrm{cg}\times\mathrm T_4$ of the internal phases and the translations, and the decomposition is $\mathrm{SL}(2,\mathbb C)\ltimes(\mathrm{cg}\times\mathrm T_4)$ (document on Lord's paper, Section 7.1) |
| $\mathrm T_4$ | the group of the translations of M31, the normal subgroup of the Poincare group $\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes\mathrm T_4$ |
| $\mathrm U(1)_\zeta$ | the gauged dark abelian group; its gauge boson is the zeugon |
| $q_\zeta$, $q_1$, $q_2$ | the charge of $\mathrm U(1)_\zeta$; its values on the two dark-spinor species, $q_1=+2$, $q_2=-1$ |
| $g_\zeta$, $\alpha_\zeta$ | the gauge coupling of $\mathrm U(1)_\zeta$ and $\alpha_\zeta=g_\zeta^2/(4\pi)$ |
| $\mathrm U(1)_{\rm D}$ | dark-spinor number (both species rotate by the same phase) |
| $\mathrm U(1)_{\rm D3}$ | relative dark-spinor number (the species rotate by opposite phases); it is the **custodial** group, also written $\mathrm U(1)_{\rm cust}$ |
| $\mathrm U(1)_{\rm PQ}$ | the global Peccei-Quinn group of the dark spinors (opposite phases on the two chiralities) |
| $\mathrm U(1)_{\rm A3}$ | the species-odd axial group (opposite chiral phases on the two species, with opposite signs for the two species); in the paired vacuum it is the unbroken factor UNK |
| UNK | the unbroken factor named by the task; in the model it is $\mathrm U(1)_{\rm A3}$ when $m_\mho=0$ (the mass term breaks it) |
| $\mathbb Z_2$ | the group of order two. The unbroken internal group of the paired vacuum at $m_\mho=0$ is $(\mathrm U(1)_{\rm A3}\times\mathrm U(1)_{\rm D3})/\mathbb Z_2=(\mathrm{UNK}\times\mathrm U(1)_{\rm cust})/\mathbb Z_2$, because the rotations of A3 and of D3 by the angle $\pi$ both act as $-1$ on every chiral field (revision 4 of the model and condensation documents) |
| $K_8$ | the subgroup of order 8 of the four phase groups that acts trivially on the fields; $\mathrm{cg}=(\mathrm U(1)_\zeta\times\mathrm U(1)_{\rm D3}\times\mathrm U(1)_{\rm PQ}\times\mathrm U(1)_{\rm A3})/K_8$ |
| $\rho_\zeta$ | a ratio of zeugon-mass contributions that equals one in the paired vacuum, as a consequence of the dynamics (defined in the model document) |
| $\mathrm U(1)_{\rm em}$, $Q_{\rm em}$ | electromagnetism of the Standard Model and the electric charge (never carried by a dark spinor) |

## 5.3 Fields and particles

| symbol | meaning |
|:--|:--|
| $\mho$ (read "mho") | **the dark spinor**: a four-component quantized fermion field whose components are complex anticommuting (Grassmann) operators; the glyph $\mho$ is used for nothing else |
| $\mho_1$, $\mho_2$ | WITHDRAWN on 2026-12-09: the two species of the earlier two-field model; the model has one field (Section 5.12) |
| $\bar\mho_i$ | the Dirac adjoint $\mho_i^\dagger\gamma^0_{\rm LL}$ |
| $\mho_{i,\rm L}$, $\mho_{i,\rm R}$ | the chiral parts ($\gamma^{\rm ch}_{\rm LL}=-1$ and $+1$) |
| $m_\mho$ | the mass parameter of the dark spinor in the Lagrangian (may be zero) |
| $m_{\mho1}$, $m_{\mho2}$ | the bare masses of the two species, when they are allowed to differ; the model takes $m_{\mho1}=m_{\mho2}=m_\mho$ (model and dark-matter documents, revision 5.1) |
| $\mathcal Z_\mu$, $\mathcal Z_{\mu\nu}$ | the zeugon field (the gauge field of $\mathrm U(1)_\zeta$) and its field strength |
| $M_\zeta$ | the zeugon mass |
| $V_{\rm ds}$ | the self-interaction potential of the dark spinor (quadratic plus quartic in the bilinears) |
| $G_{\rm 4f}$, $\kappa_{\rm 4f}$ | the dimensionful four-fermion (contact) coupling and its dimensionless form $\kappa_{\rm 4f}=G_{\rm 4f}\Lambda_{\rm UV}^2/(4\pi^2)$ |
| $\lambda_\zeta$ | the dimensionless zeugon coupling of the ladder kernel, $\lambda_\zeta=2\alpha_\zeta/\pi$ |
| $\Lambda_{\rm UV}$ | the momentum cutoff of the dark sector |
| $\mathcal L$, $\mathcal S$, $\mathcal H$ | Lagrangian density, action, Hamiltonian density |
| $T^{\mu\nu}$ | energy-momentum tensor |
| $\check\chi^s$ | the two-component spin states of antiparticles (written $\zeta^s$ in I29; renamed, Section 7) |

## 5.4 Condensation: the three methods

| symbol | meaning |
|:--|:--|
| CJT | the method of Cornwall, Jackiw and Tomboulis (two-particle-irreducible effective action) |
| HS | the Hubbard-Stratonovich method (an auxiliary pair field) |
| KS | the Kohn-Sham-type method of the project: the CJT functional restricted to a gap that does not depend on momentum |
| $\Delta_{\rm pair}(\mathsf p)$, $\Delta_{\rm pair}$ | the **pair amplitude**: the off-diagonal (particle-particle) self-energy in the Nambu space of the pair, and its value when it does not depend on momentum (before revision 3 written $\Delta_{\rm gap}$ and called the gap function) |
| gap (a word, not a symbol) | the least energy needed to create one fermionic excitation at rest in the paired vacuum; for a constant pair amplitude it is $\sqrt{\Delta_{\rm pair}^2+m_\mho^2}$ |
| $\Delta_{\rm HS}(x)$ | the Hubbard-Stratonovich pair field; its vacuum value is $\Delta_{\rm pair}$ |
| $\mathsf{Sing}$ | the pairing matrix $C_{\rm LL}\gamma^{\rm ch}_{\rm LL}$; the scalar pair is $\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2$ ($0^+$: spin zero and even parity) |
| $F_{\rm PS}$ | the decay constant of the composite Goldstone mode, computed with the formula of Pagels and Stokar |
| $K_\zeta(\mathsf p,\mathsf k)$ | the angle-averaged zeugon kernel of the gap equation |
| $\mathcal S^{\rm CJT}_{\rm eff}$ | the CJT effective action |
| $V^{\rm CJT}_{\rm eff}$, $V^{\rm HS}_{\rm eff}$, $V^{\rm KS}_{\rm eff}$ | the effective potentials of the three methods |
| $\mathcal L^{\rm CJT}$, $\mathcal L^{\rm HS}$, $\mathcal L^{\rm KS}$ | the effective Lagrangians, each written as a kinetic part plus a potential part |
| $\kappa_{\rm 4f,c}$ | the critical value of $\kappa_{\rm 4f}$ above which a gap forms, at given $\lambda_\zeta$ |
| $s_{\rm amp}$, $m_{\rm amp}$ | the amplitude (radial) mode of the pair field and its mass (the documents write the mass $m_\sigma$, Section 5.9); with the left- and right-handed pair fields of the dark-matter document (Section 7, revision 6), the sum of the changes of their two moduli, the amplitude mode that is even under charge conjugation |
| $s_{\rm rel}$, $m_{\rm rel}$ | the difference of the changes of the moduli of the left- and right-handed pair fields, the amplitude mode that is odd under charge conjugation, and its mass (dark-matter document, Section 7, revision 6) |
| $\varphi_{\rm mix}$ | the mixing angle between the scalar and the pseudoscalar pair in the Nambu analysis |
| $\lambda_g$ | the zeugon kernel strength in a given gauge: $\lambda_\zeta$ (Feynman gauge) or $\tfrac34\lambda_\zeta$ (Landau gauge) |
| $J_\Sigma$ | the integral $\int_{\mathsf k}\Delta_{\rm pair}(\mathsf k)^2/(\mathsf k^2+\Delta_{\rm pair}(\mathsf k)^2)^2$ of the CJT axion mass |
| $\mathcal A_c$, $\mathcal A^{\rm contact}_c$ | the linearized zeugon operator and the linearized contact operator of the pair channel $c$ |
| $\varepsilon_c$, $\varepsilon_m$ | the largest eigenvalue of a linearized gap operator: of $\mathcal A_c$ (pair channel $c$), or of the operator of a Dirac-mass channel, for which a value above one means instability (before revision 3 written $\mu_c$ and $\mu$, which clashed with the index $\mu$) |
| $\lambda_c$, $r_c$ | the critical zeugon coupling $1/\varepsilon_c$ of the pair channel $c$; the factor by which both couplings must be multiplied for the channel $c$ to pair (before revision 3 written $s_c$) |
| $m_1$, $m_2$ | dynamical Dirac masses of the two species (mass channel); used only in the condensation document (the bare masses of unequal species are $m_{\mho1}$, $m_{\mho2}$, Section 5.3) |
| A, R, Z | the benchmark sets $(\kappa_{\rm 4f},\lambda_\zeta)=(0.9,0.15)$, $(0.45,0.3)$, $(0,0.3)$; only A survives every requirement |

## 5.5 The axion

| symbol | meaning |
|:--|:--|
| $a_{\rm ax}(x)$ | the axion field: the composite pseudoscalar Nambu-Goldstone field of the dark-spinor pair condensate |
| $f_{\rm ax}$ | the axion decay constant |
| $\theta_{\rm ax}$ | the **axion phase** $a_{\rm ax}/f_{\rm ax}$: half the difference of the phases of the left-handed and the right-handed pair fields (called the axion angle before revision 3) |
| $m_{\rm ax}$ | the axion mass |
| $N_{\rm DW}$ | the domain-wall number: the number of degenerate vacua of the axion potential |
| $\bar\theta_{\rm QCD}$ | the vacuum angle of quantum chromodynamics (used only when the Standard Model axion is discussed for comparison) |
| $\Lambda_{\rm QCD}$ | the scale of quantum chromodynamics (comparison only) |

## 5.6 Gravity, and the dictionary of the 1971 paper of Lord

The project writes gravity in the following symbols. The second column gives the symbol used by E. A. Lord in
*General relativity from gauge invariance* (input I14), with the equation where he defines it; the label Lo, BW, em
or gr is added in the project wherever the letter would otherwise collide. The document on Lord's paper (Stage 5)
re-derives each of his equations in the project symbols, with his equation number beside it; this table is its
dictionary (revision of 2026-12-08: the entries marked "to be verified" in the first version were computed, and the
entries of $C$, $L$, $S$, $\lambda_{\mu\nu}$, $a_{abc}$ and the curvature changed accordingly).

| project symbol | Lord (I14) | meaning |
|:--|:--|:--|
| $x^\mu$ | $x^\mu$ | coordinates |
| $\eta_{\mu\nu}$, $\epsilon_{\mu\nu\rho\sigma}$ | the same, (1·1), (1·6) | Minkowski metric, signature $(+,-,-,-)$, and Levi-Civita symbol with $\epsilon_{0123}=+1$, in both |
| $\sigma^\mu$, $\bar\sigma^\mu$, $\sigma^{\mu\nu}$ | the same, (1·1), (1·4) | Pauli matrices, their partners, and $\tfrac12(\sigma^\mu\bar\sigma^\nu-\sigma^\nu\bar\sigma^\mu)$ |
| $\mathsf E_{\rm LL}$ | $\epsilon$ ($2\times2$), (1·1) | $i\sigma_2$ |
| $\mathsf L^a{}_b=[\mathsf L_{\rm LL}(\mathbf g)]_{ab}$ | $\Lambda_\mu{}^\nu$, $\Lambda^a{}_b$, (1·8), (4·8) | a Lorentz matrix; Lord's $\Lambda_\nu{}^\mu$ is the entry $[\mathsf L_{\rm LL}(\mathbf g)]_{\mu\nu}$ |
| $\theta_{\mu\nu}$ | $\lambda_{\mu\nu}$, (1·8) | real antisymmetric parameters of an infinitesimal Lorentz transformation |
| $M_{\tilde{\mathbf g}}=M_{\rm LL}(\tilde{\mathbf g})$ | $L$ ($2\times2$), (1·8) | a Lorentz transformation of two-component spinors |
| $\mathsf S_{\rm LL}(\mathbf g)$ | $L$ ($4\times4$), (1·16), (4·10) | the same transformation of Dirac spinors |
| $\gamma^\mu_{\rm LL}$, $\gamma^{\mu\nu}$ | $\gamma^\mu$, $\gamma^{\mu\nu}$, (1·9), (1·15) | Dirac matrices of the chiral basis (Lord's Weyl representation) and the generators $\tfrac12[\gamma^\mu,\gamma^\nu]$ |
| $-\gamma^{\rm ch}_{\rm LL}$ | $\gamma^5$, (1·13) | chirality matrix: Lord's is minus the project's (computed in three languages) |
| $C_{\rm LL}$ | $C=\mathrm{diag}(\epsilon,-\epsilon)$, (1·14) | charge-conjugation matrix: Lord's is the project's $i\gamma^2_{\rm LL}\gamma^0_{\rm LL}$ (computed in three languages) |
| $\mathsf S^{\rm Lo}$ | $S$ ($4\times4$, constant), (1·21) | a change of representation of the Dirac matrices in $\mathrm{SL}(4,\mathbb C)$ |
| $M_{\tilde{\mathbf h}}=M_{\rm LL}(\tilde{\mathbf h})$ | $S$ ($2\times2$), (1·22), (4·1) | a change of representation in $\mathrm{SL}(2,\mathbb C)$, for a unit bi-quaternion $\mathbf h$ |
| $\mathsf S(x)=\mathsf S_{\rm LL}(\mathbf h(x))$ | $S(x)$ ($4\times4$), (4·1) | the local change of representation |
| $\psi^{\rm BW}_{A_1\dots A_{2s}}$ | $\psi_{A_1\dots A_{2s}}$, (1·18) | a Bargmann-Wigner spinor of rank $2s$ |
| $\psi_{\mu\nu}$, $\psi_{\mu\nu\rho\sigma}$ | the same, (2·1), (2·7) | the complex tensors of the massless fields of spin 1 and spin 2 |
| $\sigma^a(x)$, $\bar\sigma^a(x)$, $\gamma^a(x)$ | the same, (4·2) to (4·5) | point-dependent Pauli matrices, partners and Dirac matrices; the $\sigma^a(x)$ must form a frame of M31 at each point |
| $d_a$ | $d_a$, (4·6) | Lord's derivations |
| $\Upsilon_{ab}{}^c$ | $X_{ab}{}^c$, (4·7) | the coefficients of $[d_a,d_b]=\Upsilon_{ab}{}^c d_c$ |
| $\tilde\Upsilon_{\mu\nu}{}^\rho$ | $Y_{\mu\nu}{}^\rho$, (4·39) | the coefficients of $[d_\mu,d_\nu]=\tilde\Upsilon_{\mu\nu}{}^\rho d_\rho$ |
| $\Omega^{\rm sp}_a$ | $\Gamma_a$, (4·13) | the spinor connection (Lord's auxiliary fields) |
| $g_{\rm gr}$ | $g$ (4·15) and $f$ (3·1) | Lord's universal coupling |
| $\omega_{abc}$ | $2a_{abc}$, (4·15) | the components of the spinor connection, $\Omega^{\rm sp}_a=\tfrac14g_{\rm gr}\,\omega_{abc}\gamma^{bc}$; Lord prints $\tfrac12g\,a_{abc}\gamma^{bc}$, and his later equations hold with $\omega_{abc}=2a_{abc}$ |
| $\Xi_{ba}{}^e$ | $C_{ba}{}^e$, (4·17) | the frame connection |
| $E_a{}^\mu$, $E^a{}_\mu$, $\det E$ | $h_a^\mu$, $h_\mu^a$, $h$, (4·33), (5·8) | the reference vectors (vierbein), the inverse matrix, its determinant |
| $g_{\mu\nu}$, $g^{\mu\nu}$ | the same, (4·34) | metric of the curved space-time and its inverse |
| $\mathsf G^\mu{}_\nu$ | $G^\mu_\nu$, (4·40) | a linear change of the reference vectors (any invertible real matrix) |
| $\Gamma^\rho{}_{\mu\nu}$ | $\Gamma_{\mu\nu}{}^\rho$, (4·37) | affine connection; $\nu$ is the direction of the derivative in both |
| $\{{}^{\,\rho}_{\mu\nu}\}$ | the same | Christoffel symbol |
| $\mathbb T_{\mu\nu}{}^\rho$ | $T_{\mu\nu}{}^\rho$, (4·44) | torsion |
| $R^{\rm Lo}_{\mu\nu\rho}{}^\sigma$, $R^{\rm Lo}_{\mu\nu}$, $R^{\rm Lo}$ | $R_{\mu\nu\rho}{}^\sigma$, $R_{\mu\nu}$, $R$, (4·46), (5·17) | Lord's Riemann tensor, Ricci tensor and scalar; $R^{\rm Lo}_{\mu\nu}=-R_{\mu\nu}$ |
| $R^\rho{}_{\sigma\mu\nu}$, $R_{\mu\nu}$, $R$ | — | Riemann tensor, Ricci tensor and scalar curvature of Landau and Lifshitz, used by the project |
| $W_{\mu\nu\rho\sigma}$ | $C_{\mu\nu\rho\sigma}$, (5·29) | Weyl tensor |
| $\kappa_{\rm E}$ | $\kappa$ | the coupling of Einstein's equations, $\kappa_{\rm E}=8\pi G_{\rm N}$ |
| $G_{\rm N}$ | — | Newton's constant |
| $T^{\mu\nu}$ | $T_{\mu\nu}$ | energy-momentum tensor (the same object) |
| $e_{\rm em}$, $A^{\rm em}_\mu$, $f^{\rm em}_{\mu\nu}$, $j^{\rm em}_\nu$ | $e$, $A_\mu$, $f_{\mu\nu}$, $j_\nu$, (2·3) to (2·6) | electric charge, potential, field strength and current, in Lord's Sections 1 and 2 |
| $A^{\rm BW}_{\mu\nu\rho\sigma}$, $B^{\rm BW}_{\mu\nu\rho\sigma}$ | $A_{\mu\nu\rho\sigma}$, $B_{\mu\nu\rho\sigma}$, (2·18), (3·10) | the real spin-2 field tensors, without and with a source |
| $A^{\rm BW}_{\mu\rho\sigma}$, $A^{\rm BW}_{\mu\nu}$, $B^{\rm BW}_{\mu\nu\rho}$ | $A_{\mu\rho\sigma}$, $A_{\mu\nu}$, $B_{\mu\nu\rho}$, (2·26), (2·28), (2·35) | the primary, secondary and symmetric potentials of the spin-2 field |
| $j^{\rm BW}_{\nu\rho\sigma}$, $j^{\rm BW}_{\mu\nu}$, $j^{\rm BW}$ | $j_{\nu\rho\sigma}$, $j_{\mu\nu}$, $j$, (3·1), (3·7) | the currents of the spin-2 field |
| $a^{\rm BW}{}_a{}^\rho$, $c^{\rm BW}_{\mu\rho}$ | $a_a{}^\rho$, $C_{\mu\rho}$, (5·3), (5·16) | the change of the reference vectors in the limit of a weak coupling, and its skew part |

## 5.7 Cosmology: dark matter and dark energy

| symbol | meaning |
|:--|:--|
| $a_{\rm sf}(t)$ | the scale factor of a spatially flat expanding universe |
| $H_{\rm Hub}$ | the Hubble rate $\dot a_{\rm sf}/a_{\rm sf}$; $H_{\rm Hub,0}$ today |
| $\Lambda_{\rm cc}$ | the cosmological constant |
| $\rho_{\rm dm}$, $\rho_{\rm de}$, $\rho_{\rm crit}$, $\rho_{\rm vac}$ | energy densities of dark matter, dark energy, the critical density and the vacuum |
| $p_{\rm f}$ | the pressure of a fluid |
| $w$ | the equation-of-state ratio $p_{\rm f}/\rho$ |
| $\Omega_{\rm dm}$, $\Omega_{\rm de}$ | density parameters $\rho/\rho_{\rm crit}$ |
| $M_{\rm Pl}$ | the reduced Planck mass $(8\pi G_{\rm N})^{-1/2}$ |
| $T_{\rm temp}$ | temperature (the bare letter $T$ is reserved for the energy-momentum tensor) |

## 5.8 Names used in the programs

The programs are written in ASCII. Their names translate into the document symbols as follows.

| name in the programs | document symbol |
|:--|:--|
| `Y`, `Y1`, `Y2` (model and comparison programs) | $\mho$, $\mho_1$, $\mho_2$ |
| `kappa` | $\kappa_{\rm 4f}$, except in the Sommerfeld factors of the relic programs (below) |
| `lambda` | $\lambda_\zeta$ |
| `Sigma(p)`, `sigma_at` (CJT pair amplitude) | $\Delta_{\rm pair}(\mathsf p)$ |
| `Delta`, `D` (constant pair amplitude) | $\Delta_{\rm pair}$ |
| `M`, `M2` | $M_\zeta$, $M_\zeta^2$, except in the dark-matter and relic programs (below) |
| `F2` | $F_{\rm PS}^2$ |
| `I1`, `I2`, `itil`, `i2til` | $\mathcal I$, $\mathcal I_2$ and their reduced forms $\tilde I=16\pi^2\mathcal I$, $\tilde I_2=16\pi^2\mathcal I_2$ |
| `dmu` (in comments) | the radial form $\mathsf k^2\,d\mathsf k^2/(16\pi^2)$ of $\int_{\mathsf k}$ |
| `theta`, `th` (axion potential) | the shifted variable $\theta=\tfrac\pi2-\theta_{\rm ax}$ (Section 5.9) |
| `psi`, `psi_i`, `ps`, `psi0` (dark-matter programs) | $\psi=\theta_{\rm ax}=\tfrac\pi2-\theta$, the axion phase measured from the vacuum, and its initial value $\psi_i$ |
| `phi` (axion quintessence of the dark-matter programs); `ph` (oscillation check) | $a_{\rm ax}/M_{\rm Pl}$; the axion field near the minimum of its potential, in arbitrary units |
| `m_a`, `ma` | $m_{\rm ax}$ |
| `mu`, `mu_max`, `mu_min` (pair-channel and mass-channel programs) | eigenvalues of the linearized operators: $\varepsilon_c$, $\varepsilon_m$, and the lowest eigenvalue |
| `s_c`, `lambda_c` | $r_c$, $\lambda_c$ |
| `m` | $m_\mho$ |
| `m_sigma`, `msig` | $m_{\rm amp}$ (written $m_\sigma$ in the documents) |
| `gch`, `C`, `Cm`, `Sing` | $\gamma^{\rm ch}_{\rm LL}$, $C_{\rm LL}$, $C_{\rm LL}$, $\mathsf{Sing}$ |
| `phi` (Nambu analysis) | $\varphi_{\rm mix}$ |
| `zeta` (label) | $\zeta$ (label of $\mathrm U(1)_\zeta$ objects) |
| `M` (dark-matter programs `dmde`, `dmde_check` and relic programs `zrelic`, `zrelic_check`) | $M$, the quasi-particle mass of the dark-matter document |
| `Y`, `Y_eq` (dark-matter programs); `Y_q`, `Y_z` (relic programs) | the yields $Y$, $Y_{\rm eq}$; $Y_{\rm qp}$, $Y_\zeta$ |
| `M_z`; `m_s`; `m_c`, `m_chi` (relic programs) | $M_\zeta$; $m_\sigma$; $m_{\rm rel}$ |
| `sigma`, `chi` (fields of the relic programs) | $s_{\rm amp}$, $s_{\rm rel}$ |
| `s_L`, `s_R`, `h_L`, `h_R` (relic programs) | $\sqrt2$ times the changes of the moduli of $\Phi_{\rm L}$, $\Phi_{\rm R}$ |
| `Z`, `a`, `G` (relic programs) | $-\mathcal Z_\mu$, $a_{\rm ax}$, $G_{\rm eat}$: the programs write the covariant derivative $\partial-igZ$, the dark-matter document the same operator as $\partial+ig_\zeta\mathcal Z$, so every coupling with an odd number of zeugon fields has the opposite sign in the document, and the Ward identity has the factor $-i$ per longitudinal zeugon in the programs and $+i$ in the document; the axion and the eaten phase have the same sign in both |
| `theta`, `theta_+` (relic programs) | $2\theta_{\rm ax}$; $G_{\rm eat}/F$, the common phase of the pair fields (the angle $\theta_+$ of the comparison document is the sum of the two phases) |
| `g`, `y`, `Psi`, `gamma5` (relic programs); `QV`, `QA` (relic and dark-matter programs) | $g_\zeta$, $y_{\rm qp}$, $\Psi_{\rm qp}$, $\gamma^{\rm ch}$; the values $q_{\rm V}=\tfrac32$, $q_{\rm A}=\tfrac12$ of the vector and axial charges |
| `qv`, `qa` (relic programs: parameters equal to `QV`, `QA`, except in the check with a vector boson that has $q_{\rm V}=1$, $q_{\rm A}=0$); `qvs`, `qas` (Wolfram relic program, the unknowns solved for) | $q_{\rm V}$, $q_{\rm A}$ |
| `c_ann` (dark-matter and relic programs); `b_zz` (Rust relic program), `bZZ` and `bz` (Wolfram relic program, `bz` as the argument of the solver) | $c_{\rm ann}$; $b_{\zeta\zeta}$ |
| `alpha_v` (dark-matter and relic programs) | $\alpha_{\rm V}$ |
| `s`, `t`, `u` (amplitudes of the relic programs); `e1`, `e2` | $\hat s$, $\hat t$, $\hat u$ (`s` in a yield or a rate is the entropy density $s$); $\varepsilon_1$, $\varepsilon_2$ |
| `lam_q`, `lam_z`, `lam_c`, `gam` (relic programs) | $\mathcal J\langle\sigma_{\rm ann}v_{\rm rel}\rangle$, $\mathcal J\langle\sigma_{\zeta\zeta}v_{\rm rel}\rangle$, $\mathcal J\langle\sigma_{\rm conv}v_{\rm rel}\rangle$, $d\ln g_{\rm ds}/d\ln T_{\rm d}$ |
| `alpha`, `mu`, `kappa`, `S`, `rho` (Sommerfeld factors of the relic programs) | $\alpha_\sigma$, $m_{\rm red}$, $b_{\rm Som}$, $S_{\rm Som}$, $m_\sigma r$ |
| `psi`, `u`, `tau`, `e`, `ma`, `f`, `t_osc`, `tosc` (misalignment programs) | $\psi$, $\psi/\psi_i$, $\tau=m_{\rm ax}t$, $E_{\rm ax}$, $m_{\rm ax}$, $F$, $T_{\rm osc}$ |
| `k` (misalignment programs and reports) | $\gamma_{\rm H}=3Ht$, the coefficient of the Hubble friction |
| `c`, `C` (Rust misalignment program and report); `cn`, `cN`, `C_N`; `cHarm` | $C_E$; $C_N$; $C_{\rm harm}$ |
| `gfun`, `g` (Rust misalignment program and report) | $r_{\rm vir}$, the virial remainder |
| `A`, `amp`, `a` (Python misalignment program and report) | $\psi_{\rm amp}$ |
| `kk`, `kval`, `eval_`, `action` (Python misalignment program) | $\sin\psi_{\rm amp}$, $K_{\rm ell}$, $E_{\rm ell}$, $I_{\rm act}$ |
| `lam4`, `lambda_4` (misalignment programs and reports) | $\lambda_{\rm ax}$ |
| `p`, `P`, `R`, `Q` (Wolfram misalignment program) | $\psi_i$; the integrals of $\tau^{\gamma_{\rm H}}P_{\rm ax}$, $\tau^{\gamma_{\rm H}}E_{\rm ax}$ and $\tau^{\gamma_{\rm H}}r_{\rm vir}$, divided by $\psi_i^2$ |
| `j`, `j1` (misalignment programs and reports) | the first zero of $J_{1/4}$, which is $\tau_1$ for a small angle |

## 5.9 Short forms used inside single documents, and the resolution of collisions

A document may use a shorter symbol for a registry symbol, or a symbol that is local to it, when it defines the
symbol in its own text. The short forms and local symbols of the three documents of Stages 2 to 4, and the
collisions they could create, are resolved here once for the whole project. The documents are named by their
subjects: the *model document* (the dark spinor, the group, the potential and the axion), the *condensation
document* (the three methods and the effective field equations), the *dark-matter and dark-energy document* and,
from revision 5.1, the *comparison document* (Stage 6: the comparison of the model with seven published papers).
"Revision 3" is the revision of these documents that answered the second independent audit, and "revision 4" the
revision that answered the third; the renames they made are recorded in the last column. "Revision 6" is the
revision of the dark-matter document that computed the relic density of the zeugons (its Section 7); the symbols it
introduced are marked with it.

| short form | registry symbol or meaning | where used | resolution of the collision |
|:--|:--|:--|:--|
| $\kappa$ | $\kappa_{\rm 4f}$ | condensation and dark-matter documents; the model document writes $\kappa_{\rm 4f}$ and says that it is also written $\kappa$, and the symbol tables of the condensation document (revision 6) and of the dark-matter document (revision 7.1) give the labelled form | none: $\kappa_{\rm E}$ of gravity keeps its label and does not appear there |
| $\lambda$ | $\lambda_\zeta$ | as for $\kappa$ | none: the index $\lambda$ of I29 does not appear in these documents |
| $\kappa_c$ | $\kappa_{\rm 4f,c}$ | condensation document | none |
| $\lambda_c$, $r_c$, $\varepsilon_c$, $\varepsilon_m$ | Section 5.4 | condensation document | revision 3 renamed $\mu_c$, $\mu$ to $\varepsilon_c$, $\varepsilon_m$ (the index $\mu$) and $s_c$ to $r_c$ (the function $s(k)$); the Levi-Civita symbol $\epsilon^{\mu\nu\rho\sigma}$ is another glyph and always carries four indices |
| $\Sigma(p)$, $\Sigma(k_E)$, $\Sigma(0)$ | $\Delta_{\rm pair}(\mathsf p)$ | all three documents, the comparison document ($\Sigma(p)$, $\Sigma(0)$) and the misalignment document ($\Sigma(0)$); the dark-matter document writes the argument as the Euclidean four-momentum $k_E$ (revision 4), because $p$ is the pressure there | $\Sigma^{\mu\nu}$ (spin generators) never appears in them; $\Sigma$ always carries its argument, except as the label of $J_\Sigma$ |
| $\Delta$, $\Delta(x)$ | $\Delta_{\rm pair}$, $\Delta_{\rm HS}$; the auxiliary field of the Hubbard-Stratonovich identity and the pair field of the effective description, whose value in the ground state is the pair amplitude (condensation document, revision 4); since revision 6 of the model and condensation documents it has this one meaning there: the pair field, constant in the vacua of HS and KS, where its value is the pair amplitude of these methods | all three documents | each document calls its vacuum value the pair amplitude; the gap is $\sqrt{\Delta^2+m_\mho^2}$ for a constant pair amplitude, and the word gap in *gap equation*, *gap function* and *constant-gap method* refers to the pair amplitude by convention (revision 4); the pair fields $\Delta_{\rm LL}$, $\Delta_{\rm RR}$ (written $\Delta_{LL}$, $\Delta_{RR}$ in the condensation document), $\Delta_S$, $\Delta_P$ and the KS potential $\Delta_s$ carry labels; $\Delta N_{\rm eff}$ (dark-matter document) is a difference and is always written together with $N_{\rm eff}$ |
| $F$ | $F_{\rm PS}$, $f_{\rm ax}$ | all three documents | $f_{\rm ax}=F_{\rm PS}$ is a computed result, so one letter serves both; the photon field strength is written $F^{\rm em}_{\mu\nu}$ (model document) and always carries two indices |
| $\theta$ | $\tfrac\pi2-\theta_{\rm ax}$ | all three documents | called the *shifted variable* and defined only by the relation $\theta=\tfrac\pi2-\theta_{\rm ax}$; $\theta_{\rm ax}$ is called the *axion phase* in all three documents (the axion angle before revision 3); the angle of rotation $\theta$ of I29 does not appear in them; $\theta_{\rm L}$, $\theta_{\rm R}$, $\theta_\pm$ carry labels |
| $\psi$, $\psi_i$ | $\theta_{\rm ax}=\tfrac\pi2-\theta$ and its initial value | dark-matter document | the axion phase measured from the vacuum, written $\psi$ when it changes with time; no spinor is written $\psi$ there (the dark spinor is $\mho$); that document writes the axion field as $a_{\rm ax}=F\psi=f_{\rm ax}\theta_{\rm ax}$, the convention of Section 5.5 (revision 7; before it, $\psi$ was $\theta-\tfrac\pi2=-\theta_{\rm ax}$) |
| $a$ | no bare use since revision 4 | model and condensation documents | revision 4 renamed the angle of the Peccei-Quinn rotation, written $a$ before, to $\beta_{\rm PQ}$, as in the dark-matter document; the axion field is always $a_{\rm ax}$, the scale factor does not appear, and the auxiliary quantity of the averaged propagator written $a$ before revision 3 is $\omega_{pk}$ |
| $a$ | scale factor of the universe, $a_{\rm sf}$ | dark-matter document | revision 4 writes the axion field there always as $a_{\rm ax}$ and the angle of the Peccei-Quinn rotation as $\beta_{\rm PQ}$, so that bare $a$ has one meaning in that document |
| $\beta_{\rm PQ}$, $\beta_{\rm A3}$, $\beta_{\rm D3}$, $\beta$ | angles of the rotations of PQ, A3 and D3; parameter of the axial rotation $\mho_1\to e^{i\beta\gamma^{\rm ch}}\mho_1$ of species 1 alone | $\beta_{\rm PQ}$ in all three documents; $\beta_{\rm A3}$, $\beta_{\rm D3}$ in the model document; $\beta$ in the model document (Section 6.2) and in the condensation document (Section 7.1) | revision 4 renamed $a$, $b$, $\beta_3$ of the model document and $a$ of the condensation document; each angle of a group carries the label of the group, and the bare $\beta$ appears in one paragraph of each document only |
| $j$ | label of the species of dark spinor, $1$ or $2$ (the registry writes $i$, as in $\bar\mho_i$) | dark-matter document | revision 4 renamed it from $i$, because the label $i$ of $\psi_i$ means *initial* there; no space index appears in that document |
| $\gamma^\mu$, $\gamma^{\rm ch}$ | $\gamma^\mu_{\rm LL}$, $\gamma^{\rm ch}_{\rm LL}$ | all three documents | each document works in one basis and drops the suffix LL; the dark-matter document wrote $\gamma_5$ before revision 4 |
| $\gamma_\mu$ ($\mu=1,\dots,4$), $\gamma_5$ | Euclidean Dirac matrices $\gamma_4=\gamma^0$, $\gamma_j=i\gamma^j$, and the chirality matrix $\gamma^{\rm ch}$ in Euclidean formulas | condensation document (Section 2 onwards) | the document states the definition where it first uses them; the *$\gamma_5$ partner* of a channel is its partner under multiplication by $\gamma^{\rm ch}$, which the model document calls the $\gamma^{\rm ch}$ partner |
| $\mathsf E$ | $\mathsf E_{\rm LL}=i\sigma_2$ | model document (revision 4; written $E$ before) | the sans-serif glyph keeps it apart from the axion energy $E_{\rm ax}$ and the free-gas energy $E$ of the dark-matter document |
| $\mathcal O_1$, $\mathcal O_2$, $\mathcal O$ | operators in the Fierz identities of the quartic term | model document, Section 5 | revision 4 renamed $x$, $y$, $X$, which clashed with the space-time point and the channel label |
| $\omega_{pk}$ | $p^2+k^2+M_\zeta^2$ | condensation document | its two labels are momenta; the spin-connection components $\omega_{abc}$ (three frame indices) do not appear in that document |
| $\int_k$ | $\int_{\mathsf k}$ | condensation document | replaces $\int d\mu$ (revision 3); where the radial form is needed it is written out as $\int_0^{\Lambda_{\rm UV}^2}dk^2\,k^2$ |
| $p$, $k$, $\ell$ | Euclidean momenta $\mathsf p$, $\mathsf k$ and the transfer $\mathsf p-\mathsf k$; $p^0=ip_4$ | condensation document; model document, Section 6.1 (revision 4) | the space index $k$ does not appear in these documents (the condensation document writes $j$ for a space index) |
| $\mathcal I$ | $\mathcal I_1$ (the registry symbol before revision 3) | condensation document (the model document uses only $\mathcal I_2$) | none |
| $\tau_m$, $\delta_m$ | $m_1^2+m_2^2$, $m_1^2-m_2^2$ | condensation document | revision 3 renamed $s$, $d$ (the function $s(k)$); the Kronecker symbol $\delta_{\mu\nu}$ carries two indices; $\tau=m_{\rm ax}t$ belongs to the dark-matter document only |
| $m_{\mho1}$, $m_{\mho2}$ | the bare masses of the two species when they differ | model document (Sections 2, 7, 9 and Appendix B) and dark-matter document (Section 4 and the symbol table), revision 5.1 | revision 5 wrote them $m_1$, $m_2$, the glyphs of the dynamical Dirac masses of the condensation document (Section 5.4); revision 5.1 renamed them, so that $m_1$, $m_2$ have one meaning in the project |
| $\mathcal P$, $\mathcal W$, $\Omega_k$ | fermion determinant per momentum, $2\ln\mathcal P$, $k^2+\Delta^2$ | condensation document | revision 3 renamed $P$, $L$, $A$, which clashed with the pseudoscalar label P, the chirality label L, set A and $\mathcal A_c$; $\Omega_k$ is not the curvature density parameter, which the project never uses (its universe is spatially flat) |
| $E_\pm$ | Nambu quasi-particle masses with two Dirac masses | condensation document | the energy $E_{\vec{\mathsf k}}$ of I29 and the vierbein do not appear there |
| $m_\sigma$, $\Gamma_\sigma$, $\Gamma_{\sigma,\rm ax}$, $\Gamma_{\sigma,\zeta}$, $m_{\rm rel}$, $\Gamma_{\rm rel}$ | $m_{\rm amp}$ and the total width of the amplitude mode $s_{\rm amp}$ ($\Gamma_\sigma(\sqrt{\hat s})$ for a mass $\sqrt{\hat s}$); its partial widths into two axions and into two zeugons; the mass of $s_{\rm rel}$ and its width $\Gamma_{\rm rel}$ into a zeugon and an axion | condensation and dark-matter documents (the partial widths and $m_{\rm rel}$ in the dark-matter document, revision 6; $\Gamma_{\rm rel}$, revision 8) | $\sigma$ is here a label, the conventional name of the amplitude ("sigma") mode; a Pauli matrix carries one index ($\sigma_2$, $\sigma^\mu$), the Dirac commutator $\sigma_{\mu\nu}$ two; no field is called $\sigma$: the fields of the amplitude modes are $s_{\rm amp}$ (dark-matter document, Section 7, revision 4) and $s_{\rm rel}$ (revision 6); the cross-sections $\sigma_{\rm ann}$, $\sigma_T$, $\sigma_{\zeta\zeta}$, $\sigma_{\rm conv}$ carry labels, and the strength $\alpha_\sigma$ carries the label of the mode |
| $\varphi_{\rm mix}$ | registry symbol | condensation document | written $\varphi$ before revision 3, too close to the phase $\phi$ of $\Delta=\rho e^{i\phi}$ |
| $V_{\rm CJT}$, $V_{\rm HS}$, $V_{\rm KS}$, $V^X$, $V^X_{\rm ax}$ | $V^{\rm CJT}_{\rm eff}$, $V^{\rm HS}_{\rm eff}$, $V^{\rm KS}_{\rm eff}$; axion potential | condensation document | none |
| $\mathcal K$, $K$, $K_*$ | ladder kernel of the gap equation; projected coupling of the constant-gap methods (one name in the condensation and dark-matter documents since revision 6 of the condensation document, which wrote total coupling in two places before); the value $K_*=1/\tilde I(0.74187^2)=2.326$ above which the second stationary point of the KS potential is a minimum | condensation document ($K_*$ since revision 4); the dark-matter document uses $K$ in the second meaning and writes the modified Bessel functions $K_1$, $K_2$ always with their orders ($K_1$ since revision 6) | the registry kernel $K_\zeta(\mathsf p,\mathsf k)$ is the zeugon part $\lambda_g\bar D$ of $\mathcal K$; the order-eight kernel $K_8$ appears only in the model document |
| $J$ | $O(4)$ spin of a pair channel, the spin of the Euclidean rotation group, which becomes the ordinary spin for a pair at rest | model and condensation documents (the model document wrote spin before revision 4) | the integral of the CJT axion mass is written $J_\Sigma$; the Bessel function $J_{1/4}$ of the dark-matter document always carries its order, and the factor $\mathcal J$ of its Boltzmann equations (revision 6) is calligraphic; spin and parity are written $0^+$ and $0^-$, without a letter, since revision 6 of the model and condensation documents, which wrote $J^P=0^+$ before |
| $S$ | spin of a pair (model document); free propagator $S_0$ and propagator $S$ with the pair amplitude (condensation document) | model and condensation documents | the sans-serif $\mathsf S$ (spinor matrices) and the calligraphic $\mathcal S$ (action) are other glyphs; the Sommerfeld factor $S_{\rm Som}$ of the dark-matter document (revision 6) carries its label |
| $\Gamma$, $\Gamma_X$, $\Gamma_{\rm pair}$ | any of the sixteen Dirac matrices; the Dirac matrix of channel $X$; the matrix of a pair operator $\mho_1^{\mathsf T}\Gamma_{\rm pair}\mho_2$ | model and condensation documents ($\Gamma_{\rm pair}$ in the model document, revision 4) | the affine connection $\Gamma^\rho{}_{\mu\nu}$ does not appear in these documents |
| $\Gamma(\cdot)$ | Gamma function | dark-matter document | it always carries its argument, as in $\Gamma(5/4)$; the widths $\Gamma_\sigma$, $\Gamma_{\sigma,\rm ax}$, $\Gamma_{\sigma,\zeta}$, $\Gamma_{\rm rel}$ always carry their labels, also when $\Gamma_\sigma$ carries an argument, as in $\Gamma_\sigma(\sqrt{\hat s})$ (revision 6) |
| $q$, $q_\Delta$ | charge of a field under a $\mathrm U(1)$; charge $1$ of the pair under $\zeta$ | model and condensation documents | revision 4 renamed the charge $c$ of the model document to $q$; $q_\zeta$, $q_1$, $q_2$, $q_{\rm L}$, $q_{\rm R}$ carry labels; the dark-matter document writes $q_j$ for $q_1$, $q_2$ (row of $j$) |
| $c$, $c_X$, $c_S$, $c_P$ | label of a pair channel (condensation document); Fierz coefficient of channel $X$, and its scalar and pseudoscalar values (model document) | model and condensation documents | the bare $c$ is used only as the channel label; the speed of light is set to one and has no symbol in these documents; the charge-conjugation matrix is $C$ |
| $X$ | label of a pair channel (model document, revision 4; it also labelled a global group and an operator before); a method, $X\in\{\mathrm{CJT},\mathrm{HS},\mathrm{KS}\}$ (condensation document) | model and condensation documents | a placeholder as in I29 |
| $x$, $y$ | space-time point; a positive number in an inequality (Section 3) | condensation document | revision 3 renamed the positive number, also $x$ before, to $y$; the model document wrote $x$, $y$ for two operators of the Fierz identities before revision 4 and now writes $\mathcal O_1$, $\mathcal O_2$ |
| $M_h$ | mass of a heavy zeugon | model document, Section 5 | every other mass carries its own label ($M_\zeta$, $m_\mho$, $m_{\rm ax}$, ...); h stands for heavy |
| $\epsilon_{\rm mix}$ | kinetic-mixing parameter of the photon and the zeugon | model document | carries the label mix and no index; the Levi-Civita symbol always carries four indices |
| $n$, $n'$ | component indices of the dark spinor, $1,\dots,4$ | model document | the number density $n$ belongs to the dark-matter document only |
| $u$ | argument of $\mathcal I_2$, a squared mass (model document); upper limit of the integral $W(u)$, a squared momentum (condensation document, Section 4, revision 4) | model and condensation documents | the Dirac spinors $u^s(\mathsf k)$ of I29 do not appear in these documents; the space-time point is $x$, which is why the condensation document does not use $x$ for the limit |
| $U$ | matrix $e^{+i\beta_{\rm PQ}\gamma^{\rm ch}}$ of a PQ rotation | model document | the Yukawa potential $U(r)$ of the dark-matter document always carries its argument |
| $K^\mu_{\rm CS}$ | the current $2\epsilon^{\mu\nu\rho\sigma}\mathcal Z_\nu\partial_\rho\mathcal Z_\sigma$, whose divergence is $\mathcal Z_{\mu\nu}\tilde{\mathcal Z}^{\mu\nu}$ | model document, Section 7 (revision 4) | CS stands for Chern-Simons; it carries an index and a label, unlike the projected coupling $K$ |
| $d_{\rm PS}$ | number of internal states summed in the formula of Pagels and Stokar ($1$ for the dark spinor) | model document (revision 4); the condensation document says the same in words | none |
| $\alpha_c$ | critical value of $\alpha_{\rm eff}$ of the massless ladder: $\pi/4$ (Feynman gauge), $\pi/3$ (Landau gauge) | condensation document (revision 4) | the parameter $\alpha$ of $\zeta$ (model document) carries no label |
| $W(u)$ | $\int_0^udk^2\,w(k)$ | condensation document, Section 4 (revision 4) | the bare $W$ is not used; the Weyl tensor $W_{\mu\nu\rho\sigma}$ and $\mathcal W$ are other glyphs |
| $\xi$, $\xi_h$ | gauge parameter (condensation document); ratio $T_{\rm d}/T$ of the dark and the Standard-Model temperatures at the hot epoch (dark-matter document) | condensation and dark-matter documents | revision 4 gives the ratio the label $h$ (hot epoch), so the two meanings are different symbols |
| $M$ | the $2\times2$ matrix of an element $\mathbf g$ of $\mathrm{SL}(2,\mathbb C)$ (model document); argument of the loop integrals (condensation document); quasi-particle mass (dark-matter document, and the comparison document, Section 4.5, since revision 8 of the dark-matter document) | model, condensation, dark-matter and comparison documents | each document uses one meaning; other masses always carry a label ($M_\zeta$, $M_h$, $M_{\rm Pl}$, $m_{\rm ax}$, $m_\mho$, $m_\sigma$, $m_{\rm rel}$, $m_{\rm red}$); the amplitude $\mathcal M_{\zeta\zeta}$ of the dark-matter document (revision 6) is calligraphic |
| $T$, $T_{\rm d}$, $T_{\rm osc}$ | $T_{\rm temp}$: the Standard-Model temperature; the dark temperature; the temperature at which the axion starts to oscillate | dark-matter document | the energy-momentum tensor does not appear in that document |
| $H$, $H_0$, $h$ | $H_{\rm Hub}$, $H_{\rm Hub,0}$, and $H_0=100h$ km/s/Mpc | dark-matter document | the Hamiltonian $\hat H$ does not appear there |
| $\rho_{\rm DE}$, $\Omega_{\rm DE}$, $\Omega_c$, $\Omega_{\rm m}$, $\Omega_{\rm r}$, $\Omega$, $\Omega_\zeta$ | $\rho_{\rm de}$, $\Omega_{\rm de}$, $\Omega_{\rm dm}$; the matter and radiation fractions; the relic density of one species as a fraction of the critical density, and that of the zeugons (revision 6) | dark-matter document | the notation of the Planck collaboration, whose numbers the document quotes; the pair modulus $\rho$ does not appear there |
| $p$, $w_0$, $w_a$ | $p_{\rm f}$; the two parameters of $w(a)=w_0+w_a(1-a)$ | dark-matter document | no momentum $p$ appears in that document |
| $\sigma_{\rm ann}$, $\langle\sigma_{\rm ann}v_{\rm rel}\rangle$, $\sigma_T$, $v_{\rm rel}$, $R$; $\sigma_{\zeta\zeta}$, $\sigma_{\rm conv}$ | cross-section of the annihilation of a quasi-particle and its own antiparticle (revision 8), and its thermal average times the relative velocity; transfer cross-section; relative velocity; Born ratio $Mv_{\rm rel}/M_\zeta$; cross-sections of the annihilation of two zeugons and of the conversion of a zeugon on a quasi-particle, with the thermal averages $\langle\sigma_{\zeta\zeta}v_{\rm rel}\rangle$ and $\langle\sigma_{\rm conv}v_{\rm rel}\rangle$ (revision 6) | dark-matter document | revision 4 labels the cross-sections (ann, $T$) and the velocity (rel), so the pair modulus $v$ of the other documents keeps the bare letter; set R does not appear in the dark-matter document, and the chirality label R appears there only as an upright subscript ($\Delta_{\rm RR}$, $\Phi_{\rm R}$, $\mho_{j\rm R}$), never as the italic $R$ of the Born ratio |
| $U(r)$, $r$, $r_\zeta$ | Yukawa potential of the exchange of a zeugon between the vector charges of two quasi-particles (revision 8; before it, between their charges with the strength $\alpha_{\rm eff}$); the distance between two particles; the ratio $M_\zeta^2/m_\sigma^2$ (revision 6) | dark-matter document | written $V(r)$ before revision 4, which clashed with the axion potential $V(\psi)$; the factor $r_c$ of the condensation document carries the label $c$, the ratio $r_\zeta$ the label $\zeta$ |
| $V(\psi)$, $V_{\rm min}$, $\delta\psi$ | axion potential as a function of $\psi$; condensation energy density; initial distance of $\psi$ from the top of the potential | dark-matter document | the potential always carries its argument or a label |
| $g$, $g_*$, $g_{*s}$, $g_{\rm d}$, $g_{\rm ds}$, $g_{{\rm d}\rho}$, $g_\rho$, $g_s$ | number of internal states of a species; effective numbers of relativistic degrees of freedom: of the Standard Model (energy, entropy), of the dark sector (at the hot epoch, entropy, energy) and of one degree of freedom of a free gas (energy, entropy) | dark-matter document | no metric $g_{\mu\nu}$ appears there; the coupling $g_\zeta$ carries its label |
| $\mathbf k$, $k$, $k_E$, $k_1$, $k_2$, $k_{\rm cm}$ | three-momentum, its magnitude, Euclidean four-momentum, the four-momenta of the two axions in the decay of $s_{\rm amp}$ and in the annihilation of two zeugons, the momentum of each of two colliding particles in their centre-of-momentum frame (revision 6) | dark-matter document | no space index appears in that document |
| $\chi^2$ | diagonal chi-square of the fitted CPL parameters against the DESI values | dark-matter document | the spin states $\check\chi^s$ carry an accent and a label |
| $T_\nu$, $T_0$, $s_0$ | temperature of the neutrinos of the Standard Model; temperature of the photons today; entropy density today | dark-matter document | each carries a label; the Standard-Model temperature $T_{\rm temp}$ is written $T$ there (row of $T$) |
| $n_{\rm eq}$, $Y_{\rm eq}$, $Y_{\rm tot}$, $x_f$, $x_0$ | equilibrium number density and yield; total yield of the four quasi-particle species; $x=M/T_{\rm d}$ at freeze-out and at the start of an integration | dark-matter document | labels of the number density $n$, the yield $Y$ and the variable $x$ of that document, where the space-time point $x$ of the other documents does not appear |
| $m_t$, $m_W$, $m_Z$, $m_H$ | masses of the top quark, of the $W$ and $Z$ bosons and of the Higgs boson of the Standard Model, at which the steps of $g_*$ are placed | dark-matter document | the labels are the usual names of these particles; the zeugon is $\mathcal Z_\mu$, of mass $M_\zeta$, and the Standard Model boson itself is written $Z^0_{\rm SM}$ (Section 7) |
| $G_{\rm eat}$ | the eaten phase: the common phase of the two pair fields (half the sum of their phases), times $F$, which the zeugon absorbs | dark-matter document, Section 7 (revision 6; revision 7 made every formula agree with this definition) | carries its label, as $G_{\rm 4f}$ and $G_{\rm N}$ carry theirs; the comparison document names the eaten mode by the angle $\theta_+$, the sum of the two phases |
| $\zeta$ | the name of the zeugon in the names of reactions, as in $\zeta\zeta\to a_{\rm ax}a_{\rm ax}$ | dark-matter document, Section 7 (revision 6) | the zeugon field is always $\mathcal Z_\mu$; elsewhere $\zeta$ is the label of $\mathrm U(1)_\zeta$ and of its objects |
| $\Psi_{\rm qp}$, $\bar\Psi_{\rm qp}$ | the four-component field of the quasi-particles of the left-handed pair, built from $\mho_{1\rm L}$ and the complex conjugate of $\mho_{2\rm L}$, and its Dirac adjoint; in the names of reactions, a quasi-particle of either pair | dark-matter document, Section 7 (revision 6) | carries its label; the isodoublet $\hat\Psi$ of I29 does not appear there, and the dark spinor itself is always $\mho$ |
| $\mho_{j\rm L}$, $\mho_{j\rm R}$ | $\mho_{i,\rm L}$, $\mho_{i,\rm R}$ of Section 5.3: the four-component left- and right-handed parts $\tfrac12(1\mp\gamma^{\rm ch})\mho_j$ of species $j$ | dark-matter document (Sections 4 and 7) | the species label is $j$ (row of $j$); in the chiral representation of Section 7 the left-handed part keeps only the upper two components, which $\Psi_{\rm qp}$ uses; the first draft of revision 6 called $\mho_{j\rm L}$ in Section 7 a two-component part, and was corrected before the revision was committed, so that the symbol has one meaning in the document |
| $y_{\rm qp}$ | the Yukawa coupling $M/F$ of the quasi-particles to the axion and to the amplitude modes | dark-matter document, Section 7 (revision 6) | carries its label; the positive number $y$ of the condensation document does not appear there |
| $\hat s$, $\hat t$, $\hat u$ | the Mandelstam variables | dark-matter document, Section 7 (revision 6) | the hat keeps them apart from the entropy density $s$, the time $t$ and the $u$ of the other documents; the Hamiltonian $\hat H$ does not appear there |
| $\varepsilon_1$, $\varepsilon_2$ | polarization vectors of the two zeugons | dark-matter document, Section 7 (revision 6) | the polarization vectors $\varepsilon^\mu$ of I29; the eigenvalues $\varepsilon_c$, $\varepsilon_m$ of the condensation document carry letters, these carry the numbers of the two zeugons |
| $\mathcal M_{\zeta\zeta}$ | tree-level amplitude of $\zeta\zeta\to a_{\rm ax}a_{\rm ax}$ | dark-matter document, Section 7 (revision 6) | calligraphic and labelled; the quasi-particle mass $M$ and the matrix $M_{\rm LL}$ are other glyphs |
| $\mathcal J$ | $s\,(1+\tfrac13\,d\ln g_{\rm ds}/d\ln T_{\rm d})/(xH)$, the factor of the Boltzmann equations | dark-matter document, Section 7 (revision 6) | calligraphic; the spin $J$, the integral $J_\Sigma$ and the Bessel function $J_{1/4}$ are other symbols |
| $Y_{\rm qp}$, $Y_{\rm qp,eq}$, $Y_\zeta$, $Y_{\zeta,\rm eq}$ | yields of one quasi-particle species and of the zeugons, and their equilibrium values | dark-matter document, Section 7 (revision 6) | the yield $Y$ of that document with labels |
| $\alpha_\sigma$, $b_{\rm Som}$, $m_{\rm red}$, $S_{\rm Som}$ | strength of the Yukawa potential of the exchange of $s_{\rm amp}$; the parameter $2m_{\rm red}\alpha_\sigma/m_\sigma$; the reduced mass; the Sommerfeld factor | dark-matter document, Section 7 (revision 6) | each carries a label (Som stands for Sommerfeld); $\alpha_\zeta$, $\alpha_{\rm eff}$, $\alpha_c$, $\alpha_{\rm V}$, the coefficient $b$ of the comparison document, the fraction $b_{\zeta\zeta}$ and the spin $S$ are other symbols |
| $q_{\rm V}$, $q_{\rm A}$ | vector charge $\tfrac32$ and axial charge $\tfrac12$ of the quasi-particle field $\Psi_{\rm qp}$ under $\mathrm U(1)_\zeta$: the zeugon couples to $\bar\Psi_{\rm qp}\gamma^\mu(q_{\rm V}-q_{\rm A}\gamma^{\rm ch})\Psi_{\rm qp}$, so that the two parts of $\Psi_{\rm qp}$ carry the charges $2$ and $1$ | dark-matter document, Section 7 (revision 8) | lower case with an upright label, like $q_{\rm L}$, $q_{\rm R}$: the charge $Q_V$ of LIT-BCPZ1994 (Section 6.21), the charge $Q_\zeta$ and the fermions $Q_{\rm K}$, $q_{\rm K}$ of the comparison document are other symbols; the label V (vector) is not the potential $V$, and the label A (axial) is not the name of the parameter set A |
| $\alpha_{\rm V}$ | $\alpha_\zeta q_{\rm V}^2$, the strength of the Yukawa potential $U(r)$ between the vector charges of two quasi-particles | dark-matter document, Sections 6 and 7 (revision 8) | replaces there the strength $\alpha_{\rm eff}=2\alpha_\zeta$ of revisions 4 to 7; $\alpha_{\rm eff}$ keeps its one meaning in the model and condensation documents |
| $c_{\rm ann}$, $b_{\zeta\zeta}$ | the number $M^2\sigma_{\rm ann}v_{\rm rel}$ for a quasi-particle and its own antiparticle at rest, at tree level ($8.716548$ in the HS vacuum of set A, $12.080$ with the CJT ratios); the fraction of these annihilations that makes two zeugons ($0.501341$) | dark-matter document, Sections 6 and 7 (revision 8) | labelled; the coefficient $b$ of the comparison document and $b_{\rm Som}$ are other symbols, and no bare $c$ appears in the dark-matter document |
| $\mathcal Q_{\zeta\zeta}$, $\mathcal Q_{\zeta a}$ | $Y_{\rm qp}^2-Y_{\rm qp,eq}^2Y_\zeta^2/Y_{\zeta,\rm eq}^2$ and $Y_{\rm qp}^2-Y_{\rm qp,eq}^2Y_\zeta/Y_{\zeta,\rm eq}$: the annihilations of the quasi-particles into two zeugons and into a zeugon and an axion, minus the inverse reactions, in the Boltzmann equations | dark-matter document, Section 7 (revision 8) | calligraphic and labelled: the charges $Q_\zeta$ and $Q_V$, $Q_\pm$, $Q'_V$, $Q_H$ of LIT-BCPZ1994 and the fermion $Q_{\rm K}$ of the comparison document are other symbols |
| $\phi$, $\Phi$, $\Phi_{\rm L}$, $\Phi_{\rm R}$ | phase of the pair field (condensation and dark-matter documents); pair operator $\mho_1^{\rm T}\mathcal C\mho_2$ (condensation document); left- and right-handed pair fields with canonical normalization, in the unitary gauge (dark-matter document, Section 7) | condensation and dark-matter documents | the generic scalar of I29 does not appear there; revision 4 gave the one canonically normalized pair field of that document the label pair ($\Phi_{\rm pair}$), and revision 6, which describes both pair fields, replaced it by $\Phi_{\rm L}$ and $\Phi_{\rm R}$, whose labels are the chirality labels; the mixing angle is $\varphi_{\rm mix}$ |
| $w$, $w(k)$ | equation-of-state ratio (dark-matter document); weight of the averaged zeugon propagator (condensation document) | condensation and dark-matter documents | the weight always carries its argument; the equation of state appears only in the dark-matter document |
| $T_{\rm step}$, $\rho_\gamma$, $\rho_{\rm rad}$, $\rho_{\rm zp}$, $z_*$, $N_{\rm eff}$ | temperatures of the steps of the model of $g_*$; densities of the photons, of all radiation and of the zero-point energy; redshift of the release of the cosmic microwave background; effective number of neutrino species | dark-matter document | all carry labels; $T_{\rm step}$ was written $T_j$ before revision 4 |
| $C$, $C_{\rm harm}$, $E_{\rm ax}$, $E$, $m$, $\tau$, $t$, $x$, $Y$, $s$, $n$, $n_B$, $n_F$, $\omega_{\mathbf k}$ | adiabatic constant and its harmonic value, axion energy in units of $m_{\rm ax}^2F^2$, energy and mass of a particle in the free-gas formulas and in the limit of the thermal average (Section 7), $m_{\rm ax}t$, time, $M/T_{\rm d}$, yield, entropy density, number density, numbers of bosonic and fermionic degrees of freedom, mode frequency | dark-matter document | local to that document and defined at first use; the charge-conjugation matrix ($C$), the matrix $i\sigma_2$ ($\mathsf E_{\rm LL}$), the space-time point ($x$) and the function $s(k)$ of the other documents do not appear there; since revision 7.1 the symbol table of that document marks $C$, $t$ and $s$, and also $p$, $\rho$, $w$, $M$, $U(r)$, $J_{1/4}$ and $\Gamma(\cdot)$, with the meanings they do not have there |
| $\sigma^{\mu\nu}$ | $\tfrac i2[\gamma^\mu,\gamma^\nu]$, the four-component generator of Lorentz transformations, in the dipole coupling $\bar\mho_{i\rm R}\sigma^{\mu\nu}\mho_{i\rm L}\mathcal Z_{\mu\nu}$ | model document (Section 7 and Appendix B), dark-matter document (Section 4 and Appendix B), comparison document (Section 6 and Appendix B), revision 5.1 | the two-component $\sigma^{\mu\nu}$ of Section 5.6 belongs to the document on Lord's paper only; each of these three documents defines its $\sigma^{\mu\nu}$ in its symbol table |
| $e$ | the base of the natural logarithm, in the Landau pole $e^4\Lambda_{\rm UV}$ | model document (Sections 1 and 9) and comparison document (Sections 4.6, 4.7 and 5.2), revision 5.1 | the frame index $e$ of Section 5.1 appears in neither document; both list $e$ in their symbol tables |
| $\mu$ | the energy scale of the running zeugon coupling, $\alpha_\zeta(\mu)$ | comparison document, Section 5.2 | the space-time index $\mu$ is always an upper or lower index of a tensor; the scale appears only as the argument of $\alpha_\zeta$, in $\ln(\mu/\Lambda_{\rm UV})$ and in $\mu=e^4\Lambda_{\rm UV}$ |
| $b$ | the one-loop coefficient of the running of $\alpha_\zeta$ | comparison document, Section 5.2 | the frame index $b$ of Section 5.1 does not appear there |
| $\theta_+$ | the sum of the phases of the two pair fields, the phase that the zeugon eats | comparison document | it always carries the label $+$; the shifted variable $\theta$ of the other documents does not appear there |
| $c$, $v$, $j$ | the coefficient $c_{\rm PQ}$ of a PQ-violating operator; $\lvert\langle\Delta_{\rm LL}\rangle\rvert$; the power of $\Delta_{\rm LL}\Delta_{\rm RR}^\dagger$ in such an operator | comparison document, Section 6 | the label $c$ of a pair channel, the species label $j$ of the dark-matter document and the relative velocity $v_{\rm rel}$ do not appear there; the superscript $c$ of a charge-conjugate field is a label, never a factor |
| $u$, $K$ | $(\Delta/\Lambda_{\rm UV})^2$; the projected coupling of the constant-gap methods | comparison document, Section 5.3 | $u$ is the argument of $\mathcal I_2$ of the model document in units of the cutoff; $K$ as in the condensation document |
| $\tilde I$, $\tilde I_2$ | $16\pi^2\mathcal I$, $16\pi^2\mathcal I_2$ in units of the cutoff (Section 5.8) | condensation and comparison documents | none |
| $g_{\rm NDA}$, $\Lambda_{\rm NDA}$ | the coupling and the strong scale of naive dimensional analysis | comparison document (Sections 4.6 and 5.1, Appendix A) | written $g_*$, $\Lambda_*$ in the first draft of the document; renamed before it was published, because $g_*$ is the number of relativistic degrees of freedom of the dark-matter document |
| $Q_{\rm K}$, $q_{\rm K}$, $N$ | the fermions of the composite-axion model of Kim, in the representations $(N,3)$ and $(N,1)$ of $\mathrm{SU}(N)\times\mathrm{SU}(3)$; the rank of its confining group | comparison document, Section 4.7 only | the label K keeps them apart from the charges $q$, $q_i$, $Q_\zeta$; $N$ appears bare only in Section 4.7, where no number density, domain-wall number or number of neutrino species is written bare |
| $V_{\rm CJT}$; $S$, $S_0$ | the CJT energy functional; the fermion propagator with and without the pair amplitude | comparison document, Section 4.7 | as in the condensation document (the rows of $V_{\rm CJT}$ and $S$ above) |
| $A_1(k)$, $A_2(k)$, $\lambda_1$, $\lambda_2$, $\mathcal Y(k)$, $\mathcal T(p,k)$, $\langle\cdot\rangle$, $V_N$, $V_{\rm ex}$, $V_{\rm N2}$, $V_{\rm HF}$, $V_\zeta$, $n$ | wave-function factors of species 1 and 2 in the paired fields; the strengths $2\lambda$ and $\lambda/2$ of the normal part of the zeugon exchange on species 1 and on $\mho_2^c$; $k^2A_1A_2+\Sigma^2$; the angle-averaged kernel of the normal part; the average over the angle between $p$ and $k$ with weight $(2/\pi)\sin^2\vartheta$; the value of the two-loop functional in the normal vacuum; the paired minus the normal vacuum at the same zeugon, the change of the normal vacuum beyond first order when its zeugon becomes massive, and its first-order term; the one-loop energy of the zeugon and its number of massive components (4 Feynman, 3 Landau) | condensation document, Section 7.3 (revision 7, 2026-12-09) | $A_1$, $A_2$ always carry their index, so they do not clash with the benchmark label A or with $\mathcal A_c$; $\lambda_1$, $\lambda_2$ carry numbers while the critical coupling $\lambda_c$ carries a letter and $\lambda_g$ the gauge; $\mathcal Y$ and $\mathcal T$ are calligraphic and do not clash with the yield $Y$ or the time $t$ of the dark-matter document or with $t=\ln k^2$; the energies carry labels; $n$ is local to Section 7.3 and the number density $n$ of the dark-matter document does not appear in the condensation document |
| $\varepsilon_{\rm all}$; coexistence vacuum | the largest eigenvalue of the linear operator of the pair equation and both Dirac-mass equations together, at a solution (a value below one means a local minimum); a vacuum with a pair amplitude and Dirac masses together | condensation document, Section 7.4 (revision 8) | the subscript keeps it apart from $\varepsilon_c$ and $\varepsilon_m$, and from the polarization vectors $\varepsilon_1$, $\varepsilon_2$ of the dark-matter document; the reports of the program write `mu` for it, as for $\varepsilon_m$ |
| $G_{11}$, $G_{22}$; $r_i$ | four-fermion couplings of one species ($G_{ii}J_i\cdot J_i$, absent from the model by AS-NOSAME); their size relative to the term of the model, $r_i=-G_{ii}/G_{\rm 4f}$, positive when attractive in the Dirac-mass channel | condensation document, Section 7.5 (revision 9) | $r$ alone is not used for any other quantity in the condensation document; the reports of the programs write r_1, r_2 and t for the strength along a ray |
| $c_i$, $f_i$, $B_i$; zeugon ratio | the constant Dirac-mass kernel $2r_i\kappa$, the factors $2$ and $\tfrac12$ of the zeugon's mass kernels, the operator of the channels of one species of $\mho_i$; the ratio $r_2/r_1=\tfrac14$ | condensation document, Section 7.5 (revision 9) | $B_i$ is not the magnetic field: the dark sector has no electric or magnetic charge |
| $w_{\mu ab}$; $\mathcal L_{\rm HD}$; $J_5^a$ | spin connection (Lord's $\omega$ with $w=-g\,\omega$); four-fermion term left by torsion, $+\tfrac{3\kappa}{16}J_5\cdot J_5$; axial current | Stage 5B document, Sections 2 and 3 | |
| $\tau$, $\kappa_k$, $\alpha$, $\beta$, $C_1$ | variables and Bogoliubov coefficients of gravitational production; $C_1=\int\kappa^2\lvert\beta\rvert^2d\kappa$ | Stage 5B document, Section 5 | $\kappa_k$ is not the coupling $\kappa$ |
| $x$, $x_c$, $\epsilon$ | Fermi momentum over $M$, its central value in a star, $(M/\bar M_{\rm Pl})^2$ | Stage 5B document, Section 6 | |
| $\Delta_L$, $\Delta_R$ | the gaps of the left-handed and right-handed pair sectors, $\Delta_{L,R}=\sqrt2\,\lvert\Delta_{LL,RR}\rvert$ in the normalization of Section 6.3 | condensation document, Section 7.6 (revision 10, after its audit) | not $\Delta_{LL}$, $\Delta_{RR}$ themselves |
| $h$; one-chirality vacuum | the fraction of the two-sector $F^2$ that enters the Higgs relation ($1$ or $\tfrac12$); a vacuum with $\Delta_{LL}\ne0$, $\Delta_{RR}=0$ | condensation document, Section 7.6 (revision 10); program onechiral.rs | $h$ is used only in the program and its provenance |

## 5.10 Short forms and local symbols of the document on Lord's paper

The document on Lord's paper (Stage 5, *Lord's gauge theory of gravitation, read and understood*) defines in its own
text, and lists in its Appendix B, a number of local symbols. Those that share a glyph with a registry symbol or with
a short form of the documents of Stages 2 to 4 are resolved here. Where the document quotes a printed equation of
Lord, it keeps Lord's letters, which its dictionary (Section 5.6 here) translates.

| short form | meaning in the Lord document | resolution of the collision |
|:--|:--|:--|
| $\tau$, $\alpha$, $\beta$ (indices) | space-time indices, besides $\mu,\nu,\rho,\sigma$; $\tau$ stands for Lord's index $\lambda$, because the project never uses $\lambda$ as an index name | the isospin matrices $\tau_\iota$ and $\tau=m_{\rm ax}t$ do not appear in that document; the phases $\alpha_{\rm L}$, $\alpha_{\rm R}$ carry labels; $\beta_{\rm PQ}$ does not appear there |
| $f$ (index) | a sixth frame index, $a,\dots,f$ | Lord's coupling $f$ of his Section 3 is written $g_{\rm gr}$; no function $f$ and no $f_{\rm ax}$ appear there |
| $p$ (index) | the index of the units $\mathbf e_p$ and of the coefficients $\xi_p$ of a bi-quaternion, 0 to 3 | no momentum appears in that document |
| $A$, $B$, $C$, $C'$, $D$, $E$ (indices) | indices of Dirac spinors, 1 to 4 | they stand only as subscripts or superscripts; the charge-conjugation matrix is $C_{\rm LL}$, or $C$ (Lord's name for it) written as a matrix, never as an index |
| $X$, $Y$, $X_{11},\dots,X_{22}$, $z$, $t$ | general $2\times2$ matrices and the entries of $X$; a complex number; a real parameter of a family of unit bi-quaternions | the channel label $X$, the space-time point $x$ (lower case), the yield $Y$ and the time $t$ of the other documents do not appear with these meanings there |
| $Q_{\mu\nu}$, $Q^\star_{\mu\nu}$, $\star$ | an antisymmetric tensor and its dual in Lord's normalization (1·6), $Q^\star=\tfrac12i\,\epsilon\,Q$; the real dual is $-i$ times it | the charges $q$, $q_\zeta$ and $Q_{\rm em}$ carry no index pair; the dual $\tilde{\mathcal Z}^{\mu\nu}$ of the model document is a different normalization and does not appear there |
| $\mathbf k$, $\mathbf k'$, $\mathbf v$, $\mathbf u$ | unit bi-quaternions; a unit real quaternion (a rotation of isospin); a pure bi-quaternion | the three-momentum $\mathbf k$ of the dark-matter document and the Dirac spinors $u^s$ do not appear there |
| $\Phi$ | the isomorphism $\mathbf h\mapsto M_{\rm LL}(\tilde{\mathbf h})$ | the pair operator $\Phi$ and the pair fields $\Phi_{\rm L}$, $\Phi_{\rm R}$ do not appear there |
| $\Omega(\mathbf u)$ | $\mathrm{diag}(M_{\rm LL}(\tilde{\mathbf u}),M_{\rm LL}(\mathbf u))$ for a pure bi-quaternion | it always carries its argument; $\Omega^{\rm sp}_a$ carries its label; $\Omega_k$ and the density fractions do not appear there |
| $P$, $V$, $U$ | a point of the curved space-time; tangent vectors at it | the label P, the potentials $V_{\rm ds}$, $V(\psi)$, $U(r)$ and the matrix $U$ of a PQ rotation do not appear there |
| $\Delta^\mu$ | the constant components of a translation of M31 | it always carries an index; the pair amplitude $\Delta$ and $\Delta N_{\rm eff}$ do not appear there |
| $H$, $H_a{}^\mu$ | the matrix of the coefficients of the derivations in the programs, $d_a=H_a{}^\mu\partial_\mu$ | the Hubble rate $H_{\rm Hub}$ does not appear there |
| $K_c$, $c_{\rm tr}$ | the abbreviation $(d_c\mathsf S_{\mathbf g})\mathsf S_{\mathbf g}^{-1}$; the coefficient of the trace term of Lord's (4·20) | $K$, $K_*$, $\kappa_c$ and the channel label $c$ do not appear there |
| $m$, $s$ | mass and spin of a Bargmann-Wigner field | the mass of the dark spinor is $m_\mho$; the entropy density $s$ and the spin $S$ of a pair do not appear there |
| $\varepsilon_{\rm w}$ | a small number in the comparison with a weak gravitational field | carries its label; $\varepsilon_c$, $\varepsilon_m$ do not appear there |
| $v^\rho$, $v_a$ | components of a vector or a covector | they always carry an index; the pair modulus $v$ and $v_{\rm rel}$ do not appear there |
| $F_{\mu\nu}$, $F_{\mu\nu\alpha\beta}$ | the curvature of the spinor connection, $F_{\mu\nu}=F_{\mu\nu\alpha\beta}\gamma^{\alpha\beta}(x)$, and its components | they always carry indices; the decay constant $F$ does not appear there, and the photon field strength is $f^{\rm em}_{\mu\nu}$ there |
| $T_{\mu\nu}$, $T$ | the energy-momentum tensor of the matter fields and its trace | the temperature $T$ does not appear there; the torsion is $\mathbb T_{\mu\nu}{}^\rho$ and the group of translations $\mathrm T_4$ |
| $R$, $R^{\rm Lo}$ | the scalar curvature of Landau and Lifshitz, and Lord's | the Born ratio $R$ of the dark-matter document does not appear there |
| $\theta_{\mu\nu}$, $\theta_{bc}$ | the parameters of an infinitesimal Lorentz transformation, Lord's $\lambda_{\mu\nu}$ | they always carry two indices; the shifted variable $\theta$ and the axion phase $\theta_{\rm ax}$ do not appear there |
| $L$, $L(x)$, $L_0$; $S$, $S(x)$ | Lord's $2\times2$ Lorentz transformation of spinors, $M_{\tilde{\mathbf g}}$, and its constant value; Lord's $2\times2$ change of representation, $M_{\tilde{\mathbf h}}$ | used only where Lord's equations are quoted and translated; the chirality label L is upright, the spinor matrices $\mathsf S$ and the Lorentz matrices $\mathsf L$ are sans-serif, and the spin $S$ of a pair and the propagator $S$ do not appear there |
| $\phi$, $\chi$, $\psi$ | Lord's two-component spinors and a Dirac spinor | the phase $\phi$, the pair amplitude $\chi(p)$, $\chi^2$ and the angle $\psi$ of the other documents do not appear there; the dark spinor is $\mho$ |
| $E_a{}^\mu$, $E_b$ | the reference vectors (vierbein), and the tangent vector with the components $E_b{}^\mu$ | the energies $E$, $E_\pm$, $E_{\rm ax}$ do not appear there; the matrix $i\sigma_2$ is the sans-serif $\mathsf E_{\rm LL}$ |
| $g_{\mu\nu}$, $\mathbf g$, $\mathbf g_0$ | the metric; unit bi-quaternions | the numbers of states $g$, $g_*$ and the coupling $g_\zeta$ do not appear there; Lord's coupling is $g_{\rm gr}$ |
| $N(X,Y)$, $N_{\rm LL}$ | polarized determinant; complex norm of a bi-quaternion | the number density $n$ and $N_{\rm eff}$ do not appear there |
| $\mathcal X_{\rho\sigma}$ | a product of the curvature with the Weyl tensor, in one proof | calligraphic; the channel label $X$ does not appear there |
| $\Lambda_\mu{}^\nu$ | Lord's Lorentz matrix, in quoted equations only | it always carries two indices; the cutoffs $\Lambda_{\rm UV}$, $\Lambda_{\rm cc}$ carry labels |
| $\mathbf e_4$, $\varphi^{\rm LL}_{\mathbf g,\mathbf v}$, $\psi'(\mathbf b)$, $\iota_P$ | the new unit of the bi-octonions; the map of the super-loop that keeps the product; the Weyl isodoublet of a spinor charge; the identification of the tangent space at $P$ with M31 | $\varphi_{\rm mix}$ carries its label; the others are used only there |

## 5.11 Short forms and local symbols of the document on misalignment

The document *What it means that the axion works as dark matter through misalignment*, which answers the owner's
request to explain the remark "Dark matter: the axion works as dark matter through misalignment", defines in its own
text, and lists in its Appendix A, every symbol it uses. It uses the short forms of the dark-matter document with the
same meanings (Section 5.9): $\psi$, $\psi_i$, $a_{\rm ax}=F\psi$, $F$, $a_{\rm sf}$, $H$, $H_0$, $h$, $T$,
$T_{\rm osc}$, $T_0$, $T_{\rm step}$, $s$, $s_0$, $g_*$, $g_{*s}$, $\Omega$, $\Omega_c$, $\Omega_{\rm m}$,
$\Omega_{\rm r}$, $N_{\rm eff}$, $\rho$, $p$, $w$, $\tau=m_{\rm ax}t$, $t$, $E_{\rm ax}$, $C_{\rm harm}$, $\Gamma(\cdot)$,
$J_{1/4}$, $M$, $M_\zeta$ and the species label $j$; it writes the spin of a pair $S$, as the model document does,
and the pair amplitude of the CJT method at zero momentum $\Sigma(0)$, as in Section 5.9; it names the three methods
CJT, HS and KS, as the condensation document does. It uses the space-time point $x$ (Section 5.9), the space-time
index $\mu$ (in $\mathcal Z_\mu$), the transpose ${}^{\mathsf T}$, the imaginary unit $i$ and the average
$\langle\cdot\rangle$ with the meanings of Section 5.1; there the average is the average over time of the uniform
classical field, over one oscillation or over the whole oscillations of a window. Every other symbol of the model
that it uses, such as $\mho_1$, $\mho_2$, $\Gamma_{\rm pair}$, $\mathcal Z_\mu$, $\mathrm U(1)_\zeta$, $\Lambda_{\rm UV}$
and $M_{\rm Pl}$, has the meaning that Sections 5.1 to 5.9 give it. Its local symbols, and the collisions they could
create, are resolved here.

| short form | meaning in the misalignment document | resolution of the collision |
|:--|:--|:--|
| $\gamma_{\rm H}$ | $3Ht$, the coefficient of the Hubble friction: $\tfrac32$ in the radiation era, $2$ in the matter era | the Dirac matrices $\gamma^\mu$, $\gamma^{\rm ch}$ carry an index or another label; the programs write `k` (Section 5.8) |
| $V_1$ | the axion potential in units of $m_{\rm ax}^2F^2$, $\tfrac12\sin^2\psi$ | the potential $V(\psi)$ of the dark-matter document always carries its argument; $V_1$ carries the label 1 |
| $\rho_{\rm ax}$, $p_{\rm ax}$, $P_{\rm ax}$, $\rho_{\rm ax,0}$, $\rho_{\rm tot}$, $\rho_{\rm crit}$ | the energy density and the pressure of the uniform axion field; the pressure in units of $m_{\rm ax}^2F^2$; the axion density today; the total energy density; the critical density $3H_0^2M_{\rm Pl}^2$ | each carries a label; the pseudoscalar label P and the calligraphic $\mathcal P$ of the condensation document do not appear there |
| $r_{\rm vir}$ | the virial remainder $\tfrac12\psi\,dV_1/d\psi-V_1$ (the prime is kept for $d/d\tau$, so the derivative with respect to $\psi$ is written out) | the distance $r$ and the ratios $r_c$, $r_\zeta$ do not appear there; the Rust program writes `g` and `gfun` |
| $\psi_{\rm amp}$ | the amplitude of the oscillation of $\psi$ | carries its label; the Python program writes `A`, `amp` and `a` |
| $K_{\rm ell}$, $E_{\rm ell}$, $\vartheta$ | the complete elliptic integrals of the first and second kind, of modulus $\sin\psi_{\rm amp}$, and their variable of integration | the projected coupling $K$ and the free-gas energy $E$ are bare, and $K_*$, $K^\mu_{\rm CS}$ carry other labels; the rapidity $\vartheta$ of I29 does not appear there |
| $I_{\rm act}$ | the action $\oint\psi'\,d\psi$ of one oscillation | the loop integrals $\mathcal I$, $\mathcal I_1$, $\mathcal I_2$, $\tilde I$, $\tilde I_2$ are calligraphic or carry a tilde |
| $\omega_{\rm osc}$ | the angular frequency of the oscillation, in units of $m_{\rm ax}$ | $\omega_{pk}$ and $\omega_{\mathbf k}$ carry momenta |
| $n_{\rm ax}$, $n$ | the number density of axions; the counting index $n=1,2,\dots$ of the coefficients $c_{2n}$ | the number density $n$ of the dark-matter document carries the label ax there; the component index $n$ of the model document does not appear |
| $c_2$, $c_4$, $c_{2n}$ | the coefficients of the power series of $\psi$ in $\tau$ | they carry even numbers; the channel label $c$ and the coefficients $c_X$, $c_S$, $c_P$, $c_{\rm ann}$, $c_{\rm PQ}$ carry letters or do not appear; the speed of light has no symbol |
| $\nu_{\rm B}$, $f_{\rm B}$, $J_{\nu_{\rm B}}$ | the order $(\gamma_{\rm H}-1)/2$ of the Bessel function; the function $\tau^{\nu_{\rm B}}\psi$; the Bessel function of the first kind of that order | the label B (Bessel) keeps them apart from the space-time index $\nu$, from $f_{\rm ax}$ and from Lord's coupling (written $g_{\rm gr}$); in the radiation era $J_{\nu_{\rm B}}=J_{1/4}$, as in the dark-matter document |
| $C_E$, $C_N$ | the energy constant $\langle\tau^{3/2}E_{\rm ax}\rangle$, which the dark-matter document writes $C$ (the adiabatic constant), and the number constant $\lim\tau^{\gamma_{\rm H}}n_{\rm ax}/(m_{\rm ax}F^2)$ | the labels E and N keep them apart from each other and from $C_{\rm harm}$; the programs write `c` and `cn` |
| $\tau_1$, $\tau_<$, $\tau_>$ | the first time at which $\psi=0$; two times at which $\psi=0$ that bound an average | $\tau_m$ of the condensation document carries the label m and does not appear there |
| $\lambda_{\rm ax}$ | the quartic self-coupling $-4m_{\rm ax}^2/F^2$ of the axion | the bare $\lambda$, short for $\lambda_\zeta$, does not appear there; the programs write `lam4` and print `lambda_4` |
| $\mathcal B$, $\mathcal B^*$ | the slowly changing complex amplitude of the field of slow axions, $a_{\rm ax}=(\mathcal B e^{-im_{\rm ax}t}+\mathcal B^*e^{im_{\rm ax}t})/\sqrt{2m_{\rm ax}}$, with $\lvert\mathcal B\rvert^2=n_{\rm ax}$; its complex conjugate | the calligraphic $\mathcal B$ has no other meaning in this registry; the letter $\Phi$, which other texts use for this amplitude, is the pair operator and $\Phi_{\rm L}$, $\Phi_{\rm R}$ are the pair fields (Section 5.9), so it is not used; the Python and Wolfram programs print `B` |
| $\sigma_{\rm self}$ | the cross-section of the scattering of two axions at threshold | $\sigma^{\mu\nu}$, $\sigma_{\rm ann}$, $\sigma_T$, $\sigma_{\zeta\zeta}$, $\sigma_{\rm conv}$ carry indices or other labels and do not appear there |
| $a_{\rm eq}$, $T_{\rm eq}$ | the scale factor and the temperature at matter-radiation equality | they carry labels; the bare $a$ is not used |
| $\Omega_{\rm ax}$ | the relic density of the axion, as a fraction of the critical density | as $\Omega_\zeta$ of the dark-matter document |
| $\mathbf x$ | comoving coordinates | the bold $\mathbf k$ (three-momentum) does not appear there; the space-time point $x$, which the document also uses, in $a_{\rm ax}(x)$ and $\psi(x)$, is not bold |
| $O(\cdot)$ | the order symbol, as in $O(\tau^6)$ | the group $O(4)$ does not appear there |

While the document was written, the draft letters $x$ and $U$ (the position and the potential of a particle, in the
virial theorem), $E_V$ and $\mathcal V$ (the energy in a volume, and the volume), $\hbar$, $c$ and $k_{\rm B}$ (all set
to one), and the bare $\nu$ and $f$ of the Bessel substitution were removed or renamed before the first commit, because
$x$, $U$, $c$, $\nu$ and $f$ have other meanings in this registry.

## 5.12 The one-field model (Stage 2 revisions 8 and 9, Stage 3 revision 11)

[Def] From 2026-12-09 the model has one dark spinor field. The symbols below are those of the documents rebuilt on it;
where an older symbol of Sections 5.3 to 5.5 has the same role, the equivalence is stated.

| symbol | meaning |
|:--|:--|
| $\mho_{\rm L}$, $\mho_{\rm R}$ | the left- and right-handed parts of the one field, zeugon charges $q_{\rm L}=2$, $q_{\rm R}=1$ |
| $\mathcal Q$ | the charge matrix $\mathrm{diag}(q_{\rm L}1_2,q_{\rm R}1_2)$ |
| $\mathrm U(1)_{\rm L}$, $\mathrm U(1)_{\rm R}$, $\mathrm U(1)_{\rm V}$ | phase rotations of the chiral parts; the dark-fermion number (the role of the Peccei-Quinn group) |
| $\Phi$ | the pair field $\mho_{\rm R}^\dagger\mho_{\rm L}$ (particle-antiparticle, zeugon charge 1); in the documents of the two-field model $\Phi$ meant other things (Section 5.9) |
| $D_{\rm L}$, $D_{\rm R}$ | the Cooper-pair fields $\mho_{\rm L}^{\mathsf T}\mathsf E\mho_{\rm L}$, $\mho_{\rm R}^{\mathsf T}\mathsf E\mho_{\rm R}$ (zeugon charges 4, 2) |
| $J^\mu$, $J_5^\mu$ | the vector and axial currents $\bar\mho\gamma^\mu\mho$, $\bar\mho\gamma^\mu\gamma^{\rm ch}\mho$ |
| $G_V$, $G_D$, $G_6$ | the contact coupling of $G_VJ\!\cdot\!J$, its value $2G_V$ in each Cooper channel, the six-field coupling |
| $G_\Phi$ | WITHDRAWN (revision 8 only) |
| $\kappa$ | $G_D\Lambda_{\rm UV}^2/(4\pi^2)$, the role of $\kappa_{\rm 4f}$ for the one field |
| $\lambda$ | $2\alpha_\zeta/\pi$, the same quantity as $\lambda_\zeta$ |
| $g6$ | $G_6\Lambda_{\rm UV}^5$ |
| $\Delta_{\rm L}$, $\Delta_{\rm R}$; $\Sigma_{\rm L}(k)$, $\Sigma_{\rm R}(k)$; $M(k)$ | constant and momentum-dependent Majorana gaps of $\mho_{\rm L}$ and $(\mho_{\rm R})^c$; the Dirac self-energy |
| $\mathcal M$, $s$ | the $2\times2$ mass matrix of the CJT method and $\mathcal M(k^2+\mathcal M^2)^{-1}$ |
| $K_X$, $f_X$ | the kernel of channel $X$ and its zeugon factor ($f_{\rm L}=-2$, $f_{\rm R}=-\tfrac12$, $f_\Phi=1$) |
| $\langle\!\langle\bar D\rangle\!\rangle$ | the projection of the zeugon propagator on constant gaps |
| $F_{\rm L}$, $F_{\rm R}$, $v_{\rm L}$, $v_{\rm R}$, $Z_X$ | decay constants, condensate sizes, kinetic coefficients of the two Cooper channels |
| $\phi_X$, $\sigma_X$, $\theta_X$, $\varphi_X$, $m_{\sigma X}$ | pair fields of the effective Lagrangian, amplitude modes, phases, canonical phases, amplitude-mode masses |
| $a$, $f_a$, $m_a$, $V_a$ | the axion, its decay constant, mass and potential: the same roles as $a_{\rm ax}$, $f_{\rm ax}$, $m_{\rm ax}$ |
| $\Lambda_P$ | the Preskill bound on the cutoff |
| $t_X$ | the scale of the CJT family $\Sigma_X=t_X\Sigma^{\rm sol}_X$ |
| C | the benchmark set $(\kappa,\lambda)=(1.3,0.05)$ of the one-field model |
| $C(\theta_i)$ | the misalignment factor of Stage 4, revision 9 |
| $M_6$ | the natural scale $\Lambda_{\rm UV}g6^{-1/5}$ of the six-field term |
| $\varepsilon$, $w_0$ | the distance of the axion's start from the hilltop, and its equation of state today (Stage 4, revision 9) |

# 6. The inputs, one by one

For each file: **what it is**; **relevance** to the project; **notation**; **collisions**; **remedy**. The words
"collides with" always refer to the registry of Section 5 or to another input file.

## 6.1 I29: context_M31.md (the conventions document)

**What it is.** A long document of conventions and definitions: quaternions and bi-quaternions, octonions,
bi-octonions and split octonions, loops and Moufang loops, the author's Lorentz super-loop, the space-time M31,
two-component and Dirac spinors, classical fields, the quantum framework, quantized Dirac, scalar and vector fields,
and a table of symbols.

**Relevance.** Central. The task says that the dark spinor lives "on M31"; the project adopts the conventions of this
document (metric, Pauli and Dirac matrices of the chiral basis, $\mathsf{Sing}$, the use of a hat for operators).

**Notation.** Indices $\mu,\nu,\rho,\kappa,\lambda$ (space-time), $j,k,l$, $p$ (octonion units), $\iota$ (isospin),
$a,b$ (matrix rows and columns), $s,r$ (spin states); $\theta$ an angle of rotation, $\vartheta$ a rapidity; $G$, $g$,
$h$ a Lie group and its elements; $\Sigma^{\mu\nu}$ spin matrices; $\Delta_+(x-y)$ a two-point function and
$\Delta_{\rm N}$ the change of a field under a symmetry; $\Lambda_{\rm g}$ the function of a gauge transformation;
$\Phi$ a state vector; $\phi$ a scalar field; $A_\mu$, $F_{\mu\nu}$ a vector field and its field strength; $\zeta^s$
the spin states of antiparticles; $\Theta_{\rm LL}$ a twist charge; $\varrho$ a representation; $\chi$ a two-component
spinor; $\epsilon_{\rm N}$ the parameter of a symmetry; $\varepsilon^\mu$ polarization vectors.

**Collisions.** $\kappa$, $\lambda$ (indices here) with the couplings of the condensation; $\Sigma$ (spin matrices)
with the name of a self-energy; $G$ (a Lie group) with a four-fermion coupling and with Newton's constant; $F$ (field
strength) with a decay constant; $\theta$ (angle of rotation) with the axion angle; $\Delta$ (two meanings here) with
the gap; $\Lambda_{\rm g}$ with a cutoff and a cosmological constant; $\zeta^s$ with the label of $\mathrm U(1)_\zeta$;
$\Phi$ (a state) with the pair fields of other inputs.

**Remedy.** The project keeps every symbol of this document with its meaning, and gives its own objects decorated
names: $\kappa_{\rm 4f}$, $\lambda_\zeta$, $\Delta_{\rm gap}$, $G_{\rm 4f}$, $G_{\rm N}$, $F_{\rm PS}$, $\theta_{\rm ax}$,
$\Lambda_{\rm UV}$, $\Lambda_{\rm cc}$. The project does not use $\kappa$ and $\lambda$ as indices. The antiparticle
spin states are written $\check\chi^s$ in the project, so that $\zeta$ appears only as a label.

## 6.2 I32, I33, I34: prompt_axion-00.txt, prompt_axion-01.txt, prompt_axion.txt (the task)

**What they are.** Three versions of the text of the task, with the author's rules (on documents, provenance,
programs, claims and the solvers) and earlier messages of the conversation.

**Relevance.** They define the work. Their vocabulary is adopted: "dark spinor", "zeugon", $V_{\rm ds}$ (written Vds),
CJT, HS, KS, $\mathrm{cg}\rtimes\mathrm{ncg}$, XXX, $\mathrm U(1)_{\rm PQ}$, "custodial". One passage of I34 reports an
error of an earlier project: a potential was said not to act in the pair channel without a computation, and later a
pair of spin one was found to be more strongly bound than the pair of spin zero. The project takes this as a
warning: the competition of all pairing channels is computed before any statement about which pair forms. One
message recorded in I32, I33 and I34 says that the symmetry breaks twice, at the level of the zeugon and again at the
level of the effective potential of the superfluid; on 2026-12-08 the author withdrew this as an error: the symmetry
breaks once and only once. The three files now carry a note in square brackets after that sentence, and after a
quoted earlier reply that described a second Higgs mechanism; the author's words are kept.

**Notation.** $\Lambda$ (cutoff and cosmological constant in different passages), $\Delta$ (gap), $\sigma$ (Pauli
matrices and a field), $\zeta$ (as a label).

**Collisions.** $\Lambda$ with itself (two meanings); $\Delta$ with I29.

**Remedy.** $\Lambda_{\rm UV}$ and $\Lambda_{\rm cc}$; $\Delta_{\rm gap}$.

## 6.3 I35: ref.txt, and I18: Gmail - axion from neutrino.pdf

**What they are.** A list of seven papers that the author's message describes as constructions of the axion as a
composite state from neutrino condensates and confining gauge theories (I35), and an e-mail printout of the same
list with short descriptions (I18). The printout carries an e-mail address, which is not copied.

**Relevance.** They name the seven papers that task item [9] asks the project to compare with: S.-S. Xue, Nucl.
Phys. B 980 (2022) 115817; G. Barenboim and C. Quigg, Phys. Rev. D 67 (2003) 073024; S. Antusch, J. Kersten,
M. Lindner and M. Ratz, Nucl. Phys. B 658 (2003) 203; S. Chakraborty, T. H. Jung and T. Okui, Phys. Rev. D 105 (2022)
015024; P. Cox, T. Gherghetta and M. D. Nguyen, Phys. Rev. D 105 (2022) 055011; P. Cox, T. Gherghetta and A. Paul,
JHEP 12 (2023) 180; J. E. Kim, Phys. Rev. D 31 (1985) 1733. The descriptions in the printout connect most of them
with neutrino condensates or composite neutrinos; the comparison of the project (Stage 6) checks these descriptions
against the papers themselves. Entry 2 is mis-cited: Phys. Rev. D 67 (2003) 073024 is G. Barenboim and C. Quigg,
"Neutrino observatories can characterize cosmic sources and neutrino properties" (arXiv:hep-ph/0301220), a study of
the flavour ratios of ultrahigh-energy cosmic neutrinos, with no condensate and no composite axion, and an
exact-title search of the INSPIRE database finds no paper with the title "Observational implications of neutrino
condensation" that I18 and I35 give [R:LIT-BQ2003]. Asked about it, the author repeated the entry as given; Stage 6
compares with the paper that the reference identifies. For entry 7 the author placed I36 in the folder (Section
6.21). The task forbids any connection between the dark spinor and a neutrino; the comparison
therefore treats these papers as other models, and the dark spinor is never identified with, mixed with, or derived
from a neutrino.

**Notation.** $\nu$, $\nu_R$ (neutrinos), $\chi$ (a boson of Xue's paper), $\Lambda$ (a scale), $\bar\psi\gamma_5\psi$
(a pseudoscalar bilinear), $\mathrm U(1)_{\rm PQ}$.

**Collisions.** $\nu$ (a neutrino) with the index $\nu$; $\chi$ (a boson) with the two-component spinor of I29;
$\gamma_5$ with $\gamma^{\rm ch}_{\rm LL}$; $\Lambda$ as above.

**Remedy.** In the comparison, a neutrino is always written $\nu_{\rm SM}$ or $\nu_{\rm R}$ (with an upright label);
Xue's boson is written $\chi_{\rm Xue}$; the chirality matrix of another paper is converted to
$\gamma^{\rm ch}_{\rm LL}$ with its sign stated; scales carry labels.

## 6.4 I26: axion as composite.pdf

**What it is.** A printout (145 pages) of a web page that shows a long series of questions and generated answers
about broken-symmetry phases, Goldstone bosons, decay channels and composite axions, with tables.

**Relevance.** Background only. It defines nothing that the project uses; no statement of it is used as a source
of a result.

**Notation.** Standard: $\langle\phi\rangle$ (Higgs vacuum value), $\langle\bar qq\rangle$ (quark condensate),
$\theta$ (vacuum angle), $f$ and $f_a$ (decay constants), $\Phi$ (a Peccei-Quinn scalar), $\Lambda$ (scales),
$\nu$ (neutrinos), $N$ (numbers of flavours or of domain walls), $\eta$ (a meson).

**Collisions.** $\theta$, $\Phi$, $\Lambda$, $\nu$, $\eta$ with the registry and with I29.

**Remedy.** If any of these objects is mentioned in a document of the project, it carries a label:
$\bar\theta_{\rm QCD}$, $\Phi_{\rm PQ}$ (an elementary Peccei-Quinn scalar of other models, never a field of this
project), $\Lambda_{\rm QCD}$, $\nu_{\rm SM}$, $\eta_{\rm meson}$, $f_{\rm ax}$.

## 6.5 I27, I28, I16, I17: the printouts on axion quantum numbers and on the chiral anomaly

**What they are.** I27 (*axion quantum numbers and the labels for its quantum states, in elementary particle
physics.pdf*), I28 (*chiral anomaly.pdf*), I16 (*Gmail - Chiral Anomaly.pdf*) and I17 (*Gmail - Re_ Chiral
Anomaly.pdf*) are printouts of web pages and e-mails with generated explanations of the quantum numbers of the
axion (I27) and of the chiral anomaly (I28, I16, I17). The e-mail printouts carry an e-mail address, which is not
copied.

**Relevance.** Background for students. The project computes its own anomalies (the anomaly sums of the dark
charges) with programs; it takes no result from these files.

**Notation.** $N_{\rm L}$, $N_{\rm R}$ (numbers of left- and right-handed particles), $\theta$ (vacuum angle),
$\bar\theta$, $F\tilde F$ (the product of a field strength and its dual), $\Phi$, $\lambda$ (a quartic coupling),
$\pi^0$, $\eta$, $\Lambda$, $J^{PC}$.

**Collisions.** $\theta$, $\lambda$, $\Phi$, $\Lambda$ as above; $F$ (photon field strength) with the decay
constant.

**Remedy.** As in 6.4; the electromagnetic field strength is $F^{\rm em}_{\mu\nu}$, its dual
$\tilde F^{\rm em}_{\mu\nu}=\tfrac12\epsilon_{\mu\nu\rho\sigma}F^{{\rm em}\,\rho\sigma}$; the zeugon field strength is
$\mathcal Z_{\mu\nu}$.

## 6.6 I14: General relativity from gauge invariance.pdf (E. A. Lord, 1971)

**What it is.** E. A. Lord, Proc. Camb. Phil. Soc. 69 (1971) 423 (twenty pages, scanned). Section 1 reviews the
Bargmann-Wigner (BW) equations for free fields of spin $s$ in two-component and four-component notation and the
groups of invariance $\mathrm{SL}(2,\mathbb C)$ and $\mathrm{SL}(4,\mathbb C)$ (changes of representation of the Dirac
matrices). Section 2 treats the massless BW equations for spin 1 and spin 2 and introduces potentials. Section 3
introduces a current for the spin-2 field. Section 4 makes the change of representation a local (gauge) group: the
Dirac matrices and Pauli matrices depend on the point, a derivative with auxiliary fields is introduced, and the
auxiliary fields become an affine connection, the vierbein and the metric of a curved space-time. Section 5 shows
how the nonlinear spin-2 theory gives Einstein's equations.

**Relevance.** Central: task item [7] asks for a complete re-derivation in project symbols, a program check of every
equation of Section 4, the proof that Lord's localized group of changes of representation agrees with
$\mathrm{SL}(2,\mathbb C)$, and the curved-space equations of the dark spinor.

**Notation.** Listed in the dictionary of Section 5.6: $\sigma^\mu$, $\bar\sigma^\mu$, $\epsilon$, $\eta_{\mu\nu}$,
$\Lambda_\mu{}^\nu$, $L$, $\phi$, $\chi$, $\psi_A$, $\gamma^\mu$, $\gamma^5$, $C$, $\gamma^{\mu\nu}$, $S$, $D_\mu$,
$e$, $A_\mu$, $f_{\mu\nu}$; the spin-2 tensors $A$, $B$, $j$ with various numbers of indices; $f$ (a coupling); the
local objects $S(x)$, $\sigma^a(x)$, $\gamma^a(x)$, $d_a$, $X_{ab}{}^c$, $\Gamma_a$, $g$, $a_{abc}$, $C_{ba}{}^e$,
$e_{abcd}$, $h_a^\mu$, $g^{\mu\nu}$, $\Gamma_{\mu\nu}{}^\rho$, $Y_{\mu\nu}{}^\rho$, $G^\mu_\nu$, $T_{\mu\nu}{}^\rho$,
$R_{\mu\nu\rho}{}^\sigma$; in Section 5, $a_a{}^\rho$, $A_{\mu\nu}$, $C_{\mu\nu\rho\sigma}$ (Weyl tensor), $h$, $\kappa$,
$T_{\mu\nu}$.

**Collisions.** Many, within the paper and with the project:

* $g$ is a coupling constant, while $g_{\mu\nu}$ is the metric;
* $C$ is the charge-conjugation matrix, $C_{ba}{}^e$ is a connection and $C_{\mu\nu\rho\sigma}$ is the Weyl tensor;
* $A$ is the electromagnetic potential and also several spin-2 tensors;
* $S$ is an element of $\mathrm{SL}(4,\mathbb C)$ or of $\mathrm{SL}(2,\mathbb C)$, while $\mathcal S$ is an action in
  the project;
* $\Gamma_a$ (spinor connection) and $\Gamma_{\mu\nu}{}^\rho$ (affine connection);
* $T_{\mu\nu}{}^\rho$ (torsion) and $T_{\mu\nu}$ (energy-momentum tensor);
* $\kappa$ (Einstein coupling) and $\kappa_{\rm 4f}$ of the project;
* $\Lambda$ (a Lorentz matrix) and $\Lambda_{\rm UV}$, $\Lambda_{\rm cc}$;
* $h$ (determinant of the vierbein) and $h$ (an element of a Lie group in I29);
* $e$ (electric charge) and $e_{abcd}$ (Levi-Civita symbol);
* $\epsilon$ ($2\times2$ matrix), $\epsilon_{\mu\nu\rho\sigma}$ (Levi-Civita symbol), $\epsilon$ (a small parameter
  in Section 2);
* $\gamma^5$ with $\gamma^{\rm ch}_{\rm LL}$ (opposite sign convention);
* the indices change from Greek to Latin at Lord's equation (4.2), as Lord says himself.

**Remedy.** The dictionary of Section 5.6 assigns one project symbol to each object. The document on Lord's paper
uses only project symbols and writes Lord's equation number beside each equation, so that the reader can compare.
The equations of Section 4 are checked by programs in that document; any misprint is reported there, with the
program that finds it, and is never asserted without the program.

## 6.7 I2: 6dim dirac.pdf (E. A. Lord, 1968)

**What it is.** E. A. Lord, "The Dirac spinor in six dimensions", Proc. Camb. Phil. Soc. 64 (1968) 765 (scanned).
It obtains four-component spinors of the rotations of a six-dimensional space with metric $(+,+,+,+,+,-)$ from the
Clifford algebra and relates them to Dirac spinors in four dimensions. The scan begins with the last page of the
preceding article of the journal issue.

**Relevance.** Background for the spinor algebra; the project uses none of its results directly.

**Notation.** $C_n$ (the Clifford algebra with $n$ generators), $e_\mu$ (its generators, $\mu=1,\dots,n$),
$\delta_{\mu\nu}$, $\nu$ (an integer: $2^\nu$-component spinors).

**Collisions.** $C_n$ with the charge-conjugation matrix; $e_\mu$ with the octonion units $\mathbf e_p$ of I29 (bold
there) and with the electric charge; $\nu$ as an integer with the index $\nu$; the Greek index running from 1 to $n$
with the space-time index running from 0 to 3.

**Remedy.** When this paper is mentioned, the Clifford algebra is written $\mathrm{Cl}_n$, its generators
$\mathsf e^{\rm Cl}_\mu$, and the integer $n_{\rm sp}$.

## 6.8 I4: A Remarkable Representation.pdf (P. A. M. Dirac, 1963)

**What it is.** P. A. M. Dirac, "A remarkable representation of the 3 + 2 de Sitter group", J. Math. Phys. 4 (1963)
901 (scanned), preceded by a library delivery cover sheet that carries a postal address, which is not copied.
Dirac uses four real variables $u_1,\dots,u_4$ and sixteen real $4\times4$ matrices, $\gamma_0$ (the unit matrix) and
$\gamma_{AB}=-\gamma_{BA}$ ($A,B=1,\dots,6$), to build a unitary representation of the conformal group, which
contains the 3 + 2 de Sitter group.

**Relevance.** Background: it is the origin of the real Dirac space of I5 and I19; the project uses none of its
results.

**Notation.** $x_1,\dots,x_5$; $m_{ab}$ (infinitesimal operators, $a,b=1,\dots,5$); $\gamma_0$ (the unit matrix);
$\gamma_{AB}$; $u$, $u^\dagger$ (a column and a row of variables); $\partial_n$; $\chi_{AB}$ (differential operators);
$\langle\alpha\rangle$ (the trace of a matrix $\alpha$).

**Collisions.** $\gamma_0$ (unit matrix) with $\gamma^0_{\rm LL}$; $\chi$ with the two-component spinor; $u$ with the
Dirac spinors $u^s(\mathsf k)$ of I29; $\langle\ \rangle$ (trace) with a vacuum expectation value; $m_{ab}$ with a mass.

**Remedy.** When this paper is mentioned: the unit matrix is $1_4$; the operators are $\chi^{\rm D}_{AB}$; the
variables are $u^{\rm D}_n$; the trace is $\mathrm{tr}$; $\langle\ \rangle$ is reserved for averages (Section 5.1).

## 6.9 I5: A new spin-half.pdf (the author, 1985)

**What it is.** P. L. Nash, "A new spin-1/2 wave equation", J. Math. Phys. 26 (1985) 1363 (scanned, five pages). A
spin Casimir operator of $\mathfrak{su}(2)\subset\mathfrak{so}(3,1)\subset\mathfrak{so}(3,3)$ is rewritten as a Casimir
operator of $\mathfrak{sl}(2,\mathbb R)$ and factored into a first-order wave equation on $M_4\times D_4$.

**Relevance.** Background on internal real Dirac spaces. By the author's rule, the manuscript does not cite the
author's earlier work except to credit others; the project uses none of its results.

**Notation.** $u\in D_4$ (a real four-dimensional Dirac space); $\xi=-i\,\partial/\partial u$; $\Sigma^{\alpha\beta}$
(generators); $S^{\alpha\beta}=-\tfrac14[\gamma^\alpha,\gamma^\beta]$; $\gamma^\alpha$ real $4\times4$ Dirac matrices
with $\gamma^\alpha\gamma^\beta+\gamma^\beta\gamma^\alpha=2\gamma_0 g^{\alpha\beta}$, $\gamma_0$ the unit matrix;
$g_{\alpha\beta}=\mathrm{diag}(1,1,1,-1)$ (time is the fourth coordinate, and the signature is opposite to that of
the project); $\gamma^5=-\gamma^1\gamma^2\gamma^3\gamma^4$; $j_0$, $c$ (labels of representations); $\epsilon_{ab}$ (a
symplectic form); $n^\alpha$, $m^\alpha$ (light-like vectors); $E^\alpha_{(4)}$, $E^\alpha_{(1)}$.

**Collisions.** $\Sigma^{\alpha\beta}$ with the spin matrices of I29 (different normalization); $\gamma_0$ (unit
matrix) with $\gamma^0_{\rm LL}$; the metric signature and the numbering of time; $c$ with the speed of light; $m$
with a mass; $\epsilon$ as above.

**Remedy.** Not used in the project's derivations. If mentioned, its objects carry the label N85 (for example
$\Sigma^{\alpha\beta}_{\rm N85}$, $g^{\rm N85}_{\alpha\beta}$), and the difference of signature is stated.

## 6.10 I19: Identities satisfied.pdf (the author, 1984)

**What it is.** P. L. Nash, "Identities satisfied by the generators of the Dirac algebra", J. Math. Phys. 25 (1984)
204 (scanned, six pages). It studies fifteen real $4\times4$ matrices $\gamma^{AB}=-\gamma^{BA}$ ($A,B=1,\dots,6$),
which with the unit matrix give a real irreducible representation of the Lie algebra $\mathfrak{so}(3,3)$, and
generalizes two identities of Dirac.

**Relevance.** Background on the real Dirac algebra; not used in the derivations.

**Notation.** $\gamma^{AB}$; $g_{AB}=\mathrm{diag}(1,1,1,-1,-1,-1)$; $\gamma_0$ (identity); $\epsilon^{ABCDEF}$;
$D_4$ (real Dirac space) and its dual; $s^h$, $t^h$ ($h=1,2,3$) self-dual and anti-self-dual generators of
$\mathfrak{so}(4)$; $\gamma^{h'k}$; $\epsilon$ (a bilinear form on $D_4$); $\omega_{AB}$ (parameters);
$S=\exp(-\tfrac12\omega_{AB}\gamma^{AB})$; $g_{\alpha\beta}=\mathrm{diag}(1,1,1,-1)$.

**Collisions.** $\gamma_0$ again; $\omega_{AB}$ with the spin-connection components $\omega_{abc}$ of the project;
$S$ with the spinor matrix; $\epsilon$ with the Levi-Civita symbol; $h$ as an index with $h$ elsewhere.

**Remedy.** Not used in the derivations; if mentioned, its objects carry the label N84.

## 6.11 I20: On the structure of the split octonion algebra.pdf (the author, 1990)

**What it is.** P. L. Nash, "On the structure of the split octonion algebra", Nuovo Cimento B 105 (1990) 31. It
relates special spinors of $\mathrm{SO}(4,4)$ and vector-scalar sets in the split octonions, and writes the
multiplication constants of the split octonions as products of Clifford generators and a normalized spinor.

**Relevance.** Background on split octonions (which I29 also treats); not used in the derivations.

**Notation.** $t_i$ ($i=1,\dots,2n$) generators of the Clifford algebra $C_{2n}$; $\mathrm O(2n,\mathbb C)$;
$\mathrm{SO}(4,4)$, $\mathrm{SO}(3,4)$; coordinates $x^{A'}$, $A',B'=1,\dots,8$; a metric $G$ built from
$g_{3,1}=\mathrm{diag}(1,1,1,-1)$; weights $m_\pm$.

**Collisions.** $C_{2n}$ with the charge-conjugation matrix; $G$ with a Lie group, with Newton's constant and with the
four-fermion coupling; $t_i$ with time; $m$ with a mass.

**Remedy.** Not used; if mentioned, the Clifford algebra is $\mathrm{Cl}_{2n}$ and the metric $G^{\rm N90}$.

## 6.12 I22: Second gravity.pdf (the author, 2010)

**What it is.** P. L. Nash, "Second gravity", J. Math. Phys. 51 (2010) 042501. A Lagrangian formulation of Maxwell's
theory on the eight-dimensional pseudo-Euclidean space of the split octonions, with an eight-component bosonic
"unit" spinor field proposed as the carrier of a new gravitational interaction, and a phenomenological cosmology.
The printout carries an e-mail address, which is not copied.

**Relevance.** It is one of the author's earlier proposals concerning dark energy and dark matter. By the author's
rule it is not cited in the manuscript except to credit others, and the project derives nothing from it.

**Notation.** $\mathbb R^{4,4}\cong M^*_{3,1}\oplus M_{3,1}$; $u^a$ ($a=1,\dots,8$) the unit spinor; $\tilde u\sigma u$
its norm, with an $8\times8$ matrix $\sigma$; $\psi_1$, $\psi_2$ (four-spinors); $G$ (Newton's constant); $\Box$;
$\Lambda$ (cosmological constant); a fluid density and pressure.

**Collisions.** $u$ with the Dirac spinors $u^s(\mathsf k)$; $\sigma$ with the Pauli matrices; $\psi_1$, $\psi_2$ with
the names one might give the dark-spinor species (which the project writes $\mho_1$, $\mho_2$, so the collision is
avoided by construction); $G$ and $\Lambda$ as above.

**Remedy.** Not used; if mentioned, its objects carry the label N10; Newton's constant is $G_{\rm N}$ and the
cosmological constant $\Lambda_{\rm cc}$.

## 6.13 I7: Bryant-octon-17-2-185-txt.pdf (R. L. Bryant, 1982)

**What it is.** R. L. Bryant, "Submanifolds and special structures on the octonians", J. Differential Geom. 17 (1982)
185. Geometry of $\mathrm G_2\subset\mathrm{SO}(7)$ and $\mathrm{Spin}(7)\subset\mathrm{SO}(8)$ defined by octonion
multiplication.

**Relevance.** Background on octonions and $\mathrm G_2$ (I29 defines $\mathrm G_2$ as the automorphism group of the
octonions); not used in the derivations.

**Notation.** $\mathbb O$ (octonions), $\mathrm{Im}\,\mathbb O$, $S^6$; $R_u$ (right multiplication by a unit
imaginary octonion $u$); $\phi$ (the associative three-form), $\Phi$ (the Cayley four-form); $\mathrm G_2$,
$\mathrm{Spin}(7)$.

**Collisions.** $\phi$ with a scalar field; $\Phi$ with a state (I29) and with a Peccei-Quinn scalar (I26); $u$ as
above.

**Remedy.** Not used; if mentioned, the forms are $\phi_{\rm ass}$ and $\Phi_{\rm Cay}$.

## 6.14 I8: Calibrated geometries.pdf (R. Harvey and H. B. Lawson, 1982)

**What it is.** R. Harvey and H. B. Lawson, Jr., "Calibrated geometries", Acta Math. 148 (1982) 47 (111 pages):
calibrations, special Lagrangian, associative, coassociative and Cayley geometries.

**Relevance.** Background on octonionic geometry; not used.

**Notation.** $\varphi$ (a calibration), $G(p,\mathbb R^n)$ (Grassmannians), $\xi$ (oriented planes), $M$ (a
submanifold, and a mass of currents), the associative three-form $\phi$, the coassociative four-form $\psi$, the
Cayley form $\Phi$.

**Collisions.** $\varphi$ with the homomorphism $\varphi$ of I29; $\psi$ (a form) with spinors; $\Phi$ as above; $M$
with masses.

**Remedy.** Not used; if mentioned, the label HL is attached ($\varphi_{\rm HL}$, $\psi_{\rm HL}$, $\Phi_{\rm HL}$).

## 6.15 I23: Vector cross products.pdf (R. B. Brown and A. Gray, 1967)

**What it is.** R. B. Brown and A. Gray, "Vector cross products", Comment. Math. Helv. 42 (1967) 222: the
classification of multilinear vector cross products over fields of characteristic different from two.

**Relevance.** Background (cross products in dimensions 3 and 7 come from the quaternions and octonions); not
used.

**Notation.** $V$ (a vector space of dimension $n$), $(\ ,\ )$ (a nondegenerate symmetric bilinear form),
$X(a_1,\dots,a_r)$ (an $r$-fold cross product).

**Collisions.** $V$ with the potential $V_{\rm ds}$ and with the space of values of I29; $X$ with the placeholder
matrices of I29; $r$ with the spin label of I29.

**Remedy.** Not used; if mentioned, the cross product is $X_{\rm BG}$ and the space $V_{\rm BG}$.

## 6.16 I1: 4+4.nb

**What it is.** A Wolfram notebook on the real $16\times16$ Dirac matrices of $\mathrm O(4,4)$ and the split
octonions: Pauli-type matrices, metrics of signature $(4,4)$ and $(2,2)$, a sixteen-component spinor, spinor bases,
real projections.

**Relevance.** Background on the eight-dimensional spinor algebra; not used.

**Notation.** `τ[i]` (sixteen-by-sixteen Dirac matrices $\tau_i$, $i=0,\dots,7$); `η4488` ($\eta$ of signature
$(4,4)$); `η2244` ($\mathrm{diag}(-1,1,-1,1)$); `σ22` (Pauli-type matrices with a factor $i$ on $\sigma_2$); `σ` (an
$8\times8$ matrix); `Ψ16`, `Φ16` (sixteen-component columns); `unit`; `g` with indices $AB$.

**Collisions.** $\tau$ with the isospin Pauli matrices $\tau_\iota$ of I29; $\eta$ with the Minkowski metric;
$\sigma$ with the Pauli matrices; $\Psi$ with the isodoublet $\hat\Psi$ of I29; $\Phi$ with a state.

**Remedy.** Not used; if mentioned, these objects carry the label 44 ($\tau^{44}_i$, $\eta^{44}$, $\Psi^{44}$).

## 6.17 I3, I9, I11, I12, I13, I15, I30, I31: the notebooks on eight-dimensional Einstein-Lovelock gravity

**What they are.** I3 (*7+1.nb*), I9 (*Dirac_Einstein-Lovelock_4+4_Nash.nb*), I11 (*Einstein-Lovelock-4+4-Nash.nb*),
I12 (*Einstein-Lovelock-7+1-Nash.nb*), I13 (*Einstein-Lovelock-Eternal.nb*), I15 (*Generalized _Kronecker_Delta_4+4.nb*),
I30 (*det-g.nb*) and I31 (*field_equations.nb*) are Wolfram notebooks (some using the tensor package xAct) on
eight-dimensional gravity of Einstein-Lovelock type, with metrics of signature $(4,4)$ or $(7,1)$: the Lovelock
tensors of first, second and third order built with the generalized Kronecker delta, Einstein and Ricci tensors,
vacuum field equations with a cosmological term, octonions and a Clifford algebra in $7+1$ dimensions (I3), and the
determinant of trial metrics (I30, I15).

**Relevance.** Background on the author's eight-dimensional gravity; the project works in four dimensions with
Einstein's equations, as task item [7] asks, and uses none of these results.

**Notation.** `g44`, `g71`, `gg44` (metrics); `CD` (covariant derivative); `Lovelock1`, `Lovelock2`, `Lovelock3`;
`kδ` (generalized Kronecker delta); `Λ` (cosmological constant); `w1`, `w2` (Lovelock couplings); `H` (an expansion
rate); `β1`, `β2`, `β3` (metric parameters); `x0`, ..., `x7` (coordinates); `la` (a function); `epsilong` (the
Levi-Civita tensor of the metric).

**Collisions.** $\Lambda$ with the cutoff; $H$ with the Hamiltonian $\hat H$ of I29; $w$ with the equation-of-state
ratio; $\delta$ with the Kronecker symbol (the generalized delta has several index pairs).

**Remedy.** Not used; the project writes the cosmological constant $\Lambda_{\rm cc}$ and the Hubble rate
$H_{\rm Hub}$; if a Lovelock coupling is mentioned it is $w^{\rm Lov}_n$.

## 6.18 I21, I24, I25: the notebooks on the wave function of the universe

**What they are.** I21 (*Pair_Creation_of_Universes_WaveFunctionOfUniverse-4+4-Einstein-Lovelock-Nash.nb*), I24
(*WaveFunctionUniverse-4+4-Einstein-Lovelock-Nash.nb*) and I25 (*WaveFunctionUniverse-4+4-Einstein-Lovelock.nb*) are
large Wolfram notebooks on a wave function of the universe for eight-dimensional Einstein-Lovelock gravity with a
Dirac field: a sixteen-component spinor depending on two coordinates, a metric `g4488`, a nine-dimensional metric
`η99`, frames $E_\alpha{}^A$, constraints on the variables, substitutions.

**Relevance.** Background (quantum cosmology in eight dimensions); not used.

**Notation.** `Ψ16` (a spinor of sixteen functions of `x0` and `x4`); `η99` ($\mathrm{diag}(1,1,1,1,-1,-1,-1,-1,1)$);
`Z`, `nZ`; `H`, `Q`, `a4`, `A4` (functions and constants of the metric ansatz); frames $E_\alpha{}^A$; heavy use of
$\omega$, $\mu$, $\alpha$, $\sigma$, $\tau$, $\Gamma$ in the cells.

**Collisions.** $\omega$ with the spin-connection components; $\mu$ (as a name) with the index; $\Gamma$ with the
connections; $E$ with the vierbein $E_a{}^\mu$ of the project (different dimension); $Z$ with the zeugon (the project
writes the zeugon $\mathcal Z_\mu$, calligraphic, never $Z$); $H$ as above.

**Remedy.** Not used; if mentioned, its objects carry the label 4488.

## 6.19 I6: Bessel product.nb

**What it is.** A Wolfram notebook on products of Bessel functions and continued-fraction approximations for a
mode equation with an order $\nu=6i\sqrt{m_8(1+m_8)}$.

**Relevance.** Background; not used.

**Notation.** `ν` (order of a Bessel function), `m8` (a mass parameter), `h[t, m8]` (a mode function), `k`, `w`.

**Collisions.** $\nu$ with the index; $m$ with masses; $k$ with the space index; $w$ with the equation-of-state ratio.

**Remedy.** Not used; if mentioned, the order is $\nu_{\rm Bes}$.

## 6.20 I10: Dirac_Nash_Identity.nb

**What it is.** A Wolfram notebook that checks identities of the real Dirac algebra in six dimensions (the
$\gamma_{AB}$ of I4 and I19): four-component functions of six variables, complex spinors `psi1`, `psi2`,
Levi-Civita arrays `ϵ3`, `ϵ4`, a matrix `σ8 = γ64`.

**Relevance.** Background; not used.

**Notation.** `Ψ4`, `psi1`, `psi2`, `ϵ3`, `ϵ4`, `σ22`, `η2244`, `γ45`, `γ56`, `γ64`, `ξ`, `m`, `η44`.

**Collisions.** $\psi$, $\epsilon$, $\sigma$, $\eta$, $\gamma$, $\xi$ with the registry.

**Remedy.** Not used; if mentioned, its objects carry the label DNI.

## 6.21 I36: An Automatic Invisible Axion In The SUSY Preon Model.pdf (Babu, Choi, Pati and Zhang, 1994)

**What it is.** The preprint arXiv:hep-ph/9405372 of K. S. Babu, K. Choi, J. C. Pati and X. Zhang, published as
Phys. Lett. B 333 (1994) 364, 16 pages. Its text layer uses a font whose letters are permuted; the text was read
after undoing the permutation letter by letter, and its numbers were taken from the page images and the journal
record, because the digits of the text layer are permuted as well. The author placed it in the folder on
2026-12-08 with the instruction to read it in place of J. E. Kim, Phys. Rev. D 31 (1985) 1733, whose full text is not
freely available.

**Relevance.** Task item 9 (comparison). The paper obtains an invisible axion as a Goldstone boson of condensates of
a confining supersymmetric "metacolor" force in a preon model, and describes Kim's composite axion as a construction
with new fermions and a new "axicolor" force [R:LIT-BCPZ1994]. Stage 6 compares the project with it; no result of
it is used in the model.

**Notation.** $\Lambda_M$ (the scale of the metacolor force), $M_{Pl}$ (Planck mass), $Q_V$, $Q_\pm$, $Q'_V$, $Q_H$
(charges of global $\mathrm U(1)$ symmetries), $a_+$, $a_-$, $a_V$ (the axion, "chion" and "vion" Goldstone bosons),
$\phi$, $\psi$ (scalar and fermion components of the preon superfields), $\lambda$ (the metagaugino), $\alpha_M$,
$\alpha_2$, $\alpha_3$ (gauge couplings), $G$, $\tilde G$ and $W$, $\tilde W$ (gluon and $W$-boson field strengths and
their duals), $N$ (the number of metacolors), $\sigma$ (a metacolor index), $\chi$ (fermions of composite matter
superfields).

**Collisions.** $\Lambda_M$ with the cutoff $\Lambda_{\rm UV}$ and the other scales of Section 7; $\lambda$ (a
gaugino) with the zeugon coupling $\lambda_\zeta$ of the project; $a_+$ with the axion field $a_{\rm ax}$ and the scale
factor $a$; $\phi$, $\psi$ with the phases and fields of the project; $\sigma$ with the Pauli matrices; $\chi$ with
the two-component spinor of I29; $W$ (a field strength) with the $W$ bosons of the Standard Model; $N$ with the
number of components.

**Remedy.** Any symbol of I36 that a document of the project needs carries the label BCPZ ($\Lambda_{M,\rm BCPZ}$,
$a_{+,\rm BCPZ}$); the project symbols keep their meanings.

# 7. The collision table

Every glyph that has more than one meaning among the inputs and the project, with the project's resolution. The
first column is the bare glyph; the last column says what the project writes.

| glyph | meanings in the inputs | in the project |
|:--|:--|:--|
| $\kappa$ | index (I29); Einstein coupling (I14) | $\kappa_{\rm 4f}$ four-fermion coupling, $\kappa_{\rm E}=8\pi G_{\rm N}$; bare $\kappa$ only as the short form of Section 5.9 |
| $\lambda$ | index (I29); quartic coupling (I16, I17, I27) | $\lambda_\zeta$ zeugon coupling; bare $\lambda$ only as the short form of Section 5.9 |
| $\Lambda$ | Lorentz matrix (I14); cosmological constant (I11 to I13, I22, I31); scales (I18, I26 to I28); cutoff (I34); gauge function $\Lambda_{\rm g}$ (I29) | never bare: $\Lambda_{\rm UV}$, $\Lambda_{\rm cc}$, $\Lambda_{\rm QCD}$; a Lorentz matrix is $\mathsf L$ |
| $\Sigma$ | spin matrices (I29); generators of another normalization (I5) | $\Sigma^{\mu\nu}$ only as in I29; the pair amplitude is $\Delta_{\rm pair}$; $\Sigma(p)$ only as the short form of Section 5.9, in a document without $\Sigma^{\mu\nu}$ |
| $\Delta$ | two-point function $\Delta_+$ and change $\Delta_{\rm N}$ (I29); a gap (I34) | $\Delta_{\rm pair}$, $\Delta_{\rm HS}$; bare $\Delta$ only as the short form of Section 5.9 |
| $\theta$ | angle of rotation (I29); vacuum angle (I16, I17, I26 to I28) | $\theta$ as in I29, or the shifted variable $\tfrac\pi2-\theta_{\rm ax}$ of Section 5.9 in a document without the angle of rotation; $\theta_{\rm ax}$ axion phase; $\bar\theta_{\rm QCD}$ |
| $G$ | Lie group (I29); Newton's constant (I22); metric (I20); coordinate transformation (I14) | $G_{\rm 4f}$, $G_{\rm N}$; coordinate transformation $\mathsf G$; Lie group $G$ as in I29; the eaten phase $G_{\rm eat}$ of the dark-matter document (Section 5.9) |
| $F$ | field strength (I29); decay constant (I26) | $F_{\mu\nu}$ only as a generic vector field strength (I29); $F^{\rm em}_{\mu\nu}$; $F_{\rm PS}$; bare $F$ only as the short form of Section 5.9 |
| $f$ | test function (I29); coupling (I14); decay constant (I26) | $f_{\rm ax}$; Lord's $f$ is $g_{\rm gr}$ |
| $g$ | group element (I29); coupling and metric (I14) | $g_{\mu\nu}$ metric; $g_{\rm gr}$, $g_\zeta$ couplings; $\mathbf g$ unit bi-quaternion |
| $C$ | charge conjugation (I14, I29); connection $C_{ba}{}^e$, Weyl tensor (I14); Clifford algebra $C_n$ (I2, I20) | $C_{\rm LL}$ (Lord's charge-conjugation matrix is the project's, Section 5.6); $\Xi_{ba}{}^e$; $W_{\mu\nu\rho\sigma}$; $\mathrm{Cl}_n$ |
| $\Gamma$ | spinor connection and affine connection (I14) | $\Omega^{\rm sp}_a$; $\Gamma^\rho{}_{\mu\nu}$; in a document without these, $\Gamma$ is a Dirac matrix or a width (Section 5.9) |
| $T$ | torsion and energy-momentum tensor (I14); transpose (I29) | $\mathbb T_{\mu\nu}{}^\rho$ torsion; $T^{\mu\nu}$; $X^{\mathsf T}$; the temperature $T$ only in a document without $T^{\mu\nu}$ (Section 5.9) |
| $S$ | $\mathrm{SL}(4,\mathbb C)$ and $\mathrm{SL}(2,\mathbb C)$ matrices (I14); exponential (I19); spinor matrix $\mathsf S_{\rm LL}$ and action $\mathcal S$ (I29) | $\mathsf S^{\rm Lo}$, $\mathsf S(x)$, $\mathsf S_{\rm LL}$, $\mathcal S$; the Sommerfeld factor $S_{\rm Som}$ of the dark-matter document (Section 5.9) |
| $A$ | vector field (I29); electromagnetic potential and spin-2 tensors (I14) | $A^{\rm em}_\mu$; $A^{\rm BW}$; the zeugon is $\mathcal Z_\mu$ |
| $a$ | matrix label (I29); Lord's $a_{abc}$ and $a_a{}^\rho$ (I14); axion (I26 to I28) | $a$ as a label; $\omega_{abc}$; $a^{\rm BW}{}_a{}^\rho$; $a_{\rm ax}$; $a_{\rm sf}$; bare $a$ only as the scale factor of the dark-matter document; the angle of the PQ rotation is $\beta_{\rm PQ}$ in every document (Section 5.9) |
| $h$ | group element (I29); vierbein and its determinant (I14); index (I19) | $E_a{}^\mu$, $\det E$ |
| $\epsilon$ | parameter $\epsilon_{\rm N}$ (I29); $2\times2$ matrix and small parameter (I14); bilinear form (I19) | $\epsilon_{\mu\nu\rho\sigma}$ Levi-Civita, always with four indices; $\mathsf E_{\rm LL}$; with a label and no index, $\epsilon_{\rm mix}$ and the eigenvalues $\varepsilon_c$, $\varepsilon_m$ (Sections 5.4 and 5.9); the polarization vectors $\varepsilon_1$, $\varepsilon_2$ of the dark-matter document, as $\varepsilon^\mu$ of I29 |
| $\gamma$ | Dirac matrices of several bases and normalizations (I4, I5, I14, I19, I29) | $\gamma^\mu_{\rm LL}$ only; another basis carries a label |
| $\gamma_0$ | unit matrix (I4, I5, I19); time Dirac matrix (I29) | $1_4$ and $\gamma^0_{\rm LL}$ |
| $\gamma^5$ | chirality matrix with Lord's sign (I14) and others (I5, I18) | $\gamma^{\rm ch}_{\rm LL}$ |
| $\sigma$ | Pauli matrices (I29); $8\times8$ matrices (I1, I22); a field (I34) | Pauli matrices ($\sigma_2$, $\sigma^\mu$) and the Dirac commutator $\sigma_{\mu\nu}$; as a label, $m_\sigma$, $\Gamma_\sigma$, $\Gamma_{\sigma,\rm ax}$, $\Gamma_{\sigma,\zeta}$ and $\alpha_\sigma$ (Section 5.9) and the cross-sections $\sigma_{\rm ann}$, $\langle\sigma_{\rm ann}v_{\rm rel}\rangle$, $\sigma_T$, $\sigma_{\zeta\zeta}$, $\sigma_{\rm conv}$ of the dark-matter document; the amplitude modes themselves are $s_{\rm amp}$ and $s_{\rm rel}$ |
| $\tau$ | isospin Pauli matrices (I29); $16\times16$ Dirac matrices (I1) | $\tau_\iota$ as in I29 |
| $\eta$ | Minkowski metric (I29); metrics of other signatures (I1, I21, I24, I25); a meson (I26, I27) | $\eta_{\mu\nu}$ only; $\eta_{\rm meson}$ |
| $\omega$ | phases $\omega_{\rm P}$, $\omega_{\rm T}$, $\omega_{\rm C}$ (I29); parameters (I19); notebook variables (I21, I24, I25) | $\omega_{abc}$ spin-connection components (three Latin indices); in documents without them, $\omega_{pk}$ and the mode frequency $\omega_{\mathbf k}$ (Section 5.9) |
| $\Omega$ | (not a symbol of I29) | $\Omega^{\rm sp}_a$; $\Omega_{\rm dm}$, $\Omega_{\rm de}$ (written $\Omega_c$, $\Omega_{\rm DE}$ in the dark-matter document, with $\Omega_{\rm m}$, $\Omega_{\rm r}$); $\Omega_k=k^2+\Delta^2$ in the condensation document; the relic densities $\Omega$ and $\Omega_\zeta$ of the dark-matter document (Section 5.9) |
| $\Phi$ | state (I29); Peccei-Quinn scalar (I26 to I28); Cayley form (I7, I8); column (I1) | $\Phi$ as in I29; $\Phi_{\rm PQ}$ for other models; the pair operator $\Phi$ of the condensation document and the pair fields $\Phi_{\rm L}$, $\Phi_{\rm R}$ of the dark-matter document (Section 5.9) |
| $\phi$, $\varphi$ | scalar field and homomorphism (I29); forms (I7, I8) | as in I29; $\varphi_{\rm mix}$ |
| $\psi$, $\Psi$ | Dirac spinor and isodoublet (I29); forms (I8); spinors of other files | generic Dirac spinor $\psi$ (I29); the dark spinor is $\mho$; the field $\Psi_{\rm qp}$ of the quasi-particles of the dark-matter document (Section 5.9) |
| $\chi$ | two-component spinor (I29); operators (I4); a boson (I18) | as in I29; $\chi_{\rm Xue}$ |
| $\zeta$ | antiparticle spin states (I29); label of the dark gauge group (project) | a label, and in the dark-matter document the name of the zeugon in the names of reactions (Section 5.9), never a field; antiparticle spin states $\check\chi^s$ |
| $\nu$ | index; neutrino (I18, I26, I35); integer (I2); Bessel order (I6) | index only; $\nu_{\rm SM}$, $\nu_{\rm R}$; $n_{\rm sp}$; $\nu_{\rm Bes}$ |
| $u$ | Dirac spinors $u^s(\mathsf k)$ (I29); variables (I4, I5); unit spinor (I22); octonion (I7) | as in I29; labels for the others |
| $m$ | mass (I29); generators $m_{ab}$ (I4); light-like vector (I5); weights (I20) | $m_\mho$, $m_{\rm ax}$, $m_{\rm amp}$ (written $m_\sigma$ in the documents); the bare masses $m_{\mho1}$, $m_{\mho2}$ of unequal species; the dynamical masses $m_1$, $m_2$; $M_\zeta$; the mass $m_{\rm rel}$ and the reduced mass $m_{\rm red}$ of the dark-matter document (Section 5.9) |
| $H$ | Hamiltonian $\hat H$ (I29); expansion rate (I3, I9, I11, I12, I21, I24, I25, I31) | $\hat H$; $H_{\rm Hub}$ (written $H$, $H_0$ in the dark-matter document, Section 5.9) |
| $w$ | Lovelock couplings (I31); mode parameter (I6) | $w$ equation-of-state ratio; $w^{\rm Lov}_n$; the weight $w(k)$ of the condensation document, always with its argument (Section 5.9) |
| $E$ | energy $E_{\vec{\mathsf k}}$ and matrix $\mathsf E_{\rm LL}$ (I29); frames (I21, I24, I25); vectors (I5) | $E_{\vec{\mathsf k}}$, $\mathsf E_{\rm LL}$; vierbein $E_a{}^\mu$ (two indices, one Greek and one Latin); the axion energy $E_{\rm ax}$ and the free-gas energy $E$ of the dark-matter document (Section 5.9) |
| $V$ | space of values (I29); vector space (I23) | $V_{\rm ds}$, $V^{\rm CJT}_{\rm eff}$, $V^{\rm HS}_{\rm eff}$, $V^{\rm KS}_{\rm eff}$; $V$ as in I29; the axion potential $V(\psi)$ and the condensation energy $V_{\rm min}$ of the dark-matter document, whose Yukawa potential is $U(r)$ (Section 5.9) |
| $X$, $Y$ | placeholders (I29); commutator coefficients (I14); cross product (I23) | placeholders as in I29; $\Upsilon_{ab}{}^c$, $\tilde\Upsilon_{\mu\nu}{}^\rho$; $X_{\rm BG}$; the yields $Y$, $Y_{\rm qp}$, $Y_\zeta$ of the dark-matter document (Section 5.9) |
| $Z$ | placeholder (I29); notebook variables (I21, I24, I25); the Standard Model $Z$ boson | the zeugon is $\mathcal Z_\mu$; the Standard Model boson is $Z^0_{\rm SM}$ |
| $\xi$ | (not a symbol of the inputs that the project uses) | gauge parameter $\xi$ of the condensation document; temperature ratio $\xi_h$ of the dark-matter document (Section 5.9) |
| $\mho$ | (in none of the inputs: the survey counts no occurrence in any of the 35 files) | the dark spinor only |

# 8. Promulgation and enforcement

1. **Use.** Every document, program comment, figure label and the manuscript of the project use only the symbols of
   Section 5, with the meanings given there. Each document defines, in its own text, every symbol it uses.
2. **Glyph rules.** The bare glyph $\Lambda$ is never written in a document or a figure of the project (the cutoff is
   always $\Lambda_{\rm UV}$); the bare glyphs $\kappa$ and $\lambda$ are written only as the short forms of Section
   5.9; $\Sigma$ is written only for the spin matrices of I29 or as the short form $\Sigma(p)$; $\Delta$ only with a
   label or as the short form of Section 5.9; $\mho$ only for the dark spinor; the zeugon is always $\mathcal Z$
   (calligraphic).
3. **Programs.** The programs keep their ASCII names; Section 5.8 translates them, and the header comment of each
   program repeats the translation of the names it uses (the relic programs of revision 6 in a block NAMES).
4. **The Lord document** uses the dictionary of Section 5.6 and writes Lord's equation number beside each re-derived
   equation.
5. **Review.** The independent reviewer of each document is given the registry of Section 5 and asked to report any
   symbol used with a meaning that differs from the registry.

# 9. Decisions and their reasons

* **The dark spinor is written $\mho$.** The task asks for a unique symbol. The survey counts no occurrence of $\mho$
  in any of the thirty-six inputs (Section 7), and the glyph is not the name of any particle or field of the
  Standard Model. The Greek capital $\Upsilon$ was rejected because it names a family of mesons of the Standard Model.
* **Decorated names instead of new alphabets.** A label such as 4f, UV or cc keeps the familiar letter (so that a
  student recognizes a coupling, a cutoff or a cosmological constant) and makes the name unique.
* **The project keeps the conventions of I29.** I29 already fixes M31, the chiral Dirac basis and the pairing matrix
  $\mathsf{Sing}$; changing them would create new collisions.
* **Lord's symbols are translated, not kept.** Lord's paper uses $g$, $C$, $A$, $\Gamma$, $T$ for two or three objects
  each; a faithful re-derivation needs one symbol per object.
* **Background files are not used.** Twenty-three inputs (I1 to I13, I15, I19 to I25, I30, I31) are papers and
  notebooks on other subjects (higher-dimensional gravity, octonions, real Dirac algebras, the author's earlier
  spinor equations); their notation is recorded here so that no collision can enter the project, but no result of
  theirs is used.
* **Printouts of generated text are not sources.** I16, I17, I26, I27, I28 and the descriptions in I18 are printouts
  of generated answers; the project takes no result from them; the seven references named in I18 and I35 are
  compared from the published papers themselves (entry 2 from the paper that its journal reference identifies,
  entry 7 from its published abstract, from I36 and from a published review, because its full text is not freely
  available).
* **Revision 3 of the documents of Stages 2 to 4.** The second independent audit found glyphs with two meanings
  inside one document: $\mu$ (index, eigenvalue and measure), $s$ (a function, a sum of squared masses and a
  critical factor), $a$ (PQ angle and an auxiliary quantity), and $P$, $L$, $A$ (labels and local quantities). The
  documents now write $\varepsilon_c$, $\varepsilon_m$, $\int_k$, $r_c$, $\tau_m$, $\delta_m$, $\omega_{pk}$,
  $\mathcal P$, $\mathcal W$ and $\Omega_k$ (Sections 5.4 and 5.9). The audit also found that the word *gap* and the
  name *axion angle* meant different things in different documents. The project now calls the off-diagonal
  self-energy the *pair amplitude* ($\Delta_{\rm pair}$) and keeps *gap* for the least excitation energy. It calls
  $\theta_{\rm ax}$ the *axion phase* and $\theta=\tfrac\pi2-\theta_{\rm ax}$ the *shifted variable*. Figure labels
  follow the same rules; in particular the cutoff is written $\Lambda_{\rm UV}$ in every figure.
* **Revision 4 of the dark-matter and dark-energy document.** The third independent audit listed glyphs that mean
  different things in different documents ($\xi$, $v$, $E$, $C$, $M$, $s$, $w$, $a$, $x$, $R$, $\sigma$, $\Gamma$)
  and glyphs with two meanings in the symbol table of the dark-matter document ($\Gamma$, $\sigma$, $x$, $R$, $s$).
  The dark-matter document now writes the temperature ratio $\xi_h$, the relative velocity $v_{\rm rel}$, the
  annihilation cross-section $\sigma_{\rm ann}$, the axion field $a_{\rm ax}$ (bare $a$ is the scale factor), the
  axion energy $E_{\rm ax}$, the Yukawa potential $U(r)$, the angle of the Peccei-Quinn rotation $\beta_{\rm PQ}$, the
  species label $j$, the CJT pair amplitude $\Sigma(k_E)$, the field of the amplitude mode $s_{\rm amp}$, the
  canonically normalized pair field $\Phi_{\rm pair}$ (replaced in revision 6 by $\Phi_{\rm L}$ and $\Phi_{\rm R}$), the chirality matrix $\gamma^{\rm ch}$ and the step
  temperatures $T_{\rm step}$; it names the Pontryagin density of gravity in words, so that $R$ is only the Born
  ratio there, and it writes the derivative of the axion potential as $dV/da_{\rm ax}$, so that a prime means only
  $d/d\tau$. Each remaining meaning that differs between documents has a row in Section 5.9.
* **Revision 4 of the model and condensation documents.** The same audit found glyphs with several meanings in the
  model document: $c$ (a charge and a channel label), $X$ (a channel, a global group and an operator), $x$ and $y$
  (operators of the Fierz identities, while $x$ is the space-time point elsewhere), $E$ (the matrix $i\sigma_2$, while
  the dark-matter document has the axion energy $E_{\rm ax}$), and the angles $a$, $b$, $\beta_3$ of the four phase
  groups. The model document now writes the charge $q$, the operators $\mathcal O_1$, $\mathcal O_2$, $\mathcal O$,
  the matrix $\mathsf E$ and the angles $\beta_{\rm PQ}$, $\beta_{\rm A3}$, $\beta_{\rm D3}$; the condensation document
  also writes the angle of the PQ rotation $\beta_{\rm PQ}$, so that this angle has one name in all three documents.
  The audit also showed that the two documents had called the pair amplitude and the gap equal for the
  momentum-dependent CJT pair amplitude; both now say that the two are equal only for a constant pair amplitude at
  $m_\mho=0$, and that the word gap in *gap equation* and *constant-gap method* refers to the pair amplitude by
  convention. The new symbols of revision 4 ($\mathbb Z_2$, $\beta$, $\Gamma_{\rm pair}$, $U$, $K^\mu_{\rm CS}$,
  $d_{\rm PS}$, $K_*$, $\alpha_c$, $W(u)$) have rows in Sections 5.2 and 5.9.
* **The document on Lord's paper (Stage 5).** The dictionary of Section 5.6 is now the one computed in that
  document: Lord's chirality matrix is minus the project's, his charge-conjugation matrix is the project's $C_{\rm LL}$,
  his components $a_{abc}$ of the spinor connection are $\tfrac12\omega_{abc}$, and his Ricci tensor is minus that of
  Landau and Lifshitz, so his curvature carries the label Lo. While the document was written, the draft used $f$ and
  $X_{\mu\nu}$ for a general antisymmetric tensor, $f_{\mu\nu\alpha\beta}$ for the components of the curvature of the
  spinor connection, $p,q,r,s$ for the entries of a $2\times2$ matrix, $c^\mu$ for a translation, a bare $M$ and
  $\lambda_{\mu\nu}$; they are now $Q_{\mu\nu}$, $F_{\mu\nu\alpha\beta}$, $X_{11},\dots,X_{22}$, $\Delta^\mu$,
  $M_{\tilde{\mathbf g}}$ and $\theta_{\mu\nu}$. Its other local symbols have rows in Section 5.10.
* **Revision 5.1 of the model and dark-matter documents.** Revision 5, written after the comparison with the seven
  papers, gave the bare masses of the two species, when they are allowed to differ, the glyphs $m_1$ and $m_2$. The
  condensation document and this registry (Section 5.4) already used these glyphs for the dynamical Dirac masses of
  the two species, which are functions of the momentum. The same glyph would then have meant a parameter of the
  Lagrangian in two documents and a solution of a gap equation in the third. Revision 5.1 writes the bare masses
  $m_{\mho1}$ and $m_{\mho2}$, so that the label $\mho$ marks a bare mass, as in $m_\mho$, and $m_1$, $m_2$ keep their
  one meaning. The claims ledger (SP-MASSTERM, SP-MASSPROD) and the text of the checks SP02b, SP08a, SP08b, SW02b,
  SW08a and SW08b were changed in the same way (the programs write m_mho1, m_mho2).
* **Revision 5.1: the comparison document and the corrections of Stages 2 to 4.** The comparison with the seven
  papers (Stage 6) introduced local symbols, which Section 5.9 now lists: $\theta_+$, $c$, $v$, $j$, $u$, $b$, the
  scale $\mu$, $e$, $\sigma^{\mu\nu}$, $Q_{\rm K}$, $q_{\rm K}$ and $N$. Three of them collide with registry symbols and
  are resolved there: $\sigma^{\mu\nu}$ (the four-component commutator against the two-component $\sigma^{\mu\nu}$ of
  the document on Lord's paper), $e$ (the base of the natural logarithm against the frame index) and the scale $\mu$
  (against the index). A fourth collision was removed instead of resolved: the first draft wrote the coupling and the
  scale of naive dimensional analysis $g_*$ and $\Lambda_*$, and $g_*$ is the number of relativistic degrees of
  freedom of the dark-matter document; the published comparison document writes $g_{\rm NDA}$ and $\Lambda_{\rm NDA}$.
  The corrections of revision 5.1 in Stages 2 to 4 added $\sigma^{\mu\nu}$ to the symbol tables of the model and
  dark-matter documents and $e$ to that of the model document, and the definitions *normal and pairing components* to
  the condensation and dark-matter documents.
* **Revision 6 of the dark-matter document.** Revision 6 computed the relic density of the zeugons in a new Section 7,
  with an effective theory of both pair fields, both amplitude modes, the quasi-particles, the axion and the zeugon.
  It introduced the symbols $s_{\rm rel}$, $m_{\rm rel}$, $\Gamma_{\sigma,\rm ax}$, $\Gamma_{\sigma,\zeta}$, $k_{\rm cm}$,
  $\Phi_{\rm L}$, $\Phi_{\rm R}$, $G_{\rm eat}$, $\Psi_{\rm qp}$, $y_{\rm qp}$, $\hat s$, $\hat t$, $\hat u$,
  $\varepsilon_1$, $\varepsilon_2$, $\mathcal M_{\zeta\zeta}$, $r_\zeta$, $\sigma_{\zeta\zeta}$, $\sigma_{\rm conv}$,
  $\mathcal J$, $Y_{\rm qp}$, $Y_\zeta$ and their equilibrium values, $\Omega_\zeta$, $\alpha_\sigma$, $b_{\rm Som}$,
  $m_{\rm red}$, $S_{\rm Som}$ and $K_1$, and the use of $\zeta$ as the name of the zeugon in reactions; each has a row
  in Section 5.4 or 5.9. Three features of this notation keep each symbol to one meaning. The Mandelstam variables
  carry a hat; without it, $s$ and $t$ would collide with the entropy density and the time of that document. The
  amplitude mode that is odd under charge conjugation is written $s_{\rm rel}$, while the relic programs call it `chi`;
  the glyph $\chi$ would collide with the two-component spinor of I29 and with the chi-square $\chi^2$ of the same
  document. The one pair field $\Phi_{\rm pair}$ of revision 4 became two
  fields, $\Phi_{\rm L}$ and $\Phi_{\rm R}$, labelled by chirality. One collision was found and removed before the
  revision was committed: the draft used $\mho_{j\rm L}$ for the four-component left-handed part in Section 4 and for
  a two-component part in Section 7; Section 7 now uses the four-component part and says that, in the chiral
  representation, it keeps only its upper two components. The relic programs write the covariant derivative with the
  opposite sign of the gauge field, so their zeugon, axion and eaten phase were the negatives of the document's; their
  blocks NAMES and Section 5.8 record this.
* **Revision 7 of the dark-matter document: one sign of the axion phase.** The fourth audit found that the symbol
  $a_{\rm ax}$ had two signs: the model document and Section 5.5 write $a_{\rm ax}=f_{\rm ax}\theta_{\rm ax}$, with
  $\theta_{\rm ax}$ half the phase of the left-handed pair field minus half that of the right-handed one, while the
  dark-matter document wrote $a_{\rm ax}=F\psi$ with $\psi=-\theta_{\rm ax}$, and its formulas of Section 7 used the
  opposite sign also for the eaten phase $G_{\rm eat}$, which it defined as $F$ times the common phase. Two meanings of
  one symbol break the rule of one meaning, even when no result depends on the sign (the axion potential is even). Revision 7
  adopts the sign of the model document everywhere: $\psi=\theta_{\rm ax}=\tfrac\pi2-\theta$,
  $\Phi_{\rm L}\propto e^{+ia_{\rm ax}/F}$, $\Phi_{\rm R}\propto e^{-ia_{\rm ax}/F}$, the mass term
  $e^{+i(G_{\rm eat}+a_{\rm ax})\gamma^{\rm ch}/F}$, the couplings $+(2M_\zeta/F)s_{\rm rel}\mathcal Z_\mu\partial^\mu a_{\rm ax}$
  and $-iy_{\rm qp}a_{\rm ax}\bar\Psi_{\rm qp}\gamma^{\rm ch}\Psi_{\rm qp}$, and the factor $+i$ per longitudinal zeugon in the
  Ward identity. The relic programs did not change: with this sign their axion and eaten phase are those of the
  document, and only their zeugon field is the negative of the document's (Section 5.8). The dark-matter programs now
  write the axion potential with $\theta=\tfrac\pi2-\psi$; the potential is even in $\psi$, and their checks give the
  same results.
* **Revision 6 of the model and condensation documents, and revision 7.1 of the dark-matter document: one meaning
  in each document, and marks where the documents differ.** The fourth audit found that $\Delta$ had two meanings in
  the model document and three in the condensation document (the constant pair amplitude of HS and KS, the
  auxiliary field of the Hubbard-Stratonovich identity, and the pair field of the effective description), and that
  $J^P$ (spin and parity) and $J$ ($O(4)$ spin) were distinct quantities written with one letter. Revision 6 gives
  $\Delta$ one meaning in both documents, the pair field, which is constant in the vacua of HS and KS, where its value
  is the pair amplitude of these methods; and it writes spin and parity as $0^+$ and $0^-$, without a letter, so that
  $J$ is only the $O(4)$ spin. It also gives the projected coupling $K$ one name, where the condensation document
  wrote total coupling in two places. The audit also found ten letters that mean one thing in the model or
  condensation document and another in the dark-matter document ($C$, $p$, $\rho$, $s$, $w$, $M$, $t$, $U$, $J$,
  $\Gamma$), and the short forms $\kappa$, $\lambda$ of $\kappa_{\rm 4f}$, $\lambda_\zeta$. Each letter keeps one meaning
  within each document, as Section 5.9 records, so no symbol was renamed; instead revision 7.1 of the dark-matter
  document marks each of these letters in its symbol table with the meaning it does not have there, without
  referring the reader to another document, and the symbol table of the condensation document gives the labelled
  forms $\kappa_{\rm 4f}$ and $\lambda_\zeta$.
* **Revision 8 of the dark-matter document: the computed annihilation of the quasi-particles.** Revisions 4 to 7
  estimated the annihilation cross-section of the quasi-particles as $\pi\alpha_{\rm eff}^2/M^2$ with
  $\alpha_{\rm eff}=2\alpha_\zeta$, and the strength of the Yukawa potential between two quasi-particles as
  $\alpha_{\rm eff}$. Revision 8 computes the annihilation at tree level in the effective theory of the condensed phase,
  adds the zeugons that it makes to the Boltzmann equations, and takes the Yukawa potential from the vector charges.
  It introduced the symbols $q_{\rm V}$, $q_{\rm A}$, $\alpha_{\rm V}$, $c_{\rm ann}$, $b_{\zeta\zeta}$,
  $\mathcal Q_{\zeta\zeta}$, $\mathcal Q_{\zeta a}$ and $\Gamma_{\rm rel}$, and the bare $\sigma_{\rm ann}$ beside its
  thermal average; each has a row in Section 5.9, and the program names `QV`, `QA`, `qv`, `qa`, `qvs`, `qas`,
  `c_ann`, `b_zz`, `bZZ`, `bz` and `alpha_v` have rows in Section 5.8. Three choices keep each symbol to one meaning.
  The charges are written in lower case, as the charges $q_{\rm L}$, $q_{\rm R}$ of the project are, because the
  paper LIT-BCPZ1994 (Section 6.21) writes $Q_V$ for the charge of a global symmetry. The combinations of yields are
  calligraphic, $\mathcal Q_{\zeta\zeta}$ and $\mathcal Q_{\zeta a}$, so that they are neither a charge nor the
  fermion $Q_{\rm K}$ of the comparison document. The dark-matter document no longer uses $\alpha_{\rm eff}$, which
  keeps its one meaning, $2\alpha_\zeta$, in the model and condensation documents; the strength of the Yukawa
  potential is $\alpha_{\rm V}=\alpha_\zeta q_{\rm V}^2$. The formulas of the draft were searched for the letters $b$
  and $c$ before the revision was committed: the dark-matter document writes them only with labels, $b_{\zeta\zeta}$,
  $b_{\rm Som}$, $c_{\rm ann}$ and $c_{\rm PQ}$, and $c$ as the label of $\Omega_c$.
* **The document on misalignment: labels instead of new letters.** The explanation of the remark "the axion works
  as dark matter through misalignment" needed about twenty local symbols. Each was given a label that says what it
  is ($\gamma_{\rm H}$ for Hubble, $\psi_{\rm amp}$, $K_{\rm ell}$ and $E_{\rm ell}$ for elliptic, $I_{\rm act}$ for
  action, $r_{\rm vir}$ for virial, $\nu_{\rm B}$ and $f_{\rm B}$ for Bessel, $C_E$ and $C_N$ for energy and number)
  rather than a bare letter, because every bare Latin and Greek letter it would have used, apart from those it shares
  with the dark-matter document, already has a meaning in this registry. Section 5.11 lists them, and Section 5.8 the
  names that the three misalignment programs use for them.
* **The average and the imaginary unit (after the second audit of the document on misalignment).** The second
  independent audit of that document found that its list of symbols lacked the average $\langle\cdot\rangle$, the
  transpose, the space-time point $x$, the index $\mu$ and the imaginary unit $i$. Section 5.1 had the transpose and
  the indices, and Section 5.9 the point $x$, but this registry had no entry for $i$, and it had reserved
  $\langle\ \rangle$ for expectation values (Section 6.8) while the dark-matter document already used it for a thermal
  average and an average over time. Section 5.1 now gives $i$, and gives $\langle\cdot\rangle$ one meaning, an average,
  whose kind each document states; Section 6.8 refers to it. Section 5.11 lists what the document on misalignment uses,
  and its row for $\mathbf x$ no longer says that the point $x$ does not appear there.

# Symbols of the note on the one dark spinor field and its pairs (docs/dark_spinor_pairs.md, 2026-12-09)

| symbol | meaning |
|:--|:--|
| $\hat c(\mathbf p,s)$, $\hat c^{\,\dagger}(\mathbf p,s)$ | annihilation and creation operators of a dark spinor particle with momentum $\mathbf p$ and spin label $s$ |
| $\hat d(\mathbf p,s)$, $\hat d^{\,\dagger}(\mathbf p,s)$ | the same for the antiparticle |
| $u(\mathbf p,s)$, $v(\mathbf p,s)$ | spinor solutions of positive and negative energy of the free Dirac equation |
| $E_p$ | $\sqrt{\mathbf p^2+m^2}$ |
| $q_{\rm L}$, $q_{\rm R}$ | zeugon charges $2$ and $1$ of the left- and right-handed parts of the one dark spinor field |
| $\Phi$, $D_{\rm L}$, $D_{\rm R}$ | the pair fields $\bar\mho_{\rm R}\mho_{\rm L}$, $\mho_{\rm L}^{\mathsf T}\mathsf E\mho_{\rm L}$, $\mho_{\rm R}^{\mathsf T}\mathsf E\mho_{\rm R}$ |
| $T_{\rm rh}$ | the reheating temperature: the temperature of the Standard Model plasma when radiation domination begins after inflation |
| $T_{\rm max}$ | $(90/\pi^2g_*)^{1/4}(\bar M H_I)^{1/2}$, the largest reheating temperature that a Hubble rate $H_I$ during inflation allows |
| $Y_\chi$, $J$ | the number of quasi-particles $\chi$ per entropy, $n_\chi/s$; and $J(T_{\rm rh}/M)=Y_\chi(\bar M/M)^3$, its dimensionless form for graviton-exchange production |
| $\rho_\phi$, $\rho_R$, $\Gamma_\phi$ | the energy densities of the inflaton and of the Standard Model radiation after inflation, and the decay rate of the inflaton |
| $A_X$, $B_X$, $C_X$, $c_X$ | couplings of the amplitude mode $\sigma_X$ to a zeugon and an axion, to two axions and to two zeugons, and the factor $c_X$ with $\theta_X=c_Xa$ in the unitary gauge ($c_{\rm L}=f_a/F_{\rm L}^2$, $c_{\rm R}=-2f_a/F_{\rm R}^2$) |
| $\Gamma_{aa}$, $\Gamma_{\mathcal Za}$, $\Gamma_{\mathcal Z\mathcal Z}$ | partial widths of an amplitude mode into two axions, a zeugon and an axion, and two zeugons |
| $\Psi_X$ ($X=\rm L,R$) | in the one-field model, the four-component Majorana field of the quasi-particle of type $X$, built from the Weyl field of channel $X$ and its conjugate |
| $T'$, $g_d$ | temperature of the dark sector; its number of degrees of freedom at the hot epoch, $5.5$ in the one-field model |
| `TH`, `RT` checks | checks of `code/python/onefield_thermal.py` and `code/rust/onefield_thermal` (thermal quasi-particles) |
