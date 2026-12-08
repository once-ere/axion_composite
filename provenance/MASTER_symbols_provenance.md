---
title: "Provenance of the MASTER provenance of the symbols"
subtitle: "How the document MASTER_symbols was made: inputs, programs, commands, decisions and limits"
date: "2026-12-08"
gate: process
---

# 1. What this provenance covers

This file records how the document *MASTER provenance of the symbols of PROJECT axion_composite* (files
`provenance/MASTER_symbols.md`, `.tex`, `.pdf`) was produced. That document identifies the thirty-six input files of
the project, records the notation of each, lists every symbol that has more than one meaning among them, and fixes
the one meaning that each symbol has in the project. It states no physical result, so it carries no claim of the
claims ledger; the build gate checks it as a process record.

# 2. The request

The author's rule (task text, section 8 of the rules) asks for a MASTER provenance that discusses, for each and every
relevant input file, the identification of its symbols and the remedies adopted, and then requires the project to
promulgate and use the resulting unique symbols. The task also asks that the dark spinor be given a unique symbol
recorded in that MASTER provenance, and (task item 7, part iii) that the dictionary between the symbols of E. A.
Lord's 1971 paper and the project be recorded.

# 3. Inputs

The thirty-six files in the top level of the project folder, identified by name, size and SHA-256 fingerprint
in the table of Section 3 of the MASTER document and, completely, in `data/survey/inputs.csv`. They are: seven
published papers read as scans or with symbol fonts (Lord 1968 and 1971, Dirac 1963, three papers of the author from
1984, 1985 and 1990), three mathematical papers (Bryant 1982, Harvey and Lawson 1982, Brown and Gray 1967), one
further paper of the author (2010), fourteen Wolfram notebooks, six printouts of e-mails or web pages, the conventions
document, three versions of the task text, a list of references, and (since 2026-12-08, input I36) the paper of
Babu, Choi, Pati and Zhang that the author placed in the folder in place of entry 7 of the list of task item 9. No
input is committed to the repository.

The SHA-256 fingerprint that the task gives for Lord's 1971 paper begins `c928b11e` and ends `2275`; the survey
program computes the fingerprint `c928b11e5721bb37093f9b19b19e8e9d4a743fcd3f8f4779e804845fcaff2275` for the file
*General relativity from gauge invariance.pdf*, which agrees.

# 4. Programs and commands

1. **Survey of the inputs.** Program `code/scripts/survey_inputs.py` (Python 3, standard library; it calls
   `pdftotext` and `pdfinfo`). Command: `python3 code/scripts/survey_inputs.py`. Output: `data/survey/inputs.csv` and
   `data/survey/glyph_counts.csv`.
2. **Definitions in the notebooks.** Program `code/wolfram/survey_notebook_definitions.wl` (Wolfram Language).
   Command: `wolframscript -file code/wolfram/survey_notebook_definitions.wl`. Output: one list of definitions per
   notebook, written outside the repository (to the folder named by the environment variable `SURVEY_OUT`).
3. **Reading of the page images** of the scanned papers, page by page. Output: the notation recorded in Section 6 of
   the MASTER document.
4. **Build.** Program `code/scripts/build_docs.sh` (claims gate, Markdown to LaTeX, XeLaTeX twice). Command:
   `bash code/scripts/build_docs.sh provenance/MASTER_symbols.md`. Output: `provenance/MASTER_symbols.tex` and
   `provenance/MASTER_symbols.pdf`.

Versions used: Python 3.15.2; pdftotext 26.11.0; WolframScript 1.14.0 (Mac OS X, ARM, 64 bit); XeTeX of TeX Live
2026. Each step takes seconds; the notebook survey reads fourteen notebooks in well under the limit of 360 seconds
per stage.

**What the survey program counts.** For each file it counts 64 glyphs in three spellings: the Unicode character, the
Wolfram named character inside a notebook (for example `\[Kappa]`), and the LaTeX macro (for example `\kappa`, counted
only when the next character is not a letter). An earlier version of the program counted the LaTeX macro only when it
was followed by a space, a brace, an underscore or a caret, and therefore missed macros followed by a comma, a
parenthesis or a dollar sign; this was corrected before the counts used in the MASTER document were written.

**What the notebook program reads.** Only the input cells of each notebook, imported as held expressions (nothing is
evaluated); it lists the assignments. Output cells and text cells are not read.

# 5. How the notation of each file was established

* Text files (the conventions document, the task texts, the list of references): read directly.
* PDF files with a text layer (the e-mail and web printouts, Bryant, Harvey and Lawson, Brown and Gray, the 1990 and
  2010 papers of the author): text extracted with `pdftotext` into a scratch folder outside the repository and read;
  for the papers whose mathematics is in symbol fonts, the page images were read as well.
* Scanned PDF files (Lord 1968, Lord 1971, Dirac 1963, the author's 1984 and 1985 papers): page images read. Lord's
  1971 paper was read in full (all twenty pages, Sections 1 to 5 and the references), because task item 7 requires
  its complete re-derivation.
* Notebooks: the lists of definitions of step 2, read together with the glyph counts of step 1.

# 6. Decisions

1. **The dark spinor is written $\mho$** (Unicode U+2127, LaTeX `\mho`). The survey counts no occurrence of this glyph
   in any input. The Greek capital Upsilon was considered and rejected, because it is the name of a family of mesons of
   the Standard Model. A test document compiled with the project's LaTeX setup showed that `\mho` prints correctly with
   the fonts used (Latin Modern Math).
2. **The conventions of the conventions document are kept**, and every new object of the project gets a name made of a
   familiar letter and an upright label (for example $\kappa_{\rm 4f}$, $\Lambda_{\rm UV}$, $\Lambda_{\rm cc}$,
   $\theta_{\rm ax}$), so that no new name equals an existing one.
3. **Lord's symbols are translated into project symbols** through a dictionary (Section 5.6 of the MASTER document),
   because his paper uses several letters for two or three objects each.
4. **Background inputs are recorded but not used**: twenty-three inputs on other subjects; their notation is recorded
   so that no collision can enter the project.
5. **Printouts of generated answers are not used as sources**; the seven papers they name are to be compared from
   the published papers.
6. **No identifying detail is copied.** Several printouts and one cover sheet carry an e-mail or postal address; the
   MASTER document says only that such details exist.

# 7. Limits of this work

* The glyph counts cannot see mathematics that is a picture (scanned pages) or set in a symbol font; for those files
  the notation was established by reading, as stated in Section 5. A reading can miss a symbol that appears only once;
  the files concerned are background inputs, except Lord's 1971 paper, which was read completely.
* The notebook lists show definitions, not every symbol that appears in a notebook; symbols that are used without
  being defined were identified from the glyph counts.
* The MASTER document records which inputs are used; if a later stage of the project uses a further symbol, the
  registry of the MASTER document is extended first, and this provenance is updated.

# 8. Files produced

`provenance/MASTER_symbols.md`, `.tex`, `.pdf`; this file `provenance/MASTER_symbols_provenance.md`, `.tex`, `.pdf`;
`code/scripts/survey_inputs.py`; `code/wolfram/survey_notebook_definitions.wl`; `data/survey/inputs.csv`;
`data/survey/glyph_counts.csv`.

# 9. Revision 3 of the registry

**Why.** Round 2 of the independent audit of the model and condensation documents found glyphs with two meanings
inside one document, and two words (*gap*, *axion angle*) that the documents used differently. Revision 3 of the
documents renamed these symbols. The registry was then brought into agreement with all three documents of Stages 2
to 4.

**How.** Every symbol of the three documents was listed from the documents themselves, by searching the mathematics
of each document for each glyph. The list was compared with Sections 5.1 to 5.8 of the registry. Each difference was
resolved in one of two ways. Where the registry name was better, the document was changed: the photon field strength
became $F^{\rm em}_{\mu\nu}$ and the mixing angle $\varphi_{\rm mix}$. Otherwise the short form was recorded in
Section 5.9 with its resolution. Section 5.9 now has a row for every short form and local symbol of the three
documents. The collision table (Section 7), the glyph rule (Section 8) and the decisions (Section 9) were updated to
match.

**Figure labels.** The registry's rule that the cutoff is always $\Lambda_{\rm UV}$ was found broken in the figure
labels, which wrote a bare $\Lambda$. The labels of every figure of Stages 3 and 4 were rewritten with the symbols of
the documents, and the figures were made again. Commands:
`wolframscript -file code/wolfram/condensate.wl`, `wolframscript -file code/wolfram/masschannel_figures.wl`,
`wolframscript -file code/wolfram/dmde_figures.wl`.

**Build.** `bash code/scripts/build_docs.sh provenance/MASTER_symbols.md`: gate 0 problems, 25 pages. There are
thirty-eight overfull lines, all in the table of inputs of Section 3 and all under 3.3 points.

# 10. Revision 4 of the registry

**Why.** Round 3 of the independent audit listed glyphs that mean different things in different documents of
Stages 2 to 4 ($\xi$, $v$, $E$, $C$, $M$, $s$, $w$, $a$, $x$, $R$, $\sigma$, $\Gamma$), and glyphs with two meanings
inside the symbol table of the dark-matter and dark-energy document. Revision 4 of that document answered the audit.

**How.** The dark-matter document was revised first. Its symbols were then listed from the document itself, as for
revision 3 (Section 9), and compared with Sections 5.1 to 5.9 of the registry. This comparison found three further
differences that the audit had not listed: the CJT pair amplitude was written $\Sigma(p)$ in a document where $p$ is
the pressure; the chirality matrix was written $\gamma_5$, where the registry writes $\gamma^{\rm ch}$; and the
canonically normalized pair field had no label. The document now writes $\Sigma(k_E)$, $\gamma^{\rm ch}$ and
$\Phi_{\rm pair}$. The audit's item on $\sigma$ (Pauli matrix, amplitude mode and cross-section) was answered by
writing the field of the amplitude mode $s_{\rm amp}$ and the annihilation cross-section $\sigma_{\rm ann}$, so
that in that document a cross-section $\sigma$ always carries a label (ann, $T$) and $\sigma$ is otherwise itself a
label ($m_\sigma$, $\Gamma_\sigma$). The registry was then
changed in three places: the rows of Section 5.9 for every renamed symbol and for every local symbol that the
revised document introduces; the rows $a$, $\sigma$, $\Phi$, $w$, $E$, $V$ and a new row $\xi$ of the collision
table (Section 7); and a decision "Revision 4 of the dark-matter and dark-energy document" at the end of Section 9,
which lists the renames.

**The model and condensation documents.** In this first step the model and condensation documents kept their
symbols, and the registry recorded their meanings beside those of the dark-matter document wherever the two differ
($a$ for the angle of the Peccei-Quinn rotation, $w(k)$ for the weight of the averaged zeugon propagator, $\xi$ for
the gauge parameter). Their own revision 4 followed and renamed several symbols; Section 11 records it.

**Build.** `bash code/scripts/build_docs.sh provenance/MASTER_symbols.md`; the result is recorded in the commit
that contains this section.

# 11. Revision 4 of the model and condensation documents

**Why.** The same round of the audit found glyphs with several meanings in the model document: $c$ (a charge and a
channel label), $X$ (a channel, a global group and an operator), $x$ and $y$ (two operators of the Fierz identities,
while $x$ is the space-time point in the other documents), $E$ (the matrix $i\sigma_2$, while the dark-matter
document has an axion energy) and the angles $a$, $b$, $\beta_3$ of the phase groups. It also asked both documents
to keep the pair amplitude apart from the gap, and to define a number of words and symbols.

**How.** The two documents were revised first; their provenances record the changes of the text. Their symbols were
then listed from their Appendices B and from regular-expression searches of their Markdown sources, and compared
with Sections 5.1 to 5.9 of the registry. The comparison found one difference that the audit had not listed: the
condensation document writes the chirality matrix $\gamma^{\rm ch}$ as $\gamma_5$ in its Euclidean formulas. The
document says so where it first does it, and the registry now has a row for it.

**Changes of the registry.**

* Section 5.2: a row for $\mathbb Z_2$, which records that the unbroken internal group of the paired vacuum at
  $m_\mho=0$ is $(\mathrm{UNK}\times\mathrm U(1)_{\rm cust})/\mathbb Z_2$.
* Section 5.9, revised rows: $\Delta$ (the three roles, and the convention on the word gap), $a$ (no bare use in the
  two documents), $\beta_{\rm PQ}$ (now with $\beta_{\rm A3}$, $\beta_{\rm D3}$ and $\beta$), $p$, $k$, $\ell$ (also
  in the model document), $K$ (with $K_*$), $J$ ($O(4)$ spin in both documents), $S$, $\Gamma$ (with $\Gamma_X$ and
  $\Gamma_{\rm pair}$), $X$, $x$, $y$ and $u$. The row $c$ was split into a row for the charge $q$, $q_\Delta$ and a
  row for the channel label $c$ and the Fierz coefficients $c_X$, $c_S$, $c_P$.
* Section 5.9, new rows: the Euclidean $\gamma_\mu$ and $\gamma_5$, $\mathsf E$, $\mathcal O_1$, $\mathcal O_2$,
  $\mathcal O$, $U$, $K^\mu_{\rm CS}$, $d_{\rm PS}$, $\alpha_c$ and $W(u)$.
* Section 7: the row $a$ (bare $a$ is now only the scale factor of the dark-matter document).
* Section 9: the decision "Revision 4 of the model and condensation documents".

**Build.** `bash code/scripts/build_docs.sh provenance/MASTER_symbols.md`; the result is recorded in the commit that
contains this section.

# 12. Revision for the document on Lord's paper (Stage 5)

**Why.** The first dictionary of Lord's symbols (Section 5.6 of the registry) was written when the paper had been read
but not yet checked; three of its entries said that a relation was to be verified by a program. The document on
Lord's paper then computed them and introduced local symbols of its own.

**How.** The dictionary of the document (its Section 2.2) and its list of symbols (its Appendix B) were compared, row
by row, with Sections 5.1 to 5.9 of the registry. Each glyph of the document that the registry or a short form of
the documents of Stages 2 to 4 uses with another meaning was given a row with its resolution.

**Changes of the registry.**

* Section 5.2: the row XXX now states the decomposition found in the document,
  $\mathrm{cg}\rtimes\mathrm{ncg}=\mathrm{SL}(2,\mathbb C)\ltimes(\mathrm{cg}\times\mathrm T_4)$; a row for the group
  $\mathrm T_4$ of the translations.
* Section 5.6: the dictionary is the computed one. Lord's chirality matrix is $-\gamma^{\rm ch}_{\rm LL}$ and his
  charge-conjugation matrix is $C_{\rm LL}$ itself (the symbol $C^{\rm Lo}$ of the first version is no longer
  needed); his $2\times2$ matrices $L$ and $S$ are $M_{\tilde{\mathbf g}}$ and $M_{\tilde{\mathbf h}}$ for unit
  bi-quaternions; his $4\times4$ matrix $L$ is $\mathsf S_{\rm LL}(\mathbf g)$; his $\lambda_{\mu\nu}$ is
  $\theta_{\mu\nu}$; his $a_{abc}$ is $\tfrac12\omega_{abc}$; his curvature carries the label Lo, because his Ricci
  tensor is minus that of Landau and Lifshitz. Rows were added for the complex tensors $\psi_{\mu\nu}$,
  $\psi_{\mu\nu\rho\sigma}$, the current $j^{\rm em}_\nu$, the trace $j^{\rm BW}$, the skew part $c^{\rm BW}_{\mu\rho}$,
  and the curvature of Landau and Lifshitz.
* Section 5.10 (new): the short forms and local symbols of the document on Lord's paper, with their resolutions.
* Section 7 (the collision table): the row $C$ no longer names $C^{\rm Lo}$.
* Section 9: the decision "The document on Lord's paper (Stage 5)", with the renames made while it was written.

**Build.** `bash code/scripts/build_docs.sh provenance/MASTER_symbols.md provenance/MASTER_symbols_provenance.md`; the
result is recorded in the commit that contains this section.

# 13. Revision for the comparison with the seven papers (Stage 6)

On 2026-12-08 the author placed a thirty-sixth file in the folder, the paper of K. S. Babu, K. Choi, J. C. Pati and
X. Zhang, Phys. Lett. B 333 (1994) 364 (arXiv:hep-ph/9405372), to be read in place of J. E. Kim, Phys. Rev. D 31
(1985) 1733. The survey program was run again (`python3 code/scripts/survey_inputs.py`); its outputs
`data/survey/inputs.csv` and `data/survey/glyph_counts.csv` changed in two rows only: the new file I36, and I34, the
task text, which the author extends as the work proceeds (new size and fingerprint). The text layer of I36 uses a font
whose letters are permuted; it was read after undoing the permutation with a letter table, outside the repository
(the text of the paper is copyrighted and is not committed), and its numbers were taken from the page images and the
journal record. The MASTER document changed in Section 1 (the count of inputs), Section 3 (the rows of I34 and I36),
Section 6.3 (the description of the list of papers and the mis-cited entry 2, after the paper at its journal
reference was read in full), the new Section 6.21 (I36: notation, collisions, remedy) and two decisions of Section 9.
