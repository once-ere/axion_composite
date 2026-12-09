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

# 14. Revision 5.1: the comparison document and the corrections of Stages 2 to 4

**What changed in the MASTER document.** Section 5.3 and Section 5.9 received the bare masses $m_{\mho1}$,
$m_{\mho2}$ of two unequal species, which revision 5 of the model and dark-matter documents had written $m_1$, $m_2$,
the glyphs of the dynamical Dirac masses of the condensation document; the row of $m_1$, $m_2$ in Section 5.4 now says
that those are used only in the condensation document, and the collision table (Section 7, row $m$) and a decision of
Section 9 record the rename. Section 5.9 now names a fourth document, the *comparison document* (Stage 6),
and lists its local symbols: $\sigma^{\mu\nu}$, $e$, the scale $\mu$, $b$, $\theta_+$, $c$, $v$, $j$, $u$, $K$,
$\tilde I$, $\tilde I_2$, $g_{\rm NDA}$, $\Lambda_{\rm NDA}$, $Q_{\rm K}$, $q_{\rm K}$, $N$, $V_{\rm CJT}$, $S$ and
$S_0$. A second decision of Section 9 records the collisions that they create and how each was resolved.

**How the symbols were found.** The symbol table (Appendix B) of the comparison document was read row by row, and
each glyph was searched for, as a literal string, in the five documents of Stages 2 to 6 and in the registry
(`grep -nF`), to find every other meaning that the same glyph has in the project. Four collisions were found:

1. $\sigma^{\mu\nu}$: the four-component commutator $\tfrac i2[\gamma^\mu,\gamma^\nu]$ of the dipole coupling of the
   zeugon, in the model, dark-matter and comparison documents, against the two-component $\sigma^{\mu\nu}$ of
   Section 5.6, which belongs to the document on Lord's paper. Resolved by the place of use: each of the three
   documents defines its $\sigma^{\mu\nu}$ in its symbol table, and none uses the two-component one.
2. $e$: the base of the natural logarithm in the Landau pole $e^4\Lambda_{\rm UV}$ (model and comparison documents),
   against the frame index $e$ of Section 5.1. Resolved by the place of use; both documents list $e$.
3. $\mu$: the energy scale of the running coupling $\alpha_\zeta(\mu)$ (comparison document, Section 5.2), against
   the space-time index. Resolved by the form of use: the index always sits on a tensor, the scale never does.
4. $g_*$: the first draft of the comparison document wrote the coupling of naive dimensional analysis $g_*$ (and its
   scale $\Lambda_*$), the glyph of the number of relativistic degrees of freedom of the dark-matter document. This
   collision was removed rather than resolved: the comparison document writes $g_{\rm NDA}$ and $\Lambda_{\rm NDA}$.

The symbols $\theta_+$, $c$, $v$, $j$, $u$, $b$, $K$, $Q_{\rm K}$, $q_{\rm K}$ and $N$ have other meanings in other
documents of the project but not in the comparison document; Section 5.9 states, for each, why no confusion arises
there.

**Other changes of revision 5.1 that touch the registry.** The model document added $\sigma^{\mu\nu}$ and $e$ to its
symbol table and the dark-matter document $\sigma^{\mu\nu}$; the condensation and dark-matter documents added the
definition *normal and pairing components* of the fermion propagator, which is a term, not a symbol.

**Gate and build.** The MASTER document carries the mark of a process document, so the build gate checks only the tags
it uses. It is built with the other documents of revision 5.1 by `bash code/scripts/build_docs.sh`.
The build of revision 5.1 was run at 10:31 PST on 2026-12-08, together with the changes of Section 15; its result is
given there.

# 15. The audit of the comparison document (Stage 6)

**Why.** The independent audit of the comparison document, made on 2026-12-08 at 09:58 PST, led to corrections of that
document that added symbols to its text. At 10:24 PST every symbol that the corrections added was compared with the
symbol table of the comparison document (Appendix B) and with this registry, as in Section 14: each new glyph was
searched for, as a literal string, in the five documents of Stages 2 to 6 and in the registry (`grep -nF`). Two
problems were found.

1. **$\Sigma$ without its argument.** A corrected sentence of the comparison document wrote the normal vacuum as
   $\Sigma=0$. Section 5.9 of the registry allows $\Sigma$ as a short form of the pair amplitude only with its
   argument, because the bare glyph is the spin generator $\Sigma^{\mu\nu}$ of input I29. The sentence now writes
   $\Sigma(p)=0$ at every Euclidean momentum $p$, the symbol table of the comparison document lists $\Sigma(p)$, and
   the row of $\Sigma(p)$ in Section 5.9 names the comparison document among the documents that use it.
2. **The trace $\mathrm{Tr}$.** The model document writes the anomaly coefficients as traces, $\mathrm{Tr}$ being the sum
   over the four left-handed Weyl fields of a product of their charges, and defines it in its text and in its symbol
   table; the condensation document writes the CJT functional with $\mathrm{Tr}$, the trace over momenta and over all
   components of the paired fields, and lists it in its symbol table; the comparison document uses both meanings. The
   registry listed only $\mathrm{tr}$, the trace of a finite matrix. Section 5.1 now has a row for $\mathrm{Tr}$ with its two
   meanings, which the argument tells apart (charges in the first, propagators in the second), and the comparison
   document defines it at its first use and lists it in its symbol table.

No other symbol of the corrections was new: $\kappa_{\rm 4f}$, $\lambda_\zeta$, $g_\zeta$, $V_{\rm CJT}$,
$\Lambda_{\rm UV}$, $m_\mho$ and $m_{\rm ax}$ were already in the symbol table of the comparison document and in the
registry.

**Gate and build.** `bash code/scripts/build_docs.sh provenance/MASTER_symbols.md provenance/MASTER_symbols_provenance.md`,
each file by its own command, at 10:31 PST: gate 0 problems for both. The first version of the new row of
Section 5.1 was longer than the present one; the converter sets the widths of the columns of a table in proportion to
the length of their longest entry, so that row narrowed the first column and added two overfull lines, of up to 6.7
points, in that table. The row was shortened, and the registry built again at 10:32: 34 pages and 42 overfull lines of
at most 3.3 points, the same lines as before this revision (the table of inputs of Section 3, two rows of Section 5.2
and one of Section 5.9). This provenance: 8 pages, no overfull line.

# 16. Revision 6 of the dark-matter document

**Why.** Revision 6 of the dark-matter document added its Section 7 (the zeugon, the amplitude modes and the relic
density of the zeugons) and many symbols to its text and to its symbol table (Appendix B). The registry must give every
symbol of the project one meaning and a row.

**Method.** On 2026-12-08, after the revision was committed at 15:31 PST, a short Python script took every symbol of
the first column of Appendix B of the dark-matter document, searched for it as a literal string in the registry, and
compared the table with the table of the previously committed version of the document. A symbol that the registry
writes in another form (for example $\mho_1$ where the table writes $\mho_1,\mho_2$) was checked by hand.

**Findings and changes.**

1. Thirty-five symbols of the table are new in revision 6. Thirty-three had no row: $\Gamma_{\sigma,\rm ax}$,
   $\Gamma_{\sigma,\zeta}$, $s_{\rm rel}$, $m_{\rm rel}$, $k_{\rm cm}$, $\Phi_{\rm L}$, $\Phi_{\rm R}$, $G_{\rm eat}$,
   $\Psi_{\rm qp}$, $\bar\Psi_{\rm qp}$, $\mho_{j\rm L}$, $\mho_{j\rm R}$, $y_{\rm qp}$, $\hat s$, $\hat t$, $\hat u$,
   $\varepsilon_1$, $\varepsilon_2$, $\mathcal M_{\zeta\zeta}$, $r_\zeta$, $\sigma_{\zeta\zeta}$, $\sigma_{\rm conv}$,
   $\mathcal J$, $Y_{\rm qp}$, $Y_{\rm qp,eq}$, $Y_\zeta$, $Y_{\zeta,\rm eq}$, $\Omega_\zeta$, $\alpha_\sigma$,
   $b_{\rm Som}$, $m_{\rm red}$, $S_{\rm Som}$ and $K_1$. Two, $\zeta$ and $\sigma_2$, were in the registry already;
   $\zeta$ has a new use there, as the name of the zeugon in the names of reactions. Each now has a row: $s_{\rm rel}$
   and $m_{\rm rel}$ in Section 5.4, the others in Section 5.9, and the glyphs they share with other symbols in the
   collision table of Section 7.
2. Fourteen older symbols of the document had never had a row: $N_{\rm DW}$, which the model and comparison documents
   also use (now in Section 5.5), and $C_{\rm harm}$, $m_t$, $m_W$, $m_Z$, $m_H$, $T_\nu$, $T_0$, $s_0$, $n_{\rm eq}$,
   $Y_{\rm eq}$, $Y_{\rm tot}$, $x_f$ and $x_0$ (Section 5.9). The document writes $q_j$ for the charges $q_1$, $q_2$;
   the row of $q$ now says so.
3. A collision inside the document was found before the revision was committed: the draft used $\mho_{j\rm L}$ for the
   four-component left-handed part in Section 4 and for a two-component part in Section 7. Section 7 and Appendix B now
   use the four-component part, $\tfrac12(1-\gamma^{\rm ch})\mho_j$, and Section 7 says that in the chiral representation
   it keeps only the upper two components of $\mho_j$. The new row of $\mho_{j\rm L}$ records this.
4. A statement of the registry had become false: the row of $\langle\sigma_{\rm ann}v_{\rm rel}\rangle$ said that the
   chirality label R does not appear in the dark-matter document. It appears there as an upright subscript
   ($\Delta_{\rm RR}$, $\Phi_{\rm R}$, $\mho_{j\rm R}$). The formulas of the document were searched: every R in them is
   either such a subscript or the italic Born ratio $R$. The row now says so.
5. The one canonically normalized pair field $\Phi_{\rm pair}$ of revision 4 became two fields, $\Phi_{\rm L}$ and
   $\Phi_{\rm R}$. The rows of Sections 5.9, 5.10 and 7 and the decision on revision 4 in Section 9 now say so.
6. The sign of the axion field. The dark-matter document writes $a_{\rm ax}=F\psi=-F\theta_{\rm ax}$ and says in its
   Section 4 that this sign is opposite to the convention $a_{\rm ax}=f_{\rm ax}\theta_{\rm ax}$, which is that of the
   registry (Section 5.5) and of the model document. The registry did not record the difference; the row of $\psi$ in
   Section 5.9 now does. The two conventions are not yet made one; this is an open item.
7. The programs. Section 5.8 had no names of the relic programs, and their header comments defined their names but did
   not translate them into the symbols of the documents, as rule 3 of Section 8 requires. Between 15:25 and 15:37 PST
   the three relic programs received a block NAMES, and they were run again: their reports are identical to the
   committed ones except for the lines of run time (Rust 12 of 12, Python 6 of 6, Wolfram 13 of 13 checks PASS).
   Section 5.8 now has rows for their names, and the rows of `M`, `Y` and `kappa` say in which programs these names mean
   something else. The relic programs write the covariant derivative $\partial-igZ$ and the document
   $\partial+ig_\zeta\mathcal Z$ (the same operator), so the program fields `Z`, `a` and `G` are the negatives of
   $\mathcal Z_\mu$, $a_{\rm ax}$ and $G_{\rm eat}$; the blocks and Section 5.8 say so. While the block of the Wolfram
   program was written, its comment on the Hubble rate was found to write `g T^4` for the Standard-Model term, which the
   code computes with the function $g_*(T)$; the comment now writes `g_* T^4`. The older programs of the dark-matter
   document (`dmde` and its checks) have no block NAMES; this is an open item.
8. Section 9 of the registry records the decision on revision 6, and rule 3 of Section 8 names the blocks NAMES.

**Gate and build.** `python3 code/scripts/claims_gate.py provenance/MASTER_symbols.md` at 15:39 PST: 0 problems.
`bash code/scripts/build_docs.sh` at 15:43 PST for the registry, this provenance, the provenance of the dark-matter
document, the provenance of the comparison document and the task record: gate 0 problems for each. The registry has
38 pages and 42 overfull lines of at most 3.3 points; their widths are the same as in the build of 10:32, so the 35
new rows added none. This provenance: 10 pages, no overfull line.

# 17. Revision 7 of the dark-matter document: one sign of the axion phase

**Why.** Finding C2 of the fourth independent audit: the model document writes $a_{\rm ax}=f_{\rm ax}\theta_{\rm ax}$,
the dark-matter document wrote $a_{\rm ax}=F\psi$ with $\psi=-\theta_{\rm ax}$. The registry recorded the difference
(the row of $\psi$ in Section 5.9), but two signs of one symbol break the rule of one meaning, even when no result
depends on the sign.

**Changes of the registry** (2026-12-08, between 16:20 and 16:35 PST).

1. Section 5.9, row of $\psi$, $\psi_i$: now $\theta_{\rm ax}=\tfrac\pi2-\theta$, the convention of Section 5.5, with a
   note of the sign used before revision 7.
2. Section 5.9, row of $G_{\rm eat}$: "half the sum of their phases" is added to the definition, and the row says that
   revision 7 made every formula agree with it (the formulas of Section 7 of the dark-matter document had used the
   opposite sign).
3. Section 5.8, rows of the program names: `Z`, `a`, `G` of the relic programs are now $-\mathcal Z_\mu$, $a_{\rm ax}$,
   $G_{\rm eat}$, with the factor $-i$ of the Ward identity in the programs and $+i$ in the document; `theta_+` is
   $G_{\rm eat}/F$. Two new rows name the variables of the dark-matter programs: `psi`, `psi_i`, `ps`, `psi0` for
   $\psi$ and $\psi_i$, and `phi`, `ph` for the axion field of the quintessence and oscillation parts. This answers the
   open item of Section 16 of this provenance: the three dark-matter programs now have blocks NAMES.
4. Section 9 records the decision.

The claims ledger changed in the same way: the statement of ZR-EQUIV says that its factor $-i$ is in the conventions of
the programs.

**Gate.** `python3 code/scripts/claims_gate.py provenance/MASTER_symbols.md`: 0 problems (229 ledger entries, 585
checks PASS).

# 18. Revision 6 of the model and condensation documents, and revision 7.1 of the dark-matter document

**Why.** Findings C3 and C4 of the fourth independent audit. C4: $\Delta$ had two meanings in the symbol table of the
model document and three in that of the condensation document, and $J^P$ (spin and parity) and $J$ (O(4) spin) were
distinct quantities with one letter. C3: ten letters change meaning between the model or condensation document and
the dark-matter document, and $\kappa$, $\lambda$ are the short forms of $\kappa_{\rm 4f}$, $\lambda_\zeta$.

**Changes of the registry** (2026-12-08, after 16:31 PST).

1. Section 5.2, row of $\mathsf{Sing}$: the scalar pair is marked $0^+$ (spin zero and even parity), no longer
   $J^P=0^+$.
2. Section 5.9, row of $\kappa$: the symbol tables of the condensation document (revision 6) and of the dark-matter
   document (revision 7.1) give the labelled form.
3. Section 5.9, row of $\Delta$, $\Delta(x)$: since revision 6 of the model and condensation documents, one meaning
   there, the pair field, constant in the vacua of HS and KS, where its value is their pair amplitude.
4. Section 5.9, rows of $K$: the name is *projected coupling* in every document.
5. Section 5.9, row of $J$: spin and parity are written $0^+$ and $0^-$ without a letter since revision 6.
6. Section 5.9, row of the local symbols of the dark-matter document: its symbol table marks the letters that the
   other documents use otherwise.
7. Section 9 records the decision: marks, not renames.

**Gate.** `python3 code/scripts/claims_gate.py provenance/MASTER_symbols.md` passes with 0 problems.

# 19. Revision 8 of the dark-matter document: the computed annihilation of the quasi-particles

**Why.** Revision 8 of the dark-matter document computes the annihilation of the quasi-particles at tree level, with
the vector and axial charges of the quasi-particles under the zeugon, adds the zeugons that it makes to the Boltzmann
equations, and computes the width of the odd amplitude mode. It needs new symbols, and it removes $\alpha_{\rm eff}$
from that document.

**Changes of the registry** (2026-12-08, between 18:20 and 18:30 PST).

1. Section 5.8: the row of `QV`, `QA` now covers the dark-matter programs as well and names the symbols
   $q_{\rm V}$, $q_{\rm A}$; three new rows name `qv`, `qa`, `qvs`, `qas`; `c_ann`, `b_zz`, `bZZ`, `bz`; and `alpha_v`.
2. Section 5.9, row of $m_\sigma$ and the widths: $\Gamma_{\rm rel}$, the width of $s_{\rm rel}$ into a zeugon and an
   axion, is added; the row of $\Gamma(\cdot)$ names it among the labelled widths.
3. Section 5.9, row of the cross-sections: $\sigma_{\rm ann}$ itself is added beside its thermal average.
4. Section 5.9, row of $U(r)$: the Yukawa potential acts between the vector charges, with a note of the strength
   $\alpha_{\rm eff}$ used before revision 8.
5. Section 5.9, four new rows: $q_{\rm V}$ and $q_{\rm A}$; $\alpha_{\rm V}$; $c_{\rm ann}$ and $b_{\zeta\zeta}$;
   $\mathcal Q_{\zeta\zeta}$ and $\mathcal Q_{\zeta a}$; and the row of the Sommerfeld symbols names $\alpha_{\rm V}$ and
   $b_{\zeta\zeta}$ among the other symbols.
6. Section 7, collision row of $\sigma$: $\sigma_{\rm ann}$ is added to the labelled cross-sections.
7. Section 9 records the three choices of notation and their reasons.

**Checks of the notation.** Before the rows were written the dark-matter document was searched. It contains no
$\alpha_{\rm eff}$; the label eff appears there only in $N_{\rm eff}$ and $\Delta N_{\rm eff}$. Its formulas write $b$
and $c$ only with labels: $b_{\zeta\zeta}$ (11 times), $b_{\rm Som}$ (4), $c_{\rm ann}$ (10) and $c_{\rm PQ}$ (4), and
$c$ once more as the label of $\Omega_c$. A first draft of two new rows called $Q_{\rm K}$ a charge; the comparison
document defines $Q_{\rm K}$ and $q_{\rm K}$ as the fermions of the composite-axion model of Kim, and the rows were
corrected before the gate was run.

**Gate.** `python3 code/scripts/claims_gate.py provenance/MASTER_symbols.md`: 0 problems (232 ledger entries, 591
checks PASS).
