---
title: "Provenance of the MASTER provenance of the symbols"
subtitle: "How the document MASTER_symbols was made: inputs, programs, commands, decisions and limits"
date: "2026-12-07"
gate: process
---

# 1. What this provenance covers

This file records how the document *MASTER provenance of the symbols of PROJECT axion_composite* (files
`provenance/MASTER_symbols.md`, `.tex`, `.pdf`) was produced. That document identifies the thirty-five input files of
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

The thirty-five files in the top level of the project folder, identified by name, size and SHA-256 fingerprint
in the table of Section 3 of the MASTER document and, completely, in `data/survey/inputs.csv`. They are: seven
published papers read as scans or with symbol fonts (Lord 1968 and 1971, Dirac 1963, three papers of the author from
1984, 1985 and 1990), three mathematical papers (Bryant 1982, Harvey and Lawson 1982, Brown and Gray 1967), one
further paper of the author (2010), fourteen Wolfram notebooks, six printouts of e-mails or web pages, the conventions
document, three versions of the task text and a list of references. No input is committed to the repository.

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
